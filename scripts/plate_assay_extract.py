#!/usr/bin/python3 -I
"""Plate-reader Excel (Spark) -> JSON extractor (PyQt5 GUI).

Workflow
  1. File dialog: choose the Excel file of the assay.
  2. Sheet viewer: the sheet is shown like in Excel. Select a rectangle of cells
     with the mouse, then press one of the "Add ..." buttons:
       * Conditions   key/value pairs. On every selected row the first non-empty
                      cell is the key and the last non-empty cell is the value
                      (so "Excitation wavelength [nm]" in A and 561 in E works).
                      Rows with a single non-empty cell are ignored. You can add
                      several blocks (global info, one per measurement, ...).
       * 96-well table  a plate table whose first row holds the column numbers
                      (1..12) and whose first column holds the row letters (A..H).
                      Include that header row/column in the selection. Partial
                      plates are fine, empty cells are skipped.
                      -> one "initial" measurement per well.
       * Kinetic table  header row with well coordinates (A1, E6, ...) and, to the
                      left, optional "Cycle", "Time", "Temp" columns. One row per
                      time point. Include the header row in the selection.
                      -> one time series per well.
     Each extraction gets an observable name (what is measured), an optional
     description, and a link to the conditions block that describes how it was
     measured. Each extraction is coloured in the sheet; double-click an entry to
     rename it.
  3. Plate dialog: 8x12 grid, wells holding data (in the first 96-well table, or
     else the first kinetic table) are highlighted. Type a sample name in any
     well, or a title above a column / left of a row to propagate it through the
     whole column / row. When both are given, choose whether the row name or the
     column name comes first and the separator.
  4. Choose the output JSON file.

JSON layout
  {"source_file", "sheet", "extracted_at",
   "conditions": {<block>: {key: value}},
   "wells": {"A1": {"name",
                    "initial":  {<observable>: {"value","conditions","description"}},
                    "kinetics": {<observable>: {"time","time_label","temperature",
                                                "temperature_label","cycle","values",
                                                "conditions","description"}}}}}

Usage:  double-click scripts/plate_assay_extract.desktop (or run this file), or
        python3 -I scripts/plate_assay_extract.py [file.xlsx]
"""
import datetime
import json
import os
import re
import sys
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

import openpyxl
from PyQt5 import QtCore, QtGui, QtWidgets

# --------------------------------------------------------------------------- #
# Constants (edit here)
# --------------------------------------------------------------------------- #
ROW_LETTERS = "ABCDEFGH"
N_COLS = 12
DEFAULT_SEPARATOR = "_"
WELL_RE = re.compile(r"^([A-H])(0?[1-9]|1[0-2])$")
KIND_COLORS = {
    "conditions": "#cfe3ff",
    "plate": "#cdeccd",
    "kinetic": "#ffe0b3",
}
KIND_LABELS = {"conditions": "conditions", "plate": "96-well", "kinetic": "kinetic"}

Rect = Tuple[int, int, int, int]  # r0, r1, c0, c1 (0-based, inclusive)


# --------------------------------------------------------------------------- #
# Pure parsing helpers (no Qt)
# --------------------------------------------------------------------------- #
def col_letter(c: int) -> str:
    """0 -> A, 25 -> Z, 26 -> AA."""
    s = ""
    c += 1
    while c:
        c, rem = divmod(c - 1, 26)
        s = chr(65 + rem) + s
    return s


def rect_name(rect: Rect) -> str:
    r0, r1, c0, c1 = rect
    return f"{col_letter(c0)}{r0 + 1}:{col_letter(c1)}{r1 + 1}"


def is_blank(v: Any) -> bool:
    return v is None or (isinstance(v, str) and not v.strip())


def jsonable(v: Any) -> Any:
    """Make a cell value JSON-safe, keeping numbers numeric."""
    if isinstance(v, bool):
        return v
    if isinstance(v, (int, float)):
        return v
    if isinstance(v, (datetime.datetime, datetime.date, datetime.time)):
        return v.isoformat()
    if isinstance(v, datetime.timedelta):
        return str(v)
    return str(v).strip()


def numeric_or_text(v: Any) -> Any:
    """Well values: numbers stay numbers; numeric strings are converted."""
    v = jsonable(v)
    if isinstance(v, str):
        try:
            f = float(v.replace(",", "."))
            return int(f) if f.is_integer() and "." not in v and "," not in v else f
        except ValueError:
            return v
    return v


def as_int(v: Any) -> Optional[int]:
    if isinstance(v, bool) or is_blank(v):
        return None
    try:
        f = float(str(v).strip())
    except ValueError:
        return None
    return int(f) if f.is_integer() else None


def load_grids(path: str) -> Dict[str, List[List[Any]]]:
    """All sheets as rectangular lists of rows (cell values, formulas evaluated)."""
    wb = openpyxl.load_workbook(path, data_only=True)
    grids = {}
    for ws in wb.worksheets:
        rows = [list(r) for r in ws.iter_rows(values_only=True)]
        width = max((len(r) for r in rows), default=0)
        grids[ws.title] = [r + [None] * (width - len(r)) for r in rows]
    return grids


def nearest_name_above(grid, row: int) -> Optional[str]:
    """Value next to the closest 'Name' key at or above `row` (Spark block title)."""
    for r in range(min(row, len(grid) - 1), -1, -1):
        if str(grid[r][0]).strip() == "Name" and len(grid[r]) > 1 and not is_blank(grid[r][1]):
            return str(grid[r][1]).strip()
    return None


def parse_conditions(grid, rect: Rect) -> Tuple[Dict[str, Any], int]:
    """First non-empty cell of a row = key, last non-empty cell = value."""
    r0, r1, c0, c1 = rect
    out: Dict[str, Any] = {}
    skipped = 0
    for r in range(r0, r1 + 1):
        cells = [grid[r][c] for c in range(c0, c1 + 1) if not is_blank(grid[r][c])]
        if len(cells) < 2:
            if cells:
                skipped += 1
            continue
        key = str(cells[0]).strip()
        base, n = key, 2
        while key in out:  # duplicate keys, e.g. several "Name"
            key = f"{base} ({n})"
            n += 1
        out[key] = jsonable(cells[-1])
    return out, skipped


def parse_plate_table(grid, rect: Rect) -> Dict[str, Any]:
    """Plate table: column numbers in the first row, row letters in the first column."""
    r0, r1, c0, c1 = rect

    def number_cols(r):
        cols = {c: as_int(grid[r][c]) for c in range(c0 + 1, c1 + 1)}
        return {c: n for c, n in cols.items() if n is not None}

    header = None
    for r in range(r0, r1 + 1):
        if str(grid[r][c0]).strip() == "<>":
            header = r
            break
    if header is None:  # fallback: first row of consecutive integers
        for r in range(r0, r1 + 1):
            ns = list(number_cols(r).values())
            if len(ns) >= 2 and all(b == a + 1 for a, b in zip(ns, ns[1:])):
                header = r
                break
    if header is None:
        raise ValueError(
            "No header row (<> / 1 2 3 ...) found. Select the table including its "
            "first row (column numbers) and first column (row letters)."
        )
    cols = number_cols(header)
    out: Dict[str, Any] = {}
    for r in range(header + 1, r1 + 1):
        lab = str(grid[r][c0]).strip().upper()
        if len(lab) != 1 or lab not in ROW_LETTERS:
            continue
        for c, n in cols.items():
            v = grid[r][c]
            if is_blank(v):
                continue
            out[f"{lab}{n}"] = numeric_or_text(v)
    if not out:
        raise ValueError("The table contains no values.")
    return out


def parse_kinetic_table(grid, rect: Rect) -> Dict[str, Any]:
    """Kinetic table: header with well coordinates, one row per time point."""
    r0, r1, c0, c1 = rect
    header = None
    for r in range(r0, r1 + 1):
        if any(WELL_RE.match(str(grid[r][c]).strip().upper()) for c in range(c0, c1 + 1)):
            header = r
            break
    if header is None:
        raise ValueError(
            "No header row with well coordinates (A1, E6, ...) found. Include the "
            "header row in the selection."
        )
    well_cols: Dict[str, int] = {}
    axis_cols: Dict[str, int] = {}
    labels: Dict[str, str] = {}
    for c in range(c0, c1 + 1):
        h = str(grid[header][c]).strip()
        m = WELL_RE.match(h.upper())
        if m:
            well_cols[f"{m.group(1)}{int(m.group(2))}"] = c
            continue
        low = h.lower()
        for axis, token in (("cycle", "cycle"), ("time", "time"), ("temperature", "temp")):
            if token in low and axis not in axis_cols:
                axis_cols[axis] = c
                labels[axis] = h
    rows = []
    for r in range(header + 1, r1 + 1):
        if all(is_blank(grid[r][c]) for c in well_cols.values()):
            continue
        rows.append(r)
    if not rows:
        raise ValueError("No data rows under the header.")
    axes = {a: [jsonable(grid[r][c]) for r in rows] for a, c in axis_cols.items()}
    series: Dict[str, List[Any]] = {}
    for well, c in well_cols.items():
        vals = [None if is_blank(grid[r][c]) else numeric_or_text(grid[r][c]) for r in rows]
        if any(v is not None for v in vals):
            series[well] = vals
    return {"axes": axes, "labels": labels, "series": series}


def apply_titles(titles_rows, titles_cols, row_first: bool, sep: str, row: str, col: int) -> str:
    """Name for a well from the row/column titles (empty titles are skipped)."""
    rt = titles_rows.get(row, "").strip()
    ct = titles_cols.get(col, "").strip()
    parts = [rt, ct] if row_first else [ct, rt]
    return sep.join(p for p in parts if p)


def split_well(well: str) -> Tuple[str, int]:
    return well[0], int(well[1:])


def well_sort_key(well: str):
    r, c = split_well(well)
    return (r, c)


# --------------------------------------------------------------------------- #
# Data model
# --------------------------------------------------------------------------- #
@dataclass
class Entry:
    kind: str                    # conditions | plate | kinetic
    label: str                   # block label or observable name
    rect: Rect
    payload: Any
    description: str = ""
    conditions: str = ""         # linked conditions block (plate / kinetic)


def build_json(source: str, sheet: str, entries: List[Entry], names: Dict[str, str]) -> Dict[str, Any]:
    conditions = {e.label: e.payload for e in entries if e.kind == "conditions"}
    wells: Dict[str, Dict[str, Any]] = {}

    def well(w):
        return wells.setdefault(w, {"name": names.get(w, ""), "initial": {}, "kinetics": {}})

    for e in entries:
        if e.kind == "plate":
            for w, v in e.payload.items():
                well(w)["initial"][e.label] = {
                    "value": v, "conditions": e.conditions, "description": e.description}
        elif e.kind == "kinetic":
            ax, lb = e.payload["axes"], e.payload["labels"]
            for w, vals in e.payload["series"].items():
                well(w)["kinetics"][e.label] = {
                    "time": ax.get("time"), "time_label": lb.get("time"),
                    "temperature": ax.get("temperature"),
                    "temperature_label": lb.get("temperature"),
                    "cycle": ax.get("cycle"),
                    "values": vals, "conditions": e.conditions, "description": e.description}
    for w, n in names.items():  # named wells without data still recorded
        if n:
            well(w)
    return {
        "source_file": os.path.basename(source),
        "sheet": sheet,
        "extracted_at": datetime.datetime.now().isoformat(timespec="seconds"),
        "conditions": conditions,
        "wells": {w: wells[w] for w in sorted(wells, key=well_sort_key)},
    }


def dump_json(data: Dict[str, Any], path: str) -> None:
    """Indented JSON, but number lists on a single line (time series stay readable)."""
    s = json.dumps(data, indent=2, ensure_ascii=False)
    s = re.sub(
        r'\[\s*([^\[\]{}"]*?)\s*\]',
        lambda m: "[" + re.sub(r"\s+", " ", m.group(1)) + "]",
        s,
    )
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(s + "\n")


def reference_wells(entries: List[Entry]) -> Tuple[set, str]:
    """Wells highlighted in the plate dialog: first 96-well table, else first kinetic."""
    for kind in ("plate", "kinetic"):
        for e in entries:
            if e.kind == kind:
                ws = set(e.payload if kind == "plate" else e.payload["series"])
                return ws, e.label
    return set(), ""


# --------------------------------------------------------------------------- #
# GUI
# --------------------------------------------------------------------------- #
class MetaDialog(QtWidgets.QDialog):
    """Name / description / conditions link of a new extraction."""

    def __init__(self, parent, title, name, cond_labels, default_cond, ask_link=True, summary=""):
        super().__init__(parent)
        self.setWindowTitle(title)
        form = QtWidgets.QFormLayout(self)
        if summary:
            form.addRow(QtWidgets.QLabel(summary))
        self.name = QtWidgets.QLineEdit(name)
        self.desc = QtWidgets.QLineEdit()
        form.addRow("Name (observable):" if ask_link else "Block label:", self.name)
        self.cond = QtWidgets.QComboBox()
        if ask_link:
            self.desc.setPlaceholderText("e.g. absorbance 405 nm, fluorescence mCherry (optional)")
            form.addRow("Description:", self.desc)
            self.cond.addItem("(none)", "")
            for lab in cond_labels:
                self.cond.addItem(lab, lab)
            i = self.cond.findData(default_cond)
            self.cond.setCurrentIndex(max(i, 0))
            form.addRow("Conditions block:", self.cond)
        bb = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        form.addRow(bb)

    def values(self):
        return self.name.text().strip(), self.desc.text().strip(), self.cond.currentData() or ""


class SheetWindow(QtWidgets.QMainWindow):
    def __init__(self, path: str, grids: Dict[str, List[List[Any]]]):
        super().__init__()
        self.path = path
        self.grids = grids
        self.sheet = next(iter(grids))
        self.entries: List[Entry] = []
        self.names: Dict[str, str] = {}
        self.setWindowTitle(f"Plate assay extractor - {os.path.basename(path)}")
        self.resize(1400, 850)

        central = QtWidgets.QWidget()
        self.setCentralWidget(central)
        lay = QtWidgets.QHBoxLayout(central)

        self.table = QtWidgets.QTableWidget()
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.ContiguousSelection)
        lay.addWidget(self.table, 1)

        side = QtWidgets.QVBoxLayout()
        lay.addLayout(side)
        side.addWidget(QtWidgets.QLabel("Sheet:"))
        self.sheet_box = QtWidgets.QComboBox()
        self.sheet_box.addItems(list(grids))
        self.sheet_box.currentTextChanged.connect(self.change_sheet)
        side.addWidget(self.sheet_box)
        side.addWidget(QtWidgets.QLabel("Select cells, then:"))
        for kind, text in (("conditions", "Add conditions (key / value)"),
                           ("plate", "Add 96-well table (initial values)"),
                           ("kinetic", "Add kinetic table (time series)")):
            b = QtWidgets.QPushButton(text)
            b.setStyleSheet(f"background:{KIND_COLORS[kind]}; color:black;")
            b.clicked.connect(lambda _=False, k=kind: self.add_entry(k))
            side.addWidget(b)
        side.addWidget(QtWidgets.QLabel("Extractions (double-click to rename):"))
        self.listw = QtWidgets.QListWidget()
        self.listw.itemDoubleClicked.connect(self.rename_entry)
        side.addWidget(self.listw, 1)
        rm = QtWidgets.QPushButton("Remove selected extraction")
        rm.clicked.connect(self.remove_entry)
        side.addWidget(rm)
        self.status = QtWidgets.QLabel("")
        self.status.setWordWrap(True)
        side.addWidget(self.status)
        nxt = QtWidgets.QPushButton("Next: name the wells and save  >")
        nxt.setStyleSheet("font-weight:bold;")
        nxt.clicked.connect(self.finish)
        side.addWidget(nxt)
        side.itemAt(0).widget().setMinimumWidth(320)
        self.fill_table()

    # -- sheet display ------------------------------------------------------ #
    @property
    def grid(self):
        return self.grids[self.sheet]

    def change_sheet(self, name):
        if self.entries and name != self.sheet:
            QtWidgets.QMessageBox.information(
                self, "Sheet", "Extractions already made refer to the previous sheet; "
                "they are kept, but cell colours only show for the current one.")
        self.sheet = name
        self.fill_table()

    def fill_table(self):
        g = self.grid
        nr, nc = len(g), (len(g[0]) if g else 0)
        self.table.clear()
        self.table.setRowCount(nr)
        self.table.setColumnCount(nc)
        self.table.setHorizontalHeaderLabels([col_letter(c) for c in range(nc)])
        self.table.setVerticalHeaderLabels([str(r + 1) for r in range(nr)])
        self.table.setUpdatesEnabled(False)
        flags = QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsSelectable
        for r in range(nr):
            for c in range(nc):
                v = g[r][c]
                if not is_blank(v):
                    it = QtWidgets.QTableWidgetItem(str(v))
                    it.setFlags(flags)
                    self.table.setItem(r, c, it)
        for c in range(nc):
            self.table.setColumnWidth(c, 75)
        self.table.setColumnWidth(0, 210)
        self.table.setUpdatesEnabled(True)
        self.recolor()

    def recolor(self):
        nr, nc = self.table.rowCount(), self.table.columnCount()
        for r in range(nr):
            for c in range(nc):
                it = self.table.item(r, c)
                if it is not None:
                    it.setBackground(QtGui.QBrush())
        for e in self.entries:
            color = QtGui.QColor(KIND_COLORS[e.kind])
            r0, r1, c0, c1 = e.rect
            for r in range(r0, min(r1, nr - 1) + 1):
                for c in range(c0, min(c1, nc - 1) + 1):
                    it = self.table.item(r, c)
                    if it is None:
                        it = QtWidgets.QTableWidgetItem("")
                        it.setFlags(QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsSelectable)
                        self.table.setItem(r, c, it)
                    it.setBackground(QtGui.QBrush(color))
                    it.setForeground(QtGui.QBrush(QtGui.QColor("black")))
        self.listw.clear()
        for e in self.entries:
            if e.kind == "conditions":
                extra = f"{len(e.payload)} keys"
            elif e.kind == "plate":
                extra = f"{len(e.payload)} wells"
            else:
                n = len(next(iter(e.payload["series"].values()), []))
                extra = f"{len(e.payload['series'])} wells x {n} points"
            link = f" -> {e.conditions}" if e.conditions else ""
            self.listw.addItem(
                f"[{KIND_LABELS[e.kind]}] {e.label}  ({rect_name(e.rect)}, {extra}){link}")

    # -- extractions -------------------------------------------------------- #
    def selected_rect(self) -> Optional[Rect]:
        rngs = self.table.selectedRanges()
        if not rngs:
            QtWidgets.QMessageBox.warning(self, "Selection", "Select a range of cells first.")
            return None
        return (min(r.topRow() for r in rngs), max(r.bottomRow() for r in rngs),
                min(r.leftColumn() for r in rngs), max(r.rightColumn() for r in rngs))

    def add_entry(self, kind: str):
        rect = self.selected_rect()
        if rect is None:
            return
        try:
            skipped = 0
            if kind == "conditions":
                payload, skipped = parse_conditions(self.grid, rect)
                if not payload:
                    raise ValueError("No row with at least two non-empty cells in the selection.")
            elif kind == "plate":
                payload = parse_plate_table(self.grid, rect)
            else:
                payload = parse_kinetic_table(self.grid, rect)
        except ValueError as exc:
            QtWidgets.QMessageBox.warning(self, "Cannot parse selection", str(exc))
            return

        cond_labels = [e.label for e in self.entries if e.kind == "conditions"]
        if kind == "conditions":
            default = str(payload.get("Name", "")) or f"conditions_{len(cond_labels) + 1}"
            preview = "\n".join(f"{k}: {v}" for k, v in list(payload.items())[:8])
            dlg = MetaDialog(self, "Conditions block", default, cond_labels, "", ask_link=False,
                             summary=f"{len(payload)} key/value pairs:\n{preview}"
                                     + ("\n..." if len(payload) > 8 else ""))
        else:
            default = nearest_name_above(self.grid, rect[0]) or ""
            if kind == "plate":
                summary = f"96-well table: {len(payload)} wells with values"
            else:
                n = len(next(iter(payload["series"].values()), []))
                summary = (f"Kinetic table: {len(payload['series'])} wells x {n} points; "
                           f"axes found: {', '.join(payload['labels'].values()) or 'none'}")
            dlg = MetaDialog(self, "Observable", default, cond_labels,
                             default if default in cond_labels else "", summary=summary)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return
        name, desc, cond = dlg.values()
        if not name:
            QtWidgets.QMessageBox.warning(self, "Name", "A name is required.")
            return
        used = {e.label for e in self.entries if (e.kind == "conditions") == (kind == "conditions")}
        base, n = name, 2
        while name in used:
            name = f"{base}_{n}"
            n += 1
        self.entries.append(Entry(kind, name, rect, payload, desc, cond))
        self.status.setText(f"Added {KIND_LABELS[kind]} '{name}' ({rect_name(rect)})."
                            + (f" {skipped} single-cell row(s) ignored." if skipped else ""))
        self.table.clearSelection()
        self.recolor()

    def rename_entry(self, item):
        i = self.listw.row(item)
        e = self.entries[i]
        new, ok = QtWidgets.QInputDialog.getText(self, "Rename", "New name:", text=e.label)
        new = new.strip()
        if not ok or not new or new == e.label:
            return
        if e.kind == "conditions":  # keep links consistent
            for o in self.entries:
                if o.conditions == e.label:
                    o.conditions = new
        e.label = new
        self.recolor()

    def remove_entry(self):
        i = self.listw.currentRow()
        if i < 0:
            return
        e = self.entries.pop(i)
        if e.kind == "conditions":
            for o in self.entries:
                if o.conditions == e.label:
                    o.conditions = ""
        self.recolor()

    # -- finish ------------------------------------------------------------- #
    def finish(self):
        if not any(e.kind in ("plate", "kinetic") for e in self.entries):
            QtWidgets.QMessageBox.warning(
                self, "Nothing to export", "Add at least one 96-well or kinetic table.")
            return
        ref, ref_label = reference_wells(self.entries)
        all_wells = set(ref)
        for e in self.entries:
            if e.kind == "plate":
                all_wells |= set(e.payload)
            elif e.kind == "kinetic":
                all_wells |= set(e.payload["series"])
        dlg = PlateDialog(self, ref, all_wells, ref_label, self.names)
        if dlg.exec_() != QtWidgets.QDialog.Accepted:
            return
        self.names = dlg.names()
        default = os.path.splitext(self.path)[0] + ".json"
        out, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save JSON", default, "JSON (*.json)")
        if not out:
            return
        if not out.lower().endswith(".json"):
            out += ".json"
        data = build_json(self.path, self.sheet, self.entries, self.names)
        dump_json(data, out)
        QtWidgets.QMessageBox.information(
            self, "Saved", f"{len(data['wells'])} wells, {len(data['conditions'])} conditions "
                           f"block(s) written to\n{out}")


class PlateDialog(QtWidgets.QDialog):
    """8x12 plate: highlighted wells hold data; name them individually or via titles."""

    def __init__(self, parent, ref_wells, all_wells, ref_label, names):
        super().__init__(parent)
        self.setWindowTitle("Name the wells")
        self.ref = ref_wells
        self.manual: set = set()
        outer = QtWidgets.QVBoxLayout(self)
        outer.addWidget(QtWidgets.QLabel(
            f"Highlighted wells contain data in '{ref_label}'. Type a name in a well, or a "
            "title above a column / left of a row to fill the whole column / row."))

        opts = QtWidgets.QHBoxLayout()
        outer.addLayout(opts)
        opts.addWidget(QtWidgets.QLabel("When both are set:"))
        self.order = QtWidgets.QComboBox()
        self.order.addItems(["row name first, then column name",
                             "column name first, then row name"])
        opts.addWidget(self.order)
        opts.addWidget(QtWidgets.QLabel("Separator:"))
        self.sep = QtWidgets.QLineEdit(DEFAULT_SEPARATOR)
        self.sep.setMaximumWidth(80)
        opts.addWidget(self.sep)
        reapply = QtWidgets.QPushButton("Re-apply titles to all wells")
        reapply.setToolTip("Overwrite names you typed by hand in single wells.")
        reapply.clicked.connect(self.reapply)
        opts.addWidget(reapply)
        opts.addStretch(1)

        grid = QtWidgets.QGridLayout()
        outer.addLayout(grid)
        grid.addWidget(QtWidgets.QLabel("row title \\ column title"), 1, 0, 1, 2)
        self.col_edits: Dict[int, QtWidgets.QLineEdit] = {}
        self.row_edits: Dict[str, QtWidgets.QLineEdit] = {}
        self.cells: Dict[str, QtWidgets.QLineEdit] = {}
        for c in range(1, N_COLS + 1):
            lab = QtWidgets.QLabel(str(c))
            lab.setAlignment(QtCore.Qt.AlignCenter)
            grid.addWidget(lab, 0, c + 1)
            e = QtWidgets.QLineEdit()
            e.setPlaceholderText("col")
            e.setMinimumWidth(80)
            e.textChanged.connect(self.propagate)
            self.col_edits[c] = e
            grid.addWidget(e, 1, c + 1)
        for i, r in enumerate(ROW_LETTERS):
            e = QtWidgets.QLineEdit()
            e.setPlaceholderText("row")
            e.setMinimumWidth(100)
            e.textChanged.connect(self.propagate)
            self.row_edits[r] = e
            grid.addWidget(e, i + 2, 0)
            lab = QtWidgets.QLabel(r)
            lab.setAlignment(QtCore.Qt.AlignCenter)
            grid.addWidget(lab, i + 2, 1)
            for c in range(1, N_COLS + 1):
                w = f"{r}{c}"
                cell = QtWidgets.QLineEdit()
                cell.setMinimumWidth(80)
                if w in ref_wells:
                    cell.setStyleSheet("background:#ffd966; color:black;")
                    cell.setText(names.get(w, ""))
                    cell.textEdited.connect(lambda _t, w=w: self.manual.add(w))
                elif w in all_wells:  # data only in other tables
                    cell.setStyleSheet("background:#fff2cc; color:black;")
                    cell.setText(names.get(w, ""))
                    cell.textEdited.connect(lambda _t, w=w: self.manual.add(w))
                else:
                    cell.setEnabled(False)
                self.cells[w] = cell
                grid.addWidget(cell, i + 2, c + 1)
        self.order.currentIndexChanged.connect(self.propagate)
        self.sep.textChanged.connect(self.propagate)

        bb = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        outer.addWidget(bb)

    def compute(self, w: str) -> str:
        r, c = split_well(w)
        return apply_titles(
            {k: e.text() for k, e in self.row_edits.items()},
            {k: e.text() for k, e in self.col_edits.items()},
            self.order.currentIndex() == 0, self.sep.text(), r, c)

    def propagate(self, *_):
        """Fill wells from the titles, leaving hand-typed names alone."""
        for w, cell in self.cells.items():
            if cell.isEnabled() and w not in self.manual:
                cell.setText(self.compute(w))

    def reapply(self):
        self.manual.clear()
        self.propagate()

    def names(self) -> Dict[str, str]:
        return {w: c.text().strip() for w, c in self.cells.items()
                if c.isEnabled() and c.text().strip()}


def main(argv):
    app = QtWidgets.QApplication(argv)
    path = argv[1] if len(argv) > 1 else ""
    if not path:
        start = os.path.expanduser("~/Documents/phd/data/raw/plate_assay")
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            None, "Choose the Excel file of the assay",
            start if os.path.isdir(start) else os.getcwd(),
            "Excel (*.xlsx *.xlsm);;All files (*)")
    if not path:
        return 0
    try:
        grids = load_grids(path)
    except Exception as exc:  # unreadable file
        QtWidgets.QMessageBox.critical(None, "Cannot open file", str(exc))
        return 1
    win = SheetWindow(path, grids)
    win.show()
    return app.exec_()


if __name__ == "__main__":
    sys.exit(main(sys.argv))
