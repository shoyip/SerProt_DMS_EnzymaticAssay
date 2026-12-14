"""Qt app to select a time interval on each well's kinetic trace.

Pick an input JSON and an output JSON, then for each well drag an interval on
the plot. The output is a copy of the input where every annotated well gets

    d["wells"][well]["kinetics"]["activity"]["interval"] = {
        "t_start", "t_end", "i_start", "i_end"   # i_* are indices into time/values
    }

If the output file already exists, its intervals are loaded so you can resume.

Usage:  python scripts/select_intervals.py
Needs:  PyQt5, matplotlib, numpy
"""

import copy
import json
import re
import sys
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from matplotlib.widgets import SpanSelector
from PyQt5 import QtCore, QtWidgets

DATA_DIR = Path(__file__).resolve().parents[1] / "data"


def well_sort_key(name):
    m = re.fullmatch(r"([A-Za-z]+)(\d+)", name)
    return (m.group(1), int(m.group(2))) if m else (name, 0)


class FilePage(QtWidgets.QDialog):
    """Dialog to choose input and output JSON files."""

    def __init__(self):
        super().__init__()
        self.setWindowTitle("Choose files")
        self.setMinimumWidth(650)
        self.in_edit, self.out_edit = QtWidgets.QLineEdit(), QtWidgets.QLineEdit()
        form = QtWidgets.QGridLayout(self)
        for row, (label, edit, slot) in enumerate(
            [("Input JSON", self.in_edit, self.pick_in),
             ("Output JSON", self.out_edit, self.pick_out)]
        ):
            btn = QtWidgets.QPushButton("Browse…")
            btn.clicked.connect(slot)
            form.addWidget(QtWidgets.QLabel(label), row, 0)
            form.addWidget(edit, row, 1)
            form.addWidget(btn, row, 2)
        buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.Ok | QtWidgets.QDialogButtonBox.Cancel
        )
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        form.addWidget(buttons, 2, 0, 1, 3)

    def pick_in(self):
        start = str(DATA_DIR / "raw") if (DATA_DIR / "raw").exists() else str(Path.home())
        f, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Input JSON", start, "JSON (*.json)")
        if f:
            self.in_edit.setText(f)
            if not self.out_edit.text():
                p = Path(f)
                self.out_edit.setText(str(p.with_name(p.stem + "_intervals.json")))

    def pick_out(self):
        f, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Output JSON", self.out_edit.text(), "JSON (*.json)"
        )
        if f:
            self.out_edit.setText(f if f.endswith(".json") else f + ".json")

    def accept(self):
        i, o = Path(self.in_edit.text()), Path(self.out_edit.text())
        if not i.is_file():
            QtWidgets.QMessageBox.warning(self, "Error", "Input file does not exist.")
        elif not self.out_edit.text() or o.resolve() == i.resolve():
            QtWidgets.QMessageBox.warning(self, "Error", "Choose an output file different from the input.")
        else:
            super().accept()


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self, in_path, out_path):
        super().__init__()
        self.out_path = Path(out_path)
        with open(in_path) as f:
            self.data = json.load(f)
        self.wells = sorted(self.data["wells"], key=well_sort_key)
        self.idx = 0
        self.span = None
        self.dirty = False

        # Resume from existing output.
        if self.out_path.exists():
            try:
                with open(self.out_path) as f:
                    prev = json.load(f)
                for w, wd in prev.get("wells", {}).items():
                    iv = wd.get("kinetics", {}).get("activity", {}).get("interval")
                    if iv and w in self.data["wells"]:
                        self.data["wells"][w]["kinetics"]["activity"]["interval"] = iv
            except (OSError, ValueError, KeyError):
                pass

        self.setWindowTitle("Interval selection")
        self.fig = Figure(figsize=(7, 5), tight_layout=True)
        self.ax = self.fig.add_subplot(111)
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)

        self.well_list = QtWidgets.QListWidget()
        self.well_list.setMaximumWidth(130)
        for w in self.wells:
            self.well_list.addItem(w)
        self.well_list.currentRowChanged.connect(self.goto)

        self.npoints = QtWidgets.QSpinBox()
        self.npoints.setRange(2, 100000)
        self.npoints.setValue(50)
        self.npoints.valueChanged.connect(self.draw)
        self.status = QtWidgets.QLabel()
        prev_b, next_b = QtWidgets.QPushButton("◀ Prev"), QtWidgets.QPushButton("Next ▶")
        clear_b, save_b = QtWidgets.QPushButton("Clear interval"), QtWidgets.QPushButton("Save")
        prev_b.clicked.connect(lambda: self.step(-1))
        next_b.clicked.connect(lambda: self.step(1))
        clear_b.clicked.connect(self.clear)
        save_b.clicked.connect(self.save)
        QtWidgets.QShortcut(QtCore.Qt.Key_Left, self, lambda: self.step(-1))
        QtWidgets.QShortcut(QtCore.Qt.Key_Right, self, lambda: self.step(1))

        bar = QtWidgets.QHBoxLayout()
        for wdg in (prev_b, next_b, QtWidgets.QLabel("Points shown:"), self.npoints, clear_b, save_b):
            bar.addWidget(wdg)
        bar.addStretch()
        right = QtWidgets.QVBoxLayout()
        right.addWidget(self.toolbar)
        right.addWidget(self.canvas, 1)
        right.addWidget(self.status)
        right.addLayout(bar)
        root = QtWidgets.QHBoxLayout()
        root.addWidget(self.well_list)
        root.addLayout(right, 1)
        container = QtWidgets.QWidget()
        container.setLayout(root)
        self.setCentralWidget(container)
        self.resize(1000, 650)

        self.well_list.setCurrentRow(0)

    # --- data helpers -----------------------------------------------------
    def act(self, well=None):
        return self.data["wells"][well or self.wells[self.idx]]["kinetics"]["activity"]

    def refresh_item(self, row):
        item = self.well_list.item(row)
        has = "interval" in self.act(self.wells[row])
        item.setText(self.wells[row] + (" ✓" if has else ""))

    # --- navigation -------------------------------------------------------
    def step(self, delta):
        r = self.idx + delta
        if 0 <= r < len(self.wells):
            self.well_list.setCurrentRow(r)

    def goto(self, row):
        if row >= 0:
            self.idx = row
            self.draw()

    # --- plotting ---------------------------------------------------------
    def draw(self):
        well = self.wells[self.idx]
        a = self.act()
        t = np.asarray(a["time"], dtype=float)
        y = np.asarray(a["values"], dtype=float)
        n = self.npoints.value()
        self.t, self.y = t[:n], y[:n]

        self.ax.clear()
        self.ax.plot(self.t, self.y, ".-")
        self.ax.set_xlabel("Time (s)")
        self.ax.set_ylabel("Absorbance at 405 nm (RFU)")
        name = self.data["wells"][well].get("name", "")
        self.ax.set_title(f"{well}  {name}")

        self.span = SpanSelector(
            self.ax, self.on_select, "horizontal", useblit=True, interactive=True,
            drag_from_anywhere=True, props=dict(alpha=0.25, facecolor="tab:orange"),
        )
        iv = a.get("interval")
        if iv and iv["i_end"] < len(self.t):
            self.span.extents = (iv["t_start"], iv["t_end"])
            self.ax.plot(self.t[iv["i_start"]:iv["i_end"] + 1],
                         self.y[iv["i_start"]:iv["i_end"] + 1], "o", color="tab:red")
        self.canvas.draw_idle()
        self.update_status()

    def update_status(self):
        iv = self.act().get("interval")
        done = sum("interval" in self.act(w) for w in self.wells)
        txt = "Drag on the plot to select an interval (edges are adjustable). "
        txt += f"Current: t = {iv['t_start']:g}–{iv['t_end']:g} s" if iv else "Current: none"
        self.status.setText(f"{txt}   |   {done}/{len(self.wells)} wells annotated"
                            + ("   |   unsaved changes" if self.dirty else ""))

    # --- selection --------------------------------------------------------
    def on_select(self, xmin, xmax):
        # Snap to the nearest data points.
        i0 = int(np.abs(self.t - xmin).argmin())
        i1 = int(np.abs(self.t - xmax).argmin())
        if i0 == i1:
            return  # a click, not a real interval
        i0, i1 = sorted((i0, i1))
        self.act()["interval"] = {
            "t_start": float(self.t[i0]), "t_end": float(self.t[i1]),
            "i_start": i0, "i_end": i1,
        }
        self.dirty = True
        self.refresh_item(self.idx)
        self.draw()

    def clear(self):
        if self.act().pop("interval", None) is not None:
            self.dirty = True
            self.refresh_item(self.idx)
        self.draw()

    # --- saving -----------------------------------------------------------
    def save(self):
        with open(self.out_path, "w") as f:
            json.dump(self.data, f, indent=2)
        self.dirty = False
        self.update_status()

    def closeEvent(self, e):
        if self.dirty:
            r = QtWidgets.QMessageBox.question(
                self, "Unsaved changes", "Save before quitting?",
                QtWidgets.QMessageBox.Save | QtWidgets.QMessageBox.Discard | QtWidgets.QMessageBox.Cancel,
            )
            if r == QtWidgets.QMessageBox.Cancel:
                e.ignore()
                return
            if r == QtWidgets.QMessageBox.Save:
                self.save()
        e.accept()

    def showEvent(self, e):
        super().showEvent(e)
        for r in range(len(self.wells)):
            self.refresh_item(r)


def main():
    app = QtWidgets.QApplication(sys.argv)
    dlg = FilePage()
    if dlg.exec_() != QtWidgets.QDialog.Accepted:
        return
    win = MainWindow(dlg.in_edit.text(), dlg.out_edit.text())
    win.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
