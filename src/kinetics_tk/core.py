"""Core functions: models, JSON input/output and well bookkeeping."""

import re
import json

import numpy as np


def first_order_decay(t, a0, k):
    """Return a0 * exp(-k * t)."""
    return a0 * np.exp(-np.asarray(t, dtype=float) * k)


def line(t, slope, intercept):
    return slope * t + intercept


def michaelis_menten(s, vmax, km):
    return vmax * s / (km + s)


def load_json(data_filename):
    """Read the JSON file (plate_assay_extract.py / select_intervals.py output) into a dict d."""
    with open(data_filename) as f:
        d = json.load(f)
    return d


def save_json(d, data_filename):
    with open(data_filename, "w") as f:
        json.dump(d, f, indent=2)


def plate_wells(n_rows=8, n_cols=12):
    """Well names 'A1' ... 'H12' in plate order (row by row)."""
    return [chr(ord("A") + row_idx) + str(col_idx + 1) for row_idx in range(n_rows) for col_idx in range(n_cols)]


def get_activity(d, well):
    return d["wells"][well]["kinetics"]["activity"]


def row_of_variant(d, n_rows=8):
    """Map variant name -> plate row letter, from the well names 'variant vs substrate conc' of column 1."""
    return {d["wells"][chr(ord("A") + r) + "1"]["name"].split(" vs ")[0]: chr(ord("A") + r) for r in range(n_rows)}


# Variants analysed and plotted by default (plate names, in plotting order). The plate also holds other
# variants (e.g. TrS195A) and the mCherry control, which are left out of the plots.
DEFAULT_VARIANTS = ["Tr", "TrY228M", "TrS190G", "TrG226A"]


def variant_label(name):
    """Display name of a variant: 'Tr' -> 'WT', 'TrAxB' (e.g. 'TrY228M') -> 'AxB' ('Y228M'). Others unchanged."""
    if name == "Tr":
        return "WT"
    match = re.fullmatch(r"Tr([A-Z]\d+[A-Z])", name)
    return match.group(1) if match else name


def group_wells_by_variant(d, n_rows=8, n_cols=12):
    """Group wells by variant and substrate, parsing names like "TrS195A vs AAPR-pNA 500uM".

    Returns {variant: {substrate: [(concentration, well), ...]}} (plate order).
    """
    pages = {}
    for row_idx in range(n_rows):
        for col_idx in range(n_cols):
            well = chr(ord("A") + row_idx) + str(col_idx + 1)
            variant, rest = d["wells"][well]["name"].split(" vs ")
            substrate, conc = rest.rsplit(" ", 1)
            pages.setdefault(variant, {}).setdefault(substrate, []).append((conc, well))
    return pages


def parse_substrates(items):
    """['AAPR-pNA=1-6', ...] (1-based plate columns, inclusive) -> {'AAPR-pNA': range(0, 6), ...}"""
    substrate_columns = {}
    for item in items:
        name, cols = item.rsplit("=", 1)
        first, last = (int(c) for c in cols.split("-"))
        substrate_columns[name] = range(first - 1, last)
    return substrate_columns


def slope_label(slope, err, unit="AU/s"):
    """'(m ± e) × 10^n unit': value and error share the power of ten of the slope.

    Rounding rule: the error keeps 1 significant digit, or 2 if its first
    significant digit is 1; the value is rounded to the same decimal place.
    """
    n = int(np.floor(np.log10(abs(slope)))) if slope != 0 else 0
    slope, err = slope / 10**n, err / 10**n
    first_digit_pos = int(np.floor(np.log10(err)))                   # power of ten of the first significant digit
    first_digit = int(err / 10**first_digit_pos)
    decimals = -first_digit_pos + (1 if first_digit == 1 else 0)     # 2 sig. digits if it starts with 1
    err, slope = round(err, decimals), round(slope, decimals)
    d = max(decimals, 0)
    return rf"$({slope:.{d}f} \pm {err:.{d}f}) \times 10^{{{n}}}$ {unit}"
