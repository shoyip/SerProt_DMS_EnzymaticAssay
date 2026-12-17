"""Step 4: mCherry level (expression/loading control) of the selected variants, one bar per replicate.

The mCherry fluorescence ("mCherry_init", measured before the kinetics) is read from every well of each variant
in each replicate JSON. Per replicate and variant, the bar is the mean over the variant's wells (all substrates and
concentrations) and the error bar is the standard deviation over these wells; the individual wells are overlaid as
open circles. The bars of the variants are grouped per replicate (colored with the Octave palette).

Usage:  python 04_plot_mcherry_levels.py [REP1.json REP2.json REP3.json] [--variants Tr TrY228M ...]
            [--output-pdf results/mcherry_levels.pdf]
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages

import kinetics_tk as ktk

ROOT = Path(__file__).resolve().parents[0]
DEFAULT_FILES = [str(ROOT / "data" / "interim" / f"Replicate{n}_updated.json") for n in (1, 2, 3)]
LABELS = {"Tr": "WT", "TrY228M": "Y228M", "TrS190G": "S190G", "TrG226A": "G226A"}  # tick labels
OCTAVE_COLORS = [(0, 0.4470, 0.7410), (0.8500, 0.3250, 0.0980), (0.9290, 0.6940, 0.1250), (0.4940, 0.1840, 0.5560),
                 (0.4660, 0.6740, 0.1880), (0.3010, 0.7450, 0.9330), (0.6350, 0.0780, 0.1840)]  # Octave default colororder, one per variant


def mcherry_values(d, variant, n_rows=8, n_cols=12):
    """mCherry_init of all the wells of a variant."""
    row = ktk.row_of_variant(d)[variant]
    return np.array([d["wells"][f"{row}{c}"]["initial"]["mCherry_init"]["value"] for c in range(1, n_cols + 1)], dtype=float)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data_filenames", nargs="*", default=DEFAULT_FILES, help="JSON files of the replicates")
    parser.add_argument("--variants", nargs="+", default=["Tr", "TrY228M", "TrS190G", "TrG226A"],
                        help="variants to plot, in plotting order")
    parser.add_argument("--output-pdf", default=str(ROOT / "results" / "mcherry_levels.pdf"),
                        help="output PDF of the mCherry levels")
    args = parser.parse_args()

    n_rep, n_var = len(args.data_filenames), len(args.variants)
    means = np.zeros((n_rep, n_var))
    stds = np.zeros((n_rep, n_var))
    wells = []  # wells[rep][variant] = array of the individual well values
    for r, filename in enumerate(args.data_filenames):
        d = ktk.load_json(filename)
        missing = [v for v in args.variants if v not in ktk.row_of_variant(d)]
        if missing:
            raise SystemExit(f"Unknown variants {missing} in {filename}")
        wells.append([mcherry_values(d, v) for v in args.variants])
        for i, values in enumerate(wells[r]):
            means[r, i], stds[r, i] = values.mean(), values.std(ddof=1)
            print(f"      replicate {r + 1}  {args.variants[i]:8s} mCherry = {means[r, i]:.0f} +- {stds[r, i]:.0f} (n = {len(values)})")

    width = 0.8 / n_var
    with plt.rc_context({**ktk.style, "pdf.fonttype": 42}), PdfPages(args.output_pdf) as pdf:
        fig, ax = plt.subplots(figsize=(6, 4.5))
        for i, v in enumerate(args.variants):
            x = np.arange(n_rep) + (i - (n_var - 1) / 2) * width
            ax.bar(x, means[:, i], width, yerr=stds[:, i], capsize=3, color=OCTAVE_COLORS[i % len(OCTAVE_COLORS)],
                   edgecolor="black", linewidth=0.8, label=LABELS.get(v, v))
            for xi, r in zip(x, range(n_rep)):
                values = wells[r][i]
                ax.plot(np.full(len(values), xi), values, "o", color="black", markerfacecolor="none",
                        markersize=2.5, markeredgewidth=0.5)
        ax.set_xticks(range(n_rep))
        ax.set_xticklabels([f"Replicate {r + 1}" for r in range(n_rep)], rotation=45, ha="right")
        ax.set_ylabel("mCherry (RFU)")
        ax.set_ylim(bottom=0)
        ax.set_yticks([0, 400, 800])
        ax.legend(frameon=False, fontsize=10, loc="upper left", bbox_to_anchor=(0, 1.12), ncol=n_var)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)
    print(f"Done -> {args.output_pdf}")


if __name__ == "__main__":
    main()
