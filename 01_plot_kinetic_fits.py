"""Step 1: linear fit of the selected interval of each well (initial slope of the trace).

The input JSON must contain the intervals (see scripts/select_intervals.py). The slope and its error
are stored in d["wells"][well]["kinetics"]["activity"]["fit"] and written back to the JSON (same
file by default), and a PDF report shows each trace with its fit.

Usage:  python 01_plot_kinetic_fits.py INTERVALS.json [--output-json OUT.json] [--output-pdf results/kinetic_fits.pdf]
                                      [--n-points 50] [--ylim 0 1.2]
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import kinetics_tk as ktk

RESULTS_DIR = Path(__file__).resolve().parents[0] / "results"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data_filename", help="JSON file with the intervals (select_intervals.py output)")
    parser.add_argument("--output-json", default=None,
                        help="where to write the JSON with the fits (default: overwrite the input file)")
    parser.add_argument("--output-pdf", default=str(RESULTS_DIR / "kinetic_fits.pdf"), help="output PDF report")
    parser.add_argument("--n-points", type=int, default=50, help="number of first time points to plot (default 50)")
    parser.add_argument("--ylim", type=float, nargs=2, default=[0, 1.2], metavar=("YMIN", "YMAX"),
                        help="y axis limits in AU (default 0 1.2)")
    parser.add_argument("--variants", nargs="+", default=ktk.DEFAULT_VARIANTS,
                        help="variants to plot in the PDF, by plate name (default: the selected variants)")
    args = parser.parse_args()
    output_json = args.output_json or args.data_filename

    print(f"[1/4] Reading {args.data_filename}")
    d = ktk.load_json(args.data_filename)

    print("[2/4] Fitting a line on the interval of each well")
    fit_wells, slopes, slope_errs = ktk.fit_all_slopes(d)
    for well, slope, slope_err in zip(fit_wells, slopes, slope_errs):
        print(f"      {well:4s} {d['wells'][well]['name']:35s} slope = {slope:.3e} +- {slope_err:.1e} AU/s")
    print(f"      {len(fit_wells)} wells fitted, {len(d['wells']) - len(fit_wells)} without interval")
    if not fit_wells:
        raise SystemExit("No well has an interval: run scripts/select_intervals.py first.")

    print(f"[3/4] Writing the fit results to {output_json}")
    ktk.save_json(d, output_json)

    print(f"[4/4] Plotting the traces and fits -> {args.output_pdf}")
    ktk.plot_kinetics_pdf(d, args.output_pdf, n_points=args.n_points, ylim=args.ylim, variants=args.variants)
    print("Done.")


if __name__ == "__main__":
    main()
