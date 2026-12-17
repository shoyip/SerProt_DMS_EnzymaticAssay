"""Step 2: Michaelis-Menten fits and catalytic efficiencies Vmax/Km of each variant on each substrate.

Rows are variants; each row holds the slopes on two substrates at the same concentrations (read from
the "fit" entries written by 01_plot_kinetic_fits.py). For each variant the script fits Vmax and Km
on each substrate and computes Vmax/Km. A PDF report shows the fits (one page per substrate, all variants in the same plot).
The ratio of the two substrates and the comparison between variants are done by
03_average_replicates.py.

Usage:  python 02_fit_michaelis_menten.py FITS.json [--concentrations 5 2 1 0.5 0.2 0.1]
            [--variants Tr TrY228M ...] [--substrates AAPR-pNA=1-6 AAPK-pNA=7-12]
            [--output-pdf results/michaelis_menten_fits.pdf]
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np

import kinetics_tk as ktk

RESULTS_DIR = Path(__file__).resolve().parents[0] / "results"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data_filename", help="JSON file with the slope fits (01_plot_kinetic_fits.py output)")
    parser.add_argument("--concentrations", type=float, nargs="+", default=[5, 2, 1, 0.5, 0.2, 0.1],
                        help="substrate concentrations in mM, in the order of the plate columns")
    parser.add_argument("--variants", nargs="+", default=["Tr", "TrY228M", "TrS190G", "TrG226A"],
                        help="variants to analyse, in plotting order")
    parser.add_argument("--substrates", nargs="+", default=["AAPR-pNA=1-6", "AAPK-pNA=7-12"],
                        metavar="NAME=FIRST-LAST", help="substrate name and its plate columns (1-based, inclusive)")
    parser.add_argument("--output-pdf", default=str(RESULTS_DIR / "michaelis_menten_fits.pdf"),
                        help="output PDF report of the Michaelis-Menten fits")
    args = parser.parse_args()

    concentrations = np.array(args.concentrations)  # mM, same order as the plate columns
    substrate_columns = ktk.parse_substrates(args.substrates)
    variants_to_plot = args.variants

    print(f"[1/4] Reading {args.data_filename}")
    d = ktk.load_json(args.data_filename)
    row_of_variant = ktk.row_of_variant(d)
    print("      variants (plate rows): " + ", ".join(f"{v} ({r})" for v, r in row_of_variant.items()))
    missing = [v for v in variants_to_plot if v not in row_of_variant]
    if missing:
        raise SystemExit(f"Unknown variants {missing}")
    if "fit" not in ktk.get_activity(d, row_of_variant[variants_to_plot[0]] + "1"):
        raise SystemExit("No slope fits in the JSON: run 01_plot_kinetic_fits.py first.")

    print(f"[2/4] Michaelis-Menten fit of each variant on {' and '.join(substrate_columns)} "
          f"(S = {', '.join(f'{c:g}' for c in concentrations)} mM)")
    for variant in variants_to_plot:
        for substrate, cols in substrate_columns.items():
            _, _, popt, pcov = ktk.fit_michaelis_menten(d, row_of_variant[variant], cols, concentrations)
            perr = np.sqrt(np.diag(pcov))
            print(f"      {variant:8s} {substrate:9s} Vmax = {popt[0]:.3e} +- {perr[0]:.1e} AU/s"
                  f"  Km = {popt[1]:.3g} +- {perr[1]:.2g} mM")
            if popt[1] < concentrations.min():
                print(f"      ! Km below the lowest concentration ({concentrations.min():g} mM): "
                      f"Vmax/Km is an extrapolation")

    print(f"[3/4] Plotting the fits -> {args.output_pdf}")
    ktk.plot_michaelis_menten_pdf(d, args.output_pdf, variants_to_plot, row_of_variant, substrate_columns,
                                  concentrations)

    print("[4/4] Catalytic efficiency Vmax/Km on each substrate")
    for variant in variants_to_plot:
        for substrate, cols in substrate_columns.items():
            eff, err = ktk.efficiency(d, row_of_variant[variant], cols, concentrations)
            print(f"      {variant:8s} (Vmax/Km) {substrate:9s} = {eff:.3g} +- {err:.2g}")
    print("Done.")


if __name__ == "__main__":
    main()
