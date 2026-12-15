"""Step 3: average the ratio of catalytic efficiencies over the replicates and compare the variants with Tr.

For each replicate JSON (with the "fit" entries written by 01_plot_kinetic_fits.py) and each variant:
  1. Michaelis-Menten fit on each substrate -> Vmax/Km and its error (Vmax-Km covariance included)
  2. ratio (Vmax/Km)_substrate1 / (Vmax/Km)_substrate2 and its error
The ratios of the replicates are then averaged with inverse-variance weights (w = 1/sigma^2), the error
on the average being 1/sqrt(sum w). Finally each variant's average is tested against the reference
variant's (z-test, H0: the two averages coincide, two-sided, level 1 - alpha).
A PDF shows the averaged ratios, labelled "Ratio over three replicates" in the legend.

Usage:  python 03_average_replicates.py REP1.json REP2.json REP3.json [--reference Tr] [--alpha 0.01]
            [--variants Tr TrY228M ...] [--concentrations 5 2 1 0.5 0.2 0.1]
            [--substrates AAPR-pNA=1-6 AAPK-pNA=7-12]
            [--output-pdf results/vmax_km_ratio_average.pdf]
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
    parser.add_argument("data_filenames", nargs="+", help="JSON files of the replicates (01_plot_kinetic_fits.py output)")
    parser.add_argument("--concentrations", type=float, nargs="+", default=[5, 2, 1, 0.5, 0.2, 0.1],
                        help="substrate concentrations in mM, in the order of the plate columns")
    parser.add_argument("--variants", nargs="+", default=["Tr", "TrY228M", "TrS190G", "TrG226A"],
                        help="variants to analyse, in plotting order")
    parser.add_argument("--reference", default="Tr", help="variant the others are compared with (default Tr)")
    parser.add_argument("--alpha", type=float, default=0.01, help="significance level (0.01 = 99%% confidence)")
    parser.add_argument("--substrates", nargs="+", default=["AAPR-pNA=1-6", "AAPK-pNA=7-12"],
                        metavar="NAME=FIRST-LAST",
                        help="substrate name and its plate columns (1-based, inclusive); the first one is the "
                             "numerator of the ratio, the second the denominator")
    parser.add_argument("--output-pdf", default=str(RESULTS_DIR / "vmax_km_ratio_average.pdf"),
                        help="output PDF report of the averaged ratios")
    args = parser.parse_args()

    concentrations = np.array(args.concentrations)  # mM, same order as the plate columns
    substrate_columns = ktk.parse_substrates(args.substrates)
    if len(substrate_columns) != 2:
        raise SystemExit("--substrates needs exactly two substrates (numerator, denominator)")
    sub_num, sub_den = substrate_columns
    variants_to_plot = args.variants
    if args.reference not in variants_to_plot:
        raise SystemExit(f"Reference {args.reference!r} not in --variants")

    print(f"[1/4] Ratio {sub_num} / {sub_den} of (Vmax/Km) in each of the {len(args.data_filenames)} replicates")
    replicates = []  # one (ratios, ratio_errors) per replicate
    for data_filename in args.data_filenames:
        d = ktk.load_json(data_filename)
        row_of_variant = ktk.row_of_variant(d)
        missing = [v for v in variants_to_plot if v not in row_of_variant]
        if missing:
            raise SystemExit(f"Unknown variants {missing} in {data_filename}")
        if "fit" not in ktk.get_activity(d, row_of_variant[variants_to_plot[0]] + "1"):
            raise SystemExit(f"No slope fits in {data_filename}: run 01_plot_kinetic_fits.py first.")
        print(f"      {data_filename}")
        ratios, ratio_errors = [], []
        for variant in variants_to_plot:
            eff_r, err_r = ktk.efficiency(d, row_of_variant[variant], substrate_columns[sub_num], concentrations)
            eff_k, err_k = ktk.efficiency(d, row_of_variant[variant], substrate_columns[sub_den], concentrations)
            ratio, ratio_err = ktk.efficiency_ratio(eff_r, err_r, eff_k, err_k)
            ratios.append(ratio)
            ratio_errors.append(ratio_err)
            print(f"        {variant:8s} (Vmax/Km) {sub_num} = {eff_r:.3g} +- {err_r:.2g}  {sub_den} = {eff_k:.3g} "
                  f"+- {err_k:.2g}  ratio = {ratio:.3g} +- {ratio_err:.2g}")
        replicates.append((ratios, ratio_errors))

    print("[2/4] Weighted average of the replicates (w = 1/sigma^2)")
    ratios, ratio_errors = [], []
    for i, variant in enumerate(variants_to_plot):
        mean, error = ktk.weighted_average([r[0][i] for r in replicates], [r[1][i] for r in replicates])
        ratios.append(mean)
        ratio_errors.append(error)
        print(f"      {variant:8s} ratio = {mean:.3g} +- {error:.2g}")

    print(f"[3/4] Compatibility of each averaged ratio with {args.reference} (z-test, H0: the two averages coincide)")
    ref = variants_to_plot.index(args.reference)
    z_crit, results = ktk.compatibility_test(variants_to_plot, ratios, ratio_errors, args.reference, args.alpha)
    print(f"      {args.reference} ratio = {ratios[ref]:.3g} +- {ratio_errors[ref]:.2g};  "
          f"H0 rejected if |z| > {z_crit:.3f} (alpha = {args.alpha:g})")
    for variant, z, p_value, different in results:
        ratio, err = ratios[variants_to_plot.index(variant)], ratio_errors[variants_to_plot.index(variant)]
        verdict = (f"DIFFERENT from {args.reference} (reject H0)" if different
                   else f"compatible with {args.reference} (H0 not rejected)")
        print(f"      {variant:8s} ratio = {ratio:6.3g} +- {err:<5.2g} z = {z:+6.2f}  p = {p_value:.2g}  -> {verdict}")

    print(f"[4/4] Plotting the averaged ratios with significance brackets -> {args.output_pdf}")
    ktk.plot_ratio_pdf(args.output_pdf, variants_to_plot, ratios, ratio_errors, n_replicates=len(replicates),
                       reference=args.reference, p_values={v: p for v, _, p, _ in results})
    print("Done.")


if __name__ == "__main__":
    main()
