#!/usr/bin/env python3
"""Self-contained analysis of the replicates WITHOUT the highest substrate concentration (5 mM by default).

Same analysis as 01_plot_kinetic_fits.py + 02_fit_michaelis_menten.py + 03_average_replicates.py, in one file that
does not need the kinetics_tk module (only numpy, scipy, matplotlib):

  1. For each replicate JSON (select_intervals.py output) fit a line on the selected interval of each well
     (in memory: the JSON files are NOT modified) -> slope and slope error.
  2. Michaelis-Menten fit of each variant on each substrate, leaving out the excluded concentration(s)
     -> Vmax, Km, Vmax/Km (Vmax-Km covariance included in its error). PDF: one page per variant,
     the excluded points are drawn as gray crosses and not fitted.
  3. Ratio (Vmax/Km)_substrate1 / (Vmax/Km)_substrate2 of each variant in each replicate.
  4. Inverse-variance weighted average of the ratios over the replicates (w = 1/sigma^2, error 1/sqrt(sum w)).
  5. z-test of each variant's average against the reference variant (H0: the two averages coincide,
     two-sided, level 1 - alpha).

Everything is written to ONE PDF report: the Michaelis-Menten fits (one page per variant and replicate),
the plot of the averaged ratios, and a summary table.

Usage:  python 03a_average_replicates_without_5mM.py REP1.json REP2.json REP3.json
            [--exclude 5] [--reference Tr] [--alpha 0.01] [--variants Tr TrY228M ...]
            [--concentrations 5 2 1 0.5 0.2 0.1] [--substrates AAPR-pNA=1-6 AAPK-pNA=7-12]
            [--output-pdf results/analysis_no5mM.pdf]
"""

import argparse
import json
import logging
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from scipy.optimize import curve_fit
from scipy.stats import norm

import kinetics_tk as ktk

RESULTS_DIR = Path(__file__).resolve().parents[0] / "results"

# fontTools warns about the 'created'/'modified' timestamps of the cmr10 font when embedding it in a PDF (harmless)
logging.getLogger("fontTools.ttLib.tables._h_e_a_d").setLevel(logging.ERROR)

style = {
    "font.family": "serif",
    "font.serif": ["cmr10"],              # Computer Modern (ships with matplotlib)
    "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True,  # cmr10 lacks the unicode minus glyph
    "font.size": 15,
    "axes.spines.top": False,
    "axes.spines.right": False,
}
text_box = dict(facecolor="white", alpha=0.6, edgecolor="none", pad=1.5)


# ----------------------------------------------------------------------------- models and helpers
def line(t, slope, intercept):
    return slope * t + intercept


def michaelis_menten(s, vmax, km):
    return vmax * s / (km + s)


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


def parse_substrates(items):
    """['AAPR-pNA=1-6', ...] (1-based plate columns, inclusive) -> {'AAPR-pNA': range(0, 6), ...}"""
    substrate_columns = {}
    for item in items:
        name, cols = item.rsplit("=", 1)
        first, last = (int(c) for c in cols.split("-"))
        substrate_columns[name] = range(first - 1, last)
    return substrate_columns


def row_of_variant(d, n_rows=8):
    """Map variant name -> plate row letter, from the well names 'variant vs substrate conc' of column 1."""
    return {d["wells"][chr(ord("A") + r) + "1"]["name"].split(" vs ")[0]: chr(ord("A") + r) for r in range(n_rows)}


# ----------------------------------------------------------------------------- analysis
def fit_slope(act):
    """Linear fit of the selected interval of one trace: (slope, slope_error), or None without interval."""
    iv = act.get("interval")
    if iv is None:
        return None
    x = np.asarray(act["time"], dtype=float)
    y = np.asarray(act["values"], dtype=float)
    i0, i1 = iv["i_start"], iv["i_end"] + 1  # i_end is inclusive
    popt, pcov = curve_fit(line, x[i0:i1], y[i0:i1])
    return popt[0], np.sqrt(pcov[0, 0])


def get_slopes(d, row_label, cols):
    """Slopes and slope errors of the wells of one row segment (cols are 0-based column indices)."""
    fits = [fit_slope(d["wells"][row_label + str(c + 1)]["kinetics"]["activity"]) for c in cols]
    if any(f is None for f in fits):
        raise SystemExit(f"Row {row_label}: a well has no interval, run scripts/select_intervals.py first.")
    return np.array([f[0] for f in fits]), np.array([f[1] for f in fits])


def fit_michaelis_menten(d, row_label, cols, concentrations, keep):
    """Michaelis-Menten fit of one row segment using only the points where keep is True.

    sigma = slope errors, absolute_sigma=False: they only act as relative weights.
    curve_fit minimises chi2 = sum(((v_i - model(S_i)) / sigma_i)^2) and returns
    pcov = (J^T W J)^-1 * chi2 / (N - 2), with W = 1/sigma^2,
    i.e. the covariance is rescaled by the actual scatter of the points around the curve.
    Returns slopes, slope_errors (all points), popt, pcov (fit on the kept points).
    """
    slopes, slope_errors = get_slopes(d, row_label, cols)
    s, v, e = concentrations[keep], slopes[keep], slope_errors[keep]
    popt, pcov = curve_fit(michaelis_menten, s, v, p0=[v[0] * 1.5, 1], sigma=e, absolute_sigma=False)
    return slopes, slope_errors, popt, pcov


def efficiency(d, row_label, cols, concentrations, keep):
    """Return (Vmax/Km, its error). Vmax and Km are strongly correlated, so the error uses the covariance:
    (dE/E)^2 = (dV/V)^2 + (dK/K)^2 - 2 cov(V, K) / (V K)
    """
    _, _, popt, pcov = fit_michaelis_menten(d, row_label, cols, concentrations, keep)
    vmax, km = popt
    eff = vmax / km
    rel_var = pcov[0, 0] / vmax**2 + pcov[1, 1] / km**2 - 2 * pcov[0, 1] / (vmax * km)
    return eff, abs(eff) * np.sqrt(rel_var)


def efficiency_ratio(eff_r, err_r, eff_k, err_k):
    """Ratio of two efficiencies. The two substrates are independent measurements: relative errors add in quadrature."""
    ratio = eff_r / eff_k
    return ratio, abs(ratio) * np.sqrt((err_r / eff_r) ** 2 + (err_k / eff_k) ** 2)


def weighted_average(values, errors):
    """Inverse-variance weighted average: w = 1/sigma^2, mean = sum(w x)/sum(w), error = 1/sqrt(sum w)."""
    values, errors = np.asarray(values, dtype=float), np.asarray(errors, dtype=float)
    w = 1 / errors**2
    return np.sum(w * values) / np.sum(w), 1 / np.sqrt(np.sum(w))


def compatibility_test(variants, ratios, ratio_errors, reference, alpha):
    """z-test of each variant against the reference (errors in quadrature). Returns z_crit and
    [(variant, z, p_value, different), ...] for every variant but the reference."""
    z_crit = norm.ppf(1 - alpha / 2)
    ref = variants.index(reference)
    results = []
    for variant, ratio, err in zip(variants, ratios, ratio_errors):
        if variant == reference:
            continue
        z = (ratio - ratios[ref]) / np.sqrt(err**2 + ratio_errors[ref]**2)
        results.append((variant, z, 2 * norm.sf(abs(z)), abs(z) > z_crit))
    return z_crit, results


# ----------------------------------------------------------------------------- plotting
def plot_michaelis_menten_pages(pdf, d, label, variants, rows, substrate_columns, concentrations, keep):
    """A4 page per variant: slopes vs [S], Michaelis-Menten fit on the kept points, excluded points as gray crosses."""
    with plt.rc_context({**style, "font.size": 11}):
        for variant in variants:
            fig = plt.figure(figsize=(8.27, 11.69))  # A4 portrait
            header, *subfigs = fig.subfigures(1 + len(substrate_columns), 1,
                                              height_ratios=[0.1] + [1] * len(substrate_columns))
            header.suptitle(f"{ktk.variant_label(variant)}  ({label})", fontsize=20)
            for subfig, (substrate, cols) in zip(subfigs, substrate_columns.items()):
                ax = subfig.subplots(1, 1, gridspec_kw=dict(top=0.88, bottom=0.17, left=0.15, right=0.95))
                slopes, slope_errors, popt, pcov = fit_michaelis_menten(d, rows[variant], cols,
                                                                       concentrations, keep)
                perr = np.sqrt(np.diag(pcov))
                ax.errorbar(concentrations[keep], slopes[keep], yerr=slope_errors[keep], fmt="o", color="black",
                            markerfacecolor="none", capsize=3)
                if (~keep).any():
                    ax.errorbar(concentrations[~keep], slopes[~keep], yerr=slope_errors[~keep], fmt="x",
                                color="gray", capsize=3, label="excluded")
                    ax.legend(frameon=False, fontsize=9, loc="center right", bbox_to_anchor=(1, 0.4))
                s_fit = np.linspace(0, concentrations.max(), 300)
                ax.plot(s_fit, michaelis_menten(s_fit, *popt), "r-")
                ax.text(0.97, 0.05,
                        r"$V_\mathrm{max}$ = " + slope_label(popt[0], perr[0], "AU/s") + "\n"
                        r"$K_m$ = " + slope_label(popt[1], perr[1], "mM"),
                        color="red", bbox=text_box, transform=ax.transAxes, ha="right", va="bottom", fontsize=10)
                ax.set_title(substrate, fontsize=14)
                ax.set_xlabel("[Substrate] (mM)")
                ax.set_ylabel("Initial velocity (AU/s)")
                ax.set_ylim(bottom=0)
            pdf.savefig(fig)
            plt.close(fig)


def replicates_label(n):
    """'Ratio over three replicates' (number spelled out up to ten)."""
    words = ["zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten"]
    return f"Ratio over {words[n] if n < len(words) else n} replicates"


def significance_stars(p_value):
    """Conventional star code for a p-value."""
    for threshold, stars in ((1e-4, "****"), (1e-3, "***"), (1e-2, "**"), (5e-2, "*")):
        if p_value < threshold:
            return stars
    return "ns"


def plot_ratio_page(pdf, variants, ratios, ratio_errors, n_replicates, reference=None, p_values=None):
    """Averaged ratio per variant, log y axis; the points are labelled "Ratio over <n> replicates" in the legend.

    If p_values ({variant: p} against `reference`) is given, a bracket with stars joins the reference and each
    variant, and the star code is explained in the legend.
    """
    with plt.rc_context({**style}):
        fig, ax = plt.subplots(figsize=(6, 4.5))
        ax.errorbar(range(len(variants)), ratios, yerr=ratio_errors, fmt="o", color="black",
                    markerfacecolor="none", capsize=3, label=replicates_label(n_replicates))
        ax.set_yscale("log")  # log10 y axis
        if p_values:
            ref_i = variants.index(reference)
            level = max(r + e for r, e in zip(ratios, ratio_errors)) * 1.15
            # nearest variants first so that the short brackets sit below the long ones
            for variant in sorted(p_values, key=lambda v: abs(variants.index(v) - ref_i)):
                i = variants.index(variant)
                ax.plot([ref_i, ref_i, i, i], [level / 1.08, level, level, level / 1.08], color="black", linewidth=0.8)
                ax.text((ref_i + i) / 2, level, significance_stars(p_values[variant]), ha="center",
                        va="bottom", fontsize=11 if p_values[variant] < 5e-2 else 9)
                level *= 2.0
            ax.set_ylim(top=level * 1.2)
            ax.plot([], [], " ", label=f"**** $p<0.0001$ (z-test vs {ktk.variant_label(reference)})")
        if reference in variants:  # dashed line at the reference ratio, shaded by its error
            ref_i = variants.index(reference)
            ax.axhline(ratios[ref_i], color="gray", linestyle="--", linewidth=0.8)
            ax.axhspan(ratios[ref_i] - ratio_errors[ref_i], ratios[ref_i] + ratio_errors[ref_i],
                       color="gray", alpha=0.2, linewidth=0)
        ax.legend(frameon=False, fontsize=10, loc="lower left", bbox_to_anchor=(0, 0.02))
        ax.set_xticks(range(len(variants)))
        ax.set_xticklabels([ktk.variant_label(v) for v in variants], rotation=45, ha="right")
        ax.set_ylabel(r"$\dfrac{(V_\mathrm{max}/K_m)_\mathrm{AAPR}}{(V_\mathrm{max}/K_m)_\mathrm{AAPK}}$", fontsize=18)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)


def plot_summary_page(pdf, lines):
    """A4 page of monospaced text (the printed summary)."""
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.07, 0.95, "\n".join(lines), family="monospace", fontsize=7.5, va="top")
    pdf.savefig(fig)
    plt.close(fig)


# ----------------------------------------------------------------------------- main
def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data_filenames", nargs="+", help="JSON files of the replicates, with the intervals "
                                                          "(select_intervals.py output)")
    parser.add_argument("--exclude", type=float, nargs="*", default=[5],
                        help="concentrations (mM) left out of the Michaelis-Menten fits (default 5)")
    parser.add_argument("--concentrations", type=float, nargs="+", default=[5, 2, 1, 0.5, 0.2, 0.1],
                        help="substrate concentrations in mM, in the order of the plate columns")
    parser.add_argument("--variants", nargs="+", default=ktk.DEFAULT_VARIANTS,
                        help="variants to analyse, in plotting order")
    parser.add_argument("--reference", default="Tr", help="variant the others are compared with (default Tr)")
    parser.add_argument("--alpha", type=float, default=0.01, help="significance level (0.01 = 99%% confidence)")
    parser.add_argument("--substrates", nargs="+", default=["AAPR-pNA=1-6", "AAPK-pNA=7-12"],
                        metavar="NAME=FIRST-LAST",
                        help="substrate name and its plate columns (1-based, inclusive); the first one is the "
                             "numerator of the ratio, the second the denominator")
    parser.add_argument("--output-pdf", default=str(RESULTS_DIR / "analysis_no5mM.pdf"),
                        help="output PDF report (fits of every replicate, averaged ratios, summary)")
    args = parser.parse_args()

    concentrations = np.array(args.concentrations)  # mM, same order as the plate columns
    keep = ~np.isin(concentrations, args.exclude)   # points used in the Michaelis-Menten fits
    if keep.sum() < 3:
        raise SystemExit("At least 3 concentrations are needed for a 2-parameter fit")
    substrate_columns = parse_substrates(args.substrates)
    if len(substrate_columns) != 2:
        raise SystemExit("--substrates needs exactly two substrates (numerator, denominator)")
    sub_num, sub_den = substrate_columns
    variants = args.variants
    if args.reference not in variants:
        raise SystemExit(f"Reference {args.reference!r} not in --variants")
    Path(args.output_pdf).parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams["pdf.fonttype"] = 42  # embed fonts as text, vector output
    pdf = PdfPages(args.output_pdf)
    summary = []  # lines of the summary page

    def out(text=""):
        """Print and keep for the summary page."""
        print(text)
        summary.append(text)

    print(f"[1/5] Concentrations used in the fits: {', '.join(f'{c:g}' for c in concentrations[keep])} mM "
          f"(excluded: {', '.join(f'{c:g}' for c in concentrations[~keep]) or 'none'})")

    print(f"[2/5] Slopes, Michaelis-Menten fits and ratio {sub_num} / {sub_den} in each replicate")
    replicates = []  # one (ratios, ratio_errors) per replicate
    for data_filename in args.data_filenames:
        with open(data_filename) as f:
            d = json.load(f)
        rows = row_of_variant(d)
        missing = [v for v in variants if v not in rows]
        if missing:
            raise SystemExit(f"Unknown variants {missing} in {data_filename}")
        print(f"      {data_filename}")
        ratios, ratio_errors = [], []
        for variant in variants:
            effs = {}
            for substrate, cols in substrate_columns.items():
                _, _, popt, pcov = fit_michaelis_menten(d, rows[variant], cols, concentrations, keep)
                perr = np.sqrt(np.diag(pcov))
                effs[substrate] = efficiency(d, rows[variant], cols, concentrations, keep)
                warn = "  ! Km below the lowest concentration used" if popt[1] < concentrations[keep].min() else ""
                print(f"        {variant:8s} {substrate:9s} Vmax = {popt[0]:.3e} +- {perr[0]:.1e} AU/s  "
                      f"Km = {popt[1]:.3g} +- {perr[1]:.2g} mM  "
                      f"Vmax/Km = {effs[substrate][0]:.3g} +- {effs[substrate][1]:.2g}{warn}")
            ratio, ratio_err = efficiency_ratio(*effs[sub_num], *effs[sub_den])
            ratios.append(ratio)
            ratio_errors.append(ratio_err)
            print(f"        {variant:8s} ratio = {ratio:.3g} +- {ratio_err:.2g}")
        replicates.append((ratios, ratio_errors))
        plot_michaelis_menten_pages(pdf, d, Path(data_filename).stem, variants, rows, substrate_columns,
                                    concentrations, keep)

    out(f"Analysis without {', '.join(f'{c:g}' for c in concentrations[~keep])} mM "
        f"(fits on {', '.join(f'{c:g}' for c in concentrations[keep])} mM), replicates: "
        + ", ".join(Path(f).stem for f in args.data_filenames))
    out()
    out("[3/5] Weighted average of the replicates (w = 1/sigma^2)")
    ratios, ratio_errors = [], []
    for i, variant in enumerate(variants):
        mean, error = weighted_average([r[0][i] for r in replicates], [r[1][i] for r in replicates])
        ratios.append(mean)
        ratio_errors.append(error)
        out(f"      {variant:8s} ratio = {mean:.3g} +- {error:.2g}")

    out()
    out(f"[4/5] Compatibility of each averaged ratio with {args.reference} (z-test, H0: the two averages coincide)")
    ref = variants.index(args.reference)
    z_crit, results = compatibility_test(variants, ratios, ratio_errors, args.reference, args.alpha)
    out(f"      {args.reference} ratio = {ratios[ref]:.3g} +- {ratio_errors[ref]:.2g};  "
        f"H0 rejected if |z| > {z_crit:.3f} (alpha = {args.alpha:g})")
    for variant, z, p_value, different in results:
        ratio, err = ratios[variants.index(variant)], ratio_errors[variants.index(variant)]
        verdict = (f"DIFFERENT from {args.reference} (reject H0)" if different
                   else f"compatible with {args.reference} (H0 not rejected)")
        out(f"      {variant:8s} ratio = {ratio:6.3g} +- {err:<5.2g} z = {z:+6.2f}  p = {p_value:.2g}  -> {verdict}")
    print(f"[5/5] Plotting the averaged ratios with significance brackets")
    plot_ratio_page(pdf, variants, ratios, ratio_errors, len(replicates),
                    reference=args.reference, p_values={v: p for v, _, p, _ in results})
    plot_summary_page(pdf, summary)
    pdf.close()
    print(f"Report -> {args.output_pdf}")
    print("Done.")


if __name__ == "__main__":
    main()
