"""Plotting functions: figures and PDF reports."""

import logging

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages

from kinetics_tk.analysis import fit_michaelis_menten, fit_slope
from kinetics_tk.core import get_activity, group_wells_by_variant, line, michaelis_menten, slope_label

# fontTools warns about the 'created'/'modified' timestamps of the cmr10 font each time it is embedded in a PDF
# (harmless: the font file itself is old-fashioned), so silence that one logger.
logging.getLogger("fontTools.ttLib.tables._h_e_a_d").setLevel(logging.ERROR)

# Cell-specific matplotlib style (rc_context: does not leak to other cells)
style = {
    "font.family": "serif",
    "font.serif": ["cmr10"],              # Computer Modern (ships with matplotlib)
    "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True,  # cmr10 lacks the unicode minus glyph
    "font.size": 15,
    "axes.spines.top": False,    # hide top frame
    "axes.spines.right": False,  # hide right frame
}

text_box = dict(facecolor="white", alpha=0.6, edgecolor="none", pad=1.5)  # white background, alpha 0.6


def plot_kinetics_pdf(d, pdf_filename, n_points=50, ylim=(0, 1.2)):
    """A4 page per variant, one 2x3 grid of traces per substrate; the fitted interval is overlaid when present."""
    pages = group_wells_by_variant(d)
    pdf_style = {**style, "font.size": 9, "pdf.fonttype": 42}  # fonttype 42: embed fonts as text, vector output

    with plt.rc_context(pdf_style), PdfPages(pdf_filename) as pdf:
        for variant, substrates in pages.items():
            fig = plt.figure(figsize=(8.27, 11.69))  # A4 portrait
            # Top strip for the page title, then one sub-figure per substrate
            header, *subfigs = fig.subfigures(1 + len(substrates), 1, height_ratios=[0.1] + [1] * len(substrates))
            header.suptitle(variant, fontsize=20)
            for subfig, (substrate, wells) in zip(subfigs, substrates.items()):
                subfig.suptitle(substrate, fontsize=14)
                axes = subfig.subplots(2, 3, gridspec_kw=dict(top=0.86, hspace=0.55, bottom=0.1)).ravel()
                for k, (ax, (conc, well)) in enumerate(zip(axes, wells)):
                    act = get_activity(d, well)
                    x = np.asarray(act["time"], dtype=float)
                    y = np.asarray(act["values"], dtype=float)
                    ax.plot(x[:n_points], y[:n_points], "o-", color="black", markerfacecolor="none", markersize=3, linewidth=0.8)

                    res = fit_slope(act)
                    if res is not None:
                        slope, slope_err, xs, ys, popt = res
                        ax.plot(xs, line(xs, *popt), "r-", linewidth=1.2)
                        ax.text(0.97, 0.95, slope_label(slope, slope_err), color="red", bbox=text_box,
                                transform=ax.transAxes, ha="right", va="top", fontsize=7)

                    ax.set_title(conc)
                    ax.set_ylim(list(ylim))
                    ax.set_yticks([0, 0.5, 1.])
                    ax.set_xticks([0, 2500, 5000])
                    if k % 3 == 0:
                        ax.set_ylabel("Abs. 405 nm (RFU)")
                    if k >= 3:
                        ax.set_xlabel("Time (s)")
            pdf.savefig(fig)
            plt.close(fig)


def plot_michaelis_menten_pdf(d, pdf_filename, variants_to_plot, row_of_variant, substrate_columns, concentrations):
    """A4 page per variant: slopes vs [S] with the Michaelis-Menten fit, one panel per substrate."""
    mm_pdf_style = {**style, "font.size": 11, "pdf.fonttype": 42}

    with plt.rc_context(mm_pdf_style), PdfPages(pdf_filename) as pdf:
        for variant in variants_to_plot:
            row_label = row_of_variant[variant]
            fig = plt.figure(figsize=(8.27, 11.69))  # A4 portrait
            header, *subfigs = fig.subfigures(1 + len(substrate_columns), 1, height_ratios=[0.1] + [1] * len(substrate_columns))
            header.suptitle(variant, fontsize=20)
            for subfig, (substrate, cols) in zip(subfigs, substrate_columns.items()):
                ax = subfig.subplots(1, 1, gridspec_kw=dict(top=0.88, bottom=0.17, left=0.15, right=0.95))
                slopes, slope_errors, popt, pcov = fit_michaelis_menten(d, row_label, cols, concentrations)
                perr = np.sqrt(np.diag(pcov))

                ax.errorbar(concentrations, slopes, yerr=slope_errors, fmt="o", color="black",
                            markerfacecolor="none", capsize=3)
                s_fit = np.linspace(0, concentrations.max(), 300)
                ax.plot(s_fit, michaelis_menten(s_fit, *popt), "r-")
                ax.text(0.97, 0.05,
                        r"$V_\mathrm{max}$ = " + slope_label(popt[0], perr[0], "RFU/s") + "\n"
                        r"$K_m$ = " + slope_label(popt[1], perr[1], "mM"),
                        color="red", bbox=text_box, transform=ax.transAxes, ha="right", va="bottom", fontsize=10)
                ax.set_title(substrate, fontsize=14)
                ax.set_xlabel("[Substrate] (mM)")
                ax.set_ylabel("Slope (RFU/s)")
                ax.set_ylim(bottom=0)
            pdf.savefig(fig)
            plt.close(fig)


def replicates_label(n):
    """'Average over three replicates' (number spelled out up to ten)."""
    words = ["zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten"]
    return f"Average over {words[n] if n < len(words) else n} replicates"


def significance_stars(p_value):
    """Conventional star code for a p-value."""
    for threshold, stars in ((1e-4, "****"), (1e-3, "***"), (1e-2, "**"), (5e-2, "*")):
        if p_value < threshold:
            return stars
    return "ns"


def plot_ratio_pdf(pdf_filename, variants_to_plot, ratios, ratio_errors, n_replicates=3,
                   reference=None, p_values=None):
    """Ratio (Vmax/Km)_AAPR / (Vmax/Km)_AAPK per variant, log y axis.

    The points (averages over the replicates) are labelled "Ratio over <n_replicates> replicates" in the legend.
    If p_values ({variant: p} against `reference`) is given, a bracket with stars joins the reference and each
    variant, and the star code is explained in the legend.
    """
    with plt.rc_context({**style, "pdf.fonttype": 42}), PdfPages(pdf_filename) as pdf:
        fig, ax = plt.subplots(figsize=(6, 4.5))
        ax.errorbar(range(len(variants_to_plot)), ratios, yerr=ratio_errors, fmt="o", color="black",
                    markerfacecolor="none", capsize=3, label=replicates_label(n_replicates))
        ax.set_yscale("log")  # log10 y axis
        if p_values:
            ref_i = variants_to_plot.index(reference)
            top = max(r + e for r, e in zip(ratios, ratio_errors))
            level = top * 1.15
            # nearest variants first so that the short brackets sit below the long ones
            for variant in sorted(p_values, key=lambda v: abs(variants_to_plot.index(v) - ref_i)):
                i = variants_to_plot.index(variant)
                ax.plot([ref_i, ref_i, i, i], [level / 1.08, level, level, level / 1.08], color="black", linewidth=0.8)
                ax.text((ref_i + i) / 2, level, significance_stars(p_values[variant]), ha="center",
                        va="bottom", fontsize=11 if p_values[variant] < 5e-2 else 9)
                level *= 2.0
            ax.set_ylim(top=level * 1.2)
            ax.plot([], [], " ", label=f"**** $p<0.0001$ (z-test vs {reference})")
        if reference in variants_to_plot:  # dashed line at the reference ratio, shaded by its error
            ref_i = variants_to_plot.index(reference)
            lo, hi = ratios[ref_i] - ratio_errors[ref_i], ratios[ref_i] + ratio_errors[ref_i]
            ax.axhline(ratios[ref_i], color="gray", linestyle="--", linewidth=0.8)
            ax.axhspan(lo, hi, color="gray", alpha=0.2, linewidth=0)
        ax.legend(frameon=False, fontsize=10, loc="lower left", bbox_to_anchor=(0, 0.02))
        ax.set_xticks(range(len(variants_to_plot)))
        ax.set_xticklabels(variants_to_plot, rotation=45, ha="right")
        ax.set_ylabel(r"$\dfrac{(V_\mathrm{max}/K_m)_\mathrm{AAPR}}{(V_\mathrm{max}/K_m)_\mathrm{AAPK}}$", fontsize=18)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)
