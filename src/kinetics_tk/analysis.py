"""Analysis functions: linear fits of the traces, Michaelis-Menten fits, ratios and tests."""

import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import norm

from kinetics_tk.core import get_activity, line, michaelis_menten, plate_wells


def fit_slope(act):
    """Linear fit of the selected interval of one trace (act = d["wells"][well]["kinetics"]["activity"]).

    Returns (slope, slope_error, xs, ys, popt), or None if the well has no interval.
    """
    iv = act.get("interval")
    if iv is None:
        return None
    x = np.asarray(act["time"], dtype=float)
    y = np.asarray(act["values"], dtype=float)
    i0, i1 = iv["i_start"], iv["i_end"] + 1  # i_end is inclusive
    xs, ys = x[i0:i1], y[i0:i1]
    popt, pcov = curve_fit(line, xs, ys)
    return popt[0], np.sqrt(pcov[0, 0]), xs, ys, popt


def fit_all_slopes(d):
    """Fit the interval of every well that has one and store the result in d (in place).

    Adds d["wells"][well]["kinetics"]["activity"]["fit"] = {"slope", "slope_error"}.
    Returns the list of fitted wells, their slopes and slope errors.
    """
    fit_wells, slopes, slope_errs = [], [], []  # one entry per well that has an interval
    for well in plate_wells():
        res = fit_slope(get_activity(d, well))
        if res is None:
            continue
        fit_wells.append(well)
        slopes.append(res[0])
        slope_errs.append(res[1])
    for well, slope, slope_err in zip(fit_wells, slopes, slope_errs):
        get_activity(d, well)["fit"] = {
            "slope": float(slope),
            "slope_error": float(slope_err),
        }
    return fit_wells, slopes, slope_errs


def get_slopes(d, row_label, cols):
    """Slopes and slope errors of the wells of one row segment (cols are 0-based column indices)."""
    fits = [d["wells"][row_label + str(c + 1)]["kinetics"]["activity"]["fit"] for c in cols]
    slopes = np.array([f["slope"] for f in fits])
    slope_errors = np.array([f["slope_error"] for f in fits])
    return slopes, slope_errors


def fit_michaelis_menten(d, row_label, cols, concentrations):
    """Michaelis-Menten fit of one row segment: returns slopes, slope_errors, popt, pcov.

    sigma = slope errors, absolute_sigma=False: they only act as relative weights.
    curve_fit minimises chi2 = sum(((v_i - model(S_i)) / sigma_i)^2) and returns
    pcov = (J^T W J)^-1 * chi2 / (N - 2), with W = 1/sigma^2,
    i.e. the covariance is rescaled by the actual scatter of the points around the curve.
    sqrt(diag(pcov)) are then the errors on (Vmax, Km).
    """
    slopes, slope_errors = get_slopes(d, row_label, cols)
    popt, pcov = curve_fit(michaelis_menten, concentrations, slopes, p0=[slopes[0] * 1.5, 1],
                           sigma=slope_errors, absolute_sigma=False)
    return slopes, slope_errors, popt, pcov


def efficiency(d, row_label, cols, concentrations):
    """Return (Vmax/Km, its error) from the Michaelis-Menten fit of one row segment.

    Vmax and Km are strongly correlated, so the error on the ratio uses the full covariance:
    (dE/E)^2 = (dV/V)^2 + (dK/K)^2 - 2 cov(V, K) / (V K)
    """
    _, _, popt, pcov = fit_michaelis_menten(d, row_label, cols, concentrations)
    vmax, km = popt
    var_v, var_k, cov_vk = pcov[0, 0], pcov[1, 1], pcov[0, 1]
    eff = vmax / km
    rel_var = var_v / vmax**2 + var_k / km**2 - 2 * cov_vk / (vmax * km)
    return eff, abs(eff) * np.sqrt(rel_var)


def efficiency_ratio(eff_r, err_r, eff_k, err_k):
    """Ratio of two efficiencies. The two substrates are independent measurements: relative errors add in quadrature."""
    ratio = eff_r / eff_k
    return ratio, abs(ratio) * np.sqrt((err_r / eff_r) ** 2 + (err_k / eff_k) ** 2)


def weighted_average(values, errors):
    """Inverse-variance weighted average of independent measurements of the same quantity.

    w_i = 1 / sigma_i^2,  mean = sum(w_i x_i) / sum(w_i),  error = 1 / sqrt(sum(w_i)).
    Returns mean, error.
    """
    values, errors = np.asarray(values, dtype=float), np.asarray(errors, dtype=float)
    w = 1 / errors**2
    return np.sum(w * values) / np.sum(w), 1 / np.sqrt(np.sum(w))


def compatibility_test(variants, ratios, ratio_errors, reference="Tr", alpha=0.01):
    """z-test of each variant's ratio against the reference's ratio.

    H0: the two ratios coincide; H1: they do not (two-sided), at confidence level 1 - alpha.
    The two ratios come from independent fits, so their errors add in quadrature.
    Returns z_crit and a list of (variant, z, p_value, different) for every variant but the reference.
    """
    z_crit = norm.ppf(1 - alpha / 2)  # 2.576 for alpha = 0.01
    ref = variants.index(reference)
    results = []
    for variant, ratio, err in zip(variants, ratios, ratio_errors):
        if variant == reference:
            continue
        z = (ratio - ratios[ref]) / np.sqrt(err**2 + ratio_errors[ref]**2)
        p_value = 2 * norm.sf(abs(z))
        results.append((variant, z, p_value, abs(z) > z_crit))
    return z_crit, results
