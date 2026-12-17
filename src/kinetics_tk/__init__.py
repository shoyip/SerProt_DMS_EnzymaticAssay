"""kinetics_tk: kinetics analysis toolkit."""

from kinetics_tk.analysis import (
    compatibility_test,
    efficiency,
    efficiency_ratio,
    fit_all_slopes,
    fit_michaelis_menten,
    fit_slope,
    get_slopes,
    weighted_average,
)
from kinetics_tk.core import (
    DEFAULT_VARIANTS,
    variant_label,
    first_order_decay,
    get_activity,
    group_wells_by_variant,
    line,
    load_json,
    michaelis_menten,
    parse_substrates,
    plate_wells,
    row_of_variant,
    save_json,
    slope_label,
)
from kinetics_tk.plotting import (
    plot_kinetics_pdf,
    plot_michaelis_menten_pdf,
    plot_ratio_pdf,
    significance_stars,
    OCTAVE_COLORS,
    style,
    text_box,
)

__version__ = "0.1.0"
__all__ = [
    "DEFAULT_VARIANTS", "variant_label",
    "compatibility_test", "efficiency", "efficiency_ratio", "first_order_decay", "fit_all_slopes",
    "fit_michaelis_menten", "fit_slope", "get_activity", "get_slopes", "group_wells_by_variant", "line",
    "load_json", "michaelis_menten", "parse_substrates", "plate_wells", "plot_kinetics_pdf", "plot_michaelis_menten_pdf",
    "plot_ratio_pdf", "significance_stars", "row_of_variant", "save_json", "slope_label", "style", "OCTAVE_COLORS", "text_box", "weighted_average",
]
