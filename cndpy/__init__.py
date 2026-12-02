from .transform import compute_vx
from .validation import validate_input, describe_exclusions, MIN_NUTRIENTS, MIN_VALID_ROWS
from .variance import get_cumulative_variance, cumulative_series, sort_by_yield
from .cutoff import (
    RULES,
    RULE_LABELS,
    admissible_inflections,
    compare_cutoff_rules,
    fit_cubic_inflections,
    select_yield_cutoff,
    select_representative_column,
    tie_sensitivity,
)
from .norms import (
    compute_norms,
    critical_chi_square,
    low_yield_proportion,
    chisquare_goodness_of_fit,
)
from .diagnosis import (
    compositional_center,
    compute_indices,
    largest_deviation_nutrient,
    most_limiting_nutrient,
    rank_limiting_nutrients,
)
from .reports import build_pdf_report, build_excel_report
from .plots import cumulative_variance_figure, chisquare_cdf_figure, diagnosis_bar_figure

__version__ = "1.2.0"

__all__ = [
    "validate_input",
    "describe_exclusions",
    "sort_by_yield",
    "compute_vx",
    "get_cumulative_variance",
    "cumulative_series",
    "fit_cubic_inflections",
    "select_yield_cutoff",
    "select_representative_column",
    "RULES",
    "RULE_LABELS",
    "admissible_inflections",
    "compare_cutoff_rules",
    "tie_sensitivity",
    "compositional_center",
    "largest_deviation_nutrient",
    "MIN_NUTRIENTS",
    "MIN_VALID_ROWS",
    "compute_norms",
    "critical_chi_square",
    "low_yield_proportion",
    "chisquare_goodness_of_fit",
    "compute_indices",
    "rank_limiting_nutrients",
    "most_limiting_nutrient",
    "build_pdf_report",
    "build_excel_report",
    "cumulative_variance_figure",
    "chisquare_cdf_figure",
    "diagnosis_bar_figure",
]
