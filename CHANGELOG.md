# Changelog

## v1.2.0
- Fix: observations with yield equal to the cutoff are all assigned to the reference group (v1.1.0 could split tied yields between groups).
- Fix: `compute_indices` raises an error when a norm is missing instead of silently using SD = 0.1.
- New: `tie_policy` option (`file_order` or `together`) and `tie_sensitivity()`.
- New: `compare_cutoff_rules()` (mean_all, mean_noR, max) and `rule` argument of `select_yield_cutoff()`.
- New: Excel and PDF reports include the rule comparison, tie sensitivity, warnings and number of input rows.
- New: `reproducibility/` scripts (leave-one-out, bootstrap, calibration, noise and missing data, split sample, scalability, descriptive statistics) and their outputs.
- New: `reproducibility/boltz332.py` (cubic-fit R2 with bootstrap intervals for the 332-record historical dataset).
- Tests: 47 tests (`tests/test_v120.py`).

## v1.1.0
- Input validation, deterministic tie-break, small-n1 warning.
