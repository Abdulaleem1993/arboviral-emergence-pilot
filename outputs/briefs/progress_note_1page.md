# 1-Page Supervisory Progress Note (Pre-Submission)

- **Applicant:** Abdulaleem Ali Morshed Esmail, MBBS
- **Target Programme:** NU-LSHTM Joint PhD Programme for Global Health (2027/28 entry; Nagasaki-anchored supervision with LSHTM placement)
- **Lead Supervisor:** Prof. Hyolim Kang

## Current Status
A lightweight pre-submission proof-of-concept is in place using synthetic/open-ready tooling only (no restricted raw data):
- `models_pilot_lag_and_observation.py`: Generates a 156-week synthetic series with lagged temperature/rainfall and a binomial under-reporting observation process, then compares a persistence baseline against a climate-informed prototype.
- `models_pilot_synthetic_series.csv` & `models_pilot_audit_summary.json`: Reproducible pilot outputs (0% missingness; illustrative effective reporting ratio ~0.276; prototype MAE 3.675 vs. baseline 3.782).
- `audit/data_readiness_log.md`: Maps Phase 1–2 data components, quality checks, and governance boundaries.

## Key Constraints & Alignment
- Research-degree structure (thesis + viva; no taught credits assumed).
- Accounts for initial funding/feasibility realities by prioritising open/reproducible workflows before formal data-sharing agreements.

## Questions for Prof. Kang
1. Which open endemic series should be prioritised first for lag and observation-model prototyping?
2. Should early pre-enrolment/interview exploration stay anchored in R (DLNM/Bayesian tooling) alongside this Python verification script?
