# 1-Page Supervisory Progress Note (Pre-Submission)

- **Applicant:** Abdulaleem Ali Morshed Esmail, MBBS
- **Target Programme:** NU-LSHTM Joint PhD Programme for Global Health (2027/28 entry; Nagasaki-anchored supervision with LSHTM placement)
- **Lead Supervisor:** Dr. Hyolim Kang

## Current Status
A proof-of-concept is in place using synthetic simulations and an audit of a real open dataset (no restricted raw data):
- `models_pilot_mechanistic.py`: Stochastic weekly host–vector simulations for *Ae. aegypti* and *Ae. albopictus*, thermal-response curves, Binomial/Negative Binomial observation models, and a Beta–Binomial reporting/delay posterior.
- `outputs/data_audits/opendengue_colombia_v1_4.json`: Reproducible Colombia source audit of OpenDengue national extract v1.4. It distinguishes gaps in weekly-resolution rows from absent data; the source data are not redistributed here.
- `tests/test_models_pilot_mechanistic.py`: Focused tests for reproducibility, model invariants, observation-delay inference, and open-data validation.
- v2 additions: single-introduction experiments, prior immunity, pre-season vaccination counterfactual, temperate climate profile, pre-specified lags, serology-anchored reporting (`ALIGNMENT.md`).
- `audit/data_readiness_log.md`: Source quality checks, model assumptions, and governance boundaries.
- In the seeded 100-replicate synthetic run (after correcting the host force-of-infection scaling), peak-based establishment probabilities were 0.43 for *Ae. aegypti* and 0.57 for *Ae. albopictus*; end-of-series fade-out probabilities were 0.32 and 0.24. For a single introduced case in a naive population, the probability of at least 25 locally acquired infections was 0.29 under the tropical profile and 0 under the temperate profile (any local infection: 0.19-0.31). These are assumption-dependent demonstrations, not empirical risk estimates.

## Key Constraints & Alignment
- Research-degree structure (thesis + viva; no taught credits assumed).
- Thermal and transmission defaults remain illustrative and need literature review, sensitivity analysis, and calibration before scientific interpretation.
- OpenDengue reported cases are not latent infections; the case-only audit does not estimate under-reporting or infer climate causality.

## Questions for Prof. Kang
1. Which open endemic series should be prioritised first for lag and observation-model prototyping?
2. Should early pre-enrolment/interview exploration stay anchored in R (DLNM/Bayesian tooling) alongside this Python prototype?
