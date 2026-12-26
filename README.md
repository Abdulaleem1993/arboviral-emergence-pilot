# Arboviral Emergence Pilot (Pre-Submission PoC)
Aligned with the NU-LSHTM Joint PhD Proposal (2027/28 entry):
*Modelling Arboviral Outbreak Emergence: Climate-Sensitive Transmission, Disease Burden and Impact of Medical Countermeasures and Public Health Interventions*

## Scope & Status
- **Stage:** Lightweight pre-submission / pre-enrolment proof-of-concept (synthetic/open-ready only; no restricted raw data committed).
- **Primary alignment:** Phase 1 (data audit & lag alignment), Phase 2 (baseline vs. climate-informed observation-model architecture), and Phase 3 readiness (reproducibility & sensitivity framing).
- **Note on programme format:** Research-degree aligned (thesis/viva); no taught credit assumed.

## Repository Contents
- `audit/data_readiness_log.md` — Source inventory, case definitions, missingness, and reporting-lag notes.
- `outputs/briefs/progress_note_1page.md` — Concise 1-page supervisory update.
- `models_pilot_lag_and_observation.py` — Synthetic pilot script (156-week lags + binomial under-reporting observation layer).
- `models_pilot_synthetic_series.csv` — Illustrative weekly series for pipeline verification.
- `models_pilot_audit_summary.json` — Audit diagnostics and baseline-vs-prototype MAE summary.
- `pilot_lag_observation_comparison.png` — Visual comparison of synthetic true incidence, lagged/under-reported observations, and the pilot lag- and coverage-adjusted prototype.

## Pilot Surveillance & Reporting-Delay Comparison
![Arboviral Emergence Pilot: Lag and Observation Comparison](pilot_lag_observation_comparison.png)

Illustrative comparison showing synthetic true incidence against delayed, under-reported observations (2-week reporting lag, 62% reporting probability) and the pilot lag- and coverage-adjusted prototype.

## Reproducibility Rules
1. Never commit restricted surveillance or licensed mobility tables.
2. Pin software environments and record random seeds for all simulations.
3. Separate raw-schema validation from epidemiological inference.
