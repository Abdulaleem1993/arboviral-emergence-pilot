# Data Readiness & Lag-Audit Log (Pre-Submission Pilot)

Aligned with the NU-LSHTM Joint PhD Proposal (2027/28 entry):
*Modelling Arboviral Outbreak Emergence: Climate-Sensitive Transmission, Disease Burden and Impact of Medical Countermeasures and Public Health Interventions*

## 1. Candidate Data Sources & Quality Checks
| Component | Candidate Source(s) | Role in Proposal | Key Pre-Calibration Quality Checks |
| :--- | :--- | :--- | :--- |
| Endemic outbreaks | OpenDengue; national surveillance repositories; published chikungunya datasets | Primary calibration (dengue focal; chikungunya comparative framing) | Case definition harmonisation, imported vs. autochthonous split, reporting gaps |
| Non-endemic outbreaks | ECDC; Japan (JIHS), China, and Taiwan surveillance/reports | Out-of-sample validation | Spatial coverage, laboratory confirmation bias, under-ascertainment |
| Importations & mobility | Notifiable-disease records; international air-travel datasets | Importation pressure & emergence risk | Licensing/DPIA clearance, weekly/monthly alignment |
| Vector establishment | ECDC/EFSA VectorNet; global *Aedes* occurrence datasets | Suitability & competence covariates | Spatial/temporal resolution matching |
| Climate & projections | ERA5-Land; CHIRPS/ERA5 precipitation; CMIP6 ensembles (SSPs) | Lagged drivers & future scenarios | Missingness, bias adjustment, pre-specified lag windows |
| Population & immunity | WorldPop; age-stratified seroprevalence studies | Susceptibility & emergence thresholds | Age-bin alignment, baseline immunity uncertainty |

## 2. Explicit Observation-Model & Lag Rules
- **Reporting separation:** Treat reported cases as an imperfect observation of true incidence (explicit under-reporting / surveillance-noise layer).
- **Pre-specified lags:** Test lagged temperature and precipitation windows before fitting mechanistic/Bayesian models to avoid post-hoc overfitting.
- **Data governance:** Keep restricted or licensed records out of the repository; use synthetic pilot outputs (`models_pilot_synthetic_series.csv`) for pipeline verification.
