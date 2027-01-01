# Alignment of the pilot with the advertised Joint PhD project

Project: *Modelling arboviral outbreak emergence: climate-sensitive transmission,
disease burden and impact of medical countermeasures and public health
interventions* (LSHTM-Nagasaki Joint PhD 2027/28; lead supervisor Hyolim Kang).
This is a synthetic proof of concept. Nothing here is calibrated, and no
statement below is an empirical result.

## Mapping to the advertised objectives

| Advertised objective | What the pilot now demonstrates | Where | Not yet done |
|---|---|---|---|
| 1. Drivers of local transmission after introduction | Single introduction -> probability of any local infection, of reaching local-infection thresholds, time to threshold, outbreak size; imported vs local infections separated; population immunity; pre-specified climate lags; tropical vs temperate seasonal windows | `run_introduction_experiment`, `simulate_host_vector_series`, `generate_synthetic_climate` | Real imported/local case data, vector-establishment data, seroprevalence inputs |
| 2. Risk mapping, validation in endemic then non-endemic settings | Workflow only: open-data audit (OpenDengue v1.4, Colombia); climate profiles standing in for endemic/non-endemic regimes | `audit_opendengue_csv` | Spatial model, calibration, out-of-sample tests, future climate scenarios |
| 3. Burden and intervention impact | Symptomatic-case translation; pre-season vaccination counterfactual with shared seeds | `compare_vaccination_paired` | Age structure, hospitalisation/death layer, vaccine-specific efficacy and waning, other countermeasures |

## Mapping to the supervisor's published work (repositories shared with me)

| Supervisor repository idea | Pilot counterpart | Difference to state openly |
|---|---|---|
| Serology anchors reporting in `CHIK_CLIM` | `serology_anchored_reporting_posterior` | Single outbreak, Beta prior, no renewal model |
| Counterfactual vaccination comparison with shared draws (`CHIK_vaccine_impact`, renewal proposal in `chik_mapping`) | `compare_vaccination_paired` | Partial coupling only; no age structure; all-or-nothing protection |
| Outbreak probability, fade-out and time to outbreak (renewal proposal) | threshold probabilities and time to threshold | Synthetic, single population |
| Symptomatic fraction in `CHIK_vaccine_impact` | `ILLUSTRATIVE_SYMPTOMATIC_FRACTION = 0.524` | Borrowed as a placeholder for Brazilian chikungunya, not validated elsewhere |
| R + Stan stack | Python pilot kept as a tested simulation and audit layer | No Stan code yet |

## Known limitations

- Thermal curves and transmission probabilities are still placeholders. The
  largest remaining gap is a literature-based parameterisation of temperature
  dependence for both *Aedes* species (for example published trait curves).
- The simulated outbreak sizes depend strongly on placeholder parameters near
  the epidemic threshold; read them as demonstrations of the workflow.
- 'Sustained transmission' is reported at several thresholds because the choice
  is arbitrary; a real study needs a definition tied to surveillance data.
