# Arboviral Emergence Pilot

Reproducible **synthetic modeling proof-of-concept** for stochastic
climate-sensitive host–vector transmission and imperfect case reporting, paired
with an audit of real open surveillance data. It is not calibrated, validated
for forecasting, or a substitute for the proposed doctoral research.

## What is implemented

`models_pilot_mechanistic.py` simulates weekly host SEIR and mosquito
susceptible–exposed–infectious compartments for *Aedes aegypti* and
*Aedes albopictus*. Species-specific illustrative thermal performance curves
affect vector development, biting, and survival; rainfall modifies available
vector habitat. Repeated stochastic simulations summarize establishment and
end-of-series fade-out frequencies with Wilson intervals.

**Project-aligned additions (v2).** The simulator now represents the
quantities named in the Joint PhD project objectives: (i) a *single viral
introduction* followed by stochastic local transmission
(`run_introduction_experiment`, reporting the probability of any local
infection and of reaching several local-infection thresholds, time to threshold,
and outbreak magnitude); (ii) prior population immunity
(`initial_immune_fraction`); (iii) pre-season vaccination as all-or-nothing
protection (`vaccination_coverage` x `vaccine_efficacy`) with a paired
no-vaccination counterfactual (`compare_vaccination_paired`); (iv) a
`temperate` synthetic climate profile for seasonal emergence windows in
non-endemic settings; (v) pre-specified temperature/rainfall lags
(`temp_lag_weeks`, `rain_lag_weeks`); (vi) imported versus locally acquired
infections tracked separately; and (vii) a serology-anchored reporting model
(`serology_anchored_reporting_posterior`) that makes the reporting probability
identifiable from a serosurvey, in the spirit of the anchoring used in Hyolim
Kang's CHIK_CLIM repository (a much simpler single-outbreak version, not that
model). See `ALIGNMENT.md` for the mapping to the three objectives.

**Correction (v2).** Host force of infection previously divided infectious
vectors by *total vectors*, which removed vector abundance per host from
transmission. It now divides by the host population
(`host_force_of_infection`, Ross-Macdonald form) and is unit-tested. Results
generated before this fix are superseded.

The observation layer supports delayed Binomial reporting and
Gamma–Poisson Negative Binomial counts. A Beta–Binomial grid likelihood
marginalizes over candidate fixed reporting delays and returns posterior
uncertainty for the reporting probability. It requires latent incidence and is
therefore demonstrated on simulated data only; reported cases alone do not
identify under-reporting.

The original `models_pilot_lag_and_observation.py` filename remains as a
compatibility entry point to the current pilot.

The open-data audit supports generic date/case CSVs and the official OpenDengue
national extract. OpenDengue mode filters a selected country to weekly records
and reports invalid rows, duplicate weeks, interval problems, and gaps in the
weekly-resolution series. Gaps are not necessarily missing data because the
national extract may contain monthly or annual rows for those periods. A real
OpenDengue v1.4 country audit is included under `outputs/data_audits/`; no raw
surveillance extract is bundled.

## Run

```bash
python -m pip install -r requirements.txt
python models_pilot_mechanistic.py --weeks 156 --replicates 100 --seed 42
python -m unittest discover -s tests -v
```

Scenario options: `--climate-profile {tropical,temperate}`,
`--temp-lag-weeks N`, `--rain-lag-weeks N`. The audit summary JSON now includes an
`emergence_experiments` block (two climate profiles x three illustrative
immunity/vaccination scenarios x two species) and a
`serology_anchor_demonstration` block.

Choose `--observation-model negative_binomial` to run the overdispersed
Gamma–Poisson observation layer (`--nb-dispersion` controls its shape).
`--importations-per-week` adjusts the illustrative external-seeding rate.

Outputs are written to the current directory by default:
`models_pilot_synthetic_series.csv` and `models_pilot_audit_summary.json`.
To audit an open case CSV:

```bash
python models_pilot_mechanistic.py --observed-csv data/open_cases.csv \
  --date-column date --cases-column cases --outdir outputs --audit-only
```

To reproduce the OpenDengue country audit, download the cited national extract,
unzip it locally, then run:

```bash
curl -L 'https://github.com/OpenDengue/master-repo/raw/86c2dbc23c152cc6f9adffde416686ea59dbf699/data/releases/V1.4/National_extract_V1_4.zip' \
  -o /tmp/opendengue-national-v1.4.zip
unzip -o /tmp/opendengue-national-v1.4.zip -d /tmp/opendengue-national-v1.4
python models_pilot_mechanistic.py \
  --opendengue-csv /tmp/opendengue-national-v1.4/National_extract_V1_4.csv \
  --country COLOMBIA --outdir outputs --audit-only
```

OpenDengue v1.4 is licensed CC BY-SA 4.0. Cite Clarke et al., *Scientific
Data* (2024), DOI [10.1038/s41597-024-03120-7](https://doi.org/10.1038/s41597-024-03120-7),
and the specific version used:
[OpenDengue v1.4, Figshare](https://doi.org/10.6084/m9.figshare.24259573).

## Assumptions and research boundaries

Thermal curves, transmission probabilities, vector-to-host ratio, importation
rate, immunity and vaccine settings, the symptomatic fraction (0.524, borrowed
from Kang's CHIK_vaccine_impact repository as a structural placeholder), and
reporting settings are explicit illustrative defaults, **not
literature-calibrated species estimates**. Importations enter the infectious
host compartment directly; age structure, spatial structure, human mobility, waning immunity,
immunity heterogeneity, and climate-data uncertainty are not represented. Sensitivity
analysis and empirical calibration are required before scientific
interpretation. Validate source licences, case definitions, time zones,
geographic aggregation, and missingness before importing open data. Never
commit restricted surveillance or licensed mobility records. Random seeds and
pinned direct dependencies keep the example reproducible; national restricted
records remain outside this repository.
