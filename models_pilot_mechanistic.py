"""Illustrative stochastic host-vector and surveillance-observation pilot.

Thermal and transmission parameters are transparent placeholders, not calibrated
estimates. The model is intended for workflow prototyping and sensitivity tests.
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class SpeciesParameters:
    name: str
    t_min_c: float
    t_opt_c: float
    t_max_c: float
    biting_opt_c: float
    survival_opt_c: float
    vector_host_ratio: float = 1.5
    transmission_host_to_vector: float = 0.26
    transmission_vector_to_host: float = 0.26
    eip_days_at_optimum: float = 10.0
    host_incubation_days: float = 5.0
    host_infectious_days: float = 5.0
    daily_biting_rate_at_optimum: float = 0.30


SPECIES = {
    "ae_aegypti": SpeciesParameters(
        "Aedes aegypti", 10.0, 29.0, 40.0, 29.0, 26.0
    ),
    "ae_albopictus": SpeciesParameters(
        "Aedes albopictus", 8.0, 27.0, 38.0, 27.0, 25.0
    ),
}
OPENDENGUE_SOURCE_REVISION = "86c2dbc23c152cc6f9adffde416686ea59dbf699"


def thermal_performance(
    temperature_c: float, minimum_c: float, optimum_c: float, maximum_c: float
) -> float:
    """Return a normalized, asymmetric thermal performance curve in [0, 1]."""
    if not minimum_c < optimum_c < maximum_c:
        raise ValueError("Expected minimum < optimum < maximum temperature.")
    if temperature_c <= minimum_c or temperature_c >= maximum_c:
        return 0.0
    x = (temperature_c - minimum_c) / (maximum_c - minimum_c)
    x_opt = (optimum_c - minimum_c) / (maximum_c - minimum_c)
    return float((x / x_opt) ** x_opt * ((1 - x) / (1 - x_opt)) ** (1 - x_opt))


def _thermal_responses(temperature_c: float, species: SpeciesParameters) -> tuple[float, float, float]:
    development = thermal_performance(
        temperature_c, species.t_min_c, species.t_opt_c, species.t_max_c
    )
    biting = thermal_performance(
        temperature_c, species.t_min_c, species.biting_opt_c, species.t_max_c
    )
    survival = thermal_performance(
        temperature_c,
        species.t_min_c,
        species.survival_opt_c,
        species.t_max_c,
    )
    return development, biting, survival


def _integer_counts(values: np.ndarray | list[int], label: str) -> np.ndarray:
    raw = np.asarray(values)
    if raw.ndim != 1 or not np.isfinite(raw).all() or np.any(raw != np.floor(raw)):
        raise ValueError(f"{label} must be a one-dimensional series of integer counts.")
    counts = raw.astype(int)
    if np.any(counts < 0):
        raise ValueError(f"{label} counts cannot be negative.")
    return counts


def generate_synthetic_climate(n_weeks: int = 156, seed: int = 42) -> pd.DataFrame:
    """Create a reproducible seasonal climate series for pipeline tests."""
    if n_weeks < 1:
        raise ValueError("n_weeks must be positive.")
    rng = np.random.default_rng(seed)
    week = np.arange(n_weeks)
    temperature = (
        25.0
        + 4.5 * np.sin(2 * np.pi * week / 52 - 0.8)
        + rng.normal(0, 0.8, n_weeks)
    )
    rainfall = np.maximum(
        0,
        45
        + 40 * np.sin(2 * np.pi * week / 52 - 1.3)
        + rng.gamma(2.0, 12.0, n_weeks),
    )
    return pd.DataFrame(
        {"week": week, "temp_c": temperature, "rain_mm": rainfall}
    )


def simulate_host_vector_series(
    climate: pd.DataFrame,
    species_name: str = "ae_aegypti",
    seed: int = 42,
    host_population: int = 100_000,
    importations_per_week: float = 0.03,
) -> pd.DataFrame:
    """Simulate weekly stochastic host and mosquito infection compartments."""
    if species_name not in SPECIES:
        raise ValueError(f"Unknown species {species_name!r}; choose from {list(SPECIES)}.")
    if host_population < 2 or importations_per_week < 0:
        raise ValueError("Population must be at least two and importations non-negative.")
    if not {"temp_c", "rain_mm"}.issubset(climate.columns):
        raise ValueError("Climate data must include temp_c and rain_mm columns.")
    if climate.empty or not np.isfinite(
        climate[["temp_c", "rain_mm"]].to_numpy(dtype=float)
    ).all():
        raise ValueError("Climate data must contain finite temperature and rainfall.")

    species = SPECIES[species_name]
    rng = np.random.default_rng(seed)
    susceptible_h, exposed_h, infectious_h, recovered_h = host_population - 2, 0, 2, 0
    susceptible_v, exposed_v, infectious_v = 0, 0, 0
    records: list[dict[str, int | float]] = []

    for row in climate.itertuples(index=False):
        temperature = float(row.temp_c)
        rainfall = max(0.0, float(row.rain_mm))
        development, biting, survival = _thermal_responses(temperature, species)
        rainfall_factor = float(np.clip(0.35 + rainfall / 120.0, 0.2, 1.5))
        habitat_suitability = development * rainfall_factor
        vector_capacity = int(
            round(host_population * species.vector_host_ratio * habitat_suitability)
        )

        if susceptible_v + exposed_v + infectious_v == 0 and vector_capacity > 0:
            susceptible_v = int(rng.binomial(vector_capacity, 0.98))

        total_vectors = susceptible_v + exposed_v + infectious_v
        weekly_bites = species.daily_biting_rate_at_optimum * 7 * biting
        force_h = (
            weekly_bites
            * species.transmission_vector_to_host
            * infectious_v
            / max(1, total_vectors)
        )
        force_v = (
            weekly_bites
            * species.transmission_host_to_vector
            * infectious_h
            / host_population
        )
        new_exposed_h = int(
            rng.binomial(susceptible_h, 1 - math.exp(-max(0.0, force_h)))
        )
        new_exposed_v = int(
            rng.binomial(susceptible_v, 1 - math.exp(-max(0.0, force_v)))
        )
        imported = min(
            susceptible_h, int(rng.poisson(importations_per_week))
        )
        progressed_h = int(
            rng.binomial(exposed_h, 1 - math.exp(-7 / species.host_incubation_days))
        )
        recovered = int(
            rng.binomial(
                infectious_h, 1 - math.exp(-7 / species.host_infectious_days)
            )
        )
        eip_days = species.eip_days_at_optimum / max(development, 0.02)
        progressed_v = int(rng.binomial(exposed_v, 1 - math.exp(-7 / eip_days)))

        susceptible_h -= new_exposed_h + imported
        exposed_h += new_exposed_h - progressed_h
        infectious_h += progressed_h + imported - recovered
        recovered_h += recovered
        susceptible_v -= new_exposed_v
        exposed_v += new_exposed_v - progressed_v
        infectious_v += progressed_v

        mortality_week = float(np.clip(0.13 + 0.30 * (1 - survival), 0.08, 0.75))
        susceptible_v = int(rng.binomial(susceptible_v, 1 - mortality_week))
        exposed_v = int(rng.binomial(exposed_v, 1 - mortality_week))
        infectious_v = int(rng.binomial(infectious_v, 1 - mortality_week))
        survivors = susceptible_v + exposed_v + infectious_v
        adult_emergence = int(
            rng.binomial(max(0, vector_capacity - survivors), 0.35)
        )
        susceptible_v += adult_emergence

        records.append(
            {
                "week": int(getattr(row, "week", len(records))),
                "temp_c": temperature,
                "rain_mm": rainfall,
                "thermal_development": development,
                "thermal_biting": biting,
                "thermal_survival": survival,
                "vector_capacity": vector_capacity,
                "susceptible_hosts": susceptible_h,
                "exposed_hosts": exposed_h,
                "infectious_hosts": infectious_h,
                "recovered_hosts": recovered_h,
                "susceptible_vectors": susceptible_v,
                "exposed_vectors": exposed_v,
                "infectious_vectors": infectious_v,
                "imported_infections": imported,
                "true_incidence": progressed_h + imported,
            }
        )
    return pd.DataFrame.from_records(records)


def observe_incidence(
    incidence: np.ndarray | list[int],
    reporting_probability: float = 0.28,
    delay_weeks: int = 2,
    model: str = "binomial",
    dispersion: float = 10.0,
    seed: int = 42,
) -> np.ndarray:
    """Generate delayed reports using Binomial or Gamma-Poisson (NB) noise."""
    if not 0 <= reporting_probability <= 1:
        raise ValueError("reporting_probability must be between 0 and 1.")
    if delay_weeks < 0 or model not in {"binomial", "negative_binomial"}:
        raise ValueError("Invalid delay or observation model.")
    if dispersion <= 0:
        raise ValueError("dispersion must be positive.")
    counts = _integer_counts(incidence, "incidence")
    rng = np.random.default_rng(seed)
    observed = np.zeros(len(counts) + delay_weeks, dtype=int)
    for week, count in enumerate(counts):
        mean = count * reporting_probability
        if model == "binomial":
            value = int(rng.binomial(count, reporting_probability))
        elif mean == 0:
            value = 0
        else:
            rate = rng.gamma(dispersion, mean / dispersion)
            value = int(rng.poisson(rate))
        observed[week + delay_weeks] += value
    return observed


def estimate_reporting_delay_posterior(
    incidence: np.ndarray | list[int],
    reports: np.ndarray | list[int],
    max_delay_weeks: int = 8,
    prior_alpha: float = 1.0,
    prior_beta: float = 1.0,
    draws: int = 20_000,
    seed: int = 42,
) -> dict:
    """Grid-marginalize fixed reporting delay and a Beta-Binomial reporting rate.

    This likelihood requires a latent-incidence series (available in simulation,
    not generally observed in surveillance data). It is not a case-only
    under-reporting estimator.
    """
    true = _integer_counts(incidence, "incidence")
    observed = _integer_counts(reports, "reports")
    if max_delay_weeks < 0 or prior_alpha <= 0 or prior_beta <= 0 or draws < 1:
        raise ValueError("Invalid delay grid, Beta prior, or posterior draw count.")
    if len(observed) < len(true) + max_delay_weeks:
        raise ValueError(
            "Reports must include the full follow-up window for every candidate delay."
        )

    log_evidence: list[float] = []
    sufficient_stats: list[tuple[int, int]] = []
    for delay in range(max_delay_weeks + 1):
        aligned = observed[delay : delay + len(true)]
        outside_window = np.concatenate(
            (observed[:delay], observed[delay + len(true) :])
        )
        if (
            len(aligned) != len(true)
            or np.any(aligned > true)
            or np.any(outside_window > 0)
        ):
            log_evidence.append(float("-inf"))
            sufficient_stats.append((0, 0))
            continue
        successes = int(aligned.sum())
        trials = int(true.sum())
        log_choose = sum(
            math.lgamma(int(n) + 1)
            - math.lgamma(int(y) + 1)
            - math.lgamma(int(n - y) + 1)
            for n, y in zip(true, aligned)
        )
        log_marginal = (
            log_choose
            + math.lgamma(prior_alpha + successes)
            + math.lgamma(prior_beta + trials - successes)
            - math.lgamma(prior_alpha + prior_beta + trials)
            + math.lgamma(prior_alpha + prior_beta)
            - math.lgamma(prior_alpha)
            - math.lgamma(prior_beta)
        )
        log_evidence.append(log_marginal)
        sufficient_stats.append((successes, trials))

    finite = np.isfinite(log_evidence)
    if not finite.any():
        raise ValueError("No candidate delay is compatible with the incidence and reports.")
    shifted = np.asarray(log_evidence) - np.max(np.asarray(log_evidence)[finite])
    delay_probabilities = np.where(finite, np.exp(shifted), 0.0)
    delay_probabilities /= delay_probabilities.sum()

    rng = np.random.default_rng(seed)
    sampled_delays = rng.choice(
        len(delay_probabilities), size=draws, p=delay_probabilities
    )
    reporting_draws = np.empty(draws)
    for delay in np.unique(sampled_delays):
        mask = sampled_delays == delay
        successes, trials = sufficient_stats[int(delay)]
        reporting_draws[mask] = rng.beta(
            prior_alpha + successes,
            prior_beta + trials - successes,
            size=int(mask.sum()),
        )
    return {
        "delay_probabilities_weeks": {
            str(delay): round(float(probability), 6)
            for delay, probability in enumerate(delay_probabilities)
        },
        "delay_prior": "uniform over candidate integer-week lags",
        "reporting_probability_posterior_mean": round(
            float(reporting_draws.mean()), 4
        ),
        "reporting_probability_95pct_interval": [
            round(float(value), 4)
            for value in np.quantile(reporting_draws, [0.025, 0.975])
        ],
        "posterior_draws": draws,
    }


def wilson_interval(successes: int, trials: int) -> list[float]:
    if trials < 1:
        raise ValueError("trials must be positive.")
    z = 1.96
    proportion = successes / trials
    denominator = 1 + z * z / trials
    center = (proportion + z * z / (2 * trials)) / denominator
    margin = (
        z
        * math.sqrt(
            proportion * (1 - proportion) / trials + z * z / (4 * trials**2)
        )
        / denominator
    )
    return [max(0.0, center - margin), min(1.0, center + margin)]


def run_monte_carlo(
    climate: pd.DataFrame,
    replicates: int = 100,
    seed: int = 42,
    establishment_threshold: int = 25,
    importations_per_week: float = 0.03,
) -> dict:
    """Estimate establishment/fade-out frequencies for both vector species."""
    if replicates < 1 or establishment_threshold < 1:
        raise ValueError("replicates and establishment_threshold must be positive.")
    summaries = {}
    for species_name in SPECIES:
        peaks = []
        fadeouts = []
        for replicate in range(replicates):
            series = simulate_host_vector_series(
                climate,
                species_name=species_name,
                seed=seed + replicate,
                importations_per_week=importations_per_week,
            )
            peak = int(series["infectious_hosts"].max())
            peaks.append(peak)
            fadeouts.append(
                int(
                    series["infectious_hosts"].tail(4).sum() == 0
                    and series["exposed_hosts"].tail(4).sum() == 0
                    and series["infectious_vectors"].tail(4).sum() == 0
                    and series["exposed_vectors"].tail(4).sum() == 0
                )
            )
        established = sum(peak >= establishment_threshold for peak in peaks)
        summaries[species_name] = {
            "species": SPECIES[species_name].name,
            "replicates": replicates,
            "establishment_threshold_peak_infectious_hosts": establishment_threshold,
            "estimated_establishment_probability": round(established / replicates, 4),
            "establishment_probability_95pct_wilson_interval": [
                round(value, 4) for value in wilson_interval(established, replicates)
            ],
            "estimated_end_of_series_fadeout_probability": round(
                sum(fadeouts) / replicates, 4
            ),
            "median_peak_infectious_hosts": float(np.median(peaks)),
        }
    return summaries


def audit_open_surveillance_csv(
    csv_path: str | Path, date_column: str, cases_column: str
) -> dict:
    """Validate and summarize an open date/case CSV without inferring true cases."""
    data = pd.read_csv(csv_path)
    missing_columns = {date_column, cases_column} - set(data.columns)
    if missing_columns:
        raise ValueError(f"CSV is missing required columns: {sorted(missing_columns)}")
    dates = pd.to_datetime(data[date_column], errors="coerce", utc=True).dt.tz_localize(
        None
    )
    cases = pd.to_numeric(data[cases_column], errors="coerce")
    valid = dates.notna() & cases.notna() & (cases >= 0) & (cases % 1 == 0)
    if not valid.any():
        raise ValueError("No valid non-negative case counts with parseable dates.")
    weekly = pd.DataFrame({"date": dates[valid], "cases": cases[valid]})
    weekly["week_start"] = weekly["date"].dt.to_period("W").dt.start_time
    aggregated = weekly.groupby("week_start")["cases"].sum()
    complete_weeks = pd.date_range(
        aggregated.index.min(), aggregated.index.max(), freq="W-MON"
    )
    aligned = aggregated.reindex(complete_weeks)
    return {
        "source_file": str(csv_path),
        "input_rows": int(len(data)),
        "valid_rows": int(valid.sum()),
        "invalid_rows": int((~valid).sum()),
        "first_week": str(aggregated.index.min().date()),
        "last_week": str(aggregated.index.max().date()),
        "weeks_with_observations": int(aligned.notna().sum()),
        "weeks_without_observations": int(aligned.isna().sum()),
        "reported_cases_total": int(aggregated.sum()),
        "interpretation": (
            "Reported-case data only: latent incidence and reporting probability "
            "are not identifiable from this audit alone."
        ),
    }


def audit_opendengue_csv(
    csv_path: str | Path, country: str, version: str = "1.4"
) -> dict:
    """Audit one country's weekly national OpenDengue series without imputation."""
    data = pd.read_csv(csv_path, low_memory=False)
    required = {
        "adm_0_name",
        "calendar_start_date",
        "calendar_end_date",
        "dengue_total",
        "T_res",
    }
    missing_columns = required - set(data.columns)
    if missing_columns:
        raise ValueError(f"OpenDengue CSV is missing columns: {sorted(missing_columns)}")
    selected = data.loc[
        data["adm_0_name"].astype("string").str.casefold()
        == country.strip().casefold()
    ]
    weekly = selected.loc[
        selected["T_res"].astype("string").str.casefold() == "week"
    ].copy()
    if weekly.empty:
        raise ValueError(f"No weekly OpenDengue records found for {country!r}.")
    starts = pd.to_datetime(weekly["calendar_start_date"], errors="coerce")
    ends = pd.to_datetime(weekly["calendar_end_date"], errors="coerce")
    cases = pd.to_numeric(weekly["dengue_total"], errors="coerce")
    valid = (
        starts.notna()
        & ends.notna()
        & cases.notna()
        & (cases >= 0)
        & (cases % 1 == 0)
    )
    weekly = pd.DataFrame(
        {"start": starts[valid], "end": ends[valid], "cases": cases[valid]}
    ).sort_values("start")
    if weekly.empty:
        raise ValueError(f"No valid weekly case counts found for {country!r}.")
    actual_weeks = pd.DatetimeIndex(weekly["start"].drop_duplicates())
    expected_weeks = pd.date_range(
        actual_weeks.min(), actual_weeks.max(), freq="7D"
    )
    missing_weeks = expected_weeks.difference(actual_weeks)
    return {
        "dataset": "OpenDengue national extract",
        "version": version,
        "country": country,
        "input_rows_for_country": int(len(selected)),
        "weekly_rows": int(len(weekly)),
        "non_weekly_rows_for_country": int(len(selected) - len(weekly)),
        "invalid_weekly_rows": int((~valid).sum()),
        "duplicate_week_start_rows": int(weekly["start"].duplicated().sum()),
        "intervals_not_seven_days": int(
            ((weekly["end"] - weekly["start"]).dt.days != 6).sum()
        ),
        "temporal_resolution_counts": {
            str(key): int(value)
            for key, value in selected["T_res"].value_counts(dropna=False).items()
        },
        "first_week_start": str(weekly["start"].min().date()),
        "last_week_start": str(weekly["start"].max().date()),
        "calendar_weeks_without_weekly_resolution_record": int(len(missing_weeks)),
        "reported_cases_total": int(weekly["cases"].sum()),
        "source": (
            "https://github.com/OpenDengue/master-repo/tree/"
            f"{OPENDENGUE_SOURCE_REVISION}/data/releases/V1.4"
        ),
        "source_csv_url": (
            "https://github.com/OpenDengue/master-repo/raw/"
            f"{OPENDENGUE_SOURCE_REVISION}/data/releases/V1.4/"
            "National_extract_V1_4.zip"
        ),
        "license": "CC BY-SA 4.0",
        "citation": (
            "Clarke J, Lim A, Gupte P, et al. A global dataset of publicly "
            "available dengue case count data. Sci Data. 2024;11:296. "
            "OpenDengue data version 1.4, Figshare DOI: 10.6084/m9.figshare.24259573."
        ),
        "interpretation": (
            "Reported dengue counts are not latent infections. Calendar weeks "
            "without a weekly-resolution row may have a monthly/yearly record; "
            "they are not necessarily missing data. This audit does not estimate "
            "under-reporting or establish climate causality."
        ),
    }


def _write_outputs(
    outdir: Path,
    weeks: int,
    replicates: int,
    seed: int,
    observation_model: str,
    dispersion: float,
    importations_per_week: float,
) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    climate = generate_synthetic_climate(weeks, seed)
    series = simulate_host_vector_series(
        climate, seed=seed, importations_per_week=importations_per_week
    )
    reports = observe_incidence(
        series["true_incidence"].to_numpy(),
        delay_weeks=2,
        model=observation_model,
        dispersion=dispersion,
        seed=seed,
    )
    series["reported_cases"] = reports[: len(series)]
    series["reporting_probability_assumed"] = 0.28
    series["reporting_delay_weeks_assumed"] = 2
    posterior = (
        estimate_reporting_delay_posterior(
            series["true_incidence"].to_numpy(),
            reports,
            max_delay_weeks=min(8, len(reports) - len(series)),
            seed=seed,
        )
        if observation_model == "binomial"
        else None
    )
    simulation = run_monte_carlo(
        climate,
        replicates=replicates,
        seed=seed,
        importations_per_week=importations_per_week,
    )
    series.to_csv(outdir / "models_pilot_synthetic_series.csv", index=False)
    summary = {
        "status": "synthetic proof-of-concept; not calibrated or for forecasting",
        "seed": seed,
        "weeks": weeks,
        "simulation_parameters": {
            "host_population": 100_000,
            "importations_per_week": importations_per_week,
            "establishment_threshold_peak_infectious_hosts": 25,
        },
        "species_parameters": {
            name: asdict(parameters) for name, parameters in SPECIES.items()
        },
        "monte_carlo": simulation,
        "observation_model": {
            "family": observation_model,
            "negative_binomial_dispersion": (
                dispersion if observation_model == "negative_binomial" else None
            ),
            "reporting_probability_assumed": 0.28,
            "fixed_delay_weeks_assumed": 2,
            "bayesian_delay_reporting_posterior": posterior,
            "posterior_note": (
                None
                if posterior is not None
                else "Beta-Binomial conjugate inference is currently implemented for Binomial observations only."
            ),
            "reports_after_simulation_horizon": int(reports[len(series) :].sum()),
        },
    }
    (outdir / "models_pilot_audit_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weeks", type=int, default=156)
    parser.add_argument("--replicates", type=int, default=100)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--outdir", type=Path, default=Path("."))
    parser.add_argument(
        "--observation-model",
        choices=("binomial", "negative_binomial"),
        default="binomial",
    )
    parser.add_argument("--nb-dispersion", type=float, default=10.0)
    parser.add_argument("--importations-per-week", type=float, default=0.03)
    parser.add_argument("--observed-csv", type=Path)
    parser.add_argument("--date-column", default="date")
    parser.add_argument("--cases-column", default="cases")
    parser.add_argument("--opendengue-csv", type=Path)
    parser.add_argument("--country", default="COLOMBIA")
    parser.add_argument(
        "--audit-only",
        action="store_true",
        help="Skip synthetic simulations and only write requested source audits.",
    )
    args = parser.parse_args()
    if args.audit_only and not (args.observed_csv or args.opendengue_csv):
        parser.error("--audit-only requires --observed-csv or --opendengue-csv.")
    if args.audit_only:
        args.outdir.mkdir(parents=True, exist_ok=True)
    else:
        _write_outputs(
            args.outdir,
            args.weeks,
            args.replicates,
            args.seed,
            args.observation_model,
            args.nb_dispersion,
            args.importations_per_week,
        )
    if args.observed_csv:
        audit = audit_open_surveillance_csv(
            args.observed_csv, args.date_column, args.cases_column
        )
        destination = args.outdir / "open_data_audit_summary.json"
        destination.write_text(json.dumps(audit, indent=2), encoding="utf-8")
        print(json.dumps(audit, indent=2))
    if args.opendengue_csv:
        audit = audit_opendengue_csv(args.opendengue_csv, args.country)
        destination = args.outdir / "opendengue_audit_summary.json"
        destination.write_text(json.dumps(audit, indent=2), encoding="utf-8")
        print(json.dumps(audit, indent=2))
    action = "audit outputs" if args.audit_only else "pilot outputs"
    print(f"Wrote {action} to {args.outdir}")


if __name__ == "__main__":
    main()
