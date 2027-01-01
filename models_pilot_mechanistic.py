"""Illustrative stochastic host-vector and surveillance-observation pilot.

Thermal and transmission parameters are transparent placeholders, not calibrated
estimates. The model is intended for workflow prototyping and sensitivity tests.
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from typing import Sequence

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
# Symptomatic probability used in Hyolim Kang's CHIK_vaccine_impact repository
# (chikungunya, Brazil). Carried here only as an illustrative default so the
# burden layer has the same structure; it is not validated for other settings.
ILLUSTRATIVE_SYMPTOMATIC_FRACTION = 0.524


def host_force_of_infection(
    weekly_bites_per_vector: float,
    transmission_vector_to_host: float,
    infectious_vectors: int,
    host_population: int,
) -> float:
    """Weekly per-susceptible-host force of infection (Ross-Macdonald form).

    Total infectious bites per week are ``weekly_bites_per_vector *
    infectious_vectors``; they are shared across ``host_population`` hosts.
    The denominator must be the host population, so that vector abundance per
    host (and hence rainfall/temperature effects on capacity) raises risk.
    """
    if host_population < 1:
        raise ValueError("host_population must be positive.")
    return (
        weekly_bites_per_vector
        * transmission_vector_to_host
        * infectious_vectors
        / host_population
    )


def _lagged(values: np.ndarray, lag_weeks: int) -> np.ndarray:
    """Shift a series forward by ``lag_weeks`` (value at t is the value at t-lag)."""
    if lag_weeks < 0:
        raise ValueError("Lags must be non-negative integers.")
    if lag_weeks == 0:
        return values
    shifted = np.empty_like(values)
    shifted[:lag_weeks] = values[0]
    shifted[lag_weeks:] = values[:-lag_weeks] if lag_weeks < len(values) else values[0]
    return shifted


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


def generate_synthetic_climate(
    n_weeks: int = 156, seed: int = 42, profile: str = "tropical"
) -> pd.DataFrame:
    """Create a reproducible seasonal climate series for pipeline tests.

    ``tropical`` is the original warm, wet-season profile. ``temperate`` is a
    cold-winter / warm-summer profile (week 0 = early January, warmest around
    week 29) used only to illustrate seasonal emergence windows in non-endemic
    settings such as parts of Europe and East Asia. Neither is real weather.
    """
    if n_weeks < 1:
        raise ValueError("n_weeks must be positive.")
    if profile not in {"tropical", "temperate"}:
        raise ValueError("profile must be 'tropical' or 'temperate'.")
    rng = np.random.default_rng(seed)
    week = np.arange(n_weeks)
    if profile == "tropical":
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
    else:
        temperature = (
            13.0
            + 10.0 * np.sin(2 * np.pi * (week - 16) / 52)
            + rng.normal(0, 1.2, n_weeks)
        )
        rainfall = np.maximum(
            0,
            30
            + 15 * np.sin(2 * np.pi * (week - 22) / 52)
            + rng.gamma(2.0, 8.0, n_weeks),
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
    *,
    initial_infectious: int = 2,
    initial_immune_fraction: float = 0.0,
    vaccination_coverage: float = 0.0,
    vaccine_efficacy: float = 0.8,
    introduction_schedule: Sequence[tuple[int, int]] | None = None,
    temp_lag_weeks: int = 0,
    rain_lag_weeks: int = 0,
    species_parameters: SpeciesParameters | None = None,
) -> pd.DataFrame:
    """Simulate weekly stochastic host and mosquito infection compartments.

    Beyond the original arguments, the keyword-only options represent the
    quantities named in the project objectives: prior population immunity
    (``initial_immune_fraction``), pre-season vaccination as all-or-nothing
    protection of susceptibles (``vaccination_coverage`` x ``vaccine_efficacy``),
    explicit single introductions (``introduction_schedule`` of (week, cases)),
    and pre-specified climate lags. Defaults reproduce the original set-up.
    """
    if species_parameters is None:
        if species_name not in SPECIES:
            raise ValueError(
                f"Unknown species {species_name!r}; choose from {list(SPECIES)}."
            )
        species = SPECIES[species_name]
    else:
        species = species_parameters
    if host_population < 2 or importations_per_week < 0:
        raise ValueError("Population must be at least two and importations non-negative.")
    if not 0 <= initial_immune_fraction < 1:
        raise ValueError("initial_immune_fraction must be in [0, 1).")
    if not 0 <= vaccination_coverage <= 1 or not 0 <= vaccine_efficacy <= 1:
        raise ValueError("vaccination_coverage and vaccine_efficacy must be in [0, 1].")
    if not 0 <= initial_infectious <= host_population:
        raise ValueError("initial_infectious must be between 0 and the host population.")
    schedule: dict[int, int] = {}
    for week_index, cases in introduction_schedule or ():
        if week_index < 0 or cases < 0:
            raise ValueError("Introduction weeks and sizes must be non-negative.")
        schedule[int(week_index)] = schedule.get(int(week_index), 0) + int(cases)
    if not {"temp_c", "rain_mm"}.issubset(climate.columns):
        raise ValueError("Climate data must include temp_c and rain_mm columns.")
    if climate.empty or not np.isfinite(
        climate[["temp_c", "rain_mm"]].to_numpy(dtype=float)
    ).all():
        raise ValueError("Climate data must contain finite temperature and rainfall.")

    rng = np.random.default_rng(seed)
    temperatures = _lagged(climate["temp_c"].to_numpy(dtype=float), temp_lag_weeks)
    rainfalls = _lagged(climate["rain_mm"].to_numpy(dtype=float), rain_lag_weeks)
    observed_temperature = climate["temp_c"].to_numpy(dtype=float)
    observed_rainfall = climate["rain_mm"].to_numpy(dtype=float)
    week_labels = (
        climate["week"].to_numpy() if "week" in climate.columns else np.arange(len(climate))
    )

    recovered_h = int(round(initial_immune_fraction * host_population))
    infectious_h = initial_infectious
    vaccinated_h = int(
        round(
            vaccination_coverage
            * vaccine_efficacy
            * max(0, host_population - recovered_h - infectious_h)
        )
    )
    susceptible_h = host_population - infectious_h - recovered_h - vaccinated_h
    exposed_h = 0
    susceptible_v, exposed_v, infectious_v = 0, 0, 0
    records: list[dict[str, int | float]] = []

    for step in range(len(climate)):
        temperature = float(temperatures[step])
        rainfall = max(0.0, float(rainfalls[step]))
        development, biting, survival = _thermal_responses(temperature, species)
        rainfall_factor = float(np.clip(0.35 + rainfall / 120.0, 0.2, 1.5))
        habitat_suitability = development * rainfall_factor
        vector_capacity = int(
            round(host_population * species.vector_host_ratio * habitat_suitability)
        )

        if susceptible_v + exposed_v + infectious_v == 0 and vector_capacity > 0:
            susceptible_v = int(rng.binomial(vector_capacity, 0.98))

        weekly_bites = species.daily_biting_rate_at_optimum * 7 * biting
        force_h = host_force_of_infection(
            weekly_bites,
            species.transmission_vector_to_host,
            infectious_v,
            host_population,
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
            susceptible_h - new_exposed_h, int(rng.poisson(importations_per_week))
        )
        imported += min(
            susceptible_h - new_exposed_h - imported, schedule.get(step, 0)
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
                "week": int(week_labels[step]),
                "temp_c": float(observed_temperature[step]),
                "rain_mm": float(observed_rainfall[step]),
                "temp_c_effective": temperature,
                "rain_mm_effective": rainfall,
                "thermal_development": development,
                "thermal_biting": biting,
                "thermal_survival": survival,
                "vector_capacity": vector_capacity,
                "susceptible_hosts": susceptible_h,
                "exposed_hosts": exposed_h,
                "infectious_hosts": infectious_h,
                "recovered_hosts": recovered_h,
                "vaccine_protected_hosts": vaccinated_h,
                "susceptible_vectors": susceptible_v,
                "exposed_vectors": exposed_v,
                "infectious_vectors": infectious_v,
                "imported_infections": imported,
                "local_infections": new_exposed_h,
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


def _introduction_replicates(
    climate: pd.DataFrame,
    species_name: str,
    introduction_week: int,
    introduction_size: int,
    replicates: int,
    seed: int,
    immune_fraction: float,
    vaccination_coverage: float,
    vaccine_efficacy: float,
    temp_lag_weeks: int,
    rain_lag_weeks: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Run replicate single-introduction simulations.

    Returns per-replicate total locally acquired infections and a
    (replicates x weeks) array of cumulative local infections.
    """
    totals = np.zeros(replicates, dtype=int)
    cumulative = np.zeros((replicates, len(climate)), dtype=int)
    for replicate in range(replicates):
        series = simulate_host_vector_series(
            climate,
            species_name=species_name,
            seed=seed + replicate,
            importations_per_week=0.0,
            initial_infectious=0,
            initial_immune_fraction=immune_fraction,
            vaccination_coverage=vaccination_coverage,
            vaccine_efficacy=vaccine_efficacy,
            introduction_schedule=[(introduction_week, introduction_size)],
            temp_lag_weeks=temp_lag_weeks,
            rain_lag_weeks=rain_lag_weeks,
        )
        running = series["local_infections"].cumsum().to_numpy()
        cumulative[replicate] = running
        totals[replicate] = int(running[-1])
    return totals, cumulative


def run_introduction_experiment(
    climate: pd.DataFrame,
    species_name: str = "ae_aegypti",
    introduction_week: int = 10,
    introduction_size: int = 1,
    replicates: int = 100,
    seed: int = 42,
    immune_fraction: float = 0.0,
    vaccination_coverage: float = 0.0,
    vaccine_efficacy: float = 0.8,
    thresholds: Sequence[int] = (10, 25, 100),
    symptomatic_fraction: float = ILLUSTRATIVE_SYMPTOMATIC_FRACTION,
    temp_lag_weeks: int = 0,
    rain_lag_weeks: int = 0,
    host_population: int = 100_000,
) -> dict:
    """Does a single viral introduction lead to sustained local transmission?

    Summarises, over stochastic replicates, the probability of any local
    transmission, the probability of reaching several local-infection
    thresholds ('sustained' is not a biological constant, so several are
    reported), time from introduction to each threshold, outbreak magnitude
    among replicates that reach it, and a symptomatic-case burden translation.
    """
    if replicates < 1 or not thresholds or min(thresholds) < 1:
        raise ValueError("replicates and thresholds must be positive.")
    if introduction_size < 1 or not 0 <= introduction_week < len(climate):
        raise ValueError("Introduction must be at least one case within the series.")
    if not 0 <= symptomatic_fraction <= 1:
        raise ValueError("symptomatic_fraction must be in [0, 1].")
    totals, cumulative = _introduction_replicates(
        climate,
        species_name,
        introduction_week,
        introduction_size,
        replicates,
        seed,
        immune_fraction,
        vaccination_coverage,
        vaccine_efficacy,
        temp_lag_weeks,
        rain_lag_weeks,
    )
    any_local = int((totals >= 1).sum())
    by_threshold = {}
    for threshold in sorted(set(int(value) for value in thresholds)):
        reached = cumulative[:, -1] >= threshold
        weeks_to_threshold = [
            int(np.argmax(row >= threshold)) - introduction_week
            for row in cumulative[reached]
        ]
        by_threshold[str(threshold)] = {
            "probability": round(int(reached.sum()) / replicates, 4),
            "wilson_95pct_interval": [
                round(value, 4) for value in wilson_interval(int(reached.sum()), replicates)
            ],
            "median_weeks_from_introduction": (
                float(np.median(weeks_to_threshold)) if weeks_to_threshold else None
            ),
            "median_final_local_infections_if_reached": (
                float(np.median(totals[reached])) if reached.any() else None
            ),
        }
    return {
        "species": SPECIES[species_name].name,
        "introduction_week": introduction_week,
        "introduction_size": introduction_size,
        "replicates": replicates,
        "immune_fraction": immune_fraction,
        "vaccination_coverage": vaccination_coverage,
        "vaccine_efficacy": vaccine_efficacy,
        "probability_any_local_infection": round(any_local / replicates, 4),
        "sustained_transmission_by_local_infection_threshold": by_threshold,
        "mean_local_infections_all_replicates": round(float(totals.mean()), 2),
        "attack_rate_mean": round(float(totals.mean()) / host_population, 5),
        "mean_symptomatic_cases_all_replicates": round(
            float(totals.mean()) * symptomatic_fraction, 2
        ),
        "symptomatic_fraction_assumed": symptomatic_fraction,
    }


def compare_vaccination_paired(
    climate: pd.DataFrame,
    species_name: str = "ae_aegypti",
    introduction_week: int = 10,
    introduction_size: int = 1,
    replicates: int = 100,
    seed: int = 42,
    immune_fraction: float = 0.0,
    vaccination_coverage: float = 0.5,
    vaccine_efficacy: float = 0.8,
    temp_lag_weeks: int = 0,
    rain_lag_weeks: int = 0,
) -> dict:
    """Paired no-vaccination vs vaccination counterfactual on shared seeds.

    Each replicate uses the same seed in both arms. With stochastic binomial
    draws the two trajectories diverge once their state sizes differ, so the
    coupling is only partial (it is not exact common-random-numbers).
    """
    common = dict(
        climate=climate,
        species_name=species_name,
        introduction_week=introduction_week,
        introduction_size=introduction_size,
        replicates=replicates,
        seed=seed,
        immune_fraction=immune_fraction,
        vaccine_efficacy=vaccine_efficacy,
        temp_lag_weeks=temp_lag_weeks,
        rain_lag_weeks=rain_lag_weeks,
    )
    baseline, _ = _introduction_replicates(vaccination_coverage=0.0, **common)
    vaccinated, _ = _introduction_replicates(
        vaccination_coverage=vaccination_coverage, **common
    )
    averted = baseline - vaccinated
    return {
        "species": SPECIES[species_name].name,
        "replicates": replicates,
        "vaccination_coverage": vaccination_coverage,
        "vaccine_efficacy": vaccine_efficacy,
        "mean_local_infections_no_vaccination": round(float(baseline.mean()), 2),
        "mean_local_infections_vaccination": round(float(vaccinated.mean()), 2),
        "mean_infections_averted_per_replicate": round(float(averted.mean()), 2),
        "infections_averted_2_5_to_97_5_percentile": [
            round(float(value), 1) for value in np.quantile(averted, [0.025, 0.975])
        ],
        "coupling_note": (
            "Same seed in both arms; coupling is partial, so per-replicate "
            "differences include stochastic noise."
        ),
    }


def serology_anchored_reporting_posterior(
    reported_cases_total: int,
    host_population: int,
    seropositive: int,
    sample_size: int,
    symptomatic_fraction: float = 1.0,
    pre_outbreak_seroprevalence: float = 0.0,
    draws: int = 20_000,
    seed: int = 42,
) -> dict:
    """Identify the reporting probability using a post-outbreak serosurvey.

    Reported cases alone cannot separate the attack rate from the reporting
    probability. A serosurvey (binomial, with a Beta(1, 1) prior) supplies the
    attack rate, so reporting probability = reported / (infections x
    symptomatic fraction). Draws that imply a probability above 1 are
    inconsistent with the data and are discarded, and their share is reported.
    This mirrors the anchoring idea used in the supervisor's CHIK_CLIM repository
    in a much simpler, single-outbreak form; it is not that model.
    """
    if reported_cases_total < 0 or host_population < 1 or sample_size < 1:
        raise ValueError("Counts and sample sizes must be positive.")
    if not 0 <= seropositive <= sample_size:
        raise ValueError("seropositive must be between 0 and sample_size.")
    if not 0 < symptomatic_fraction <= 1 or not 0 <= pre_outbreak_seroprevalence < 1:
        raise ValueError("Invalid symptomatic fraction or baseline seroprevalence.")
    rng = np.random.default_rng(seed)
    seroprevalence = rng.beta(
        1 + seropositive, 1 + sample_size - seropositive, size=draws
    )
    attack_rate = np.clip(seroprevalence - pre_outbreak_seroprevalence, 0.0, 1.0)
    infections = attack_rate * host_population
    with np.errstate(divide="ignore", invalid="ignore"):
        reporting = reported_cases_total / (infections * symptomatic_fraction)
    consistent = np.isfinite(reporting) & (reporting <= 1.0)
    if consistent.sum() < 10:
        return {
            "status": "serosurvey and reported cases are not jointly informative",
            "share_of_draws_inconsistent_with_reporting_below_1": round(
                1 - float(consistent.mean()), 4
            ),
        }
    kept = reporting[consistent]
    return {
        "status": "ok",
        "reporting_probability_posterior_median": round(float(np.median(kept)), 4),
        "reporting_probability_95pct_interval": [
            round(float(value), 4) for value in np.quantile(kept, [0.025, 0.975])
        ],
        "attack_rate_posterior_median": round(float(np.median(attack_rate)), 5),
        "share_of_draws_inconsistent_with_reporting_below_1": round(
            1 - float(consistent.mean()), 4
        ),
        "symptomatic_fraction_assumed": symptomatic_fraction,
    }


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


EMERGENCE_SCENARIOS = {
    "non_endemic_naive_population": {"immune_fraction": 0.0, "vaccination_coverage": 0.0},
    "endemic_partial_prior_immunity": {"immune_fraction": 0.5, "vaccination_coverage": 0.0},
    "non_endemic_pre_season_vaccination": {
        "immune_fraction": 0.0,
        "vaccination_coverage": 0.5,
    },
}
# Introduction week per climate profile: spring/summer for the temperate profile
# so that the introduction meets a seasonal window of vector activity.
INTRODUCTION_WEEK = {"tropical": 10, "temperate": 26}


def _write_outputs(
    outdir: Path,
    weeks: int,
    replicates: int,
    seed: int,
    observation_model: str,
    dispersion: float,
    importations_per_week: float,
    climate_profile: str = "tropical",
    temp_lag_weeks: int = 0,
    rain_lag_weeks: int = 0,
) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    climate = generate_synthetic_climate(weeks, seed, profile=climate_profile)
    series = simulate_host_vector_series(
        climate,
        seed=seed,
        importations_per_week=importations_per_week,
        temp_lag_weeks=temp_lag_weeks,
        rain_lag_weeks=rain_lag_weeks,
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

    experiments: dict[str, dict] = {}
    for profile in ("tropical", "temperate"):
        profile_climate = generate_synthetic_climate(weeks, seed, profile=profile)
        week_of_introduction = min(INTRODUCTION_WEEK[profile], weeks - 1)
        for scenario, settings in EMERGENCE_SCENARIOS.items():
            for species_name in SPECIES:
                experiments[f"{profile}/{scenario}/{species_name}"] = (
                    run_introduction_experiment(
                        profile_climate,
                        species_name=species_name,
                        introduction_week=week_of_introduction,
                        replicates=replicates,
                        seed=seed,
                        temp_lag_weeks=temp_lag_weeks,
                        rain_lag_weeks=rain_lag_weeks,
                        **settings,
                    )
                )

    onsets = int(series["true_incidence"].sum())
    attack_rate = onsets / 100_000
    serosurvey_size = 2_000
    seropositive = int(
        np.random.default_rng(seed + 1).binomial(serosurvey_size, attack_rate)
    )
    serology_demo = {
        "note": (
            "Simulation demonstration only. Latent incidence is known here; the "
            "point is that a serosurvey makes the reporting probability "
            "identifiable where reported cases alone do not."
        ),
        "true_reporting_probability_in_simulation": 0.28,
        "reported_cases_total": int(reports.sum()),
        "serosurvey_sample_size": serosurvey_size,
        "seropositive": seropositive,
        "posterior": serology_anchored_reporting_posterior(
            int(reports.sum()),
            100_000,
            seropositive,
            serosurvey_size,
            symptomatic_fraction=1.0,
            seed=seed,
        ),
    }

    series.to_csv(outdir / "models_pilot_synthetic_series.csv", index=False)
    summary = {
        "status": "synthetic proof-of-concept; not calibrated or for forecasting",
        "seed": seed,
        "weeks": weeks,
        "simulation_parameters": {
            "host_population": 100_000,
            "importations_per_week": importations_per_week,
            "establishment_threshold_peak_infectious_hosts": 25,
            "climate_profile": climate_profile,
            "temp_lag_weeks": temp_lag_weeks,
            "rain_lag_weeks": rain_lag_weeks,
        },
        "species_parameters": {
            name: asdict(parameters) for name, parameters in SPECIES.items()
        },
        "monte_carlo": simulation,
        "emergence_experiments": {
            "design": (
                "One introduced infectious host; no other importations; "
                "'sustained' is reported at several local-infection thresholds. "
                "Scenario settings (immunity 0.5, coverage 0.5, efficacy 0.8) "
                "are illustrative, not estimates."
            ),
            "results": experiments,
        },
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
        "serology_anchor_demonstration": serology_demo,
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
    parser.add_argument(
        "--climate-profile", choices=("tropical", "temperate"), default="tropical"
    )
    parser.add_argument("--temp-lag-weeks", type=int, default=0)
    parser.add_argument("--rain-lag-weeks", type=int, default=0)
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
            args.climate_profile,
            args.temp_lag_weeks,
            args.rain_lag_weeks,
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
