import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from dataclasses import replace

from models_pilot_mechanistic import (
    SPECIES,
    compare_vaccination_paired,
    host_force_of_infection,
    run_introduction_experiment,
    serology_anchored_reporting_posterior,
    audit_open_surveillance_csv,
    audit_opendengue_csv,
    estimate_reporting_delay_posterior,
    generate_synthetic_climate,
    observe_incidence,
    run_monte_carlo,
    simulate_host_vector_series,
    thermal_performance,
)


class ThermalResponseTests(unittest.TestCase):
    def test_curve_is_zero_at_bounds_and_one_at_optimum(self):
        self.assertEqual(thermal_performance(10, 10, 29, 40), 0)
        self.assertEqual(thermal_performance(40, 10, 29, 40), 0)
        self.assertAlmostEqual(thermal_performance(29, 10, 29, 40), 1)

    def test_species_have_distinct_temperature_optima(self):
        self.assertNotEqual(
            SPECIES["ae_aegypti"].t_opt_c, SPECIES["ae_albopictus"].t_opt_c
        )


class SimulationTests(unittest.TestCase):
    def test_simulation_is_reproducible_and_compartments_are_valid(self):
        climate = generate_synthetic_climate(24, seed=7)
        first = simulate_host_vector_series(climate, seed=9)
        second = simulate_host_vector_series(climate, seed=9)
        pd.testing.assert_frame_equal(first, second)
        host_columns = [
            "susceptible_hosts",
            "exposed_hosts",
            "infectious_hosts",
            "recovered_hosts",
            "vaccine_protected_hosts",
        ]
        self.assertTrue((first[host_columns] >= 0).all().all())
        self.assertTrue((first[host_columns].sum(axis=1) == 100_000).all())

    def test_monte_carlo_returns_bounded_probabilities(self):
        result = run_monte_carlo(generate_synthetic_climate(16), replicates=3)
        self.assertEqual(set(result), set(SPECIES))
        for summary in result.values():
            self.assertTrue(0 <= summary["estimated_establishment_probability"] <= 1)
            low, high = summary["establishment_probability_95pct_wilson_interval"]
            self.assertLessEqual(low, high)


class ObservationTests(unittest.TestCase):
    def test_binomial_observation_applies_requested_delay(self):
        incidence = np.array([0, 10, 0, 5])
        reports = observe_incidence(
            incidence, reporting_probability=1, delay_weeks=2, seed=5
        )
        np.testing.assert_array_equal(reports, [0, 0, 0, 10, 0, 5])

    def test_beta_binomial_grid_recovers_simulated_delay_and_reporting(self):
        incidence = np.array([10, 100, 5, 80, 20, 120, 15, 70, 8, 90])
        reports = observe_incidence(
            incidence, reporting_probability=0.45, delay_weeks=2, seed=12
        )
        posterior = estimate_reporting_delay_posterior(
            incidence, np.pad(reports, (0, 2)), max_delay_weeks=4, draws=4_000, seed=1
        )
        probabilities = posterior["delay_probabilities_weeks"]
        self.assertGreater(probabilities["2"], 0.95)
        self.assertAlmostEqual(
            posterior["reporting_probability_posterior_mean"], 0.45, delta=0.12
        )

    def test_negative_binomial_observation_is_supported(self):
        reports = observe_incidence(
            [10, 20, 0],
            reporting_probability=0.4,
            delay_weeks=1,
            model="negative_binomial",
            seed=2,
        )
        self.assertEqual(len(reports), 4)
        self.assertTrue((reports >= 0).all())

    def test_fractional_incidence_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "integer counts"):
            observe_incidence([1.5, 2])


class OpenDataTests(unittest.TestCase):
    def test_csv_audit_reports_invalid_rows_and_week_gaps(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "open_cases.csv"
            pd.DataFrame(
                {
                    "reported_on": ["2024-01-02", "2024-01-16", "not-a-date"],
                    "case_total": [3, 7, 2],
                }
            ).to_csv(path, index=False)
            audit = audit_open_surveillance_csv(path, "reported_on", "case_total")
        self.assertEqual(audit["valid_rows"], 2)
        self.assertEqual(audit["invalid_rows"], 1)
        self.assertEqual(audit["reported_cases_total"], 10)
        self.assertIn("not identifiable", audit["interpretation"])

    def test_opendengue_audit_filters_country_and_counts_weekly_gaps(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "national_extract.csv"
            pd.DataFrame(
                {
                    "adm_0_name": ["COLOMBIA", "COLOMBIA", "PERU"],
                    "calendar_start_date": [
                        "2024-01-07",
                        "2024-01-21",
                        "2024-01-07",
                    ],
                    "calendar_end_date": [
                        "2024-01-13",
                        "2024-01-27",
                        "2024-01-13",
                    ],
                    "dengue_total": [12, 25, 100],
                    "T_res": ["Week", "Week", "Week"],
                }
            ).to_csv(path, index=False)
            audit = audit_opendengue_csv(path, "Colombia")
        self.assertEqual(audit["weekly_rows"], 2)
        self.assertEqual(audit["reported_cases_total"], 37)
        self.assertEqual(audit["calendar_weeks_without_weekly_resolution_record"], 1)
        self.assertEqual(audit["license"], "CC BY-SA 4.0")


class ForceOfInfectionTests(unittest.TestCase):
    def test_force_scales_with_infectious_vectors_and_host_population(self):
        base = host_force_of_infection(2.0, 0.25, 100, 10_000)
        self.assertAlmostEqual(host_force_of_infection(2.0, 0.25, 200, 10_000), 2 * base)
        self.assertAlmostEqual(host_force_of_infection(2.0, 0.25, 100, 20_000), base / 2)
        self.assertEqual(host_force_of_infection(2.0, 0.25, 0, 10_000), 0.0)

    def test_more_vectors_per_host_raises_local_transmission(self):
        climate = generate_synthetic_climate(104, seed=3)

        def mean_local(ratio: float) -> float:
            SPECIES["_test"] = replace(SPECIES["ae_aegypti"], vector_host_ratio=ratio)
            try:
                return float(
                    np.mean(
                        [
                            simulate_host_vector_series(
                                climate, species_name="_test", seed=200 + i
                            )["local_infections"].sum()
                            for i in range(25)
                        ]
                    )
                )
            finally:
                del SPECIES["_test"]

        self.assertGreater(mean_local(3.0), mean_local(0.5))


class ImmunityVaccinationIntroductionTests(unittest.TestCase):
    def test_initial_immunity_and_vaccination_are_accounted_for(self):
        climate = generate_synthetic_climate(8, seed=1)
        series = simulate_host_vector_series(
            climate,
            initial_immune_fraction=0.3,
            vaccination_coverage=0.5,
            vaccine_efficacy=0.8,
            initial_infectious=0,
            importations_per_week=0.0,
        )
        first = series.iloc[0]
        self.assertEqual(first["recovered_hosts"], 30_000)
        self.assertEqual(first["vaccine_protected_hosts"], 28_000)
        host_columns = [
            "susceptible_hosts",
            "exposed_hosts",
            "infectious_hosts",
            "recovered_hosts",
            "vaccine_protected_hosts",
        ]
        self.assertTrue((series[host_columns].sum(axis=1) == 100_000).all())

    def test_no_seeding_means_no_local_infection(self):
        series = simulate_host_vector_series(
            generate_synthetic_climate(40, seed=2),
            initial_infectious=0,
            importations_per_week=0.0,
        )
        self.assertEqual(int(series["local_infections"].sum()), 0)
        self.assertEqual(int(series["imported_infections"].sum()), 0)

    def test_scheduled_introduction_is_recorded_in_requested_week(self):
        series = simulate_host_vector_series(
            generate_synthetic_climate(20, seed=2),
            initial_infectious=0,
            importations_per_week=0.0,
            introduction_schedule=[(5, 3)],
        )
        self.assertEqual(int(series.loc[5, "imported_infections"]), 3)
        self.assertEqual(int(series["imported_infections"].sum()), 3)

    def test_invalid_scenario_arguments_are_rejected(self):
        climate = generate_synthetic_climate(8)
        with self.assertRaises(ValueError):
            simulate_host_vector_series(climate, initial_immune_fraction=1.0)
        with self.assertRaises(ValueError):
            simulate_host_vector_series(climate, vaccination_coverage=1.2)
        with self.assertRaises(ValueError):
            simulate_host_vector_series(climate, introduction_schedule=[(-1, 1)])

    def test_immunity_lowers_outbreak_size_on_average(self):
        climate = generate_synthetic_climate(104, seed=5)
        naive = run_introduction_experiment(climate, replicates=30, seed=10)
        immune = run_introduction_experiment(
            climate, replicates=30, seed=10, immune_fraction=0.9
        )
        self.assertGreater(
            naive["mean_local_infections_all_replicates"],
            immune["mean_local_infections_all_replicates"],
        )

    def test_experiment_probabilities_are_bounded_and_nested(self):
        result = run_introduction_experiment(
            generate_synthetic_climate(52, seed=4), replicates=10, thresholds=(5, 50)
        )
        by_threshold = result["sustained_transmission_by_local_infection_threshold"]
        self.assertTrue(0 <= by_threshold["50"]["probability"] <= 1)
        self.assertLessEqual(
            by_threshold["50"]["probability"], by_threshold["5"]["probability"]
        )
        self.assertLessEqual(
            by_threshold["5"]["probability"], result["probability_any_local_infection"]
        )

    def test_paired_vaccination_comparison_reports_averted_infections(self):
        result = compare_vaccination_paired(
            generate_synthetic_climate(104, seed=5), replicates=20, seed=10
        )
        self.assertGreaterEqual(result["mean_infections_averted_per_replicate"], 0)


class ClimateOptionTests(unittest.TestCase):
    def test_temperate_profile_is_cooler_and_tropical_default_is_unchanged(self):
        tropical = generate_synthetic_climate(104, seed=1)
        pd.testing.assert_frame_equal(
            tropical, generate_synthetic_climate(104, seed=1, profile="tropical")
        )
        temperate = generate_synthetic_climate(104, seed=1, profile="temperate")
        self.assertLess(temperate["temp_c"].mean(), tropical["temp_c"].mean() - 5)
        with self.assertRaises(ValueError):
            generate_synthetic_climate(10, profile="polar")

    def test_lags_shift_the_effective_climate_not_the_observed_one(self):
        climate = generate_synthetic_climate(30, seed=6)
        series = simulate_host_vector_series(
            climate, temp_lag_weeks=3, rain_lag_weeks=5
        )
        np.testing.assert_allclose(series["temp_c"], climate["temp_c"])
        np.testing.assert_allclose(
            series["temp_c_effective"].iloc[3:].to_numpy(),
            climate["temp_c"].iloc[:-3].to_numpy(),
        )
        np.testing.assert_allclose(
            series["rain_mm_effective"].iloc[5:].to_numpy(),
            climate["rain_mm"].iloc[:-5].to_numpy(),
        )
        with self.assertRaises(ValueError):
            simulate_host_vector_series(climate, temp_lag_weeks=-1)


class SerologyAnchorTests(unittest.TestCase):
    def test_serosurvey_identifies_reporting_probability(self):
        # 20% attack rate, 20,000 infections, 28% reported -> 5,600 reports.
        result = serology_anchored_reporting_posterior(
            reported_cases_total=5_600,
            host_population=100_000,
            seropositive=400,
            sample_size=2_000,
            seed=1,
        )
        self.assertEqual(result["status"], "ok")
        low, high = result["reporting_probability_95pct_interval"]
        self.assertLess(low, 0.28)
        self.assertGreater(high, 0.28)

    def test_inconsistent_inputs_are_flagged_not_forced(self):
        result = serology_anchored_reporting_posterior(
            reported_cases_total=90_000,
            host_population=100_000,
            seropositive=20,
            sample_size=2_000,
        )
        self.assertNotEqual(result["status"], "ok")

    def test_invalid_inputs_are_rejected(self):
        with self.assertRaises(ValueError):
            serology_anchored_reporting_posterior(10, 1000, 30, 20)


if __name__ == "__main__":
    unittest.main()

