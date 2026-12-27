import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from models_pilot_mechanistic import (
    SPECIES,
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


if __name__ == "__main__":
    unittest.main()
