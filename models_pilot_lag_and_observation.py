"""
Pre-Submission Pilot Script: Arboviral Emergence & Lag-Audit Prototype
Aligned with NU-LSHTM Joint PhD Proposal (2027/28) - Phase 1 & Phase 2 readiness.
Uses synthetic/illustrative data ONLY (no restricted or raw surveillance records).
"""

import numpy as np
import pandas as pd


def generate_synthetic_pilot_data(n_weeks: int = 156, seed: int = 42) -> pd.DataFrame:
    """Simulate weekly temperature, rainfall, reporting lag, true infections, and reported cases."""
    rng = np.random.default_rng(seed)
    weeks = np.arange(n_weeks)

    # Seasonal climate drivers (northern/subtropical-like cycle)
    temp_c = 25.0 + 4.5 * np.sin(2 * np.pi * weeks / 52.0 - 0.8) + rng.normal(0, 0.8, n_weeks)
    rain_mm = np.clip(
        45.0 + 40.0 * np.sin(2 * np.pi * weeks / 52.0 - 1.3) + rng.gamma(2.0, 12.0, n_weeks),
        0,
        None,
    )

    # Lagged climate suitability (e.g., 3-week temperature lag, 5-week rainfall lag)
    temp_lag3 = pd.Series(temp_c).shift(3).bfill().to_numpy()
    rain_lag5 = pd.Series(rain_mm).shift(5).bfill().to_numpy()

    suitability = 1.0 / (1.0 + np.exp(-(0.35 * (temp_lag3 - 26.0) + 0.012 * (rain_lag5 - 50.0))))

    # Simple discrete-time SEIR-like pilot trajectory with occasional importations
    S, E, I, R = 100000.0, 5.0, 2.0, 15000.0
    N = S + E + I + R
    true_incidence = np.zeros(n_weeks)
    reporting_prob = np.zeros(n_weeks)

    for t in range(n_weeks):
        imports = rng.poisson(lam=1.5 if (t % 52 in range(18, 36)) else 0.3)
        beta = (0.22 + 0.45 * suitability[t]) / N
        new_exp = rng.binomial(int(S), min(1.0, beta * (I + imports))) if S > 0 else 0
        new_inf = min(E, rng.poisson(0.45 * E))
        rec = min(I, rng.poisson(0.35 * I))

        S = max(0.0, S - new_exp)
        E = max(0.0, E + new_exp - new_inf)
        I = max(0.0, I + new_inf - rec + imports)
        R = min(N, R + rec)

        true_incidence[t] = new_inf + imports
        # Explicit observation process: time-varying under-reporting & surveillance noise
        reporting_prob[t] = np.clip(0.28 + 0.08 * np.sin(2 * np.pi * t / 26.0) + rng.normal(0, 0.03), 0.10, 0.55)

    reported_cases = rng.binomial(true_incidence.astype(int), reporting_prob)

    return pd.DataFrame({
        "week": weeks,
        "temp_c": np.round(temp_c, 2),
        "rain_mm": np.round(rain_mm, 2),
        "temp_lag3": np.round(temp_lag3, 2),
        "rain_lag5": np.round(rain_lag5, 2),
        "suitability": np.round(suitability, 3),
        "true_incidence": true_incidence.astype(int),
        "reporting_prob_true": np.round(reporting_prob, 3),
        "reported_cases": reported_cases.astype(int),
    })


def audit_data_quality(df: pd.DataFrame) -> dict:
    """Compute basic completeness and lag-correlation diagnostics."""
    missing_rate = df.isna().mean().to_dict()
    corr_temp_lag3 = float(df["reported_cases"].corr(df["temp_lag3"]))
    corr_rain_lag5 = float(df["reported_cases"].corr(df["rain_lag5"]))
    effective_reporting_ratio = float(df["reported_cases"].sum() / max(1, df["true_incidence"].sum()))

    return {
        "n_rows": int(len(df)),
        "missing_rate": missing_rate,
        "corr_reported_vs_temp_lag3": round(corr_temp_lag3, 4),
        "corr_reported_vs_rain_lag5": round(corr_rain_lag5, 4),
        "effective_reporting_ratio": round(effective_reporting_ratio, 4),
    }


def baseline_vs_climate_score(df: pd.DataFrame) -> dict:
    """Compare a simple lag-1 baseline against a climate-informed linear prototype."""
    y = df["reported_cases"].to_numpy(dtype=float)
    base_pred = np.roll(y, 1)
    base_pred[0] = y[0]

    # Simple design matrix for pilot check (not final Bayesian MCMC/SMC)
    X = np.column_stack([
        np.ones(len(df)),
        np.roll(y, 1),
        df["temp_lag3"].to_numpy(),
        df["rain_lag5"].to_numpy(),
    ])
    X[0, 1] = y[0]
    beta_hat, *_ = np.linalg.lstsq(X, y, rcond=None)
    clim_pred = X @ beta_hat

    mae_base = float(np.mean(np.abs(y - base_pred)))
    mae_clim = float(np.mean(np.abs(y - clim_pred)))

    return {
        "mae_persistence_baseline": round(mae_base, 3),
        "mae_climate_prototype": round(mae_clim, 3),
        "relative_mae_reduction_pct": round(100.0 * (mae_base - mae_clim) / max(1e-9, mae_base), 2),
    }


if __name__ == "__main__":
    df = generate_synthetic_pilot_data()
    audit = audit_data_quality(df)
    scores = baseline_vs_climate_score(df)

    df.to_csv("models/pilot_synthetic_series.csv", index=False)
    with open("models/pilot_audit_summary.json", "w", encoding="utf-8") as f:
        json.dump({"audit": audit, "comparison": scores}, f, indent=2)

    print("Audit Summary:", json.dumps(audit, indent=2))
    print("Model Comparison:", json.dumps(scores, indent=2))
