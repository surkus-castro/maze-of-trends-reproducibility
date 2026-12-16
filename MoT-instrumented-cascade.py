"""Reproduce the instrumented Maze of Trends cascade experiment.

Dependencies: Python 3.10+, NumPy, SciPy.
Run: python MoT-instrumented-cascade.py --output-dir ./mot-results

Each row in the CSV is one method and evidence version for one simulation
replicate. Measurements are stored as sufficient statistics (pulse means).
The JSON file contains aggregate and paired results and grid diagnostics.
"""

from argparse import ArgumentParser
import csv
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr
from scipy.stats import norm


GAIN_MIN, GAIN_MAX = 0.05, 0.95
SIGMA_TERMINAL, SIGMA_LOCAL, SIGMA_TARGET = 0.03, 0.09, 1.0
LOCAL_PULSES, HOLDOUT_PULSES = 4, 12
TERMINAL_PULSES = (16, 64)
SCENARIOS = {
    "Separated": np.array([0.80, 0.50, 0.20]),
    "Close": np.array([0.56, 0.50, 0.44]),
    "Tie": np.array([0.50, 0.35, 0.50]),
}
ALPHA, BASE_STEP, TOL = 0.05, 0.006, 1e-11
Z_JOINT = norm.isf(ALPHA / (2 * 5))
Z_HOLDOUT = norm.isf(ALPHA / 2)
MATCHINGS = np.array(list(permutations(range(3))))
METHODS = ("Confidence enclosure", "Plug-in roots")
VERSIONS = ("Mislabeled", "Corrected")


def terminal_coefficients(gains):
    a, b, c = gains
    return np.array([a + b + c, a*b + a*c + b*c, a*b*c])


def contributions(gain, remainder, second_coefficient):
    return (
        ndtr((remainder + gain) / SIGMA_TARGET)
        - ndtr(remainder / SIGMA_TARGET)
    ) * ndtr(second_coefficient / SIGMA_TARGET)


def ranking(lower, upper):
    if lower > TOL:
        return "P1 > P3"
    if upper < -TOL:
        return "P1 < P3"
    return "Unresolved"


def local_bands(estimate):
    radius = Z_JOINT * SIGMA_LOCAL / np.sqrt(LOCAL_PULSES)
    return np.maximum(GAIN_MIN, estimate - radius), np.minimum(GAIN_MAX, estimate + radius)


def enclosure(h_estimate, local_estimate, n_terminal, refinement=1):
    """Return a conservative enclosure of the continuous confidence region.

    Grid cells in a1 and a2 are closed. Feasible points cannot be dropped:
    each coefficient band implies a necessary interval for a3 in each cell.
    Remaining cells can still include infeasible points.
    """
    local_low, local_high = local_bands(local_estimate)
    if np.any(local_low > local_high):
        return None
    h_radius = Z_JOINT * SIGMA_TERMINAL / np.sqrt(n_terminal)
    h_low, h_high = h_estimate - h_radius, h_estimate + h_radius

    axes = []
    for lo, hi in zip(local_low, local_high):
        count = max(1, int(np.ceil((hi - lo) / BASE_STEP))) * refinement
        axes.append(np.linspace(lo, hi, count + 1))
    a_low, b_low = np.meshgrid(axes[0][:-1], axes[1][:-1], indexing="ij")
    a_high, b_high = np.meshgrid(axes[0][1:], axes[1][1:], indexing="ij")
    sum_low, sum_high = a_low + b_low, a_high + b_high
    prod_low, prod_high = a_low * b_low, a_high * b_high
    c_low = np.maximum.reduce([
        np.full_like(a_low, GAIN_MIN),
        h_low[0] - sum_high,
        (h_low[1] - prod_high) / sum_high,
        h_low[2] / prod_high,
    ]) - TOL
    c_high = np.minimum.reduce([
        np.full_like(a_low, GAIN_MAX),
        h_high[0] - sum_low,
        (h_high[1] - prod_low) / sum_low,
        h_high[2] / prod_low,
    ]) + TOL
    kept = c_low <= c_high
    if not np.any(kept):
        return None

    gains_low = np.array([a_low[kept], b_low[kept], c_low[kept]])
    gains_high = np.array([a_high[kept], b_high[kept], c_high[kept]])
    s2_low = np.maximum(h_low[1], (prod_low + sum_low * c_low)[kept]) - TOL
    s2_high = np.minimum(h_high[1], (prod_high + sum_high * c_high)[kept]) + TOL
    rem_low = gains_low[[1, 0, 0]] + gains_low[[2, 2, 1]]
    rem_high = gains_high[[1, 0, 0]] + gains_high[[2, 2, 1]]
    rem_low = np.maximum(rem_low, h_low[0] - gains_high) - TOL
    rem_high = np.minimum(rem_high, h_high[0] - gains_low) + TOL
    lower = contributions(gains_low, rem_high, s2_low).min(axis=1) - TOL
    upper = contributions(gains_high, rem_low, s2_high).max(axis=1) + TOL
    contrast = [float((gains_low[0] - gains_high[2]).min()),
                float((gains_high[0] - gains_low[2]).max())]
    return lower, upper, contrast, int(kept.sum())


def plug_in(h, local_estimate):
    """Keep all label assignments from the point-estimated H that fit local bands."""
    roots = np.roots([1.0, -h[0], h[1], -h[2]])
    if np.any(abs(roots.imag) > TOL):
        return None
    gains = roots.real
    if np.any(gains < GAIN_MIN - TOL) or np.any(gains > GAIN_MAX + TOL):
        return None
    lo, hi = local_bands(local_estimate)
    allocations = gains[MATCHINGS]
    compatible = np.all(
        (allocations[:, :2] >= lo - TOL) & (allocations[:, :2] <= hi + TOL), axis=1,
    )
    selected = allocations[compatible]
    if not len(selected):
        return None
    effects = contributions(selected, h[0] - selected, h[1])
    contrast = selected[:, 0] - selected[:, 2]
    return effects.min(axis=0), effects.max(axis=0), [contrast.min(), contrast.max()], len(selected)


def row_result(condition, n, rep, version, method, measured, fitted):
    h, local, holdout, true_gains, true_h, true_contributions = measured
    true_order = ranking(true_gains[0] - true_gains[2], true_gains[0] - true_gains[2])
    holdout_delta = holdout[0] - holdout[2]
    holdout_radius = Z_HOLDOUT * SIGMA_LOCAL * np.sqrt(2.0 / HOLDOUT_PULSES)
    holdout_order = ranking(holdout_delta - holdout_radius, holdout_delta + holdout_radius)
    trend_truth = float(np.prod(ndtr(true_h[:2] / SIGMA_TARGET)))
    trend_forecast = float(np.prod(ndtr(h[:2] / SIGMA_TARGET)))
    row = {
        "condition": condition,
        "terminal_pulses": n,
        "replicate": rep,
        "evidence_version": version,
        "method": method,
        "true_P1_vs_P3": "Tie" if true_order == "Unresolved" else true_order,
        "true_trend_probability": trend_truth,
        "terminal_only_trend_forecast": trend_forecast,
        "holdout_order": holdout_order,
        "holdout_a1_minus_a3_lower": holdout_delta - holdout_radius,
        "holdout_a1_minus_a3_upper": holdout_delta + holdout_radius,
        "fit_order": "No candidate" if fitted is None else ranking(*fitted[2]),
        "fit_a1_minus_a3_lower": None if fitted is None else fitted[2][0],
        "fit_a1_minus_a3_upper": None if fitted is None else fitted[2][1],
        "retained_cells_or_assignments": 0 if fitted is None else fitted[3],
        "local_a1_mean": local[0],
        "local_a2_mean": local[1],
    }
    covered = []
    for i in range(3):
        j = i + 1
        low, high = (None, None) if fitted is None else (fitted[0][i], fitted[1][i])
        did_cover = fitted is not None and low <= true_contributions[i] <= high
        covered.append(did_cover)
        row.update({
            f"true_a{j}": true_gains[i],
            f"true_h{j}": true_h[i],
            f"estimated_h{j}": h[i],
            f"holdout_a{j}_mean": holdout[i],
            f"true_P{j}_contribution": true_contributions[i],
            f"P{j}_lower": low,
            f"P{j}_upper": high,
            f"P{j}_covers_truth": int(did_cover),
        })
    row["all_paths_cover_truth"] = int(all(covered))
    row["decisive_order"] = int(row["fit_order"] in ("P1 > P3", "P1 < P3"))
    row["wrong_order"] = int(row["decisive_order"] and row["fit_order"] != row["true_P1_vs_P3"])
    row["jointly_decisive_holdout"] = int(row["decisive_order"] and holdout_order != "Unresolved")
    row["holdout_agreement"] = int(row["jointly_decisive_holdout"] and row["fit_order"] == holdout_order)
    return row


def draw_means(rng, mean, sigma, count):
    measurements = rng.normal(loc=mean, scale=sigma, size=(count, len(mean)))
    return measurements.mean(axis=0)


def validate_refinement(coarse, fine):
    if fine is None:
        return
    if coarse is None:
        raise AssertionError("A finer enclosure created candidates absent at the coarse resolution.")
    if np.any(fine[0] < coarse[0] - 1e-9) or np.any(fine[1] > coarse[1] + 1e-9):
        raise AssertionError("Refinement expanded the contribution bounds.")
    if fine[2][0] < coarse[2][0] - 1e-9 or fine[2][1] > coarse[2][1] + 1e-9:
        raise AssertionError("Refinement expanded the gain contrast.")


def rate_se(values):
    return float(np.std(values, ddof=1) / np.sqrt(len(values))) if len(values) > 1 else None


def summarize(rows):
    count = len(rows)
    valid = [r for r in rows if r["fit_order"] != "No candidate"]
    n_decisive = sum(r["decisive_order"] for r in rows)
    n_wrong = sum(r["wrong_order"] for r in rows)
    n_compared = sum(r["jointly_decisive_holdout"] for r in rows)
    n_agree = sum(r["holdout_agreement"] for r in rows)
    widths = [r["P1_upper"] - r["P1_lower"] for r in valid]
    coverage = [r["all_paths_cover_truth"] for r in rows]
    return {
        "replicates": count,
        "coverage": sum(coverage) / count,
        "coverage_mcse": rate_se(coverage),
        "correct_order": (n_decisive - n_wrong) / count,
        "wrong_order": n_wrong / count,
        "wrong_order_if_decisive": n_wrong / n_decisive if n_decisive else None,
        "wrong_count": n_wrong,
        "decisive_count": n_decisive,
        "unresolved": (len(valid) - n_decisive) / count,
        "no_candidate": (count - len(valid)) / count,
        "median_P1_width": float(np.median(widths)) if widths else None,
        "holdout_comparisons": n_compared,
        "holdout_agreements": n_agree,
        "holdout_agreement_if_jointly_decisive": n_agree / n_compared if n_compared else None,
        "mean_absolute_forecast_error": float(np.mean([
            abs(r["terminal_only_trend_forecast"] - r["true_trend_probability"]) for r in rows
        ])),
    }


def summarize_pairs(before, after):
    changes = [b["all_paths_cover_truth"] - a["all_paths_cover_truth"] for a, b in zip(before, after)]
    reversal = [a["fit_order"] == "P1 < P3" and b["fit_order"] == "P1 > P3"
                for a, b in zip(before, after)]
    joint = [r for do_flip, r in zip(reversal, after)
             if do_flip and r["holdout_order"] != "Unresolved"]
    return {
        "coverage_change": float(np.mean(changes)),
        "coverage_change_mcse": rate_se(changes),
        "certified_rank_reversal": float(np.mean(reversal)),
        "rank_reversal_count": int(sum(reversal)),
        "reversals_with_decisive_holdout": len(joint),
        "reversals_confirmed_by_holdout": sum(r["holdout_order"] == "P1 > P3" for r in joint),
        "max_absolute_forecast_revision": max(
            abs(a["terminal_only_trend_forecast"] - b["terminal_only_trend_forecast"])
            for a, b in zip(before, after)
        ),
    }


def run_experiment(replicates, seed, refinement_checks, output_dir):
    rng = np.random.default_rng(seed)
    output_dir.mkdir(parents=True, exist_ok=True)
    aggregate, pairs, diagnostics = [], [], []
    sample_path = output_dir / "MoT-cascade-replicates.csv"
    with sample_path.open("w", newline="", encoding="utf-8") as stream:
        writer = None
        for condition, truth in SCENARIOS.items():
            true_h = terminal_coefficients(truth)
            true_effects = contributions(truth, true_h[0] - truth, true_h[1])
            for n in TERMINAL_PULSES:
                scenario_rows = {(method, version): [] for method in METHODS for version in VERSIONS}
                fine_changes, fine_yield = 0, 0
                for rep in range(1, replicates + 1):
                    h = draw_means(rng, true_h, SIGMA_TERMINAL, n)
                    clean = draw_means(rng, truth[:2], SIGMA_LOCAL, LOCAL_PULSES)
                    holdout = draw_means(rng, truth, SIGMA_LOCAL, HOLDOUT_PULSES)
                    mislabeled = clean.copy()
                    mislabeled[0] += truth[2] - truth[0]
                    for version, local in zip(VERSIONS, (mislabeled, clean)):
                        fitted_outer = enclosure(h, local, n)
                        if rep <= refinement_checks:
                            fine = enclosure(h, local, n, refinement=2)
                            validate_refinement(fitted_outer, fine)
                            fine_changes += int((fitted_outer is None) != (fine is None))
                            if fitted_outer is not None and fine is not None:
                                fine_yield += int(ranking(*fitted_outer[2]) != ranking(*fine[2]))
                        for method, fitted in zip(METHODS, (fitted_outer, plug_in(h, local))):
                            measured = h, local, holdout, truth, true_h, true_effects
                            row = row_result(condition, n, rep, version, method, measured, fitted)
                            if writer is None:
                                writer = csv.DictWriter(stream, fieldnames=list(row))
                                writer.writeheader()
                            writer.writerow({k: f"{v:.12g}" if isinstance(v, (float, np.floating))
                                             else v for k, v in row.items()})
                            scenario_rows[(method, version)].append(row)
                for (method, version), rows in scenario_rows.items():
                    aggregate.append({"condition": condition, "terminal_pulses": n, "method": method,
                                      "evidence_version": version, **summarize(rows)})
                for method in METHODS:
                    pairs.append({"condition": condition, "terminal_pulses": n, "method": method,
                                  **summarize_pairs(scenario_rows[(method, "Mislabeled")],
                                                    scenario_rows[(method, "Corrected")])})
                diagnostics.append({
                    "condition": condition, "terminal_pulses": n,
                    "version_checks": 2 * min(replicates, refinement_checks),
                    "candidate_status_changes": fine_changes, "ordering_changes": fine_yield,
                })
    summary = {
        "design": {
            "seed": seed, "replicates_per_design_cell": replicates,
            "sigma_terminal": SIGMA_TERMINAL, "sigma_local": SIGMA_LOCAL,
            "sigma_target": SIGMA_TARGET, "local_pulses": LOCAL_PULSES,
            "holdout_pulses": HOLDOUT_PULSES, "nominal_joint_confidence": 1 - ALPHA,
            "maximum_coarse_cell_width": BASE_STEP, "gain_domain": [GAIN_MIN, GAIN_MAX],
            "gain_vectors": {key: value.tolist() for key, value in SCENARIOS.items()},
        },
        "aggregate": aggregate, "paired": pairs, "grid_refinement": diagnostics,
    }
    (output_dir / "MoT-cascade-summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8",
    )
    return summary


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("mot-results"))
    parser.add_argument("--replicates", type=int, default=1500)
    parser.add_argument("--seed", type=int, default=20261216)
    parser.add_argument("--refinement-checks", type=int, default=100)
    args = parser.parse_args()
    if args.replicates < 2 or args.refinement_checks < 0:
        parser.error("At least two replicates and a nonnegative refinement count are required.")
    run_experiment(args.replicates, args.seed, args.refinement_checks, args.output_dir)


if __name__ == "__main__":
    main()
