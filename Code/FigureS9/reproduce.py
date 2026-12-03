"""Reproduce the response-letter scores, calibration plot, and posterior-minus-prior table."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

from ordinal_validation import (
    CATEGORIES,
    CUMULATIVE_OUTCOMES,
    predict_split,
    read_temperature_data,
)


def write_table(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def ranked_probability_score(forecast, counts):
    """Sum three squared cumulative errors for every report, then average over reports."""
    errors = forecast[:, None, :] - CUMULATIVE_OUTCOMES
    scores = (errors**2).sum(axis=2)
    return (scores * counts).sum() / counts.sum()


def split_scores(repository, output):
    total, eligible = read_temperature_data(repository)
    diagnostics = repository / "Result/original/Validation/interval_compatibility_diagnostics.csv"
    split_results = []
    forecast_list = []
    outcome_list = []

    with diagnostics.open() as handle:
        for row in csv.DictReader(handle):
            split_id = int(row["repetition"])
            seed = int(row["repetition_seed"])
            if seed != 9 + split_id:
                raise ValueError("Unexpected split seed.")
            forecast, counts = predict_split(row, eligible)
            test = counts.sum(axis=0)
            training = total - test
            if test.sum() != int(row["number_of_held_out_reports"]):
                raise ValueError(f"Test report count differs in split {split_id}.")
            if training.sum() != int(row["number_of_training_source_records"]):
                raise ValueError(f"Training report count differs in split {split_id}.")

            model_rps = ranked_probability_score(forecast, counts)
            training_cdf = np.cumsum(training)[:3] / training.sum()
            baseline_rps = ranked_probability_score(training_cdf[None, :], counts)
            probabilities = np.diff(forecast, axis=1, prepend=0.0, append=1.0)
            selected = probabilities.argmax(axis=1)
            accuracy = counts[np.arange(len(counts)), selected].sum() / counts.sum()
            log_probability = np.log(np.maximum(probabilities, np.finfo(float).tiny))
            log_score = -(counts * log_probability).sum() / counts.sum()
            # Matching all three scores checks both site assignments and report probabilities.
            official = [float(row[key]) for key in ("rps", "accuracy", "mean_negative_log_score")]
            np.testing.assert_allclose([model_rps, accuracy, log_score], official, rtol=0, atol=1e-10)

            split_results.append({
                "split": split_id,
                "seed": seed,
                "test_minus2": test[0],
                "test_minus1": test[1],
                "test_zero": test[2],
                "test_plus1": test[3],
                "test_reports": test.sum(),
                "training_reports": training.sum(),
                "model_rps": model_rps,
                "climatology_rps": baseline_rps,
                "model_classification_accuracy": accuracy,
                "model_negative_log_score": log_score,
            })
            forecast_list.append(forecast)
            outcome_list.append(counts)

    if len(split_results) != 30:
        raise ValueError("Expected 30 holdout splits.")
    model_mean = np.mean([row["model_rps"] for row in split_results])
    baseline_mean = np.mean([row["climatology_rps"] for row in split_results])
    summary = {
        "splits": len(split_results),
        "held_out_report_evaluations": sum(row["test_reports"] for row in split_results),
        "mean_model_rps": model_mean,
        "mean_climatology_rps": baseline_mean,
        "skill_against_climatology": 1 - model_mean / baseline_mean,
    }
    write_table(output / "climatology_by_split.csv", split_results)
    write_table(output / "climatology_skill.csv", [summary])
    return np.vstack(forecast_list), np.vstack(outcome_list)


def calibration_tables(forecast, counts, output):
    weights = counts.sum(axis=1)
    cumulative_counts = counts.cumsum(axis=1)[:, :3]
    bins = []
    threshold_summary = []
    edges = np.arange(6) / 5
    for column, threshold in enumerate(CATEGORIES[:3]):
        p = forecast[:, column]
        hits = cumulative_counts[:, column]
        results = {
            "threshold": threshold,
            "report_evaluations": weights.sum(),
            "mean_predicted_probability": np.average(p, weights=weights),
            "observed_frequency": hits.sum() / weights.sum(),
        }
        threshold_summary.append(results)

        for lower, upper in zip(edges[:-1], edges[1:]):
            inside = (p >= lower) & ((p < upper) if upper < 1 else (p <= upper))
            n = weights[inside].sum()
            if n == 0:
                continue
            bins.append({
                "threshold": threshold,
                "bin_lower": lower,
                "bin_upper": upper,
                "report_evaluations": n,
                "mean_predicted_probability": np.average(p[inside], weights=weights[inside]),
                "observed_frequency": hits[inside].sum() / n,
            })
    write_table(output / "reliability_bins.csv", bins)
    write_table(output / "reliability_thresholds.csv", threshold_summary)
    return bins


def reliability_plot(bins, output):
    """Fill the small template so the generated diagram has no external data dependency."""
    template = Path(__file__).with_name("reliability_template.tex").read_text()
    for row in bins:
        threshold = row["threshold"]
        bin_index = round(5 * row["bin_lower"])
        marker = f"@point_{threshold}_{bin_index}@"
        if marker not in template:
            raise ValueError(f"The diagram template is missing {marker}.")
        point = f'({row["mean_predicted_probability"]:.6f},{row["observed_frequency"]:.6f})'
        template = template.replace(marker, point)
    if "@point_" in template:
        raise ValueError("A plotted bin is empty on these inputs.")
    (output / "reliability_figure.tex").write_text(template)


def posterior_changes(repository, output):
    path = repository / "Result/comparison/city_year_differences.csv"
    changes = defaultdict(list)
    with path.open() as handle:
        for row in csv.DictReader(handle):
            for version in ("original", "augmented"):
                index = row[f"reaches_index_mean_{version}"]
                observed = index not in ("", "NA", "NaN") and np.isfinite(float(index))
                group = "index available" if observed else "no index"
                posterior = float(row[f"smoothed_temperature_celsius_{version}"])
                prior = float(row[f"prior_mean_{version}"])
                changes[version, row["city"], group].append(posterior - prior)

    summary = []
    for version in ("original", "augmented"):
        for city in ("Beijing", "Shanghai", "HongKong"):
            for group in ("index available", "no index"):
                differences = changes[version, city, group]
                if not differences:
                    raise ValueError(f"Missing {version}, {city}, {group}.")
                summary.append({
                    "documentary_input": "temperature-only" if version == "original" else "augmented",
                    "city": "Hong Kong" if city == "HongKong" else city,
                    "documentary_year_group": group,
                    "years": len(differences),
                    "mean_smoothed_posterior_minus_prior_celsius": np.mean(differences),
                })
    write_table(output / "posterior_minus_prior.csv", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path, help="Local analysis checkout")
    parser.add_argument("--output", required=True, type=Path, help="Directory for the outputs")
    options = parser.parse_args()
    options.output.mkdir(parents=True, exist_ok=True)
    forecasts, outcomes = split_scores(options.repository, options.output)
    bins = calibration_tables(forecasts, outcomes, options.output)
    reliability_plot(bins, options.output)
    posterior_changes(options.repository, options.output)
    print("Verified three published model scores in every split and wrote six output files.")
