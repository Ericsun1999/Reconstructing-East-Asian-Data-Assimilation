"""Render Figure S9 from archived bins or recompute the original holdout predictions."""

import argparse
import csv
import shutil
import subprocess
import tempfile
from pathlib import Path



RELIABILITY_TEMPLATE = r"""% Requires only \usepackage{tikz}; no external graphics or data files.
\begin{center}
\begin{tikzpicture}[x=1.33in,y=1.12in,font=\footnotesize]
\begin{scope}[xshift=0in]
\draw[gray!45] (0,0) rectangle (1,1);
\draw[gray,dashed] (0,0) -- (1,1);
\foreach \x/\lab in {0/0,0.5/0.5,1/1}{\draw (\x,0) -- ++(0,-.028);\node[below,inner sep=2pt,font=\scriptsize] at (\x,-.02) {\lab};}
\foreach \y/\lab in {0/0,0.5/0.5,1/1}{\draw (0,\y) -- ++(-.027,0);\node[left,inner sep=2pt,font=\scriptsize] at (-.018,\y) {\lab};}
\node[above,inner sep=3pt] at (.50,1) {$Z\leq -2$};
\draw[blue!55!black,line width=.75pt] plot coordinates {@point_-2_0@ @point_-2_1@ @point_-2_2@ @point_-2_3@ @point_-2_4@};
\fill[blue!55!black] @point_-2_0@ circle[radius=1.9pt];
\fill[blue!55!black] @point_-2_1@ circle[radius=1.9pt];
\fill[blue!55!black] @point_-2_2@ circle[radius=1.9pt];
\fill[blue!55!black] @point_-2_3@ circle[radius=1.9pt];
\fill[blue!55!black] @point_-2_4@ circle[radius=1.9pt];
\end{scope}
\begin{scope}[xshift=1.72in]
\draw[gray!45] (0,0) rectangle (1,1);
\draw[gray,dashed] (0,0) -- (1,1);
\foreach \x/\lab in {0/0,0.5/0.5,1/1}{\draw (\x,0) -- ++(0,-.028);\node[below,inner sep=2pt,font=\scriptsize] at (\x,-.02) {\lab};}
\foreach \y/\lab in {0/0,0.5/0.5,1/1}{\draw (0,\y) -- ++(-.027,0);\node[left,inner sep=2pt,font=\scriptsize] at (-.018,\y) {\lab};}
\node[above,inner sep=3pt] at (.50,1) {$Z\leq -1$};
\draw[blue!55!black,line width=.75pt] plot coordinates {@point_-1_0@ @point_-1_1@ @point_-1_2@ @point_-1_3@ @point_-1_4@};
\fill[blue!55!black] @point_-1_0@ circle[radius=1.9pt];
\fill[blue!55!black] @point_-1_1@ circle[radius=1.9pt];
\fill[blue!55!black] @point_-1_2@ circle[radius=1.9pt];
\fill[blue!55!black] @point_-1_3@ circle[radius=1.9pt];
\fill[blue!55!black] @point_-1_4@ circle[radius=1.9pt];
\end{scope}
\begin{scope}[xshift=3.44in]
\draw[gray!45] (0,0) rectangle (1,1);
\draw[gray,dashed] (0,0) -- (1,1);
\foreach \x/\lab in {0/0,0.5/0.5,1/1}{\draw (\x,0) -- ++(0,-.028);\node[below,inner sep=2pt,font=\scriptsize] at (\x,-.02) {\lab};}
\foreach \y/\lab in {0/0,0.5/0.5,1/1}{\draw (0,\y) -- ++(-.027,0);\node[left,inner sep=2pt,font=\scriptsize] at (-.018,\y) {\lab};}
\node[above,inner sep=3pt] at (.50,1) {$Z\leq 0$};
\draw[blue!55!black,line width=.75pt] plot coordinates {@point_0_0@ @point_0_1@ @point_0_2@ @point_0_3@ @point_0_4@};
\fill[blue!55!black] @point_0_0@ circle[radius=1.9pt];
\fill[blue!55!black] @point_0_1@ circle[radius=1.9pt];
\fill[blue!55!black] @point_0_2@ circle[radius=1.9pt];
\fill[blue!55!black] @point_0_3@ circle[radius=1.9pt];
\fill[blue!55!black] @point_0_4@ circle[radius=1.9pt];
\end{scope}
\node[rotate=90] at (-.35,.5) {Observed frequency};
\node[below] at (1.79,-.15) {Mean predicted probability};
\end{tikzpicture}
\end{center}
"""


def reliability_plot(bins, output):
    """Fill the small template so the generated diagram has no external data dependency."""
    template = RELIABILITY_TEMPLATE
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


def recompute_bins(repository, output):
    """Reconstruct the original holdout predictions; optional scientific dependencies."""
    from collections import defaultdict

    import numpy as np
    from openpyxl import load_workbook
    from scipy.integrate import cumulative_simpson
    from scipy.interpolate import PchipInterpolator
    from scipy.linalg import solve
    from scipy.special import ndtr

    CATEGORIES = np.array([-2, -1, 0, 1])
    CUTS = np.array([-1.5, -0.5, 0.5])
    CUMULATIVE_OUTCOMES = CATEGORIES[:, None] <= CATEGORIES[:3]


    def read_temperature_data(repo: Path):
        """Group individual reports by year and rounded station coordinates."""
        by_year = defaultdict(lambda: defaultdict(lambda: np.zeros(4, dtype=int)))
        workbook = load_workbook(
            repo / "Data/temperature index value.v1.xlsx", read_only=True, data_only=True
        )
        try:
            for row in workbook.worksheets[0].iter_rows(min_row=2, values_only=True):
                category, year, longitude, latitude = row[2], row[3], row[9], row[10]
                if category not in CATEGORIES or year not in range(1368, 1912):
                    continue
                if longitude is None or latitude is None or not np.isfinite([longitude, latitude]).all():
                    continue
                site = (round(longitude, 8), round(latitude, 8))
                by_year[int(year)][site][int(category) + 2] += 1
        finally:
            workbook.close()

        all_counts = np.zeros(4, dtype=int)
        validation_years = []
        for year, sites in sorted(by_year.items()):
            locations = sorted(sites)  # Numeric longitude, then numeric latitude, as in the R code.
            counts = np.array([sites[site] for site in locations])
            all_counts += counts.sum(axis=0)
            if len(locations) >= 5:
                validation_years.append((counts, distances_km(locations)))
        np.testing.assert_array_equal(all_counts, [6902, 3997, 114, 1792])
        if len(validation_years) != 452:
            raise ValueError("Expected 452 eligible years on the reference data.")
        return all_counts, validation_years


    def r_random_state(seed):
        """Initialize the default R Mersenne-Twister state, including the state-index word."""
        for _ in range(50):
            seed = (69069 * seed + 1) & 0xFFFFFFFF
        words = []
        for _ in range(625):
            seed = (69069 * seed + 1) & 0xFFFFFFFF
            words.append(seed)
        generator = np.random.RandomState()
        generator.set_state(("MT19937", np.array(words[1:], dtype=np.uint32), 624, 0, 0.0))
        return generator


    def sample_site(generator, number_of_sites):
        """One draw using the default R >= 3.6 sample.kind = 'Rejection'."""
        if not 1 < number_of_sites < 65536:
            raise ValueError("Expected a group of 2 to 65,535 sites.")
        mask = (1 << (number_of_sites - 1).bit_length()) - 1
        while True:
            uniform_word = int(generator.randint(0, 2**32, dtype=np.uint32))
            index = (uniform_word >> 16) & mask
            if index < number_of_sites:
                return index


    def distances_km(sites):
        """Distances used by sp::spDists(longlat=TRUE), computed on WGS84."""
        longitude, latitude = np.radians(np.asarray(sites)).T
        mean_latitude = (latitude[:, None] + latitude) / 2
        half_latitude_difference = (latitude[:, None] - latitude) / 2
        half_longitude_difference = (longitude[:, None] - longitude) / 2
        sin_g_sq = np.sin(half_latitude_difference) ** 2
        sin_l_sq = np.sin(half_longitude_difference) ** 2
        cos_f_sq = np.cos(mean_latitude) ** 2
        s = sin_g_sq * (1 - sin_l_sq) + cos_f_sq * sin_l_sq
        c = (1 - sin_g_sq) * (1 - sin_l_sq) + (1 - cos_f_sq) * sin_l_sq
        s[s == 0] = 1e-30  # Protect the intermediate division on the diagonal.
        w = np.arctan(np.sqrt(s / c))
        r = np.sqrt(s * c) / w
        h1 = (3 * r - 1) / (2 * c)
        h2 = (3 * r + 1) / (2 * s)
        flattening = 1 / 298.257223563
        correction = h1 * (1 - cos_f_sq) * (1 - sin_g_sq) - h2 * cos_f_sq * sin_g_sq
        distances = 2 * 6378.137 * w * (1 + flattening * correction)
        np.fill_diagonal(distances, 0)
        return distances


    def ordinal_covariance_lookup(standardized_cuts, max_correlation):
        """Integrate the derivative of the bivariate Gaussian probability over correlation."""
        rho = np.linspace(0, max_correlation, 1501)
        density_sum = np.zeros_like(rho)
        for left_cut in standardized_cuts:
            for right_cut in standardized_cuts:
                exponent = -(left_cut**2 - 2 * rho * left_cut * right_cut + right_cut**2)
                density_sum += np.exp(exponent / (2 * (1 - rho**2)))
        density_sum /= 2 * np.pi * np.sqrt(1 - rho**2)
        covariance = cumulative_simpson(density_sum, x=rho, initial=0)
        return PchipInterpolator(rho, covariance)


    def predict_split(row, validation_years):
        """Apply the released split-specific covariance fit at every held-out site."""
        nugget = float(row["calibrated_sigma_epsilon2"])
        process_variance = float(row["calibrated_sigma_Y2"])
        total_variance = float(row["calibrated_total_variance"])
        spatial_range = float(row["calibrated_range_km"])
        standardized_cuts = CUTS / np.sqrt(total_variance)
        max_correlation = process_variance / total_variance
        covariance_at = ordinal_covariance_lookup(standardized_cuts, max_correlation)
        probabilities = np.diff(np.r_[0, ndtr(standardized_cuts), 1])
        mean_z = probabilities @ CATEGORIES
        variance_z = probabilities @ CATEGORIES**2 - mean_z**2
        first_moment = np.sqrt(total_variance) * np.exp(-standardized_cuts**2 / 2).sum()
        first_moment /= np.sqrt(2 * np.pi)

        generator = r_random_state(int(row["repetition_seed"]))
        forecasts = []
        outcomes = []
        for counts, distances in validation_years:
            withheld = sample_site(generator, len(counts))
            training_counts = counts.copy()
            training_counts[withheld] = 0
            locations, categories = np.nonzero(training_counts)
            multiplicities = training_counts[locations, categories]
            training_sites = np.repeat(locations, multiplicities)
            training_categories = np.repeat(CATEGORIES[categories], multiplicities)

            correlations = max_correlation * np.exp(-distances / spatial_range)
            covariance = covariance_at(correlations[training_sites[:, None], training_sites])
            np.fill_diagonal(covariance, variance_z)
            cross_covariance = first_moment * correlations[training_sites, withheld]
            weights = solve(covariance, cross_covariance, assume_a="pos", check_finite=False)
            predicted_mean = weights @ (training_categories - mean_z)
            mspe = process_variance - cross_covariance @ weights
            predicted_sd = np.sqrt(max(mspe, 0.0) + nugget)
            forecasts.append(ndtr((CUTS - predicted_mean) / predicted_sd))
            outcomes.append(counts[withheld])
        return np.array(forecasts), np.array(outcomes)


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

    forecast, counts = split_scores(repository, output)
    return calibration_tables(forecast, counts, output)


def archived_bins(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return [
            {
                "threshold": int(row["threshold"]),
                "bin_lower": float(row["bin_lower"]),
                "mean_predicted_probability": float(row["mean_predicted_probability"]),
                "observed_frequency": float(row["observed_frequency"]),
            }
            for row in csv.DictReader(handle)
        ]


def main():
    repository_root = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, default=repository_root,
                        help="Study repository root (default: inferred from this script's location)")
    parser.add_argument("--recompute", action="store_true",
                        help="Recompute bins from the explicit temperature records and published split fits")
    parser.add_argument("--output", type=Path, help="PDF path (default: Figure/Supplementary/FigureS9.pdf in the repository)")
    args = parser.parse_args()
    repository = args.repository.resolve()
    output = args.output or repository / "Figure/Supplementary/FigureS9.pdf"
    if not shutil.which("pdflatex"):
        parser.error("The figure requires pdfLaTeX with the standalone, TikZ, and Latin Modern packages.")

    with tempfile.TemporaryDirectory(prefix="reaches_s9_") as temp:
        work = Path(temp)
        if args.recompute:
            try:
                bins = recompute_bins(repository, work)
            except ImportError as exc:
                parser.error(f"--recompute requires NumPy, openpyxl and SciPy; see Code/README.md. ({exc})")
        else:
            bins = archived_bins(repository / "Result/original/Validation/reliability_bins.csv")
        reliability_plot(bins, work)

        # The original insert includes a center environment for the manuscript.
        # The standalone page should be cropped to the diagram itself.
        insert = (work / "reliability_figure.tex").read_text(encoding="utf-8")
        start = insert.index(r"\begin{tikzpicture}")
        end = insert.index(r"\end{tikzpicture}") + len(r"\end{tikzpicture}")
        preamble = r"""\documentclass[12pt,border=2pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage{tikz}
\begin{document}
"""
        tex = preamble + insert[start:end] + "\n" + r"\end{document}" + "\n"
        (work / "FigureS9.tex").write_text(tex, encoding="utf-8")
        result = subprocess.run(
            ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "FigureS9.tex"],
            cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        )
        if result.returncode:
            parser.exit(1, "pdfLaTeX failed:\n" + result.stdout[-3500:])
        output.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(work / "FigureS9.pdf", output)
    print(output.resolve())


if __name__ == "__main__":
    main()
