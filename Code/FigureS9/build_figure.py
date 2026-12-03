"""Render Supplementary Figure S9 using the original Python/TikZ figure generator."""

import argparse
import csv
import shutil
import subprocess
import tempfile
from pathlib import Path

from reproduce import calibration_tables, reliability_plot, split_scores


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
    parser.add_argument("--output", type=Path, help="PDF path (default: Figure/FigureS9.pdf in the repository)")
    args = parser.parse_args()
    repository = args.repository.resolve()
    output = args.output or repository / "Figure/FigureS9.pdf"
    if not shutil.which("pdflatex"):
        parser.error("The figure requires pdfLaTeX with the standalone, TikZ, and Latin Modern packages.")

    with tempfile.TemporaryDirectory(prefix="reaches_s9_") as temp:
        work = Path(temp)
        if args.recompute:
            forecast, counts = split_scores(repository, work)
            bins = calibration_tables(forecast, counts, work)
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
