#!/usr/bin/env python3
"""Validate the Figure S3 redraw against existing Figure 10 metrics and archive
original PNGs without transcoding. Run from the repository root after the redraw.
No model fitting or network access is performed."""
import csv
import hashlib
import io
import math
import statistics
import struct
import subprocess
from pathlib import Path

ROOT = Path(subprocess.check_output(["git", "rev-parse", "--show-toplevel"],
                                    text=True).strip())
MODES = ("inferred-zero", "original")
CITIES = {"Beijing": ("a", 1841, 47), "Shanghai": ("b", 1847, 58),
          "HongKong": ("c", 1853, 47)}

def require(condition, message):
    if not condition:
        raise SystemExit("ERROR: " + message)

def blob(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()

def csv_bytes(rows, fieldnames):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=fieldnames, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")

def rows(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def numeric(x):
    return float(x) if x not in ("", "NA", "NaN", None) else math.nan

def close(x, y):
    return math.isclose(x, y, rel_tol=1e-8, abs_tol=1e-8)

def correlation(x, y):
    mx, my = statistics.mean(x), statistics.mean(y)
    dx, dy = [v-mx for v in x], [v-my for v in y]
    return sum(a*b for a,b in zip(dx,dy)) / math.sqrt(
        sum(a*a for a in dx)*sum(b*b for b in dy))

updates = {}
checks = []
observations = {}
for mode in MODES:
    source = ROOT / "Output/FigureS3_redraw" / mode
    plot_csv = source / "FigureS3_plot_data.csv"
    require(plot_csv.is_file(), "missing " + str(plot_csv))
    data = rows(plot_csv)
    metrics = rows(ROOT / "Result" / mode / "Table/Figure10_city_metrics.csv")
    ref_metrics = {(v["city"], v["product"]): v for v in metrics
                   if v["scope"] == "matched_within_city"}
    folder = "Supplemantery" if mode == "inferred-zero" else "Supplemantary"
    for city, (panel, first, count) in CITIES.items():
        city_rows = [v for v in data if v["city"] == city]
        years = [int(v["year"]) for v in city_rows]
        require(len(years) == len(set(years)), mode + " " + city + ": duplicate years")
        obs = sorted((int(v["year"]), numeric(v["GHCN"]), v)
                     for v in city_rows if math.isfinite(numeric(v["GHCN"])))
        require(len(obs) == count and obs[0][0] == first and obs[-1][0] == 1911,
                mode + " " + city + ": incorrect GHCN count/year range")
        obs_values = [(y,g) for y,g,_ in obs]
        if city in observations:
            require(len(observations[city]) == len(obs_values) and
                    all(y == y0 and close(g,g0) for (y,g),(y0,g0)
                        in zip(obs_values, observations[city])),
                    city + ": GHCN mismatch between versions")
        else:
            observations[city] = obs_values
        if city in ("Shanghai", "HongKong"):
            require(close(obs[0][1], {"Shanghai":16.79,"HongKong":23.4925}[city]),
                    city + ": first observation differs from verified station extraction")
        for product in ("Assimilated", "REACHES", "LME"):
            expected = ref_metrics[(city,product)]
            x = [numeric(v[product]) for _,_,v in obs]
            y = [g for _,g,_ in obs]
            require(all(math.isfinite(v) for v in x),
                    mode + " " + city + " " + product + ": missing values")
            diff = [a-b for a,b in zip(x,y)]
            computed = {"bias_estimate_minus_GHCN": statistics.mean(diff),
                        "RMSE": math.sqrt(statistics.mean(v*v for v in diff)),
                        "correlation": correlation(x,y)}
            require(int(expected["n_years"]) == count and
                    int(expected["first_year"]) == first and
                    int(expected["last_year"]) == 1911 and
                    all(close(v,float(expected[k])) for k,v in computed.items()),
                    mode + " " + city + " " + product + ": Figure 10 metric mismatch")
            checks.append({"mode":mode, "city":city, "product":product,
                           "n_years":count, "first_year":first, "last_year":1911,
                           "first_GHCN":obs[0][1], **computed,
                           "status":"matched_Figure10"})
        filename = "FigureS3" + panel + ".png"
        png = (source / filename).read_bytes()
        require(png[:8] == b"\x89PNG\r\n\x1a\n" and png[12:16] == b"IHDR"
                and struct.unpack(">II",png[16:24]) == (1800,900),
                mode + " " + filename + ": not the original 1800x900 PNG")
        updates["Result/" + mode + "/" + folder + "/" + filename] = png
        if mode == "inferred-zero":
            updates["Figure/Supplementary/FigureS3(" + panel + ").png"] = png
        print(f"{mode}: {city} {count} observations ({first}–1911), "
              "all three point metrics match Figure 10.")
    updates["Result/" + mode + "/Table/FigureS3_plot_data.csv"] = plot_csv.read_bytes()

# Preserve the v2.0.4 reference audit and update the three manuscript mappings.
audit_path = "reproducibility_records/figure_sync_audit.csv"
old_audit = (ROOT / audit_path).read_bytes()
audit_rows = rows(ROOT / audit_path)
require(len(audit_rows) == 74, "unexpected figure audit row count")
for row in audit_rows:
    ref, result = row["reference_path"], row["result_path"]
    require(blob((ROOT / ref).read_bytes()) == row["source_git_blob_sha"] and
            blob((ROOT / result).read_bytes()) == row["source_git_blob_sha"],
            "existing figure audit mismatch: " + ref)
    if ref in updates:
        require(result in updates and updates[ref] == updates[result],
                "new figure source mismatch: " + ref)
        old_sha = row["source_git_blob_sha"]
        row["source_git_blob_sha"] = blob(updates[ref])
        row["previous_git_blob_sha"] = old_sha
        row["status"] = ("identical_plot_only" if old_sha == row["source_git_blob_sha"]
                         else "updated_plot_only")
legacy_path = "reproducibility_records/legacy_v2.0.4/figure_sync_audit.csv"
require(not (ROOT / legacy_path).exists(), "legacy v2.0.4 audit already exists; do not overwrite")
updates[legacy_path] = old_audit
updates[audit_path] = csv_bytes(audit_rows, list(audit_rows[0]))
updates["reproducibility_records/figure_s3_redraw_metrics.csv"] = csv_bytes(checks, list(checks[0]))

# Record exact original PNG hashes for both documentary versions and manuscript copies.
image_checks = []
for path, content in sorted(updates.items()):
    if path.endswith(".png"):
        image_checks.append({"archived_path":path,
                             "previous_git_blob_sha":blob((ROOT/path).read_bytes()),
                             "source_git_blob_sha":blob(content),
                             "status":"verified_copy"})
updates["reproducibility_records/figure_s3_redraw_images.csv"] = csv_bytes(
    image_checks, list(image_checks[0]))

readme = (ROOT / "README.md").read_text()
old = "A plot-only redraw and reference image synchronization are pending; model fitting and numerical tables are unchanged."
require(old in readme, "README pending marker missing")
readme = readme.replace(old, "The author performed a plot-only redraw from the existing assimilation outputs for both versions. All 18 city/product checks of bias, RMSE and correlation matched Figure 10; the first complete years and counts were verified (1841/47, 1847/58, 1853/47). The original PNGs, plotting CSVs and verification records are archived; see [metrics audit](reproducibility_records/figure_s3_redraw_metrics.csv) and [image audit](reproducibility_records/figure_s3_redraw_images.csv). Model fitting and numerical tables are unchanged.")
readme = readme.replace("The [figure synchronization audit](reproducibility_records/figure_sync_audit.csv) reflects the current reference copies; the [v2.0.3 audit]", "The [v2.0.4 figure synchronization audit](reproducibility_records/legacy_v2.0.4/figure_sync_audit.csv) records those reference copies; the [v2.0.3 audit]")
updates["README.md"] = readme.encode("utf-8")

manifest = (ROOT / "output_manifest.csv").read_text()
line_count = 0
lines = manifest.splitlines(keepends=True)
for i,line in enumerate(lines):
    if line.startswith("M016,"):
        require("Final revised manuscript comparison not performed." in line,
                "unexpected M016 manifest format")
        lines[i] = line.replace("Final revised manuscript comparison not performed.",
            "Final revised manuscript comparison not performed. Corrected station-ID extraction and display windows after v2.0.4. Plot-only redraw for both versions verified all 18 city/product metrics against Figure 10 and all complete-year counts. Original PNGs and FigureS3_plot_data.csv archived for both versions; see reproducibility_records/figure_s3_redraw_metrics.csv and figure_s3_redraw_images.csv. No model refitting or new full run.")
        line_count += 1
require(line_count == 1, "unexpected M016 row count")
updates["output_manifest.csv"] = "".join(lines).encode("utf-8")

# No writes before every validation above succeeds. Refuse to replace any
# independently edited tracked files or pre-existing untracked output targets.
paths = sorted(updates)
status = subprocess.check_output(["git","status","--porcelain","--untracked-files=all",
                                  "--",*paths], cwd=ROOT, text=True)
require(not status.strip(), "target files already have local changes:\n" + status)
for path, content in updates.items():
    dest = ROOT / path
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(content)
    require(blob(dest.read_bytes()) == blob(content), "copy failed: " + path)
subprocess.run(["git","add","--",*paths], cwd=ROOT, check=True)
print("\nAll Figure S3 checks passed. Original PNGs, plotting CSVs and audits staged.")
print("Review git diff --cached --stat, then commit and push via GitHub Desktop.")
