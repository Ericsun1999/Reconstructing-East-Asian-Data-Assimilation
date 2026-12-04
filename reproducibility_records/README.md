# Reproducibility records

The final full-mode reproduction was completed in a fresh checkout on
December 4, 2026, at
[`3da1616c72a183f8fcbbc6ea83941ee76926b2c9`](https://github.com/Ericsun1999/Reconstructing-East-Asian-Data-Assimilation/commit/3da1616c72a183f8fcbbc6ea83941ee76926b2c9).

```bash
REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all
```

- [run_manifest.csv](run_manifest.csv): the original, automatically generated
  step-level execution record. All 48 stages were executed with zero exit
  statuses, measured start/end times, elapsed seconds and no missing expected
  outputs. No previous Prior or CV results were reused.
- [run_summary.csv](run_summary.csv): original controller wall-clock record.
  Start: 2026-12-04 08:19:58.498 UTC; end: 2026-12-04 21:01:00.570 UTC.
  Total: 45,662.003 seconds (12 h 41 min 2 s).
- [Prior_sessionInfo.txt](Prior_sessionInfo.txt): original R session information.
- [legacy_2026-07/run_manifest.csv](legacy_2026-07/run_manifest.csv):
  historical single-version record retained for provenance.

## Environment

R 4.3.1, Python 3.9.6, TeX Live 2025 (pdfTeX 1.40.28), macOS 15.3
(x86_64). The author reported that `renv::status()` found no issues.
The fresh checkout used the amended lockfile, including
`rnaturalearthdata` 1.0.0.9000. A cache-free installation on another
machine was not tested. The only untracked file reported was
`renv/.gitignore`; no tracked source changes were reported.

## Verification scope

The independently recomputed nine Prior CSVs are byte-identical to
`Data/par/`. The selected common observation variance, CV scores and
other supplied numerical CSV results agree with the preceding full-mode
verification to numerical tolerance, excluding timing and provenance
metadata. All 153 PNG/JPEG outputs common to the two supplied full-mode
output archives are pixel-identical. The Figure S9 PDF matches the
supplied reference PDF when rendered at 180 dpi; the default workflow
redraws the archived reliability bins rather than independently
recomputing them.

These checks do not establish byte identity for every tracked reference
figure or constitute an independent manuscript comparison of every output.
See [output_manifest.csv](../output_manifest.csv) for item-level scope.
