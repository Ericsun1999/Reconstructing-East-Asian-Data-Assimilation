# Reproducibility records

[run_manifest.csv](run_manifest.csv) provides a consolidated, workflow-ordered
record of the December 2026 full-mode reproduction of the primary inferred-zero
and original-temperature sensitivity reconstructions. All 37 version-specific
worker steps completed with exit status zero and no missing expected outputs.
The shared three-city Prior completed all 343 penalty combinations per city.

The manifest includes each stage once. It retains the measured start and end
times and elapsed seconds from the original worker manifests, and identifies
the source commit for each stage. The full Prior fit was performed at
[`98c67da`](https://github.com/Ericsun1999/Reconstructing-East-Asian-Data-Assimilation/commit/98c67da6cc160f810e0db6770c35e237ae6eef5c)
and verified for reuse in the final workflow at
[`8daa7e6`](https://github.com/Ericsun1999/Reconstructing-East-Asian-Data-Assimilation/commit/8daa7e69e41fa8819b520460d2eff0ab0cdceca2).
The remaining stages were regenerated at the latter revision. Consequently,
the timestamps describe the actual executions, not a single uninterrupted run;
the order is the logical workflow order. The five stages without separately
archived worker timings use the available completion markers or approximate
time windows reconstructed from the original ZIP file modification timestamps,
snapshot/comparison manifests, and adjacent worker records. The `notes` column
identifies these estimates and their sources; they are not directly measured
step runtimes. For LME preparation only the completion marker is recoverable;
its start and elapsed time remain blank. Blank exit-status fields indicate
that a separate exit code was not archived.

The sum of the individually timed stages is 15.01
hours (approximately 15 hours including the other stages). This is a
computational cost estimate, not an uninterrupted wall-clock measurement.
The Prior alone took 47,279.50 seconds.

The `evidence` column identifies the original records in the
[complete raw verification archive](https://github.com/Ericsun1999/Reconstructing-East-Asian-Data-Assimilation/tree/af51920e82b089cc9a680d5d64c2945c4dfeee75/reproducibility_records).
Those files are preserved unchanged in Git history instead of duplicated here.
The historical July 2026 single-version manifest is retained under
[legacy_2026-07/](legacy_2026-07/run_manifest.csv).

## Environment

R 4.3.1, Python 3.9.6, TeX Live 2025 (pdfTeX 1.40.28), macOS 15.3
(x86_64). The author reported a consistent renv environment.
The subsequently supplemented lockfile pins rnaturalearthdata 1.0.0.9000;
an isolated restore of the amended lockfile has not been tested.
Figure S9 was rendered from archived reliability bins; independent
recomputation of those bins was not part of the default workflow.

See [output_manifest.csv](../output_manifest.csv) for manuscript-item
generation and verification status.
