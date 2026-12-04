# Reproducibility records

The records in this directory document the two-stage full-mode verification on
December 3, 2026 (local time; the final run ended December 4 UTC).

- `initial_full/`: full run at commit
  [98c67da](https://github.com/Ericsun1999/Reconstructing-East-Asian-Data-Assimilation/commit/98c67da6cc160f810e0db6770c35e237ae6eef5c),
  using `REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all`.
  Retains the original shared preparation logs, the complete Prior log and
  shared manifest, both per-version manifests, CV selection and comparison
  manifests. The three cities each completed 343 penalty combinations;
  the Prior step took 47,279.50 seconds (13 h 8 min).
- `final_rerun/`: full-mode repeat verification at commit
  [8daa7e6](https://github.com/Ericsun1999/Reconstructing-East-Asian-Data-Assimilation/commit/8daa7e69e41fa8819b520460d2eff0ab0cdceca2),
  using `REPRODUCTION_MODE=full Rscript --vanilla run_all.R --all --reuse-prior`.
  The previous Prior was verified and reused; LME preparation, WorldClim
  correction, blocked CV, both reconstructions, comparison and figure
  generation were repeated. All 19 inferred-zero and 18 original worker
  steps succeeded with exit status zero and no missing expected outputs.
  The archived prior-source manifest is byte-identical to the initial
  shared manifest. The original nine prior CSVs were unchanged between runs.
- `legacy_2026-07/`: historical single-version manifest, retained for
  provenance only. It is not evidence for the current workflow.

Raw logs, manifests and selected numerical audit files preserve the
workspace-relative directory layout and original contents; absolute paths
and locale-specific messages in them are historical metadata, not paths
that readers should use. The shared worker overwrites its run manifest
on each single-stage call; the initial shared manifest therefore records
Prior, and the final shared manifest records WorldClim correction.
The individual shared preparation logs supplement these manifests.
The final output inventory lists files supplied for verification, not
every intermediate created on the author's machine.

## Timing

The final inferred-zero worker took 2,778.07 s and the original worker
3,967.99 s. Combining the initial Prior duration with the final rerun
from the start of WorldClim correction to grid comparison gives roughly
15 hours of computation, not the wall-clock duration of one continuous
fresh-clone run. The first LME preparation and final Figure S9 rendering
are not separately timed by the available manifests.

## Environment and limitations

See `final_rerun/environment.txt` and the original sessionInfo files.
R 4.3.1, Python 3.9.6 and TeX Live 2025 were reported. The initial Figure 6
log reported automatic installation of rnaturalearthdata 1.0.0.9000;
the lockfile has been supplemented separately to record that dependency.
A new isolated restore of the amended lockfile has not been tested.
Figure S9 was rendered from archived reliability bins, not independently
recomputed in the default controller.

The recorded selected extra observation variance is 0.04354844072287205
(degrees Celsius squared), with five folds and 1,569 scored city-years.
The pooled score at zero is 16.243667998503764; at the selected variance
it is 0.2801019111661907. The output manifest at the repository root
distinguishes generated outputs from items compared with the manuscript.
