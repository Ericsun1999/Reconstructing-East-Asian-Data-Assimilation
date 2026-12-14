#!/usr/bin/env bash
# Archive the remaining 15 exact CSVs from the audited December 13-14 run.
# No model execution, commit, push, or image changes.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
base="${1:-Output/Reconstructions}"
mapping=$(cat <<'FILES'
original/Output/Intermediate/ObservationVariance/original/cv_score_by_fold.csv|Result/CV/cv_score_by_fold.csv|d37c1e7993bdc7e1a783d31c18d7e3b3b1e55ecf
original/Output/Intermediate/ObservationVariance/original/cv_score_by_city.csv|Result/CV/cv_score_by_city.csv|e4ab4ecc73a35ae8212e3a60f87e38ba8b50f1b1
original/Output/Intermediate/ObservationVariance/original/cv_score_curve.csv|Result/CV/cv_score_curve.csv|ba392fd195a3bcabdcfba48afdec9be8b5477958
Comparison/city/city_year_differences.csv|Result/comparison/city_year_differences.csv|dd766b74d43253d38b85e975798af1367efe8ca0
Comparison/grid/grid_location_summary.csv|Result/comparison/grid_location_summary.csv|b13fcd01ffe6fae9b85283bf3ad2b94b4945f385
Comparison/grid/grid_year_differences.csv|Result/comparison/grid_year_differences.csv|4803dd34727aead9933fb279ec3dab1db5f85956
shared/Output/Intermediate/Prior/mtB.csv|Data/par/mtB.csv|df53654188e54e8da5ceee1747cebb3837f980dd
shared/Output/Intermediate/Prior/mtS.csv|Data/par/mtS.csv|03c2144440df9f7cd1798d9b1598e89f5d5c1bcb
shared/Output/Intermediate/Prior/mtH.csv|Data/par/mtH.csv|1ee70405c7416151a4863e471d8ad3258556e84d
shared/Output/Intermediate/Prior/muB.csv|Data/par/muB.csv|d7bad097119649ac396a4f181026b919c7423650
shared/Output/Intermediate/Prior/muS.csv|Data/par/muS.csv|a0542fbe1b9a6689512476f5501e2a141517f048
shared/Output/Intermediate/Prior/muH.csv|Data/par/muH.csv|d1082aa10595fa90d1ba560a9f12bc8e3c1e8340
shared/Output/Intermediate/Prior/rtB.csv|Data/par/rtB.csv|5b6e73bfe73ec88f02481559563b32941d188961
shared/Output/Intermediate/Prior/rtS.csv|Data/par/rtS.csv|f9ab02891f4040dcf5112dd00ab6064eb8f35bb6
shared/Output/Intermediate/Prior/rtH.csv|Data/par/rtH.csv|4891f66e04b8dcdecc2266f93f03bf8bae43cbd9
FILES
)
# Check every source first, before replacing any reference.
while IFS='|' read -r src dst sha; do
  actual=$(git hash-object --no-filters "$base/$src")
  if [[ "$actual" != "$sha" ]]; then
    printf 'Hash mismatch: %s\nExpected: %s\nActual: %s\n' "$base/$src" "$sha" "$actual" >&2
    exit 1
  fi
done <<< "$mapping"
while IFS='|' read -r src dst sha; do
  mkdir -p "$(dirname "$dst")"
  cp "$base/$src" "$dst"
  [[ "$(git hash-object --no-filters "$dst")" == "$sha" ]]
  git add -- "$dst"
done <<< "$mapping"
printf 'All 15 audited CSVs copied and staged. Review git diff --cached --stat before committing.\n'
