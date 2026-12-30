#!/bin/bash
# Remove fixture cases that are not in the CRAN keep list. Works with nested groups
# (tests/fixtures/numerics/numerics_elem/<fn> as well as tests/fixtures/<group>/<case>).
# Usage: prune_cran_fixtures.sh <package-dir> <keep-file>
#   keep-file lines are paths relative to the package root, e.g. tests/fixtures/fft/rfft_441
set -euo pipefail
pkg=$1
keep=$2
[ -d "$pkg/tests/fixtures" ] || exit 0
# deepest first: a kept ancestor prevents deletion of the directory, an unkept subtree is removed once
( cd "$pkg" && find tests/fixtures -mindepth 2 -type d | sort -r | while IFS= read -r d; do
    if grep -qxF "$d" "$keep" || grep -qF "$d/" "$keep"; then
      continue
    fi
    rm -rf -- "$d"
  done )
# every kept directory must still exist (guards against a deletion rule that takes an ancestor)
while IFS= read -r k; do
  [ -z "$k" ] && continue
  if [ ! -d "$pkg/$k" ]; then
    echo "prune_cran_fixtures.sh: kept fixture missing after prune: $k" >&2
    exit 1
  fi
done < "$keep"
( cd "$pkg" && find tests/fixtures -mindepth 1 -type d -empty -delete )
