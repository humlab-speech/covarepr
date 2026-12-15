#!/bin/bash
# Build a CRAN-sized tarball: copy tracked files, prune tests/fixtures to tools/cran_fixtures.txt, R CMD build.
# Usage: bash tools/build_cran.sh [outdir]   (default: ./cran-build)
set -e
out="$(pwd)/${1:-cran-build}"
mkdir -p "$out"; src="$(pwd)"; tmp="$(mktemp -d)"; pkg="$tmp/covarepr"; mkdir "$pkg"
git ls-files | rsync -a --files-from=- "$src" "$pkg"
keep="$tmp/keep"; sed 's|^|tests/fixtures/|' tools/cran_fixtures.txt | sort > "$keep"
( cd "$pkg" && find tests/fixtures -mindepth 2 -maxdepth 2 -type d | sort | comm -23 - "$keep" | xargs -I{} rm -rf {} )
( cd "$pkg" && find tests/fixtures -mindepth 1 -type d -empty -delete )
touch "$pkg/tests/fixtures/CRAN_SUBSET"  # tests that need the full corpus skip on this marker
( cd "$tmp" && R CMD build covarepr >/dev/null )
mv "$tmp"/covarepr_*.tar.gz "$out"/
ls -l "$out"/covarepr_*.tar.gz
