#!/bin/bash
# Build a CRAN-sized tarball: copy tracked files, prune tests/fixtures to tools/cran_fixtures.txt, R CMD build.
# Usage: bash tools/build_cran.sh [outdir]   (default: ./cran-build)
set -e
out="$(pwd)/${1:-cran-build}"
mkdir -p "$out"; src="$(pwd)"; tmp="$(mktemp -d)"; pkg="$tmp/covarepr"; mkdir "$pkg"
git ls-files | rsync -a --files-from=- "$src" "$pkg"
 keep="$tmp/keep"; sed 's|^|tests/fixtures/|' tools/cran_fixtures.txt | sort > "$keep"
bash "$src/tools/prune_cran_fixtures.sh" "$pkg" "$keep"
touch "$pkg/tests/fixtures/CRAN_SUBSET"  # tests that need the full corpus skip on this marker
( cd "$tmp" && R CMD build covarepr >/dev/null )
mv "$tmp"/covarepr_*.tar.gz "$out"/
ls -l "$out"/covarepr_*.tar.gz
