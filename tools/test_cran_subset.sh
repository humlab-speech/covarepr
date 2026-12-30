#!/bin/bash
# Run the test suite on the same fixture subset that build_cran.sh ships in the CRAN tarball.
# Usage: bash tools/test_cran_subset.sh [testthat filter ...]
set -euo pipefail
src="$(cd "$(dirname "$0")/.." && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
pkg="$tmp/pkg"
mkdir -p "$pkg"
# build_cran.sh copies tracked files; include untracked working-tree files too so this can run before a commit
( cd "$src" && git ls-files --cached --others --exclude-standard | while IFS= read -r f; do [ -e "$f" ] && printf '%s\n' "$f"; done | rsync -a --files-from=- ./ "$pkg/" )
keep="$tmp/keep"
sed 's|^|tests/fixtures/|' "$src/tools/cran_fixtures.txt" | sort > "$keep"
bash "$src/tools/prune_cran_fixtures.sh" "$pkg" "$keep"
touch "$pkg/tests/fixtures/CRAN_SUBSET"
echo "CRAN fixture subset: $(find "$pkg/tests/fixtures" -name manifest.json | wc -l | tr -d ' ') cases, $(du -sh "$pkg/tests/fixtures" | cut -f1)"
cd "$pkg"
if [ "$#" -gt 0 ]; then
  Rscript -e 'testthat::test_local(".", filter = commandArgs(TRUE))' "$@"
else
  Rscript -e 'testthat::test_local(".")'
fi
