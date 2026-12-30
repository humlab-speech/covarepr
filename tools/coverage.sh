#!/bin/sh
# C++ line coverage with clang source-based coverage (covr cannot read Apple's gcov output).
#   tools/coverage.sh        needs the Xcode command line tools (llvm-cov, llvm-profdata)
# Builds an instrumented copy into a scratch library, runs the tests, prints the per-file table.
set -e
here=$(cd "$(dirname "$0")/.." && pwd); w=$(mktemp -d); T=/Library/Developer/CommandLineTools/usr/bin
rsync -a --exclude covarepr.Rcheck --exclude '*.tar.gz' --exclude '*.o' --exclude '*.so' --exclude .git "$here/" "$w/pkg/"
# user Makevars carries this machine's libomp/libc++ plumbing; keep it and append the instrumentation
cp "$HOME/.R/Makevars" "$w/Makevars" 2>/dev/null || : > "$w/Makevars"
printf '\nCXX17FLAGS = -O0 -g -fprofile-instr-generate -fcoverage-mapping\nCXXFLAGS = -O0 -g -fprofile-instr-generate -fcoverage-mapping\nLDFLAGS += -fprofile-instr-generate\n' >> "$w/Makevars"
mkdir "$w/lib" "$w/prof"
(cd "$w/pkg" && LLVM_PROFILE_FILE="$w/prof/%p.profraw" R_MAKEVARS_USER="$w/Makevars" MAKEFLAGS=-j1 R CMD INSTALL --preclean --library="$w/lib" . >/dev/null)
(cd "$w/pkg" && LLVM_PROFILE_FILE="$w/prof/%p.profraw" R_LIBS="$w/lib" Rscript -e 'library(testthat); library(covarepr); test_dir("tests/testthat", package = "covarepr", load_package = "installed", reporter = "summary")')
"$T/llvm-profdata" merge -sparse "$w"/prof/*.profraw -o "$w/m.profdata"
"$T/llvm-cov" report "$w/lib/covarepr/libs/covarepr.so" -instr-profile="$w/m.profdata" \
  -ignore-filename-regex='src/numerics/|RcppExports|RcppArmadillo|/Rcpp/|/Library/|/opt/'
echo "scratch copy: $w"
