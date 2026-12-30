#!/bin/sh
# Builds the vendored FFTW (src/numerics/fftw) with R's own C compiler and flags plus the package's no-FMA pragma
# header, then runs tools/numerics/fftw_check.c on the MATLAB fft fixtures. Also prints compiler warnings from the
# vendored files. usage (from the package root): tools/numerics/fftw_check.sh [fixture roots...]
# Default roots: tests/fixtures/numerics and, if present, tests/fixtures-local/numerics.
set -eu
DST=src/numerics/fftw
CC=${CC:-$(R CMD config CC)}
CFLAGS=${CFLAGS:-$(R CMD config CFLAGS)}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
i=0
for f in $(cd "$DST" && find . -name '*.c' | sort); do
  i=$((i + 1))
  $CC $CFLAGS -I"$DST" -c "$DST/$f" -o "$TMP/$i.o" 2>> "$TMP/warn.log"
done
# off Apple the twiddles call fdlibm (kernel/trig.c), so build it too
for f in src/numerics/fdlibm/*.c; do
  i=$((i + 1))
  $CC $CFLAGS -I"$DST" -c "$f" -o "$TMP/$i.o" 2>> "$TMP/warn.log"
done
echo "compiled $i files with: $CC $CFLAGS; warnings: $(grep -c 'warning:' "$TMP/warn.log" || true)"
grep 'warning:' "$TMP/warn.log" | sed 's/.*\[-W/-W/' | sort | uniq -c || true
$CC $CFLAGS -I"$DST" tools/numerics/fftw_check.c "$TMP"/*.o -o "$TMP/fftw_check"
if [ $# -eq 0 ]; then
  set -- tests/fixtures/numerics
  [ -d tests/fixtures-local/numerics/numerics_fft ] && set -- "$@" tests/fixtures-local/numerics
fi
"$TMP/fftw_check" "$@"
