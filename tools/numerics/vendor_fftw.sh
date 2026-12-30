#!/bin/sh
# Re-creates the vendored FFTW 3.3.8 scalar subset in src/numerics/fftw from a pristine source tree.
# usage (from the package root): tools/numerics/vendor_fftw.sh <dir containing the unpacked fftw-3.3.8>
# Fetch and verify first (in a new empty directory):
#   curl -fsSLO https://www.fftw.org/fftw-3.3.8.tar.gz
#   shasum -a 256 fftw-3.3.8.tar.gz   # 6113262f6e92c5bd474f2875fa1b01054c4ad5040f6b0da7c03c98821d9ae303
#   tar xzf fftw-3.3.8.tar.gz
# Afterwards: tools/numerics/gen_fftw_rename.sh, tools/numerics/gen_fftw_objects.sh. Files written here by hand
# (config.h, fftw_prefix.h, fftw_quiet.h, covarepr_fftw.h, kernel/assert.c, PATCHES, README) are not touched.
set -eu
SRC=$1
DST=src/numerics/fftw
grep -q 'define(FFTW_MAJOR_VERSION, 3.3)' "$SRC/configure.ac" && grep -q 'define(FFTW_MINOR_VERSION, 8)' "$SRC/configure.ac" || { echo "not an fftw-3.3.8 tree: $SRC" >&2; exit 1; }

# Directories and sources exactly as compiled by `./configure` (scalar double, no SIMD, no threads; see the
# Makefile.am of each directory). Excluded, with reasons in PATCHES:
#   kernel/assert.c (replaced), kernel/debug.c (empty without FFTW_DEBUG), kernel/cycle.h (WITH_SLOW_TIMER),
#   api/f77api.c (Fortran disabled), api/{export-wisdom-to-file,import-wisdom-from-file,import-system-wisdom,
#   mkprinter-file,print-plan}.c (stdio), reodft/{redft00e-r2hc,reodft11e-r2hc,rodft00e-r2hc}.c (not in Makefile.am).
DIRS="kernel api dft dft/scalar dft/scalar/codelets rdft rdft/scalar rdft/scalar/r2cf rdft/scalar/r2cb rdft/scalar/r2r reodft"
SKIP=" kernel/assert.c kernel/debug.c kernel/cycle.h api/f77api.c api/f77funcs.h api/x77.h api/export-wisdom-to-file.c"
SKIP="$SKIP api/import-wisdom-from-file.c api/import-system-wisdom.c api/mkprinter-file.c api/print-plan.c"
SKIP="$SKIP reodft/redft00e-r2hc.c reodft/reodft11e-r2hc.c reodft/rodft00e-r2hc.c "

for d in $DIRS; do
  mkdir -p "$DST/$d"
  for f in "$SRC/$d"/*.c "$SRC/$d"/*.h; do
    [ -f "$f" ] || continue
    rel=$d/$(basename "$f")
    case "$SKIP" in *" $rel "*) continue ;; esac
    if [ "${f%.c}" != "$f" ]; then
      # depth of the file below src/: numerics/fftw/<d>/x.c -> ../ per path component
      up=$(echo "numerics/fftw/$d" | sed 's:[^/][^/]*:..:g')
      { printf '#include "%s/cvp_fp.h" /* covarepr: no FMA, must come first */\n' "$up"
        printf '#include "fftw_prefix.h" /* covarepr: covarepr_ symbol prefix, warning pragmas */\n'
        cat "$f"; } > "$DST/$rel"
    else
      cp "$f" "$DST/$rel"
    fi
  done
done
cp "$SRC/COPYING" "$SRC/COPYRIGHT" "$SRC/AUTHORS" "$DST/"
# the one source patch (PATCHES item 4): twiddles through Apple's __sincos_stret
(cd "$DST" && patch -s -p0 < ../../../tools/numerics/fftw_trig.patch)
echo "vendored $(find "$DST" -name '*.c' | wc -l | tr -d ' ') .c files into $DST"
