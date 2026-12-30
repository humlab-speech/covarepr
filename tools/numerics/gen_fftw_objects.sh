#!/bin/sh
# Rewrites the FFTW_OBJECTS block of src/Makevars (between the BEGIN/END marker lines) from the .c files in
# src/numerics/fftw. usage (from the package root): tools/numerics/gen_fftw_objects.sh
set -eu
MK=src/Makevars
grep -q '^# BEGIN FFTW_OBJECTS' "$MK" && grep -q '^# END FFTW_OBJECTS' "$MK" || { echo "markers missing in $MK" >&2; exit 1; }
TMP=$(mktemp)
trap 'rm -f "$TMP"' EXIT
(cd src && find numerics/fftw -name '*.c' | LC_ALL=C sort | sed 's/\.c$/.o/') > "$TMP.list"
awk -v list="$TMP.list" '
  /^# BEGIN FFTW_OBJECTS/ {
    print
    n = 0; while ((getline f < list) > 0) o[++n] = f
    printf "FFTW_OBJECTS ="
    for (i = 1; i <= n; i++) printf " \\\n  %s", o[i]
    printf "\n"
    skip = 1; next
  }
  /^# END FFTW_OBJECTS/ { skip = 0 }
  !skip { print }
' "$MK" > "$TMP"
cp "$TMP" "$MK"
rm -f "$TMP.list"
echo "$(grep -c '^  numerics/fftw/' "$MK") FFTW objects in $MK"
