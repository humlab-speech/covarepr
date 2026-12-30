#!/bin/sh
# Build netlib fdlibm 5.3 objects with fd_ renames (no FMA, little endian) into $OUT, and the comparison probes.
# usage: FDLIBM=<dir with netlib *.c and fdlibm.h> OUT=<build dir> ./fdbuild.sh
# The renamed symbols mirror what the package will vendor (src/numerics/fdlibm).
set -e
here=$(cd "$(dirname "$0")" && pwd)
D=${FDLIBM:?set FDLIBM}; OUT=${OUT:?set OUT}; mkdir -p "$OUT"; cd "$OUT"
REN="-Dcos=fd_cos -Dsin=fd_sin -Dtan=fd_tan -Datan=fd_atan -Dtanh=fd_tanh -Dexpm1=fd_expm1 -Dlog1p=fd_log1p -Dcbrt=fd_cbrt -Dfabs=fd_fabs -Dfloor=fd_floor -Dscalbn=fd_scalbn -Dcopysign=fd_copysign -Dfinite=fd_finite -Disnan=fd_isnan -D__ieee754_sqrt=fd_sqrt_unused"
objs=""
for f in e_hypot e_exp e_log e_log10 e_pow e_rem_pio2 k_rem_pio2 k_cos k_sin k_tan s_cos s_sin s_tan s_atan s_tanh s_expm1 s_log1p s_cbrt s_fabs s_floor s_scalbn s_copysign s_isnan s_finite \
         e_asin e_acos e_atan2 e_sinh e_cosh; do
  cc -O1 -ffp-contract=off -fno-strict-aliasing -w -D__LITTLE_ENDIAN=1234 -include machine/endian.h $REN -c "$D/$f.c" -I"$D" -o $f.o
  objs="$objs $f.o"
done
# sqrt is correctly rounded by IEEE: forward to the hardware instruction
cat > sq.c <<'EOS'
#include <math.h>
double fd_sqrt_unused(double x) { return sqrt(x); }
double __ieee754_sqrt(double x) { return sqrt(x); }
EOS
cc -O1 -c sq.c -o sq.o
cc -O1 -ffp-contract=off "$here/fdprobe.c" $objs sq.o -lm -o fdprobe && echo "built $OUT/fdprobe"
