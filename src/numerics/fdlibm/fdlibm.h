/* Local fdlibm 5.3 header (replaces netlib fdlibm.h; see README). Original notice:
 * Copyright (C) 2004 by Sun Microsystems, Inc. All rights reserved.
 * Permission to use, copy, modify, and distribute this software is freely granted,
 * provided that this notice is preserved. */
#ifndef CVP_FDLIBM_H
#define CVP_FDLIBM_H

/* Symbols carry an fd_ prefix so they cannot clash with the system libm. */
#define cos fd_cos
#define sin fd_sin
#define tan fd_tan
#define atan fd_atan
#define tanh fd_tanh
#define expm1 fd_expm1
#define log1p fd_log1p
#define erf fd_erf
#define erfc fd_erfc
#define fabs fd_fabs
#define floor fd_floor
#define scalbn fd_scalbn
#define copysign fd_copysign
#define finite fd_finite
#define isnan fd_isnan
#define __ieee754_acos fd_ieee754_acos
#define __ieee754_asin fd_ieee754_asin
#define __ieee754_atan2 fd_ieee754_atan2
#define __ieee754_cosh fd_ieee754_cosh
#define __ieee754_sinh fd_ieee754_sinh
#define __ieee754_exp fd_ieee754_exp
#define __ieee754_log fd_ieee754_log
#define __ieee754_log10 fd_ieee754_log10
#define __ieee754_pow fd_ieee754_pow
#define __ieee754_hypot fd_ieee754_hypot
#define __ieee754_sqrt fd_ieee754_sqrt
#define sqrt fd_ieee754_sqrt
#define __ieee754_rem_pio2 fd_ieee754_rem_pio2
#define __kernel_rem_pio2 fd_kernel_rem_pio2
#define __kernel_cos fd_kernel_cos
#define __kernel_sin fd_kernel_sin
#define __kernel_tan fd_kernel_tan

/* Little endian only (x86-64, arm64). Word access through may_alias types is not undefined under
 * strict aliasing, so no -fno-strict-aliasing is needed. */
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error "fdlibm: little endian required"
#endif
typedef int __attribute__((__may_alias__)) fd_int_alias;
#define __HI(x) *(1+(fd_int_alias*)&x)
#define __LO(x) *(fd_int_alias*)&x
#define __HIp(x) *(1+(fd_int_alias*)x)
#define __LOp(x) *(fd_int_alias*)x
#define __P(p) p

extern double fd_acos(double);
extern double fd_asin(double);
extern double fd_atan2(double, double);
extern double fd_cosh(double);
extern double fd_sinh(double);
extern double fd_tanh(double);
extern double fd_cos(double);
extern double fd_sin(double);
extern double fd_tan(double);
extern double fd_atan(double);
extern double fd_exp(double);
extern double fd_log(double);
extern double fd_log10(double);
extern double fd_pow(double, double);
extern double fd_hypot(double, double);
extern double fd_expm1(double);
extern double fd_log1p(double);
extern double fd_erf(double);
extern double fd_erfc(double);
extern double fd_fabs(double);
extern double fd_floor(double);
extern double fd_copysign(double, double);
extern double fd_scalbn(double, int);
extern int fd_finite(double);
extern int fd_isnan(double);

extern double __ieee754_acos(double);
extern double __ieee754_asin(double);
extern double __ieee754_atan2(double, double);
extern double __ieee754_cosh(double);
extern double __ieee754_sinh(double);
extern double __ieee754_exp(double);
extern double __ieee754_log(double);
extern double __ieee754_log10(double);
extern double __ieee754_pow(double, double);
extern double __ieee754_hypot(double, double);
extern double __ieee754_sqrt(double);
extern int __ieee754_rem_pio2(double, double*);
extern int __kernel_rem_pio2(double*, double*, int, int, int, const int*);
extern double __kernel_cos(double, double);
extern double __kernel_sin(double, double, int);
extern double __kernel_tan(double, double, int);

#endif
