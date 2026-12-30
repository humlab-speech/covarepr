/* Wrapper-free entry points: the ieee754 kernels under their public fd_ names. Matches MATLAB, which calls
 * __ieee754_* without the SVID/errno wrappers (w_*.c are not vendored). */
#include "../../cvp_fp.h"
#include "fdlibm.h"

double fd_acos(double x) { return __ieee754_acos(x); }
double fd_asin(double x) { return __ieee754_asin(x); }
double fd_atan2(double y, double x) { return __ieee754_atan2(y, x); }
double fd_cosh(double x) { return __ieee754_cosh(x); }
double fd_sinh(double x) { return __ieee754_sinh(x); }
double fd_exp(double x) { return __ieee754_exp(x); }
double fd_log(double x) { return __ieee754_log(x); }
double fd_log10(double x) { return __ieee754_log10(x); }
double fd_pow(double x, double y) { return __ieee754_pow(x, y); }
double fd_hypot(double x, double y) { return __ieee754_hypot(x, y); }
