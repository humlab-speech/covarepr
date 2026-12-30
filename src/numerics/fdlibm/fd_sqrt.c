/* IEEE 754 sqrt is correctly rounded, so the hardware instruction equals fdlibm e_sqrt.c bit for bit. */
#include "../../cvp_fp.h"
#include <math.h>
double fd_ieee754_sqrt(double x) { return sqrt(x); }
