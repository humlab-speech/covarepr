/* covarepr: silences compiler warnings in the unmodified FFTW 3.3.8 sources (no algorithm is edited). Observed with
   -Wall -Wextra -pedantic on Apple clang 21 and gcc 15: codelet macros that leave a comma expression unused, and
   null-pointer offsets in dft/direct.c and dft/dftw-direct.c that FFTW uses only to compute strides. */
#ifndef COVAREPR_FFTW_QUIET_H
#define COVAREPR_FFTW_QUIET_H
#if defined(__clang__)
#pragma clang diagnostic ignored "-Wunused-value"
#pragma clang diagnostic ignored "-Wnull-pointer-arithmetic"
#elif defined(__GNUC__)
#pragma GCC diagnostic ignored "-Wunused-value"
#endif
#endif
