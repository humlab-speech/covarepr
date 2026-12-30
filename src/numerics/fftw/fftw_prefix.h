/* covarepr: included by every vendored FFTW .c, directly after ../../cvp_fp.h (the no-FMA pragma). See PATCHES. */
#ifndef COVAREPR_FFTW_PREFIX_H
#define COVAREPR_FFTW_PREFIX_H
#include "fftw_quiet.h"
#ifndef COVAREPR_FFTW_NO_RENAME /* set only by tools/numerics/gen_fftw_rename.sh */
#include "fftw_rename.h"
#endif
#endif
