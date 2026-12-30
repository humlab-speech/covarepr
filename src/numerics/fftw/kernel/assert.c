#include "../../../cvp_fp.h" /* covarepr: no FMA, must come first */
#include "fftw_prefix.h" /* covarepr: covarepr_ symbol prefix, warning pragmas */
/*
 * Copyright (c) 2003, 2007-14 Matteo Frigo
 * Copyright (c) 2003, 2007-14 Massachusetts Institute of Technology
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 *
 */

/* covarepr patch (see PATCHES): the original printed to stderr and called abort()/exit(). An R package may do
   neither, so a failed check (out of memory in X(malloc_plain), or an internal "can't happen") calls a hook that the
   caller installs with covarepr_fftw_set_fatal_hook() and that must not return (e.g. it longjmps or throws).
   Without a hook, or if it returns, the process traps: FFTW cannot continue after a failed check. */

#include "kernel/ifftw.h"
#include "covarepr_fftw.h"

static covarepr_fftw_fatal_fn fatal_hook = 0;

covarepr_fftw_fatal_fn covarepr_fftw_set_fatal_hook(covarepr_fftw_fatal_fn f)
{
     covarepr_fftw_fatal_fn old = fatal_hook;
     fatal_hook = f;
     return old;
}

void X(assertion_failed)(const char *s, int line, const char *file)
{
     if (fatal_hook)
	  fatal_hook(s, line, file);
#if defined(__GNUC__)
     __builtin_trap();
#else
     *(volatile int *) 0 = 0;
#endif
}
