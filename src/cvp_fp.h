// No fused multiply-add: MATLAB does not fuse, and fusing changes ill-conditioned filter outputs
// by up to 1e-2. Pragmas because CRAN rejects -ffp-contract=off in Makevars. Include this first.
#pragma once
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif
