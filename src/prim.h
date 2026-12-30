// Primitives reproducing MATLAB behaviour. Indices are 0-based here.
#pragma once
#include "cvp_arma.h"
#include <cstdint>
#include <functional>

namespace cvp {

// Functions taking a matrix work down the columns, except that a 1-by-N input is processed along
// its row (MATLAB's first non-singleton dimension)
inline bool is_row(const arma::mat& x) { return x.n_rows == 1 && x.n_cols > 1; }

// prim_net: one tansig hidden layer into one logsig output
struct Net { arma::mat IW, LW; arma::vec b1; double b2; };
arma::rowvec net_sim(const Net& net, const arma::mat& X);  // X: features x frames

// prim_stats. sum/mean reproduce MATLAB's accumulation order (one computational thread above 89000 elements);
// sumsq is sum(x.^2). Call them qualified (cvp::sum): unqualified sum() on an Armadillo expression finds arma::sum.
double sum(const double* x, arma::uword n);
double sum(const arma::vec& x);
double mean(const arma::vec& x);
double sumsq(const arma::vec& x);
double median(const arma::vec& x);
double stddev(const arma::vec& x);                 // N-1
double skewness(const arma::vec& x);
arma::vec unwrap(const arma::vec& x);
arma::vec wrap(const arma::vec& x);                // misc/wrap.m
arma::vec polyfit(const arma::vec& x, const arma::vec& y, int n);  // descending powers
arma::vec mag2db(const arma::vec& x);
arma::vec frq2mel(const arma::vec& x);             // voicebox
arma::vec zerocros_b(const arma::vec& x);          // 1-based fractional crossing times

// prim_windows
arma::vec blackman(int n);
arma::vec hamming(int n);
arma::vec hann(int n);
arma::vec hanning(int n);
arma::mat buffer_delay(const arma::vec& x, int p);  // buffer([x;zeros(p,1)],p+1,p)
struct Frames { arma::mat f; arma::vec t; };
Frames enframe(const arma::vec& x, const arma::vec& win, int inc);
arma::mat dct(const arma::mat& x);                  // columns, orthonormal DCT-II
arma::mat idct(const arma::mat& y, int n);

// prim_fft (FFTW 3.3.8, MATLAB's choices: r2c for real input, c2r for symmetric inverses; thread-safe)
arma::cx_vec fft(const arma::vec& x, int n);        // truncate or zero-pad to n
arma::cx_vec fft(const arma::cx_vec& x, int n);
arma::cx_vec ifft(const arma::cx_vec& x);           // exactly conjugate-symmetric input: c2r, real result (MATLAB)
arma::vec ifft_symmetric(const arma::cx_vec& x);
// Raw helpers (n < 0 throws, n == 0 does nothing). Plans are out of place: input and output must not overlap.
void rfft(const double* x, int n, std::complex<double>* half);   // bins 0..n/2 of fft(x), x of length n
void irfft(const std::complex<double>* half, int n, double* x);  // ifft(., 'symmetric') from bins 0..n/2
arma::vec xcorr(const arma::vec& x, const arma::vec& y, int maxlag, bool coeff);  // maxlag < 0: full
// internal diagnostics: plan cache size, cumulative hits/misses/evictions since reset
void fft_cache_stats(long long* size, long long* hits, long long* misses, long long* evictions);
void fft_cache_reset_stats(bool clear_cache = false);   // clear_cache also drops every cached plan

// prim_filter (column-wise)
arma::mat filter(const arma::vec& b, const arma::vec& a, const arma::mat& x);
arma::mat filtfilt(const arma::vec& b, const arma::vec& a, const arma::mat& x);
arma::mat medfilt1(const arma::mat& x, int n);
arma::vec smooth(const arma::vec& x, int span);

// prim_lpc: rows of a are channels, as in MATLAB
struct Lpc { arma::mat a; arma::rowvec e; };
Lpc lpc(const arma::mat& x, int p);          // columns of x
Lpc levinson(const arma::vec& r, int p);

// prim_interp
enum class Interp { linear, nearest, spline };
arma::vec interp1(const arma::vec& x, const arma::vec& y, const arma::vec& xi, Interp m,
                  bool extrap, double fill);
arma::cx_vec interp1(const arma::vec& x, const arma::cx_vec& y, const arma::vec& xi, Interp m,
                     bool extrap, double fill);
arma::vec interp1q(const arma::vec& x, const arma::vec& y, const arma::vec& xi);

// prim_peaks
arma::uvec findpeaks(const arma::vec& x);                   // 0-based
struct Peaks { arma::vec k, v; };                           // k 0-based, fractional if quadratic
Peaks v_findpeaks(const arma::vec& x, bool quadratic, bool valleys, double w);  // w < 0: no spacing

// prim_opt
arma::cx_vec roots(const arma::vec& c);
struct Min { double x, fval; int exitflag; };
Min fminbnd(const std::function<double(double)>& f, double lo, double hi, double tolx,
            int maxiter, int maxfun = 500);
arma::mat kmeans_start(const arma::mat& X, const arma::mat& start);  // returns centroids

// prim_iir: Wn has one element (low/high pass) or two (band pass)
struct Ba { arma::vec b, a; };
// With tabulated = true, designs listed in iir_tables.h return MATLAB's coefficients exactly
Ba butter(int n, const arma::vec& Wn, bool high, bool tabulated = true);
Ba ellip(int n, double Rp, double Rs, const arma::vec& Wn, bool high, bool tabulated = true);
arma::vec tabulated_zi(const arma::vec& b, const arma::vec& a);  // empty if not recorded
inline bool is_tabulated(const Ba& f) { return !tabulated_zi(f.b, f.a).is_empty(); }
struct Ord { int n; arma::vec Wn; };
Ord ellipord(const arma::vec& Wp, const arma::vec& Ws, double Rp, double Rs);  // high pass if Wp > Ws
Ord buttord(const arma::vec& Wp, const arma::vec& Ws, double Rp, double Rs);

// prim_resample
arma::vec kaiser(int n, double beta);
arma::vec firls(int N, const arma::vec& F, const arma::vec& A, const arma::vec& W);
// prim_linalg: MATLAB's A\b for symmetric positive definite A (LAPACK dpotrf/dpotrs order); false if not PD
bool solve_spd(const arma::mat& A, const arma::vec& b, arma::vec& x);
arma::vec resample_filter(std::int64_t p, std::int64_t q);
arma::vec resample(const arma::vec& x, std::int64_t p, std::int64_t q);      // MATLAB defaults n = 10, beta = 5

// prim_linspace
arma::vec linspace(double a, double b, int n);

}
