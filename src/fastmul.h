// fastmul.h --- rigorous enclosure of the product of interval matrices in the midpoint-radius form
// (S. M. Rump, "Fast and parallel interval arithmetic", BIT 39 (1999) 534-554).
//
// For A in [Am - Ar, Am + Ar] and B in [Bm - Br, Bm + Br] (entrywise) we have
//     A B in [ Am Bm - Rr, Am Bm + Rr ],   Rr = |Am| Br + Ar (|Bm| + Br),
// and the floating-point errors are controlled by directed rounding: Am Bm is computed once rounded
// downwards and once upwards, all radii are computed rounded upwards. Only additions and multiplications
// of doubles are used, in plain loops, under the rounding mode set by fesetround (the compiler flag
// -frounding-math, given by capd-config, forbids optimisations which ignore the rounding mode; FMA
// contraction is switched off below). The result contains the exact product of any matrices with entries in the
// given intervals; compared with the entrywise interval product it can only be slightly wider (by the
// cross terms of the radii).
//
// Copyright (C) 2026 Anna Gierzkiewicz. Licensed under the GNU GPL v3 (see LICENSE).
#pragma once
#include <cfenv>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <capd/capdlib.h>

#pragma STDC FENV_ACCESS ON
#pragma GCC optimize("fp-contract=off")

namespace mgh {

// RAII guard restoring the rounding mode to nearest
struct RoundingGuard { ~RoundingGuard() { std::fesetround(FE_TONEAREST); } };

// C += A * B for row-major double matrices (m x k) * (k x n), in the current rounding mode
static inline void gemmAcc(const double* A, const double* B, double* C, int m, int k, int n) {
  for (int i = 0; i < m; ++i) {
    double* c = C + (size_t)i * n;
    const double* a = A + (size_t)i * k;
    for (int l = 0; l < k; ++l) {
      const double al = a[l];
      if (al == 0.) continue;
      const double* b = B + (size_t)l * n;
      for (int j = 0; j < n; ++j) c[j] += al * b[j];
    }
  }
}

// rigorous enclosure of A * B
template <class IMat>
IMat rigorousMul(const IMat& A, const IMat& B) {
  const int m = A.numberOfRows(), k = A.numberOfColumns(), n = B.numberOfColumns();
  if ((int)B.numberOfRows() != k) throw std::runtime_error("rigorousMul: dimensions do not match");
  RoundingGuard guard;
  std::vector<double> Am((size_t)m * k), Ar((size_t)m * k), Aa((size_t)m * k);
  std::vector<double> Bm((size_t)k * n), Br((size_t)k * n), Bs((size_t)k * n);
  std::fesetround(FE_UPWARD);
  for (int i = 0; i < m; ++i) for (int l = 0; l < k; ++l) {
    double lo = A[i][l].leftBound(), hi = A[i][l].rightBound();
    double mid = 0.5 * (lo + hi);                       // any value; the radius below is an upper bound
    double r = std::max(mid - lo, hi - mid);            // rounded upwards
    size_t q = (size_t)i * k + l; Am[q] = mid; Ar[q] = r; Aa[q] = std::fabs(mid);
  }
  for (int l = 0; l < k; ++l) for (int j = 0; j < n; ++j) {
    double lo = B[l][j].leftBound(), hi = B[l][j].rightBound();
    double mid = 0.5 * (lo + hi);
    double r = std::max(mid - lo, hi - mid);
    size_t q = (size_t)l * n + j; Bm[q] = mid; Br[q] = r; Bs[q] = std::fabs(mid) + r;   // rounded upwards
  }
  std::vector<double> Cup((size_t)m * n, 0.), Cdn((size_t)m * n, 0.), Rr((size_t)m * n, 0.);
  gemmAcc(Am.data(), Bm.data(), Cup.data(), m, k, n);   // upper bound of Am Bm
  gemmAcc(Aa.data(), Br.data(), Rr.data(), m, k, n);    // |Am| Br       (rounded upwards)
  gemmAcc(Ar.data(), Bs.data(), Rr.data(), m, k, n);    // + Ar (|Bm| + Br)
  std::vector<double> up((size_t)m * n);
  for (size_t q = 0; q < up.size(); ++q) up[q] = Cup[q] + Rr[q];
  std::fesetround(FE_DOWNWARD);
  gemmAcc(Am.data(), Bm.data(), Cdn.data(), m, k, n);   // lower bound of Am Bm
  IMat C(m, n);
  for (int i = 0; i < m; ++i) for (int j = 0; j < n; ++j) {
    size_t q = (size_t)i * n + j;
    double lo = Cdn[q] - Rr[q];                         // rounded downwards
    C[i][j] = capd::interval(lo, up[q]);
  }
  return C;
}

}  // namespace mgh
