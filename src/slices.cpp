// Frozen-E slices of the path proposal (.AddSlices() in R/Paths.R): per
// slice, E at the slice midpoint and the eigendecomposition of the
// symmetrized frozen generator, which is tridiagonal.

#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#include "frozen.h"
#include <algorithm>
#include <cmath>
#include <vector>
#ifndef FCONE
# define FCONE
#endif

using namespace Rcpp;

// `mids`: slice midpoints; `off`: off-diagonal of the symmetrized generator;
// `which`: one-based indices of the slices to compute (the others are NULL).
// The eigenpairs come from LAPACK's dstevr (relatively robust
// representations), in O(K^2) per slice.  Eigenvalues are returned in
// decreasing order, as by eigen(symmetric = TRUE); eigenvector signs may
// differ from eigen(), which no caller depends on.
// [[Rcpp::export(name = ".SlicesCpp")]]
List SlicesCpp(List set, NumericVector mids, NumericVector off, IntegerVector which) {
  const EvoTempo::FrozenSet fs(set, false);
  int K = fs.K;
  const int nSlice = mids.size();
  if (off.size() != K - 1) Rcpp::stop("`off` needs one value per pair of adjacent bins");
  List out(nSlice);
  int lwork = std::max(20 * K, 1), liwork = std::max(10 * K, 1);
  std::vector<double> d(K), e(std::max(K - 1, 1)), w(K),
    z(static_cast<std::size_t>(K) * K), work(lwork);
  std::vector<int> isuppz(2 * std::max(K, 1)), iwork(liwork);
  for (int i = 0; i < which.size(); ++i) {
    const int s = which[i] - 1;
    if (s < 0 || s >= nSlice) Rcpp::stop("Slice %d out of range", s + 1);
    NumericVector eBar(K), values(K);
    NumericMatrix vectors(K, K);
    for (int k = 0; k < K; ++k) {
      eBar[k] = fs.Hermite(mids[s], k, false);
      d[k] = fs.q(k, k) + 2 * fs.lambda[k] * eBar[k] - fs.sigma[k];
    }
    bool finite = true;
    for (int k = 0; k < K; ++k) finite = finite && std::isfinite(d[k]);
    for (int k = 0; k + 1 < K; ++k) finite = finite && std::isfinite(off[k]);
    if (!finite) {
      // No eigenpairs: every kernel of the slice is NaN, and draws through it
      // are infeasible
      std::fill(values.begin(), values.end(), NA_REAL);
      std::fill(vectors.begin(), vectors.end(), NA_REAL);
      out[s] = List::create(_["eBar"] = eBar, _["values"] = values,
                            _["vectors"] = vectors);
      continue;
    }
    // dstevr may scale d and e in place
    std::copy(off.begin(), off.end(), e.begin());
    int info = 0, m = 0, il = 0, iu = 0;
    double vl = 0.0, vu = 0.0, abstol = 0.0;
    F77_CALL(dstevr)("V", "A", &K, d.data(), e.data(), &vl, &vu, &il, &iu, &abstol,
                     &m, w.data(), z.data(), &K, isuppz.data(), work.data(), &lwork,
                     iwork.data(), &liwork, &info FCONE FCONE);
    if (info != 0 || m != K) Rcpp::stop("dstevr failed (info = %d)", info);  // # nocov
    // Ascending from dstevr; reverse
    for (int k = 0; k < K; ++k) {
      const int src = K - 1 - k;
      values[k] = w[src];
      std::copy(z.begin() + static_cast<std::size_t>(src) * K,
                z.begin() + static_cast<std::size_t>(src + 1) * K,
                vectors.begin() + static_cast<std::size_t>(k) * K);
    }
    out[s] = List::create(_["eBar"] = eBar, _["values"] = values,
                          _["vectors"] = vectors);
  }
  return out;
}
