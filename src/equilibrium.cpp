// Leading eigenpair of t(Q) + diag(r) for a tridiagonal generator Q
// (TempoEquilibrium() in R/Moments.R), to high relative accuracy (#59).
//
// Eliminating c I - Q - diag(r) from the top gives pivots up[k] + d[k], with
//   d[k] = c - r[k] + down[k - 1] * d[k - 1] / (up[k - 1] + d[k - 1]).
// Q's rows sum to zero, so its entries, which may exceed the growth rate by
// 18 orders of magnitude, never cancel, as they do in a general eigensolver.
// c exceeds the growth rate exactly when every pivot is positive.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

using namespace Rcpp;

namespace {
class Elimination {
 public:
  // up[k]: rate from bin k to k + 1; down[k]: from k + 1 to k
  Elimination(const NumericVector& up, const NumericVector& down,
              const NumericVector& r)
    : K_(r.size()), up_(up), down_(down), r_(r), top_(K_), bottom_(K_) {}

  // Eliminate from the top; true if c exceeds the growth rate
  bool Exceeds(double c) {
    for (int k = 0; k < K_; ++k) {
      top_[k] = c - r_[k] + (k ? FromBelow(k) : 0.0);
      if (!(top_[k] + (k + 1 < K_ ? up_[k] : 0.0) > 0)) return false;
    }
    return true;
  }

  // Equilibrium at the c last given to Exceeds(), which must have exceeded
  NumericVector Equilibrium(double c) {
    for (int k = K_ - 1; k >= 0; --k) {
      bottom_[k] = c - r_[k] + (k + 1 < K_ ? FromAbove(k) : 0.0);
    }
    // Join the two eliminations at the least defect, i.e. near the mode of the
    // product of the left and right eigenvectors
    int join = 0;
    double least = std::numeric_limits<double>::infinity();
    for (int k = 0; k < K_; ++k) {
      const double defect = std::fabs(
        c - r_[k] + (k ? FromBelow(k) : 0.0) + (k + 1 < K_ ? FromAbove(k) : 0.0)
      );
      if (defect < least) {
        least = defect;
        join = k;
      }
    }
    std::vector<double> logP(K_, 0.0);
    for (int k = join - 1; k >= 0; --k) {
      logP[k] = logP[k + 1] + std::log(down_[k]) - std::log(up_[k] + top_[k]);
    }
    for (int k = join + 1; k < K_; ++k) {
      logP[k] = logP[k - 1] + std::log(up_[k - 1]) -
        std::log(down_[k - 1] + bottom_[k]);
    }
    const double most = *std::max_element(logP.begin(), logP.end());
    NumericVector p(K_);
    double total = 0.0;
    for (int k = 0; k < K_; ++k) total += p[k] = std::exp(logP[k] - most);
    for (int k = 0; k < K_; ++k) p[k] /= total;
    return p;
  }

 private:
  double FromBelow(int k) const {
    return down_[k - 1] * (top_[k - 1] / (up_[k - 1] + top_[k - 1]));
  }
  double FromAbove(int k) const {
    return up_[k] * (bottom_[k + 1] / (down_[k] + bottom_[k + 1]));
  }

  const int K_;
  const NumericVector up_, down_, r_;
  std::vector<double> top_, bottom_;
};

// Least double found to exceed the growth rate, a weighted mean of r.  Bisects
// to adjacent doubles, on a log scale while the bounds differ by orders of
// magnitude
double Growth(Elimination& solve, const NumericVector& r) {
  double lo = min(r), hi = max(r);
  hi += std::max(4 * std::numeric_limits<double>::epsilon() * std::fabs(hi),
                 std::numeric_limits<double>::min());
  while (true) {
    double c = lo + (hi - lo) / 2;
    if (lo < 0 && hi > 0) {
      c = 0;
    } else if (lo >= 0 && hi > 4 * lo) {
      c = lo > 0 ? std::sqrt(lo) * std::sqrt(hi) : hi / 1024;
    } else if (hi <= 0 && lo < 4 * hi) {
      c = hi < 0 ? -std::sqrt(-lo) * std::sqrt(-hi) : lo / 1024;
    }
    if (!(c > lo && c < hi)) break;
    (solve.Exceeds(c) ? hi : lo) = c;
  }
  solve.Exceeds(hi);
  return hi;
}
}  // namespace

// [[Rcpp::export(name = ".EquilibriumCpp")]]
List EquilibriumCpp(NumericVector up, NumericVector down, NumericVector r) {
  Elimination rough(up, down, r);
  const double growth = Growth(rough, r);
  // The growth rate may differ from a bin's net rate by less than its last
  // digit, and that difference sets p: solve again relative to the nearest rate
  double origin = r[0];
  for (double rk : r) {
    if (std::fabs(rk - growth) < std::fabs(origin - growth)) origin = rk;
  }
  const NumericVector shifted = r - origin;
  Elimination solve(up, down, shifted);
  const double offset = Growth(solve, shifted);
  return List::create(_["p"] = solve.Equilibrium(offset),
                      _["growth"] = origin + offset);
}
