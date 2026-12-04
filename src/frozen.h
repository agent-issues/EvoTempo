#ifndef EVOTEMPO_FROZEN_H
#define EVOTEMPO_FROZEN_H

// C++ view of the frozen-E proposal model (`set` from .Precompute() and
// .AddSlices() in R/Paths.R), and the helpers that R/Paths.R defines on it.
//
// The view reads the arrays of `set` in place: nothing of size K x K or
// nAge x K is copied, so a view costs O(K) to build.  It is valid while the
// R list it was built from is.
//
// The transfer matrix of slice s over a span t,
//   M = (V diag(exp(values t)) V^T) o outer(1 / halfPi, halfPi),
// is never formed: Row(), Col(), MatVec() and VecMat() apply it in O(K^2)
// from the eigenpairs of the slice.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace EvoTempo {

// A proposal that cannot be drawn numerically; R callers reject it
struct InfeasibleProposal : public std::runtime_error {
  explicit InfeasibleProposal(const std::string& m) : std::runtime_error(m) {}
};

// findInterval(x, v) for sorted v: number of elements <= x
inline int FindInterval(double x, const double* v, int n) {
  return static_cast<int>(std::upper_bound(v, v + n, x) - v);
}

inline int FindInterval(double x, const std::vector<double>& v) {
  return FindInterval(x, v.data(), static_cast<int>(v.size()));
}

// One slice: E at its midpoint, and the eigenpairs of its symmetrized
// generator (vectors: K x K column-major, one eigenvector per column)
struct Slice {
  const double* eBar = nullptr;
  const double* values = nullptr;
  const double* vectors = nullptr;
};

struct FrozenSet {
  int K = 0;
  int nSlice = 0;
  int nAge = 0;
  int nBound = 0;
  bool joint = false;
  double removal = 0.0, rho = 1.0;
  std::string condition;
  const double* Q = nullptr;  // K x K column-major
  std::vector<double> lambda, sigma, psi, prior, survive;
  const double* halfPi = nullptr;
  const double* bounds = nullptr;
  std::vector<Slice> slices;
  // nAge x K column-major
  const double* egAges = nullptr;
  const double* egE = nullptr;
  const double* egG = nullptr;
  const double* egDE = nullptr;

  // withSlices = FALSE for a set from .Precompute() alone
  explicit FrozenSet(Rcpp::List set, bool withSlices = true) {
    SEXP q = set["Q"];
    K = Rf_nrows(q);
    Q = Real(q);
    lambda = Rep(set["lambda"]);
    sigma = Rep(set["sigma"]);
    psi = Rep(set["psi"]);
    prior = Rep(set["prior"]);
    survive = Rep(set["survive"]);
    joint = Rcpp::as<bool>(set["joint"]);
    removal = Rcpp::as<double>(set["removal"]);
    rho = Rcpp::as<double>(set["rho"]);
    condition = Rcpp::as<std::string>(set["condition"]);
    Rcpp::List eg = set["eg"];
    SEXP ages = eg["ages"];
    nAge = Rf_length(ages);
    egAges = Real(ages);
    egE = Real(eg["E"]);
    egG = Real(eg["G"]);
    egDE = Real(eg["dE"]);
    if (withSlices) {
      SEXP hp = set["halfPi"], b = set["bounds"];
      halfPi = Real(hp);
      nBound = Rf_length(b);
      bounds = Real(b);
      Rcpp::List sl = set["slices"];
      nSlice = sl.size();
      slices.resize(nSlice);
      for (int s = 0; s < nSlice; ++s) {
        // A slice that has not been computed is NULL (.AddSlices(which = ))
        if (Rf_isNull(sl[s])) continue;
        Rcpp::List one = sl[s];
        SEXP vec = one["vectors"], val = one["values"], eb = one["eBar"];
        if (Rf_nrows(vec) != K || Rf_ncols(vec) != K || Rf_length(val) != K ||
            Rf_length(eb) != K) {
          Rcpp::stop("Slice %d does not match the model", s + 1);
        }
        slices[s].eBar = Real(eb);
        slices[s].values = Real(val);
        slices[s].vectors = Real(vec);
      }
    }
  }

  // The doubles of x, in place; a vector of another type is converted, and
  // the copy kept for the life of the view
  const double* Real(SEXP x) {
    if (TYPEOF(x) == REALSXP) return REAL(x);
    keep_.push_back(Rcpp::NumericVector(x));  // # nocov
    return REAL(keep_.back());                // # nocov
  }

  std::vector<double> Rep(SEXP x) const {
    const Rcpp::NumericVector v(x);
    std::vector<double> out(K);
    for (int k = 0; k < K; ++k) out[k] = v[v.size() == 1 ? 0 : k];
    return out;
  }

  double q(int i, int j) const { return Q[i + static_cast<std::size_t>(j) * K]; }

  // .Hermite(eg, at, bin, value): G (with derivative E) or E (with dE);
  // bin is zero-based
  double Hermite(double at, int bin, bool G) const {
    int i = FindInterval(at, egAges, nAge);
    i = std::max(1, std::min(i, nAge - 1)) - 1;  // all.inside, zero-based
    const double h = egAges[i + 1] - egAges[i];
    const double u = (at - egAges[i]) / h;
    const double* y = G ? egG : egE;
    const double* dy = G ? egE : egDE;
    const std::size_t i0 = i + static_cast<std::size_t>(bin) * nAge, i1 = i0 + 1;
    const double u2 = u * u, u3 = u2 * u;
    return (2 * u3 - 3 * u2 + 1) * y[i0] + (u3 - 2 * u2 + u) * h * dy[i0] +
      (3 * u2 - 2 * u3) * y[i1] + (u3 - u2) * h * dy[i1];
  }

  // .TipValues() for one tip in bin k (zero-based)
  double TipValue(int type, double age, int k) const {
    if (type == 0) return rho;
    if (type == 1) return psi[k] * (removal + (1 - removal) * Hermite(age, k, false));
    return 0.0;
  }

  // Slice s (zero-based), which must have been computed
  const Slice& At(int s) const {
    if (s < 0 || s >= nSlice) Rcpp::stop("Slice %d out of range", s + 1);  // # nocov
    if (!slices[s].vectors) Rcpp::stop("Slice %d has not been computed", s + 1);
    return slices[s];
  }

  // exp(values * span) of slice s (zero-based); ex has length K.  Every
  // kernel of a slice takes ex from here, which checks the slice.
  void Exp(int s, double span, double* ex) const {
    const double* val = At(s).values;
    for (int k = 0; k < K; ++k) ex[k] = std::exp(val[k] * span);
  }

  // Row i of the transfer matrix of slice s, given ex from Exp():
  //   out[j] = (sum_k V[i, k] (ex[k] V[j, k])) ((1 / hp[i]) hp[j]).
  // The sum runs over k in increasing order with these products, as the
  // dense .SliceExp() computes each entry, so that a row has the same bits.
  void Row(int s, const double* ex, int i, double* out) const {
    const double* V = slices[s].vectors;
    std::fill(out, out + K, 0.0);
    for (int k = 0; k < K; ++k) {
      const double* col = V + static_cast<std::size_t>(k) * K;
      const double vi = col[i], ek = ex[k];
      for (int j = 0; j < K; ++j) out[j] += vi * (ek * col[j]);
    }
    const double inv = 1 / halfPi[i];
    for (int j = 0; j < K; ++j) out[j] *= inv * halfPi[j];
  }

  // Column j of the transfer matrix of slice s:
  //   out[i] = (sum_k V[i, k] (ex[k] V[j, k])) ((1 / hp[i]) hp[j]),
  // with the bits of the dense entry
  void Col(int s, const double* ex, int j, double* out) const {
    const double* V = slices[s].vectors;
    std::fill(out, out + K, 0.0);
    for (int k = 0; k < K; ++k) {
      const double* col = V + static_cast<std::size_t>(k) * K;
      const double t = ex[k] * col[j];
      for (int i = 0; i < K; ++i) out[i] += col[i] * t;
    }
    const double hj = halfPi[j];
    for (int i = 0; i < K; ++i) out[i] *= (1 / halfPi[i]) * hj;
  }

  // out = V (ex * (V^T x)); x and out may not overlap; work has length K
  void Apply(int s, const double* ex, const double* x, double* out,
             double* work) const {
    const double* V = slices[s].vectors;
    for (int k = 0; k < K; ++k) {
      const double* col = V + static_cast<std::size_t>(k) * K;
      double c = 0.0;
      for (int i = 0; i < K; ++i) c += col[i] * x[i];
      work[k] = ex[k] * c;
    }
    std::fill(out, out + K, 0.0);
    for (int k = 0; k < K; ++k) {
      const double* col = V + static_cast<std::size_t>(k) * K;
      const double c = work[k];
      for (int i = 0; i < K; ++i) out[i] += col[i] * c;
    }
  }

  // out = M b = (1 / hp) * (V (ex * (V^T (hp * b)))): a backward step.
  // scratch has length 2 K; b and out may be the same array.
  void MatVec(int s, const double* ex, const double* b, double* out,
              double* scratch) const {
    double* x = scratch + K;
    for (int i = 0; i < K; ++i) x[i] = halfPi[i] * b[i];
    Apply(s, ex, x, out, scratch);
    for (int i = 0; i < K; ++i) out[i] /= halfPi[i];
  }

  // out = a M = hp * (V (ex * (V^T (a / hp)))): a forward step.
  // scratch has length 2 K; a and out may be the same array.
  void VecMat(int s, const double* ex, const double* a, double* out,
              double* scratch) const {
    double* x = scratch + K;
    for (int i = 0; i < K; ++i) x[i] = a[i] / halfPi[i];
    Apply(s, ex, x, out, scratch);
    for (int i = 0; i < K; ++i) out[i] *= halfPi[i];
  }

  // .SliceExp(set, s, span), s zero-based; out K x K column-major.  For
  // tests: no kernel forms the matrix.
  void SliceExp(int s, double span, std::vector<double>& out) const {
    const double* V = At(s).vectors;
    std::vector<double> ex(K);
    Exp(s, span, ex.data());
    out.assign(static_cast<std::size_t>(K) * K, 0.0);
    for (int j = 0; j < K; ++j) {
      for (int i = 0; i < K; ++i) {
        double s0 = 0.0;
        for (int k = 0; k < K; ++k) {
          s0 += V[i + k * K] * (ex[k] * V[j + k * K]);
        }
        out[i + static_cast<std::size_t>(j) * K] = s0 * ((1 / halfPi[i]) * halfPi[j]);
      }
    }
  }

private:
  std::vector<Rcpp::NumericVector> keep_;
};

// Pieces of one branch (.Pieces): boundaries, old to young, and the
// one-based index of the slice that each piece lies in
struct Pieces {
  std::vector<double> edges;
  std::vector<int> slice;

  int Count() const { return static_cast<int>(slice.size()); }
  double Span(int j) const { return edges[j] - edges[j + 1]; }
};

}  // namespace EvoTempo

#endif  // EVOTEMPO_FROZEN_H
