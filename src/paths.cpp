// Tempo paths on a fixed time tree: C++ engine for the frozen messages,
// forward-filtering backward-sampling with endpoint-conditioned bridges, and
// the exact augmented density.  Each function reproduces its namesake in
// R/Paths.R (without the "Cpp" suffix), draws random numbers from R's
// generator in the same order, and reads and returns the same R structures,
// so the two engines are interchangeable within one chain.

#include <Rcpp.h>
#include "frozen.h"
#include "paths.h"
#include "tree.h"
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

using namespace Rcpp;
using EvoTempo::FindInterval;
using EvoTempo::FrozenSet;
using EvoTempo::InfeasibleProposal;
using EvoTempo::Pieces;
using EvoTempo::TreeView;

namespace EvoTempo {

double Unif() { return R::runif(0.0, 1.0); }

// .Sample1(): one-based draw from weights w
int Sample1(const std::vector<double>& w) {
  std::vector<double> cw(w.size());
  long double total = 0.0;
  for (std::size_t i = 0; i < w.size(); ++i) {
    total += std::max(w[i], 0.0);
    cw[i] = static_cast<double>(total);
  }
  const double tot = cw.empty() ? 0.0 : cw.back();
  if (!std::isfinite(tot) || !(tot > 0)) {
    throw InfeasibleProposal("No positive finite weight to sample from");
  }
  const int idx = FindInterval(Unif() * tot, cw) + 1;
  return idx > static_cast<int>(w.size()) ? static_cast<int>(w.size()) : idx;
}

double LongSum(const std::vector<double>& x) {
  long double s = 0.0;
  for (double v : x) s += v;
  return static_cast<double>(s);
}

// max() as R computes it: NaN if any element is NaN
double RMax(const std::vector<double>& x) {
  double top = R_NegInf;
  for (double v : x) {
    if (std::isnan(v)) return v;
    if (v > top) top = v;
  }
  return top;
}

List PathToR(const Path& p) {
  return List::create(_["t"] = NumericVector(p.t.begin(), p.t.end()),
                      _["k"] = IntegerVector(p.k.begin(), p.k.end()));
}

// Rcpp would truncate a fractional bin to an integer silently.  Messages and
// their order are those of .CheckWhole() in R/Paths.R.
int WholeBin(double v) {
  if (ISNAN(v)) return NA_INTEGER;
  if (std::isinf(v)) Rcpp::stop("Bin %s out of range", v > 0 ? "Inf" : "-Inf");
  if (v != std::floor(v)) Rcpp::stop("Bin %.15g is not a whole number", v);
  if (std::fabs(v) > INT_MAX) Rcpp::stop("Bin %.15g out of range", v);
  return static_cast<int>(v);
}

void CheckBinType(SEXP x) {
  if (TYPEOF(x) != INTSXP && TYPEOF(x) != REALSXP) Rcpp::stop("Bins must be numbers");
}

int BinFromR(SEXP x) {
  if (Rf_length(x) != 1) Rcpp::stop("A bin must be a single value");
  CheckBinType(x);
  if (TYPEOF(x) == REALSXP) return WholeBin(REAL(x)[0]);
  return INTEGER(x)[0];
}

IntegerVector BinsFromR(SEXP x) {
  if (Rf_isNull(x)) return IntegerVector(0);
  CheckBinType(x);
  if (TYPEOF(x) == INTSXP) return IntegerVector(x);
  const R_xlen_t n = XLENGTH(x);
  IntegerVector out(n);
  for (R_xlen_t i = 0; i < n; ++i) out[i] = WholeBin(REAL(x)[i]);
  return out;
}

// Element `name` of a list, or NULL, without the temporaries of Rcpp's l[name]
SEXP Element(SEXP l, const char* name) {
  SEXP out = R_NilValue;
  if (TYPEOF(l) != VECSXP) return out;
  const SEXP names = Rf_getAttrib(l, R_NamesSymbol);
  for (R_xlen_t i = Rf_xlength(names) - 1; i >= 0; --i) {
    if (std::strcmp(CHAR(STRING_ELT(names, i)), name) == 0) out = VECTOR_ELT(l, i);
  }
  return out;
}

// Read for every branch in every evaluation, so the usual types are not copied
// through Rcpp vectors
Path PathFromR(SEXP x) {
  Path p;
  const SEXP jumps = Element(x, "t"), bins = Element(x, "k");
  if (TYPEOF(jumps) == REALSXP && TYPEOF(bins) == INTSXP) {
    p.t.assign(REAL(jumps), REAL(jumps) + XLENGTH(jumps));
    p.k.assign(INTEGER(bins), INTEGER(bins) + XLENGTH(bins));
    return p;
  }
  List l(x);
  const NumericVector t = l["t"];
  const IntegerVector k = BinsFromR(l["k"]);
  p.t.assign(t.begin(), t.end());
  p.k.assign(k.begin(), k.end());
  return p;
}

// A state from a grid with more bins than the model it is scored on would
// read past the model's arrays
void CheckBin(int k, int K) {
  if (k == NA_INTEGER) {
    Rcpp::stop("Bin NA out of range for a model with K = %d bins", K);
  }
  if (k < 1 || k > K) {
    Rcpp::stop("Bin %d out of range for a model with K = %d bins", k, K);
  }
}

Path PathFromR(SEXP x, int K) {
  Path p = PathFromR(x);
  if (p.k.size() != p.t.size() + 1) {
    Rcpp::stop("A path needs one more bin than jump times");
  }
  for (int k : p.k) CheckBin(k, K);
  return p;
}

// Jump time of a bridge: the root of F(tau) = sum_k cf_k J_k(tau) - target on
// (0, remain), where J_k(tau) integrates exp(gaa u + lam_k (remain - u)) over
// [0, tau], rd_k = gaa - lam_k, eLam_k = exp(lam_k remain), and
// F(0) = -target < 0 < F(remain) = total - target.  F' is the jump-time density,
// sum_k cf_k exp(gaa tau + lam_k (remain - tau)), and F'' and F''' multiply its
// terms by rd_k and rd_k^2, so the derivatives come with F from the same
// transcendentals.  exp(lam_k remain) is not factored out of the rd_k > 0 terms:
// it underflows where expm1(rd_k tau) overflows.
//
// The iteration takes Halley steps where their correction to the Newton step is
// modest, Newton steps elsewhere, and bisects when a step leaves the bracket or
// fails to halve the last move.  It stops when the predicted error of the new
// iterate is below tol / 2: |step| for a Newton step, the cubic term of Halley's
// error for a Halley step within 1e-4 * span of the last iterate.  R's .Bridge()
// uses uniroot() at the same tolerance, so the engines agree to ~tol, not bit for
// bit.  Draws no random numbers.
double JumpTime(const std::vector<double>& cf, const double* lam,
                const std::vector<double>& rateDiff,
                const std::vector<double>& eLam, double gaa, double eGaa,
                double remain, double target, double total, double span) {
  const int K = cf.size();
  const double tol = 1e-12 * span;
  // Start with a Newton step from the nearer end, using F'(0) = sum cf eLam and
  // F'(remain) = eGaa sum cf, eGaa = exp(gaa remain); regula falsi if it leaves
  // (0, remain)
  const double u = target / total;
  double slope0 = 0.0, sumCf = 0.0;
  for (int k = 0; k < K; ++k) {
    slope0 += cf[k] * eLam[k];
    sumCf += cf[k];
  }
  double x = u < 0.5 ? target / slope0 :
    remain - (total - target) / (eGaa * sumCf);
  if (!(x > 0 && x < remain)) x = remain * u;
  double lo = 0.0, hi = remain, prev = remain;
  for (int it = 0; it < 100; ++it) {
    long double sumJ = 0.0;
    double d1 = 0.0, d2 = 0.0, d3 = 0.0;
    for (int k = 0; k < K; ++k) {
      const double rd = rateDiff[k];
      double e, jk;
      if (rd > 0) {
        e = std::exp(gaa * x + lam[k] * (remain - x));
        jk = e * -std::expm1(-rd * x) / rd;
      } else {
        const double m = std::expm1(rd * x);
        jk = rd < 0 ? eLam[k] * -m / -rd : x * eLam[k];
        e = eLam[k] * (1 + m);
      }
      sumJ += cf[k] * jk;
      const double ce = cf[k] * e;
      d1 += ce;
      d2 += ce * rd;
      d3 += ce * rd * rd;
    }
    const double f = static_cast<double>(sumJ) - target;
    if (f < 0) lo = x; else hi = x;
    double step = f / d1;
    const double corr = step * d2 / (2 * d1);
    const bool halley = corr > -1 && corr < 0.5;
    if (halley) step /= 1 - corr;
    double next = x - step;
    const bool ok = d1 > 0 && next >= lo && next <= hi &&
      std::fabs(step) < 0.5 * prev;
    if (!ok) next = (lo + hi) / 2;
    prev = std::fabs(next - x);
    const double c3 = (d2 / (2 * d1)) * (d2 / (2 * d1)) - d3 / (6 * d1);
    const double err = !ok ? R_PosInf :
      halley && std::fabs(step) < 1e-4 * span ?
        std::fabs(c3) * std::fabs(step) * step * step : std::fabs(step);
    if (hi - lo < tol || err < tol / 2) return next;
    x = next;
  }
  return (lo + hi) / 2;  // # nocov
}

// .Bridge(): endpoint-conditioned path in slice s (zero-based) from bin i to
// bin j (one-based) over `span`; jump times measured from the old end.
//
// Each per-neighbour weight is a spectral sum
//   w_c = Q[a, c] * hp[j] / hp[c] * sum_k V[c, k] V[j, k] J_k,
// where V is orthonormal so the bare spectral sum
//   S_c = sum_k V[c, k] V[j, k] J_k
// carries absolute round-off of order K * eps * max_k |J_k|.  A bare sum
// below that floor is noise of indeterminate sign; feasibility based on
// sum_c max(w_c, 0) would otherwise accept positive-sign noise as a real
// weight (#136), so we treat any bare sum with |S_c| <= tau * max_k |J_k| as
// exactly zero, where tau = kBridgeSpectralFloorFactor * K *
// std::numeric_limits<double>::epsilon().  The factor is shared with the R
// engine (see R/Paths.R, `.kBridgeSpectralFloorFactor`).  Factor 4 (was
// 100) is 23x the largest measured bare-sum round-off: 0.17 units of
// K * eps * max_k |J_k| on the K = 11 test fixture, 0.0115 over 1080
// K = 51 production slices (200-bit reference).
static constexpr double kBridgeSpectralFloorFactor = 4.0;
Path Bridge(const FrozenSet& set, int s, double span, int i, int j) {
  const int K = set.K;
  const EvoTempo::Slice& sl = set.At(s);
  const double* lam = sl.values;
  const double* V = sl.vectors;
  const double* hp = set.halfPi;
  Path out;
  out.k.push_back(i);
  int a = i;
  double now = 0.0;
  std::vector<double> rateDiff(K), jAll(K), eLam(K), w;
  std::vector<int> nbr;
  std::vector<std::vector<double> > coef;
  const double floorFactor = kBridgeSpectralFloorFactor * K *
    std::numeric_limits<double>::epsilon();
  while (true) {
    const double remain = span - now;
    const int a0 = a - 1;
    const double gaa = set.q(a0, a0) +
      (2 * set.lambda[a0] * sl.eBar[a0] - set.sigma[a0]);
    const double eGaa = std::exp(gaa * remain);
    double jScale = 0.0;
    for (int k = 0; k < K; ++k) {
      const double rd = rateDiff[k] = gaa - lam[k];
      if (rd > 0) {
        const double m = std::expm1(-rd * remain);
        jAll[k] = eGaa * -m / rd;
        eLam[k] = eGaa * (1 + m);
      } else {
        eLam[k] = std::exp(lam[k] * remain);
        jAll[k] = rd < 0 ? eLam[k] * -std::expm1(rd * remain) / -rd :
          remain * eLam[k];
      }
      const double aj = std::fabs(jAll[k]);
      if (aj > jScale) jScale = aj;
    }
    const double absFloor = floorFactor * jScale;
    nbr.clear();
    coef.clear();
    for (int c = 0; c < K; ++c) {
      if (set.q(a0, c) > 0) {
        nbr.push_back(c + 1);
        std::vector<double> cf(K);
        for (int k = 0; k < K; ++k) {
          cf[k] = set.q(a0, c) * hp[j - 1] / hp[c] * V[c + k * K] *
            V[(j - 1) + k * K];
        }
        coef.push_back(cf);
      }
    }
    w.assign(1, a == j ? eGaa : 0.0);
    std::vector<double> prod(K), bareProd(K);
    for (size_t ci = 0; ci < coef.size(); ++ci) {
      const std::vector<double>& cf = coef[ci];
      const int c = nbr[ci] - 1;
      for (int k = 0; k < K; ++k) prod[k] = cf[k] * jAll[k];
      for (int k = 0; k < K; ++k) bareProd[k] = V[c + k * K] *
        V[(j - 1) + k * K] * jAll[k];
      const double bareSum = LongSum(bareProd);
      if (std::fabs(bareSum) <= absFloor) {
        w.push_back(0.0);
      } else {
        w.push_back(LongSum(prod));
      }
    }
    long double pos = 0.0;
    for (double x : w) pos += std::max(x, 0.0);
    if (!(static_cast<double>(pos) > 0)) {
      throw InfeasibleProposal("Infeasible bridge");
    }
    const int pick = Sample1(w);
    if (pick < 1 || pick > static_cast<int>(w.size())) {
      // # nocov start
      // Tripwire: Sample1() clamps its index to [1, w.size()] (#138).
      Rcpp::stop("Bridge: Sample1 returned %d outside [1, %d]", pick,
                 static_cast<int>(w.size()));
      // # nocov end
    }
    if (pick == 1) break;
    const double target = Unif() * w[pick - 1];
    now += JumpTime(coef[pick - 2], lam, rateDiff, eLam, gaa, eGaa, remain,
                    target, w[pick - 1], span);
    a = nbr[pick - 2];
    out.t.push_back(now);
    out.k.push_back(a);
  }
  return out;
}


// .Pieces(tree, set, v), v zero-based
Pieces MakePieces(const TreeView& tr, const FrozenSet& set, int v) {
  const double top = tr.TopAge(v), bottom = tr.age[v];
  Pieces pc;
  pc.edges.push_back(top);
  for (int i = set.nBound - 1; i >= 0; --i) {
    const double b = set.bounds[i];
    if (b > bottom + 1e-12 && b < top - 1e-12) pc.edges.push_back(b);
  }
  pc.edges.push_back(bottom);
  const int m = pc.edges.size() - 1;
  pc.slice.resize(m);
  for (int j = 0; j < m; ++j) {
    const double mid = (pc.edges[j + 1] + pc.edges[j]) / 2;
    pc.slice[j] = std::min(FindInterval(mid, set.bounds, set.nBound), set.nSlice);
  }
  return pc;
}

List PiecesToR(const Pieces& pc) {
  return List::create(_["edges"] = NumericVector(pc.edges.begin(), pc.edges.end()),
                      _["slice"] = IntegerVector(pc.slice.begin(), pc.slice.end()));
}

Pieces PiecesFromR(SEXP x) {
  List l(x);
  Pieces pc;
  const NumericVector e = l["edges"];
  pc.edges.assign(e.begin(), e.end());
  const IntegerVector s = l["slice"];
  pc.slice.assign(s.begin(), s.end());
  if (pc.edges.size() != pc.slice.size() + 1) {
    Rcpp::stop("Pieces need one more edge than slices");
  }
  return pc;
}

// Pieces from R, checked against the slices of `set`
Pieces PiecesFromR(SEXP x, const FrozenSet& set) {
  Pieces pc = PiecesFromR(x);
  for (int s : pc.slice) {
    if (s < 1 || s > set.nSlice) Rcpp::stop("Slice %d out of range", s);
  }
  return pc;
}

Beta BetaFromR(SEXP x, int K) {
  List l(x);
  Beta b(l.size());
  for (int j = 0; j < l.size(); ++j) {
    const NumericVector v = l[j];
    if (v.size() != K) Rcpp::stop("Messages need one value per bin");
    b[j].assign(v.begin(), v.end());
  }
  return b;
}

std::vector<double> PieceExp(const FrozenSet& set, const Pieces& pc) {
  const int K = set.K, m = pc.Count();
  std::vector<double> ex(static_cast<std::size_t>(m) * K);
  for (int j = 0; j < m; ++j) {
    set.Exp(pc.slice[j] - 1, pc.Span(j), ex.data() + static_cast<std::size_t>(j) * K);
  }
  return ex;
}

void Backward(const FrozenSet& set, const Pieces& pc, const std::vector<double>& ex,
              Beta& b, int end, double* logScale) {
  const int K = set.K, m = pc.Count();
  std::vector<double> x(K), scratch(2 * static_cast<std::size_t>(K));
  for (int j = m - 1; j >= 0; --j) {
    const double* e = ex.data() + static_cast<std::size_t>(j) * K;
    if (j == m - 1 && end > 0) {
      // M times a unit vector: a column
      set.Col(pc.slice[j] - 1, e, end - 1, x.data());
    } else {
      set.MatVec(pc.slice[j] - 1, e, b[j + 1].data(), x.data(), scratch.data());
    }
    const double mx = *std::max_element(x.begin(), x.end());
    for (int k = 0; k < K; ++k) b[j][k] = x[k] / mx;
    if (logScale) *logScale += std::log(mx);
  }
}

// Bins at the piece boundaries, forwards from kTop given the backward
// messages, then a bridge in each piece
Path Forward(const FrozenSet& set, const Pieces& pc, const std::vector<double>& ex,
             const Beta& beta, int kTop) {
  const int K = set.K, m = pc.Count();
  if (static_cast<int>(beta.size()) != m + 1) {
    Rcpp::stop("Messages do not match the pieces of the branch");
  }
  CheckBin(kTop, K);
  std::vector<int> b(m + 1);
  b[0] = kTop;
  std::vector<double> w(K), row(K);
  for (int j = 0; j < m; ++j) {
    set.Row(pc.slice[j] - 1, ex.data() + static_cast<std::size_t>(j) * K, b[j] - 1,
            row.data());
    const std::vector<double>& next = beta[j + 1];
    for (int k = 0; k < K; ++k) w[k] = row[k] * next[k];
    b[j + 1] = Sample1(w);
  }
  Path out;
  out.k.push_back(kTop);
  for (int j = 0; j < m; ++j) {
    const Path br = Bridge(set, pc.slice[j] - 1, pc.Span(j), b[j], b[j + 1]);
    for (double t : br.t) out.t.push_back(pc.edges[j] - t);
    out.k.insert(out.k.end(), br.k.begin() + 1, br.k.end());
  }
  return out;
}

// .SampleBranch(); end (one-based) <= 0 to draw the bottom bin from beta
Path SampleBranch(const FrozenSet& set, const Pieces& pc, const Beta* betaIn,
                  int kTop, int end) {
  const int K = set.K, m = pc.Count();
  const std::vector<double> ex = PieceExp(set, pc);
  if (end <= 0) return Forward(set, pc, ex, *betaIn, kTop);
  CheckBin(end, K);
  Beta local(m + 1, std::vector<double>(K, 0.0));
  local[m][end - 1] = 1.0;
  Backward(set, pc, ex, local, end, nullptr);
  return Forward(set, pc, ex, local, kTop);
}

// Messages in C++ form
struct Msg {
  std::vector<double> D;  // nAll x K column-major
  std::vector<double> top;  // at the origin (empty without one)
  std::vector<Pieces> pieces;
  std::vector<Beta> beta;
  std::vector<int> has;
  double logScale = 0.0;
};

Msg MsgFromR(List msg, int nAll, const FrozenSet& set) {
  Msg out;
  const NumericMatrix D = msg["D"];
  if (D.nrow() != nAll || D.ncol() != set.K) {
    Rcpp::stop("Messages do not match the tree and the model");
  }
  out.D.assign(D.begin(), D.end());
  List pcs = msg["pieces"], bet = msg["beta"];
  out.pieces.resize(nAll);
  out.beta.resize(nAll);
  out.has.assign(nAll, 0);
  for (int v = 0; v < nAll && v < pcs.size() && v < bet.size(); ++v) {
    if (Rf_isNull(pcs[v]) || Rf_isNull(bet[v])) continue;
    out.pieces[v] = PiecesFromR(pcs[v], set);
    out.beta[v] = BetaFromR(bet[v], set.K);
    out.has[v] = 1;
  }
  out.logScale = as<double>(msg["logScale"]);
  if (msg.containsElementNamed("top")) {
    const NumericVector top = msg["top"];
    if (top.size() != set.K) {
      Rcpp::stop("Messages do not match the tree and the model");
    }
    out.top.assign(top.begin(), top.end());
  }
  return out;
}

struct Draw {
  std::vector<Path> paths;
  std::vector<int> hasPath;
  std::vector<int> bin;  // one-based
};

void SampleClade(const TreeView& tr, const FrozenSet& set, const Msg& msg,
                 Draw& d, int v, int kTop) {
  if (!msg.has[v]) Rcpp::stop("No pieces for branch %d", v + 1);
  d.paths[v] = SampleBranch(set, msg.pieces[v], &msg.beta[v], kTop, 0);
  d.hasPath[v] = 1;
  d.bin[v] = d.paths[v].k.back();
  if (v >= tr.nTip) {
    for (int c = 0; c < 2; ++c) {
      const int kid = tr.kids[2 * (v - tr.nTip) + c];
      if (tr.IsAncestorTip(kid)) {
        d.bin[kid] = d.bin[v];
      } else {
        SampleClade(tr, set, msg, d, kid, d.bin[v]);
      }
    }
  }
}

List DrawToR(const Draw& d, const List* pathsIn) {
  const int nAll = d.paths.size();
  List paths = pathsIn ? clone(*pathsIn) : List(nAll);
  if (paths.size() < nAll) {
    List grown(nAll);
    for (int v = 0; v < paths.size(); ++v) grown[v] = paths[v];
    paths = grown;
  }
  for (int v = 0; v < nAll; ++v) {
    if (d.hasPath[v]) paths[v] = PathToR(d.paths[v]);
  }
  return List::create(_["paths"] = paths,
                      _["bin"] = IntegerVector(d.bin.begin(), d.bin.end()));
}

List Infeasible(const InfeasibleProposal& e) {
  return List::create(_["infeasible"] = std::string(e.what()));
}

double PathWeight(const FrozenSet& set, const Pieces& pc, const Path& path) {
  std::vector<double> cuts(pc.edges);
  cuts.insert(cuts.end(), path.t.begin(), path.t.end());
  std::sort(cuts.begin(), cuts.end(), std::greater<double>());
  cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());
  // -c(edges[1], path$t), increasing
  std::vector<double> neg(1, -pc.edges[0]);
  for (double t : path.t) neg.push_back(-t);
  const int n = cuts.size() - 1;
  std::vector<double> terms(n);
  for (int i = 0; i < n; ++i) {
    const double hi = cuts[i], lo = cuts[i + 1], mid = (hi + lo) / 2;
    const int k = path.k[FindInterval(-mid, neg) - 1] - 1;
    const int s = std::min(FindInterval(mid, set.bounds, set.nBound), set.nSlice) - 1;
    const double eBar = set.At(s).eBar[k];
    terms[i] = 2 * set.lambda[k] * (set.Hermite(hi, k, true) -
                                     set.Hermite(lo, k, true) - eBar * (hi - lo));
  }
  return LongSum(terms);
}

}  // namespace EvoTempo

using namespace EvoTempo;

// [[Rcpp::export(name = ".PiecesCpp")]]
List PiecesCpp(List tree, List set, int v) {
  const TreeView tr(tree);
  const FrozenSet fs(set);
  if (v < 1 || v > tr.nAll) Rcpp::stop("Node %d out of range", v);
  return PiecesToR(MakePieces(tr, fs, v - 1));
}

// [[Rcpp::export(name = ".SliceExpCpp")]]
NumericMatrix SliceExpCpp(List set, int s, double span) {
  const FrozenSet fs(set);
  if (s < 1 || s > fs.nSlice) Rcpp::stop("Slice %d out of range", s);
  std::vector<double> out;
  fs.SliceExp(s - 1, span, out);
  NumericMatrix m(fs.K, fs.K);
  std::copy(out.begin(), out.end(), m.begin());
  return m;
}

namespace {

// One slice kernel: what = 0 row i, 1 column i, 2 M x, 3 x M
NumericVector SliceKernel(List set, int s, double span, int what, int i,
                          const NumericVector* x) {
  const FrozenSet fs(set);
  const int K = fs.K;
  if (s < 1 || s > fs.nSlice) Rcpp::stop("Slice %d out of range", s);
  if (what < 2) CheckBin(i, K);
  if (what >= 2 && x->size() != K) Rcpp::stop("Need one value per bin");
  std::vector<double> ex(K), scratch(2 * static_cast<std::size_t>(K));
  fs.Exp(s - 1, span, ex.data());
  NumericVector out(K);
  switch (what) {
  case 0: fs.Row(s - 1, ex.data(), i - 1, out.begin()); break;
  case 1: fs.Col(s - 1, ex.data(), i - 1, out.begin()); break;
  case 2: fs.MatVec(s - 1, ex.data(), x->begin(), out.begin(), scratch.data()); break;
  default: fs.VecMat(s - 1, ex.data(), x->begin(), out.begin(), scratch.data());
  }
  return out;
}

}  // namespace

// [[Rcpp::export(name = ".SliceRowCpp")]]
NumericVector SliceRowCpp(List set, int s, double span, SEXP i) {
  return SliceKernel(set, s, span, 0, BinFromR(i), nullptr);
}

// [[Rcpp::export(name = ".SliceColCpp")]]
NumericVector SliceColCpp(List set, int s, double span, SEXP j) {
  return SliceKernel(set, s, span, 1, BinFromR(j), nullptr);
}

// [[Rcpp::export(name = ".SliceMatVecCpp")]]
NumericVector SliceMatVecCpp(List set, int s, double span, NumericVector b) {
  return SliceKernel(set, s, span, 2, 0, &b);
}

// [[Rcpp::export(name = ".SliceVecMatCpp")]]
NumericVector SliceVecMatCpp(List set, int s, double span, NumericVector a) {
  return SliceKernel(set, s, span, 3, 0, &a);
}

// [[Rcpp::export(name = ".MessagesCpp")]]
List MessagesCpp(List tree, List set) {
  const TreeView tr(tree);
  const FrozenSet fs(set);
  const int K = fs.K, nTip = tr.nTip, nAll = tr.nAll;
  std::vector<double> D(static_cast<std::size_t>(nAll) * K, 0.0);
  for (int i = 0; i < nTip; ++i) {
    for (int k = 0; k < K; ++k) {
      D[i + static_cast<std::size_t>(k) * nAll] = fs.TipValue(tr.tipType[i], tr.age[i], k);
    }
  }
  List pieces(nAll), beta(nAll);
  double logScale = 0.0;
  auto Up = [&](int v) {
    const Pieces pc = MakePieces(tr, fs, v);
    const int m = pc.Count();
    Beta b(m + 1, std::vector<double>(K));
    for (int k = 0; k < K; ++k) b[m][k] = D[v + static_cast<std::size_t>(k) * nAll];
    Backward(fs, pc, PieceExp(fs, pc), b, 0, &logScale);
    pieces[v] = PiecesToR(pc);
    List bl(m + 1);
    for (int j = 0; j <= m; ++j) bl[j] = NumericVector(b[j].begin(), b[j].end());
    beta[v] = bl;
    return b[0];
  };
  std::vector<double> value(K);
  for (int v : tr.postorder) {
    const int k1 = tr.kids[2 * (v - nTip)], k2 = tr.kids[2 * (v - nTip) + 1];
    if (tr.sampled[v - nTip]) {
      const int cont = tr.IsAncestorTip(k1) ? k2 : k1;
      const std::vector<double> u = Up(cont);
      for (int k = 0; k < K; ++k) value[k] = fs.psi[k] * (1 - fs.removal) * u[k];
    } else {
      const std::vector<double> u1 = Up(k1);
      const std::vector<double> u2 = Up(k2);
      for (int k = 0; k < K; ++k) {
        value[k] = u1[k] * u2[k] * (v == tr.root && !tr.origin ? 1.0 : fs.lambda[k]);
      }
    }
    const double mx = *std::max_element(value.begin(), value.end());
    for (int k = 0; k < K; ++k) D[v + static_cast<std::size_t>(k) * nAll] = value[k] / mx;
    logScale += std::log(mx);
  }
  std::vector<double> top;
  if (tr.origin) top = Up(tr.root);
  NumericMatrix Dm(nAll, K);
  std::copy(D.begin(), D.end(), Dm.begin());
  List out = List::create(_["D"] = Dm, _["pieces"] = pieces, _["beta"] = beta,
                          _["logScale"] = logScale);
  if (tr.origin) out["top"] = NumericVector(top.begin(), top.end());
  return out;
}

// [[Rcpp::export(name = ".Sample1Cpp")]]
int Sample1Cpp(Rcpp::NumericVector w) {
  std::vector<double> ww(w.begin(), w.end());
  return Sample1(ww);
}

// [[Rcpp::export(name = ".BridgeCpp")]]
List BridgeCpp(List set, int s, double span, SEXP i, SEXP j) {
  const FrozenSet fs(set);
  const int from = BinFromR(i), to = BinFromR(j);
  CheckBin(from, fs.K);
  CheckBin(to, fs.K);
  try {
    return PathToR(Bridge(fs, s - 1, span, from, to));
  } catch (const InfeasibleProposal& e) {
    return Infeasible(e);
  }
}

// [[Rcpp::export(name = ".SampleBranchCpp")]]
List SampleBranchCpp(List set, List pc, SEXP beta, SEXP kTop, SEXP end) {
  const FrozenSet fs(set);
  const Pieces pieces = PiecesFromR(pc, fs);
  const int e = Rf_isNull(end) ? 0 : BinFromR(end);
  const int topBin = BinFromR(kTop);
  Beta b;
  if (Rf_isNull(end)) {
    b = BetaFromR(beta, fs.K);
  } else {
    CheckBin(e, fs.K);
  }
  try {
    return PathToR(SampleBranch(fs, pieces, &b, topBin, e));
  } catch (const InfeasibleProposal& ex) {
    return Infeasible(ex);
  }
}

// .SampleTip(): the path on the branch above tip v (one-based) from the bin
// at its top, with backward messages from the tip's values
// [[Rcpp::export(name = ".SampleTipCpp")]]
List SampleTipCpp(List tree, List set, int v, SEXP kTop) {
  const TreeView tr(tree);
  const FrozenSet fs(set);
  const int topBin = BinFromR(kTop);
  if (v < 1 || v > tr.nTip) Rcpp::stop("Tip %d out of range", v);
  const int K = fs.K, tip = v - 1;
  const Pieces pc = MakePieces(tr, fs, tip);
  const int m = pc.Count();
  const std::vector<double> ex = PieceExp(fs, pc);
  Beta b(m + 1, std::vector<double>(K));
  for (int k = 0; k < K; ++k) b[m][k] = fs.TipValue(tr.tipType[tip], tr.age[tip], k);
  Backward(fs, pc, ex, b, 0, nullptr);
  try {
    return PathToR(Forward(fs, pc, ex, b, topBin));
  } catch (const InfeasibleProposal& e) {
    // As in BridgeCpp() and SampleBranchCpp(); no test fixture makes a tip
    // draw infeasible, since its end bin comes from its own messages.
    return Infeasible(e);  // # nocov
  }
}

// [[Rcpp::export(name = ".SampleTreeCpp")]]
List SampleTreeCpp(List tree, List set, List msg) {
  const TreeView tr(tree);
  const FrozenSet fs(set);
  const Msg m = MsgFromR(msg, tr.nAll, fs);
  const int K = fs.K;
  if (tr.origin && m.top.empty()) {
    Rcpp::stop("Messages of a tree with an origin need `top`, the message at the "
               "origin");
  }
  Draw d;
  d.paths.resize(tr.nAll);
  d.hasPath.assign(tr.nAll, 0);
  d.bin.assign(tr.nAll + tr.origin, 0);
  try {
    std::vector<double> w(K);
    for (int k = 0; k < K; ++k) {
      w[k] = fs.prior[k] * (tr.origin ? m.top[k] :
                            m.D[tr.root + static_cast<std::size_t>(k) * tr.nAll]);
      if (fs.joint) w[k] = w[k] / fs.survive[k];
    }
    if (tr.origin) {
      // Origin bin, then the stem and the clade below it
      d.bin[tr.nAll] = Sample1(w);
      SampleClade(tr, fs, m, d, tr.root, d.bin[tr.nAll]);
    } else {
      d.bin[tr.root] = Sample1(w);
      const int r = tr.root - tr.nTip;
      for (int c = 0; c < 2; ++c) {
        SampleClade(tr, fs, m, d, tr.kids[2 * r + c], d.bin[tr.root]);
      }
    }
  } catch (const InfeasibleProposal& e) {
    return Infeasible(e);
  }
  return DrawToR(d, nullptr);
}

// [[Rcpp::export(name = ".SampleCladeCpp")]]
List SampleCladeCpp(List tree, List set, List msg, List paths, SEXP bin,
                    int v, SEXP kTop) {
  const TreeView tr(tree);
  const FrozenSet fs(set);
  if (v == NA_INTEGER) Rcpp::stop("Node NA out of range");
  if (v < 1 || v > tr.nAll) Rcpp::stop("Node %d out of range", v);
  const IntegerVector bins = BinsFromR(bin);
  const int topBin = BinFromR(kTop);
  const Msg m = MsgFromR(msg, tr.nAll, fs);
  Draw d;
  d.paths.resize(tr.nAll);
  d.hasPath.assign(tr.nAll, 0);
  d.bin.assign(bins.begin(), bins.end());
  d.bin.resize(std::max<int>(bins.size(), tr.nAll + tr.origin), 0);
  try {
    SampleClade(tr, fs, m, d, v - 1, topBin);
  } catch (const InfeasibleProposal& e) {
    return Infeasible(e);
  }
  return DrawToR(d, &paths);
}

// [[Rcpp::export(name = ".PathWeightCpp")]]
double PathWeightCpp(List set, List pc, List path) {
  const FrozenSet fs(set);
  return PathWeight(fs, PiecesFromR(pc), PathFromR(path, fs.K));
}

// [[Rcpp::export(name = ".LogWeightCpp")]]
double LogWeightCpp(List tree, List set, List paths, IntegerVector nodes) {
  const TreeView tr(tree);
  const FrozenSet fs(set);
  std::vector<double> terms(nodes.size());
  for (int i = 0; i < nodes.size(); ++i) {
    const int v = nodes[i] - 1;
    if (v < 0 || v >= tr.nAll) Rcpp::stop("Node %d out of range", v + 1);
    terms[i] = PathWeight(fs, MakePieces(tr, fs, v), PathFromR(paths[v], fs.K));
  }
  return LongSum(terms);
}

// .LogAugmented(): exact log augmented density, start at the root or origin
// [[Rcpp::export(name = ".LogAugmentedCpp")]]
double LogAugmentedCpp(List tree, List set, List paths, SEXP bin) {
  const TreeView tr(tree);
  const FrozenSet fs(set, false);
  if (fs.condition == "extant" && !tr.Compatible()) {
    return -std::numeric_limits<double>::infinity();
  }
  const IntegerVector bins = BinsFromR(bin);
  const int nTip = tr.nTip;
  if (bins.size() < tr.nAll + tr.origin) Rcpp::stop("Need one bin per node");
  std::vector<double> part;
  long double jumpSum = 0.0;
  bool anyJump = false;
  for (int v : tr.PathNodes()) {
    const Path p = PathFromR(paths[v], fs.K);
    const int n = p.k.size();
    for (int i = 0; i < n; ++i) {
      const double hi = i == 0 ? tr.TopAge(v) : p.t[i - 1];
      const double lo = i == n - 1 ? tr.age[v] : p.t[i];
      const int k = p.k[i] - 1;
      part.push_back((fs.q(k, k) - fs.sigma[k]) * (hi - lo) +
                     2 * fs.lambda[k] * (fs.Hermite(hi, k, true) -
                                         fs.Hermite(lo, k, true)));
    }
    for (int i = 0; i + 1 < n; ++i) {
      jumpSum += std::log(fs.q(p.k[i] - 1, p.k[i + 1] - 1));
      anyJump = true;
    }
  }
  const double pathPart = LongSum(part) + (anyJump ? static_cast<double>(jumpSum) : 0.0);
  std::vector<double> lamTerms, psiTerms, tipTerms;
  for (int v : tr.postorder) {
    CheckBin(bins[v], fs.K);
    const int b = bins[v] - 1;
    if (tr.sampled[v - nTip]) {
      psiTerms.push_back(std::log(fs.psi[b] * (1 - fs.removal)));
    } else if (v != tr.root || tr.origin) {
      lamTerms.push_back(std::log(fs.lambda[b]));
    }
  }
  for (int i = 0; i < nTip; ++i) {
    if (tr.tipType[i] == EvoTempo::kAncestor) continue;
    CheckBin(bins[i], fs.K);
    tipTerms.push_back(std::log(fs.TipValue(tr.tipType[i], tr.age[i], bins[i] - 1)));
  }
  const int startBin = bins[tr.origin ? tr.nAll : tr.root];
  CheckBin(startBin, fs.K);
  const int rootBin = startBin - 1;
  double condition;
  if (fs.joint) {
    const double sv = fs.survive[rootBin];
    if (!(sv > 0)) return R_NegInf;
    condition = std::log(sv);
  } else {
    std::vector<double> ps(fs.K);
    for (int k = 0; k < fs.K; ++k) ps[k] = fs.prior[k] * fs.survive[k];
    const double psum = LongSum(ps);
    if (!(psum > 0)) return R_NegInf;
    condition = std::log(psum);
  }
  return std::log(fs.prior[rootBin]) + pathPart + LongSum(lamTerms) +
    LongSum(psiTerms) + LongSum(tipTerms) - condition;
}

// Tempo-weighted branch lengths (.CharacterLengths)
// [[Rcpp::export(name = ".CharacterLengthsCpp")]]
NumericVector CharacterLengthsCpp(List tree, NumericVector x, List paths,
                                  double rate, double gamma) {
  const TreeView tr(tree);
  NumericVector out(tr.nAll);
  std::vector<double> terms, speed(x.size());
  for (R_xlen_t k = 0; k < x.size(); ++k) speed[k] = std::exp(gamma * x[k]);
  for (int v : tr.PathNodes()) {
    const Path p = PathFromR(paths[v], x.size());
    const int n = p.k.size();
    terms.assign(n, 0.0);
    for (int i = 0; i < n; ++i) {
      const double hi = i == 0 ? tr.TopAge(v) : p.t[i - 1];
      const double lo = i == n - 1 ? tr.age[v] : p.t[i];
      terms[i] = speed[p.k[i] - 1] * (hi - lo);
    }
    out[v] = rate * LongSum(terms);
  }
  return out;
}
