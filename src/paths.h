#ifndef EVOTEMPO_PATHS_H
#define EVOTEMPO_PATHS_H

// Path helpers defined in paths.cpp and shared with tree_moves.cpp

#include <Rcpp.h>
#include "frozen.h"
#include "tree.h"
#include <vector>

namespace EvoTempo {

struct Path {
  std::vector<double> t;
  std::vector<int> k;  // one-based bins
};

typedef std::vector<std::vector<double> > Beta;

int Sample1(const std::vector<double>& w);
double LongSum(const std::vector<double>& x);
double RMax(const std::vector<double>& x);
Rcpp::List PathToR(const Path& p);
Path PathFromR(SEXP x);
// Stops unless k (one-based) is one of the K bins of the model
void CheckBin(int k, int K);
// Bins from R: integers, or doubles that must be whole (NaN gives NA)
int WholeBin(double v);
int BinFromR(SEXP x);
Rcpp::IntegerVector BinsFromR(SEXP x);
// Path from R, its bins checked against K
Path PathFromR(SEXP x, int K);
Pieces MakePieces(const TreeView& tr, const FrozenSet& set, int v);
Pieces PiecesFromR(SEXP x);
// Pieces from R, checked against the slices of `set`
Pieces PiecesFromR(SEXP x, const FrozenSet& set);
// exp(values * span) of each piece's slice: K per piece, piece after piece
std::vector<double> PieceExp(const FrozenSet& set, const Pieces& pc);
// Backward messages b[j] = M_j b[j + 1] / max, j = m - 1, ..., 0, from b[m],
// which the caller fills; with end > 0 (one-based), b[m] is the unit vector
// of that bin.  Adds the logs of the scales to *logScale, if given.
void Backward(const FrozenSet& set, const Pieces& pc, const std::vector<double>& ex,
              Beta& b, int end, double* logScale);
Path SampleBranch(const FrozenSet& set, const Pieces& pc, const Beta* betaIn,
                  int kTop, int end);
double PathWeight(const FrozenSet& set, const Pieces& pc, const Path& path);
Rcpp::List Infeasible(const InfeasibleProposal& e);

}  // namespace EvoTempo

#endif  // EVOTEMPO_PATHS_H
