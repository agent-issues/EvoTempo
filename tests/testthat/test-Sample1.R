# Regression tests for .Sample1 (R) and .Sample1Cpp (C++): when the cumulative
# weight collapses to the smallest denormal double, `u * total` rounds UP to
# `total` for any u > 0.5, so `findInterval(u * total, cw) + 1` returned
# `length(w) + 1`.  At call sites this produced "Bin K+1 out of range" in
# .SampleTreeCpp and, inside Bridge(), a silent read past the end of the
# neighbour vector.  Fixed by clamping Sample1's return to [1, length(w)];
# Bridge() additionally asserts the range (Rcpp::stop) rather than relying
# on the clamp alone, so any future regression errors loudly.
test_that(".Sample1 clamps when u * total rounds up to total (deterministic FP)", {
  denorm <- .Machine$double.xmin * .Machine$double.eps  # 4.94e-324
  stopifnot(denorm > 0, denorm < .Machine$double.xmin)
  # Document the FP identity that drives the overflow:
  for (u in c(0.5 + 2^-53, 0.75, 0.9999, 1 - 2^-53)) {
    expect_identical(u * denorm, denorm)
  }
  # w with cumulative sum == denorm: any u > 0.5 makes findInterval(u*d, cw)
  # return length(w), so Sample1 returns length(w) + 1 before the clamp.
  w <- c(0, 0, denorm)
  # Drive the deterministic path with a seeded runif whose draws all exceed 0.5
  set.seed(42L)
  us <- stats::runif(50L)
  trip <- us[us > 0.5]
  expect_true(length(trip) > 0)
  # Re-set the RNG and consume the same draws through .Sample1
  set.seed(42L); rR <- replicate(50L, EvoTempo:::.Sample1(w))
  expect_true(all(rR >= 1L & rR <= length(w)))
  # Every draw with u > 0.5 must land on bin length(w) (the clamped overflow)
  expect_identical(rR[us > 0.5], rep(length(w), length(trip)))
  if (exists(".Sample1Cpp", envir = asNamespace("EvoTempo"))) {
    set.seed(42L); rC <- replicate(50L, EvoTempo:::.Sample1Cpp(w))
    expect_true(all(rC >= 1L & rC <= length(w)))
    expect_identical(rC[us > 0.5], rep(length(w), length(trip)))
  }
})

test_that(".Sample1 stays in-range on the original bin122 shape (random)", {
  # The trap captured by bin122: 9 non-zero weights, every one at the denormal
  # floor, cw collapses to one value; K = 121.
  denorm <- .Machine$double.xmin * .Machine$double.eps
  w <- c(rep(0, 112L), rep(denorm, 9L))
  set.seed(1L); rR <- replicate(200L, EvoTempo:::.Sample1(w))
  expect_true(all(rR >= 1L & rR <= length(w)))
  expect_true(any(rR == length(w)))  # overflow path was exercised
  if (exists(".Sample1Cpp", envir = asNamespace("EvoTempo"))) {
    set.seed(1L); rC <- replicate(200L, EvoTempo:::.Sample1Cpp(w))
    expect_true(all(rC >= 1L & rC <= length(w)))
    expect_true(any(rC == length(w)))
  }
})
