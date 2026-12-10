# Statistics of a permutation null, from per-class sufficient statistics.
#
# This file is kept byte-identical in smotif and smotifrs (neither package can
# import the other), and a test in each compares the two copies. Every
# enrichment result, from either backend, gets its mean, sd, z, fold and
# p-values here and nowhere else.
#
#   observed   observed count per class
#   sum_null   sum of the null counts over the draws
#   sumsq_dev  sum over the draws of (null count - observed)^2
#   n_ge, n_le number of draws with a null count >= / <= the observed count
#   n_perm     number of draws
#
# Returns a list of equal-length vectors:
#   expected   mean of the null counts
#   sd_null    their sample standard deviation (n_perm - 1 in the denominator;
#              NA with a single draw). The squared deviations are centred on
#              the observed count, which keeps the sum small and makes the
#              result exactly 0 when the null never moves.
#   z          (observed - expected) / sd_null; NA when sd_null is 0, because a
#              null that never varies carries no scale to measure against
#   fold       observed / expected; NA when expected is 0
#   p_enrich, p_deplete  one-sided permutation p-values with the "+1" rule, so
#              neither can be 0
#   p_adj      Benjamini-Hochberg adjustment, across all classes passed in, of
#              the two-sided p-value min(1, 2 * min(p_enrich, p_deplete))
.null_stats <- function(observed, sum_null, sumsq_dev, n_ge, n_le, n_perm) {
  expected <- sum_null / n_perm
  dev_sum <- sum_null - n_perm * observed
  sd_null <- if (n_perm > 1L) {
    sqrt(pmax(sumsq_dev - dev_sum^2 / n_perm, 0) / (n_perm - 1))
  } else {
    rep(NA_real_, length(observed))
  }
  has_scale <- !is.na(sd_null) & sd_null > 0
  z <- rep(NA_real_, length(observed))
  z[has_scale] <- (observed[has_scale] - expected[has_scale]) /
    sd_null[has_scale]
  fold <- rep(NA_real_, length(observed))
  fold[expected > 0] <- observed[expected > 0] / expected[expected > 0]
  p_enrich <- (1 + n_ge) / (1 + n_perm)
  p_deplete <- (1 + n_le) / (1 + n_perm)
  list(
    expected = expected,
    sd_null = sd_null,
    z = z,
    fold = fold,
    p_enrich = p_enrich,
    p_deplete = p_deplete,
    p_adj = stats::p.adjust(pmin(1, 2 * pmin(p_enrich, p_deplete)), method = "BH")
  )
}
