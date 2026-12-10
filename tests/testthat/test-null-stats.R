# Mean, sd, z, fold and p-values are computed in one function from the
# sufficient statistics the kernel returns. These tests check it against the
# textbook formulas on an explicit null matrix, and pin the conventions for
# the degenerate cases.

.suff <- function(obs, sim) {
    list(
        observed = obs,
        sum_null = rowSums(sim),
        sumsq_dev = rowSums((sim - obs)^2),
        n_ge = rowSums(sim >= obs),
        n_le = rowSums(sim <= obs),
        n_perm = ncol(sim)
    )
}

test_that("statistics match a direct computation on the null matrix", {
    set.seed(1)
    sim <- matrix(rpois(40 * 250, rep(c(3, 40, 900, 2e5), 10)), nrow = 40)
    obs <- sim[, 1] + c(-2, 0, 5, 300)
    st <- do.call(.null_stats, .suff(obs, sim))
    expect_equal(st$expected, rowMeans(sim))
    # the sample standard deviation, not the population one
    expect_equal(st$sd_null, apply(sim, 1, stats::sd))
    expect_equal(st$z, (obs - rowMeans(sim)) / apply(sim, 1, stats::sd))
    expect_equal(st$fold, obs / rowMeans(sim))
    expect_equal(st$p_enrich, (1 + rowSums(sim >= obs)) / 251)
    expect_equal(st$p_deplete, (1 + rowSums(sim <= obs)) / 251)
    expect_equal(
        st$p_adj,
        stats::p.adjust(pmin(1, 2 * pmin(st$p_enrich, st$p_deplete)), "BH")
    )
})

test_that("a null without spread gives z = NA and a zero mean gives fold = NA", {
    sim <- rbind(rep(7, 20), rep(0, 20), c(rep(0, 19), 1))
    st <- do.call(.null_stats, .suff(c(7, 3, 0), sim))
    expect_identical(st$sd_null[1:2], c(0, 0))
    expect_true(all(is.na(st$z[1:2])))
    expect_false(is.na(st$z[3]))
    expect_identical(st$fold[1], 1)
    expect_true(is.na(st$fold[2]))
    expect_identical(st$fold[3], 0)
})

test_that("a single draw has no standard deviation", {
    st <- do.call(.null_stats, .suff(c(4, 2), matrix(c(3, 2), ncol = 1)))
    expect_true(all(is.na(st$sd_null)))
    expect_true(all(is.na(st$z)))
    expect_equal(st$p_enrich, c(0.5, 1))
})

test_that("degenerate classes do not sort to the top of an enrichment result", {
    # a single cell type: the null cannot move, so z is undefined
    cy <- list(from = 1:5, to = c(2:5, 1L))
    r <- motif_enrichment_rs(cy$from, cy$to, rep("A", 5),
        size = 3L, n_perm = 25L, seed = 1L
    )
    expect_equal(nrow(r), 1L)
    expect_identical(r$sd_null, 0)
    expect_true(is.na(r$z))
    expect_identical(r$fold, 1)

    # mixed: rows with z = NA come after rows with a z at equal p_adj
    from <- c(1:5, 6:11)
    to <- c(2:5, 1L, 7:11, 6L)
    ct <- c(rep("A", 5), rep(c("B", "C"), 3))
    st <- c(rep(NA, 5), rep("s", 6))
    r <- motif_enrichment_rs(from, to, ct,
        size = 3L, n_perm = 99L, seed = 1L, null = "stratified", strata = st
    )
    na_rows <- which(is.na(r$z))
    expect_gt(length(na_rows), 0L)
    expect_true(all(is.finite(r$z[-na_rows])))
    ties <- r$p_adj == r$p_adj[na_rows[1]]
    expect_gt(min(na_rows), max(c(0L, which(ties & !is.na(r$z)))))
})

test_that("smotif carries the same statistics function", {
    skip_if_not_installed("smotif", "0.3.0")
    theirs <- utils::getFromNamespace(".null_stats", "smotif")
    expect_identical(deparse(theirs), deparse(.null_stats))
})
