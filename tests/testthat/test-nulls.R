# A null is run as asked or not at all. These tests pin the combinations that
# used to be resolved silently: strata supplied with a null that ignores them,
# a stratified null with nothing to stratify by, and the rule for a node
# whose stratum is missing.

.ring <- function(n) list(from = seq_len(n), to = c(seq_len(n)[-1], 1L))

test_that("the stratified null demands strata", {
    g <- .ring(10)
    ct <- rep(c("A", "B"), 5)
    expect_error(
        motif_enrichment_rs(g$from, g$to, ct, size = 3L, null = "stratified"),
        "needs a strata vector"
    )
    expect_error(
        motif_enrichment_rs(g$from, g$to, ct,
            size = 3L, null = "stratified", strata = rep(NA, 10)
        ),
        "every stratum is NA"
    )
    expect_error(
        motif_enrichment_rs(g$from, g$to, ct,
            size = 3L, null = "stratified", strata = 1:3
        ),
        "one entry per node"
    )
})

test_that("strata with a null that does not use them is an error", {
    g <- .ring(10)
    ct <- rep(c("A", "B"), 5)
    st <- rep(1:2, each = 5)
    expect_error(
        motif_enrichment_rs(g$from, g$to, ct, size = 3L, strata = st),
        "null = \"label\", which does not use them"
    )
    expect_error(
        motif_enrichment_rs(g$from, g$to, ct,
            size = 3L, null = "conditional", strata = st
        ),
        "null = \"conditional\", which does not use them"
    )
})

test_that("the stratified null permutes within strata only", {
    # two disjoint triangles, each a pure single-label stratum
    from <- c(1L, 2L, 3L, 4L, 5L, 6L)
    to <- c(2L, 3L, 1L, 5L, 6L, 4L)
    r <- motif_enrichment_rs(from, to, c("A", "A", "A", "B", "B", "B"),
        size = 3L, n_perm = 50L, seed = 2L,
        null = "stratified", strata = c(1, 1, 1, 2, 2, 2)
    )
    expect_identical(attr(r, "null"), "stratified")
    expect_equal(r$expected, r$observed)
    expect_true(all(r$sd_null == 0))
})

test_that("a node with an NA stratum keeps its label", {
    # Nodes 1-6 form a ring and have no stratum; nodes 7-12 are isolated and
    # share one. Every motif instance lies on the ring, whose labels are fixed,
    # so the null cannot vary. Treating NA as a stratum of its own would
    # shuffle the ring.
    g <- .ring(6)
    ct <- c("A", "B", "A", "B", "B", "A", rep(c("A", "B"), 3))
    st <- c(rep(NA, 6), rep("s", 6))
    r <- motif_enrichment_rs(g$from, g$to, ct,
        size = 3L, n_perm = 60L, seed = 4L, null = "stratified", strata = st
    )
    expect_equal(r$expected, r$observed)
    expect_true(all(r$sd_null == 0))
    expect_true(all(is.na(r$z)))

    # the stratified nodes do move: put the ring in the stratum instead
    r2 <- motif_enrichment_rs(g$from, g$to, ct,
        size = 3L, n_perm = 60L, seed = 4L, null = "stratified",
        strata = c(rep("s", 6), rep(NA, 6))
    )
    expect_true(any(r2$sd_null > 0))
})

test_that("the label null is calibrated on random labels", {
    # 30 graphs with labels assigned at random: every class is null, so about
    # 5% of one-sided p-values should fall at or below 0.05
    skip_if_not_installed("igraph")
    set.seed(8)
    p <- unlist(lapply(seq_len(30), function(i) {
        el <- igraph::as_edgelist(igraph::sample_gnm(300, 900), names = FALSE)
        ct <- sample(c("A", "B", "C"), 300, TRUE)
        e <- motif_enrichment_rs(el[, 1], el[, 2], ct,
            size = 3L, n_perm = 199L, seed = i
        )
        e$p_enrich[e$observed > 0]
    }))
    expect_gt(length(p), 400)
    expect_gt(mean(p <= 0.05), 0.03)
    expect_lt(mean(p <= 0.05), 0.07)
})
