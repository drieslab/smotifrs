# `motif_instances_rs()` feeds maps, so what it returns when a class has more
# instances than the cap matters: a prefix of the enumeration is confined to
# the low-numbered nodes and draws a widespread motif as a local one.

.ring <- function(n) list(from = seq_len(n), to = c(seq_len(n)[-1], 1L))

test_that("uncapped calls return every instance and its count", {
    g <- .ring(6)
    ct <- rep(c("A", "B"), 3)
    ids <- c("size3_open_A-B-B", "size3_open_B-A-A", "size3_closed_A-A-A")
    r <- motif_instances_rs(g$from, g$to, ct, size = 3L, motif_ids = ids)
    expect_identical(names(r), c("motif_id", "instance", "slot", "node"))
    expect_equal(nrow(r), 6 * 3)
    tot <- attr(r, "totals")
    expect_identical(tot$motif_id, ids)
    expect_equal(tot$n_total, c(3, 3, 0))
    expect_equal(tot$n_returned, c(3L, 3L, 0L))
    # the centre is the first slot
    centres <- r[r$slot == 1L & r$motif_id == "size3_open_A-B-B", ]$node
    expect_true(all(ct[centres] == "A"))
})

test_that("an empty result keeps its shape and totals", {
    g <- .ring(6)
    r <- motif_instances_rs(g$from, g$to, rep("A", 6),
        size = 3L, motif_ids = "size3_closed_A-A-A"
    )
    expect_equal(nrow(r), 0L)
    expect_identical(names(r), c("motif_id", "instance", "slot", "node"))
    expect_equal(attr(r, "totals")$n_total, 0)
})

test_that("a capped call samples uniformly and reports the true total", {
    n <- 4000L
    g <- .ring(n)
    id <- "size3_open_A-A-A"
    r <- motif_instances_rs(g$from, g$to, rep("A", n),
        size = 3L, motif_ids = id, max_per_class = 400, seed = 3L
    )
    tot <- attr(r, "totals")
    expect_equal(tot$n_total, n)
    expect_equal(tot$n_returned, 400L)
    expect_equal(length(unique(r$instance)), 400L)
    # one wedge per centre node; a prefix would stop at node ~400
    centres <- r$node[r$slot == 1L]
    expect_equal(anyDuplicated(centres), 0L)
    expect_gt(max(centres), 3600)
    # 400 draws over four quarters of the ring: 100 each, sd about 8.7
    quarter <- tabulate((centres - 1L) %/% 1000L + 1L, nbins = 4L)
    expect_true(all(quarter > 65 & quarter < 135))
})

test_that("the cap applies to each class separately", {
    g <- .ring(600)
    ct <- rep(c("A", "B"), 300)
    ids <- c("size3_open_A-B-B", "size3_open_B-A-A")
    r <- motif_instances_rs(g$from, g$to, ct,
        size = 3L, motif_ids = ids, max_per_class = 50
    )
    tot <- attr(r, "totals")
    expect_equal(tot$n_total, c(300, 300))
    expect_equal(tot$n_returned, c(50L, 50L))
})

test_that("the sample depends on the seed and leaves R's RNG alone", {
    g <- .ring(2000)
    ct <- rep("A", 2000)
    run <- function(seed) {
        motif_instances_rs(g$from, g$to, ct,
            size = 3L, motif_ids = "size3_open_A-A-A",
            max_per_class = 100, seed = seed
        )
    }
    set.seed(99)
    before <- .Random.seed
    a <- run(1L)
    expect_identical(.Random.seed, before)
    expect_identical(a, run(1L))
    expect_false(identical(a$node, run(2L)$node))
    expect_error(
        motif_instances_rs(g$from, g$to, ct,
            size = 3L, motif_ids = "x", max_per_class = 0
        ),
        "max_per_class"
    )
})
