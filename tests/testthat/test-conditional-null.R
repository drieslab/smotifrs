# The conditional null exists to separate a genuine multicellular niche from an
# echo of pairwise attraction. These are its two acceptance criteria: it must
# NOT call a purely pairwise pattern a higher-order motif, and it must still
# detect structure the pairwise table cannot see. Further tests pin the two
# diagnostics: a chain held too cold returns "nothing is significant", a chain
# held too loose returns "everything is significant", and neither failure is
# distinguishable from a result without them.

.ring <- function(n) list(from = seq_len(n), to = c(seq_len(n)[-1], 1L))

# A first-order Markov chain along a ring is exactly pairwise, so every motif
# class is null under the conditional null. `stay` is the probability that a
# node repeats its predecessor's label.
.markov_ring <- function(n, stay, k = 3L) {
    ct <- integer(n)
    ct[1] <- sample.int(k, 1L)
    for (i in 2:n) {
        ct[i] <- if (runif(1) < stay) {
            ct[i - 1]
        } else {
            sample(setdiff(seq_len(k), ct[i - 1]), 1L)
        }
    }
    LETTERS[ct]
}

test_that("a purely pairwise pattern is not called a higher-order motif", {
    # Labels are drawn as a first-order Markov chain along the ring, strongly
    # favouring alternation. That is the one construction that is *exactly*
    # pairwise: x[i+1] depends on x[i] and, given x[i], on nothing earlier. So
    # the pairwise edge-type table carries all the information there is, and a
    # null that preserves it should find no higher-order signal.
    #
    # Two constructions that look similar are wrong here and were tried first.
    # A perfect alternation pins the assignment outright -- with A-A and B-B
    # both zero the chain cannot move, and "not significant" would be an
    # artefact of a frozen chain. Alternation with a fraction of labels flipped
    # is worse than that: it correlates positions i and i+2, which the pairwise
    # table does not constrain, so it contains genuine higher-order structure
    # and the conditional null is right to flag it.
    set.seed(11)
    n <- 500
    g <- .ring(n)
    ct <- character(n)
    ct[1] <- "A"
    for (i in 2:n) {
        ct[i] <- if (runif(1) < 0.8) {
            if (ct[i - 1] == "A") "B" else "A"
        } else {
            ct[i - 1]
        }
    }

    marg <- motif_enrichment_rs(g$from, g$to, ct,
        size = 4L, n_perm = 300L, seed = 4L, null = "label"
    )
    cond <- motif_enrichment_rs(g$from, g$to, ct,
        size = 4L, n_perm = 300L, seed = 4L, null = "conditional"
    )
    # the comparison is only meaningful if the chain actually explored
    expect_gt(attr(cond, "cond_moved"), 0.25)
    expect_lt(attr(cond, "cond_dev"), 0.2)

    alt <- "size4_path_A-B-A-B"
    zm <- marg$z[marg$motif_id == alt]
    zc <- cond$z[cond$motif_id == alt]
    expect_length(zm, 1L)
    expect_length(zc, 1L)
    # the marginal null is fooled by the pairwise attraction
    expect_gt(zm, 5)
    # holding that attraction fixed removes essentially all of the signal
    expect_lt(abs(zc), 3)
})

test_that("structure the pairwise table cannot see is still detected", {
    # Same pairwise composition, different placement: all heterotypic edges sit
    # inside triangles while the 3-paths stay pure. A null that only preserves
    # edge-type counts may move them into the paths, so the triangle counts must
    # still stand out.
    from <- integer(0)
    to <- integer(0)
    ct <- character(0)
    id <- 0L
    for (i in 1:80) {
        from <- c(from, id + 1L, id + 2L, id + 3L)
        to <- c(to, id + 2L, id + 3L, id + 1L)
        ct <- c(ct, "A", "B", "C")
        id <- id + 3L
    }
    for (i in 1:80) {
        lab <- c("A", "B", "C")[(i %% 3) + 1L]
        from <- c(from, id + 1L, id + 2L)
        to <- c(to, id + 2L, id + 3L)
        ct <- c(ct, lab, lab, lab)
        id <- id + 3L
    }
    r <- motif_enrichment_rs(from, to, ct,
        size = 3L, n_perm = 200L, seed = 2L, null = "conditional"
    )
    tri <- r[r$motif_id == "size3_closed_A-B-C", ]
    expect_equal(nrow(tri), 1L)
    expect_gt(tri$z, 5)
    expect_lt(tri$p_adj, 0.05)
})

test_that("a chain that fails to mix is reported, not silently trusted", {
    from <- integer(0)
    to <- integer(0)
    ct <- character(0)
    id <- 0L
    for (i in 1:60) {
        from <- c(from, id + 1L, id + 2L, id + 3L)
        to <- c(to, id + 2L, id + 3L, id + 1L)
        ct <- c(ct, "A", "B", "C")
        id <- id + 3L
    }
    for (i in 1:60) {
        lab <- c("A", "B", "C")[(i %% 3) + 1L]
        from <- c(from, id + 1L, id + 2L)
        to <- c(to, id + 2L, id + 3L)
        ct <- c(ct, lab, lab, lab)
        id <- id + 3L
    }
    # far too cold: the chain barely accepts anything
    expect_warning(
        motif_enrichment_rs(from, to, ct,
            size = 3L, n_perm = 100L, seed = 2L,
            null = "conditional", cond_temp = 0.2
        ),
        "mixed poorly"
    )
    # the default temperature is fine on the same data
    expect_no_warning(
        motif_enrichment_rs(from, to, ct,
            size = 3L, n_perm = 100L, seed = 2L, null = "conditional"
        )
    )
})

test_that("conditional runs report their diagnostics and marginal runs do not", {
    set.seed(5)
    g <- .ring(300)
    ct <- .markov_ring(300, stay = 0.5)
    cond <- motif_enrichment_rs(g$from, g$to, ct,
        size = 3L, n_perm = 60L, seed = 1L, null = "conditional"
    )
    for (a in c(
        "cond_dev", "cond_accept", "cond_moved", "cond_moves_per_draw",
        "cond_drift"
    )) {
        expect_true(is.finite(attr(cond, a)), info = a)
    }
    expect_identical(attr(cond, "null"), "conditional")

    marg <- motif_enrichment_rs(g$from, g$to, ct,
        size = 3L, n_perm = 60L, seed = 1L, null = "label"
    )
    expect_true(is.na(attr(marg, "cond_dev")))
    expect_true(is.na(attr(marg, "cond_drift")))
    expect_identical(attr(marg, "null"), "label")
})

test_that("a loose constraint is reported, not silently trusted", {
    # At cond_temp = 4 the chain no longer holds the pairwise table; in
    # simulation two thirds of these null tests then come out at p < 0.05.
    set.seed(21)
    g <- .ring(2000)
    ct <- .markov_ring(2000, stay = 0.6)
    expect_warning(
        loose <- motif_enrichment_rs(g$from, g$to, ct,
            size = 3L, n_perm = 100L, seed = 1L,
            null = "conditional", cond_temp = 4
        ),
        "did not hold the pairwise composition"
    )
    expect_gt(attr(loose, "cond_drift"), 2)
    expect_no_warning(
        tight <- motif_enrichment_rs(g$from, g$to, ct,
            size = 3L, n_perm = 100L, seed = 1L, null = "conditional"
        )
    )
    expect_lt(attr(tight, "cond_drift"), 0.5)
    # the tolerance is the caller's to set
    expect_no_warning(
        motif_enrichment_rs(g$from, g$to, ct,
            size = 3L, n_perm = 100L, seed = 1L,
            null = "conditional", cond_temp = 4, cond_tol = 50
        )
    )
})

test_that("the conditional null is calibrated on purely pairwise data", {
    # 40 null datasets; with the default settings about 3% of two-sided tests
    # fall below 0.05 (the test is slightly conservative), against 67% at
    # cond_temp = 4.
    set.seed(31)
    g <- .ring(1000)
    p <- unlist(lapply(seq_len(40), function(i) {
        ct <- .markov_ring(1000, stay = 0.6)
        e <- motif_enrichment_rs(g$from, g$to, ct,
            size = 3L, n_perm = 199L, seed = i, null = "conditional"
        )
        e <- e[e$observed > 0, ]
        pmin(1, 2 * pmin(e$p_enrich, e$p_deplete))
    }))
    expect_gt(length(p), 500)
    expect_lt(mean(p < 0.05), 0.07)
    expect_gt(mean(p < 0.05), 0.01)
})

test_that("the number of chains is an argument, not the thread count", {
    skip_on_cran()
    # the rayon pool is sized once per process, so each thread count needs its
    # own R session
    run <- function(threads) {
        out <- tempfile(fileext = ".rds")
        code <- sprintf(
            paste(
                "g <- list(from = 1:300, to = c(2:300, 1L))",
                "set.seed(3)",
                "ct <- sample(c('A', 'B', 'C'), 300, TRUE)",
                "r <- smotifrs::motif_enrichment_rs(g$from, g$to, ct, size = 4L,",
                "  n_perm = 61L, seed = 5L, null = 'conditional')",
                "saveRDS(r, '%s')",
                sep = "\n"
            ),
            out
        )
        script <- tempfile(fileext = ".R")
        writeLines(code, script)
        status <- withr::with_envvar(
            c(RAYON_NUM_THREADS = threads, R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep)),
            system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", script),
                stdout = FALSE, stderr = FALSE
            )
        )
        expect_identical(status, 0L)
        readRDS(out)
    }
    one <- run(1)
    four <- run(4)
    expect_identical(one, four)

    # in-process: the chain count changes the result, and is validated
    set.seed(3)
    g <- .ring(300)
    ct <- sample(c("A", "B", "C"), 300, TRUE)
    a <- motif_enrichment_rs(g$from, g$to, ct,
        size = 3L, n_perm = 61L, seed = 5L, null = "conditional"
    )
    b <- motif_enrichment_rs(g$from, g$to, ct,
        size = 3L, n_perm = 61L, seed = 5L, null = "conditional",
        cond_chains = 2L
    )
    expect_false(identical(a$expected, b$expected))
    expect_error(
        motif_enrichment_rs(g$from, g$to, ct, null = "conditional", cond_chains = 0L),
        "cond_chains"
    )
})

test_that("burn-in and thinning are arguments with the documented defaults", {
    set.seed(4)
    g <- .ring(300)
    ct <- .markov_ring(300, stay = 0.5)
    run <- function(...) {
        motif_enrichment_rs(g$from, g$to, ct,
            size = 3L, n_perm = 40L, seed = 3L, null = "conditional", ...
        )
    }
    expect_identical(run(), run(cond_burnin = 20L, cond_thin = 2L))
    expect_false(identical(run()$expected, run(cond_burnin = 5L)$expected))
    expect_false(identical(run()$expected, run(cond_thin = 1L)$expected))
    # accepted swaps between draws scale with the thinning
    expect_gt(
        attr(run(cond_thin = 4L), "cond_moves_per_draw"),
        1.5 * attr(run(cond_thin = 2L), "cond_moves_per_draw")
    )
    expect_error(run(cond_thin = 0L), "cond_thin")
    expect_error(run(cond_burnin = -1L), "cond_burnin")
    expect_error(run(cond_temp = 0), "cond_temp")
})
