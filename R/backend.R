#' Motif enrichment in one pass
#'
#' Enumerates every connected induced subgraph of the given size, then tests
#' each colored motif class against a permutation null. Enumeration happens
#' once and each null draw is a relabel-and-count over the fixed instance set,
#' so per-instance data never reaches R and the cost of the null is integer
#' arithmetic rather than string construction.
#'
#' The graph is supplied as plain vectors rather than as any package's graph
#' class, so callers outside \pkg{smotif} can use it directly. Cell types are
#' passed as a factor (or coerced to one), which fixes the level ordering on the
#' R side -- the backend never applies its own collation.
#'
#' @param from,to integer vectors of 1-based node indices, one pair per edge.
#'   Direction is ignored and duplicate or reversed edges are collapsed.
#' @param cell_type factor or character vector of cell type labels, one per
#'   node, in node-index order. Unused factor levels are dropped. The number of
#'   cell types is limited by the size of the class table: 4096 at size 2, 203
#'   at size 3 and 40 at size 4.
#' @param n_nodes number of nodes. Defaults to `length(cell_type)`.
#' @param size motif size: 2, 3 or 4.
#' @param n_perm number of label permutations.
#' @param seed integer seed. Results depend only on the seed and the arguments,
#'   never on the number of threads or their scheduling. R's own random number
#'   stream is not touched.
#' @param null which null to test against.
#'   * `"label"` shuffles labels over all nodes. Answers "is this motif more
#'     common than the tissue's cell type composition implies".
#'   * `"stratified"` shuffles only within `strata`, preserving each stratum's
#'     composition exactly. `strata` is required.
#'   * `"conditional"` holds the observed **pairwise** edge-type composition
#'     and randomizes everything else, so a size-3 or size-4 motif that is
#'     still enriched is enriched *beyond* what its constituent pairs already
#'     explain. Under `"label"` any motif built from an attracting pair looks
#'     enriched, and the higher-order signal cannot be separated from an echo
#'     of the pairwise one.
#'
#'   The conditional null conditions by tolerance, not exactly: `cond_chains`
#'   independent Metropolis chains over label swaps hold the pairwise table
#'   close rather than pinning it. See the section on its diagnostics.
#' @param cond_temp Metropolis temperature for `null = "conditional"`, in edges
#'   of pairwise-table deviation. Lower holds the table tighter but mixes more
#'   slowly. The default of 1 is the calibrated setting; raising it loosens the
#'   constraint and, once the null's pairwise table drifts away from the
#'   observed one, produces false positives (see `cond_tol`).
#' @param strata factor or integer vector, one per node, for
#'   `null = "stratified"` (and only then: supplying it with another null is an
#'   error). Labels are exchanged only between nodes sharing a stratum, which
#'   preserves each stratum's cell type composition exactly. A node whose
#'   stratum is `NA` keeps its label in every draw.
#' @param anchored_on optional integer vector of 1-based node indices.
#'   Enumeration is restricted to subgraphs containing at least one of them.
#' @param cond_chains number of independent chains the conditional null runs.
#'   The `n_perm` draws are split evenly over them. It is part of the result:
#'   for a given seed the output depends on `cond_chains` but never on the
#'   number of threads.
#' @param cond_burnin swap proposals per node a chain makes before its first
#'   draw.
#' @param cond_thin swap proposals per node a chain makes between consecutive
#'   draws.
#' @param cond_tol tolerance on `cond_drift` above which the conditional null
#'   warns that it did not hold the pairwise table. In simulations of purely
#'   pairwise structure, runs with a drift below 0.5 were calibrated (2-4% of
#'   tests at p < 0.05) and runs above it were not (16% and up).
#' @section Diagnostics of the conditional null:
#' Attributes on the result report what the chains actually did; report them
#' rather than assuming the constraint held.
#'
#' * `cond_drift`: for each pair of cell types, how far the *mean* number of
#'   edges of that type across the null draws is from the observed number, in
#'   units of `sqrt(observed)` (the scale on which counts of that size
#'   fluctuate); the attribute is the largest such value over all pairs. A null
#'   that conditions on the pairwise table has a drift near 0. When it exceeds
#'   `cond_tol` the null layouts have systematically different pairwise
#'   composition from the data, the test is no longer "beyond pairwise", and a
#'   warning is raised. This happens when `cond_temp` is too high for how
#'   strongly the cell types attract or avoid each other: the more
#'   assortative the tissue, the lower the temperature has to be, and the
#'   default of 1 is too high for strongly segregated cell types. Lower
#'   `cond_temp` until the warning goes, and raise `cond_thin` if the chains
#'   then mix poorly.
#' * `cond_dev`: mean absolute deviation of the pairwise table from the
#'   observed one, as a fraction of all edges.
#' * `cond_accept`, `cond_moved`, `cond_moves_per_draw`: acceptance rate, mean
#'   fraction of labels displaced from the observed assignment, and accepted
#'   swaps between consecutive draws. A chain held too cold barely moves, so
#'   every draw is essentially the observed data and *everything* comes back
#'   non-significant -- a failure that looks like a clean result. A warning is
#'   raised when there are fewer than 0.25 accepted swaps per node between
#'   draws and fewer than 25% of labels are displaced.
#' @returns a `data.table`, one row per motif class, with columns `motif_id`,
#'   `topology`, `size`, `color_tuple` (a list column of labels in canonical
#'   orbit order), `observed`, `expected` (mean of the null counts), `sd_null`
#'   (their sample standard deviation), `z`, `fold`, `p_enrich`, `p_deplete`
#'   and `p_adj`. `z` is `NA` when the null never varies and `fold` is `NA`
#'   when the null mean is 0, rather than an arbitrarily large number. The
#'   p-values use the "+1" permutation estimator; `p_adj` is the
#'   Benjamini-Hochberg adjustment, across all classes, of the two-sided p
#'   `min(1, 2 * min(p_enrich, p_deplete))`. Rows are ordered by `p_adj`, then
#'   by decreasing `z`. `n_instances`, `n_perm` and `null` are attached as
#'   attributes.
#'
#'   Positions within `color_tuple` are structural roles, not an arbitrary
#'   sort, so `A-B-B` and `B-A-A` are different motifs. The first position is
#'   the distinguished vertex wherever a topology has one: the centre of a
#'   `open` wedge or a `claw`, and the degree-3 vertex of a `paw`. For `path`
#'   the tuple runs end to end, for `cycle` it runs around the ring, and for
#'   `closed` (triangle), `diamond` and `K4` the remaining positions are
#'   interchangeable within their degree class.
#' @examples
#' # a 6-cycle alternating between two cell types
#' from <- c(1L, 2L, 3L, 4L, 5L, 6L)
#' to <- c(2L, 3L, 4L, 5L, 6L, 1L)
#' ct <- rep(c("A", "B"), 3)
#' motif_enrichment_rs(from, to, ct, size = 3L, n_perm = 99L)
#' @export
motif_enrichment_rs <- function(from,
                                to,
                                cell_type,
                                n_nodes = NULL,
                                size = 3L,
                                n_perm = 1000L,
                                seed = 1L,
                                null = c("label", "stratified", "conditional"),
                                cond_temp = 1,
                                strata = NULL,
                                anchored_on = NULL,
                                cond_chains = 4L,
                                cond_burnin = 20L,
                                cond_thin = 2L,
                                cond_tol = 0.5) {
  null <- match.arg(null)
  size <- .check_size(size)
  n_perm <- .check_n_perm(n_perm)
  if (length(from) != length(to)) {
    stop("from and to must have equal length", call. = FALSE)
  }

  ct <- .as_cell_type(cell_type, size)
  n <- if (is.null(n_nodes)) length(ct) else as.integer(n_nodes)
  if (length(ct) != n) {
    stop("cell_type must have one entry per node", call. = FALSE)
  }
  # With n_nodes left NULL the node count comes from cell_type, so an edge
  # naming a node beyond it is a length mismatch the caller cannot see. Catch
  # it here rather than letting it surface as an out-of-range error from Rust.
  if (length(from)) {
    hi <- max(max(as.integer(from)), max(as.integer(to)))
    if (is.finite(hi) && hi > n) {
      stop(sprintf(
        "edges reference node %d but cell_type covers only %d node%s",
        hi, n, if (n == 1L) "" else "s"
      ), call. = FALSE)
    }
    lo <- min(min(as.integer(from)), min(as.integer(to)))
    if (is.finite(lo) && lo < 1L) {
      stop("from and to must be 1-based node indices", call. = FALSE)
    }
  }

  strata_i <- .check_strata(strata, null, n)
  anchors_i <- if (is.null(anchored_on)) NULL else as.integer(anchored_on)
  cond <- .check_cond(cond_temp, cond_chains, cond_burnin, cond_thin, cond_tol)

  rs <- rs_motif_enrichment(
    n_nodes = n,
    type_codes = as.integer(ct),
    type_levels = levels(ct),
    edge_source = as.integer(from),
    edge_target = as.integer(to),
    size = size,
    n_perm = n_perm,
    seed = as.integer(seed),
    strata = strata_i,
    anchored_on = anchors_i,
    null_kind = null,
    cond_temp = cond$temp,
    cond_chains = cond$chains,
    cond_burnin = cond$burnin,
    cond_thin = cond$thin
  )

  .rs_enrichment_to_dt(rs, null, cond)
}


# ---- argument checks shared by the enrichment entry points ----------------

.check_size <- function(size) {
  size <- as.integer(size)
  if (length(size) != 1L || is.na(size) || !size %in% 2:4) {
    stop("size must be 2, 3 or 4", call. = FALSE)
  }
  size
}

.check_n_perm <- function(n_perm) {
  n_perm <- as.integer(n_perm)
  if (length(n_perm) != 1L || is.na(n_perm) || n_perm < 1L) {
    stop("n_perm must be a positive integer", call. = FALSE)
  }
  n_perm
}

# Cell types as a factor without unused levels, checked against the number of
# types the class table can address at this motif size. Checked here so the
# failure comes before any graph is built or stream consumed.
.as_cell_type <- function(cell_type, size) {
  ct <- if (is.factor(cell_type)) droplevels(cell_type) else factor(cell_type)
  if (anyNA(ct)) stop("cell_type may not contain NA", call. = FALSE)
  max_types <- rs_max_cell_types(size)
  if (nlevels(ct) > max_types) {
    stop(sprintf(
      paste0(
        "size %d motifs support at most %d cell types; got %d. ",
        "Merge rare cell types or use a smaller motif size."
      ),
      size, max_types, nlevels(ct)
    ), call. = FALSE)
  }
  ct
}

# Strata as integer codes (NA kept as NA: such a node keeps its label), or NULL
# for the nulls that take none. A null is run as asked or not at all: strata
# with a null that would ignore them is an error, not a silent switch.
.check_strata <- function(strata, null, n) {
  if (!identical(null, "stratified")) {
    if (!is.null(strata)) {
      stop(sprintf(
        paste0(
          "strata were supplied with null = \"%s\", which does not use them. ",
          "Use null = \"stratified\" to permute within strata, or drop strata."
        ),
        null
      ), call. = FALSE)
    }
    return(NULL)
  }
  if (is.null(strata)) {
    stop('null = "stratified" needs a strata vector', call. = FALSE)
  }
  if (length(strata) != n) {
    stop("strata must have one entry per node", call. = FALSE)
  }
  if (all(is.na(strata))) {
    stop('null = "stratified" needs strata, but every stratum is NA',
      call. = FALSE
    )
  }
  as.integer(if (is.factor(strata)) strata else factor(strata))
}

.check_cond <- function(cond_temp, cond_chains, cond_burnin, cond_thin,
                        cond_tol) {
  num1 <- function(x) is.numeric(x) && length(x) == 1L && !is.na(x)
  if (!num1(cond_temp) || cond_temp <= 0) {
    stop("cond_temp must be a positive number", call. = FALSE)
  }
  if (!num1(cond_chains) || cond_chains < 1) {
    stop("cond_chains must be a positive integer", call. = FALSE)
  }
  if (!num1(cond_burnin) || cond_burnin < 0) {
    stop("cond_burnin must be a non-negative integer", call. = FALSE)
  }
  if (!num1(cond_thin) || cond_thin < 1) {
    stop("cond_thin must be a positive integer", call. = FALSE)
  }
  if (!num1(cond_tol) || cond_tol <= 0) {
    stop("cond_tol must be a positive number", call. = FALSE)
  }
  list(
    temp = as.numeric(cond_temp), chains = as.integer(cond_chains),
    burnin = as.integer(cond_burnin), thin = as.integer(cond_thin),
    tol = as.numeric(cond_tol)
  )
}


# ---- result assembly -------------------------------------------------------

# The conditional null warns when a chain is this still: fewer accepted swaps
# per node between draws than the first, and a smaller fraction of labels
# displaced from the observed assignment than the second. Both are documented
# under "Diagnostics of the conditional null".
.COND_MIN_MOVES_PER_NODE <- 0.25
.COND_MIN_DISPLACED <- 0.25

#' @keywords internal
#' @noRd
.rs_enrichment_to_dt <- function(rs, null, cond) {
  nclass <- length(rs$motif_id)
  cols <- matrix(rs$color_flat, nrow = nclass, ncol = rs$k, byrow = TRUE)

  out <- data.table::data.table(
    motif_id = rs$motif_id,
    topology = rs$topology,
    size = rep(as.integer(rs$k), nclass),
    color_tuple = split(cols, row(cols)),
    observed = rs$observed
  )
  names(out$color_tuple) <- NULL
  st <- .null_stats(
    rs$observed, rs$sum_null, rs$sumsq_dev, rs$n_ge, rs$n_le, rs$n_perm
  )
  data.table::set(out, j = names(st), value = st)
  data.table::setcolorder(out, c(
    "motif_id", "topology", "size", "color_tuple", "observed", "expected",
    "sd_null", "z", "fold", "p_enrich", "p_deplete", "p_adj"
  ))
  data.table::setorderv(out, c("p_adj", "z"), order = c(1L, -1L), na.last = TRUE)
  attr(out, "n_instances") <- rs$n_instances
  attr(out, "n_perm") <- rs$n_perm
  attr(out, "null") <- null
  if (is.null(rs$cond)) {
    for (a in c("cond_dev", "cond_accept", "cond_moved", "cond_drift")) {
      attr(out, a) <- NA_real_
    }
    return(out[])
  }

  d <- rs$cond
  drift <- .cond_drift(d$pair_observed, d$pair_null_mean)
  attr(out, "cond_dev") <- if (rs$n_edges > 0) d$dev / rs$n_edges else NA_real_
  attr(out, "cond_accept") <- d$accept
  attr(out, "cond_moved") <- d$moved
  attr(out, "cond_moves_per_draw") <- d$moves_per_draw
  attr(out, "cond_drift") <- drift
  if (d$moves_per_draw < .COND_MIN_MOVES_PER_NODE * rs$n_nodes &&
    d$moved < .COND_MIN_DISPLACED) {
    warning(sprintf(
      paste0(
        "the conditional null mixed poorly: %.0f accepted swaps between ",
        "draws for %.0f nodes (acceptance %.1f%%, %.1f%% of labels displaced). ",
        "Consecutive draws are near-copies, so p-values are unreliable and ",
        "will tend to look uniformly non-significant. Raise cond_temp above ",
        "%g, or raise cond_thin above %d."
      ),
      d$moves_per_draw, rs$n_nodes, 100 * d$accept, 100 * d$moved,
      cond$temp, cond$thin
    ), call. = FALSE)
  }
  if (drift > cond$tol) {
    warning(sprintf(
      paste0(
        "the conditional null did not hold the pairwise composition: the mean ",
        "edge count of some cell type pair is %.1f sqrt(observed) away from ",
        "the observed count (cond_drift, tolerance cond_tol = %g). Motifs can ",
        "then look enriched or depleted for pairwise reasons alone. Lower ",
        "cond_temp below %g."
      ),
      drift, cond$tol, cond$temp
    ), call. = FALSE)
  }
  out[]
}

# Largest standardised distance between the null's mean pairwise edge-type
# table and the observed one: |mean null count - observed| / sqrt(observed),
# with the denominator floored at 1 so empty pair types are measured in edges.
.cond_drift <- function(pair_observed, pair_null_mean) {
  max(abs(pair_null_mean - pair_observed) / sqrt(pmax(pair_observed, 1)))
}


#' Instances of selected motif classes
#'
#' Returns the cells making up each occurrence of the named motif classes.
#'
#' Deliberately narrow. [motif_enrichment_rs()] never returns per-instance data
#' because at size 4 on a real dataset that is tens of millions of rows; this
#' returns instances for *named classes only*. Pick the motifs worth looking at
#' first, then ask for their instances.
#'
#' @inheritParams motif_enrichment_rs
#' @param motif_ids character vector of `motif_id` values from
#'   [motif_enrichment_rs()].
#' @param max_per_class cap on the instances returned for each class, applied
#'   to every class separately; `Inf` for no cap. A class with more instances
#'   than the cap is represented by a uniform random sample of them, so the
#'   returned instances are spread over the tissue the way the full set is.
#' @param seed integer seed for that sample. R's own random number stream is
#'   not touched.
#' @returns a `data.table` with `motif_id`, `instance`, `slot` (the structural
#'   position within the motif, 1-based) and `node` (the 1-based node index),
#'   in long form -- `k` rows per instance. The attribute `"totals"` is a
#'   `data.table` with one row per requested class: `motif_id`, `n_total` (the
#'   true number of instances in the graph) and `n_returned`.
#' @examples
#' from <- c(1L, 2L, 3L, 4L, 5L, 6L)
#' to <- c(2L, 3L, 4L, 5L, 6L, 1L)
#' ct <- rep(c("A", "B"), 3)
#' e <- motif_enrichment_rs(from, to, ct, size = 3L, n_perm = 19L)
#' inst <- motif_instances_rs(from, to, ct, size = 3L, motif_ids = e$motif_id[1])
#' inst
#' attr(inst, "totals")
#' @export
motif_instances_rs <- function(from,
                               to,
                               cell_type,
                               motif_ids,
                               n_nodes = NULL,
                               size = 3L,
                               max_per_class = 5000,
                               seed = 1L) {
  size <- .check_size(size)
  motif_ids <- unique(as.character(motif_ids))
  if (!length(motif_ids)) {
    stop("motif_ids must name at least one motif class", call. = FALSE)
  }
  ct <- .as_cell_type(cell_type, size)
  n <- if (is.null(n_nodes)) length(ct) else as.integer(n_nodes)
  if (length(ct) != n) {
    stop("cell_type must have one entry per node", call. = FALSE)
  }
  if (length(max_per_class) != 1L || is.na(max_per_class) ||
    max_per_class < 1) {
    stop("max_per_class must be a positive number or Inf", call. = FALSE)
  }
  # 0 is the FFI's "no cap"
  cap <- if (max_per_class < .Machine$integer.max) {
    as.integer(max_per_class)
  } else {
    0L
  }

  rs <- rs_motif_instances(
    n_nodes = n,
    type_codes = as.integer(ct),
    type_levels = levels(ct),
    edge_source = as.integer(from),
    edge_target = as.integer(to),
    size = size,
    motif_ids = motif_ids,
    max_per_class = cap,
    seed = as.integer(seed)
  )
  k <- rs$k
  n_inst <- length(rs$which)
  out <- data.table::data.table(
    motif_id = rep(motif_ids[rs$which], each = k),
    instance = rep(seq_len(n_inst), each = k),
    slot = rep(seq_len(k), times = n_inst),
    node = as.integer(rs$verts)
  )
  attr(out, "totals") <- data.table::data.table(
    motif_id = motif_ids,
    n_total = rs$totals,
    n_returned = tabulate(rs$which, nbins = length(motif_ids))
  )
  out
}


#' Motif enrichment straight from a GiottoDisk edge store
#'
#' Reads a `parquetEdgeStore` in Rust and runs the enrichment without
#' materializing the graph in R.
#'
#' GiottoDisk interns node ids at write time, so the edge parquet already holds
#' integer endpoints. Reading those columns straight through skips the
#' string-to-index hashing a string-keyed edge list would need -- there is no
#' string per cell.
#'
#' Cell type labels are not in the edge store by design (the node sidecar
#' carries ids only), so they are supplied here, aligned to the sidecar's
#' `int_id` order. [edge_store_nodes()] returns that order.
#'
#' @param nodes_path,edges_path paths to the store's `nodes/` and `edges/`
#'   parquet files.
#' @param cell_type factor or character vector of labels, one per node, in
#'   sidecar `int_id` order.
#' @inheritParams motif_enrichment_rs
#' @param null `"label"` or `"conditional"`.
#' @returns a `data.table` in the same shape as [motif_enrichment_rs()].
#' @seealso [edge_store_nodes()]
#' @export
motif_enrichment_edge_store <- function(nodes_path,
                                        edges_path,
                                        cell_type,
                                        size = 3L,
                                        n_perm = 1000L,
                                        seed = 1L,
                                        null = c("label", "conditional"),
                                        cond_temp = 1,
                                        cond_chains = 4L,
                                        cond_burnin = 20L,
                                        cond_thin = 2L,
                                        cond_tol = 0.5) {
  null <- match.arg(null)
  size <- .check_size(size)
  n_perm <- .check_n_perm(n_perm)
  for (p in c(nodes_path, edges_path)) {
    if (!file.exists(p)) {
      stop(sprintf("no such file: %s", p), call. = FALSE)
    }
  }
  ct <- .as_cell_type(cell_type, size)
  cond <- .check_cond(cond_temp, cond_chains, cond_burnin, cond_thin, cond_tol)
  rs <- rs_motif_enrichment_edge_store(
    nodes_path = path.expand(nodes_path),
    edges_path = path.expand(edges_path),
    type_codes = as.integer(ct),
    type_levels = levels(ct),
    size = size,
    n_perm = n_perm,
    seed = as.integer(seed),
    null_kind = null,
    cond_temp = cond$temp,
    cond_chains = cond$chains,
    cond_burnin = cond$burnin,
    cond_thin = cond$thin
  )
  .rs_enrichment_to_dt(rs, null, cond)
}


#' Node ids and integer codes from a GiottoDisk edge store sidecar
#'
#' The order returned here is the order `cell_type` must be supplied in to
#' [motif_enrichment_edge_store()].
#'
#' @param nodes_path path to the store's `nodes/` parquet.
#' @returns a `data.table` with `node_id` and `int_id`.
#' @export
edge_store_nodes <- function(nodes_path) {
  if (!file.exists(nodes_path)) {
    stop(sprintf("no such file: %s", nodes_path), call. = FALSE)
  }
  r <- rs_edge_store_nodes(path.expand(nodes_path))
  data.table::data.table(node_id = r$node_id, int_id = r$int_id)
}


#' Motif enrichment over an Arrow stream of edges
#'
#' Runs the enrichment against edges pulled from an Arrow stream rather than
#' read from a file path, so the producer decides what the edge set *is*.
#'
#' [motif_enrichment_edge_store()] opens a store's parquet files directly,
#' which means it sees them as they sit on disk. That is wrong whenever the
#' caller's view of the store differs from its files: a `parquetEdgeStore`
#' carrying a pending subset, a dataset written across several files, or a
#' query over something that is not parquet at all. A stream moves that
#' decision to the producer --
#' `GiottoDisk::storeRead(x, output = "arrowstream")` applies a store's
#' pending ops before yielding any batch -- and leaves this package knowing
#' only that batches arrive with `from_id` and `to_id` columns.
#'
#' The network's nodes are the stream's endpoints. Labels travel beside the
#' stream as a lookup keyed by `int_ids`; mapping cell IDs to those integers
#' (a store's node sidecar, say) is the caller's business, and nothing here
#' reads it. The lookup may cover more ids than the stream uses -- a node with
#' no edges is not in the network and does not enter the null -- but every
#' endpoint needs a label.
#'
#' Ownership of the stream moves to Rust, which releases it when the last
#' batch has been pulled. Pass a fresh stream per call.
#'
#' @param edges anything [nanoarrow::as_nanoarrow_array_stream()] accepts --
#'   an `arrow::RecordBatchReader`, `Table`, or `Dataset` query. Batches must
#'   carry integer `from_id` and `to_id` columns.
#' @param int_ids integer ids keying the label lookup, in the same order as
#'   `cell_type`, without duplicates. Every edge endpoint must appear; ids the
#'   stream never uses are ignored.
#' @param cell_type factor or character vector of labels, one per entry of
#'   `int_ids`.
#' @inheritParams motif_enrichment_rs
#' @param null `"label"` or `"conditional"`.
#' @returns a `data.table` in the same shape as [motif_enrichment_rs()].
#' @seealso [motif_enrichment_edge_store()] for the path-based form.
#' @export
motif_enrichment_stream <- function(edges,
                                    int_ids,
                                    cell_type,
                                    size = 3L,
                                    n_perm = 1000L,
                                    seed = 1L,
                                    null = c("label", "conditional"),
                                    cond_temp = 1,
                                    cond_chains = 4L,
                                    cond_burnin = 20L,
                                    cond_thin = 2L,
                                    cond_tol = 0.5) {
  if (!requireNamespace("nanoarrow", quietly = TRUE)) {
    stop("motif_enrichment_stream() needs the nanoarrow package",
         call. = FALSE)
  }
  null <- match.arg(null)
  size <- .check_size(size)
  n_perm <- .check_n_perm(n_perm)

  int_ids <- as.integer(int_ids)
  if (length(cell_type) != length(int_ids)) {
    stop(sprintf("cell_type has %d entries but int_ids has %d",
                 length(cell_type), length(int_ids)), call. = FALSE)
  }
  ct <- .as_cell_type(cell_type, size)
  cond <- .check_cond(cond_temp, cond_chains, cond_burnin, cond_thin, cond_tol)

  # Move the stream into a struct Rust owns. Handing over the caller's own
  # handle would leave two owners holding one release callback.
  owned <- nanoarrow::nanoarrow_allocate_array_stream()
  nanoarrow::nanoarrow_pointer_move(
    nanoarrow::as_nanoarrow_array_stream(edges), owned
  )

  rs <- rs_motif_enrichment_stream(
    stream_addr = nanoarrow::nanoarrow_pointer_addr_dbl(owned),
    int_ids = int_ids,
    type_codes = as.integer(ct),
    type_levels = levels(ct),
    size = size,
    n_perm = n_perm,
    seed = as.integer(seed),
    null_kind = null,
    cond_temp = cond$temp,
    cond_chains = cond$chains,
    cond_burnin = cond$burnin,
    cond_thin = cond$thin
  )
  .rs_enrichment_to_dt(rs, null, cond)
}
