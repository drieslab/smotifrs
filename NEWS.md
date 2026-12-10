# smotifrs 0.3.0

Review fixes. The enrichment path under `null = "label"` and
`null = "stratified"` gives the same observed counts, expected counts and
p-values as 0.2.1 for the same seed; `sd_null` and `z` change slightly (see
below).

## Removed

- `find_motifs_rs()` and `find_motifs_from_parquet()`, with the Rust code
  behind them. Their size-4 classes merged distinct colourings of paths,
  cycles, paws and diamonds. Use `motif_enrichment_rs()` and
  `motif_instances_rs()`.

## Nulls

- A null is run as asked or the call is an error. `strata` with
  `null = "label"` used to switch silently to the stratified null and with
  `null = "conditional"` was ignored; both are now errors. A stratified null
  whose strata are all `NA` is an error.
- A node whose stratum is `NA` keeps its label in every draw (it used to be
  permuted with the other `NA` nodes).
- Conditional null: the number of chains is the new argument `cond_chains`
  (default 4) instead of the thread count, so a seed gives the same result
  on any number of threads. Results of the conditional null therefore differ
  from 0.2.1. Burn-in and thinning are the new arguments `cond_burnin`
  (default 20 proposals per node) and `cond_thin` (default 2).
- Conditional null: new diagnostic `cond_drift` (attribute) and a warning
  when it exceeds the new argument `cond_tol` (default 0.5): the null's mean
  pairwise table has moved away from the observed one, which makes motifs
  look enriched for pairwise reasons. This happens at high `cond_temp`, and
  at the default temperature when cell types are strongly segregated.

## Statistics

- `sd_null` is the sample standard deviation (it was the population one), so
  `sd_null` is larger and `z` smaller by a factor `sqrt(n_perm / (n_perm - 1))`.
- `z` is `NA` when the null does not vary and `fold` is `NA` when the null
  mean is 0; they used to be numbers of the order of 1e7 and 1e15. Rows with
  `z = NA` sort after rows with a `z`.
- All of mean, sd, z, fold, p-values and BH are computed in one R function
  from sufficient statistics returned by the kernel.

## Instances

- `motif_instances_rs()`: a class with more instances than `max_per_class`
  is now represented by a uniform random sample (new argument `seed`), not by
  the first instances in node order. The true counts are returned in the new
  attribute `"totals"` (`motif_id`, `n_total`, `n_returned`).

## Limits

- More cell types than the class table can address (4096 at size 2, 203 at
  size 3, 40 at size 4) is an error raised before any work is done, stating
  the limit and the number of types. Unused factor levels no longer count.
