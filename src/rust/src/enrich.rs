//! Enumerate-once, recount-many motif enrichment.
//!
//! Under a label-permutation null the graph topology never changes, so the set
//! of motif *instances* is fixed. This module enumerates instances once, keeps
//! them as flat integer arrays, and makes every permutation a relabel-and-count
//! over that fixed set. No strings are constructed anywhere in the loop, and
//! the per-instance data never crosses into R.
//!
//! Two design points carry most of the performance:
//!
//! * **Structure once, colors many.** Canonicalizing a subgraph's structure
//!   costs up to `k!` permutations and happens once per instance at enumeration
//!   time; the result is stored as a topology id plus the vertices in canonical
//!   slot order. Per permutation, only the colors are re-minimized, over `Aut`,
//!   which has 2-8 elements for every topology except K4.
//! * **No null matrix.** Observed counts are known before the permutation pass,
//!   so each draw is folded straight into running sums and tail counts. Memory is O(classes), not O(classes x permutations) -- the latter
//!   is 2 GB at 50k size-4 classes and 10k draws.
//!
//! Classes are addressed densely: a canonical color tuple in base-C, offset by
//! topology. Only classes actually realized are ever touched, tracked through a
//! touched-list so the per-draw fold is proportional to realized classes rather
//! than to the whole address space.

use crate::conditional::{pair_table, SwapChain};
use crate::esu::{esu_from_root, induced_mask};
use crate::graph::SpatialGraphRs;
use crate::motifclass::{
    canonical_color_key, canonical_structure, topologies, Topology,
};
use ahash::AHashMap;
use rayon::prelude::*;

/// Upper bound on the dense class address space (topologies x C^k). Each
/// worker holds one `u32` per address, so this caps the scratch array at 64 MB
/// per thread. It translates into a limit on the number of cell types, see
/// [`max_cell_types`].
pub const MAX_DENSE: usize = 1 << 24;

/// Largest number of cell types whose class address space fits in
/// [`MAX_DENSE`] for motif size `k`: 4096 at size 2, 203 at size 3, 40 at
/// size 4.
pub fn max_cell_types(k: usize) -> usize {
    let n_topo = topologies(k).len();
    let mut c = 1usize;
    while (c + 1)
        .checked_pow(k as u32)
        .and_then(|s| s.checked_mul(n_topo))
        .map_or(false, |d| d <= MAX_DENSE)
    {
        c += 1;
    }
    c
}

/// Motif instances in canonical slot order.
pub struct InstanceStore {
    pub k: usize,
    /// index into the topology table, one per instance
    pub topo: Vec<u8>,
    /// `k` vertex ids per instance, in canonical slot order
    pub verts: Vec<u32>,
}

impl InstanceStore {
    pub fn len(&self) -> usize {
        self.topo.len()
    }
}

/// Enumerate all connected induced k-subgraphs, canonicalize each one's
/// structure, and store the vertices in canonical slot order. Parallel over
/// ESU roots, which partition the output.
pub fn build_instances(
    g: &SpatialGraphRs,
    k: usize,
    topos: &[Topology],
    anchors: Option<&[u32]>,
) -> InstanceStore {
    let canon_to_idx: AHashMap<u8, u8> = topos
        .iter()
        .enumerate()
        .map(|(i, t)| (t.canon, i as u8))
        .collect();

    let anchor_mask: Option<Vec<bool>> = anchors.map(|a| {
        let mut m = vec![false; g.n_nodes];
        for &v in a {
            if (v as usize) < g.n_nodes {
                m[v as usize] = true;
            }
        }
        m
    });

    let roots: Vec<u32> = (0..g.n_nodes as u32).collect();
    let parts: Vec<(Vec<u8>, Vec<u32>)> = roots
        .par_iter()
        .fold(
            || (Vec::new(), Vec::new()),
            |mut acc, &v| {
                esu_from_root(g, v, k, &mut |sub: &[u32]| {
                    if let Some(m) = &anchor_mask {
                        if !sub.iter().any(|&u| m[u as usize]) {
                            return;
                        }
                    }
                    let mask = induced_mask(g, sub);
                    let (canon, slots) = canonical_structure(mask, k);
                    let ti = match canon_to_idx.get(&canon) {
                        Some(&t) => t,
                        None => return,
                    };
                    acc.0.push(ti);
                    for i in 0..k {
                        acc.1.push(sub[slots[i] as usize]);
                    }
                });
                acc
            },
        )
        .collect();

    let mut topo = Vec::with_capacity(parts.iter().map(|p| p.0.len()).sum());
    let mut verts = Vec::with_capacity(parts.iter().map(|p| p.1.len()).sum());
    for (t, v) in parts {
        topo.extend_from_slice(&t);
        verts.extend_from_slice(&v);
    }
    InstanceStore { k, topo, verts }
}

/// Per-class running sums over the null draws. Everything is an integer held
/// in an `f64`, so merging partial sums in any order gives the same result.
#[derive(Clone, Copy, Default)]
struct Acc {
    /// sum of the null counts
    sum: f64,
    /// sum of squared deviations of the null counts from the observed count.
    /// Centring on the observed count keeps the terms small, so the variance
    /// derived from it does not suffer the cancellation a raw sum of squares
    /// would, and is exactly zero when the null never varies.
    sumsq_dev: f64,
    n_ge: u32,
    n_le: u32,
    n_touched: u32,
}

/// Deterministic RNG so a draw depends only on (seed, draw index), never on
/// how rayon happens to schedule the work.
struct SplitMix64(u64);

/// Odd constant used to spread seeds over streams (draws, chains).
const STREAM_STEP: u64 = 0x9E3779B97F4A7C15;

impl SplitMix64 {
    /// Independent stream `index` of `seed`.
    fn stream(seed: u64, index: u64) -> Self {
        SplitMix64(seed ^ index.wrapping_mul(STREAM_STEP))
    }
    #[inline]
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(STREAM_STEP);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    #[inline]
    fn below(&mut self, n: usize) -> usize {
        (self.next() % (n as u64)) as usize
    }
    /// Uniform on [0, 1).
    #[inline]
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Fisher-Yates over the whole vector, or within each stratum when `strata` is
/// given (labels are then only exchanged between cells sharing a stratum; a
/// cell that belongs to no group keeps its label).
fn permute(colors: &mut [u32], strata: Option<&Vec<Vec<u32>>>, rng: &mut SplitMix64) {
    match strata {
        None => {
            for i in (1..colors.len()).rev() {
                let j = rng.below(i + 1);
                colors.swap(i, j);
            }
        }
        Some(groups) => {
            for grp in groups {
                for i in (1..grp.len()).rev() {
                    let j = rng.below(i + 1);
                    colors.swap(grp[i] as usize, grp[j] as usize);
                }
            }
        }
    }
}

/// What the conditional chain actually did; reported, not assumed.
pub struct CondDiag {
    /// Mean absolute deviation of the pairwise type table from the observed
    /// one across draws, in edges.
    pub dev: f64,
    /// Fraction of proposals the chains accepted.
    pub accept: f64,
    /// Mean fraction of nodes whose label differs from the observed assignment
    /// at sampling time. A chain held too cold barely moves, and then every
    /// "null" draw is the observed data.
    pub moved: f64,
    /// Accepted swaps between consecutive draws.
    pub moves_per_draw: f64,
    /// Observed pairwise type table, `C x C` row-major, upper triangle filled.
    pub pair_observed: Vec<f64>,
    /// Mean of the same table over the null draws. A null whose mean table
    /// sits away from the observed one is not conditioning on it.
    pub pair_null_mean: Vec<f64>,
}

/// Per-class sufficient statistics of the null; R turns them into mean, sd, z,
/// fold and p-values in one place.
pub struct EnrichOut {
    pub topo_name: Vec<String>,
    pub color_codes: Vec<Vec<u32>>,
    pub observed: Vec<f64>,
    /// sum of the null counts over all draws
    pub sum_null: Vec<f64>,
    /// sum over draws of (null count - observed count)^2
    pub sumsq_dev: Vec<f64>,
    /// draws with a count >= observed / <= observed
    pub n_ge: Vec<f64>,
    pub n_le: Vec<f64>,
    pub n_instances: usize,
    pub n_edges: usize,
    /// `Some` for the conditional null only.
    pub cond: Option<CondDiag>,
}

/// Count every instance's canonical class under one color assignment, writing
/// into `counts` and recording first touches in `touched`.
#[inline]
fn tally(
    inst: &InstanceStore,
    colors: &[u32],
    topos: &[Topology],
    stride: usize,
    n_col: usize,
    counts: &mut [u32],
    touched: &mut Vec<u32>,
) {
    let k = inst.k;
    for i in 0..inst.topo.len() {
        let t = inst.topo[i] as usize;
        let base = i * k;
        let mut slot_colors = [0u32; 4];
        for s in 0..k {
            slot_colors[s] = colors[inst.verts[base + s] as usize];
        }
        let key = canonical_color_key(&slot_colors, &topos[t].auts, k);
        // canonical tuple -> base-C address, offset by topology
        let mut addr = 0usize;
        for s in 0..k {
            let c = ((key >> (48 - 16 * s)) & 0xFFFF) as usize;
            addr = addr * n_col + c;
        }
        let idx = t * stride + addr;
        if counts[idx] == 0 {
            touched.push(idx as u32);
        }
        counts[idx] += 1;
    }
}

/// Fold one draw's tallies into the running per-class accumulators, then reset
/// the scratch counts. Shared by the marginal and conditional passes.
#[inline]
fn fold_draw(
    counts: &mut [u32],
    touched: &mut Vec<u32>,
    obs_counts: &[u32],
    acc: &mut AHashMap<u32, Acc>,
) {
    for &idx in touched.iter() {
        let c = counts[idx as usize];
        let o = obs_counts[idx as usize];
        let d = c as f64 - o as f64;
        let e = acc.entry(idx).or_default();
        e.sum += c as f64;
        e.sumsq_dev += d * d;
        e.n_touched += 1;
        if c >= o {
            e.n_ge += 1;
        }
        if c <= o {
            e.n_le += 1;
        }
        counts[idx as usize] = 0;
    }
    touched.clear();
}

fn merge_acc(mut a: AHashMap<u32, Acc>, b: AHashMap<u32, Acc>) -> AHashMap<u32, Acc> {
    for (kk, v) in b {
        let e = a.entry(kk).or_default();
        e.sum += v.sum;
        e.sumsq_dev += v.sumsq_dev;
        e.n_ge += v.n_ge;
        e.n_le += v.n_le;
        e.n_touched += v.n_touched;
    }
    a
}

/// Settings of the conditional sampler.
#[derive(Clone, Copy)]
pub struct CondParams {
    /// Metropolis temperature, in edges of pairwise-table deviation.
    pub temp: f64,
    /// Number of independent chains. Fixed by the caller, never derived from
    /// the thread count, so a seed gives the same result on any machine.
    pub chains: usize,
    /// Swap proposals per node before a chain's first draw.
    pub burnin: usize,
    /// Swap proposals per node between consecutive draws of a chain.
    pub thin: usize,
}

/// How the null is generated.
#[derive(Clone, Copy)]
pub enum Null<'a> {
    /// permute labels over all nodes
    Label,
    /// permute labels only within strata; a node with no stratum (`None`)
    /// keeps its label
    Stratified(&'a [Option<u32>]),
    /// hold the pairwise edge-type table, randomize the rest
    Conditional(CondParams),
}

/// Node indices grouped by stratum, in ascending stratum order. Nodes without
/// a stratum are in no group.
fn strata_groups(strata: &[Option<u32>]) -> Vec<Vec<u32>> {
    let mut m: AHashMap<u32, Vec<u32>> = AHashMap::new();
    for (i, v) in strata.iter().enumerate() {
        if let Some(v) = v {
            m.entry(*v).or_default().push(i as u32);
        }
    }
    let mut keys: Vec<u32> = m.keys().copied().collect();
    keys.sort_unstable();
    keys.into_iter().map(|kk| m.remove(&kk).unwrap()).collect()
}

/// Everything the draws need to tally against, bundled to keep the two null
/// passes readable.
struct Tally<'a> {
    inst: &'a InstanceStore,
    topos: &'a [Topology],
    stride: usize,
    n_col: usize,
    dense: usize,
    obs_counts: &'a [u32],
}

impl Tally<'_> {
    fn draw(&self, colors: &[u32], counts: &mut [u32], touched: &mut Vec<u32>, acc: &mut AHashMap<u32, Acc>) {
        tally(self.inst, colors, self.topos, self.stride, self.n_col, counts, touched);
        fold_draw(counts, touched, self.obs_counts, acc);
    }
}

/// Label-permutation null, over all nodes or within strata. Draw `i` uses RNG
/// stream `i` of the seed, so the result does not depend on scheduling.
fn label_null(
    g: &SpatialGraphRs,
    t: &Tally,
    n_perm: usize,
    seed: u64,
    groups: Option<&Vec<Vec<u32>>>,
) -> AHashMap<u32, Acc> {
    (0..n_perm)
        .into_par_iter()
        .fold(
            || (AHashMap::<u32, Acc>::new(), vec![0u32; t.dense], Vec::<u32>::new()),
            |(mut acc, mut counts, mut touched), draw| {
                let mut rng = SplitMix64::stream(seed, draw as u64);
                let mut cols = g.colors.clone();
                permute(&mut cols, groups, &mut rng);
                t.draw(&cols, &mut counts, &mut touched, &mut acc);
                (acc, counts, touched)
            },
        )
        .map(|(acc, _, _)| acc)
        .reduce(AHashMap::new, merge_acc)
}

/// Conditional null. A Markov chain is sequential, so the draws are split over
/// `p.chains` independent chains; chain `c` uses RNG stream `c + 1` of the
/// seed and contributes a fixed share of the draws. Chains may run on any
/// number of threads without changing the result.
fn conditional_null(
    g: &SpatialGraphRs,
    t: &Tally,
    n_perm: usize,
    seed: u64,
    p: CondParams,
) -> (AHashMap<u32, Acc>, CondDiag) {
    struct ChainOut {
        acc: AHashMap<u32, Acc>,
        dev: f64,
        moved: f64,
        proposed: u64,
        accepted: u64,
        table_sum: Vec<f64>,
    }

    let n_chains = p.chains.min(n_perm);
    let per_chain = n_perm.div_ceil(n_chains);
    let target = pair_table(g, &g.colors);
    let nn = g.n_nodes;
    let burn = p.burnin * nn;
    let thin = p.thin * nn;

    let parts: Vec<ChainOut> = (0..n_chains)
        .into_par_iter()
        .map(|ci| {
            let mut out = ChainOut {
                acc: AHashMap::new(),
                dev: 0.0,
                moved: 0.0,
                proposed: 0,
                accepted: 0,
                table_sum: vec![0.0; target.len()],
            };
            let mut counts = vec![0u32; t.dense];
            let mut touched = Vec::<u32>::new();
            let mut rng = SplitMix64::stream(seed, ci as u64 + 1);
            let mut chain = SwapChain::new(g, target.clone());
            let step = |ch: &mut SwapChain, rng: &mut SplitMix64| {
                let u = rng.below(nn) as u32;
                let v = rng.below(nn) as u32;
                let unit = rng.unit();
                if u != v {
                    ch.propose(u, v, p.temp, unit);
                }
            };
            for _ in 0..burn {
                step(&mut chain, &mut rng);
            }
            let n_draws = ((ci + 1) * per_chain).min(n_perm) - ci * per_chain;
            for _ in 0..n_draws {
                for _ in 0..thin {
                    step(&mut chain, &mut rng);
                }
                out.dev += chain.energy as f64;
                out.moved += chain.displaced();
                for (s, &v) in out.table_sum.iter_mut().zip(chain.table()) {
                    *s += v as f64;
                }
                t.draw(&chain.colors, &mut counts, &mut touched, &mut out.acc);
            }
            out.proposed = chain.n_proposed;
            out.accepted = chain.n_accepted;
            out
        })
        .collect();

    let np = n_perm as f64;
    let proposed: u64 = parts.iter().map(|c| c.proposed).sum();
    let accepted: u64 = parts.iter().map(|c| c.accepted).sum();
    let accept = if proposed > 0 { accepted as f64 / proposed as f64 } else { 0.0 };
    let mut table_sum = vec![0.0; target.len()];
    for c in &parts {
        for (s, v) in table_sum.iter_mut().zip(&c.table_sum) {
            *s += v;
        }
    }
    let diag = CondDiag {
        dev: parts.iter().map(|c| c.dev).sum::<f64>() / np,
        accept,
        moved: parts.iter().map(|c| c.moved).sum::<f64>() / np,
        moves_per_draw: accept * thin as f64,
        pair_observed: target.iter().map(|&v| v as f64).collect(),
        pair_null_mean: table_sum.iter().map(|s| s / np).collect(),
    };
    let merged = parts.into_iter().map(|c| c.acc).fold(AHashMap::new(), merge_acc);
    (merged, diag)
}

/// Full enrichment run: enumerate once, then fold `n_perm` draws into
/// per-class sufficient statistics.
pub fn run_enrichment(
    g: &SpatialGraphRs,
    k: usize,
    n_perm: usize,
    seed: u64,
    anchors: Option<&[u32]>,
    null: Null,
) -> Result<EnrichOut, String> {
    let topos = topologies(k);
    let n_col = g.color_levels.len();
    let max_types = max_cell_types(k);
    if n_col > max_types {
        return Err(format!(
            "size {} motifs support at most {} cell types (the class table is limited to {}              entries); got {}. Merge rare cell types or use a smaller motif size.",
            k, max_types, MAX_DENSE, n_col
        ));
    }
    let stride = n_col.pow(k as u32);
    let dense = topos.len() * stride;

    let inst = build_instances(g, k, &topos, anchors);

    let mut obs_counts = vec![0u32; dense];
    let mut obs_touched: Vec<u32> = Vec::new();
    tally(&inst, &g.colors, &topos, stride, n_col, &mut obs_counts, &mut obs_touched);

    let t = Tally { inst: &inst, topos: &topos, stride, n_col, dense, obs_counts: &obs_counts };
    let (merged, cond) = match null {
        Null::Label => (label_null(g, &t, n_perm, seed, None), None),
        Null::Stratified(strata) => {
            let groups = strata_groups(strata);
            (label_null(g, &t, n_perm, seed, Some(&groups)), None)
        }
        Null::Conditional(p) => {
            let (m, d) = conditional_null(g, &t, n_perm, seed, p);
            (m, Some(d))
        }
    };

    // report every class seen in the observed graph or in any draw
    let mut all: Vec<u32> = obs_touched.clone();
    all.extend(merged.keys().copied());
    all.sort_unstable();
    all.dedup();

    let np = n_perm as f64;
    let mut out = EnrichOut {
        topo_name: Vec::with_capacity(all.len()),
        color_codes: Vec::with_capacity(all.len()),
        observed: Vec::with_capacity(all.len()),
        sum_null: Vec::with_capacity(all.len()),
        sumsq_dev: Vec::with_capacity(all.len()),
        n_ge: Vec::with_capacity(all.len()),
        n_le: Vec::with_capacity(all.len()),
        n_instances: inst.len(),
        n_edges: g.edge_keys.len(),
        cond,
    };

    for idx in all {
        let ti = (idx as usize) / stride;
        let mut addr = (idx as usize) % stride;
        let mut cols = vec![0u32; k];
        for s in (0..k).rev() {
            cols[s] = (addr % n_col) as u32;
            addr /= n_col;
        }
        let o = obs_counts[idx as usize] as f64;
        let a = merged.get(&idx).copied().unwrap_or_default();

        // draws in which this class never appeared contribute a count of 0:
        // a deviation of -o, and 0 >= o only when o is 0, 0 <= o always
        let n_zero = np - a.n_touched as f64;

        out.topo_name.push(topos[ti].name.to_string());
        out.color_codes.push(cols);
        out.observed.push(o);
        out.sum_null.push(a.sum);
        out.sumsq_dev.push(a.sumsq_dev + n_zero * o * o);
        out.n_ge.push(a.n_ge as f64 + if o == 0.0 { n_zero } else { 0.0 });
        out.n_le.push(a.n_le as f64 + n_zero);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::graph_from_labels as mk;

    fn mean(r: &EnrichOut, n_perm: usize) -> Vec<f64> {
        r.sum_null.iter().map(|s| s / n_perm as f64).collect()
    }

    const COND: CondParams = CondParams { temp: 1.0, chains: 4, burnin: 20, thin: 2 };

    #[test]
    fn observed_counts_sum_to_the_instance_count() {
        let g = mk(
            6,
            &[(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 5), (5, 3)],
            &["A", "B", "A", "B", "A", "B"],
        );
        for k in 2..=4 {
            let r = run_enrichment(&g, k, 50, 1, None, Null::Label).unwrap();
            let tot: f64 = r.observed.iter().sum();
            assert_eq!(tot as usize, r.n_instances, "k={}", k);
        }
    }

    #[test]
    fn every_draw_conserves_the_instance_count() {
        // the null counts summed over classes and draws must equal
        // instances x draws: a permutation moves instances between classes,
        // never creates them
        let g = mk(
            8,
            &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 0), (0, 4)],
            &["A", "B", "C", "A", "B", "C", "A", "B"],
        );
        for k in 2..=4 {
            let r = run_enrichment(&g, k, 200, 7, None, Null::Label).unwrap();
            let tot: f64 = r.sum_null.iter().sum();
            assert_eq!(tot, (200 * r.n_instances) as f64, "k={}", k);
        }
    }

    #[test]
    fn tail_counts_are_consistent() {
        let g = mk(
            7,
            &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 0)],
            &["A", "A", "B", "B", "C", "C", "A"],
        );
        let n_perm = 99;
        let r = run_enrichment(&g, 3, n_perm, 3, None, Null::Label).unwrap();
        for i in 0..r.observed.len() {
            assert!(r.n_ge[i] >= 0.0 && r.n_ge[i] <= n_perm as f64);
            assert!(r.n_le[i] >= 0.0 && r.n_le[i] <= n_perm as f64);
            // every draw is >= or <= the observed count, ties are both
            assert!(r.n_ge[i] + r.n_le[i] >= n_perm as f64);
            assert!(r.sumsq_dev[i] >= 0.0);
        }
    }

    #[test]
    fn sufficient_statistics_match_a_direct_computation() {
        // recompute sum and squared deviations draw by draw
        let g = mk(
            8,
            &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 0), (0, 4)],
            &["A", "B", "C", "A", "B", "C", "A", "B"],
        );
        let (k, n_perm, seed) = (3usize, 40usize, 5u64);
        let r = run_enrichment(&g, k, n_perm, seed, None, Null::Label).unwrap();
        let topos = topologies(k);
        let n_col = g.color_levels.len();
        let stride = n_col.pow(k as u32);
        let inst = build_instances(&g, k, &topos, None);
        let count = |cols: &[u32]| {
            let mut c = vec![0u32; topos.len() * stride];
            let mut touched = Vec::new();
            tally(&inst, cols, &topos, stride, n_col, &mut c, &mut touched);
            c
        };
        let obs = count(&g.colors);
        let mut sum = vec![0f64; obs.len()];
        let mut ssd = vec![0f64; obs.len()];
        for draw in 0..n_perm {
            let mut rng = SplitMix64::stream(seed, draw as u64);
            let mut cols = g.colors.clone();
            permute(&mut cols, None, &mut rng);
            for (i, &c) in count(&cols).iter().enumerate() {
                sum[i] += c as f64;
                ssd[i] += (c as f64 - obs[i] as f64).powi(2);
            }
        }
        let seen: Vec<usize> = (0..obs.len()).filter(|&i| obs[i] > 0 || sum[i] > 0.0).collect();
        assert_eq!(seen.len(), r.observed.len());
        for (j, &i) in seen.iter().enumerate() {
            assert_eq!(r.observed[j], obs[i] as f64);
            assert_eq!(r.sum_null[j], sum[i]);
            assert_eq!(r.sumsq_dev[j], ssd[i]);
        }
    }

    #[test]
    fn a_single_cell_type_yields_one_class_per_topology() {
        let g = mk(5, &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)], &["A", "A", "A", "A", "A"]);
        let r = run_enrichment(&g, 3, 20, 1, None, Null::Label).unwrap();
        // C5 has 5 wedges and no triangles -> exactly one class
        assert_eq!(r.observed.len(), 1);
        assert_eq!(r.topo_name[0], "open");
        assert_eq!(r.observed[0], 5.0);
        // with one color the null cannot move anything: exactly no spread
        assert_eq!(r.sum_null[0], 100.0);
        assert_eq!(r.sumsq_dev[0], 0.0);
    }

    #[test]
    fn results_are_reproducible_and_seed_dependent() {
        let g = mk(
            6,
            &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)],
            &["A", "B", "A", "B", "A", "B"],
        );
        let a = run_enrichment(&g, 3, 50, 42, None, Null::Label).unwrap();
        let b = run_enrichment(&g, 3, 50, 42, None, Null::Label).unwrap();
        let c = run_enrichment(&g, 3, 50, 43, None, Null::Label).unwrap();
        assert_eq!(a.sum_null, b.sum_null);
        assert_ne!(a.sum_null, c.sum_null);
    }

    #[test]
    fn stratified_null_never_moves_labels_across_strata() {
        // two disjoint triangles, each a pure single-color stratum: permuting
        // within strata cannot change anything at all
        let g = mk(
            6,
            &[(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)],
            &["A", "A", "A", "B", "B", "B"],
        );
        let strata: Vec<Option<u32>> = [0u32, 0, 0, 1, 1, 1].iter().map(|&s| Some(s)).collect();
        let r = run_enrichment(&g, 3, 50, 5, None, Null::Stratified(&strata)).unwrap();
        for i in 0..r.observed.len() {
            assert_eq!(mean(&r, 50)[i], r.observed[i]);
            assert_eq!(r.sumsq_dev[i], 0.0);
        }
    }

    #[test]
    fn nodes_without_a_stratum_keep_their_label() {
        // a path A-B-A-B whose two middle nodes have no stratum; the two ends
        // form one stratum and may swap. Node 1 stays B and node 2 stays A, so
        // the middle edge is B-A in every draw.
        let g = mk(4, &[(0, 1), (1, 2), (2, 3)], &["A", "B", "A", "B"]);
        let strata = vec![Some(0u32), None, None, Some(0)];
        let groups = strata_groups(&strata);
        assert_eq!(groups, vec![vec![0u32, 3]]);
        let mut rng = SplitMix64::stream(9, 0);
        for _ in 0..50 {
            let mut cols = g.colors.clone();
            permute(&mut cols, Some(&groups), &mut rng);
            assert_eq!(cols[1], g.colors[1]);
            assert_eq!(cols[2], g.colors[2]);
        }
        // an all-missing strata vector therefore fixes every label
        let none = vec![None; 4];
        let r = run_enrichment(&g, 2, 30, 1, None, Null::Stratified(&none)).unwrap();
        assert!(r.sumsq_dev.iter().all(|&v| v == 0.0));
    }

    #[test]
    fn the_conditional_null_does_not_depend_on_the_thread_count() {
        let n = 90usize;
        let mut edges: Vec<(u32, u32)> = (0..n).map(|i| (i as u32, ((i + 1) % n) as u32)).collect();
        edges.extend((0..n).step_by(3).map(|i| (i as u32, ((i + 7) % n) as u32)));
        let labels: Vec<&str> = (0..n).map(|i| ["A", "B", "C"][(i / 4) % 3]).collect();
        let g = mk(n, &edges, &labels);
        let run = |threads: usize| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| run_enrichment(&g, 3, 37, 11, None, Null::Conditional(COND)).unwrap())
        };
        let (a, b) = (run(1), run(4));
        assert_eq!(a.sum_null, b.sum_null);
        assert_eq!(a.sumsq_dev, b.sumsq_dev);
        assert_eq!(a.n_ge, b.n_ge);
        assert_eq!(a.n_le, b.n_le);
        let (da, db) = (a.cond.unwrap(), b.cond.unwrap());
        assert_eq!(da.dev, db.dev);
        assert_eq!(da.moved, db.moved);
        assert_eq!(da.pair_null_mean, db.pair_null_mean);
        // ...while the number of chains is part of the result
        let other = CondParams { chains: 2, ..COND };
        let c = run_enrichment(&g, 3, 37, 11, None, Null::Conditional(other)).unwrap();
        assert_ne!(a.sum_null, c.sum_null);
    }

    #[test]
    fn more_chains_than_draws_still_yields_every_draw() {
        let g = mk(
            6,
            &[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)],
            &["A", "B", "A", "B", "A", "C"],
        );
        let r = run_enrichment(&g, 2, 3, 1, None, Null::Conditional(COND)).unwrap();
        let tot: f64 = r.sum_null.iter().sum();
        assert_eq!(tot, (3 * r.n_instances) as f64);
    }

    #[test]
    fn the_cell_type_limit_is_stated() {
        assert_eq!(max_cell_types(2), 4096);
        assert_eq!(max_cell_types(3), 203);
        assert_eq!(max_cell_types(4), 40);
        let n = 41usize;
        let levels: Vec<String> = (0..n).map(|i| format!("T{}", i)).collect();
        let colors: Vec<u32> = (0..n as u32).collect();
        let g = SpatialGraphRs::build_coded(n, colors, levels, &[0], &[1]).unwrap();
        let e = run_enrichment(&g, 4, 5, 1, None, Null::Label).err().unwrap();
        assert!(e.contains("at most 40 cell types") && e.contains("got 41"), "{}", e);
        assert!(run_enrichment(&g, 3, 5, 1, None, Null::Label).is_ok());
    }
}

#[cfg(test)]
mod scale {
    use super::*;
    use std::time::Instant;

    /// Grid graph with ~6 neighbours per node, the shape of a spatial network.
    fn grid_graph(n: usize, n_types: usize) -> SpatialGraphRs {
        let side = (n as f64).sqrt().ceil() as usize;
        let levels: Vec<String> = (0..n_types).map(|i| format!("T{}", i)).collect();
        let colors: Vec<u32> = (0..n).map(|i| (i % n_types) as u32).collect();
        let (mut s, mut t) = (Vec::new(), Vec::new());
        for i in 0..n {
            let (r, c) = (i / side, i % side);
            for (dr, dc) in [(0i64, 1i64), (1, 0), (1, 1), (1, -1)] {
                let (nr, nc) = (r as i64 + dr, c as i64 + dc);
                if nr < 0 || nc < 0 || nc >= side as i64 {
                    continue;
                }
                let j = (nr as usize) * side + (nc as usize);
                if j < n {
                    s.push(i as u32);
                    t.push(j as u32);
                }
            }
        }
        SpatialGraphRs::build_coded(n, colors, levels, &s, &t).unwrap()
    }

    #[test]
    #[ignore]
    fn scale_report() {
        for &(n, k, np) in &[
            (50_000usize, 3usize, 1000usize),
            (50_000, 4, 1000),
            (170_000, 3, 1000),
            (170_000, 4, 1000),
        ] {
            let g = grid_graph(n, 12);
            let t0 = Instant::now();
            let topos = topologies(k);
            let inst = build_instances(&g, k, &topos, None);
            let t_enum = t0.elapsed().as_secs_f64();
            let n_inst = inst.len();
            drop(inst);

            let t1 = Instant::now();
            let r = run_enrichment(&g, k, np, 1, None, Null::Label).unwrap();
            let t_all = t1.elapsed().as_secs_f64();
            println!(
                "n={:>7} k={} perms={:>5} | edges={:>9} instances={:>12} classes={:>7} \
                 | enum {:>7.2}s  total {:>8.2}s",
                n, k, np, g.edge_keys.len(), n_inst, r.observed.len(), t_enum, t_all
            );
        }
    }
}

/// Instances of selected motif classes, see [`collect_instances`].
pub struct Instances {
    /// vertices flattened row-major, `k` per instance, 1-based
    pub verts: Vec<u32>,
    /// index into `wanted` that each returned instance matched
    pub which: Vec<u32>,
    /// true number of instances of each wanted class, capped or not
    pub totals: Vec<f64>,
}

/// Instances of selected motif classes, for plotting or downstream inspection.
///
/// Deliberately narrow: the enrichment kernel never returns per-instance data,
/// because at size 4 on a real dataset that is tens of millions of rows. This
/// returns instances for *named classes only*.
///
/// At most `max_per_class` instances are returned per class. When a class has
/// more, the ones returned are a uniform random sample of all of them
/// (reservoir sampling, driven by `seed`), not the first ones met -- instances
/// are enumerated in node order, so a prefix would show a widespread motif as
/// confined to one corner of the tissue.
pub fn collect_instances(
    g: &SpatialGraphRs,
    k: usize,
    wanted: &[String],
    max_per_class: usize,
    seed: u64,
) -> Instances {
    let topos = topologies(k);
    let want: AHashMap<&str, usize> = wanted
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();
    let inst = build_instances(g, k, &topos, None);

    // per wanted class: instances seen so far, and a reservoir of instance
    // indices. Enumeration order is fixed (ESU root order), so one sequential
    // RNG stream makes the sample reproducible on any number of threads.
    let mut totals = vec![0usize; wanted.len()];
    let mut kept: Vec<Vec<u32>> = vec![Vec::new(); wanted.len()];
    let mut rng = SplitMix64::stream(seed, 0);
    let mut buf = String::with_capacity(48);

    for i in 0..inst.topo.len() {
        let t = inst.topo[i] as usize;
        let base = i * k;
        let mut slot_colors = [0u32; 4];
        for s in 0..k {
            slot_colors[s] = g.colors[inst.verts[base + s] as usize];
        }
        let key = canonical_color_key(&slot_colors, &topos[t].auts, k);
        buf.clear();
        buf.push_str("size");
        buf.push_str(&k.to_string());
        buf.push('_');
        buf.push_str(topos[t].name);
        buf.push('_');
        for s in 0..k {
            if s > 0 {
                buf.push('-');
            }
            let c = ((key >> (48 - 16 * s)) & 0xFFFF) as usize;
            buf.push_str(&g.color_levels[c]);
        }
        if let Some(&w) = want.get(buf.as_str()) {
            totals[w] += 1;
            if kept[w].len() < max_per_class {
                kept[w].push(i as u32);
            } else {
                // Algorithm R: the t-th instance replaces a random slot with
                // probability max_per_class / t
                let j = rng.below(totals[w]);
                if j < max_per_class {
                    kept[w][j] = i as u32;
                }
            }
        }
    }

    // emit in enumeration order, vertices in canonical slot order
    let mut picked: Vec<(u32, u32)> = kept
        .iter()
        .enumerate()
        .flat_map(|(w, v)| v.iter().map(move |&i| (i, w as u32)))
        .collect();
    picked.sort_unstable();
    let mut verts = Vec::with_capacity(picked.len() * k);
    let mut which = Vec::with_capacity(picked.len());
    for (i, w) in picked {
        let base = i as usize * k;
        verts.extend(inst.verts[base..base + k].iter().map(|v| v + 1));
        which.push(w);
    }
    Instances { verts, which, totals: totals.iter().map(|&t| t as f64).collect() }
}

#[cfg(test)]
mod instance_tests {
    use super::*;
    use crate::graph::graph_from_labels as mk;

    /// A ring of `n` nodes, all one type: `n` wedges, one per centre node.
    fn ring(n: usize) -> SpatialGraphRs {
        let edges: Vec<(u32, u32)> = (0..n).map(|i| (i as u32, ((i + 1) % n) as u32)).collect();
        mk(n, &edges, &vec!["A"; n])
    }

    #[test]
    fn an_uncapped_call_returns_everything_and_the_true_total() {
        let g = ring(30);
        let r = collect_instances(&g, 3, &["size3_open_A-A-A".to_string()], usize::MAX, 1);
        assert_eq!(r.totals, vec![30.0]);
        assert_eq!(r.which.len(), 30);
        assert_eq!(r.verts.len(), 90);
    }

    #[test]
    fn a_capped_call_reports_the_true_total_and_is_reproducible() {
        let g = ring(200);
        let ids = ["size3_open_A-A-A".to_string(), "size3_closed_A-A-A".to_string()];
        let a = collect_instances(&g, 3, &ids, 20, 5);
        let b = collect_instances(&g, 3, &ids, 20, 5);
        let c = collect_instances(&g, 3, &ids, 20, 6);
        assert_eq!(a.totals, vec![200.0, 0.0]);
        assert_eq!(a.which.len(), 20);
        assert_eq!(a.verts, b.verts);
        assert_ne!(a.verts, c.verts);
    }

    #[test]
    fn the_capped_sample_is_uniform_over_instances() {
        // 1000 wedges, 100 kept, over 200 seeds: each wedge (identified by its
        // centre, slot 0) should be kept about 20 times, wherever it sits in
        // the enumeration order. A prefix would keep the first 100 every time.
        let n = 1000usize;
        let g = ring(n);
        let ids = ["size3_open_A-A-A".to_string()];
        let mut hits = vec![0u32; n];
        for seed in 0..200u64 {
            let r = collect_instances(&g, 3, &ids, 100, seed);
            for inst in r.verts.chunks(3) {
                hits[inst[0] as usize - 1] += 1;
            }
        }
        // by enumeration quarter: expected 5000 each, sd about 61
        for q in 0..4 {
            let s: u32 = hits[q * 250..(q + 1) * 250].iter().sum();
            assert!((4700..=5300).contains(&s), "quarter {} kept {}", q, s);
        }
        // binomial(200, 0.1): mean 20, sd 4.2
        assert!(hits.iter().all(|&h| h < 45), "max {}", hits.iter().max().unwrap());
        assert!(hits.iter().all(|&h| h > 3), "min {}", hits.iter().min().unwrap());
    }
}
