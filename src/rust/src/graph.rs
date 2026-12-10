//! Compressed sparse-row spatial graph.
//!
//! `SpatialGraphRs` is the in-memory representation our motif kernels
//! work against. The build step canonicalizes the input edge list
//! (source < target, deduped, no self-loops) and produces, for every
//! vertex, a sorted slice of u32 neighbor indices. Sorted neighbor
//! lists let triangle/wedge/4-motif enumeration use linear-scan
//! intersections instead of hash lookups, which is what makes the
//! Rust backend competitive at million-cell scale.

use ahash::AHashSet;

#[derive(Debug)]
pub struct SpatialGraphRs {
    pub n_nodes: usize,
    /// Neighbors of vertex `v` are `neighbors[neigh_offsets[v] .. neigh_offsets[v + 1]]`.
    pub neigh_offsets: Vec<u32>,
    pub neighbors: Vec<u32>,
    /// Per-vertex integer color code. Decode via `color_levels[c as usize]`.
    pub colors: Vec<u32>,
    pub color_levels: Vec<String>,
    /// Set of `(min_v, max_v)` packed into u64 for O(1) edge-membership lookup.
    /// Used by wedge/non-edge tests in size-3 open and size-4 enumeration.
    pub edge_keys: AHashSet<u64>,
}

#[inline]
pub fn pack_edge(a: u32, b: u32) -> u64 {
    let (lo, hi) = if a < b { (a, b) } else { (b, a) };
    ((lo as u64) << 32) | (hi as u64)
}

impl SpatialGraphRs {
    /// Build from pre-encoded integer color codes and an explicit level table.
    ///
    /// Codes and levels come from the caller (R owns the level ordering), so
    /// the backend never applies its own collation: Rust's byte ordering
    /// disagrees with R's locale collation for names containing case
    /// differences, spaces or `+`. It also avoids one `String` per cell.
    pub fn build_coded(
        n_nodes: usize,
        colors: Vec<u32>,
        color_levels: Vec<String>,
        source_idx: &[u32],
        target_idx: &[u32],
    ) -> Result<Self, String> {
        if colors.len() != n_nodes {
            return Err(format!(
                "colors length {} != n_nodes {}",
                colors.len(),
                n_nodes
            ));
        }
        if let Some(&m) = colors.iter().max() {
            if (m as usize) >= color_levels.len() {
                return Err(format!(
                    "color code {} out of range for {} levels",
                    m,
                    color_levels.len()
                ));
            }
        }
        if source_idx.len() != target_idx.len() {
            return Err("source/target length mismatch".to_string());
        }
        let mut g = Self::build_topology(n_nodes, source_idx, target_idx)?;
        g.colors = colors;
        g.color_levels = color_levels;
        Ok(g)
    }

    /// Topology-only construction: canonical (min, max) edges, deduplicated,
    /// self-loops dropped, sorted neighbour slices.
    fn build_topology(
        n: usize,
        source_idx: &[u32],
        target_idx: &[u32],
    ) -> Result<Self, String> {
        let m = source_idx.len();
        let mut edge_keys: AHashSet<u64> = AHashSet::with_capacity(m * 2);
        let mut canon: Vec<(u32, u32)> = Vec::with_capacity(m);
        for k in 0..m {
            let (s, t) = (source_idx[k], target_idx[k]);
            if s == t {
                continue;
            }
            let (lo, hi) = if s < t { (s, t) } else { (t, s) };
            if (lo as usize) >= n || (hi as usize) >= n {
                return Err(format!(
                    "edge endpoint out of range: ({}, {}); n_nodes = {}",
                    lo, hi, n
                ));
            }
            let key = pack_edge(lo, hi);
            if edge_keys.insert(key) {
                canon.push((lo, hi));
            }
        }
        let mut degrees: Vec<u32> = vec![0; n];
        for &(lo, hi) in &canon {
            degrees[lo as usize] += 1;
            degrees[hi as usize] += 1;
        }
        let mut neigh_offsets: Vec<u32> = Vec::with_capacity(n + 1);
        neigh_offsets.push(0);
        for d in &degrees {
            let last = *neigh_offsets.last().unwrap();
            neigh_offsets.push(last + d);
        }
        let total = *neigh_offsets.last().unwrap() as usize;
        let mut neighbors: Vec<u32> = vec![u32::MAX; total];
        let mut cursors: Vec<u32> = neigh_offsets[..n].to_vec();
        for &(lo, hi) in &canon {
            let cu = cursors[lo as usize] as usize;
            neighbors[cu] = hi;
            cursors[lo as usize] += 1;
            let cv = cursors[hi as usize] as usize;
            neighbors[cv] = lo;
            cursors[hi as usize] += 1;
        }
        for v in 0..n {
            let lo = neigh_offsets[v] as usize;
            let hi = neigh_offsets[v + 1] as usize;
            neighbors[lo..hi].sort_unstable();
        }
        Ok(SpatialGraphRs {
            n_nodes: n,
            neigh_offsets,
            neighbors,
            colors: Vec::new(),
            color_levels: Vec::new(),
            edge_keys,
        })
    }

    #[inline]
    pub fn neighbors_of(&self, v: u32) -> &[u32] {
        let lo = self.neigh_offsets[v as usize] as usize;
        let hi = self.neigh_offsets[v as usize + 1] as usize;
        &self.neighbors[lo..hi]
    }

    #[inline]
    pub fn has_edge(&self, a: u32, b: u32) -> bool {
        self.edge_keys.contains(&pack_edge(a, b))
    }
}

/// Test helper: a graph from 0-based edge pairs and string labels, with levels
/// in sorted order.
#[cfg(test)]
pub fn graph_from_labels(n: usize, edges: &[(u32, u32)], labels: &[&str]) -> SpatialGraphRs {
    let mut levels: Vec<String> = labels.iter().map(|s| s.to_string()).collect();
    levels.sort();
    levels.dedup();
    let colors: Vec<u32> = labels
        .iter()
        .map(|l| levels.iter().position(|x| x == l).unwrap() as u32)
        .collect();
    let s: Vec<u32> = edges.iter().map(|e| e.0).collect();
    let t: Vec<u32> = edges.iter().map(|e| e.1).collect();
    SpatialGraphRs::build_coded(n, colors, levels, &s, &t).unwrap()
}
