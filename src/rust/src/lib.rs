use extendr_api::prelude::*;
use extendr_api::Result;

mod conditional;
mod enrich;
mod esu;
mod graph;
mod motifclass;
mod parquet_io;

use crate::enrich::{CondParams, EnrichOut, Null};
use crate::graph::SpatialGraphRs;

/// 1-based R indices to 0-based.
fn integers_to_u32(ints: &Integers) -> Vec<u32> {
    ints.iter().map(|i| (i.0 - 1) as u32).collect()
}

fn check_size(size: i32) -> Result<usize> {
    if (2..=4).contains(&size) {
        Ok(size as usize)
    } else {
        Err(Error::Other(format!("size must be 2, 3 or 4; got {}", size)))
    }
}

/// The one place a null is parsed from what R sends. `strata` is only
/// consulted for the stratified null; an `NA` stratum becomes `None`, and
/// such a node keeps its label.
#[allow(clippy::too_many_arguments)]
fn parse_null<'a>(
    null_kind: &str,
    strata: &'a [Option<u32>],
    cond_temp: f64,
    cond_chains: i32,
    cond_burnin: i32,
    cond_thin: i32,
) -> Result<Null<'a>> {
    match null_kind {
        "label" => Ok(Null::Label),
        "stratified" => {
            if strata.iter().all(|s| s.is_none()) {
                return Err(Error::Other(
                    "the stratified null needs strata, and at least one that is not NA".into(),
                ));
            }
            Ok(Null::Stratified(strata))
        }
        "conditional" => {
            if !(cond_temp > 0.0) {
                return Err(Error::Other("cond_temp must be positive".into()));
            }
            if cond_chains < 1 || cond_burnin < 0 || cond_thin < 1 {
                return Err(Error::Other(
                    "cond_chains and cond_thin must be at least 1, cond_burnin at least 0".into(),
                ));
            }
            Ok(Null::Conditional(CondParams {
                temp: cond_temp,
                chains: cond_chains as usize,
                burnin: cond_burnin as usize,
                thin: cond_thin as usize,
            }))
        }
        other => Err(Error::Other(format!(
            "unknown null '{}'; expected label, stratified or conditional",
            other
        ))),
    }
}

/// Strata codes from R: `NULL` gives an empty vector, `NA` gives `None`.
fn parse_strata(strata: Robj, n: usize) -> Result<Vec<Option<u32>>> {
    if strata.is_null() {
        return Ok(Vec::new());
    }
    let ints = Integers::try_from(strata)
        .map_err(|e| Error::Other(format!("strata: {:?}", e)))?;
    if ints.len() != n {
        return Err(Error::Other(format!(
            "strata length {} != n_nodes {}",
            ints.len(),
            n
        )));
    }
    Ok(ints
        .iter()
        .map(|i| if i.is_na() { None } else { Some(i.0 as u32) })
        .collect())
}

// The per-class sufficient statistics every enrichment entry point returns. R
// derives mean, sd, z, fold and p-values from them in one function.
fn enrichment_to_list(g: &SpatialGraphRs, r: &EnrichOut, size: i32, n_perm: i32) -> List {
    let k = size as usize;
    let nclass = r.observed.len();
    // colors flattened row-major, k per class; R reshapes to a matrix
    let mut colors_flat: Vec<Rstr> = Vec::with_capacity(nclass * k);
    let mut motif_id: Vec<String> = Vec::with_capacity(nclass);
    for (i, cc) in r.color_codes.iter().enumerate() {
        let names: Vec<&str> = cc
            .iter()
            .map(|&c| g.color_levels[c as usize].as_str())
            .collect();
        for nm in &names {
            colors_flat.push(Rstr::from(*nm));
        }
        motif_id.push(format!("size{}_{}_{}", k, r.topo_name[i], names.join("-")));
    }
    let cond: Robj = match &r.cond {
        None => ().into(),
        Some(d) => list!(
            dev = d.dev,
            accept = d.accept,
            moved = d.moved,
            moves_per_draw = d.moves_per_draw,
            pair_observed = d.pair_observed.clone(),
            pair_null_mean = d.pair_null_mean.clone()
        )
        .into(),
    };
    list!(
        motif_id = motif_id,
        topology = r.topo_name.clone(),
        color_flat = Strings::from_values(colors_flat),
        observed = r.observed.clone(),
        sum_null = r.sum_null.clone(),
        sumsq_dev = r.sumsq_dev.clone(),
        n_ge = r.n_ge.clone(),
        n_le = r.n_le.clone(),
        n_instances = r.n_instances as f64,
        n_perm = n_perm,
        k = size,
        n_edges = r.n_edges as f64,
        n_nodes = g.n_nodes as f64,
        cond = cond
    )
}

/// Internal FFI: enumerate motifs and test enrichment in one call, returning
/// only per-class statistics. Per-instance data never crosses into R.
///
/// Cell types arrive as 1-based integer codes plus a level table so that R owns
/// the level ordering; this avoids allocating one string per cell and keeps the
/// two backends from disagreeing under different locale collations.
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_motif_enrichment(
    n_nodes: i32,
    type_codes: Integers,
    type_levels: Vec<String>,
    edge_source: Integers,
    edge_target: Integers,
    size: i32,
    n_perm: i32,
    seed: i32,
    strata: Robj,
    anchored_on: Robj,
    null_kind: &str,
    cond_temp: f64,
    cond_chains: i32,
    cond_burnin: i32,
    cond_thin: i32,
) -> Result<List> {
    let n = n_nodes as usize;
    let k = check_size(size)?;
    if type_codes.len() != n {
        return Err(Error::Other(format!(
            "type_codes length {} != n_nodes {}",
            type_codes.len(),
            n
        )));
    }
    let colors = integers_to_u32(&type_codes);
    let src = integers_to_u32(&edge_source);
    let tgt = integers_to_u32(&edge_target);
    let g = SpatialGraphRs::build_coded(n, colors, type_levels, &src, &tgt)
        .map_err(Error::Other)?;

    let strata_vec = parse_strata(strata, n)?;
    let anchors: Option<Vec<u32>> = if anchored_on.is_null() {
        None
    } else {
        let ints = Integers::try_from(anchored_on)
            .map_err(|e| Error::Other(format!("anchored_on: {:?}", e)))?;
        Some(integers_to_u32(&ints))
    };
    let null = parse_null(null_kind, &strata_vec, cond_temp, cond_chains, cond_burnin, cond_thin)?;

    let r = crate::enrich::run_enrichment(&g, k, n_perm as usize, seed as u64, anchors.as_deref(), null)
        .map_err(Error::Other)?;
    Ok(enrichment_to_list(&g, &r, size, n_perm))
}

/// Internal FFI: vertices of instances belonging to named motif classes, at
/// most `max_per_class` of each (0 for no cap), sampled uniformly.
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_motif_instances(
    n_nodes: i32,
    type_codes: Integers,
    type_levels: Vec<String>,
    edge_source: Integers,
    edge_target: Integers,
    size: i32,
    motif_ids: Vec<String>,
    max_per_class: i32,
    seed: i32,
) -> Result<List> {
    let k = check_size(size)?;
    let colors = integers_to_u32(&type_codes);
    let src = integers_to_u32(&edge_source);
    let tgt = integers_to_u32(&edge_target);
    let g = SpatialGraphRs::build_coded(n_nodes as usize, colors, type_levels, &src, &tgt)
        .map_err(Error::Other)?;
    let cap = if max_per_class <= 0 { usize::MAX } else { max_per_class as usize };
    let r = crate::enrich::collect_instances(&g, k, &motif_ids, cap, seed as u64);
    Ok(list!(
        verts = r.verts,
        which = r.which.iter().map(|w| *w as i32 + 1).collect::<Vec<i32>>(),
        totals = r.totals,
        k = size
    ))
}

/// Internal FFI: motif enrichment over an Arrow stream of edges.
///
/// The stream producer -- {GiottoDisk}'s
/// `storeRead(<parquetEdgeStore>, output = "arrowstream")`, or anything else
/// that speaks Arrow -- has already applied whatever narrowing it owes, so a
/// pending subset is honoured without this package knowing what a store is.
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_motif_enrichment_stream(
    stream_addr: f64,
    int_ids: Integers,
    type_codes: Integers,
    type_levels: Vec<String>,
    size: i32,
    n_perm: i32,
    seed: i32,
    null_kind: &str,
    cond_temp: f64,
    cond_chains: i32,
    cond_burnin: i32,
    cond_thin: i32,
) -> Result<List> {
    let k = check_size(size)?;
    if type_codes.len() != int_ids.len() {
        return Err(Error::Other(format!(
            "type_codes length {} != int_ids length {}",
            type_codes.len(),
            int_ids.len()
        )));
    }
    let colors = integers_to_u32(&type_codes);
    // raw ids, not 1-based R positions: `integers_to_u32` is for the latter
    let ints: Vec<u32> = int_ids.iter().map(|i| i.0 as u32).collect();
    let g = parquet_io::graph_from_edge_stream(stream_addr as usize, ints, colors, type_levels)
        .map_err(Error::Other)?;
    let null = parse_null(null_kind, &[], cond_temp, cond_chains, cond_burnin, cond_thin)?;
    let r = crate::enrich::run_enrichment(&g, k, n_perm as usize, seed as u64, None, null)
        .map_err(Error::Other)?;
    Ok(enrichment_to_list(&g, &r, size, n_perm))
}

/// Internal FFI: motif enrichment read straight from a GiottoDisk
/// `parquetEdgeStore`, without materializing the graph in R.
///
/// @keywords internal
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_motif_enrichment_edge_store(
    nodes_path: String,
    edges_path: String,
    type_codes: Integers,
    type_levels: Vec<String>,
    size: i32,
    n_perm: i32,
    seed: i32,
    null_kind: &str,
    cond_temp: f64,
    cond_chains: i32,
    cond_burnin: i32,
    cond_thin: i32,
) -> Result<List> {
    let k = check_size(size)?;
    let colors = integers_to_u32(&type_codes);
    let g = parquet_io::graph_from_edge_store(&nodes_path, &edges_path, colors, type_levels)
        .map_err(Error::Other)?;
    let null = parse_null(null_kind, &[], cond_temp, cond_chains, cond_burnin, cond_thin)?;
    let r = crate::enrich::run_enrichment(&g, k, n_perm as usize, seed as u64, None, null)
        .map_err(Error::Other)?;
    Ok(enrichment_to_list(&g, &r, size, n_perm))
}

/// Internal FFI: largest number of cell types supported at a motif size.
///
/// @keywords internal
#[extendr]
fn rs_max_cell_types(size: i32) -> Result<i32> {
    Ok(crate::enrich::max_cell_types(check_size(size)?) as i32)
}

/// Internal FFI: node ids and int codes from a `parquetEdgeStore` sidecar.
///
/// @keywords internal
#[extendr]
fn rs_edge_store_nodes(nodes_path: String) -> Result<List> {
    let (ids, ints) = parquet_io::nodes_from_edge_store(&nodes_path)
        .map_err(Error::Other)?;
    Ok(list!(
        node_id = ids,
        int_id = ints.iter().map(|v| *v as i32).collect::<Vec<i32>>()
    ))
}

extendr_module! {
    mod smotifrs;
    fn rs_motif_enrichment;
    fn rs_motif_instances;
    fn rs_motif_enrichment_edge_store;
    fn rs_motif_enrichment_stream;
    fn rs_max_cell_types;
    fn rs_edge_store_nodes;
}
