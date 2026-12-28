/*
 * Copyright (c) 2020-2024 COMBINE-lab.
 *
 * This file is part of alevin-fry
 * (see https://www.github.com/COMBINE-lab/alevin-fry).
 *
 * License: 3-clause BSD, see https://opensource.org/licenses/BSD-3-Clause
 */

#[allow(unused_imports)]
use ahash::{AHasher, RandomState};
use arrayvec::ArrayVec;
use smallvec::SmallVec;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet, VecDeque};
use std::io;
use std::io::Write;

use petgraph::prelude::*;
use petgraph::unionfind::*;
use petgraph::visit::NodeIndexable;

use libradicl::chunk;
use libradicl::record::{
    CollatableMappedRecord, ConvertiblePrimitiveInteger, KnownSize, MappedRecord, RecordContext,
    UmiTaggedRecord,
};

use slog::{crit, info, warn};

use crate::em::SparseCellCounts;
use crate::eq_class::{EqMap, EqMapType};
use crate::molecules::CellMolecules;
use crate::quant::SplicedAmbiguityModel;
use crate::utils::{self as afutils, EqClassPayload};

type CcMap = HashMap<u32, Vec<u32>, ahash::RandomState>;

#[derive(Debug, PartialEq, Eq)]
pub enum PugEdgeType {
    NoEdge,
    BiDirected,
    XToY,
    YToX,
}

#[derive(Debug)]
pub struct PugResolutionStatistics {
    pub used_alternative_strategy: bool,
    pub total_mccs: u64,
    pub ambiguous_mccs: u64,
    pub trivial_mccs: u64,
}

/// Direction of the edge between two UMIs one edit apart, from their read
/// counts: from x to y when x has at least twice y's reads (y is then likely a
/// sequencing error of x), the reverse symmetrically, and both ways otherwise.
///
/// For counts >= 1, which every observed UMI has, `x >= 2y` is exactly the
/// historical `x > 2y - 1`. Widening to u64 means neither side can overflow
/// (`2y` for y > 2^31) or underflow (`2y - 1` for y = 0).
#[inline(always)]
fn one_edit_edge_direction(x_count: u32, y_count: u32) -> PugEdgeType {
    let (cx, cy) = (x_count as u64, y_count as u64);
    if cx >= 2 * cy {
        PugEdgeType::XToY
    } else if cy >= 2 * cx {
        PugEdgeType::YToX
    } else {
        PugEdgeType::BiDirected
    }
}

/// Extracts the parsimonious UMI graphs (PUGs) from the
/// equivalence class map for a given cell.
/// The returned graph is a directed graph (potentially with
/// bidirected edges) where each node consists of an (equivalence
/// class, UMI ID) pair.  Note, crucially, that the UMI ID is simply
/// the rank of the UMI in the list of all distinct UMIs for this
#[inline(always)]
fn add_pug_edge(
    graph: &mut DiGraphMap<(u32, u32), ()>,
    u_node: (u32, u32),
    v_node: (u32, u32),
    et: PugEdgeType,
    bidirected: &mut u64,
    unidirected: &mut u64,
) {
    match et {
        PugEdgeType::BiDirected => {
            graph.add_edge(u_node, v_node, ());
            graph.add_edge(v_node, u_node, ());
            *bidirected += 1;
        }
        PugEdgeType::XToY => {
            graph.add_edge(u_node, v_node, ());
            *unidirected += 1;
        }
        PugEdgeType::YToX => {
            graph.add_edge(v_node, u_node, ());
            *unidirected += 1;
        }
        PugEdgeType::NoEdge => {}
    }
}

#[inline(always)]
fn split_half_mix(mut x: u64) -> u64 {
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x = x.wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

/// Flat linked-bucket split-half index for exact Hamming-1 (and Hamming-0) UMI
/// neighbor queries (adapted from VERNIER `v0.9.11` `ParentIncidence`).
///
/// Any two `L`-base 2-bit-packed UMIs at Hamming distance 1 must match
/// identically in either their low `floor(L/2)` bases or their high
/// `ceil(L/2)` bases (and never both). Indexing each UMI under those 2 half
/// keys in disjoint half-tables (`[0..half_cap)` for low-half,
/// `[half_cap..2*half_cap)` for high-half) replaces `3 * L` HashMap probes
/// (`36` for 12-bp UMIs) with 2 flat bucket scans and exact 2-bit popcount
/// verification.
struct SplitHalfUmiIndex {
    half_bits: u32,
    low_mask: u64,
    half_cap: usize,
    slot_mask: usize,
    head: Vec<u32>,
    /// Linked list nodes `(next_node_idx, payload_idx)`.
    nodes: Vec<(u32, u32)>,
}

impl SplitHalfUmiIndex {
    const NIL: u32 = u32::MAX;

    fn build(umis: &[(u64, u32)], probe_len: usize) -> Self {
        let half_bits = ((probe_len / 2) * 2) as u32;
        let low_mask = (1u64 << half_bits) - 1;
        let n = umis.len();
        let half_cap = n.next_power_of_two().max(32);
        let slot_mask = half_cap - 1;
        let mut head = vec![Self::NIL; 2 * half_cap];
        let mut nodes = Vec::with_capacity(2 * n);
        for (i, &(u, _)) in umis.iter().enumerate() {
            let s_lo = (split_half_mix(u & low_mask) as usize) & slot_mask;
            let n_lo = nodes.len() as u32;
            nodes.push((head[s_lo], i as u32));
            head[s_lo] = n_lo;

            let s_hi = half_cap | ((split_half_mix(u >> half_bits) as usize) & slot_mask);
            let n_hi = nodes.len() as u32;
            nodes.push((head[s_hi], i as u32));
            head[s_hi] = n_hi;
        }
        Self {
            half_bits,
            low_mask,
            half_cap,
            slot_mask,
            head,
            nodes,
        }
    }

    #[inline(always)]
    fn slots(&self, u: u64) -> (usize, usize) {
        (
            (split_half_mix(u & self.low_mask) as usize) & self.slot_mask,
            self.half_cap | ((split_half_mix(u >> self.half_bits) as usize) & self.slot_mask),
        )
    }

    #[inline(always)]
    fn for_each_in_slot(&self, slot: usize, mut f: impl FnMut(u32)) {
        let mut cur = self.head[slot];
        while cur != Self::NIL {
            let (next, payload) = self.nodes[cur as usize];
            f(payload);
            cur = next;
        }
    }
}

type UmiIndexMap = HashMap<u64, u32, ahash::RandomState>;
type LazyUmiIndexCache = HashMap<u32, Option<UmiIndexMap>, ahash::RandomState>;
type LazySplitUmiCache = HashMap<u32, SplitHalfUmiIndex, ahash::RandomState>;

/// Minimum active UMI width (in bases) for split-half 2-probe indexing.
/// Below 8 bases (<= 3-bp half-word, <= 64 buckets), buckets can crowd on
/// highly expressed genes, so short UMIs retain the `3L` HashMap path.
const MIN_SPLIT_HALF_UMI_LEN: usize = 8;
/// Crossover EC size above which split-half 2-probe indexing beats pairwise scans.
const SPLIT_HALF_EC_THRESH: usize = 32;

/// Lazily build and cache a `umi -> index` hash map for `eqid`.
///
/// Returns `None` if `umis` contains duplicate UMIs (which cannot occur for
/// `EqMap`s constructed by `init_from_chunk*`, but keeps the caller 100% sound
/// on synthetic inputs by falling back to brute-force comparison).
fn get_or_build_umi_map<'a>(
    ec_maps: &'a mut LazyUmiIndexCache,
    eqid: u32,
    umis: &[(u64, u32)],
) -> Option<&'a UmiIndexMap> {
    ec_maps
        .entry(eqid)
        .or_insert_with(|| {
            let mut map = HashMap::with_capacity_and_hasher(
                umis.len(),
                ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64),
            );
            for (i, &(u, _)) in umis.iter().enumerate() {
                if map.insert(u, i as u32).is_some() {
                    return None;
                }
            }
            Some(map)
        })
        .as_ref()
}

/// equivalence class.  There is a directed edge between any pair of
/// vertices whose set of transcripts overlap and whose UMIs are within
/// a Hamming distance of 1 of each other.  If one node has more than
/// twice the frequency of the other, the edge is directed from the
/// more frequent to the less freuqent node.  Otherwise, edges are
/// added in both directions.
pub fn extract_graph(
    eqmap: &EqMap,
    pug_exact_umi: bool, // true if only identical UMIs induce an edge
    log: &slog::Logger,
) -> petgraph::graphmap::GraphMap<(u32, u32), (), petgraph::Directed> {
    let verbose = false;
    let mut one_edit = 0u64;
    let mut zero_edit = 0u64;

    // given 2 pairs (UMI, count), determine if an edge exists
    // between them, and if so, what type.
    let has_edge =
        |x: &(u64, u32), y: &(u64, u32), zero_edit: &mut u64, one_edit: &mut u64| -> PugEdgeType {
            let hdist = if pug_exact_umi {
                if x.0 == y.0 { 0 } else { usize::MAX }
            } else {
                afutils::count_diff_2_bit_packed(x.0, y.0)
            };

            if hdist == 0 {
                *zero_edit += 1;
                return PugEdgeType::BiDirected;
            }

            if hdist < 2 {
                *one_edit += 1;
                return one_edit_edge_direction(x.1, y.1);
            }
            PugEdgeType::NoEdge
        };

    let mut _bidirected = 0u64;
    let mut _unidirected = 0u64;

    let mut graph = DiGraphMap::<(u32, u32), ()>::new();
    let num_eqs = eqmap.num_eq_classes();
    let mut hset = vec![0u8; num_eqs];
    let mut idxvec: SmallVec<[u32; 128]> = SmallVec::new();

    // Insert all nodes up front and track the maximum EC size. Only compute
    // the tight active UMI bit-width if any EC is large enough to benefit from
    // O(3L) hash probing, so typical cells allocate zero hash-cache memory.
    let mut max_ec_len: usize = 0;
    for eqid in 0..num_eqs {
        let u1 = &eqmap.eqc_info[eqid].umis;
        max_ec_len = max_ec_len.max(u1.len());
        for xi in 0..u1.len() {
            graph.add_node((eqid as u32, xi as u32));
        }
    }
    let probe_len: usize = if !pug_exact_umi && max_ec_len > SPLIT_HALF_EC_THRESH {
        let mut umi_or = 0u64;
        for eq in &eqmap.eqc_info {
            for &(umi, _) in &eq.umis {
                umi_or |= umi;
            }
        }
        if umi_or == 0 {
            0
        } else {
            ((64 - umi_or.leading_zeros()) as usize).div_ceil(2)
        }
    } else {
        0
    };
    let use_split_half = !pug_exact_umi && probe_len >= MIN_SPLIT_HALF_UMI_LEN;
    // Crossover above which indexed probing beats brute-force popcount scans.
    let hash_thresh: usize = if use_split_half {
        SPLIT_HALF_EC_THRESH
    } else {
        (18 * probe_len).max(128)
    };
    let can_hash = if pug_exact_umi {
        max_ec_len > 8
    } else {
        max_ec_len > hash_thresh
    };
    // Zero-allocation sparse caches (allocated only if an EC triggers indexing).
    let mut ec_maps: LazyUmiIndexCache =
        HashMap::with_hasher(ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64));
    let mut ec_splits: LazySplitUmiCache =
        HashMap::with_hasher(ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64));

    // for every equivalence class in this cell
    for eqid in 0..num_eqs {
        if verbose && eqid % 1000 == 0 {
            print!("\rprocessed {:?} eq classes", eqid);
            io::stdout().flush().expect("Could not flush stdout");
        }

        // get the info Vec<(UMI, frequency)>
        let eq = &eqmap.eqc_info[eqid];
        let u1 = &eq.umis;

        // Within-EC edges.
        if pug_exact_umi {
            // In `EqMap` built from chunks, UMIs within an EC are deduplicated,
            // so a unique hash map implies zero within-EC exact-match edges.
            let handled = if u1.len() > 16 {
                get_or_build_umi_map(&mut ec_maps, eqid as u32, u1).is_some()
            } else {
                false
            };
            if !handled {
                for (xi, x) in u1.iter().enumerate() {
                    for (xi2, x2) in u1.iter().enumerate().skip(xi + 1) {
                        let et = has_edge(x, x2, &mut zero_edit, &mut one_edit);
                        add_pug_edge(
                            &mut graph,
                            (eqid as u32, xi as u32),
                            (eqid as u32, xi2 as u32),
                            et,
                            &mut _bidirected,
                            &mut _unidirected,
                        );
                    }
                }
            }
        } else if use_split_half && u1.len() > hash_thresh {
            let split_idx = ec_splits
                .entry(eqid as u32)
                .or_insert_with(|| SplitHalfUmiIndex::build(u1, probe_len));
            for (xi, &(umi, cnt)) in u1.iter().enumerate() {
                let (s_lo, s_hi) = split_idx.slots(umi);
                split_idx.for_each_in_slot(s_lo, |xi2| {
                    if (xi2 as usize) > xi {
                        let (u2_val, cnt2) = u1[xi2 as usize];
                        if u2_val == umi {
                            zero_edit += 1;
                            add_pug_edge(
                                &mut graph,
                                (eqid as u32, xi as u32),
                                (eqid as u32, xi2),
                                PugEdgeType::BiDirected,
                                &mut _bidirected,
                                &mut _unidirected,
                            );
                        } else if afutils::count_diff_2_bit_packed(umi, u2_val) == 1 {
                            one_edit += 1;
                            let et = one_edit_edge_direction(cnt, cnt2);
                            add_pug_edge(
                                &mut graph,
                                (eqid as u32, xi as u32),
                                (eqid as u32, xi2),
                                et,
                                &mut _bidirected,
                                &mut _unidirected,
                            );
                        }
                    }
                });
                split_idx.for_each_in_slot(s_hi, |xi2| {
                    if (xi2 as usize) > xi {
                        let (u2_val, cnt2) = u1[xi2 as usize];
                        if u2_val != umi && afutils::count_diff_2_bit_packed(umi, u2_val) == 1 {
                            one_edit += 1;
                            let et = one_edit_edge_direction(cnt, cnt2);
                            add_pug_edge(
                                &mut graph,
                                (eqid as u32, xi as u32),
                                (eqid as u32, xi2),
                                et,
                                &mut _bidirected,
                                &mut _unidirected,
                            );
                        }
                    }
                });
            }
        } else if u1.len() > hash_thresh
            && let Some(map) = get_or_build_umi_map(&mut ec_maps, eqid as u32, u1)
        {
            for (xi, &(umi, cnt)) in u1.iter().enumerate() {
                for pos in 0..probe_len {
                    let shift = 2 * pos;
                    for x in 1u64..=3 {
                        let neigh = umi ^ (x << shift);
                        if let Some(&xi2) = map.get(&neigh)
                            && (xi2 as usize) > xi
                        {
                            one_edit += 1;
                            let et = one_edit_edge_direction(cnt, u1[xi2 as usize].1);
                            add_pug_edge(
                                &mut graph,
                                (eqid as u32, xi as u32),
                                (eqid as u32, xi2),
                                et,
                                &mut _bidirected,
                                &mut _unidirected,
                            );
                        }
                    }
                }
            }
        } else {
            for (xi, x) in u1.iter().enumerate() {
                for (xi2, x2) in u1.iter().enumerate().skip(xi + 1) {
                    let et = has_edge(x, x2, &mut zero_edit, &mut one_edit);
                    add_pug_edge(
                        &mut graph,
                        (eqid as u32, xi as u32),
                        (eqid as u32, xi2 as u32),
                        et,
                        &mut _bidirected,
                        &mut _unidirected,
                    );
                }
            }
        }

        for i in &idxvec {
            hset[*i as usize] = 0u8;
        }
        let stf = idxvec.len() > 128;
        idxvec.clear();
        if stf {
            idxvec.shrink_to_fit();
        }

        // for every reference id in this eq class
        for r in eqmap.refs_for_eqc(eqid as u32) {
            // find the equivalence classes sharing this reference
            for eq2id in eqmap.eq_classes_containing(*r).iter() {
                // if eq2id <= eqid, then we already observed the relevant edges
                // when we process eq2id
                if (*eq2id as usize) <= eqid {
                    continue;
                }
                // otherwise, if we have already processed this other equivalence
                // class because it shares _another_ reference (apart from r) with
                // the current equivalence class, then skip it.
                if hset[*eq2id as usize] > 0 {
                    continue;
                }

                // recall that we processed this eq class as a neighbor of eqid
                hset[*eq2id as usize] = 1;
                idxvec.push(*eq2id);
                let eq2 = &eqmap.eqc_info[*eq2id as usize];

                // compare all the umis between eqid and eq2id
                let u2 = &eq2.umis;
                if u1.is_empty() || u2.is_empty() {
                    continue;
                }

                let use_hash = can_hash
                    && if pug_exact_umi {
                        u1.len().saturating_mul(u2.len()) > 64
                    } else {
                        u1.len().max(u2.len()) > hash_thresh
                    };

                let mut handled_by_hash = false;
                if use_hash {
                    let (small_eq, small_u, big_eq, big_u, swapped) = if u1.len() <= u2.len() {
                        (eqid as u32, u1, *eq2id, u2, false)
                    } else {
                        (*eq2id, u2, eqid as u32, u1, true)
                    };
                    if use_split_half {
                        handled_by_hash = true;
                        let big_split = ec_splits
                            .entry(big_eq)
                            .or_insert_with(|| SplitHalfUmiIndex::build(big_u, probe_len));
                        for (si, &(umi, scnt)) in small_u.iter().enumerate() {
                            let (s_lo, s_hi) = big_split.slots(umi);
                            big_split.for_each_in_slot(s_lo, |bi| {
                                let (bumi, bcnt) = big_u[bi as usize];
                                if bumi == umi {
                                    zero_edit += 1;
                                    add_pug_edge(
                                        &mut graph,
                                        (small_eq, si as u32),
                                        (big_eq, bi),
                                        PugEdgeType::BiDirected,
                                        &mut _bidirected,
                                        &mut _unidirected,
                                    );
                                } else if afutils::count_diff_2_bit_packed(umi, bumi) == 1 {
                                    one_edit += 1;
                                    let (u_node, v_node, et) = if !swapped {
                                        (
                                            (small_eq, si as u32),
                                            (big_eq, bi),
                                            one_edit_edge_direction(scnt, bcnt),
                                        )
                                    } else {
                                        (
                                            (big_eq, bi),
                                            (small_eq, si as u32),
                                            one_edit_edge_direction(bcnt, scnt),
                                        )
                                    };
                                    add_pug_edge(
                                        &mut graph,
                                        u_node,
                                        v_node,
                                        et,
                                        &mut _bidirected,
                                        &mut _unidirected,
                                    );
                                }
                            });
                            big_split.for_each_in_slot(s_hi, |bi| {
                                let (bumi, bcnt) = big_u[bi as usize];
                                if bumi != umi && afutils::count_diff_2_bit_packed(umi, bumi) == 1 {
                                    one_edit += 1;
                                    let (u_node, v_node, et) = if !swapped {
                                        (
                                            (small_eq, si as u32),
                                            (big_eq, bi),
                                            one_edit_edge_direction(scnt, bcnt),
                                        )
                                    } else {
                                        (
                                            (big_eq, bi),
                                            (small_eq, si as u32),
                                            one_edit_edge_direction(bcnt, scnt),
                                        )
                                    };
                                    add_pug_edge(
                                        &mut graph,
                                        u_node,
                                        v_node,
                                        et,
                                        &mut _bidirected,
                                        &mut _unidirected,
                                    );
                                }
                            });
                        }
                    } else if let Some(big_map) = get_or_build_umi_map(&mut ec_maps, big_eq, big_u)
                    {
                        handled_by_hash = true;
                        for (si, &(umi, scnt)) in small_u.iter().enumerate() {
                            // 0-edit exact match
                            if let Some(&bi) = big_map.get(&umi) {
                                zero_edit += 1;
                                add_pug_edge(
                                    &mut graph,
                                    (small_eq, si as u32),
                                    (big_eq, bi),
                                    PugEdgeType::BiDirected,
                                    &mut _bidirected,
                                    &mut _unidirected,
                                );
                            }
                            if !pug_exact_umi {
                                for pos in 0..probe_len {
                                    let shift = 2 * pos;
                                    for x in 1u64..=3 {
                                        let neigh = umi ^ (x << shift);
                                        if let Some(&bi) = big_map.get(&neigh) {
                                            one_edit += 1;
                                            let bcnt = big_u[bi as usize].1;
                                            let (u_node, v_node, et) = if !swapped {
                                                (
                                                    (small_eq, si as u32),
                                                    (big_eq, bi),
                                                    one_edit_edge_direction(scnt, bcnt),
                                                )
                                            } else {
                                                (
                                                    (big_eq, bi),
                                                    (small_eq, si as u32),
                                                    one_edit_edge_direction(bcnt, scnt),
                                                )
                                            };
                                            add_pug_edge(
                                                &mut graph,
                                                u_node,
                                                v_node,
                                                et,
                                                &mut _bidirected,
                                                &mut _unidirected,
                                            );
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                if !handled_by_hash {
                    for (xi, x) in u1.iter().enumerate() {
                        for (yi, y) in u2.iter().enumerate() {
                            let et = has_edge(x, y, &mut zero_edit, &mut one_edit);
                            add_pug_edge(
                                &mut graph,
                                (eqid as u32, xi as u32),
                                (*eq2id, yi as u32),
                                et,
                                &mut _bidirected,
                                &mut _unidirected,
                            );
                        }
                    }
                }
            }
        }
    }

    if verbose {
        info!(
            log,
            "\n\nsize of graph ({:?}, {:?})\n\n",
            graph.node_count(),
            graph.edge_count()
        );
        let total_edits = (one_edit + zero_edit) as f64;
        info!(log, "\n\n\n{}\n\n\n", one_edit as f64 / total_edits);
    }

    graph
}

/// Extract the weakly connected components from the directed graph
/// G.  Interestingly, `petgraph` has a builtin algorithm for returning
/// the strongly-connected components of a digraph, and they have an
/// algorithm for returning the _number_ of connected components of an
/// undirected graph, but no algorithm for returning the actual
/// connected components.  So, we build our own using their union
/// find data structure.  This returns a HashMap, mapping each
/// connected component id (a u32) to the corresponding list of vertex
/// ids (also u32s) contained in the connected component.
pub fn weakly_connected_components<G>(g: G) -> CcMap
where
    G: petgraph::visit::NodeCompactIndexable + petgraph::visit::IntoEdgeReferences,
{
    let mut vertex_sets = UnionFind::new(g.node_bound());
    for edge in g.edge_references() {
        let (a, b) = (edge.source(), edge.target());

        // union the two vertices of the edge
        vertex_sets.union(g.to_index(a), g.to_index(b));
    }
    let labels = vertex_sets.into_labeling();
    fn get_map() -> CcMap {
        let s = ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64);
        HashMap::with_hasher(s)
    }

    let mut components = get_map();
    for (i, v) in labels.iter().enumerate() {
        let ve = components.entry(*v as u32).or_default();
        ve.push(i as u32);
    }
    components
}

/// Find the largest monochromatic spanning arboresence
/// in the graph `g` starting at vertex `v`.  The arboresence
/// is monochromatic if every vertex can be "covered" by a single
/// transcript (i.e. there exists a transcript that appears in the
/// equivalence class labels of all vertices in the arboresence).
fn collapse_vertices(
    v: u32,
    uncovered_vertices: &HashSet<u32, ahash::RandomState>, // the set of vertices already covered
    g: &petgraph::graphmap::GraphMap<(u32, u32), (), petgraph::Directed>,
    eqmap: &EqMap,
    hasher_state: &ahash::RandomState,
) -> (Vec<u32>, u32) {
    // get a new set to hold vertices
    type VertexSet = HashSet<u32, ahash::RandomState>;
    let get_set =
        |cap: u32| VertexSet::with_capacity_and_hasher(cap as usize, hasher_state.clone());

    // will hold the nodes in the largest arboresence found
    let mut largest_mcc: Vec<u32> = Vec::new();
    let mut chosen_txp = 0u32;
    let vert = g.from_index(v as usize);

    //unsafe {

    let nvert = g.node_count();

    // for every transcript in the equivalence class
    // label of the vertex
    for txp in eqmap.refs_for_eqc(vert.0).iter() {
        // start a bfs from this vertex
        let mut bfs_list = VecDeque::new();
        bfs_list.push_back(v);

        // the set to remember the nodes we've already
        // visited
        let mut visited_set = get_set(nvert as u32);
        visited_set.insert(v);

        // will hold the current arboresence we
        // are constructing
        let mut current_mcc = Vec::new();

        // get the next vertex in the BFS
        while let Some(cv) = bfs_list.pop_front() {
            // add it to the arboresence
            current_mcc.push(cv);

            // for all of the neighboring vertices that we can
            // reach (those with outgoing, or bidirected edges)
            for nv in g.neighbors_directed(g.from_index(cv as usize), Outgoing) {
                let n = g.to_index(nv) as u32;

                // check if we should add this vertex or not:
                // uncovered_vertices contains the the current set of
                // *uncovered* vertices in this component (i.e. those
                // that we still need to explain by some molecule).
                // so, if n is *not* in uncovered_vertices, then it is not in the
                // uncovered set, and so it has already been
                // explained / covered.
                //
                // if n hasn't been covered yet, then
                // check if we've seen n in this traversal
                // yet. The `insert()` method returns true
                // if the set didn't have the element, false
                // otherwise.
                if !uncovered_vertices.contains(&n) || !visited_set.insert(n) {
                    continue;
                }

                // get the set of transcripts present in the
                // label of the current node.
                let n_labels = eqmap.refs_for_eqc(nv.0);
                if let Ok(_n) = n_labels.binary_search(txp) {
                    bfs_list.push_back(n);
                }
            }
        }

        // if this arboresence is the largest we've yet
        // seen, then record it
        if largest_mcc.len() < current_mcc.len() {
            largest_mcc = current_mcc;
            chosen_txp = *txp;
        }
    }
    //}// unsafe

    (largest_mcc, chosen_txp)
}

/// Find the largest monochromatic spanning arboresence
/// in the graph `g` starting at vertex `v`.  The arboresence
/// is monochromatic if every vertex can be "covered" by a single
/// transcript (i.e. there exists a transcript that appears in the
/// equivalence class labels of all vertices in the arboresence).
fn collapse_vertices_weighted(
    v: u32,
    uncovered_vertices: &HashSet<u32, ahash::RandomState>, // the set of vertices already covered
    g: &petgraph::graphmap::GraphMap<(u32, u32), (), petgraph::Directed>,
    eqmap: &EqMap,
    hasher_state: &ahash::RandomState,
) -> (Vec<u32>, u32, f64, Vec<(u32, f64)>) {
    // get a new set to hold vertices
    type VertexSet = HashSet<u32, ahash::RandomState>;
    let get_set =
        |cap: u32| VertexSet::with_capacity_and_hasher(cap as usize, hasher_state.clone());

    // will hold the nodes in the largest arboresence found
    let mut highest_prob_mcc: Vec<u32> = Vec::new();
    let mut highest_prob: f64 = 0.0;
    let mut eq_txps_prob: Vec<(u32, f64)> = Vec::new();
    let mut chosen_txp = 0u32;
    let vert = g.from_index(v as usize);

    //unsafe {

    let nvert = g.node_count();

    // for every transcript in the equivalence class
    for (tx_index, txp) in eqmap.refs_for_eqc(vert.0).iter().enumerate() {
        // start a bfs from this vertex
        let mut bfs_list = VecDeque::new();
        bfs_list.push_back(v);

        // the set to remember the nodes we've already
        // visited
        let mut visited_set = get_set(nvert as u32);
        visited_set.insert(v);

        // will hold the current arboresence we
        // are constructing
        let mut current_mcc = Vec::new();
        let mut current_prob = Vec::new();

        //obtain the average probabilities for this UMI
        let prob_vec = eqmap
            .probs_for_eq_umi_tx(vert.0, vert.1, tx_index)
            .expect("eq and umi should be valid");
        let avg_prob = prob_vec.iter().sum::<f64>() / prob_vec.len() as f64;
        current_prob.push(avg_prob);

        // get the next vertex in the BFS
        while let Some(cv) = bfs_list.pop_front() {
            // add it to the arboresence
            current_mcc.push(cv);

            // for all of the neighboring vertices that we can
            // reach (those with outgoing, or bidirected edges)
            for nv in g.neighbors_directed(g.from_index(cv as usize), Outgoing) {
                let n = g.to_index(nv) as u32;

                // check if we should add this vertex or not:
                // uncovered_vertices contains the the current set of
                // *uncovered* vertices in this component (i.e. those
                // that we still need to explain by some molecule).
                // so, if n is *not* in uncovered_vertices, then it is not in the
                // uncovered set, and so it has already been
                // explained / covered.
                //
                // if n hasn't been covered yet, then
                // check if we've seen n in this traversal
                // yet. The `insert()` method returns true
                // if the set didn't have the element, false
                // otherwise.
                if !uncovered_vertices.contains(&n) || !visited_set.insert(n) {
                    continue;
                }

                // get the set of transcripts present in the
                // label of the current node.
                let n_labels = eqmap.refs_for_eqc(nv.0);
                if let Ok(_n) = n_labels.binary_search(txp) {
                    bfs_list.push_back(n);

                    //obtain the average probabilities for this UMI
                    let prob_vec = eqmap
                        .probs_for_eq_umi_tx(nv.0, nv.1, tx_index)
                        .expect("eq and umi should be valid");
                    let avg_prob = prob_vec.iter().sum::<f64>() / prob_vec.len() as f64;
                    current_prob.push(avg_prob);
                }
            }
        }

        //compute the average probabilities of the current prob
        let average_current_prob = current_prob.iter().sum::<f64>() / current_prob.len() as f64;
        // if this arboresence is the largest we've yet
        // seen, then record it
        if highest_prob < average_current_prob {
            highest_prob_mcc = current_mcc;
            chosen_txp = *txp;
            highest_prob = average_current_prob;
        }

        eq_txps_prob.push((*txp, average_current_prob));
    }
    //}// unsafe

    (highest_prob_mcc, chosen_txp, highest_prob, eq_txps_prob)
}

#[inline]
fn resolve_num_molecules_crlike_from_vec_prefer_ambig<P: EqClassPayload>(
    umi_gene_count_vec: &mut [(u64, u32, u32)],
    gene_eqclass_hash: &mut HashMap<Vec<u32>, P, ahash::RandomState>,
    mut mols: Option<&mut CellMolecules>,
) {
    // A cell whose every (UMI, gene) key was dropped (all low-support) has nothing to resolve.
    if umi_gene_count_vec.is_empty() {
        return;
    }
    // sort the triplets
    // first on umi
    // then on gene_id
    // then on count
    umi_gene_count_vec.sort_unstable();

    // hold the current umi and gene we are examining
    let mut curr_umi = umi_gene_count_vec.first().expect("cell with no UMIs").0;
    let first_gn = umi_gene_count_vec.first().expect("cell with no UMIs").1;
    // The capacity of curr_gn is 2 as it will be used to hold the
    // the spliced id of a gene, the unspliced id of a gene, or both
    let mut curr_gn = ArrayVec::<u32, 2>::new();
    curr_gn.push(first_gn);

    // hold the gene id having the max count for this umi
    // and the maximum count value itself
    let mut max_count = 0u32;
    // to aggregate the count should a (umi, gene) pair appear
    // more than once
    let mut count_aggr = 0u32;
    // the vector will hold the equivalent set of best genes
    let mut best_genes = Vec::<u32>::with_capacity(16);

    // look over all sorted triplets
    for (cidx, &(umi, gn, ct)) in umi_gene_count_vec.iter().enumerate() {
        // if this umi is different than
        // the one we are processing
        // then decide what action to take
        // on the previous umi
        if umi != curr_umi {
            // update the count of the equivalence class of genes
            // that gets this UMI

            gene_eqclass_hash
                .entry(best_genes.clone())
                .or_insert(P::new(best_genes.len()))
                .inc();
            if let Some(m) = mols.as_deref_mut() {
                m.push(curr_umi, &best_genes, max_count, 1);
            }

            // the next umi and gene
            curr_umi = umi;
            curr_gn.clear();
            curr_gn.push(gn);

            // current gene is current best
            best_genes.clear();
            best_genes.push(gn);

            // count aggr = max count = ct
            count_aggr = ct;
            max_count = ct;
        } else {
            // the umi was the same

            let prev_gid = *curr_gn.last().expect("not empty");

            // if the gene is the same (modulo splicing), add the counts
            if afutils::same_gene(gn, prev_gid, true) {
                // if the gene is the same modulo splicing, but
                // curr_gn != gn, then this is gene will be set as ambiguous,
                // this is the transition from counting occurrences
                // of this UMI from the spliced to unspliced version
                // of the gene.
                if prev_gid != gn {
                    // mark the current gene as
                    // splicing ambiguous by pushing
                    // the unspliced id onto curr_gn
                    curr_gn.push(gn);
                }
                count_aggr += ct;
            } else {
                // if the gene is different, then restart the count_aggr
                // and set the current gene id
                count_aggr = ct;
                curr_gn.clear();
                curr_gn.push(gn);
            }

            // we have the following cases, consider we are
            // processing the records for gene g_i.  If
            // * curr_gn = [g_i^s], then we have so far only observed spliced reads for g_i
            // * curr_gn = [g_i^u], then we have only observed unspliced reads for g_i
            //   (and there are no spliced reads)
            // * curr_gn = [g_i^s, g_i^u], then we have observed both spliced and unspliced
            //   reads for g_i, and this gene will be considered splicing ambiguous.

            // the current best_genes is either empty or contains some
            // set of genes g_i-k, ..., g_i-1, and now,
            // g_i matches their count.  If g_i has only observed spliced reads,
            // then we will add g_i^s to the list.  If g_i has observed
            // only unspliced reads then we will add g_i^u, otherwise
            // we will add both g_i^s and g_i^u.

            // the current best_genes is either emtpy or contains some
            // set of genes g_i-k, ..., g_i-1, and now,
            // g_i *exceeds* their count.  If g_i has only observed spliced reads,
            // then we will *clear* best_genes, and replace it with g_i^s.
            // If g_i has only observed unspliced reads, then we will *clear*
            // best_genes and replace it with g_i^u.  Othewise we will *clear*
            // best_genes and replace it with [g_i^s, g_i^u];

            // if the count aggregator exceeded the max
            // then it is the new max, and this gene is
            // the new max gene.  Having a distinct max
            // also makes this UMI uniquely resolvable
            match count_aggr.cmp(&max_count) {
                Ordering::Greater => {
                    max_count = count_aggr;
                    best_genes.clear();
                    best_genes.extend(curr_gn.iter());
                }
                Ordering::Equal => {
                    // if we have a tie for the max count
                    // then the current UMI isn't uniquely-unresolvable
                    // it will stay this way unless we see a bigger
                    // count for this UMI.  We add the current
                    // "tied" gene to the equivalence class.
                    best_genes.extend(curr_gn.iter());
                }
                Ordering::Less => {
                    // we do nothing
                }
            }
        }

        // if this was the last UMI in the list
        if cidx == umi_gene_count_vec.len() - 1 {
            gene_eqclass_hash
                .entry(best_genes.clone())
                .or_insert(P::new(best_genes.len()))
                .inc();
            if let Some(m) = mols.as_deref_mut() {
                m.push(curr_umi, &best_genes, max_count, 1);
            }
        }
    }
}

#[inline]
///
/// When `mols` is given, every UMI is also recorded there with its winning
/// gene(s) and the reads supporting them. `n_umis`, when non-empty, runs
/// parallel to `umi_gene_count_vec` (which must then already be sorted with
/// unique keys, as `correct_umis_cellranger` leaves it) and gives the number of
/// observed UMIs merged into each key; otherwise every molecule is one UMI.
fn resolve_num_molecules_crlike_from_vec<P: EqClassPayload>(
    umi_gene_count_vec: &mut [(u64, u32, u32)],
    gene_eqclass_hash: &mut HashMap<Vec<u32>, P, ahash::RandomState>,
    mut mols: Option<&mut CellMolecules>,
    n_umis: &[u32],
) {
    // A cell whose every (UMI, gene) key was dropped (all low-support) has nothing to resolve.
    if umi_gene_count_vec.is_empty() {
        return;
    }
    // sort the triplets
    // first on umi
    // then on gene_id
    // then on count
    // With `n_umis` the vector is already sorted with unique keys, so this
    // sort is the identity and `n_umis` stays aligned with it.
    debug_assert!(
        n_umis.is_empty()
            || (n_umis.len() == umi_gene_count_vec.len()
                && umi_gene_count_vec
                    .windows(2)
                    .all(|w| (w[0].0, w[0].1) < (w[1].0, w[1].1)))
    );
    umi_gene_count_vec.sort_unstable();
    // Observed UMIs merged into the winning key, for the molecule table.
    let merged_umis = |idx: usize| n_umis.get(idx).copied().unwrap_or(1);
    // index of the (first) winning key of the current UMI
    let mut best_idx = 0usize;

    // hold the current umi and gene we are examining
    let mut curr_umi = umi_gene_count_vec.first().expect("cell with no UMIs").0;
    let mut curr_gn = umi_gene_count_vec.first().expect("cell with no UMIs").1;
    // hold the gene id having the max count for this umi
    // and the maximum count value itself
    // let mut max_count_gene = 0u32;
    let mut max_count = 0u32;
    // to aggregate the count should a (umi, gene) pair appear
    // more than once
    let mut count_aggr = 0u32;
    // the vector will hold the equivalent set of best genes
    let mut best_genes = Vec::<u32>::with_capacity(16);

    // look over all sorted triplets
    for (cidx, &(umi, gn, ct)) in umi_gene_count_vec.iter().enumerate() {
        // if this umi is different than
        // the one we are processing
        // then decide what action to take
        // on the previous umi
        if umi != curr_umi {
            // update the count of the equivalence class of genes
            // that gets this UMI
            gene_eqclass_hash
                .entry(best_genes.clone())
                .or_insert(P::new(best_genes.len()))
                .inc();
            if let Some(m) = mols.as_deref_mut() {
                m.push(curr_umi, &best_genes, max_count, merged_umis(best_idx));
            }

            // the next umi and gene
            curr_umi = umi;
            curr_gn = gn;

            // current gene is current best
            // max_count_gene = gn;
            best_genes.clear();
            best_genes.push(gn);

            // count aggr = max count = ct
            count_aggr = ct;
            max_count = ct;
            best_idx = cidx;
        } else {
            // the umi was the same

            // if the gene is the same, add the counts
            if gn == curr_gn {
                count_aggr += ct;
            } else {
                // if the gene is different, then restart the count_aggr
                // and set the current gene id
                count_aggr = ct;
                curr_gn = gn;
            }
            // if the count aggregator exceeded the max
            // then it is the new max, and this gene is
            // the new max gene.  Having a distinct max
            // also makes this UMI uniquely resolvable
            match count_aggr.cmp(&max_count) {
                Ordering::Greater => {
                    max_count = count_aggr;
                    best_idx = cidx;
                    // we want to avoid the case that we are just
                    // updating the count of the best gene above and
                    // here we clear out the vector and populate it
                    // with the same element again and again.  So
                    // if the current best_genes vector holds just
                    // gn, we do nothing.  Otherwise we clear it and
                    // add gn.
                    match &best_genes[..] {
                        [x] if *x == gn => { /* do nothing here */ }
                        _ => {
                            best_genes.clear();
                            best_genes.push(gn);
                        }
                    }
                }
                Ordering::Equal => {
                    // if we have a tie for the max count
                    // then the current UMI isn't uniquely-unresolvable
                    // it will stay this way unless we see a bigger
                    // count for this UMI.  We add the current
                    // "tied" gene to the equivalence class.
                    best_genes.push(gn);
                }
                Ordering::Less => {
                    // we do nothing
                }
            }
        }

        // if this was the last UMI in the list
        if cidx == umi_gene_count_vec.len() - 1 {
            gene_eqclass_hash
                .entry(best_genes.clone())
                .or_insert(P::new(best_genes.len()))
                .inc();
            if let Some(m) = mols.as_deref_mut() {
                m.push(curr_umi, &best_genes, max_count, merged_umis(best_idx));
            }
        }
    }
}

/// Reused working buffers for [`correct_umis_cellranger`], held per worker (on
/// [`CrLikeScratch`]) so the correction allocates nothing across cells. Every
/// buffer is `clear()`ed at the start of each call, keeping its capacity.
#[derive(Default)]
pub struct CorrScratch {
    /// `(umi, gene, count)` triplets after dedup-summing, sorted by `(umi, gene)`.
    raw: Vec<(u64, u32, u32)>,
    /// `(umi, gene) -> index into `raw``. Built lazily — only when some gene
    /// group is large enough to use the `3L` probe on short UMIs (`umi_len < 8`).
    key_index: HashMap<(u64, u32), u32, RandomState>,
    /// Reused per-gene split-half index buckets (`head`) for `umi_len >= 8`.
    split_head: Vec<u32>,
    /// Reused per-gene split-half index nodes `(next, raw_idx)` for `umi_len >= 8`.
    split_nodes: Vec<(u32, u32)>,
    /// gene id -> dense bucket id, for the O(n) counting sort that groups
    /// `idx_by_gene` by gene.
    gene_slot: HashMap<u32, u32, RandomState>,
    /// distinct gene ids in first-seen order (bucket id -> gene id).
    genes: Vec<u32>,
    /// per-bucket group size (number of distinct UMIs in that gene).
    counts: Vec<u32>,
    /// per-bucket running write offset during the counting-sort scatter.
    cursor: Vec<u32>,
    /// indices into `raw`, grouped by gene (ascending UMI within a gene, since
    /// `raw` is sorted by `(umi, gene)`).
    idx_by_gene: Vec<u32>,
    /// `dest[i]` = index into `raw` of `raw[i]`'s correction target (self if none).
    dest: Vec<u32>,
    /// intermediate one-read-moved counts (drop path only).
    inter: Vec<u32>,
    /// low-support flag per `raw` index (drop path only).
    low: Vec<bool>,
    /// merged read count per destination `raw` index.
    merged: Vec<u32>,
    /// observed UMIs merged into each destination `raw` index (molecule table only).
    merged_umis: Vec<u32>,
    /// genes of a UMI dropped entirely as low-support (molecule table only).
    dropped_genes: Vec<u32>,
    /// observed UMIs merged into each surviving output key, parallel to the
    /// corrected vector; filled only when molecules are being recorded.
    pub(crate) n_umis: Vec<u32>,
}

/// Cell Ranger-style Hamming-1 UMI correction within one cell, on `(umi, gene,
/// read count)` triplets (duplicate `(umi, gene)` pairs are summed first).
/// Mirrors cellranger's `mark_dups.rs` (`correct_umis` +
/// `determine_low_support_umigenes`).
///
/// UMIs are 2-bit packed MSB-first with A<C<G<T, so integer order equals
/// lexicographic order. `umi_len` MUST be the *packed* width (the RAD `ulen`
/// tag): the neighbour scan and the tie-break rely on it. Any producer padding of
/// short UMIs is a constant low-bit suffix at equal length, so it never creates a
/// spurious neighbour and never changes the relative order — no masking needed.
///
/// Steps:
/// 1. Correction: each `(umi, gene)` is relabelled to the best of {self} and its
///    Hamming-1 neighbours *of the same gene*, ordered by `(read count,
///    lexicographically larger UMI)`. Decided on raw counts (one step, no
///    chaining).
/// 2. Low-support ("chimeric") determination on an intermediate table where each
///    corrected UMI has moved exactly ONE read to its destination (Cell Ranger 3
///    quirk). Within a UMI, every gene below the per-UMI max count is
///    low-support; if the max is tied, every gene is.
/// 3. Relabel + merge into the destination bucket.
///
/// `drop_low_support` selects the downstream semantics:
/// - `true` (cr-like / winner-take-all): run all three steps and DROP low-support
///   keys, so at most one gene survives per UMI — output-identical to Cell Ranger.
/// - `false` (cr-like-em): run step 1 (correction) and step 3 (relabel + merge)
///   but SKIP the step-2 drop, so a multi-gene UMI survives as several
///   `(dest, gene)` keys and reaches the EM as an equivalence class. Only
///   Hamming-1 UMIs are merged; no molecule is discarded.
///
/// With `mols`, every UMI whose keys are *all* removed as low-support (a tie, or
/// a chimera with no surviving gene) is recorded there once, with its
/// best-supported gene(s); and `cs.n_umis` is filled parallel to the output
/// with the number of observed UMIs merged into each surviving key. Losing keys
/// of a UMI that keeps a winner are not molecules and are not recorded.
///
/// Not meaningful in USA mode (gene ids there are spliced/unspliced variants);
/// callers reject `--umi-edit-dist >= 1` there. Genes with a single distinct UMI
/// in the cell are skipped (no same-gene neighbour can exist) — the dominant
/// saving on real data.
// The all-pairs step-1 loops index `idx_by_gene` by position (needed for the
// self-skip and to map back into `raw`), so the range-loop form is intentional.
#[allow(clippy::needless_range_loop)]
pub fn correct_umis_cellranger(
    v: &mut Vec<(u64, u32, u32)>,
    umi_len: u32,
    drop_low_support: bool,
    cs: &mut CorrScratch,
    mut mols: Option<&mut CellMolecules>,
) {
    cs.n_umis.clear();
    if v.len() < 2 {
        // nothing to merge: the input is already its own (sorted, unique) output
        if mols.is_some() {
            cs.n_umis.resize(v.len(), 1);
        }
        return;
    }
    debug_assert!(
        umi_len <= 32,
        "umi_len ({umi_len}) exceeds the 32-base capacity of the u64 UMI packing; the neighbour-flip shift x << (2*pos) would overflow"
    );
    // Both the radix key packing (in the caller's sort branch) and the all-pairs
    // `count_diff_2_bit_packed` (which counts over all 64 bits) assume UMIs carry
    // no set bits above `2 * umi_len`, which holds for RAD-packed UMIs of the
    // declared length. Guard it in debug builds.
    debug_assert!(
        umi_len >= 32 || v.iter().all(|&(u, _, _)| u >> (2 * umi_len) == 0),
        "a UMI has bits set above 2*umi_len ({umi_len}); it is not packed to the declared length"
    );
    // Below this per-gene group size, all-pairs Hamming via 2-bit popcount beats
    // indexed probing. Split-half (2 probes/UMI, `umi_len >= 8`) crosses over much
    // earlier than `3 * umi_len` HashMap probing (`umi_len < 8`).
    let use_split_half = (umi_len as usize) >= MIN_SPLIT_HALF_UMI_LEN;
    let small_gene_group: usize = if use_split_half { 24 } else { 64 };

    let CorrScratch {
        raw,
        key_index,
        split_head,
        split_nodes,
        gene_slot,
        genes,
        counts,
        cursor,
        idx_by_gene,
        dest,
        inter,
        low,
        merged,
        merged_umis,
        dropped_genes,
        n_umis,
    } = cs;

    // Sort by (umi, gene). For the common case (umi_len <= 16, i.e. umi fits in
    // 32 bits) pack the key into a u64 and radix-sort — ~1.2-1.35x faster than
    // pdqsort on realistic per-cell sizes; the count field is payload and is
    // irrelevant post-dedup. Above 16 bases the packed key would overflow u64, so
    // fall back to the comparison sort (unreachable for real 10x/Flex UMIs).
    if umi_len <= 16 {
        radsort::sort_by_key(v, |&(umi, gene, _)| (umi << 32) | gene as u64);
    } else {
        v.sort_unstable();
    }
    // dedup-sum identical (umi, gene) into `raw` (stays sorted by (umi, gene)).
    raw.clear();
    for &t in v.iter() {
        if let Some(l) = raw.last_mut()
            && l.0 == t.0
            && l.1 == t.1
        {
            l.2 += t.2;
            continue;
        }
        raw.push(t);
    }
    let n = raw.len();

    dest.clear();
    dest.extend(0..n as u32);

    // O(n) counting sort that groups `idx_by_gene` by gene. Because `raw` is
    // sorted by (umi, gene), scattering in raw order leaves each gene's entries
    // in ascending-UMI order (identical to a (gene, umi) comparison sort) —
    // step 1 only needs the grouping, and steps 2/3 read `raw` order.
    gene_slot.clear();
    genes.clear();
    counts.clear();
    for &(_, g, _) in raw.iter() {
        let slot = *gene_slot.entry(g).or_insert_with(|| {
            genes.push(g);
            counts.push(0);
            (genes.len() - 1) as u32
        });
        counts[slot as usize] += 1;
    }
    // prefix-sum group sizes into write offsets, and note if any group is large.
    cursor.clear();
    cursor.resize(genes.len(), 0);
    let mut acc = 0u32;
    let mut any_large = false;
    for b in 0..genes.len() {
        cursor[b] = acc;
        acc += counts[b];
        if counts[b] as usize > small_gene_group {
            any_large = true;
        }
    }
    idx_by_gene.clear();
    idx_by_gene.resize(n, 0);
    for i in 0..n {
        let b = gene_slot[&raw[i].1] as usize;
        idx_by_gene[cursor[b] as usize] = i as u32;
        cursor[b] += 1;
    }

    // `key_index` is only needed for the `3L` fallback on short UMIs (`umi_len < 8`).
    // For `umi_len >= 8`, each large gene group builds a tiny per-gene split-half
    // arena in `split_head`/`split_nodes` without indexing the rest of the cell!
    if any_large && !use_split_half {
        key_index.clear();
        for (i, &(u, g, _)) in raw.iter().enumerate() {
            key_index.insert((u, g), i as u32);
        }
    }

    let half_bits = ((umi_len / 2) * 2).max(2);
    let low_mask = (1u64 << half_bits) - 1;

    // step 1: per-gene correction; groups are contiguous in `idx_by_gene`, with
    // boundaries straight from the prefix offsets (single-UMI genes skipped).
    let mut start = 0usize;
    for b in 0..genes.len() {
        let k = counts[b] as usize;
        let p = start;
        let q = start + k;
        start = q;
        if k < 2 {
            continue;
        }
        let g = genes[b];
        if k <= small_gene_group {
            // all-pairs Hamming-1 via 2-bit popcount (no hashing); the winner is
            // an in-group entry whose index we already know.
            for a in p..q {
                let ia = idx_by_gene[a] as usize;
                let (ua, _, ca) = raw[ia];
                let mut best = (ca, ua);
                let mut best_idx = ia;
                for bb in p..q {
                    if bb == a {
                        continue;
                    }
                    let ib = idx_by_gene[bb] as usize;
                    let (ub, _, cb) = raw[ib];
                    if afutils::count_diff_2_bit_packed(ua, ub) == 1 && (cb, ub) > best {
                        best = (cb, ub);
                        best_idx = ib;
                    }
                }
                if best_idx != ia {
                    dest[ia] = best_idx as u32;
                }
            }
        } else if use_split_half {
            // Per-gene split-half 2-probe index (disjoint low/high half-tables,
            // zero heap allocation across cells).
            let half_cap = k.next_power_of_two().max(32);
            let slot_mask = half_cap - 1;
            split_head.clear();
            split_head.resize(2 * half_cap, SplitHalfUmiIndex::NIL);
            split_nodes.clear();
            split_nodes.reserve(2 * k);
            for a in p..q {
                let ia = idx_by_gene[a];
                let u = raw[ia as usize].0;
                let s_lo = (split_half_mix(u & low_mask) as usize) & slot_mask;
                let n_lo = split_nodes.len() as u32;
                split_nodes.push((split_head[s_lo], ia));
                split_head[s_lo] = n_lo;

                let s_hi = half_cap | ((split_half_mix(u >> half_bits) as usize) & slot_mask);
                let n_hi = split_nodes.len() as u32;
                split_nodes.push((split_head[s_hi], ia));
                split_head[s_hi] = n_hi;
            }
            for a in p..q {
                let ia = idx_by_gene[a] as usize;
                let (ua, _, ca) = raw[ia];
                let mut best = (ca, ua);
                let mut best_idx = ia;
                let s_lo = (split_half_mix(ua & low_mask) as usize) & slot_mask;
                let s_hi = half_cap | ((split_half_mix(ua >> half_bits) as usize) & slot_mask);
                for slot in [s_lo, s_hi] {
                    let mut cur = split_head[slot];
                    while cur != SplitHalfUmiIndex::NIL {
                        let (next, j_u32) = split_nodes[cur as usize];
                        let j = j_u32 as usize;
                        if j != ia {
                            let (uj, _, cj) = raw[j];
                            if afutils::count_diff_2_bit_packed(ua, uj) == 1 && (cj, uj) > best {
                                best = (cj, uj);
                                best_idx = j;
                            }
                        }
                        cur = next;
                    }
                }
                if best_idx != ia {
                    dest[ia] = best_idx as u32;
                }
            }
        } else {
            // probe the 3*umi_len bit-flip neighbourhood against the index
            for a in p..q {
                let ia = idx_by_gene[a] as usize;
                let (ua, _, ca) = raw[ia];
                let mut best = (ca, ua);
                let mut best_idx = ia;
                for pos in 0..umi_len {
                    for x in 1u64..=3 {
                        let neigh = ua ^ (x << (2 * pos));
                        if let Some(&j) = key_index.get(&(neigh, g)) {
                            let (uj, _, cj) = raw[j as usize];
                            if (cj, uj) > best {
                                best = (cj, uj);
                                best_idx = j as usize;
                            }
                        }
                    }
                }
                if best_idx != ia {
                    dest[ia] = best_idx as u32;
                }
            }
        }
    }

    // step 2: low-support determination (drop path only).
    low.clear();
    low.resize(n, false);
    if drop_low_support {
        inter.clear();
        inter.extend(raw.iter().map(|t| t.2));
        for i in 0..n {
            let d = dest[i] as usize;
            if d != i {
                inter[i] -= 1;
                inter[d] += 1;
            }
        }
        // UMI runs are contiguous in `raw` (sorted by (umi, gene)).
        let mut i = 0usize;
        while i < n {
            let u = raw[i].0;
            let mut j = i;
            while j < n && raw[j].0 == u {
                j += 1;
            }
            let maxc = (i..j).map(|k| inter[k]).max().unwrap();
            let tied = (i..j).filter(|&k| inter[k] == maxc).count() >= 2;
            for k in i..j {
                if tied || inter[k] < maxc {
                    low[k] = true;
                }
            }
            i = j;
        }
    }

    // step 3: relabel + merge; emit surviving buckets in (umi, gene) order.
    merged.clear();
    merged.resize(n, 0);
    for i in 0..n {
        merged[dest[i] as usize] += raw[i].2;
    }
    let track = mols.is_some();
    if track {
        merged_umis.clear();
        merged_umis.resize(n, 0);
        for &d in dest.iter() {
            merged_umis[d as usize] += 1;
        }
    }
    v.clear();
    // UMI runs are contiguous in `raw` (sorted by (umi, gene)).
    let mut i = 0usize;
    while i < n {
        let u = raw[i].0;
        let mut j = i;
        while j < n && raw[j].0 == u {
            j += 1;
        }
        let mut kept = false;
        for b in i..j {
            if merged[b] > 0 && !low[b] {
                v.push((u, raw[b].1, merged[b]));
                if track {
                    n_umis.push(merged_umis[b]);
                }
                kept = true;
            }
        }
        // A UMI that still holds reads but lost every gene is a dropped molecule.
        if !kept
            && let Some(m) = mols.as_deref_mut()
            && let Some(max_reads) = (i..j).map(|b| merged[b]).max().filter(|&c| c > 0)
        {
            dropped_genes.clear();
            let mut umis = 0u32;
            for b in (i..j).filter(|&b| merged[b] == max_reads) {
                dropped_genes.push(raw[b].1);
                umis = umis.max(merged_umis[b]);
            }
            m.push_low_support(u, dropped_genes, max_reads, umis);
        }
        i = j;
    }
}

/// Per-worker scratch buffers reused by the cr-like resolvers across cells.
///
/// The hot path is one call to a `get_num_molecules_cell_ranger_like*` per cell,
/// over millions of cells. Without reuse each call allocates a fresh working
/// vector (and each equivalence class a fresh gene-set vector), which the
/// profile shows dominating quant's CPU. Holding these buffers on the worker and
/// `clear()`ing them per use keeps the capacity and removes the churn. It is
/// purely an allocation optimisation: the contents built each call are identical
/// to the freshly-allocated version, so the output is unchanged.
#[derive(Default)]
pub struct CrLikeScratch {
    /// `(umi, gene_id, count)` triplets accumulated for one cell.
    umi_gene_count_vec: Vec<(u64, u32, u32)>,
    /// Deduplicated gene ids for one equivalence class / record.
    gset: Vec<u32>,
    /// Reused buffers for the cr-like Hamming-1 UMI correction.
    corr: CorrScratch,
}

#[allow(clippy::too_many_arguments)]
pub fn get_num_molecules_cell_ranger_like_small<B, R, P: EqClassPayload>(
    cell_chunk: &mut chunk::Chunk<R>,
    tid_to_gid: &[u32],
    _num_genes: usize,
    gene_eqclass_hash: &mut HashMap<Vec<u32>, P, ahash::RandomState>,
    sa_model: SplicedAmbiguityModel,
    scratch: &mut CrLikeScratch,
    umi_edit: u32,
    umi_len: u32,
    drop_low_support: bool,
    mut mols: Option<&mut CellMolecules>,
    _log: &slog::Logger,
) where
    B: ConvertiblePrimitiveInteger,
    u64: From<B>,
    R: MappedRecord + CollatableMappedRecord<B> + KnownSize + UmiTaggedRecord,
    <R as MappedRecord>::ParsingContext: RecordContext,
    <R as MappedRecord>::ParsingContext: Clone,
    <R as MappedRecord>::ParsingContext: Send,
{
    // Disjoint borrows of the reusable buffers; cleared before use so prior
    // capacity is kept without carrying stale contents.
    let CrLikeScratch {
        umi_gene_count_vec,
        gset,
        corr,
    } = scratch;
    umi_gene_count_vec.clear();
    umi_gene_count_vec.reserve(cell_chunk.nrec as usize);

    // for each record
    for rec in &cell_chunk.reads {
        // get the umi
        let umi = rec.umi();

        // project the transcript ids to gene ids
        gset.clear();
        gset.extend(rec.refs().iter().map(|tid| tid_to_gid[*tid as usize]));
        // and make the gene ids unique
        gset.sort_unstable();
        gset.dedup();
        for g in gset.iter() {
            umi_gene_count_vec.push((umi, *g, 1));
        }
    }
    // Cell Ranger-style Hamming-1 UMI correction (per cell, per gene) before
    // resolution, when --umi-edit-dist >= 1. `drop_low_support` keeps the full
    // Cell Ranger chimera drop for cr-like (winner-take-all) and skips it for
    // cr-like-em so multi-gene UMIs survive as eqclasses for the EM.
    if umi_edit >= 1 {
        correct_umis_cellranger(
            umi_gene_count_vec,
            umi_len,
            drop_low_support,
            corr,
            mols.as_deref_mut(),
        );
    }
    let n_umis: &[u32] = if umi_edit >= 1 && mols.is_some() {
        &corr.n_umis
    } else {
        &[]
    };
    match sa_model {
        SplicedAmbiguityModel::WinnerTakeAll => {
            resolve_num_molecules_crlike_from_vec(
                umi_gene_count_vec,
                gene_eqclass_hash,
                mols,
                n_umis,
            );
        }
        SplicedAmbiguityModel::PreferAmbiguity => {
            resolve_num_molecules_crlike_from_vec_prefer_ambig(
                umi_gene_count_vec,
                gene_eqclass_hash,
                mols,
            );
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub fn get_num_molecules_cell_ranger_like<P: EqClassPayload>(
    eq_map: &EqMap,
    tid_to_gid: &[u32],
    _num_genes: usize,
    gene_eqclass_hash: &mut HashMap<Vec<u32>, P, ahash::RandomState>,
    sa_model: SplicedAmbiguityModel,
    scratch: &mut CrLikeScratch,
    umi_edit: u32,
    umi_len: u32,
    drop_low_support: bool,
    mut mols: Option<&mut CellMolecules>,
    _log: &slog::Logger,
) {
    // Disjoint borrows of the reusable buffers; cleared before use so prior
    // capacity is kept without carrying stale contents.
    let CrLikeScratch {
        umi_gene_count_vec,
        gset,
        corr,
    } = scratch;
    umi_gene_count_vec.clear();

    // for each equivalence class
    for eqinfo in &eq_map.eqc_info {
        // get the (umi, count) pairs
        let umis = &eqinfo.umis;
        let eqid = &eqinfo.eq_num;

        // project the transcript ids to gene ids
        gset.clear();
        gset.extend(
            eq_map
                .refs_for_eqc(*eqid)
                .iter()
                .map(|tid| tid_to_gid[*tid as usize]),
        );
        // and make the gene ids unique,
        // note, if we have both spliced and
        // unspliced gene ids, then they will
        // necessarily be adjacent here, since
        // they are always asigned adjacent ids
        // with spliced being even and unspliced odd.
        gset.sort_unstable();
        gset.dedup();

        // add every (umi, count), gene pair as a triplet
        // of (umi, gene_id, count) to the output vector
        for umi_ct in umis {
            for g in gset.iter() {
                umi_gene_count_vec.push((umi_ct.0, *g, umi_ct.1));
            }
        }
    }
    // Cell Ranger-style Hamming-1 UMI correction (per cell, per gene) before
    // resolution, when --umi-edit-dist >= 1. `drop_low_support` keeps the full
    // Cell Ranger chimera drop for cr-like (winner-take-all) and skips it for
    // cr-like-em so multi-gene UMIs survive as eqclasses for the EM.
    if umi_edit >= 1 {
        correct_umis_cellranger(
            umi_gene_count_vec,
            umi_len,
            drop_low_support,
            corr,
            mols.as_deref_mut(),
        );
    }
    let n_umis: &[u32] = if umi_edit >= 1 && mols.is_some() {
        &corr.n_umis
    } else {
        &[]
    };
    match sa_model {
        SplicedAmbiguityModel::WinnerTakeAll => {
            resolve_num_molecules_crlike_from_vec(
                umi_gene_count_vec,
                gene_eqclass_hash,
                mols,
                n_umis,
            );
        }
        SplicedAmbiguityModel::PreferAmbiguity => {
            resolve_num_molecules_crlike_from_vec_prefer_ambig(
                umi_gene_count_vec,
                gene_eqclass_hash,
                mols,
            );
        }
    }
}

/// Writes the cell's gene-unique counts to `counts` (reset to `num_genes`
/// features first) and returns the fraction of UMIs that were discarded as
/// multi-gene.
///
/// With `mols`, each distinct (UMI, gene) of a gene-unique equivalence class is
/// recorded as a molecule with the reads summed over classes, and each UMI of a
/// gene-ambiguous class as a multi-gene molecule with that class's reads.
pub fn get_num_molecules_trivial_discard_all_ambig(
    eq_map: &EqMap,
    tid_to_gid: &[u32],
    num_genes: usize,
    counts: &mut SparseCellCounts,
    mut mols: Option<&mut CellMolecules>,
    _log: &slog::Logger,
) -> f64 {
    counts.reset(num_genes);
    let s = ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64);
    let mut gene_map: std::collections::HashMap<u32, Vec<(u64, u32)>, ahash::RandomState> =
        HashMap::with_hasher(s);
    let mut gset: Vec<u32> = Vec::new();

    let mut total_umis = 0u64;
    let mut multi_gene_umis = 0u64;

    for eqinfo in &eq_map.eqc_info {
        let umis = &eqinfo.umis;
        let eqid = &eqinfo.eq_num;
        let tset = eq_map.refs_for_eqc(*eqid);
        let mut prev_gene_id = u32::MAX;
        let mut multi_gene = false;
        // if this is a single-gene equivalence class
        // then go ahead and assign the read
        for t in tset {
            let gid = tid_to_gid[*t as usize];
            if gid != prev_gene_id && prev_gene_id < u32::MAX {
                multi_gene = true;
                break;
            }
            prev_gene_id = gid;
        }

        total_umis += umis.len() as u64;
        if multi_gene {
            multi_gene_umis += umis.len() as u64;
            if let Some(m) = mols.as_deref_mut() {
                gset.clear();
                gset.extend(tset.iter().map(|t| tid_to_gid[*t as usize]));
                gset.sort_unstable();
                gset.dedup();
                for &(umi, reads) in umis {
                    m.push(umi, &gset, reads, 1);
                }
            }
        }

        // if the read is single-gene
        // then add this equivalence class' list
        // of UMIs in the gene map
        if !multi_gene {
            gene_map
                .entry(prev_gene_id)
                .or_default()
                .extend(umis.iter().copied());
        }
    }

    // go over the map and merge umis from different
    // equivalence classes that still map to the same
    // gene.
    for (k, v) in gene_map.iter_mut() {
        v.sort_unstable_by_key(|x| x.0);
        v.dedup_by(|next, kept| {
            let same = next.0 == kept.0;
            if same {
                kept.1 += next.1;
            }
            same
        });
        // the count is the number of distinct UMIs.
        counts.add(*k as usize, v.len() as f32);
        if let Some(m) = mols.as_deref_mut() {
            for &(umi, reads) in v.iter() {
                m.push(umi, &[*k], reads, 1);
            }
        }
    }

    multi_gene_umis as f64 / total_umis as f64
}

/// given the connected component (subgraph) of `g` defined by the
/// vertices in `vertex_ids`, apply the cell-ranger-like algorithm
/// within this subgraph.
#[allow(clippy::too_many_arguments)]
fn get_num_molecules_large_component<P: EqClassPayload>(
    g: &petgraph::graphmap::GraphMap<(u32, u32), (), petgraph::Directed>,
    eq_map: &EqMap,
    vertex_ids: &[u32],
    tid_to_gid: &[u32],
    hasher_state: &ahash::RandomState,
    gene_eqclass_hash: &mut HashMap<Vec<u32>, P, ahash::RandomState>,
    mols: Option<&mut CellMolecules>,
    _log: &slog::Logger,
) {
    let gene_level_eq_map = match eq_map.map_type {
        EqMapType::GeneLevel => true,
        EqMapType::TranscriptLevel => false,
    };

    // TODO: better capacity
    let mut umi_gene_count_vec: Vec<(u64, u32, u32)> = vec![];

    // build a temporary hashmap from each
    // equivalence class id in the current subgraph
    // to the set of (UMI, frequency) pairs contained
    // in the subgraph
    //let ts = ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64);
    let mut tmp_map =
        HashMap::<u32, Vec<(u64, u32)>, ahash::RandomState>::with_hasher(hasher_state.clone());

    // for each vertex id in the subgraph
    for vertex_id in vertex_ids {
        // get the corresponding vertex which is
        // an (eq_id, UMI index) pair
        let vert = g.from_index(*vertex_id as usize);
        // add the corresponding (UMI, frequency) pair to the map
        // for this eq_id
        let umis = tmp_map.entry(vert.0).or_default();
        umis.push(eq_map.eqc_info[vert.0 as usize].umis[vert.1 as usize]);
    }

    for (k, v) in tmp_map.iter() {
        // get the (umi, count) pairs
        let umis = v; //&eqinfo.umis;
        let eqid = k; //&eqinfo.eq_num;
        // project the transcript ids to gene ids
        let mut gset: Vec<u32>;

        if gene_level_eq_map {
            gset = eq_map.refs_for_eqc(*eqid).to_vec();
        } else {
            gset = eq_map
                .refs_for_eqc(*eqid)
                .iter()
                .map(|tid| tid_to_gid[*tid as usize])
                .collect();
            // and make the gene ids unique
            gset.sort_unstable();
            gset.dedup();
        }

        // add every (umi, count), gene pair as a triplet
        // of (umi, gene_id, count) to the output vector
        for umi_ct in umis {
            for g in &gset {
                umi_gene_count_vec.push((umi_ct.0, *g, umi_ct.1));
            }
        }
    }

    resolve_num_molecules_crlike_from_vec(&mut umi_gene_count_vec, gene_eqclass_hash, mols, &[]);
}

/// Record the molecule explained by the covering arborescence `mcc` (vertex
/// indices of `g`) grown from `root`: its representative UMI is the root's, its
/// reads are those of every covered vertex, and `n_umis` counts the distinct
/// UMIs among them.
fn record_covered_molecule(
    mols: &mut CellMolecules,
    g: &petgraph::graphmap::GraphMap<(u32, u32), (), petgraph::Directed>,
    eqmap: &EqMap,
    root: u32,
    mcc: &[u32],
    genes: &[u32],
) {
    let umi_of = |vertex: u32| {
        let (eq_id, umi_id) = g.from_index(vertex as usize);
        eqmap.eqc_info[eq_id as usize].umis[umi_id as usize]
    };
    let mut umis: SmallVec<[u64; 8]> = SmallVec::with_capacity(mcc.len());
    let mut reads = 0u32;
    for &vertex in mcc {
        let (umi, count) = umi_of(vertex);
        umis.push(umi);
        reads += count;
    }
    umis.sort_unstable();
    umis.dedup();
    mols.push(umi_of(root).0, genes, reads, umis.len() as u32);
}

/// Given the digraph `g` representing the PUGs within the current
/// cell, the EqMap `eqmap` to decode all equivalence classes
/// and the transcript-to-gene map `tid_to_gid`, apply the parsimonious
/// umi resolution algorithm.  Pass any relevant logging messages along to
/// `log`.
#[allow(clippy::too_many_arguments)]
pub fn get_num_molecules<P: EqClassPayload>(
    g: &petgraph::graphmap::GraphMap<(u32, u32), (), petgraph::Directed>,
    eqmap: &EqMap,
    tid_to_gid: &[u32],
    gene_eqclass_hash: &mut HashMap<Vec<u32>, P, ahash::RandomState>,
    hasher_state: &ahash::RandomState,
    large_graph_thresh: usize,
    mut mols: Option<&mut CellMolecules>,
    log: &slog::Logger,
) -> PugResolutionStatistics
//,)
{
    const EMPTY_VEC: Vec<(u32, f64)> = vec![];
    type U32Set = HashSet<u32, ahash::RandomState>;
    let get_set = |cap: u32| {
        //let s = ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64);
        U32Set::with_capacity_and_hasher(cap as usize, hasher_state.clone())
    };

    let gene_level_eq_map = match eqmap.map_type {
        EqMapType::GeneLevel => true,
        EqMapType::TranscriptLevel => false,
    };

    let comps = weakly_connected_components(g);

    // a vector of length 2 that records at index 0
    // the number of single-node subgraphs that are
    // transcript-unique and at index 1 the number of
    // single-node subgraphs that have more than one
    // associated transcript.
    let mut one_vertex_components: Vec<usize> = vec![0, 0];

    // Make gene-level eqclasses.
    // This is a map of gene ids to the count of
    // _de-duplicated_ reads observed for that set of genes.
    // For every gene set (label) of length 1, these are gene
    // unique reads.  Standard scRNA-seq counting results
    // can be obtained by simply discarding all equivalence
    // classes of size greater than 1, and probabilistic results
    // will attempt to resolve gene multi-mapping reads by
    // running and EM algorithm.
    //let s = fasthash::RandomState::<Hash64>::new();
    //let mut gene_eqclass_hash: HashMap<Vec<u32>, u32, fasthash::RandomState<Hash64>> =
    //    HashMap::with_hasher(s);

    // Get the genes that could potentially explain all
    // of the vertices in this mcc.
    // To do this, we first extract the set of _transcripts_
    // that label all vertices of the mcc, and then we project
    // the transcripts to their corresponding gene ids.
    //let mut global_txps : Vec<u32>;
    let mut global_txps = get_set(16);
    let mut pug_stats = PugResolutionStatistics {
        used_alternative_strategy: false,
        total_mccs: 0u64,
        ambiguous_mccs: 0u64,
        trivial_mccs: 0u64,
    };

    for comp_verts in comps.values() {
        if comp_verts.len() > 1 {
            // the current parsimony resolution algorithm
            // can become slow for connected components that
            // are very large.  For components with > large_graph_thresh
            // vertices (this should be _very_ rare) we will instead
            // resolve the UMIs in the component using a simpler algorithm.
            if comp_verts.len() > large_graph_thresh {
                get_num_molecules_large_component(
                    g,
                    eqmap,
                    comp_verts,
                    tid_to_gid,
                    hasher_state,
                    gene_eqclass_hash,
                    mols.as_deref_mut(),
                    log,
                );
                warn!(
                    log,
                    "found connected component with {} vertices; resolved with cr-like resolution.",
                    comp_verts.len(),
                );
                pug_stats.used_alternative_strategy = true;
                continue;
            }

            // uncovered_vertices will hold the set of vertices that are
            // *not yet* covered.
            //
            // Non-deterministic variant :
            // NOTE: The line below places the vertices into a HashSet that uses
            // a hasher with a RandomState which, by default, Rust will randomize between
            // runs.  That means that the output of the entire algorithm will, in general,
            // not be deterministic.  By using a RandomState with fixed seeds, this can
            // be made deterministic (see below), but it is unclear if this will increase
            // bias of resolving components in favor of certain transcripts (and therefore genes)
            // that tend to appear first in hash iteration order.
            // let mut uncovered_vertices = comp_verts.iter().cloned().collect::<HashSet<u32, ahash::RandomState>>();

            // Deterministic variant : replacing the above line with these two lines will
            // cause the parsimony resolution to be deterministic, but potentially at the
            // cost of increasing bias.
            let mut uncovered_vertices = get_set(comp_verts.len() as u32);
            for v in comp_verts.iter() {
                uncovered_vertices.insert(*v);
            }

            // we will remove covered vertices from uncovered_vertices until they are
            // all gone (until all vertices have been covered)
            while !uncovered_vertices.is_empty() {
                let num_remaining = uncovered_vertices.len();
                // will hold vertices in the best mcc
                let mut best_mcc: Vec<u32> = Vec::new();
                // the transcript that is responsible for the
                // best mcc covering
                let mut best_covering_txp = u32::MAX;
                // the vertex the best mcc was grown from: the root of its
                // arborescence, and the molecule's representative UMI
                let mut best_root = u32::MAX;

                // in the long-read case
                let mut best_mcc_prob: f64 = 0.0;
                let mut best_mcc_txp_probs: Vec<(u32, f64)> = Vec::new();

                // for each vertex in the vertex set
                for v in uncovered_vertices.iter() {
                    // find the largest mcc starting from this vertex
                    // and the transcript that covers it
                    // NOTE: what if there are multiple different mccs that
                    // are equally good? (@k3yavi — I don't think this case
                    // is even handled in the C++ code either).
                    let (cand_mcc, cand_txp, cand_prob, eq_txs_prob) = if P::HAS_PROBS {
                        collapse_vertices_weighted(*v, &uncovered_vertices, g, eqmap, hasher_state)
                    } else {
                        let (new_mcc, covering_txp) =
                            collapse_vertices(*v, &uncovered_vertices, g, eqmap, hasher_state);
                        (new_mcc, covering_txp, 0_f64, EMPTY_VEC)
                    };

                    let mcc_len = cand_mcc.len();
                    if P::HAS_PROBS {
                        if best_mcc_prob < cand_prob {
                            best_mcc = cand_mcc;
                            best_root = *v;
                            best_mcc_prob = cand_prob;
                            best_covering_txp = cand_txp;
                            best_mcc_txp_probs = eq_txs_prob;
                        }
                    } else {
                        // if the new mcc is better than the current best, then
                        // it becomes the new best
                        if best_mcc.len() < mcc_len {
                            best_mcc = cand_mcc;
                            best_root = *v;
                            best_covering_txp = cand_txp;
                        }
                    }
                    // we can't do better than covering all
                    // remaining uncovered vertices.  So, if we
                    // accomplish that, then quit here.
                    if mcc_len == num_remaining {
                        break;
                    }
                }

                if best_covering_txp == u32::MAX {
                    crit!(log, "Could not find a covering transcript");
                    std::process::exit(1);
                }

                // get gene_id of best covering transcript
                let best_covering_gene = if gene_level_eq_map {
                    best_covering_txp
                } else {
                    tid_to_gid[best_covering_txp as usize]
                };

                //unsafe {
                global_txps.clear();
                // We iterate over all vertices in the mcc, and for
                // each one, we keep track of the (monotonically
                // non-increasing) set of transcripts that have appeared
                // in all vertices.
                for (index, vertex) in best_mcc.iter().enumerate() {
                    // get the underlying graph vertex for this
                    // vertex in the mcc
                    let vert = g.from_index((*vertex) as usize);

                    // the first element of the vertex tuple is the
                    // equivalence class id
                    let eqid = vert.0 as usize;

                    // if this is the first vertex
                    if index == 0 {
                        for lt in eqmap.refs_for_eqc(eqid as u32) {
                            global_txps.insert(*lt);
                        }
                    } else {
                        //crit!(log, "global txps = {:#?}\ncurr refs = {:#?}", global_txps, eqmap.refs_for_eqc(eqid as u32));
                        let txps_for_vert = eqmap.refs_for_eqc(eqid as u32);
                        global_txps.retain(|t| txps_for_vert.binary_search(t).is_ok());
                        //for lt in eqmap.refs_for_eqc(eqid as u32) {
                        //    global_txps.remove(lt);
                        //}
                    }
                }

                // for long reads obtain the probabiltiy for the global txps
                let mut global_txp_prob: Vec<f64> = vec![];
                if P::HAS_PROBS {
                    let mut txp_prob_temp: Vec<(u32, f64)> = best_mcc_txp_probs
                        .iter()
                        .filter(|(t, _)| global_txps.contains(t))
                        .cloned()
                        .collect();
                    txp_prob_temp.sort_unstable_by_key(|(t, _)| *t);
                    global_txp_prob = if txp_prob_temp.len() == 1 {
                        vec![1.0]
                    } else {
                        txp_prob_temp.iter().map(|(_, p)| *p).collect()
                    };
                }

                // at this point, whatever transcript ids remain in
                // global_txps appear in all vertices of the mcc

                //} // unsafe

                // project each covering transcript to its
                // corresponding gene, and dedup the list
                let mut global_genes: Vec<u32> = if gene_level_eq_map {
                    global_txps.iter().cloned().collect()
                } else {
                    global_txps
                        .iter()
                        .cloned()
                        .map(|i| tid_to_gid[i as usize])
                        .collect()
                };
                // sort since we will be hashing the ordered vector
                global_genes.sort_unstable();
                // dedup as well since we don't care about duplicates
                global_genes.dedup();

                pug_stats.total_mccs += 1;
                if global_genes.len() > 1 {
                    pug_stats.ambiguous_mccs += 1;
                }

                // assert the best covering gene in the global gene set
                assert!(
                    global_genes.contains(&best_covering_gene),
                    "best gene {} not in covering set, shouldn't be possible",
                    best_covering_gene
                );

                assert!(
                    !global_genes.is_empty(),
                    "can't find representative gene(s) for a molecule"
                );

                if let Some(m) = mols.as_deref_mut() {
                    record_covered_molecule(m, g, eqmap, best_root, &best_mcc, &global_genes);
                }

                // in our hash, increment the count of this equivalence class
                // by 1 (and insert it if we've not seen it yet).
                let eq_label_len = global_genes.len();
                let payload = gene_eqclass_hash
                    .entry(global_genes)
                    .or_insert(P::new(eq_label_len));
                payload.inc();

                if P::HAS_PROBS {
                    payload.add_probs(&global_txp_prob);
                }

                // for every vertex that has been covered
                // remove it from uncovered_vertices
                for rv in best_mcc.iter() {
                    uncovered_vertices.remove(rv);
                }
            } //end-while
        } else {
            // this was a single-vertex subgraph
            let tv = comp_verts.first().expect("can't extract first vertex");
            let tl = eqmap.refs_for_eqc(g.from_index(*tv as usize).0);

            let mut global_txp_prob: Vec<f64> = vec![];

            let vcindex: usize = if tl.len() == 1 { 0 } else { 1 };
            one_vertex_components[vcindex] += 1;

            if P::HAS_PROBS {
                if tl.len() == 1 {
                    global_txp_prob = vec![1.0];
                } else {
                    let mut txp_prob_temp: Vec<(u32, f64)> = Vec::with_capacity(tl.len());
                    for (i, t) in tl.iter().enumerate() {
                        let (eq_id, umi_id) = g.from_index(*tv as usize);
                        let prob_vec = eqmap
                            .probs_for_eq_umi_tx(eq_id, umi_id, i)
                            .expect("should be a valid eq/umi pair");
                        let avg_prob = prob_vec.iter().sum::<f64>() / prob_vec.len() as f64;
                        txp_prob_temp.push((*t, avg_prob));
                    }

                    txp_prob_temp.sort_unstable_by_key(|(t, _)| *t);
                    global_txp_prob = txp_prob_temp.iter().map(|(_, p)| *p).collect();
                }
            }

            let mut global_genes: Vec<u32>;

            if gene_level_eq_map {
                global_genes = tl.to_vec();
            } else {
                global_genes = tl.iter().map(|i| tid_to_gid[*i as usize]).collect();
                global_genes.sort_unstable();
                global_genes.dedup();
            }

            // extract gene-level eqclass and increment count by 1
            assert!(
                !global_genes.is_empty(),
                "can't find representative gene(s) for a molecule"
            );

            pug_stats.total_mccs += 1;
            pug_stats.trivial_mccs += 1;
            if global_genes.len() > 1 {
                pug_stats.ambiguous_mccs += 1;
            }

            if let Some(m) = mols.as_deref_mut() {
                let (eq_id, umi_id) = g.from_index(*tv as usize);
                let (umi, reads) = eqmap.eqc_info[eq_id as usize].umis[umi_id as usize];
                m.push(umi, &global_genes, reads, 1);
            }

            // incrementing the count of the eqclass label by 1
            let eq_label_len = global_genes.len();
            let payload = gene_eqclass_hash
                .entry(global_genes)
                .or_insert(P::new(eq_label_len));
            payload.inc();
            if P::HAS_PROBS {
                payload.add_probs(&global_txp_prob);
            }
        }

        //let rand_cover = rand::thread_rng().choose(&tl)
        //    .expect("can;t get random cover");
        //identified_txps.push(*rand_cover as u32);
    }

    /*(gene_eqclass_hash,*/
    pug_stats
    //)
    /*
    let mut salmon_eqclasses = Vec::<SalmonEQClass>::new();
    for (key, val) in salmon_eqclass_hash {
    salmon_eqclasses.push(SalmonEQClass {
        labels: key,
        counts: val,
    });
    }

    let mut unique_evidence: Vec<bool> = vec![false; gid_map.len()];
    let mut no_ambiguity: Vec<bool> = vec![true; gid_map.len()];
    if is_only_cell {
    info!("Total Networks: {}", comps.len());
    let num_txp_unique_networks: usize = one_vertex_components.iter().sum();
    let num_txp_ambiguous_networks: usize = comps.len() - num_txp_unique_networks;
    info!(
        ">1 vertices Network: {}, {}%",
        num_txp_ambiguous_networks,
        num_txp_ambiguous_networks as f32 * 100.0 / comps.len() as f32
    );
    info!(
        "1 vertex Networks w/ 1 txp: {}, {}%",
        one_vertex_components[0],
        one_vertex_components[0] as f32 * 100.0 / comps.len() as f32
    );
    info!(
        "1 vertex Networks w/ >1 txp: {}, {}%",
        one_vertex_components[1],
        one_vertex_components[1] as f32 * 100.0 / comps.len() as f32
    );

    //info!("Total Predicted Molecules {}", identified_txps.len());

    // iterate and extract gene names
    let mut gene_names: Vec<String> = vec!["".to_string(); gid_map.len()];
    for (gene_name, gene_idx) in gid_map {
        gene_names[*gene_idx as usize] = gene_name.clone();
    }

    if num_bootstraps > 0 {
        //entry point for bootstrapping
        let gene_counts: Vec<Vec<f32>> = do_bootstrapping(salmon_eqclasses,
        &mut unique_evidence,
        &mut no_ambiguity,
        &num_bootstraps,
        gid_map.len(),
        only_unique);

        write_bootstraps(gene_names, gene_counts, unique_evidence,
        no_ambiguity, num_bootstraps);
        return None;
    }
    else{
        //entry point for EM
        //println!("{:?}", subsample_gene_idx);
        //println!("{:?}", &salmon_eqclasses);
        let gene_counts: Vec<f32> = optimize(salmon_eqclasses, &mut unique_evidence,
        &mut no_ambiguity, gid_map.len(), only_unique);

        write_quants(gene_names, gene_counts, unique_evidence, no_ambiguity);
        return None;
    } // end-else
    }
    else {
    Some(optimize(salmon_eqclasses,
        &mut unique_evidence,
        &mut no_ambiguity,
        gid_map.len(),
        only_unique
    ))
    }
    */
    //identified_txps
}

#[cfg(test)]
mod cellranger_umi_tests {
    // These include Cell Ranger's own mark_dups.rs test_correct_umis cases and
    // exercise the drop path (`drop_low_support = true`, i.e. cr-like).
    use super::{CorrScratch, correct_umis_cellranger};
    // 4-nt UMIs, 2-bit MSB-first, A=0 C=1 G=2 T=3
    const AAAA: u64 = 0b0000_0000;
    const AAAT: u64 = 0b0000_0011;
    const AATT: u64 = 0b0000_1111;
    const CCCC: u64 = 0b0101_0101;
    const CGCC: u64 = 0b0110_0101;

    /// cellranger mark_dups.rs test_correct_umis case 1: AAAT(g0,2) -> AAAA(g0,3); then UMI AAAA
    /// is 4 reads in g0 vs 1 in g1 on the intermediate table, so (AAAA,g1) is low-support.
    #[test]
    fn greater_count_neighbour_and_low_support() {
        let mut v = vec![(AAAA, 0, 3), (AAAT, 0, 2), (AAAA, 1, 1), (AATT, 1, 1)];
        correct_umis_cellranger(&mut v, 32, true, &mut CorrScratch::default(), None);
        assert_eq!(v, vec![(AAAA, 0, 5), (AATT, 1, 1)]);
    }

    /// case 2: equal counts -> merge into the lexicographically larger UMI (CCCC -> CGCC).
    #[test]
    fn equal_count_lexicographic_tiebreak() {
        let mut v = vec![(CCCC, 0, 1), (CGCC, 0, 1)];
        correct_umis_cellranger(&mut v, 32, true, &mut CorrScratch::default(), None);
        assert_eq!(v, vec![(CGCC, 0, 2)]);
    }

    /// no chaining: A(1) -> B(2) and B(2) -> C(3) are decided on raw counts; A's reads land on B,
    /// B's reads on C, so both B and C survive as molecules (Cell Ranger one-step relabel).
    #[test]
    fn one_step_no_chaining() {
        let a = AAAA;
        let b = AAAT;
        let c = AATT; // a~b and b~c are Hamming-1, a~c is Hamming-2
        let mut v = vec![(a, 0, 1), (b, 0, 2), (c, 0, 3)];
        correct_umis_cellranger(&mut v, 32, true, &mut CorrScratch::default(), None);
        assert_eq!(v, vec![(b, 0, 1), (c, 0, 5)]);
    }

    /// correction is per gene: a Hamming-1 neighbour in another gene does not attract reads.
    #[test]
    fn correction_is_within_gene() {
        let mut v = vec![(AAAA, 0, 1), (AAAT, 1, 5)];
        correct_umis_cellranger(&mut v, 32, true, &mut CorrScratch::default(), None);
        assert_eq!(v, vec![(AAAA, 0, 1), (AAAT, 1, 5)]);
    }

    /// Packing sanity: the integer order of MSB-first 2-bit UMIs equals lexicographic order over
    /// ACGT. The tie-break in the correction ("merge into the lexicographically larger UMI")
    /// compares the packed integers directly and relies on this.
    #[test]
    fn packing_order_is_lexicographic() {
        fn pack(s: &str) -> u64 {
            s.bytes().fold(0u64, |k, b| {
                (k << 2)
                    | match b {
                        b'A' => 0,
                        b'C' => 1,
                        b'G' => 2,
                        b'T' => 3,
                        _ => panic!("bad base {b}"),
                    }
            })
        }
        let umis = [
            "AAAA", "AAAT", "ACGT", "CAAA", "GTTT", "TAAA", "TTTA", "TTTT", "CGCC", "CCCC",
        ];
        for a in umis {
            for b in umis {
                assert_eq!(pack(a).cmp(&pack(b)), a.cmp(b), "{a} vs {b}");
            }
        }
    }

    /// Every key low-support: the correction returns an empty vector, which the callers in
    /// `resolve_num_molecules_crlike_from_vec*` must tolerate. AAAA and AAAT are Hamming-1 with
    /// one read each in genes 0 and 1, so every UMI ends up with a tied per-gene maximum.
    #[test]
    fn all_low_support_gives_empty_vec() {
        let mut v = vec![(AAAA, 0, 1), (AAAT, 0, 1), (AAAA, 1, 1), (AAAT, 1, 1)];
        correct_umis_cellranger(&mut v, 32, true, &mut CorrScratch::default(), None);
        assert!(v.is_empty());
    }
}

#[cfg(test)]
mod molecule_recording_tests {
    //! What `--dump-molecules` records from the cr-like correction and resolver.
    use super::*;
    use crate::utils::BasicEqClassPayload;
    const AAAA: u64 = 0b0000_0000;
    const AAAT: u64 = 0b0000_0011;
    const AATT: u64 = 0b0000_1111;

    fn rows(m: &CellMolecules) -> Vec<(u64, Vec<u32>, u32, u32, bool)> {
        m.iter()
            .map(|(u, l, r, n, low)| (u, l.to_vec(), r, n, low))
            .collect()
    }

    /// AAAT(g0) merges into AAAA(g0); (AAAA, g1) loses to (AAAA, g0), so UMI AAAA
    /// keeps a winner and its losing key is not a molecule of its own.
    #[test]
    fn merged_umis_are_counted_and_losing_keys_are_not_rows() {
        let mut v = vec![(AAAA, 0, 3), (AAAT, 0, 2), (AAAA, 1, 1), (AATT, 1, 1)];
        let mut cs = CorrScratch::default();
        let mut mols = CellMolecules::default();
        correct_umis_cellranger(&mut v, 32, true, &mut cs, Some(&mut mols));
        assert_eq!(v, vec![(AAAA, 0, 5), (AATT, 1, 1)]);
        assert_eq!(cs.n_umis, vec![2, 1]);
        assert!(mols.is_empty());

        let s = ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64);
        let mut h: HashMap<Vec<u32>, BasicEqClassPayload, ahash::RandomState> =
            HashMap::with_hasher(s);
        resolve_num_molecules_crlike_from_vec(&mut v, &mut h, Some(&mut mols), &cs.n_umis);
        assert_eq!(
            rows(&mols),
            vec![(AAAA, vec![0], 5, 2, false), (AATT, vec![1], 1, 1, false)]
        );
    }

    /// Both UMIs collapse into AAAT, which then ties between genes 0 and 1 and
    /// is dropped: one low-support row for the molecule, none for AAAA (whose
    /// reads all moved to AAAT).
    #[test]
    fn a_fully_dropped_umi_is_one_low_support_row() {
        let mut v = vec![(AAAA, 0, 1), (AAAT, 0, 1), (AAAA, 1, 1), (AAAT, 1, 1)];
        let mut cs = CorrScratch::default();
        let mut mols = CellMolecules::default();
        correct_umis_cellranger(&mut v, 32, true, &mut cs, Some(&mut mols));
        assert!(v.is_empty());
        assert_eq!(rows(&mols), vec![(AAAT, vec![0, 1], 2, 2, true)]);
    }

    /// cr-like-em keeps every key, so ties survive to the resolver and become
    /// one multi-gene molecule.
    #[test]
    fn em_keeps_ties_as_one_multi_gene_molecule() {
        let mut v = vec![(AAAA, 0, 2), (AAAA, 1, 2)];
        let mut cs = CorrScratch::default();
        let mut mols = CellMolecules::default();
        correct_umis_cellranger(&mut v, 32, false, &mut cs, Some(&mut mols));
        let s = ahash::RandomState::with_seeds(2u64, 7u64, 1u64, 8u64);
        let mut h: HashMap<Vec<u32>, BasicEqClassPayload, ahash::RandomState> =
            HashMap::with_hasher(s);
        resolve_num_molecules_crlike_from_vec(&mut v, &mut h, Some(&mut mols), &cs.n_umis);
        assert_eq!(rows(&mols), vec![(AAAA, vec![0, 1], 2, 1, false)]);
    }
}

#[cfg(test)]
mod umi_ham_merge_tests {
    //! Merge-specific integration test: the empty vector that
    //! `correct_umis_cellranger` can produce must flow through the resolver's
    //! empty guard without panicking on `.first().expect(...)`.
    use super::*;
    use crate::utils::BasicEqClassPayload;

    #[test]
    fn all_low_support_result_resolves_without_panic() {
        // Same all-low-support input as ygao's `all_low_support_gives_empty_vec`.
        const AAAA: u64 = 0b0000_0000;
        const AAAT: u64 = 0b0000_0011;
        let mut v = vec![(AAAA, 0u32, 1u32), (AAAT, 0, 1), (AAAA, 1, 1), (AAAT, 1, 1)];
        correct_umis_cellranger(&mut v, 32, true, &mut CorrScratch::default(), None);
        assert!(v.is_empty(), "all keys low-support -> empty");

        let mut h: HashMap<Vec<u32>, BasicEqClassPayload, ahash::RandomState> =
            HashMap::with_hasher(ahash::RandomState::with_seeds(2, 7, 1, 8));
        // Must return via the empty guard, leaving the eqclass hash empty.
        resolve_num_molecules_crlike_from_vec(&mut v, &mut h, None, &[]);
        assert!(h.is_empty(), "empty cell yields no molecules");
    }
}

#[cfg(test)]
mod umi_correction_optimization_tests {
    //! Guards for the gene-aware, allocation-free `correct_umis_cellranger`
    //! rewrite: a naive reference of the exact
    //! three-step algorithm, a property test that the optimized version matches
    //! it in both modes, the cr-like-em multi-gene-survival semantics, and the
    //! needletail encoding-order invariant the tie-break relies on.
    use super::{CorrScratch, correct_umis_cellranger};
    use std::collections::{HashMap, HashSet};

    /// Straightforward, obviously-correct reference implementation of the three
    /// steps, parameterized by `drop_low_support`. No optimization; used only to
    /// validate the optimized `correct_umis_cellranger`.
    fn naive_correct(v: &mut Vec<(u64, u32, u32)>, umi_len: u32, drop_low_support: bool) {
        if v.len() < 2 {
            return;
        }
        v.sort_unstable();
        let mut raw: Vec<(u64, u32, u32)> = Vec::new();
        for &t in v.iter() {
            if let Some(l) = raw.last_mut()
                && l.0 == t.0
                && l.1 == t.1
            {
                l.2 += t.2;
                continue;
            }
            raw.push(t);
        }
        let mut counts: HashMap<(u64, u32), u32> = HashMap::new();
        for &(u, g, c) in &raw {
            counts.insert((u, g), c);
        }
        // step 1: corrections on raw counts
        let mut corr: HashMap<(u64, u32), u64> = HashMap::new();
        for &(u, g, c) in &raw {
            let mut best = (c, u);
            for pos in 0..umi_len {
                for x in 1u64..=3 {
                    let n = u ^ (x << (2 * pos));
                    if let Some(&nc) = counts.get(&(n, g))
                        && (nc, n) > best
                    {
                        best = (nc, n);
                    }
                }
            }
            if best.1 != u {
                corr.insert((u, g), best.1);
            }
        }
        // step 2: low support on the one-read-moved table (drop path only)
        let mut low: HashSet<(u64, u32)> = HashSet::new();
        if drop_low_support {
            let mut inter = counts.clone();
            for (&(u, g), &d) in &corr {
                *inter.get_mut(&(u, g)).unwrap() -= 1;
                *inter.get_mut(&(d, g)).unwrap() += 1;
            }
            let mut iv: Vec<(u64, u32, u32)> =
                inter.iter().map(|(&(u, g), &c)| (u, g, c)).collect();
            iv.sort_unstable();
            let mut i = 0;
            while i < iv.len() {
                let mut j = i;
                while j < iv.len() && iv[j].0 == iv[i].0 {
                    j += 1;
                }
                let maxc = iv[i..j].iter().map(|t| t.2).max().unwrap();
                let tied = iv[i..j].iter().filter(|t| t.2 == maxc).count() >= 2;
                for &(u, g, c) in &iv[i..j] {
                    if tied || c < maxc {
                        low.insert((u, g));
                    }
                }
                i = j;
            }
        }
        // step 3: relabel, merge, (drop)
        let mut fin: HashMap<(u64, u32), u32> = HashMap::new();
        for &(u, g, c) in &raw {
            let d = corr.get(&(u, g)).copied().unwrap_or(u);
            *fin.entry((d, g)).or_insert(0) += c;
        }
        let mut out: Vec<(u64, u32, u32)> = fin
            .into_iter()
            .filter(|(k, _)| !low.contains(k))
            .map(|((u, g), c)| (u, g, c))
            .collect();
        out.sort_unstable();
        v.clear();
        v.extend(out);
    }

    /// The optimized `correct_umis_cellranger` must match `naive_correct` for both
    /// `drop_low_support` values, over many random small cells (covers the
    /// all-pairs small-gene-group path) plus a large single-gene case (covers the
    /// neighbour-enumeration path).
    #[test]
    fn optimized_matches_naive_reference() {
        let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut rng = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut scratch = CorrScratch::default();
        // Two UMI-length regimes: umi_len=4 exercises the radix-sort path
        // (umi_len <= 16, packed u64 key); umi_len=20 exercises the
        // sort_unstable fallback (umi does not fit the packed u64 key).
        for &(umi_len, umi_space) in &[(4u32, 256u64), (20u32, 1u64 << 24)] {
            for _ in 0..3000 {
                let nkeys = (rng() % 38 + 2) as usize;
                let mut input: Vec<(u64, u32, u32)> = Vec::with_capacity(nkeys);
                for _ in 0..nkeys {
                    let umi = rng() % umi_space;
                    let gene = (rng() % 4) as u32; // few genes -> real per-gene groups
                    let cnt = (rng() % 4 + 1) as u32;
                    input.push((umi, gene, cnt));
                }
                for &drop in &[true, false] {
                    let mut opt = input.clone();
                    correct_umis_cellranger(&mut opt, umi_len, drop, &mut scratch, None);
                    let mut nai = input.clone();
                    naive_correct(&mut nai, umi_len, drop);
                    assert_eq!(
                        opt, nai,
                        "mismatch umi_len={umi_len} drop={drop} input={input:?}"
                    );
                }
            }
        }
        // 100 distinct UMIs in one gene forces the >SMALL_GENE_GROUP path:
        // - umi_len=4 exercises the 3L HashMap fallback
        // - umi_len=12 and umi_len=32 exercise the split-half 2-probe arena
        let big: Vec<(u64, u32, u32)> =
            (0u64..100).map(|u| (u, 0u32, (u as u32 % 5) + 1)).collect();
        for &drop in &[true, false] {
            let mut opt = big.clone();
            correct_umis_cellranger(&mut opt, 4, drop, &mut scratch, None);
            let mut nai = big.clone();
            naive_correct(&mut nai, 4, drop);
            assert_eq!(opt, nai, "large-group mismatch umi_len=4 drop={drop}");
        }
        for &umi_len in &[8u32, 12, 32] {
            let mask = if umi_len == 32 {
                u64::MAX
            } else {
                (1u64 << (2 * umi_len)) - 1
            };
            let mut clustered: Vec<(u64, u32, u32)> = Vec::with_capacity(140);
            let anchors: Vec<u64> = (0..12).map(|_| rng() & mask).collect();
            for _ in 0..140 {
                let base = anchors[(rng() as usize) % anchors.len()];
                let u = if rng() % 3 != 0 {
                    let pos = (rng() as u32) % umi_len;
                    let flip = 1 + (rng() % 3);
                    base ^ (flip << (2 * pos))
                } else {
                    rng() & mask
                };
                clustered.push((u, (rng() % 2) as u32, (rng() % 6 + 1) as u32));
            }
            for &drop in &[true, false] {
                let mut opt = clustered.clone();
                correct_umis_cellranger(&mut opt, umi_len, drop, &mut scratch, None);
                let mut nai = clustered.clone();
                naive_correct(&mut nai, umi_len, drop);
                assert_eq!(
                    opt, nai,
                    "split-half large-group mismatch umi_len={umi_len} drop={drop}"
                );
            }
        }
    }

    /// cr-like drops a fully-chimeric UMI set to nothing (the winner-take-all
    /// behaviour), but cr-like-em must PRESERVE the corrected multi-gene UMI as
    /// keys in both genes so the EM can resolve it.
    #[test]
    fn crlike_em_preserves_multigene_umi_that_crlike_drops() {
        const AAAA: u64 = 0b0000_0000;
        const AAAT: u64 = 0b0000_0011; // Hamming-1 of AAAA
        let input = vec![(AAAA, 0u32, 1u32), (AAAT, 0, 1), (AAAA, 1, 1), (AAAT, 1, 1)];

        // cr-like (drop): every key is tied/chimeric on the intermediate table -> empty.
        let mut dropv = input.clone();
        correct_umis_cellranger(&mut dropv, 4, true, &mut CorrScratch::default(), None);
        assert!(dropv.is_empty(), "cr-like drops the all-chimeric cell");

        // cr-like-em (no drop): AAAA corrects into AAAT in both genes, and the
        // resulting multi-gene UMI AAAT survives (genes 0 and 1) for the EM.
        let mut keepv = input;
        correct_umis_cellranger(&mut keepv, 4, false, &mut CorrScratch::default(), None);
        assert_eq!(keepv, vec![(AAAT, 0, 2), (AAAT, 1, 2)]);
    }

    /// The tie-break compares packed UMIs as integers and relies on the *actual*
    /// needletail encoding (MSB-first, A<C<G<T) making integer order ==
    /// lexicographic order. This exercises `BitNuclKmer`, not an in-test packer.
    #[test]
    fn needletail_packing_order_is_lexicographic() {
        fn pack(s: &str) -> u64 {
            let (_, bk, _) =
                needletail::bitkmer::BitNuclKmer::new(s.as_bytes(), s.len() as u8, false)
                    .next()
                    .unwrap();
            bk.0
        }
        let umis = [
            "AAAA", "AAAT", "ACGT", "CAAA", "GTTT", "TAAA", "TTTA", "TTTT", "CGCC", "CCCC",
        ];
        for a in umis {
            for b in umis {
                assert_eq!(pack(a).cmp(&pack(b)), a.cmp(b), "{a} vs {b}");
            }
        }
    }
}

#[cfg(test)]
mod one_edit_direction_tests {
    use super::*;

    /// The historical rule, computed wide enough that it cannot wrap, for
    /// comparison on counts where it was well defined (>= 1).
    fn historical(x: u32, y: u32) -> PugEdgeType {
        let (x, y) = (x as i64, y as i64);
        if x > 2 * y - 1 {
            PugEdgeType::XToY
        } else if y > 2 * x - 1 {
            PugEdgeType::YToX
        } else {
            PugEdgeType::BiDirected
        }
    }

    /// Identical to the historical rule on every pair of valid counts.
    #[test]
    fn matches_historical_rule_on_valid_counts() {
        for x in 1..=300u32 {
            for y in 1..=300u32 {
                assert_eq!(
                    one_edit_edge_direction(x, y),
                    historical(x, y),
                    "x={x} y={y}"
                );
            }
        }
        for &(x, y) in &[
            (u32::MAX, u32::MAX),
            (u32::MAX, 1),
            (1 << 31, 1 << 30),
            (1 << 31, (1 << 30) + 1),
        ] {
            assert_eq!(
                one_edit_edge_direction(x, y),
                historical(x, y),
                "x={x} y={y}"
            );
            assert_eq!(
                one_edit_edge_direction(y, x),
                historical(y, x),
                "x={y} y={x}"
            );
        }
    }

    /// The boundary: exactly twice the reads directs the edge; one fewer does not.
    #[test]
    fn twice_the_reads_is_the_threshold() {
        assert_eq!(one_edit_edge_direction(10, 5), PugEdgeType::XToY);
        assert_eq!(one_edit_edge_direction(9, 5), PugEdgeType::BiDirected);
        assert_eq!(one_edit_edge_direction(5, 10), PugEdgeType::YToX);
        assert_eq!(one_edit_edge_direction(1, 1), PugEdgeType::BiDirected);
        assert_eq!(one_edit_edge_direction(2, 1), PugEdgeType::XToY);
    }

    /// Counts past 2^31 no longer wrap in `2 * y`.
    #[test]
    fn large_counts_do_not_overflow() {
        assert_eq!(
            one_edit_edge_direction(u32::MAX, (1 << 31) + 1),
            PugEdgeType::BiDirected
        );
        assert_eq!(
            one_edit_edge_direction(u32::MAX, 1 << 30),
            PugEdgeType::XToY
        );
    }
}

#[cfg(test)]
mod extract_graph_tests {
    use super::*;
    use crate::eq_class::EqMapEntry;
    use std::collections::BTreeSet;

    type SyntheticEc<'a> = (&'a [u32], Vec<(u64, u32)>);
    type NodeId = (u32, u32);
    type GraphSig = (BTreeSet<NodeId>, BTreeSet<(NodeId, NodeId)>);

    fn build_synthetic_eqmap(num_refs: usize, ecs: &[SyntheticEc<'_>]) -> EqMap {
        let mut eqmap = EqMap::new(
            num_refs as u32,
            crate::eq_class::EqMapType::TranscriptLevel,
            false,
        );
        eqmap.eq_label_starts.push(0);
        for (eq_num, (refs, umis)) in ecs.iter().enumerate() {
            for &r in *refs {
                eqmap.label_counts[r as usize] += 1;
            }
            eqmap.label_list_size += refs.len();
            eqmap.eq_labels.extend_from_slice(refs);
            eqmap.eq_label_starts.push(eqmap.eq_labels.len() as u32);
            eqmap.eqc_info.push(EqMapEntry {
                umis: umis.clone(),
                eq_num: eq_num as u32,
            });
        }
        eqmap.fill_ref_offsets();
        eqmap.fill_label_sizes();
        for (eq_num, (refs, _)) in ecs.iter().enumerate() {
            for &r in *refs {
                eqmap.ref_offsets[r as usize] -= 1;
                let pos = eqmap.ref_offsets[r as usize] as usize;
                eqmap.ref_labels[pos] = eq_num as u32;
            }
        }
        eqmap
    }

    fn brute_force_extract_graph(eqmap: &EqMap, pug_exact_umi: bool) -> DiGraphMap<(u32, u32), ()> {
        let mut g = DiGraphMap::<(u32, u32), ()>::new();
        for eqid in 0..eqmap.num_eq_classes() {
            for xi in 0..eqmap.eqc_info[eqid].umis.len() {
                g.add_node((eqid as u32, xi as u32));
            }
        }
        let add_pair = |g: &mut DiGraphMap<(u32, u32), ()>,
                        u: (u32, u32),
                        v: (u32, u32),
                        x: (u64, u32),
                        y: (u64, u32)| {
            let d = if pug_exact_umi {
                if x.0 == y.0 { 0 } else { usize::MAX }
            } else {
                afutils::count_diff_2_bit_packed(x.0, y.0)
            };
            if d == 0 {
                g.add_edge(u, v, ());
                g.add_edge(v, u, ());
            } else if d == 1 {
                match one_edit_edge_direction(x.1, y.1) {
                    PugEdgeType::BiDirected => {
                        g.add_edge(u, v, ());
                        g.add_edge(v, u, ());
                    }
                    PugEdgeType::XToY => {
                        g.add_edge(u, v, ());
                    }
                    PugEdgeType::YToX => {
                        g.add_edge(v, u, ());
                    }
                    PugEdgeType::NoEdge => {}
                }
            }
        };
        for eqid in 0..eqmap.num_eq_classes() {
            let u1 = &eqmap.eqc_info[eqid].umis;
            for xi in 0..u1.len() {
                for xi2 in (xi + 1)..u1.len() {
                    add_pair(
                        &mut g,
                        (eqid as u32, xi as u32),
                        (eqid as u32, xi2 as u32),
                        u1[xi],
                        u1[xi2],
                    );
                }
            }
            for eq2id in (eqid + 1)..eqmap.num_eq_classes() {
                let r1 = eqmap.refs_for_eqc(eqid as u32);
                let r2 = eqmap.refs_for_eqc(eq2id as u32);
                if !r1.iter().any(|r| r2.contains(r)) {
                    continue;
                }
                let u2 = &eqmap.eqc_info[eq2id].umis;
                for (xi, &x) in u1.iter().enumerate() {
                    for (yi, &y) in u2.iter().enumerate() {
                        add_pair(
                            &mut g,
                            (eqid as u32, xi as u32),
                            (eq2id as u32, yi as u32),
                            x,
                            y,
                        );
                    }
                }
            }
        }
        g
    }

    fn graph_signature(g: &DiGraphMap<NodeId, ()>) -> GraphSig {
        let nodes: BTreeSet<_> = g.nodes().collect();
        let edges: BTreeSet<_> = g.all_edges().map(|(a, b, _)| (a, b)).collect();
        (nodes, edges)
    }

    #[test]
    fn extract_graph_matches_brute_force_across_sizes_and_modes() {
        let log = slog::Logger::root(slog::Discard, slog::o!());
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };

        // Test short, medium, and long UMI bit-widths, including ECs both below
        // and well above the split-half / hash-probing crossover thresholds.
        for &(umi_len, n_large, n_small) in &[
            (4u32, 180usize, 15usize),
            (8, 120, 20),
            (10, 260, 25),
            (16, 340, 10),
            (32, 120, 15),
        ] {
            let mask = if umi_len == 32 {
                u64::MAX
            } else {
                (1u64 << (2 * umi_len)) - 1
            };
            // Generate UMIs with clustered 1-edit neighbors so edges are dense.
            let mut gen_ec_umis = |n: usize| -> Vec<(u64, u32)> {
                let mut set = BTreeSet::new();
                let mut anchors = Vec::new();
                for _ in 0..16 {
                    anchors.push(next() & mask);
                }
                while set.len() < n {
                    let base = anchors[(next() as usize) % anchors.len()];
                    let u = if next() % 3 == 0 {
                        let pos = (next() as u32) % umi_len;
                        let flip = 1 + (next() % 3);
                        base ^ (flip << (2 * pos))
                    } else if next() % 2 == 0 {
                        next() & mask
                    } else {
                        base
                    };
                    set.insert(u);
                }
                set.into_iter()
                    .map(|u| (u, 1 + (next() as u32 % 12)))
                    .collect()
            };

            let u0 = gen_ec_umis(n_large);
            let u1 = gen_ec_umis(n_large - 20);
            let u2 = gen_ec_umis(n_small);
            let u3 = gen_ec_umis(n_large / 2);

            let eqmap = build_synthetic_eqmap(
                6,
                &[
                    (&[0, 1], u0),
                    (&[1, 2], u1),
                    (&[0, 2, 3], u2),
                    (&[4, 5], u3), // disjoint component
                ],
            );

            for pug_exact in [false, true] {
                let got = extract_graph(&eqmap, pug_exact, &log);
                let expected = brute_force_extract_graph(&eqmap, pug_exact);
                assert_eq!(
                    graph_signature(&got),
                    graph_signature(&expected),
                    "graph mismatch for umi_len={umi_len}, pug_exact={pug_exact}"
                );
            }
        }
    }

    #[test]
    fn extract_graph_handles_all_zero_umis_and_duplicate_umi_fallback() {
        let log = slog::Logger::root(slog::Discard, slog::o!());
        // Synthetic non-deduplicated EC + all-zero UMIs.
        let eqmap = build_synthetic_eqmap(
            2,
            &[
                (&[0], vec![(0, 3); 160]),
                (&[0, 1], vec![(0, 1), (0, 5), (1, 2)]),
            ],
        );
        for pug_exact in [false, true] {
            let got = extract_graph(&eqmap, pug_exact, &log);
            let expected = brute_force_extract_graph(&eqmap, pug_exact);
            assert_eq!(
                graph_signature(&got),
                graph_signature(&expected),
                "fallback mismatch for pug_exact={pug_exact}"
            );
        }
    }

    #[test]
    #[ignore = "microbenchmark comparing O(3L) hash probing vs brute force on deep ECs"]
    fn extract_graph_deep_ec_scaling_bench() {
        let log = slog::Logger::root(slog::Discard, slog::o!());
        let umi_len = 12u32;
        let mask = (1u64 << (2 * umi_len)) - 1;
        for &n in &[250usize, 1000, 2000, 4000] {
            let mut state = 0x1234_5678_9abc_def0u64 ^ (n as u64);
            let mut next = || {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                state
            };
            let mut make_umis = |k: usize| -> Vec<(u64, u32)> {
                let mut set = BTreeSet::new();
                while set.len() < k {
                    set.insert(next() & mask);
                }
                set.into_iter()
                    .map(|u| (u, 1 + (next() as u32 % 8)))
                    .collect()
            };
            let eqmap = build_synthetic_eqmap(2, &[(&[0, 1], make_umis(n)), (&[1], make_umis(n))]);

            let t0 = std::time::Instant::now();
            let g_opt = extract_graph(&eqmap, false, &log);
            let dt_opt = t0.elapsed();

            let t1 = std::time::Instant::now();
            let g_bf = brute_force_extract_graph(&eqmap, false);
            let dt_bf = t1.elapsed();

            assert_eq!(g_opt.node_count(), g_bf.node_count());
            assert_eq!(g_opt.edge_count(), g_bf.edge_count());
            println!(
                "U={n:4} (2 overlapping ECs, L=12): O(3L)={:.2}ms vs brute_force={:.2}ms (speedup={:.1}x, edges={})",
                dt_opt.as_secs_f64() * 1e3,
                dt_bf.as_secs_f64() * 1e3,
                dt_bf.as_secs_f64() / dt_opt.as_secs_f64(),
                g_opt.edge_count(),
            );
        }
    }
}
