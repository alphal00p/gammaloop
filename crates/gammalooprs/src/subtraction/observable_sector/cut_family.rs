//! Topology of an ordered cross-free cut family: IR-connectivity (Section 2.2) and the reduced
//! graphs `G_J` and `G^o_J` (Section 2.3).

use std::collections::{BTreeMap, BTreeSet};
use std::mem;

use linnet::half_edge::involution::{EdgeIndex, HedgePair};
use linnet::half_edge::nodestore::NodeStorageOps;
use linnet::half_edge::subgraph::{Inclusion, ModifySubSet, SuBitGraph, SubSetLike, SubSetOps};
use linnet::half_edge::{HedgeGraph, NodeIndex};
use thiserror::Error;
use typed_index_collections::TiVec;

use crate::graph::{FinalizedCut, FinalizedTopologyThresholdCandidate};

use super::cut_mask::{CutMask, FamilyCutId};
use super::sector_plan::IrConnectivity;

/// The two half-edge sides of one cut, as recorded by FeynKit finalization.
///
/// `left` holds every half-edge attached to a vertex on the initial-state side and `right` every
/// half-edge attached to the other vertices; paired external edges belong to neither.
#[derive(Clone, Copy, Debug)]
pub struct CutSides<'a> {
    pub left: &'a SuBitGraph,
    pub right: &'a SuBitGraph,
}

impl<'a> From<&'a FinalizedCut> for CutSides<'a> {
    fn from(cut: &'a FinalizedCut) -> Self {
        Self {
            left: &cut.left,
            right: &cut.right,
        }
    }
}

impl<'a> From<&'a FinalizedTopologyThresholdCandidate> for CutSides<'a> {
    fn from(cut: &'a FinalizedTopologyThresholdCandidate) -> Self {
        Self {
            left: &cut.left,
            right: &cut.right,
        }
    }
}

/// Why a list of cut sides does not form an ordered cross-free family.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum CutFamilyError {
    #[error("a cut family must contain at least one cut")]
    Empty,
    #[error("a cut family holds at most {max} cuts, not {count}", max = CutMask::MAX_CUTS)]
    TooManyCuts { count: usize },
    #[error("input cut {input} has overlapping left and right sides")]
    OverlappingSides { input: usize },
    #[error("input cut {input} partitions a different set of half-edges than input cut 0")]
    DifferentUniverse { input: usize },
    #[error("input cut {input} splits the half-edges of a vertex between its two sides")]
    SplitVertex { input: usize },
    #[error("input cut {input} crosses no edge")]
    NoCutEdge { input: usize },
    #[error("input cuts {first} and {second} cross or coincide; the family must be a strict chain")]
    NotCrossFree { first: usize, second: usize },
    #[error("a vertex between the first and last cut carries an edge outside the cut universe")]
    ExternalBetweenCuts,
    #[error("input cut {input} names edge {edge}, which is not an internal edge of the graph")]
    NotInternalEdge { input: usize, edge: usize },
    #[error("input cut {input} names edge {edge}, which does not separate its two sides")]
    EdgeWithinSide { input: usize, edge: usize },
}

/// The incoming and outgoing parton counts of one connected sub-process left between two cuts.
///
/// Edges of the earlier cut entering the sub-process are incoming, edges of the later cut leaving
/// it are outgoing. Edges crossing both cuts are spectators and attach to no sub-process.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SubProcess {
    pub incoming: usize,
    pub outgoing: usize,
}

impl SubProcess {
    /// Whether the sub-process is a `1 -> N` splitting.
    #[must_use]
    pub fn is_splitting(self) -> bool {
        self.incoming == 1
    }

    /// Whether the sub-process is an `N -> 1` merging.
    #[must_use]
    pub fn is_merging(self) -> bool {
        self.outgoing == 1
    }

    /// Whether two cuts separated by `sub_processes` are IR-connected.
    ///
    /// The paper requires the sub-processes left between the two cuts to be all `1 -> N` or all
    /// `N -> 1`. A `2 -> 2` process, or a simultaneous `1 -> 2` and `2 -> 1`, disconnects them.
    /// A `1 -> 1` propagator insertion satisfies both alternatives.
    #[must_use]
    pub fn connect(sub_processes: &[Self]) -> bool {
        !sub_processes.is_empty()
            && (sub_processes.iter().all(|process| process.is_splitting())
                || sub_processes.iter().all(|process| process.is_merging()))
    }
}

/// The graphs `G_J` and `G^o_J` complementary to a set of cuts `J`.
///
/// `G_J` keeps every internal edge not crossed by a cut of `J`. Removing its bridges leaves the
/// one-particle-irreducible remainder `G^o_J`, whose loop momenta are the coordinates in which the
/// non-pinched thresholds of the cuts in `J` are subtracted.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReducedGraph {
    cuts: CutMask,
    reduced: SuBitGraph,
    bridges: SuBitGraph,
    one_particle_irreducible: SuBitGraph,
    loop_count: usize,
}

impl ReducedGraph {
    /// The cut set `J`.
    #[must_use]
    pub fn cuts(&self) -> CutMask {
        self.cuts
    }

    /// `G_J`, the internal edges crossed by no cut of `J`.
    #[must_use]
    pub fn reduced(&self) -> &SuBitGraph {
        &self.reduced
    }

    /// The bridges of `G_J`.
    #[must_use]
    pub fn bridges(&self) -> &SuBitGraph {
        &self.bridges
    }

    /// `G^o_J`, which is `G_J` without its bridges.
    #[must_use]
    pub fn one_particle_irreducible(&self) -> &SuBitGraph {
        &self.one_particle_irreducible
    }

    /// The number of independent loops of `G^o_J`.
    #[must_use]
    pub fn loop_count(&self) -> usize {
        self.loop_count
    }
}

/// An ordered cross-free family of s-channel Cutkosky cuts of one forward-scattering graph.
///
/// Cross-free s-channel cuts form a chain of nested initial-state vertex sets. Construction sorts
/// the input cuts along that chain: [`FamilyCutId`] `0` is the cut closest to the initial state.
/// The original input positions remain available through [`Self::input_position`].
///
/// The family stores half-edge sets only, so the same value describes the cuts for any graph
/// sharing the half-edge numbering it was built from.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CutFamily {
    universe: SuBitGraph,
    left_sides: TiVec<FamilyCutId, SuBitGraph>,
    cut_hedges: TiVec<FamilyCutId, SuBitGraph>,
    input_positions: TiVec<FamilyCutId, usize>,
}

impl CutFamily {
    /// Order and validate a cross-free family of cuts of `graph`.
    ///
    /// # Errors
    ///
    /// Returns [`CutFamilyError`] when the sides do not partition one common set of half-edges
    /// into vertex-respecting halves, when a cut crosses no edge, when two cuts cross or
    /// coincide, when the family exceeds [`CutMask::MAX_CUTS`], or when an external edge
    /// attaches between the first and last cut.
    pub fn try_new<'a, E, V, H, N: NodeStorageOps<NodeData = V>>(
        graph: &HedgeGraph<E, V, H, N>,
        cuts: impl IntoIterator<Item = CutSides<'a>>,
    ) -> Result<Self, CutFamilyError> {
        Self::build(graph, cuts, true)
    }

    /// Order and validate the forward-flowing cuts of one CFF orientation as a cut poset under
    /// initial-state side inclusion (`a.left ⊂ b.left`).
    ///
    /// At two loops and beyond, a single acyclic orientation can support multiple CFF terms whose
    /// cuts cross each other. Crossing cuts never co-occur in the same CFF denominator product
    /// (so neither is a threshold of the other) and are ordered topologically by `left.n_included()`.
    /// Duplicate (coinciding) cuts are still rejected.
    pub(crate) fn try_new_poset<'a, E, V, H, N: NodeStorageOps<NodeData = V>>(
        graph: &HedgeGraph<E, V, H, N>,
        cuts: impl IntoIterator<Item = CutSides<'a>>,
    ) -> Result<Self, CutFamilyError> {
        Self::build(graph, cuts, false)
    }

    fn build<'a, E, V, H, N: NodeStorageOps<NodeData = V>>(
        graph: &HedgeGraph<E, V, H, N>,
        cuts: impl IntoIterator<Item = CutSides<'a>>,
        require_chain: bool,
    ) -> Result<Self, CutFamilyError> {
        let cuts = cuts.into_iter().collect::<Vec<_>>();
        let Some(first) = cuts.first() else {
            return Err(CutFamilyError::Empty);
        };
        if cuts.len() > CutMask::MAX_CUTS {
            return Err(CutFamilyError::TooManyCuts { count: cuts.len() });
        }
        let universe = first.left.union(first.right);
        for (input, sides) in cuts.iter().enumerate() {
            if !sides.left.empty_intersection(sides.right) {
                return Err(CutFamilyError::OverlappingSides { input });
            }
            if sides.left.union(sides.right) != universe {
                return Err(CutFamilyError::DifferentUniverse { input });
            }
            let splits_vertex = sides.left.included_iter().any(|hedge| {
                graph
                    .iter_crown(graph.node_id(hedge))
                    .any(|other| sides.right.includes(&other))
            });
            if splits_vertex {
                return Err(CutFamilyError::SplitVertex { input });
            }
        }

        let mut order = (0..cuts.len()).collect::<Vec<_>>();
        order.sort_by_key(|&input| cuts[input].left.n_included());
        if require_chain {
            for pair in order.windows(2) {
                let (inner, outer) = (cuts[pair[0]].left, cuts[pair[1]].left);
                if inner == outer || !outer.includes(inner) {
                    return Err(CutFamilyError::NotCrossFree {
                        first: pair[0].min(pair[1]),
                        second: pair[0].max(pair[1]),
                    });
                }
            }
        } else {
            for i in 0..order.len() {
                for j in (i + 1)..order.len() {
                    if cuts[order[i]].left == cuts[order[j]].left {
                        return Err(CutFamilyError::NotCrossFree {
                            first: order[i].min(order[j]),
                            second: order[i].max(order[j]),
                        });
                    }
                }
            }
        }

        let mut cut_hedges = TiVec::with_capacity(order.len());
        for &input in &order {
            let sides = cuts[input];
            let mut crossed: SuBitGraph = graph.empty_subgraph();
            for hedge in sides.left.included_iter() {
                let partner = graph.inv(hedge);
                if sides.right.includes(&partner) {
                    crossed.add(hedge);
                    crossed.add(partner);
                }
            }
            if crossed.is_empty() {
                return Err(CutFamilyError::NoCutEdge { input });
            }
            cut_hedges.push(crossed);
        }

        let family = Self {
            universe,
            left_sides: order
                .iter()
                .map(|&input| cuts[input].left.clone())
                .collect(),
            cut_hedges,
            input_positions: order.into_iter().collect(),
        };
        family.check_no_external_between_cuts(graph)?;
        Ok(family)
    }

    /// Order and validate a cross-free family of cuts given by the internal edges they cross,
    /// as DOT `threshold_counterterms` metadata names its cuts.
    ///
    /// The initial-state side of each cut holds the vertices reached from `initial_state`
    /// without crossing one of its edges. Every internal (paired) edge belongs to the cut
    /// universe; dangling external half-edges belong to neither side.
    ///
    /// # Errors
    ///
    /// Returns [`CutFamilyError::NotInternalEdge`] for an edge that is not internal,
    /// [`CutFamilyError::EdgeWithinSide`] for an edge whose endpoints stay connected without
    /// it, and the errors of [`Self::try_new`].
    ///
    /// # Panics
    ///
    /// Panics if `initial_state` is not a vertex of `graph`.
    pub fn try_from_crossed_edges<E, V, H, N: NodeStorageOps<NodeData = V>>(
        graph: &HedgeGraph<E, V, H, N>,
        initial_state: NodeIndex,
        cuts: impl IntoIterator<Item = impl IntoIterator<Item = EdgeIndex>>,
    ) -> Result<Self, CutFamilyError> {
        let internal_edges = graph
            .iter_edges()
            .filter_map(|(pair, edge, _)| match pair {
                HedgePair::Paired { source, sink } => Some((edge, [source, sink])),
                HedgePair::Unpaired { .. } | HedgePair::Split { .. } => None,
            })
            .collect::<BTreeMap<_, _>>();
        let sides = cuts
            .into_iter()
            .enumerate()
            .map(|(input, crossed)| {
                let crossed = crossed.into_iter().collect::<BTreeSet<_>>();
                if let Some(edge) = crossed
                    .iter()
                    .find(|edge| !internal_edges.contains_key(edge))
                {
                    return Err(CutFamilyError::NotInternalEdge {
                        input,
                        edge: edge.0,
                    });
                }
                let mut components = VertexComponents::new(graph.n_nodes());
                for (edge, hedges) in &internal_edges {
                    if !crossed.contains(edge) {
                        components.join(graph.node_id(hedges[0]).0, graph.node_id(hedges[1]).0);
                    }
                }
                let initial_root = components.root(initial_state.0);
                let mut left: SuBitGraph = graph.empty_subgraph();
                let mut right: SuBitGraph = graph.empty_subgraph();
                for hedge in internal_edges.values().flatten() {
                    if components.root(graph.node_id(*hedge).0) == initial_root {
                        left.add(*hedge);
                    } else {
                        right.add(*hedge);
                    }
                }
                if let Some(edge) = crossed.iter().find(|edge| {
                    let [source, sink] = internal_edges[edge];
                    left.includes(&source) == left.includes(&sink)
                }) {
                    return Err(CutFamilyError::EdgeWithinSide {
                        input,
                        edge: edge.0,
                    });
                }
                Ok((left, right))
            })
            .collect::<Result<Vec<_>, _>>()?;
        Self::try_new(
            graph,
            sides.iter().map(|(left, right)| CutSides { left, right }),
        )
    }

    fn check_no_external_between_cuts<E, V, H, N: NodeStorageOps<NodeData = V>>(
        &self,
        graph: &HedgeGraph<E, V, H, N>,
    ) -> Result<(), CutFamilyError> {
        for earlier in self.all_cuts().iter() {
            for later in self.all_cuts().iter() {
                if !self.precedes(earlier, later) {
                    continue;
                }
                let between = self.left_sides[later].subtract(&self.left_sides[earlier]);
                let external = between.included_iter().any(|hedge| {
                    graph
                        .iter_crown(graph.node_id(hedge))
                        .any(|other| !self.universe.includes(&other) || graph.inv(other) == other)
                });
                if external {
                    return Err(CutFamilyError::ExternalBetweenCuts);
                }
            }
        }
        Ok(())
    }

    /// Whether `earlier` lies strictly on the initial-state side of `later` (`earlier.left ⊂ later.left`).
    #[must_use]
    pub fn precedes(&self, earlier: FamilyCutId, later: FamilyCutId) -> bool {
        earlier != later && self.left_sides[later].includes(&self.left_sides[earlier])
    }

    /// Whether `first` and `second` are comparable in the cut partial order (either coincides or
    /// one lies strictly on the initial-state side of the other).
    #[must_use]
    pub fn are_comparable(&self, first: FamilyCutId, second: FamilyCutId) -> bool {
        first == second || self.precedes(first, second) || self.precedes(second, first)
    }

    /// Subset of `cuts` comparable to `cut` (equals `cuts` whenever the family is a strict chain).
    #[must_use]
    pub fn comparable_subset(&self, cuts: CutMask, cut: FamilyCutId) -> CutMask {
        cuts.iter()
            .filter(|&other| self.are_comparable(other, cut))
            .collect()
    }

    /// The number of cuts in the family.
    #[must_use]
    pub fn len(&self) -> usize {
        self.left_sides.len()
    }

    /// Whether the family is empty; a validated family never is.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.left_sides.is_empty()
    }

    /// Every cut of the family.
    #[must_use]
    pub fn all_cuts(&self) -> CutMask {
        CutMask::all(self.len())
    }

    /// The position of `cut` in the list passed to [`Self::try_new`].
    #[must_use]
    pub fn input_position(&self, cut: FamilyCutId) -> usize {
        self.input_positions[cut]
    }

    /// The half-edges attached to the vertices on the initial-state side of `cut`.
    #[must_use]
    pub fn initial_state_side(&self, cut: FamilyCutId) -> &SuBitGraph {
        &self.left_sides[cut]
    }

    /// Both half-edges of every edge crossed by `cut`.
    #[must_use]
    pub fn cut_hedges(&self, cut: FamilyCutId) -> &SuBitGraph {
        &self.cut_hedges[cut]
    }

    /// The connected sub-processes left between two distinct cuts once the edges of both are
    /// deleted, in no particular order.
    ///
    /// The vertices strictly between the cuts are grouped by the internal edges joining them.
    /// Shared spectator edges cross both cuts, attach to no such vertex and are ignored.
    ///
    /// # Panics
    ///
    /// Panics if `first == second`.
    #[must_use]
    pub fn sub_processes<E, V, H, N: NodeStorageOps<NodeData = V>>(
        &self,
        graph: &HedgeGraph<E, V, H, N>,
        first: FamilyCutId,
        second: FamilyCutId,
    ) -> Vec<SubProcess> {
        assert_ne!(first, second, "sub-processes need two distinct cuts");
        let (earlier, later) = if self.precedes(first, second) {
            (first, second)
        } else if self.precedes(second, first) {
            (second, first)
        } else {
            return Vec::new();
        };
        let earlier_left = &self.left_sides[earlier];
        let sandwich = self.left_sides[later].subtract(earlier_left);

        let mut components = VertexComponents::new(graph.n_nodes());
        for hedge in sandwich.included_iter() {
            let partner = graph.inv(hedge);
            if sandwich.includes(&partner) {
                components.join(graph.node_id(hedge).0, graph.node_id(partner).0);
            }
        }
        let mut processes = BTreeMap::<usize, SubProcess>::new();
        for hedge in sandwich.included_iter() {
            let process = processes
                .entry(components.root(graph.node_id(hedge).0))
                .or_default();
            let partner = graph.inv(hedge);
            if sandwich.includes(&partner) {
                continue;
            }
            // Construction guarantees that the partner of a boundary half-edge lies in the
            // universe, so it is either left of the earlier or right of the later cut.
            if earlier_left.includes(&partner) {
                process.incoming += 1;
            } else {
                process.outgoing += 1;
            }
        }
        processes.into_values().collect()
    }

    /// Whether two distinct cuts are IR-connected (see [`SubProcess::connect`]).
    ///
    /// # Panics
    ///
    /// Panics if `first == second`.
    #[must_use]
    pub fn are_ir_connected<E, V, H, N: NodeStorageOps<NodeData = V>>(
        &self,
        graph: &HedgeGraph<E, V, H, N>,
        first: FamilyCutId,
        second: FamilyCutId,
    ) -> bool {
        SubProcess::connect(&self.sub_processes(graph, first, second))
    }

    /// The pairwise IR-connectivity graph of the family.
    #[must_use]
    pub fn ir_connectivity<E, V, H, N: NodeStorageOps<NodeData = V>>(
        &self,
        graph: &HedgeGraph<E, V, H, N>,
    ) -> IrConnectivity {
        let mut neighbours = vec![CutMask::EMPTY; self.len()];
        for first in self.all_cuts().iter() {
            for second in self.all_cuts().iter().filter(|second| *second > first) {
                if self.are_ir_connected(graph, first, second) {
                    neighbours[first.0].insert(second);
                    neighbours[second.0].insert(first);
                }
            }
        }
        IrConnectivity::from_symmetric_neighbours(neighbours.into_iter().collect())
    }

    /// The reduced graphs `G_J` and `G^o_J` for the cut set `cuts`.
    #[must_use]
    pub fn reduced_graph<E, V, H, N: NodeStorageOps<NodeData = V>>(
        &self,
        graph: &HedgeGraph<E, V, H, N>,
        cuts: CutMask,
    ) -> ReducedGraph {
        let mut deleted: SuBitGraph = graph.empty_subgraph();
        for cut in cuts.iter() {
            deleted.union_with(&self.cut_hedges[cut]);
        }
        self.reduced_graph_excluding(graph, cuts, &deleted)
    }

    /// The reduced graphs `G_J` and `G^o_J` after deleting an explicit set of cut half-edges
    /// (used for merged cut groups whose residue fixes every member cut's edges).
    #[must_use]
    pub(crate) fn reduced_graph_excluding<E, V, H, N: NodeStorageOps<NodeData = V>>(
        &self,
        graph: &HedgeGraph<E, V, H, N>,
        cuts: CutMask,
        deleted_hedges: &SuBitGraph,
    ) -> ReducedGraph {
        let reduced = self.universe.subtract(deleted_hedges);
        let bridges = graph.bridges_of(&reduced);
        let one_particle_irreducible = reduced.subtract(&bridges);
        let loop_count = graph.cyclotomatic_number(&one_particle_irreducible);
        ReducedGraph {
            cuts,
            reduced,
            bridges,
            one_particle_irreducible,
            loop_count,
        }
    }

    /// Whether `cut` crosses an edge of `reduced`'s one-particle-irreducible graph.
    #[must_use]
    pub fn crosses(&self, cut: FamilyCutId, reduced: &ReducedGraph) -> bool {
        !self.cut_hedges[cut].empty_intersection(&reduced.one_particle_irreducible)
    }

    /// The cuts crossing `reduced`'s one-particle-irreducible graph.
    #[must_use]
    pub fn crossing_cuts(&self, reduced: &ReducedGraph) -> CutMask {
        self.all_cuts()
            .iter()
            .filter(|&cut| self.crosses(cut, reduced))
            .collect()
    }
}

/// Union-find over vertex positions, used to group the vertices between two cuts.
struct VertexComponents {
    parents: Vec<usize>,
}

impl VertexComponents {
    fn new(vertex_count: usize) -> Self {
        Self {
            parents: (0..vertex_count).collect(),
        }
    }

    fn root(&mut self, vertex: usize) -> usize {
        let mut root = vertex;
        while self.parents[root] != root {
            root = self.parents[root];
        }
        let mut current = vertex;
        while self.parents[current] != root {
            current = mem::replace(&mut self.parents[current], root);
        }
        root
    }

    fn join(&mut self, first: usize, second: usize) {
        let (first, second) = (self.root(first), self.root(second));
        self.parents[first.max(second)] = first.min(second);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sub_process_classification_follows_the_paper_examples() {
        let process = |incoming, outgoing| SubProcess { incoming, outgoing };
        // q -> q g g and g qbar -> qbar connect their cuts.
        assert!(SubProcess::connect(&[process(1, 3)]));
        assert!(SubProcess::connect(&[process(2, 1)]));
        // Several splittings, or a splitting beside a propagator insertion, also connect.
        assert!(SubProcess::connect(&[process(1, 2), process(1, 1)]));
        assert!(SubProcess::connect(&[process(3, 1), process(2, 1)]));
        // q -> q g beside g qbar -> qbar, and g qbar -> g qbar, do not.
        assert!(!SubProcess::connect(&[process(1, 2), process(2, 1)]));
        assert!(!SubProcess::connect(&[process(2, 2)]));
        assert!(!SubProcess::connect(&[]));
    }
}
