//! The loop-momentum basis of the BMHV forest
//! ([`BmhvSchemeSettings::loop_momentum_rule`](crate::uv::BmhvSchemeSettings::loop_momentum_rule)).
//!
//! The value of a graph's forest does not depend on its loop-momentum basis;
//! its cost under the BMHV scheme does, by factors of ten and more. Every
//! momentum that a numerator writes is a sum over the basis, and every term of
//! the Taylor step of a divergent subgraph is a derivative with respect to a
//! momentum that flows into it; both multiply the terms that the Taylor step,
//! the tensor reduction, Vakint and the Dirac algebra after the integration
//! carry. With the rule on, [`crate::uv::evaluation::evaluate_forest`] gives
//! the forest the basis of the graph's internal lines with the smallest
//! [`RoutingCost`] (every spanning tree is a candidate; ties keep the graph's
//! own basis, then the smallest chord ids). The external lines keep their
//! signatures, so the keys are written in the same variables. The
//! conventional scheme and the rule off keep the graph's basis.
//!
//! The cost follows the forest's own routing: the graph is the forest's
//! root, and every divergent proper subgraph is expanded on the sub-basis the
//! forest builds for it from the graph's basis (`try_compatible_sub_lmb`).
//! A parent whose sub-basis does not span an inserted child is routed by the
//! local Taylor step on a basis of its own (`uv_lmb` in
//! `uv/approx/local_4d.rs`), which the graph's basis does not choose; such
//! pairs are counted. Candidates are every spanning tree of the internal
//! lines with its chords in every order (the order decides which chords a
//! sub-basis keeps). The estimates are counts of terms, not times.

use std::collections::{BTreeMap, BTreeSet};

use eyre::{Result, eyre};
use itertools::Itertools;
use linnet::half_edge::{
    NodeIndex,
    involution::{EdgeIndex, HedgePair},
    subgraph::{Inclusion, InternalSubGraph, ModifySubSet, SuBitGraph, SubSetLike, SubSetOps},
};
use symbolica::{
    atom::{AtomCore, AtomView},
    function,
};
use tracing::{debug, warn};

use crate::{
    graph::{Graph, LMBext, LoopMomentumBasis, lmb::LMBwithEdges},
    model::Model,
    momentum::SignOrZero,
    momentum::sample::LoopIndex,
    utils::{GS, W_},
    uv::{DivergentWithoutBasis, UVgenerationSettings, UltravioletGraph},
};

/// What a loop-momentum basis costs the BMHV forest, compared field by field
/// in this order (smaller is cheaper).
///
/// Every estimate is `N x binomial(X + D, D)` for a subgraph `S` on a basis:
/// `N` the number of terms of the product of the momenta that the numerators
/// of the lines and vertices of `S` write (`Q(e, ..)`, each a sum of its
/// nonzero entries on the basis), `X` the nonzero entries of momenta flowing
/// into `S` on its lines (what its Taylor step expands in), `D` the degree of
/// divergence of `S` (the order of that step).
///
/// - `root`: the estimate of the graph on the basis (the root of the forest,
///   whose integrated counterterm dominates the forest's cost);
/// - `fallbacks`: the (parent, child) pairs of divergent subgraphs whose
///   parent sub-basis does not span the child, which the local Taylor step
///   then routes on the first basis of the parent that does (`uv_lmb`);
/// - `children`: the estimates of the divergent proper subgraphs on the
///   sub-bases the forest builds for them (`try_compatible_sub_lmb`);
/// - `insertion`: the entries of the momenta written at an insertion vertex
///   (the hatted momenta of the breaking vertices);
/// - `entries`: the nonzero entries of every internal line's momentum;
/// - `pairs`: the estimates of every parent with a divergent child replaced by
///   its counterterm, on the parent's sub-basis.
///
/// ```
/// use gammalooprs::uv::bmhv_routing::RoutingCost;
///
/// // The root estimate decides first: a basis with the smaller root term is
/// // the cheaper one, whatever the later fields say.
/// let routed = RoutingCost { root: 6, fallbacks: 1, children: 40, insertion: 5, entries: 30, pairs: 9 };
/// let given = RoutingCost { root: 120, fallbacks: 0, children: 2, insertion: 3, entries: 10, pairs: 1 };
/// assert!(routed < given);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct RoutingCost {
    pub root: u128,
    pub fallbacks: usize,
    pub children: u128,
    pub insertion: usize,
    pub entries: usize,
    pub pairs: u128,
}

/// A divergent subgraph of the forest.
struct Divergent {
    subgraph: InternalSubGraph,
    lines: BTreeSet<EdgeIndex>,
    nodes: BTreeSet<NodeIndex>,
    dod: u32,
}

/// The graph's data that the cost of a basis depends on.
struct RoutingData {
    /// Internal (paired, not dummy) edges.
    internal: Vec<EdgeIndex>,
    /// The divergent subgraphs of the forest (the graph itself included when
    /// it is divergent).
    divergent: Vec<Divergent>,
    /// The pairs `(parent, child)` of divergent subgraphs, child inside parent.
    pairs: Vec<(usize, usize)>,
    /// The graph itself (every internal line and vertex) with the degree of
    /// the forest's root (zero when the graph is not divergent).
    root: Divergent,
    /// Every momentum `Q(e, ..)` written in a numerator: the momentum's edge,
    /// the line or vertex whose numerator writes it, and whether that is an
    /// insertion vertex.
    written: Vec<(EdgeIndex, Owner, bool)>,
}

#[derive(Clone, Copy)]
enum Owner {
    Line(EdgeIndex),
    Vertex(NodeIndex),
}

impl RoutingData {
    fn new(
        graph: &Graph,
        model: &Model,
        settings: &UVgenerationSettings,
        insertion_roles: &BTreeSet<String>,
    ) -> Result<Self, DivergentWithoutBasis> {
        let internal: Vec<EdgeIndex> = graph
            .underlying
            .iter_edges()
            .filter(|(pair, _, data)| pair.is_paired() && !data.data.is_dummy)
            .map(|(_, edge, _)| edge)
            .collect();
        let mut root = graph.full_filter();
        root.subtract_with(&graph.initial_state_cut.left);
        let divergent: Vec<Divergent> = graph
            .classified_spinneys(&root, model, settings, &graph.loop_momentum_basis)?
            .into_iter()
            .filter(|spinney| !spinney.subgraph.filter.is_empty())
            .map(|spinney| {
                let lines = graph
                    .underlying
                    .iter_edges_of(&spinney.subgraph.filter)
                    .filter(|(pair, _, _)| pair.is_paired())
                    .map(|(_, edge, _)| edge)
                    .collect();
                let nodes = graph
                    .underlying
                    .iter_nodes_of(&spinney.subgraph.filter)
                    .map(|(node, _, _)| node)
                    .collect();
                Divergent {
                    dod: u32::try_from(spinney.dod.max(0)).unwrap_or(0),
                    subgraph: spinney.subgraph,
                    lines,
                    nodes,
                }
            })
            .collect();
        let mut pairs = Vec::new();
        for (p, parent) in divergent.iter().enumerate() {
            for (c, child) in divergent.iter().enumerate() {
                if c != p && child.lines.is_subset(&parent.lines) && child.lines != parent.lines {
                    pairs.push((p, c));
                }
            }
        }
        let mut root_filter: SuBitGraph = graph.underlying.empty_subgraph();
        for &edge in &internal {
            root_filter.add(graph[&edge].1);
        }
        let all_lines: BTreeSet<EdgeIndex> = internal.iter().copied().collect();
        let root = Divergent {
            dod: divergent
                .iter()
                .find(|s| s.lines == all_lines)
                .map_or(0, |s| s.dod),
            subgraph: InternalSubGraph::cleaned_filter_optimist(root_filter, &graph.underlying),
            lines: all_lines,
            nodes: graph
                .underlying
                .iter_nodes()
                .map(|(node, _, _)| node)
                .collect(),
        };
        let mut written = Vec::new();
        for (_, edge, data) in graph.underlying.iter_edges() {
            momenta_written(
                data.data.num.value.as_view(),
                Owner::Line(edge),
                false,
                &mut written,
            );
        }
        for (node, _, vertex) in graph.underlying.iter_nodes() {
            let at_insertion = vertex
                .vertex_rule
                .and_then(|id| model.vertex_rule_by_id(id).ok())
                .is_some_and(|rule| {
                    matches!(serde_json::to_value(rule.role),
                        Ok(serde_json::Value::String(role)) if insertion_roles.contains(&role))
                });
            momenta_written(
                vertex.num.value.as_view(),
                Owner::Vertex(node),
                at_insertion,
                &mut written,
            );
        }
        Ok(Self {
            internal,
            divergent,
            pairs,
            root,
            written,
        })
    }

    /// The estimated terms `N x binomial(X + D, D)` of the divergent subgraph
    /// `s` on its basis `lmb`, with the child `child` (when given) replaced by
    /// its counterterm: the child's lines and vertices then write nothing (its
    /// counterterm is a polynomial of its degree in the momenta flowing into
    /// it, which are momenta of lines of `s` outside it).
    fn term(&self, s: &Divergent, child: Option<&Divergent>, lmb: &LoopMomentumBasis) -> u128 {
        let in_child_line = |line: &EdgeIndex| child.is_some_and(|c| c.lines.contains(line));
        let mut numerator: u128 = 1;
        for &(edge, owner, _) in &self.written {
            let inside = match owner {
                Owner::Line(line) => s.lines.contains(&line) && !in_child_line(&line),
                Owner::Vertex(node) => {
                    s.nodes.contains(&node) && !child.is_some_and(|c| c.nodes.contains(&node))
                }
            };
            if inside {
                numerator = numerator.saturating_mul(entries(lmb, edge).1.max(1) as u128);
            }
        }
        let flowing_in: u128 = s
            .lines
            .iter()
            .filter(|line| !in_child_line(line))
            .map(|&line| entries(lmb, line).0 as u128)
            .sum();
        numerator.saturating_mul(binomial(flowing_in + u128::from(s.dod), s.dod))
    }

    fn cost(&self, graph: &Graph, lmb: &LoopMomentumBasis) -> RoutingCost {
        let mut cost = RoutingCost {
            root: 0,
            fallbacks: 0,
            insertion: 0,
            entries: 0,
            children: 0,
            pairs: 0,
        };
        for &(edge, _, at_insertion) in &self.written {
            if at_insertion {
                cost.insertion += entries(lmb, edge).1.max(1);
            }
        }
        cost.entries = self.internal.iter().map(|&edge| entries(lmb, edge).1).sum();
        cost.root = self.term(&self.root, None, lmb);
        // The forest's sub-basis of every divergent proper subgraph; one the
        // graph's basis gives none is costed on the graph's basis.
        let sub: Vec<LoopMomentumBasis> = self
            .divergent
            .iter()
            .map(|s| {
                graph
                    .try_compatible_sub_lmb(
                        &s.subgraph,
                        graph.dummy_less_full_crown(&s.subgraph),
                        lmb,
                    )
                    .unwrap_or_else(|_| lmb.clone())
            })
            .collect();
        for (s, basis) in self.divergent.iter().zip(&sub) {
            if s.lines.len() < self.internal.len() {
                cost.children = cost.children.saturating_add(self.term(s, None, basis));
            }
        }
        for &(p, c) in &self.pairs {
            let child = &self.divergent[c];
            let spans = sub[c]
                .loop_edges
                .iter()
                .all(|edge| sub[p].loop_edges.contains(edge))
                && sub[p]
                    .loop_edges
                    .iter()
                    .filter(|edge| child.lines.contains(*edge))
                    .count()
                    == sub[c].loop_edges.len();
            if !spans {
                cost.fallbacks += 1;
            }
            cost.pairs =
                cost.pairs
                    .saturating_add(self.term(&self.divergent[p], Some(child), &sub[p]));
        }
        cost
    }
}

/// `(external entries, all entries)` of the momentum of `edge` on `lmb`.
fn entries(lmb: &LoopMomentumBasis, edge: EdgeIndex) -> (usize, usize) {
    let signature = &lmb.edge_signatures[edge];
    let loops = signature
        .internal
        .iter()
        .filter(|sign| **sign != SignOrZero::Zero)
        .count();
    let externals = signature
        .external
        .iter()
        .filter(|sign| **sign != SignOrZero::Zero)
        .count();
    (externals, loops + externals)
}

fn binomial(n: u128, k: u32) -> u128 {
    let mut value: u128 = 1;
    for i in 0..u128::from(k) {
        value = value.saturating_mul(n - i) / (i + 1);
    }
    value
}

/// Every `Q(e, ..)` (an edge momentum with a Lorentz slot) in `numerator`.
fn momenta_written(
    numerator: AtomView<'_>,
    owner: Owner,
    at_insertion: bool,
    out: &mut Vec<(EdgeIndex, Owner, bool)>,
) {
    let pattern = function!(GS.emr_mom, W_.e_, W_.x___).to_pattern();
    for found in numerator.pattern_match(&pattern, None, None) {
        let Some(edge) = found
            .get(&W_.e_)
            .and_then(|id| i64::try_from(id).ok())
            .and_then(|id| usize::try_from(id).ok())
        else {
            continue;
        };
        out.push((EdgeIndex(edge), owner, at_insertion));
    }
}

/// The external lines' signatures of `lmb` (what the keys are written in).
fn external_signatures(graph: &Graph, lmb: &LoopMomentumBasis) -> BTreeMap<EdgeIndex, String> {
    graph
        .underlying
        .iter_edges()
        .filter(|(pair, _, _)| !pair.is_paired())
        .map(|(_, edge, _)| (edge, format!("{:?}", lmb.edge_signatures[edge])))
        .collect()
}

/// The chords (internal lines outside the spanning tree) of every spanning
/// tree of the graph's internal lines, each sorted by edge id.
fn chord_sets(graph: &Graph, internal: &[EdgeIndex]) -> Vec<Vec<EdgeIndex>> {
    let mut filter: SuBitGraph = graph.underlying.empty_subgraph();
    for &edge in internal {
        filter.add(graph[&edge].1);
    }
    graph
        .underlying
        .all_spanning_forests_of(&filter)
        .into_iter()
        .map(|tree| {
            let mut chords: Vec<EdgeIndex> = internal
                .iter()
                .copied()
                .filter(|edge| match graph[edge].1 {
                    HedgePair::Paired { source, .. } => !tree.includes(&source),
                    _ => false,
                })
                .collect();
            chords.sort();
            chords
        })
        .collect()
}

/// The rule's basis for `graph` under `settings`: `None` unless the scheme is
/// BMHV with `loop_momentum_rule` and the rule finds a cheaper basis than the
/// graph's own. The rule is a choice of cost only, so a failure of it keeps
/// the graph's basis (with a warning) instead of failing the forest.
///
/// # Errors
///
/// A divergent subgraph has no loop-momentum basis. That is no failure of the
/// rule: the graph is refused.
///
/// ```
/// use gammalooprs::{
///     graph::Graph,
///     model::Model,
///     uv::{DivergentWithoutBasis, UVgenerationSettings, bmhv_routing::rule_basis_of},
/// };
///
/// // The rule is a choice of the BMHV scheme, off unless the settings ask for
/// // it: the default settings keep every graph's own basis.
/// fn keeps_the_basis(graph: &Graph, model: &Model) -> Result<bool, DivergentWithoutBasis> {
///     Ok(rule_basis_of(graph, model, &UVgenerationSettings::default())?.is_none())
/// }
/// # let _ = keeps_the_basis;
/// ```
pub fn rule_basis_of(
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
) -> Result<Option<LoopMomentumBasis>, DivergentWithoutBasis> {
    let Some(bmhv) = settings.lorentz_scheme.bmhv_settings() else {
        return Ok(None);
    };
    if !bmhv.loop_momentum_rule {
        return Ok(None);
    }
    match rule_basis(graph, model, settings, &bmhv.insertion_roles) {
        Ok(lmb) => Ok(lmb),
        Err(error) => match error.downcast::<DivergentWithoutBasis>() {
            Ok(refusal) => Err(refusal),
            Err(error) => {
                warn!("BMHV loop-momentum rule not applied, the graph's basis is kept: {error}");
                Ok(None)
            }
        },
    }
}

/// The bases of the graph's internal lines: every spanning tree, its chords in
/// every order (the order decides which of a subgraph's chords the forest's
/// sub-basis keeps), as `(chords in loop order, basis)`.
fn candidate_bases(
    graph: &Graph,
    internal: &[EdgeIndex],
) -> Result<Vec<(Vec<EdgeIndex>, LoopMomentumBasis)>> {
    let mut out = Vec::new();
    for chords in chord_sets(graph, internal) {
        let base = graph
            .lmb_with_loop_edges(chords.as_slice())
            .map_err(|error| eyre!("BMHV loop-momentum rule: {error}"))?;
        for order in chords.iter().copied().permutations(chords.len()) {
            let mut lmb = base.clone();
            for (target, edge) in order.iter().enumerate() {
                let current = lmb
                    .loop_edges
                    .iter()
                    .position(|e| e == edge)
                    .ok_or_else(|| {
                        eyre!("BMHV loop-momentum rule: chord {edge:?} is not a loop edge")
                    })?;
                if current != target {
                    lmb.swap_loops(LoopIndex(target), LoopIndex(current));
                }
            }
            out.push((order, lmb));
        }
    }
    Ok(out)
}

/// The basis that the rule gives the graph: `None` when it is the graph's own
/// (the graph's basis is among the cheapest) or when no other basis keeps the
/// external lines' signatures; otherwise the cheapest basis, ties broken by
/// the smallest chord ids in loop order.
pub(crate) fn rule_basis(
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
    insertion_roles: &BTreeSet<String>,
) -> Result<Option<LoopMomentumBasis>> {
    let given = &graph.loop_momentum_basis;
    if given.loop_edges.is_empty() {
        return Ok(None);
    }
    let data = RoutingData::new(graph, model, settings, insertion_roles)?;
    let given_cost = data.cost(graph, given);
    let externals = external_signatures(graph, given);
    let mut best: Option<(RoutingCost, Vec<EdgeIndex>, LoopMomentumBasis)> = None;
    for (order, lmb) in candidate_bases(graph, &data.internal)? {
        if order.len() != given.loop_edges.len() {
            return Err(eyre!(
                "BMHV loop-momentum rule: a spanning tree with {} chords for {} loops",
                order.len(),
                given.loop_edges.len()
            ));
        }
        if external_signatures(graph, &lmb) != externals {
            continue;
        }
        let cost = data.cost(graph, &lmb);
        if best
            .as_ref()
            .is_none_or(|(best_cost, best_order, _)| (cost, &order) < (*best_cost, best_order))
        {
            best = Some((cost, order, lmb));
        }
    }
    let Some((cost, order, lmb)) = best else {
        warn!(
            "BMHV loop-momentum rule: no basis of the graph keeps the external signatures of its own basis; the graph's basis is kept"
        );
        return Ok(None);
    };
    debug!(
        given = ?given.loop_edges,
        given_cost = ?given_cost,
        rule = ?order,
        rule_cost = ?cost,
        "BMHV loop-momentum rule"
    );
    if cost >= given_cost {
        return Ok(None);
    }
    Ok(Some(lmb))
}

/// The cost of every basis of the graph (chords in loop order), for
/// diagnostics and tests.
///
/// ```
/// use std::collections::BTreeSet;
///
/// use gammalooprs::{
///     graph::Graph,
///     model::Model,
///     uv::{UVgenerationSettings, bmhv_routing::routing_costs},
/// };
///
/// // The cheapest basis in the rule's order, as chord ids in loop order.
/// fn cheapest(graph: &Graph, model: &Model, settings: &UVgenerationSettings) -> Option<Vec<usize>> {
///     let roles = BTreeSet::from(["breaking".to_string()]);
///     let costs = routing_costs(graph, model, settings, &roles).ok()?;
///     costs.into_iter().min_by_key(|(_, cost)| *cost).map(|(chords, _)| chords)
/// }
/// # let _ = cheapest;
/// ```
pub fn routing_costs(
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
    insertion_roles: &BTreeSet<String>,
) -> Result<Vec<(Vec<usize>, RoutingCost)>> {
    let data = RoutingData::new(graph, model, settings, insertion_roles)?;
    Ok(candidate_bases(graph, &data.internal)?
        .into_iter()
        .map(|(order, lmb)| {
            (
                order.iter().map(|&edge| usize::from(edge)).collect(),
                data.cost(graph, &lmb),
            )
        })
        .collect())
}

/// The internal lines of `graph` whose momentum on `lmb` carries an external
/// momentum (a nonzero external entry).
pub fn external_momentum_edges(graph: &Graph, lmb: &LoopMomentumBasis) -> usize {
    graph
        .underlying
        .iter_edges()
        .filter(|(pair, _, _)| pair.is_paired())
        .filter(|(_, edge, _)| entries(lmb, *edge).0 > 0)
        .count()
}

/// The smallest [`external_momentum_edges`] over the bases of the graph's
/// internal lines: `(admitted, any)`, `admitted` over the bases that keep the
/// external lines' signatures of the graph's own basis (the rule's
/// constraint), `any` over every spanning tree (for a two-point function the
/// length of a shortest path between the two external vertices).
pub fn external_momentum_edges_min(graph: &Graph) -> Result<(usize, usize)> {
    let given = &graph.loop_momentum_basis;
    let internal: Vec<EdgeIndex> = graph
        .underlying
        .iter_edges()
        .filter(|(pair, _, _)| pair.is_paired())
        .map(|(_, edge, _)| edge)
        .collect();
    let externals = external_signatures(graph, given);
    let (mut admitted, mut any) = (usize::MAX, usize::MAX);
    for chords in chord_sets(graph, &internal) {
        let lmb = graph
            .lmb_with_loop_edges(chords.as_slice())
            .map_err(|error| eyre!("external momentum edges: {error}"))?;
        let count = external_momentum_edges(graph, &lmb);
        any = any.min(count);
        if external_signatures(graph, &lmb) == externals {
            admitted = admitted.min(count);
        }
    }
    Ok((admitted, any))
}
