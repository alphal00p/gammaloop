//! Routing of the root (boundary) momenta through an R* remainder.
//!
//! Per remainder, the spanning tree of the shrunken remainder (insertions
//! shrunk to points) with the smallest numerator estimate
//! `Σ_{i+j<=deg} |P_i| |D_j|` of the routed, expanded numerator and den
//! product is the guide of `lmb_impl` (`num-est`, production since r5g,
//! results/numerator-routing; the single route since lane-slow validated it
//! against scope13). The estimate is a count circuit of the numerator
//! ([`super::routing_num`]): nothing is contracted or expanded. Enumeration is
//! exhaustive up to [`MAX_TREES`] trees and the key is total, so the choice is
//! a deterministic function of the graph and its numerator. A remainder with
//! fewer than two boundary vertices (no boundary flow) keeps the depth-first
//! basis [`LMBext::shrunken_sub_lmb`] by structure.
//!
//! K R* is independent of the routing (a shift of loop momenta), so the
//! result is unchanged; only the size of the intermediate expressions is.
//!
//! `GAMMALOOP_ROOT_ROUTING_LOG=1|2` (diagnostics, no value depends on it):
//! `RR_BASIS` per remainder (propagators carrying a root momentum), the stage
//! timings `RR_CONTRACT`/`RR_OUTER`/`RR_PHASE`; with `2` also the den-product
//! Taylor shape `|D_j|` per remainder and, at the outer Taylor, `RR_TAYLOR`
//! with `|P_i|` and `|D_j|`.

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::LazyLock,
};

use eyre::{Result, eyre};
use linnet::half_edge::{
    involution::{EdgeIndex, HedgePair},
    subgraph::{Inclusion, InternalSubGraph, ModifySubSet, SuBitGraph, SubSetLike, SubSetOps},
};

use crate::graph::{Graph, LMBext, LoopMomentumBasis};

/// `GAMMALOOP_ROOT_ROUTING_LOG` level (0 when unset).
pub(crate) fn log_level() -> u8 {
    static LEVEL: LazyLock<u8> = LazyLock::new(|| {
        std::env::var("GAMMALOOP_ROOT_ROUTING_LOG")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(0)
    });
    *LEVEL
}


/// A spanning-tree guide of the shrunken remainder.
struct Guide {
    /// The guide subgraph handed to `lmb_impl`: the remainder minus its
    /// non-tree propagators (self-loops and boundary hairs kept).
    guide: SuBitGraph,
    /// Whether every spanning tree was evaluated (fewer than MAX_TREES).
    exact: bool,
    /// Spanning trees evaluated.
    trees: usize,
    /// With a [`DotRoute`]: the interior lines of the chosen tree's root
    /// path ([`DotRoute::interior`]); 0 without one.
    interior: usize,
    /// The propagators on the chosen tree's root path (boundary flow).
    root_edges: Vec<EdgeIndex>,
}

/// The lines of a root's merged graph. Join the propagators of
/// `support` through every two-valent vertex, as the
/// p-integral of the bare root sees them once its external legs are
/// amputated (two propagators meeting at a two-valent vertex are one line of
/// power two). An EXTERNAL-VERTEX CHAIN is a line through a two-valent
/// external vertex: a fermion, gluon or ghost pair of an external vertex of
/// a QED or QCD two-point function, a single line through both external
/// vertices when they are adjacent, nothing at an external vertex of three or
/// more propagators (a four-gluon vertex). Self-loops, multi-edges, a cycle of
/// two-valent vertices (one line) and graphs without externals are all
/// well defined.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct RootLines {
    /// Line id of every paired propagator of the support.
    line_of: BTreeMap<EdgeIndex, usize>,
    /// The line ids that are external-vertex chains.
    chains: BTreeSet<usize>,
}

impl RootLines {
    pub(crate) fn new(graph: &Graph, support: &SuBitGraph, externals: &SuBitGraph) -> Self {
        let edges: Vec<(EdgeIndex, usize, usize)> = graph
            .iter_edges_of(support)
            .filter_map(|(pair, edge, _)| match pair {
                HedgePair::Paired { source, sink } => Some((
                    edge,
                    graph.underlying.node_id(source).0,
                    graph.underlying.node_id(sink).0,
                )),
                _ => None,
            })
            .collect();
        // Propagator ends per vertex (a self-loop counts twice).
        let mut ends: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (i, &(_, u, v)) in edges.iter().enumerate() {
            ends.entry(u).or_default().push(i);
            ends.entry(v).or_default().push(i);
        }
        let mut lines = UnionFind::new(edges.len());
        for incident in ends.values() {
            if let [a, b] = incident.as_slice() {
                lines.union(*a, *b);
            }
        }
        let line_of: BTreeMap<EdgeIndex, usize> = edges
            .iter()
            .enumerate()
            .map(|(i, &(edge, _, _))| (edge, lines.find(i)))
            .collect();
        let chains = externals
            .included_iter()
            .filter_map(|hedge| ends.get(&graph.underlying.node_id(hedge).0))
            .filter(|incident| incident.len() == 2)
            .map(|incident| line_of[&edges[incident[0]].0])
            .collect();
        Self { line_of, chains }
    }

    /// |C|: the external-vertex chains that do not contain `edge`.
    pub(crate) fn chains_without(&self, edge: EdgeIndex) -> usize {
        let line = self.line_of.get(&edge);
        self.chains
            .iter()
            .filter(|chain| Some(*chain) != line)
            .count()
    }
}

/// Lines excluded from the interior count for the dot-first root route.
/// These are the external-vertex chains and the marked line itself,
/// which the cut removes from the core.
#[derive(Clone, Debug)]
pub(crate) struct DotRoute {
    line_of: BTreeMap<EdgeIndex, usize>,
    excluded: BTreeSet<usize>,
}

impl DotRoute {
    pub(crate) fn new(lines: &RootLines, marked: EdgeIndex) -> Self {
        let mut excluded = lines.chains.clone();
        if let Some(line) = lines.line_of.get(&marked) {
            excluded.insert(*line);
        }
        Self {
            line_of: lines.line_of.clone(),
            excluded,
        }
    }

    /// [`Self::interior`] of a root path given by its propagators.
    #[cfg(test)]
    pub(crate) fn interior_of(&self, path: &[EdgeIndex]) -> usize {
        self.interior(path.iter().copied())
    }

    /// |I|: the distinct lines on the root path that are neither an
    /// external-vertex chain nor the marked line.
    fn interior(&self, path: impl Iterator<Item = EdgeIndex>) -> usize {
        let mut seen = BTreeSet::new();
        for edge in path {
            if let Some(line) = self.line_of.get(&edge)
                && !self.excluded.contains(line)
            {
                seen.insert(*line);
            }
        }
        seen.len()
    }
}

/// The dot-first route of the bare root (no contraction, the full support of
/// the graph, a marked edge) when the policy of [`super::plan::dot_first_root`]
/// selects it; `None` (the legacy key, bit for bit) otherwise.
fn root_dot_route(
    graph: &Graph,
    outer: &SuBitGraph,
    shrunken: &InternalSubGraph,
    externals: &SuBitGraph,
    marked: Option<EdgeIndex>,
) -> Result<Option<DotRoute>> {
    let Some(marked) = marked else {
        return Ok(None);
    };
    if !shrunken.is_empty() {
        return Ok(None);
    }
    let policy = super::plan::rstar_dot_policy()?;
    if !super::plan::dot_first_root(graph, outer, marked, policy) {
        return Ok(None);
    }
    Ok(Some(DotRoute::new(
        &RootLines::new(graph, outer, externals),
        marked,
    )))
}

/// Interior line count and propagators carrying the root's boundary flow.
pub(super) type RootRoute = (usize, Vec<EdgeIndex>);

/// The dot-first guide of the bare root of `support` (the full support of
/// `graph`) with the marked edge `marked`, without a numerator profile: the
/// estimate ranks after the interior line count, so the interior count and
/// the dot structure of the root path are those of the evaluation's route
/// whatever the numerator. `(interior lines, root path)`; `(0, [])` when the
/// root has no boundary flow.
pub(crate) fn root_dot_interior(
    graph: &Graph,
    support: &SuBitGraph,
    externals: &SuBitGraph,
    lines: &RootLines,
    marked: EdgeIndex,
    avoid: &BTreeSet<EdgeIndex>,
) -> RootRoute {
    let route = DotRoute::new(lines, marked);
    enumerate_guide(
        &graph.underlying.to_ref(),
        support,
        externals,
        Some(marked),
        None,
        avoid,
        Some(&route),
    )
    .map_or((0, Vec::new()), |guide| (guide.interior, guide.root_edges))
}

/// The root path (propagators carrying the boundary flow) of the remainder
/// basis that [`remainder_basis`] builds for the bare root of `support` with
/// the marked edge `marked` and `numerator`, under the current policy
/// (diagnostics and tests; `None` without boundary flow).
#[cfg(test)]
pub(crate) fn root_route_edges(
    graph: &Graph,
    support: &SuBitGraph,
    marked: EdgeIndex,
    numerator: Option<symbolica::atom::AtomView<'_>>,
) -> Result<Option<RootRoute>> {
    use crate::uv::UltravioletGraph;
    let externals = graph.dummy_less_full_crown(support);
    let shrunken =
        InternalSubGraph::try_new(graph.empty_subgraph::<SuBitGraph>(), &graph.underlying)
            .ok_or_else(|| eyre!("empty shrunken subgraph"))?;
    let avoid = analytic_line_edges(graph, support);
    let dot = root_dot_route(graph, support, &shrunken, &externals, Some(marked))?;
    let profile = numerator.map(super::routing_num::NumeratorProfile::new);
    Ok(enumerate_guide(
        &graph.underlying.to_ref(),
        support,
        &externals,
        Some(marked),
        profile.as_ref(),
        &avoid,
        dot.as_ref(),
    )
    .map(|guide| (guide.interior, guide.root_edges)))
}

/// One propagator of the shrunken remainder between two (identified) nodes.
struct Arc {
    u: usize,
    v: usize,
    edge: EdgeIndex,
    pair: HedgePair,
}

struct UnionFind(Vec<usize>);

impl UnionFind {
    fn new(n: usize) -> Self {
        Self((0..n).collect())
    }
    fn find(&mut self, mut x: usize) -> usize {
        while self.0[x] != x {
            self.0[x] = self.0[self.0[x]];
            x = self.0[x];
        }
        x
    }
    fn union(&mut self, a: usize, b: usize) -> bool {
        let (a, b) = (self.find(a), self.find(b));
        if a == b {
            return false;
        }
        self.0[a] = b;
        true
    }
}


/// What [`guide`] needs of the shrunken graph.
trait GraphAccess {
    fn paired_edges(&self, subgraph: &SuBitGraph) -> Vec<(HedgePair, EdgeIndex)>;
    fn ends(&self, pair: &HedgePair) -> Option<(usize, usize)>;
    fn hedge_node(&self, hedge: linnet::half_edge::involution::Hedge) -> usize;
}

impl<E, V, H, N> GraphAccess for linnet::half_edge::HedgeGraph<E, V, H, N>
where
    N: linnet::half_edge::nodestore::NodeStorageOps<NodeData = V>,
{
    fn paired_edges(&self, subgraph: &SuBitGraph) -> Vec<(HedgePair, EdgeIndex)> {
        self.iter_edges_of(subgraph)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(pair, edge, _)| (pair, edge))
            .collect()
    }
    fn ends(&self, pair: &HedgePair) -> Option<(usize, usize)> {
        match pair {
            HedgePair::Paired { source, sink } => {
                Some((self.node_id(*source).0, self.node_id(*sink).0))
            }
            _ => None,
        }
    }
    fn hedge_node(&self, hedge: linnet::half_edge::involution::Hedge) -> usize {
        self.node_id(hedge).0
    }
}

/// [`LMBext::shrunken_sub_lmb`] with the forest guided by the spanning tree
/// of [`enumerate_guide`]. `Ok(None)`: no boundary flow (fewer than two
/// boundary vertices); the caller keeps the depth-first basis.
fn guided_shrunken_sub_lmb(
    graph: &Graph,
    outer: &SuBitGraph,
    shrunken: &InternalSubGraph,
    externals: SuBitGraph,
    marked: Option<EdgeIndex>,
    numerator: Option<symbolica::atom::AtomView<'_>>,
    avoid: &BTreeSet<EdgeIndex>,
) -> Result<Option<LoopMomentumBasis>> {
    let g = &graph.underlying;
    let remainder = outer.subtract(&shrunken.filter);
    let contracted_externals = externals.subtract(&shrunken.filter);
    let mut contracted = g.to_ref();
    if !shrunken.is_empty() {
        for component in g.connected_components(shrunken) {
            let Some(root) = component.included_iter().next() else {
                continue;
            };
            let node_data = &g[g.node_id(root)];
            contracted.identify_nodes_of_subgraph_without_self_edges::<_, SuBitGraph>(
                &component, node_data,
            );
        }
    }
    let dot = root_dot_route(graph, outer, shrunken, &externals, marked)?;
    let started = std::time::Instant::now();
    let profile = numerator.map(super::routing_num::NumeratorProfile::new);
    let profile_ms = started.elapsed().as_secs_f64() * 1e3;
    let found = enumerate_guide(
        &contracted,
        &remainder,
        &contracted_externals,
        marked,
        profile.as_ref(),
        avoid,
        dot.as_ref(),
    );
    if log_level() >= 1 {
        eprintln!(
            "RR_ENUM graph={} mode=num-est trees={} exact={} ms={:.3} profile_ms={profile_ms:.3}{}{}",
            graph.name,
            found.as_ref().map_or(0, |g| g.trees),
            found.as_ref().is_some_and(|g| g.exact),
            started.elapsed().as_secs_f64() * 1e3,
            profile.as_ref().map_or(String::new(), |p| format!(
                " num_edges={} num_degree={} circuit_nodes={} circuit_monomials={}",
                p.max_power.len(),
                p.max_degree,
                p.nodes,
                p.monomials
            )),
            // shown only on the dot-first root route (the legacy line is unchanged)
            match (&dot, &found) {
                (Some(_), Some(g)) => format!(" dot_route=1 interior={}", g.interior),
                (Some(_), None) => " dot_route=1".to_owned(),
                _ => String::new(),
            },
        );
    }
    let Some(guide) = found else {
        return Ok(None);
    };
    let mut lmb = contracted
        .lmb_impl(&remainder, &guide.guide, contracted_externals)
        .map_err(|e| eyre!("guided root routing: {e}"))?;
    graph.canonicalize_lmb_external_order(&mut lmb);
    Ok(Some(lmb))
}

/// The edges of `region` incident to a vertex whose numerator carries an
/// ε-dependent power (a tagged skeleton vertex, `(−Q²/μ²)^(−mε)`;
/// lane-onegraph).
pub(crate) fn analytic_line_edges(graph: &Graph, region: &SuBitGraph) -> BTreeSet<EdgeIndex> {
    use symbolica::atom::{AtomCore, AtomView};
    let tagged = |node: linnet::half_edge::NodeIndex| {
        let value = &graph.underlying[node].num.value;
        let mut found = false;
        if value.contains_symbol(crate::utils::GS.dim_epsilon) {
            value.visitor(&mut |part| {
                found |= matches!(part, AtomView::Pow(p)
                    if p.get_exp().contains_symbol(crate::utils::GS.dim_epsilon));
                !found
            });
        }
        found
    };
    let mut edges = BTreeSet::new();
    for (pair, edge, _) in graph.underlying.iter_edges_of(region) {
        if let HedgePair::Paired { source, sink } = pair
            && (tagged(graph.underlying.node_id(source)) || tagged(graph.underlying.node_id(sink)))
        {
            edges.insert(edge);
        }
    }
    edges
}

/// The remainder basis: the num-est guided basis, or the depth-first one
/// when the remainder has no boundary flow.
pub(crate) fn remainder_basis(
    graph: &Graph,
    outer: &SuBitGraph,
    shrunken: &InternalSubGraph,
    externals: SuBitGraph,
    marked: Option<EdgeIndex>,
    numerator: Option<symbolica::atom::AtomView<'_>>,
) -> Result<LoopMomentumBasis> {
    // lane-onegraph (ported onto num-est at the consolidation): a tagged
    // skeleton vertex carries (−Q²/μ²)^(−mε) on its line; the boundary
    // momenta are preferably routed around such lines (the first component
    // of the enumeration key: fewer Taylor terms). Where no routing avoids
    // them (two holes covering a loop), the marked line carries the external
    // momentum and vakint's Taylor step expands it (the line at power n + mε
    // in the denominator series, lane-stages/ep d7f20ade55). Value neutral (R*
    // is routing independent); without tagged lines the key is unchanged.
    let avoid = analytic_line_edges(graph, &outer.subtract(&shrunken.filter));
    let lmb = match guided_shrunken_sub_lmb(graph, outer, shrunken, externals.clone(), marked, numerator, &avoid)? {
        Some(lmb) => lmb,
        // No guide (a remainder without boundary flow): the production basis.
        None => graph.shrunken_sub_lmb(outer, shrunken, externals).map_err(|e| eyre!("{e}"))?,
    };
    Ok(lmb)
}


fn root_carrying(basis: &LoopMomentumBasis, edge: EdgeIndex) -> bool {
    !basis
        .ext_atom::<symbolica::atom::Atom>(edge, crate::utils::GS.emr_mom, &[], true)
        .is_zero()
}

/// The paired (propagator) edges of `region.remaining` and how many of them
/// carry a boundary momentum in `basis`; whether `marked` is among them and
/// carries one.
fn carriers(
    graph: &Graph,
    region: &super::GraphRegion,
    basis: &LoopMomentumBasis,
    marked: Option<EdgeIndex>,
) -> (usize, usize, bool, bool) {
    let (mut dens, mut root_dens, mut marked_present, mut marked_root) = (0, 0, false, false);
    for (pair, edge, _) in graph.iter_edges_of(&region.remaining) {
        if !pair.is_paired() {
            continue;
        }
        dens += 1;
        let carries = root_carrying(basis, edge);
        root_dens += usize::from(carries);
        if Some(edge) == marked {
            marked_present = true;
            marked_root = carries;
        }
    }
    (dens, root_dens, marked_present, marked_root)
}

/// `RR_BASIS` (log level >= 1): per remainder construction, the propagators
/// carrying a boundary momentum in `basis` against the minimum; level >= 2
/// adds the den-product Taylor shape `|D_0..2|` (boundary edges scaled, the
/// reference mass compensated as in the outer Taylor).
pub(crate) fn log_basis(
    graph: &Graph,
    region: &super::GraphRegion,
    contracted: &InternalSubGraph,
    basis: &LoopMomentumBasis,
    marked: EdgeIndex,
    reference_mass_squared: &symbolica::atom::Atom,
    routed: &symbolica::atom::Atom,
) {
    use symbolica::atom::{Atom, AtomCore, AtomView};
    let (dens, root_dens, marked_present, marked_root) =
        carriers(graph, region, basis, Some(marked));
    let mut boundary_edges: Vec<EdgeIndex> = graph
        .iter_edges_of(&region.boundary)
        .map(|(_, edge, _)| edge)
        .collect();
    boundary_edges.sort();
    boundary_edges.dedup();
    let paired = |edges: &mut dyn Iterator<Item = bool>| edges.filter(|p| *p).count();
    let (loop_terms, root_terms) = routing_terms(graph, region, basis);
    let root_scope = paired(
        &mut graph
            .iter_edges_of(&region.support)
            .map(|(p, _, _)| p.is_paired()),
    ) == paired(&mut graph.underlying.iter_edges().map(|(p, _, _)| p.is_paired()));
    let mut line = format!(
        "RR_BASIS graph={} mode=num-est root_scope={root_scope} loops={} dens={dens} boundary_edges={} root_dens={root_dens} marked_present={marked_present} marked_root={marked_root} loop_terms={loop_terms} root_terms={root_terms}",
        graph.name,
        region.loops,
        boundary_edges.len(),
    );
    if log_level() >= 2 {
        let parameter = symbolica::symbol!("rr_census_t"; Scalar);
        let auxiliary = Atom::var(symbolica::symbol!("rr_census_m2"));
        let den_factors: Vec<AtomView<'_>> = match routed.as_view() {
            AtomView::Mul(product) => product
                .iter()
                .filter(|factor| {
                    matches!(factor, AtomView::Pow(power)
                        if matches!(power.get_base_exp().0,
                            AtomView::Fun(f) if f.get_symbol() == crate::utils::GS.den))
                })
                .collect(),
            _ => Vec::new(),
        };
        if !den_factors.is_empty() {
            let product = Atom::mul_many(den_factors.iter().copied());
            let scaled = super::expression::RStarIntegrand::scale_edges_view(
                product.as_view(),
                &boundary_edges,
                parameter,
            );
            let compensated = if reference_mass_squared.is_zero() {
                scaled
            } else {
                scaled
                    .replace(reference_mass_squared.to_pattern())
                    .with((Atom::num(1) - Atom::var(parameter).pow(2)) * &auxiliary)
            };
            let shape =
                crate::uv::approx::counts::taylor_shape(compensated.as_view(), parameter, 2);
            line.push_str(&format!(
                " d_orders={} den_patterns={}",
                shape["d_orders"], shape["den_patterns"]
            ));
        }
    }
    eprintln!("{line}");
}

/// `RR_TAYLOR` (log level >= 2): at the outer Taylor, the propagators that
/// carry a root momentum and the `P_i x D_j` shape of the product.
pub(crate) fn log_taylor(
    graph: &Graph,
    region: &super::GraphRegion,
    basis: &LoopMomentumBasis,
    root_edges: &[EdgeIndex],
    degree: usize,
    shape: &serde_json::Value,
) {
    let (dens, root_dens, _, _) = carriers(graph, region, basis, None);
    eprintln!(
        "RR_TAYLOR graph={} mode=num-est loops={} degree={degree} roots={} dens={dens} root_dens={root_dens} p_orders={} d_orders={} den_patterns={} pair_estimate={} p_summands={} p_bytes={}",
        graph.name,
        region.loops,
        root_edges.len(),
        shape["p_orders"],
        shape["d_orders"],
        shape["den_patterns"],
        shape["pair_estimate"],
        shape["p_summands"],
        shape["p_bytes"],
    );
}

/// Σ over the remaining propagators of the number of loop momenta and of
/// boundary momenta in their routed momentum (the size of the routing).
fn routing_terms(
    graph: &Graph,
    region: &super::GraphRegion,
    basis: &LoopMomentumBasis,
) -> (usize, usize) {
    use symbolica::atom::Atom;
    let (mut loops, mut roots) = (0, 0);
    for (pair, edge, _) in graph.iter_edges_of(&region.remaining) {
        if !pair.is_paired() {
            continue;
        }
        let l = basis.loop_atom::<Atom>(edge, crate::utils::GS.emr_mom, &[], true);
        let e = basis.ext_atom::<Atom>(edge, crate::utils::GS.emr_mom, &[], true);
        loops += vakint::census::summands(l.as_view());
        roots += vakint::census::summands(e.as_view());
    }
    (loops, roots)
}


/// The maximum number of spanning trees [`enumerate_guide`] evaluates; the
/// best one seen so far is used beyond it.
const MAX_TREES: usize = 500_000;

/// The routing size of one spanning tree (arc ids `tree`) rooted at `root`.
struct TreeCost {
    marked_root: bool,
    root_dens: usize,
    root_terms: usize,
    loop_terms: usize,
    /// Per arc: loop momenta and boundary momenta in its routed momentum.
    arc_loops: Vec<u32>,
    arc_roots: Vec<u32>,
    /// With `signatures`: per arc, its routed momentum as signed
    /// coefficients over the loop momenta (one per arc position, nonzero
    /// for cotree arcs) and the boundary sources (after the arcs).
    sig: Vec<Vec<i32>>,
}

fn tree_cost(
    arcs: &[Arc],
    n: usize,
    tree: &[usize],
    root: usize,
    sources: &[usize],
    marked: Option<EdgeIndex>,
    signatures: bool,
) -> TreeCost {
    let columns = arcs.len() + sources.len();
    let mut sig = if signatures {
        vec![vec![0i32; columns]; arcs.len()]
    } else {
        Vec::new()
    };
    let forward = |a: usize, from: usize, to: usize| -> i32 {
        if arcs[a].u == from && arcs[a].v == to {
            1
        } else {
            -1
        }
    };
    let mut adjacency = vec![Vec::new(); n];
    for &a in tree {
        adjacency[arcs[a].u].push((arcs[a].v, a));
        adjacency[arcs[a].v].push((arcs[a].u, a));
    }
    let mut parent: Vec<Option<(usize, usize)>> = vec![None; n];
    let mut depth = vec![0usize; n];
    let mut seen = vec![false; n];
    let mut queue = std::collections::VecDeque::from([root]);
    seen[root] = true;
    while let Some(x) = queue.pop_front() {
        for &(y, a) in &adjacency[x] {
            if !seen[y] {
                seen[y] = true;
                parent[y] = Some((x, a));
                depth[y] = depth[x] + 1;
                queue.push_back(y);
            }
        }
    }
    let mut on_path = vec![false; arcs.len()];
    let mut arc_roots = vec![0u32; arcs.len()];
    let mut arc_loops = vec![0u32; arcs.len()];
    let mut root_terms = 0;
    for (j, &s) in sources.iter().enumerate() {
        let mut x = s;
        while let Some((p, a)) = parent[x] {
            on_path[a] = true;
            arc_roots[a] += 1;
            if signatures {
                sig[a][arcs.len() + j] += forward(a, x, p);
            }
            root_terms += 1;
            x = p;
        }
    }
    let mut in_tree = vec![false; arcs.len()];
    for &a in tree {
        in_tree[a] = true;
    }
    let mut loop_terms = 0;
    for (i, arc) in arcs.iter().enumerate() {
        if in_tree[i] {
            continue;
        }
        // k_i flows u -> v along the arc and back v -> u through the tree.
        let (mut x, mut y) = (arc.v, arc.u);
        let mut length = 1;
        arc_loops[i] += 1;
        if signatures {
            sig[i][i] = 1;
        }
        while x != y {
            if depth[x] >= depth[y] {
                if let Some((p, a)) = parent[x] {
                    arc_loops[a] += 1;
                    if signatures {
                        sig[a][i] += forward(a, x, p);
                    }
                    x = p;
                }
            } else if let Some((p, a)) = parent[y] {
                arc_loops[a] += 1;
                if signatures {
                    sig[a][i] += forward(a, p, y);
                }
                y = p;
            }
            length += 1;
        }
        loop_terms += length;
    }
    TreeCost {
        marked_root: (0..arcs.len()).any(|i| on_path[i] && Some(arcs[i].edge) == marked),
        root_dens: on_path.iter().filter(|p| **p).count(),
        root_terms,
        loop_terms,
        arc_loops,
        arc_roots,
        sig,
    }
}


/// The guide of the spanning tree with the smallest key
/// `(estimate, routing terms, marked edge on the root path, root-carrying
/// dens, loop terms)`, by exhaustive enumeration (at most [`MAX_TREES`]).
/// With `dot` enabled, the interior line count of the root path
/// ([`DotRoute::interior`]) ranks after the tagged-line components and
/// before the estimate; without it that component is 0 for every tree and
/// the choice is the legacy one, bit for bit.
fn enumerate_guide<G: GraphAccess>(
    contracted: &G,
    remainder: &SuBitGraph,
    externals: &SuBitGraph,
    marked: Option<EdgeIndex>,
    profile: Option<&super::routing_num::NumeratorProfile>,
    avoid: &BTreeSet<EdgeIndex>,
    dot: Option<&DotRoute>,
) -> Option<Guide> {
    let mut nodes = BTreeMap::new();
    let node_of = |node: usize, nodes: &mut BTreeMap<usize, usize>| {
        let next = nodes.len();
        *nodes.entry(node).or_insert(next)
    };
    let mut arcs = Vec::new();
    let mut self_loops: Vec<EdgeIndex> = Vec::new();
    for (pair, edge) in contracted.paired_edges(remainder) {
        let (a, b) = contracted.ends(&pair)?;
        let (u, v) = (node_of(a, &mut nodes), node_of(b, &mut nodes));
        if u != v {
            arcs.push(Arc {
                u,
                v,
                edge,
                pair,
            });
        } else {
            self_loops.push(edge);
        }
    }
    let hedges: Vec<_> = externals.included_iter().collect();
    let root_hedge = *hedges.last()?;
    let root = node_of(contracted.hedge_node(root_hedge), &mut nodes);
    let sources: Vec<usize> = hedges[..hedges.len() - 1]
        .iter()
        .map(|h| node_of(contracted.hedge_node(*h), &mut nodes))
        .collect();
    let n = nodes.len();
    let mut terminals: Vec<usize> = sources.clone();
    terminals.push(root);
    terminals.sort();
    terminals.dedup();
    if terminals.len() <= 1 || n < 2 {
        return None;
    }
    arcs.sort_by_key(|arc| usize::from(arc.edge));
    // Numerator weights: arc position per edge, the estimate
    // degree (superficial degree of the remainder, clamped to 0..=4).
    let mut arc_of: BTreeMap<u32, usize> = BTreeMap::new();
    for (i, arc) in arcs.iter().enumerate() {
        arc_of.insert(usize::from(arc.edge) as u32, i);
    }
    let self_loop_set: Vec<u32> = self_loops.iter().map(|e| usize::from(*e) as u32).collect();
    let loops = (arcs.len() + self_loops.len() + 1).saturating_sub(n);
    let dens = arcs.len() + self_loops.len();
    let degree = profile.map_or(0, |p| {
        (4 * loops as i64 - 2 * dens as i64 + i64::from(p.max_degree)).clamp(0, 4) as usize
    });
    let estimate = |c: &TreeCost| -> f64 {
        let Some(p) = profile else {
            return 0.0;
        };
        // Terms of each linear form Σ c_e Q(e) after routing and
        // linearisation: the nonzero loop and boundary coefficients of
        // Σ c_e sig(e); a self-loop edge is its own loop momentum, an edge
        // outside the remainder its own boundary momentum.
        let columns = arcs.len() + sources.len();
        let counts: Vec<(f64, f64)> = p
            .forms
            .iter()
            .map(|form| {
                let mut acc = vec![0.0f64; columns];
                let mut extra: Vec<(u32, f64)> = Vec::new();
                for &(e, coefficient) in form {
                    if let Some(&i) = arc_of.get(&e) {
                        for (slot, x) in acc.iter_mut().zip(&c.sig[i]) {
                            *slot += coefficient * f64::from(*x);
                        }
                    } else if let Some(entry) = extra.iter_mut().find(|(x, _)| *x == e) {
                        entry.1 += coefficient;
                    } else {
                        extra.push((e, coefficient));
                    }
                }
                let mut l = acc[..arcs.len()].iter().filter(|x| **x != 0.0).count() as f64;
                let mut r = acc[arcs.len()..].iter().filter(|x| **x != 0.0).count() as f64;
                for (e, coefficient) in extra {
                    if coefficient != 0.0 {
                        if self_loop_set.contains(&e) {
                            l += 1.0;
                        } else {
                            r += 1.0;
                        }
                    }
                }
                (l, r)
            })
            .collect();
        let lr = |f: u32| -> (f64, f64) { counts.get(f as usize).copied().unwrap_or((0.0, 1.0)) };
        let porders = p.orders(&lr, degree);
        let dens_lr: Vec<(f64, f64)> = (0..arcs.len())
            .map(|i| (f64::from(c.arc_loops[i]), f64::from(c.arc_roots[i])))
            .collect();
        let dorders = super::routing_num::den_orders(&dens_lr, degree);
        let mut est = 0.0;
        for (i, pi) in porders.iter().enumerate() {
            for (j, dj) in dorders.iter().enumerate() {
                if i + j <= degree {
                    est += pi * dj;
                }
            }
        }
        est
    };
    // lane-onegraph: arcs of tagged-vertex lines; a tree routing a boundary
    // momentum through one of them ranks after every tree that does not
    // (zero for every graph without tagged vertices: the key is unchanged).
    let avoid_arcs: Vec<usize> = (0..arcs.len()).filter(|&i| avoid.contains(&arcs[i].edge)).collect();
    // A tagged closing (marked) line must never carry a boundary momentum
    // (vakint refuses a marker on a closing line that carries p; around a
    // loop the other path always avoids it): first key component.
    let marked_tagged = marked.is_some_and(|m| avoid.contains(&m));
    let interior = |c: &TreeCost| -> usize {
        dot.map_or(0, |route| {
            route.interior(
                (0..arcs.len())
                    .filter(|&i| c.arc_roots[i] > 0)
                    .map(|i| arcs[i].edge),
            )
        })
    };
    type Key = (u64, u64, u64, u64, u64, u64, u64, u64);
    let key = |c: &TreeCost, est: f64| -> Key {
        let tagged = avoid_arcs.iter().filter(|&&i| c.arc_roots[i] > 0).count() as u64;
        let m = u64::from(c.marked_root);
        let closing_tagged = u64::from(marked_tagged && c.marked_root);
        let total = (c.loop_terms + c.root_terms) as u64;
        let (rd, lt) = (c.root_dens as u64, c.loop_terms as u64);
        // a non-negative f64 orders as its bits
        (
            closing_tagged,
            tagged,
            interior(c) as u64,
            est.max(0.0).to_bits(),
            total,
            m,
            rd,
            lt,
        )
    };
    let mut best: Option<(Key, Vec<usize>)> = None;
    let mut count = 0usize;
    // Backtracking over arcs: include (if acyclic) or exclude.
    fn walk(
        i: usize,
        chosen: &mut Vec<usize>,
        uf: &UnionFind,
        arcs: &[Arc],
        n: usize,
        count: &mut usize,
        visit: &mut dyn FnMut(&[usize]),
    ) {
        if *count >= MAX_TREES {
            return;
        }
        if chosen.len() + 1 == n {
            *count += 1;
            visit(chosen);
            return;
        }
        if i == arcs.len() || chosen.len() + (arcs.len() - i) + 1 < n {
            return;
        }
        let mut with = UnionFind(uf.0.clone());
        if with.union(arcs[i].u, arcs[i].v) {
            chosen.push(i);
            walk(i + 1, chosen, &with, arcs, n, count, visit);
            chosen.pop();
        }
        walk(i + 1, chosen, uf, arcs, n, count, visit);
    }
    let mut visit = |tree: &[usize]| {
        let cost = tree_cost(&arcs, n, tree, root, &sources, marked, profile.is_some());
        let k = key(&cost, estimate(&cost));
        if best.as_ref().is_none_or(|(b, _)| k < *b) {
            best = Some((k, tree.to_vec()));
        }
    };
    walk(
        0,
        &mut Vec::new(),
        &UnionFind::new(n),
        &arcs,
        n,
        &mut count,
        &mut visit,
    );
    let (_, tree) = best?;
    let chosen = tree_cost(&arcs, n, &tree, root, &sources, marked, false);
    let root_edges = (0..arcs.len())
        .filter(|&i| chosen.arc_roots[i] > 0)
        .map(|i| arcs[i].edge)
        .collect();
    let mut in_tree = vec![false; arcs.len()];
    for a in &tree {
        in_tree[*a] = true;
    }
    let mut guide = remainder.clone();
    for (i, arc) in arcs.iter().enumerate() {
        if !in_tree[i] {
            guide.sub(arc.pair);
        }
    }
    Some(Guide {
        guide,
        exact: count < MAX_TREES,
        trees: count,
        interior: interior(&chosen),
        root_edges,
    })
}
