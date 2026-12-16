//! Spinor paths of a UV subgraph and the admission of its chiral factors under
//! NDR and NDR-Larin.
//!
//! The NDR scheme anticommutes `gamma5` with every `d`-dimensional gamma
//! matrix. On an open fermion line this is consistent: the Dirac algebra never
//! closes a trace, and one `gamma5` is moved to the end of the line. On a closed
//! fermion loop the anticommuting `gamma5` trace has no consistent
//! `d`-dimensional continuation, and Idenso could still cancel or annihilate
//! it. NDR therefore refuses closed chiral loops, while NDR-Larin lowers their
//! axial currents to Larin's antisymmetrized form. The admission follows the
//! actual spinor paths of the subgraph before any numerator algebra runs.

use std::collections::{BTreeMap, BTreeSet};

use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{Flow, Hedge, HedgePair, Orientation};
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph};
use spenso::network::tags::SPENSO_TAG;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use super::{LarinRefusal, LorentzCtx, NdrRefusal};
use crate::graph::Graph;
use crate::uv::UltravioletGraph;

/// The largest loop order of one connected chiral component that the NDR
/// scheme admits.
const MAX_NDR_LOOPS: usize = 3;

/// The largest loop order of one connected component with a closed chiral
/// fermion loop that the NDR-Larin scheme admits: the one-loop axial triangle,
/// the two-loop singlet vertex that encloses it, and its three-loop QCD
/// corrections outside the closed current. A nonvanishing admitted component
/// has a degree of divergence of at most one, see [`MAX_LARIN_DEGREE`], and the
/// trace keeps only even powers of the loop mass, so each of its counterterms
/// is independent of that mass and cancels in an anomaly-free doublet sum.
const MAX_LARIN_LOOPS: usize = 3;

/// The largest superficial degree of divergence of a three-loop connected
/// component with a closed chiral fermion loop that the NDR-Larin scheme
/// admits. Its counterterms are then polynomials of degree at most one in the
/// loop mass, in which the odd Larin trace keeps no mass term, so they cancel
/// in an anomaly-free doublet sum. A power-divergent three-loop two-point
/// component could leave a counterterm quadratic in the loop mass; the `Z Z`
/// double triangle is refused earlier for its two closed chiral loops, and the
/// bound keeps refusing the others, such as the `Z gamma` double triangle,
/// whatever their symmetry. The power-divergent one- and two-loop components,
/// the `Z` mixing with a photon or a gluon through one closed loop, vanish by
/// Furry's theorem, the trace of a single color generator or a Levi-Civita
/// tensor of one momentum.
const MAX_LARIN_DEGREE: i32 = 1;

/// The loop order from which [`MAX_LARIN_DEGREE`] bounds a closed component.
const MIN_LARIN_DEGREE_LOOPS: usize = 3;

/// Where the admitted chiral factors of an NDR-Larin subgraph sit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum ChiralLines {
    /// Only on open fermion lines, reduced with the NDR algebra.
    Open,
    /// Only on closed fermion loops, as Larin axial currents.
    Closed,
}

/// Admit the chiral `vertices` of `subgraph` under NDR.
///
/// Every connected component of `subgraph` with a chiral vertex must have at
/// most [`MAX_NDR_LOOPS`] loops; each chiral factor must sit on an open fermion
/// line, and each open line carries at most one chiral factor per monomial.
/// Vector-only closed fermion loops are admitted alongside.
pub(super) fn admit_ndr(
    graph: &Graph,
    subgraph: &SuBitGraph,
    vertices: &BTreeSet<NodeIndex>,
) -> Result<(), NdrRefusal> {
    for component in chiral_components(graph, subgraph, vertices) {
        let loops = graph.n_loops(&component);
        if loops > MAX_NDR_LOOPS {
            return Err(NdrRefusal::Multiloop(loops));
        }
        let insertions = ChiralInsertions::new(graph, &component, vertices)?;
        if !insertions.closed.is_empty() {
            return Err(NdrRefusal::ClosedChiralLoop);
        }
        insertions.admit_open_lines()?;
    }
    Ok(())
}

/// Admit the chiral `vertices` of `subgraph` under NDR-Larin.
///
/// A subgraph whose chiral factors all sit on open lines follows
/// [`admit_ndr`]. Otherwise every chiral component closes its chiral factors
/// into fermion loops: at most [`MAX_LARIN_LOOPS`] loops per component, one
/// closed chiral loop per component, whose several Levi-Civita tensors would
/// need a pairing prescription, one chiral factor per closed loop and
/// monomial, each an axial-vector current of a vector boson leaving the
/// subgraph, no boson or part of the component that does not leave it joining
/// two vertices of the closed chiral loop, whose correction to the current
/// would need Larin's finite non-singlet renormalization, and a degree of
/// divergence of at most [`MAX_LARIN_DEGREE`] per three-loop component. Open
/// and closed chiral factors in one subgraph are refused: one Dirac scheme
/// reduces the whole analytic numerator.
pub(super) fn admit_ndr_larin(
    graph: &Graph,
    subgraph: &SuBitGraph,
    vertices: &BTreeSet<NodeIndex>,
) -> Result<ChiralLines, LarinRefusal> {
    let (mut open, mut closed) = (false, false);
    for component in chiral_components(graph, subgraph, vertices) {
        let loops = graph.n_loops(&component);
        let insertions =
            ChiralInsertions::new(graph, &component, vertices).map_err(LarinRefusal::Line)?;
        if insertions.closed.is_empty() {
            if loops > MAX_NDR_LOOPS {
                return Err(LarinRefusal::Line(NdrRefusal::Multiloop(loops)));
            }
            insertions.admit_open_lines().map_err(LarinRefusal::Line)?;
            open = true;
            continue;
        }
        if loops > MAX_LARIN_LOOPS {
            return Err(LarinRefusal::Multiloop(loops));
        }
        if !insertions.open.is_empty() {
            return Err(LarinRefusal::OpenAndClosedChiral);
        }
        if insertions.closed.len() > 1 {
            return Err(LarinRefusal::SeveralChiralLoops(insertions.closed.len()));
        }
        for (&line, (count, members)) in &insertions.closed {
            if *count > 1 {
                return Err(LarinRefusal::SeveralInsertionsOnLoop(*count));
            }
            if members
                .iter()
                .any(|&vertex| !LorentzCtx::is_axial_current(graph, subgraph, vertex))
            {
                return Err(LarinRefusal::NonAxialCurrent);
            }
            if insertions.corrects_loop(graph, &component, line) {
                return Err(LarinRefusal::CurrentCorrection);
            }
        }
        let degree = graph.compute_dod(&component);
        if loops >= MIN_LARIN_DEGREE_LOOPS && degree > MAX_LARIN_DEGREE {
            return Err(LarinRefusal::PowerDivergent(degree));
        }
        closed = true;
    }
    match (open, closed) {
        (true, true) => Err(LarinRefusal::OpenAndClosedChiral),
        (false, true) => Ok(ChiralLines::Closed),
        _ => Ok(ChiralLines::Open),
    }
}

/// The connected components of `subgraph` with a chiral vertex.
fn chiral_components(
    graph: &Graph,
    subgraph: &SuBitGraph,
    vertices: &BTreeSet<NodeIndex>,
) -> Vec<SuBitGraph> {
    graph
        .underlying
        .connected_components(subgraph)
        .into_iter()
        .filter(|component| {
            graph
                .underlying
                .iter_nodes_of(component)
                .any(|(vertex, _, _)| vertices.contains(&vertex))
        })
        .collect()
}

/// The chiral factors of one connected component, counted per monomial on the
/// spinor line through each chiral vertex.
struct ChiralInsertions {
    lines: FermionLines,
    /// The chiral factors on each open line.
    open: BTreeMap<Hedge, usize>,
    /// The chiral factors on each closed loop, with the chiral vertices on it.
    closed: BTreeMap<Hedge, (usize, Vec<NodeIndex>)>,
}

impl ChiralInsertions {
    /// # Errors
    ///
    /// [`NdrRefusal::UnsupportedFermionFlow`] for an ambiguous spinor path and
    /// [`NdrRefusal::ExplicitClosedChiralTrace`] for a chiral factor that closes
    /// its own Dirac trace or sits at a vertex without spinor legs.
    fn new(
        graph: &Graph,
        component: &SuBitGraph,
        vertices: &BTreeSet<NodeIndex>,
    ) -> Result<Self, NdrRefusal> {
        let lines = FermionLines::new(graph, component)?;
        let mut open = BTreeMap::<Hedge, usize>::new();
        let mut closed = BTreeMap::<Hedge, (usize, Vec<NodeIndex>)>::new();
        let chiral = graph
            .underlying
            .iter_nodes_of(component)
            .filter(|(vertex, _, _)| vertices.contains(vertex));
        for (vertex, _, data) in chiral {
            let numerator = data.num.value.expression();
            let count = chiral_insertions(numerator)?;
            // A chiral factor at a vertex without spinor legs closes its own
            // Dirac trace inside the vertex.
            let line = lines
                .line_through(vertex)
                .ok_or(NdrRefusal::ExplicitClosedChiralTrace)?;
            if lines.is_closed(line) {
                let (total, members) = closed.entry(line).or_default();
                *total += count;
                members.push(vertex);
            } else {
                *open.entry(line).or_default() += count;
            }
        }
        Ok(Self {
            lines,
            open,
            closed,
        })
    }

    /// At most one chiral factor per open line and monomial.
    fn admit_open_lines(&self) -> Result<(), NdrRefusal> {
        match self.open.values().find(|&&count| count > 1) {
            Some(&count) => Err(NdrRefusal::MultipleInsertionsOnLine(count)),
            None => Ok(()),
        }
    }

    /// Whether `component` corrects the current of the closed `line`.
    ///
    /// The current is corrected by a boson edge of `component` that joins two
    /// vertices of `line`, and by a connected part of `component` off `line`
    /// that has no edge leaving `component` and attaches to at least two
    /// vertices of `line`, such as a self-energy-dressed gluon or a
    /// three-gluon vertex across the loop: every momentum such a part takes
    /// from the loop returns to it. A part that reaches an open fermion line
    /// or an external boson of `component` carries its momentum out of the
    /// closed current instead.
    fn corrects_loop(&self, graph: &Graph, component: &SuBitGraph, line: Hedge) -> bool {
        let model = &graph.model;
        let on_line = |vertex: NodeIndex| self.lines.line_through(vertex) == Some(line);
        let bridged = graph
            .underlying
            .iter_edges_of(component)
            .filter(|(_, _, data)| !data.data.particle.is_fermion(model))
            .any(|(pair, _, _)| match pair {
                HedgePair::Paired { source, sink } => [source, sink]
                    .into_iter()
                    .all(|hedge| on_line(graph.underlying.node_id(hedge))),
                _ => false,
            });
        bridged
            || off_line_parts(graph, component, on_line)
                .into_iter()
                .any(|part| !part.leaves && part.attachments.len() > 1)
    }
}

/// A connected part of a component off the vertices of one closed fermion
/// loop.
#[derive(Default)]
struct OffLinePart {
    /// The loop vertices that edges of the part attach to.
    attachments: BTreeSet<NodeIndex>,
    /// Whether an edge of the part leaves the component.
    leaves: bool,
}

/// The connected parts of `component` after removing the vertices for which
/// `on_line` holds, together with the edges at those vertices.
fn off_line_parts(
    graph: &Graph,
    component: &SuBitGraph,
    on_line: impl Fn(NodeIndex) -> bool,
) -> Vec<OffLinePart> {
    // The far end of each half-edge at an off-line vertex, `None` when the
    // half-edge leaves the component.
    let mut ends = Vec::new();
    for (vertex, hedges, _) in graph.underlying.iter_nodes_of(component) {
        if on_line(vertex) {
            continue;
        }
        for hedge in hedges {
            let partner = graph.underlying.inv(hedge);
            let internal =
                partner != hedge && component.includes(&hedge) && component.includes(&partner);
            ends.push((vertex, internal.then(|| graph.underlying.node_id(partner))));
        }
    }
    let mut parent = ends
        .iter()
        .map(|&(vertex, _)| (vertex, vertex))
        .collect::<BTreeMap<_, _>>();
    let find = |parent: &BTreeMap<NodeIndex, NodeIndex>, mut vertex: NodeIndex| {
        while let Some(&next) = parent.get(&vertex)
            && next != vertex
        {
            vertex = next;
        }
        vertex
    };
    for &(vertex, end) in &ends {
        if let Some(other) = end
            && !on_line(other)
        {
            let (first, second) = (find(&parent, vertex), find(&parent, other));
            if first != second {
                parent.insert(first, second);
            }
        }
    }
    let mut parts = BTreeMap::<NodeIndex, OffLinePart>::new();
    for (vertex, end) in ends {
        let part = parts.entry(find(&parent, vertex)).or_default();
        match end {
            None => part.leaves = true,
            Some(other) if on_line(other) => {
                part.attachments.insert(other);
            }
            Some(_) => {}
        }
    }
    parts.into_values().collect()
}

/// The largest number of chiral factors in one monomial of a vertex
/// numerator, inspecting additive terms separately.
///
/// # Errors
///
/// [`NdrRefusal::ExplicitClosedChiralTrace`] when a chiral factor sits inside
/// an explicit Dirac trace.
fn chiral_insertions(numerator: &Atom) -> Result<usize, NdrRefusal> {
    let expanded = numerator.expand();
    match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().try_fold(0, |most, term| {
            chiral_factors(term).map(|count| most.max(count))
        }),
        term => chiral_factors(term),
    }
}

/// The number of chiral factors of one monomial.
fn chiral_factors(term: AtomView<'_>) -> Result<usize, NdrRefusal> {
    let is_chiral = |symbol: Symbol| LorentzCtx::chiral_symbols().contains(&symbol);
    match term {
        AtomView::Fun(function) if is_chiral(function.get_symbol()) => Ok(1),
        AtomView::Fun(function) if function.get_symbol() == SPENSO_TAG.trace => {
            if LorentzCtx::chiral_symbols()
                .into_iter()
                .any(|symbol| term.contains_symbol(symbol))
            {
                Err(NdrRefusal::ExplicitClosedChiralTrace)
            } else {
                Ok(0)
            }
        }
        // Spinor chains list their gamma matrices as arguments.
        AtomView::Fun(function) => function
            .iter()
            .try_fold(0, |count, argument| Ok(count + chiral_factors(argument)?)),
        AtomView::Mul(product) => product
            .iter()
            .try_fold(0, |count, factor| Ok(count + chiral_factors(factor)?)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let count = chiral_factors(base)?;
            Ok(usize::try_from(exponent).map_or(count, |exponent| count * exponent))
        }
        AtomView::Add(sum) => sum.iter().try_fold(0, |most, term| {
            chiral_factors(term).map(|count| most.max(count))
        }),
        AtomView::Num(_) | AtomView::Var(_) => Ok(0),
    }
}

/// The spinor paths through the fermion half-edges of one subgraph component.
///
/// Paths are joined through the two ends of every internal fermion propagator
/// and through the incoming and outgoing spinor ports of every vertex. A
/// fermion half-edge that is not paired inside the component, including one
/// of an edge between two included vertices that the subgraph omits, is a
/// boundary end of an open line.
struct FermionLines {
    /// Union-find parents of the fermion half-edges at component vertices.
    parent: BTreeMap<Hedge, Hedge>,
    /// The boundary ends of open lines.
    ends: Vec<Hedge>,
    /// One fermion half-edge of each vertex with spinor legs.
    vertex_ports: BTreeMap<NodeIndex, Hedge>,
}

impl FermionLines {
    /// # Errors
    ///
    /// [`NdrRefusal::UnsupportedFermionFlow`] for a vertex whose fermion legs
    /// are not one incoming and one outgoing Dirac fermion: Majorana,
    /// multi-fermion and clashing-arrow vertices have no unambiguous spinor path.
    fn new(graph: &Graph, component: &SuBitGraph) -> Result<Self, NdrRefusal> {
        let model = &graph.model;
        let mut lines = Self {
            parent: BTreeMap::new(),
            ends: Vec::new(),
            vertex_ports: BTreeMap::new(),
        };
        for (vertex, hedges, _) in graph.underlying.iter_nodes_of(component) {
            let fermions = hedges
                .filter(|&hedge| graph[graph.underlying[&hedge]].particle.is_fermion(model))
                .collect::<Vec<_>>();
            let [first, second] = match fermions[..] {
                [] => continue,
                [first, second] => [first, second],
                _ => return Err(NdrRefusal::UnsupportedFermionFlow(vertex.0)),
            };
            let outgoing = |hedge: Hedge| {
                let particle = &graph[graph.underlying[&hedge]].particle;
                if particle.is_self_antiparticle(model) {
                    return None;
                }
                let forward = graph.underlying.flow(hedge) == Flow::Source;
                Some(forward == (particle.orientation(model) == Orientation::Default))
            };
            match (outgoing(first), outgoing(second)) {
                (Some(first_out), Some(second_out)) if first_out != second_out => {}
                _ => return Err(NdrRefusal::UnsupportedFermionFlow(vertex.0)),
            }
            lines.parent.insert(first, first);
            lines.parent.insert(second, second);
            lines.union(first, second);
            lines.vertex_ports.insert(vertex, first);
        }
        let hedges = lines.parent.keys().copied().collect::<Vec<_>>();
        for hedge in hedges {
            let partner = graph.underlying.inv(hedge);
            if partner != hedge
                && component.includes(&hedge)
                && component.includes(&partner)
                && lines.parent.contains_key(&partner)
            {
                lines.union(hedge, partner);
            } else {
                lines.ends.push(hedge);
            }
        }
        Ok(lines)
    }

    fn find(&self, mut hedge: Hedge) -> Hedge {
        while let Some(&parent) = self.parent.get(&hedge)
            && parent != hedge
        {
            hedge = parent;
        }
        hedge
    }

    fn union(&mut self, first: Hedge, second: Hedge) {
        let (first, second) = (self.find(first), self.find(second));
        if first != second {
            self.parent.insert(first, second);
        }
    }

    /// The line through the spinor ports of `vertex`, if it has any.
    fn line_through(&self, vertex: NodeIndex) -> Option<Hedge> {
        self.vertex_ports
            .get(&vertex)
            .map(|&hedge| self.find(hedge))
    }

    /// Whether `line` is a closed fermion cycle, without boundary ends.
    fn is_closed(&self, line: Hedge) -> bool {
        !self.ends.iter().any(|&end| self.find(end) == line)
    }
}
