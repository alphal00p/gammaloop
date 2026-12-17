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
//!
//! A gluon exchanged across the axial vertex of a closed loop is a one-loop
//! vertex subgraph on which that loop is cut open. Its enclosing subgraph
//! closes the loop again and reads its vertex in Larin's form, so NDR-Larin
//! classifies the vertex by its line in the complete graph, see
//! [`singlet_current`], and reduces both subgraphs in Larin's form. Every
//! other one-loop QCD correction of the closed loop, a quark self-energy on one
//! of its propagators or a gluon across one of its gluon vertices, has no UV
//! divergent subgraph that contains the axial vertex, so its subgraphs keep the
//! conventional algebra and only the closed loop is read in Larin's form.

use std::collections::{BTreeMap, BTreeSet};

use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{Flow, Hedge, HedgePair, Orientation};
use linnet::half_edge::subgraph::{Inclusion, ModifySubSet, SuBitGraph, SubSetLike, SubSetOps};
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
/// the two-loop singlet vertex that encloses it, and their QCD corrections
/// outside the closed current or by one gluon on the closed loop. A nonvanishing admitted component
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
    /// On one open fermion line that the complete graph closes into a singlet
    /// current: the one-loop gluon correction of that Larin axial current.
    ClosedCurrentVertex,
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
/// [`admit_ndr`], unless the complete graph closes such a line into a
/// [`singlet_current`]: it must then be the one-loop gluon correction of that
/// current, see [`ChiralInsertions::admit_current_vertex`]. Otherwise every
/// chiral component closes its chiral factors into fermion loops: at most
/// [`MAX_LARIN_LOOPS`] loops per component, one closed chiral loop per
/// component, whose several Levi-Civita tensors would need a pairing
/// prescription, one chiral factor per closed loop and monomial, each an
/// axial-vector current of a vector boson leaving the subgraph, no correction
/// of the closed current other than one gluon joining two of its vertices, see
/// [`ChiralInsertions::admit_loop_corrections`], and a degree of divergence of
/// at most [`MAX_LARIN_DEGREE`] per three-loop component. Open and closed
/// chiral factors in one subgraph are refused: one Dirac scheme reduces the
/// whole analytic numerator.
pub(super) fn admit_ndr_larin(
    graph: &Graph,
    subgraph: &SuBitGraph,
    vertices: &BTreeSet<NodeIndex>,
    cutkosky_cuts: &[SuBitGraph],
) -> Result<ChiralLines, LarinRefusal> {
    let (mut open, mut closed) = (false, false);
    for component in chiral_components(graph, subgraph, vertices) {
        let loops = graph.n_loops(&component);
        let insertions =
            ChiralInsertions::new(graph, &component, vertices).map_err(LarinRefusal::Line)?;
        if insertions.closed.is_empty() {
            if insertions
                .open
                .values()
                .flat_map(|line| &line.vertices)
                .any(|&vertex| singlet_current(graph, vertex, cutkosky_cuts).is_some())
            {
                // The finite restoration multiplies the residue of the whole
                // subgraph, so no other component may share it.
                insertions.admit_current_vertex(graph, subgraph, cutkosky_cuts)?;
                if graph.underlying.connected_components(subgraph).len() != 1 {
                    return Err(LarinRefusal::CurrentCorrection);
                }
                return Ok(ChiralLines::ClosedCurrentVertex);
            }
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
        for (&line, ChiralLine { count, vertices }) in &insertions.closed {
            if *count > 1 {
                return Err(LarinRefusal::SeveralInsertionsOnLoop(*count));
            }
            for &vertex in vertices {
                if !LorentzCtx::is_axial_current(graph, subgraph, vertex) {
                    return Err(LarinRefusal::NonAxialCurrent);
                }
                insertions.admit_loop_corrections(
                    graph,
                    &component,
                    line,
                    vertex,
                    cutkosky_cuts,
                )?;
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

/// The vertex at which a color-singlet current couples to the fermion loop
/// through `vertex`, if the complete graph closes that line and the loop has
/// exactly one such vertex, all others coupling to gluons, and some of the
/// selected `cutkosky_cuts`, if there are any, leaves that loop uncut.
///
/// The complete graph is the root of the UV wood: every half-edge but those
/// the initial-state cut removes. Only such a singlet loop can lie closed in a
/// UV subgraph that reduces its axial vertex in Larin's form. A quark loop
/// with two currents, such as the top loop of the forward graph of
/// `Z* -> t t~` that carries the `Z` of both amplitudes, is the non-singlet
/// line of each amplitude and keeps the NDR algebra; a correction of a closed
/// loop with several currents is refused, so no forest reinserts an NDR vertex
/// into a Larin trace.
///
/// A loop that every selected Cutkosky cut of a forward-scattering graph crosses is
/// the open final-state line of every cut, even with a single current: in the
/// interference of the non-singlet `Z* -> t t~` amplitude with the singlet one
/// through a closed `b` loop, the cut top loop carries only the `Z` of the
/// former, the `Z` of the latter sitting on the `b` loop. No UV subgraph closes
/// that loop, and its vertex corrections keep the NDR algebra. A loop that
/// only some cuts cross stays a singlet loop: the cuts of one supergraph share
/// one UV forest, so in the interference of two singlet amplitudes, one cut
/// crossing either closed top loop, each loop is read in Larin's form for
/// every cut. A threshold E-surface is no Cutkosky cut: the threshold
/// counterterm of a singlet loop that it crosses keeps the scheme of the
/// integrand it subtracts.
fn singlet_current(
    graph: &Graph,
    vertex: NodeIndex,
    cutkosky_cuts: &[SuBitGraph],
) -> Option<NodeIndex> {
    let model = &graph.model;
    let is_fermion = |hedge: Hedge| graph[graph.underlying[&hedge]].particle.is_fermion(model);
    let mut fermions = graph.full_filter();
    fermions.subtract_with(&graph.initial_state_cut.left);
    let bosons = fermions
        .included_iter()
        .filter(|&hedge| !is_fermion(hedge))
        .collect::<Vec<_>>();
    for hedge in bosons {
        fermions.sub(hedge);
    }
    let component = graph
        .underlying
        .connected_components(&fermions)
        .into_iter()
        .find(|component| {
            graph
                .underlying
                .iter_nodes_of(component)
                .any(|(node, _, _)| node == vertex)
        })?;
    if !cutkosky_cuts.is_empty() && cutkosky_cuts.iter().all(|cut| component.intersects(cut)) {
        return None;
    }
    // A line through an ambiguous vertex is no Dirac loop.
    let lines = FermionLines::new(graph, &component).ok()?;
    if !lines.is_closed(lines.line_through(vertex)?) {
        return None;
    }
    let mut currents =
        graph
            .underlying
            .iter_nodes_of(&component)
            .filter_map(|(node, mut hedges, _)| {
                hedges
                    .any(|hedge| {
                        !is_fermion(hedge)
                            && !LorentzCtx::is_gluon(&graph[graph.underlying[&hedge]], model)
                    })
                    .then_some(node)
            });
    match (currents.next(), currents.next()) {
        (Some(current), None) => Some(current),
        _ => None,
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

/// The chiral factors on one spinor line.
#[derive(Default)]
struct ChiralLine {
    /// The chiral factors per monomial, summed over the vertices.
    count: usize,
    /// The chiral vertices on the line.
    vertices: Vec<NodeIndex>,
}

/// The chiral factors of one connected component on the spinor line through
/// each chiral vertex.
struct ChiralInsertions {
    lines: FermionLines,
    open: BTreeMap<Hedge, ChiralLine>,
    closed: BTreeMap<Hedge, ChiralLine>,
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
        let mut open = BTreeMap::<Hedge, ChiralLine>::new();
        let mut closed = BTreeMap::<Hedge, ChiralLine>::new();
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
            let chiral = if lines.is_closed(line) {
                closed.entry(line).or_default()
            } else {
                open.entry(line).or_default()
            };
            chiral.count += count;
            chiral.vertices.push(vertex);
        }
        Ok(Self {
            lines,
            open,
            closed,
        })
    }

    /// At most one chiral factor per open line and monomial.
    fn admit_open_lines(&self) -> Result<(), NdrRefusal> {
        match self.open.values().find(|line| line.count > 1) {
            Some(line) => Err(NdrRefusal::MultipleInsertionsOnLine(line.count)),
            None => Ok(()),
        }
    }

    /// Admit the complete `subgraph` as the one-loop gluon correction of a
    /// singlet current on an open line: exactly one loop, only gluons among
    /// its bosons, and one chiral vertex, the axial-vector current of the
    /// loop. Larin's finite non-singlet renormalization is restored at one
    /// loop only.
    fn admit_current_vertex(
        &self,
        graph: &Graph,
        subgraph: &SuBitGraph,
        cutkosky_cuts: &[SuBitGraph],
    ) -> Result<(), LarinRefusal> {
        self.admit_open_lines().map_err(LarinRefusal::Line)?;
        let model = &graph.model;
        let mut vertices = self.open.values().flat_map(|line| &line.vertices);
        let (Some(&vertex), None) = (vertices.next(), vertices.next()) else {
            return Err(LarinRefusal::CurrentCorrection);
        };
        let only_gluons = graph
            .underlying
            .iter_edges_of(subgraph)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, _, data)| data.data)
            .all(|edge| edge.particle.is_fermion(model) || LorentzCtx::is_gluon(edge, model));
        if graph.n_loops(subgraph) != 1
            || !only_gluons
            || singlet_current(graph, vertex, cutkosky_cuts) != Some(vertex)
        {
            return Err(LarinRefusal::CurrentCorrection);
        }
        if !LorentzCtx::is_axial_current(graph, subgraph, vertex) {
            return Err(LarinRefusal::NonAxialCurrent);
        }
        Ok(())
    }

    /// Admit the corrections in `component` of the current that the axial
    /// `vertex` couples to the closed `line`: none, or one gluon joining two
    /// other vertices of the loop, which completes its one-loop QCD
    /// corrections.
    ///
    /// The gluon and either arc of the loop between its ends form a one-loop
    /// subgraph. Between the two neighbors of `vertex`, the arc through
    /// `vertex` forms the vertex subgraph of [`Self::admit_current_vertex`],
    /// which only a singlet loop reduces in Larin's form. Any other gluon is a
    /// quark self-energy on a propagator of the loop, a correction of one of
    /// its gluon vertices, or a gluon across `vertex` and a further vertex. Its
    /// arc without `vertex` forms a subgraph without chiral factor, which keeps
    /// the conventional algebra: Larin's scheme changes only the axial vertex,
    /// so `Z_2`, `Z_m` and the `q q g` vertex need no finite renormalization.
    /// Its arc through `vertex` has at least three quark propagators, and a
    /// one-loop subgraph of one gluon and `n` quark propagators, whose
    /// vertices carry no momenta, has the degree of divergence
    /// `4 - 2 - n <= -1`: no UV divergent one-loop subgraph contains `vertex`
    /// but the vertex subgraph between its neighbors, so the subgraph of such
    /// a gluon is never an NDR vertex reinserted into the Larin trace. A
    /// multiloop subgraph that cuts the loop open at `vertex` is refused by
    /// [`Self::admit_current_vertex`].
    ///
    /// The loop is corrected by a boson edge of `component` that joins two
    /// vertices of `line`, and by a connected part of `component` off `line`
    /// that has no edge leaving `component` and attaches to at least two
    /// vertices of `line`, such as a self-energy-dressed gluon or a
    /// three-gluon vertex across the loop: every momentum such a part takes
    /// from the loop returns to it. A part that reaches an open fermion line
    /// or an external boson of `component` carries its momentum out of the
    /// closed current instead. Such a closed part, a second bridge and a
    /// bridge other than a gluon are two-loop or electroweak corrections of the
    /// current, whose finite renormalization is not implemented, and are
    /// refused.
    fn admit_loop_corrections(
        &self,
        graph: &Graph,
        component: &SuBitGraph,
        line: Hedge,
        vertex: NodeIndex,
        cutkosky_cuts: &[SuBitGraph],
    ) -> Result<(), LarinRefusal> {
        let model = &graph.model;
        let on_line = |vertex: NodeIndex| self.lines.line_through(vertex) == Some(line);
        if off_line_parts(graph, component, on_line)
            .into_iter()
            .any(|part| !part.leaves && part.attachments.len() > 1)
        {
            return Err(LarinRefusal::CurrentCorrection);
        }
        let mut bridges = graph
            .underlying
            .iter_edges_of(component)
            .filter(|(_, _, data)| !data.data.particle.is_fermion(model))
            .filter_map(|(pair, _, data)| match pair {
                HedgePair::Paired { source, sink } => {
                    let ends = [source, sink].map(|hedge| graph.underlying.node_id(hedge));
                    ends.into_iter().all(on_line).then_some((ends, data.data))
                }
                _ => None,
            });
        match (bridges.next(), bridges.next()) {
            (None, _) => Ok(()),
            (Some((ends, gluon)), None)
                if LorentzCtx::is_gluon(gluon, model) && !ends.contains(&vertex) =>
            {
                let across = BTreeSet::from(ends) == self.loop_neighbors(graph, vertex);
                if across && singlet_current(graph, vertex, cutkosky_cuts) != Some(vertex) {
                    Err(LarinRefusal::CurrentCorrection)
                } else {
                    Ok(())
                }
            }
            _ => Err(LarinRefusal::CurrentCorrection),
        }
    }

    /// The vertices next to `vertex` along its closed fermion loop.
    fn loop_neighbors(&self, graph: &Graph, vertex: NodeIndex) -> BTreeSet<NodeIndex> {
        self.lines
            .parent
            .keys()
            .filter(|&&hedge| graph.underlying.node_id(hedge) == vertex)
            .map(|&hedge| graph.underlying.node_id(graph.underlying.inv(hedge)))
            .collect()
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
