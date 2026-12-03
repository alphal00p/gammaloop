//! Spinor paths of a UV subgraph and the NDR admission of its chiral factors.
//!
//! The NDR scheme anticommutes `gamma5` with every `d`-dimensional gamma
//! matrix. On an open fermion line this is consistent: the Dirac algebra never
//! closes a trace, and one `gamma5` is moved to the end of the line. On a closed
//! fermion loop the anticommuting `gamma5` trace has no consistent
//! `d`-dimensional continuation, and Idenso could still cancel or annihilate
//! it. The admission therefore follows the actual spinor paths of the
//! subgraph before any numerator algebra runs.

use std::collections::{BTreeMap, BTreeSet};

use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{Flow, Hedge, Orientation};
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph};
use spenso::network::tags::SPENSO_TAG;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use super::{LorentzCtx, NdrRefusal};
use crate::graph::Graph;
use crate::uv::UltravioletGraph;

/// The largest loop order of one connected chiral component that the NDR
/// scheme admits.
const MAX_NDR_LOOPS: usize = 3;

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
    for component in graph.underlying.connected_components(subgraph) {
        let chiral = graph
            .underlying
            .iter_nodes_of(&component)
            .filter(|(vertex, _, _)| vertices.contains(vertex))
            .map(|(vertex, _, data)| (vertex, data.num.value.expression()))
            .collect::<Vec<_>>();
        if chiral.is_empty() {
            continue;
        }
        let loops = graph.n_loops(&component);
        if loops > MAX_NDR_LOOPS {
            return Err(NdrRefusal::Multiloop(loops));
        }
        let lines = FermionLines::new(graph, &component)?;
        let mut insertions = BTreeMap::<Hedge, usize>::new();
        for (vertex, numerator) in chiral {
            let count = chiral_insertions(numerator)?;
            // A chiral factor at a vertex without spinor legs closes its own
            // Dirac trace inside the vertex.
            let line = lines
                .line_through(vertex)
                .ok_or(NdrRefusal::ExplicitClosedChiralTrace)?;
            if lines.is_closed(line) {
                return Err(NdrRefusal::ClosedChiralLoop);
            }
            *insertions.entry(line).or_default() += count;
        }
        if let Some(&count) = insertions.values().find(|&&count| count > 1) {
            return Err(NdrRefusal::MultipleInsertionsOnLine(count));
        }
    }
    Ok(())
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
