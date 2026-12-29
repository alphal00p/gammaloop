//! One-loop non-singlet BMHV admission, port barring, loop-momentum embedding,
//! physical port projection, and finite axial Ward-identity restoration.

use eyre::Result;
use idenso::dirac::{AGS, BmhvSpaces, LorentzSpace};
use idenso::tensor::SymbolicTensor;
use linnet::half_edge::involution::Hedge;
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph};
use spenso::network::library::symbolic::ETS;
use spenso::structure::IndexedStructure;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::{LibraryRep, Minkowski};
use spenso::structure::slot::{IsAbstractSlot, ParseableAind, SlotMatch, SlotMatcher};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};
use symbolica::function;

use super::fermion_lines::outgoing;
use super::{BmhvRefusal, ChiralSource, LorentzCtx};
use crate::graph::Graph;
use crate::model::ParticleIdGammaLoopExt;
use crate::utils::{GS, W_};
use crate::uv::UltravioletGraph;

/// The BMHV spaces of GammaLoop: full dimension `d` and hatted dimension `dh`.
pub(super) fn spaces() -> BmhvSpaces {
    BmhvSpaces::new(GS.dim, GS.dim_hat).expect("d and dh are distinct symbols")
}

/// Qualify a BMHV subgraph with chiral factors at `first` and `count - 1`
/// further sources: one loop, one chiral vertex that is an axial-vector
/// current leaving the subgraph, on a fermion line with a vector exchange.
pub(super) fn admit(
    graph: &Graph,
    subgraph: &SuBitGraph,
    first: ChiralSource,
    count: usize,
    chiral_propagator: bool,
) -> Result<(), BmhvRefusal> {
    let loops = graph.n_loops(subgraph);
    if loops != 1 {
        return Err(BmhvRefusal::Multiloop(loops));
    }
    if chiral_propagator {
        return Err(BmhvRefusal::ChiralPropagator);
    }
    if count != 1 {
        return Err(BmhvRefusal::SeveralInsertions(count));
    }
    let (vertex, mut hedges, _) = graph
        .underlying
        .iter_nodes_of(subgraph)
        .find(|(vertex, _, _)| ChiralSource::Vertex(vertex.0) == first)
        .expect("the chiral vertex belongs to the subgraph");
    if hedges.all(|hedge| subgraph.includes(&hedge)) {
        return Err(BmhvRefusal::InternalCurrent);
    }
    let model = &graph.model;
    // The restoration belongs to one spinor line, so every vertex of the loop may only continue
    // one fermion or ghost line.
    for (vertex, hedges, _) in graph.underlying.iter_nodes_of(subgraph) {
        let particle = |hedge: Hedge| &graph[graph.underlying[&hedge]].particle;
        let legs = hedges
            .filter(|&hedge| particle(hedge).is_anticommutating(model))
            .collect::<Vec<_>>();
        let continues_line = match legs[..] {
            [] => true,
            [first, second] => {
                let kind = |leg: Hedge| {
                    let particle = particle(leg).particle().resolve(model);
                    (particle.is_fermion(), particle.is_ghost())
                };
                kind(first) == kind(second)
                    && match [first, second].map(|leg| outgoing(graph, leg)) {
                        [Some(first), Some(second)] => first != second,
                        // A fermion that is its own antiparticle has no direction.
                        _ => kind(first) == (true, false),
                    }
            }
            _ => false,
        };
        if !continues_line {
            return Err(BmhvRefusal::Contact(vertex.0));
        }
    }
    let (fermions, bosons): (Vec<_>, Vec<_>) = graph
        .underlying
        .iter_edges_of(subgraph)
        .filter(|(pair, _, _)| pair.is_paired())
        .map(|(_, _, data)| data.data)
        .partition(|edge| edge.particle.is_fermion(model));
    if bosons.is_empty() {
        return Err(BmhvRefusal::SingletLoop);
    }
    // The finite restoration assumes a vectorially coupled vector-boson
    // exchange in Feynman gauge.
    if fermions.is_empty() || !bosons.iter().all(|edge| LorentzCtx::is_vector(edge, model)) {
        return Err(BmhvRefusal::NonVectorExchange);
    }
    // The restoration -4 R_A is the Ward identity of an axial-vector current.
    if !LorentzCtx::is_axial_current(graph, subgraph, vertex) {
        return Err(BmhvRefusal::NonAxialCurrent);
    }
    Ok(())
}

/// The finite non-singlet axial renormalization `-4 R_A` of a qualified
/// one-loop BMHV subgraph, given its `1/epsilon` residue.
pub(super) fn restore_axial_ward_identity(residue: &Atom) -> Atom {
    let gamma5 = function!(AGS.gamma5, W_.x_, W_.y_);
    let axial = residue
        .replace(function!(AGS.projp, W_.x_, W_.y_))
        .with(&gamma5 / Atom::num(2))
        .replace(function!(AGS.projm, W_.x_, W_.y_))
        .with(-&gamma5 / Atom::num(2))
        .expand();
    let axial_terms = match axial.as_view() {
        AtomView::Add(sum) => sum
            .iter()
            .filter(|term| term.contains_symbol(AGS.gamma5))
            .map(|term| term.to_owned())
            .collect::<Vec<_>>(),
        view => [view.to_owned()]
            .into_iter()
            .filter(|term| term.contains_symbol(AGS.gamma5))
            .collect(),
    };
    Atom::num(-4) * Atom::sum(axial_terms)
}

/// Bar every open `mink(d, mu)` port of `integrand` through Spenso's slice
/// embedding `proj(mink(d, mu), mink(slice(d, 0, 4), x))`, leaving internal
/// lines and loop momenta in full `d` dimensions.
pub(super) fn bar_open_ports(
    spaces: BmhvSpaces,
    integrand: SymbolicTensor<IndexedStructure>,
) -> Result<SymbolicTensor<IndexedStructure>> {
    let minkowski = LibraryRep::from(Minkowski {}).symbol();
    let bar_rep = spaces.bar_rep();
    let dummies = SymbolicTensor::<IndexedStructure>::reserved_dummies([&integrand]);
    let mut expression = integrand.expression().clone();
    for slot in integrand.structure().logical_slots() {
        let port = slot.to_atom();
        let mut slots = SlotMatcher::default();
        let SlotMatch::Explicit(explicit) = slots.classify(port.as_view()) else {
            continue;
        };
        let representation = explicit.representation();
        if representation.head() != minkowski
            || spaces.space(explicit.dimension()) != Some(LorentzSpace::Full)
        {
            continue;
        }
        let barred = bar_rep.to_symbolic([dummies.fresh_index().to_atom()]);
        expression = expression
            .replace(port.to_pattern())
            .with(barred.to_pattern())
            * ETS.proj_literal(&port, &barred);
    }
    Ok(integrand.with_checked_expression(expression)?)
}

/// Write barred and hatted loop-momentum components through full components and
/// the BMHV embedding tensors so Vakint tensor projection runs in `d` dimensions.
pub(super) fn embed_loop_momenta(
    spaces: BmhvSpaces,
    integrand: &SymbolicTensor<IndexedStructure>,
) -> Result<SymbolicTensor<IndexedStructure>> {
    let minkowski = LibraryRep::from(Minkowski {}).symbol();
    let full = spaces.full_rep().to_symbolic([]);
    let mut vectors = Vec::new();
    integrand.expression().visitor(&mut |node| {
        if let AtomView::Fun(vector) = node
            && [GS.emr_mom, GS.loop_mom].contains(&vector.get_symbol())
            && let Some(AtomView::Fun(representation)) = vector.iter().last()
            && representation.get_symbol() == minkowski
            && representation.get_nargs() > 0
            && matches!(
                spaces.space(representation.get(0)),
                Some(LorentzSpace::Bar | LorentzSpace::Hat)
            )
        {
            let compact_full = FunctionBuilder::new(vector.get_symbol())
                .add_args(vector.iter().take(vector.get_nargs() - 1))
                .add_arg(&full)
                .finish();
            if !vectors.contains(&compact_full) {
                vectors.push(compact_full);
            }
        }
        true
    });
    if vectors.is_empty() {
        return Ok(integrand.clone());
    }
    let partial = SymbolicTensor::<PartialStructure>::from(integrand.clone());
    Ok(spaces
        .embed_in_full_space(&partial, vectors)?
        .try_into_indexed()?)
}

/// Undo [`bar_open_ports`] after BMHV algebra closes embeddings: map both
/// explicit `proj(mink(d, mu), mink(slice(d, 0, 4), x))` and compacted
/// `proj(mink(d, mu), p(mink(slice(d, 0, 4))))` back to the full port `mu`.
pub(super) fn project_physical_ports(
    spaces: BmhvSpaces,
    integrand: SymbolicTensor<IndexedStructure>,
) -> Result<SymbolicTensor<IndexedStructure>> {
    let expanded = integrand.expression().expand();
    let terms = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect::<Vec<_>>(),
        view => vec![view.to_owned()],
    };
    let projected = terms
        .into_iter()
        .map(|mut term| {
            // Each port's dummy is local to its term after the algebra renamed
            // dummies, so identify the ports term by term.
            while let Some((embedding, port, barred)) = first_bar_embedding(spaces, &term) {
                term = if let AtomView::Fun(vector) = barred.as_view()
                    && spaces.vector_space(barred.as_view()).is_some()
                {
                    let component = FunctionBuilder::new(vector.get_symbol())
                        .add_args(vector.iter().take(vector.get_nargs() - 1))
                        .add_arg(&port)
                        .finish();
                    term.replace(embedding.to_pattern())
                        .with(component.to_pattern())
                } else {
                    term.replace(embedding.to_pattern())
                        .with(Atom::one())
                        .replace(barred.to_pattern())
                        .with(port.to_pattern())
                };
            }
            term
        })
        .collect::<Vec<_>>();
    Ok(integrand.with_checked_expression(Atom::sum(projected))?)
}

/// The Lorentz subspace of an explicit Minkowski slot or compact rank-one vector.
fn port_space(spaces: BmhvSpaces, atom: AtomView<'_>) -> Option<LorentzSpace> {
    if let Some(space) = spaces.vector_space(atom) {
        return Some(space);
    }
    let SlotMatch::Explicit(slot) = SlotMatcher::default().classify(atom) else {
        return None;
    };
    let minkowski = LibraryRep::from(Minkowski {}).symbol();
    (slot.representation().head() == minkowski && slot.representation().wrapper().is_none())
        .then(|| spaces.space(slot.dimension()))
        .flatten()
}

/// The first barred `proj` embedding factor of `term` and its `(full, barred)` ports.
///
/// `spenso::proj` is symmetric and stores its arguments in Symbolica's canonical
/// order, so the spaces of the two ports distinguish full from barred.
fn first_bar_embedding(spaces: BmhvSpaces, term: &Atom) -> Option<(Atom, Atom, Atom)> {
    let mut found = None;
    term.visitor(&mut |node| {
        if found.is_none()
            && let AtomView::Fun(function) = node
            && function.get_symbol() == ETS.proj
            && function.get_nargs() == 2
        {
            let (first, second) = (function.get(0), function.get(1));
            match (port_space(spaces, first), port_space(spaces, second)) {
                (Some(LorentzSpace::Full), Some(LorentzSpace::Bar)) => {
                    found = Some((node.to_owned(), first.to_owned(), second.to_owned()));
                }
                (Some(LorentzSpace::Bar), Some(LorentzSpace::Full)) => {
                    found = Some((node.to_owned(), second.to_owned(), first.to_owned()));
                }
                _ => {}
            }
        }
        found.is_none()
    });
    found
}
