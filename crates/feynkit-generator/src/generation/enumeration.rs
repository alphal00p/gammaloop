//! Diagram enumeration with Linnet's native generator.
//!
//! Every allowed vertex rule is one generator signature, so rules with identical field content
//! (split UFO vertices, counterterms) give distinct diagrams, each with the automorphism count of
//! its rule-coloured graph. External legs are labelled by [`ExternalLabel`]: legs with equal label
//! and stub are interchangeable, which implements external-state symmetrization.
//!
//! Coupling orders and the fermion-loop range are budgets of the generator: it bounds them on
//! every partial field assignment, drops the assignments without a completion in range and checks
//! them exactly on the vertex rules (see
//! [`linnet::half_edge::generate::Query::weight`]). The other process filters run inside
//! the search through the generator's filter, after the budgets and at the earliest stage where
//! they are decided: bridges and special topologies on untyped topologies, and the special
//! topologies again with the masses of complete graphs.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::hash::Hash;
use std::iter;
use std::ops::Bound;

use feynkit_graph::ExternalState;
use feynkit_model::{Model, Particle, ParticleId, VertexRuleId};
use linnet::half_edge::canon::CanonicalForm;
use linnet::half_edge::generate::{
    Bridges, Countable, Diagram, DiagramView, DressingView, EdgeView, Legs, Plan, Query,
    SkeletonView, Structure, Stub, Theory,
};
use linnet::half_edge::involution::{Flow, Hedge};

#[cfg(test)]
use linnet::half_edge::NodeIndex;
#[cfg(test)]
use linnet::half_edge::involution::{HedgePair, Orientation};

use super::GenerationError;
use super::counterterms::OmittedCounterterms;
use super::graph::{Endpoint, ExternalNode, GeneratedEdge, GeneratedGraph};
use super::special_topologies::{PlainGraph, SpecialTopologyVetoes};
use crate::options::ResolvedRestrictions;
use crate::{Classes, GenerationType, Range, Request, Veto};

/// The label of an external leg during generation. Legs with equal labels and stubs are
/// interchangeable: symmetrized legs of one state share a label, all others are exact.
/// Under amplitude left/right symmetrization every symmetrized leg is labelled
/// [`Self::AcrossStates`]; its stub, the particle it enters with, then keys its class, so
/// incoming and outgoing legs of one crossed species are interchangeable.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ExternalLabel {
    Exact { state: ExternalState, index: usize },
    WithinState(ExternalState),
    AcrossStates,
}

/// A partial or complete untyped process topology. Fields identify particle/antiparticle pairs.
pub type GenerationSkeletonView<'a> = SkeletonView<'a, ParticleId, ExternalLabel>;
/// A partial or complete field and vertex-rule assignment on a complete process topology.
pub type GenerationDressingView<'a> = DressingView<'a, ParticleId, ExternalLabel>;
/// A complete process assignment at the arbitrary final-selection boundary.
pub type GenerationDiagramView<'a> = DiagramView<'a, ParticleId, ExternalLabel>;

/// A generator stub: the particle of its conjugate pair as field, flowing into the vertex for a
/// particle and out of it for an antiparticle. Self-conjugate particles are undirected.
pub(crate) type ParticleStub = Stub<ParticleId>;

/// Local equality colours of the generator fields and of the local vertex rules.
type ClassDistinctions = (Vec<(ParticleId, u32)>, Vec<(usize, u32)>);

/// The stub of a particle entering a vertex, as the particles of a UFO vertex do.
pub(crate) fn incoming_stub(model: &Model, particle: &Particle) -> ParticleStub {
    let id = model.particle_id(&particle.name).expect("a model particle");
    if particle.antiparticle == id {
        Stub::undirected(id)
    } else if particle.is_antiparticle() {
        Stub::outgoing(particle.antiparticle)
    } else {
        Stub::incoming(id)
    }
}

/// The vertex rules available to a generation request, one generator signature each.
pub(crate) struct VertexSignatures {
    pub(crate) rules: Vec<VertexRuleId>,
    pub(crate) stubs: Vec<Vec<ParticleStub>>,
    pub(super) bounds: CouplingBounds,
    /// The rules that are missing only because the request does not name the order that counts
    /// their loops.
    pub(crate) omitted: Option<OmittedCounterterms>,
}

impl VertexSignatures {
    /// The rules allowed by the vertex selections, the particle vetoes and the coupling-order
    /// upper bounds, see [`CouplingBounds::exceeded_by`].
    pub(crate) fn new(model: &Model, options: &Request) -> Result<Self, GenerationError> {
        let restrictions = options.restrictions.resolve(model)?;
        let mut signatures = Self {
            rules: vec![],
            stubs: vec![],
            bounds: CouplingBounds::new(model, options),
            omitted: None,
        };
        for (rule_index, rule) in model.vertex_rules().iter().enumerate() {
            let rule_id = model.vertex_rule_id_at(rule_index)?;
            if !restrictions.vertex(rule_id) {
                continue;
            }
            let particles = rule
                .particles
                .iter()
                .map(|particle| model.particle_by_id(*particle))
                .collect::<Result<Vec<_>, _>>()?;
            if rule
                .particles
                .iter()
                .any(|&particle| !restrictions.particle(particle))
            {
                continue;
            }
            let orders = rule.coupling_orders(model);
            if let Some(bound) = signatures.bounds.exceeded_by(&orders).next() {
                if signatures.bounds.only_default_excludes(&orders) {
                    let omitted = || OmittedCounterterms {
                        order: bound.name.clone(),
                        rules: Vec::new(),
                    };
                    let omitted = signatures.omitted.get_or_insert_with(omitted);
                    omitted.rules.push(rule.name.clone());
                }
                continue;
            }
            signatures.rules.push(rule_id);
            signatures.stubs.push(
                particles
                    .into_iter()
                    .map(|particle| incoming_stub(model, particle))
                    .collect(),
            );
        }
        Ok(signatures)
    }

    /// Only properties observed by the active physics request refine the core's structural
    /// field orbits. The integer colours are local equality labels, not model identities.
    fn class_distinctions(
        &self,
        model: &Model,
        options: &Request,
    ) -> Result<ClassDistinctions, GenerationError> {
        let cross_section = options.kind == GenerationType::CrossSection;
        let cut_states = if cross_section {
            options.process.covariant_cut_states(model, options.kind)?
        } else {
            Vec::new()
        };
        let unresolved = if cross_section {
            super::unresolved_cut_content(model, options)?
        } else {
            None
        };
        let distinguish_mass = [
            options.topology.self_energies,
            options.topology.leg_insertions,
            options.topology.tadpoles,
            options.topology.snails,
        ]
        .iter()
        .any(|veto| veto.massive != veto.massless);
        let mut field_keys = HashMap::new();
        let fields = self
            .stubs
            .iter()
            .flatten()
            .map(|stub| stub.field)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .map(|field| {
                let particle = model.particle_by_id(field)?;
                let anti = model.particle_by_id(particle.antiparticle)?;
                // A directed field represents both charges. Preserve charge and multiplicity
                // separately for every allowed final state, including covariant alternatives.
                let cut_content = cut_states
                    .iter()
                    .map(|state| {
                        [particle.pdg_code, anti.pdg_code]
                            .map(|pdg| state.iter().filter(|&&value| value == pdg).count())
                    })
                    .collect::<Vec<_>>();
                let unresolved_content = unresolved.as_ref().map(|content| {
                    [field, particle.antiparticle].map(|id| content.particles.contains(&id))
                });
                let key = (
                    (particle.spin, particle.color, anti.spin, anti.color),
                    distinguish_mass.then(|| {
                        [field, particle.antiparticle].map(|id| model.particle_is_massless(id))
                    }),
                    cut_content,
                    unresolved_content,
                );
                Ok((field, Self::equality_colour(&mut field_keys, key)?))
            })
            .collect::<Result<Vec<_>, GenerationError>>()?;

        let mut rule_keys = HashMap::new();
        let rules = self
            .rules
            .iter()
            .enumerate()
            .map(|(local_rule, &rule)| {
                let rule = model.vertex_rule_by_id(rule)?;
                let lorentz = rule
                    .lorentz_structures
                    .iter()
                    .map(|&id| {
                        let structure = model.lorentz_structure_by_id(id)?;
                        Ok((structure.spins.clone(), structure.structure.clone()))
                    })
                    .collect::<Result<Vec<_>, GenerationError>>()?;
                let occupancy = rule
                    .couplings
                    .iter()
                    .map(|row| row.iter().map(Option::is_some).collect::<Vec<_>>())
                    .collect::<Vec<_>>();
                let orders = if cross_section {
                    rule.coupling_orders(model)
                } else {
                    BTreeMap::new()
                };
                let cut_orders = options
                    .cuts
                    .amplitude
                    .orders
                    .plain
                    .keys()
                    .map(|name| orders.get(name).copied().unwrap_or(0))
                    .collect::<Vec<_>>();
                // Reversing an edge and conjugating its particle preserves both local
                // signatures. Only the optional global amplitude-side exchange conjugates
                // a rule; then CP repair compares its role and its complete coupling-order map.
                let cp_orders = (cross_section && options.cuts.symmetrize_left_right)
                    .then_some((rule.role, orders));
                let key = (
                    rule.color_structures.clone(),
                    lorentz,
                    occupancy,
                    cut_orders,
                    cp_orders,
                );
                // Keys use the surviving Theory position; model rule IDs can have holes.
                Ok((local_rule, Self::equality_colour(&mut rule_keys, key)?))
            })
            .collect::<Result<Vec<_>, GenerationError>>()?;
        Ok((fields, rules))
    }

    /// Intern structured equality without printing symbolic expressions or assigning stable IDs.
    fn equality_colour<K: Eq + Hash>(
        colours: &mut HashMap<K, u32>,
        key: K,
    ) -> Result<u32, GenerationError> {
        if let Some(&colour) = colours.get(&key) {
            return Ok(colour);
        }
        let colour = u32::try_from(colours.len())
            .map_err(|_| GenerationError::ArithmeticOverflow("a field-class distinction"))?;
        colours.insert(key, colour);
        Ok(colour)
    }

    /// The generator of a request: the legs of `externals`, these signatures, the loop orders and
    /// structural limits of `options`, and its coupling orders and fermion-loop range as budgets;
    /// Typed hooks prune it after the budgets. Without a dressing hook, complete topologies are
    /// only pruned as such.
    ///
    /// Self-loops are searched only when an accepted graph may contain one: every self-loop is
    /// a vacuum cycle, which vetoes of snails and tadpoles on both masses reject.
    pub(crate) fn plan(
        &self,
        model: &Model,
        externals: &ProcessExternals,
        options: &Request,
        classes: Classes,
        skeletons: impl Fn(&GenerationSkeletonView<'_>) -> bool + Send + Sync + 'static,
        dressings: Option<impl Fn(&GenerationDressingView<'_>) -> bool + Send + Sync + 'static>,
    ) -> Result<Plan<ParticleId, ExternalLabel>, GenerationError> {
        let mut columns = Vec::new();
        for CouplingBound { name, .. } in self.bounds.iter() {
            if !columns.contains(name) {
                columns.push(name.clone());
            }
        }
        let mut theory = Theory::builder().weights(columns.iter().cloned());
        for (&rule, stubs) in self.rules.iter().zip(&self.stubs) {
            let orders = if columns.is_empty() {
                BTreeMap::new()
            } else {
                model.vertex_rule_by_id(rule)?.coupling_orders(model)
            };
            let weights = columns
                .iter()
                .map(|name| {
                    i32::try_from(orders.get(name).copied().unwrap_or(0))
                        .map_err(|_| GenerationError::ArithmeticOverflow("a coupling order"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            theory = theory.vertex(stubs.iter().cloned(), weights);
        }
        let theory = theory.build()?;
        let legs = externals
            .legs()
            .fold(Legs::new(), |legs, (label, stub)| legs.leg(label, stub));
        let structure = Structure {
            self_loops: options.topology.admits_self_loops(),
            zero_flow_edges: options.topology.zero_flow_edges,
            max_vertices: options.topology.max_vertices,
            bridges: options.topology.bridges,
        };
        let mut query = Query::new(&legs)
            .loops(options.loops.range())
            .structure(structure)
            .classes(classes)
            .prune_skeletons(skeletons);
        if let Some(dressings) = dressings {
            query = query.prune_dressings(dressings);
        }
        if classes == Classes::Auto {
            let (fields, rules) = self.class_distinctions(model, options)?;
            query = query.class_distinctions(fields, rules);
        }
        // Repeated constraints on one declared order must all hold.
        let bound = |order: usize| {
            i32::try_from(order)
                .map_err(|_| GenerationError::ArithmeticOverflow("a coupling-order bound"))
        };
        for order in self.bounds.iter() {
            let maximum = (order.maximum)
                .map(|maximum| bound(maximum).map(Bound::Included))
                .transpose()?
                .unwrap_or(Bound::Unbounded);
            query = query.weight(
                &order.name,
                (Bound::Included(bound(order.minimum)?), maximum),
            );
        }
        // Fermion loops are closed lines of fermions; ghost loops do not count.
        let fermions = || {
            (0..model.particles().len())
                .map(ParticleId::from_index)
                .filter(|&id| {
                    model
                        .particle_by_id(id)
                        .is_ok_and(|particle| particle.is_fermion() && !particle.is_ghost())
                })
                .collect()
        };
        let (minimum, maximum) = options.topology.fermion_loops.bounds();
        if minimum != 0 || maximum.is_some() {
            query = query.count(
                Countable::ClosedLines(fermions()),
                (
                    Bound::Included(minimum),
                    maximum.map_or(Bound::Unbounded, Bound::Included),
                ),
            );
        }
        if let Some(select) = options.select.clone() {
            query = query.select(move |view| select(view));
        }
        if let Some((mask, _)) = &options.deferred_hooks {
            query = query.deferred_hooks(*mask);
        }
        Plan::new(&theory, &query).map_err(Into::into)
    }
}

/// The bounds on the power of one coupling order in a whole graph.
pub(super) struct CouplingBound {
    pub(super) name: String,
    pub(super) minimum: usize,
    pub(super) maximum: Option<usize>,
    /// The maximum for a single vertex, which lies on one side of a cut.
    vertex_maximum: Option<usize>,
    /// The request does not name this order. It counts the loops of counterterms, so its power
    /// is 0 unless a request asks for more.
    by_default: bool,
}

/// The coupling-order bounds of a request.
pub(super) struct CouplingBounds {
    /// The bounds of a whole graph, one per order.
    graph: Vec<CouplingBound>,
    /// The maxima of each side of a cut, or of the sum of two amplitudes. A rule above one of
    /// them is in no diagram either.
    others: Vec<(String, usize)>,
}

impl CouplingBounds {
    pub(super) fn new(model: &Model, options: &Request) -> Self {
        let mut bounds = options.orders.plain.clone();
        let mut add = |name: &str, range: Range| {
            bounds
                .entry(name.to_owned())
                .and_modify(|old| *old = old.intersect(range))
                .or_insert(range);
        };
        // Squared constraints on a forward graph apply directly to its summed order.
        let cross_section = options.kind == GenerationType::CrossSection;
        if cross_section {
            for (name, range) in &options.orders.squared {
                add(name, *range);
            }
        }
        // The other table bounds each side of a cut, or the sum of two amplitudes. Its maximum
        // limits the loop order of one counterterm, and their number in a graph, so that those
        // with two legs need no bound on the vertices. A minimum cannot be used: the other
        // amplitude may meet it alone.
        let counterterms = model.loop_counterterm_order().map(|order| &order.name);
        let (others, amplitudes) = if cross_section {
            (&options.cuts.amplitude.orders.plain, 2)
        } else {
            (&options.orders.squared, 1)
        };
        let other = counterterms.and_then(|name| others.get_key_value(name));
        let largest = other.and_then(|(_, range)| range.bounds().1);
        if let Some((name, _)) = other {
            let maximum = largest.map(|largest| largest.saturating_mul(amplitudes));
            add(name, maximum.map_or(Range::Unrestricted, Range::at_most));
        }
        let default = counterterms.filter(|name| !bounds.contains_key(*name));
        let default = default.cloned().map(|name| (name, Range::exact(0), true));
        let requested = (bounds.into_iter()).map(|(name, range)| (name, range, false));
        let graph = (requested.chain(default))
            .map(|(name, range, by_default)| {
                let (minimum, maximum) = range.bounds();
                let largest = largest.filter(|_| Some(&name) == counterterms);
                CouplingBound {
                    name,
                    minimum,
                    maximum,
                    vertex_maximum: maximum.into_iter().chain(largest).min(),
                    by_default,
                }
            })
            .collect();
        let others = (others.iter())
            .filter_map(|(name, range)| Some((name.clone(), range.bounds().1?)))
            .collect();
        Self { graph, others }
    }

    /// The bounds that a search has to follow. The default is not among them: the rules that it
    /// allows have the power 0, like all rules of a model without counterterms.
    pub(super) fn iter(&self) -> impl Iterator<Item = &CouplingBound> {
        self.graph.iter().filter(|bound| !bound.by_default)
    }

    /// The bounds that a vertex rule with these largest powers exceeds by itself. Powers are
    /// nonnegative, so the rule is in no graph of the request if there is one.
    fn exceeded_by(
        &self,
        orders: &BTreeMap<String, usize>,
    ) -> impl Iterator<Item = &CouplingBound> {
        self.graph.iter().filter(|bound| {
            let power = orders.get(&bound.name).copied().unwrap_or(0);
            (bound.vertex_maximum).is_some_and(|maximum| power > maximum)
        })
    }

    /// The request does not name the order that counts the loops of counterterms, and a rule with
    /// these largest powers has one of them.
    pub(super) fn needs_default(&self, orders: &BTreeMap<String, usize>) -> bool {
        self.exceeded_by(orders).any(|bound| bound.by_default)
    }

    /// A rule with these largest powers is missing only because of [`Self::needs_default`]: no
    /// other bound of the request, in either table, excludes it by itself.
    fn only_default_excludes(&self, orders: &BTreeMap<String, usize>) -> bool {
        self.needs_default(orders)
            && self.exceeded_by(orders).all(|bound| bound.by_default)
            && !self.exceeds_other(orders)
    }

    /// The maximum of one side of a cut, or of the sum of two amplitudes, is below these powers.
    fn exceeds_other(&self, orders: &BTreeMap<String, usize>) -> bool {
        (self.others.iter())
            .any(|(name, maximum)| orders.get(name).is_some_and(|power| power > maximum))
    }
}

/// The external legs of a process: the generator labels and stubs, and the momentum labels
/// that [`GeneratedGraph`]s assign to them.
pub(crate) struct ProcessExternals {
    legs: Vec<(ExternalLabel, ParticleStub)>,
    /// Interchangeable legs and their momentum labels in increasing index order.
    classes: BTreeMap<(ExternalLabel, ParticleStub), Vec<ExternalNode>>,
    /// The non-identity permutations of interchangeable sewn pairs, as maps of exact leg labels.
    sewn_pair_permutations: Vec<BTreeMap<ExternalLabel, ExternalLabel>>,
    /// See [`Self::interchangeable_leg_permutations`]; `None` beyond `u64`.
    leg_permutations: Option<u64>,
}

impl ProcessExternals {
    /// `sewn_pairs` are classes of interchangeable `[incoming, outgoing]` sewn pairs: a
    /// permutation within a class moves both legs of every pair at once.
    pub(crate) fn new(
        externals: impl IntoIterator<Item = (ExternalLabel, ParticleStub, ExternalNode)>,
        sewn_pairs: impl IntoIterator<Item = Vec<[ExternalLabel; 2]>>,
    ) -> Self {
        let mut legs = vec![];
        let mut classes: BTreeMap<_, Vec<_>> = BTreeMap::new();
        for (label, stub, external) in externals {
            legs.push((label, stub.clone()));
            classes.entry((label, stub)).or_default().push(external);
        }
        for externals in classes.values_mut() {
            externals.sort();
        }
        let mut sewn_pair_permutations = vec![BTreeMap::new()];
        for pairs in sewn_pairs {
            let pairs = &pairs;
            sewn_pair_permutations = sewn_pair_permutations
                .into_iter()
                .flat_map(|permutation| {
                    permutations(pairs.len()).map(move |images| {
                        let mut permutation = permutation.clone();
                        for (pair, image) in pairs.iter().zip(images) {
                            permutation.insert(pair[0], pairs[image][0]);
                            permutation.insert(pair[1], pairs[image][1]);
                        }
                        permutation
                    })
                })
                .collect();
        }
        sewn_pair_permutations
            .retain(|permutation| permutation.iter().any(|(from, to)| from != to));
        let leg_permutations = classes
            .iter()
            .filter(|((label, _), _)| !matches!(label, ExternalLabel::Exact { .. }))
            .flat_map(|(_, externals)| 1..=externals.len() as u64)
            .try_fold(1_u64, |order, factor| order.checked_mul(factor));
        Self {
            legs,
            classes,
            sewn_pair_permutations,
            leg_permutations,
        }
    }

    /// Whether permuting interchangeable sewn pairs relates distinct generated diagrams.
    pub(crate) fn has_sewn_pairs(&self) -> bool {
        !self.sewn_pair_permutations.is_empty()
    }

    /// The number of distinct diagrams that permuting interchangeable sewn pairs makes of
    /// `diagram`, or `None` when one of them has a smaller canonical form.
    ///
    /// The generator labels sewn pairs exactly, so such an orbit of diagrams is generated once
    /// per member. The member with the smallest canonical form represents the orbit, and the orbit
    /// size, the order of the permutation group over the order of the stabilizer of the
    /// diagram's isomorphism class, is the multiplicity the representative stands for.
    pub(crate) fn sewn_pair_orbit(
        &self,
        diagram: &Diagram<ParticleId, ExternalLabel>,
    ) -> Option<u64> {
        let mut stabilizer = 1;
        for permutation in &self.sewn_pair_permutations {
            let image = diagram.graph().canonical_form_by(
                |&rule| rule,
                |field| *field,
                |label| label.map(|label| permutation.get(&label).copied().unwrap_or(label)),
            );
            match image.cmp(diagram.canonical_form()) {
                Ordering::Less => return None,
                Ordering::Equal => stabilizer += 1,
                Ordering::Greater => {}
            }
        }
        // The identity is the one permutation that `sewn_pair_permutations` leaves out.
        Some((self.sewn_pair_permutations.len() as u64 + 1) / stabilizer)
    }

    /// The order of the group permuting interchangeable legs: one symmetric group per class of
    /// legs sharing a [`ExternalLabel::WithinState`] or [`ExternalLabel::AcrossStates`] label
    /// and a stub.
    ///
    /// The generator enumerates one diagram per orbit of this group, with the automorphism
    /// count of the graph whose interchangeable legs are identical. The orbit representative
    /// therefore stands for the group order over that count, as the labelled diagrams of the
    /// orbit do together.
    pub(crate) fn interchangeable_leg_permutations(&self) -> Result<u64, GenerationError> {
        self.leg_permutations
            .ok_or(GenerationError::ArithmeticOverflow(
                "the interchangeable external leg permutations",
            ))
    }

    /// Exact equality key for quotienting accepted members without invoking search hooks again.
    pub(crate) fn sewn_pair_key(
        &self,
        diagram: &Diagram<ParticleId, ExternalLabel>,
    ) -> Option<CanonicalForm<usize, ParticleId, Option<ExternalLabel>>> {
        if self.sewn_pair_permutations.is_empty() {
            return None;
        }
        Some(
            self.sewn_pair_permutations
                .iter()
                .map(|permutation| {
                    diagram.graph().canonical_form_by(
                        |&rule| rule,
                        |&field| field,
                        |label| {
                            label.map(|label| permutation.get(&label).copied().unwrap_or(label))
                        },
                    )
                })
                .chain(iter::once(diagram.canonical_form().clone()))
                .min()
                .expect("the beam orbit contains the identity"),
        )
    }

    /// The same non-identity sewn-pair actions used for admission, in a physical graph frame.
    /// Both exact labels of each pair move together; particles and external states are retained.
    pub(crate) fn sewn_pair_images<'a>(
        &'a self,
        graph: &'a GeneratedGraph,
    ) -> impl Iterator<Item = GeneratedGraph> + 'a {
        self.sewn_pair_permutations.iter().map(|permutation| {
            graph.reframed(
                &(0..graph.n_vertices()).collect::<Vec<_>>(),
                graph
                    .edges()
                    .enumerate()
                    .map(|(edge, data)| (edge, false, data.particle)),
                |mut external| {
                    let label = ExternalLabel::Exact {
                        state: external.state,
                        index: external.index,
                    };
                    if let Some(&ExternalLabel::Exact { state, index }) = permutation.get(&label) {
                        external.state = state;
                        external.index = index;
                    }
                    external
                },
            )
        })
    }

    pub(crate) fn legs(&self) -> impl Iterator<Item = (ExternalLabel, ParticleStub)> + '_ {
        self.legs.iter().cloned()
    }

    /// Whether a particle veto excludes an external leg, which excludes every graph.
    pub(crate) fn vetoed(&self, restrictions: &ResolvedRestrictions) -> bool {
        self.legs
            .iter()
            .any(|(_, stub)| !restrictions.particle(stub.field))
    }

    /// The generated diagram with its vertex rules and external momenta. Interchangeable legs
    /// take their momentum labels in canonical half-edge order, so isomorphic diagrams are
    /// labelled alike.
    pub(crate) fn graph(
        &self,
        diagram: &Diagram<ParticleId, ExternalLabel>,
        signatures: &VertexSignatures,
    ) -> GeneratedGraph {
        let canonical = self
            .classes
            .values()
            .any(|externals| externals.len() > 1)
            .then(|| {
                diagram
                    .graph()
                    .canonize_by(|&rule| rule, |field| *field, |label| *label)
            });
        // Compact legs use the materializer's native half-edge slot order. Canonical
        // positions are demanded only to label interchangeable external momenta.
        let mut legs = diagram
            .legs()
            .enumerate()
            .map(|(slot, (vertex, label, stub))| {
                let class = (
                    *label,
                    Stub {
                        field: *stub.field,
                        flow: stub.flow,
                    },
                );
                let hedge = Hedge(slot);
                let order = canonical
                    .as_ref()
                    .map_or(hedge, |form| form.canonical_hedge(hedge));
                (
                    class,
                    order,
                    slot,
                    vertex,
                    stub.flow.unwrap_or(Flow::Source),
                )
            })
            .collect::<Vec<_>>();
        let mut edges = vec![None; legs.len()];
        legs.sort_by(|left, right| (&left.0, left.1).cmp(&(&right.0, right.1)));
        let mut next = BTreeMap::<&(ExternalLabel, ParticleStub), usize>::new();
        for (class, _, slot, vertex, flow) in &legs {
            let index = next.entry(class).or_default();
            let external = Endpoint::External(self.classes[class][*index]);
            *index += 1;
            let vertex = Endpoint::Vertex(*vertex);
            let (source, sink) = match flow {
                Flow::Sink => (external, vertex),
                Flow::Source => (vertex, external),
            };
            edges[*slot] = Some(GeneratedEdge {
                source,
                sink,
                particle: class.1.field,
                directed: class.1.flow.is_some(),
            });
        }
        edges.extend(diagram.edges().map(|edge| {
            let stub = edge.stub.expect("a complete diagram assigns every edge");
            let [mut source, mut sink] = edge.vertices.map(Endpoint::Vertex);
            if stub.flow == Some(Flow::Sink) {
                std::mem::swap(&mut source, &mut sink);
            }
            Some(GeneratedEdge {
                source,
                sink,
                particle: *stub.field,
                directed: stub.flow.is_some(),
            })
        }));
        GeneratedGraph::with_skeleton(
            diagram
                .rules()
                .iter()
                .map(|&rule| signatures.rules[rule as usize]),
            edges
                .into_iter()
                .map(|edge| edge.expect("every compact edge is placed")),
            diagram.skeleton_snapshot(),
        )
    }

    // Independent old materialized boundary, retained only as a compact-consumer oracle.
    #[cfg(test)]
    fn materialized_reference(
        &self,
        diagram: &Diagram<ParticleId, ExternalLabel>,
        signatures: &VertexSignatures,
    ) -> GeneratedGraph {
        let graph = diagram.graph();
        let canonical = self
            .classes
            .values()
            .any(|externals| externals.len() > 1)
            .then(|| graph.canonize_by(|&rule| rule, |field| *field, |label| *label));
        let mut legs = vec![];
        let mut edges = vec![];
        for (pair, _, data) in graph.iter_edges() {
            let directed = data.orientation != Orientation::Undirected;
            match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    edges.push(Some(GeneratedEdge {
                        source: Endpoint::Vertex(graph.node_id(source).0),
                        sink: Endpoint::Vertex(graph.node_id(sink).0),
                        particle: *data.data,
                        directed,
                    }));
                }
                HedgePair::Unpaired { hedge, flow } => {
                    let label = graph[hedge].expect("legs are labelled");
                    let stub = Stub {
                        field: *data.data,
                        flow: directed.then_some(flow),
                    };
                    let order = canonical
                        .as_ref()
                        .map_or(hedge, |canonical| canonical.canonical_hedge(hedge));
                    legs.push(((label, stub), order, edges.len(), hedge, flow));
                    edges.push(None);
                }
            }
        }
        legs.sort_by(|left, right| (&left.0, left.1).cmp(&(&right.0, right.1)));
        let mut next = BTreeMap::<&(ExternalLabel, ParticleStub), usize>::new();
        for (class, _, position, hedge, flow) in &legs {
            let slot = next.entry(class).or_default();
            let external = Endpoint::External(self.classes[class][*slot]);
            *slot += 1;
            let vertex = Endpoint::Vertex(graph.node_id(*hedge).0);
            let (source, sink) = match flow {
                Flow::Sink => (external, vertex),
                Flow::Source => (vertex, external),
            };
            edges[*position] = Some(GeneratedEdge {
                source,
                sink,
                particle: class.1.field,
                directed: class.1.flow.is_some(),
            });
        }
        GeneratedGraph::new(
            (0..graph.node_bound()).map(|node| signatures.rules[graph[NodeIndex(node)]]),
            edges
                .into_iter()
                .map(|edge| edge.expect("every edge is placed")),
        )
    }
}

/// The process filters evaluated during the search; see the module documentation.
pub(crate) struct Pruner {
    one_particle_irreducible_loops: bool,
    /// Whether every bridge with a cycle and at most one leg on one side is vetoed; see
    /// [`Self::has_insertion_bridge`].
    insertion_bridges: bool,
    vetoes: SpecialTopologyVetoes,
    /// Per particle index: massless.
    massless: Vec<bool>,
}

impl Pruner {
    /// The filters of `options` for a process with `legs` external legs.
    pub(crate) fn new(model: &Model, options: &Request, legs: usize) -> Self {
        let topology = &options.topology;
        let vetoes = SpecialTopologyVetoes {
            self_energy: topology
                .self_energies
                .enabled()
                .then_some(topology.self_energies),
            leg_insertions: topology
                .leg_insertions
                .enabled()
                .then_some(topology.leg_insertions),
            tadpoles: topology.tadpoles.enabled().then_some(topology.tadpoles),
            snails: topology.snails.enabled().then_some(topology.snails),
            factorized_loop_range: topology.factorized_loops,
        };
        let all = Veto::all();
        Self {
            one_particle_irreducible_loops: matches!(topology.bridges, Bridges::OnePIInLoops),
            insertion_bridges: legs >= 3
                && topology.tadpoles == all
                && topology.snails == all
                && (topology.self_energies == all || topology.leg_insertions == all),
            vetoes,
            massless: (0..model.particles().len())
                .map(|index| model.particle_is_massless(ParticleId::from_index(index)))
                .collect(),
        }
    }

    /// Whether complete dressings need their own check: a veto selecting by mass can reject a
    /// typed graph whose untyped topology it keeps. Every other veto is decided on topologies.
    pub(crate) fn needs_dressing_check(&self) -> bool {
        [
            self.vetoes.self_energy,
            self.vetoes.leg_insertions,
            self.vetoes.tadpoles,
            self.vetoes.snails,
        ]
        .into_iter()
        .flatten()
        .any(|veto| veto.massive != veto.massless)
    }

    /// Whether partial skeletons with insertion bridges are pruned hereditarily.
    pub(crate) fn prunes_insertion_bridges(&self) -> bool {
        self.insertion_bridges
    }

    pub(crate) fn keeps_skeleton(&self, view: &GenerationSkeletonView<'_>) -> bool {
        !(self.one_particle_irreducible_loops
            && view.loop_order() > 0
            && !view.bridges().is_empty())
            && !(self.insertion_bridges && Self::has_insertion_bridge(view))
            && !(view.is_topology_complete()
                && !self.vetoes.is_empty()
                && self.vetoes.vetoes(
                    &self.plain(
                        view.n_vertices(),
                        (0..view.n_vertices())
                            .flat_map(|v| view.legs(v).map(move |(_, stub)| (v, *stub.field))),
                        view.edges(),
                    ),
                ))
    }

    /// Whether a bridge has a final side, which every completion keeps, with a cycle and at
    /// most one leg. With three or more legs, the other side holds at least two, so in every
    /// completion the cycles on that side are vacuum cycles (snails or tadpoles) or, with a
    /// cycle carrying the side's leg momentum, a self-energy insertion on that leg; a side with
    /// one leg is a leg insertion either way. Vetoing snails, tadpoles and either self-energy
    /// or leg insertions on both masses therefore rejects the state hereditarily.
    fn has_insertion_bridge(view: &GenerationSkeletonView<'_>) -> bool {
        view.loops() > 0
            && view.bridges().into_iter().any(|bridge| {
                view.loops_in(bridge.side) > 0
                    && bridge
                        .side
                        .iter()
                        .map(|vertex| view.legs(vertex).count())
                        .sum::<usize>()
                        <= 1
            })
    }

    pub(crate) fn keeps_dressing(&self, view: &GenerationDressingView<'_>) -> bool {
        !(view.is_complete()
            && !self.vetoes.is_empty()
            && self.vetoes.vetoes(
                &self.plain(
                    view.n_vertices(),
                    (0..view.n_vertices())
                        .flat_map(|v| view.legs(v).map(move |(_, stub)| (v, *stub.field))),
                    view.edges(),
                ),
            ))
    }

    /// Compact topology data as a plain graph, with masses where fields are known.
    fn plain<'a>(
        &self,
        vertices: usize,
        legs: impl Iterator<Item = (usize, ParticleId)>,
        edges: impl Iterator<Item = EdgeView<'a, ParticleId>>,
    ) -> PlainGraph {
        let mut graph = PlainGraph::default();
        for _ in 0..vertices {
            graph.add_vertex();
        }
        for (vertex, field) in legs {
            graph.add_leg(vertex, self.massless[field.index()]);
        }
        for edge in edges {
            graph.add_edge(
                (edge.vertices[0], edge.vertices[1]),
                edge.stub.map(|stub| self.massless[stub.field.index()]),
            );
        }
        graph
    }
}

/// The number of closed components of the edges `ends` between `nodes` nodes, or the first node
/// with a degree above two. External legs are degree-one nodes, so components through them are
/// open lines; a self-loop gives its node degree two.
pub(crate) fn closed_loops(nodes: usize, ends: &[(usize, usize)]) -> Result<usize, (usize, usize)> {
    let mut adjacency = vec![vec![]; nodes];
    let mut degrees = vec![0; nodes];
    for &(left, right) in ends {
        degrees[left] += 1;
        degrees[right] += 1;
        adjacency[left].push(right);
        if left != right {
            adjacency[right].push(left);
        }
    }
    if let Some((node, degree)) = degrees
        .iter()
        .copied()
        .enumerate()
        .find(|(_, degree)| *degree > 2)
    {
        return Err((node, degree));
    }
    let mut visited = vec![false; nodes];
    let mut closed_loops = 0;
    for start in 0..nodes {
        if degrees[start] == 0 || visited[start] {
            continue;
        }
        let mut stack = vec![start];
        let mut closed = true;
        while let Some(node) = stack.pop() {
            if visited[node] {
                continue;
            }
            visited[node] = true;
            closed &= degrees[node] == 2;
            stack.extend(
                adjacency[node]
                    .iter()
                    .copied()
                    .filter(|next| !visited[*next]),
            );
        }
        closed_loops += usize::from(closed);
    }
    Ok(closed_loops)
}

/// The permutations of `0..n`, as the image of each element.
fn permutations(n: usize) -> impl Iterator<Item = Vec<usize>> {
    let mut all = vec![vec![]];
    for length in 0..n {
        all = all
            .into_iter()
            .flat_map(|permutation: Vec<usize>| {
                (0..=length).map(move |position| {
                    let mut permutation = permutation.clone();
                    permutation.insert(position, length);
                    permutation
                })
            })
            .collect();
    }
    all.into_iter()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Cuts;
    use crate::Loops;
    use crate::Orders;
    use crate::Process;
    use crate::Restrict;
    use crate::TopologyRules;
    use crate::VertexSelector;
    use crate::Veto;
    use crate::generation::Generator;
    use crate::generation::PreparedSearch;
    use crate::generation::cases::Case;
    use serde_json::json;

    #[test]
    fn active_mass_and_cut_membership_split_physics_equality_colours() {
        // The bundled QED model gives the light quarks their physical masses. A massless up
        // quark keeps its quantum numbers equal to the top quark's apart from the mass.
        let mut definition = serde_json::to_value(Model::qed()).unwrap();
        for particle in definition["particles"].as_array_mut().unwrap() {
            if matches!(particle["name"].as_str(), Some("u" | "u~")) {
                particle["mass"] = json!("ZERO");
            }
        }
        let model = Model::from_json(&definition.to_string()).unwrap();
        let up = model.particle_id("u").unwrap();
        let top = model.particle_id("t").unwrap();
        assert!(model.particle_is_massless(up));
        assert!(!model.particle_is_massless(top));
        let request = Process::new(["a"], ["a"]).amplitude(Loops::total(2..=2));
        let colours = |request: &Request| {
            let signatures = VertexSignatures::new(&model, request).unwrap();
            signatures
                .class_distinctions(&model, request)
                .unwrap()
                .0
                .into_iter()
                .collect::<BTreeMap<_, _>>()
        };
        for veto in [
            Veto::default(),
            Veto::all(),
            Veto::massive(),
            Veto::massless(),
        ] {
            for kind in 0..4 {
                let topology = match kind {
                    0 => TopologyRules::new().with_self_energies(veto),
                    1 => TopologyRules::new().with_tadpoles(veto),
                    2 => TopologyRules::new().with_leg_insertions(veto),
                    _ => TopologyRules::new().with_snails(veto),
                };
                let colours = colours(&request.clone().with_topology(topology));
                assert_eq!(
                    colours[&up] == colours[&top],
                    veto.massive == veto.massless,
                    "only an active mass-selective veto may distinguish these field colours"
                );
            }
        }
        let cross_section =
            Process::new(["a", "a"], ["u", "u~"]).cross_section(Loops::forward(1..=1));
        let colours = colours(&cross_section);
        assert_ne!(
            colours[&up], colours[&top],
            "requested cut membership is active"
        );
    }

    /// The exchange of the two sides of a cut reads the role of a rule, and nothing else does.
    #[test]
    fn left_right_symmetrization_splits_the_colours_of_two_roles() {
        let mut file = serde_json::to_value(Model::phi4()).unwrap();
        file["schema_version"] = json!(2);
        file["regularization"] = json!({"epsilon": "eps"});
        file["orders"].as_array_mut().unwrap().push(json!({
            "name": "CT", "expansion_order": 99, "hierarchy": 1, "kind": "loop_counterterm"
        }));
        for (role, expression, terms) in [
            ("ct_finite", "1𝑖*lam^2", json!({"0": "1𝑖*lam^2"})),
            ("ct_singular", "1𝑖*lam^2/eps", json!({"-1": "1𝑖*lam^2"})),
        ] {
            file["couplings"].as_array_mut().unwrap().push(json!({
                "name": role, "expression": expression, "value": null,
                "orders": [["SCALAR", 2], ["CT", 1]],
                "laurent": {"variable": "eps", "terms": terms}
            }));
            let mut rule = file["vertex_rules"][0].clone();
            rule["name"] = json!(role);
            rule["couplings"] = json!([[role]]);
            rule["role"] = json!(role);
            rule["loop_order"] = json!(1);
            file["vertex_rules"].as_array_mut().unwrap().push(rule);
        }
        let model = Model::from_json(&file.to_string()).unwrap();
        for symmetrize in [true, false] {
            let request = Process::new(["phi", "phi"], ["phi", "phi"])
                .cross_section(Loops::forward(1..=1))
                .with_cuts(Cuts::new().with_symmetrize_left_right(symmetrize))
                .with_orders(Orders::new().squared_exact("CT", 1));
            let signatures = VertexSignatures::new(&model, &request).unwrap();
            let (_, colours) = signatures.class_distinctions(&model, &request).unwrap();
            let [tree, finite, pole] = <[_; 3]>::try_from(colours).unwrap().map(|(_, it)| it);
            assert_eq!(finite != pole, symmetrize);
            assert_eq!(tree != finite, symmetrize);
        }
    }

    #[test]
    fn sparse_original_rules_keep_dense_local_equality_colours() {
        let model = Model::qed();
        let surviving = (1..model.vertex_rules().len())
            .step_by(2)
            .map(|index| model.vertex_rule_id_at(index).unwrap())
            .collect::<Vec<_>>();
        assert!(surviving.len() > 1);
        let selectors = surviving
            .iter()
            .map(|&id| VertexSelector::by_id(&model, id).unwrap());
        let request = Process::new(["a"], ["a"])
            .amplitude(Loops::total(1..=1))
            .with_restrict(Restrict::new().only_vertices(selectors));
        let signatures = VertexSignatures::new(&model, &request).unwrap();
        assert_eq!(signatures.rules, surviving);
        let (_, colours) = signatures.class_distinctions(&model, &request).unwrap();
        assert_eq!(
            colours.iter().map(|&(index, _)| index).collect::<Vec<_>>(),
            (0..surviving.len()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn compact_inputs_preserve_materialized_edges_slots_and_external_order() {
        for name in [
            "qcd_gggg_L1",
            "qcd_gggg_sym_L1",
            "xs_qed_aaee_sym_lr_L2",
            "qed_eemm_L1",
            "xs_qed_eeaa_L2",
            "qcd_tad_L2",
            "qcd_vac_L2",
        ] {
            let case = Case::named(name);
            let generator = Generator::new(case.model());
            let PreparedSearch {
                signatures,
                externals,
                plan,
                ..
            } = generator
                .search(&case.request(&generator.model), Classes::Auto)
                .unwrap();
            let mut count = 0;
            let run = linnet::half_edge::generate::Run::default();
            for diagram in plan.as_ref().unwrap().diagrams(&run).unwrap() {
                assert_eq!(
                    externals.graph(&diagram, &signatures),
                    externals.materialized_reference(&diagram, &signatures),
                    "{name} diagram {count}"
                );
                count += 1;
            }
            assert!(count > 0, "{name}");
        }
    }

    #[test]
    fn closed_loops_count_components_without_leg_nodes() {
        // a self-loop, a two-edge cycle, and an open line ending on leg nodes 4 and 5
        let ends = [(0, 0), (1, 2), (2, 1), (3, 4), (3, 5)];
        assert_eq!(closed_loops(6, &ends), Ok(2));
        // two legs at one vertex open its line even without other edges
        assert_eq!(closed_loops(3, &[(0, 1), (0, 2)]), Ok(0));
        assert_eq!(closed_loops(4, &[(0, 1), (0, 2), (0, 3)]), Err((0, 3)));
    }
}
