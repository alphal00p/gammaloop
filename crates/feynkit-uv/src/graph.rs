//! The graph interface of the UV combinatorics, and spinney enumeration.

use std::cell::RefCell;
use std::collections::BTreeSet;
use std::error::Error;
use std::fmt::{self, Display, Formatter};

use ahash::{AHashMap, AHashSet};
use feynkit_model::{Model, ModelError, Particle, ParticleId};
use linnet::half_edge::HedgeGraph;
use linnet::half_edge::involution::{EdgeIndex, Flow, Hedge};
use linnet::half_edge::subgraph::{
    Cycle, InternalSubGraph, ModifySubSet, PairwiseSubSetOps, SuBitGraph, SubGraphLike,
    SubGraphOps, SubSetLike, SubSetOps,
};
use symbolica::atom::Atom;
use thiserror::Error;
use tracing::debug;

use crate::classification::BoundaryLeg;
use crate::{
    ApproximationType, CTIdentifier, ComponentScheme, ComponentTopology, DuplicateOverrideError,
    OnShellPortError, OnShellQuarkPorts, RenormalizationPrescriptionSettings, RenormalizationRole,
    SchemeInventory, SchemeResolver, Spinney, SpinneyClass,
};

/// Which check rejected a spinney or selection as belonging to another graph.
///
/// ```
/// use feynkit_uv::ForeignReason;
///
/// assert_eq!(ForeignReason::SubBasis.to_string(), "its routed sub-basis differs");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ForeignReason {
    /// The selection has another number of half-edges than the graph.
    Width,
    /// The stored connected components differ from the graph's.
    Components,
    /// The stored loop count differs from the graph's.
    LoopCount,
    /// The stored basis differs from the sub-basis the graph routes for the
    /// selection from the given parent basis.
    SubBasis,
}

impl Display for ForeignReason {
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            ForeignReason::Width => "its width differs",
            ForeignReason::Components => "its connected components differ",
            ForeignReason::LoopCount => "its loop count differs",
            ForeignReason::SubBasis => "its routed sub-basis differs",
        })
    }
}

/// Failure of a graph query made by the UV combinatorics.
///
/// The source is the implementing graph's own error.
#[derive(Debug, Error)]
pub enum UvGraphError<E> {
    #[error(
        "failed to select a compatible loop-momentum route for spinney {subgraph} (scheme {scheme}, DOD {dod})"
    )]
    CompatibleBasis {
        subgraph: String,
        scheme: ApproximationType,
        dod: i32,
        #[source]
        source: E,
    },
    #[error("failed to compute the degree of divergence of subgraph {subgraph}")]
    DegreeOfDivergence {
        subgraph: String,
        #[source]
        source: E,
    },
    #[error("subgraph {subgraph} is not within the graph's UV domain")]
    OutsideDomain { subgraph: String },
    #[error("spinney or selection {subgraph} does not belong to this graph: {reason}")]
    ForeignSpinney {
        subgraph: String,
        reason: ForeignReason,
    },
    #[error("failed to resolve the particles of subgraph {subgraph}")]
    Particle {
        subgraph: String,
        #[source]
        source: E,
    },
    #[error(
        "particle PDG code {pdg_code} on subgraph {subgraph} cannot be represented as a signed counterterm identifier"
    )]
    PdgCodeOutOfRange { subgraph: String, pdg_code: i64 },
    #[error(transparent)]
    DuplicateOverride(Box<DuplicateOverrideError>),
    #[error(transparent)]
    Model(Box<ModelError>),
}

impl<E> From<DuplicateOverrideError> for UvGraphError<E> {
    fn from(error: DuplicateOverrideError) -> Self {
        Self::DuplicateOverride(Box::new(error))
    }
}

impl<E> From<ModelError> for UvGraphError<E> {
    fn from(error: ModelError) -> Self {
        Self::Model(Box::new(error))
    }
}

/// What the UV spinney, wood and forest combinatorics needs from a Feynman graph.
///
/// Subgraphs are half-edge selections of [`Self::hedge_graph`]. Implementors
/// supply the UV domain, power counting, particle identities and loop-momentum
/// bases; the provided methods enumerate and classify the UV-divergent subgraphs
/// (spinneys) from which [`crate::Wood`] is built.
///
/// # Domain
///
/// Enumeration and cycle unions act on [`Self::uv_domain`] of the requested
/// subgraph only: the propagators that may become UV hard, without dummy
/// attachments or anything else that carries no loop momentum. Single-spinney
/// constructors such as [`Spinney::new`] reject selections outside it.
///
/// # Power counting
///
/// Both degrees are taken in four spacetime dimensions, for a subgraph `γ`
/// that is a union of cycles of the domain (or empty, which must give zero).
/// Positive is power divergent, zero logarithmic and negative convergent.
///
/// - [`Self::degree_of_divergence`] classifies: `γ` is a spinney when it is
///   nonnegative, and it selects the scheme. It is the leading power of `1/t`
///   when the independent loop momenta of `γ`, routed in a basis of `γ` whose
///   external coordinates are the momenta crossing its boundary, are rescaled
///   as `k → k/t` with those external momenta fixed. It includes the measure
///   `t^(-4L)`, the local numerator of `γ` (its edge and vertex factors, without
///   graph-wide prefactors, projectors or dummy edges) and one massless inverse
///   quadratic per internal line; masses do not change it. Implementations may
///   track hard momenta differently, and no ordering between them is
///   guaranteed. FeynKit routes every line to common loop coordinates, so hard
///   parts of distinct lines can cancel in a local factor; GammaLoop tags each
///   line's hard momentum and does not cancel them. On FeynKit a local
///   numerator has degree zero when it is zero after routing or one routed edge
///   or vertex factor expands to zero. Indices are not contracted, so a
///   numerator that vanishes only by contraction across factors is not detected
///   and can come out at any degree, including a negative one: such a spinney
///   may be dropped although its integrand is zero. GammaLoop also gives an
///   identically zero numerator degree zero,
///   while it counts a numerator that only vanishes after routing, such as
///   `q₀⁰ + q₁⁰ − p⁰` on a triangle, by its tagged hard momenta.
/// - [`Self::local_degree_of_divergence`] prunes enumeration: a union is
///   dropped when it is negative. It must not be below the classifying degree
///   on any cycle union, or a divergent union is discarded. FeynKit guarantees
///   this by construction: its pruning degree is the larger of the superficial
///   local degree and the classifying degree, and its [`Self::passes_pruning`]
///   skips the classifying degree only when the superficial degree already
///   passes. Every union FeynKit classifies as divergent therefore passes
///   pruning (a numerator detected as vanishing is kept with degree zero on a bubble and a
///   triangle alike); whether it is reached is the separate limit described
///   under [enumeration](UvGraph#enumeration). GammaLoop prunes with its stored edge and
///   vertex degrees and does not guarantee the bound: a factor in another line's
///   momentum, an identically zero numerator on a triangle, or inverse powers of
///   external momenta (`1/(1 + E)` on a bubble) can make its pruning degree lower
///   than its classifying degree, and such a union is then not enumerated.
///
/// # Enumeration
///
/// [`Self::spinneys`] seeds with every nonempty element of the cycle space of the
/// domain (every edge-disjoint union of cycles). It first forms the union of each
/// seed with each seed and keeps the unions whose pruning degree is nonnegative;
/// it then repeatedly unites retained unions with seeds, keeping again only
/// nonnegative ones, until nothing new appears. A union that passes pruning is
/// therefore found whenever it is the union of two seeds, whatever the degrees of
/// the seeds. A union that needs more seeds is found only along some growth path
/// of retained unions, and is lost exactly when every such path passes through a
/// pruned union. The seeds are generated as subsets of a cycle basis of the
/// domain, so the domain's total cycle rank must stay below 64 (the limit of the
/// powerset iterator; for example 64 disconnected tadpoles exceed it).
///
/// A bridgeless graph is the union of two even subgraphs exactly when it has a
/// nowhere-zero 4-flow (Jaeger), and two-seed covers combine componentwise, so a
/// union that passes pruning is guaranteed when every connected component has
/// such a flow. This holds for every planar component (four-colour theorem) and
/// for every component with at most five independent loops: self-loops are even
/// subgraphs on their own, degree-two paths can be suppressed, and a
/// bridgeless-preserving vertex split (Fleischner's splitting lemma) reduces the
/// rest to bridgeless loopless cubic multigraphs with at most eight vertices,
/// all of which are 3-edge-colourable (the Petersen graph, with ten vertices and
/// six loops, is the smallest exception). The first possible loss is therefore a
/// nonplanar component with at least six loops and no such flow, every growth
/// path of which is pruned: for example the scalar Petersen graph with six
/// weighted vertices. Of physical numerators only the pure-gluon and the QED
/// Petersen vacua have been checked; neither loses a union.
///
/// ```
/// use feynkit_graph::FeynmanDiagram;
/// use feynkit_model::Model;
/// use feynkit_uv::{RenormalizationPrescriptionSettings, UvGraph};
///
/// let diagram = FeynmanDiagram::from_dot(
///     Model::phi4(),
///     "digraph basketball { edge [particle=phi]; a -> b; a -> b; a -> b; a -> b; }",
/// )?;
/// let spinneys = diagram.classify_spinneys(
///     &diagram.hedge_graph().full_filter(),
///     diagram.model(),
///     &RenormalizationPrescriptionSettings::default(),
///     diagram.loop_momentum_basis(),
/// )?;
/// // Six one-loop pairs, four two-loop triples and the full graph.
/// assert_eq!(spinneys.iter().filter(|spinney| !spinney.is_empty()).count(), 11);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub trait UvGraph {
    type Edge;
    type Vertex;
    type HedgeData;
    /// Loop-momentum basis stored on each spinney.
    type Basis;
    /// Failure of a power-counting, particle or basis query.
    type Error: Error + Send + Sync + 'static;

    /// The underlying half-edge graph.
    fn hedge_graph(&self) -> &HedgeGraph<Self::Edge, Self::Vertex, Self::HedgeData>;

    /// The part of `subgraph` on which UV subgraphs are enumerated: a subset of
    /// `subgraph` in the same half-edge index space.
    ///
    /// It keeps the propagators that may become UV hard. Half-edges outside it
    /// (dummy attachments, external legs, and any physical cut or sewn initial
    /// state the implementor excludes) never enter a spinney; boundary carriers
    /// that cross a spinney's crown stay soft external momenta of its basis.
    /// Callers of the single-spinney APIs must pass selections within it.
    ///
    /// `subgraph` must be a selection of this graph (same width); not checked.
    fn uv_domain(&self, subgraph: &SuBitGraph) -> SuBitGraph;

    /// Whether `edge` is a dummy attachment that carries no momentum.
    fn is_dummy_edge(&self, edge: EdgeIndex) -> bool;

    /// Particle carried by `edge` in `model`, or `None` for dummy attachments
    /// that carry no particle for classification.
    ///
    /// # Errors
    ///
    /// Fails when the edge's particle cannot be resolved in `model`.
    fn edge_particle<'m>(
        &self,
        edge: EdgeIndex,
        model: &'m Model,
    ) -> Result<Option<(ParticleId, &'m Particle)>, Self::Error>;

    /// Physical mass expression of `edge` in `model`, including any per-edge
    /// mass override. Dummy attachments are massless (`Atom::Zero`).
    ///
    /// # Errors
    ///
    /// Fails when the edge's particle cannot be resolved in `model`.
    fn edge_mass(&self, edge: EdgeIndex, model: &Model) -> Result<Atom, Self::Error> {
        Ok(self
            .edge_particle(edge, model)?
            .map_or(Atom::Zero, |(_, particle)| particle.symbolic_mass(model)))
    }

    /// PDG code of the particle on `edge` in `model`, if the edge carries one.
    ///
    /// # Errors
    ///
    /// Fails when the edge's particle cannot be resolved in `model`.
    fn edge_pdg_code(&self, edge: EdgeIndex, model: &Model) -> Result<Option<i64>, Self::Error> {
        Ok(self
            .edge_particle(edge, model)?
            .map(|(_, particle)| particle.pdg_code))
    }

    /// Whether the particle on `edge` is massive in `model`.
    ///
    /// # Errors
    ///
    /// Fails when the edge's particle cannot be resolved in `model`.
    fn is_massive_edge(&self, edge: EdgeIndex, model: &Model) -> Result<bool, Self::Error> {
        Ok(!self.edge_mass(edge, model)?.is_zero())
    }

    /// Whether an edge or vertex numerator of `component` contains `gamma5`
    /// or a chiral projector.
    fn is_chiral_component(&self, _component: &SuBitGraph) -> bool {
        false
    }

    /// Pruning degree of divergence; see [the trait documentation](UvGraph#power-counting).
    ///
    /// # Errors
    ///
    /// Fails when the graph cannot power count `subgraph`.
    fn local_degree_of_divergence(&self, subgraph: &SuBitGraph) -> Result<i32, Self::Error>;

    /// Whether `subgraph` survives pruning, that is whether its pruning degree is
    /// nonnegative. Enumeration only needs this sign; implementations may decide
    /// it without computing the full degree.
    ///
    /// # Errors
    ///
    /// Fails when the graph cannot power count `subgraph`.
    fn passes_pruning(&self, subgraph: &SuBitGraph) -> Result<bool, Self::Error> {
        Ok(self.local_degree_of_divergence(subgraph)? >= 0)
    }

    /// Classifying degree of divergence; see
    /// [the trait documentation](UvGraph#power-counting).
    ///
    /// # Errors
    ///
    /// Fails when the graph cannot power count `subgraph`.
    fn degree_of_divergence(&self, subgraph: &SuBitGraph) -> Result<i32, Self::Error>;

    /// The basis with no loop or external generators.
    fn empty_basis(&self) -> Self::Basis;

    /// A basis of `subgraph` that reuses the loop edges of `parent` where possible,
    /// with the momentum-carrying crown of `subgraph` as its external carriers.
    ///
    /// # Errors
    ///
    /// Fails when no compatible basis exists.
    fn compatible_sub_basis(
        &self,
        subgraph: &InternalSubGraph,
        parent: &Self::Basis,
    ) -> Result<Self::Basis, Self::Error>;

    /// Number of independent loops of `subgraph`.
    ///
    /// `subgraph` must be a selection of this graph (same width); not checked.
    fn n_loops<S: SubGraphLike>(&self, subgraph: &S) -> usize {
        self.hedge_graph().cyclotomatic_number(subgraph)
    }

    /// The full crown of `subgraph` without dummy edges.
    ///
    /// `subgraph` must be a selection of this graph (same width); not checked.
    fn dummy_less_full_crown<S: SubGraphLike>(&self, subgraph: &S) -> S::Base
    where
        S::Base: ModifySubSet<Hedge> + SubGraphOps,
    {
        let graph = self.hedge_graph();
        let crown = graph.full_crown(subgraph);
        let mut dummy_less = crown.clone();
        for hedge in crown.included_iter() {
            if self.is_dummy_edge(graph[&hedge]) {
                dummy_less.sub(hedge);
            }
        }
        dummy_less
    }

    /// Signed PDG codes on the full crown of `subgraph`; outgoing flow is negated.
    ///
    /// `subgraph` must be a selection of this graph (same width); not checked.
    ///
    /// # Errors
    ///
    /// Fails when a boundary particle cannot be resolved in `model` or its signed
    /// PDG code cannot be represented as `isize`.
    fn boundary_pdg_set<S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
    ) -> Result<BTreeSet<isize>, UvGraphError<Self::Error>> {
        let graph = self.hedge_graph();
        let mut codes = BTreeSet::new();
        for hedge in graph.full_crown(subgraph).included_iter() {
            let pdg = self.edge_pdg_code(graph[&hedge], model).map_err(|source| {
                UvGraphError::Particle {
                    subgraph: subgraph.string_label(),
                    source,
                }
            })?;
            if let Some(pdg) = pdg {
                let signed = CTIdentifier::checked_pdg(pdg, graph.flow(hedge) == Flow::Source)
                    .ok_or_else(|| UvGraphError::PdgCodeOutOfRange {
                        subgraph: subgraph.string_label(),
                        pdg_code: pdg,
                    })?;
                codes.insert(signed);
            }
        }
        Ok(codes)
    }

    /// PDG codes of the internal edges of `subgraph`.
    ///
    /// `subgraph` must be a selection of this graph (same width); not checked.
    ///
    /// # Errors
    ///
    /// Fails when an internal particle cannot be resolved in `model` or its PDG
    /// code cannot be represented as `isize`.
    fn internal_pdg_set<S: SubGraphLike>(
        &self,
        subgraph: &S,
        model: &Model,
    ) -> Result<BTreeSet<isize>, UvGraphError<Self::Error>> {
        let mut codes = BTreeSet::new();
        for (pair, edge_id, _) in self.hedge_graph().iter_edges_of(subgraph) {
            if pair.is_paired() {
                let pdg = self.edge_pdg_code(edge_id, model).map_err(|source| {
                    UvGraphError::Particle {
                        subgraph: subgraph.string_label(),
                        source,
                    }
                })?;
                if let Some(pdg) = pdg {
                    let code = CTIdentifier::checked_pdg(pdg, false).ok_or_else(|| {
                        UvGraphError::PdgCodeOutOfRange {
                            subgraph: subgraph.string_label(),
                            pdg_code: pdg,
                        }
                    })?;
                    codes.insert(code);
                }
            }
        }
        Ok(codes)
    }

    /// Whether a massive particle crosses the boundary of `subgraph`.
    ///
    /// `subgraph` must be a selection of this graph (same width); not checked.
    ///
    /// # Errors
    ///
    /// Fails when a boundary particle cannot be resolved in `model`.
    fn has_massive_boundary_external<S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
    ) -> Result<bool, Self::Error> {
        let graph = self.hedge_graph();
        for hedge in graph.full_crown(subgraph).included_iter() {
            if self.is_massive_edge(graph[&hedge], model)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Canonical identity of a component: the codes of its boundary legs with
    /// every particle incoming, its internal particles and its topology. An
    /// outgoing particle enters as its antiparticle, so a self-conjugate one has
    /// the same code whatever the edge direction. Dummy edges are not legs.
    ///
    /// `subgraph` must be a selection of this graph (same width); not checked.
    ///
    /// # Errors
    ///
    /// Fails when a particle of `subgraph` cannot be resolved in `model` or its
    /// signed PDG code cannot be represented as `isize`.
    fn ct_identifier<S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
    ) -> Result<CTIdentifier, UvGraphError<Self::Error>> {
        let legs = boundary_legs_of(self, subgraph, model)?;
        identify_component(self, subgraph, &legs, model)
    }

    /// Physical classification of one connected component with apparent degree
    /// `dod`.
    ///
    /// # Errors
    ///
    /// Fails when a particle of `component` cannot be resolved in `model` or
    /// its signed PDG code cannot be represented as `isize`.
    fn component_class(
        &self,
        component: &SuBitGraph,
        model: &Model,
        dod: i32,
    ) -> Result<SpinneyClass, UvGraphError<Self::Error>> {
        let legs = boundary_legs_of(self, component, model)?;
        let is_ghost_self_energy =
            legs.len() == 2 && legs.iter().all(|leg| leg.particle.is_ghost());
        let mut internal_masses = Vec::new();
        for (pair, edge_id, _) in self.hedge_graph().iter_edges_of(component) {
            if pair.is_paired() {
                let mass =
                    self.edge_mass(edge_id, model)
                        .map_err(|source| UvGraphError::Particle {
                            subgraph: component.string_label(),
                            source,
                        })?;
                internal_masses.push(mass);
            }
        }
        Ok(SpinneyClass {
            identifier: identify_component(self, component, &legs, model)?,
            role: RenormalizationRole::of(&legs, dod),
            loops: self.n_loops(component),
            dod,
            internal_masses: internal_masses.into_iter().collect(),
            chiral: self.is_chiral_component(component),
            soft_taylor_order: if is_ghost_self_energy && dod == 1 {
                1
            } else {
                dod - 1
            },
            boundary_masses: legs.into_iter().map(|leg| leg.mass).collect(),
        })
    }

    /// Validate and return the boundary spinor ports of a component accepted by
    /// the on-shell operator.
    ///
    /// # Errors
    ///
    /// Fails when a boundary particle cannot be resolved in `model`.
    fn on_shell_quark_ports(
        &self,
        component: &SuBitGraph,
        model: &Model,
    ) -> Result<Result<OnShellQuarkPorts, OnShellPortError>, UvGraphError<Self::Error>> {
        let legs = boundary_legs_of(self, component, model)?;
        Ok(legs.as_slice().try_into())
    }

    /// Classify every divergent connected component of `subgraph` with `model`
    /// and record the scheme that `prescription` assigns to it.
    ///
    /// # Errors
    ///
    /// Fails if two overrides select the same components of `model`, or when
    /// power counting or particle lookup fails.
    fn uv_scheme_inventory<S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        graph_name: &str,
        subgraph: &S,
        model: &Model,
        prescription: &RenormalizationPrescriptionSettings,
    ) -> Result<SchemeInventory, UvGraphError<Self::Error>> {
        let resolver = prescription.bind(model)?;
        let hedge_graph = self.hedge_graph();
        let mut components = Vec::new();
        for spinney in self.spinneys(subgraph)? {
            if hedge_graph.connected_components(&spinney).len() != 1 {
                continue;
            }
            let dod = self
                .degree_of_divergence(&spinney.filter)
                .map_err(|source| UvGraphError::DegreeOfDivergence {
                    subgraph: spinney.string_label(),
                    source,
                })?;
            if dod < 0 {
                continue;
            }
            let class = self.component_class(&spinney.filter, model, dod)?;
            let mut edges: Vec<_> = hedge_graph
                .iter_edges_of(&spinney.filter)
                .filter_map(|(pair, edge, _)| pair.is_paired().then_some(edge))
                .collect();
            edges.sort();
            components.push(ComponentScheme {
                graph: graph_name.to_owned(),
                edges,
                resolution: resolver.resolve(&class),
                class,
            });
        }
        components.sort_by(|left, right| left.edges.cmp(&right.edges));
        Ok(SchemeInventory { components })
    }

    /// Classify one connected cycle union with an already bound
    /// [`SchemeResolver`].
    ///
    /// The empty spinney is the root of every forest, not a vacuum component,
    /// so no prescription may remove it. Returns `Ok(None)` for convergent
    /// components or components assigned [`ApproximationType::Unsubtracted`].
    ///
    /// # Errors
    ///
    /// Fails when power counting, particle lookup in `model` or basis selection
    /// fails, or when `spinney` is not within the UV domain.
    fn classify_spinney_with_resolver(
        &self,
        spinney: InternalSubGraph,
        model: &Model,
        resolver: &SchemeResolver<'_>,
        parent_basis: &Self::Basis,
    ) -> Result<Option<Spinney<Self::Basis>>, UvGraphError<Self::Error>> {
        Spinney::<Self::Basis>::ensure_in_domain(&spinney, self)?;
        // The empty spinney is the root of every forest, not a vacuum
        // component: no prescription may remove it.
        if spinney.is_empty() {
            return Ok(Some(Spinney::empty(self)));
        }
        let dod = self
            .degree_of_divergence(&spinney.filter)
            .map_err(|source| UvGraphError::DegreeOfDivergence {
                subgraph: spinney.string_label(),
                source,
            })?;
        if dod < 0 {
            return Ok(None);
        }

        let class = self.component_class(&spinney.filter, model, dod)?;
        let resolution = resolver.resolve(&class);
        debug!(
            component = %spinney.string_label(),
            scheme = %class.label(resolution.scheme),
            source = %resolution.source,
            "Resolved the renormalization scheme of a UV component"
        );
        if resolution.scheme == ApproximationType::Unsubtracted {
            return Ok(None);
        }
        let spinney = Spinney::with_scheme(spinney, self, parent_basis, resolution.scheme, dod)?;
        Ok(spinney.map(|spinney| spinney.with_class(class)))
    }

    /// Classify one connected cycle union.
    ///
    /// Returns `Ok(None)` when it is convergent or its scheme is
    /// [`ApproximationType::Unsubtracted`].
    ///
    /// # Errors
    ///
    /// Fails when two overrides conflict in `model`, when power counting,
    /// particle lookup in `model` or basis selection fails, or when `spinney`
    /// is not within the UV domain.
    fn classify_spinney(
        &self,
        spinney: InternalSubGraph,
        model: &Model,
        prescription: &RenormalizationPrescriptionSettings,
        parent_basis: &Self::Basis,
    ) -> Result<Option<Spinney<Self::Basis>>, UvGraphError<Self::Error>> {
        let resolver = prescription.bind(model)?;
        self.classify_spinney_with_resolver(spinney, model, &resolver, parent_basis)
    }

    /// All classified spinneys of `subgraph`. The empty subgraph is included
    /// as the root of the forest; [`crate::Wood`] merges it with the root.
    ///
    /// Connected cycle unions are classified individually. A disconnected union
    /// is retained, with the neutral `MUV` tag, exactly when each of its
    /// connected components was retained.
    ///
    /// # Errors
    ///
    /// Fails when two overrides conflict in `model`, or when power counting,
    /// particle lookup in `model` or basis selection fails.
    fn classify_spinneys<S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
        prescription: &RenormalizationPrescriptionSettings,
        parent_basis: &Self::Basis,
    ) -> Result<Vec<Spinney<Self::Basis>>, UvGraphError<Self::Error>> {
        let resolver = prescription.bind(model)?;
        let graph = self.hedge_graph();
        let (connected, disconnected): (Vec<_>, Vec<_>) = self
            .spinneys(subgraph)?
            .into_iter()
            .partition(|spinney| graph.connected_components(spinney).len() <= 1);

        let mut classified: Vec<_> = connected
            .into_iter()
            .filter_map(|spinney| {
                self.classify_spinney_with_resolver(spinney, model, &resolver, parent_basis)
                    .transpose()
            })
            .collect::<Result<_, _>>()?;
        let retained_factors: AHashSet<_> = classified
            .iter()
            .map(|spinney| spinney.filter().clone())
            .collect();

        for spinney in disconnected {
            let components = graph.connected_components(&spinney);
            if !components.into_iter().all(|component| {
                let factor = InternalSubGraph::cleaned_filter_optimist(component, graph);
                retained_factors.contains(&factor.filter)
            }) {
                continue;
            }

            let dod = self
                .degree_of_divergence(&spinney.filter)
                .map_err(|source| UvGraphError::DegreeOfDivergence {
                    subgraph: spinney.string_label(),
                    source,
                })?;
            if let Some(spinney) =
                Spinney::with_scheme(spinney, self, parent_basis, ApproximationType::MUV, dod)?
            {
                classified.push(spinney);
            }
        }
        Ok(classified)
    }

    /// Every union of cycles of the UV domain of `subgraph`, without power counting.
    ///
    /// `subgraph` must be a selection of this graph (same width); not checked.
    fn all_cycle_unions<S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
    ) -> AHashSet<InternalSubGraph> {
        let graph = self.hedge_graph();
        let domain = self.uv_domain(subgraph.included());
        let all_subcycles: Vec<_> =
            Cycle::all_sum_powerset_filter_map(&graph.cycle_basis_of(&domain).0, &Some)
                .map(|cycles| {
                    cycles
                        .into_iter()
                        .map(|cycle| cycle.internal_graph(graph))
                        .collect()
                })
                .expect("the cycle powerset of a finite graph must exist");

        InternalSubGraph::all_unions_iterative(&all_subcycles)
    }

    /// The cycle unions of the UV domain of `subgraph` that survive pruning by the
    /// local degree of divergence, together with the empty subgraph.
    ///
    /// # Errors
    ///
    /// Fails when `subgraph` is not a selection of this graph, or when the local
    /// degree of divergence cannot be computed.
    fn spinneys<S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
    ) -> Result<AHashSet<InternalSubGraph>, UvGraphError<Self::Error>> {
        let graph = self.hedge_graph();
        if subgraph.included().size() != graph.n_hedges() {
            return Err(UvGraphError::ForeignSpinney {
                subgraph: subgraph.string_label(),
                reason: ForeignReason::Width,
            });
        }
        let domain = self.uv_domain(subgraph.included());
        debug!(subgraph = %graph.dot(&domain), "Spinneys of subgraph");

        if domain.is_empty() {
            let mut spinneys = AHashSet::new();
            spinneys.insert(graph.empty_subgraph());
            return Ok(spinneys);
        }

        let cycles = graph.cycle_basis_of(&domain).0;

        let all_subcycles: Vec<_> = Cycle::all_sum_powerset_filter_map(&cycles, &Some)
            .map(|cycles| {
                cycles
                    .into_iter()
                    .map(|cycle| cycle.internal_graph(graph))
                    .collect()
            })
            .expect("the cycle powerset of a finite graph must exist");

        let dod_cache = RefCell::new(AHashMap::new());
        let failure = RefCell::new(None);

        let mut spinneys: AHashSet<_> = InternalSubGraph::all_ops_iterative_filter_map(
            &all_subcycles,
            &|a, b| a.union(b),
            &|union| {
                let cached = dod_cache.borrow().get(&union).copied();
                let keep = match cached {
                    Some(keep) => keep,
                    None => match self.passes_pruning(&union.filter) {
                        Ok(keep) => {
                            dod_cache.borrow_mut().insert(union.clone(), keep);
                            keep
                        }
                        Err(source) => {
                            failure.borrow_mut().get_or_insert_with(|| {
                                UvGraphError::DegreeOfDivergence {
                                    subgraph: union.string_label(),
                                    source,
                                }
                            });
                            false
                        }
                    },
                };
                keep.then_some(union)
            },
        );
        if let Some(error) = failure.into_inner() {
            return Err(error);
        }

        spinneys.insert(graph.empty_subgraph());

        Ok(spinneys)
    }
}

fn boundary_legs_of<'m, G, S>(
    graph: &G,
    subgraph: &S,
    model: &'m Model,
) -> Result<Vec<BoundaryLeg<'m>>, UvGraphError<G::Error>>
where
    G: UvGraph + ?Sized,
    S: SubGraphLike<Base = SuBitGraph>,
{
    let hedge_graph = graph.hedge_graph();
    let mut legs = Vec::new();
    for hedge in graph.dummy_less_full_crown(subgraph).included_iter() {
        let edge_id = hedge_graph[&hedge];
        let Some((particle_id, edge_particle)) =
            graph
                .edge_particle(edge_id, model)
                .map_err(|source| UvGraphError::Particle {
                    subgraph: subgraph.string_label(),
                    source,
                })?
        else {
            continue;
        };
        let flow = hedge_graph.flow(hedge);
        let incoming = match flow {
            Flow::Source => edge_particle.antiparticle,
            Flow::Sink => particle_id,
        };
        let particle = model.particle_by_id(incoming)?;
        let mass = graph
            .edge_mass(edge_id, model)
            .map_err(|source| UvGraphError::Particle {
                subgraph: subgraph.string_label(),
                source,
            })?;
        legs.push(BoundaryLeg {
            hedge,
            vertex: hedge_graph.node_id(hedge),
            flow,
            incoming,
            particle,
            mass,
        });
    }
    Ok(legs)
}

fn identify_component<G, S>(
    graph: &G,
    component: &S,
    legs: &[BoundaryLeg<'_>],
    model: &Model,
) -> Result<CTIdentifier, UvGraphError<G::Error>>
where
    G: UvGraph + ?Sized,
    S: SubGraphLike<Base = SuBitGraph>,
{
    let mut external_pdgs = Vec::with_capacity(legs.len());
    for leg in legs {
        let code = CTIdentifier::checked_pdg(leg.particle.pdg_code, false).ok_or_else(|| {
            UvGraphError::PdgCodeOutOfRange {
                subgraph: component.string_label(),
                pdg_code: leg.particle.pdg_code,
            }
        })?;
        external_pdgs.push(code);
    }
    Ok(CTIdentifier::new(
        external_pdgs,
        Some(graph.internal_pdg_set(component, model)?),
    )
    .with_topology(ComponentTopology::of(legs)))
}
