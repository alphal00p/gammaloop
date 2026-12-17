use feynkit_graph::expressions::evaluate_overall_factor;
use feynkit_graph::{DiagramEndpoint, DiagramHalfEdge, DiagramSpectatorCut, EdgeId};
use idenso::tensor::SymbolicTensor;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Index;
use std::sync::Arc;

use ahash::AHashSet;
use bincode::Decode as BincodeDecode;
use bincode::Encode as BincodeEncode;
use bincode::de::Decoder;
use bincode::enc::Encoder;
use bincode::error::{DecodeError, EncodeError};
use bincode_trait_derive::{Decode, Encode};
use color_eyre::Result;
use eyre::ensure;
use gammaloop_tracing_filter::LogMessage;
use itertools::Itertools;
use linnet::half_edge::HedgeGraph;
use linnet::half_edge::involution::{EdgeData, EdgeIndex, Hedge, HedgePair, SignOrZero};
use linnet::half_edge::subgraph::{
    HedgeNode, ModifySubSet, OrientedCut, SuBitGraph, SubGraphLike, SubSetLike, SubSetOps,
};
use tracing::debug;

use rand::rngs::SmallRng;
use rand::{Rng, SeedableRng};
// use petgraph::Direction::Outgoing;
use spenso::shadowing::symbolica_utils::LogPrint;
use spenso::structure::IndexedStructure;
use symbolica::atom::{Atom, AtomCore};
use tracing::warn;
use typed_index_collections::TiVec;

use self::edge::EdgeMass;
use crate::GammaLoopContext;
use crate::cff::surface::SurfaceCache;
use crate::define_index;
use crate::integrands::process::{LmbMultiChannelingSetup, ParamBuilder, SamplingChannelId};
use crate::model::Model;
use crate::model::ModelFingerprint;
use crate::momentum::sample::{ExternalIndex, LoopIndex};
use crate::momentum::{Dep, ExternalMomenta, PolDef};
use crate::numerator::{GetSingleAtom, GlobalPrefactor};
use crate::processes::DotExportSettings;
use crate::settings::runtime::kinematic::Externals;
use crate::settings::runtime::kinematic::improvement::PhaseSpaceImprovementSettings;
use crate::utils::{F, Length, ose_atom_from_index};
use crate::uv::uv_graph::UVE;
use crate::uv::{ApproximationType, UVgenerationSettings, UltravioletGraph};

pub(crate) mod attribute_warnings;
pub mod autogen;
pub mod cuts;
pub(crate) mod dot_keys;
pub mod global;
pub mod threshold_counterterms;

#[derive(Clone, Copy, bincode_trait_derive::Encode, bincode_trait_derive::Decode, Default)]
pub struct VertexOrder(pub u8);

define_index! {pub struct GroupId;}

/// Canonical physical cut metadata translated mechanically from FeynKit.
#[derive(Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
pub struct FinalizedCut {
    pub cut: OrientedCut,
    pub left: SuBitGraph,
    pub right: SuBitGraph,
}

/// Topology-only threshold candidate translated from finalized FeynKit metadata.
///
/// This is deliberately distinct from [`FinalizedCut`]: it is the complete
/// s-channel topology inventory and is not a process-selected physical cut.
#[derive(Clone, bincode_trait_derive::Encode, bincode_trait_derive::Decode)]
pub struct FinalizedTopologyThresholdCandidate {
    pub cut: OrientedCut,
    pub left: SuBitGraph,
    pub right: SuBitGraph,
}

#[derive(Clone)]
pub struct Graph {
    /// Canonical model records bound to the graph's stable particle IDs. Numerical
    /// evaluation still uses the current runtime parameter card. Graphs of one
    /// import or state share this handle; persistence stores only the model's
    /// structural fingerprint and rebinds to the decode context's model.
    pub model: Arc<Model>,
    pub overall_factor: Atom,
    pub name: String,
    pub group_id: Option<GroupId>,
    pub is_group_master: bool,
    pub tree_edges: SuBitGraph,
    pub underlying: HedgeGraph<Edge, Vertex, HedgeData>,
    pub loop_momentum_basis: LoopMomentumBasis,
    pub param_builder: ParamBuilder,
    pub global_prefactor: GlobalPrefactor,
    pub surface_cache: SurfaceCache,
    /// The cross section initial state cut
    /// Only relevant for cross sections, but stored here for the parsing
    pub initial_state_cut: OrientedCut,
    pub polarizations: Vec<(PolDef, Atom)>,
    /// Physical cuts selected and filtered by canonical FeynKit generation.
    pub finalized_cuts: Vec<FinalizedCut>,
    /// Complete topology-only threshold inventory finalized by FeynKit.
    pub finalized_topology_threshold_candidates: Vec<FinalizedTopologyThresholdCandidate>,
    /// Spectator cuts of a selection-only cross-section graph, which a spectator cut alone
    /// selected: in FeynKit's edge frame, with each spectator named by the edge-order rank of
    /// its initial-state edge, the connection the canonical DOT export assigns. Such a graph
    /// has no finalized cuts, so no Cutkosky cut of it is integrated.
    pub finalized_spectator_cuts: Vec<DiagramSpectatorCut>,
    /// Compact graph-local threshold-counterterm directives from the DOT input.
    pub threshold_counterterms: autogen::Autogen<threshold_counterterms::ThresholdCountertermSpec>,
}

impl BincodeEncode for Graph {
    fn encode<E: Encoder>(&self, encoder: &mut E) -> Result<(), EncodeError> {
        let Self {
            model,
            overall_factor,
            name,
            group_id,
            is_group_master,
            tree_edges,
            underlying,
            loop_momentum_basis,
            param_builder,
            global_prefactor,
            surface_cache,
            initial_state_cut,
            polarizations,
            finalized_cuts,
            finalized_topology_threshold_candidates,
            finalized_spectator_cuts,
            threshold_counterterms,
        } = self;
        // Identity prefix: decoding checks it before any model-dependent field.
        BincodeEncode::encode(name, encoder)?;
        BincodeEncode::encode(&model.structure_fingerprint(), encoder)?;
        BincodeEncode::encode(overall_factor, encoder)?;
        BincodeEncode::encode(group_id, encoder)?;
        BincodeEncode::encode(is_group_master, encoder)?;
        BincodeEncode::encode(tree_edges, encoder)?;
        BincodeEncode::encode(underlying, encoder)?;
        BincodeEncode::encode(loop_momentum_basis, encoder)?;
        BincodeEncode::encode(param_builder, encoder)?;
        BincodeEncode::encode(global_prefactor, encoder)?;
        BincodeEncode::encode(surface_cache, encoder)?;
        BincodeEncode::encode(initial_state_cut, encoder)?;
        BincodeEncode::encode(polarizations, encoder)?;
        BincodeEncode::encode(finalized_cuts, encoder)?;
        BincodeEncode::encode(finalized_topology_threshold_candidates, encoder)?;
        BincodeEncode::encode(&encode_spectator_cuts(finalized_spectator_cuts), encoder)?;
        BincodeEncode::encode(threshold_counterterms, encoder)
    }
}

impl<C: GammaLoopContext> BincodeDecode<C> for Graph {
    fn decode<D: Decoder<Context = C>>(decoder: &mut D) -> Result<Self, DecodeError> {
        let name: String = BincodeDecode::decode(decoder)?;
        let fingerprint: ModelFingerprint = BincodeDecode::decode(decoder)?;
        let model = Arc::clone(decoder.context().get_model());
        if model.structure_fingerprint() != fingerprint {
            return Err(DecodeError::OtherString(format!(
                "graph '{name}' was saved for model structure {fingerprint}, but model '{}' has \
                 structure {}; its particle and vertex identifiers would resolve to different \
                 records. Load it with the model it was generated with, or regenerate it",
                model.name(),
                model.structure_fingerprint(),
            )));
        }
        let graph = Self {
            model,
            name,
            overall_factor: BincodeDecode::decode(decoder)?,
            group_id: BincodeDecode::decode(decoder)?,
            is_group_master: BincodeDecode::decode(decoder)?,
            tree_edges: BincodeDecode::decode(decoder)?,
            underlying: BincodeDecode::decode(decoder)?,
            loop_momentum_basis: BincodeDecode::decode(decoder)?,
            param_builder: BincodeDecode::decode(decoder)?,
            global_prefactor: BincodeDecode::decode(decoder)?,
            surface_cache: BincodeDecode::decode(decoder)?,
            initial_state_cut: BincodeDecode::decode(decoder)?,
            polarizations: BincodeDecode::decode(decoder)?,
            finalized_cuts: BincodeDecode::decode(decoder)?,
            finalized_topology_threshold_candidates: BincodeDecode::decode(decoder)?,
            finalized_spectator_cuts: decode_spectator_cuts(BincodeDecode::decode(decoder)?),
            threshold_counterterms: BincodeDecode::decode(decoder)?,
        };
        graph.validate_external_order().map_err(|error| {
            DecodeError::OtherString(format!("{error}; regenerate the saved state"))
        })?;
        Ok(graph)
    }
}

/// A spectator cut as plain data: its crossed `(edge, at source)` half-edges and its left and
/// right spectators.
type EncodedSpectatorCut = (Vec<(usize, bool)>, Vec<usize>, Vec<usize>);

fn encode_spectator_cuts(cuts: &[DiagramSpectatorCut]) -> Vec<EncodedSpectatorCut> {
    cuts.iter()
        .map(|cut| {
            (
                cut.cut
                    .iter()
                    .map(|half_edge| {
                        (
                            half_edge.edge.0,
                            half_edge.endpoint == DiagramEndpoint::Source,
                        )
                    })
                    .collect(),
                cut.left_spectators.clone(),
                cut.right_spectators.clone(),
            )
        })
        .collect()
}

fn decode_spectator_cuts(cuts: Vec<EncodedSpectatorCut>) -> Vec<DiagramSpectatorCut> {
    cuts.into_iter()
        .map(
            |(cut, left_spectators, right_spectators)| DiagramSpectatorCut {
                cut: cut
                    .into_iter()
                    .map(|(edge, at_source)| DiagramHalfEdge {
                        edge: EdgeId(edge),
                        endpoint: if at_source {
                            DiagramEndpoint::Source
                        } else {
                            DiagramEndpoint::Target
                        },
                    })
                    .collect(),
                left_spectators,
                right_spectators,
            },
        )
        .collect()
}

impl LogMessage for Graph {
    fn log_display(&self) -> String {
        self.name.to_string()
    }
}

// impl Deref for Graph {
//     type Target = HedgeGraph<Edge, Vertex>;
// }

pub mod feynman_graph;
pub use feynman_graph::FeynmanGraph;
pub mod ext;

#[derive(Clone, Copy)]
pub(crate) enum LmbChannelFallback {
    CurrentGraphBasis,
    FirstBasis,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ThresholdPinchStatus {
    Always,
    CanBecome,
    NotProven,
}

impl Graph {
    /// Check that `model` resolves this graph's typed identifiers to the same
    /// records as the graph's own model. Parameter values may differ.
    pub fn ensure_bound_to(&self, model: &Model) -> Result<()> {
        ensure!(
            self.model.structure_fingerprint() == model.structure_fingerprint(),
            "graph '{}' is bound to model '{}', whose particle and vertex records differ \
             from model '{}'",
            self.name,
            self.model.name(),
            model.name(),
        );
        Ok(())
    }

    /// Point this graph at `model`, which must have the same records. Callers
    /// validate every graph with [`Self::ensure_bound_to`] first, so that a
    /// replacement rebinds either all graphs or none.
    pub fn rebind_model(&mut self, model: &Arc<Model>) {
        debug_assert_eq!(
            self.model.structure_fingerprint(),
            model.structure_fingerprint()
        );
        self.model = Arc::clone(model);
    }

    pub(crate) fn with_global_numerator_only(
        &self,
        name: String,
        numerator: SymbolicTensor<IndexedStructure>,
    ) -> Self {
        let mut graph = self.clone();
        graph.name = name;
        graph.overall_factor = Atom::one();
        graph.global_prefactor.num = numerator;
        graph.polarizations.clear();
        let unit = crate::numerator::AppliedFeynmanRule::new(Atom::one())
            .expect("literal one is a scalar tensor")
            .expr;
        graph.global_prefactor.projector = unit.clone();
        // A generated `dod` follows the numerator it was generated from, so it is
        // generated again for the unit numerators, as import would; a given one stays.
        graph.underlying = self.underlying.map_data_ref(
            |_, _, vertex| {
                let mut vertex = vertex.clone();
                vertex.num = autogen::Autogen::explicit(unit.clone());
                if vertex.dod.autogenerated {
                    vertex.dod = autogen::Autogen::generated(
                        Vertex::generated_dod(&unit)
                            .expect("a unit numerator has a degree of divergence"),
                    );
                }
                vertex
            },
            |_, eid, _, edge| {
                edge.map(|edge| {
                    let mut edge = edge.clone();
                    edge.num = autogen::Autogen::explicit(unit.clone());
                    if edge.dod.autogenerated {
                        edge.dod = autogen::Autogen::generated(
                            Edge::generated_dod(eid, &unit)
                                .expect("a unit numerator has a degree of divergence"),
                        );
                    }
                    edge
                })
            },
            |_, hedge_data| hedge_data.clone(),
        );
        graph
    }

    /// The short-level DOT that `save dot` writes by default, for logs, error messages
    /// and tests; see [`Self::to_dot_graph_with_settings`].
    ///
    /// Every caller only displays the text, so a graph without a DOT export yields the
    /// export error as a DOT comment above linnet's structural view of the graph,
    /// whose node and edge names are their indices.
    pub fn debug_dot(&self) -> String {
        match self.to_dot_graph_with_settings(&DotExportSettings::default()) {
            Ok(dot) => dot.debug_dot(),
            Err(error) => format!(
                "// no DOT export: {error:#}\n{}",
                self.underlying.base_dot()
            ),
        }
    }

    pub fn pretty_dot(&self) -> String {
        self.dot_impl(
            &self.full_filter(),
            "",
            &|_a| None,
            &|e| {
                Some(format!(
                    "label=\"{}\"",
                    parse::NumeratorInterface::export(&e.num.value)
                        .0
                        .log_print(None)
                ))
            },
            &|v| {
                Some(format!(
                    "label=\"{}\"",
                    parse::NumeratorInterface::export(&v.num.value)
                        .0
                        .log_print(None)
                ))
            },
        )
    }

    pub(crate) fn global_numerator(&self) -> color_eyre::Result<SymbolicTensor<IndexedStructure>> {
        let factor =
            SymbolicTensor::infer_indexed(evaluate_overall_factor(self.overall_factor.as_view()))?;
        eyre::ensure!(
            factor.is_scalar(),
            "the overall graph factor must be scalar"
        );
        Ok(self.global_prefactor.scoped_product()?.multiply(factor)?)
    }

    pub(crate) fn production_numerator_tensor_for_full_3d_expression(
        &self,
    ) -> idenso::tensor::SymbolicTensor<spenso::structure::IndexedStructure> {
        let reduced = self.full_filter().subtract(&self.initial_state_cut);
        self.numerator(&reduced, &self.empty_subgraph())
            .expect("validated graph numerator must have a compatible tensor interface")
            .state
            .expr
            .multiply(
                self.global_numerator()
                    .expect("validated global numerator must be a tensor"),
            )
            .expect("the complete production numerator must have compatible ports")
    }

    pub(crate) fn production_numerator_atom_for_full_3d_expression(&self) -> Atom {
        crate::numerator::AppliedFeynmanRule::from_tensor(
            self.production_numerator_tensor_for_full_3d_expression(),
        )
        .get_single_atom()
        .expect("Graph numerator should be available")
    }

    pub(crate) fn external_momentum_edge_order(&self) -> Vec<EdgeIndex> {
        Self::external_momentum_edge_order_of(&self.underlying, &self.initial_state_cut)
    }

    /// GammaLoop's external momentum order: amplitude legs by dangling half-edge, and
    /// cross-section initial states by their incoming half-edge.
    pub(crate) fn external_momentum_edge_order_of<E, V, H>(
        graph: &HedgeGraph<E, V, H>,
        initial_state_cut: &OrientedCut,
    ) -> Vec<EdgeIndex> {
        if initial_state_cut.nedges(graph) == 0 {
            let external_filter: SuBitGraph = graph.external_filter();
            external_filter
                .included_iter()
                .sorted()
                .map(|hedge| graph[&hedge])
                .collect_vec()
        } else {
            initial_state_cut
                .iter_left_hedges()
                .sorted()
                .map(|hedge| graph[&hedge])
                .collect_vec()
        }
    }

    pub(crate) fn canonicalize_lmb_external_order(&self, lmb: &mut LoopMomentumBasis) {
        lmb.canonicalize_external_order(&self.external_momentum_edge_order());
    }

    /// Check that the graph's basis indexes externals in runtime order.
    ///
    /// Sample momenta, helicities and external states are indexed in
    /// [`Self::external_momentum_edge_order`], and consumers address them
    /// through positions in `loop_momentum_basis.ext_edges`. A basis in any
    /// other order silently pairs a leg with another leg's momentum.
    pub(crate) fn validate_external_order(&self) -> Result<()> {
        let runtime_order = self.external_momentum_edge_order();
        ensure!(
            self.loop_momentum_basis
                .ext_edges
                .raw
                .starts_with(&runtime_order),
            "graph '{}' has loop-momentum basis externals {:?}, but runtime externals are \
             ordered {:?}",
            self.name,
            self.loop_momentum_basis.ext_edges.raw,
            runtime_order
        );
        Ok(())
    }

    pub(crate) fn dummy_stripped_external_flows_of<S: SubGraphLike>(&self, subgraph: &S) -> S::Base
    where
        S::Base: ModifySubSet<HedgePair> + ModifySubSet<Hedge>,
    {
        let mut externals = self.underlying.full_crown(subgraph);
        for (pair, _, edge) in self.underlying.iter_edges() {
            if edge.data.is_dummy {
                externals.sub(pair);
            }
        }
        externals
    }

    pub(crate) fn random_externals(&self, model: &Model, seed: u64) -> Externals {
        let mut rng = SmallRng::seed_from_u64(seed);
        let mom_range = -10.0..10.0;

        let mut momenta = vec![ExternalMomenta::Dependent(Dep::Dep)];
        let mut helicities = vec![];
        let ext: SuBitGraph = self.external_filter();

        for (_, _, d) in self.iter_edges_of(&ext) {
            let hel = d.data.random_helicity(model, seed);
            helicities.push(hel);
            if helicities.len() == 2 {
                continue;
            }
            let mom = ExternalMomenta::Independent([
                F(rng.random_range(mom_range.clone())),
                F(rng.random_range(mom_range.clone())),
                F(rng.random_range(mom_range.clone())),
                F(rng.random_range(mom_range.clone())),
            ]);

            momenta.push(mom);
        }
        Externals::Constant {
            momenta,
            helicities,
            improvement_settings: PhaseSpaceImprovementSettings::default(),
            f_64_cache: None,
            f_128_cache: None,
            arb_cache: Default::default(),
        }
    }

    // pub(crate) fn new(
    //     name: SmartString<LazyCompact>,
    //     multiplicity: Atom,
    //     underlying: HedgeGraph<Edge, Vertex, NumHedgeData>,
    // ) -> Result<Self> {
    //     Ok(Self {
    //         name: name.to_string(),
    //         overall_factor: multiplicity,
    //         loop_momentum_basis: underlying.lmb(&underlying.full_filter()),
    //         group_id: None,
    //         is_group_master: false,
    //         underlying,
    //         global_prefactor: GlobalPrefactor::default(),
    //         polarizations: vec![],
    //     })
    // }

    /// Identify massive loop edges of the master LMB that carry an on-shell
    /// soft-gluon/photon singularity at `q_e = 0` under rest-frame OS
    /// subtraction.
    ///
    /// When an OS self-energy component has a massive boundary external and
    /// rest-frame subtraction velocity (`v = [1, 0, 0, 0]`, so `p_OS` has zero
    /// spatial momentum), every massless internal edge whose OS momentum
    /// depends on a massive sub-LMB edge `e` develops a `1/|q_e|^2` soft
    /// singularity at `q_e = 0`.
    pub(crate) fn on_shell_soft_carrier_edges(
        &self,
        subgraph: &SuBitGraph,
        model: &Model,
        uv_settings: &UVgenerationSettings,
    ) -> Result<BTreeSet<EdgeIndex>> {
        if !uv_settings.subtract_uv {
            return Ok(BTreeSet::new());
        }
        let velocity = uv_settings.on_shell_velocity()?;
        if velocity[1..].iter().any(|component| !component.is_zero()) {
            return Ok(BTreeSet::new());
        }
        let spinneys =
            self.classified_spinneys(subgraph, model, uv_settings, &self.loop_momentum_basis)?;
        let mut carriers = BTreeSet::new();
        for spinney in spinneys {
            if spinney.n_components() != 1
                || spinney.renormalization_scheme != ApproximationType::OS
                || !self.has_massive_boundary_external(spinney.filter(), model)
            {
                continue;
            }
            let massless_edges = self
                .underlying
                .iter_edges_of(spinney.filter())
                .filter_map(|(pair, edge_id, edge)| {
                    (pair.is_paired() && matches!(edge.data.mass, EdgeMass::Zero))
                        .then_some(edge_id)
                })
                .collect_vec();
            if massless_edges.is_empty() {
                continue;
            }
            for (slot, &loop_edge) in spinney.lmb.loop_edges.iter().enumerate() {
                if matches!(self.underlying[loop_edge].mass, EdgeMass::Zero) {
                    continue;
                }
                let loop_index = LoopIndex::from(slot);
                let drives_massless_edge = massless_edges.iter().any(|&massless_edge| {
                    spinney.lmb.edge_signatures[massless_edge].internal[loop_index]
                        != SignOrZero::Zero
                });
                if drives_massless_edge {
                    carriers.insert(loop_edge);
                }
            }
        }
        Ok(carriers)
    }

    pub(crate) fn build_multi_channeling_channels(
        &self,
        lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        override_lmb_heuristics: bool,
        os_soft_carrier_edges: BTreeSet<EdgeIndex>,
    ) -> LmbMultiChannelingSetup {
        let channels = self.select_amplitude_lmb_channel_indices(
            lmbs,
            override_lmb_heuristics,
            LmbChannelFallback::CurrentGraphBasis,
            &os_soft_carrier_edges,
        );

        debug!(
            "number of lmbs: {}, number of channels: {}",
            lmbs.len(),
            channels.len()
        );

        LmbMultiChannelingSetup {
            master_edge_masses: Default::default(),
            sampling_bridge: Default::default(),
            sampling_bridge_quad: Default::default(),
            sampling_bridge_fixed256: Default::default(),
            sampling_bridge_arb: Default::default(),
            sampling_source: Default::default(),
            sampling_catalogue: Default::default(),
            sampling_programs: Default::default(),
            lmb_basis_ids: channels,
            os_soft_carrier_edges,
            graph: self.clone(),
            all_bases: lmbs.clone(),
        }
    }

    pub(crate) fn select_amplitude_lmb_channel_indices(
        &self,
        lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        override_lmb_heuristics: bool,
        fallback: LmbChannelFallback,
        os_soft_carrier_edges: &BTreeSet<EdgeIndex>,
    ) -> TiVec<SamplingChannelId, LmbIndex> {
        if override_lmb_heuristics {
            return lmbs
                .iter_enumerated()
                .map(|(lmb_index, _)| lmb_index)
                .collect();
        }

        let Some((_, first_lmb)) = lmbs.iter_enumerated().next() else {
            return TiVec::new();
        };
        let num_loops = first_lmb.loop_edges.len();
        if num_loops == 0 {
            return self.fallback_lmb_channel_indices(lmbs, fallback);
        }

        let mut universe = BTreeMap::<Vec<EdgeIndex>, usize>::new();
        let mut candidate_covers = Vec::<(LmbIndex, BTreeSet<usize>)>::new();
        for (lmb_index, lmb) in lmbs.iter_enumerated() {
            let mut cover = BTreeSet::<usize>::new();
            let soft_loop_edges = lmb
                .loop_edges
                .iter()
                .copied()
                .filter(|edge_id| {
                    matches!(self.underlying[*edge_id].mass, EdgeMass::Zero)
                        || os_soft_carrier_edges.contains(edge_id)
                })
                .collect_vec();

            for mut combination in soft_loop_edges.into_iter().combinations(num_loops) {
                combination.sort();
                let next_universe_id = universe.len();
                let universe_id = *universe.entry(combination).or_insert(next_universe_id);
                cover.insert(universe_id);
            }

            if !cover.is_empty() {
                candidate_covers.push((lmb_index, cover));
            }
        }

        let mut channels = if universe.is_empty() {
            self.fallback_lmb_channel_indices(lmbs, fallback)
                .into_iter()
                .collect_vec()
        } else {
            let cover = Self::minimum_lmb_set_cover(universe.len(), &candidate_covers);
            if cover.is_empty() {
                self.fallback_lmb_channel_indices(lmbs, fallback)
                    .into_iter()
                    .collect_vec()
            } else {
                cover
            }
        };

        // Ensure every massive OS soft-carrier edge present in `lmbs` is
        // exposed by at least one selected channel, even when another loop on
        // the same side is purely massive so full-rank soft tuples do not exist.
        for &carrier in os_soft_carrier_edges {
            if channels
                .iter()
                .any(|&basis_id| lmbs[basis_id].loop_edges.contains(&carrier))
            {
                continue;
            }
            if let Some((basis_id, _)) = lmbs
                .iter_enumerated()
                .find(|(_, lmb)| lmb.loop_edges.contains(&carrier))
            {
                channels.push(basis_id);
            }
        }

        channels.into_iter().sorted().dedup().collect()
    }

    fn fallback_lmb_channel_indices(
        &self,
        lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        fallback: LmbChannelFallback,
    ) -> TiVec<SamplingChannelId, LmbIndex> {
        let fallback_index = match fallback {
            LmbChannelFallback::CurrentGraphBasis => lmbs
                .iter_enumerated()
                .find(|(_, lmb)| lmb.loop_edges == self.loop_momentum_basis.loop_edges)
                .map(|(lmb_index, _)| lmb_index)
                .or_else(|| {
                    warn!(
                        "lmb not in the list of all lmb, falling back to the first generated basis"
                    );
                    lmbs.iter_enumerated()
                        .next()
                        .map(|(lmb_index, _)| lmb_index)
                }),
            LmbChannelFallback::FirstBasis => lmbs
                .iter_enumerated()
                .next()
                .map(|(lmb_index, _)| lmb_index),
        };

        fallback_index.into_iter().collect()
    }

    fn minimum_lmb_set_cover(
        universe_len: usize,
        candidate_covers: &[(LmbIndex, BTreeSet<usize>)],
    ) -> Vec<LmbIndex> {
        let mut candidates_by_element = vec![Vec::<usize>::new(); universe_len];
        for (candidate_pos, (_, cover)) in candidate_covers.iter().enumerate() {
            for element in cover {
                candidates_by_element[*element].push(candidate_pos);
            }
        }

        let remaining = (0..universe_len).collect::<BTreeSet<_>>();
        let mut chosen = Vec::<usize>::new();
        let mut best = None;
        Self::search_minimum_lmb_set_cover(
            remaining,
            &mut chosen,
            &mut best,
            candidate_covers,
            &candidates_by_element,
        );
        best.unwrap_or_default()
    }

    fn search_minimum_lmb_set_cover(
        remaining: BTreeSet<usize>,
        chosen: &mut Vec<usize>,
        best: &mut Option<Vec<LmbIndex>>,
        candidate_covers: &[(LmbIndex, BTreeSet<usize>)],
        candidates_by_element: &[Vec<usize>],
    ) {
        if remaining.is_empty() {
            let mut candidate = chosen
                .iter()
                .map(|candidate_pos| candidate_covers[*candidate_pos].0)
                .collect_vec();
            candidate.sort();
            let better = best.as_ref().is_none_or(|current_best| {
                candidate.len() < current_best.len()
                    || (candidate.len() == current_best.len() && candidate < *current_best)
            });
            if better {
                *best = Some(candidate);
            }
            return;
        }

        if let Some(current_best) = best.as_ref()
            && chosen.len() >= current_best.len()
        {
            return;
        }

        let Some(element) = remaining
            .iter()
            .copied()
            .min_by_key(|element| candidates_by_element[*element].len())
        else {
            return;
        };
        if candidates_by_element[element].is_empty() {
            return;
        }

        for candidate_pos in &candidates_by_element[element] {
            if chosen.contains(candidate_pos) {
                continue;
            }
            let cover = &candidate_covers[*candidate_pos].1;
            if cover.is_disjoint(&remaining) {
                continue;
            }

            let mut next_remaining = remaining.clone();
            for covered_element in cover {
                next_remaining.remove(covered_element);
            }
            chosen.push(*candidate_pos);
            Self::search_minimum_lmb_set_cover(
                next_remaining,
                chosen,
                best,
                candidate_covers,
                candidates_by_element,
            );
            chosen.pop();
        }
    }

    pub(crate) fn get_edge_subgraph(&self, edge: EdgeIndex) -> SuBitGraph {
        let mut subgraph: SuBitGraph = self.underlying.empty_subgraph();

        match self[&edge].1 {
            HedgePair::Paired { source, sink } => {
                subgraph.add(source);
                subgraph.add(sink);
            }
            HedgePair::Unpaired { hedge, .. } => {
                subgraph.add(hedge);
            }
            HedgePair::Split { .. } => unreachable!(),
        }

        subgraph
    }

    /// Edges carrying at least one loop-momentum component in the stored routing.
    /// Saved-state domain metadata uses this same tropical edge count as evaluation.
    pub fn iter_loop_edges(&self) -> impl Iterator<Item = (HedgePair, EdgeIndex, EdgeData<&Edge>)> {
        self.underlying.iter_edges().filter(|(_, edge_index, _)| {
            self.loop_momentum_basis.edge_signatures[*edge_index]
                .internal
                .iter()
                .any(|sign| sign.is_sign())
        })
    }

    pub(crate) fn iter_non_loop_edges(
        &self,
    ) -> impl Iterator<Item = (HedgePair, EdgeIndex, EdgeData<&Edge>)> {
        self.underlying.iter_edges().filter(|(_, edge_index, _)| {
            self.loop_momentum_basis.edge_signatures[*edge_index]
                .internal
                .iter()
                .all(|sign| sign.is_zero())
        })
    }

    pub(crate) fn get_source_and_target(&self) -> (HedgeNode, HedgeNode) {
        let mut source_nodes = AHashSet::new();
        let mut target_nodes = AHashSet::new();

        for (hedge_pair, _, _) in self.underlying.iter_edges_of(&self.initial_state_cut) {
            match hedge_pair {
                HedgePair::Split { source, sink, .. } => {
                    let source_node = self.underlying.node_id(sink);
                    let sink_node = self.underlying.node_id(source);

                    source_nodes.insert(source_node);
                    target_nodes.insert(sink_node);
                }
                _ => {
                    unreachable!();
                }
            }
        }

        // They don't need to be the same!
        // assert_eq!(
        //     source_nodes.len(),
        //     target_nodes.len(),
        //     "The number of source and target nodes should be the same{}",
        //     self.debug_dot()
        // );

        let source_node_vec = source_nodes.into_iter().collect_vec();
        let target_node_vec = target_nodes.into_iter().collect_vec();

        //println!("source nodes: {:?}", source_node_vec);
        //println!("target nodes: {:?}", target_node_vec);
        //panic!("stop");

        let source_node = self
            .underlying
            .combine_to_single_hedgenode(&source_node_vec);

        let target_node = self
            .underlying
            .combine_to_single_hedgenode(&target_node_vec);

        (source_node, target_node)
    }

    #[cfg(test)]
    pub(crate) fn edge_name_to_index(&self, name: &str) -> Option<EdgeIndex> {
        for (_, edge_index, edge_data) in self.underlying.iter_edges() {
            if edge_data.data.name.value == name {
                return Some(edge_index);
            }
        }

        None
    }

    pub(crate) fn get_raised_edge_groups(&self) -> Vec<Vec<EdgeIndex>> {
        let mut result = Vec::<Vec<EdgeIndex>>::new();

        for (_, edge_index, _) in self.iter_loop_edges() {
            let group_position = result.iter().position(|group| {
                group.iter().all(|e| {
                    self.loop_momentum_basis.edges_are_raised(*e, edge_index)
                        && self[edge_index].particle.mass_atom(&self.model)
                            == self[*e].particle.mass_atom(&self.model)
                })
            });

            if let Some(pos) = group_position {
                result[pos].push(edge_index);
            } else {
                result.push(vec![edge_index]);
            }
        }

        result.iter_mut().for_each(|group| group.sort());

        result
    }

    pub fn get_edges_in_initial_state_cut(&self) -> Vec<EdgeIndex> {
        self.initial_state_cut
            .iter_left_hedges()
            .map(|hedge| self.underlying[&hedge])
            .collect_vec()
    }
    pub(crate) fn classify_threshold_pinch(
        &self,
        model: &Model,
        cut_boundary_edges: &[EdgeIndex],
        threshold_boundary_edges: &[EdgeIndex],
    ) -> ThresholdPinchStatus {
        // The caller has already intersected both cut boundaries with the connected sandwich.
        // These edge sets therefore carry the same graph-relative information that the former
        // `is_always_pinch` implementation derived from the two cuts and sandwich internally.
        // Keep every mass representation symbolic here. A non-zero difference is not a
        // model-independent conclusion; resolved values handle that case during generation.
        let boundary_mass_sum = |edges: &[EdgeIndex]| {
            edges
                .iter()
                .map(|edge_id| self[*edge_id].mass_atom(model))
                .fold(Atom::new(), |sum, mass| sum + mass)
        };

        let mass_sums_are_identical = (boundary_mass_sum(cut_boundary_edges)
            - boundary_mass_sum(threshold_boundary_edges))
        .expand()
        .is_zero();

        if !mass_sums_are_identical {
            return ThresholdPinchStatus::NotProven;
        }

        if cut_boundary_edges.len() > 1 && threshold_boundary_edges.len() > 1 {
            ThresholdPinchStatus::CanBecome
        } else {
            ThresholdPinchStatus::Always
        }
    }
}

pub mod edge;
pub mod parse;
pub use autogen::Autogen;
pub use edge::Edge;
pub mod hedge_data;
pub use hedge_data::HedgeData;
pub(crate) mod three_d_source;
pub(crate) use three_d_source::{ExactUvSubLmbFrame, FourDDenominator, GraphThreeDSource};
pub mod vertex;
pub use vertex::Vertex;

pub mod lmb;
pub use lmb::{LMBext, LmbError, LmbIndex, LoopMomentumBasis};

#[derive(Debug, Clone, Encode, Decode, PartialEq, Eq)]
pub struct GraphGroup {
    master: usize,
    remaining: Vec<usize>,
}

impl GraphGroup {
    pub(crate) fn master(&self) -> usize {
        self.master
    }

    pub(crate) fn iter_enumerated(&self) -> impl Iterator<Item = (GraphGroupPosition, usize)> + '_ {
        self.into_iter()
            .enumerate()
            .map(|(i, graph_id)| (GraphGroupPosition(i), graph_id))
    }

    pub(crate) fn find_position(&self, graph_id: usize) -> Option<GraphGroupPosition> {
        self.into_iter()
            .position(|id| id == graph_id)
            .map(GraphGroupPosition)
    }

    /// Renumber the graphs `new_id` retains; `None` when the master is not retained.
    pub(crate) fn project(&self, new_id: impl Fn(usize) -> Option<usize>) -> Option<Self> {
        Some(Self {
            master: new_id(self.master)?,
            remaining: self.remaining.iter().filter_map(|&id| new_id(id)).collect(),
        })
    }
}

impl<'a> IntoIterator for &'a GraphGroup {
    type Item = usize;
    type IntoIter = std::iter::Chain<
        std::array::IntoIter<usize, 1>,
        std::iter::Copied<std::slice::Iter<'a, usize>>,
    >;

    fn into_iter(self) -> Self::IntoIter {
        [self.master]
            .into_iter()
            .chain(self.remaining.iter().copied())
    }
}

impl Length for GraphGroup {
    fn len(&self) -> usize {
        1 + self.remaining.len()
    }
}

impl Index<GraphGroupPosition> for GraphGroup {
    type Output = usize;

    fn index(&self, index: GraphGroupPosition) -> &Self::Output {
        if index.0 == 0 {
            &self.master
        } else {
            &self.remaining[index.0 - 1]
        }
    }
}

define_index! {pub struct GraphGroupPosition;}

#[derive(
    Debug, Copy, Clone, PartialEq, Eq, bincode_trait_derive::Encode, bincode_trait_derive::Decode,
)]
#[trait_decode(trait = symbolica::state::HasStateMap)]
pub struct ExternalConnection {
    pub incoming_index: ExternalIndex,
    pub outgoing_index: ExternalIndex,
}

pub fn get_cff_inverse_energy_product_impl<E, V, H, S: SubSetLike>(
    graph: &HedgeGraph<E, V, H>,
    subgraph: &S,
    contract_edges: &[EdgeIndex],
) -> Atom {
    feynkit_cff::CffExpression::inverse_energy_product(graph.iter_edges_of(subgraph).filter_map(
        |(pair, edge, _)| {
            (matches!(pair, HedgePair::Paired { .. }) && !contract_edges.contains(&edge))
                .then(|| ose_atom_from_index(edge))
        },
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::GammaLoopContextContainer;
    use crate::dot;
    use crate::initialisation::test_initialise;
    use crate::momentum::signature::LoopExtSignature;
    use std::io::Cursor;
    use std::sync::OnceLock;
    use symbolica::state::State;

    fn test_lmb(graph: &Graph, loop_edges: &[usize]) -> LoopMomentumBasis {
        LoopMomentumBasis {
            tree: graph.underlying.empty_subgraph(),
            loop_edges: loop_edges.iter().copied().map(EdgeIndex::from).collect(),
            ext_edges: Vec::new().into(),
            edge_signatures: graph.underlying.new_edgevec(|_, _, _| {
                LoopExtSignature::from((Vec::<isize>::new(), Vec::<isize>::new()))
            }),
        }
    }

    fn selector_test_graph() -> Graph {
        static GRAPH: OnceLock<Graph> = OnceLock::new();
        GRAPH
            .get_or_init(|| {
                test_initialise().unwrap();
                dot!(
                    digraph lmb_selector {
                        graph [projector=1]
                        edge [num=1 mass=0]
                        node [num=1]
                        A -> B [particle=H id=0 lmb_id=0]
                        A -> B [particle=H id=1 lmb_id=1]
                        A -> B [particle=H id=2 lmb_id=2]
                        A -> B [particle=H id=3 lmb_id=3]
                        A -> B [particle=H id=4 mass=1]
                    }
                )
                .unwrap()
            })
            .clone()
    }

    #[test]
    fn exact_lmb_set_cover_prefers_smallest_deterministic_solution() {
        let candidates = [
            (LmbIndex::from(0), BTreeSet::from([0])),
            (LmbIndex::from(1), BTreeSet::from([1])),
            (LmbIndex::from(2), BTreeSet::from([0, 1])),
            (LmbIndex::from(3), BTreeSet::from([0, 1])),
        ];

        assert_eq!(
            Graph::minimum_lmb_set_cover(2, &candidates),
            vec![LmbIndex::from(2)]
        );
    }

    #[test]
    fn amplitude_lmb_selector_covers_massless_combinations_and_skips_duplicates() {
        let mut graph = selector_test_graph();
        graph.loop_momentum_basis = test_lmb(&graph, &[0, 1]);
        let lmbs: TiVec<LmbIndex, LoopMomentumBasis> = vec![
            test_lmb(&graph, &[0, 1]),
            test_lmb(&graph, &[2, 3]),
            test_lmb(&graph, &[0, 2]),
            test_lmb(&graph, &[0, 1]),
            test_lmb(&graph, &[0, 4]),
        ]
        .into();

        let empty = BTreeSet::new();
        let selected = graph.select_amplitude_lmb_channel_indices(
            &lmbs,
            false,
            LmbChannelFallback::CurrentGraphBasis,
            &empty,
        );

        assert_eq!(
            selected.into_iter().collect_vec(),
            vec![LmbIndex::from(0), LmbIndex::from(1), LmbIndex::from(2)]
        );
    }

    #[test]
    fn amplitude_lmb_selector_covers_massive_os_soft_carrier_edges() {
        let mut graph = selector_test_graph();
        graph.loop_momentum_basis = test_lmb(&graph, &[0, 4]);
        // Edge 4 is massive; treating it as an OS soft-carrier edge adds the
        // channels exposing edge 4 alongside the massless ones.
        let lmbs: TiVec<LmbIndex, LoopMomentumBasis> = vec![
            test_lmb(&graph, &[0, 1]),
            test_lmb(&graph, &[0, 4]),
            test_lmb(&graph, &[2, 3]),
        ]
        .into();
        let os_carriers = BTreeSet::from([EdgeIndex::from(4)]);

        let selected = graph.select_amplitude_lmb_channel_indices(
            &lmbs,
            false,
            LmbChannelFallback::CurrentGraphBasis,
            &os_carriers,
        );

        assert_eq!(
            selected.into_iter().collect_vec(),
            vec![LmbIndex::from(0), LmbIndex::from(1), LmbIndex::from(2)]
        );
    }

    #[test]
    fn amplitude_lmb_selector_override_keeps_all_bases() {
        let graph = selector_test_graph();
        let lmbs: TiVec<LmbIndex, LoopMomentumBasis> = vec![
            test_lmb(&graph, &[0, 1]),
            test_lmb(&graph, &[2, 3]),
            test_lmb(&graph, &[0, 4]),
        ]
        .into();

        let empty = BTreeSet::new();
        let selected = graph.select_amplitude_lmb_channel_indices(
            &lmbs,
            true,
            LmbChannelFallback::CurrentGraphBasis,
            &empty,
        );

        assert_eq!(
            selected.into_iter().collect_vec(),
            vec![LmbIndex::from(0), LmbIndex::from(1), LmbIndex::from(2)]
        );
    }

    #[test]
    fn amplitude_lmb_selector_falls_back_when_no_massless_combination_exists() {
        let mut graph = selector_test_graph();
        graph.loop_momentum_basis = test_lmb(&graph, &[0, 4]);
        let lmbs: TiVec<LmbIndex, LoopMomentumBasis> =
            vec![test_lmb(&graph, &[1, 4]), test_lmb(&graph, &[0, 4])].into();

        let empty = BTreeSet::new();
        let selected_current = graph.select_amplitude_lmb_channel_indices(
            &lmbs,
            false,
            LmbChannelFallback::CurrentGraphBasis,
            &empty,
        );
        let selected_first = graph.select_amplitude_lmb_channel_indices(
            &lmbs,
            false,
            LmbChannelFallback::FirstBasis,
            &empty,
        );

        assert_eq!(
            selected_current.into_iter().collect_vec(),
            vec![LmbIndex::from(1)]
        );
        assert_eq!(
            selected_first.into_iter().collect_vec(),
            vec![LmbIndex::from(0)]
        );
    }

    #[test]
    fn threshold_pinch_classification_distinguishes_fixed_and_multiparticle_boundaries() {
        let graph = selector_test_graph();
        let model = crate::utils::load_generic_model("sm");

        assert_eq!(
            graph.classify_threshold_pinch(&model, &[EdgeIndex::from(0)], &[EdgeIndex::from(1)],),
            ThresholdPinchStatus::Always,
        );
        assert_eq!(
            graph.classify_threshold_pinch(
                &model,
                &[EdgeIndex::from(0), EdgeIndex::from(1)],
                &[EdgeIndex::from(2), EdgeIndex::from(3)],
            ),
            ThresholdPinchStatus::CanBecome,
        );
        assert_eq!(
            graph.classify_threshold_pinch(&model, &[EdgeIndex::from(0)], &[EdgeIndex::from(4)],),
            ThresholdPinchStatus::NotProven,
        );
    }

    fn count_occurrences(haystack: &[u8], needle: &[u8]) -> usize {
        haystack
            .windows(needle.len())
            .filter(|window| *window == needle)
            .count()
    }

    #[test]
    fn graphs_of_one_import_share_one_model_and_persist_only_its_identity() {
        test_initialise().unwrap();
        let model = crate::utils::load_generic_model("sm");
        let graphs = Graph::from_dot(
            stringify!(
                digraph tree_a {
                    num="spenso::g(spenso::dind(spenso::cof(3, hedge(1,1))), spenso::cof(3, hedge(2,1)))/3"
                    ext [style=invis]
                    ext -> v1:1 [particle="d" id=1];
                    ext -> v3:2 [particle="d~" id=2];
                    v1:3 -> ext [particle="a" id=3];
                    v2:4 -> ext [particle="a" id=4];
                    v3:0 -> ext [particle="a" id=0];
                    v1 -> v2 [particle="d" id=5];
                    v2 -> v3 [particle="d" id=6];
                }
                digraph tree_b {
                    num="spenso::g(spenso::dind(spenso::cof(3, hedge(1,1))), spenso::cof(3, hedge(2,1)))/3"
                    ext [style=invis]
                    ext -> v1:1 [particle="d" id=1];
                    ext -> v3:2 [particle="d~" id=2];
                    v1:3 -> ext [particle="a" id=3];
                    v2:4 -> ext [particle="a" id=4];
                    v3:0 -> ext [particle="a" id=0];
                    v1 -> v2 [particle="d" id=5];
                    v2 -> v3 [particle="d" id=6];
                }
            ),
            &model,
        )
        .unwrap();
        assert_eq!(graphs.len(), 2);

        let json = model.to_json().unwrap();
        let encoded = bincode::encode_to_vec(&graphs, bincode::config::standard()).unwrap();
        let model_copies = count_occurrences(&encoded, json.as_bytes());
        assert!(
            Arc::ptr_eq(&graphs[0].model, &graphs[1].model),
            "graphs of one import must share one model"
        );
        assert_eq!(model_copies, 0, "graphs must not persist the model itself");

        let mut symbolica_state = Vec::new();
        State::export(&mut symbolica_state).unwrap();
        let state_map = State::import(&mut Cursor::new(symbolica_state), None).unwrap();
        let session_model = Arc::new(model.clone());
        let (decoded, consumed): (Vec<Graph>, _) = bincode::decode_from_slice_with_context(
            &encoded,
            bincode::config::standard(),
            GammaLoopContextContainer {
                state_map: &state_map,
                model: &session_model,
            },
        )
        .unwrap();
        assert_eq!(consumed, encoded.len());
        assert!(
            decoded
                .iter()
                .all(|graph| Arc::ptr_eq(&graph.model, &session_model)),
            "decoded graphs must bind to the state's model"
        );

        let other_model = Arc::new(crate::utils::load_generic_model("scalars"));
        let decoded: Result<(Vec<Graph>, usize), _> = bincode::decode_from_slice_with_context(
            &encoded,
            bincode::config::standard(),
            GammaLoopContextContainer {
                state_map: &state_map,
                model: &other_model,
            },
        );
        let error = decoded
            .err()
            .expect("graphs must not bind to a structurally different model")
            .to_string();
        assert!(error.contains("tree_a"), "{error}");

        // The identity prefix is checked before any model-dependent field, so
        // a wrong model is reported even when the remaining bytes are invalid.
        let mut truncated = bincode::encode_to_vec(
            (&graphs[0].name, graphs[0].model.structure_fingerprint()),
            bincode::config::standard(),
        )
        .unwrap();
        assert!(encoded[..].windows(truncated.len()).any(|w| w == truncated));
        truncated.extend([0xff; 64]);
        let decoded: Result<(Graph, usize), _> = bincode::decode_from_slice_with_context(
            &truncated,
            bincode::config::standard(),
            GammaLoopContextContainer {
                state_map: &state_map,
                model: &other_model,
            },
        );
        let error = decoded
            .err()
            .expect("a wrong model must be rejected from the prefix")
            .to_string();
        assert!(error.contains("graph 'tree_a'"), "{error}");
        assert!(error.contains("saved for model structure"), "{error}");
        assert!(
            error.contains(&other_model.structure_fingerprint().to_string()),
            "{error}"
        );
    }
}
