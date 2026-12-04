use feynkit_graph::DOD;
use std::{
    collections::{BTreeMap, BTreeSet},
    ops::Deref,
    path::{Path, PathBuf},
    sync::Arc,
};

use crate::{
    cff::surface::SurfaceCache,
    graph::{
        FinalizedCut, FinalizedTopologyThresholdCandidate, GraphGroup, GroupId, LoopMomentumBasis,
        attribute_warnings::warn_about_unknown_attributes, edge::EdgeExtraData,
    },
    integrands::process::ParamBuilder,
    model::{Model, ParticleId, ParticleIdGammaLoopExt},
    momentum::sample::LoopIndex,
    numerator::{GlobalPrefactor, aind::Aind},
    processes::DotExportSettings,
    utils::GS,
    uv::UltravioletGraph,
};
use feynkit_graph::{
    DiagramEndpoint as FeynkitDiagramEndpoint, DiagramHalfEdge as FeynkitDiagramHalfEdge,
    FeynmanDiagram,
};
use idenso::{color::ColorSimplifySettings, tensor::SymbolicTensor};
use spenso::{
    shadowing::{IntoAtom, TensorCollectFilter, symbolica_utils::LogPrint},
    structure::{
        IndexedStructure,
        representation::{Minkowski, Representation},
        slot::{IsAbstractSlot, Slot},
    },
};

use color_eyre::{Result, Section};

use eyre::{Context, Ok, eyre};
use itertools::Itertools;
use linnet::{
    half_edge::{
        HedgeGraph, NodeIndex,
        involution::{EdgeData, EdgeIndex, Flow, Hedge, HedgePair},
        nodestore::NodeStorageVec,
        subgraph::{ModifySubSet, OrientedCut, SuBitGraph, SubSetOps},
        swap::Swap,
    },
    parser::{DotEdgeData, DotGraph, DotHedgeData, DotVertexData, GraphSet, HedgeParseError},
    permutation::Permutation,
};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::id::ConditionResult;
use tracing::instrument;
use tracing::{debug, warn};
use typed_index_collections::TiVec;

use super::{
    Autogen, Edge, Graph, HedgeData, LMBext, Vertex,
    edge::{EdgeMass, ParseEdge},
    global::ParseData,
    hedge_data::{NumIndices, NumeratorIndexSource, ParseHedgeData},
    vertex::ParseVertex,
};

/// Extract oriented particles from hedges, filtering out dummy edges
pub fn extract_oriented_particles_from_vertex_hedges<I, V>(
    graph: &HedgeGraph<ParseEdge, V, ParseHedgeData>,
    hedges: I,
    model: &Model,
) -> Vec<ParticleId>
where
    I: Iterator<Item = Hedge>,
{
    hedges
        .filter_map(|h| {
            let eid = graph[&h];
            if graph[eid].is_dummy {
                return None;
            }
            let particle = graph[eid].particle.particle()?;
            Some(if graph.flow(h) != Flow::Sink {
                particle.antiparticle(model)
            } else {
                particle
            })
        })
        .collect()
}

// Type aliases for cleaner code
type NumGraph = HedgeGraph<ParseEdge, ParseVertex, HedgeData>;
type UnderlyingGraph = HedgeGraph<Edge, Vertex, HedgeData>;

pub(crate) use feynkit_graph::NumeratorInterface;

pub mod string_utils;
pub use string_utils::{FromStripedStr, StripParse, ToQuoted};

#[derive(Clone, Debug)]
pub struct ParseGraph {
    pub global_data: ParseData,
    pub graph: HedgeGraph<ParseEdge, ParseVertex, ParseHedgeData>,
}

impl Deref for ParseGraph {
    type Target = HedgeGraph<ParseEdge, ParseVertex, ParseHedgeData>;

    fn deref(&self) -> &Self::Target {
        &self.graph
    }
}

impl ParseGraph {
    pub fn n_anticommutating_loops(&self, model: &Model) -> usize {
        let anticommutating: SuBitGraph = self
            .graph
            .from_filter(|a| a.particle.is_anticommutating(model));

        self.graph.cyclotomatic_number(&anticommutating)
    }
    pub fn n_external_anticommutating_loops(&mut self, model: &Model) -> Result<usize> {
        let internal = self.n_anticommutating_loops(model);
        self.graph
            .sew(
                |_, ae, _, be| {
                    if let (Some(a), Some(b)) = (ae.data.is_cut, be.data.is_cut) {
                        a == b
                    } else {
                        false
                    }
                },
                |af, ae, bf, be| match (af, bf) {
                    (Flow::Sink, Flow::Source) => (Flow::Sink, ae),
                    (Flow::Source, Flow::Sink) => (Flow::Source, be),
                    _ => panic!("Cannot sew hedges with flow {:?} and {:?}", af, bf),
                },
            )
            .map_err(|e| eyre::eyre!("Graph sewing failed: {:?}", e))?;

        Ok(self.n_anticommutating_loops(model) - internal)
    }

    pub fn debug_dot(&self, model: &Model) -> String {
        self.to_dot_graph(model).debug_dot()
    }
    /// Return the explicit UFO slot recorded for every half-edge.
    ///
    /// A finalized runtime artifact must retain the rule-leg assignment made
    /// by FeynKit. Inferring it from particles here would reintroduce a second
    /// physics-generation path and is therefore rejected.
    pub(crate) fn hedge_order(&self) -> Result<Vec<u8>> {
        (0..self.n_hedges())
            .map(|index| {
                self.graph[Hedge(index)].ufo_order.ok_or_else(|| {
                    eyre!(
                        "finalized runtime DOT graph '{}' is missing ufo_order for half-edge {index}",
                        self.global_data.name
                    )
                })
            })
            .collect()
    }

    /// Attach runtime metadata to the finalized half-edge storage. The retained
    /// tensor fragments are transferred directly when runtime values are built.
    fn from_feynkit_diagram(diagram: &FeynmanDiagram) -> Result<Self> {
        let underlying = diagram.underlying();
        let graph = underlying.map_data_ref_result(
            |_, _, vertex| {
                Ok(ParseVertex {
                    name: Some(vertex.name.clone()),

                    vertex_rule: vertex.interaction,
                    num: None,
                    num_interface: None,
                    dod: None,
                })
            },
            |_, edge_id, pair, data| {
                let mut edge =
                    ParseEdge::new(data.data.particle).with_label(format!("e{}", edge_id.0));
                edge.is_dummy = data.data.is_dummy;
                edge.lmb_id = diagram
                    .loop_momentum_basis()
                    .loop_edges
                    .iter()
                    .position(|candidate| candidate.0 == edge_id.0)
                    .map(LoopIndex);
                if let (HedgePair::Paired { sink, .. }, Some(_)) = (pair, &data.data.external) {
                    edge.is_cut = Some(sink);
                    edge.initial_state_connection = true;
                }
                Ok(EdgeData::new(edge, data.orientation))
            },
            |(hedge, _)| {
                let edge = &underlying[underlying[&hedge]];
                let slot = match underlying.flow(hedge) {
                    Flow::Source => edge.source_slot(),
                    Flow::Sink => edge.target_slot(),
                };
                Ok(ParseHedgeData {
                    ufo_order: Some(
                        u8::try_from(slot.0)
                            .map_err(|_| eyre!("finalized UFO slot {} exceeds u8", slot.0))?,
                    ),
                })
            },
        )?;
        Ok(Self {
            global_data: ParseData {
                name: diagram.name().to_owned(),
                overall_factor: diagram.overall_factor().clone(),
                ..Default::default()
            },
            graph,
        })
    }

    pub(crate) fn from_parsed(graph: DotGraph, model: &Model) -> Result<Self> {
        warn_about_unknown_attributes(&graph);
        if graph
            .global_data
            .statements
            .contains_key("canonical_cuts_required")
        {
            return Err(eyre!(
                "cross-section runtime DOT does not carry canonical physical cuts or topology-threshold candidates; import the canonical FeynmanDiagram DOT artifact through FeynKit instead"
            ));
        }
        let global_data = ParseData::parse(graph.global_data, model)?;
        let graph = graph
            .graph
            .map_data_ref_result(
                |_, _, v| Ok(v),
                ParseEdge::parse(model, &global_data),
                ParseHedgeData::parse(),
            )?
            .map_data_ref_result(
                ParseVertex::parse(model, &global_data),
                |_, _, _, e| Ok(e.map(Clone::clone)),
                |(_, h)| Ok(h.clone()),
            )?;

        Ok(Self { graph, global_data })
    }
}

/// Helper struct to hold initial data extracted from ParseGraph
struct InitialGraphData {
    overall_factor: Atom,
    global_prefactor: GlobalPrefactor,
    additional_params: Vec<Atom>,
    add_polarizations: bool,
    group_id: Option<GroupId>,
    is_group_master: bool,
    name: String,
    threshold_counterterms: Autogen<super::threshold_counterterms::ThresholdCountertermSpec>,
}

/// Result of processing cut edges
struct CutProcessingResult {
    lmb_ids: BTreeMap<LoopIndex, EdgeIndex>,
    xs_ext_id: BTreeMap<Hedge, (EdgeIndex, Hedge)>,
    initial_hedges: SuBitGraph,
    full_cut: SuBitGraph,
}

impl CutProcessingResult {
    fn permute(&mut self, graph: &mut NumGraph) -> Result<Permutation> {
        let (h_perm, edge_perm): (Vec<_>, Vec<_>) = self
            .xs_ext_id
            .iter()
            .enumerate()
            .map(|(target_pos, (_, (edge_idx, h_id)))| {
                ((h_id.0, target_pos), (edge_idx.0, target_pos))
            })
            .unzip();

        let per = Permutation::from_mappings(edge_perm, graph.n_edges()).unwrap();
        let perh = Permutation::from_mappings(h_perm, graph.n_hedges()).unwrap();

        debug!("Before: {}", graph.dot(&self.initial_hedges));
        <HedgeGraph<_, _, _> as Swap<Hedge>>::permute(graph, &perh);
        let trans = perh.transpositions();

        for (i, j) in trans.into_iter().rev() {
            self.full_cut.swap(Hedge(i), Hedge(j));
            // self.initial_hedges.swap(i, j);// initial hedges is already assuming permuted hedges
        }

        debug!("Before after: {}", graph.dot(&self.initial_hedges));
        <HedgeGraph<_, _, _> as Swap<EdgeIndex>>::permute(graph, &per);
        for edge in self.lmb_ids.values_mut() {
            *edge = EdgeIndex(per[edge.0]);
        }

        debug!(" after: {}", graph.dot(&self.initial_hedges));
        Ok(per)
    }
}

fn display_graph_source_path(path: &Path) -> PathBuf {
    if path.is_absolute() {
        return path.canonicalize().unwrap_or_else(|_| path.to_path_buf());
    }

    let joined = std::env::current_dir()
        .map(|cwd| cwd.join(path))
        .unwrap_or_else(|_| path.to_path_buf());
    joined.canonicalize().unwrap_or(joined)
}

impl Graph {
    /// Import canonical FeynKit diagrams, explicit runtime artifacts, or compact
    /// model DOT. Dispatch follows the declared format and payload structure;
    /// an invalid artifact is never retried under another interpretation.
    pub fn import_dot(input: &str, model: &Model) -> Result<Vec<Self>> {
        Self::import_dot_shared(input, &Arc::new(model.clone()))
    }

    /// [`Self::import_dot`] binding the graphs to an existing model handle, so
    /// that imports of several sources share one model.
    pub fn import_dot_shared(input: &str, model: &Arc<Model>) -> Result<Vec<Self>> {
        let set: GraphSet<
            DotEdgeData,
            DotVertexData,
            DotHedgeData,
            linnet::parser::GlobalData,
            NodeStorageVec<DotVertexData>,
        > = GraphSet::from_string(input).map_err(|error| eyre!("DOT parsing error: {error}"))?;
        set.set
            .into_iter()
            .zip(set.global_data)
            .map(|(graph, global_data)| {
                let parsed = DotGraph { graph, global_data };
                let attributes = &parsed.global_data.statements;
                if attributes.contains_key("model_fingerprint") {
                    let metadata = ParseData::parse(parsed.global_data.clone(), model)?;
                    let diagram =
                        FeynmanDiagram::from_dot(Arc::clone(model), &parsed.debug_dot())?;
                    let mut graph =
                        Self::from_feynkit(&diagram, metadata.group_id, metadata.is_group_master)?;
                    graph.apply_import_metadata(
                        metadata,
                        parsed
                            .iter_edges()
                            .map(|(_, edge, data)| (edge, data.data.statements.clone())),
                        model,
                    )?;
                    for (node, _, vertex) in parsed.iter_nodes() {
                        if let Some(dod) = vertex.statements.get("dod") {
                            graph.underlying[node].dod = Autogen::explicit(dod.strip_parse()?);
                        }
                    }
                    if parsed.iter_nodes().any(|(_, _, vertex)| vertex.statements.contains_key("num_interface"))
                        || parsed.iter_edges().any(|(_, _, edge)| edge.data.statements.contains_key("num_interface"))
                    {
                        graph.validate_full_numerator_tensor_network()?;
                    }
                    return Ok(graph);
                }
                let explicit_runtime = attributes.contains_key("gammaloop_runtime")
                    || attributes.contains_key("canonical_cuts_required")
                    || (attributes.contains_key("projector")
                        && parsed
                            .iter_nodes()
                            .all(|(_, _, node)| node.statements.contains_key("num"))
                        && parsed
                            .iter_edges()
                            .all(|(_, _, edge)| edge.data.statements.contains_key("num"))
                        && parsed.iter_hedges().all(|(_, hedge)| {
                            hedge
                                .statement
                                .as_ref()
                                .is_some_and(|value| value.contains("ufo_order"))
                        }));
                if explicit_runtime {
                    Self::from_parsed(ParseGraph::from_parsed(parsed, model)?, model)
                } else {
                    if parsed.iter_nodes().any(|(_, _, vertex)| vertex.statements.contains_key("num_interface"))
                        || parsed.iter_edges().any(|(_, _, edge)| edge.data.statements.contains_key("num_interface"))
                    {
                        return Err(eyre!("num_interface requires a finalized runtime or canonical FeynKit artifact"));
                    }
                    Self::from_compact_model_dot(parsed, model)
                }
            })
            .collect()
    }

    /// Instantiate the missing model rules in the canonical source frame, then
    /// transport GammaLoop metadata through finalization's recorded map.
    /// Compact GammaLoop expressions use zero-based local half-edge indices;
    /// the native UFO frame uses one-based local indices. Annotated canonical
    /// diagrams and finalized runtime literals bypass this source conversion.
    pub fn from_compact_model_dot(mut parsed: DotGraph, model: &Arc<Model>) -> Result<Self> {
        use feynkit_generator::FeynmanDiagramRulesExt;
        let n_edges = parsed.graph.n_edges();
        let name = parsed.global_data.name.clone();
        let (_, local_names) = ParseData::parse_parameters(&parsed.global_data, model)?;
        let local_scalars = local_names.iter().map(String::as_str).collect::<Vec<_>>();
        let mut edge_locals = Vec::with_capacity(local_scalars.len() + 3);
        edge_locals.extend_from_slice(&local_scalars);
        edge_locals.extend(["eid", "source", "sink"]);
        let normalize = |value: &mut String| -> Result<()> {
            // Parse in the established GammaLoop namespace before handing the
            // canonical expression to FeynKit. Only represented half-edge
            // indices change chart; momentum and other owner tags stay literal.
            let atom = string_utils::parse_expression_in_scope(value, model, &local_scalars)?;
            Self::validate_spatial_momentum_expressions(&[&atom], n_edges, &name)?;
            let atom = Aind::native_hedge_slots(&atom)?;
            *value = atom.to_canonical_string();
            Ok(())
        };
        for key in ["num", "projector", "overall_factor"] {
            if let Some(value) = parsed.global_data.statements.get_mut(key) {
                normalize(value)?;
            }
        }
        for key in [
            "num_interface",
            "numerator_prefactor_interface",
            "projector_interface",
        ] {
            if let Some(value) = parsed.global_data.statements.get_mut(key) {
                let interface = NumeratorInterface::parse_in_scope(
                    value,
                    "gammalooprs",
                    Some(model),
                    &local_scalars,
                )?;
                let ports = interface
                    .0
                    .into_iter()
                    .map(|port| Aind::native_hedge_slots(&port))
                    .collect::<Result<Vec<_>, _>>()?;
                *value = NumeratorInterface(ports).to_json();
            }
        }
        parsed.graph = parsed.graph.map_data_ref_result(
            |_, _, vertex| {
                let mut vertex = vertex.clone();
                if let Some(value) = vertex.statements.get_mut("num") {
                    normalize(value)?;
                }
                Ok(vertex)
            },
            |_, edge_id, pair, edge| {
                let mut edge = edge.map(Clone::clone);
                if let Some(value) = edge.data.statements.get_mut("num") {
                    let atom = string_utils::parse_expression_in_scope(value, model, &edge_locals)?;
                    let atom = ParseEdge::localize_ainds(atom, edge_id, pair);
                    Self::validate_spatial_momentum_expressions(&[&atom], n_edges, &name)?;
                    let atom = Aind::native_hedge_slots(&atom)?;
                    *value = atom.to_canonical_string();
                }
                Ok(edge)
            },
            |(_, hedge)| Ok(hedge.clone()),
        )?;
        let mut metadata = ParseData::parse(parsed.global_data.clone(), model)?;
        let vertex_overrides = parsed
            .iter_nodes()
            .filter_map(|(node, _, data)| data.statements.contains_key("num").then_some(node.0))
            .collect::<Vec<_>>();
        let edge_metadata = parsed
            .iter_edges()
            .map(|(_, edge, data)| (edge.0, data.data.statements.clone()))
            .collect::<Vec<_>>();
        let (diagram, source_map) = FeynmanDiagram::from_compact_dot(Arc::clone(model), parsed)?;
        // These expressions were already transported by the canonical
        // finalizer; preserve their actual tensor indices and momentum signs.
        let vertices = vertex_overrides
            .into_iter()
            .map(|source| {
                let target =
                    source_map.vertices()[source].expect("physical source vertex survives");
                (
                    target,
                    diagram
                        .vertex(target)
                        .expect("mapped vertex")
                        .numerator
                        .clone(),
                )
            })
            .collect::<Vec<_>>();
        let edges = edge_metadata
            .iter()
            .filter(|(_, attributes)| attributes.contains_key("num"))
            .map(|(source, _)| {
                let target = source_map.edges()[*source];
                (
                    target,
                    diagram.underlying()[EdgeIndex(target.0)].numerator.clone(),
                )
            })
            .collect::<Vec<_>>();
        let mut completed = diagram
            .apply_feynman_rules()?
            .with_numerator_fragments(vertices, edges)?;
        if metadata.projectors.is_none() {
            completed = completed
                .clone()
                .with_projector(completed.external_state_projector()?);
        }
        if let Some(thresholds) = &mut metadata.threshold_counterterms {
            thresholds.remap_edges(
                &source_map
                    .edges()
                    .iter()
                    .map(|edge| edge.0)
                    .collect::<Vec<_>>(),
            )?;
        }
        let mut result =
            Self::from_feynkit(&completed, metadata.group_id, metadata.is_group_master)?;
        result.apply_import_metadata(
            metadata,
            edge_metadata
                .into_iter()
                .map(|(source, attributes)| (EdgeIndex(source_map.edges()[source].0), attributes)),
            model,
        )?;
        result.threshold_counterterms.validate_for_graph(&result)?;
        Ok(result)
    }

    fn apply_import_metadata(
        &mut self,
        metadata: ParseData,
        edge_metadata: impl IntoIterator<Item = (EdgeIndex, BTreeMap<String, String>)>,
        model: &Model,
    ) -> Result<()> {
        let local_names = metadata.local_scalar_names();
        let local_scalars = local_names.iter().map(String::as_str).collect::<Vec<_>>();
        self.group_id = metadata.group_id;
        self.is_group_master = metadata.is_group_master;
        self.threshold_counterterms =
            Autogen::from_option_or_generate(metadata.threshold_counterterms, Default::default);
        let mut overridden_masses = Vec::new();
        for (target, attributes) in edge_metadata {
            let edge = &mut self.underlying[target];
            if let Some(name) = attributes.get("name") {
                edge.name = Autogen::explicit(name.clone());
            }
            if let Some(dod) = attributes.get("dod") {
                edge.dod = Autogen::explicit(dod.strip_parse()?);
            }
            if let Some(mass) = attributes.get("mass") {
                let mass = string_utils::parse_expression_in_scope(mass, model, &local_scalars)?;
                edge.particle = edge.particle.clone().override_mass(Some(mass.clone()));
                overridden_masses.push((target, mass));
            }
            if let Some(power) = attributes.get("momtrop_edge_power") {
                edge.extra_data.momtrop_edge_power = Some(string_utils::parse_expression_in_scope(
                    power,
                    model,
                    &local_scalars,
                )?);
            }
            if let Some(power) = attributes.get("vakint_edge_power") {
                edge.extra_data.vakint_edge_power = Some(power.trim().parse()?);
            }
        }
        // Energy definitions depend on the completed edge masses. Build them
        // after applying overrides, then compile the mass evaluators against
        // that same parameter layout (including graph-local parameters).
        self.param_builder =
            ParamBuilder::new(self, model, &self.loop_momentum_basis, metadata.parameters)?;
        for (target, mass) in overridden_masses {
            self.underlying[target].mass = EdgeMass::from_atom(mass, model, &self.param_builder)?;
        }
        self.threshold_counterterms.validate_for_graph(self)
    }

    pub fn dot_serialize(&self, settings: &DotExportSettings) -> String {
        let mut out = String::new();
        self.dot_serialize_fmt(&mut out, settings).unwrap();
        out
    }

    pub(crate) fn dot_serialize_io(
        &self,
        writer: &mut impl std::io::Write,
        settings: &DotExportSettings,
    ) -> Result<(), std::io::Error> {
        let g = self
            .to_dot_graph_with_settings(settings)
            .map_err(std::io::Error::other)?;
        g.write_io(writer)
    }

    #[allow(dead_code)]
    pub(crate) fn dot_split_serialize_io(
        &self,
        writer: &mut impl std::io::Write,
    ) -> Result<(), std::io::Error> {
        let g = self.to_split_dotgraph();
        g.write_io(writer)
    }

    pub fn dot_serialize_fmt(
        &self,
        writer: &mut impl std::fmt::Write,
        settings: &DotExportSettings,
    ) -> Result<(), std::fmt::Error> {
        let g = self
            .to_dot_graph_with_settings(settings)
            .map_err(|_| std::fmt::Error)?;
        g.write_fmt(writer)
    }

    pub(crate) fn from_parsed_with_validation(
        graph: ParseGraph,
        model: &Arc<Model>,
    ) -> Result<Self> {
        let res = Self::from_parsed(graph, model)?;
        res.validate_full_numerator_tensor_network()
            .with_context(|| {
                format!(
                    "Failed to validate full numerator tensor network for graph {}",
                    res.name
                )
            })?;
        Ok(res)
    }

    /// Enrich a finalized FeynKit diagram with GammaLoop runtime caches.
    ///
    /// This is deliberately a mechanical downward conversion: it copies the
    /// canonical topology, symbolic fragments, factors, projector, and routing.
    /// It never canonicalizes again, resolves a vertex rule, generates a
    /// numerator, or chooses a second loop-momentum basis.
    /// Transfer finalized tensor fragments and global factors directly. The
    /// metadata map preserves the native frame without exporting or re-admitting
    /// its already checked numerator values.
    pub(crate) fn from_feynkit(
        diagram: &FeynmanDiagram,
        group_id: Option<GroupId>,
        is_group_master: bool,
    ) -> Result<Self> {
        diagram.validate().with_context(|| {
            format!(
                "FeynKit diagram '{}' is not finalized consistently",
                diagram.name()
            )
        })?;

        let model = diagram.model();
        let mut parsed = ParseGraph::from_feynkit_diagram(diagram)?;
        parsed.global_data.group_id = group_id;
        parsed.global_data.is_group_master = is_group_master;
        let (mut initial_data, graph) =
            Self::extract_initial_data(&parsed, model, NumeratorIndexSource::Feynkit)?;
        initial_data.global_prefactor = GlobalPrefactor {
            num: diagram.numerator_prefactor().clone().try_into_indexed()?,
            projector: diagram.projector().clone().try_into_indexed()?,
        };
        initial_data.add_polarizations = false;

        let filter = |half_edges: &[FeynkitDiagramHalfEdge]| -> Result<SuBitGraph> {
            let mut filter: SuBitGraph = graph.empty_subgraph();
            for half_edge in half_edges {
                let pair = diagram.underlying()[&EdgeIndex(half_edge.edge.0)].1;
                let flow = match half_edge.endpoint {
                    FeynkitDiagramEndpoint::Source => Flow::Source,
                    FeynkitDiagramEndpoint::Target => Flow::Sink,
                };
                let hedge = match pair {
                    HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                        if flow == Flow::Source {
                            source
                        } else {
                            sink
                        }
                    }
                    HedgePair::Unpaired {
                        hedge,
                        flow: attached,
                    } if attached == flow => hedge,
                    _ => {
                        return Err(eyre!(
                            "finalized selection refers to absent endpoint {half_edge:?}"
                        ));
                    }
                };
                filter.add(hedge);
            }
            Ok(filter)
        };
        let mut initial_hedges: SuBitGraph = graph.empty_subgraph();
        for (pair, _, edge) in diagram.underlying().iter_edges() {
            if edge.data.external.is_some()
                && let HedgePair::Paired { sink, .. } = pair
            {
                initial_hedges.add(sink);
            }
        }
        let initial_state_cut = OrientedCut::from_underlying_strict(initial_hedges, &graph)?;
        let finalized_cuts = diagram
            .cuts()
            .iter()
            .map(|cut| {
                Ok(FinalizedCut {
                    cut: OrientedCut::from_underlying_strict(filter(&cut.cut)?, &graph)?,
                    left: filter(&cut.left.half_edges)?,
                    right: filter(&cut.right.half_edges)?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let finalized_topology_threshold_candidates = diagram
            .topology_threshold_candidates()
            .iter()
            .map(|candidate| {
                Ok(FinalizedTopologyThresholdCandidate {
                    cut: OrientedCut::from_underlying_strict(filter(&candidate.cut)?, &graph)?,
                    left: filter(&candidate.left)?,
                    right: filter(&candidate.right)?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let loop_momentum_basis: LoopMomentumBasis = diagram
            .loop_momentum_basis()
            .to_routing(diagram.underlying())
            .into();
        let global_prefactor = initial_data.global_prefactor;
        let polarizations = global_prefactor.polarizations()?;
        let param_builder = ParamBuilder::new(
            &(&polarizations, &graph),
            model,
            &loop_momentum_basis,
            initial_data.additional_params.clone(),
        )?;

        let underlying = Self::build_underlying_graph(
            graph,
            model,
            &param_builder,
            &initial_data.name,
            |vertex, _| {
                Ok(diagram.underlying()[vertex]
                    .numerator
                    .clone()
                    .try_into_indexed()?)
            },
            |edge, _| {
                Ok(diagram.underlying()[edge]
                    .numerator
                    .clone()
                    .try_into_indexed()?)
            },
        )
        .with_context(|| {
            format!(
                "failed to build GammaLoop runtime storage for finalized FeynKit diagram {}",
                initial_data.name
            )
        })?;

        let mut full_without_initials = underlying.full_filter();
        full_without_initials.subtract_with(&initial_state_cut.left);
        let mut tree_edges = underlying.bridges_of(&full_without_initials);
        tree_edges.union_with(&initial_state_cut.left);
        let mut result = Graph {
            model: diagram.model_arc(),
            overall_factor: initial_data.overall_factor,
            polarizations,
            global_prefactor,
            tree_edges,
            name: initial_data.name,
            loop_momentum_basis,
            initial_state_cut,
            underlying,
            surface_cache: SurfaceCache::default(),
            group_id: initial_data.group_id,
            is_group_master: initial_data.is_group_master,
            param_builder,
            finalized_cuts,
            finalized_topology_threshold_candidates,
            finalized_spectator_cuts: diagram.spectator_cuts().to_vec(),
            threshold_counterterms: initial_data.threshold_counterterms,
        };
        // FeynKit orders a basis's externals by edge id; GammaLoop indexes
        // external momenta, helicities and polarizations by external half-edge
        // order. Reorder the basis (columns and signatures together) before any
        // runtime consumer reads `ext_edges`.
        let mut loop_momentum_basis = result.loop_momentum_basis.clone();
        result.canonicalize_lmb_external_order(&mut loop_momentum_basis);
        result.loop_momentum_basis = loop_momentum_basis;
        result.param_builder = ParamBuilder::new(
            &result,
            model,
            &result.loop_momentum_basis,
            initial_data.additional_params,
        )?;
        let runtime = result.numerator(&result.full_filter(), &result.empty_subgraph())?;
        let runtime = runtime.state.expr;
        // Diagram validation already certified the stored numerator against its
        // fragments, which FeynKit scopes under the same private-index owners as
        // the runtime numerator.
        let source = diagram.numerator().clone().try_into_indexed()?;
        if !runtime.same_value(&source) {
            // Keep graph numerators factorized, including at this validation
            // boundary. Only an exact coefficient proof certifies a rewrite.
            if runtime.coefficients_equal(&source, TensorCollectFilter::<0>::Tensors)?
                != ConditionResult::True
            {
                return Err(eyre!(
                    "GammaLoop runtime conversion of FeynKit diagram '{}' could not certify its finalized numerator",
                    diagram.name()
                ));
            }
        }
        result.validate_spatial_momentum_convention()?;
        result.validate_external_order()?;
        Ok(result)
    }

    #[instrument(skip_all, fields(graph= %graph.debug_dot(model),name = %graph.global_data.name.as_str()))]
    pub(crate) fn from_parsed(graph: ParseGraph, model: &Arc<Model>) -> Result<Self> {
        if graph.global_data.projectors.is_none() {
            return Err(eyre!(
                "finalized DOT graph '{}' must provide an explicit projector (use `1` when no projector is required)",
                graph.global_data.name
            ));
        }
        for (vertex, _, data) in graph.graph.iter_nodes() {
            if data.num.is_none() {
                return Err(eyre!(
                    "finalized DOT graph '{}' is missing the numerator for vertex {vertex}",
                    graph.global_data.name
                ));
            }
        }
        for (_, edge, data) in graph.graph.iter_edges() {
            if data.data.num.is_none() {
                return Err(eyre!(
                    "finalized DOT graph '{}' is missing the numerator for edge {edge}",
                    graph.global_data.name
                ));
            }
            if data.data.is_cut.is_some() && !data.data.initial_state_connection {
                return Err(eyre!(
                    "finalized runtime DOT graph '{}' contains cross-section sewing metadata but no canonical physical cuts; import the canonical FeynmanDiagram DOT artifact through FeynKit instead",
                    graph.global_data.name
                ));
            }
        }

        let (mut initial_data, mut graph) =
            Self::extract_initial_data(&graph, model, NumeratorIndexSource::Literal)?;

        // Sew the graph based on cut edges
        graph
            .sew(
                |_, ae, _, be| {
                    if let (Some(a), Some(b)) = (ae.data.is_cut, be.data.is_cut) {
                        a == b
                    } else {
                        false
                    }
                },
                |af, ae, bf, be| match (af, bf) {
                    (Flow::Sink, Flow::Source) => (Flow::Sink, ae),
                    (Flow::Source, Flow::Sink) => (Flow::Source, be),
                    _ => panic!("Cannot sew hedges with flow {:?} and {:?}", af, bf),
                },
            )
            .map_err(|e| eyre::eyre!("Graph sewing failed: {:?}", e))?;

        let mut cut_result = Self::process_cut_edges(&graph)?;

        let edge_permutation = cut_result.permute(&mut graph)?;
        initial_data
            .threshold_counterterms
            .remap_edges(edge_permutation.map())?;

        let initial_state_cut =
            OrientedCut::from_underlying_strict(cut_result.initial_hedges, &graph)?;

        debug!("Initial state cut: {}", graph.dot(&initial_state_cut.left));
        debug_assert!(!initial_data.add_polarizations);
        let global_prefactor = initial_data.global_prefactor;
        let polarizations = global_prefactor.polarizations()?;
        let loop_momentum_basis = Self::materialize_explicit_loop_momentum_basis(
            &graph,
            &cut_result.full_cut,
            &cut_result.lmb_ids,
            &cut_result.xs_ext_id,
        )
        .with_context(|| format!("Failed to build lmb for graph {}", initial_data.name))?;
        let param_builder = ParamBuilder::new(
            &(&polarizations, &graph),
            model,
            &loop_momentum_basis,
            initial_data.additional_params.clone(),
        )?;

        let underlying = Self::build_underlying_graph(
            graph,
            model,
            &param_builder,
            &initial_data.name,
            |vertex, data| {
                let expression = data.num.clone().ok_or_else(|| {
                    eyre!("finalized graph is missing the numerator for vertex {vertex}")
                })?;
                Ok(
                    NumeratorInterface::admit(expression, data.num_interface.clone())?
                        .try_into_indexed()?,
                )
            },
            |edge, data| {
                let expression = data.num.clone().ok_or_else(|| {
                    eyre!("finalized graph is missing the numerator for edge {edge}")
                })?;
                Ok(
                    NumeratorInterface::admit(expression, data.num_interface.clone())?
                        .try_into_indexed()?,
                )
            },
        )
        .with_context(|| format!("Failed to build underlying graph {}", initial_data.name))?;

        let mut full_without_initials = underlying.full_filter();
        full_without_initials.subtract_with(&initial_state_cut.left);
        let mut tree_edges = underlying.bridges_of(&full_without_initials);
        tree_edges.union_with(&initial_state_cut.left);

        let mut g = Graph {
            model: Arc::clone(model),
            overall_factor: initial_data.overall_factor,
            polarizations,
            global_prefactor,
            tree_edges,
            name: initial_data.name,
            loop_momentum_basis,
            initial_state_cut,
            underlying,
            surface_cache: SurfaceCache::default(),
            group_id: initial_data.group_id,
            is_group_master: initial_data.is_group_master,
            param_builder,
            finalized_cuts: Vec::new(),
            finalized_topology_threshold_candidates: Vec::new(),
            finalized_spectator_cuts: Vec::new(),
            threshold_counterterms: initial_data.threshold_counterterms,
        };

        g.threshold_counterterms.validate_for_graph(&g)?;

        let external_momentum_edge_order = g.external_momentum_edge_order();
        g.loop_momentum_basis
            .canonicalize_external_order(&external_momentum_edge_order);

        let updated_param_builder_with_lmb = ParamBuilder::new(
            &g,
            model,
            &g.loop_momentum_basis,
            initial_data.additional_params,
        )?;

        debug!(
            "Updated param builder with LMB: {}\n{}",
            g.loop_momentum_basis,
            updated_param_builder_with_lmb.table(),
        );

        g.param_builder = updated_param_builder_with_lmb;

        debug!("{}", g.debug_dot());

        g.validate_spatial_momentum_convention().with_context(|| {
            format!(
                "Failed to validate the spatial-momentum convention for graph {}",
                g.name
            )
        })?;

        g.validate_external_order()?;
        Ok(g)
    }

    fn validate_spatial_momentum_convention(&self) -> Result<()> {
        let factor =
            feynkit_graph::expressions::evaluate_overall_factor(self.overall_factor.as_view());
        if factor.is_zero() {
            return Ok(());
        }
        let full_num = self
            .numerator(&self.full_filter(), &self.empty_subgraph())?
            .state
            .expr
            .multiply(self.global_prefactor.scoped_product()?)?;
        if full_num.is_zero() {
            return Ok(());
        }
        // Keep the established tensor carrier while validating the remaining
        // scalar source factor before its admission. Both passes borrow payloads;
        // Q3 diagnostics retain priority across all factors without a raw mirror.
        Self::validate_spatial_momentum_expressions(
            &[full_num.expression(), &factor],
            self.underlying.n_edges(),
            &self.name,
        )
    }

    fn validate_spatial_momentum_expressions(
        expressions: &[&Atom],
        n_edges: usize,
        name: &str,
    ) -> Result<()> {
        let mut invalid_q3 = None;
        for expression in expressions {
            expression.visitor(&mut |view| {
                if invalid_q3.is_none()
                    && let AtomView::Fun(q3) = view
                    && q3.get_symbol() == GS.emr_vec
                {
                    let arguments = q3.iter().collect::<Vec<_>>();
                    let invalid_reason = match arguments.as_slice() {
                        [edge, structure] => {
                            let edge_id = i64::try_from(*edge)
                                .ok()
                                .and_then(|edge| usize::try_from(edge).ok());
                            let is_represented = matches!(structure, AtomView::Fun(rep)
                                if rep.get_nargs() == 1)
                                && Representation::<Minkowski>::try_from(*structure)
                                    .ok()
                                    .and_then(|rep| usize::try_from(rep).ok())
                                    == Some(4);
                            let is_indexed = matches!(structure, AtomView::Fun(rep)
                                if rep.get_nargs() == 2)
                                && Slot::<Minkowski, Aind>::try_from(*structure)
                                    .ok()
                                    .and_then(|slot| usize::try_from(slot.rep()).ok())
                                    == Some(4);

                            if edge_id.is_none() {
                                Some(format!(
                                    "found non-canonical edge argument {}",
                                    edge.log_print(None)
                                ))
                            } else if edge_id.is_some_and(|edge| edge >= n_edges) {
                                Some(format!(
                                    "found edge ID {} outside the valid range 0..{}",
                                    edge.log_print(None),
                                    n_edges,
                                ))
                            } else {
                                (!is_represented && !is_indexed).then(|| {
                                    format!(
                                        "found non-canonical second argument {}",
                                        structure.log_print(None)
                                    )
                                })
                            }
                        }
                        _ => Some(format!("found arity {}", arguments.len())),
                    };
                    if let Some(reason) = invalid_reason {
                        invalid_q3 = Some((reason, view.into_atom()));
                    }
                }
                true
            });
        }
        if let Some((reason, q3)) = invalid_q3 {
            return Err(eyre!(
                "Spatial momentum Q3 in graph '{}' must have exactly two arguments, beginning with a non-negative edge ID: Q3(edge,mink(4)) for a represented vector or Q3(edge,mink(4,index)) for an indexed tensor-network image; explicit components are stored as Q(edge,cind(i)); {reason} in {}",
                name,
                q3.log_print(None),
            ));
        }

        let mut invalid_q = None;
        for expression in expressions {
            expression.visitor(&mut |view| {
                if invalid_q.is_none()
                    && let AtomView::Fun(q) = view
                    && q.get_symbol() == GS.emr_mom
                {
                    let Some(edge) = q.iter().next() else {
                        invalid_q = Some(("found no edge argument".to_owned(), view.into_atom()));
                        return true;
                    };
                    let edge_id = i64::try_from(edge)
                        .ok()
                        .and_then(|edge| usize::try_from(edge).ok());
                    let invalid_reason = if edge_id.is_none() {
                        Some(format!(
                            "found non-canonical edge argument {}",
                            edge.log_print(None)
                        ))
                    } else {
                        edge_id.filter(|edge| *edge >= n_edges).map(|_| {
                            format!(
                                "found edge ID {} outside the valid range 0..{}",
                                edge.log_print(None),
                                n_edges,
                            )
                        })
                    };
                    if let Some(reason) = invalid_reason {
                        invalid_q = Some((reason, view.into_atom()));
                    }
                }
                true
            });
        }
        if let Some((reason, q)) = invalid_q {
            return Err(eyre!(
                "Momentum Q in graph '{}' must begin with a valid non-negative graph-edge ID; {reason} in {}",
                name,
                q.log_print(None),
            ));
        }

        Ok(())
    }

    pub(crate) fn validate_full_numerator_tensor_network(&self) -> Result<()> {
        self.validate_spatial_momentum_convention()?;
        let numerator = self
            .numerator(&self.full_filter(), &self.empty_subgraph())?
            .state
            .expr;
        let prefactor = self.global_numerator()?;
        let full_num = numerator.multiply(prefactor)?;
        let color_simplified = full_num
            .simplify_algebra(&idenso::tensor::AlgebraSettings {
                color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
                ..Default::default()
            })?
            .contract(idenso::tensor::ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })?;
        if !full_num.is_zero() && color_simplified.expression().is_zero() {
            warn!(
                "Full numerator for graph '{}' becomes zero after color algebra. The graph/projector color structure likely annihilates the amplitude.",
                self.name
            );
        }
        let dangling = full_num.structure().logical_slots();
        if !dangling.is_empty() {
            return Err(eyre!(
                "Full numerator still has dangling tensor indices: \n{}",
                dangling.iter().map(|slot| format!("{slot:?}")).join(",\n")
            ));
        }

        Ok(())
    }

    fn extract_initial_data(
        parse_graph: &ParseGraph,
        model: &Model,
        source: NumeratorIndexSource,
    ) -> Result<(InitialGraphData, NumGraph)> {
        let hedge_order = parse_graph.hedge_order()?;
        let global_data = &parse_graph.global_data;
        Self::validate_spatial_momentum_expressions(
            &[&global_data.num],
            parse_graph.graph.n_edges(),
            &global_data.name,
        )?;
        if let Some(projector) = &global_data.projectors {
            Self::validate_spatial_momentum_expressions(
                &[projector],
                parse_graph.graph.n_edges(),
                &global_data.name,
            )?;
        }

        let initial_data = InitialGraphData {
            additional_params: global_data.parameters.clone(),
            overall_factor: global_data.overall_factor.clone(),
            global_prefactor: GlobalPrefactor {
                num: NumeratorInterface::admit(
                    global_data.num.clone(),
                    global_data.num_interface.clone(),
                )?
                .try_into_indexed()?,
                projector: NumeratorInterface::admit(
                    global_data.projectors.clone().unwrap_or(Atom::one()),
                    global_data.projector_interface.clone(),
                )?
                .try_into_indexed()?,
            },
            add_polarizations: global_data.projectors.is_none(),
            group_id: global_data.group_id,
            is_group_master: global_data.is_group_master,
            name: global_data.name.clone(),
            threshold_counterterms: Autogen::from_option_or_generate(
                global_data.threshold_counterterms.clone(),
                Default::default,
            ),
        };

        let mut indices = NumIndices::parse(parse_graph, model, source);
        let num_graph = parse_graph.graph.map_data_ref_result(
            |_, _, v| Ok(v.clone()),
            |_, _, _, e| Ok(e.map(|e| e.clone())),
            |(h, hd)| {
                Ok(HedgeData {
                    num_indices: indices(h, hd)?,
                    ufo_order: Autogen::explicit(hedge_order[h.0]),
                })
            },
        )?;

        Ok((initial_data, num_graph))
    }

    fn process_cut_edges(graph: &NumGraph) -> Result<CutProcessingResult> {
        let mut lmb_ids: BTreeMap<LoopIndex, EdgeIndex> = BTreeMap::new();
        let mut xs_ext_id: BTreeMap<Hedge, (EdgeIndex, Hedge)> = BTreeMap::new();
        let mut full_cut: SuBitGraph = graph.full_filter();

        for (p, eid, e) in graph.iter_edges() {
            let HedgePair::Paired { sink, .. } = p else {
                if e.data.is_cut.is_some() {
                    //As we have already sewn the graph, all cut edges must be paired, failure to do so would indicate a bug
                    return Err(eyre!("Cut edge must be paired"));
                } else {
                    continue;
                }
            };

            if let Some(lmb_id) = e.data.lmb_id {
                if let Some(old_value) = lmb_ids.insert(lmb_id, eid) {
                    return Err(eyre!(
                        "lmb_id {lmb_id:?} already exists with value {old_value:?}",
                    ));
                }
                debug!("Cutting {eid} for lmb_id{lmb_id}");
                full_cut.sub(p);
            } else if let Some(h) = e.data.is_cut {
                if let Some(old_value) = xs_ext_id.insert(h, (eid, sink)) {
                    return Err(eyre!("h {h:?} already exists with value {old_value:?}",));
                }
                full_cut.sub(p);
            }
        }

        // debug!("Graph now:{}", graph.dot(full_cut));

        let mut initial_hedges: SuBitGraph = graph.empty_subgraph();
        for (target_pos, _) in xs_ext_id.iter().enumerate() {
            initial_hedges.add(Hedge(target_pos));
        }

        Ok(CutProcessingResult {
            full_cut,
            lmb_ids,
            xs_ext_id,
            initial_hedges,
        })
    }

    fn build_underlying_graph(
        graph: NumGraph,
        model: &Model,
        param_builder: &ParamBuilder,
        name: &str,
        mut vertex_numerator: impl FnMut(
            NodeIndex,
            &ParseVertex,
        ) -> Result<SymbolicTensor<IndexedStructure>>,
        mut edge_numerator: impl FnMut(
            EdgeIndex,
            &ParseEdge,
        ) -> Result<SymbolicTensor<IndexedStructure>>,
    ) -> Result<UnderlyingGraph> {
        // Diagnose malformed momentum syntax while these are still source
        // expressions. Tensor admission is the following, distinct boundary;
        // its rank error must not obscure the established graph convention.
        for expression in graph
            .iter_nodes()
            .filter_map(|(_, _, vertex)| vertex.num.as_ref())
            .chain(
                graph
                    .iter_edges()
                    .filter_map(|(_, _, edge)| edge.data.num.as_ref()),
            )
        {
            Self::validate_spatial_momentum_expressions(&[expression], graph.n_edges(), name)?;
        }
        let intermediate: UnderlyingGraph = graph.map_result(
            |_, i, v| {
                let numerator = vertex_numerator(i, &v)?;
                let dod = match v.dod {
                    Some(dod) => Autogen::explicit(dod),
                    None => Autogen::generated(numerator.expression().all_dod(GS.emr_mom)?),
                };
                let num = Autogen::explicit(numerator);

                Ok(Vertex {
                    name: Autogen::from_option_or_generate(v.name, || i.to_string()),
                    num,
                    dod,
                    vertex_rule: v.vertex_rule,
                })
            },
            |_, _, _, eid, ed| {
                let e = ed.data;
                if e.particle.is_fermion(model)
                    && !e.particle.is_self_antiparticle(model)
                    && e.particle.orientation(model) != ed.orientation
                {
                    return Err(eyre!(
                        "Edge orientation {:?} does not match particle orientation {:?} for edge {},{}",
                        ed.orientation,
                        e.particle.orientation(model),
                        eid,
                        e.to_dot_data(model)
                    ));
                }

                let mass = EdgeMass::from_atom(e.particle.mass_atom(model), model, param_builder)?;

                let numerator = edge_numerator(eid, &e)?;
                let dod = match e.dod {
                    Some(dod) => Autogen::explicit(dod),
                    None => Autogen::generated(numerator.expression().edge_dod(GS.emr_mom, usize::from(eid))? - 2),
                };
                let num = Autogen::explicit(numerator);

                Ok(EdgeData::new(
                    Edge {
                        mass,
                        is_dummy: e.is_dummy,
                        name: Autogen::from_option_or_generate(e.name, || eid.to_string()),
                        particle: e.particle,
                        num,
                        dod,
                        extra_data: EdgeExtraData {
                            momtrop_edge_power: e.momtrop_edge_power,
                            vakint_edge_power: e.vakint_edge_power,
                        }
                    },
                    ed.orientation,
                ))
            },
            |_, h| Ok(h),
        )?;

        Ok(intermediate)
    }

    /// Materialize signatures from the exact loop edges selected by `lmb_id`.
    ///
    /// The spanning-forest routine only propagates momenta through that fixed
    /// complement. Missing, extra, or substituted loop edges are rejected, so
    /// the DOT runtime import cannot silently choose a second basis.
    fn materialize_explicit_loop_momentum_basis(
        graph: &NumGraph,
        full_cut: &SuBitGraph,
        lmb_ids: &BTreeMap<LoopIndex, EdgeIndex>,
        xs_ext_id: &BTreeMap<Hedge, (EdgeIndex, Hedge)>,
    ) -> Result<LoopMomentumBasis> {
        debug!("{}", graph.dot(full_cut));

        let mut full = graph.full_filter();
        for (pair, _, edge) in graph.iter_edges() {
            if edge.data.is_dummy {
                full.sub(pair);
            }
        }
        let total_loops = graph.cyclotomatic_number(&full);
        let explicit_loops = total_loops.checked_sub(xs_ext_id.len()).ok_or_else(|| {
            eyre!(
                "graph has {total_loops} loops but {} cut edges were marked as external",
                xs_ext_id.len()
            )
        })?;
        let expected_ids = (0..explicit_loops).map(LoopIndex).collect_vec();
        let actual_ids = lmb_ids.keys().copied().collect_vec();
        if actual_ids != expected_ids {
            return Err(eyre!(
                "finalized DOT graph must label exactly {explicit_loops} loop edges with contiguous lmb_id values 0..{explicit_loops}; found {actual_ids:?}"
            ));
        }

        let external = graph.internal_crown(&full);
        // Dummy edges cannot carry physical momentum or enter the spanning
        // forest used to materialize the explicitly selected loop coordinates.
        let forest_guide = full_cut.intersection(&full);
        let mut loop_momentum_basis = graph.lmb_impl(&full, &forest_guide, external)?;

        for e in 0..xs_ext_id.len() {
            let (l, _) = loop_momentum_basis
                .loop_edges
                .iter()
                .find_position(|a| *a == &EdgeIndex(e))
                .ok_or_else(|| {
                    eyre!("cut edge {e} is not a loop edge in the explicit momentum basis")
                })?;

            loop_momentum_basis.put_loop_to_ext(LoopIndex(l));
        }

        let materialized_edges = loop_momentum_basis
            .loop_edges
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        let selected_edges = lmb_ids.values().copied().collect::<BTreeSet<_>>();
        if materialized_edges != selected_edges {
            return Err(eyre!(
                "lmb_id edges {selected_edges:?} do not form a loop-momentum basis; materialized edges were {materialized_edges:?}"
            ));
        }

        // Put the explicitly labelled edges in their requested order.
        for (target, edge) in lmb_ids {
            let current = loop_momentum_basis
                .loop_edges
                .iter()
                .position(|candidate| candidate == edge)
                .ok_or_else(|| {
                    eyre!(
                        "explicit loop edge {edge} disappeared while ordering the finalized basis"
                    )
                })?;
            if current != target.0 {
                loop_momentum_basis.swap_loops(LoopIndex(current), *target);
            }
        }

        Ok(loop_momentum_basis)
    }

    /// Import a fully finalized amplitude runtime artifact.
    ///
    /// The artifact must contain explicit numerator fragments, projector, UFO
    /// half-edge slots, and loop-momentum-basis IDs. Cross-section DOT must be
    /// imported as a canonical [`FeynmanDiagram`] so its typed cuts survive.
    pub fn from_finalized_runtime_dot(graph: DotGraph, model: &Arc<Model>) -> Result<Self> {
        Self::from_parsed(ParseGraph::from_parsed(graph, model)?, model)
    }

    /// Import finalized amplitude runtime artifacts from one DOT file.
    pub fn from_finalized_runtime_file<P>(p: P, model: &Model) -> Result<Vec<Self>>
    where
        P: AsRef<Path>,
    {
        Self::from_finalized_runtime_path(p, model)
    }

    /// Import finalized amplitude runtime artifacts from a file or directory.
    pub fn from_finalized_runtime_path<P>(p: P, model: &Model) -> Result<Vec<Self>>
    where
        P: AsRef<Path>,
    {
        let path = p.as_ref();
        let model = &Arc::new(model.clone());

        if path.is_dir() {
            // Load all .dot files from directory
            let mut all_graphs = Vec::new();
            let entries = std::fs::read_dir(path)
                .with_context(|| format!("Failed to read directory: {}", path.display()))?;

            let mut dot_files = Vec::new();
            for entry in entries {
                let entry = entry?;
                let file_path = entry.path();
                if file_path.is_file() && file_path.extension().is_some_and(|ext| ext == "dot") {
                    dot_files.push(file_path);
                }
            }

            // Sort files for consistent ordering
            dot_files.sort();

            for dot_file in dot_files {
                let graphs = Self::from_single_finalized_runtime_file(&dot_file, model)?;
                all_graphs.extend(graphs);
            }

            if all_graphs.is_empty() {
                return Err(eyre!(
                    "No .dot files found in directory: {}",
                    path.display()
                ));
            }

            Ok(all_graphs)
        } else {
            // Load single file
            Self::from_single_finalized_runtime_file(path, model)
        }
    }

    fn from_single_finalized_runtime_file<P>(p: P, model: &Arc<Model>) -> Result<Vec<Self>>
    where
        P: AsRef<Path>,
    {
        let hedge_graph_set: GraphSet<
            DotEdgeData,
            DotVertexData,
            DotHedgeData,
            linnet::parser::GlobalData,
            NodeStorageVec<DotVertexData>,
        > = GraphSet::from_file(p.as_ref()).map_err(|a| match a {
            HedgeParseError::GraphFromFile(e) => match e.as_ref() {
                dot_parser::ast::GraphFromFileError::FileError(e) => eyre!(e.to_string())
                    .with_note(|| {
                        format!(
                            "Tried to access the file at: {}",
                            display_graph_source_path(p.as_ref()).display()
                        )
                    }),
                dot_parser::ast::GraphFromFileError::ParseError(e) => {
                    eyre!("Dot parsing error: {}", e)
                }
                dot_parser::ast::GraphFromFileError::PestParseError(e) => {
                    eyre!(e.to_string())
                }
            },
            HedgeParseError::ParseError(i) => color_eyre::Report::from(i),
            _ => {
                eyre!("Hedge parse error")
            }
        })?;
        Self::from_finalized_runtime_graph_set(hedge_graph_set, model)
    }

    /// Import finalized amplitude runtime artifacts from a DOT string.
    pub fn from_finalized_runtime_string<Str: AsRef<str>>(
        s: Str,
        model: &Model,
    ) -> Result<Vec<Self>> {
        let hedge_graph_set: GraphSet<
            DotEdgeData,
            DotVertexData,
            DotHedgeData,
            linnet::parser::GlobalData,
            NodeStorageVec<DotVertexData>,
        > = GraphSet::from_string(s).map_err(|a| match a {
            HedgeParseError::GraphFromFile(e) => match e.as_ref() {
                dot_parser::ast::GraphFromFileError::FileError(e) => {
                    eyre!(e.to_string())
                }
                dot_parser::ast::GraphFromFileError::ParseError(e) => {
                    eyre!("Dot parsing error: {}", e)
                }
                dot_parser::ast::GraphFromFileError::PestParseError(e) => {
                    eyre!(e.to_string())
                }
            },
            HedgeParseError::ParseError(i) => color_eyre::Report::from(i),
            _ => {
                eyre!("Hedge parse error")
            }
        })?;

        Self::from_finalized_runtime_graph_set(hedge_graph_set, &Arc::new(model.clone()))
    }

    fn from_finalized_runtime_graph_set(
        set: GraphSet<
            DotEdgeData,
            DotVertexData,
            DotHedgeData,
            linnet::parser::GlobalData,
            NodeStorageVec<DotVertexData>,
        >,
        model: &Arc<Model>,
    ) -> Result<Vec<Self>> {
        let mut graphs = Vec::new();

        for (graph, global_data) in set.set.into_iter().zip(set.global_data) {
            let graph = DotGraph { global_data, graph };
            debug!("Parsing: \n{}", graph.debug_dot());
            graphs.push(Graph::from_parsed(
                ParseGraph::from_parsed(graph, model)?,
                model,
            )?);
        }
        Ok(graphs)
    }
}

pub mod serialization;

/// completes and extract the user defined group structure on a lis of graphs
pub(crate) fn complete_group_parsing(graphs: &mut [Graph]) -> Result<TiVec<GroupId, GraphGroup>> {
    // validate the input
    let defined_group_ids = graphs
        .iter()
        .filter_map(|graph| graph.group_id)
        .sorted()
        .dedup()
        .collect_vec();

    let expected_group_ids = (0..defined_group_ids.len()).map(GroupId).collect_vec();

    if defined_group_ids != expected_group_ids {
        return Err(eyre!(
            "invalid group ids, group ids must start at 0 and contain no gaps"
        ));
    }
    // now set the remaining group ids
    let mut current_group_id = defined_group_ids.len();
    for graph in graphs.iter_mut() {
        if graph.group_id.is_none() {
            graph.group_id = Some(GroupId(current_group_id));
            graph.is_group_master = true;
            current_group_id += 1;
        }
    }

    let num_groups = current_group_id;

    // build the groups
    (0..num_groups)
        .map(|group_id| {
            let group_id = GroupId(group_id);
            let graphs_in_group = graphs
                .iter()
                .enumerate()
                .filter_map(|(i, g)| {
                    if g.group_id == Some(group_id) {
                        Some(i)
                    } else {
                        None
                    }
                })
                .collect_vec();

            // the special case of a single graph in the group is easy
            if graphs_in_group.len() == 1 {
                graphs[graphs_in_group[0]].is_group_master = true;
                Ok(GraphGroup {
                    master: graphs_in_group[0],
                    remaining: vec![],
                })
            } else {
                // see if a master is defined
                let master = graphs_in_group
                    .iter()
                    .find(|&&i| graphs[i].is_group_master)
                    .copied();

                if let Some(master) = master {
                    // find the remaining graphs and make sure no other master is defined
                    let remaining = graphs_in_group
                        .into_iter()
                        .filter(|&i| i != master)
                        .collect_vec();

                    let duplicate_master = remaining.iter().any(|&i| graphs[i].is_group_master);

                    if duplicate_master {
                        return Err(eyre!(
                            "Multiple group masters defined for group {group_id:?}"
                        ));
                    }
                    Ok(GraphGroup { master, remaining })
                } else {
                    // no master defined, take the first graph as master
                    let master = graphs_in_group[0];
                    graphs[master].is_group_master = true;
                    Ok(GraphGroup {
                        master,
                        remaining: graphs_in_group[1..].to_vec(),
                    })
                }
            }
        })
        .collect::<Result<TiVec<GroupId, GraphGroup>>>()
}

pub mod from_dot;
pub use from_dot::*;
#[cfg(test)]
pub mod tests;
