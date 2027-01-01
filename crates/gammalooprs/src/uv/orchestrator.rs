use std::array;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::{Display, Formatter, Result as FmtResult};
use std::time::Instant;

use bincode_trait_derive::{Decode, Encode};
use color_eyre::{Report, Result};
use eyre::eyre;
use itertools::Itertools;
use linnet::half_edge::involution::{EdgeIndex, SignOrZero};
use linnet::half_edge::subgraph::{Inclusion, InternalSubGraph, SuBitGraph, SubSetLike, SubSetOps};
use symbolica::atom::Atom;
use thiserror::Error;
use three_dimensional_reps::RepresentationMode;
use vakint::Vakint;

use crate::GammaLoopContext;
use crate::graph::Graph;
use crate::graph::cuts::CutSet;
use crate::graph::edge::EdgeMass;
use crate::model::Model;
use crate::momentum::sample::LoopIndex;
use crate::processes::GraphGenerationStats;
use crate::settings::global::GenerationSettings;
use crate::utils;
use crate::uv::approx::final_integrand::FinalIntegrands;
use crate::uv::approx::projected_4d::Local4dProjectionContext;
use crate::uv::approx::{CutStructure, OrientationProjection};
use crate::uv::hedge_poset::Wood;
use crate::uv::marker::UvMarker;
use crate::uv::renormalization::PartOrigins;
use crate::uv::settings::FinalIntegrandDimension;
use crate::uv::{
    ApproximationType, Integrands, RenormalizationPart, RenormalizationPartError,
    RenormalizationParts, RenormalizationScope, Spinney, UVgenerationSettings, UltravioletGraph,
};

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct ParametricIntegrands {
    pub integrands: Integrands,
    pub cuts: CutSet,
    /// A generated massive OS component fixes this exact spatial reference.
    pub(crate) fixed_on_shell_spatial_velocity: Option<[String; 3]>,
}

impl ParametricIntegrands {
    pub(crate) fn from_final(integrands: FinalIntegrands, cuts: CutSet) -> Self {
        Self {
            integrands: integrands.into_integrands(),
            cuts,
            fixed_on_shell_spatial_velocity: None,
        }
    }

    pub fn map<F: FnMut(Atom) -> Atom>(self, mut map: F) -> Self {
        Self {
            integrands: self.integrands.map(|atom| map(atom.clone())),
            cuts: self.cuts,
            fixed_on_shell_spatial_velocity: self.fixed_on_shell_spatial_velocity,
        }
    }

    /// Apply an internal scalar/momentum substitution to roots and each retained
    /// body once. The caller preserves every tensor's free indices.
    /// Multiplicative cut prefactors continue to use the root-only `map`.
    pub(crate) fn map_expressions(
        self,
        mut map: impl FnMut(&Atom) -> Result<Atom>,
    ) -> Result<Self> {
        Ok(Self {
            integrands: self
                .integrands
                .fallible_map(&mut map)?
                .map_numerators(|tensor| {
                    Ok(tensor.with_produced_expression(map(tensor.expression())?)?)
                })?,
            cuts: self.cuts,
            fixed_on_shell_spatial_velocity: self.fixed_on_shell_spatial_velocity,
        })
    }

    pub fn zero_like(&self) -> Self {
        Self {
            integrands: self.integrands.zero_like(),
            cuts: self.cuts.clone(),
            fixed_on_shell_spatial_velocity: self.fixed_on_shell_spatial_velocity.clone(),
        }
    }
}

impl Graph {
    pub(crate) fn parametric_integrands(
        &mut self,
        model: &Model,
        cut_structure: CutStructure,
        vakint: &Vakint,
        orientations: &[OrientationProjection<'_>],
        settings: &GenerationSettings,
        stats: &mut GraphGenerationStats,
    ) -> Result<BTreeMap<RepresentationMode, Vec<ParametricIntegrands>>> {
        // UV construction reads `model` and `graph.model` interchangeably.
        self.ensure_bound_to(model)?;
        let graph = self;
        if !matches!(settings.uv.final_integrand, FinalIntegrandDimension::ThreeD) {
            return Err(eyre!(
                "4D parametric UV integrands are not supported yet; this mode is planned for a future implementation"
            ));
        }
        let has_massive_on_shell_component =
            validate_local_counterterm_schemes(graph, &cut_structure, &settings.uv)?;
        let fixed_on_shell_spatial_velocity =
            if has_massive_on_shell_component && !settings.uv.has_rest_frame_on_shell_velocity()? {
                Some(array::from_fn(|index| {
                    settings.uv.on_shell_subtraction_velocity[index + 1].clone()
                }))
            } else {
                None
            };

        settings.validate_medium_uv_compatibility()?;

        let wood = Wood::new(cut_structure, graph, model, settings)?;
        let mut forests = wood.unfold();
        let mut projection_context = Local4dProjectionContext::default();
        let result = orientations
            .iter()
            .enumerate()
            .map(|(index, &orientation)| {
                let started = Instant::now();
                let shared_before = projection_context.shared_preparation_time;
                if index == 0 {
                    forests.prepare_four_d(
                        graph,
                        model,
                        vakint,
                        &settings.uv,
                        &mut projection_context,
                    )?;
                }
                forests.compute(graph, orientation, &settings.uv, &mut projection_context)?;
                let shared = projection_context.shared_preparation_time - shared_before;
                let integrands = forests.orientation_parametric_exprs(graph, &settings.uv)?;
                let representation = orientation.cff_options().representation;
                stats.representation_mut(representation).total_time +=
                    started.elapsed().saturating_sub(shared);
                Ok((representation, integrands))
            })
            .collect::<Result<BTreeMap<_, Vec<ParametricIntegrands>>>>()?;
        let marker = UvMarker::new(&settings.uv);
        result
            .into_iter()
            .map(|(representation, integrands)| {
                let started = Instant::now();
                let integrands = integrands
                    .into_iter()
                    .map(|mut integrands| {
                        integrands.fixed_on_shell_spatial_velocity =
                            fixed_on_shell_spatial_velocity.clone();
                        integrands.map_expressions(|atom| Ok(marker.finish(atom)))
                    })
                    .collect::<Result<_>>()?;
                stats.representation_mut(representation).total_time += started.elapsed();
                Ok((representation, integrands))
            })
            .collect()
    }

    /// Build the uncut 4D forest once and project its terminal counterterms and,
    /// if `scope` asks for them, the counterterms of its subgraphs.
    pub(crate) fn renormalization_parts(
        &mut self,
        model: &Model,
        settings: &UVgenerationSettings,
        scope: RenormalizationScope,
    ) -> Result<RenormalizationParts> {
        let generated = settings.subtract_uv && settings.generate_integrated;
        if scope == RenormalizationScope::GraphAndSubgraphs && !generated {
            let part = format!("graph {}", self.name);
            return Err(RenormalizationPartError::NotGenerated { part }.into());
        }
        // UV construction reads `model` and `graph.model` interchangeably.
        self.ensure_bound_to(model)?;
        let generation_settings = GenerationSettings {
            uv: UVgenerationSettings {
                final_integrand: FinalIntegrandDimension::FourD,
                ..settings.clone()
            },
            ..GenerationSettings::default()
        };
        let settings = &generation_settings.uv;
        let cuts = CutStructure::empty(self);
        validate_local_counterterm_schemes(self, &cuts, settings)?;
        let mut forest = Wood::new(cuts, self, model, &generation_settings)?.unfold();
        forest.integrate(self, model, utils::vakint()?, settings)?;
        let origins = PartOrigins::new(self, settings)?;
        let marker = UvMarker::new(settings);
        let finish = |mut part: RenormalizationPart| {
            part.expression = marker.finish(&part.expression);
            part
        };
        let graph = finish(forest.renormalization_part_of_ends(self, settings, &origins)?);
        let subgraphs = match scope {
            RenormalizationScope::Graph => None,
            RenormalizationScope::GraphAndSubgraphs => Some(
                forest
                    .renormalization_parts_of_subgraphs(self, settings, &origins)?
                    .into_iter()
                    .map(|(edges, part)| (edges, finish(part)))
                    .collect(),
            ),
        };
        Ok(RenormalizationParts { graph, subgraphs })
    }
}

fn is_massive_on_shell_component(graph: &Graph, spinney: &Spinney, model: &Model) -> bool {
    spinney.n_components() == 1
        && spinney.renormalization_scheme == ApproximationType::OS
        && graph.has_massive_boundary_external(spinney.filter(), model)
}

/// Identify massive loop edges of the master LMB that carry an on-shell
/// soft-gluon/photon singularity at `q_e = 0` under rest-frame OS subtraction.
///
/// When a connected OS self-energy component has a massive boundary external
/// and rest-frame subtraction velocity (`v = [1, 0, 0, 0]`, so `p_OS` has zero
/// spatial momentum), every massless internal edge whose OS momentum depends on
/// a massive sub-LMB edge `e` develops a `1/|q_e|^2` soft singularity at
/// `q_e = 0`.
pub(crate) fn on_shell_soft_carrier_edges(
    graph: &Graph,
    subgraph: &SuBitGraph,
    model: &Model,
    uv_settings: &UVgenerationSettings,
) -> Result<BTreeSet<EdgeIndex>> {
    if !uv_settings.subtract_uv || !uv_settings.has_rest_frame_on_shell_velocity()? {
        return Ok(BTreeSet::new());
    }
    let spinneys =
        graph.classified_spinneys(subgraph, model, uv_settings, &graph.loop_momentum_basis)?;
    let mut carriers = BTreeSet::new();
    for spinney in spinneys {
        if !is_massive_on_shell_component(graph, &spinney, model) {
            continue;
        }
        let massless_edges = graph
            .underlying
            .iter_edges_of(spinney.filter())
            .filter_map(|(pair, edge_id, edge)| {
                (pair.is_paired() && matches!(edge.data.mass, EdgeMass::Zero)).then_some(edge_id)
            })
            .collect_vec();
        if massless_edges.is_empty() {
            continue;
        }
        for (slot, &loop_edge) in spinney.lmb.loop_edges.iter().enumerate() {
            if matches!(graph.underlying[loop_edge].mass, EdgeMass::Zero) {
                continue;
            }
            let loop_index = LoopIndex::from(slot);
            let drives_massless_edge = massless_edges.iter().any(|&massless_edge| {
                spinney.lmb.edge_signatures[massless_edge].internal[loop_index] != SignOrZero::Zero
            });
            if drives_massless_edge {
                carriers.insert(loop_edge);
            }
        }
    }
    Ok(carriers)
}

/// How two single-component spinneys of one cut combine into a UV wood.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum WoodRelation {
    /// One component contains the other.
    Nested,
    /// The components are disjoint and their union is itself a spinney.
    Disconnected,
}

impl Display for WoodRelation {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            Self::Nested => f.write_str("nested"),
            Self::Disconnected => f.write_str("disconnected"),
        }
    }
}

/// Why a wood that pairs an on-shell component with a component of another
/// scheme has no admitted policy on the selected local route.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum MixedOnShellPolicyRejection {
    /// An IR parent over an OS child lacks degree two or the canonical-QCD
    /// self-energy-insertion Ward certificate.
    IrOverOsWithoutWardCertificate,
    /// Direct 3D replay cannot rebuild the MUV child prefix of an OS parent.
    DirectThreeDOsOverMuv,
    /// A positive-degree MUV parent over OS needs the deferred soft-branch
    /// policy on every route.
    PositiveDegreeMuvOverOs,
    /// Direct 3D replay cannot rebuild the MUV parent history of an OS child.
    DirectThreeDMuvOverOs,
    /// No mixed OS policy exists for the nested scheme pair.
    UnsupportedNestedPair,
    /// Direct 3D disjoint replay multiplies only OS factors.
    DirectThreeDDisconnectedNonOs,
    /// No mixed OS policy exists for the disconnected scheme pair.
    UnsupportedDisconnectedPair,
}

impl Display for MixedOnShellPolicyRejection {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        f.write_str(match self {
            Self::IrOverOsWithoutWardCertificate => {
                "IR-over-OS requires a degree-two parent with the canonical-QCD self-energy-insertion Ward certificate"
            }
            Self::DirectThreeDOsOverMuv => {
                "direct 3D OS replay has no MUV child prefix; use the projected-4D route"
            }
            Self::PositiveDegreeMuvOverOs => {
                "a positive-degree MUV parent over OS needs its deferred soft-branch policy"
            }
            Self::DirectThreeDMuvOverOs => {
                "direct 3D OS replay has no MUV parent history; use the projected-4D route"
            }
            Self::UnsupportedNestedPair => "no mixed OS policy exists for this nested scheme pair",
            Self::DirectThreeDDisconnectedNonOs => {
                "direct 3D disjoint replay supports only OS factors; use the projected-4D route"
            }
            Self::UnsupportedDisconnectedPair => {
                "no mixed OS policy exists for this disconnected scheme pair"
            }
        })
    }
}

/// A UV wood that local counterterm generation cannot represent.
///
/// Every rejection names the graph, the cut and the spinney labels of the
/// offending components so that the run card's prescription can be adjusted.
#[derive(Debug, Error)]
pub(crate) enum LocalCountertermValidationError {
    /// The configured OS subtraction velocity is not an exact unit timelike
    /// rational vector.
    #[error(transparent)]
    InvalidOnShellVelocity(Report),
    /// The UV components of a cut could not be classified.
    #[error("graph '{graph}' cut {cut_index}: failed to classify UV counterterm components")]
    Classification {
        graph: String,
        cut_index: usize,
        #[source]
        source: Report,
    },
    /// A positive-degree MUV parent contains a local soft/IR child.
    #[error(
        "graph '{graph}' cut {cut_index}: positive-degree MUV component {parent} (d={parent_dod}) cannot contain local soft/IR component {child} (d={child_dod}) in phase 1; its reduced-cograph subtraction is not local without the containing soft branch, so assign IR to the containing component or wait for the deferred finite scheme-change/integrated policy"
    )]
    PositiveDegreeMuvOverIr {
        graph: String,
        cut_index: usize,
        parent: String,
        parent_dod: i32,
        child: String,
        child_dod: i32,
    },
    /// Local soft/IR and PolePart components share one wood.
    #[error(
        "graph '{graph}' cut {cut_index}: local soft/IR and PolePart counterterms cannot be combined in one UV wood before the scheme-specific integrated policy is implemented; component {ir} and component {pole} form a {relation} wood"
    )]
    IrWithPolePart {
        graph: String,
        cut_index: usize,
        ir: String,
        pole: String,
        relation: WoodRelation,
    },
    /// Direct 3D replay meets a union of more than two disjoint OS components.
    #[error(
        "graph '{graph}' cut {cut_index}: direct 3D on-shell/OS replay supports at most two disjoint OS components; union {union} requires the projected-4D route"
    )]
    DirectThreeDTooManyDisjointOnShell {
        graph: String,
        cut_index: usize,
        union: String,
    },
    /// An OS component is not a degree-one quark self-energy.
    #[error(
        "graph '{graph}' cut {cut_index}: on-shell/OS component {component} (d={dod}) requires a degree-one quark self-energy"
    )]
    OnShellDegree {
        graph: String,
        cut_index: usize,
        component: String,
        dod: i32,
    },
    /// An OS component forms a mixed-scheme wood without an admitted policy.
    #[error(
        "graph '{graph}' cut {cut_index}: on-shell/OS component {component} and {other_scheme} component {other} (d={other_dod}) require an unsupported {relation} scheme policy: {reason}"
    )]
    MixedOnShellPolicy {
        graph: String,
        cut_index: usize,
        component: String,
        other: String,
        other_scheme: ApproximationType,
        other_dod: i32,
        relation: WoodRelation,
        reason: MixedOnShellPolicyRejection,
    },
    /// Direct 3D disjoint OS replay meets a multiloop component.
    #[error(
        "graph '{graph}' cut {cut_index}: direct 3D disjoint on-shell/OS replay requires primitive one-loop components; component {component} has {loops} loops and is disjoint from component {other}, so use the projected-4D route"
    )]
    DirectThreeDDisjointMultiloopOnShell {
        graph: String,
        cut_index: usize,
        component: String,
        loops: usize,
        other: String,
    },
    /// Direct 3D replay has no certified history for an OS component.
    #[error(
        "graph '{graph}' cut {cut_index}: direct 3D on-shell/OS component {component} requires a primitive one-loop component, the complete paired graph domain, or a proper two-loop component with one primitive OS child; other proper histories require the projected-4D route"
    )]
    DirectThreeDUncertifiedOnShellHistory {
        graph: String,
        cut_index: usize,
        component: String,
    },
}

/// Validate the classified woods and report whether any massive OS component
/// contributes a fixed subtraction reference to the generated graph.
pub(crate) fn validate_local_counterterm_schemes(
    graph: &Graph,
    cuts: &CutStructure,
    settings: &UVgenerationSettings,
) -> Result<bool, LocalCountertermValidationError> {
    if !settings.subtract_uv {
        return Ok(false);
    }
    let _ = settings
        .on_shell_velocity()
        .map_err(LocalCountertermValidationError::InvalidOnShellVelocity)?;
    let direct_three_d = matches!(settings.final_integrand, FinalIntegrandDimension::ThreeD)
        && !settings.local_uv_cts_from_expanded_4d_integrands;

    let uncut = Wood::filter(graph);
    let mut has_massive_on_shell_component = false;
    for (cut_index, cut) in cuts.cuts.iter().enumerate() {
        let subgraph = uncut.subtract(&cut.union);
        let spinneys = graph
            .classified_spinneys(
                &subgraph,
                &graph.model,
                settings,
                &graph.loop_momentum_basis,
            )
            .map_err(|source| LocalCountertermValidationError::Classification {
                graph: graph.name.clone(),
                cut_index,
                source,
            })?;
        let ir_components = spinneys.iter().filter(|spinney| {
            spinney.n_components() == 1 && spinney.renormalization_scheme == ApproximationType::IR
        });
        let os_components = spinneys.iter().filter(|spinney| {
            spinney.n_components() == 1 && spinney.renormalization_scheme == ApproximationType::OS
        });
        // The subtraction point is set by the boundary fermion mass. A
        // massive internal bubble cannot give a massless OS parent a frame:
        // its two points both vanish and the projectors sum to the identity.
        has_massive_on_shell_component |= spinneys
            .iter()
            .any(|component| is_massive_on_shell_component(graph, component, &graph.model));
        let pole_components = spinneys.iter().filter(|spinney| {
            spinney.n_components() == 1
                && spinney.renormalization_scheme == ApproximationType::PolePart
        });
        if let Some((child, parent)) = ir_components.clone().find_map(|child| {
            (child.dod > 0).then(|| {
                spinneys
                    .iter()
                    .find(|parent| {
                        parent.n_components() == 1
                            && parent.dod > 0
                            && parent.renormalization_scheme == ApproximationType::MUV
                            && parent.filter().includes(child.filter())
                            && parent.filter() != child.filter()
                    })
                    .map(|parent| (child, parent))
            })?
        }) {
            return Err(LocalCountertermValidationError::PositiveDegreeMuvOverIr {
                graph: graph.name.clone(),
                cut_index,
                parent: parent.filter().string_label(),
                parent_dod: parent.dod,
                child: child.filter().string_label(),
                child_dod: child.dod,
            });
        }
        let ir_pole_wood = ir_components.clone().find_map(|ir| {
            pole_components.clone().find_map(|pole| {
                let nested =
                    ir.filter().includes(pole.filter()) || pole.filter().includes(ir.filter());
                let disjoint_union = !ir.filter().intersects(pole.filter())
                    && spinneys.iter().any(|candidate| {
                        candidate.n_components() > 1
                            && candidate.filter() == &ir.filter().union(pole.filter())
                    });
                if nested {
                    Some((ir, pole, WoodRelation::Nested))
                } else if disjoint_union {
                    Some((ir, pole, WoodRelation::Disconnected))
                } else {
                    None
                }
            })
        });
        if let Some((ir, pole, relation)) = ir_pole_wood {
            return Err(LocalCountertermValidationError::IrWithPolePart {
                graph: graph.name.clone(),
                cut_index,
                ir: ir.filter().string_label(),
                pole: pole.filter().string_label(),
                relation,
            });
        }
        if direct_three_d
            && os_components.clone().nth(2).is_some()
            && let Some(union) = spinneys.iter().find(|spinney| {
                spinney.n_components() > 2
                    && graph
                        .underlying
                        .connected_components(spinney.filter())
                        .into_iter()
                        .map(|component| {
                            InternalSubGraph::cleaned_filter_optimist(component, graph.as_ref())
                        })
                        .filter(|component| {
                            os_components
                                .clone()
                                .any(|os| os.filter() == &component.filter)
                        })
                        .take(3)
                        .count()
                        > 2
            })
        {
            return Err(
                LocalCountertermValidationError::DirectThreeDTooManyDisjointOnShell {
                    graph: graph.name.clone(),
                    cut_index,
                    union: union.filter().string_label(),
                },
            );
        }
        for component in os_components {
            if component.dod != 1 {
                return Err(LocalCountertermValidationError::OnShellDegree {
                    graph: graph.name.clone(),
                    cut_index,
                    component: component.filter().string_label(),
                    dod: component.dod,
                });
            }
            let unsupported = spinneys.iter().find_map(|other| {
                if other.n_components() != 1 || other.filter() == component.filter() {
                    return None;
                }
                let nested = component.filter().includes(other.filter())
                    || other.filter().includes(component.filter());
                let disjoint = !component.filter().intersects(other.filter())
                    && spinneys.iter().any(|candidate| {
                        candidate.n_components() > 1
                            && candidate.filter() == &component.filter().union(other.filter())
                    });
                let rejection = if nested {
                    let (parent, child) = if component.filter().includes(other.filter()) {
                        (component, other)
                    } else {
                        (other, component)
                    };
                    let reason = match (parent.renormalization_scheme, child.renormalization_scheme)
                    {
                        (ApproximationType::OS, ApproximationType::OS)
                        | (ApproximationType::OS, ApproximationType::IR) => None,
                        (ApproximationType::IR, ApproximationType::OS) => (parent.dod != 2
                            || !graph.has_qcd_self_energy_insertion_ward_identity(
                                &graph.model,
                                parent.filter(),
                                child.filter(),
                            ))
                        .then_some(MixedOnShellPolicyRejection::IrOverOsWithoutWardCertificate),
                        // The projected route completes the child, including
                        // its frozen finite addback, before the parent acts.
                        (ApproximationType::OS, ApproximationType::MUV) => direct_three_d
                            .then_some(MixedOnShellPolicyRejection::DirectThreeDOsOverMuv),
                        (ApproximationType::MUV, ApproximationType::OS) if parent.dod > 0 => {
                            Some(MixedOnShellPolicyRejection::PositiveDegreeMuvOverOs)
                        }
                        (ApproximationType::MUV, ApproximationType::OS) => direct_three_d
                            .then_some(MixedOnShellPolicyRejection::DirectThreeDMuvOverOs),
                        _ => Some(MixedOnShellPolicyRejection::UnsupportedNestedPair),
                    };
                    reason.map(|reason| (WoodRelation::Nested, reason))
                } else if disjoint {
                    let reason = match other.renormalization_scheme {
                        ApproximationType::OS => None,
                        // Each disjoint factor is a complete projected-4D
                        // counterterm; their product needs no mixed policy.
                        ApproximationType::MUV | ApproximationType::IR => direct_three_d
                            .then_some(MixedOnShellPolicyRejection::DirectThreeDDisconnectedNonOs),
                        _ => Some(MixedOnShellPolicyRejection::UnsupportedDisconnectedPair),
                    };
                    reason.map(|reason| (WoodRelation::Disconnected, reason))
                } else {
                    None
                };
                rejection.map(|(relation, reason)| (other, relation, reason))
            });
            if let Some((other, relation, reason)) = unsupported {
                return Err(LocalCountertermValidationError::MixedOnShellPolicy {
                    graph: graph.name.clone(),
                    cut_index,
                    component: component.filter().string_label(),
                    other: other.filter().string_label(),
                    other_scheme: other.renormalization_scheme,
                    other_dod: other.dod,
                    relation,
                    reason,
                });
            }
            let loops = graph.n_loops(component.filter());
            // A proper multiloop source can replay its contained prefix, but
            // disjoint replay currently reconstructs only two primitive
            // operations. Admitting the nested source does not certify its
            // product with an independent component.
            if direct_three_d
                && loops > 1
                && let Some(other) = spinneys.iter().find(|other| {
                    other.n_components() == 1
                        && other.renormalization_scheme == ApproximationType::OS
                        && !component.filter().intersects(other.filter())
                        && spinneys.iter().any(|union| {
                            union.n_components() > 1
                                && union.filter() == &component.filter().union(other.filter())
                        })
                })
            {
                return Err(
                    LocalCountertermValidationError::DirectThreeDDisjointMultiloopOnShell {
                        graph: graph.name.clone(),
                        cut_index,
                        component: component.filter().string_label(),
                        loops,
                        other: other.filter().string_label(),
                    },
                );
            }
            let mut proper_descendants = spinneys.iter().filter(|child| {
                child.n_components() == 1
                    && child.filter() != component.filter()
                    && component.filter().includes(child.filter())
            });
            // A proper source replays its original contour and complete
            // primitive OS prefix before attaching the live cograph. This
            // pure OS history needs no gluon Ward completion; all other
            // mixed-prescription checks above still apply independently.
            let certified_proper_history = loops == 2
                && proper_descendants.next().is_some_and(|child| {
                    child.renormalization_scheme == ApproximationType::OS
                        && child.dod == 1
                        && graph.n_loops(child.filter()) == 1
                })
                && proper_descendants.next().is_none();
            if direct_three_d
                && (loops == 0
                    || (loops > 1
                        && graph.paired_edges(component.filter())
                            != graph.paired_edges(&graph.full_filter())
                        && !certified_proper_history))
            {
                return Err(
                    LocalCountertermValidationError::DirectThreeDUncertifiedOnShellHistory {
                        graph: graph.name.clone(),
                        cut_index,
                        component: component.filter().string_label(),
                    },
                );
            }
        }
    }

    Ok(has_massive_on_shell_component)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use symbolica::atom::AtomCore;
    use symbolica::evaluate::InliningPolicy;
    use symbolica::{function, symbol};

    use crate::cff::CutCFFIndex;
    use crate::dot;
    use crate::initialisation;
    use crate::integrands::process::param_builder::FnMapEntry;
    use crate::model::{InputParamCard, ModelGammaLoopExt};
    use crate::numerator::AppliedFeynmanRule;
    use crate::uv::approx::local_4d::{on_shell_forest_tests, on_shell_tests};
    use crate::uv::uv_graph::UVE;
    use crate::uv::{CTIdentifier, CTRenormalizationRule, RenormalizationPrescriptionSettings};

    #[test]
    fn integrated_soft_scheme_is_allowed_before_forest_generation() {
        initialisation::test_initialise().unwrap();
        let model = utils::load_generic_model("scalars");
        let graph: Graph = Graph::from_dot(
            include_str!("../../../../tests/resources/graphs/scalar/dod2_bubble.dot"),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1, "one fixture graph expected");
            graphs.remove(0)
        })
        .unwrap();
        let settings = UVgenerationSettings {
            generate_integrated: true,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::IR,
                massive_power_divergent: ApproximationType::IR,
                massless_power_divergent: ApproximationType::IR,
                ..Default::default()
            },
            ..Default::default()
        };

        validate_local_counterterm_schemes(&graph, &CutStructure::empty(&graph), &settings)
            .expect("the shared integration path supports soft counterterms");
    }

    #[test]
    fn incompatible_selected_spinney_route_is_reported_with_context() {
        initialisation::test_initialise().unwrap();
        let model = utils::load_generic_model("scalars");
        let mut graph: Graph = Graph::from_dot(
            include_str!("../../../../tests/resources/graphs/scalar/dod2_bubble.dot"),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1, "one fixture graph expected");
            graphs.remove(0)
        })
        .unwrap();
        let settings = UVgenerationSettings {
            generate_integrated: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::IR,
                massive_power_divergent: ApproximationType::IR,
                massless_power_divergent: ApproximationType::IR,
                ..Default::default()
            },
            ..Default::default()
        };
        let cuts = CutStructure::empty(&graph);
        let mut uncut = graph.full_filter();
        uncut.subtract_with(&graph.initial_state_cut.left);
        let component = graph
            .spinneys(&uncut)
            .into_iter()
            .find(|spinney| {
                !spinney.is_empty()
                    && graph.compute_dod(&spinney.filter) >= 0
                    && graph.underlying.connected_components(spinney).len() == 1
            })
            .expect("the DOD-2 bubble must contain a divergent connected component");
        let component_label = component.string_label();
        let dod = graph.compute_dod(&component.filter);
        let class = graph.spinney_class(&component.filter, &graph.model, dod);
        assert_eq!(
            settings
                .renormalization_prescription
                .bind(&graph.model)
                .unwrap()
                .resolve(&class)
                .scheme,
            ApproximationType::IR
        );

        graph.loop_momentum_basis.loop_edges.clear();
        let error = validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect_err("an incompatible selected component route must fail closed");
        assert!(
            matches!(
                error,
                LocalCountertermValidationError::Classification { cut_index: 0, .. }
            ),
            "{error}"
        );
        let message = format!("{:#}", Report::new(error));
        assert!(
            message.contains(&format!("graph '{}'", graph.name)),
            "{message}"
        );
        assert!(message.contains("cut 0"), "{message}");
        assert!(message.contains(&component_label), "{message}");
        assert!(message.contains("scheme IR"), "{message}");
        assert!(message.contains(&format!("DOD {dod}")), "{message}");
        assert!(
            message.contains("no loop-momentum basis compatible with the parent basis"),
            "{message}"
        );
    }

    #[test]
    fn on_shell_scheme_rejects_nonfermionic_degree_before_forest_generation() {
        initialisation::test_initialise().unwrap();
        let model = utils::load_generic_model("scalars");
        let graph: Graph = Graph::from_dot(
            include_str!("../../../../tests/resources/graphs/scalar/dod2_bubble.dot"),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1, "one fixture graph expected");
            graphs.remove(0)
        })
        .unwrap();
        let settings = UVgenerationSettings {
            generate_integrated: true,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::OS,
                massive_power_divergent: ApproximationType::OS,
                massless_power_divergent: ApproximationType::OS,
                ..Default::default()
            },
            ..Default::default()
        };

        let error =
            validate_local_counterterm_schemes(&graph, &CutStructure::empty(&graph), &settings)
                .expect_err("a quadratic scalar component cannot use the fermionic OS operator");
        assert!(
            matches!(
                error,
                LocalCountertermValidationError::OnShellDegree { dod, .. } if dod != 1
            ),
            "{error}"
        );
        assert!(error.to_string().contains("degree-one quark self-energy"));
    }

    #[test]
    fn on_shell_forest_dispatch_requires_certified_mixed_prescriptions() {
        initialisation::test_initialise().unwrap();
        let model = utils::load_generic_model("sm");
        for source in [
            include_str!(
                "../../../../tests/resources/graphs/paper_appendix_b1_nested_gluon_self_energy.dot"
            ),
            include_str!(
                "../../../../tests/resources/graphs/local_nested_soft_top_self_energy.dot"
            ),
            include_str!(
                "../../../../tests/resources/graphs/local_soft_gluon_in_top_self_energy.dot"
            ),
            include_str!(
                "../../../../tests/resources/graphs/local_disjoint_os_top_self_energies.dot"
            ),
        ] {
            let graph: Graph = Graph::from_dot(source, &model).unwrap().remove(0);
            let baseline = UVgenerationSettings::default();
            let components = graph
                .classified_spinneys(
                    &graph.full_filter(),
                    &graph.model,
                    &baseline,
                    &graph.loop_momentum_basis,
                )
                .unwrap();
            let overrides = components
                .iter()
                .filter(|component| component.n_components() == 1 && component.dod > 0)
                .map(|component| {
                    (
                        graph.ct_identifier(component.filter(), &graph.model),
                        if component.dod == 1 {
                            ApproximationType::OS
                        } else {
                            ApproximationType::IR
                        },
                    )
                })
                // Equal components share one rule.
                .collect::<BTreeMap<_, _>>()
                .into_iter()
                .map(|(identifier, scheme)| CTRenormalizationRule::new(identifier, scheme))
                .collect();
            let mut settings = UVgenerationSettings {
                generate_integrated: true,
                final_integrand: FinalIntegrandDimension::ThreeD,
                local_uv_cts_from_expanded_4d_integrands: true,
                renormalization_prescription: RenormalizationPrescriptionSettings {
                    overrides,
                    ..Default::default()
                },
                ..baseline
            };
            let selected = graph
                .classified_spinneys(
                    &graph.full_filter(),
                    &graph.model,
                    &settings,
                    &graph.loop_momentum_basis,
                )
                .unwrap();
            assert!(
                selected
                    .iter()
                    .any(|component| component.renormalization_scheme == ApproximationType::OS)
            );
            for projected in [true, false] {
                settings.local_uv_cts_from_expanded_4d_integrands = projected;
                validate_local_counterterm_schemes(&graph, &CutStructure::empty(&graph), &settings)
                    .unwrap_or_else(|error| {
                        panic!("{}, projected={projected}: {error:#}", graph.name)
                    });
            }
        }
    }

    #[test]
    fn direct_on_shell_dispatch_limits_disjoint_os_history_only() {
        initialisation::test_initialise().unwrap();
        let model = utils::load_generic_model("sm");
        let graph: Graph = Graph::from_dot(r#"digraph three_disjoint_os_components {
            num = "1/3*spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(0))),spenso::cof(3,gammalooprs::hedge(1)))"
            ext [style=invis]
            ext -> left_in:0 [id=0 particle=t]
            right_out:1 -> ext [id=1 particle=t]
            left_in:2 -> left_out:3 [id=2 particle=t lmb_id=0]
            left_in:4 -> left_out:5 [id=3 particle=g]
            left_out:6 -> middle_in:7 [id=4 particle=t]
            middle_in:8 -> middle_out:9 [id=5 particle=t lmb_id=1]
            middle_in:10 -> middle_out:11 [id=6 particle=g]
            middle_out:12 -> right_in:13 [id=7 particle=t]
            right_in:14 -> right_out:15 [id=8 particle=t lmb_id=2]
            right_in:16 -> right_out:17 [id=9 particle=g]
        }"#, &model).unwrap().remove(0);
        let mut settings = UVgenerationSettings {
            final_integrand: FinalIntegrandDimension::ThreeD,
            local_uv_cts_from_expanded_4d_integrands: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                overrides: vec![CTRenormalizationRule::new(
                    CTIdentifier::new(
                        [-6, 6].into_iter().collect(),
                        Some([6, 21].into_iter().collect()),
                    ),
                    ApproximationType::OS,
                )],
                ..Default::default()
            },
            ..Default::default()
        };
        let cuts = CutStructure::empty(&graph);
        let error = validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect_err("three disjoint OS factors exceed the certified direct replay history");
        assert!(
            matches!(
                error,
                LocalCountertermValidationError::DirectThreeDTooManyDisjointOnShell { .. }
            ),
            "{error}"
        );

        settings.local_uv_cts_from_expanded_4d_integrands = true;
        validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect("the direct replay bound must not change projected dispatch");
        settings.local_uv_cts_from_expanded_4d_integrands = false;
        settings.renormalization_prescription.overrides.clear();
        validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect("non-OS woods must retain their existing disjoint support");
    }

    #[test]
    fn fixed_frame_metadata_requires_a_generated_massive_os_component() -> Result<()> {
        initialisation::test_initialise()?;
        let (graph, _, _) = on_shell_tests::fixture(false)?;
        let mut settings = UVgenerationSettings {
            on_shell_subtraction_velocity: ["5/4", "1/4", "1/2", "1/2"].map(str::to_owned),
            ..Default::default()
        };
        assert!(!validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings
        )?);
        settings
            .renormalization_prescription
            .massive_power_divergent = ApproximationType::OS;
        assert!(validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings
        )?);
        settings.subtract_uv = false;
        assert!(!validate_local_counterterm_schemes(
            &graph,
            &CutStructure::empty(&graph),
            &settings
        )?);
        settings.subtract_uv = true;
        settings
            .renormalization_prescription
            .massless_power_divergent = ApproximationType::OS;
        let (massless, _, _) = on_shell_tests::fixture(true)?;
        assert!(!validate_local_counterterm_schemes(
            &massless,
            &CutStructure::empty(&massless),
            &settings
        )?);
        Ok(())
    }

    #[test]
    fn fixed_frame_metadata_requires_massive_boundary_even_with_massive_internal_bubble()
    -> Result<()> {
        initialisation::test_initialise()?;
        let mut model = utils::load_generic_model("sm");
        let mut parameters = InputParamCard::from_str(
            include_str!("../../../../assets/models/json/sm/restrict_light_quarks_massless.json")
                .to_owned(),
            "json",
        )?;
        model.simplify(&mut parameters)?;
        assert!(model.particle("d")?.is_massless(&model));
        let source = include_str!(
            "../../../../tests/resources/graphs/local_soft_gluon_in_top_self_energy.dot"
        );
        for (particle, expected_frame) in [("d", false), ("t", true)] {
            // Keep the closed top loop massive. Only the external quark and
            // the quark segment of its parent self-energy change flavor.
            let mut source = source.to_owned();
            for edge in [0, 1, 6] {
                let original = format!("[id={edge} particle=t]");
                assert_eq!(source.matches(&original).count(), 1);
                source = source.replace(&original, &format!("[id={edge} particle={particle}]"));
            }
            let mut graphs = Graph::from_dot(&source, &model)?;
            assert_eq!(graphs.len(), 1);
            let graph = graphs.remove(0);
            for edge in [3, 4] {
                assert!(
                    !graph[EdgeIndex(edge)].mass_atom(&graph.model).is_zero(),
                    "the internal top bubble remains massive"
                );
            }
            for edge in [0, 1, 6] {
                assert_eq!(
                    !graph[EdgeIndex(edge)].mass_atom(&graph.model).is_zero(),
                    expected_frame,
                    "only the parent's quark mass determines its fixed point"
                );
            }
            let baseline = UVgenerationSettings::default();
            let components = graph.classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &baseline,
                &graph.loop_momentum_basis,
            )?;
            let overrides = components
                .iter()
                .filter(|component| component.n_components() == 1 && component.dod > 0)
                .map(|component| {
                    CTRenormalizationRule::new(
                        graph.ct_identifier(component.filter(), &graph.model),
                        if component.dod == 1 {
                            ApproximationType::OS
                        } else {
                            ApproximationType::IR
                        },
                    )
                })
                .collect();
            let mut settings = UVgenerationSettings {
                on_shell_subtraction_velocity: ["5/4", "1/4", "1/2", "1/2"].map(str::to_owned),
                generate_integrated: true,
                final_integrand: FinalIntegrandDimension::ThreeD,
                renormalization_prescription: RenormalizationPrescriptionSettings {
                    overrides,
                    ..Default::default()
                },
                ..baseline
            };
            let selected = graph.classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )?;
            let parent = selected
                .iter()
                .find(|component| component.renormalization_scheme == ApproximationType::OS)
                .expect("the external quark self-energy is assigned OS");
            let child = selected
                .iter()
                .find(|component| component.renormalization_scheme == ApproximationType::IR)
                .expect("the massive quark-loop gluon self-energy is assigned IR");
            assert!(parent.filter().includes(child.filter()));
            assert_ne!(parent.filter(), child.filter());
            assert_eq!(
                graph.has_massive_boundary_external(parent.filter(), &graph.model),
                expected_frame
            );
            for projected in [false, true] {
                settings.local_uv_cts_from_expanded_4d_integrands = projected;
                assert_eq!(
                    validate_local_counterterm_schemes(
                        &graph,
                        &CutStructure::empty(&graph),
                        &settings,
                    )?,
                    expected_frame,
                    "particle={particle}, projected={projected}: internal masses do not define the OS frame"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn integrated_on_shell_self_energy_accepts_all_three_d_routes() {
        initialisation::test_initialise().unwrap();
        let model = utils::load_generic_model("sm");
        let mut graphs = Graph::from_dot(
            include_str!("../../../../tests/resources/graphs/local_os_top_self_energy.dot"),
            &model,
        )
        .unwrap();
        assert_eq!(graphs.len(), 1);
        let graph = graphs.remove(0);
        let mut settings = UVgenerationSettings {
            generate_integrated: true,
            final_integrand: FinalIntegrandDimension::ThreeD,
            local_uv_cts_from_expanded_4d_integrands: true,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                massive_power_divergent: ApproximationType::OS,
                ..Default::default()
            },
            ..Default::default()
        };
        let components = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        assert!(components.iter().any(|component| {
            component.renormalization_scheme == ApproximationType::OS
                && component.n_components() == 1
        }));
        validate_local_counterterm_schemes(&graph, &CutStructure::empty(&graph), &settings)
            .expect("the primitive OS self-energy has an explicit vacuum integration policy");
        settings.local_uv_cts_from_expanded_4d_integrands = false;
        validate_local_counterterm_schemes(&graph, &CutStructure::empty(&graph), &settings)
            .expect("the complete primitive OS component has validated direct 3D operators");
        settings.final_integrand = FinalIntegrandDimension::FourD;
        validate_local_counterterm_schemes(&graph, &CutStructure::empty(&graph), &settings)
            .expect("symbolic 4D construction does not require a 3D projection route");
    }

    #[test]
    fn direct_on_shell_dispatch_rejects_disjoint_multiloop_component() {
        initialisation::test_initialise().unwrap();
        // Insert a primitive quark self-energy into the left bubble of the
        // existing disjoint pair. Each component is supported separately,
        // but their product exceeds the primitive disjoint replay history.
        let graph: Graph = Graph::from_dot(r#"digraph disjoint_nested_os_components {
            num = "1/3*spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(0))),spenso::cof(3,gammalooprs::hedge(1)))"
            ext [style=invis]
            ext -> left_in:0 [id=0 particle=t]
            right_out:1 -> ext [id=1 particle=t]
            left_in:2 -> child_in:3 [id=2 particle=t lmb_id=0]
            child_in:4 -> child_out:5 [id=3 particle=t lmb_id=1]
            child_in:6 -> child_out:7 [id=4 particle=g]
            child_out:8 -> left_out:9 [id=5 particle=t]
            left_in:10 -> left_out:11 [id=6 particle=g]
            left_out:12 -> right_in:13 [id=7 particle=t]
            right_in:14 -> right_out:15 [id=8 particle=t lmb_id=2]
            right_in:16 -> right_out:17 [id=9 particle=g]
        }"#, &utils::load_generic_model("sm")).unwrap().remove(0);
        let mut settings = UVgenerationSettings {
            generate_integrated: true,
            final_integrand: FinalIntegrandDimension::ThreeD,
            local_uv_cts_from_expanded_4d_integrands: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                massive_power_divergent: ApproximationType::OS,
                ..Default::default()
            },
            ..Default::default()
        };
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        let parent = classified
            .iter()
            .find(|node| node.n_components() == 1 && graph.n_loops(node.filter()) == 2)
            .expect("the left bubble is a proper two-loop component");
        let children = classified
            .iter()
            .filter(|node| {
                node.n_components() == 1
                    && node.filter() != parent.filter()
                    && parent.filter().includes(node.filter())
            })
            .collect::<Vec<_>>();
        assert_eq!(children.len(), 1);
        assert_eq!(graph.n_loops(children[0].filter()), 1);
        assert_eq!(children[0].renormalization_scheme, ApproximationType::OS);
        let sibling = classified
            .iter()
            .find(|node| node.n_components() == 1 && !parent.filter().intersects(node.filter()))
            .expect("the right bubble is independent of the nested left component");
        assert_eq!(graph.n_loops(sibling.filter()), 1);
        assert_eq!(parent.renormalization_scheme, ApproximationType::OS);
        assert_eq!(sibling.renormalization_scheme, ApproximationType::OS);
        assert!(classified.iter().any(|node| {
            node.n_components() == 2 && node.filter() == &parent.filter().union(sibling.filter())
        }));
        let cuts = CutStructure::empty(&graph);
        let error = validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect_err("a disjoint multiloop OS factor needs its own replay certificate");
        assert!(
            matches!(
                error,
                LocalCountertermValidationError::DirectThreeDDisjointMultiloopOnShell {
                    loops: 2,
                    ..
                }
            ),
            "{error}"
        );
        settings.local_uv_cts_from_expanded_4d_integrands = true;
        validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect("the direct replay restriction must not change projected dispatch");
    }

    #[test]
    fn direct_on_shell_dispatch_accepts_only_certified_proper_two_loop_history() {
        initialisation::test_initialise().unwrap();
        let (graph, _, _, _) = on_shell_forest_tests::three_loop_quark_fixture().unwrap();
        let baseline = UVgenerationSettings {
            generate_integrated: true,
            final_integrand: FinalIntegrandDimension::ThreeD,
            local_uv_cts_from_expanded_4d_integrands: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                massive_power_divergent: ApproximationType::OS,
                ..Default::default()
            },
            ..Default::default()
        };
        let cuts = CutStructure::empty(&graph);
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &baseline,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        let parent = classified
            .iter()
            .find(|node| node.n_components() == 1 && graph.n_loops(node.filter()) == 2)
            .expect("the real three-loop graph has a proper two-loop component");
        let children = classified
            .iter()
            .filter(|node| {
                node.n_components() == 1
                    && node.filter() != parent.filter()
                    && parent.filter().includes(node.filter())
            })
            .collect::<Vec<_>>();
        assert_eq!(children.len(), 1);
        assert_eq!(graph.n_loops(children[0].filter()), 1);
        assert_eq!(children[0].renormalization_scheme, ApproximationType::OS);
        validate_local_counterterm_schemes(&graph, &cuts, &baseline).expect(
            "bare, completed and finite proper OS sources are certified in both direct routes",
        );

        // CT identifiers contain particle sets, not multiplicities. Give the
        // actual innermost loop a photon so its prescription can be selected
        // independently while the two quark parents still contain gluons.
        let negative_source = include_str!(
            "../../../../tests/resources/graphs/local_os_three_loop_top_self_energy.dot"
        )
        .replace("[id=5 particle=g]", "[id=5 particle=a]");
        let graph: Graph = Graph::from_dot(&negative_source, &utils::load_generic_model("sm"))
            .unwrap()
            .remove(0);
        let cuts = CutStructure::empty(&graph);
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &baseline,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        let child = classified
            .iter()
            .find(|node| node.n_components() == 1 && graph.n_loops(node.filter()) == 1)
            .expect("the photon child is independently classifiable");
        let parent = classified
            .iter()
            .find(|node| node.n_components() == 1 && graph.n_loops(node.filter()) == 2)
            .expect("the proper parent still has two loops");
        assert_ne!(
            graph.ct_identifier(child.filter(), &graph.model),
            graph.ct_identifier(parent.filter(), &graph.model)
        );
        let mut settings = baseline.clone();
        settings.renormalization_prescription.overrides = vec![CTRenormalizationRule::new(
            graph.ct_identifier(child.filter(), &graph.model),
            ApproximationType::IR,
        )];
        let selected = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        assert!(selected.iter().any(|node| node.filter() == child.filter()
            && node.renormalization_scheme == ApproximationType::IR));
        assert!(selected.iter().any(|node| node.filter() == parent.filter()
            && node.renormalization_scheme == ApproximationType::OS));
        let error = validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect_err("a proper IR prefix is outside the certified direct history");
        assert!(
            matches!(
                error,
                LocalCountertermValidationError::DirectThreeDUncertifiedOnShellHistory { .. }
            ),
            "{error}"
        );
        settings.local_uv_cts_from_expanded_4d_integrands = true;
        validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect("the direct history limit does not restrict the projected route");
        settings.local_uv_cts_from_expanded_4d_integrands = false;
        settings.renormalization_prescription.overrides = vec![CTRenormalizationRule::new(
            graph.ct_identifier(child.filter(), &graph.model),
            ApproximationType::MUV,
        )];
        let error = validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect_err("the existing mixed MUV/OS scheme guard must still run first");
        assert!(
            matches!(
                error,
                LocalCountertermValidationError::MixedOnShellPolicy {
                    other_scheme: ApproximationType::MUV,
                    relation: WoodRelation::Nested,
                    reason: MixedOnShellPolicyRejection::DirectThreeDOsOverMuv,
                    ..
                }
            ),
            "{error}"
        );
    }

    #[test]
    fn direct_on_shell_dispatch_rejects_multiple_proper_os_descendants() {
        initialisation::test_initialise().unwrap();
        let graph: Graph = Graph::from_dot(r#"digraph uncertified_proper_os_history {
            num = "1/3*spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(0))),spenso::cof(3,gammalooprs::hedge(1)))"
            ext [style=invis]
            ext -> v1:0 [id=0 particle=t]
            v8:1 -> ext [id=1 particle=t]
            v1:2 -> v2:3 [id=2 particle=t lmb_id=0]
            v2:4 -> v3:5 [id=3 particle=t lmb_id=1]
            v3:6 -> v4:7 [id=4 particle=t lmb_id=2]
            v4:8 -> v5:9 [id=5 particle=t lmb_id=3]
            v4:10 -> v5:11 [id=6 particle=g]
            v5:12 -> v6:13 [id=7 particle=t]
            v3:14 -> v6:15 [id=8 particle=g]
            v6:16 -> v7:17 [id=9 particle=t]
            v2:18 -> v7:19 [id=10 particle=g]
            v7:20 -> v8:21 [id=11 particle=t]
            v1:22 -> v8:23 [id=12 particle=g]
        }"#, &utils::load_generic_model("sm")).unwrap().remove(0);
        let mut settings = UVgenerationSettings {
            generate_integrated: false,
            final_integrand: FinalIntegrandDimension::ThreeD,
            local_uv_cts_from_expanded_4d_integrands: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                massive_power_divergent: ApproximationType::OS,
                ..Default::default()
            },
            ..Default::default()
        };
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        let parent = classified
            .iter()
            .find(|node| node.n_components() == 1 && graph.n_loops(node.filter()) == 3)
            .expect("the graph has a proper component with two nested descendants");
        assert_eq!(
            classified
                .iter()
                .filter(|node| {
                    node.n_components() == 1
                        && node.filter() != parent.filter()
                        && parent.filter().includes(node.filter())
                })
                .count(),
            2
        );
        let cuts = CutStructure::empty(&graph);
        let error = validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect_err("multiple proper prefix steps need their own direct source certificate");
        assert!(
            matches!(
                error,
                LocalCountertermValidationError::DirectThreeDUncertifiedOnShellHistory { .. }
            ),
            "{error}"
        );
        settings.local_uv_cts_from_expanded_4d_integrands = true;
        validate_local_counterterm_schemes(&graph, &cuts, &settings)
            .expect("the projected route retains its existing forest support");
    }

    #[test]
    fn soft_child_rejects_positive_degree_muv_parent() {
        initialisation::test_initialise().unwrap();
        let graph: Graph = dot!(digraph nested_positive_degree_hu { graph [projector=1]
                edge [particle=scalar_1 num=1]
                node [num=1]
                ext [style=invis]
                ext -> v1:0 [id=0]
                v4:1 -> ext [id=1]
                v1 -> v2 [id=2 lmb_id=1 num="Q(2,spenso::cind(0))^2"]
                v2 -> v3 [id=3 particle=scalar_2 lmb_id=0 num="Q(3,spenso::cind(0))"]
                v2 -> v3 [id=4 particle=scalar_2]
                v3 -> v4 [id=5]
                v1 -> v4 [id=6]
            }, "scalars")
        .unwrap();
        let baseline = UVgenerationSettings {
            generate_integrated: false,
            ..Default::default()
        };
        let spinneys = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &baseline,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        let (child, parent) = spinneys
            .iter()
            .find_map(|child| {
                if child.n_components() == 1 && child.dod > 0 {
                    spinneys
                        .iter()
                        .find(|parent| {
                            parent.n_components() == 1
                                && parent.dod > 0
                                && parent.filter() != child.filter()
                                && parent.filter().includes(child.filter())
                        })
                        .map(|parent| (child, parent))
                } else {
                    None
                }
            })
            .expect("the fixture must contain a positive-degree child and parent");
        assert_ne!(
            graph.ct_identifier(child.filter(), &graph.model),
            graph.ct_identifier(parent.filter(), &graph.model),
            "the fixture must allow the child and parent schemes to be selected independently"
        );
        let settings = UVgenerationSettings {
            generate_integrated: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                overrides: vec![CTRenormalizationRule::new(
                    graph.ct_identifier(child.filter(), &graph.model),
                    ApproximationType::IR,
                )],
                ..Default::default()
            },
            ..Default::default()
        };
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        assert!(classified.iter().any(|spinney| {
            spinney.filter() == child.filter()
                && spinney.renormalization_scheme == ApproximationType::IR
        }));
        assert!(classified.iter().any(|spinney| {
            spinney.filter() == parent.filter()
                && spinney.renormalization_scheme == ApproximationType::MUV
        }));
        // Appendix B.15--B.16 needs the parent's S-US branch to cancel the
        // reduced-cograph limit of the finite child refinement. A positive-
        // degree ordinary parent has no such branch in the local-only phase.
        let error =
            validate_local_counterterm_schemes(&graph, &CutStructure::empty(&graph), &settings)
                .expect_err("a positive-degree U parent over an H child must be rejected");
        assert!(
            matches!(
                &error,
                LocalCountertermValidationError::PositiveDegreeMuvOverIr {
                    parent: rejected_parent,
                    child: rejected_child,
                    ..
                } if *rejected_parent == parent.filter().string_label()
                    && *rejected_child == child.filter().string_label()
            ),
            "{error}"
        );
        assert!(
            error
                .to_string()
                .contains("deferred finite scheme-change/integrated policy"),
            "{error}"
        );
    }

    #[test]
    fn soft_and_pole_part_components_cannot_share_a_wood() {
        initialisation::test_initialise().unwrap();
        let model = utils::load_generic_model("sm");
        let graph: Graph = Graph::from_dot(
            include_str!("../../../../tests/resources/graphs/dgse.dot"),
            &model,
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1, "one fixture graph expected");
            graphs.remove(0)
        })
        .unwrap();
        let identifiers = graph
            .spinneys(&graph.full_filter())
            .into_iter()
            .filter(|spinney| {
                graph.compute_dod(&spinney.filter) >= 0
                    && graph.underlying.connected_components(spinney).len() == 1
            })
            .map(|spinney| graph.ct_identifier(&spinney.filter, &graph.model))
            .collect::<BTreeSet<_>>();
        assert!(
            identifiers.len() >= 2,
            "DGSE must expose two distinct connected counterterm identifiers"
        );
        let mut identifiers = identifiers.into_iter();
        let soft = identifiers.next().unwrap();
        let pole = identifiers.next().unwrap();
        let settings = UVgenerationSettings {
            generate_integrated: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::Unsubtracted,
                massive_power_divergent: ApproximationType::Unsubtracted,
                massless_power_divergent: ApproximationType::Unsubtracted,
                overrides: vec![
                    CTRenormalizationRule::new(soft, ApproximationType::IR),
                    CTRenormalizationRule::new(pole, ApproximationType::PolePart),
                ],
                ..Default::default()
            },
            ..Default::default()
        };

        let error =
            validate_local_counterterm_schemes(&graph, &CutStructure::empty(&graph), &settings)
                .expect_err("soft and pole-part components must not share a phase-1 wood");
        assert!(
            matches!(
                error,
                LocalCountertermValidationError::IrWithPolePart { .. }
            ),
            "{error}"
        );
    }

    #[test]
    fn disjoint_soft_and_pole_part_components_cannot_share_a_wood() {
        initialisation::test_initialise().unwrap();
        let graph: Graph = Graph::from_dot(
            stringify!(digraph asymmetric_scalar_spectacles {
                num = "-1𝑖/2"
                node [num = "1"]
                edge [particle = scalar_1]

                ext [style = invis]
                ext -> a:0 [id = 5]
                d:1 -> ext [id = 6]
                a -> b [
                    id = 0
                    num = "Q(0,spenso::cind(1))^2+Q(0,spenso::cind(2))^2+Q(0,spenso::cind(3))^2"
                ]
                a -> b [id = 1]
                b -> c [id = 2 particle = scalar_0]
                c -> d [
                    id = 3
                    particle = scalar_2
                    num = "Q(3,spenso::cind(1))^2+Q(3,spenso::cind(2))^2+Q(3,spenso::cind(3))^2"
                ]
                c -> d [id = 4 particle = scalar_2]
            }),
            &utils::load_generic_model("scalars"),
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1, "one fixture graph expected");
            graphs.remove(0)
        })
        .unwrap();
        let edge_ids = |filter: &SuBitGraph| {
            filter
                .included_iter()
                .map(|hedge| graph.underlying[&hedge].0)
                .collect::<BTreeSet<_>>()
        };
        let union = graph
            .spinneys(&graph.full_filter())
            .into_iter()
            .find(|spinney| graph.underlying.connected_components(spinney).len() == 2)
            .expect("the asymmetric spectacles fixture must contain one disconnected spinney");
        assert_eq!(edge_ids(&union.filter), BTreeSet::from([0, 1, 3, 4]));

        let mut components = graph
            .underlying
            .connected_components(&union)
            .into_iter()
            .map(|component| (edge_ids(&component), component))
            .collect::<Vec<_>>();
        components.sort_by_key(|(edges, _)| edges.clone());
        assert_eq!(components.len(), 2);
        assert_eq!(components[0].0, BTreeSet::from([0, 1]));
        assert_eq!(components[1].0, BTreeSet::from([3, 4]));
        let left = &components[0].1;
        let right = &components[1].1;
        assert!(
            !left.intersects(right),
            "the selected components must exercise the disjoint-union validator branch"
        );
        assert_eq!(union.filter, left.union(right));

        let left_identifier = graph.ct_identifier(left, &graph.model);
        let right_identifier = graph.ct_identifier(right, &graph.model);
        assert_ne!(
            left_identifier, right_identifier,
            "different internal scalar species must make the two component rules independent"
        );
        let settings = UVgenerationSettings {
            generate_integrated: false,
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::Unsubtracted,
                massive_power_divergent: ApproximationType::Unsubtracted,
                massless_power_divergent: ApproximationType::Unsubtracted,
                overrides: vec![
                    CTRenormalizationRule::new(left_identifier, ApproximationType::IR),
                    CTRenormalizationRule::new(right_identifier, ApproximationType::PolePart),
                ],
                ..Default::default()
            },
            ..Default::default()
        };
        let classified = graph
            .classified_spinneys(
                &graph.full_filter(),
                &graph.model,
                &settings,
                &graph.loop_momentum_basis,
            )
            .unwrap();
        assert_eq!(
            classified.len(),
            4,
            "the empty root, both connected factors and their retained disconnected union must be classified"
        );
        let selected_left = classified
            .iter()
            .find(|spinney| spinney.filter() == left)
            .expect("the left spectacles component must remain selected");
        let selected_right = classified
            .iter()
            .find(|spinney| spinney.filter() == right)
            .expect("the right spectacles component must remain selected");
        let selected_union = classified
            .iter()
            .find(|spinney| spinney.filter() == &union.filter)
            .expect("the disconnected union must remain selected when both factors are selected");
        assert_eq!(selected_left.renormalization_scheme, ApproximationType::IR);
        assert_eq!(
            selected_right.renormalization_scheme,
            ApproximationType::PolePart
        );
        assert_eq!(
            selected_union.renormalization_scheme,
            ApproximationType::MUV,
            "the disconnected union must retain only its neutral aggregate scheme"
        );

        let error =
            validate_local_counterterm_schemes(&graph, &CutStructure::empty(&graph), &settings)
                .expect_err("disjoint soft and pole-part factors must not share a phase-1 wood");
        assert!(
            matches!(
                error,
                LocalCountertermValidationError::IrWithPolePart {
                    relation: WoodRelation::Disconnected,
                    ..
                }
            ),
            "{error}"
        );
        let message = error.to_string();
        assert!(
            message.contains("local soft/IR and PolePart counterterms")
                && message.contains("cannot be combined in one UV wood")
                && message.contains("scheme-specific integrated policy"),
            "the disjoint-union rejection lacks scheme-policy context: {message}"
        );
    }

    #[test]
    fn semantic_maps_substitute_shared_bodies_while_prefactors_multiply_roots() -> Result<()> {
        initialisation::test_initialise()?;
        let family = symbol!("gammalooprs::uv::numerator_family");
        let parameter = symbol!("uv_forest_test::parameter");
        let scope = Atom::var(symbol!("uv_forest_test::scope"));
        let coordinate = Atom::var(symbol!("uv_forest_test::coordinate"));
        let definition = Arc::new(FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: function!(family, &scope, parameter),
            rhs: AppliedFeynmanRule::new(Atom::var(parameter) + &coordinate)?.expr,
            args: vec![parameter.into()],
            tags: vec![scope.clone()],
        });
        let cut = CutCFFIndex::new_all_none();
        let original = ParametricIntegrands {
            fixed_on_shell_spatial_velocity: Some(["1/4", "1/2", "1/2"].map(str::to_owned)),
            integrands: Integrands::from_iter([(cut, &coordinate * function!(family, &scope, 2))])
                .with_numerators([Arc::clone(&definition)])?,
            cuts: CutSet::empty(3),
        };
        let multiplied = original.clone().map(|atom| Atom::num(3) * atom);
        assert_eq!(
            multiplied.fixed_on_shell_spatial_velocity,
            original.fixed_on_shell_spatial_velocity
        );
        assert_eq!(
            original.zero_like().fixed_on_shell_spatial_velocity,
            original.fixed_on_shell_spatial_velocity
        );
        assert!(Arc::ptr_eq(
            &multiplied.integrands.numerators()[0],
            &definition
        ));
        assert_eq!(
            multiplied.integrands.resolved()?,
            Integrands::from_iter([(
                cut,
                Atom::num(3) * &coordinate * (Atom::num(2) + &coordinate)
            )])
        );

        let mut visited = 0;
        let substituted = original.map_expressions(|atom| {
            visited += 1;
            Ok(atom
                .replace(coordinate.to_pattern())
                .with(Atom::num(2) * &coordinate))
        })?;
        assert_eq!(visited, 2, "visit the root and shared body once each");
        assert_eq!(substituted.cuts, CutSet::empty(3));
        assert_eq!(
            substituted.fixed_on_shell_spatial_velocity,
            Some(["1/4", "1/2", "1/2"].map(str::to_owned))
        );
        assert_eq!(
            substituted.integrands.resolved()?,
            Integrands::from_iter([(
                cut,
                Atom::num(2) * &coordinate * (Atom::num(2) + Atom::num(2) * &coordinate)
            )])
        );
        Ok(())
    }

    #[test]
    fn zero_like_preserves_shape_and_cuts() {
        let integrands = ParametricIntegrands {
            fixed_on_shell_spatial_velocity: None,
            integrands: Integrands::from_iter([
                (CutCFFIndex::new_all_none(), Atom::var(symbol!("x"))),
                (
                    CutCFFIndex {
                        left_threshold_order: Some(1),
                        right_threshold_order: None,
                        lu_cut_order: None,
                    },
                    Atom::num(7),
                ),
            ]),
            cuts: CutSet::empty(3),
        };

        let zeroed = integrands.zero_like();

        assert_eq!(
            zeroed.integrands,
            Integrands::from_iter([
                (CutCFFIndex::new_all_none(), Atom::Zero),
                (
                    CutCFFIndex {
                        left_threshold_order: Some(1),
                        right_threshold_order: None,
                        lu_cut_order: None,
                    },
                    Atom::Zero,
                ),
            ]),
        );
        assert_eq!(zeroed.cuts, CutSet::empty(3));
    }
}

#[cfg(test)]
#[path = "os_wood_inventory_tests.rs"]
pub(in crate::uv) mod os_wood_inventory_tests;
