use crate::cff::CffEnergyDegreeBoundReport;
use crate::cff::PhaseQuenchedDifference;
use crate::cff::esurface::Esurface;
use crate::cff::expression::{
    GammaLoopOrientationExpression, OrientationExpression, OrientationID, OrientationSelector,
    energy_map_replacements_gs,
};
use crate::cff::hsurface::Hsurface;
use crate::cff::surface::{GammaLoopLinearEnergyExpr, LinearEnergyExpr};
use crate::debug_tags;
use crate::graph::cuts::CutSet;
use crate::graph::{FinalizedCut, Graph, LoopMomentumBasis};
use crate::model::Model;
use crate::momentum::Sign;
use crate::settings::global::OrientationPattern;
use crate::utils::GS;
use crate::uv::approx::direct_3d::{Direct3dApproximation, Direct3dCts};
use crate::uv::approx::final_integrand::{FinalIntegrandBuilder, FinalIntegrands};
use crate::uv::approx::integrated::{Integrated, IntegratedCts};
use crate::uv::approx::local_3d::{Local3DCts, Localizer};
use crate::uv::approx::local_4d::{Full4dCts, Local4dCts};
use crate::uv::approx::projected_4d::{Local4dProjectionContext, Projected4dApproximation};
use crate::uv::marker::UvMarker;
use crate::uv::settings::FinalIntegrandDimension;
use crate::uv::{ApproximationType, Spinney, UVgenerationSettings};
use color_eyre::Result;
use eyre::eyre;
use gammaloop_tracing_filter::{LogMessage, debug_instrument};

use std::sync::Mutex;

use symbolica::atom::{Atom, AtomCore};
use symbolica::function;

use linnet::half_edge::involution::EdgeIndex;
#[cfg(test)]
use linnet::half_edge::involution::{EdgeVec, Orientation};
use linnet::half_edge::subgraph::{InternalSubGraph, SuBitGraph, SubSetLike, SubSetOps};
#[cfg(test)]
use three_dimensional_reps::CffGenerationContext;
use three_dimensional_reps::{Generate3DExpressionOptions, GeneratedThreeDExpression};
use typed_index_collections::TiVec;

use vakint::Vakint;

#[cfg(test)]
use self::direct_3d::DirectResidueBranches;

pub mod direct_3d;
pub mod final_integrand;
pub mod integrated;
pub mod local_3d;
pub mod local_4d;
pub(crate) mod projected_4d;
mod self_energy_insertion;

pub trait Rooted {
    fn root() -> Self;
}

pub trait ForestNodeLike: LogMessage {
    fn subgraph(&self) -> &SuBitGraph;
    fn lmb(&self) -> &LoopMomentumBasis;
    fn lmb_id(&self) -> EdgeIndex {
        *self.lmb().loop_edges.first().unwrap()
    }
    // fn lmb_given(&self, subgraph: &SuBitGraph) -> &LoopMomentumBasis;
    fn dod(&self) -> i32;
    fn renormalization_scheme(&self) -> ApproximationType;
    fn topo_order(&self) -> usize;
    fn reduced_subgraph(&self, given: &Self) -> SuBitGraph;
}

pub struct UVCtx<'a> {
    pub graph: &'a Graph,
    pub model: &'a crate::model::Model,
    pub settings: &'a UVgenerationSettings,
    /// The selected Cutkosky cuts of `graph`, see [`CutStructure::cutkosky_cuts`].
    pub cutkosky_cuts: &'a [SuBitGraph],
}

impl<'a> UVCtx<'a> {
    /// The context of a graph without Cutkosky cuts; a forward-scattering
    /// graph adds its own with [`Self::with_cutkosky_cuts`].
    pub fn new(
        graph: &'a Graph,
        model: &'a crate::model::Model,
        settings: &'a UVgenerationSettings,
    ) -> Self {
        Self {
            graph,
            model,
            settings,
            cutkosky_cuts: &[],
        }
    }

    #[must_use]
    pub fn with_cutkosky_cuts(self, cutkosky_cuts: &'a [SuBitGraph]) -> Self {
        Self {
            cutkosky_cuts,
            ..self
        }
    }
}

#[derive(Clone)]
pub struct SimpleApprox {
    t_args: Vec<Atom>,
    pub sign: Sign,
    graph: InternalSubGraph,
}

impl SimpleApprox {
    pub(crate) fn expr(&self, bigger_graph: &SuBitGraph) -> Atom {
        let reduced = UvMarker::subgraph(bigger_graph, &self.graph.filter);
        let mut mul = Atom::num(1);
        for i in &self.t_args {
            mul *= i;
        }
        reduced * mul
    }

    pub(crate) fn t_op(&self, bigger_graph: &SuBitGraph) -> Atom {
        function!(GS.uv_approx, self.expr(bigger_graph))
    }

    pub(crate) fn root(subgraph: InternalSubGraph) -> Self {
        if !subgraph.is_empty() {
            panic!(
                "Root approximation must be empty {} {:?}",
                subgraph.string_label(),
                subgraph
            )
        }
        SimpleApprox {
            t_args: vec![],
            sign: Sign::Positive,
            graph: subgraph,
        }
    }

    pub(crate) fn dependent(&self, bigger_graph: InternalSubGraph) -> Self {
        Self {
            t_args: vec![self.t_op(&bigger_graph.filter)],
            sign: -self.sign,
            graph: bigger_graph,
        }
    }
}

#[derive(Clone)]
pub struct Approximation {
    pub spinney: Spinney,
    local_3d: Option<Local3DCts>,
    local: Option<Local4dCts>,
    integrated: Option<IntegratedCts>,
    final_integrand: Option<FinalIntegrands>,
    pub topo_order: usize,
    pub simple_approx: Option<SimpleApprox>,
}

impl Approximation {
    pub(crate) fn integrated(&self, graph: &Graph) -> Result<&IntegratedCts> {
        self.integrated
            .as_ref()
            .ok_or_else(|| eyre!("No integrated CT for {}", self.simple_display(graph)))
    }

    pub(crate) fn local(&self, graph: &Graph) -> Result<&Local4dCts> {
        self.local
            .as_ref()
            .ok_or_else(|| eyre!("No local CT for {}", self.simple_display(graph)))
    }

    pub(crate) fn recursion_input_4d(&self, graph: &Graph) -> Result<Full4dCts> {
        Full4dCts::recursion_input(
            self.local(graph)?,
            self.integrated(graph)?,
            self.renormalization_scheme(),
            self.spinney.subgraph.is_empty(),
            self.lmb(),
        )
    }

    pub(crate) fn local_3d(&self, graph: &Graph) -> Result<&Local3DCts> {
        self.local_3d
            .as_ref()
            .ok_or_else(|| eyre!("No local 3D CT for {}", self.simple_display(graph)))
    }

    pub(crate) fn final_integrand(&self, graph: &Graph) -> Result<&FinalIntegrands> {
        self.final_integrand
            .as_ref()
            .ok_or_else(|| eyre!("No final integrand for {}", self.simple_display(graph)))
    }

    pub fn simple_display(&self, graph: &Graph) -> String {
        format!(
            "{} of {}",
            self.simple_approx
                .as_ref()
                .unwrap()
                .expr(&graph.full_filter()),
            graph.name
        )
    }
}

impl LogMessage for Approximation {
    fn log_display(&self) -> String {
        format!(
            "subgraph={}, topo_order={}, dod={}",
            self.spinney.filter().string_label(),
            self.topo_order,
            self.spinney.dod
        )
    }
}

impl ForestNodeLike for Approximation {
    fn dod(&self) -> i32 {
        self.spinney.dod
    }

    fn renormalization_scheme(&self) -> ApproximationType {
        self.spinney.renormalization_scheme
    }

    fn lmb(&self) -> &LoopMomentumBasis {
        &self.spinney.lmb
    }

    fn reduced_subgraph(&self, given: &Self) -> SuBitGraph {
        self.spinney
            .subgraph
            .subtract(&given.spinney.subgraph)
            .filter
    }

    fn subgraph(&self) -> &SuBitGraph {
        self.spinney.filter()
    }

    fn topo_order(&self) -> usize {
        self.topo_order
    }
}

#[derive(Clone)]
pub struct CutStructure {
    pub cuts: Vec<CutSet>,
    /// The half-edges of every selected Cutkosky cut of a forward-scattering
    /// graph, empty for an amplitude. They tell the final-state fermion lines
    /// from the closed loops of the amplitudes, for all of `cuts` alike. Unlike
    /// [`CutSet::union`], they contain no threshold E-surface, which cuts a loop
    /// of an amplitude without opening its spinor trace.
    pub cutkosky_cuts: Vec<SuBitGraph>,
}

#[derive(Clone, Copy, Debug)]
enum OrientationProjectionSource<'a> {
    Exact {
        orientations: &'a TiVec<OrientationID, OrientationExpression>,
        root_expression: Option<&'a GeneratedThreeDExpression<Esurface, Hsurface>>,
        options: &'a Generate3DExpressionOptions,
    },
    FourDOnly,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct OrientationProjection<'a> {
    source: OrientationProjectionSource<'a>,
    energy_degree_bound_reports: Option<&'a Mutex<Vec<CffEnergyDegreeBoundReport>>>,
    pub(crate) orientation_pattern: &'a OrientationPattern,
    pub(crate) explicit_orientation_sum_only: bool,
    pub(crate) vacuum_subtraction: bool,
    pub(crate) phase_quenched_difference: Option<&'a PhaseQuenchedDifference>,
}

impl<'a> OrientationProjection<'a> {
    /// Four-dimensional renormalization has no energy projection. It needs
    /// neither a production CFF nor coarse orientation metadata. Computed
    /// exports and production 3D UV use the stored exact source below.
    pub(crate) fn four_d(orientation_pattern: &'a OrientationPattern) -> Self {
        Self {
            source: OrientationProjectionSource::FourDOnly,
            energy_degree_bound_reports: None,
            orientation_pattern,
            explicit_orientation_sum_only: false,
            vacuum_subtraction: false,
            phase_quenched_difference: None,
        }
    }

    #[cfg(test)]
    pub(crate) fn exact(
        orientations: &'a TiVec<OrientationID, OrientationExpression>,
        options: &'a Generate3DExpressionOptions,
        orientation_pattern: &'a OrientationPattern,
        explicit_orientation_sum_only: bool,
    ) -> Self {
        Self {
            source: OrientationProjectionSource::Exact {
                orientations,
                root_expression: None,
                options,
            },
            energy_degree_bound_reports: None,
            orientation_pattern,
            explicit_orientation_sum_only,
            vacuum_subtraction: false,
            phase_quenched_difference: None,
        }
    }

    pub(crate) fn exact_expression(
        expression: &'a GeneratedThreeDExpression<Esurface, Hsurface>,
        options: &'a Generate3DExpressionOptions,
        orientation_pattern: &'a OrientationPattern,
        explicit_orientation_sum_only: bool,
    ) -> Self {
        Self {
            source: OrientationProjectionSource::Exact {
                orientations: &expression.expression.orientations,
                root_expression: Some(expression),
                options,
            },
            energy_degree_bound_reports: None,
            orientation_pattern,
            explicit_orientation_sum_only,
            vacuum_subtraction: false,
            phase_quenched_difference: None,
        }
    }

    pub(crate) fn with_vacuum_subtraction(mut self, enabled: bool) -> Self {
        self.vacuum_subtraction = enabled;
        self
    }

    pub(crate) fn with_phase_quenched_difference(
        mut self,
        projection: Option<&'a PhaseQuenchedDifference>,
    ) -> Self {
        self.phase_quenched_difference = projection;
        self
    }

    pub(crate) fn with_energy_degree_bound_reports(
        mut self,
        reports: &'a Mutex<Vec<CffEnergyDegreeBoundReport>>,
    ) -> Self {
        self.energy_degree_bound_reports = Some(reports);
        self
    }

    pub(crate) fn record_energy_degree_bound_report(self, report: &CffEnergyDegreeBoundReport) {
        let Some(reports) = self.energy_degree_bound_reports else {
            return;
        };
        let mut report = report.clone();
        report.physical_parent_bounds.sort_unstable();
        report.assigned_cff_source_bounds.sort_unstable();
        let mut reports = reports
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        if !reports.contains(&report) {
            reports.push(report);
        }
    }

    pub(crate) fn cff_options(self) -> Result<&'a Generate3DExpressionOptions> {
        match self.source {
            OrientationProjectionSource::Exact { options, .. } => Ok(options),
            OrientationProjectionSource::FourDOnly => Err(eyre!(
                "four-dimensional-only renormalization has no 3D projection options"
            )),
        }
    }

    pub(crate) fn orientation_ids(self) -> Result<Vec<OrientationID>> {
        Ok(self
            .exact_orientations()?
            .iter_enumerated()
            .filter_map(|(id, orientation)| {
                self.orientation_pattern
                    .filter_orientation(&orientation.data.orientation)
                    .then_some(id)
            })
            .collect())
    }

    pub(crate) fn exact_orientations(
        self,
    ) -> Result<&'a TiVec<OrientationID, OrientationExpression>> {
        match self.source {
            OrientationProjectionSource::Exact { orientations, .. } => Ok(orientations),
            OrientationProjectionSource::FourDOnly => Err(eyre!(
                "four-dimensional-only renormalization has no 3D residue maps"
            )),
        }
    }

    pub(crate) fn root_expression(
        self,
    ) -> Option<&'a GeneratedThreeDExpression<Esurface, Hsurface>> {
        match self.source {
            OrientationProjectionSource::Exact {
                root_expression, ..
            } => root_expression,
            OrientationProjectionSource::FourDOnly => None,
        }
    }

    /// Apply one branch-owned exact energy map only to the newly owned
    /// numerator fragment. The source map, when present, is authoritative;
    /// otherwise the production selector also owns the numerator map.
    pub(crate) fn map_numerator(
        self,
        graph: &Graph,
        selector_id: OrientationID,
        source_edge_energy_map: Option<&[LinearEnergyExpr]>,
        numerator: &Atom,
    ) -> Result<Atom> {
        let orientation = self.exact_orientations()?.get(selector_id).ok_or_else(|| {
            eyre!(
                "missing production energy map for orientation {}",
                selector_id.0
            )
        })?;
        let replacements = source_edge_energy_map.map_or_else(
            || orientation.energy_replacements_gs(graph),
            |edge_energy_map| {
                energy_map_replacements_gs(
                    edge_energy_map.iter().map(|energy| energy.to_atom_gs(&[])),
                    graph,
                )
            },
        );
        Ok(numerator.replace_multiple(replacements))
    }
}

impl CutStructure {
    /// The residues `cuts` of a graph with the selected Cutkosky cuts
    /// `cutkosky_cuts`, none for an amplitude.
    pub(crate) fn new<'a>(
        cuts: Vec<CutSet>,
        cutkosky_cuts: impl IntoIterator<Item = &'a FinalizedCut>,
    ) -> Self {
        Self {
            cuts,
            cutkosky_cuts: cutkosky_cuts
                .into_iter()
                .map(|cut| cut.cut.as_subgraph())
                .collect(),
        }
    }

    pub(crate) fn empty(graph: &Graph) -> Self {
        Self::new(vec![CutSet::empty(graph.n_hedges())], [])
    }
}

impl Approximation {
    pub(crate) fn root(
        &mut self,
        graph: &mut Graph,
        localizer: Localizer<'_>,
        settings: &UVgenerationSettings,
    ) -> Result<()> {
        self.simple_approx = Some(SimpleApprox::root(self.spinney.subgraph.clone()));
        self.local = Some(Local4dCts::root());
        let integrated = IntegratedCts::root();
        if let FinalIntegrandDimension::ThreeD = settings.final_integrand {
            // The root is the original factorized 3D integrand, not a local UV
            // approximation. Expanded-4D projection applies only to proper UV
            // nodes and therefore must not change this identity element.
            let direct = Direct3dCts::root(graph, localizer)?;
            self.final_integrand = Some(
                FinalIntegrandBuilder::new(localizer, settings).build_direct(
                    graph,
                    self,
                    &direct,
                    &integrated,
                )?,
            );
            self.local_3d = Some(Local3DCts::Direct(direct));
        }
        self.integrated = Some(integrated);

        Ok(())
    }

    pub(crate) fn new(spinney: Spinney) -> Approximation {
        Approximation {
            spinney,
            topo_order: 0,
            final_integrand: None,
            simple_approx: None,
            local: None,
            local_3d: None,
            integrated: None,
        }
    }

    #[debug_instrument(
        graph = %graph.log_display(),
        current = %self.log_display(),
        given = %dependent.log_display(),
        reduced = ?self.reduced_subgraph(dependent),
    )]
    pub(crate) fn compute_4d(
        &mut self,
        graph: &Graph,
        model: &Model,
        vakint: (&Vakint, &vakint::VakintSettings),
        dependent: &Self,
        settings: &UVgenerationSettings,
        cutkosky_cuts: &[SuBitGraph],
    ) -> Result<()> {
        let ctx = UVCtx::new(graph, model, settings).with_cutkosky_cuts(cutkosky_cuts);
        debug_tags!(#generation,#uv,#fourd;
            simple = %self.simple_display(graph),
            "Computing 4D",
        );

        let old_full = dependent.recursion_input_4d(graph)?;
        let local = local_4d::uv_limit(&old_full, &ctx, self, dependent, self, dependent)?;
        let integrated = if settings.generate_integrated {
            Integrated::new(vakint.0, vakint.1)
                .run(&local, &ctx, self, dependent, self, dependent)?
        } else {
            IntegratedCts::zero_like(local.atom())?
        };

        self.local = Some(local);
        self.integrated = Some(integrated);

        Ok(())
    }

    /// Computes the 3d approximation of the UV
    #[allow(clippy::too_many_arguments)]
    #[debug_instrument(
        graph = %graph.log_display(),
        current = %self.log_display(),
        given = %dependent.log_display(),
    )]
    pub(crate) fn compute_3d(
        &mut self,
        dependent: &Self,
        graph: &mut Graph,
        localizer: Localizer<'_>,
        settings: &UVgenerationSettings,
        projection_context: &mut Local4dProjectionContext,
    ) -> Result<()> {
        let (local_3d, final_integrand) =
            if settings.local_uv_cts_from_expanded_4d_integrands {
                let local_4d = self.local(graph)?;
                let projected = Projected4dApproximation::new(localizer, graph, settings)
                    .project_local_4d(local_4d, projection_context)?;
                let final_integrand = FinalIntegrandBuilder::new(localizer, settings)
                    .build_projected(graph, self, &projected, self.integrated(graph)?)?;
                (Local3DCts::Projected4d(projected), final_integrand)
            } else {
                let parent_local = dependent.local_3d(graph)?;
                let parent_integrated = dependent.integrated(graph)?;
                let direct = Direct3dApproximation::new(localizer, graph, settings).run(
                    parent_local.direct()?,
                    parent_integrated,
                    self,
                    dependent,
                    self,
                    dependent,
                )?;
                let final_integrand = FinalIntegrandBuilder::new(localizer, settings)
                    .build_direct(graph, self, &direct, self.integrated(graph)?)?;
                (Local3DCts::Direct(direct), final_integrand)
            };

        self.final_integrand = Some(final_integrand);
        self.local_3d = Some(local_3d);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use super::*;
    use crate::cff::CutCFFIndex;
    use crate::dot;
    use crate::graph::FeynmanGraph;
    use crate::graph::cuts::LuCutSelection;
    use crate::initialisation::test_initialise;
    use crate::integrands::evaluation::EvaluationMetaData;
    use crate::integrands::process::GenericEvaluatorFloat;
    use crate::integrands::process::evaluators::{EvaluatorStack, SingleOrAllOrientations};
    use crate::momentum::ThreeMomentum;
    use crate::momentum::sample::{
        BareMomentumSample, ExternalFourMomenta, LoopMomenta, MomentumSample,
    };
    use crate::numerator::symbolica_ext::NumeratorAtomExt;
    use crate::processes::EvaluatorSettings;
    use crate::processes::cross_section::build_derivative_structure;
    use crate::settings::RuntimeSettings;
    use crate::utils::hyperdual_utils::{
        DualOrNot, extract_t_derivatives_complex, simple_n_deriv_shape,
    };
    use crate::utils::{ArbPrec, F, FUN_LIB, FloatLike, TENSORLIB, W_, cut_energy};
    use crate::uv::UltravioletGraph;
    use idenso::tensor::{ContractSettings, SymbolicTensor};
    use idenso::{CookMode, CookSettings};
    use linnet::half_edge::subgraph::subset::SubSet;
    use spenso::algebra::algebraic_traits::IsZero;
    use spenso::algebra::complex::Complex;
    use spenso::network::{ExecutionResult, Sequential, SmallestDegree};
    use symbolica::domains::dual::HyperDual;
    use symbolica::domains::float::{Complex as SymComplex, Real};
    use symbolica::domains::integer::IntegerRing;
    use symbolica::domains::rational::{Fraction, Rational};
    use symbolica::evaluate::ExpressionEvaluator;
    use symbolica::parse_lit;

    #[test]
    fn expanded_4d_setting_does_not_change_the_empty_forest_root() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph root_identity { graph [projector=1]
            edge [num=1 mass=1]
            node [num=1]

            a -> b [particle=H id=0 lmb_id=0]
            a -> b [particle=H id=1]
        })?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&Atom::one()),
        )?;
        let mut direct_graph = graph.clone();
        let mut projected_graph = graph;
        let cutset = CutSet::empty(direct_graph.n_hedges());
        let orientation_pattern = OrientationPattern::default();
        let localizer = Localizer::new(
            &cutset,
            OrientationProjection::exact_expression(
                &production,
                &options,
                &orientation_pattern,
                false,
            ),
        );
        let mut direct = Approximation::new(Spinney::empty(&direct_graph));
        let mut projected = Approximation::new(Spinney::empty(&projected_graph));
        let direct_settings = UVgenerationSettings::default();
        let projected_settings = UVgenerationSettings {
            local_uv_cts_from_expanded_4d_integrands: true,
            ..direct_settings.clone()
        };

        direct.root(&mut direct_graph, localizer, &direct_settings)?;
        projected.root(&mut projected_graph, localizer, &projected_settings)?;

        assert_eq!(
            projected
                .final_integrand(&projected_graph)?
                .iter()
                .collect::<BTreeMap<_, _>>(),
            direct
                .final_integrand(&direct_graph)?
                .iter()
                .collect::<BTreeMap<_, _>>(),
            "the empty forest must preserve every finalized residue value and selector"
        );
        Ok(())
    }

    #[test]
    fn selected_raised_lu_projection_preserves_quadratic_contact_family() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph raised_lu_contact_family { graph [projector=1]
            num = 1
            edge [particle="scalar_1" num=1]
            node [num=1]

            v2 -> v3 [id=0 is_cut=0]
            v0 -> v1 [id=1 lmb_id=0]
            v0 -> v1 [id=2]
            v3 -> v0 [id=3 lmb_id=1]
            v1 -> v2 [id=4]
            v2 -> v3 [id=5]
        }, "scalars")?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let production_numerator =
            GS.emr_mom(EdgeIndex(1), GS.cind(0)) * GS.emr_mom(EdgeIndex(3), GS.cind(0));
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&production_numerator),
        )?;
        let lu_cut = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.max_occurence == 2
                    && group.esurface_ids.iter().any(|surface_id| {
                        !production.expression.surfaces.esurface_cache[*surface_id]
                            .external_shift
                            .is_empty()
                    })
            })
            .expect("the repeated outer channel supplies a raised LU surface");
        let mut cutset = CutSet::empty(graph.n_hedges());
        cutset.residue_selector.lu = Some(LuCutSelection {
            cut_edge_alternatives: lu_cut
                .esurface_ids
                .iter()
                .map(|surface_id| {
                    production.expression.surfaces.esurface_cache[*surface_id]
                        .energies
                        .clone()
                })
                .collect(),
            raised_group: lu_cut,
        });
        let contracted = graph
            .get_edge_subgraph(EdgeIndex(1))
            .union(&graph.get_edge_subgraph(EdgeIndex(2)));
        // These distinct occurrences carry the same physical four-momentum.
        // Keep the multilinear form as an ordinary-CFF reference, and exercise
        // a genuinely quadratic occurrence in the generalized contact source.
        assert_eq!(
            graph.loop_momentum_basis.edge_signatures[EdgeIndex(3)],
            graph.loop_momentum_basis.edge_signatures[EdgeIndex(4)],
        );
        let multilinear_numerator = GS.emr_mom(EdgeIndex(3), GS.cind(0))
            * GS.emr_mom(EdgeIndex(4), GS.cind(0))
            + Atom::num(Rational::from((7, 11)));
        let analysis_numerator =
            GS.emr_mom(EdgeIndex(3), GS.cind(0)).pow(2) + Atom::num(Rational::from((7, 11)));
        let contract_subgraph = contracted
            .union(&graph.tree_edges)
            .subtract(&graph.initial_state_cut);
        let mut raw_graph = graph.clone();
        let raw = raw_graph.cff(
            &contract_subgraph,
            &cutset,
            &OrientationPattern::default(),
            &options,
            Some(&analysis_numerator),
        )?;
        let orientation_pattern = OrientationPattern::default();
        let localizer = Localizer::new(
            &cutset,
            OrientationProjection::exact_expression(
                &production,
                &options,
                &orientation_pattern,
                true,
            ),
        );
        let projected = localizer.projected_cff(
            &mut graph,
            &contracted,
            [&analysis_numerator],
            CffGenerationContext::Standalone,
        )?;
        let raw_expressions = raw
            .terms
            .iter()
            .map(|(index, term)| {
                (
                    *index,
                    term.orientations
                        .iter()
                        .map(|orientation| {
                            &orientation.expression
                                * analysis_numerator.replace_multiple(
                                    orientation.orientation.energy_replacements_gs(&raw_graph),
                                )
                        })
                        .fold(Atom::Zero, |sum, term| sum + term)
                        * Atom::num(raw.production_prefactor_factor()),
                )
            })
            .collect::<BTreeMap<_, _>>();
        let mut denominator_only_graph = graph.clone();
        let denominator_only = denominator_only_graph.cff(
            &contract_subgraph,
            &cutset,
            &OrientationPattern::default(),
            &options,
            Some(&Atom::one()),
        )?;
        let denominator_only_expressions = denominator_only
            .terms
            .iter()
            .map(|(index, term)| {
                (
                    *index,
                    term.orientations
                        .iter()
                        .map(|orientation| {
                            &orientation.expression
                                * multilinear_numerator.replace_multiple(
                                    orientation
                                        .orientation
                                        .energy_replacements_gs(&denominator_only_graph),
                                )
                        })
                        .fold(Atom::Zero, |sum, term| sum + term)
                        * Atom::num(denominator_only.production_prefactor_factor()),
                )
            })
            .collect::<BTreeMap<_, _>>();
        let mut projected_expressions = BTreeMap::<CutCFFIndex, Atom>::new();
        for (orientation_id, source_edge_energy_map, integrands) in projected.iter_orientations() {
            let mapped_numerator = localizer.map_numerator(
                &graph,
                orientation_id,
                source_edge_energy_map,
                &analysis_numerator,
            )?;
            for (index, expression) in integrands.iter() {
                *projected_expressions.entry(*index).or_default() += expression * &mapped_numerator;
            }
        }
        let fixed_point = |mut expression: Atom| -> Result<Atom> {
            expression = expression
                .replace(GS.dim)
                .with(4)
                .replace(GS.dim_epsilon)
                .with(0)
                .replace(GS.numerator_sampling_scale)
                .with(Atom::num(Rational::from((13, 10))))
                .replace(function!(GS.tree_denom_wrapper, W_.x_))
                .with(W_.x_)
                .replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_))
                .with(W_.d_);
            for edge in 0..graph.underlying.n_edges() {
                let edge = EdgeIndex(edge);
                expression = expression
                    .replace(graph.underlying[edge].particle.mass_atom(&graph.model))
                    .with(Atom::one())
                    .replace(GS.ose(edge))
                    .with(Atom::num(Rational::from((5, 4))))
                    .replace(cut_energy(edge))
                    .with(Atom::num(Rational::from((5, 4))))
                    .replace(GS.emr_mom(edge, GS.cind(0)))
                    .with(Atom::num(Rational::from((17, 7))));
            }
            Ok(expression)
        };
        let evaluate_arb = |expression: Atom| -> Result<Complex<F<ArbPrec>>> {
            let parameters = [Atom::var(GS.pi)];
            let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> = expression
                .evaluator(&parameters)
                .build()
                .map_err(|error| eyre!("failed to build raised-contact evaluator: {error}"))?;
            let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                rational.map_coeff(&|coefficient| {
                    Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                });
            let zero = F(ArbPrec::default());
            Ok(arb.evaluate_single(&[Complex::new(zero.clone().pi(), zero)]))
        };
        let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
        for order in [1, 2] {
            let index = raw_expressions
                .keys()
                .find(|index| index.lu_cut_order == Some(order))
                .copied()
                .expect("both raised orders are present");
            let raw_value = evaluate_arb(fixed_point(raw_expressions[&index].clone())?)?;
            let denominator_only_value =
                evaluate_arb(fixed_point(denominator_only_expressions[&index].clone())?)?;
            let projected_value =
                evaluate_arb(fixed_point(projected_expressions[&index].clone())?)?;
            let scale = raw_value
                .clone()
                .norm()
                .re
                .max(denominator_only_value.clone().norm().re)
                .max(projected_value.clone().norm().re);
            assert!(
                (raw_value.clone() - &denominator_only_value).norm().re <= &tolerance * &scale,
                "the generalized and denominator-only selected LU{order} residues differ: generalized={raw_value}, denominator-only={denominator_only_value}"
            );
            assert!(
                (raw_value - projected_value).norm().re <= &tolerance * scale,
                "production hosting changed the complete selected LU{order} residue"
            );
        }
        Ok(())
    }

    #[test]
    fn gl24_direct_3d_modes_preserve_orientation_selector_contracts() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph gl24_selector_contract { graph [projector=1]
            edge [num=1 mass=1]
            node [num=1]

            v0 -> v1 [particle=H id=0 is_cut=0]
            v0 -> v3 [particle=H id=1 lmb_id=0 num="(Q(1,spenso::cind(0))^2-Q(1,spenso::cind(1))^2-Q(1,spenso::cind(2))^2-Q(1,spenso::cind(3))^2)^2"]
            v0 -> v5 [particle=H id=2]
            v1 -> v2 [particle=H id=3 lmb_id=1]
            v1 -> v3 [particle=H id=4]
            v2 -> v4 [particle=H id=5 lmb_id=2]
            v2 -> v4 [particle=H id=6]
            v3 -> v5 [particle=H id=7]
            v4 -> v5 [particle=H id=8 mass=2]
        })?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let numerator = graph.production_numerator_atom_for_full_3d_expression();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&numerator),
        )?;
        let uv_filter = graph
            .get_edge_subgraph(EdgeIndex(5))
            .union(&graph.get_edge_subgraph(EdgeIndex(6)));
        let uv_subgraph = InternalSubGraph::cleaned_filter_optimist(uv_filter, graph.as_ref());
        let child_spinney = Spinney::new(uv_subgraph, &graph, &graph.loop_momentum_basis)?
            .expect("the GL24 e5/e6 bubble has a compatible nonempty UV sub-LMB");
        assert!(!child_spinney.subgraph.is_empty());

        let target_support = [EdgeIndex(3), EdgeIndex(4)]
            .into_iter()
            .collect::<BTreeSet<_>>();
        let lu_surface = graph
            .determine_raised_esurfaces_from_expression(&production.expression)
            .raised_groups
            .into_iter()
            .find(|group| {
                group.esurface_ids.iter().any(|surface_id| {
                    production.expression.surfaces.esurface_cache[*surface_id]
                        .energies
                        .iter()
                        .copied()
                        .collect::<BTreeSet<_>>()
                        == target_support
                })
            })
            .ok_or_else(|| eyre!("GL24 q3/q4 LU surface was not generated"))?;
        let mut cutset = CutSet::empty(graph.n_hedges());
        cutset.residue_selector.lu = Some(LuCutSelection {
            raised_group: lu_surface,
            cut_edge_alternatives: vec![vec![EdgeIndex(3), EdgeIndex(4)]],
        });
        let expected_keys = cutset
            .residue_selector
            .generate_allowed_keys()
            .into_iter()
            .collect::<BTreeSet<_>>();
        assert_eq!(
            expected_keys
                .iter()
                .filter_map(|index| index.lu_cut_order)
                .collect::<BTreeSet<_>>(),
            BTreeSet::from([1]),
        );

        let orientation_pattern = OrientationPattern::default();
        let settings = UVgenerationSettings {
            generate_integrated: false,
            local_uv_cts_from_expanded_4d_integrands: false,
            add_marker: false,
            ..Default::default()
        };
        let check = |explicit_orientation_sum_only| -> Result<Atom> {
            let mut route_graph = graph.clone();
            let localizer = Localizer::new(
                &cutset,
                OrientationProjection::exact_expression(
                    &production,
                    &options,
                    &orientation_pattern,
                    explicit_orientation_sum_only,
                ),
            );
            let mut root = Approximation::new(Spinney::empty(&route_graph));
            root.root(&mut route_graph, localizer, &settings)?;
            let mut child = Approximation::new(child_spinney.clone());
            child.simple_approx = Some(
                root.simple_approx
                    .as_ref()
                    .expect("the root approximation is initialized")
                    .dependent(child.spinney.subgraph.clone()),
            );
            let vakint_settings = vakint::VakintSettings::default();
            child.compute_4d(
                &route_graph,
                &graph.model,
                (crate::utils::vakint()?, &vakint_settings),
                &root,
                &settings,
                &[],
            )?;
            child.compute_3d(
                &root,
                &mut route_graph,
                localizer,
                &settings,
                &mut Local4dProjectionContext::default(),
            )?;
            // Both direct modes Taylor-expand the same complete CFF. Check
            // their selector contract at final assembly, after the opaque
            // residue-map keys have been materialized.
            let final_integrand = child
                .final_integrand(&route_graph)?
                .iter()
                .find(|(index, _)| expected_keys.contains(index))
                .ok_or_else(|| eyre!("the selected GL24 residue has no final integrand"))?
                .1;
            Ok(final_integrand)
        };
        let ordinary_integrand = check(false)?;
        let explicit_integrand = check(true)?;
        assert!(!ordinary_integrand.is_zero());
        assert!(!explicit_integrand.is_zero());

        let selector_atoms = production
            .expression
            .orientations
            .iter_enumerated()
            .map(|(id, _)| id.atom())
            .collect::<Vec<_>>();
        // Prove that every nonzero selector monomial is one production key.
        // Then summing its one-hot selections is exactly sigma=1, without
        // expanding 240 separately selected rational representations.
        for (key, coefficient) in ordinary_integrand.coefficient_list::<u8>(&selector_atoms) {
            if !coefficient.is_zero() {
                assert!(
                    selector_atoms.contains(&key),
                    "the final integrand must be homogeneous of degree one in its production selectors"
                );
                assert!(
                    !coefficient.contains_symbol(OrientationID::symbol()),
                    "selector coefficients must not contain uncatalogued production keys"
                );
            }
        }
        let ordinary_sum = ordinary_integrand
            .replace(function!(
                OrientationID::symbol(),
                symbolica::symbol!("gl24_selector_")
            ))
            .with(Atom::one());
        assert!(
            (ordinary_sum.collect_factors() - explicit_integrand.collect_factors()).is_zero(),
            "summing the orientation-local final integrand must recover the explicit final integrand"
        );

        Ok(())
    }

    #[test]
    fn nested_scalar_bubble_direct_3d_modes_match_without_a_cut() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(
            digraph nested_scalar_bubble_selector_contract { graph [projector=1]
                edge [particle="scalar_1" num="1𝑖"];
                node [num=1];

                v1 -> v2 [id=0 lmb_id=0];
                v1 -> v2 [id=1];
                v2 -> v3 [id=2 lmb_id=1];
                v3 -> v1 [id=3];
            },
            "scalars"
        )?;
        let options = graph.denominator_only_cff_3d_expression_options();
        let numerator = graph.production_numerator_atom_for_full_3d_expression();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&numerator),
        )?;
        let uv_filter = graph
            .get_edge_subgraph(EdgeIndex(0))
            .union(&graph.get_edge_subgraph(EdgeIndex(1)));
        let uv_subgraph = InternalSubGraph::cleaned_filter_optimist(uv_filter, graph.as_ref());
        let child_spinney = Spinney::new(uv_subgraph, &graph, &graph.loop_momentum_basis)?
            .expect("the doubled edge is a logarithmic one-loop UV subgraph");
        let orientation_pattern = OrientationPattern::default();
        let settings = UVgenerationSettings {
            generate_integrated: false,
            add_marker: false,
            ..Default::default()
        };
        let build = |mut route_graph: Graph, explicit_orientation_sum_only| -> Result<_> {
            let cutset = CutSet::empty(route_graph.n_hedges());
            let localizer = Localizer::new(
                &cutset,
                OrientationProjection::exact_expression(
                    &production,
                    &options,
                    &orientation_pattern,
                    explicit_orientation_sum_only,
                ),
            );
            let mut root = Approximation::new(Spinney::empty(&route_graph));
            root.root(&mut route_graph, localizer, &settings)?;
            let mut child = Approximation::new(child_spinney.clone());
            child.simple_approx = Some(
                root.simple_approx
                    .as_ref()
                    .expect("the root approximation is initialized")
                    .dependent(child.spinney.subgraph.clone()),
            );
            child.compute_4d(
                &route_graph,
                &graph.model,
                (crate::utils::vakint()?, &vakint::VakintSettings::default()),
                &root,
                &settings,
                &[],
            )?;
            child.compute_3d(
                &root,
                &mut route_graph,
                localizer,
                &settings,
                &mut Local4dProjectionContext::default(),
            )?;
            let sectors = child.local_3d(&route_graph)?.direct()?.sectors()?;
            let mut hosts = sectors
                .iter()
                .flat_map(|sector| sector.active.iter_keys())
                .filter(|(_, integrands)| {
                    integrands
                        .resolved()
                        .expect("diagnostic branch numerator definitions must resolve")
                        .iter()
                        .any(|(_, atom)| !atom.is_zero())
                })
                .map(|(key, _)| key.selector_host)
                .collect::<Vec<_>>();
            hosts.sort_unstable();
            hosts.dedup();
            let summarize_direct = |integrands: &DirectResidueBranches| {
                let mut by_host = BTreeMap::<OrientationID, Atom>::new();
                for (key, branch) in integrands.iter_keys() {
                    *by_host.entry(key.selector_host).or_default() += branch
                        .resolved()
                        .expect("diagnostic branch numerator definitions must resolve")
                        .iter()
                        .fold(Atom::Zero, |sum, (_, atom)| sum + atom);
                }
                by_host.into_iter().collect::<Vec<_>>()
            };
            let summarize_projected = |integrands: &local_3d::OrientationIntegrands| {
                let mut by_host = BTreeMap::<OrientationID, Atom>::new();
                for (host, _, branch) in integrands.iter_orientations() {
                    *by_host.entry(host).or_default() += branch
                        .resolved()
                        .expect("diagnostic branch numerator definitions must resolve")
                        .iter()
                        .fold(Atom::Zero, |sum, (_, atom)| sum + atom);
                }
                by_host.into_iter().collect::<Vec<_>>()
            };
            let child_branches = sectors
                .iter()
                .flat_map(|sector| summarize_direct(&sector.active))
                .collect::<Vec<_>>();
            let mut outer_branches = Vec::new();
            if !explicit_orientation_sum_only {
                for sector in sectors {
                    let reduced = route_graph
                        .full_filter()
                        .subtract(child.subgraph())
                        .subtract(&route_graph.initial_state_cut);
                    let resnum = route_graph
                        .numerator(&reduced, child.subgraph())?
                        .state
                        .expr
                        .multiply(route_graph.global_numerator()?)?;
                    let resnum = feynkit_graph::NumeratorInterface::export(&resnum).0;
                    let analysis_branches = sector
                        .active
                        .iter_keys()
                        .map(|(_, integrands)| integrands.resolved())
                        .collect::<Result<Vec<_>>>()?;
                    let analysis_numerators = analysis_branches
                        .iter()
                        .flat_map(|integrands| integrands.iter())
                        .map(|(_, atom)| atom * &resnum);
                    let outer = localizer.projected_cff(
                        &mut route_graph,
                        child.subgraph(),
                        analysis_numerators,
                        CffGenerationContext::Standalone,
                    )?;
                    outer_branches.extend(summarize_projected(&outer));
                }
            }
            let final_integrand = child
                .final_integrand(&route_graph)?
                .iter()
                .find(|(index, _)| *index == CutCFFIndex::new_all_none())
                .ok_or_else(|| eyre!("the scalar-bubble child has no root residue"))?
                .1
                .clone();
            Ok((hosts, child_branches, outer_branches, final_integrand))
        };
        let build_full_cff_oracle = |mut route_graph: Graph| -> Result<Atom> {
            let cutset = CutSet::empty(route_graph.n_hedges());
            let localizer = Localizer::new(
                &cutset,
                OrientationProjection::exact_expression(
                    &production,
                    &options,
                    &orientation_pattern,
                    false,
                ),
            );
            let mut root = Approximation::new(Spinney::empty(&route_graph));
            root.root(&mut route_graph, localizer, &settings)?;
            let child = Approximation::new(child_spinney.clone());
            let root_local = root.local_3d(&route_graph)?.direct()?.clone();
            let local = Direct3dApproximation::new(localizer, &mut route_graph, &settings).run(
                &root_local,
                &IntegratedCts::root(),
                &child,
                &root,
                &child,
                &root,
            )?;
            Ok(FinalIntegrandBuilder::new(localizer, &settings)
                .build_direct(&mut route_graph, &child, &local, &IntegratedCts::root())?
                .iter()
                .find(|(index, _)| *index == CutCFFIndex::new_all_none())
                .ok_or_else(|| eyre!("the full-CFF selector oracle has no root residue"))?
                .1)
        };
        let (ordinary_hosts, child_branches, outer_branches, ordinary) =
            build(graph.clone(), false)?;
        let (_, _, _, explicit) = build(graph.clone(), true)?;
        let full_cff_oracle = build_full_cff_oracle(graph.clone())?;

        let production_map_ids = production
            .expression
            .orientations
            .iter_enumerated()
            .map(|(id, _)| id)
            .collect::<Vec<_>>();
        let ordinary_sum = production_map_ids
            .iter()
            .map(|id| id.select(ordinary.as_view()))
            .fold(Atom::Zero, |sum, atom| sum + atom);
        let full_cff_sum = production_map_ids
            .iter()
            .map(|id| id.select(full_cff_oracle.as_view()))
            .fold(Atom::Zero, |sum, atom| sum + atom);
        assert!(
            (&full_cff_sum - &explicit).expand().is_zero(),
            "the established full-CFF selector oracle must recover the explicit child sum"
        );
        let mismatched_map_keys = production_map_ids
            .iter()
            .filter_map(|id| {
                let ordinary = id.select(ordinary.as_view());
                let oracle = id.select(full_cff_oracle.as_view());
                let difference = (&ordinary - &oracle).expand();
                (!difference.is_zero()).then_some((
                    *id,
                    production.expression.orientations[*id]
                        .data
                        .orientation
                        .clone(),
                    ordinary,
                    oracle,
                    difference,
                ))
            })
            .collect::<Vec<_>>();
        assert!(
            (ordinary_sum - explicit).expand().is_zero(),
            "the isolated scalar-bubble child differs between direct local-3D modes; ordinary hosts {ordinary_hosts:?}, child branches {child_branches:?}, outer branches {outer_branches:?}, mismatched production map keys {mismatched_map_keys:?}"
        );

        Ok(())
    }

    #[test]
    fn factorized_owned_dot_child_cff_matches_direct_3d_for_uncut_self_energy() -> Result<()> {
        test_initialise()?;
        let mut graph: Graph = dot!(digraph factorized_child_cff { graph [projector=1]
            edge [num=1 mass="UFO::mass_scalar_1"]
            node [num=1]
            incoming [style=invis]
            outgoing [style=invis]

            incoming -> v0 [particle=scalar_0 id=0]
            v0 -> v1 [particle=scalar_0 id=1 lmb_id=0]
            v0 -> v1 [particle=scalar_0 id=2 num="Q(2,spenso::cind(0))^2-Q(2,spenso::cind(1))^2-Q(2,spenso::cind(2))^2-Q(2,spenso::cind(3))^2-UFO::mass_scalar_1^2"]
            v1 -> outgoing [particle=scalar_0 id=3]
        }, "scalars")?;
        // Keep physical mass ownership symbolic during Taylor construction.
        // A literal 1 is also a component label and carries no mass identity.
        // The numerical comparison still uses the original unit-mass point.
        let masses = graph.get_real_mass_vector::<f64>(&graph.model);
        for edge in [EdgeIndex(0), EdgeIndex(1), EdgeIndex(2), EdgeIndex(3)] {
            assert_eq!(masses[edge], F(1.0));
        }
        let options = graph.denominator_only_cff_3d_expression_options();
        let numerator = graph.production_numerator_atom_for_full_3d_expression();
        let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
        let production = graph.generate_3d_expression_for_integrand(
            &[],
            &canonization,
            &options,
            Some(&numerator),
        )?;
        let uv_filter = graph
            .get_edge_subgraph(EdgeIndex(1))
            .union(&graph.get_edge_subgraph(EdgeIndex(2)));
        let uv_subgraph = InternalSubGraph::cleaned_filter_optimist(uv_filter, graph.as_ref());
        let child_spinney = Spinney::with_scheme(
            uv_subgraph,
            &graph,
            &graph.loop_momentum_basis,
            ApproximationType::MUV,
            2,
        )?
        .expect("the self-energy bubble has a compatible sub-LMB");
        assert_eq!(child_spinney.dod, 2);
        let cutset = CutSet::empty(graph.n_hedges());
        let orientation_pattern = OrientationPattern::default();
        let build = |mut route_graph: Graph, from_expanded_4d| -> Result<_> {
            let settings = UVgenerationSettings {
                generate_integrated: false,
                local_uv_cts_from_expanded_4d_integrands: from_expanded_4d,
                ..Default::default()
            };
            let bound_reports = Mutex::new(Vec::new());
            let localizer = Localizer::new(
                &cutset,
                OrientationProjection::exact_expression(
                    &production,
                    &options,
                    &orientation_pattern,
                    true,
                )
                .with_energy_degree_bound_reports(&bound_reports),
            );
            let mut root = Approximation::new(Spinney::empty(&route_graph));
            root.root(&mut route_graph, localizer, &settings)?;
            let root_integrand = root
                .final_integrand(&route_graph)?
                .iter()
                .find(|(index, _)| *index == CutCFFIndex::new_all_none())
                .expect("the uncut root has one residue sector")
                .1;
            let mut child = Approximation::new(child_spinney.clone());
            child.simple_approx = Some(
                root.simple_approx
                    .as_ref()
                    .expect("the root approximation is initialized")
                    .dependent(child.spinney.subgraph.clone()),
            );
            let vakint_settings = vakint::VakintSettings::default();
            child.compute_4d(
                &route_graph,
                &graph.model,
                (crate::utils::vakint()?, &vakint_settings),
                &root,
                &settings,
                &[],
            )?;
            let projected_denominator_owners: Vec<Vec<usize>> = if from_expanded_4d {
                child
                    .local(&route_graph)?
                    .active_sectors()
                    .iter()
                    .map(|sector| sector.physical_terms())
                    .collect::<Result<Vec<_>>>()?
                    .into_iter()
                    .flatten()
                    .map(|term| {
                        term.denominators
                            .into_iter()
                            .map(|denominator| usize::from(denominator.source_edge))
                            .collect()
                    })
                    .collect()
            } else {
                Vec::new()
            };
            child.compute_3d(
                &root,
                &mut route_graph,
                localizer,
                &settings,
                &mut Local4dProjectionContext::default(),
            )?;
            let integrand = child
                .final_integrand(&route_graph)?
                .iter()
                .find(|(index, _)| *index == CutCFFIndex::new_all_none())
                .expect("the uncut self-energy has one residue sector")
                .1;
            let reports = bound_reports
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner())
                .clone();
            Ok((
                integrand,
                root_integrand,
                reports,
                projected_denominator_owners,
            ))
        };
        let (direct_expression, direct_root, direct_reports, _) = build(graph.clone(), false)?;
        let (
            projected_expression,
            projected_root,
            projected_reports,
            mut projected_denominator_owners,
        ) = build(graph.clone(), true)?;
        // Numerator Taylor layers may share a topology. Compare propagator
        // multisets without regrouping their factorized production numerators.
        for owners in &mut projected_denominator_owners {
            owners.sort_unstable();
        }
        projected_denominator_owners.sort_unstable();
        projected_denominator_owners.dedup();
        assert_eq!(
            projected_denominator_owners,
            vec![vec![1, 1, 2], vec![1, 2], vec![1, 2, 2], vec![1, 2, 2, 2]],
        );

        let direct_bound = direct_reports
            .iter()
            .find(|report| {
                report.source_kind == crate::cff::CffEnergyBoundSourceKind::PhysicalGraph
                    && report.physical_parent_bounds == vec![(2, 2)]
            })
            .expect("the direct child CFF must retain its owned-dot energy bounds");
        assert_eq!(direct_bound.assigned_cff_source_bounds, vec![(2, 2)]);
        let projected_bound = projected_reports
            .iter()
            .find(|report| {
                report.source_kind == crate::cff::CffEnergyBoundSourceKind::ExactFourD
                    && report.physical_parent_bounds == vec![(2, 4)]
            })
            .expect("the quadratic numerator and two denominator derivatives retain e2 rank four");
        assert_eq!(
            projected_bound
                .assigned_cff_source_bounds
                .iter()
                .map(|(_, degree)| degree)
                .sum::<usize>(),
            4,
        );

        // Component expansion is confined to these test copies. Production
        // keeps the owned-dot numerator factorized throughout construction.
        let normalize = |expression: Atom| {
            let expression = expression
                .replace(GS.dim)
                .with(4)
                .replace(GS.dim_epsilon)
                .with(0)
                .replace(GS.m_uv_expansion)
                .with(Atom::num(Rational::from((7, 5))))
                .replace(GS.m_uv_vacuum)
                .with(Atom::num(Rational::from((7, 5))))
                .replace(function!(GS.tree_denom_wrapper, W_.x_))
                .with(W_.x_)
                .replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_))
                .with(W_.d_)
                .replace(function!(GS.ose, W_.mass_, W_.prop_))
                .with(W_.prop_)
                .replace(function!(GS.on_shell_energy, W_.a_, W_.prop_))
                .with(Atom::var(W_.prop_).pow((1, 2)));
            let cooking = CookSettings::indices()
                .with_mode(CookMode::ReversibleEncoding)
                .with_representation_payloads(true, true);
            let value = SymbolicTensor::infer_indexed(
                cooking
                    .try_cook(expression.as_view())
                    .expect("test-only index admission must succeed"),
            )
            .expect("test-only tensor admission must succeed")
            .contract(ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })
            .expect("test-only contraction must succeed")
            .expand_dots()
            .expect("test-only component expansion must succeed");
            cooking.uncook(value.expression().as_view())
        };
        let expressions = vec![
            normalize(direct_expression),
            normalize(projected_expression),
            normalize(direct_root),
            normalize(projected_root),
        ];
        assert_eq!(graph.loop_momentum_basis.loop_edges.len(), 1);
        assert_eq!(graph.loop_momentum_basis.ext_edges.len(), 2);
        let rational =
            |numerator, denominator| F::<ArbPrec>::from(&Rational::from((numerator, denominator)));
        let loop_moms: LoopMomenta<F<ArbPrec>> = [ThreeMomentum::new(
            rational(31, 100),
            rational(-47, 100),
            rational(83, 100),
        )]
        .into_iter()
        .collect();
        let external_moms: ExternalFourMomenta<F<ArbPrec>> = [
            [
                rational(12, 5),
                rational(0, 1),
                rational(0, 1),
                rational(0, 1),
            ]
            .into(),
            [
                rational(-12, 5),
                rational(0, 1),
                rational(0, 1),
                rational(0, 1),
            ]
            .into(),
        ]
        .into_iter()
        .collect();
        let sample = MomentumSample {
            sample: BareMomentumSample {
                loop_moms: loop_moms.clone(),
                dual_loop_moms: None,
                loop_mom_cache_id: 0,
                loop_mom_base_cache_id: 0,
                external_moms,
                external_mom_cache_id: 0,
                external_mom_base_cache_id: 0,
                external_rotations: Vec::new(),
                jacobian: rational(1, 1),
                orientation: None,
                parameterization_branch: None,
            },
        };
        let orientations = TiVec::<OrientationID, EdgeVec<Orientation>>::new();
        let orientation_filter = SubSet::full(orientations.len());
        let mut param_builder = graph.param_builder.clone();
        let (mut evaluator, _) = EvaluatorStack::new_explicit_sum_with_timings(
            &expressions,
            &param_builder,
            &[],
            None,
            &EvaluatorSettings::default(),
        )?;
        let input = <ArbPrec as GenericEvaluatorFloat>::get_parameters(
            &mut param_builder,
            (false, false),
            &graph,
            &sample,
            &[],
            &[],
            None,
            None,
            None,
        );
        let values = evaluator
            .evaluate(
                input,
                SingleOrAllOrientations::All {
                    all: &orientations,
                    filter: &orientation_filter,
                },
                &RuntimeSettings::default(),
                &mut EvaluationMetaData::new_empty(),
            )?
            .into_iter()
            .map(|value| value.unwrap_real())
            .collect::<Vec<_>>();
        let distance = (values[0].clone() - values[1].clone()).norm().re;
        let direct_norm = values[0].clone().norm().re;
        let projected_norm = values[1].clone().norm().re;
        let scale = if direct_norm > projected_norm {
            direct_norm
        } else {
            projected_norm
        };
        let relative_distance = if scale.is_zero() {
            distance
        } else {
            distance / scale
        };
        let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
        assert!(
            relative_distance <= tolerance,
            "kinematically consistent owned-dot self-energy mismatch: direct={:e}, projected={:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}",
            values[0],
            values[1],
        );
        Ok(())
    }

    #[test]
    fn direct_nested_scalar_banana_replays_complete_cff_at_depth_three() -> Result<()> {
        test_initialise()?;
        for depth in [2, 3] {
            let mut graph: Graph = if depth == 2 {
                dot!(digraph nested_scalar_banana { graph [projector=1]
                    edge [num=1 mass=1]
                    node [num=1]
                    incoming [style=invis]
                    outgoing [style=invis]

                    incoming -> a [particle=H id=0]
                    a -> b [particle=H id=1 lmb_id=0]
                    a -> b [particle=H id=2 lmb_id=1]
                    a -> b [particle=H id=3]
                    b -> outgoing [particle=H id=4]
                })?
            } else {
                dot!(digraph depth_three_scalar_banana { graph [projector=1]
                    edge [num=1 mass=1]
                    node [num=1]
                    incoming [style=invis]
                    outgoing [style=invis]

                    incoming -> a [particle=H id=0]
                    a -> b [particle=H id=1 lmb_id=0]
                    a -> b [particle=H id=2 lmb_id=1]
                    a -> b [particle=H id=3 lmb_id=2]
                    a -> b [particle=H id=4]
                    b -> outgoing [particle=H id=5]
                })?
            };
            let global_marker = symbolica::symbol!("nested_scalar_banana::global");
            graph.global_prefactor.num =
                crate::numerator::AppliedFeynmanRule::new(Atom::var(global_marker))?.expr;

            let mut filter = graph.get_edge_subgraph(EdgeIndex(1));
            let mut spinneys = Vec::new();
            for edge in 2..=depth + 1 {
                filter = filter.union(&graph.get_edge_subgraph(EdgeIndex(edge)));
                let subgraph =
                    InternalSubGraph::cleaned_filter_optimist(filter.clone(), graph.as_ref());
                spinneys.push(
                    Spinney::new(subgraph, &graph, &graph.loop_momentum_basis)?
                        .expect("each nested banana has a compatible sub-LMB"),
                );
            }

            let options = graph.denominator_only_cff_3d_expression_options();
            let numerator = graph.production_numerator_atom_for_full_3d_expression();
            let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
            let production = graph.generate_3d_expression_for_integrand(
                &[],
                &canonization,
                &options,
                Some(&numerator),
            )?;
            let cutset = CutSet::empty(graph.n_hedges());
            let orientation_pattern = OrientationPattern::default();

            let build = |mut route_graph: Graph, from_expanded_4d| -> Result<Vec<Atom>> {
                let settings = UVgenerationSettings {
                    generate_integrated: false,
                    local_uv_cts_from_expanded_4d_integrands: from_expanded_4d,
                    ..Default::default()
                };
                let localizer = Localizer::new(
                    &cutset,
                    OrientationProjection::exact_expression(
                        &production,
                        &options,
                        &orientation_pattern,
                        true,
                    ),
                );
                let vakint_settings = vakint::VakintSettings::default();
                let mut root = Approximation::new(Spinney::empty(&route_graph));
                root.root(&mut route_graph, localizer, &settings)?;

                let mut parent = root;
                let mut finals = Vec::new();
                for spinney in &spinneys {
                    let mut current = Approximation::new(spinney.clone());
                    current.simple_approx = Some(
                        parent
                            .simple_approx
                            .as_ref()
                            .expect("the parent approximation is initialized")
                            .dependent(current.spinney.subgraph.clone()),
                    );
                    current.compute_4d(
                        &route_graph,
                        &graph.model,
                        (crate::utils::vakint()?, &vakint_settings),
                        &parent,
                        &settings,
                        &[],
                    )?;
                    current.compute_3d(
                        &parent,
                        &mut route_graph,
                        localizer,
                        &settings,
                        &mut Local4dProjectionContext::default(),
                    )?;
                    let local = current.local_3d(&route_graph)?;
                    if let Local3DCts::Direct(direct) = local {
                        let value = direct.branches()?.factorized_sum();
                        assert!(
                            !value.contains_symbol(global_marker),
                            "the untouched global numerator stays outside every local Taylor operation"
                        );
                        let negated = (-local.clone()).map(|atom| Ok(atom.clone()))?;
                        assert!(
                            (negated.direct()?.branches()?.factorized_sum() + value)
                                .expand()
                                .is_zero(),
                            "mapping a negated forest must negate its complete materialized value"
                        );
                    }
                    let final_integrand = current
                        .final_integrand(&route_graph)?
                        .iter()
                        .find(|(index, _)| *index == CutCFFIndex::new_all_none())
                        .ok_or_else(|| eyre!("the nested banana has no uncut final integrand"))?
                        .1
                        .clone();
                    assert!(
                        !final_integrand.contains_symbol(OrientationID::symbol()),
                        "explicit final assembly must have summed all selectors"
                    );
                    let without_global = final_integrand.replace(global_marker).with(1);
                    assert!(
                        !without_global.is_zero(),
                        "the subtraction fixture must be nonzero"
                    );
                    assert!(
                        (&final_integrand - Atom::var(global_marker) * without_global)
                            .expand()
                            .is_zero(),
                        "final assembly restores the outside global numerator exactly once"
                    );
                    finals.push(final_integrand);
                    parent = current;
                }
                Ok(finals)
            };

            let direct = build(graph.clone(), false)?;
            let projected = build(graph.clone(), true)?;
            // Test-only component expansion makes the independently constructed
            // expressions evaluable by one Arb stack. Production keeps all
            // numerator factors intact throughout CFF and UV construction.
            let normalize = |expression: Atom| {
                let expression = expression
                    .replace(global_marker)
                    .with(1)
                    .replace(GS.dim)
                    .with(4)
                    .replace(GS.dim_epsilon)
                    .with(0)
                    .replace(GS.m_uv_expansion)
                    .with(Atom::num(Rational::from((7, 5))))
                    .replace(GS.m_uv_vacuum)
                    .with(Atom::num(Rational::from((7, 5))))
                    .replace(function!(GS.tree_denom_wrapper, W_.x_))
                    .with(W_.x_)
                    .replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_))
                    .with(W_.d_)
                    .replace(function!(GS.ose, W_.mass_, W_.prop_))
                    .with(W_.prop_)
                    .replace(function!(GS.on_shell_energy, W_.a_, W_.prop_))
                    .with(Atom::var(W_.prop_).pow((1, 2)));
                let cooking = CookSettings::indices()
                    .with_mode(CookMode::ReversibleEncoding)
                    .with_representation_payloads(true, true);
                let value = SymbolicTensor::infer_indexed(
                    cooking
                        .try_cook(expression.as_view())
                        .expect("test-only index admission must succeed"),
                )
                .expect("test-only tensor admission must succeed")
                .contract(ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .expect("test-only contraction must succeed")
                .expand_dots()
                .expect("test-only component expansion must succeed");
                cooking.uncook(value.expression().as_view())
            };
            let expressions = direct
                .into_iter()
                .zip(projected)
                .flat_map(|(direct, projected)| [normalize(direct), normalize(projected)])
                .collect::<Vec<_>>();

            let rational = |numerator, denominator| {
                F::<ArbPrec>::from(&Rational::from((numerator, denominator)))
            };
            let loop_moms: LoopMomenta<F<ArbPrec>> = [
                ThreeMomentum::new(rational(31, 100), rational(-47, 100), rational(83, 100)),
                ThreeMomentum::new(rational(-19, 100), rational(37, 100), rational(61, 100)),
                ThreeMomentum::new(rational(43, 100), rational(29, 100), rational(-53, 100)),
            ]
            .into_iter()
            .take(depth)
            .collect();
            let external_moms: ExternalFourMomenta<F<ArbPrec>> = [
                [
                    rational(12, 5),
                    rational(11, 100),
                    rational(-8, 100),
                    rational(5, 100),
                ]
                .into(),
                [
                    rational(-12, 5),
                    rational(-11, 100),
                    rational(8, 100),
                    rational(-5, 100),
                ]
                .into(),
            ]
            .into_iter()
            .collect();
            let sample = MomentumSample {
                sample: BareMomentumSample {
                    loop_moms,
                    dual_loop_moms: None,
                    loop_mom_cache_id: 0,
                    loop_mom_base_cache_id: 0,
                    external_moms,
                    external_mom_cache_id: 0,
                    external_mom_base_cache_id: 0,
                    external_rotations: Vec::new(),
                    jacobian: rational(1, 1),
                    orientation: None,
                    parameterization_branch: None,
                },
            };
            let orientations = TiVec::<OrientationID, EdgeVec<Orientation>>::new();
            let orientation_filter = SubSet::full(orientations.len());
            let mut param_builder = graph.param_builder.clone();
            let (mut evaluator, _) = EvaluatorStack::new_explicit_sum_with_timings(
                &expressions,
                &param_builder,
                &[],
                None,
                &EvaluatorSettings::default(),
            )?;
            let input = <ArbPrec as GenericEvaluatorFloat>::get_parameters(
                &mut param_builder,
                (false, false),
                &graph,
                &sample,
                &[],
                &[],
                None,
                None,
                None,
            );
            let values = evaluator
                .evaluate(
                    input,
                    SingleOrAllOrientations::All {
                        all: &orientations,
                        filter: &orientation_filter,
                    },
                    &RuntimeSettings::default(),
                    &mut EvaluationMetaData::new_empty(),
                )?
                .into_iter()
                .map(|value| value.unwrap_real())
                .collect::<Vec<_>>();
            let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
            for (stage, [direct, projected]) in values.as_chunks::<2>().0.iter().enumerate() {
                let label = format!("depth {depth}, stage {}", stage + 1);
                assert!(
                    [&direct.re, &direct.im, &projected.re, &projected.im]
                        .into_iter()
                        .all(symbolica::domains::float::SingleFloat::is_finite),
                    "{label} must produce finite values: direct={direct:e}, projected={projected:e}"
                );
                let distance = (direct.clone() - projected.clone()).norm().re;
                let direct_norm = direct.clone().norm().re;
                let projected_norm = projected.clone().norm().re;
                let scale = if direct_norm > projected_norm {
                    direct_norm
                } else {
                    projected_norm
                };
                let relative_distance = if scale.is_zero() {
                    distance
                } else {
                    distance / scale
                };
                assert!(
                    relative_distance <= tolerance,
                    "{label} direct complete-CFF vs projected local-4D mismatch: direct={direct:e}, projected={projected:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn complete_self_energy_taylor_sum_matches_direct_3d_for_raised_lu_jets() -> Result<()> {
        test_initialise()?;
        let base_graph: Graph = dot!(
            digraph complete_self_energy_taylor_sum { graph [projector=1]
                num = 1
                edge [particle="scalar_1" num=1]
                node [num=1]

                v2 -> v3 [id=0 is_cut=0]
                v0 -> v1 [id=1 lmb_id=0 num="Q(1,spenso::mink(4,1))"]
                v0 -> v1 [id=2]
                v3 -> v0 [id=3 lmb_id=1 num="Q(3,spenso::mink(4,1))"]
                v1 -> v2 [id=4]
                v2 -> v3 [id=5]
            },
            "scalars"
        )?;
        assert_eq!(
            base_graph.loop_momentum_basis.edge_signatures[EdgeIndex(3)],
            base_graph.loop_momentum_basis.edge_signatures[EdgeIndex(4)],
            "the GL0-like cograph must expose a genuinely repeated outer channel"
        );

        let outer_factors = [
            "unit outer numerator",
            "factorized cubic outer numerator",
            "factorized affine cubic outer numerator",
        ];
        for outer_label in outer_factors {
            let mut graph = base_graph.clone();
            graph.underlying = graph.underlying.map_data_ref(
                |_, _, vertex| {
                    let mut vertex = vertex.clone();
                    if outer_label == "factorized affine cubic outer numerator"
                        && vertex.name.value == "v2"
                    {
                        let factor = GS.emr_mom(EdgeIndex(5), GS.cind(0))
                            + GS.emr_mom(EdgeIndex(0), GS.cind(0));
                        vertex.num.value = vertex
                            .num
                            .value
                            .with_checked_expression(vertex.num.value.expression() * factor)
                            .expect("scalar vertex factors preserve the source tensor interface");
                    }
                    vertex
                },
                |_, edge, _, data| {
                    data.map(|data| {
                        let mut data = data.clone();
                        let factor = match (outer_label, edge) {
                            ("factorized cubic outer numerator", EdgeIndex(3..=5)) => {
                                GS.emr_mom(edge, GS.cind(0))
                            }
                            ("factorized affine cubic outer numerator", EdgeIndex(3 | 5)) => {
                                GS.emr_mom(edge, GS.cind(0))
                            }
                            _ => Atom::one(),
                        };
                        data.num.value = data
                            .num
                            .value
                            .with_checked_expression(data.num.value.expression() * factor)
                            .expect("scalar edge factors preserve the source tensor interface");
                        data
                    })
                },
                |_, data| data.clone(),
            );
            let options = graph.denominator_only_cff_3d_expression_options();
            let numerator = graph.production_numerator_atom_for_full_3d_expression();
            let canonization = graph.get_esurface_canonization(&graph.loop_momentum_basis);
            let production = graph.generate_3d_expression_for_integrand(
                &[],
                &canonization,
                &options,
                Some(&numerator),
            )?;
            let lu_cut = graph
                .determine_raised_esurfaces_from_expression(&production.expression)
                .raised_groups
                .into_iter()
                .find(|group| {
                    group.max_occurence > 1
                        && group.esurface_ids.iter().any(|surface_id| {
                            !production.expression.surfaces.esurface_cache[*surface_id]
                                .external_shift
                                .is_empty()
                        })
                })
                .expect("the repeated outer channel must supply a physical raised LU surface");
            assert_eq!(
                lu_cut.max_occurence, 2,
                "the GL0-like cograph must expose LU orders one and two"
            );
            let mut cutset = CutSet::empty(graph.n_hedges());
            cutset.residue_selector.lu = Some(LuCutSelection {
                raised_group: lu_cut.clone(),
                cut_edge_alternatives: lu_cut
                    .esurface_ids
                    .iter()
                    .map(|surface_id| {
                        production.expression.surfaces.esurface_cache[*surface_id]
                            .energies
                            .clone()
                    })
                    .collect(),
            });
            let uv_filter = graph
                .get_edge_subgraph(EdgeIndex(1))
                .union(&graph.get_edge_subgraph(EdgeIndex(2)));
            let uv_subgraph = InternalSubGraph::cleaned_filter_optimist(uv_filter, graph.as_ref());
            let child_spinney = Spinney::with_scheme(
                uv_subgraph,
                &graph,
                &graph.loop_momentum_basis,
                ApproximationType::MUV,
                1,
            )?
            .expect("the self-energy bubble has a compatible sub-LMB");
            let orientation_pattern = OrientationPattern::default();

            let build_child = |mut route_graph: Graph,
                               route_cutset: &CutSet,
                               local_uv_cts_from_expanded_4d_integrands|
             -> Result<BTreeMap<CutCFFIndex, Atom>> {
                let settings = UVgenerationSettings {
                    generate_integrated: false,
                    local_uv_cts_from_expanded_4d_integrands,
                    ..Default::default()
                };
                let localizer = Localizer::new(
                    route_cutset,
                    OrientationProjection::exact_expression(
                        &production,
                        &options,
                        &orientation_pattern,
                        true,
                    ),
                );
                let mut root = Approximation::new(Spinney::empty(&route_graph));
                root.root(&mut route_graph, localizer, &settings)?;
                let mut child = Approximation::new(child_spinney.clone());
                child.simple_approx = Some(
                    root.simple_approx
                        .as_ref()
                        .expect("the root approximation is initialized")
                        .dependent(child.spinney.subgraph.clone()),
                );
                let vakint_settings = vakint::VakintSettings::default();
                child.compute_4d(
                    &route_graph,
                    &graph.model,
                    (crate::utils::vakint()?, &vakint_settings),
                    &root,
                    &settings,
                    &[],
                )?;
                // The complete Taylor value keeps the natural propagator
                // powers, factorized numerator, and physical edge owners.
                let reduced = child.reduced_subgraph(&root);
                let t_arg = route_graph
                    .numerator(&reduced, root.subgraph())?
                    .to_d_dim(GS.dim)?
                    .get_single_atom()
                    .expect("the scalar child numerator is available")
                    / route_graph.denominator(&reduced, &graph.model, |_| 1);
                let explicit_taylor_sum = route_graph
                    .uv_rescaled(
                        &reduced,
                        route_graph.n_loops(child.subgraph()),
                        child.lmb(),
                        child.lmb(),
                        &t_arg,
                    )
                    .series(GS.rescale, Atom::Zero, 0)
                    .expect("the scalar child Taylor series exists")
                    .to_atom()
                    .replace(GS.rescale)
                    .with(Atom::one());
                let cooking = CookSettings::indices()
                    .with_mode(CookMode::ReversibleEncoding)
                    .with_representation_payloads(true, true);
                let explicit_taylor_sum = SymbolicTensor::infer_indexed(
                    cooking.try_cook(explicit_taylor_sum.as_view())?,
                )?
                .contract(ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })?
                .to_dots()?;
                let explicit_taylor_sum =
                    cooking.uncook(explicit_taylor_sum.expression().as_view());
                let local_atom =
                    cooking.uncook(child.local(&route_graph)?.atom().expression().as_view());
                assert!(
                    (local_atom.collect_factors() + explicit_taylor_sum.collect_factors())
                        .is_zero(),
                    "the local counterterm must equal the negative independently reconstructed Taylor sum"
                );
                child.compute_3d(
                    &root,
                    &mut route_graph,
                    localizer,
                    &settings,
                    &mut Local4dProjectionContext::default(),
                )?;
                Ok(child.final_integrand(&route_graph)?.iter().collect())
            };
            let direct = build_child(graph.clone(), &cutset, false)?;
            let expanded = build_child(graph.clone(), &cutset, true)?;
            let expected_orders = BTreeSet::from([1, 2]);
            assert_eq!(
                direct
                    .keys()
                    .filter_map(|index| index.lu_cut_order)
                    .collect::<BTreeSet<_>>(),
                expected_orders,
                "the direct child must retain both raised LU orders"
            );
            assert_eq!(
                direct.keys().collect::<Vec<_>>(),
                expanded.keys().collect::<Vec<_>>(),
                "the two routes must finalize the same residue sectors"
            );

            let mass_squared = Atom::num(Rational::from((4, 9)));
            let m_uv = Atom::num(Rational::from((7, 5)));
            let base_spatial_momentum = |edge: EdgeIndex| match usize::from(edge) {
                1 => Atom::num(Rational::from((4, 3))),
                2 => Atom::num(Rational::from((-7, 12))),
                3..=5 => Atom::num(Rational::from((3, 4))),
                _ => Atom::Zero,
            };
            let scaled_on_shell_energy = |edge: EdgeIndex, rescale: Atom| {
                (mass_squared.clone() + (base_spatial_momentum(edge) * rescale).pow(2)).sqrt()
            };
            let representative =
                &production.expression.surfaces.esurface_cache[lu_cut.esurface_ids[0]];
            let root_energy_sum = representative
                .energies
                .iter()
                .map(|edge| scaled_on_shell_energy(*edge, Atom::one()))
                .fold(Atom::Zero, |sum, energy| sum + energy);
            let external_shift_coefficient = representative
                .external_shift
                .iter()
                .map(|(_, coefficient)| *coefficient)
                .sum::<i64>();
            assert_ne!(
                external_shift_coefficient, 0,
                "the selected raised LU surface must have a nonzero external shift"
            );
            let external_energy = -root_energy_sum / Atom::num(external_shift_coefficient);
            let external_edges = graph
                .external_momentum_edge_order()
                .into_iter()
                .collect::<BTreeSet<_>>();
            let scalarize = |expression: Atom| -> Result<Atom> {
                // Contract finite tensor components, including products of indexed
                // sums, without distributing the numerator. The independent oracle
                // below supplies its own coordinates and Arb jets; it shares tensor
                // contraction, but not EvaluatorStack lowering or parameter layout.
                let mut network = expression.parse_into_net()?;
                network.execute::<Sequential, SmallestDegree, _, _, _>(
                    &*TENSORLIB.read().unwrap(),
                    &*FUN_LIB,
                )?;
                Ok(match network.result_scalar()? {
                    ExecutionResult::One => Atom::one(),
                    ExecutionResult::Zero => Atom::Zero,
                    ExecutionResult::Val(value) => value.into_owned(),
                })
            };
            let rescale_expression = |mut expression: Atom| -> Result<Atom> {
                expression = expression.replace(GS.dim).with(4);
                let cooking = CookSettings::indices()
                    .with_mode(CookMode::ReversibleEncoding)
                    .with_representation_payloads(true, true);
                let value = SymbolicTensor::infer_indexed(cooking.try_cook(expression.as_view())?)?
                    .contract(ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })?
                    .expand_dots()?;
                expression = cooking.uncook(value.expression().as_view());
                let rescale = Atom::var(GS.rescale);
                let compact_minkowski = parse_lit!(spenso::mink(4));
                let time_direction =
                    function!(GS.delta_vec, GS.cind(0), compact_minkowski.as_view());
                expression = expression
                    .replace(function!(
                        GS.dot,
                        time_direction.as_view(),
                        time_direction.as_view()
                    ))
                    .with(Atom::one());
                for left in 0..graph.underlying.n_edges() {
                    let left = EdgeIndex(left);
                    let left_spatial = if !external_edges.contains(&left) {
                        base_spatial_momentum(left) * &rescale
                    } else {
                        Atom::Zero
                    };
                    for right in left.0..graph.underlying.n_edges() {
                        let right = EdgeIndex(right);
                        let right_spatial = if !external_edges.contains(&right) {
                            base_spatial_momentum(right) * &rescale
                        } else {
                            Atom::Zero
                        };
                        expression = expression
                            .replace(function!(
                                GS.dot,
                                GS.emr_vec(left, compact_minkowski.as_view()),
                                GS.emr_vec(right, compact_minkowski.as_view())
                            ))
                            .with(-&left_spatial * right_spatial);
                    }
                    expression = expression
                        .replace(function!(
                            GS.dot,
                            time_direction.as_view(),
                            GS.emr_vec(left, compact_minkowski.as_view())
                        ))
                        .with(Atom::Zero);
                }
                expression = expression
                    .replace(Atom::var(GS.m_uv_expansion))
                    .with(m_uv.clone())
                    .replace(Atom::var(GS.m_uv_vacuum))
                    .with(m_uv.clone())
                    .replace(Atom::var(GS.integrated_loop_scale))
                    .with(Atom::one())
                    .replace(function!(GS.tree_denom_wrapper, W_.x_))
                    .with(W_.x_)
                    .replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_))
                    .with(W_.d_);
                expression = scalarize(expression)?;
                for edge in 0..graph.underlying.n_edges() {
                    let edge = EdgeIndex(edge);
                    expression = expression
                        .replace(graph.underlying[edge].particle.mass_atom(&graph.model))
                        .with(mass_squared.clone().sqrt());
                    if external_edges.contains(&edge) {
                        expression = expression
                            .replace(GS.emr_mom(edge, GS.cind(0)))
                            .with(external_energy.clone());
                        for spatial_index in 1..=3 {
                            expression = expression
                                .replace(GS.emr_mom(edge, GS.cind(spatial_index)))
                                .with(Atom::Zero)
                                .replace(GS.emr_vec(edge, GS.cind(spatial_index)))
                                .with(Atom::Zero);
                        }
                    } else {
                        let on_shell_energy = scaled_on_shell_energy(edge, rescale.clone());
                        expression = expression
                            .replace(GS.emr_mom(edge, GS.cind(1)))
                            .with(base_spatial_momentum(edge) * &rescale)
                            .replace(GS.emr_vec(edge, GS.cind(1)))
                            .with(base_spatial_momentum(edge) * &rescale)
                            .replace(GS.ose(edge))
                            .with(on_shell_energy.clone())
                            .replace(cut_energy(edge))
                            .with(on_shell_energy);
                        for spatial_index in 2..=3 {
                            expression = expression
                                .replace(GS.emr_mom(edge, GS.cind(spatial_index)))
                                .with(Atom::Zero)
                                .replace(GS.emr_vec(edge, GS.cind(spatial_index)))
                                .with(Atom::Zero);
                        }
                    }
                }
                Ok(expression)
            };
            let eta = rescale_expression(representative.to_atom(&[]))?;
            assert!(
                eta.replace(GS.rescale).with(Atom::one()).expand().is_zero(),
                "the comparison point must lie on the selected raised LU surface"
            );
            let value_and_t_derivative = |expression: Atom| -> Result<[Atom; 2]> {
                let series = rescale_expression(expression)?
                    .series(GS.rescale, Atom::one(), 1)
                    .map_err(|error| eyre!("failed to build raised-LU child t jet: {error}"))?;
                Ok([
                    series
                        .coefficient(Rational::from(0))
                        .expect("requested coefficient is within series precision"),
                    series
                        .coefficient(Rational::from(1))
                        .expect("requested coefficient is within series precision"),
                ])
            };
            let evaluate_arb = |expression: Atom| -> Result<Complex<F<ArbPrec>>> {
                let expression = expression
                    .replace(function!(GS.on_shell_energy, W_.a_, W_.prop_))
                    .with(Atom::var(W_.prop_).pow((1, 2)));
                let parameters = [Atom::var(GS.pi)];
                let rational: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> = expression
                    .evaluator(&parameters)
                    .build()
                    .map_err(|error| eyre!("failed to build complete-child evaluator: {error}"))?;
                let mut arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
                    rational.map_coeff(&|coefficient| {
                        Complex::new(F::from(&coefficient.re), F::from(&coefficient.im))
                    });
                Ok(arb.evaluate_single(&[Complex::new(
                    F::<ArbPrec>::from_f64(0.0).pi(),
                    F::<ArbPrec>::from_f64(0.0),
                )]))
            };
            // One eighth of ArbPrec's requested precision permits substantial,
            // route-dependent loss while preserving a precision-scaled oracle.
            let tolerance = F(ArbPrec::default().epsilon()).sqrt().sqrt().sqrt();
            let eta_series = eta
                .series(GS.rescale, Atom::one(), 2)
                .map_err(|error| eyre!("failed to build raised-LU eta jet: {error}"))?;
            let eta_prime = evaluate_arb(
                eta_series
                    .coefficient(Rational::from(1))
                    .expect("requested coefficient is within series precision"),
            )?;
            let eta_second = evaluate_arb(
                eta_series
                    .coefficient(Rational::from(2))
                    .expect("requested coefficient is within series precision")
                    * Atom::num(2),
            )?;
            let combined_raised_residue =
                |route: &BTreeMap<CutCFFIndex, Atom>| -> Result<Complex<F<ArbPrec>>> {
                    let sum_order = |order| {
                        route
                            .iter()
                            .filter(|(index, _)| index.lu_cut_order == Some(order))
                            .map(|(_, expression)| expression)
                            .fold(Atom::Zero, |sum, expression| sum + expression)
                    };
                    let order_one = sum_order(1);
                    let order_two = sum_order(2);
                    assert!(
                        !order_one.is_zero() && !order_two.is_zero(),
                        "the fixed raised cut must retain nonzero order-one and order-two pieces"
                    );
                    let f_one = value_and_t_derivative(order_one)?;
                    let f_two = value_and_t_derivative(order_two)?;
                    Ok(evaluate_arb(f_one[0].clone())? / eta_prime.clone()
                        + evaluate_arb(f_two[1].clone())? / eta_prime.clone().pow(2)
                        - evaluate_arb(f_two[0].clone())? * eta_second.clone()
                            / eta_prime.clone().pow(3))
                };

            // The individual LU orders are representatives, not observables: replacing
            // f2 by f2 + eta*h and f1 by f1 - h leaves the complete raised residue
            // f1/eta' + f2'/eta'^2 - f2*eta''/eta'^3 invariant at eta = 0.  Compare the
            // fixed-Cutkosky physical residue only after summing every piece of each order.
            let direct_residue = combined_raised_residue(&direct)?;
            let expanded_residue = combined_raised_residue(&expanded)?;
            let distance = (direct_residue.clone() - expanded_residue.clone())
                .norm()
                .re;
            let scale = direct_residue
                .clone()
                .norm()
                .re
                .max(expanded_residue.clone().norm().re);
            let relative_distance = if scale.is_zero() {
                distance
            } else {
                distance / scale
            };
            assert!(
                relative_distance <= tolerance,
                "{outer_label} complete raised-LU residue mismatch: direct={direct_residue:e}, expanded={expanded_residue:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
            );

            // Exercise the production boundary which the symbolic comparison below bypasses:
            // forest output is tensor-preprocessed, lowered into an EvaluatorStack, and fed the
            // same first-order HyperDual loop-momentum jet as raised-LU pass one.  Construct the
            // independent Arb oracle directly from the generation LMB, so this remains a
            // comparison of two evaluation routes rather than two uses of the compiled evaluator.
            let production_rational =
                |numerator, denominator| Atom::num(Rational::from((numerator, denominator)));
            let base_loop_atoms = [
                [
                    production_rational(31, 100),
                    production_rational(-47, 100),
                    production_rational(83, 100),
                ],
                [
                    production_rational(-19, 100),
                    production_rational(37, 100),
                    production_rational(61, 100),
                ],
            ];
            let external_atoms = [[
                production_rational(12, 5),
                production_rational(11, 100),
                production_rational(-8, 100),
                production_rational(5, 100),
            ]];
            assert_eq!(
                graph.loop_momentum_basis.loop_edges.len(),
                base_loop_atoms.len()
            );
            assert_eq!(
                graph.loop_momentum_basis.ext_edges.len(),
                external_atoms.len()
            );

            let production_rescale = |mut expression: Atom| -> Result<Atom> {
                expression = expression
                    .replace(GS.dim)
                    .with(4)
                    .replace(GS.dim_epsilon)
                    .with(0)
                    .replace(GS.m_uv_expansion)
                    .with(production_rational(7, 5))
                    .replace(GS.m_uv_vacuum)
                    .with(production_rational(7, 5))
                    .replace(function!(GS.tree_denom_wrapper, W_.x_))
                    .with(W_.x_)
                    .replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_))
                    .with(W_.d_)
                    .replace(function!(GS.ose, W_.mass_, W_.prop_))
                    .with(W_.prop_)
                    .replace(function!(GS.on_shell_energy, W_.a_, W_.prop_))
                    .with(Atom::var(W_.prop_).pow((1, 2)));
                // Realize finite components without distributing the numerator.
                let cooking = CookSettings::indices()
                    .with_mode(CookMode::ReversibleEncoding)
                    .with_representation_payloads(true, true);
                let value = SymbolicTensor::infer_indexed(cooking.try_cook(expression.as_view())?)?
                    .contract(ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })?
                    .expand_dots()?;
                expression = cooking.uncook(value.expression().as_view());
                expression = scalarize(expression)?;
                let t = Atom::var(GS.rescale);
                let loop_components = (0..3)
                    .map(|component| {
                        base_loop_atoms
                            .iter()
                            .map(|momentum| &momentum[component] * &t)
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>();
                let external_components = (0..3)
                    .map(|component| {
                        external_atoms
                            .iter()
                            .map(|momentum| momentum[component + 1].clone())
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>();
                let external_temporal = external_atoms
                    .iter()
                    .map(|momentum| momentum[0].clone())
                    .collect::<Vec<_>>();
                for edge in 0..graph.underlying.n_edges() {
                    let edge = EdgeIndex(edge);
                    let signature = &graph.loop_momentum_basis.edge_signatures[edge];
                    let spatial = (0..3)
                        .map(|component| {
                            signature
                                .try_compute_momentum(
                                    &loop_components[component],
                                    &external_components[component],
                                )
                                .unwrap_or(Atom::Zero)
                        })
                        .collect::<Vec<_>>();
                    let on_shell_energy = spatial
                        .iter()
                        .fold(Atom::one(), |norm, component| norm + component.pow(2))
                        .sqrt();
                    let temporal = if signature.internal.iter().any(|sign| sign.is_sign()) {
                        on_shell_energy.clone()
                    } else {
                        signature
                            .external
                            .try_apply(&external_temporal)
                            .unwrap_or(Atom::Zero)
                    };
                    expression = expression
                        .replace(GS.ose(edge))
                        .with(on_shell_energy.clone())
                        .replace(cut_energy(edge))
                        .with(on_shell_energy)
                        .replace(GS.emr_mom(edge, GS.cind(0)))
                        .with(temporal);
                    for (component, spatial_component) in spatial.iter().enumerate() {
                        expression = expression
                            .replace(GS.emr_mom(edge, GS.cind(component + 1)))
                            .with(spatial_component.clone())
                            .replace(GS.emr_vec(edge, GS.cind(component + 1)))
                            .with(spatial_component.clone());
                    }
                }
                Ok(expression)
            };
            let production_jet = |expression: Atom| -> Result<[Complex<F<ArbPrec>>; 2]> {
                let series = production_rescale(expression)?
                    .series(GS.rescale, Atom::one(), 1)
                    .map_err(|error| {
                        eyre!("failed to build production-boundary Arb jet: {error}")
                    })?;
                Ok([
                    evaluate_arb(
                        series
                            .coefficient(Rational::from(0))
                            .expect("requested coefficient is within series precision"),
                    )?,
                    evaluate_arb(
                        series
                            .coefficient(Rational::from(1))
                            .expect("requested coefficient is within series precision"),
                    )?,
                ])
            };
            let production_expressions = [&direct, &expanded]
                .into_iter()
                .map(|route| {
                    route
                        .iter()
                        .find(|(index, _)| index.lu_cut_order == Some(2))
                        .expect("the production-boundary route has an order-two LU sector")
                        .1
                        .clone()
                        .replace(GS.dim)
                        .with(4)
                        .replace(GS.dim_epsilon)
                        .with(0)
                        .replace(GS.m_uv_expansion)
                        .with(production_rational(7, 5))
                        .replace(GS.m_uv_vacuum)
                        .with(production_rational(7, 5))
                        .replace(function!(GS.tree_denom_wrapper, W_.x_))
                        .with(W_.x_)
                        .replace(GS.den(W_.a_, W_.b_, W_.c_, W_.d_))
                        .with(W_.d_)
                        .replace(function!(GS.ose, W_.mass_, W_.prop_))
                        .with(W_.prop_)
                        .replace(function!(GS.on_shell_energy, W_.a_, W_.prop_))
                        .with(Atom::var(W_.prop_).pow((1, 2)))
                })
                .collect::<Vec<_>>();
            let expected_production_jets = production_expressions
                .iter()
                .cloned()
                .map(production_jet)
                .collect::<Result<Vec<_>>>()?;
            let arb_rational = |numerator, denominator| {
                F::<ArbPrec>::from(&Rational::from((numerator, denominator)))
            };
            let loop_moms: LoopMomenta<F<ArbPrec>> = [
                ThreeMomentum::new(
                    arb_rational(31, 100),
                    arb_rational(-47, 100),
                    arb_rational(83, 100),
                ),
                ThreeMomentum::new(
                    arb_rational(-19, 100),
                    arb_rational(37, 100),
                    arb_rational(61, 100),
                ),
            ]
            .into_iter()
            .collect();
            let external_moms: ExternalFourMomenta<F<ArbPrec>> = [[
                arb_rational(12, 5),
                arb_rational(11, 100),
                arb_rational(-8, 100),
                arb_rational(5, 100),
            ]
            .into()]
            .into_iter()
            .collect();
            let dual_t =
                HyperDual::new(simple_n_deriv_shape(1)).variable(0, F::<ArbPrec>::from_f64(1.0));
            let dual_loop_moms = loop_moms.rescale_with_hyper_dual(&dual_t, None);
            let sample = MomentumSample {
                sample: BareMomentumSample {
                    loop_moms,
                    dual_loop_moms: Some(dual_loop_moms),
                    loop_mom_cache_id: 0,
                    loop_mom_base_cache_id: 0,
                    external_moms,
                    external_mom_cache_id: 0,
                    external_mom_base_cache_id: 0,
                    external_rotations: Vec::new(),
                    jacobian: arb_rational(1, 1),
                    orientation: None,
                    parameterization_branch: None,
                },
            };
            // The complete factorized child is deliberately deeper than a normal unit-test
            // thread stack. Use the same 32 MiB worker size as UV profiling rather than flattening
            // the numerator before it reaches the production evaluator.
            let actual_production_jets = std::thread::scope(|scope| -> Result<_> {
                let worker = std::thread::Builder::new()
                    .name("raised-lu-production-boundary".to_owned())
                    .stack_size(32 * 1024 * 1024)
                    .spawn_scoped(scope, || -> Result<_> {
                        let orientations = TiVec::<OrientationID, EdgeVec<Orientation>>::new();
                        let orientation_filter = SubSet::full(orientations.len());
                        let mut param_builder = graph.param_builder.clone();
                        param_builder.initialize_duals(2);
                        let (mut production_evaluator, _) =
                            EvaluatorStack::new_explicit_sum_with_timings(
                                &production_expressions,
                                &param_builder,
                                &[],
                                Some(simple_n_deriv_shape(1)),
                                &EvaluatorSettings::default(),
                            )?;
                        let input = <ArbPrec as GenericEvaluatorFloat>::get_parameters(
                            &mut param_builder,
                            (false, false),
                            &graph,
                            &sample,
                            &[],
                            &[],
                            None,
                            None,
                            None,
                        );
                        production_evaluator.evaluate(
                            input,
                            SingleOrAllOrientations::All {
                                all: &orientations,
                                filter: &orientation_filter,
                            },
                            &RuntimeSettings::default(),
                            &mut EvaluationMetaData::new_empty(),
                        )
                    })?;
                worker
                    .join()
                    .map_err(|_| eyre!("raised-LU production-boundary worker panicked"))?
            })?;
            for (route, actual, expected) in ["direct 3D", "projected local 4D"]
                .into_iter()
                .zip(actual_production_jets)
                .zip(&expected_production_jets)
                .map(|((route, actual), expected)| (route, actual, expected))
            {
                let DualOrNot::Dual(actual) = actual else {
                    panic!("{route} order-two production evaluator did not return a HyperDual jet")
                };
                let actual = extract_t_derivatives_complex(actual);
                for (component, actual, expected) in ["f2", "f2 prime"]
                    .into_iter()
                    .zip(actual)
                    .zip(expected)
                    .map(|((component, actual), expected)| (component, actual, expected))
                {
                    let distance = (actual.clone() - expected.clone()).norm().re;
                    let scale = actual.clone().norm().re.max(expected.clone().norm().re);
                    let relative_distance = if scale.is_zero() {
                        distance
                    } else {
                        distance / scale
                    };
                    assert!(
                        relative_distance <= tolerance,
                        "{route} production-boundary {component} mismatch: actual={actual:e}, expected={expected:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
                    );
                }
            }

            let consistent_eta = production_rescale(representative.to_atom(&[]))?;
            let consistent_eta_series = consistent_eta
                .series(GS.rescale, Atom::one(), 2)
                .map_err(|error| eyre!("failed to build production-boundary eta jet: {error}"))?;
            let consistent_eta_prime = evaluate_arb(
                consistent_eta_series
                    .coefficient(Rational::from(1))
                    .expect("requested coefficient is within series precision"),
            )?;
            let consistent_eta_second = evaluate_arb(
                consistent_eta_series
                    .coefficient(Rational::from(2))
                    .expect("requested coefficient is within series precision")
                    * Atom::num(2),
            )?;
            let mut pass_two_evaluator =
                build_derivative_structure(2, -1, &EvaluatorSettings::default());
            for (route, jet) in ["direct 3D", "projected local 4D"]
                .into_iter()
                .zip(&expected_production_jets)
            {
                let actual = <ArbPrec as GenericEvaluatorFloat>::get_evaluator_single(
                    &mut pass_two_evaluator,
                )(&[
                    jet[0].clone(),
                    jet[1].clone(),
                    consistent_eta_prime.clone(),
                    consistent_eta_second.clone(),
                ]);
                let expected = jet[1].clone() / consistent_eta_prime.clone().pow(2)
                    - jet[0].clone() * &consistent_eta_second / consistent_eta_prime.clone().pow(3);
                let distance = (actual.clone() - expected.clone()).norm().re;
                let scale = actual.clone().norm().re.max(expected.clone().norm().re);
                let relative_distance = if scale.is_zero() {
                    distance
                } else {
                    distance / scale
                };
                assert!(
                    relative_distance <= tolerance,
                    "{route} production pass-two mismatch: actual={actual:e}, expected={expected:e}, relative delta={relative_distance:e}, tolerance={tolerance:e}"
                );
            }
        }
        Ok(())
    }
}
