//! End-to-end observable-sectored threshold subtraction on generated cross sections:
//! `e+ e- -> gamma* -> t t~ (g)` at NLO and NNLO with top-quark hemispheres or binned top
//! `cos theta`, and the massless `gamma* -> d d~ (g)` of the reference note's Figure (a) with
//! its thrust-axis selector. Boosted initial states move `cos theta` under the LU rescaling, which
//! probes sector switches between a residue and its counterterms and the jets of raised poles.

use std::f64::consts::FRAC_1_SQRT_2;
use std::slice;

use feynkit_generator::GenerationType;
use itertools::Itertools;
use linnet::half_edge::involution::{EdgeIndex, EdgeVec};
use spenso::algebra::complex::Complex;
use symbolica::domains::dual::{DualNumberStructure, HyperDual};

use super::sector_events::{SectorEventClassifier, SectorKey};
use super::{CrossSectionGraphTerm, CutEventBuilder};
use crate::DependentMomentaConstructor;
use crate::graph::{FeynmanGraph, Graph};
use crate::initialisation::test_initialise;
use crate::integrands::evaluation::EvaluationResult;
use crate::integrands::process::ProcessIntegrandImpl;
use crate::integrands::process::evaluators::{EvaluatorMethod, SingleOrAllOrientations};
use crate::integrands::process::{MomentumSpaceEvaluationInput, ProcessIntegrand};
use crate::model::Model;
use crate::momentum::sample::{LoopMomenta, MomentumSample};
use crate::momentum::{Rotation, RotationMethod, ThreeMomentum};
use crate::observables::{EventProcessingRuntime, HistogramBinPosition};
use crate::processes::threshold_counterterms::{
    ThresholdCountertermOrigin, ThresholdCountertermSide,
};
use crate::processes::{CrossSection, CutGroupId, ProcessDefinition};
use crate::settings::global::GenerationSettings;
use crate::settings::runtime::StabilityLevelSetting;
use crate::settings::{GlobalSettings, RuntimeSettings};
use crate::subtraction::lu_counterterm::{SectorCountertermWeight, ThresholdCountertermWeights};
use crate::subtraction::observable_sector::{EsurfaceValues, GuardedSectorWeights};
use crate::utils::hyperdual_utils::{DualOrNot, mixed_derivative_shape, new_constant};
use crate::utils::{F, f128, load_generic_model};

const EPEM_TTX_DOT: &str = include_str!(
    "../../../../../../tests/resources/graphs/observable_sectors/epem_a_ttx_double_triangle.dot"
);
const EPEM_TTX_NNLO_LADDER_DOT: &str = include_str!(
    "../../../../../../tests/resources/graphs/observable_sectors/epem_a_ttx_nnlo_ladder.dot"
);
const EPEM_TTX_NNLO_SELF_ENERGY_DOT: &str = include_str!(
    "../../../../../../tests/resources/graphs/observable_sectors/epem_a_ttx_nnlo_self_energy.dot"
);
const PAPER_DOUBLE_TRIANGLE_DOT: &str =
    include_str!("../../../../../../tests/resources/graphs/paper_figure_b1_double_triangle.dot");

const E_CM: f64 = 500.0;
/// The magnitude of the sampled loop momenta: LU rescales them onto each cut, and points of the
/// order of `E_cm` keep the LU h-function away from underflow.
const SCALE: f64 = 200.0;
/// The binned top `cos theta` partition observable.
const TOP_COS: &str = "top_cos";
/// The energy and momentum of the boosted initial states.
const BOOSTED_ENERGY: f64 = 1000.0;
const BOOST: [f64; 3] = [0.0, 0.0, -200.0];

/// The initial state of a fixture.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Beams {
    /// `e+` along `+z`, `e-` along `-z`.
    ElectronPositron,
    /// [`Self::ElectronPositron`] of unequal energies, with total momentum [`BOOST`].
    BoostedElectronPositron,
    /// A virtual photon at rest.
    VirtualPhoton,
    /// A virtual photon of energy [`BOOSTED_ENERGY`] and momentum [`BOOST`].
    BoostedVirtualPhoton,
}

impl Beams {
    fn kinematics(self) -> &'static str {
        match self {
            Self::ElectronPositron => {
                r#"momenta = [[250.0, 0.0, 0.0, 250.0], [250.0, 0.0, 0.0, -250.0]]
helicities = ["summed_averaged", "summed_averaged"]"#
            }
            Self::BoostedElectronPositron => {
                r#"momenta = [[400.0, 0.0, 0.0, 400.0], [600.0, 0.0, 0.0, -600.0]]
helicities = ["summed_averaged", "summed_averaged"]"#
            }
            Self::VirtualPhoton => {
                r#"momenta = [[500.0, 0.0, 0.0, 0.0]]
helicities = ["summed_averaged"]"#
            }
            Self::BoostedVirtualPhoton => {
                r#"momenta = [[1000.0, 0.0, 0.0, -200.0]]
helicities = ["summed_averaged"]"#
            }
        }
    }

    /// The invariant mass of the initial state.
    fn e_cm(self) -> f64 {
        match self {
            Self::ElectronPositron | Self::VirtualPhoton => E_CM,
            Self::BoostedElectronPositron | Self::BoostedVirtualPhoton => {
                (BOOSTED_ENERGY.powi(2) - BOOST[2].powi(2)).sqrt()
            }
        }
    }

    /// The incoming particle that `cos theta_t` is measured against. It moves along `-z`.
    fn reference_pdg(self) -> isize {
        match self {
            Self::ElectronPositron | Self::BoostedElectronPositron => 11,
            Self::VirtualPhoton | Self::BoostedVirtualPhoton => 22,
        }
    }
}

/// The event classification defining the sectors.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Observable {
    Inclusive,
    /// The selector `cos theta_t > 0`, with `theta_t` the angle between the top and the electron
    /// or the boosted photon.
    Forward,
    /// The selector `cos theta_t < 0`.
    Backward,
    /// The selector `p_t^z > 0`, usable for a virtual photon at rest.
    ForwardPz,
    /// The selector `|cos theta_T| < 1/sqrt(2)` for the thrust axis `T` of at most three massless
    /// partons, which points along the hardest one: `|eta| < artanh(1/sqrt(2))` for its
    /// pseudo-rapidity.
    CentralThrust,
    /// No selector, and a partition observable binning `cos theta_t` in `[-1, 1]` uniformly.
    TopCosBins(usize),
}

impl Observable {
    fn settings(self, beams: Beams) -> String {
        let beam_pdg = beams.reference_pdg();
        let top_cos_theta = |rest: &str| {
            format!(
                r#"
[quantities.top_cos_theta]
type = "particle"
pdgs = [6]
quantity = "CosTheta"
beam_pdg = {beam_pdg}
{rest}
"#
            )
        };
        let hemisphere = |bound: &str| {
            top_cos_theta(&format!(
                r#"
[selectors.top_hemisphere]
quantity = "top_cos_theta"
selector = "value_range"
entry_selection = "leading_only"
{bound}
"#
            ))
        };
        match self {
            Self::Inclusive => String::new(),
            Self::Forward => hemisphere("min = 0.0"),
            Self::Backward => hemisphere("max = 0.0"),
            Self::ForwardPz => r#"
[quantities.top_pz]
type = "particle"
pdgs = [6]
quantity = "Pz"

[selectors.top_hemisphere]
quantity = "top_pz"
selector = "value_range"
entry_selection = "leading_only"
min = 0.0
"#
            .to_string(),
            Self::CentralThrust => format!(
                r#"
[quantities.hardest_parton_eta]
type = "particle"
pdgs = [1, -1, 21]
quantity = "eta"
ordering = "Energy"

[selectors.central_thrust]
quantity = "hardest_parton_eta"
selector = "value_range"
entry_selection = "leading_only"
min = {min}
max = {max}
"#,
                min = -FRAC_1_SQRT_2.atanh(),
                max = FRAC_1_SQRT_2.atanh(),
            ),
            Self::TopCosBins(bins) => top_cos_theta(&format!(
                r#"
[observables.{TOP_COS}]
quantity = "top_cos_theta"
x_min = -1.0
x_max = 1.0
n_bins = {bins}
include_upper_edge = true
"#
            )),
        }
    }
}

/// How the threshold singularities of the residues are treated.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Subtraction {
    /// Observable-sectored counterterms with the default boundary guard and an optional Eq. (5)
    /// scale.
    Sectors(Option<f64>),
    /// Observable-sectored counterterms with sharp sector boundaries, `boundary_guard = [0, 0]`.
    Sharp,
    /// The generated counterterms of every threshold, including those that are cuts.
    Static,
    /// No threshold counterterm.
    None,
}

const SUBTRACTIONS: [Subtraction; 4] = [
    Subtraction::Sectors(None),
    Subtraction::Sharp,
    Subtraction::Static,
    Subtraction::None,
];

fn runtime_settings(
    beams: Beams,
    observable: Observable,
    subtraction: Subtraction,
) -> RuntimeSettings {
    let mut runtime: RuntimeSettings = toml::from_str(&format!(
        r#"
[kinematics]
e_cm = {e_cm}

[kinematics.externals]
type = "constant"

[kinematics.externals.data]
{kinematics}

[general]
evaluator_method = "SingleParametric"
mu_r = {e_cm}
m_uv = {e_cm}
generate_events = true
{observable}
"#,
        e_cm = beams.e_cm(),
        kinematics = beams.kinematics(),
        observable = observable.settings(beams),
    ))
    .unwrap();
    runtime.stability.rotation_axis.clear();
    runtime.stability.levels = vec![StabilityLevelSetting::default_double()];
    let sectors = &mut runtime.subtraction.observable_sectors;
    match subtraction {
        Subtraction::Sectors(scale) => {
            sectors.enabled = true;
            sectors.multichannel_scale = scale;
        }
        Subtraction::Sharp => {
            sectors.enabled = true;
            sectors.boundary_guard = Some([0.0, 0.0]);
        }
        Subtraction::Static => {}
        Subtraction::None => runtime.subtraction.disable_threshold_subtraction = true,
    }
    runtime
}

fn generation_settings() -> GenerationSettings {
    let mut settings = GenerationSettings::default();
    settings.uv.generate_integrated = false;
    settings.evaluator.compile = false;
    settings.threshold_subtraction.skip_thresholds_that_are_cuts = false;
    settings.threshold_subtraction.check_esurface_at_generation = false;
    settings
}

fn nnlo_generation_settings() -> GenerationSettings {
    let mut settings = generation_settings();
    settings.uv.subtract_uv = false;
    settings.uv.softct = false;
    settings
        .threshold_subtraction
        .generate_observable_sector_variants = true;
    settings
}

fn generation_pool() -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .stack_size(256 * 1024 * 1024)
        .build()
        .unwrap()
}

/// The note's Figure (a) double triangle with paired external photons and `quark` lines.
fn virtual_photon_dot(quark: &str) -> String {
    PAPER_DOUBLE_TRIANGLE_DOT
        .replace("particle=d", &format!("particle={quark}"))
        .replace(
            "  projector",
            &format!("  final_state = \"{quark},{quark}~|{quark},{quark}~,g\"\n  projector"),
        )
        .replace("[id=0 particle=a]", "[id=0 particle=a is_cut=\"1\"]")
        .replace("[id=1 particle=a]", "[id=1 particle=a is_cut=\"1\"]")
}

/// One evaluation: the integrand, the cuts whose events passed the selectors and, for a
/// partition observable, the summed event weights of its bins.
#[derive(Clone, Debug)]
struct Evaluation {
    value: Complex<F<f64>>,
    accepted_cuts: Vec<usize>,
    bins: Vec<f64>,
}

/// A generated cross section and its model.
struct Fixture {
    beams: Beams,
    /// The bin count of the configured partition observable.
    partition_bins: usize,
    cross_section: CrossSection,
    model: Model,
}

impl Fixture {
    fn build(dot: &str, beams: Beams) -> Self {
        Self::build_with(dot, beams, generation_settings())
    }

    fn build_with(dot: &str, beams: Beams, generation: GenerationSettings) -> Self {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let graph = Graph::from_dot(dot, &model).unwrap().remove(0);
        let runtime = runtime_settings(beams, Observable::Inclusive, Subtraction::Static);
        let pool = generation_pool();
        let definition = ProcessDefinition::from_graph_list(
            slice::from_ref(&graph),
            GenerationType::CrossSection,
            &model,
        )
        .unwrap();
        let mut cross_section =
            CrossSection::from_graph_list("observable_sectors".to_string(), vec![graph]).unwrap();
        cross_section
            .preprocess(&model, &definition, &generation, (&runtime).into(), &pool)
            .unwrap();
        let definition =
            ProcessDefinition::from_cross_section_graphs(&cross_section.supergraphs, &model)
                .unwrap();
        cross_section
            .build_integrand(
                &model,
                &definition,
                &GlobalSettings {
                    generation,
                    ..Default::default()
                },
                (&runtime).into(),
                &pool,
            )
            .unwrap();
        Self {
            beams,
            partition_bins: 0,
            cross_section,
            model,
        }
    }

    fn integrand(&mut self) -> &mut ProcessIntegrand {
        self.cross_section.integrand.as_mut().unwrap()
    }

    fn try_configure_raw(&mut self, settings: RuntimeSettings) -> eyre::Result<()> {
        let model = self.model.clone();
        let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
            panic!("a cross section builds a cross-section integrand");
        };
        integrand.settings = settings;
        integrand.warm_up(&model)
    }

    fn try_configure(
        &mut self,
        observable: Observable,
        subtraction: Subtraction,
    ) -> eyre::Result<()> {
        self.partition_bins = match observable {
            Observable::TopCosBins(bins) => bins,
            _ => 0,
        };
        self.try_configure_raw(runtime_settings(self.beams, observable, subtraction))
    }

    fn configure(&mut self, observable: Observable, subtraction: Subtraction) {
        self.try_configure(observable, subtraction).unwrap();
    }

    fn settings(&mut self) -> RuntimeSettings {
        let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
            panic!("a cross section builds a cross-section integrand");
        };
        integrand.settings.clone()
    }

    /// The resolved observable-sector plan of the graph, when sectors are enabled.
    fn plan_report(&mut self) -> Option<String> {
        let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
            panic!("a cross section builds a cross-section integrand");
        };
        integrand.data.graph_terms[0]
            .observable_sectors
            .as_ref()
            .map(|runtime| runtime.plan_report())
    }

    /// How many threshold-counterterm variants were generated for observable sectors only.
    fn observable_sector_variant_count(&mut self) -> usize {
        let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
            panic!("a cross section builds a cross-section integrand");
        };
        integrand.data.graph_terms[0]
            .counterterm
            .metadata_registry
            .iter()
            .flat_map(|registry| &registry.variants)
            .filter(|variant| {
                !variant.associations.is_empty()
                    && variant.associations.iter().all(|association| {
                        association.origin == ThresholdCountertermOrigin::ObservableSector
                    })
            })
            .count()
    }

    /// Evaluate at spatial loop momenta given in loop-basis order, which may fail numerically.
    fn evaluate_unchecked(
        &mut self,
        loop_momenta: &[[f64; 3]],
        use_arb_prec: bool,
    ) -> EvaluationResult {
        let input = MomentumSpaceEvaluationInput {
            loop_momenta: loop_momenta
                .iter()
                .map(|[x, y, z]| ThreeMomentum::new(F(*x), F(*y), F(*z)))
                .collect(),
            integrator_weight: F(1.0),
            graph_id: Some(0),
            group_id: None,
            orientation: None,
            channel_id: None,
        };
        let model = self.model.clone();
        self.integrand()
            .evaluate_momentum_configuration(&model, &input, use_arb_prec)
            .unwrap()
    }

    fn evaluate_slice(&mut self, loop_momenta: &[[f64; 3]], use_arb_prec: bool) -> Evaluation {
        let settings = self.settings();
        let result = self.evaluate_unchecked(loop_momenta, use_arb_prec);
        assert!(
            !result.evaluation_metadata.is_nan,
            "evaluation failed: {:?}",
            result.evaluation_metadata.threshold_counterterm_error
        );
        let events = result
            .event_groups
            .iter()
            .flat_map(|group| group.iter())
            .collect::<Vec<_>>();
        let mut accepted_cuts = events
            .iter()
            .map(|event| event.cut_info.cut_id)
            .collect::<Vec<_>>();
        accepted_cuts.sort_unstable();
        accepted_cuts.dedup();
        let mut bins = vec![0.0; self.partition_bins];
        if settings.observables.contains_key(TOP_COS) {
            let runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
            for event in events {
                let observable_event = event.to_observable_event().unwrap();
                let entries = runtime
                    .event_classifier(&observable_event)
                    .classify(TOP_COS)
                    .unwrap()
                    .unwrap_or_default();
                for entry in entries {
                    if let HistogramBinPosition::InRange(bin) = entry.position {
                        bins[bin] += event.weight.re.0;
                    }
                }
            }
        }
        Evaluation {
            value: result.integrand_result,
            accepted_cuts,
            bins,
        }
    }

    /// Evaluate in double precision at spatial loop momenta given in loop-basis order.
    fn evaluate(&mut self, loop_momenta: [[f64; 3]; 2]) -> Evaluation {
        self.evaluate_slice(&loop_momenta, false)
    }

    /// Evaluate in arbitrary precision, which resolves the cancellations of infrared limits.
    fn evaluate_precise(&mut self, loop_momenta: [[f64; 3]; 2]) -> Evaluation {
        self.evaluate_slice(&loop_momenta, true)
    }

    /// The top-quark mass.
    fn top_mass(&self) -> f64 {
        let graph = &self.cross_section.supergraphs[0].graph;
        graph.get_real_mass_vector::<f64>(&self.model)[EdgeIndex::from(EPEM_LEFT_TTX[0])].0
    }

    /// The edges crossed by every selected cut, by cut id.
    fn cut_edges(&self) -> Vec<Vec<usize>> {
        let graph = &self.cross_section.supergraphs[0];
        graph
            .cuts
            .iter()
            .map(|cut| {
                let mut edges = graph
                    .graph
                    .iter_edges_of(&cut.cut)
                    .map(|(_, edge, _)| edge.0)
                    .collect::<Vec<_>>();
                edges.sort_unstable();
                edges
            })
            .collect()
    }

    fn cut_id(&self, edges: &[usize]) -> usize {
        self.cut_edges()
            .iter()
            .position(|cut| cut == edges)
            .unwrap_or_else(|| panic!("no cut crosses {edges:?}"))
    }
}

/// `a + b`.
fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale(a: [f64; 3], factor: f64) -> [f64; 3] {
    a.map(|component| component * factor)
}

/// The energy of a particle of momentum `p`.
fn energy(p: [f64; 3], mass: f64) -> f64 {
    (p.iter().map(|x| x * x).sum::<f64>() + mass * mass).sqrt()
}

/// The top momentum on the ray from `start` along `direction` that leaves the pair energy
/// [`BOOSTED_ENERGY`] when the antitop carries the rest of [`BOOST`]. The energy of the pair must
/// be smaller at `start`.
fn on_shell_top(start: [f64; 3], direction: [f64; 3], mass: f64) -> [f64; 3] {
    let at = |radius: f64| add(start, scale(direction, radius));
    let (mut inside, mut outside) = (0.0, BOOSTED_ENERGY / energy(direction, 0.0));
    for _ in 0..200 {
        let middle = 0.5 * (inside + outside);
        let top = at(middle);
        let antitop = add(BOOST, scale(top, -1.0));
        if energy(top, mass) + energy(antitop, mass) < BOOSTED_ENERGY {
            inside = middle;
        } else {
            outside = middle;
        }
    }
    at(outside)
}

/// `cos theta_t` of a top of momentum `p` about the incoming particle along `-z`.
fn cos_theta(p: [f64; 3]) -> f64 {
    -p[2] / energy(p, 0.0)
}

/// The unit vector in the `x`-`z` plane at `cos theta_t = cos`.
fn at_cos_theta(cos: f64) -> [f64; 3] {
    [(1.0 - cos * cos).sqrt(), 0.0, -cos]
}

/// Minus the antitop momentum, which LU rescales, of an on-shell pair whose top is at
/// `cos theta_t = cos`.
fn minus_antitop(mass: f64, cos: f64) -> [f64; 3] {
    add(
        on_shell_top([0.0; 3], at_cos_theta(cos), mass),
        scale(BOOST, -1.0),
    )
}

/// The values in scientific notation.
fn scientific(values: &[f64]) -> String {
    values
        .iter()
        .map(|value| format!("{value:+.3e}"))
        .collect::<Vec<_>>()
        .join(" ")
}

/// Check that two scans agree to the precision of their differently ordered sums.
fn assert_agree(left: &[f64], right: &[f64]) {
    for (left, right) in left.iter().zip(right) {
        assert!(
            (left - right).abs() <= 1e-9 * left.abs().max(right.abs()),
            "{left:e} differs from {right:e}"
        );
    }
}

/// The values of `(lambda, value)` pairs.
fn values(points: &[(f64, f64)]) -> Vec<f64> {
    points.iter().map(|(_, value)| *value).collect()
}

/// Least-squares slope of `log |value|` against `log lambda`.
fn log_log_slope(points: &[(f64, f64)]) -> f64 {
    let logs = points
        .iter()
        .map(|(lambda, value)| (lambda.ln(), value.abs().ln()))
        .collect::<Vec<_>>();
    let count = logs.len() as f64;
    let mean_x = logs.iter().map(|(x, _)| x).sum::<f64>() / count;
    let mean_y = logs.iter().map(|(_, y)| y).sum::<f64>() / count;
    let covariance = logs
        .iter()
        .map(|(x, y)| (x - mean_x) * (y - mean_y))
        .sum::<f64>();
    let variance = logs.iter().map(|(x, _)| (x - mean_x).powi(2)).sum::<f64>();
    covariance / variance
}

/// [`log_log_slope`] of the differences of successive `(lambda, value)` pairs: the scaling of the
/// singular part `b / lambda^p` of `value = a + b / lambda^p`, independent of its finite part `a`.
fn singular_log_log_slope(points: &[(f64, f64)]) -> f64 {
    let differences = points
        .windows(2)
        .map(|pair| (pair[1].0, pair[1].1 - pair[0].1))
        .collect::<Vec<_>>();
    log_log_slope(&differences)
}

// ---------------------------------------------------------------------------------------------
// e+ e- -> gamma* -> t t~ (g): loop 0 is the gluon (edge 7, K0) and loop 1 the top line entering
// the left photon vertex (edge 6, K1). The left t t~ cut {3, 6} has its top along K1, the right
// t t~ cut {4, 5} along K1 + K0, and the t t~ g cuts {3, 5, 7} and {4, 6, 7} along K1 and
// K1 + K0. In the residue of {3, 6} the threshold of {4, 5} lies at |K1 + K0| = |K1|. The
// electron moves along -z, so cos theta_t = -p_t^z / |p_t|.
// ---------------------------------------------------------------------------------------------

/// The top momentum of the left t t~ cut, at `cos theta_t = 0.8`.
const TOP_LEFT: [f64; 3] = [0.6 * SCALE, 0.0, -0.8 * SCALE];

/// A point at relative distance `delta` from the hard `|K1 + K0| = |K1|` threshold, with the top
/// of the right t t~ cut at `cos theta_t = cos_right`.
fn threshold_point(delta: f64, cos_right: f64) -> [[f64; 3]; 2] {
    let sin_right = (1.0 - cos_right * cos_right).sqrt();
    let top_right = scale([sin_right * SCALE, 0.0, -cos_right * SCALE], 1.0 + delta);
    [add(top_right, scale(TOP_LEFT, -1.0)), TOP_LEFT]
}

/// [`threshold_point`] with the right t t~ cut in the opposite hemisphere, `cos theta_t = -0.8`.
fn hard_threshold_point(delta: f64) -> [[f64; 3]; 2] {
    threshold_point(delta, -0.8)
}

/// A soft-gluon point `K0 = lambda K0_hat`.
fn soft_gluon_point(lambda: f64) -> [[f64; 3]; 2] {
    [
        scale([0.3 * SCALE, 0.5 * SCALE, -0.2 * SCALE], lambda),
        TOP_LEFT,
    ]
}

const EPEM_LEFT_TTX: [usize; 2] = [3, 6];
const EPEM_RIGHT_TTX: [usize; 2] = [4, 5];
const DELTAS: [f64; 5] = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6];

/// `delta * f(w)` along a ray approaching a threshold, for every subtraction.
fn threshold_scan(
    fixture: &mut Fixture,
    observable: Observable,
    point: impl Fn(f64) -> [[f64; 3]; 2],
    component: impl Fn(&Evaluation) -> f64,
) -> Vec<(Subtraction, Vec<f64>)> {
    SUBTRACTIONS
        .iter()
        .map(|&subtraction| {
            fixture.configure(observable, subtraction);
            let scaled = DELTAS
                .iter()
                .map(|&delta| delta * component(&fixture.evaluate(point(delta))))
                .collect::<Vec<_>>();
            println!(
                "  {observable:?} {subtraction:?}: delta * w = {}",
                scientific(&scaled)
            );
            (subtraction, scaled)
        })
        .collect()
}

/// Check that subtracted scans vanish linearly while the unsubtracted one keeps its pole.
fn assert_threshold_pole_cancels(scans: &[(Subtraction, Vec<f64>)]) {
    let unsubtracted = &scans
        .iter()
        .find(|(subtraction, _)| *subtraction == Subtraction::None)
        .unwrap()
        .1;
    let pole = unsubtracted[4];
    assert!(
        pole != 0.0 && (unsubtracted[3] - pole).abs() < 1e-3 * pole.abs(),
        "without counterterms delta * w approaches the pole residue, got {unsubtracted:?}"
    );
    for (subtraction, scaled) in scans {
        if *subtraction == Subtraction::None {
            continue;
        }
        assert!(
            scaled[4].abs() < 1e-4 * pole.abs() && (scaled[4] / scaled[2]).abs() < 0.02,
            "{subtraction:?} leaves a threshold pole: {scaled:?}"
        );
    }
}

/// `(lambda, Re w)` along an infrared ray, evaluated in arbitrary precision.
fn infrared_scan(
    fixture: &mut Fixture,
    observable: Observable,
    subtraction: Subtraction,
    point: impl Fn(f64) -> [[f64; 3]; 2],
) -> Vec<(f64, f64)> {
    const LAMBDAS: [f64; 4] = [1e-2, 1e-3, 1e-4, 1e-5];
    fixture.configure(observable, subtraction);
    LAMBDAS
        .iter()
        .map(|&lambda| (lambda, fixture.evaluate_precise(point(lambda)).value.re.0))
        .collect()
}

fn real_part(evaluation: &Evaluation) -> f64 {
    evaluation.value.re.0
}

#[test]
fn observable_sector_massive_hard_threshold_pole_cancels_in_each_hemisphere() {
    let mut fixture = Fixture::build(EPEM_TTX_DOT, Beams::ElectronPositron);
    let left = fixture.cut_id(&EPEM_LEFT_TTX);
    let right = fixture.cut_id(&EPEM_RIGHT_TTX);
    for (observable, active, inactive) in [
        (Observable::Forward, left, right),
        (Observable::Backward, right, left),
    ] {
        fixture.configure(observable, Subtraction::Sectors(None));
        let accepted = fixture.evaluate(hard_threshold_point(1e-6)).accepted_cuts;
        assert!(accepted.contains(&active) && !accepted.contains(&inactive));
        assert_threshold_pole_cancels(&threshold_scan(
            &mut fixture,
            observable,
            hard_threshold_point,
            real_part,
        ));
    }
    // Inclusively both t t~ cuts are in the sector: their poles cancel between the residues and
    // no counterterm is applied.
    let inclusive = threshold_scan(
        &mut fixture,
        Observable::Inclusive,
        hard_threshold_point,
        real_part,
    );
    assert_agree(&inclusive[0].1, &inclusive[3].1);
    assert_agree(&inclusive[1].1, &inclusive[3].1);
    let report = fixture.plan_report();
    assert!(report.is_none(), "unsubtracted runs build no sector plan");
    fixture.configure(Observable::Inclusive, Subtraction::Sectors(None));
    let report = fixture.plan_report().unwrap();
    println!("{report}");
    assert!(report.contains("boundary_guard") && report.contains("family 0"));
    assert!(report.contains("one family per set of compatible cuts"));
    assert!(report.contains("after the orientation filter"));
}

#[test]
fn observable_sector_massive_soft_limit_keeps_one_sector_without_counterterms() {
    let mut fixture = Fixture::build(EPEM_TTX_DOT, Beams::ElectronPositron);
    fixture.configure(Observable::Backward, Subtraction::Sectors(None));
    let backward = fixture.evaluate(soft_gluon_point(1e-5));
    assert!(backward.accepted_cuts.is_empty() && backward.value.re.0 == 0.0);
    fixture.configure(Observable::Forward, Subtraction::Sectors(None));
    assert_eq!(
        fixture.evaluate(soft_gluon_point(1e-5)).accepted_cuts,
        [0, 1, 2, 3],
        "a soft gluon puts every cut in the forward hemisphere"
    );
    for observable in [
        Observable::Forward,
        Observable::Inclusive,
        Observable::TopCosBins(2),
    ] {
        let scans = SUBTRACTIONS.map(|subtraction| {
            let points = infrared_scan(&mut fixture, observable, subtraction, soft_gluon_point);
            let slope = log_log_slope(&points);
            println!(
                "  {observable:?} {subtraction:?}: Re w = {} slope {slope:.4}",
                scientific(&values(&points)),
            );
            (points, slope)
        });
        let [sectors, sharp, fixed, unsubtracted] = &scans;
        // The sector holds every cut: no counterterm, and the residues cancel to lambda^-1.
        assert_agree(&values(&sectors.0), &values(&unsubtracted.0));
        assert_agree(&values(&sharp.0), &values(&unsubtracted.0));
        assert!((sectors.1 + 1.0).abs() < 0.02, "soft slope {}", sectors.1);
        assert!(
            (fixed.1 + 2.0).abs() < 0.02,
            "static soft slope {}",
            fixed.1
        );
    }
}

#[test]
fn observable_sector_partition_bins_cancel_hard_threshold_poles_per_bin() {
    let mut fixture = Fixture::build(EPEM_TTX_DOT, Beams::ElectronPositron);
    for bins in [2, 4] {
        let observable = Observable::TopCosBins(bins);
        // cos theta_t = 0.8 and -0.8 lie in the first and last bins.
        for bin in [0, bins - 1] {
            println!("{bins} bins, bin {bin}:");
            assert_threshold_pole_cancels(&threshold_scan(
                &mut fixture,
                observable,
                hard_threshold_point,
                |evaluation| evaluation.bins[bin],
            ));
        }
        // The bins hold every event, so their sum is the integrand.
        fixture.configure(observable, Subtraction::Sectors(None));
        let evaluation = fixture.evaluate(hard_threshold_point(1e-4));
        assert_agree(
            &[evaluation.bins.iter().sum::<f64>()],
            &[evaluation.value.re.0],
        );
    }
}

/// `max(|F|, |B|, |F + B|, |F - B|)` of the two-bin `cos theta_t` partition at the threshold
/// point whose right t t~ top sits at `cos theta_t = g`, a distance `g` from the bin boundary,
/// at threshold distance `|g|`.
fn switch_probe(fixture: &mut Fixture, g: f64) -> f64 {
    let evaluation = fixture.evaluate(threshold_point(g.abs(), g));
    let [backward, forward] = [evaluation.bins[0], evaluation.bins[1]];
    [forward, backward, forward + backward, forward - backward]
        .into_iter()
        .map(f64::abs)
        .fold(0.0, f64::max)
}

#[test]
fn observable_sector_switch_probe_is_bounded_at_rest() {
    let mut fixture = Fixture::build(EPEM_TTX_DOT, Beams::ElectronPositron);
    const GS: [f64; 5] = [1e-4, 1e-5, 1e-6, 1e-7, 1e-8];
    let mut scans = Vec::new();
    for subtraction in [Subtraction::Sectors(None), Subtraction::Sharp] {
        fixture.configure(Observable::TopCosBins(2), subtraction);
        let scan = [1.0, -1.0].map(|sign| {
            GS.map(|g| {
                let probe = switch_probe(&mut fixture, sign * g);
                (g, probe)
            })
        });
        for (sign, points) in [1.0, -1.0].iter().zip(&scan) {
            println!(
                "  switch {subtraction:?} sign {sign:+}: max |F|, |B|, |F +- B| = {}",
                scientific(&values(points))
            );
        }
        scans.push(scan);
    }
    // Within the band the boundary guard moves the right t t~ cut out of every sector, so each
    // residue subtracts its threshold. Both bins and their sum and difference stay bounded while
    // the threshold and the bin boundary are approached together.
    // `cos theta_t` is invariant under the LU rescaling, so the residue and its counterterm see
    // the right cut on the same side of the boundary and sharp sectors stay bounded too; they
    // differ from the guarded ones only by where the threshold is subtracted.
    for (subtraction, scan) in ["guarded", "sharp"].iter().zip(&scans) {
        for points in scan {
            let bound = points[0].1.max(points[1].1);
            assert!(
                points
                    .iter()
                    .all(|(_, probe)| probe.is_finite() && *probe < 10.0 * bound),
                "{subtraction} switch probe grows: {points:?}"
            );
        }
    }
}

/// A point of the boosted pair at relative distance `delta` from the threshold of the right t t~
/// cut in the residue of the left one, whose top sits at `cos theta_t = 0.8`. The event of the
/// right cut has its top at `cos theta_t = cos_right` for every `delta`.
fn boosted_threshold_point(mass: f64, delta: f64, cos_right: f64) -> [[f64; 3]; 2] {
    // K1 and K1 + K0 are minus the antitop momenta of the left and right t t~ cuts.
    let left = minus_antitop(mass, 0.8);
    let right = scale(minus_antitop(mass, cos_right), 1.0 + delta);
    [add(right, scale(left, -1.0)), left]
}

/// `cos theta_t` of the event of the right t t~ cut at the threshold-projected point of
/// [`boosted_threshold_point`]: the radial projection from the centre of the E-surface, where top
/// and antitop share the total momentum.
fn projected_cos_right(mass: f64, [k0, k1]: [[f64; 3]; 2]) -> f64 {
    let center = scale(BOOST, 0.5);
    let top = add(add(k0, k1), BOOST);
    cos_theta(on_shell_top(center, add(top, scale(center, -1.0)), mass))
}

/// The labelled combinations of the two-bin partition whose poles a sector switch can leave.
const SWITCH_COMBINATIONS: [&str; 4] = ["F", "B", "F + B", "F - B"];

#[test]
fn observable_sector_moving_boundary_switch_probe() {
    // The total momentum makes cos theta_t of the right t t~ cut move under the threshold
    // projection: its top is at cos theta_t = -g, just backward, at the sampled point and
    // forward at k*, so a sharp sector at k* keeps the right cut in the forward sector of the
    // left residue although the real residue that would cancel its pole is backward.
    let mut fixture = Fixture::build(EPEM_TTX_DOT, Beams::BoostedElectronPositron);
    let mass = fixture.top_mass();
    const GS: [f64; 5] = [1e-4, 1e-5, 1e-6, 1e-7, 1e-8];
    let point = |g: f64| boosted_threshold_point(mass, -10.0 * g, -g);
    for g in GS {
        let projected = projected_cos_right(mass, point(g));
        println!(
            "  g = {g:.0e}: cos theta_t = {:+.3e} at k, {projected:+.3e} at k*",
            -g
        );
        assert!(
            projected > 0.5 * g && projected < 10.0 * g,
            "the projection must move the right t t~ cut into the forward bin, got {projected}"
        );
    }
    let mut scan = |subtraction: Subtraction| -> [Vec<(f64, f64)>; 4] {
        fixture.configure(Observable::TopCosBins(2), subtraction);
        let bins = GS.map(|g| {
            let evaluation = fixture.evaluate_precise(point(g));
            (g, evaluation.bins[1], evaluation.bins[0])
        });
        let combinations: [fn(f64, f64) -> f64; 4] = [
            |forward, _| forward,
            |_, backward| backward,
            |forward, backward| forward + backward,
            |forward, backward| forward - backward,
        ];
        let points = combinations.map(|combine| {
            bins.iter()
                .map(|&(g, forward, backward)| (g, combine(forward, backward)))
                .collect::<Vec<_>>()
        });
        for (label, points) in SWITCH_COMBINATIONS.iter().zip(&points) {
            println!(
                "  switch {subtraction:?} {label}: {} slope {:+.4}",
                scientific(&values(points)),
                log_log_slope(points)
            );
        }
        points
    };
    let sharp = scan(Subtraction::Sharp);
    let guarded = scan(Subtraction::Sectors(None));
    let forward_slope = log_log_slope(&sharp[0]);
    assert!(
        (forward_slope + 1.0).abs() < 0.02,
        "sharp sectors leave a 1/g pole in the forward bin, got slope {forward_slope}"
    );
    for (label, points) in SWITCH_COMBINATIONS.iter().zip(&guarded) {
        let bound = points[0].1.abs().max(points[1].1.abs());
        assert!(
            points
                .iter()
                .all(|(_, value)| value.is_finite() && value.abs() < 3.0 * bound),
            "the guarded {label} grows: {points:?}"
        );
        let slope = log_log_slope(points);
        assert!(slope > -0.1, "the guarded {label} has slope {slope}");
    }
    let (sharp_forward, guarded_forward) = (sharp[0][4].1.abs(), guarded[0][4].1.abs());
    assert!(
        guarded_forward < 1e-3 * sharp_forward,
        "the guard removes the pole: {guarded_forward:e} against {sharp_forward:e}"
    );
}

// ---------------------------------------------------------------------------------------------
// Figure (a): the virtual photon decays to d d~ (g). Loop 0 is minus the gluon momentum l and
// loop 1 the quark momentum k. The paired photons form one external edge, so the crossed
// internal edges below are the dot ids minus one.
// ---------------------------------------------------------------------------------------------

const FIGURE_LEFT: [usize; 2] = [1, 4];
const FIGURE_EMISSION: [usize; 3] = [2, 4, 5];
const FIGURE_CROSSED_EMISSION: [usize; 3] = [1, 3, 5];
const FIGURE_RIGHT: [usize; 2] = [2, 3];

/// `O_i = Theta(1/sqrt(2) - |cos theta_T|)` for the thrust axis of massless partons summing to
/// zero, which for at most three of them points along the hardest one.
fn central_thrust(partons: &[[f64; 3]]) -> bool {
    let norm = |p: &[f64; 3]| p.iter().map(|x| x * x).sum::<f64>().sqrt();
    let hardest = partons
        .iter()
        .max_by(|a, b| norm(a).total_cmp(&norm(b)))
        .unwrap();
    hardest[2].abs() / norm(hardest) < FRAC_1_SQRT_2
}

/// The Figure (a) point with quark momentum `k` and gluon momentum `l`, in loop-basis order.
fn figure_point(k: [f64; 3], l: [f64; 3]) -> [[f64; 3]; 2] {
    [scale(l, -1.0), k]
}

/// The selector decisions expected for each cut of Figure (a), keyed by its crossed edges.
fn figure_flags(k: [f64; 3], l: [f64; 3]) -> [(&'static [usize], bool); 4] {
    let k_minus_l = add(k, scale(l, -1.0));
    let minus = |p: [f64; 3]| scale(p, -1.0);
    [
        (&FIGURE_LEFT[..], central_thrust(&[k, minus(k)])),
        (
            &FIGURE_EMISSION[..],
            central_thrust(&[k_minus_l, minus(k), l]),
        ),
        (
            &FIGURE_CROSSED_EMISSION[..],
            central_thrust(&[k, minus(k_minus_l), minus(l)]),
        ),
        (
            &FIGURE_RIGHT[..],
            central_thrust(&[k_minus_l, minus(k_minus_l)]),
        ),
    ]
}

#[test]
fn observable_sector_massless_thrust_sectors_follow_figure_a() {
    let mut fixture = Fixture::build(&virtual_photon_dot("d"), Beams::VirtualPhoton);
    let cut_ids = fixture.cut_edges();
    let id = |edges: &[usize]| cut_ids.iter().position(|cut| cut == edges).unwrap();
    let gluon = [SCALE / 2.0, 0.0, 0.0];
    // One point per sector of the figure's family {0, 1, 2}, in units of |l|, and whether that
    // sector subtracts the threshold between the two q q~ cuts.
    let points = [
        ("I = {0, 1, 2}", [1.5, 0.0, 0.2], vec![0, 1, 2], false),
        ("I = {0, 1}", [1.5, 0.0, 0.8], vec![0, 1], true),
        ("I = {1, 2}", [-0.5, 0.0, 0.8], vec![1, 2], true),
        ("I = {1}", [0.5, 0.0, 0.6], vec![1], false),
        ("I = {}", [0.4, 0.0, 1.5], vec![], false),
    ];
    let values = SUBTRACTIONS.map(|subtraction| {
        fixture.configure(Observable::CentralThrust, subtraction);
        points.clone().map(|(label, k, family, _)| {
            let k = scale(k, gluon[0]);
            let evaluation = fixture.evaluate(figure_point(k, gluon));
            let mut expected = figure_flags(k, gluon)
                .iter()
                .filter(|(_, pass)| *pass)
                .map(|(edges, _)| id(edges))
                .collect::<Vec<_>>();
            expected.sort_unstable();
            assert_eq!(
                evaluation.accepted_cuts, expected,
                "{label}: the runtime selectors must reproduce the thrust classification"
            );
            let figure_family = [&FIGURE_LEFT[..], &FIGURE_EMISSION, &FIGURE_RIGHT]
                .iter()
                .enumerate()
                .filter(|(_, edges)| evaluation.accepted_cuts.contains(&id(edges)))
                .map(|(position, _)| position)
                .collect::<Vec<_>>();
            assert_eq!(figure_family, family, "{label}");
            let value = evaluation.value.re.0;
            assert!(value.is_finite());
            println!(
                "{subtraction:?} {label}: accepted cuts {:?}, Re w = {value:+.9e}",
                evaluation.accepted_cuts
            );
            value
        })
    });
    let [sectors, sharp, fixed, unsubtracted] = &values;
    for (position, (label, _, _, subtracted)) in points.iter().enumerate() {
        let same = |a: f64, b: f64| (a - b).abs() <= 1e-12 * a.abs().max(b.abs());
        assert!(same(sectors[position], sharp[position]), "{label}");
        if *subtracted {
            // A straddling sector subtracts the q q~ threshold that static subtraction also
            // subtracts.
            assert!(same(sharp[position], fixed[position]), "{label}");
            assert!(!same(sharp[position], unsubtracted[position]), "{label}");
        } else {
            // A sector holding both q q~ cuts, or neither, applies no counterterm.
            assert!(same(sharp[position], unsubtracted[position]), "{label}");
        }
    }
}

#[test]
fn observable_sector_eq5_scale_leaves_the_integrand_unchanged() {
    let mut fixture = Fixture::build(EPEM_TTX_DOT, Beams::ElectronPositron);
    let points = [
        hard_threshold_point(1e-3),
        soft_gluon_point(1e-2),
        [[0.3 * SCALE, -0.4 * SCALE, 0.9 * SCALE], TOP_LEFT],
        [
            [-0.7 * SCALE, 0.2 * SCALE, 0.4 * SCALE],
            [0.1 * SCALE, 0.5 * SCALE, 0.6 * SCALE],
        ],
    ];
    for observable in [Observable::Forward, Observable::Backward] {
        let values = [None, Some(0.1 * E_CM), Some(10.0 * E_CM)].map(|scale| {
            fixture.configure(observable, Subtraction::Sectors(scale));
            points.map(|point| fixture.evaluate(point).value.re.0)
        });
        for (reference, other) in values[1..]
            .iter()
            .flat_map(|other| values[0].iter().zip(other))
        {
            let relative = (reference - other).abs() / reference.abs().max(f64::MIN_POSITIVE);
            println!("{observable:?}: {reference:+.15e} vs {other:+.15e} ({relative:.1e})");
            assert!(
                relative < 1e-12,
                "{observable:?}: Q changed {reference} to {other}"
            );
        }
    }
}

#[test]
fn observable_sector_settings_fail_closed() {
    let mut generation = generation_settings();
    generation
        .threshold_subtraction
        .skip_thresholds_that_are_cuts = true;
    let mut fixture = Fixture::build_with(EPEM_TTX_DOT, Beams::ElectronPositron, generation);
    let error = fixture
        .try_configure(Observable::Forward, Subtraction::Sectors(None))
        .unwrap_err();
    assert!(
        format!("{error:?}").contains("skip_thresholds_that_are_cuts = false"),
        "unexpected error: {error:?}"
    );
    // Without sectors the integrand keeps its usual, counterterm-free behaviour.
    fixture.configure(Observable::Forward, Subtraction::Static);

    let mut fixture = Fixture::build(EPEM_TTX_DOT, Beams::ElectronPositron);
    for (guard, message) in [
        ([0.02, 0.005], "0 <= delta_0 < delta_1"),
        ([-0.1, 0.1], "0 <= delta_0 < delta_1"),
        ([0.0, f64::INFINITY], "0 <= delta_0 < delta_1"),
        ([0.01, 0.01], "0 <= delta_0 < delta_1"),
    ] {
        let mut settings = runtime_settings(
            Beams::ElectronPositron,
            Observable::TopCosBins(2),
            Subtraction::Sectors(None),
        );
        settings.subtraction.observable_sectors.boundary_guard = Some(guard);
        let error = fixture.try_configure_raw(settings).unwrap_err();
        assert!(format!("{error:?}").contains(message), "{error:?}");
    }
    let mut settings = runtime_settings(
        Beams::ElectronPositron,
        Observable::TopCosBins(2),
        Subtraction::Sectors(None),
    );
    settings
        .subtraction
        .observable_sectors
        .partition_observables = vec!["missing".to_string()];
    let error = fixture.try_configure_raw(settings).unwrap_err();
    assert!(format!("{error:?}").contains("'missing'"), "{error:?}");
}

// ---------------------------------------------------------------------------------------------
// NNLO ladder: edge 7 (loop 2) flows into the left photon vertex and edge 2 (top) out, so p_t =
// K2 on {2, 7}, p_t = K2 + K0 on {3, 6} and p_t = K2 + K0 + K1 on {4, 5}.
// ---------------------------------------------------------------------------------------------

#[test]
fn observable_sector_nnlo_ladder_requires_and_uses_reduced_variants_and_iterated_weights() {
    // Without reduced variants, the 2-loop side cuts {2, 7} and {4, 5} have 2-loop subspaces
    // only and cannot host the 1-loop G^o_{K_b} subtractions.
    let mut base_generation = nnlo_generation_settings();
    base_generation
        .threshold_subtraction
        .generate_observable_sector_variants = false;
    let mut missing_variants = Fixture::build_with(
        EPEM_TTX_NNLO_LADDER_DOT,
        Beams::VirtualPhoton,
        base_generation,
    );
    let error = missing_variants
        .try_configure(Observable::ForwardPz, Subtraction::Sectors(None))
        .unwrap_err();
    assert!(
        format!("{error:?}").contains("generate_observable_sector_variants = true"),
        "expected UnsupportedSubtractionSpace, got: {error:?}"
    );

    let mut fixture = Fixture::build_with(
        EPEM_TTX_NNLO_LADDER_DOT,
        Beams::VirtualPhoton,
        nnlo_generation_settings(),
    );
    assert!(
        fixture.observable_sector_variant_count() > 0,
        "the ladder needs reduced-graph variants"
    );
    fixture.configure(Observable::ForwardPz, Subtraction::Sectors(None));
    println!("{}", fixture.plan_report().unwrap());

    // Soft limit of the gluon K0 = lambda K0_hat while K1 and K2 are hard and every cut stays in
    // the forward hemisphere: the sectors suppress every pinched single and iterated
    // counterterm and keep the integrable 1/lambda scaling of the unsubtracted integrand.
    let top_fwd = [0.6 * SCALE, 0.0, 0.8 * SCALE];
    let k0_dir = [0.25 * SCALE, 0.35 * SCALE, 0.15 * SCALE];
    let k1_hard = [0.15 * SCALE, -0.2 * SCALE, 0.05 * SCALE];
    let soft_point = |lambda: f64| [scale(k0_dir, lambda), k1_hard, top_fwd];
    const SOFT_LAMBDAS: [f64; 3] = [1e-3, 1e-4, 1e-5];
    for observable in [Observable::Inclusive, Observable::ForwardPz] {
        for subtraction in [Subtraction::Sectors(None), Subtraction::None] {
            fixture.configure(observable, subtraction);
            let ray = SOFT_LAMBDAS.map(|lambda| {
                (
                    lambda,
                    fixture.evaluate_slice(&soft_point(lambda), true).value.re.0,
                )
            });
            let slope = singular_log_log_slope(&ray);
            println!(
                "  NNLO soft {observable:?} {subtraction:?}: Re w = {} slope {slope:.4}",
                scientific(&values(&ray))
            );
            assert!(
                (slope + 1.0).abs() < 0.08,
                "NNLO {observable:?} {subtraction:?} soft scaling {slope}"
            );
        }
    }

    // Hard threshold crossing where the middle t t~ cut {3, 6} is forward while both outer cuts
    // {2, 7} and {4, 5} are backward: single left, single right and iterated weights.
    let top_mid = [0.6 * SCALE, 0.0, 0.8 * SCALE];
    let top_left_bwd = [0.6 * SCALE, 0.0, -0.8 * SCALE];
    let top_right_bwd = [0.3 * SCALE, 0.5 * SCALE, -0.7 * SCALE];
    let hard_mid_point = |delta: f64| {
        let k2 = scale(top_left_bwd, 1.0 + delta);
        let k0 = add(top_mid, scale(k2, -1.0));
        let k1 = add(top_right_bwd, scale(top_mid, -1.0));
        [k0, k1, k2]
    };
    const NNLO_DELTAS: [f64; 4] = [1e-2, 1e-3, 1e-4, 1e-5];
    let scan = |fixture: &mut Fixture, point: &dyn Fn(f64) -> [[f64; 3]; 3], power: i32| {
        NNLO_DELTAS.map(|delta| {
            delta.powi(power) * fixture.evaluate_slice(&point(delta), false).value.re.0
        })
    };
    let mut scans = Vec::new();
    for subtraction in [Subtraction::Sectors(None), Subtraction::None] {
        fixture.configure(Observable::ForwardPz, subtraction);
        let scaled = scan(&mut fixture, &hard_mid_point, 1);
        println!(
            "  NNLO forward {subtraction:?}: delta * Re w = {}",
            scientific(&scaled)
        );
        scans.push(scaled);
    }
    let pole = scans[1][3];
    assert!(
        pole != 0.0 && (scans[1][2] - pole).abs() < 1e-2 * pole.abs(),
        "unsubtracted NNLO hard threshold keeps its pole: {:?}",
        scans[1]
    );
    assert!(
        scans[0][3].abs() < 1e-3 * pole.abs() && (scans[0][3] / scans[0][1]).abs() < 0.03,
        "sectors leave a hard threshold pole on the NNLO ladder: {:?}",
        scans[0]
    );

    // Both outer cuts approach E_{3,6}: a 1/delta^2 double pole that cancels only with the joint
    // sector weight of the iterated counterterm.
    let top_right_bwd_eq = [0.0, 0.6 * SCALE, -0.8 * SCALE];
    let double_hard_point = |delta: f64| {
        let k2 = scale(top_left_bwd, 1.0 + delta);
        let k0 = add(top_mid, scale(k2, -1.0));
        let k1 = add(
            scale(top_right_bwd_eq, 1.0 + 1.3 * delta),
            scale(top_mid, -1.0),
        );
        [k0, k1, k2]
    };
    let mut double_scans = Vec::new();
    for subtraction in [Subtraction::Sectors(None), Subtraction::None] {
        fixture.configure(Observable::ForwardPz, subtraction);
        let scaled = scan(&mut fixture, &double_hard_point, 2);
        println!(
            "  NNLO forward double threshold {subtraction:?}: delta^2 * Re w = {}",
            scientific(&scaled)
        );
        double_scans.push(scaled);
    }
    let double_pole = double_scans[1][3];
    assert!(
        double_pole != 0.0 && (double_scans[1][2] - double_pole).abs() < 2e-2 * double_pole.abs(),
        "unsubtracted NNLO double threshold keeps its 1/delta^2 residue: {:?}",
        double_scans[1]
    );
    assert!(
        double_scans[0][3].abs() < 1e-5 * double_pole.abs(),
        "sectors leave a double threshold pole on the NNLO ladder: {:?}",
        double_scans[0]
    );
}

#[test]
fn observable_sector_nnlo_self_energy_merged_raised_cut_group_cancels_poles() {
    let mut fixture = Fixture::build_with(
        EPEM_TTX_NNLO_SELF_ENERGY_DOT,
        Beams::VirtualPhoton,
        nnlo_generation_settings(),
    );
    let has_merged_raised = fixture.cross_section.supergraphs[0]
        .derived_data
        .cut_group_data
        .cut_groups
        .iter()
        .any(|group| group.cuts.len() > 1 && group.related_esurface_group.max_occurence >= 2);
    assert!(
        has_merged_raised,
        "the fixture has a merged cut group with raised LU pole order >= 2"
    );

    // The merged raised group {{2, 7}, {4, 7}} is forward (p_t = K2) while the rightmost t t~
    // cut {5, 6} is backward (p_t = K2 + K1), and the self-energy loop momentum K0 is hard.
    let k0_hard = [0.22 * SCALE, -0.31 * SCALE, 0.17 * SCALE];
    let top_fwd = [0.6 * SCALE, 0.0, 0.8 * SCALE];
    let top_bwd = [0.6 * SCALE, 0.0, -0.8 * SCALE];
    let hard_raised_point = |delta: f64| {
        let top_right = scale(top_bwd, 1.0 + delta);
        let k1 = add(top_right, scale(top_fwd, -1.0));
        [k0_hard, k1, top_fwd]
    };
    const NNLO_DELTAS: [f64; 4] = [1e-2, 1e-3, 1e-4, 1e-5];
    let mut scans = Vec::new();
    for subtraction in [Subtraction::Sectors(None), Subtraction::None] {
        fixture.configure(Observable::ForwardPz, subtraction);
        let values = NNLO_DELTAS.map(|delta| {
            fixture
                .evaluate_slice(&hard_raised_point(delta), true)
                .value
                .re
                .0
        });
        let scaled_1 = NNLO_DELTAS
            .iter()
            .zip(&values)
            .map(|(delta, value)| delta * value)
            .collect::<Vec<_>>();
        let scaled_2 = NNLO_DELTAS
            .iter()
            .zip(&values)
            .map(|(delta, value)| delta * delta * value)
            .collect::<Vec<_>>();
        println!(
            "  NNLO self-energy {subtraction:?}: delta * Re w = {}, delta^2 * Re w = {}",
            scientific(&scaled_1),
            scientific(&scaled_2),
        );
        scans.push((scaled_1, scaled_2));
    }
    // The raised order-2 LU residue has a 1/delta^2 double pole when unsubtracted. Both it and
    // the subleading 1/delta pole, which needs the jet of the sector weight, cancel.
    let double_pole = scans[1].1[3];
    assert!(
        double_pole != 0.0 && (scans[1].1[2] - double_pole).abs() < 2e-2 * double_pole.abs(),
        "unsubtracted raised residue keeps a 1/delta^2 pole: {:?}",
        scans[1].1
    );
    let (scaled_1, scaled_2) = &scans[0];
    assert!(
        scaled_2[3].abs() < 1e-6 * double_pole.abs(),
        "sectors leave a 1/delta^2 pole on the raised cut group: {scaled_2:?}"
    );
    assert!(
        (scaled_1[3] / scaled_1[1]).abs() < 0.02,
        "sectors leave a subleading 1/delta pole on the raised cut group: {scaled_1:?}"
    );
}

// ---------------------------------------------------------------------------------------------
// Raised poles inside the transition band. With the total momentum P of the boosted photon, the
// top momentum is K2 + P on the merged raised cuts {2, 7} and {4, 7} and K2 + K1 + P on {5, 6};
// K0 is the self-energy momentum.
// ---------------------------------------------------------------------------------------------

/// `cos theta_t` of the cut {5, 6}: its distance to the edge of the two bins of width one lies
/// inside the default band `[0.005, 0.02]`.
const IN_BAND: f64 = 0.011;
const SELF_ENERGY_MOMENTUM: [f64; 3] = [0.44 * SCALE, -0.62 * SCALE, 0.34 * SCALE];

#[test]
fn observable_sector_raised_poles_cancel_inside_the_transition_band() {
    let mut fixture = Fixture::build_with(
        EPEM_TTX_NNLO_SELF_ENERGY_DOT,
        Beams::BoostedVirtualPhoton,
        nnlo_generation_settings(),
    );
    let mass = fixture.top_mass();
    let left = minus_antitop(mass, 0.8);
    let point = |delta: f64, cos_right: f64| {
        let right = scale(minus_antitop(mass, cos_right), 1.0 + delta);
        [SELF_ENERGY_MOMENTUM, add(right, scale(left, -1.0)), left]
    };
    const BAND_DELTAS: [f64; 4] = [1e-3, 1e-4, 1e-5, 1e-6];
    let mut forward = |subtraction: Subtraction, cos_right: f64| {
        fixture.configure(Observable::TopCosBins(2), subtraction);
        let bins =
            BAND_DELTAS.map(|delta| fixture.evaluate_slice(&point(delta, cos_right), true).bins[1]);
        let scaled = [1, 2].map(|power| {
            BAND_DELTAS
                .iter()
                .zip(&bins)
                .map(|(delta, bin)| delta.powi(power) * bin)
                .collect::<Vec<_>>()
        });
        println!(
            "  in-band raised {subtraction:?} cos = {cos_right:+}: delta * F = {}, \
             delta^2 * F = {}",
            scientific(&scaled[0]),
            scientific(&scaled[1])
        );
        scaled
    };
    // With the cut {5, 6} backward nothing cancels the double pole of the raised residue.
    let [_, double_pole] = forward(Subtraction::None, -IN_BAND);
    let double_pole = double_pole[3];
    assert!(double_pole != 0.0 && double_pole.is_finite());
    // On either side of the boundary, the raised residue subtracts the fraction `1 - u` of the
    // threshold. The jets of `u` enter the subleading pole.
    for cos_right in [IN_BAND, -IN_BAND] {
        let [single, double] = forward(Subtraction::Sectors(None), cos_right);
        assert!(
            double[3].abs() < 1e-5 * double_pole.abs(),
            "the band leaves a 1/delta^2 pole: {double:?}"
        );
        assert!(
            (single[3] / single[1]).abs() < 0.02,
            "the band leaves a 1/delta pole: {single:?}"
        );
    }
}

type Jet = HyperDual<F<f128>>;

/// The weights of the counterterms of one residue of a configured fixture, in one rotated frame.
struct WeightProbe<'a> {
    term: &'a CrossSectionGraphTerm,
    settings: &'a RuntimeSettings,
    model: &'a Model,
    events: EventProcessingRuntime,
    masses: EdgeVec<F<f128>>,
    family: usize,
    cut_group: CutGroupId,
    rotation: Rotation,
}

impl WeightProbe<'_> {
    /// The weight of the counterterm of `threshold` on `side` at `loops`, with its jet when
    /// `dual` is set; `None` when no sector subtracts the threshold.
    fn weight(
        &self,
        side: ThresholdCountertermSide,
        threshold: usize,
        loops: &LoopMomenta<Jet>,
        dual: bool,
    ) -> Option<DualOrNot<F<f128>>> {
        let sectors = self.term.observable_sectors.as_ref().unwrap();
        let values = loops
            .iter()
            .map(|momentum| momentum.map_ref(&|component: &Jet| component.values[0]))
            .collect();
        let mut sample = MomentumSample::new(
            values,
            0,
            &self.settings.kinematics.externals,
            0,
            F::<f128>::from_f64(1.0),
            DependentMomentaConstructor::CrossSection,
            None,
        )
        .unwrap();
        sample.sample.dual_loop_moms = dual.then(|| loops.clone());
        let residue_key: SectorKey = Some(vec![Some(vec![HistogramBinPosition::InRange(1)])]);
        let surfaces = EsurfaceValues {
            cut_esurfaces: &self.term.cut_esurface,
            lmb: &self.term.graph.loop_momentum_basis,
            masses: &self.masses,
        };
        let mut weights = GuardedSectorWeights {
            runtime: sectors,
            graph: &self.term.graph,
            family: self.family,
            cut_group: self.cut_group,
            surfaces: &surfaces,
            classifier: SectorEventClassifier {
                builder: CutEventBuilder {
                    graph: &self.term.graph,
                    multi_channeling_setup: &self.term.multi_channeling_setup,
                    covariant_cut_representatives: &self.term.covariant_cut_representatives,
                    explicit_orientation_sum_only: self.term.explicit_orientation_sum_only,
                },
                cuts: &self.term.cuts,
                cut_esurfaces: &self.term.cut_esurface,
                masses: &self.masses,
                e_cm: F::from_f64(self.settings.kinematics.e_cm),
                model: self.model,
                channel_id: None,
                rotation: &self.rotation,
                runtime: Some(&self.events),
                partition_observables: &sectors.parameters().partition_observables,
                residue_key: &residue_key,
            },
        };
        if !weights.is_subtracted(side, threshold) {
            return None;
        }
        match weights
            .weight(side, threshold, &sample.rotate(&self.rotation, 0, 0))
            .unwrap()
        {
            SectorCountertermWeight::Weighted(weight) => Some(weight),
            SectorCountertermWeight::Skipped => Some(DualOrNot::NonDual(F::<f128>::from_f64(0.0))),
            SectorCountertermWeight::NotANumber(error) => panic!("no finite weight: {error:?}"),
        }
    }
}

#[test]
fn observable_sector_raised_weight_jets_match_finite_differences_in_the_band() {
    let mut fixture = Fixture::build_with(
        EPEM_TTX_NNLO_SELF_ENERGY_DOT,
        Beams::BoostedVirtualPhoton,
        nnlo_generation_settings(),
    );
    fixture.configure(Observable::TopCosBins(2), Subtraction::Sectors(None));
    let mass = fixture.top_mass();
    let cut_groups = &fixture.cross_section.supergraphs[0]
        .derived_data
        .cut_group_data
        .cut_groups;
    let (cut_group, _) = cut_groups
        .iter_enumerated()
        .find(|(_, group)| group.cuts.len() > 1)
        .unwrap();
    let Some(ProcessIntegrand::CrossSection(integrand)) = &fixture.cross_section.integrand else {
        panic!("a cross section builds a cross-section integrand");
    };

    let shape = Jet::new(mixed_derivative_shape(&[2, 2]));
    let number = |value: f64| new_constant(&shape, &F::<f128>::from_f64(value));
    let vector = |[x, y, z]: [f64; 3]| ThreeMomentum::new(number(x), number(y), number(z));
    // The loop momenta as functions of the LU scaling t and the threshold radius r, both one at
    // the centre: K2 scales with t, and K1 + K2 moves radially in r from a centre that itself
    // moves with t, so cos theta_t of {5, 6} depends on both.
    let left = minus_antitop(mass, 0.8);
    let right = minus_antitop(mass, IN_BAND);
    let center = [0.21 * SCALE, -0.13 * SCALE, 0.4 * SCALE];
    let loops = |t: &Jet, r: &Jet| {
        let k2 = vector(left) * t;
        let radial = vector(add(right, scale(center, -1.0))) * r;
        let k1 = vector(center) * t + radial - k2.clone();
        LoopMomenta::from_iter([vector(SELF_ENERGY_MOMENTUM) * t, k1, k2])
    };
    let one = F::<f128>::from_f64(1.0);
    let dual_loops = loops(&shape.variable(0, one), &shape.variable(1, one));
    let h = F::<f128>::from_f64(1e-9);

    let term = &integrand.data.graph_terms[0];
    let orientations = SingleOrAllOrientations::All {
        all: &term.orientations,
        filter: &term.orientation_filter,
    };
    let families = term
        .observable_sectors
        .as_ref()
        .unwrap()
        .family_orientations(cut_group, orientations)
        .into_iter()
        .map(|(family, _)| family)
        .collect::<Vec<_>>();
    let frames = [
        RotationMethod::Identity,
        RotationMethod::EulerAngles(0.4, 1.1, -0.7),
    ];
    let mut transitional = [0; 2];
    for ((frame, rotation), &family) in frames.into_iter().enumerate().cartesian_product(&families)
    {
        let probe = WeightProbe {
            term,
            settings: &integrand.settings,
            model: &fixture.model,
            events: EventProcessingRuntime::from_settings(&integrand.settings).unwrap(),
            masses: term.graph.get_real_mass_vector(&fixture.model),
            family,
            cut_group,
            rotation: Rotation::new(rotation),
        };
        for side in [
            ThresholdCountertermSide::Left,
            ThresholdCountertermSide::Right,
        ] {
            for threshold in 0..16 {
                let Some(weight) = probe.weight(side, threshold, &dual_loops, true) else {
                    continue;
                };
                let jet = match weight {
                    DualOrNot::Dual(jet) => jet,
                    DualOrNot::NonDual(zero) => new_constant(&shape, &zero),
                };
                let at = |t: i64, r: i64| {
                    let shifted =
                        |steps: i64| new_constant(&shape, &(one + h * one.from_i64(steps)));
                    match probe.weight(side, threshold, &loops(&shifted(t), &shifted(r)), false) {
                        Some(DualOrNot::NonDual(weight)) => weight,
                        other => panic!("a scalar point has a scalar weight, not {other:?}"),
                    }
                };
                let two = one + one;
                let curvature = two * h * h;
                let center = at(0, 0);
                let differences = [
                    ([0, 0], center),
                    ([1, 0], (at(1, 0) - at(-1, 0)) / (two * h)),
                    ([0, 1], (at(0, 1) - at(0, -1)) / (two * h)),
                    ([2, 0], (at(1, 0) - two * center + at(-1, 0)) / curvature),
                    ([0, 2], (at(0, 1) - two * center + at(0, -1)) / curvature),
                    (
                        [1, 1],
                        (at(1, 1) - at(1, -1) - at(-1, 1) + at(-1, -1)) / (two * curvature),
                    ),
                ];
                let mut report = Vec::new();
                for (orders, expected) in differences {
                    let index = jet
                        .get_shape()
                        .iter()
                        .position(|entry| entry == &orders)
                        .unwrap();
                    let (actual, expected) =
                        (jet.values[index].into_ff64().0, expected.into_ff64().0);
                    let error = (actual - expected).abs() / expected.abs().max(1.0);
                    report.push(format!("{orders:?}: {actual:+.6e} (error {error:.1e})"));
                    assert!(
                        actual.is_finite() && error < 1e-9,
                        "{side:?} threshold {threshold} {orders:?}: {actual} is not {expected}"
                    );
                }
                println!(
                    "  {rotation:?} family {family} {side:?} threshold {threshold}: {}",
                    report.join(", ")
                );
                let weight = jet.values[0].into_ff64().0;
                if 0.0 < weight && weight < 1.0 {
                    let moves = |index: usize| jet.values[index].into_ff64().0.abs() > 1e-3;
                    assert!(
                        moves(1) && moves(2),
                        "an in-band weight must depend on t and on r: {report:?}"
                    );
                    transitional[frame] += 1;
                }
            }
        }
    }
    assert!(
        transitional[0] > 0 && transitional[0] == transitional[1],
        "the {{5, 6}} threshold has a transitional weight in every frame: {transitional:?}"
    );
}

#[test]
fn observable_sector_unified_orientation_sum_cancels_poles_and_preserves_soft_scaling() {
    let mut generation = generation_settings();
    generation.explicit_orientation_sum_only = true;
    generation.evaluator.summed_function_map = true;
    let mut fixture = Fixture::build_with(EPEM_TTX_DOT, Beams::ElectronPositron, generation);
    let configure = |fixture: &mut Fixture, subtraction: Subtraction| {
        let mut settings = runtime_settings(
            Beams::ElectronPositron,
            Observable::TopCosBins(2),
            subtraction,
        );
        settings.general.evaluator_method = EvaluatorMethod::SummedFunctionMap;
        fixture.partition_bins = 2;
        fixture.try_configure_raw(settings).unwrap();
    };

    configure(&mut fixture, Subtraction::Sectors(None));
    let report = fixture.plan_report().unwrap();
    assert_eq!(
        report
            .lines()
            .filter(|line| line.starts_with("family "))
            .count(),
        1,
        "orientation sums use one unified family:\n{report}"
    );
    assert!(report.contains("one unified family of all orientations"));
    let mut forward = Vec::new();
    let mut backward = Vec::new();
    for delta in [1e-2, 1e-3, 1e-4, 1e-5] {
        let evaluation = fixture.evaluate(hard_threshold_point(delta));
        assert_agree(
            &[evaluation.bins[0] + evaluation.bins[1]],
            &[evaluation.value.re.0],
        );
        backward.push(delta * evaluation.bins[0]);
        forward.push(delta * evaluation.bins[1]);
    }
    println!(
        "  unified: delta * F = {}, delta * B = {}",
        scientific(&forward),
        scientific(&backward)
    );
    for (label, scaled) in [("F", &forward), ("B", &backward)] {
        assert!(
            (scaled[3] / scaled[1]).abs() < 0.02,
            "the unified family leaves a pole in {label}: {scaled:?}"
        );
    }

    let soft = [1e-2, 1e-3, 1e-4].map(|lambda| {
        let evaluation = fixture.evaluate_precise(soft_gluon_point(lambda));
        assert_eq!(evaluation.bins[0], 0.0);
        (lambda, evaluation.bins[1])
    });
    let slope = log_log_slope(&soft);
    assert!(
        (slope + 1.0).abs() < 0.05,
        "unified soft scaling stays integrable, got {slope}"
    );
}

#[test]
fn observable_sector_static_variants_leave_static_subtraction_unchanged() {
    // Reduced-graph variants are evaluated only with observable sectors: static subtraction of a
    // graph generated with them equals that of a graph generated without them.
    let mut generation = generation_settings();
    generation
        .threshold_subtraction
        .generate_observable_sector_variants = true;
    let mut with_variants = Fixture::build_with(EPEM_TTX_DOT, Beams::ElectronPositron, generation);
    let mut without_variants = Fixture::build(EPEM_TTX_DOT, Beams::ElectronPositron);
    let points = [
        hard_threshold_point(1e-3),
        [
            [-0.7 * SCALE, 0.2 * SCALE, 0.4 * SCALE],
            [0.1 * SCALE, 0.5 * SCALE, 0.6 * SCALE],
        ],
    ];
    with_variants.configure(Observable::Forward, Subtraction::Static);
    without_variants.configure(Observable::Forward, Subtraction::Static);
    for point in points {
        assert_agree(
            &[with_variants.evaluate(point).value.re.0],
            &[without_variants.evaluate(point).value.re.0],
        );
    }
}
