//! End-to-end observable-sectored threshold subtraction on generated NLO double-triangle cross
//! sections: `e+ e- -> gamma* -> t t~ (g)` in top-quark hemispheres and the massless
//! `gamma* -> d d~ (g)` of the reference note's Figure (a) with its thrust-axis observable.

use std::f64::consts::FRAC_1_SQRT_2;
use std::slice;

use feynkit_generator::GenerationType;
use spenso::algebra::complex::Complex;
use symbolica::numerical_integration::{MonteCarloRng, Sample};

use crate::graph::Graph;
use crate::initialisation::test_initialise;
use crate::integrands::HasIntegrand;
use crate::integrands::process::{
    MomentumSpaceEvaluationInput, ProcessIntegrand, ProcessIntegrandImpl,
};
use crate::model::Model;
use crate::momentum::ThreeMomentum;
use crate::observables::EventProcessingRuntime;
use crate::processes::{CrossSection, ProcessDefinition};
use crate::settings::global::GenerationSettings;
use crate::settings::runtime::{ObservableSectorLocalization, StabilityLevelSetting};
use crate::settings::{GlobalSettings, RuntimeSettings};
use crate::utils::{F, load_generic_model};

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

/// The initial state of a fixture.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Beams {
    /// `e+` along `+z`, `e-` along `-z`.
    ElectronPositron,
    /// A virtual photon at rest.
    VirtualPhoton,
}

impl Beams {
    fn kinematics(self) -> &'static str {
        match self {
            Self::ElectronPositron => {
                r#"momenta = [[250.0, 0.0, 0.0, 250.0], [250.0, 0.0, 0.0, -250.0]]
helicities = ["summed_averaged", "summed_averaged"]"#
            }
            Self::VirtualPhoton => {
                r#"momenta = [[500.0, 0.0, 0.0, 0.0]]
helicities = ["summed_averaged"]"#
            }
        }
    }
}

/// The binary observable whose selector decision is `O_i`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Observable {
    Inclusive,
    /// `cos theta_t > 0`, with `theta_t` the angle between the top quark and the electron.
    Forward,
    /// `cos theta_t < 0`.
    Backward,
    /// `p_t^z > 0` (usable for a virtual photon at rest where `beam.spatial == 0`).
    ForwardPz,
    /// `|cos theta_T| < 1/sqrt(2)` for the thrust axis `T` against the `z` axis. For at most
    /// three massless partons `T` points along the hardest one, so the selector requires
    /// `|eta| < artanh(1/sqrt(2))` for its pseudo-rapidity.
    CentralThrust,
}

impl Observable {
    fn selector(self) -> String {
        let top_cos_theta = |bound: &str| {
            format!(
                r#"
[quantities.top_cos_theta]
type = "particle"
pdgs = [6]
quantity = "CosTheta"

[selectors.top_hemisphere]
quantity = "top_cos_theta"
selector = "value_range"
entry_selection = "leading_only"
{bound}
"#
            )
        };
        match self {
            Self::Inclusive => String::new(),
            Self::Forward => top_cos_theta("min = 0.0"),
            Self::Backward => top_cos_theta("max = 0.0"),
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
        }
    }
}

/// How the threshold singularities of the residues are treated.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Subtraction {
    /// Observable-sectored counterterms with an optional Eq. (5) scale.
    Sectors(Option<f64>),
    /// Observable-sectored counterterms whose sector is classified at their projected point.
    ProjectedSectors,
    /// The generated counterterms of every threshold, including those that are cuts.
    Static,
    /// No threshold counterterm, as with `skip_thresholds_that_are_cuts = true` for this graph.
    None,
}

fn runtime_settings(
    beams: Beams,
    observable: Observable,
    subtraction: Subtraction,
) -> RuntimeSettings {
    let mut runtime: RuntimeSettings = toml::from_str(&format!(
        r#"
[kinematics]
e_cm = {E_CM}

[kinematics.externals]
type = "constant"

[kinematics.externals.data]
{kinematics}

[general]
evaluator_method = "SingleParametric"
mu_r = {E_CM}
m_uv = {E_CM}
generate_events = true
{selector}
"#,
        kinematics = beams.kinematics(),
        selector = observable.selector(),
    ))
    .unwrap();
    runtime.stability.rotation_axis.clear();
    runtime.stability.levels = vec![StabilityLevelSetting::default_double()];
    match subtraction {
        Subtraction::Sectors(scale) => {
            runtime.subtraction.observable_sectors.enabled = true;
            runtime.subtraction.observable_sectors.multichannel_scale = scale;
        }
        Subtraction::ProjectedSectors => {
            runtime.subtraction.observable_sectors.enabled = true;
            runtime.subtraction.observable_sectors.counterterm_sector =
                ObservableSectorLocalization::Counterterm;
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

/// One evaluation: the integrand and the cuts whose events passed the selectors, which form the
/// sector `I` of every family.
#[derive(Clone, Debug)]
struct Evaluation {
    value: Complex<F<f64>>,
    accepted_cuts: Vec<usize>,
}

/// A generated double-triangle cross section and its model.
struct Fixture {
    beams: Beams,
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
        let graph = Graph::import_dot(dot, &model).unwrap().remove(0);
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
            cross_section,
            model,
        }
    }

    fn integrand(&mut self) -> &mut ProcessIntegrand {
        self.cross_section.integrand.as_mut().unwrap()
    }

    fn configure(&mut self, observable: Observable, subtraction: Subtraction) {
        self.try_configure(observable, subtraction).unwrap();
    }

    fn try_configure_raw(&mut self, settings: RuntimeSettings) -> eyre::Result<()> {
        let model = self.model.clone();
        let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
            panic!("a cross section builds a cross-section integrand");
        };
        integrand.settings = settings;
        integrand.warm_up(&model)
    }

    /// Evaluate at `loop_momenta` and accumulate the emitted event group into a fresh
    /// `EventProcessingRuntime`, returning `(integrand_re, bin_means)` for `observable_name`.
    fn evaluate_observable_bins(
        &mut self,
        loop_momenta: &[[f64; 3]],
        observable_name: &str,
        use_arb_prec: bool,
    ) -> (f64, Vec<f64>) {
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
        let settings = {
            let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
                panic!("a cross section builds a cross-section integrand");
            };
            integrand.settings.clone()
        };
        let result = self
            .integrand()
            .evaluate_momentum_configuration(&model, &input, use_arb_prec)
            .unwrap();
        assert!(
            !result.evaluation_metadata.is_nan,
            "evaluation failed: {:?}",
            result.evaluation_metadata.threshold_counterterm_error
        );
        let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
        runtime
            .accumulate_sample(&result.event_groups, &F(1.0))
            .unwrap();
        runtime.update_results(1);
        let bundle = runtime.snapshot_bundle();
        let histogram = &bundle.histograms[observable_name];
        let bins = histogram
            .bins
            .iter()
            .map(|bin| bin.sum_weights)
            .collect::<Vec<_>>();
        (result.integrand_result.re.0, bins)
    }

    fn try_configure(
        &mut self,
        observable: Observable,
        subtraction: Subtraction,
    ) -> eyre::Result<()> {
        let settings = runtime_settings(self.beams, observable, subtraction);
        self.try_configure_raw(settings)
    }

    /// Evaluate in double precision at spatial loop momenta given in loop-basis order.
    fn evaluate(&mut self, loop_momenta: [[f64; 3]; 2]) -> Evaluation {
        self.evaluate_slice(&loop_momenta, false)
    }

    /// Evaluate in arbitrary precision, which resolves the cancellations of infrared limits.
    fn evaluate_precise(&mut self, loop_momenta: [[f64; 3]; 2]) -> Evaluation {
        self.evaluate_slice(&loop_momenta, true)
    }

    fn evaluate_slice(&mut self, loop_momenta: &[[f64; 3]], use_arb_prec: bool) -> Evaluation {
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
        let result = self
            .integrand()
            .evaluate_momentum_configuration(&model, &input, use_arb_prec)
            .unwrap();
        assert!(
            !result.evaluation_metadata.is_nan,
            "evaluation failed: {:?}",
            result.evaluation_metadata.threshold_counterterm_error
        );
        let mut accepted_cuts = result
            .event_groups
            .iter()
            .flat_map(|group| group.iter())
            .map(|event| event.cut_info.cut_id)
            .collect::<Vec<_>>();
        accepted_cuts.sort_unstable();
        accepted_cuts.dedup();
        Evaluation {
            value: result.integrand_result,
            accepted_cuts,
        }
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
}

/// `a + b`.
fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale(a: [f64; 3], factor: f64) -> [f64; 3] {
    a.map(|component| component * factor)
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

// ---------------------------------------------------------------------------------------------
// e+ e- -> gamma* -> t t~ (g): loop 0 is the gluon (edge 7, K0) and loop 1 the top line entering
// the left photon vertex (edge 6, K1). The left t t~ cut {3, 6} has its top along K1, the right
// t t~ cut {4, 5} along K1 + K0, and the t t~ g cuts {3, 5, 7} and {4, 6, 7} along K1 and
// K1 + K0. In the residue of {3, 6} the threshold of {4, 5} lies at |K1 + K0| = |K1|.
// ---------------------------------------------------------------------------------------------

/// The top momentum of the left t t~ cut, at `cos theta_t = 0.8` against the electron.
const TOP_LEFT: [f64; 3] = [0.6 * SCALE, 0.0, -0.8 * SCALE];

/// A point at relative distance `delta` from the hard `|K1 + K0| = |K1|` threshold, with the
/// right t t~ cut in the opposite hemisphere (`cos theta_t = -0.8`).
fn hard_threshold_point(delta: f64) -> [[f64; 3]; 2] {
    let top_right = scale([0.6 * SCALE, 0.0, 0.8 * SCALE], 1.0 + delta);
    [add(top_right, scale(TOP_LEFT, -1.0)), TOP_LEFT]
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

fn epem_cut_id(fixture: &Fixture, edges: &[usize]) -> usize {
    fixture
        .cut_edges()
        .iter()
        .position(|cut| cut == edges)
        .unwrap_or_else(|| panic!("no cut crosses {edges:?}"))
}

const SUBTRACTIONS: [Subtraction; 4] = [
    Subtraction::Sectors(None),
    Subtraction::ProjectedSectors,
    Subtraction::Static,
    Subtraction::None,
];

/// `delta * Re w` along a ray approaching a threshold, for every subtraction.
fn threshold_scan(
    fixture: &mut Fixture,
    observable: Observable,
    point: impl Fn(f64) -> [[f64; 3]; 2],
) -> Vec<(Subtraction, Vec<f64>)> {
    const DELTAS: [f64; 5] = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6];
    SUBTRACTIONS
        .iter()
        .map(|&subtraction| {
            fixture.configure(observable, subtraction);
            let scaled = DELTAS
                .iter()
                .map(|&delta| delta * fixture.evaluate(point(delta)).value.re.0)
                .collect::<Vec<_>>();
            println!(
                "  {observable:?} {subtraction:?}: delta * Re w = {}",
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
        (unsubtracted[3] - pole).abs() < 1e-3 * pole.abs(),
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

#[test]
fn massive_hard_threshold_pole_cancels_in_each_hemisphere() {
    let mut fixture = Fixture::build(EPEM_TTX_DOT, Beams::ElectronPositron);
    let left = epem_cut_id(&fixture, &EPEM_LEFT_TTX);
    let right = epem_cut_id(&fixture, &EPEM_RIGHT_TTX);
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
        ));
    }
    // Inclusively both t t~ cuts are in the sector: their poles cancel between the residues and
    // no counterterm is applied.
    let inclusive = threshold_scan(&mut fixture, Observable::Inclusive, hard_threshold_point);
    assert_agree(&inclusive[0].1, &inclusive[3].1);
    assert_agree(&inclusive[1].1, &inclusive[3].1);
}

#[test]
fn massive_soft_limit_keeps_one_sector_without_counterterms() {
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
    for observable in [Observable::Forward, Observable::Inclusive] {
        let scans = SUBTRACTIONS.map(|subtraction| {
            let points = infrared_scan(&mut fixture, observable, subtraction, soft_gluon_point);
            let slope = log_log_slope(&points);
            println!(
                "  {observable:?} {subtraction:?}: Re w = {} slope {slope:.4}",
                scientific(&points.iter().map(|(_, value)| *value).collect::<Vec<_>>()),
            );
            (points, slope)
        });
        let [sectors, projected, fixed, unsubtracted] = &scans;
        // The sector holds every cut: no counterterm, and the residues cancel to lambda^-1.
        assert_agree(&values(&sectors.0), &values(&unsubtracted.0));
        assert_agree(&values(&projected.0), &values(&unsubtracted.0));
        assert!((sectors.1 + 1.0).abs() < 0.02, "soft slope {}", sectors.1);
        assert!(
            (fixed.1 + 2.0).abs() < 0.02,
            "static soft slope {}",
            fixed.1
        );
    }
}

/// Mean and standard error of one correlated Monte Carlo column.
#[derive(Clone, Copy, Debug)]
struct Estimate {
    mean: f64,
    error: f64,
    max_abs: f64,
}

impl Estimate {
    fn from_values(values: impl Iterator<Item = f64>) -> Self {
        let values = values.collect::<Vec<_>>();
        let count = values.len() as f64;
        let mean = values.iter().sum::<f64>() / count;
        let variance = values
            .iter()
            .map(|value| (value - mean).powi(2))
            .sum::<f64>()
            / count;
        Self {
            mean,
            error: (variance / count).sqrt(),
            max_abs: values.iter().fold(0.0, |max, value| value.abs().max(max)),
        }
    }

    fn pull(&self) -> f64 {
        self.mean / self.error
    }
}

impl Fixture {
    /// Draw `samples` points from a Vegas grid trained on the inclusive integrand, then evaluate
    /// every configuration at the same points, returning the weighted values by configuration.
    fn correlated_samples(
        &mut self,
        configurations: &[(Observable, Subtraction)],
        samples: usize,
        seed: u64,
    ) -> Vec<Vec<f64>> {
        let model = self.model.clone();
        self.configure(Observable::Inclusive, Subtraction::Sectors(None));
        let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
            unreachable!("a cross section builds a cross-section integrand");
        };
        let mut grid = integrand.create_grid();
        let mut rng = MonteCarloRng::new(seed, 0);
        let weighted = |integrand: &mut _, sample: &Sample<F<f64>>| {
            let result = HasIntegrand::evaluate_sample(
                integrand,
                sample,
                &model,
                F(1.0),
                0,
                false,
                Complex::new_zero(),
            )
            .unwrap();
            let jacobian = result.parameterization_jacobian.unwrap_or(F(1.0));
            (result.integrand_result.re * jacobian * sample.get_weight()).0
        };
        for _ in 0..4 {
            for _ in 0..samples / 8 {
                let mut sample = Sample::new();
                grid.sample(&mut rng, &mut sample);
                let value = weighted(&mut *integrand, &sample) / sample.get_weight().0;
                grid.add_training_sample(&sample, F(value.abs())).unwrap();
            }
            grid.update(F(0.0), F(1.5));
        }
        let points = (0..samples)
            .map(|_| {
                let mut sample = Sample::new();
                grid.sample(&mut rng, &mut sample);
                sample
            })
            .collect::<Vec<_>>();
        configurations
            .iter()
            .map(|&(observable, subtraction)| {
                self.configure(observable, subtraction);
                let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
                    unreachable!("a cross section builds a cross-section integrand");
                };
                points
                    .iter()
                    .map(|sample| weighted(&mut *integrand, sample))
                    .collect()
            })
            .collect()
    }
}

#[test]
#[ignore = "Monte Carlo study of several minutes; run explicitly"]
fn massive_hemispheres_integrate_to_the_inclusive_rate() {
    const SAMPLES: usize = 100_000;
    let mut fixture = Fixture::build(EPEM_TTX_DOT, Beams::ElectronPositron);
    let configurations = [
        (Observable::Inclusive, Subtraction::Sectors(None)),
        (Observable::Forward, Subtraction::Sectors(None)),
        (Observable::Backward, Subtraction::Sectors(None)),
        (Observable::Forward, Subtraction::ProjectedSectors),
        (Observable::Backward, Subtraction::ProjectedSectors),
        (Observable::Forward, Subtraction::None),
        (Observable::Backward, Subtraction::None),
    ];
    let columns = fixture.correlated_samples(&configurations, SAMPLES, 7);
    for ((observable, subtraction), column) in configurations.iter().zip(&columns) {
        let estimate = Estimate::from_values(column.iter().copied());
        println!(
            "{observable:?} {subtraction:?}: {:+.6e} +- {:.2e} (max |w| {:.3e})",
            estimate.mean, estimate.error, estimate.max_abs
        );
    }
    let combination = |label: &str, terms: &[(&[f64], f64)]| {
        let estimate = Estimate::from_values((0..SAMPLES).map(|index| {
            terms
                .iter()
                .map(|(column, factor)| factor * column[index])
                .sum()
        }));
        println!(
            "{label}: {:+.6e} +- {:.2e} ({:+.2} sigma)",
            estimate.mean,
            estimate.error,
            estimate.pull()
        );
        estimate
    };
    let [
        inclusive,
        forward,
        backward,
        projected_forward,
        projected_backward,
        ..,
    ] = columns.iter().map(Vec::as_slice).collect::<Vec<_>>()[..]
    else {
        unreachable!("seven configurations were evaluated");
    };
    combination(
        "F + B - inclusive (sample sectors)",
        &[(forward, 1.0), (backward, 1.0), (inclusive, -1.0)],
    );
    let projected = combination(
        "F + B - inclusive (projected sectors)",
        &[
            (projected_forward, 1.0),
            (projected_backward, 1.0),
            (inclusive, -1.0),
        ],
    );
    combination(
        "F - B (sample sectors)",
        &[(forward, 1.0), (backward, -1.0)],
    );
    combination(
        "F - B (projected sectors)",
        &[(projected_forward, 1.0), (projected_backward, -1.0)],
    );
    assert!(
        projected.pull().abs() < 4.0,
        "projected sectors must preserve the inclusive rate"
    );
}

// ---------------------------------------------------------------------------------------------
// Figure (a): gamma* -> d d~ (g). Pairing the photon legs merges them into edge 0, so the DOT
// edges 2 to 6 become 1 to 5. Loop 0 is the gluon (edge 5) carrying K0 = -l and loop 1 the quark
// line entering the left photon vertex (edge 4), so the quark leaving it carries k = K1. The cuts
// {1, 4} (0), {2, 4, 5} (1, gluon emitted by the quark), {1, 3, 5} (the crossing q q~ g cut of
// the other CFF family) and {2, 3} (2) have the partons (k, -k), (k - l, -k, l), (k, l - k, -l)
// and (k - l, l - k).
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
fn massless_thrust_sectors_follow_figure_a() {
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
            let expected = figure_flags(k, gluon)
                .iter()
                .filter(|(_, pass)| *pass)
                .map(|(edges, _)| id(edges))
                .collect::<Vec<_>>();
            let mut accepted = evaluation.accepted_cuts.clone();
            accepted.sort_unstable();
            let mut expected_sorted = expected.clone();
            expected_sorted.sort_unstable();
            assert_eq!(
                accepted, expected_sorted,
                "{label}: the runtime selectors must reproduce the thrust classification"
            );
            let figure_family = [&FIGURE_LEFT[..], &FIGURE_EMISSION, &FIGURE_RIGHT]
                .iter()
                .enumerate()
                .filter(|(_, edges)| accepted.contains(&id(edges)))
                .map(|(position, _)| position)
                .collect::<Vec<_>>();
            assert_eq!(figure_family, family, "{label}");
            let value = evaluation.value.re.0;
            assert!(value.is_finite());
            println!("{subtraction:?} {label}: accepted cuts {accepted:?}, Re w = {value:+.9e}");
            value
        })
    });
    let [sectors, projected, fixed, unsubtracted] = &values;
    for (position, (label, _, _, subtracted)) in points.iter().enumerate() {
        let same = |a: f64, b: f64| (a - b).abs() <= 1e-12 * a.abs().max(b.abs());
        assert!(same(sectors[position], projected[position]), "{label}");
        if *subtracted {
            // A straddling sector subtracts the q q~ threshold that static subtraction also
            // subtracts.
            assert!(same(sectors[position], fixed[position]), "{label}");
            assert!(!same(sectors[position], unsubtracted[position]), "{label}");
        } else {
            // A sector holding both q q~ cuts, or neither, applies no counterterm.
            assert!(same(sectors[position], unsubtracted[position]), "{label}");
        }
    }
}

#[test]
fn massless_hard_threshold_and_collinear_pinch_approaches() {
    let mut fixture = Fixture::build(&virtual_photon_dot("d"), Beams::VirtualPhoton);
    // The residue of cut 0 meets the threshold of cut 2 at |k - l| = |k|. With k central and
    // k - l not, the two q q~ cuts straddle the selector boundary.
    let hard = |delta: f64| {
        let k = [0.8 * SCALE, 0.0, 0.6 * SCALE];
        let k_minus_l = scale([0.6 * SCALE, 0.0, 0.8 * SCALE], 1.0 + delta);
        figure_point(k, add(k, scale(k_minus_l, -1.0)))
    };
    assert_threshold_pole_cancels(&threshold_scan(
        &mut fixture,
        Observable::CentralThrust,
        hard,
    ));
    // The collinear pinch J = {0, 1} of the figure: k along l with kz = lambda |l| -> 0, inside
    // the sector {0, 1, 2}.
    let collinear = |lambda: f64| {
        let gluon = [SCALE / 2.0, 0.0, 0.0];
        figure_point([1.5 * gluon[0], 0.0, lambda * gluon[0]], gluon)
    };
    let scans = SUBTRACTIONS.map(|subtraction| {
        let points = infrared_scan(
            &mut fixture,
            Observable::CentralThrust,
            subtraction,
            collinear,
        );
        let slope = log_log_slope(&points);
        println!(
            "collinear ray {subtraction:?}: Re w = {} slope {slope:.4}",
            scientific(&points.iter().map(|(_, value)| *value).collect::<Vec<_>>()),
        );
        (points, slope)
    });
    let [sectors, projected, fixed, unsubtracted] = &scans;
    assert_agree(&values(&sectors.0), &values(&unsubtracted.0));
    assert_agree(&values(&projected.0), &values(&unsubtracted.0));
    assert!(
        sectors.1.abs() < 0.1,
        "the collinear limit stays finite, slope {}",
        sectors.1
    );
    assert!(
        (fixed.1 + 2.0).abs() < 0.02,
        "static collinear slope {}",
        fixed.1
    );
}

#[test]
fn eq5_scale_leaves_the_integrand_unchanged() {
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
fn sectors_require_counterterms_for_thresholds_that_are_cuts() {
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
}

#[test]
fn nnlo_ladder_requires_and_uses_reduced_variants_and_iterated_sector_weights() {
    let mut base_generation = generation_settings();
    base_generation.uv.subtract_uv = false;
    base_generation.uv.softct = false;

    // Without generate_observable_sector_variants, the 2-loop side cuts ({2,7}, {4,5}) only
    // have 2-loop subspaces and cannot host the 1-loop G^o_{K_b} subtractions.
    let mut missing_variants = Fixture::build_with(
        EPEM_TTX_NNLO_LADDER_DOT,
        Beams::VirtualPhoton,
        base_generation.clone(),
    );
    let err = missing_variants
        .try_configure(Observable::ForwardPz, Subtraction::Sectors(None))
        .unwrap_err();
    assert!(
        format!("{err:?}").contains("whose loops differ from the generated counterterm space"),
        "expected UnsupportedSubtractionSpace, got: {err:?}"
    );

    // Enabling automatic observable-sector variant generation emits the 1-loop reduced-graph
    // variants alongside the default 2-loop variants and unblocks iterated L x R sectors.
    let mut generation = base_generation;
    generation
        .threshold_subtraction
        .generate_observable_sector_variants = true;
    let mut fixture =
        Fixture::build_with(EPEM_TTX_NNLO_LADDER_DOT, Beams::VirtualPhoton, generation);

    // Soft limit of the left gluon K0 = lambda * K0_hat while K1 and K2 are hard and all cuts
    // stay in the forward hemisphere: both Inclusive and Forward sectors suppress every pinched
    // single and iterated counterterm, keeping integrable 1/lambda scaling (while Static blows up
    // as 1/lambda^2), and Sectors(None) agrees with ProjectedSectors.
    // Note: edge 7 (lmb_id=2) flows into photon_left and edge 2 (top) flows out, so p_t = +K2
    // on {2,7}, p_t = K2 + K0 on {3,6}, and p_t = K2 + K0 + K1 on {4,5}.
    let top_fwd = [0.6 * SCALE, 0.0, 0.8 * SCALE];
    let k0_dir = [0.25 * SCALE, 0.35 * SCALE, 0.15 * SCALE];
    let k1_hard = [0.15 * SCALE, -0.2 * SCALE, 0.05 * SCALE];
    let soft_point = |lambda: f64| [scale(k0_dir, lambda), k1_hard, top_fwd];
    const SOFT_LAMBDAS: [f64; 3] = [1e-2, 1e-3, 1e-4];

    for observable in [Observable::Inclusive, Observable::ForwardPz] {
        let mut scans = Vec::new();
        for subtraction in [
            Subtraction::Sectors(None),
            Subtraction::ProjectedSectors,
            Subtraction::Static,
            Subtraction::None,
        ] {
            fixture.configure(observable, subtraction);
            let ray = SOFT_LAMBDAS
                .iter()
                .map(|&lambda| {
                    (
                        lambda,
                        fixture.evaluate_slice(&soft_point(lambda), true).value.re.0,
                    )
                })
                .collect::<Vec<_>>();
            let slope = log_log_slope(&ray);
            println!(
                "  NNLO soft {observable:?} {subtraction:?}: Re w = {} slope {slope:.4}",
                scientific(&ray.iter().map(|(_, value)| *value).collect::<Vec<_>>())
            );
            scans.push((subtraction, ray, slope));
        }
        let sectors_vals = scans[0].1.iter().map(|(_, v)| *v).collect::<Vec<_>>();
        let projected_vals = scans[1].1.iter().map(|(_, v)| *v).collect::<Vec<_>>();
        if observable == Observable::Inclusive {
            assert_agree(&sectors_vals, &projected_vals);
        }
        assert!(
            (scans[0].2 + 1.0).abs() < 0.08
                && (scans[1].2 + 1.0).abs() < 0.08
                && (scans[3].2 + 1.0).abs() < 0.08,
            "NNLO {observable:?} soft scaling should stay integrable (~ -1), got sectors={}, projected={}, none={}",
            scans[0].2,
            scans[1].2,
            scans[3].2
        );
        assert!(
            scans[2].2 < -1.8,
            "NNLO {observable:?} static subtraction should diverge quadratically (~ -2), got {}",
            scans[2].2
        );
    }

    // Hard threshold crossing where the middle (L=1, R=1) t t~ cut {3, 6} is in the Forward
    // hemisphere while both outer t t~ cuts {2, 7} (left) and {4, 5} (right) are in the Backward
    // hemisphere — activating single left, single right, and iterated (LL/LI/IL/II) weights.
    let top_mid = [0.6 * SCALE, 0.0, 0.8 * SCALE]; // p_t_z = +0.8*SCALE (Forward)
    let top_left_bwd = [0.6 * SCALE, 0.0, -0.8 * SCALE]; // p_t_z = -0.8*SCALE (Backward)
    let top_right_bwd = [0.3 * SCALE, 0.5 * SCALE, -0.7 * SCALE]; // p_t_z = -0.7*SCALE (Backward)
    let hard_mid_point = |delta: f64| {
        let k2 = scale(top_left_bwd, 1.0 + delta);
        let k0 = add(top_mid, scale(k2, -1.0));
        let k1 = add(top_right_bwd, scale(top_mid, -1.0));
        [k0, k1, k2]
    };

    const DELTAS: [f64; 4] = [1e-2, 1e-3, 1e-4, 1e-5];
    let mut scans = Vec::new();
    for subtraction in [
        Subtraction::Sectors(None),
        Subtraction::ProjectedSectors,
        Subtraction::None,
    ] {
        fixture.configure(Observable::ForwardPz, subtraction);
        let scaled = DELTAS
            .iter()
            .map(|&delta| {
                delta
                    * fixture
                        .evaluate_slice(&hard_mid_point(delta), false)
                        .value
                        .re
                        .0
            })
            .collect::<Vec<_>>();
        println!(
            "  NNLO Forward {subtraction:?}: delta * Re w = {}",
            scientific(&scaled)
        );
        scans.push((subtraction, scaled));
    }
    let unsub_pole = scans[2].1[3];
    assert!(
        unsub_pole.abs() > 0.0 && (scans[2].1[2] - unsub_pole).abs() < 1e-2 * unsub_pole.abs(),
        "unsubtracted NNLO hard threshold must approach a nonzero pole residue: {:?}",
        scans[2].1
    );
    for (subtraction, scaled) in &scans[..2] {
        assert!(
            scaled[3].abs() < 1e-3 * unsub_pole.abs() && (scaled[3] / scaled[1]).abs() < 0.03,
            "{subtraction:?} left a hard threshold pole on NNLO ladder: {scaled:?}"
        );
    }

    // Simultaneous left + right hard threshold crossing on the middle (L=1, R=1) cut {3, 6}:
    // both {2, 7} and {4, 5} approach E_{3,6} at distance delta, producing a 1/delta^2 double pole
    // that only cancels when the iterated L x R counterterm carries the exact sector weight.
    let top_right_bwd_eq = [0.0, 0.6 * SCALE, -0.8 * SCALE]; // |p| = SCALE, Backward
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
    for subtraction in [
        Subtraction::Sectors(None),
        Subtraction::ProjectedSectors,
        Subtraction::None,
    ] {
        fixture.configure(Observable::ForwardPz, subtraction);
        let scaled = DELTAS
            .iter()
            .map(|&delta| {
                delta
                    * delta
                    * fixture
                        .evaluate_slice(&double_hard_point(delta), false)
                        .value
                        .re
                        .0
            })
            .collect::<Vec<_>>();
        println!(
            "  NNLO Forward double-threshold {subtraction:?}: delta^2 * Re w = {}",
            scientific(&scaled)
        );
        double_scans.push((subtraction, scaled));
    }
    let unsub_double_pole = double_scans[2].1[3];
    assert!(
        unsub_double_pole.abs() > 0.0
            && (double_scans[2].1[2] - unsub_double_pole).abs() < 2e-2 * unsub_double_pole.abs(),
        "unsubtracted NNLO double threshold must approach a nonzero 1/delta^2 residue: {:?}",
        double_scans[2].1
    );
    for (subtraction, scaled) in &double_scans[..2] {
        assert!(
            scaled[3].abs() < 1e-5 * unsub_double_pole.abs(),
            "{subtraction:?} left a double threshold pole on NNLO ladder: {scaled:?}"
        );
    }
}

#[test]
fn partition_observable_forward_backward_cancels_poles_and_matches_single_hemispheres() {
    let mut fixture = Fixture::build(EPEM_TTX_DOT, Beams::ElectronPositron);

    let afb_runtime = |localization: Option<ObservableSectorLocalization>| {
        let mut runtime: RuntimeSettings = toml::from_str(&format!(
            r#"
[kinematics]
e_cm = {E_CM}

[kinematics.externals]
type = "constant"

[kinematics.externals.data]
{kinematics}

[general]
evaluator_method = "SingleParametric"
mu_r = {E_CM}
m_uv = {E_CM}
generate_events = true

[quantities.afb_q]
type = "afb"
beam_pdg = 11
pdgs = [6]

[observables.afb]
quantity = "afb_q"
kind = "discrete"
domain = {{ type = "explicit_range", min = -1, max = 1 }}
"#,
            kinematics = Beams::ElectronPositron.kinematics(),
        ))
        .unwrap();
        runtime.stability.rotation_axis.clear();
        runtime.stability.levels = vec![StabilityLevelSetting::default_double()];
        match localization {
            Some(loc) => {
                runtime.subtraction.observable_sectors.enabled = true;
                runtime.subtraction.observable_sectors.counterterm_sector = loc;
                runtime.subtraction.observable_sectors.partition_observable =
                    Some("afb".to_string());
            }
            None => runtime.subtraction.disable_threshold_subtraction = true,
        }
        runtime
    };

    // Unknown partition_observable must fail warmup loudly.
    let mut bad_runtime = afb_runtime(Some(ObservableSectorLocalization::Sample));
    bad_runtime
        .subtraction
        .observable_sectors
        .partition_observable = Some("nonexistent".to_string());
    let err = fixture.try_configure_raw(bad_runtime).unwrap_err();
    assert!(
        format!("{err:?}").contains("nonexistent"),
        "expected UnknownPartitionObservable, got: {err:?}"
    );

    const DELTAS: [f64; 4] = [1e-2, 1e-3, 1e-4, 1e-5];
    for (loc, standalone_sub) in [
        (
            ObservableSectorLocalization::Sample,
            Subtraction::Sectors(None),
        ),
        (
            ObservableSectorLocalization::Counterterm,
            Subtraction::ProjectedSectors,
        ),
    ] {
        // Standalone Forward and Backward runs at delta = 1e-4.
        fixture.configure(Observable::Forward, standalone_sub);
        let standalone_fwd = fixture.evaluate(hard_threshold_point(1e-4)).value.re.0;
        fixture.configure(Observable::Backward, standalone_sub);
        let standalone_bwd = fixture.evaluate(hard_threshold_point(1e-4)).value.re.0;

        // Single correlated run partitioned by [observables.afb].
        fixture.try_configure_raw(afb_runtime(Some(loc))).unwrap();
        let mut fwd_scaled = Vec::new();
        let mut bwd_scaled = Vec::new();
        let mut sgn_scaled = Vec::new();
        for &delta in &DELTAS {
            let (total, bins) =
                fixture.evaluate_observable_bins(&hard_threshold_point(delta), "afb", false);
            assert_eq!(bins.len(), 3);
            // AscendingBinId order: -1 = Backward, 0 = Signed (F - B), +1 = Forward.
            let (bwd, sgn, fwd) = (bins[0], bins[1], bins[2]);
            assert_agree(&[sgn], &[fwd - bwd]);
            assert_agree(&[total], &[fwd + bwd]);
            if (delta - 1e-4).abs() < 1e-12 {
                assert_agree(&[fwd], &[standalone_fwd]);
                assert_agree(&[bwd], &[standalone_bwd]);
            }
            fwd_scaled.push(delta * fwd);
            bwd_scaled.push(delta * bwd);
            sgn_scaled.push(delta * sgn);
        }
        println!(
            "  AFB partition {loc:?} delta * [F, B, F-B] at 1e-5 = [{:.3e}, {:.3e}, {:.3e}]",
            fwd_scaled[3], bwd_scaled[3], sgn_scaled[3]
        );
        for (label, scaled) in [("F", &fwd_scaled), ("B", &bwd_scaled), ("F-B", &sgn_scaled)] {
            assert!(
                (scaled[3] / scaled[1]).abs() < 0.02,
                "AFB partition {loc:?} left a 1/delta pole in {label}: {scaled:?}"
            );
        }

        // Soft gluon limit (all cuts Forward): F and F-B stay integrable (~ -1), B == 0.
        const SOFT_LAMBDAS: [f64; 3] = [1e-2, 1e-3, 1e-4];
        let mut f_ray = Vec::new();
        for &lambda in &SOFT_LAMBDAS {
            let (_, bins) =
                fixture.evaluate_observable_bins(&soft_gluon_point(lambda), "afb", true);
            let (bwd, sgn, fwd) = (bins[0], bins[1], bins[2]);
            assert_eq!(bwd, 0.0);
            assert_agree(&[fwd], &[sgn]);
            f_ray.push((lambda, fwd));
        }
        let slope_f = log_log_slope(&f_ray);
        assert!(
            (slope_f + 1.0).abs() < 0.05,
            "AFB partition {loc:?} soft scaling should stay integrable (~ -1), got {slope_f}"
        );
    }
}

#[test]
fn partition_observable_continuous_histogram_splits_same_hemisphere_bins() {
    let mut fixture = Fixture::build(EPEM_TTX_DOT, Beams::ElectronPositron);

    // 4-bin continuous CosTheta histogram on [-1.0, 1.0]: bin 2 = [0.0, 0.5], bin 3 = [0.5, 1.0].
    let hist_runtime = |localization: Option<ObservableSectorLocalization>| {
        let mut runtime: RuntimeSettings = toml::from_str(&format!(
            r#"
[kinematics]
e_cm = {E_CM}

[kinematics.externals]
type = "constant"

[kinematics.externals.data]
{kinematics}

[general]
evaluator_method = "SingleParametric"
mu_r = {E_CM}
m_uv = {E_CM}
generate_events = true

[quantities.top_cos_theta]
type = "particle"
pdgs = [6]
quantity = "CosTheta"

[observables.cos_theta_hist]
quantity = "top_cos_theta"
entry_selection = "leading_only"
kind = "continuous"
x_min = -1.0
x_max = 1.0
n_bins = 4
"#,
            kinematics = Beams::ElectronPositron.kinematics(),
        ))
        .unwrap();
        runtime.stability.rotation_axis.clear();
        runtime.stability.levels = vec![StabilityLevelSetting::default_double()];
        match localization {
            Some(loc) => {
                runtime.subtraction.observable_sectors.enabled = true;
                runtime.subtraction.observable_sectors.counterterm_sector = loc;
                runtime.subtraction.observable_sectors.partition_observable =
                    Some("cos_theta_hist".to_string());
            }
            None => runtime.subtraction.disable_threshold_subtraction = true,
        }
        runtime
    };

    // Left t t~ has cos_theta = +0.8 (bin 3), right t t~ has cos_theta = +0.2 (bin 2):
    // BOTH are in the Forward hemisphere, yet in DIFFERENT continuous histogram bins!
    let top_bin2_dir = [(1.0_f64 - 0.04).sqrt() * SCALE, 0.0, -0.2 * SCALE];
    let same_hemisphere_diff_bin = |delta: f64| {
        let top_right = scale(top_bin2_dir, 1.0 + delta);
        [add(top_right, scale(TOP_LEFT, -1.0)), TOP_LEFT]
    };

    const DELTAS: [f64; 4] = [1e-2, 1e-3, 1e-4, 1e-5];
    fixture.try_configure_raw(hist_runtime(None)).unwrap();
    let unsub_bin3: Vec<f64> = DELTAS
        .iter()
        .map(|&delta| {
            let (_, bins) = fixture.evaluate_observable_bins(
                &same_hemisphere_diff_bin(delta),
                "cos_theta_hist",
                false,
            );
            delta * bins[3]
        })
        .collect();
    let pole = unsub_bin3[3];
    assert!(
        pole.abs() > 0.0 && (unsub_bin3[2] - pole).abs() < 1e-2 * pole.abs(),
        "unsubtracted continuous histogram bin 3 must have a 1/delta pole: {unsub_bin3:?}"
    );

    for loc in [
        ObservableSectorLocalization::Sample,
        ObservableSectorLocalization::Counterterm,
    ] {
        fixture.try_configure_raw(hist_runtime(Some(loc))).unwrap();
        let mut bin2_scaled = Vec::new();
        let mut bin3_scaled = Vec::new();
        for &delta in &DELTAS {
            let (_, bins) = fixture.evaluate_observable_bins(
                &same_hemisphere_diff_bin(delta),
                "cos_theta_hist",
                false,
            );
            assert_eq!(bins.len(), 4);
            assert_eq!(bins[0], 0.0);
            assert_eq!(bins[1], 0.0);
            bin2_scaled.push(delta * bins[2]);
            bin3_scaled.push(delta * bins[3]);
        }
        println!(
            "  CosTheta 4-bin {loc:?}: delta * bin2 = {}, delta * bin3 = {}",
            scientific(&bin2_scaled),
            scientific(&bin3_scaled)
        );
        assert!(
            bin3_scaled[3].abs() < 1e-3 * pole.abs()
                && (bin3_scaled[3] / bin3_scaled[1]).abs() < 0.02,
            "continuous histogram partition {loc:?} left a pole in bin 3: {bin3_scaled:?}"
        );
        assert!(
            bin2_scaled[3].abs() < 1e-3 * pole.abs()
                && (bin2_scaled[3] / bin2_scaled[1]).abs() < 0.02,
            "continuous histogram partition {loc:?} left a pole in bin 2: {bin2_scaled:?}"
        );
    }
}

#[test]
fn nnlo_self_energy_merged_raised_cut_group_uses_dual_sector_weights() {
    let mut generation = generation_settings();
    generation.uv.subtract_uv = false;
    generation.uv.softct = false;
    generation
        .threshold_subtraction
        .generate_observable_sector_variants = true;

    let mut fixture = Fixture::build_with(
        EPEM_TTX_NNLO_SELF_ENERGY_DOT,
        Beams::VirtualPhoton,
        generation,
    );

    // Confirm the fixture actually has a merged 2-cut group with raised LU pole order 2.
    let has_merged_raised = fixture.cross_section.supergraphs[0]
        .derived_data
        .cut_group_data
        .cut_groups
        .iter()
        .any(|group| group.cuts.len() > 1 && group.related_esurface_group.max_occurence >= 2);
    assert!(
        has_merged_raised,
        "fixture must contain a merged cut group with raised LU pole order >= 2"
    );

    // Hard threshold crossing where the merged raised order-2 group {{2, 7}, {4, 7}} is ForwardPz
    // (p_t = K2, z > 0) while the rightmost t t~ cut {5, 6} is Backward (p_t = K2 + K1, z < 0)
    // and the self-energy bubble loop momentum K0 is generic hard.
    let k0_hard = [0.22 * SCALE, -0.31 * SCALE, 0.17 * SCALE];
    let top_fwd = [0.6 * SCALE, 0.0, 0.8 * SCALE];
    let top_bwd = [0.6 * SCALE, 0.0, -0.8 * SCALE];
    let hard_raised_point = |delta: f64| {
        let top_right = scale(top_bwd, 1.0 + delta);
        let k1 = add(top_right, scale(top_fwd, -1.0));
        [k0_hard, k1, top_fwd]
    };

    const DELTAS: [f64; 4] = [1e-2, 1e-3, 1e-4, 1e-5];
    let mut scans = Vec::new();
    for subtraction in [
        Subtraction::Sectors(None),
        Subtraction::ProjectedSectors,
        Subtraction::None,
    ] {
        fixture.configure(Observable::ForwardPz, subtraction);
        // Use arbitrary precision so the 10-order-of-magnitude 1/delta^2 + 1/delta cancellation
        // stays free of f64 roundoff down to delta = 1e-5.
        let values = DELTAS
            .iter()
            .map(|&delta| {
                fixture
                    .evaluate_slice(&hard_raised_point(delta), true)
                    .value
                    .re
                    .0
            })
            .collect::<Vec<_>>();
        let scaled_1 = DELTAS
            .iter()
            .zip(&values)
            .map(|(&delta, &w)| delta * w)
            .collect::<Vec<_>>();
        let scaled_2 = DELTAS
            .iter()
            .zip(&values)
            .map(|(&delta, &w)| delta * delta * w)
            .collect::<Vec<_>>();
        println!(
            "  NNLO self-energy raised-LU ForwardPz {subtraction:?}: delta * Re w = {}, delta^2 * Re w = {}",
            scientific(&scaled_1),
            scientific(&scaled_2),
        );
        scans.push((subtraction, scaled_1, scaled_2));
    }
    // The raised order-2 LU residue differentiates 1/eta(t), producing a 1/delta^2 double pole
    // when unsubtracted. Both the 1/delta^2 leading pole and the 1/delta subleading pole (which
    // requires the HyperDual derivative W'(t) of Eq. (5)) must cancel, leaving a finite O(1)
    // integrand (delta * Re w ~ O(delta)).
    let unsub_double_pole = scans[2].2[3];
    assert!(
        unsub_double_pole.abs() > 0.0
            && (scans[2].2[2] - unsub_double_pole).abs() < 2e-2 * unsub_double_pole.abs(),
        "unsubtracted NNLO self-energy hard threshold must keep a 1/delta^2 pole: {:?}",
        scans[2].2
    );
    for (subtraction, scaled_1, scaled_2) in &scans[..2] {
        assert!(
            scaled_2[3].abs() < 1e-6 * unsub_double_pole.abs(),
            "{subtraction:?} left a 1/delta^2 pole on raised LU cut group: {scaled_2:?}"
        );
        assert!(
            (scaled_1[3] / scaled_1[1]).abs() < 0.02,
            "{subtraction:?} left a subleading 1/delta pole on raised LU cut group (missing W'(t)): {scaled_1:?}"
        );
    }
}

#[test]
fn unified_orientation_sum_cancels_poles_and_preserves_soft_scaling() {
    let mut generation = generation_settings();
    generation.explicit_orientation_sum_only = true;
    generation.evaluator.summed_function_map = true;
    generation
        .threshold_subtraction
        .generate_observable_sector_variants = true;

    let mut fixture = Fixture::build_with(EPEM_TTX_DOT, Beams::ElectronPositron, generation);

    let afb_runtime = |loc: ObservableSectorLocalization| {
        let mut runtime: RuntimeSettings = toml::from_str(&format!(
            r#"
[kinematics]
e_cm = {E_CM}

[kinematics.externals]
type = "constant"

[kinematics.externals.data]
{kinematics}

[general]
evaluator_method = "SummedFunctionMap"
mu_r = {E_CM}
m_uv = {E_CM}
generate_events = false

[quantities.afb_q]
type = "afb"
beam_pdg = 11
pdgs = [6]

[observables.afb]
quantity = "afb_q"
kind = "discrete"
domain = {{ type = "explicit_range", min = -1, max = 1 }}
"#,
            kinematics = Beams::ElectronPositron.kinematics(),
        ))
        .unwrap();
        // Keep rotation stability checks active to exercise non-identity rotations under
        // partition_observable!
        runtime.subtraction.observable_sectors.enabled = true;
        runtime.subtraction.observable_sectors.counterterm_sector = loc;
        runtime.subtraction.observable_sectors.partition_observable = Some("afb".to_string());
        runtime
    };

    const DELTAS: [f64; 4] = [1e-2, 1e-3, 1e-4, 1e-5];
    for loc in [
        ObservableSectorLocalization::Sample,
        ObservableSectorLocalization::Counterterm,
    ] {
        fixture.try_configure_raw(afb_runtime(loc)).unwrap();
        let mut fwd_scaled = Vec::new();
        let mut bwd_scaled = Vec::new();
        let mut sgn_scaled = Vec::new();
        for &delta in &DELTAS {
            let (total, bins) =
                fixture.evaluate_observable_bins(&hard_threshold_point(delta), "afb", false);
            assert_eq!(bins.len(), 3);
            let (bwd, sgn, fwd) = (bins[0], bins[1], bins[2]);
            assert_agree(&[sgn], &[fwd - bwd]);
            assert_agree(&[total], &[fwd + bwd]);
            fwd_scaled.push(delta * fwd);
            bwd_scaled.push(delta * bwd);
            sgn_scaled.push(delta * sgn);
        }
        println!(
            "  Unified SummedFunctionMap AFB {loc:?} delta * [F, B, F-B] at 1e-5 = [{:.3e}, {:.3e}, {:.3e}]",
            fwd_scaled[3], bwd_scaled[3], sgn_scaled[3]
        );
        for (label, scaled) in [("F", &fwd_scaled), ("B", &bwd_scaled), ("F-B", &sgn_scaled)] {
            assert!(
                (scaled[3] / scaled[1]).abs() < 0.02,
                "unified SummedFunctionMap AFB {loc:?} left a pole in {label}: {scaled:?}"
            );
        }

        const SOFT_LAMBDAS: [f64; 3] = [1e-2, 1e-3, 1e-4];
        let mut f_ray = Vec::new();
        for &lambda in &SOFT_LAMBDAS {
            let (_, bins) =
                fixture.evaluate_observable_bins(&soft_gluon_point(lambda), "afb", true);
            assert_eq!(bins[0], 0.0);
            assert_agree(&[bins[2]], &[bins[1]]);
            f_ray.push((lambda, bins[2]));
        }
        let slope_f = log_log_slope(&f_ray);
        assert!(
            (slope_f + 1.0).abs() < 0.05,
            "unified SummedFunctionMap AFB {loc:?} soft scaling should stay integrable (~ -1), got {slope_f}"
        );
    }
}
