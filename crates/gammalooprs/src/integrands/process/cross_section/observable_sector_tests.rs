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
use crate::processes::{CrossSection, ProcessDefinition};
use crate::settings::global::GenerationSettings;
use crate::settings::runtime::{ObservableSectorLocalization, StabilityLevelSetting};
use crate::settings::{GlobalSettings, RuntimeSettings};
use crate::utils::{F, load_generic_model};

const EPEM_TTX_DOT: &str = include_str!(
    "../../../../../../tests/resources/graphs/observable_sectors/epem_a_ttx_double_triangle.dot"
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

    fn try_configure(
        &mut self,
        observable: Observable,
        subtraction: Subtraction,
    ) -> eyre::Result<()> {
        let settings = runtime_settings(self.beams, observable, subtraction);
        let model = self.model.clone();
        let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
            panic!("a cross section builds a cross-section integrand");
        };
        integrand.settings = settings;
        integrand.warm_up(&model)
    }

    /// Evaluate in double precision at spatial loop momenta given in loop-basis order.
    fn evaluate(&mut self, loop_momenta: [[f64; 3]; 2]) -> Evaluation {
        self.evaluate_in(loop_momenta, false)
    }

    /// Evaluate in arbitrary precision, which resolves the cancellations of infrared limits.
    fn evaluate_precise(&mut self, loop_momenta: [[f64; 3]; 2]) -> Evaluation {
        self.evaluate_in(loop_momenta, true)
    }

    fn evaluate_in(&mut self, loop_momenta: [[f64; 3]; 2], use_arb_prec: bool) -> Evaluation {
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
