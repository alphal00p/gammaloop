//! End-to-end single-pass smooth reference subtraction on the generated NLO
//! `e+ e- -> gamma* -> t t~ (g)` double triangle, whose thresholds are all cuts.
//!
//! Loop 0 is the gluon (edge 7) and loop 1 the top line entering the left photon vertex
//! (edge 6). The left t t~ cut {3, 6} has its top along `K1`, the right t t~ cut {4, 5}
//! along `K1 + K0`; in the residue of {3, 6} the threshold of {4, 5} lies at
//! `|K1 + K0| = |K1|`.

use std::slice;

use feynkit_generator::GenerationType;
use spenso::algebra::complex::Complex;
use symbolica::numerical_integration::{MonteCarloRng, Sample};

use crate::graph::Graph;
use crate::initialisation::test_initialise;
use crate::integrands::HasIntegrand;
use crate::integrands::evaluation::EvaluationResult;
use crate::integrands::process::{
    EvaluationTarget, MomentumSpaceEvaluationInput, ProcessIntegrand, ProcessIntegrandImpl,
};
use crate::model::Model;
use crate::momentum::ThreeMomentum;
use crate::observables::EventProcessingRuntime;
use crate::processes::{CrossSection, ProcessDefinition};
use crate::settings::global::GenerationSettings;
use crate::settings::runtime::{
    LoopRotation, LoopRotationAxis, RotationSetting, SmoothPrimaryTerm, SmoothReference,
    SmoothReferenceSettings, StabilityLevelSetting,
};
use crate::settings::{GlobalSettings, RuntimeSettings};
use crate::utils::{F, load_generic_model};

const EPEM_TTX_DOT: &str = include_str!(
    "../../../../../../tests/resources/graphs/smooth_reference/epem_a_ttx_double_triangle.dot"
);

const E_CM: f64 = 500.0;
/// Loop momenta of the order of `E_cm` keep the LU h-function away from underflow.
const SCALE: f64 = 200.0;
/// Number of in-range bins of every moments observable below.
const MOMENTS: usize = 3;
/// The three Legendre moments of the top angle against the electron, once as one
/// observable and once as three single-moment observables.
const LEGENDRE: &str = "top_legendre";
const SINGLE_MOMENTS: [&str; MOMENTS] = ["top_p0", "top_p1", "top_p2"];

/// Runtime settings with every observable below and no smooth reference.
fn base_settings() -> RuntimeSettings {
    let moment = |name: &str, moments: &str| {
        format!(
            r#"
[quantities.{name}]
type = "particle"
pdgs = [6]
computation = "moments"
quantity = "CosTheta"
beam_pdg = 11
moments = {moments}

[observables.{name}]
quantity = "{name}"
domain = {{ type = "moments" }}
covariance = {{ type = "full" }}
"#
        )
    };
    let observables = [
        moment(LEGENDRE, r#"{ basis = "legendre", degree = 2 }"#),
        moment(
            SINGLE_MOMENTS[0],
            r#"{ basis = "polynomials", coefficients = [[1.0]] }"#,
        ),
        moment(
            SINGLE_MOMENTS[1],
            r#"{ basis = "polynomials", coefficients = [[0.0, 1.0]] }"#,
        ),
        moment(
            SINGLE_MOMENTS[2],
            r#"{ basis = "polynomials", coefficients = [[-0.5, 0.0, 1.5]] }"#,
        ),
    ]
    .concat();
    let mut runtime: RuntimeSettings = toml::from_str(&format!(
        r#"
[kinematics]
e_cm = {E_CM}

[kinematics.externals]
type = "constant"

[kinematics.externals.data]
momenta = [[250.0, 0.0, 0.0, 250.0], [250.0, 0.0, 0.0, -250.0]]
helicities = ["summed_averaged", "summed_averaged"]

[general]
evaluator_method = "SingleParametric"
mu_r = {E_CM}
m_uv = {E_CM}
generate_events = true
{observables}
"#
    ))
    .unwrap();
    runtime.stability.rotation_axis.clear();
    runtime.stability.levels = vec![StabilityLevelSetting::default_double()];
    runtime
}

fn smooth(observable: &str, reference: SmoothReference) -> SmoothReferenceSettings {
    SmoothReferenceSettings {
        observable: observable.to_string(),
        reference,
        ..Default::default()
    }
}

fn smooth_settings(smooth: SmoothReferenceSettings) -> RuntimeSettings {
    let mut runtime = base_settings();
    runtime.subtraction.smooth_reference = Some(smooth);
    runtime
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Precision {
    Double,
    Quad,
}

fn with_precision(mut runtime: RuntimeSettings, precision: Precision) -> RuntimeSettings {
    runtime.stability.levels = vec![match precision {
        Precision::Double => StabilityLevelSetting::default_double(),
        Precision::Quad => StabilityLevelSetting::default_quad(),
    }];
    runtime
}

/// A generated double-triangle cross section and its model.
struct Fixture {
    cross_section: CrossSection,
    model: Model,
}

impl Fixture {
    fn build() -> Self {
        Self::generate(false)
    }

    /// Generate the cross section, with or without the counterterms of its thresholds
    /// that are cuts.
    fn generate(skip_thresholds_that_are_cuts: bool) -> Self {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let graph = Graph::from_dot(EPEM_TTX_DOT, &model).unwrap().remove(0);
        let runtime = base_settings();
        let mut generation = GenerationSettings::default();
        generation.uv.generate_integrated = false;
        generation.evaluator.compile = false;
        // Smooth reference subtraction weights the counterterms of thresholds that are cuts.
        generation
            .threshold_subtraction
            .skip_thresholds_that_are_cuts = skip_thresholds_that_are_cuts;
        generation
            .threshold_subtraction
            .check_esurface_at_generation = false;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .stack_size(256 * 1024 * 1024)
            .build()
            .unwrap();
        let definition = ProcessDefinition::from_graph_list(
            slice::from_ref(&graph),
            GenerationType::CrossSection,
            &model,
        )
        .unwrap();
        let mut cross_section =
            CrossSection::from_graph_list("smooth_reference".to_string(), vec![graph]).unwrap();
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
            cross_section,
            model,
        }
    }

    fn integrand(&mut self) -> &mut ProcessIntegrand {
        self.cross_section.integrand.as_mut().unwrap()
    }

    fn try_configure(&mut self, settings: RuntimeSettings) -> eyre::Result<()> {
        let model = self.model.clone();
        let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
            panic!("a cross section builds a cross-section integrand");
        };
        integrand.settings = settings;
        integrand.warm_up(&model)
    }

    fn configure(&mut self, settings: RuntimeSettings) {
        self.try_configure(settings).unwrap();
    }

    fn settings(&mut self) -> RuntimeSettings {
        let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
            panic!("a cross section builds a cross-section integrand");
        };
        integrand.settings.clone()
    }

    /// Evaluate at spatial loop momenta given in loop-basis order.
    fn evaluate(&mut self, loop_momenta: [[f64; 3]; 2]) -> EvaluationResult {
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
            .evaluate_momentum_configuration(&model, &input, false)
            .unwrap();
        assert!(
            !result.evaluation_metadata.is_nan,
            "evaluation failed: {:?}",
            result.evaluation_metadata.threshold_counterterm_error
        );
        result
    }

    /// The integrand and the in-range smooth bins at `loop_momenta`.
    fn smooth_bins(&mut self, loop_momenta: [[f64; 3]; 2]) -> (Value, Vec<Value>) {
        let result = self.evaluate(loop_momenta);
        (value(&result.integrand_result), bins(&result))
    }

    /// Committed in-range bin sums of every histogram after accumulating `results`.
    fn accumulate(&mut self, results: &[EvaluationResult]) -> Vec<(String, Vec<f64>)> {
        let settings = self.settings();
        let mut runtime = EventProcessingRuntime::from_settings(&settings).unwrap();
        for result in results {
            result
                .accumulate_observables(&mut runtime, &F(1.0))
                .unwrap();
        }
        runtime.update_results().unwrap();
        runtime
            .snapshot_bundle()
            .unwrap()
            .histograms
            .into_iter()
            .map(|(name, histogram)| {
                let bins = histogram.bins.iter().map(|bin| bin.sum_weights).collect();
                (name, bins)
            })
            .collect()
    }
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn scale(a: [f64; 3], factor: f64) -> [f64; 3] {
    a.map(|component| component * factor)
}

/// The top momentum of the left t t~ cut, at `cos theta_t = 0.8` against the electron.
const TOP_LEFT: [f64; 3] = [0.6 * SCALE, 0.0, -0.8 * SCALE];

/// A point at relative distance `delta` from the hard `|K1 + K0| = |K1|` threshold, with
/// the right t t~ cut in the opposite hemisphere.
fn hard_threshold_point(delta: f64) -> [[f64; 3]; 2] {
    let top_right = scale([0.6 * SCALE, 0.0, 0.8 * SCALE], 1.0 + delta);
    [add(top_right, scale(TOP_LEFT, -1.0)), TOP_LEFT]
}

/// Generic points away from every threshold, and one close to the hard threshold.
fn points() -> [[[f64; 3]; 2]; 3] {
    [
        [
            [0.15 * SCALE, -0.25 * SCALE, 0.35 * SCALE],
            [0.6 * SCALE, 0.2 * SCALE, -0.45 * SCALE],
        ],
        [
            [-0.4 * SCALE, 0.1 * SCALE, 0.2 * SCALE],
            [0.1 * SCALE, -0.7 * SCALE, 0.3 * SCALE],
        ],
        hard_threshold_point(1e-3),
    ]
}

/// Real and imaginary part of a complex weight.
type Value = [f64; 2];

fn value(weight: &Complex<F<f64>>) -> Value {
    [weight.re.0, weight.im.0]
}

/// The in-range smooth bins of `result`.
fn bins(result: &EvaluationResult) -> Vec<Value> {
    let bins = &result
        .smooth_bins
        .as_ref()
        .expect("smooth reference subtraction reports its bins")
        .bins;
    let in_range = bins.len() - 2;
    let bins = bins.iter().map(value).collect::<Vec<_>>();
    // Moments have no underflow or overflow.
    assert_eq!(bins[in_range..], [[0.0; 2]; 2]);
    bins[..in_range].to_vec()
}

/// `sum_i c_i v_i`.
fn combine(terms: &[(f64, Value)]) -> Value {
    terms
        .iter()
        .fold([0.0; 2], |[re, im], (coefficient, [x, y])| {
            [re + coefficient * x, im + coefficient * y]
        })
}

#[track_caller]
fn assert_close(left: Value, right: Value, scale: f64, tolerance: f64) {
    assert!(
        left.iter()
            .zip(right)
            .all(|(left, right)| (left - right).abs() <= tolerance * scale),
        "{left:?} differs from {right:?} beyond {tolerance:e} of {scale:e}"
    );
}

/// The largest absolute real or imaginary part.
fn magnitude(values: &[Value]) -> f64 {
    values
        .iter()
        .flatten()
        .fold(0.0, |max, value| max.max(value.abs()))
}

/// One pass over the residues and counterterms yields all moments, identical to separate
/// single-moment runs at every precision.
#[test]
fn three_moments_in_one_pass_match_single_moment_runs() {
    let mut fixture = Fixture::build();
    for precision in [Precision::Double, Precision::Quad] {
        for reference in [
            SmoothReference::CutGroup,
            SmoothReference::Mean,
            SmoothReference::Zero,
        ] {
            for point in points() {
                fixture.configure(with_precision(
                    smooth_settings(smooth(LEGENDRE, reference)),
                    precision,
                ));
                let (primary, moments) = fixture.smooth_bins(point);
                assert_eq!(primary, moments[0], "the default primary is bin 0");
                let scale = magnitude(&moments);
                assert!(scale > 0.0);
                for (moment, observable) in SINGLE_MOMENTS.into_iter().enumerate() {
                    fixture.configure(with_precision(
                        smooth_settings(smooth(observable, reference)),
                        precision,
                    ));
                    let (single, bins) = fixture.smooth_bins(point);
                    assert_eq!(bins.len(), 1, "{observable} has one moment");
                    assert_eq!(single, bins[0]);
                    assert_close(moments[moment], single, scale, 1e-12);
                }
            }
        }
    }
}

/// Native Quad results reach the observables at their own precision: the smooth
/// observable is filled from the smooth bins, never from the events, and ordinary
/// observables keep their event fills.
#[test]
fn native_precision_smooth_bins_fill_only_their_observable() {
    let mut fixture = Fixture::build();
    for precision in [Precision::Double, Precision::Quad] {
        fixture.configure(with_precision(
            smooth_settings(smooth(LEGENDRE, SmoothReference::CutGroup)),
            precision,
        ));
        let results = points().map(|point| fixture.evaluate(point));
        assert_eq!(
            results
                .iter()
                .all(|result| result.native_observables.is_some()),
            precision == Precision::Quad
        );
        let histograms = fixture.accumulate(&results);
        let histogram = |name: &str| {
            histograms
                .iter()
                .find(|(histogram, _)| histogram == name)
                .map(|(_, bins)| bins.clone())
                .unwrap()
        };
        // The histograms accumulate the real part of the weights.
        let legendre = histogram(LEGENDRE);
        let scale = legendre.iter().fold(0.0_f64, |max, bin| max.max(bin.abs()));
        for (moment, bin) in legendre.iter().enumerate() {
            let expected = results
                .iter()
                .map(|result| bins(result)[moment][0])
                .sum::<f64>();
            assert!(
                (bin - expected).abs() <= 1e-14 * scale,
                "{bin:e} differs from {expected:e}"
            );
        }
        // Ordinary observables are filled from the events, whose LU weights carry
        // unweighted counterterms, so they differ from the smooth bins.
        let events = histogram(SINGLE_MOMENTS[1]);
        assert!(events[0].is_finite() && events[0] != legendre[1]);
    }
}

/// With `O = 1` every cut-threshold counterterm weight `O_k - O_ref` vanishes, so the
/// zeroth moment is the unsubtracted inclusive rate when every threshold is a cut.
#[test]
fn zeroth_moment_with_cut_group_reference_is_the_unsubtracted_inclusive_rate() {
    let mut fixture = Fixture::build();
    for point in points() {
        fixture.configure(smooth_settings(smooth(LEGENDRE, SmoothReference::CutGroup)));
        let (zeroth, _) = fixture.smooth_bins(point);
        let mut unsubtracted = base_settings();
        unsubtracted.subtraction.disable_threshold_subtraction = true;
        fixture.configure(unsubtracted);
        let inclusive = fixture.evaluate(point);
        assert!(inclusive.smooth_bins.is_none());
        let inclusive = value(&inclusive.integrand_result);
        assert_close(zeroth, inclusive, magnitude(&[inclusive]), 1e-10);
    }
}

/// The primary integrand is the configured linear combination of bins, and the bins do
/// not depend on it.
#[test]
fn linear_combination_primary_combines_the_bins() {
    let mut fixture = Fixture::build();
    let point = points()[0];
    fixture.configure(smooth_settings(smooth(LEGENDRE, SmoothReference::Mean)));
    let (_, moments) = fixture.smooth_bins(point);
    for (primary, expected) in [
        (
            vec![(0, 1.0), (2, -0.5)],
            combine(&[(1.0, moments[0]), (-0.5, moments[2])]),
        ),
        (vec![(1, 2.0)], combine(&[(2.0, moments[1])])),
    ] {
        fixture.configure(smooth_settings(SmoothReferenceSettings {
            primary: primary
                .into_iter()
                .map(|(bin_id, coefficient)| SmoothPrimaryTerm {
                    bin_id,
                    coefficient,
                })
                .collect(),
            ..smooth(LEGENDRE, SmoothReference::Mean)
        }));
        let (combined, bins) = fixture.smooth_bins(point);
        assert_eq!(bins, moments);
        assert_close(combined, expected, magnitude(&moments), 1e-15);
    }
}

/// Invalid smooth reference settings fail warm-up with a typed error.
#[test]
fn invalid_smooth_reference_settings_fail_warm_up() {
    let mut fixture = Fixture::build();
    let primary = |bin_id, coefficient| {
        smooth_settings(SmoothReferenceSettings {
            primary: vec![SmoothPrimaryTerm {
                bin_id,
                coefficient,
            }],
            ..smooth(LEGENDRE, SmoothReference::CutGroup)
        })
    };
    let mut selected = smooth_settings(smooth(LEGENDRE, SmoothReference::CutGroup));
    let selector: RuntimeSettings = toml::from_str(
        r#"
[quantities.top_pz]
type = "particle"
pdgs = [6]
quantity = "Pz"

[selectors.top_forward]
quantity = "top_pz"
selector = "value_range"
entry_selection = "leading_only"
min = 0.0
"#,
    )
    .unwrap();
    selected.quantities.extend(selector.quantities);
    selected.selectors.extend(selector.selectors);
    for (settings, message) in [
        (
            smooth_settings(smooth("missing", SmoothReference::CutGroup)),
            "missing",
        ),
        (primary(MOMENTS as isize, 1.0), "primary bin 3"),
        (primary(0, f64::NAN), "not finite"),
        (
            smooth_settings(SmoothReferenceSettings {
                primary: vec![
                    SmoothPrimaryTerm {
                        bin_id: 1,
                        coefficient: 1.0,
                    };
                    2
                ],
                ..smooth(LEGENDRE, SmoothReference::CutGroup)
            }),
            "repeats bin 1",
        ),
        (
            smooth_settings(SmoothReferenceSettings {
                reference_cut_group: 17,
                ..smooth(LEGENDRE, SmoothReference::CutGroup)
            }),
            "reference cut group 17",
        ),
        (selected, "selector"),
    ] {
        let error = fixture.try_configure(settings).unwrap_err();
        assert!(
            format!("{error:?}").contains(message),
            "expected an error mentioning {message:?}, got {error:?}"
        );
    }
}

/// `delta |M|` along a ray approaching the hard threshold, for every moment.
fn threshold_scan(fixture: &mut Fixture, settings: RuntimeSettings) -> Vec<[f64; MOMENTS]> {
    const DELTAS: [f64; 5] = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6];
    fixture.configure(settings);
    DELTAS
        .iter()
        .map(|&delta| {
            let (_, bins) = fixture.smooth_bins(hard_threshold_point(delta));
            [0, 1, 2].map(|moment| delta * bins[moment][0].hypot(bins[moment][1]))
        })
        .collect()
}

/// The scan of every moment in scientific notation.
fn scientific(scan: &[[f64; MOMENTS]]) -> String {
    (0..MOMENTS)
        .map(|moment| {
            let values = scan
                .iter()
                .map(|deltas| format!("{:.3e}", deltas[moment]))
                .collect::<Vec<_>>();
            format!("M{moment} [{}]", values.join(" "))
        })
        .collect::<Vec<_>>()
        .join(", ")
}

/// The weighted counterterms cancel the hard-threshold pole of every moment, for every
/// reference, while the smooth moments without counterterms keep it.
#[test]
fn threshold_pole_cancels_in_every_moment() {
    let mut fixture = Fixture::build();
    let mut unsubtracted = smooth_settings(smooth(LEGENDRE, SmoothReference::CutGroup));
    unsubtracted.subtraction.disable_threshold_subtraction = true;
    let unsubtracted = threshold_scan(&mut fixture, unsubtracted);
    println!(
        "  without counterterms: delta |M| = {}",
        scientific(&unsubtracted)
    );
    // The two t t~ cuts sit at cos theta_t = +-0.8: the odd moment keeps the pole.
    let pole = unsubtracted[4][1];
    assert!(
        pole > 0.0 && (unsubtracted[3][1] - pole).abs() < 1e-3 * pole,
        "without counterterms delta |M1| approaches the pole residue: {unsubtracted:?}"
    );
    for reference in [
        SmoothReference::CutGroup,
        SmoothReference::Mean,
        SmoothReference::Zero,
    ] {
        let scan = threshold_scan(&mut fixture, smooth_settings(smooth(LEGENDRE, reference)));
        println!("  {reference:?}: delta |M| = {}", scientific(&scan));
        for moment in 0..MOMENTS {
            let scaled = scan.iter().map(|deltas| deltas[moment]).collect::<Vec<_>>();
            assert!(
                scaled[4] < 1e-4 * pole
                    && (scaled[4] < 1e-12 * pole || scaled[4] < 0.02 * scaled[2]),
                "{reference:?} leaves a threshold pole in moment {moment}: {scaled:?}"
            );
        }
    }
}

/// Every image of a rotation about the beam axis is a symmetry of `e+ e-` scattering, so
/// the averaged draw equals the unrotated one while each image keeps its own event group.
#[test]
fn loop_rotation_about_the_beam_axis_preserves_every_draw() {
    let mut fixture = Fixture::build();
    let model = fixture.model.clone();
    let settings = smooth_settings(smooth(LEGENDRE, SmoothReference::CutGroup));
    fixture.configure(settings.clone());
    let mut grid = fixture.integrand().create_grid();
    let mut rng = MonteCarloRng::new(7, 0);
    let samples = (0..4)
        .map(|_| {
            let mut sample = Sample::new();
            grid.sample(&mut rng, &mut sample);
            sample
        })
        .collect::<Vec<_>>();
    let evaluate = |fixture: &mut Fixture, rotation: Option<LoopRotation>| {
        let mut settings = settings.clone();
        settings.general.loop_rotation = rotation;
        fixture.configure(settings);
        fixture
            .integrand()
            .evaluate_samples_raw(
                EvaluationTarget::Physical(&model),
                &samples,
                0,
                false,
                false,
                Complex::new_zero(),
            )
            .unwrap()
            .samples
    };
    let unrotated = evaluate(&mut fixture, None);
    assert!(
        unrotated
            .iter()
            .all(|result| !result.event_groups.is_empty())
    );
    let draws = |results: &[EvaluationResult]| {
        results
            .iter()
            .map(|result| {
                let mut values = bins(result);
                values.push(value(&result.integrand_result));
                values
            })
            .collect::<Vec<_>>()
    };
    let unrotated_draws = draws(&unrotated);
    let beam = |axis: [f64; 3], images| LoopRotationAxis { axis, images };
    for (rotation, images) in [
        (LoopRotation::single([0.0, 0.0, 2.0], 4), 4),
        (LoopRotation::single([0.0, 0.0, -1.0], 3), 3),
        // The product C_2 x C_3 about the beam is the cyclic group C_6.
        (
            LoopRotation {
                axes: vec![beam([0.0, 0.0, 1.0], 2), beam([0.0, 0.0, -3.0], 3)],
                deduplicate: false,
            },
            6,
        ),
        // C_4 contains C_2: deduplication keeps the four quarter turns.
        (
            LoopRotation {
                axes: vec![beam([0.0, 0.0, 1.0], 4), beam([0.0, 0.0, 1.0], 2)],
                deduplicate: true,
            },
            4,
        ),
    ] {
        let rotated = evaluate(&mut fixture, Some(rotation));
        for ((unrotated, rotated), (unrotated_values, rotated_values)) in unrotated
            .iter()
            .zip(&rotated)
            .zip(unrotated_draws.iter().zip(draws(&rotated)))
        {
            let scale = magnitude(unrotated_values);
            for (unrotated, rotated) in unrotated_values.iter().zip(rotated_values) {
                assert_close(rotated, *unrotated, scale, 1e-10);
            }
            assert_eq!(
                rotated.event_groups.len(),
                images * unrotated.event_groups.len()
            );
        }
    }
    // Rotations moving the beam are exact changes of variables but no symmetry of the
    // draw, so they move the evaluated points. This includes the multi-axis groups
    // `D_2 = C_2(x) x C_2(z)` and `C_2(x) x C_3(1, 1, 1)`.
    let x2 = beam([1.0, 0.0, 0.0], 2);
    let tilted_rotations = [
        (LoopRotation::single([1.0, 1.0, 1.0], 3), 3),
        (
            LoopRotation {
                axes: vec![x2, beam([0.0, 0.0, 1.0], 2)],
                deduplicate: false,
            },
            4,
        ),
        (
            LoopRotation {
                axes: vec![x2, beam([1.0, 1.0, 1.0], 3)],
                deduplicate: false,
            },
            6,
        ),
    ];
    let mut tilted_draws = Vec::new();
    for (rotation, images) in tilted_rotations {
        let tilted = evaluate(&mut fixture, Some(rotation));
        for (unrotated, tilted) in unrotated.iter().zip(&tilted) {
            assert_eq!(
                tilted.event_groups.len(),
                images * unrotated.event_groups.len()
            );
        }
        let tilted = draws(&tilted);
        assert!(magnitude(&tilted.concat()).is_finite());
        assert!(
            unrotated_draws
                .iter()
                .zip(&tilted)
                .any(|(unrotated, tilted)| {
                    let scale = magnitude(unrotated);
                    unrotated.iter().zip(tilted).any(|(unrotated, tilted)| {
                        unrotated
                            .iter()
                            .zip(tilted)
                            .any(|(unrotated, tilted)| (unrotated - tilted).abs() > 1e-6 * scale)
                    })
                })
        );
        tilted_draws.push(tilted);
    }
    // The beam half turn of D_2 is a symmetry, so D_2 averages the same draws as C_2(x).
    let half_turn = draws(&evaluate(
        &mut fixture,
        Some(LoopRotation::single([1.0, 0.0, 0.0], 2)),
    ));
    for (dihedral, half_turn) in tilted_draws[1].iter().zip(&half_turn) {
        let scale = magnitude(half_turn);
        for (dihedral, half_turn) in dihedral.iter().zip(half_turn) {
            assert_close(*dihedral, *half_turn, scale, 1e-10);
        }
    }
}

/// Every smooth bin is checked under the stability rotations. A primary that is exactly
/// zero is stable at any requirement, so only the other bins can escalate the point.
#[test]
fn unstable_non_primary_smooth_bins_escalate_the_precision() {
    let mut fixture = Fixture::build();
    let settings = |required_precision: f64| {
        let mut settings = smooth_settings(SmoothReferenceSettings {
            primary: vec![SmoothPrimaryTerm {
                bin_id: 0,
                coefficient: 0.0,
            }],
            ..smooth(LEGENDRE, SmoothReference::CutGroup)
        });
        settings.stability.rotation_axis = vec![RotationSetting::EulerAngles {
            alpha: 0.3,
            beta: 0.7,
            gamma: -0.4,
        }];
        settings.stability.escalate_if_exact_zero = false;
        let mut double = StabilityLevelSetting::default_double();
        double.required_precision_for_re = required_precision;
        double.required_precision_for_im = required_precision;
        settings.stability.levels = vec![double, StabilityLevelSetting::default_quad()];
        settings
    };
    for (required_precision, levels) in [(1e-5, 1), (1e-300, 2)] {
        fixture.configure(settings(required_precision));
        let result = fixture.evaluate(points()[0]);
        assert_eq!(value(&result.integrand_result), [0.0, 0.0]);
        assert!(magnitude(&bins(&result)) > 0.0);
        let metadata = &result.evaluation_metadata;
        assert_eq!(
            metadata.stability_results.len(),
            levels,
            "{required_precision:e}"
        );
        assert_eq!(
            metadata.final_precision(),
            Some(if levels == 1 {
                crate::settings::runtime::Precision::Double
            } else {
                crate::settings::runtime::Precision::Quad
            })
        );
    }
}

/// Photon exchange is forward-backward symmetric, so the beam-reversing half turn
/// `C_2(x)` cancels the odd Legendre moment between its two images to machine precision,
/// `M1 = 0 ± ε S` with `S` the sum of the images' `|M1|`. The absolute allowance
/// bounds that noise relative to `S`, so the draw stays at double precision; without
/// the allowance, or with one below the genuine probe discrepancy, it still escalates.
#[test]
fn symmetry_cancelled_moments_under_loop_rotation_stay_at_double_precision() {
    use crate::integrands::evaluation::StabilityStatus;
    use crate::settings::runtime::Precision as StabilityPrecision;

    let mut fixture = Fixture::build();
    let model = fixture.model.clone();
    let settings = |required_precision: f64, ecm_relative_tolerance: f64| {
        let mut settings = smooth_settings(smooth(LEGENDRE, SmoothReference::CutGroup));
        settings.general.loop_rotation = Some(LoopRotation::single([1.0, 0.0, 0.0], 2));
        settings.stability.rotation_axis = vec![RotationSetting::EulerAngles {
            alpha: 0.3,
            beta: 0.7,
            gamma: -0.4,
        }];
        settings.stability.escalate_if_exact_zero = false;
        // A 2 -> 2 cross section (and its dimensionless moments) has energy dimension -2.
        settings.stability.integrated_energy_dimension = Some(-2);
        let level = |mut level: StabilityLevelSetting| {
            level.required_precision_for_re = required_precision;
            level.required_precision_for_im = required_precision;
            level.ecm_relative_tolerance_for_re = ecm_relative_tolerance;
            level.ecm_relative_tolerance_for_im = ecm_relative_tolerance;
            level
        };
        settings.stability.levels = vec![
            level(StabilityLevelSetting::default_double()),
            level(StabilityLevelSetting::default_quad()),
        ];
        settings
    };
    fixture.configure(settings(1e-5, 0.0));
    let mut grid = fixture.integrand().create_grid();
    let mut rng = MonteCarloRng::new(11, 0);
    let samples = (0..4)
        .map(|_| {
            let mut sample = Sample::new();
            grid.sample(&mut rng, &mut sample);
            sample
        })
        .collect::<Vec<_>>();
    let mut evaluate =
        |samples: &[Sample<F<f64>>], required_precision: f64, ecm_relative_tolerance: f64| {
            fixture.configure(settings(required_precision, ecm_relative_tolerance));
            let results = fixture
                .integrand()
                .evaluate_samples_raw(
                    EvaluationTarget::Physical(&model),
                    samples,
                    0,
                    false,
                    false,
                    Complex::new_zero(),
                )
                .unwrap()
                .samples;
            for result in &results {
                assert!(!result.evaluation_metadata.is_nan);
            }
            results
        };
    let levels = |results: &[EvaluationResult]| {
        results
            .iter()
            .map(|result| {
                let metadata = &result.evaluation_metadata;
                (
                    metadata.final_precision().unwrap(),
                    metadata.stability_results.last().unwrap().status.clone(),
                )
            })
            .collect::<Vec<_>>()
    };

    // Without an absolute allowance, the cancelled moment has O(1) relative probe
    // discrepancy at every precision.
    let unrelaxed = evaluate(&samples, 1e-5, 0.0);
    for result in &unrelaxed {
        let bins = bins(result);
        assert!(
            bins[1]
                .iter()
                .all(|m1| m1.abs() <= 1e-12 * magnitude(&bins))
        );
        assert!(magnitude(&bins) > 0.0);
    }
    for (precision, status) in levels(&unrelaxed) {
        assert_eq!(precision, StabilityPrecision::Quad);
        assert!(matches!(status, StabilityStatus::Unstable(_)), "{status:?}");
    }

    // At unit weight the E_cm allowance (about 1.6e3 here) exceeds every bin of these
    // draws. A large outer weight makes the weighted image scale S |wgt| about 1e15,
    // so that the double-precision noise ε S |wgt| of the cancelled moment exceeds
    // any E_cm allowance below 1e-4. Smooth bins are reported before that weight.
    let (heavy, heavy_unrelaxed): (Vec<_>, Vec<_>) = samples
        .iter()
        .zip(&unrelaxed)
        .filter_map(|(sample, result)| {
            let scale = magnitude(&bins(result));
            (scale > 1e-6).then(|| {
                let mut sample = sample.clone();
                let (Sample::Continuous(weight, _)
                | Sample::Discrete(weight, ..)
                | Sample::Uniform(weight, ..)) = &mut sample;
                *weight = F(1e15 / scale);
                (sample, result)
            })
        })
        .unzip();
    assert!(heavy.len() >= 2);

    // An allowance of 1e-8 of the uncancelled image scale accepts the cancellation.
    let relaxed = evaluate(&heavy, 1e-5, 1e-8);
    for (precision, status) in levels(&relaxed) {
        assert_eq!(precision, StabilityPrecision::Double);
        assert!(matches!(status, StabilityStatus::Stable(_)), "{status:?}");
    }
    for (relaxed, unrelaxed) in relaxed.iter().zip(heavy_unrelaxed) {
        let scale = magnitude(&bins(unrelaxed));
        for (relaxed, unrelaxed) in bins(relaxed).iter().zip(bins(unrelaxed)) {
            assert_close(*relaxed, unrelaxed, scale, 1e-10);
        }
    }

    // An allowance below the double-precision noise, 1e-30 of the image scale, still
    // escalates the cancelled moment.
    let strict = evaluate(&heavy, 1e-5, 1e-30);
    for (precision, _) in levels(&strict) {
        assert_eq!(precision, StabilityPrecision::Quad);
    }
}

/// A continuous histogram coexists with the smooth observable: it is filled from the
/// events, while the smooth observable is filled from the smooth bins alone.
#[test]
fn continuous_histogram_coexists_with_the_smooth_observable() {
    let mut fixture = Fixture::build();
    let mut settings = smooth_settings(smooth(LEGENDRE, SmoothReference::CutGroup));
    let continuous: RuntimeSettings = toml::from_str(
        r#"
[quantities.top_cos]
type = "particle"
pdgs = [6]
quantity = "CosTheta"
beam_pdg = 11

[observables.top_cos]
quantity = "top_cos"
x_min = -1.0
x_max = 1.0
n_bins = 20
"#,
    )
    .unwrap();
    settings.quantities.extend(continuous.quantities);
    settings.observables.extend(continuous.observables);
    fixture.configure(settings);
    let results = points().map(|point| fixture.evaluate(point));
    let histograms = fixture.accumulate(&results);
    let histogram = |name: &str| {
        histograms
            .iter()
            .find(|(histogram, _)| histogram == name)
            .map(|(_, bins)| bins.clone())
            .unwrap()
    };
    let angle = histogram("top_cos");
    assert_eq!(angle.len(), 20);
    assert!(angle.iter().all(|bin| bin.is_finite()));
    assert!(angle.iter().filter(|bin| **bin != 0.0).count() >= 2);
    let legendre = histogram(LEGENDRE);
    let scale = legendre.iter().fold(0.0_f64, |max, bin| max.max(bin.abs()));
    for (moment, bin) in legendre.iter().enumerate() {
        let expected = results
            .iter()
            .map(|result| bins(result)[moment][0])
            .sum::<f64>();
        assert!(
            (bin - expected).abs() <= 1e-14 * scale,
            "{bin:e} differs from {expected:e}"
        );
    }
}

/// A graph generated without the counterterms of its thresholds that are cuts cannot
/// weight them, so warm-up refuses smooth reference subtraction unless the run has no
/// threshold counterterms at all.
#[test]
fn skipped_cut_threshold_counterterms_fail_warm_up() {
    let mut fixture = Fixture::generate(true);
    let error = fixture
        .try_configure(smooth_settings(smooth(LEGENDRE, SmoothReference::CutGroup)))
        .unwrap_err();
    assert!(
        format!("{error:?}").contains("skip_thresholds_that_are_cuts = false"),
        "{error:?}"
    );
    let mut unsubtracted = smooth_settings(smooth(LEGENDRE, SmoothReference::CutGroup));
    unsubtracted.subtraction.disable_threshold_subtraction = true;
    fixture.configure(unsubtracted);
    assert!(magnitude(&bins(&fixture.evaluate(points()[0]))) > 0.0);
}
