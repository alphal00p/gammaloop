//! Smooth reference subtraction with jet weights on the raised poles of the
//! `triple_dotted_bubble`, a `1 -> 2` decay at rest of three serial scalar bubbles
//! with doubled propagators. Every LU residue and every threshold counterterm is of
//! order two.
//!
//! Loops `k1, k2, k3` run through the bubbles of the edges `{1, 2 | 3}`,
//! `{4, 5 | 6}` and `{7, 8 | 9}`. With massive products of mass one, the LU root of
//! the cuts of bubble `i` puts `t |k_i|` at `sqrt(21) / 2`, so in their residues the
//! raised threshold of bubble `j` lies at `|k_j| = |k_i|`.

use std::slice;

use feynkit_generator::GenerationType;
use spenso::algebra::complex::Complex;

use crate::graph::Graph;
use crate::initialisation::test_initialise;
use crate::integrands::evaluation::EvaluationResult;
use crate::integrands::process::{
    MomentumSpaceEvaluationInput, ProcessIntegrand, ProcessIntegrandImpl,
};
use crate::model::Model;
use crate::momentum::ThreeMomentum;
use crate::processes::{CrossSection, ProcessDefinition};
use crate::settings::global::GenerationSettings;
use crate::settings::runtime::{SmoothReference, SmoothReferenceSettings, StabilityLevelSetting};
use crate::settings::{GlobalSettings, RuntimeSettings};
use crate::utils::F;

const TRIPLE_DOTTED_BUBBLE: &str = include_str!(
    "../../../../../../tests/resources/graphs/ir_safe_thresholds/triple_dotted_bubble.dot"
);
const SCALARS_2P_3P_MODEL: &str =
    include_str!("../../../../../../assets/models/json/scalars/scalars_2p_3p.json");

/// Monomial moments `1, x, x^2` of a quantity of the final-state scalars.
const MOMENTS: usize = 3;
const PZ: &str = "pz_moments";
const PT: &str = "pt_moments";
const ENERGY: &str = "energy_moments";
/// Jet energy moments, whose clustering has no smooth description.
const JET_MOMENTS: &str = "jet_energy_moments";

fn runtime_settings() -> RuntimeSettings {
    let moment = |name: &str, quantity: &str| {
        format!(
            r#"
[quantities.{name}]
type = "particle"
pdgs = [1001]
computation = "moments"
quantity = "{quantity}"
moments = {{ basis = "monomial", degree = {degree} }}

[observables.{name}]
quantity = "{name}"
domain = {{ type = "moments" }}
"#,
            degree = MOMENTS - 1
        )
    };
    let observables = [moment(PZ, "Pz"), moment(PT, "PT"), moment(ENERGY, "E")].concat();
    let mut runtime: RuntimeSettings = toml::from_str(&format!(
        r#"
[kinematics]
e_cm = 5.0

[kinematics.externals]
type = "constant"

[kinematics.externals.data]
momenta = [[5.0, 0.0, 0.0, 0.0]]
helicities = ["summed_averaged"]

[general]
generate_events = true
{observables}
[quantities.{JET_MOMENTS}]
type = "jet"
dR = 0.4
computation = "moments"
quantity = "E"
moments = {{ basis = "monomial", degree = 1 }}

[observables.{JET_MOMENTS}]
quantity = "{JET_MOMENTS}"
domain = {{ type = "moments" }}
"#
    ))
    .unwrap();
    runtime.stability.rotation_axis.clear();
    runtime.stability.levels = vec![StabilityLevelSetting::default_double()];
    runtime
}

fn smooth_settings(observable: &str, reference: SmoothReference) -> RuntimeSettings {
    let mut runtime = runtime_settings();
    runtime.subtraction.smooth_reference = Some(SmoothReferenceSettings {
        observable: observable.to_string(),
        reference,
        ..Default::default()
    });
    runtime
}

/// Run `test` on a thread with room for the generation of the raised fixture.
fn with_stack(test: impl FnOnce() + Send + 'static) {
    std::thread::Builder::new()
        .stack_size(64 * 1024 * 1024)
        .spawn(test)
        .unwrap()
        .join()
        .unwrap();
}

struct Fixture {
    cross_section: CrossSection,
    model: Model,
}

impl Fixture {
    fn build() -> Self {
        test_initialise().unwrap();
        let model = Model::from_json(SCALARS_2P_3P_MODEL).unwrap();
        let graph = Graph::from_dot(TRIPLE_DOTTED_BUBBLE, &model)
            .unwrap()
            .remove(0);
        let runtime = runtime_settings();
        let mut generation = GenerationSettings::default();
        generation.uv.softct = false;
        generation.uv.subtract_uv = false;
        generation.uv.generate_integrated = false;
        generation.evaluator.compile = false;
        generation.threshold_subtraction.enable_thresholds = true;
        generation
            .threshold_subtraction
            .check_esurface_at_generation = false;
        // Smooth reference subtraction weights the counterterms of thresholds that are cuts.
        generation
            .threshold_subtraction
            .skip_thresholds_that_are_cuts = false;
        generation
            .threshold_subtraction
            .assume_positive_external_energies = false;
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
            CrossSection::from_graph_list("smooth_reference_raised".to_string(), vec![graph])
                .unwrap();
        cross_section
            .preprocess(&model, &definition, &generation, (&runtime).into(), &pool)
            .unwrap();
        assert!(
            cross_section.supergraphs[0]
                .derived_data
                .cut_group_data
                .cut_groups
                .iter()
                .all(|group| group.related_esurface_group.max_occurence == 2),
            "every LU residue of the fixture is raised"
        );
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

    fn configure(&mut self, settings: RuntimeSettings) {
        let model = self.model.clone();
        let ProcessIntegrand::CrossSection(integrand) = self.integrand() else {
            panic!("a cross section builds a cross-section integrand");
        };
        integrand.settings = settings;
        integrand.warm_up(&model).unwrap();
    }

    /// Evaluate at the loop momenta `k1, k2, k3`.
    fn try_evaluate(&mut self, loop_momenta: [[f64; 3]; 3]) -> eyre::Result<EvaluationResult> {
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
            .evaluate_momentum_configuration(&model, &input, false)
    }

    /// The in-range smooth bins at `loop_momenta`.
    fn smooth_bins(&mut self, loop_momenta: [[f64; 3]; 3]) -> Vec<Value> {
        let result = self.try_evaluate(loop_momenta).unwrap();
        assert!(
            !result.evaluation_metadata.is_nan,
            "evaluation failed: {:?}",
            result.evaluation_metadata.threshold_counterterm_error
        );
        let bins = &result
            .smooth_bins
            .as_ref()
            .expect("smooth reference subtraction reports its bins")
            .bins;
        bins[..bins.len() - 2].iter().map(value).collect()
    }
}

/// Real and imaginary part of a complex weight.
type Value = [f64; 2];

fn value(weight: &Complex<F<f64>>) -> Value {
    [weight.re.0, weight.im.0]
}

fn norm([re, im]: Value) -> f64 {
    re.hypot(im)
}

/// Generic loop momenta, away from every threshold.
const GENERIC: [[f64; 3]; 3] = [[0.3, -1.1, 0.7], [1.4, 0.5, -0.9], [-0.6, 0.8, 1.9]];

/// Loop momenta at relative distance `delta` from the raised threshold
/// `|k3| = |k1|` of the residues of bubbles one and three, with `k1` and `k3` in
/// different directions and `|k2|` away from both.
///
/// The thresholds `|k2| = |k1|` and `|k2| = |k3|` of the bubbles adjacent to the
/// middle one are not used: there the threshold counterterm of the third cut group
/// is itself singular, so even the integrand without smooth reference keeps a
/// double pole.
fn threshold_point(delta: f64) -> [[f64; 3]; 3] {
    let k1 = [0.2, 0.9, -0.4];
    let k1_norm = k1.iter().map(|x| x * x).sum::<f64>().sqrt();
    let direction = [0.6, -0.8, 1.2];
    let direction_norm = direction.iter().map(|x| x * x).sum::<f64>().sqrt();
    let k3 = direction.map(|x| x * k1_norm * (1.0 + delta) / direction_norm);
    [k1, [1.0, 0.4, -0.3], k3]
}

/// Every cut conserves the vanishing spatial momentum of the decay along each map,
/// so the jets of the constant and the linear `pz` moments are exact. With the zero
/// reference every weight is the owner's, so these bins are `2` and `0` times the
/// integrand without smooth reference.
#[test]
fn conserved_moments_of_raised_residues_are_exact() {
    with_stack(|| {
        let mut fixture = Fixture::build();
        for point in [GENERIC, threshold_point(1e-2)] {
            fixture.configure(runtime_settings());
            let integrand = value(&fixture.try_evaluate(point).unwrap().integrand_result);
            let scale = norm(integrand);
            assert!(scale > 0.0 && scale.is_finite(), "{integrand:?}");
            fixture.configure(smooth_settings(PZ, SmoothReference::Zero));
            let bins = fixture.smooth_bins(point);
            for part in 0..2 {
                assert!(
                    (bins[0][part] - 2.0 * integrand[part]).abs() <= 1e-10 * scale,
                    "the count moment {:?} is not twice the integrand {integrand:?}",
                    bins[0]
                );
                assert!(
                    bins[1][part].abs() <= 1e-10 * scale,
                    "the linear pz moment {:?} of the integrand {integrand:?} does not vanish",
                    bins[1]
                );
            }
            // The quadratic moment depends on the direction of each cut.
            assert!(norm(bins[2]) > 1e-6 * scale, "{bins:?}");
        }
    });
}

/// `delta |M|` of every moment along the ray to the raised threshold. Closer
/// points lose the cancellation of the `1 / delta^3` residues to double precision.
fn threshold_scan(fixture: &mut Fixture, settings: RuntimeSettings) -> Vec<[f64; MOMENTS]> {
    const DELTAS: [f64; 3] = [1e-2, 1e-3, 1e-4];
    fixture.configure(settings);
    DELTAS
        .iter()
        .map(|&delta| {
            let bins = fixture.smooth_bins(threshold_point(delta));
            [0, 1, 2].map(|moment| delta * norm(bins[moment]))
        })
        .collect()
}

/// The derivative of a raised LU residue turns the double threshold pole into a
/// triple one. The jet-weighted raised threshold counterterms cancel every pole of
/// each moment whose weight varies along the counterterm maps, for every reference,
/// while the moments without counterterms keep them.
#[test]
fn jet_weighted_counterterms_cancel_raised_threshold_poles() {
    with_stack(|| {
        let mut fixture = Fixture::build();
        for observable in [PZ, PT, ENERGY] {
            let mut unsubtracted = smooth_settings(observable, SmoothReference::CutGroup);
            unsubtracted.subtraction.disable_threshold_subtraction = true;
            let unsubtracted = threshold_scan(&mut fixture, unsubtracted);
            println!("  {observable} without counterterms: delta |M| = {unsubtracted:?}");
            // All cuts share the energy at their LU roots, so the bare energy moments
            // keep only the double pole of the derivative of the observable.
            let pole = unsubtracted[2][2];
            assert!(
                pole > 50.0 * unsubtracted[0][2],
                "without counterterms {observable} keeps a pole: {unsubtracted:?}"
            );
            for reference in [
                SmoothReference::CutGroup,
                SmoothReference::Mean,
                SmoothReference::Zero,
            ] {
                let scan = threshold_scan(&mut fixture, smooth_settings(observable, reference));
                println!("  {observable} {reference:?}: delta |M| = {scan:?}");
                for moment in 0..MOMENTS {
                    let scaled = scan.iter().map(|deltas| deltas[moment]).collect::<Vec<_>>();
                    // Finite bins scale `delta |M|` down by a decade per decade.
                    assert!(
                        scaled[2] < 1e-6 * pole && scaled[2] <= 0.05 * scaled[0],
                        "{observable} {reference:?} leaves a threshold pole in moment {moment}: {scaled:?}"
                    );
                }
            }
        }
    });
}

/// A raised weight that is neither certified constant nor smooth fails closed, and
/// a jet without a derivative at the evaluated point gives NaN bins.
#[test]
fn raised_weights_without_finite_jets_fail_closed() {
    with_stack(|| {
        let mut fixture = Fixture::build();
        fixture.configure(smooth_settings(JET_MOMENTS, SmoothReference::CutGroup));
        let error = fixture.try_evaluate(GENERIC).unwrap_err();
        assert!(
            format!("{error:?}").contains("its jet cannot be evaluated because"),
            "{error:?}"
        );

        // The final state of bubble three is along the beam axis, where `pT` has no
        // derivative but `pz` has.
        let mut point = GENERIC;
        point[2] = [0.0, 0.0, 1.7];
        fixture.configure(smooth_settings(PZ, SmoothReference::Zero));
        assert!(
            fixture
                .smooth_bins(point)
                .iter()
                .flatten()
                .all(|x| x.is_finite())
        );
        fixture.configure(smooth_settings(PT, SmoothReference::Zero));
        let result = fixture.try_evaluate(point).unwrap();
        assert!(result.evaluation_metadata.is_nan);
        assert!(
            result.smooth_bins.is_none(),
            "NaN evaluation must drop smooth_bins instead of returning partial bins"
        );
    });
}

/// Two serial scalar bubbles: bubble 1 (`{1, 2}`, loop `k1`) is simple (`lu_order = 1`),
/// while bubble 2 (`{3, 4 | 5}`, loop `k2`) has a doubled propagator (`lu_order = 2`).
const MIXED_SIMPLE_DOTTED_BUBBLE: &str = r#"digraph feynkit {
  graph [feynkit_name="\"mixed_simple_dotted_bubble\"", model_fingerprint="d51687b3c8bfceff6abd408e5afbe722773a7152ccb15916644ff85b5030af76", symmetry_factor=1, overall_factor="1", numerator="𝑖", numerator_prefactor="𝑖", projector="1", loop_momentum_edges="1,3", loop_momentum_basis="{\"tree_edges\":[4,2,5],\"loop_edges\":[1,3],\"external_edges\":[0],\"dependent_externals\":[],\"edge_signatures\":{\"0\":{\"loops\":[0,0],\"external\":[1]},\"1\":{\"loops\":[1,0],\"external\":[0]},\"2\":{\"loops\":[-1,0],\"external\":[1]},\"3\":{\"loops\":[0,1],\"external\":[0]},\"4\":{\"loops\":[0,1],\"external\":[0]},\"5\":{\"loops\":[0,-1],\"external\":[1]}}}", half_edge_order="[{\"edge\":0,\"endpoint\":\"target\"},{\"edge\":1,\"endpoint\":\"source\"},{\"edge\":1,\"endpoint\":\"target\"},{\"edge\":3,\"endpoint\":\"source\"},{\"edge\":3,\"endpoint\":\"target\"},{\"edge\":4,\"endpoint\":\"source\"},{\"edge\":4,\"endpoint\":\"target\"},{\"edge\":2,\"endpoint\":\"source\"},{\"edge\":2,\"endpoint\":\"target\"},{\"edge\":5,\"endpoint\":\"source\"},{\"edge\":5,\"endpoint\":\"target\"},{\"edge\":0,\"endpoint\":\"source\"}]", cuts="[{\"cut\":[{\"edge\":4,\"endpoint\":\"source\"},{\"edge\":5,\"endpoint\":\"source\"}],\"left\":{\"half_edges\":[{\"edge\":0,\"endpoint\":\"target\"},{\"edge\":1,\"endpoint\":\"source\"},{\"edge\":1,\"endpoint\":\"target\"},{\"edge\":2,\"endpoint\":\"source\"},{\"edge\":2,\"endpoint\":\"target\"},{\"edge\":3,\"endpoint\":\"source\"},{\"edge\":3,\"endpoint\":\"target\"},{\"edge\":4,\"endpoint\":\"source\"},{\"edge\":5,\"endpoint\":\"source\"}],\"coupling_orders\":{},\"loop_count\":1},\"right\":{\"half_edges\":[{\"edge\":0,\"endpoint\":\"source\"},{\"edge\":4,\"endpoint\":\"target\"},{\"edge\":5,\"endpoint\":\"target\"}],\"coupling_orders\":{},\"loop_count\":0}},{\"cut\":[{\"edge\":3,\"endpoint\":\"source\"},{\"edge\":5,\"endpoint\":\"source\"}],\"left\":{\"half_edges\":[{\"edge\":0,\"endpoint\":\"target\"},{\"edge\":1,\"endpoint\":\"source\"},{\"edge\":1,\"endpoint\":\"target\"},{\"edge\":2,\"endpoint\":\"source\"},{\"edge\":2,\"endpoint\":\"target\"},{\"edge\":3,\"endpoint\":\"source\"},{\"edge\":5,\"endpoint\":\"source\"}],\"coupling_orders\":{},\"loop_count\":1},\"right\":{\"half_edges\":[{\"edge\":0,\"endpoint\":\"source\"},{\"edge\":3,\"endpoint\":\"target\"},{\"edge\":4,\"endpoint\":\"source\"},{\"edge\":4,\"endpoint\":\"target\"},{\"edge\":5,\"endpoint\":\"target\"}],\"coupling_orders\":{},\"loop_count\":0}},{\"cut\":[{\"edge\":1,\"endpoint\":\"source\"},{\"edge\":2,\"endpoint\":\"source\"}],\"left\":{\"half_edges\":[{\"edge\":0,\"endpoint\":\"target\"},{\"edge\":1,\"endpoint\":\"source\"},{\"edge\":2,\"endpoint\":\"source\"}],\"coupling_orders\":{},\"loop_count\":0},\"right\":{\"half_edges\":[{\"edge\":0,\"endpoint\":\"source\"},{\"edge\":1,\"endpoint\":\"target\"},{\"edge\":2,\"endpoint\":\"target\"},{\"edge\":3,\"endpoint\":\"source\"},{\"edge\":3,\"endpoint\":\"target\"},{\"edge\":4,\"endpoint\":\"source\"},{\"edge\":4,\"endpoint\":\"target\"},{\"edge\":5,\"endpoint\":\"source\"},{\"edge\":5,\"endpoint\":\"target\"}],\"coupling_orders\":{},\"loop_count\":1}}]", topology_threshold_candidates="[{\"cut\":[{\"edge\":4,\"endpoint\":\"source\"},{\"edge\":5,\"endpoint\":\"source\"}],\"left\":[{\"edge\":0,\"endpoint\":\"target\"},{\"edge\":1,\"endpoint\":\"source\"},{\"edge\":1,\"endpoint\":\"target\"},{\"edge\":2,\"endpoint\":\"source\"},{\"edge\":2,\"endpoint\":\"target\"},{\"edge\":3,\"endpoint\":\"source\"},{\"edge\":3,\"endpoint\":\"target\"},{\"edge\":4,\"endpoint\":\"source\"},{\"edge\":5,\"endpoint\":\"source\"}],\"right\":[{\"edge\":0,\"endpoint\":\"source\"},{\"edge\":4,\"endpoint\":\"target\"},{\"edge\":5,\"endpoint\":\"target\"}]},{\"cut\":[{\"edge\":3,\"endpoint\":\"source\"},{\"edge\":5,\"endpoint\":\"source\"}],\"left\":[{\"edge\":0,\"endpoint\":\"target\"},{\"edge\":1,\"endpoint\":\"source\"},{\"edge\":1,\"endpoint\":\"target\"},{\"edge\":2,\"endpoint\":\"source\"},{\"edge\":2,\"endpoint\":\"target\"},{\"edge\":3,\"endpoint\":\"source\"},{\"edge\":5,\"endpoint\":\"source\"}],\"right\":[{\"edge\":0,\"endpoint\":\"source\"},{\"edge\":3,\"endpoint\":\"target\"},{\"edge\":4,\"endpoint\":\"source\"},{\"edge\":4,\"endpoint\":\"target\"},{\"edge\":5,\"endpoint\":\"target\"}]},{\"cut\":[{\"edge\":1,\"endpoint\":\"source\"},{\"edge\":2,\"endpoint\":\"source\"}],\"left\":[{\"edge\":0,\"endpoint\":\"target\"},{\"edge\":1,\"endpoint\":\"source\"},{\"edge\":2,\"endpoint\":\"source\"}],\"right\":[{\"edge\":0,\"endpoint\":\"source\"},{\"edge\":1,\"endpoint\":\"target\"},{\"edge\":2,\"endpoint\":\"target\"},{\"edge\":3,\"endpoint\":\"source\"},{\"edge\":3,\"endpoint\":\"target\"},{\"edge\":4,\"endpoint\":\"source\"},{\"edge\":4,\"endpoint\":\"target\"},{\"edge\":5,\"endpoint\":\"source\"},{\"edge\":5,\"endpoint\":\"target\"}]}]"];
  v0 [id=0, feynkit_name="dm", numerator="1"];
  v1 [id=1, feynkit_name="v0", numerator="1"];
  v2 [id=2, feynkit_name="v1", numerator="1"];
  v3 [id=3, feynkit_name="v2", numerator="1"];
  v3 -> v1 [id=0, particle_id=1, pdg=1001, particle="scalar_1", directed=false, source_slot=2, target_slot=0, dir=none, external="{\"name\":\"ext0\",\"index\":0,\"state\":\"incoming\",\"connection\":0}", is_dummy=false, numerator="1"];
  v1 -> v2 [id=1, particle_id=1, pdg=1001, particle="scalar_1", directed=false, source_slot=1, target_slot=0, dir=none, external="null", is_dummy=false, numerator="𝑖"];
  v1 -> v2 [id=2, particle_id=1, pdg=1001, particle="scalar_1", directed=false, source_slot=2, target_slot=1, dir=none, external="null", is_dummy=false, numerator="𝑖"];
  v2 -> v0 [id=3, particle_id=1, pdg=1001, particle="scalar_1", directed=false, source_slot=2, target_slot=0, dir=none, external="null", is_dummy=false, numerator="𝑖"];
  v0 -> v3 [id=4, particle_id=1, pdg=1001, particle="scalar_1", directed=false, source_slot=1, target_slot=0, dir=none, external="null", is_dummy=false, numerator="𝑖"];
  v2 -> v3 [id=5, particle_id=1, pdg=1001, particle="scalar_1", directed=false, source_slot=3, target_slot=1, dir=none, external="null", is_dummy=false, numerator="𝑖"];
}"#;

/// Regression for mixed simple/raised cuts (`lu_order = [2, 1]`): when a simple
/// cut cancels a raised cut threshold against a raised reference cut, both sides
/// must use direct dual jets rather than mixing rebuilt scalar and direct jets.
/// Also exercises non-identity stability probe rotations and boosted externals.
#[test]
fn mixed_simple_and_raised_cuts_cancel_poles_and_match_rotated_probes() {
    with_stack(|| {
        test_initialise().unwrap();
        let model = Model::from_json(SCALARS_2P_3P_MODEL).unwrap();
        let graph = Graph::from_dot(MIXED_SIMPLE_DOTTED_BUBBLE, &model)
            .unwrap()
            .remove(0);
        let runtime = runtime_settings();
        let mut generation = GenerationSettings::default();
        generation.uv.softct = false;
        generation.uv.subtract_uv = false;
        generation.uv.generate_integrated = false;
        generation.evaluator.compile = false;
        generation.threshold_subtraction.enable_thresholds = true;
        generation
            .threshold_subtraction
            .check_esurface_at_generation = false;
        generation
            .threshold_subtraction
            .skip_thresholds_that_are_cuts = false;
        generation
            .threshold_subtraction
            .assume_positive_external_energies = false;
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
            CrossSection::from_graph_list("mixed_simple_dotted_bubble".to_string(), vec![graph])
                .unwrap();
        cross_section
            .preprocess(&model, &definition, &generation, (&runtime).into(), &pool)
            .unwrap();
        let mut orders: Vec<usize> = cross_section.supergraphs[0]
            .derived_data
            .cut_group_data
            .cut_groups
            .iter()
            .map(|group| group.related_esurface_group.max_occurence)
            .collect();
        orders.sort_unstable();
        assert_eq!(
            orders,
            vec![1, 2],
            "fixture must have one simple and one raised cut group"
        );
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

        let eval_bins = |cs: &mut CrossSection, settings: RuntimeSettings, point: [[f64; 3]; 2]| {
            let ProcessIntegrand::CrossSection(integrand) = cs.integrand.as_mut().unwrap() else {
                panic!("expected cross-section integrand");
            };
            integrand.settings = settings;
            integrand.warm_up(&model).unwrap();
            let input = MomentumSpaceEvaluationInput {
                loop_momenta: point
                    .iter()
                    .map(|[x, y, z]| ThreeMomentum::new(F(*x), F(*y), F(*z)))
                    .collect(),
                integrator_weight: F(1.0),
                graph_id: Some(0),
                group_id: None,
                orientation: None,
                channel_id: None,
            };
            let result = cs
                .integrand
                .as_mut()
                .unwrap()
                .evaluate_momentum_configuration(&model, &input, false)
                .unwrap();
            assert!(!result.evaluation_metadata.is_nan);
            let bins = &result.smooth_bins.as_ref().unwrap().bins;
            bins[..bins.len() - 2].iter().map(value).collect::<Vec<_>>()
        };

        let mixed_point = |delta: f64| -> [[f64; 3]; 2] {
            let scale = 1.6;
            let k1 = [0.6, -0.5, 0.4];
            let k2 = [-0.3, 0.7, 0.5];
            let norm3 = |[x, y, z]: [f64; 3]| (x * x + y * y + z * z).sqrt();
            let s1 = scale / norm3(k1);
            let s2 = scale * (1.0 + delta) / norm3(k2);
            [
                [k1[0] * s1, k1[1] * s1, k1[2] * s1],
                [k2[0] * s2, k2[1] * s2, k2[2] * s2],
            ]
        };

        let deltas = [1e-2, 1e-3, 1e-4];
        // Test every reference choice including CutGroup(0) (raised) and CutGroup(1) (simple).
        for observable in [PZ, PT, ENERGY] {
            for (reference, ref_group) in [
                (SmoothReference::CutGroup, 0),
                (SmoothReference::CutGroup, 1),
                (SmoothReference::Mean, 0),
                (SmoothReference::Zero, 0),
            ] {
                let mut settings = smooth_settings(observable, reference);
                settings
                    .subtraction
                    .smooth_reference
                    .as_mut()
                    .unwrap()
                    .reference_cut_group = ref_group;
                let scan: Vec<Vec<f64>> = deltas
                    .iter()
                    .map(|&delta| {
                        eval_bins(&mut cross_section, settings.clone(), mixed_point(delta))
                            .into_iter()
                            .map(|bin| delta * norm(bin))
                            .collect()
                    })
                    .collect();
                for moment in 0..MOMENTS {
                    let scaled: Vec<f64> = scan.iter().map(|row| row[moment]).collect();
                    assert!(
                        scaled[2] <= 0.05 * scaled[0] || scaled[2] < 1e-12,
                        "mixed simple/raised {observable} {reference:?}({ref_group}) left a pole in moment {moment}: {scaled:?}"
                    );
                }
            }
        }

        // Non-identity stability probe rotation exercises InverseRotation end-to-end.
        let unrotated = eval_bins(
            &mut cross_section,
            smooth_settings(PZ, SmoothReference::Mean),
            mixed_point(0.25),
        );
        let mut rotated_settings = smooth_settings(PZ, SmoothReference::Mean);
        rotated_settings.stability.rotation_axis = vec![
            toml::from_str("type = 'axis_angle'\naxis = [1.0, 2.0, 3.0]\ncos_theta = 0.25")
                .unwrap(),
        ];
        let rotated = eval_bins(&mut cross_section, rotated_settings, mixed_point(0.25));
        for (moment, (a, b)) in unrotated.iter().zip(&rotated).enumerate() {
            let diff = (a[0] - b[0]).hypot(a[1] - b[1]);
            assert!(
                diff <= 1e-10 * norm(*a).max(1.0),
                "rotated probe mismatch in moment {moment}: unrotated={a:?}, rotated={b:?}"
            );
        }

        // Boosted (non-rest-frame) external momentum stays finite for Pz, PT, and E.
        let mut boosted = smooth_settings(PZ, SmoothReference::Mean);
        boosted.kinematics.externals = toml::from_str(
            r#"
type = "constant"
[data]
momenta = [[5.2, 0.3, -0.4, 1.1]]
helicities = ["summed_averaged"]
"#,
        )
        .unwrap();
        let boosted_bins = eval_bins(&mut cross_section, boosted, mixed_point(0.25));
        assert!(
            boosted_bins.iter().flatten().all(|x| x.is_finite()),
            "boosted smooth bins must be finite: {boosted_bins:?}"
        );
    });
}
