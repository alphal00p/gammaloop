//! The numerator of a vertex that no line touches is a factor of the graph. These tests compare with
//! closed formulas or with the same graph without such a vertex.

use std::f64::consts::PI;

use color_eyre::Result;
use itertools::Itertools;
use spenso::algebra::complex::Complex;
use symbolica::atom::{Atom, AtomCore};
use symbolica::parse;

use crate::graph::Graph;
use crate::initialisation::test_initialise;
use crate::integrands::process::MomentumSpaceEvaluationInput;
use crate::momentum::ThreeMomentum;
use crate::processes::{Amplitude, AmplitudeGraph};
use crate::settings::global::GenerationSettings;
use crate::settings::{GlobalSettings, RuntimeSettings};
use crate::utils::{F, GS, load_generic_model};
use crate::uv::{ApproximationType, RenormalizationPrescriptionSettings, UVgenerationSettings};

/// One loop between `a` and `b`, with lines of mass 1.
const BUBBLE: &str = "ext -> a [id=0]; b -> ext [id=1];
    a -> b [id=2 lmb_id=0]; b -> a [id=3];";
/// Two such loops in a chain.
const CHAIN: &str = "ext -> a [id=0]; c -> ext [id=1]; a -> b [id=2 lmb_id=0]; b -> a [id=3];
    b -> c [id=4 lmb_id=1]; c -> b [id=5];";
/// Two loops without external legs.
const SUNRISE: &str = "a -> b [id=0 lmb_id=0]; a -> b [id=1 lmb_id=1]; b -> a [id=2];";

/// The energy that flows through `BUBBLE`, below the threshold.
const ENERGY: f64 = 0.5;
const MOMENTA: &str = r#"[[0.5, 0.0, 0.0, 0.0], "dependent"]"#;

/// A vertex without any line, whose numerator is a factor.
const LONE_VERTEX: &str = "e [num=5];";
const K: [f64; 3] = [0.2, -0.3, 0.1];
const L: [f64; 3] = [0.1, 0.4, -0.2];

const M_UV: f64 = 3.0;
const LOCALIZATION_SCALE: f64 = 2.0;

/// `body` with the further vertices `vertices`. Numerators are 1 unless given.
fn graph(body: &str, vertices: &str) -> Result<Graph> {
    test_initialise()?;
    let source = format!(
        "digraph g {{ projector=1; num=1; ext [style=invis]; node [num=1];
            edge [particle=scalar_1 num=1]; {body} {vertices} }}"
    );
    let mut graphs = Graph::from_dot(&source, &load_generic_model("scalars"))?;
    assert_eq!(graphs.len(), 1);
    Ok(graphs.remove(0))
}

fn generation(subtract_uv: bool) -> GenerationSettings {
    let mut generation: GenerationSettings = toml::from_str(
        "[threshold_subtraction]
        enable_thresholds = false
        [tropical_subgraph_table]
        disable_tropical_generation = true
        [evaluator]
        compile = false
        summed = false
        summed_function_map = false
        iterative_orientation_optimization = false",
    )
    .unwrap();
    generation.uv.subtract_uv = subtract_uv;
    generation.uv.generate_integrated = subtract_uv;
    generation
}

fn pool() -> Result<rayon::ThreadPool> {
    Ok(rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .stack_size(256 * 1024 * 1024)
        .build()?)
}

fn amplitude(
    graph: Graph,
    generation: &GenerationSettings,
    runtime: &RuntimeSettings,
) -> Result<Amplitude> {
    let model = graph.model.clone();
    let mut amplitude = Amplitude::from_graph_list("dummy_lines", vec![graph])?;
    let pool = pool()?;
    amplitude.preprocess(&model, generation, &runtime.into(), &pool)?;
    let global = GlobalSettings {
        generation: generation.clone(),
        ..Default::default()
    };
    amplitude.build_integrand(&model, "dummy_lines", &global, runtime.into(), &pool)?;
    amplitude.integrand.as_mut().unwrap().warm_up(&model)?;
    Ok(amplitude)
}

fn runtime(momenta: &str) -> Result<RuntimeSettings> {
    let helicities = if momenta == "[]" { "[]" } else { "[0, 0]" };
    runtime_with(momenta, helicities)
}

fn runtime_with(momenta: &str, helicities: &str) -> Result<RuntimeSettings> {
    Ok(toml::from_str(&format!(
        r#"
        [general]
        evaluator_method = "SingleParametric"
        integral_unit = "none"
        disable_flux_factor = true
        mu_r = 1.0
        m_uv = {M_UV:?}
        renormalization_localization_scale = {LOCALIZATION_SCALE:?}
        [kinematics]
        e_cm = 1.0
        [kinematics.externals]
        type = "constant"
        [kinematics.externals.data]
        momenta = {momenta}
        helicities = {helicities}
        [stability]
        rotation_axis = []
        escalate_if_exact_zero = false
        "#
    ))?)
}

/// The integrand of `amplitude` at the given loop momenta.
fn at(amplitude: &mut Amplitude, loop_momenta: &[[f64; 3]]) -> Result<Complex<f64>> {
    let model = amplitude.graphs[0].graph.model.clone();
    let input = MomentumSpaceEvaluationInput {
        loop_momenta: loop_momenta
            .iter()
            .map(|&[x, y, z]| ThreeMomentum::new(F(x), F(y), F(z)))
            .collect(),
        integrator_weight: F(1.0),
        graph_id: Some(0),
        group_id: None,
        orientation: None,
        channel_id: None,
    };
    let integrand = amplitude.integrand.as_mut().unwrap();
    let value = integrand
        .evaluate_momentum_configuration(&model, &input, false)?
        .integrand_result;
    Ok(Complex::new(value.re.0, value.im.0))
}

fn assert_close(value: Complex<f64>, expected: Complex<f64>, tolerance: f64, case: &str) {
    let distance = (value.re - expected.re).hypot(value.im - expected.im);
    let size = expected.re.hypot(expected.im);
    assert!(
        size > 0.0 && distance < tolerance * size,
        "{case}: {value} instead of {expected}"
    );
}

fn square(k: [f64; 3]) -> f64 {
    k.iter().map(|x| x * x).sum()
}

/// `BUBBLE` at the spatial loop momentum `K`, divided by `i`: the energy integral
/// of `1/((k^2 - 1) ((k + p)^2 - 1))`, minus the same with the mass `M_UV` and
/// `p = 0`, plus the integral of the latter over `K` in the MS-bar scheme,
/// spread over `K` with a normalized weight.
fn bubble(subtract_uv: bool, integrated: bool) -> f64 {
    let measure = (2.0 * PI).powi(-3);
    let energy = (square(K) + 1.0).sqrt();
    let bare = measure / (energy * (4.0 * energy.powi(2) - ENERGY.powi(2)));
    if !subtract_uv {
        return bare;
    }
    let local = measure / (4.0 * (square(K) + M_UV.powi(2)).powf(1.5));
    if !integrated {
        return bare - local;
    }
    let integral = -(M_UV.powi(2)).ln() / (16.0 * PI.powi(2));
    let weight = LOCALIZATION_SCALE / (PI * (square(K) + LOCALIZATION_SCALE.powi(2))).powi(2);
    bare - local + integral * weight
}

fn check_bubble(vertices: &str, factor: f64) -> Result<()> {
    for (subtract_uv, integrated) in [(false, false), (true, false), (true, true)] {
        let graph = graph(BUBBLE, vertices)?;
        let mut generation = generation(subtract_uv);
        generation.uv.generate_integrated = integrated;
        let mut amplitude = amplitude(graph, &generation, &runtime(MOMENTA)?)?;
        assert_close(
            at(&mut amplitude, &[K])?,
            Complex::new(0.0, factor * bubble(subtract_uv, integrated)),
            1e-10,
            &format!("vertices '{vertices}', UV subtraction {subtract_uv}, {integrated}"),
        );
    }
    Ok(())
}

#[test]
fn integrand_of_a_bubble() -> Result<()> {
    check_bubble("", 1.0)
}

#[test]
fn integrand_of_a_bubble_beside_a_vertex_without_lines() -> Result<()> {
    check_bubble(LONE_VERTEX, 5.0)
}

/// An index summed between a vertex of the loop and a vertex without lines: here it gives
/// the square of the external momentum.
#[test]
fn integrand_of_a_bubble_with_an_index_outside_the_loop() -> Result<()> {
    let p = "num=\"Q(0,spenso::mink(4,11))\"";
    check_bubble(&format!("a [{p}]; e [{p}];"), ENERGY.powi(2))
}

/// The pole of the loop is that of `1/((k^2 - 1) ((k + p)^2 - 1))`, `i/(16 pi^2 eps)`, and the
/// counterterm its negative; that of `CHAIN` is the product of two of them.
#[test]
fn counterterm_of_loops_beside_a_vertex_without_lines() -> Result<()> {
    let settings = UVgenerationSettings {
        generate_integrated: true,
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        ..Default::default()
    };
    for (body, vertices, factor, loops) in [
        (BUBBLE, "", 1, 1),
        (BUBBLE, LONE_VERTEX, 5, 1),
        (CHAIN, "", 1, 2),
        (CHAIN, LONE_VERTEX, 5, 2),
    ] {
        let graph = graph(body, vertices)?;
        let model = graph.model.clone();
        let found = AmplitudeGraph::new(graph).renormalization_part(&model, &settings)?;
        let pole = parse!("-1i/(16*pi^2)") / Atom::var(GS.dim_epsilon);
        let expected = pole.pow(loops) * Atom::num(factor);
        assert!(
            (found.expression() - &expected).expand().is_zero(),
            "{body} {vertices}: {}",
            found.expression()
        );
    }
    Ok(())
}

/// With UV subtraction, in each way to build the local counterterms, with their integrals or not,
/// the vertices give the factor `factor` only.
fn check_nested(body: &str, momenta: &str, vertices: &str, factor: f64) -> Result<()> {
    let value = |vertices: &str, generation: &GenerationSettings| {
        at(
            &mut amplitude(graph(body, vertices)?, generation, &runtime(momenta)?)?,
            &[K, L],
        )
    };
    for (from_4d, integrated) in [false, true].into_iter().cartesian_product([false, true]) {
        let mut settings = generation(true);
        settings.uv.generate_integrated = integrated;
        settings.uv.local_uv_cts_from_expanded_4d_integrands = from_4d;
        settings.explicit_orientation_sum_only = from_4d;
        let without = value("", &settings)?;
        let case = format!("vertices '{vertices}', from 4D {from_4d}, integrated {integrated}");
        let expected = Complex::new(factor * without.re, factor * without.im);
        assert_close(value(vertices, &settings)?, expected, 1e-10, &case);
    }
    Ok(())
}

/// The integrand of `SUNRISE` without UV subtraction is `1/(4 E1 E2 E3 (E1 + E2 + E3))`.
fn check_sunrise(vertices: &str, factor: f64) -> Result<()> {
    let sum = [K[0] + L[0], K[1] + L[1], K[2] + L[2]];
    let [e1, e2, e3] = [K, L, sum].map(|k| (square(k) + 1.0).sqrt());
    let bare = (2.0 * PI).powi(-6) / (4.0 * e1 * e2 * e3 * (e1 + e2 + e3));
    let mut plain = amplitude(
        graph(SUNRISE, vertices)?,
        &generation(false),
        &runtime("[]")?,
    )?;
    let expected = Complex::new(factor * bare, 0.0);
    assert_close(at(&mut plain, &[K, L])?, expected, 1e-10, vertices);
    check_nested(SUNRISE, "[]", vertices, factor)
}

/// These numerators count once, not once for each operation of the forest.
#[test]
fn nested_loops_beside_two_vertices_without_lines() -> Result<()> {
    check_sunrise("d [num=5]; e [num=7];", 35.0)
}

/// The values of the on-shell self-energy `source` as it is and with the DOT statements `vertices`.
fn on_shell_values(
    source: &str,
    vertices: &str,
    loop_momenta: &[[f64; 3]],
) -> Result<[Complex<f64>; 2]> {
    test_initialise()?;
    let mut generation = generation(true);
    generation.uv.generate_integrated = false;
    let prescription = &mut generation.uv.renormalization_prescription;
    prescription.massive_power_divergent = ApproximationType::OS;
    prescription.massless_power_divergent = ApproximationType::IR;
    let runtime = runtime_with(r#"[[180.0, 0.0, 0.0, 0.0], "dependent"]"#, "[1, 1]")?;
    let source = source.trim_end().trim_end_matches('}');
    let value = |vertices: &str| {
        let source = format!("{source} {vertices} }}");
        let graph = Graph::from_dot(&source, &load_generic_model("sm"))?.remove(0);
        let mut amplitude = amplitude(graph, &generation, &runtime)?;
        at(&mut amplitude, loop_momenta)
    };
    Ok([value("")?, value(vertices)?])
}

/// The on-shell counterterm counts the numerators outside the loop once.
#[test]
fn on_shell_self_energy_beside_two_vertices_without_lines() -> Result<()> {
    let [without, with] = on_shell_values(
        include_str!("../../../../tests/resources/graphs/local_os_top_self_energy.dot"),
        "d [num=5]; e [num=7];",
        &[K],
    )?;
    let expected = Complex::new(35.0 * without.re, 35.0 * without.im);
    assert_close(with, expected, 1e-8, "on-shell self-energy");
    Ok(())
}
