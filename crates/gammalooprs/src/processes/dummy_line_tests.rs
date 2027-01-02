//! A line marked `is_dummy` has no momentum and no propagator and closes no
//! loop; only its numerator counts. These tests put such lines into graphs and
//! compare with closed formulas or with the same graph without them.

use std::f64::consts::PI;

use color_eyre::Result;
use feynkit_generator::GenerationType;
use itertools::Itertools;
use linnet::half_edge::involution::EdgeIndex;
use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph};
use spenso::algebra::complex::Complex;
use spenso::dot;
use spenso::structure::representation::{Minkowski, RepName};
use symbolica::atom::{Atom, AtomCore};
use symbolica::{function, parse};

use crate::cff::PhaseQuenchedDifference;
use crate::graph::Graph;
use crate::graph::lmb::LMBwithEdges;
use crate::initialisation::test_initialise;
use crate::integrands::process::MomentumSpaceEvaluationInput;
use crate::momentum::ThreeMomentum;
use crate::processes::{Amplitude, AmplitudeGraph, CrossSection, ProcessDefinition};
use crate::settings::global::GenerationSettings;
use crate::settings::{GlobalSettings, RuntimeSettings};
use crate::utils::{F, GS, load_generic_model};
use crate::uv::{
    ApproximationType, RenormalizationPart, RenormalizationPrescriptionSettings,
    UVgenerationSettings, UltravioletGraph,
};

/// One loop between `a` and `b`, with lines of mass 1.
const BUBBLE: &str = "ext -> a [id=0]; b -> ext [id=1];
    a -> b [id=2 lmb_id=0]; b -> a [id=3];";
/// The same loop behind the tree line `c -> a`.
const TAIL: &str = "ext -> c [id=0]; b -> ext [id=1];
    a -> b [id=2 lmb_id=0]; b -> a [id=3]; c -> a [id=4];";
/// Two such loops in a chain.
const CHAIN: &str = "ext -> a [id=0]; c -> ext [id=1]; a -> b [id=2 lmb_id=0]; b -> a [id=3];
    b -> c [id=4 lmb_id=1]; c -> b [id=5];";
/// Two loops without external legs.
const SUNRISE: &str = "a -> b [id=0 lmb_id=0]; a -> b [id=1 lmb_id=1]; b -> a [id=2];";

/// Two nested loops through which an external momentum with a spatial part flows.
const CONE: &str = "ext -> a [id=0]; b -> ext [id=1]; a -> b [id=2]; c -> a [id=3 lmb_id=0];
    b -> c [id=4 lmb_id=1]; b -> c [id=5];";
const CONE_MOMENTA: &str = r#"[[0.5, 0.1, -0.2, 0.3], "dependent"]"#;

/// The energy that flows through `BUBBLE` and `TAIL`, below the threshold.
const ENERGY: f64 = 0.5;
const MOMENTA: &str = r#"[[0.5, 0.0, 0.0, 0.0], "dependent"]"#;

/// Dummy lines for `BUBBLE`. The vertex `d` has no other line; its numerator is a factor.
const ACROSS: &str = "a -> b [id=4 is_dummy=true];";
const ON_ONE_VERTEX: &str = "a -> a [id=4 is_dummy=true];";
const WITH_NUMERATOR: &str = "a -> b [id=4 is_dummy=true num=3];";
const TO_ANOTHER_VERTEX: &str = "d [num=5]; a -> d [id=4 is_dummy=true];";
/// A vertex without any line, whose numerator is a factor too.
const LONE_VERTEX: &str = "e [num=5];";
const CYCLES: &str = "a -> a [id=4 is_dummy=true]; a -> a [id=5 is_dummy=true];
    a -> b [id=6 is_dummy=true]; b -> a [id=7 is_dummy=true];";

const K: [f64; 3] = [0.2, -0.3, 0.1];
const L: [f64; 3] = [0.1, 0.4, -0.2];

const M_UV: f64 = 3.0;
const LOCALIZATION_SCALE: f64 = 2.0;

/// `body` with the dummy lines `dummies`. Numerators are 1 unless given.
fn graph(body: &str, dummies: &str) -> Result<Graph> {
    test_initialise()?;
    let source = format!(
        "digraph g {{ projector=1; num=1; ext [style=invis]; node [num=1];
            edge [particle=scalar_1 num=1]; {body} {dummies} }}"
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

fn check_bubble(dummies: &str, factor: f64) -> Result<()> {
    for (subtract_uv, integrated) in [(false, false), (true, false), (true, true)] {
        let graph = graph(BUBBLE, dummies)?;
        let mut generation = generation(subtract_uv);
        generation.uv.generate_integrated = integrated;
        let mut amplitude = amplitude(graph, &generation, &runtime(MOMENTA)?)?;
        assert_close(
            at(&mut amplitude, &[K])?,
            Complex::new(0.0, factor * bubble(subtract_uv, integrated)),
            1e-10,
            &format!("dummy lines '{dummies}', UV subtraction {subtract_uv}, {integrated}"),
        );
    }
    Ok(())
}

#[test]
fn integrand_of_a_bubble_without_dummy_lines() -> Result<()> {
    check_bubble("", 1.0)
}

#[test]
fn integrand_of_a_bubble_with_a_dummy_line_across() -> Result<()> {
    check_bubble(ACROSS, 1.0)
}

#[test]
fn integrand_of_a_bubble_with_a_dummy_line_on_one_vertex() -> Result<()> {
    check_bubble(ON_ONE_VERTEX, 1.0)
}

#[test]
fn integrand_of_a_bubble_with_the_numerator_of_a_dummy_line() -> Result<()> {
    check_bubble(WITH_NUMERATOR, 3.0)
}

#[test]
fn integrand_of_a_bubble_with_a_dummy_line_to_another_vertex() -> Result<()> {
    check_bubble(TO_ANOTHER_VERTEX, 5.0)
}

#[test]
fn integrand_of_a_bubble_beside_a_vertex_without_lines() -> Result<()> {
    check_bubble(LONE_VERTEX, 5.0)
}

#[test]
fn integrand_of_a_bubble_with_cycles_of_dummy_lines() -> Result<()> {
    check_bubble(CYCLES, 1.0)
}

/// An index summed between a vertex of the loop and a dummy line, or a vertex without lines: here it
/// gives the square of the external momentum.
#[test]
fn integrand_of_a_bubble_with_an_index_outside_the_loop() -> Result<()> {
    let p = "num=\"Q(0,spenso::mink(4,11))\"";
    check_bubble(
        &format!("a [{p}]; a -> b [id=4 is_dummy=true {p}];"),
        ENERGY.powi(2),
    )?;
    check_bubble(&format!("a [{p}]; e [{p}];"), ENERGY.powi(2))
}

/// The dummy line has no momentum: its square in the numerator is zero.
#[test]
fn momentum_of_a_dummy_line_is_zero() -> Result<()> {
    let metric = "spenso::g(spenso::mink(4,1),spenso::mink(4,2))";
    let squares = [
        format!("{metric}*Q(4,spenso::mink(4,1))*Q(4,spenso::mink(4,2))"),
        format!("{metric}*Q3(4,spenso::mink(4,1))*Q3(4,spenso::mink(4,2))"),
        "Q3(4,spenso::cind(1))^2".to_owned(),
    ];
    for (line, square) in ["a -> b", "d [num=1]; a -> d"]
        .into_iter()
        .cartesian_product(&squares)
    {
        let dummies = format!("{line} [id=4 is_dummy=true num=\"{square}\"];");
        for subtract_uv in [false, true] {
            let mut amplitude = amplitude(
                graph(BUBBLE, &dummies)?,
                &generation(subtract_uv),
                &runtime(MOMENTA)?,
            )?;
            let value = at(&mut amplitude, &[K])?;
            assert_eq!(value, Complex::new(0.0, 0.0), "{dummies}");
        }
        let found = poles(graph(BUBBLE, &dummies)?)?;
        assert!(
            found.expression().is_zero(),
            "{dummies}: {}",
            found.expression()
        );
    }
    Ok(())
}

/// A loop momentum in the numerator of a dummy line, or of a vertex without lines, is a factor of
/// the integrand. No region of the UV forest contains it, so that UV subtraction refuses it.
#[test]
fn uv_subtraction_refuses_a_loop_momentum_outside_the_loops() -> Result<()> {
    let refused = |error: color_eyre::Report, case: &str| {
        let error = format!("{error:?}");
        assert!(
            error.contains("a dummy line, or of a vertex"),
            "{case}: {error}"
        );
    };
    let squares = [
        "Q(2,spenso::mink(4,1))*Q(2,spenso::mink(4,1))",
        "Q(2,spenso::cind(0))^2",
        "Q(2,spenso::cind(1))^2",
        "Q3(2,spenso::mink(4,1))*Q3(2,spenso::mink(4,1))",
        "K(0,spenso::mink(4,1))*K(0,spenso::mink(4,1))",
    ];
    for square in squares {
        for outside in ["a -> b [id=4 is_dummy=true", "e ["] {
            let outside = format!("{outside} num=\"{square}\"];");
            refused(poles(graph(BUBBLE, &outside)?).unwrap_err(), &outside);
            if square.starts_with('K') {
                continue; // A generation wants `Q`, with UV subtraction or without.
            }
            for integrated in [false, true] {
                let mut settings = generation(true);
                settings.uv.generate_integrated = integrated;
                let result = amplitude(graph(BUBBLE, &outside)?, &settings, &runtime(MOMENTA)?);
                refused(result.err().expect(&outside), &outside);
            }
            // Without UV subtraction, it is the same on a line of the loop.
            let on_the_loop = BUBBLE.replace("id=3", &format!("id=3 num=\"{square}\""));
            let value = |body: &str, outside: &str| {
                let graph = graph(body, outside)?;
                at(
                    &mut amplitude(graph, &generation(false), &runtime(MOMENTA)?)?,
                    &[K],
                )
            };
            let expected = value(&on_the_loop, "")?;
            assert_close(value(BUBBLE, &outside)?, expected, 1e-10, &outside);
        }
    }
    Ok(())
}

/// `OSE(2)`, and `E(2)` on a line that is not cut, is the energy of the line 2 at `K`.
#[test]
fn uv_subtraction_refuses_an_energy_of_the_loop_outside_it() -> Result<()> {
    for (energy, outside) in ["gammalooprs::OSE(2)^2", "gammalooprs::E(2)^2"]
        .into_iter()
        .cartesian_product(["a -> b [id=4 is_dummy=true", "e ["])
    {
        let outside = format!("{outside} num=\"{energy}\"];");
        let with = |subtract_uv| {
            let graph = graph(BUBBLE, &outside)?;
            amplitude(graph, &generation(subtract_uv), &runtime(MOMENTA)?)
        };
        for error in [poles(graph(BUBBLE, &outside)?).err(), with(true).err()] {
            let error = format!("{:?}", error.expect(&outside));
            assert!(error.contains("a dummy line, or of a vertex"), "{error}");
        }
        let expected = Complex::new(0.0, (square(K) + 1.0) * bubble(false, false));
        assert_close(at(&mut with(false)?, &[K])?, expected, 1e-10, &outside);
    }
    Ok(())
}

/// `BUBBLE` has the lines 0 to 3 and one loop momentum. The import checks only `Q` and `Q3`.
#[test]
fn uv_subtraction_names_an_unknown_line_or_loop_momentum() -> Result<()> {
    for unknown in [
        "gammalooprs::OSE(4)",
        "gammalooprs::OSE(-1)",
        "gammalooprs::E(4)",
        "K(1,spenso::cind(1))",
        "K(-1,spenso::cind(1))",
    ] {
        let outside = format!("e [num=\"{unknown}^2\"];");
        let mut errors = vec![poles(graph(BUBBLE, &outside)?).err()];
        if !unknown.starts_with('K') {
            let graph = graph(BUBBLE, &outside)?;
            errors.push(amplitude(graph, &generation(true), &runtime(MOMENTA)?).err());
        }
        for error in errors {
            let error = format!("{:?}", error.expect(unknown));
            assert!(error.contains("the graph does not have"), "{error}");
        }
    }
    Ok(())
}

/// Without the numerator, the triangle converges. With it, there is a pole, `-i/(16 pi^2 eps)`.
#[test]
fn a_loop_momentum_outside_a_convergent_loop_is_refused_too() -> Result<()> {
    let triangle = |numerator: &str| {
        format!(
            "ext -> a [id=0]; b -> ext [id=1]; ext -> c [id=2]; a -> b [id=3 lmb_id=0 {numerator}];
            b -> c [id=4]; c -> a [id=5];"
        )
    };
    let square = "num=\"Q(3,spenso::mink(4,1))*Q(3,spenso::mink(4,1))\"";
    let expected = parse!("-1i/(16*pi^2)") / Atom::var(GS.dim_epsilon);
    let found = poles(graph(&triangle(square), "")?)?;
    assert!((found.expression() - &expected).expand().is_zero());
    for outside in ["a -> b [id=6 is_dummy=true", "e ["] {
        let outside = format!("{outside} {square}];");
        assert!(poles(graph(&triangle(""), &outside)?).is_err(), "{outside}");
    }
    Ok(())
}

/// The line `c -> a` has the propagator `1/(ENERGY^2 - 1)`, with a dummy line beside it or not.
#[test]
fn a_tree_line_beside_dummy_lines_keeps_its_propagator() -> Result<()> {
    for dummies in [
        "",
        "c -> a [id=5 is_dummy=true]; c -> b [id=6 is_dummy=true];",
    ] {
        for subtract_uv in [false, true] {
            let mut amplitude = amplitude(
                graph(TAIL, dummies)?,
                &generation(subtract_uv),
                &runtime(MOMENTA)?,
            )?;
            assert_close(
                at(&mut amplitude, &[K])?,
                Complex::new(
                    0.0,
                    bubble(subtract_uv, subtract_uv) / (ENERGY.powi(2) - 1.0),
                ),
                1e-10,
                &format!("dummy lines '{dummies}', UV subtraction {subtract_uv}"),
            );
        }
    }
    Ok(())
}

/// The counterterm that `renormalize` gives, with the poles only.
fn poles(graph: Graph) -> Result<RenormalizationPart> {
    let settings = UVgenerationSettings {
        generate_integrated: true,
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        ..Default::default()
    };
    let model = graph.model.clone();
    AmplitudeGraph::new(graph).renormalization_part(&model, &settings)
}

/// The pole of the loop is that of `1/((k^2 - 1) ((k + p)^2 - 1))`, `i/(16 pi^2 eps)`, and the
/// counterterm its negative; that of `CHAIN` is the product of two of them. The propagator outside
/// the loop does not enter. The numerators of dummy lines, and of vertices without another line,
/// are factors of the graph.
#[test]
fn counterterm_of_loops_with_dummy_lines() -> Result<()> {
    for (body, dummies, factor, loops) in [
        (BUBBLE, "", 1, 1),
        (BUBBLE, ACROSS, 1, 1),
        (BUBBLE, ON_ONE_VERTEX, 1, 1),
        (BUBBLE, WITH_NUMERATOR, 3, 1),
        (BUBBLE, TO_ANOTHER_VERTEX, 5, 1),
        (BUBBLE, LONE_VERTEX, 5, 1),
        (BUBBLE, CYCLES, 1, 1),
        (TAIL, "", 1, 1),
        (
            TAIL,
            "c -> a [id=5 is_dummy=true]; c -> b [id=6 is_dummy=true];",
            1,
            1,
        ),
        (CHAIN, "", 1, 2),
        (CHAIN, "a -> c [id=6 is_dummy=true num=3];", 3, 2),
        (CHAIN, "d [num=5]; a -> d [id=6 is_dummy=true];", 5, 2),
        (CHAIN, LONE_VERTEX, 5, 2),
    ] {
        let found = poles(graph(body, dummies)?)?;
        let pole = parse!("-1i/(16*pi^2)") / Atom::var(GS.dim_epsilon);
        let expected = pole.pow(loops) * Atom::num(factor);
        assert!(
            (found.expression() - &expected).expand().is_zero(),
            "{body} {dummies}: {}",
            found.expression()
        );
    }
    Ok(())
}

/// As in `integrand_of_a_bubble_with_an_index_outside_the_loop`. The loop is in `d` dimensions, the
/// numerator outside is written with four. The result has no index left.
#[test]
fn counterterm_of_a_bubble_with_an_index_outside_the_loop() -> Result<()> {
    let p = "num=\"Q(0,spenso::mink(4,11))\"";
    let momentum = function!(
        GS.external_mom,
        0,
        (Minkowski {}).new_rep(4).to_symbolic([])
    );
    let expected = parse!("-1i/(16*pi^2)") / Atom::var(GS.dim_epsilon) * dot!(&momentum, &momentum);
    let on_a_line = BUBBLE.replace("id=3", &format!("id=3 {p}"));
    let dummy = format!("a -> b [id=4 is_dummy=true {p}];");
    for (body, outside) in [
        (BUBBLE, format!("a [{p}]; {dummy}")),
        (BUBBLE, format!("a [{p}]; e [{p}];")),
        (&on_a_line, dummy.clone()),
        (BUBBLE, format!("e [{p}]; {dummy}")),
        (BUBBLE, format!("e [{p}]; graph [{p}];")),
    ] {
        let found = poles(graph(body, &outside)?)?;
        let cooked = found.cooked_tensor()?;
        let open_indices = cooked.structure().logical_slots();
        assert!(open_indices.is_empty(), "{outside}: {}", found.expression());
        let found = found.expression().replace(GS.dim).with(4);
        assert!(
            (&found - &expected).expand().is_zero(),
            "{outside}: {found}"
        );
    }
    Ok(())
}

/// Metrics whose indices are all summed outside the loops give 4, not the dimension of the loops,
/// beside an index that is shared with a loop too. The square of a momentum has four dimensions if
/// no index is shared with a loop.
#[test]
fn closed_traces_outside_the_loops_stay_in_four_dimensions() -> Result<()> {
    let metric = |i: u8, j: u8| format!("spenso::g(spenso::mink(4,{i}),spenso::mink(4,{j}))");
    let [g, h, k] = [metric(11, 12), metric(12, 13), metric(13, 11)];
    let p = "Q(0,spenso::mink(4,14))";
    let shared = format!("a [num=\"{p}\"]; e [num=\"{p}\"];");
    for (body, beside, trace) in [
        (
            BUBBLE,
            "",
            format!("graph [projector=\"{g}\"]; d [num=\"{g}\"];"),
        ),
        (BUBBLE, "", format!("graph [num=\"{g}\"]; d [num=\"{g}\"];")),
        (
            BUBBLE,
            "",
            format!("graph [num=\"{g}\"]; a -> b [id=4 is_dummy=true num=\"{g}\"];"),
        ),
        (BUBBLE, "", format!("d [num=\"{g}\"]; f [num=\"{g}\"];")),
        (BUBBLE, &shared, format!("graph [projector=\"{g}*{g}\"];")),
        (
            BUBBLE,
            &shared,
            format!("graph [projector=\"{g}\"]; d [num=\"{g}\"];"),
        ),
        (
            BUBBLE,
            &shared,
            format!("d [num=\"{g}\"]; f [num=\"{g}\"];"),
        ),
        (
            CHAIN,
            "",
            format!("d [num=\"{g}\"]; f [num=\"{h}\"]; e [num=\"{k}\"];"),
        ),
        (
            CHAIN,
            "",
            format!("d [num=\"{g}\"]; f [num=\"{h}\"]; graph [num=\"{k}\"];"),
        ),
        (
            CHAIN,
            "",
            format!("d [num=\"{g}\"]; f [num=\"{h}\"]; graph [projector=\"{k}\"];"),
        ),
        (
            CHAIN,
            &shared,
            format!("d [num=\"{g}\"]; f [num=\"{h}\"]; graph [num=\"{k}\"];"),
        ),
    ] {
        let found = poles(graph(body, &format!("{beside} {trace}"))?)?;
        let expected = poles(graph(body, beside)?)?.expression() * Atom::num(4);
        assert!(!expected.is_zero());
        assert!(
            (found.expression() - &expected).expand().is_zero(),
            "{beside} {trace}: {} instead of {expected}",
            found.expression()
        );
    }
    // The square of a momentum, with one factor in the `num` of the graph or without.
    let q = "num=\"Q(0,spenso::mink(4,15))\"";
    let momentum = function!(
        GS.external_mom,
        0,
        (Minkowski {}).new_rep(4).to_symbolic([])
    );
    let square = dot!(&momentum, &momentum);
    for (beside, place) in ["", &shared].into_iter().cartesian_product(["graph", "d"]) {
        let outside = format!("{beside} {place} [{q}]; f [{q}];");
        let mut found = poles(graph(BUBBLE, &outside)?)?.expression().clone();
        let mut expected = poles(graph(BUBBLE, beside)?)?.expression() * &square;
        if beside == shared {
            [found, expected] = [found, expected].map(|value| value.replace(GS.dim).with(4));
        }
        assert!(
            (&found - &expected).expand().is_zero(),
            "{outside}: {found} instead of {expected}"
        );
    }
    Ok(())
}

/// The counterterm of the loop does not contain the vertex `c`, so that the index 14 stays open. No
/// loop shares it, and nothing outside the loop goes to `d` dimensions.
#[test]
fn an_open_index_that_no_loop_shares_keeps_four_dimensions() -> Result<()> {
    let [p, q] = [14, 15].map(|index| format!("num=\"Q(0,spenso::mink(4,{index}))\""));
    let found = poles(graph(
        TAIL,
        &format!("c [{p}]; e [{p}]; d [{q}]; f [{q}];"),
    )?)?;
    let lorentz = (Minkowski {}).new_rep(4);
    let vector = function!(GS.external_mom, 0, lorentz.to_symbolic([Atom::num(14)]));
    let momentum = function!(GS.external_mom, 0, lorentz.to_symbolic([]));
    let pole = parse!("-1i/(16*pi^2)") / Atom::var(GS.dim_epsilon);
    let expected = pole * vector * dot!(&momentum, &momentum);
    assert!(
        (found.expression() - &expected).expand().is_zero(),
        "{} instead of {expected}",
        found.expression()
    );
    Ok(())
}

/// The inner loop of `CONE` has a numerator that vanishes after its indices are summed. The vertex
/// `e` shares an index with the rest of the graph. All counterterms are zero.
#[test]
fn counterterm_of_a_vanishing_loop_with_an_index_outside() -> Result<()> {
    let product = |index: u8| format!("Q(4,spenso::mink(4,{index}))*Q(0,spenso::mink(4,{index}))");
    let zero = format!("id=4 num=\"{}-{}\"", product(21), product(22));
    let body = CONE.replace("id=4", &zero);
    let p = "num=\"Q(0,spenso::mink(4,11))\"";
    for outside in [
        "".to_owned(),
        format!("a [{p}]; e [{p}];"),
        format!("c [{p}]; e [{p}];"),
    ] {
        let found = poles(graph(&body, &outside)?)?;
        assert!(
            found.expression().is_zero(),
            "{outside}: {}",
            found.expression()
        );
    }
    Ok(())
}

/// Four loops in a chain of tree lines, without the integrals of the counterterms. A vertex of the
/// first loop and the vertex `e` share an index of color, which gives a factor 3, or a Lorentz index.
#[test]
fn disjoint_loops_with_an_index_outside() -> Result<()> {
    let body = "ext -> a [id=0]; h -> ext [id=1]; a -> b [id=2 lmb_id=0]; b -> a [id=3];
        b -> c [id=4]; c -> d [id=5 lmb_id=1]; d -> c [id=6];
        d -> g [id=7]; g -> f [id=8 lmb_id=2]; f -> g [id=9];
        f -> j [id=10]; j -> h [id=11 lmb_id=3]; h -> j [id=12];";
    let color = |lower: u8, upper: u8| {
        format!("num=\"spenso::g(spenso::dind(spenso::cof(3,{lower})),spenso::cof(3,{upper}))\"")
    };
    let p = "num=\"Q(0,spenso::mink(4,11))\"";
    let mut settings = generation(true);
    settings.uv.generate_integrated = false;
    let value = |outside: &str| {
        let graph = graph(body, outside)?;
        let mut amplitude = amplitude(graph, &settings, &runtime(MOMENTA)?)?;
        at(&mut amplitude, &[K, L, [0.3, 0.1, 0.2], [-0.1, 0.2, 0.4]])
    };
    let without = value("")?;
    for (outside, factor) in [
        (
            format!("a [{}]; e [{}];", color(11, 12), color(12, 11)),
            3.0,
        ),
        (format!("a [{p}]; e [{p}];"), ENERGY.powi(2)),
    ] {
        let expected = Complex::new(factor * without.re, factor * without.im);
        assert_close(value(&outside)?, expected, 1e-10, &outside);
    }
    Ok(())
}

/// The degree of divergence of a loop counts its own numerators, and the masses at its boundary are
/// those of the external lines.
#[test]
fn a_loop_is_classified_without_its_surroundings() -> Result<()> {
    let square = "num=\"Q(2,spenso::mink(4,1))*Q(2,spenso::mink(4,1))\"";
    let massless = BUBBLE
        .replace("id=0", "id=0 particle=scalar_0")
        .replace("id=1", "id=1 particle=scalar_0");
    for outside in [
        "",
        ACROSS,
        ON_ONE_VERTEX,
        TO_ANOTHER_VERTEX,
        &format!("e [{square}];"),
    ] {
        let graph = graph(&massless, outside)?;
        let mut bubble: SuBitGraph = graph.empty_subgraph();
        bubble.add(graph[&EdgeIndex(2)].1);
        bubble.add(graph[&EdgeIndex(3)].1);
        assert_eq!(graph.compute_dod(&bubble), 0, "{outside}");
        let massive = graph.has_massive_boundary_external(&bubble, &graph.model);
        assert!(!massive, "{outside}");
    }
    Ok(())
}

/// The table of the tropical sampler depends on the lines of the integral only.
#[test]
fn tropical_sampling_without_dummy_lines() -> Result<()> {
    let mut settings = generation(false);
    let tropical = &mut settings.tropical_subgraph_table;
    tropical.disable_tropical_generation = false;
    let table = |body: &str, momenta: &str, dummies: &str| {
        let amplitude = amplitude(graph(body, dummies)?, &settings, &runtime(momenta)?)?;
        let sampler = amplitude.graphs[0].derived_data.tropical_sampler.as_ref();
        Ok::<_, color_eyre::Report>(format!("{:?}", sampler.expect("a tropical sampler")))
    };
    for (body, momenta, dummies) in [
        (SUNRISE, "[]", "a -> b [id=3 is_dummy=true];"),
        (SUNRISE, "[]", "a -> a [id=3 is_dummy=true];"),
        (CONE, CONE_MOMENTA, "b -> c [id=6 is_dummy=true];"),
    ] {
        let without = table(body, momenta, "")?;
        assert_eq!(table(body, momenta, dummies)?, without, "{dummies}");
    }
    Ok(())
}

/// With UV subtraction, in each way to build the local counterterms, with their integrals or not,
/// the dummy lines give the factor `factor` only.
fn check_nested(body: &str, momenta: &str, dummies: &str, factor: f64) -> Result<()> {
    let value = |dummies: &str, generation: &GenerationSettings| {
        at(
            &mut amplitude(graph(body, dummies)?, generation, &runtime(momenta)?)?,
            &[K, L],
        )
    };
    for (from_4d, integrated) in [false, true].into_iter().cartesian_product([false, true]) {
        let mut settings = generation(true);
        settings.uv.generate_integrated = integrated;
        settings.uv.local_uv_cts_from_expanded_4d_integrands = from_4d;
        settings.explicit_orientation_sum_only = from_4d;
        let without = value("", &settings)?;
        let case = format!("dummy lines '{dummies}', from 4D {from_4d}, integrated {integrated}");
        let expected = Complex::new(factor * without.re, factor * without.im);
        assert_close(value(dummies, &settings)?, expected, 1e-10, &case);
    }
    Ok(())
}

/// The integrand of `SUNRISE` without UV subtraction is `1/(4 E1 E2 E3 (E1 + E2 + E3))`.
fn check_sunrise(dummies: &str, factor: f64) -> Result<()> {
    let sum = [K[0] + L[0], K[1] + L[1], K[2] + L[2]];
    let [e1, e2, e3] = [K, L, sum].map(|k| (square(k) + 1.0).sqrt());
    let bare = (2.0 * PI).powi(-6) / (4.0 * e1 * e2 * e3 * (e1 + e2 + e3));
    let mut plain = amplitude(
        graph(SUNRISE, dummies)?,
        &generation(false),
        &runtime("[]")?,
    )?;
    let expected = Complex::new(factor * bare, 0.0);
    assert_close(at(&mut plain, &[K, L])?, expected, 1e-10, dummies);
    check_nested(SUNRISE, "[]", dummies, factor)
}

#[test]
fn nested_loops_with_a_dummy_line_across() -> Result<()> {
    check_sunrise("a -> b [id=3 is_dummy=true];", 1.0)
}

#[test]
fn nested_loops_with_cycles_of_dummy_lines() -> Result<()> {
    check_sunrise(
        "a -> a [id=3 is_dummy=true]; b -> b [id=4 is_dummy=true]; a -> b [id=5 is_dummy=true]; b -> a [id=6 is_dummy=true];",
        1.0,
    )
}

/// These numerators count once, not once for each operation of the forest.
#[test]
fn nested_loops_with_the_numerators_of_a_dummy_line_and_two_vertices() -> Result<()> {
    check_sunrise(
        "d [num=5]; e [num=7]; a -> d [id=3 is_dummy=true num=3];",
        105.0,
    )
}

#[test]
fn nested_loops_with_external_momentum_and_dummy_lines() -> Result<()> {
    for dummies in [
        "a -> b [id=6 is_dummy=true];",
        "b -> a [id=6 is_dummy=true]; c -> a [id=7 is_dummy=true];",
        "b -> c [id=6 is_dummy=true];",
    ] {
        check_nested(CONE, CONE_MOMENTA, dummies, 1.0)?;
    }
    Ok(())
}

/// Two massless lines at the total energy 3: the integrand has the pole `|k| = 1.5`, and the
/// threshold counterterm takes it away. Its power of the radius comes from the number of loops.
#[test]
fn threshold_counterterm_with_dummy_lines() -> Result<()> {
    let body = "ext -> a [id=0 particle=scalar_2]; b -> ext [id=1 particle=scalar_2];
        a -> b [id=2 lmb_id=0 particle=scalar_0]; b -> a [id=3 particle=scalar_0];";
    let mut generation = generation(false);
    generation.threshold_subtraction.enable_thresholds = true;
    let runtime = runtime(r#"[[3.0, 0.0, 0.0, 0.0], "dependent"]"#)?;
    let mut plain = amplitude(graph(body, "")?, &generation, &runtime)?;
    let mut with = amplitude(graph(body, CYCLES)?, &generation, &runtime)?;
    for radius in [0.6_f64, 1.5 + 1e-5, 1.7] {
        let k = [0.36 * radius, 0.48 * radius, 0.8 * radius];
        let bare = (2.0 * PI).powi(-3) / (radius * (4.0 * radius.powi(2) - 9.0));
        let value = at(&mut with, &[k])?;
        assert_close(
            value,
            at(&mut plain, &[k])?,
            1e-9,
            &format!("|k| = {radius}"),
        );
        if radius > 1.5 && radius < 1.6 {
            assert!(
                value.re.hypot(value.im) < 1e-2 * bare,
                "{value} beside {bare}"
            );
        }
    }
    Ok(())
}

/// The values of the on-shell self-energy `source` as it is and with the DOT statements `dummies`.
fn on_shell_values(
    source: &str,
    dummies: &str,
    soft_carriers: &[EdgeIndex],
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
    let value = |dummies: &str| {
        let source = format!("{source} {dummies} }}");
        let graph = Graph::from_dot(&source, &load_generic_model("sm"))?.remove(0);
        let mut amplitude = amplitude(graph, &generation, &runtime)?;
        let channels = &amplitude.graphs[0].derived_data.multi_channeling_setup;
        let carriers = &channels.as_ref().unwrap().os_soft_carrier_edges;
        assert_eq!(carriers.iter().copied().collect_vec(), soft_carriers);
        at(&mut amplitude, loop_momenta)
    };
    Ok([value("")?, value(dummies)?])
}

/// The massive line of an on-shell self-energy is found as the one that carries the soft gluon, and
/// the on-shell counterterm counts the numerators outside the loop once.
#[test]
fn on_shell_self_energy_with_dummy_lines() -> Result<()> {
    let [without, with] = on_shell_values(
        include_str!("../../../../tests/resources/graphs/local_os_top_self_energy.dot"),
        "v1 -> v2 [id=4 particle=H is_dummy=true]; d [num=5]; e [num=7];
            v1 -> d [id=5 particle=H is_dummy=true num=3];",
        &[EdgeIndex(2)],
        &[K],
    )?;
    let expected = Complex::new(105.0 * without.re, 105.0 * without.im);
    assert_close(with, expected, 1e-8, "on-shell self-energy");
    Ok(())
}

/// An on-shell self-energy of two loops is subtracted as a whole, with or without a dummy line. Its
/// soft gluon is a loop momentum itself, so that no massive line carries it.
#[test]
fn nested_on_shell_self_energy_with_a_dummy_line() -> Result<()> {
    let [without, with] = on_shell_values(
        include_str!("../../../../tests/resources/graphs/local_soft_gluon_in_top_self_energy.dot"),
        "v1 -> v4 [id=7 particle=H is_dummy=true];",
        &[],
        &[K, L],
    )?;
    assert_close(with, without, 1e-8, "nested on-shell self-energy");
    Ok(())
}

#[test]
fn a_loop_momentum_basis_has_no_dummy_line() -> Result<()> {
    for dummies in ["", ACROSS, ON_ONE_VERTEX, TO_ANOTHER_VERTEX, CYCLES] {
        let graph = graph(BUBBLE, dummies)?;
        let lmb = graph.lmb_with_loop_edges([EdgeIndex(3)].as_slice())?;
        assert_eq!(lmb.loop_edges.raw, [EdgeIndex(3)], "{dummies}");
        for (_, edge, data) in graph.iter_edges() {
            let internal = &lmb.edge_signatures[edge].internal;
            assert_eq!(
                internal.iter().any(|sign| sign.is_sign()),
                edge == EdgeIndex(2) || edge == EdgeIndex(3),
                "{dummies}: line {edge}, dummy {}",
                data.data.is_dummy
            );
        }
    }
    Ok(())
}

#[test]
fn a_process_counts_no_loop_of_dummy_lines() -> Result<()> {
    for dummies in ["", ACROSS, ON_ONE_VERTEX, TO_ANOTHER_VERTEX, CYCLES] {
        let graph = graph(BUBBLE, dummies)?;
        let model = graph.model.clone();
        let definition =
            ProcessDefinition::from_graph_list(&[graph], GenerationType::Amplitude, &model)?;
        assert_eq!(definition.request.loops().range(), 1..=1, "{dummies}");
    }
    Ok(())
}

#[test]
fn phase_quenching_does_not_connect_loops_by_a_dummy_line() -> Result<()> {
    let two = "a -> b [id=0 lmb_id=0]; b -> a [id=1]; c -> d [id=2 lmb_id=1]; d -> c [id=3];";
    let error = PhaseQuenchedDifference::new(&graph(two, "a -> c [id=4 is_dummy=true];")?)
        .unwrap_err()
        .to_string();
    assert!(error.contains("found 2 components"), "{error}");
    PhaseQuenchedDifference::new(&graph(BUBBLE, TO_ANOTHER_VERTEX)?)?;
    Ok(())
}

#[test]
fn cross_sections_refuse_a_paired_dummy_line() -> Result<()> {
    let body = "ext -> a [id=0 is_cut=0]; b -> ext [id=1 is_cut=0];
        a -> b [id=2 lmb_id=0]; b -> a [id=3];";
    CrossSection::from_graph_list("without".to_owned(), vec![graph(body, "")?])?;
    for dummy in [ACROSS, ON_ONE_VERTEX] {
        let error = CrossSection::from_graph_list("with".to_owned(), vec![graph(body, dummy)?])
            .err()
            .expect("a paired dummy line")
            .to_string();
        assert!(error.contains("a paired dummy line"), "{error}");
    }
    Ok(())
}
