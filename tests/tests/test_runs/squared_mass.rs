//! A mass that is stated by its square: an internal parameter with the expression `X^(1/2)`.

use super::*;
use feynkit_model::Model;
use gammaloop_api::StateLoadOption;
use gammaloop_api::commands::Commands;
use gammaloop_api::commands::renormalize::Renormalize;
use gammaloop_api::state::ProcessListExt;
use gammaloop_integration_tests::{CLIState, SERIAL_TEST_LOCK};
use gammalooprs::{utils::GS, uv::ApproximationType};
use serde_json::json;
use std::f64::consts::{LN_2, PI};
use std::fs;
use std::str::FromStr;
use symbolica::{
    atom::{Atom, AtomCore},
    domains::float::{Complex as NumericalComplex, Float, RealLike},
    parse, symbol,
};

/// The scalar `phi` with its mass as the internal parameter `mass = m2^(1/2)`.
fn internal_mass(m2: f64) -> Result<JsonValue> {
    let mut model = serde_json::to_value(Model::phi3())?;
    let parameters = model["parameters"].as_array_mut().unwrap();
    let mut squared = parameters[1].clone();
    assert_eq!(squared["name"], "mass");
    squared["name"] = json!("m2");
    squared["lhacode"] = json!([7]);
    squared["value"] = json!([m2, 0.0]);
    parameters.push(squared);
    let mass = &mut parameters[1];
    mass["nature"] = json!("internal");
    mass["expression"] = json!("m2^(1/2)");
    mass["value"] = json!(null);
    mass["lhablock"] = json!(null);
    mass["lhacode"] = json!(null);
    Ok(model)
}

/// The scalar `phi` with a complex mass.
fn complex_mass(re: f64, im: f64) -> Result<JsonValue> {
    let mut model = serde_json::to_value(Model::phi3())?;
    let mass = &mut model["parameters"][1];
    assert_eq!(mass["name"], "mass");
    mass["parameter_type"] = json!("complex");
    mass["value"] = json!([re, im]);
    Ok(model)
}

/// A loop momentum.
pub(super) const K: [f64; 3] = [0.2, -0.3, 0.1];

/// The vacuum graph with two lines of `phi`, without vertices or symmetry factor: the integral
/// of `1/(k^2 - m^2)^2`.
const BUBBLE: &str = r#"import graphs --inline-dot """digraph bubble {
    num=1; projector=1; overall_factor=1; edge [particle=phi num=1]; node [num=1];
    a -> b [id=0 lmb_id=0]; b -> a [id=1];
}""" -p bubble -i i -o"#;

/// The loop with two lines of `phi` between external lines of `phi`.
const LOOP: &str = r#"import graphs --inline-dot """digraph hh {
    projector=1; overall_factor=1; ext [style=invis]; node [int_id=V_SCALAR];
    ext -> a:0 [particle=phi id=0]; b:1 -> ext [particle=phi id=1];
    a -> b [particle=phi id=2 lmb_id=0]; a -> b [particle=phi id=3];
}""" -p hh -i i -o"#;

/// Its external momenta.
const LOOP_AT_REST: &str = r#"[[5.1,0.0,0.0,0.0],"dependent"]"#;

/// [`BUBBLE`] behind another graph `plain` of the amplitude, whose lines have the mass `mass`.
fn with_a_graph_before(mass: &str) -> String {
    let start = "digraph bubble {";
    let bubble = &BUBBLE[BUBBLE.find(start).unwrap()..BUBBLE.find("\"\"\" -p").unwrap()];
    let plain = (bubble.replace("bubble", "plain"))
        .replace("particle=phi", &format!(r#"particle=phi mass="{mass}""#));
    BUBBLE.replace(start, &format!("{plain}\n{start}"))
}

/// Warm up as a run of the first process does, and return the fingerprint of the integrand.
fn warm_up(cli: &mut CLIState) -> Result<(Result<()>, String)> {
    let model = cli.state.resolve_model_for_integrand(0, "i")?;
    let integrand = cli.state.process_list.get_integrand_mut(0, "i")?;
    let result = integrand.warm_up(&model);
    Ok((result, integrand.resume_fingerprint()?))
}

fn vacuum_bubble(name: &str, model: &JsonValue) -> Result<CLIState> {
    let mut cli = session(name, model, "[]", "[]")?;
    cli.run_command(BUBBLE)?;
    Ok(cli)
}

/// A session with `model` in which an amplitude is a plain number at `mu_r = 1`.
pub(super) fn session(
    name: &str,
    model: &JsonValue,
    momenta: &str,
    helicities: &str,
) -> Result<CLIState> {
    let root = get_tests_workspace_path().join(name);
    clean_test(&root);
    fs::create_dir_all(&root)?;
    let file = root.join("model.json");
    fs::write(&file, model.to_string())?;
    let mut cli = get_test_cli(None, root.join("state"), Some(name.to_owned()), true)?;
    run_commands(
        &mut cli,
        &[
            &format!("import model {}", file.display()),
            "set global kv global.generation.evaluator.compile=false global.generation.evaluator.summed=false global.generation.evaluator.iterative_orientation_optimization=false global.generation.uv.subtract_uv=false global.generation.uv.generate_integrated=false global.generation.threshold_subtraction.enable_thresholds=false",
            &format!(
                r#"set default-runtime string '
[general]
evaluator_method = "SingleParametric"
integral_unit = "none"
disable_flux_factor = true
mu_r = 1.0
m_uv = 3.0
renormalization_localization_scale = 3.0
[subtraction]
disable_threshold_subtraction = true
[sampling]
graphs = "summed"
orientations = "summed"
lmb_multichanneling = false
lmb_channels = "summed"
[kinematics]
e_cm = 1.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = {momenta}
helicities = {helicities}
'"#
            ),
        ],
    )?;
    Ok(cli)
}

pub(super) fn evaluate(cli: &mut CLIState, command: &str) -> Result<Atom> {
    let Commands::Evaluate(evaluate) = Commands::from_str(command)? else {
        panic!("`{command}` is not an evaluation")
    };
    evaluate.run(
        &mut cli.state,
        &cli.cli_settings,
        &cli.default_runtime_settings,
    )
}

/// The coefficient of `epsilon^0` of a numerical evaluation.
pub(super) fn finite_part(evaluation: &Atom) -> Complex<f64> {
    let finite = (evaluation
        .coefficient_list::<i8>(&[Atom::var(GS.dim_epsilon)])
        .into_iter())
    .find_map(|(power, coefficient)| power.is_one().then_some(coefficient))
    .unwrap_or_default();
    let finite = NumericalComplex::<Float>::try_from(finite.to_float(20)).unwrap();
    Complex::new(finite.re.to_f64(), finite.im.to_f64())
}

pub(super) fn inspect(cli: &mut CLIState, process: &str, point: [f64; 3]) -> Result<Complex<f64>> {
    let (_, value) = Inspect {
        process: Some(ProcessRef::Unqualified(process.to_owned())),
        integrand_name: Some("i".to_owned()),
        point: point.to_vec(),
        momentum_space: true,
        use_arb_prec: true,
        graph_id: Some(0),
        ..Default::default()
    }
    .run(&mut cli.state)?;
    Ok(value)
}

/// The integral of `1/(k^2 - m^2)^2` over `dk_0/(2 pi)` at the point `K`, which is `i/(4 E^3)`, with
/// the measure `1/(2 pi)^3` of the other components.
pub(super) fn energy_integral(squared_mass: f64) -> Complex<f64> {
    let energy = f64::sqrt(squared_mass + 0.14);
    Complex::new(0.0, 1.0 / (4.0 * energy.powi(3) * (2.0 * PI).powi(3)))
}

pub(super) fn assert_close(found: Complex<f64>, expected: Complex<f64>, label: &str) {
    let difference = (found.re - expected.re).hypot(found.im - expected.im);
    assert!(
        difference < 1.0e-11 * expected.re.hypot(expected.im),
        "{label}: {found:?} and {expected:?}"
    );
}

fn assert_negative_square_is_refused(error: &color_eyre::Report, graph: &str, mass: &str) {
    let error = format!("{error:#}");
    for part in [graph, mass, "+1i)", "on edge e0", "negative real part"] {
        assert!(error.contains(part), "no {part} in: {error}");
    }
}

/// In the MS-bar normalization, the integral of `1/(k^2 - m^2 + i0)^2` over `d^dk/(2 pi)^d` is
/// `i/(16 pi^2) (1/epsilon - log(m^2 - i0))` at `mu_r = 1`.
#[test]
fn numbers_for_a_vacuum_integral_need_a_squared_mass_on_the_right_side_of_the_cut() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut symbolic = Vec::new();
    for (name, model, squared) in [
        ("squared_mass_2", internal_mass(2.0)?, Some((2.0, 0.0))),
        // A mass with a small width is evaluated on the side of m^2 - i0.
        (
            "squared_mass_width",
            complex_mass(2.0, -0.1)?,
            Some((3.99, -0.4)),
        ),
        // For m^2 = -1 the finite part is -1/(16 pi), and the principal branch gives +1/(16 pi).
        ("squared_mass_negative", internal_mass(-1.0)?, None),
    ] {
        let mut cli = vacuum_bubble(name, &model)?;
        symbolic.push(evaluate(&mut cli, "evaluate -p bubble -i i")?);
        let numerical = evaluate(&mut cli, "evaluate --numerical -p bubble -i i");
        if let Some((re, im)) = squared {
            let found = finite_part(&numerical?);
            let norm = 16.0 * PI * PI;
            let expected = Complex::new(f64::atan2(im, re) / norm, -f64::hypot(re, im).ln() / norm);
            assert!(
                (found.re - expected.re).hypot(found.im - expected.im) < 1.0e-14,
                "{name}: {found:?} and {expected:?}"
            );
        } else {
            assert_negative_square_is_refused(&numerical.unwrap_err(), "'bubble'", "'mass'");
        }
        clean_test(&cli.cli_settings.state.folder);
    }
    assert_eq!(symbolic[0], symbolic[1]);
    assert_eq!(symbolic[0], symbolic[2]);
    Ok(())
}

/// The generation is symbolic. The value of the run decides, not that of the session.
#[test]
fn a_three_dimensional_run_refuses_a_negative_squared_mass() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut cli = vacuum_bubble("squared_mass_run", &internal_mass(-1.0)?)?;
    let generate = "generate existing -p bubble -i i";
    let line = "edge [particle=phi num=1";
    let root = BUBBLE.replace(line, &format!(r#"{line} mass="UFO::m2^(1/2)""#));
    let [decimal, whole] = ["2.0", "1"].map(with_a_graph_before);
    let mut value = None;
    for (graph, mass, session, run) in [
        (BUBBLE, "'mass'", -1.0, None),
        (BUBBLE, "'mass'", 2.0, None),
        (BUBBLE, "'mass'", -1.0, Some(2.0)),
        (BUBBLE, "'mass'", 2.0, Some(-1.0)),
        // The check needs the value of the run for an expression too.
        (&root, "m2^(1/2)'", 2.0, Some(-1.0)),
        // A graph before it does not have the mass on its lines, but the parameter `mass`.
        (&decimal, "'mass'", 2.0, Some(-1.0)),
        (&whole, "'mass'", 2.0, Some(-1.0)),
    ] {
        // `set model` looks at the values that are set for a process, too.
        cli.run_command("remove processes")?;
        cli.run_command(&format!("set model m2={session:?}"))?;
        cli.run_command(graph)?;
        cli.run_command(generate)?;
        if let Some(run) = run {
            cli.run_command(&format!("set process -p bubble -i i kv model.m2={run:?}"))?;
        }
        let found = inspect(&mut cli, "bubble", K);
        if run.unwrap_or(session) > 0.0 {
            let found = found?;
            assert_close(found, energy_integral(2.0), "m^2 = 2");
            assert_eq!(found, *value.get_or_insert(found));
        } else {
            assert_negative_square_is_refused(&found.unwrap_err(), "'bubble'", mass);
        }
    }

    // A run that was accepted before changes nothing.
    cli.run_command("remove processes")?;
    cli.run_command("set model m2=2")?;
    cli.run_command(BUBBLE)?;
    cli.run_command(generate)?;
    inspect(&mut cli, "bubble", K)?;
    cli.run_command("set process -p bubble -i i kv model.m2=-1.0")?;
    let refused = inspect(&mut cli, "bubble", K).unwrap_err();
    assert_negative_square_is_refused(&refused, "'bubble'", "'mass'");

    // A mass with the UV scale has its value at the scale of the run, which is 3.
    cli.run_command("remove processes")?;
    for (mass, squared) in [
        ("2+𝑖*(gammalooprs::mUV-3)", Some(4.0)),
        ("1+𝑖*gammalooprs::mUV", None),
    ] {
        cli.run_command(&BUBBLE.replace(line, &format!(r#"{line} mass="{mass}""#)))?;
        cli.run_command(generate)?;
        let found = inspect(&mut cli, "bubble", K);
        if let Some(squared) = squared {
            assert_close(found?, energy_integral(squared), mass);
        } else {
            for error in [
                found.unwrap_err(),
                evaluate(&mut cli, "evaluate --numerical -p bubble -i i").unwrap_err(),
            ] {
                let error = format!("{error:#}");
                assert!(error.contains("+3i) on edge e0"), "{error}");
            }
        }
    }
    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

/// The interactive session reads the information about each integrand after a command.
#[test]
fn the_information_about_an_amplitude_refuses_a_negative_squared_mass() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut cli = vacuum_bubble("squared_mass_information", &internal_mass(2.0)?)?;
    cli.run_command("generate existing -p bubble -i i")?;
    let process = ProcessRef::Unqualified("bubble".to_owned());
    let info =
        |cli: &CLIState| (cli.state).get_integrand_info(Some(&process), Some(&"i".to_owned()));
    info(&cli)?;
    cli.run_command("set process -p bubble -i i kv model.m2=-1.0")?;
    for refused in [
        info(&cli).unwrap_err(),
        inspect(&mut cli, "bubble", K).unwrap_err(),
    ] {
        assert_negative_square_is_refused(&refused, "'bubble'", "'mass'");
    }
    // An expression has its value at the generation.
    cli.run_command("remove processes")?;
    cli.run_command("set model m2=-1")?;
    let line = "edge [particle=phi num=1";
    cli.run_command(&BUBBLE.replace(line, &format!(r#"{line} mass="UFO::m2^(1/2)""#)))?;
    cli.run_command("generate existing -p bubble -i i")?;
    assert_negative_square_is_refused(&info(&cli).unwrap_err(), "'bubble'", "m2^(1/2)'");
    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

/// The parameters of a graph get their values from the settings of the run.
#[test]
fn a_run_checks_a_mass_with_its_values_of_the_graph_parameters() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut cli = vacuum_bubble("squared_mass_parameters", &internal_mass(2.0)?)?;
    let line = "edge [particle=phi num=1";
    let set = |cli: &mut CLIState, values: &str| {
        cli.run_command(&format!(
            "set process -p bubble -i i kv general.additional_param_values={values}"
        ))
    };
    for (mass, accepted, refused) in [
        ("m1^(1/2)", "[2.0]", "[-1.0]"),
        ("1+𝑖*m1*(m1-3)", "[3.0]", "[1.0]"),
        // Without the value of the run, `m1` is 0 and this mass would be refused at 3 too.
        ("1+𝑖*(m1-3)", "[3.0]", "[0.0]"),
    ] {
        cli.run_command("remove processes")?;
        let parameter = BUBBLE.replace("num=1; projector", "params=\"m1\"; num=1; projector");
        cli.run_command(&parameter.replace(line, &format!(r#"{line} mass="{mass}""#)))?;
        cli.run_command("generate existing -p bubble -i i")?;
        set(&mut cli, accepted)?;
        let (result, fingerprint) = warm_up(&mut cli)?;
        result?;
        assert_eq!(warm_up(&mut cli)?.1, fingerprint, "{mass}");
        set(&mut cli, refused)?;
        let (result, after_refusal) = warm_up(&mut cli)?;
        let error = format!("{:#}", result.unwrap_err());
        assert!(error.contains("on edge e0, with the square"), "{error}");
        assert_eq!(after_refusal, fingerprint, "{mass}");
        assert!(inspect(&mut cli, "bubble", K).is_err());

        set(&mut cli, "[1.0,2.0]")?;
        let error = format!("{:#}", inspect(&mut cli, "bubble", K).unwrap_err());
        assert!(
            error.contains("each of the 1 `params` of the graph, but has 2"),
            "{error}"
        );
        if mass != "1+𝑖*(m1-3)" {
            let squared = if mass == "m1^(1/2)" { 2.0 } else { 1.0 };
            set(&mut cli, accepted)?;
            assert_close(
                inspect(&mut cli, "bubble", K)?,
                energy_integral(squared),
                mass,
            );
        }
    }
    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

/// All masses are checked before the first graph stores a value of the run.
#[test]
fn a_refused_run_leaves_the_stored_values_of_every_graph() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut cli = session("squared_mass_graphs", &internal_mass(2.0)?, "[]", "[]")?;
    let phi = "edge [particle=phi num=1]";
    let last = phi.replace(']', " mass=\"1+𝑖*(UFO::m2-gammalooprs::mUV+1)\"]");
    cli.run_command(&with_a_graph_before("UFO::m2+gammalooprs::mUV").replace(phi, &last))?;
    cli.run_command("generate existing -p bubble -i i")?;
    let (result, fingerprint) = warm_up(&mut cli)?;
    result?;
    for change in ["model.m2=5.0", "model.m2=2.0 general.m_uv=9.0"] {
        cli.run_command(&format!("set process -p bubble -i i kv {change}"))?;
        let (result, after_refusal) = warm_up(&mut cli)?;
        let error = format!("{:#}", result.unwrap_err());
        assert!(error.contains("'bubble'"), "{error}");
        assert_eq!(after_refusal, fingerprint, "{change}");
    }
    cli.run_command("set process -p bubble -i i kv model.m2=5.0 general.m_uv=6.0")?;
    let (result, accepted) = warm_up(&mut cli)?;
    result?;
    assert_ne!(accepted, fingerprint);
    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

/// A mass can be written with the external momenta. The check comes before they are stored.
#[test]
fn a_run_checks_a_mass_with_its_external_momenta() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let model = internal_mass(2.0)?;
    let mut cli = session("squared_mass_externals", &model, LOOP_AT_REST, "[0,0]")?;
    let mass = "1+𝑖*gammalooprs::Q(0,spenso::cind(0))";
    cli.run_command(&LOOP.replace("phi id=3]", &format!("phi id=3 mass=\"{mass}\"]")))?;
    cli.run_command("generate existing -p hh -i i")?;
    let error = format!("{:#}", warm_up(&mut cli)?.0.unwrap_err());
    assert!(error.contains("(1+5.1i) on edge e3"), "{error}");
    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

/// Two places of a generation take numbers: the existence of thresholds, when it is asked for,
/// and the masses of the external lines.
#[test]
fn a_generation_refuses_a_negative_squared_mass_where_it_takes_numbers() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut cli = session(
        "squared_mass_generation",
        &internal_mass(-1.0)?,
        LOOP_AT_REST,
        "[0,0]",
    )?;
    let generate = "generate existing -p hh -i i";
    let thresholds = "set global kv global.generation.threshold_subtraction.enable_thresholds=true global.generation.threshold_subtraction.check_esurface_at_generation=";
    cli.run_command(&format!("{thresholds}true"))?;
    // The external lines are real here, so that the lines of the loop are the first to be refused.
    let real_externals = LOOP
        .replace("phi id=0]", "phi id=0 mass=2]")
        .replace("phi id=1]", "phi id=1 mass=2]");
    cli.run_command(&real_externals)?;
    let error = format!("{:#}", cli.run_command(generate).unwrap_err());
    for part in ["'hh'", "'mass'", "+1i)", "on edge e2", "negative real part"] {
        assert!(error.contains(part), "no {part} in: {error}");
    }
    cli.run_command(&format!("{thresholds}false"))?;
    cli.run_command(&real_externals)?;
    cli.run_command(generate)?;

    cli.run_command("set model m2=2")?;
    cli.run_command(&LOOP.replace("phi id=0]", "phi id=0 mass=\"𝑖\"]"))?;
    let error = cli.run_command(generate).unwrap_err();
    assert_negative_square_is_refused(&error, "'hh'", "𝑖");
    clean_test(get_tests_workspace_path().join("squared_mass_generation"));
    Ok(())
}

/// pySecDec takes numbers for a symbolic result too, but only for an integral that no method
/// before it supports. Vakint refuses a complex mass there.
#[test]
fn only_an_evaluation_with_pysecdec_refuses_a_negative_squared_mass_in_a_symbolic_result()
-> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut cli = vacuum_bubble("squared_mass_pysecdec", &internal_mass(-1.0)?)?;
    let symbolic = evaluate(&mut cli, "evaluate -p bubble -i i")?;
    let pysecdec = "pysecdec".to_owned();
    let vakint = &mut cli.cli_settings.global.generation.uv.vakint;
    vakint.evaluation_methods.push(pysecdec.clone());
    assert_eq!(evaluate(&mut cli, "evaluate -p bubble -i i")?, symbolic);
    cli.cli_settings
        .global
        .generation
        .uv
        .vakint
        .evaluation_methods = vec![pysecdec];
    let error = evaluate(&mut cli, "evaluate -p bubble -i i").unwrap_err();
    let error = format!("{error:#}");
    for part in ["requires real pole masses", "mass"] {
        assert!(error.contains(part), "no {part} in: {error}");
    }
    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}

/// A scalar `S` and a vector `V` with the squared mass `m2`, which is also in a coupling, and a
/// scalar `h` with the ordinary mass `mh`. The parameter `c` has the value of `1/m2`.
fn squared_mass(m2: f64) -> JsonValue {
    let parameter = |name: &str, code: usize, value: f64| {
        json!({
            "name": name, "lhablock": "MASS", "lhacode": [code], "nature": "external",
            "parameter_type": "real", "value": [value, 0.0], "expression": null
        })
    };
    let particle = |pdg: i64, name: &str, spin: i64| {
        json!({
            "pdg_code": pdg, "name": name, "antiname": name, "spin": spin, "color": 1,
            "mass": "ZERO", "mass_squared": "m2", "width": "ZERO", "texname": name,
            "antitexname": name, "charge": 0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0
        })
    };
    let line = |particle: &str, numerator: &str, squared: &str| {
        json!({
            "name": format!("{particle}_line"), "particle": particle, "numerator": numerator,
            "denominator": format!("P(idx(1,1))^2-{squared}")
        })
    };
    let coupling = |name: &str, expression: &str| {
        let orders = json!([["QED", 1]]);
        json!({"name": name, "expression": expression, "orders": orders, "value": null})
    };
    let rule = |name: &str, particles: &[&str], structure: &str, coupling: &str| {
        json!({
            "name": name, "particles": particles, "color_structures": ["1"],
            "lorentz_structures": [structure], "couplings": [[coupling]], "grassmann_order": []
        })
    };
    let mut h = particle(25, "h", 1);
    h["mass"] = json!("mh");
    h.as_object_mut().unwrap().remove("mass_squared");
    json!({
        "schema_version": 2, "name": "squared_mass", "restriction": null,
        "orders": [{"name": "QED", "expansion_order": 99, "hierarchy": 1}],
        "parameters": [
            {"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal",
             "parameter_type": "real", "value": [0.0, 0.0], "expression": null},
            parameter("m2", 1, m2), parameter("mh", 2, 1.0), parameter("g", 3, 1.0),
            parameter("c", 4, 1.0 / m2)
        ],
        "particles": [particle(9000001, "S", 1), particle(9000002, "V", 3), h],
        "propagators": [
            line("S", "1𝑖", "m2"),
            line("V", "-1𝑖*(Metric(idx(1,1),idx(1,2))-P(idx(1,1))*P(idx(1,2))/m2)", "m2"),
            line("h", "1𝑖", "mh^2")
        ],
        "lorentz_structures": [
            {"name": "ONE", "spins": [1, 1, 1], "structure": "1"},
            {"name": "METRIC", "spins": [3, 3, 1], "structure": "Metric(idx(1,1),idx(1,2))"},
            {"name": "MOMENTUM", "spins": [3, 1, 1], "structure": "P(idx(1,1),idx(1,2))"},
            {"name": "OUTER", "spins": [3, 1, 1], "structure": "P(idx(1,1),idx(1,3))"},
            {"name": "S2", "spins": [1, 1], "structure": "1"}
        ],
        "couplings": [
            coupling("GS", "-1𝑖*g*m2"), coupling("GV", "1𝑖*g"), coupling("GD", "g"),
            coupling("GI", "1")
        ],
        "vertex_rules": [
            rule("SSh", &["S", "S", "h"], "ONE", "GS"),
            rule("VVh", &["V", "V", "h"], "METRIC", "GV"),
            rule("VSh", &["V", "S", "h"], "MOMENTUM", "GD"),
            rule("VSh_outer", &["V", "S", "h"], "OUTER", "GI"),
            rule("SS", &["S", "S"], "S2", "GI")
        ]
    })
}

/// The same model with the ordinary external mass `M`, which the key does not touch.
fn ordinary_mass(m2: f64) -> JsonValue {
    let mut text = squared_mass(m2)
        .to_string()
        .replace(r#""mass":"ZERO","mass_squared":"m2""#, r#""mass":"M""#)
        .replace("^2-m2", "^2-M^2")
        .replace("/m2)", "/M^2)")
        .replace("*g*m2", "*g*M^2");
    assert!(!text.contains("mass_squared"), "{text}");
    text = text.replace(r#""m2""#, r#""M""#);
    let mut model: JsonValue = serde_json::from_str(&text).unwrap();
    model["parameters"][1]["value"] = json!([m2.sqrt(), 0.0]);
    model
}

/// Local subtraction in one scheme, with the integrated terms that restore the MS-bar result.
fn subtract(cli: &mut CLIState, scheme: ApproximationType, projected: bool) {
    let generation = &mut cli.cli_settings.global.generation;
    generation.explicit_orientation_sum_only = projected;
    let uv = &mut generation.uv;
    uv.subtract_uv = true;
    uv.generate_integrated = true;
    uv.local_uv_cts_from_expanded_4d_integrands = projected;
    let prescription = &mut uv.renormalization_prescription;
    prescription.log_divergent = scheme;
    prescription.massive_power_divergent = scheme;
    prescription.massless_power_divergent = scheme;
    prescription.overrides.clear();
}

/// The integral over three-momenta of an integrand that depends on their modulus only.
fn radial_integral(cli: &mut CLIState, process: &str) -> Result<Complex<f64>> {
    let step = 0.1;
    let mut sum = Complex::new(0.0, 0.0);
    for index in -38..=38 {
        let t = step * f64::from(index);
        let k = (PI / 2.0 * t.sinh()).exp();
        let weight = step * PI / 2.0 * t.cosh() * k * 4.0 * PI * k * k;
        let value = inspect(cli, process, [0.0, 0.0, k])?;
        sum.re += weight * value.re;
        sum.im += weight * value.im;
    }
    Ok(sum)
}

const RING: &str = r#"import graphs --inline-dot """digraph ring {
    projector=1; overall_factor=1; edge [particle=S]; node [int_id=SS];
    a -> b [id=0 lmb_id=0]; b -> a [id=1];
}""" -p ring -i i -o"#;

/// A self-energy of `h` whose vertices hold the momentum of `h`.
const SELF_ENERGY: &str = r#"import graphs --inline-dot """digraph hh {
    projector=1; overall_factor=1; ext [style=invis]; node [int_id=VSh_outer];
    ext -> a:0 [particle=h id=0]; b:1 -> ext [particle=h id=1];
    a -> b [particle=V id=2 lmb_id=0]; a -> b [particle=S id=3];
}""" -p hh -i i -o"#;

const AT_REST: &str = r#"[[1.0,0.0,0.0,0.0],"dependent"]"#;

/// The MS-bar result of `RING`: two lines `i/(k^2 - X)`.
fn known_ring(squared: f64) -> Complex<f64> {
    Complex::new(0.0, squared.ln() / (16.0 * PI * PI))
}

/// The MS-bar result of `SELF_ENERGY` at `p^2 = 1`. With `D = X - x(1-x) p^2`, the vector line
/// `-i(g - k k/X)/(k^2 - X)` gives
/// `i/(16 pi^2) int_0^1 dx (p^2 log D - x^2 p^4/X log D + p^2/(2X) D (1 - log D))`.
fn known_self_energy(squared: f64) -> Complex<f64> {
    let integrand = |x: f64| {
        let d = squared - x * (1.0 - x);
        d.ln() - x * x / squared * d.ln() + d / (2.0 * squared) * (1.0 - d.ln())
    };
    let intervals = 1000;
    let step = 1.0 / f64::from(intervals);
    let sum = (0..=intervals)
        .map(|index| {
            let weight = match index {
                0 => 1.0,
                index if index == intervals => 1.0,
                index if index % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * integrand(f64::from(index) * step)
        })
        .sum::<f64>();
    Complex::new(0.0, sum * step / 3.0 / (16.0 * PI * PI))
}

#[test]
fn amplitudes_with_a_mass_given_by_its_square_have_their_known_values() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut cli = session("squared_mass_known", &squared_mass(2.0), AT_REST, "[0,0]")?;
    subtract(&mut cli, ApproximationType::MUV, false);
    cli.run_command(RING)?;
    cli.run_command(SELF_ENERGY)?;
    let symbolic = evaluate(&mut cli, "evaluate -p ring -i i")?;
    let numerical = evaluate(&mut cli, "evaluate --numerical -p ring -i i")?;
    assert_close(finite_part(&numerical), known_ring(2.0), "evaluated ring");
    cli.run_command("generate existing -p ring -i i")?;
    cli.run_command("generate existing -p hh -i i")?;
    let inspected = inspect(&mut cli, "hh", K)?;

    // The model and the generated amplitudes come back from a saved state.
    cli.save_state()?;
    let loaded = StateLoadOption {
        state_folder: Some(cli.cli_settings.state.folder.clone()),
        ..Default::default()
    };
    let mut loaded = CLIState::from(loaded.load()?);
    assert_eq!(inspect(&mut loaded, "hh", K)?, inspected);

    // A new value of `m2` moves the mass of both particles.
    for cli in [&mut cli, &mut loaded] {
        for squared in [2.0, 3.0] {
            cli.run_command(&format!("set model m2={squared}"))?;
            let ring = radial_integral(cli, "ring")?;
            assert_close(ring, known_ring(squared), "integrated ring");
            let self_energy = radial_integral(cli, "hh")?;
            assert_close(self_energy, known_self_energy(squared), "self-energy");
        }
    }

    cli.run_command("set process -p ring -i i kv model.m2=-1.0")?;
    assert_eq!(evaluate(&mut cli, "evaluate -p ring -i i")?, symbolic);
    for error in [
        evaluate(&mut cli, "evaluate --numerical -p ring -i i").unwrap_err(),
        inspect(&mut cli, "ring", K).unwrap_err(),
    ] {
        assert_negative_square_is_refused(&error, "'ring'", "'sqrt_m2'");
    }

    // A parameter card states `m2`, and the root follows.
    let root = get_tests_workspace_path().join("squared_mass_known");
    fs::write(root.join("restrict_heavy.json"), r#"{"m2": [3.0, 0.0]}"#)?;
    cli.run_command("remove processes")?;
    let import = format!("import model {}", root.join("model-heavy.json").display());
    cli.run_command(&import)?;
    cli.run_command(RING)?;
    let numerical = evaluate(&mut cli, "evaluate --numerical -p ring -i i")?;
    assert_close(finite_part(&numerical), known_ring(3.0), "ring with a card");
    clean_test(&root);
    Ok(())
}

/// The MS-bar result of the graph in the next test, at `X = 2` and `p^2 = 1`.
///
/// With `A = k^2 - 2` for the vector line and `B = q^2 - 2`, `q = p - k`, for the scalar lines, the
/// integrand is `-i (q^2 - (k.q)^2/2)/(A B^2)`. From `2 k.q = -3 - A - B` and
/// `A = B + 1 - 2 p.q`, it is `-i (I11/4 + 7 I12/8 - T1/2 - 7 T2/8)`, where in units of
/// `i/(16 pi^2)`, with `D = 2 - x(1-x)`:
///
/// - `I11 = int 1/(A B) = -int_0^1 log D`, and `I12 = int 1/(A B^2) = -1/2 int_0^1 1/D`,
/// - `T1 = int 1/B = 2 (1 - log 2)`, and `T2 = int 1/B^2 = -log 2`.
///
/// The integrals over `x` are `int_0^1 1/D = 4/7^(1/2) atan(1/7^(1/2))` and
/// `int_0^1 log D = log 2 - 2 + 2 7^(1/2) atan(1/7^(1/2))`.
fn known_insertion() -> Complex<f64> {
    let root = 7.0_f64.sqrt();
    let sum = -0.5 + 13.0 / 8.0 * LN_2 - 0.75 * root * (1.0 / root).atan();
    Complex::new(sum / (16.0 * PI * PI), 0.0)
}

/// The metric part and the momentum part of a massive vector line, subtracted apart, sum up to
/// the subtracted line. The momentum part has the plain number `c` in place of `1/m2`.
#[test]
fn the_momentum_part_of_a_vector_line_is_subtracted_with_its_mass() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    // The vertices hold the momentum of `S`, and the insertion makes the energy integral finite.
    const GRAPH: &str = r#"import graphs --inline-dot """digraph hh {
    projector=1; overall_factor=1; ext [style=invis]; node [int_id=VSh];
    c [int_id=SS]; ext -> a:0 [particle=h id=0]; b:1 -> ext [particle=h id=1];
    a -> b [particle=V id=2 lmb_id=0]; a -> c [particle=S id=3]; c -> b [particle=S id=4];
}""" -p hh -i i -o"#;
    let part = |numerator: &str| {
        let mut model = squared_mass(2.0);
        model["propagators"][1]["numerator"] = json!(numerator);
        model
    };
    let models = [
        squared_mass(2.0),
        ordinary_mass(2.0),
        part("-1𝑖*Metric(idx(1,1),idx(1,2))"),
        part("1𝑖*c*P(idx(1,1))*P(idx(1,2))"),
    ];
    for (scheme, projected) in [
        (ApproximationType::MUV, false),
        (ApproximationType::MUV, true),
        (ApproximationType::IR, false),
        (ApproximationType::IR, true),
    ] {
        let mut values = Vec::new();
        for model in &models {
            let mut cli = session("squared_mass_parts", model, AT_REST, "[0,0]")?;
            subtract(&mut cli, scheme, projected);
            cli.run_command(GRAPH)?;
            cli.run_command("generate existing -p hh -i i")?;
            values.push([
                inspect(&mut cli, "hh", K)?,
                radial_integral(&mut cli, "hh")?,
            ]);
        }
        let label = format!("{scheme:?}, projected: {projected}");
        for (found, ordinary) in values[0].into_iter().zip(values[1]) {
            assert_close(found, ordinary, &label);
        }
        // In the scheme `IR` the split changes the local subtraction, because `1/m^2` counts as
        // an inverse square in the soft expansion and `c` does not. The integrated terms make up
        // for it in the projected form. The direct form of `IR` is not compared: it lacks this
        // for a line with `1/m^2`, also for the ordinary mass.
        let compared = match (scheme, projected) {
            (ApproximationType::MUV, _) => 0..2,
            (_, true) => 1..2,
            (_, false) => continue,
        };
        assert_close(values[0][1], known_insertion(), &label);
        for index in compared {
            let (metric, momenta) = (values[2][index], values[3][index]);
            let sum = Complex::new(metric.re + momenta.re, metric.im + momenta.im);
            assert_close(sum, values[0][index], &label);
        }
    }
    clean_test(get_tests_workspace_path().join("squared_mass_parts"));
    Ok(())
}

/// The counterterms of the self-energies of `S` and `V` are those of an ordinary mass `M` with
/// `M^2 = m2`, whatever the sign of the value of `m2` is.
#[test]
fn renormalization_uses_the_squared_mass() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    const TWO_LOOPS: &str = r#"import graphs --inline-dot """digraph two_loops {
    projector="PROJECTOR"; overall_factor=1; ext [style=invis]; node [int_id=VVh];
    a [int_id=RULE]; d [int_id=RULE];
    ext -> a:0 [particle=OUTER id=0]; d:1 -> ext [particle=OUTER id=1];
    a -> b [particle=V id=2 lmb_id=0]; b -> c [particle=V id=3 lmb_id=1]; b -> c [particle=h id=4];
    c -> d [particle=V id=5]; a -> d [particle=h id=6];
}""" -p OUTER2 -i i -o"#;
    let mut results = Vec::new();
    for model in [ordinary_mass(2.0), squared_mass(2.0), squared_mass(-1.0)] {
        let mut found = Vec::new();
        let mut cli = session("squared_mass_renormalize", &model, "[]", "[]")?;
        subtract(&mut cli, ApproximationType::MUV, false);
        for (outer, rule, projector) in [
            ("S", "VSh", "1"),
            (
                "V",
                "VVh",
                "spenso::g(spenso::mink(4,gammalooprs::hedge(0,1)),spenso::mink(4,gammalooprs::hedge(1,1)))",
            ),
        ] {
            cli.run_command(&format!(
                "generate amp {outer} > {outer} [{{1}}] --veto-vertex-interactions SS VSh_outer -p {outer}1 -i i --only-diagrams --filter-tadpoles true"
            ))?;
            let two_loops = (TWO_LOOPS.replace("PROJECTOR", projector))
                .replace("OUTER", outer)
                .replace("RULE", rule);
            cli.run_command(&two_loops)?;
            for (loops, count) in [(1, 2), (2, 1)] {
                let command = Renormalize {
                    process: Some(ProcessRef::Unqualified(format!("{outer}{loops}"))),
                    integrand_name: Some("i".to_owned()),
                    ..Default::default()
                };
                let parts = command.run(&mut cli.state, &cli.cli_settings)?;
                let (process, name) = (command.process.as_ref(), command.integrand_name.as_ref());
                let amplitude = cli
                    .state
                    .process_list
                    .get_amplitude_mut_ref(process, name)?;
                let graphs = (amplitude.graphs.iter())
                    .map(|graph| format!("{outer}{loops}, {}", graph.graph.name))
                    .collect::<Vec<_>>();
                assert_eq!((parts.len(), graphs.len()), (count, count), "{graphs:?}");
                for (graph, part) in graphs.into_iter().zip(parts) {
                    let expanded = (cli.state.model.expand_parameters(&part)?)
                        .replace(symbol!("UFO::M"))
                        .with(parse!("UFO::m2^(1/2)"))
                        .expand();
                    found.push((graph, expanded));
                }
            }
        }
        results.push(found);
    }
    let (ordinary, keyed) = results.split_first().unwrap();
    for found in keyed {
        assert_eq!(found.len(), ordinary.len());
        for ((graph, found), (expected_graph, expected)) in found.iter().zip(ordinary) {
            assert_eq!(graph, expected_graph);
            assert!(found.contains(symbol!("UFO::m2")), "{graph}: {found}");
            assert!((found - expected).expand().is_zero(), "{graph}: {found}");
        }
    }
    clean_test(get_tests_workspace_path().join("squared_mass_renormalize"));
    Ok(())
}

/// A `mass` on an edge replaces the mass of the particle in the whole propagator, and the graph
/// comes back from an export.
#[test]
fn a_mass_override_replaces_a_mass_given_by_its_square() -> Result<()> {
    let _serial_guard = SERIAL_TEST_LOCK.lock();
    let mut values = Vec::new();
    for (name, model) in [("key", squared_mass(2.0)), ("ordinary", ordinary_mass(2.0))] {
        let name = format!("squared_mass_override_{name}");
        let mut cli = session(&name, &model, AT_REST, "[0,0]")?;
        subtract(&mut cli, ApproximationType::MUV, false);
        let graphs = [
            SELF_ENERGY.to_owned(),
            SELF_ENERGY.replace("particle=V", r#"particle=V mass="UFO::mh""#),
        ];
        for graph in graphs {
            cli.run_command(&graph)?;
            let export = get_tests_workspace_path().join(&name).join("dot");
            cli.run_command(&format!("save dot {}", export.display()))?;
            cli.run_command("generate existing -p hh -i i")?;
            let value = inspect(&mut cli, "hh", K)?;
            cli.run_command(&format!(
                "import graphs '{}' -p again -i i -o",
                export.join("processes/amplitudes/hh/i").display()
            ))?;
            cli.run_command("generate existing -p again -i i")?;
            assert_eq!(inspect(&mut cli, "again", K)?, value);
            values.push(value);
        }
        clean_test(get_tests_workspace_path().join(&name));
    }
    assert_close(values[0], values[2], "without an override");
    assert_close(values[1], values[3], "with an override");
    assert_ne!(values[0], values[1]);
    Ok(())
}
