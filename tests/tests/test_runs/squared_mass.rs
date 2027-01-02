//! A squared mass that is negative: the mass is an internal parameter with the expression `X^(1/2)`.

use super::*;
use feynkit_model::Model;
use gammaloop_api::commands::Commands;
use gammaloop_integration_tests::{CLIState, SERIAL_TEST_LOCK};
use gammalooprs::utils::GS;
use serde_json::json;
use std::f64::consts::PI;
use std::fs;
use std::str::FromStr;
use symbolica::{
    atom::{Atom, AtomCore},
    domains::float::{Complex as NumericalComplex, Float, RealLike},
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
const K: [f64; 3] = [0.2, -0.3, 0.1];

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
fn session(name: &str, model: &JsonValue, momenta: &str, helicities: &str) -> Result<CLIState> {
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

fn evaluate(cli: &mut CLIState, command: &str) -> Result<Atom> {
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
fn finite_part(evaluation: &Atom) -> Complex<f64> {
    let finite = (evaluation
        .coefficient_list::<i8>(&[Atom::var(GS.dim_epsilon)])
        .into_iter())
    .find_map(|(power, coefficient)| power.is_one().then_some(coefficient))
    .unwrap_or_default();
    let finite = NumericalComplex::<Float>::try_from(finite.to_float(20)).unwrap();
    Complex::new(finite.re.to_f64(), finite.im.to_f64())
}

fn inspect(cli: &mut CLIState, process: &str, point: [f64; 3]) -> Result<Complex<f64>> {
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
fn energy_integral(squared_mass: f64) -> Complex<f64> {
    let energy = f64::sqrt(squared_mass + 0.14);
    Complex::new(0.0, 1.0 / (4.0 * energy.powi(3) * (2.0 * PI).powi(3)))
}

fn assert_close(found: Complex<f64>, expected: Complex<f64>, label: &str) {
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
