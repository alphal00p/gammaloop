use super::utils::*;
use super::*;
use feynkit_graph::expressions::evaluate_overall_factor;
use feynkit_model::Model;
use gammaloop_api::commands::integrate::RendererOption;
use gammalooprs::graph::FeynmanGraph;
use gammalooprs::processes::ProcessCollection;
use gammalooprs::settings::global::OrientationPattern;
use serde_json::{Value, json};
use std::f64::consts::PI;
use std::fs;
use symbolica::atom::Atom;

#[test]
fn scalar_tree_amplitudes_match_textbook_ufo_rules() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    // With lambda=2, the contact graph is -2i. Distinct external species
    // and the allowed cubic vertices select only s-channel scalar_2 exchange:
    // (-i lambda)^2 i/(s-m_2^2) = +4i/3 at s=1 and m_2=2.
    for (name, final_states, vertices, expected_imaginary) in [
        ("contact", "scalar_0 scalar_0", "V_4_SCALAR_0000", -2.0),
        (
            "exchange",
            "scalar_1 scalar_1",
            "V_3_SCALAR_002 V_3_SCALAR_112",
            4.0 / 3.0,
        ),
    ] {
        let test_name = format!("scalar_tree_amplitude_{name}");
        let root = get_tests_workspace_path().join(&test_name);
        clean_test(&root);
        let mut cli = get_test_cli(None, root, Some(test_name), true)?;
        run_commands(
            &mut cli,
            &[
                "import model scalars-default.json",
                "set model mass_scalar_1=0 mass_scalar_2=2 lam=2",
                "set global kv global.generation.evaluator.compile=false global.generation.evaluator.summed=false global.generation.evaluator.iterative_orientation_optimization=false global.generation.uv.subtract_uv=false global.generation.uv.generate_integrated=false global.generation.threshold_subtraction.enable_thresholds=false",
                r#"set default-runtime string '
[general]
evaluator_method = "SingleParametric"
integral_unit = "none"
disable_flux_factor = true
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
momenta = [[0.5,0.0,0.0,0.5],[0.5,0.0,0.0,-0.5],[0.5,0.5,0.0,0.0],"dependent"]
helicities = [0,0,0,0]
'"#,
                &format!(
                    "generate amp scalar_0 scalar_0 > {final_states} [{{0}}] --allowed-vertex-interactions {vertices} -p tree -i scalar --filter-selfenergies true --filter-snails true --filter-tadpoles true --numerator-grouping group_identical_graphs_up_to_scalar_rescaling",
                ),
            ],
        )?;
        let ProcessCollection::Amplitudes(amplitudes) =
            &cli.state.process_list.processes[0].collection
        else {
            panic!("expected a scalar amplitude")
        };
        let [amplitude_graph] = amplitudes["scalar"].graphs.as_slice() else {
            panic!("the tree oracle must select exactly one graph")
        };
        assert_eq!(amplitude_graph.graph.get_loop_number(), 0);
        let (_, actual) = Inspect {
            process: Some(ProcessRef::Unqualified("tree".to_string())),
            integrand_name: Some("scalar".to_string()),
            point: vec![],
            momentum_space: true,
            graph_id: Some(0),
            ..Default::default()
        }
        .run(&mut cli.state)?;
        assert!(
            actual.re.abs() <= 1.0e-12 && (actual.im - expected_imaginary).abs() <= 1.0e-12,
            "{name}: the full UFO tree amplitude is {actual:e}, expected {expected_imaginary:e}i",
        );
        clean_test(&cli.cli_settings.state.folder);
    }
    Ok(())
}

/// The value of the only graph of `process` with massless leptons of energy 1/2 and the given
/// helicities, at a point of the loop momentum. `name` names the state on disk.
fn lepton_amplitude(
    name: String,
    model: &Value,
    process: &str,
    helicities: [i8; 4],
    point: &[f64],
) -> Result<Complex<f64>> {
    let root = get_tests_workspace_path().join(&name);
    clean_test(&root);
    fs::create_dir_all(&root)?;
    let file = root.join("leptons.json");
    fs::write(&file, model.to_string())?;
    let mut cli = get_test_cli(None, root.join("state"), Some(name), true)?;
    let runtime = format!(
        r#"set default-runtime string '
[general]
evaluator_method = "SingleParametric"
integral_unit = "none"
disable_flux_factor = true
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
momenta = [[0.5,0.0,0.0,0.5],[0.5,0.0,0.0,-0.5],[0.5,0.3,0.0,0.4],"dependent"]
helicities = {helicities:?}
'"#
    );
    run_commands(
        &mut cli,
        &[
            &format!("import model '{}'", file.display()),
            "set global kv global.generation.evaluator.compile=false global.generation.evaluator.summed=false global.generation.evaluator.iterative_orientation_optimization=false global.generation.uv.subtract_uv=false global.generation.uv.generate_integrated=false global.generation.threshold_subtraction.enable_thresholds=false",
            &runtime,
            &format!("generate amp {process} -p process -i leptons"),
        ],
    )?;
    let version = model["schema_version"].as_u64().unwrap_or(1);
    assert_eq!(u64::from(cli.state.model.schema_version()), version);
    let ProcessCollection::Amplitudes(amplitudes) = &cli.state.process_list.processes[0].collection
    else {
        panic!("expected an amplitude")
    };
    assert_eq!(amplitudes["leptons"].graphs.len(), 1);
    let (_, value) = Inspect {
        process: Some(ProcessRef::Unqualified("process".to_string())),
        integrand_name: Some("leptons".to_string()),
        point: point.to_vec(),
        momentum_space: true,
        graph_id: Some(0),
        ..Default::default()
    }
    .run(&mut cli.state)?;
    clean_test(&root);
    Ok(value)
}

fn assert_same_amplitude(expected: Complex<f64>, found: Complex<f64>) {
    assert!(
        (found - expected).norm_squared() < 1.0e-24 * expected.norm_squared(),
        "{found:e} and {expected:e}"
    );
}

#[test]
fn a_vertex_rule_gives_one_amplitude_for_both_orders_of_its_fermions() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let sm = Model::standard_model();
    let version_1 = sm.qed_sector([sm.particle_id("e-")?, sm.particle_id("mu-")?])?;
    // In version 2, the muon rule states the opposite coefficient for the muon before the
    // antimuon. The electron rule keeps the order that version 1 reads.
    let mut version_2 = serde_json::to_value(&version_1)?;
    version_2["schema_version"] = json!(2);
    for rule in version_2["vertex_rules"].as_array_mut().unwrap() {
        rule["grassmann_order"] = if rule["particles"] == json!(["mu+", "mu-", "a"]) {
            rule["couplings"] = json!([["GC_OPPOSITE"]]);
            json!([1, 0])
        } else {
            assert_eq!(rule["particles"], json!(["e+", "e-", "a"]));
            json!([0, 1])
        };
    }
    let [coupling] = version_2["couplings"].as_array().unwrap().as_slice() else {
        panic!("both leptons have the same charge")
    };
    let mut opposite = coupling.clone();
    opposite["name"] = json!("GC_OPPOSITE");
    opposite["expression"] = json!(format!("-({})", coupling["expression"].as_str().unwrap()));
    for part in opposite["value"].as_array_mut().unwrap() {
        *part = json!(-part.as_f64().unwrap());
    }
    version_2["couplings"]
        .as_array_mut()
        .unwrap()
        .push(opposite);

    let value = |version: u32, model: &Value| {
        lepton_amplitude(
            format!("fermion_order_version_{version}"),
            model,
            "e- e+ > mu- mu+ [{0}]",
            [1, -1, 1, -1],
            &[],
        )
    };
    let expected = value(1, &serde_json::to_value(&version_1)?)?;
    assert!(expected.norm_squared() > 1.0e-6, "{expected:e}");
    assert_same_amplitude(expected, value(2, &version_2)?);
    Ok(())
}

/// A vertex with four fermions is the exchange of a massless scalar at the scale s = 1, where
/// its propagator is i. The one-loop graph closes the line of the muon between two vertices, and
/// its value at a point of the loop momentum is also calculated by hand.
#[test]
fn a_contact_vertex_gives_the_amplitude_of_a_scalar_exchange() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let sm = Model::standard_model();
    let ids = |model: &Model| ["e-", "mu-", "ta-"].map(|name| model.particle_id(name).unwrap());
    let qed = sm.qed_sector(ids(&sm))?;
    let mut leptons = serde_json::to_value(&qed.with_massless_particles(ids(&qed))?)?;
    for coupling in ["-1𝑖*ee*ee", "1𝑖*ee"] {
        let couplings = leptons["couplings"].as_array_mut().unwrap();
        couplings.push(json!({
            "name": format!("GC_{}", couplings.len() + 1000), "expression": coupling,
            "orders": [["QED", 1]], "value": null
        }));
    }
    let couplings = leptons["couplings"].as_array().unwrap();
    let [.., contact, yukawa] = couplings.as_slice() else {
        panic!("two couplings were added")
    };
    let [contact, yukawa] = [contact, yukawa].map(|coupling| coupling["name"].clone());
    for (name, spins, structure) in [
        ("YUKAWA", vec![2, 2, 1], "Identity(1,2)"),
        ("CONTACT", vec![2, 2, 2, 2], "Identity(1,2)*Identity(3,4)"),
    ] {
        (leptons["lorentz_structures"].as_array_mut().unwrap())
            .push(json!({"name": name, "spins": spins, "structure": structure}));
    }
    let rule = |particles: &[&str], structure: &str, coupling: &Value| {
        json!({
            "name": particles.concat(), "particles": particles, "color_structures": ["1"],
            "lorentz_structures": [structure], "couplings": [[coupling]]
        })
    };

    let mut exchange = leptons.clone();
    for (name, pdg_code) in [("S1", 9000001), ("S2", 9000002)] {
        (exchange["particles"].as_array_mut().unwrap()).push(json!({
            "pdg_code": pdg_code, "name": name, "antiname": name, "spin": 1, "color": 1,
            "mass": "ZERO", "width": "ZERO", "texname": name, "antitexname": name,
            "charge": 0.0, "ghost_number": 0, "lepton_number": 0, "y_charge": 0
        }));
        (exchange["propagators"].as_array_mut().unwrap()).push(json!({
            "name": format!("{name}_propagator"), "particle": name, "numerator": "1𝑖",
            "denominator": "P(1)**2"
        }));
    }
    exchange["vertex_rules"] = json!([
        rule(&["e+", "e-", "S1"], "YUKAWA", &yukawa),
        rule(&["mu+", "mu-", "S1"], "YUKAWA", &yukawa),
        rule(&["mu+", "mu-", "S2"], "YUKAWA", &yukawa),
        rule(&["ta+", "ta-", "S2"], "YUKAWA", &yukawa),
    ]);
    let mut contacts = leptons;
    contacts["schema_version"] = json!(2);
    contacts["vertex_rules"] = json!([
        rule(&["e+", "e-", "mu+", "mu-"], "CONTACT", &contact),
        rule(&["mu+", "mu-", "ta+", "ta-"], "CONTACT", &contact),
    ]);
    for rule in contacts["vertex_rules"].as_array_mut().unwrap() {
        rule["grassmann_order"] = json!([0, 1, 2, 3]);
    }

    let values = |name: &str, process: &str, point: &[f64]| -> Result<_> {
        let value = |what: &str, model: &Value| {
            let name = format!("contact_{name}_{what}");
            lepton_amplitude(name, model, process, [1, 1, 1, 1], point)
        };
        Ok((value("exchange", &exchange)?, value("contact", &contacts)?))
    };
    let (tree, contact) = values("tree", "e- e+ > mu- mu+ [{0}]", &[])?;
    assert!(tree.norm_squared() > 1.0e-6, "{tree:e}");
    assert_same_amplitude(tree, contact);

    // The loop has one more contact, -i ee², and the closed line of the muon with the momenta k
    // and k + q. The spinors of both lines give s = 1, so the tree is i ee². For the energy
    // E = |k| of the muon and q = (1, 0, 0, 0), the integral over the energy of the loop is
    // ∫ dk₀/2π tr(k̸ (k̸ + q̸)) / (k² (k + q)²) = -8i E / (4 E² - 1).
    // The closed line has the sign -1, its propagators give i², and the momentum gives 1/(2π)³.
    let point = [0.2, 0.3, 0.6];
    let energy = 0.7;
    let line = 8.0 * energy / (4.0 * energy * energy - 1.0) / (2.0 * PI).powi(3);
    let expected = Complex::new(0.0, -tree.im * tree.im * line);
    let (exchange, contact) = values("loop", "e- e+ > ta- ta+ [{1}]", &point)?;
    assert_same_amplitude(expected, exchange);
    assert_same_amplitude(expected, contact);
    Ok(())
}

#[test]
fn scalar_unit_amplitudes_match_convergent_mc_integrals_at_one_through_four_loops() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    // Each triangle carries one independent momentum and three identical massive
    // scalar denominators. The petals share a vertex, so the graph is connected,
    // but the full integral factorizes. Every energy and UV integral converges:
    // integral d^4k/(2π)^4 (k²-m²+i0)^(-3) = -i/(32π²m²).
    // At zero external momentum, each of the six acyclic triangle orientations
    // contributes equally. Selecting (+,+,-) gives -i/(192π²m²) per petal.
    // This is a literal scalar topology with unit numerator, not a UFO amplitude.
    for (index, phase) in [(0.0, -1.0), (-1.0, 0.0), (0.0, 1.0), (1.0, 0.0)]
        .into_iter()
        .enumerate()
    {
        let loops = index + 1;
        let name = format!("scalar_unit_amplitude_phase_{loops}");
        let root = get_tests_workspace_path().join(&name);
        clean_test(&root);
        let mut cli = get_test_cli(None, root, Some(name), true)?;
        let orientation = (0..loops)
            .flat_map(|_| ["+", "+", "-"])
            .chain(["0", "0"])
            .join(",");
        cli.cli_settings.global.generation.orientation_pattern =
            OrientationPattern::from_user_pattern(&format!("({orientation})"))?;
        let mut dot = format!(
            "digraph vacuum_triangles {{ edge [particle=scalar_1 mass=1 num=1]; node [num=1]; \
             incoming [style=invis]; outgoing [style=invis]; \
             incoming -> a [id={} particle=scalar_0 mass=0]; \
             a -> outgoing [id={} particle=scalar_0 mass=0];",
            3 * loops,
            3 * loops + 1,
        );
        for petal in 0..loops {
            write!(
                dot,
                "a -> b{petal} [id={} lmb_id={petal}]; \
                 b{petal} -> c{petal} [id={}]; c{petal} -> a [id={}];",
                3 * petal,
                3 * petal + 1,
                3 * petal + 2,
            )?;
        }
        dot.push('}');
        // This analytically known axis only trains the sampling grid; the
        // integrator accumulates and the assertions below check both components.
        let training_phase = if loops.is_multiple_of(2) {
            "real"
        } else {
            "imag"
        };
        run_commands(
            &mut cli,
            &[
                "import model scalars-default.json",
                "set global kv global.generation.evaluator.compile=false global.generation.evaluator.summed=false global.generation.evaluator.iterative_orientation_optimization=false global.generation.uv.subtract_uv=false global.generation.uv.generate_integrated=false global.generation.threshold_subtraction.enable_thresholds=false",
                &format!(
                    r#"set default-runtime string '
[general]
evaluator_method = "SingleParametric"
integral_unit = "none"
disable_flux_factor = true
[subtraction]
disable_threshold_subtraction = true
[sampling]
graphs = "summed"
orientations = "summed"
lmb_multichanneling = false
lmb_channels = "summed"
coordinate_system = "spherical"
mapping = "linear"
b = 1.0
[kinematics]
e_cm = 1.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[0.0,0.0,0.0,0.0],"dependent"]
helicities = [0,0]
[integrator]
integrated_phase = "{training_phase}"
n_start = 20000
n_increase = 10000
n_max = 200000
min_samples_for_update = 1000
seed = 90210
target_relative_accuracy = 0.01
'"#,
                ),
                &format!("import graphs --inline-dot \"\"\"{dot}\"\"\" -p vacuum -i scalar -o"),
                "generate existing -p vacuum -i scalar",
            ],
        )?;
        let ProcessCollection::Amplitudes(amplitudes) =
            &cli.state.process_list.processes[0].collection
        else {
            panic!("expected a scalar amplitude")
        };
        let [amplitude_graph] = amplitudes["scalar"].graphs.as_slice() else {
            panic!("the scalar integral oracle must select exactly one graph")
        };
        assert_eq!(amplitude_graph.graph.get_loop_number(), loops);
        assert_eq!(
            cli.state.process_list.processes[0]
                .get_integrand("scalar")?
                .require_generated()?
                .graph_orientation_count(0),
            Some(1),
        );

        let point: Vec<f64> = (0..loops)
            .flat_map(|petal| [0.2 + 0.1 * petal as f64, -0.3, 0.1])
            .collect();
        // The full energy residue is -3i/(16E^5), so the selected orientation
        // contributes -i/(32E^5). Its remaining spatial normalization is
        // (2π)^(-3), with no momentum-space Jacobian here.
        let density = point
            .as_chunks::<3>()
            .0
            .iter()
            .map(|momentum| {
                let e_squared = 1.0 + momentum.iter().map(|k| k * k).sum::<f64>();
                1.0 / (256.0 * PI.powi(3) * e_squared.powf(2.5))
            })
            .product::<f64>();
        let (_, point_value) = Inspect {
            process: Some(ProcessRef::Unqualified("vacuum".to_string())),
            integrand_name: Some("scalar".to_string()),
            point,
            momentum_space: true,
            graph_id: Some(0),
            ..Default::default()
        }
        .run(&mut cli.state)?;
        for (actual, expected) in [
            (point_value.re, phase.0 * density),
            (point_value.im, phase.1 * density),
        ] {
            assert!(
                (actual - expected).abs() <= 1.0e-10 * density,
                "L={loops}: scalar energy residue {point_value:e} differs from {phase:?} * {density:e}",
            );
        }

        // The pointwise check certifies the selected orientation. MC integrates
        // that same contribution, whose independent target includes 1/6 per
        // petal relative to the full integral.
        let output = Integrate {
            process: vec![ProcessRef::Unqualified("vacuum".to_string())],
            integrand_name: vec!["scalar".to_string()],
            workspace_path: Some(cli.cli_settings.state.folder.join("integration_workspace")),
            n_cores: Some(1),
            restart: true,
            renderer: RendererOption::Tabled,
            show_max_weight_info: false,
            no_stream_iterations: true,
            no_stream_updates: true,
            ..Default::default()
        }
        .run(&mut cli.state, &cli.cli_settings)?;
        let integral = single_slot_integral(&output);
        let magnitude = (1.0 / (192.0 * PI * PI)).powi(loops as i32);
        for (value, error, sign) in [
            (integral.result.re.0, integral.error.re.0, phase.0),
            (integral.result.im.0, integral.error.im.0, phase.1),
        ] {
            assert!(value.is_finite() && error.is_finite());
            if sign == 0.0 {
                assert!(value.abs() <= 1.0e-12 * magnitude && error.abs() <= 1.0e-12 * magnitude);
            } else {
                assert!(
                    sign * value > 0.0,
                    "L={loops}: incorrect scalar phase: {integral:?}"
                );
                assert!(
                    error / magnitude < 0.025,
                    "L={loops}: insufficient MC precision: {integral:?}"
                );
                assert!(
                    (value - sign * magnitude).abs() <= (5.0 * error).max(1.0e-10 * magnitude),
                    "L={loops}: scalar MC value {value:e} ± {error:e}, oracle {}",
                    sign * magnitude,
                );
            }
        }
        clean_test(&cli.cli_settings.state.folder);
    }
    Ok(())
}

#[test]
fn scalar_bubble_absorptive_part_matches_the_causal_discontinuity() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    // For equal internal masses m=1 and p²=9, the Feynman-parameter logarithm
    // has imaginary part +π sqrt(1-4/9). The physical loop factor i/(16π²)
    // makes the corresponding part of A=-iM negative real. Two -i vertices,
    // two propagator i factors and symmetry 1/2 give Re A=-sqrt(5/9)/(32π).
    // Real local and integrated UV counterterms only affect Im A here.
    let expected = -(5.0_f64 / 9.0).sqrt() / (32.0 * PI);
    let name = "scalar_bubble_causal_discontinuity";
    let root = get_tests_workspace_path().join(name);
    clean_test(&root);
    let mut cli = get_test_cli(None, root, Some(name.to_string()), true)?;
    run_commands(
        &mut cli,
        &[
            "import model scalars-default.json",
            "set model mass_scalar_1=1 mass_scalar_2=3 lam=1",
            "set global kv global.generation.evaluator.compile=false global.generation.evaluator.summed=false global.generation.evaluator.iterative_orientation_optimization=false global.generation.uv.subtract_uv=true global.generation.uv.generate_integrated=true global.generation.threshold_subtraction.enable_thresholds=true global.generation.threshold_subtraction.disable_integrated_ct=false",
            r#"set default-runtime string '
[general]
evaluator_method = "SingleParametric"
integral_unit = "none"
disable_flux_factor = true
m_uv = 5.0
mu_r = 3.0
[subtraction]
disable_threshold_subtraction = false
[sampling]
graphs = "summed"
orientations = "summed"
lmb_multichanneling = false
lmb_channels = "summed"
coordinate_system = "spherical"
mapping = "linear"
b = 1.0
[kinematics]
e_cm = 3.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[3.0,0.0,0.0,0.0],"dependent"]
helicities = [0,0]
[integrator]
integrated_phase = "real"
n_start = 10000
n_increase = 10000
n_max = 50000
min_samples_for_update = 1000
seed = 7331
target_relative_accuracy = 0.01
'"#,
            "generate amp scalar_2 > scalar_2 [{1}] --allowed-vertex-interactions V_3_SCALAR_112 -p bubble -i causal --filter-selfenergies true --filter-snails true --filter-tadpoles true --numerator-grouping group_identical_graphs_up_to_scalar_rescaling",
        ],
    )?;
    let ProcessCollection::Amplitudes(amplitudes) = &cli.state.process_list.processes[0].collection
    else {
        panic!("expected a scalar amplitude")
    };
    let [bubble] = amplitudes["causal"].graphs.as_slice() else {
        panic!("the discontinuity oracle requires exactly one bubble")
    };
    assert_eq!(bubble.graph.get_loop_number(), 1);
    assert_eq!(
        evaluate_overall_factor(bubble.graph.overall_factor.as_view()),
        Atom::num((1, 2))
    );
    let output = Integrate {
        process: vec![ProcessRef::Unqualified("bubble".to_string())],
        integrand_name: vec!["causal".to_string()],
        workspace_path: Some(cli.cli_settings.state.folder.join("integration_workspace")),
        n_cores: Some(1),
        restart: true,
        renderer: RendererOption::Tabled,
        show_max_weight_info: false,
        no_stream_iterations: true,
        no_stream_updates: true,
        ..Default::default()
    }
    .run(&mut cli.state, &cli.cli_settings)?;
    let integral = single_slot_integral(&output);
    let (value, error) = (integral.result.re.0, integral.error.re.0);
    assert!(value < 0.0 && value.is_finite() && error.is_finite());
    assert!(error < 0.025 * expected.abs(), "{integral:?}");
    assert!(
        (value - expected).abs() <= (5.0 * error).max(1.0e-10 * expected.abs()),
        "causal bubble: {value:e} ± {error:e}, discontinuity oracle {expected:e}",
    );
    assert!(integral.result.im.0.is_finite() && integral.error.im.0.is_finite());
    clean_test(&cli.cli_settings.state.folder);
    Ok(())
}
