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

/// Generate muon pair production from the command line, with orders, loops and options from
/// `request`, and evaluate each of its `graphs` diagrams for one point and one set of helicities.
/// The first entry is the version of the imported model.
fn pair_production(
    name: &str,
    model: &str,
    request: &str,
    graphs: usize,
) -> Result<(u32, Vec<Complex<f64>>)> {
    let root = get_tests_workspace_path().join(name);
    clean_test(&root);
    fs::create_dir_all(&root)?;
    let file = root.join("leptons.json");
    fs::write(&file, model)?;
    let mut cli = get_test_cli(None, root.join("state"), Some(name.to_owned()), true)?;
    run_commands(
        &mut cli,
        &[
            &format!("import model {}", file.display()),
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
momenta = [[0.5,0.0,0.0,0.5],[0.5,0.0,0.0,-0.5],[0.5,0.3,0.0,0.4],"dependent"]
helicities = [1,-1,1,-1]
'"#,
            &format!("generate amp e- e+ > mu- mu+ {request} -p tree -i leptons"),
        ],
    )?;
    let values = (0..graphs)
        .map(|graph| {
            let (_, value) = Inspect {
                process: Some(ProcessRef::Unqualified("tree".to_string())),
                integrand_name: Some("leptons".to_string()),
                point: vec![],
                momentum_space: true,
                graph_id: Some(graph),
                ..Default::default()
            }
            .run(&mut cli.state)?;
            Ok(value)
        })
        .collect::<Result<Vec<_>>>()?;
    let version = cli.state.model.schema_version();
    clean_test(&root);
    Ok((version, values))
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

    let mut values = Vec::new();
    for (version, model) in [(1, version_1.to_json()?), (2, version_2.to_string())] {
        let name = format!("fermion_order_version_{version}");
        let (schema_version, value) = pair_production(&name, &model, "[{0}]", 1)?;
        assert_eq!(schema_version, version);
        values.extend(value);
    }
    let [expected, found] = values.as_slice() else {
        panic!("two versions were evaluated")
    };
    assert!(expected.norm_squared() > 1.0e-6, "{expected:e}");
    assert!(
        (*found - *expected).norm_squared() < 1.0e-24 * expected.norm_squared(),
        "{found:e} and {expected:e}"
    );
    Ok(())
}

/// Two counterterms that multiply the tree amplitude by the squared charge: one of the electron
/// vertex, and one of the photon line, whose insertion cancels a propagator.
#[test]
fn a_counterterm_gives_the_amplitude_of_the_same_rule_in_version_1() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let sm = Model::standard_model();
    let trees = sm.qed_sector([sm.particle_id("e-")?, sm.particle_id("mu-")?])?;
    let charge = trees
        .parameter("ee")?
        .value
        .expect("the charge has a value")
        .re;
    let mut version_1 = serde_json::to_value(&trees)?;
    let rules = version_1["vertex_rules"].as_array_mut().unwrap();
    let electron = (rules.iter())
        .find(|rule| rule["particles"] == json!(["e+", "e-", "a"]))
        .unwrap();
    let mut vertex = electron.clone();
    vertex["name"] = json!("VERTEX_CT");
    vertex["couplings"] = json!([["GC_VERTEX_CT"]]);
    let photon = json!({
        "name": "PHOTON_CT", "particles": ["a", "a"], "color_structures": ["1"],
        "lorentz_structures": ["VV"], "couplings": [["GC_PHOTON_CT"]]
    });
    rules.extend([vertex, photon]);
    for (list, entry) in [
        (
            "orders",
            json!({"name": "CT", "expansion_order": 99, "hierarchy": 1}),
        ),
        (
            "lorentz_structures",
            json!({"name": "VV", "spins": [3, 3], "structure": "P(-1,1)*P(-1,1)*Metric(1,2)"}),
        ),
        (
            "couplings",
            json!({"name": "GC_VERTEX_CT", "expression": "-1𝑖*ee^3", "orders": [["QED", 3], ["CT", 1]],
                   "value": [0.0, -charge.powi(3)]}),
        ),
        (
            "couplings",
            json!({"name": "GC_PHOTON_CT", "expression": "1𝑖*ee^2", "orders": [["QED", 2], ["CT", 1]],
                   "value": [0.0, charge.powi(2)]}),
        ),
    ] {
        version_1[list].as_array_mut().unwrap().push(entry);
    }
    let mut version_2 = version_1.clone();
    version_2["schema_version"] = json!(2);
    for order in version_2["orders"].as_array_mut().unwrap() {
        if order["name"] == "CT" {
            order["kind"] = json!("loop_counterterm");
        }
    }
    for rule in version_2["vertex_rules"].as_array_mut().unwrap() {
        if rule["particles"] != json!(["a", "a"]) {
            rule["grassmann_order"] = json!([0, 1]);
        }
        if rule["name"].as_str().unwrap().ends_with("_CT") {
            rule["role"] = json!("ct_finite");
            rule["loop_order"] = json!(1);
        }
    }
    let [trees, version_1, version_2] = [
        trees.to_json()?,
        version_1.to_string(),
        version_2.to_string(),
    ];
    let evaluate = |name: &str, model: &str, request: &str, graphs: usize| {
        pair_production(&format!("counterterms_{name}"), model, request, graphs)
    };

    // A request that does not name the order has the tree diagram alone.
    let (_, tree) = evaluate("tree", &trees, "[{0}]", 1)?;
    for (name, request) in [("default", "[{0}]"), ("zero", "CT==0 [{0}]")] {
        assert_eq!(evaluate(name, &version_2, request, 1)?, (2, tree.clone()));
    }
    // The rule with two legs needs no bound on the vertices.
    let (_, expected) = evaluate("version_1", &version_1, "CT==1 [{0}]", 2)?;
    let (_, found) = evaluate("version_2", &version_2, "CT==1 [{0}]", 2)?;
    assert_eq!(found, expected);
    for value in found {
        let product = tree[0] * Complex::new(charge.powi(2), 0.0);
        assert!(
            (value - product).norm_squared() < 1.0e-20 * product.norm_squared(),
            "{value:e} and {product:e}"
        );
    }

    let selected = "[{0}] --allowed-vertex-interactions VERTEX_CT";
    let error = evaluate("refused", &version_2, selected, 1).unwrap_err();
    let error = format!("{error:?}");
    assert!(error.contains("Ask for a power of 'CT'"), "{error}");
    Ok(())
}

/// The process of an imported graph is inferred from its legs and loops, and does not name the
/// order of a counterterm in it. The counterterm here is twice the vertex of the same particles.
#[test]
fn an_imported_forward_graph_keeps_its_counterterm() -> Result<()> {
    let _serial_guard = gammaloop_integration_tests::SERIAL_TEST_LOCK.lock();
    let scalars = gammaloop_integration_tests::workspace_root()
        .join("assets/models/json/scalars/scalars.json");
    let mut version_1: Value = serde_json::from_str(&fs::read_to_string(scalars)?)?;
    let mut rule = (version_1["vertex_rules"].as_array().unwrap().iter())
        .find(|rule| rule["name"] == "V_3_SCALAR_002")
        .unwrap()
        .clone();
    rule["name"] = json!("V_CT");
    rule["couplings"] = json!([["CT_COUPLING"]]);
    for (list, entry) in [
        ("vertex_rules", rule),
        (
            "orders",
            json!({"name": "CT", "expansion_order": 99, "hierarchy": 1}),
        ),
        (
            "couplings",
            json!({"name": "CT_COUPLING", "expression": "-2𝑖*lam", "value": [0.0, -2.0],
                   "orders": [["QCD", 1], ["CT", 1]]}),
        ),
    ] {
        version_1[list].as_array_mut().unwrap().push(entry);
    }
    let mut version_2 = version_1.clone();
    version_2["schema_version"] = json!(2);
    for (list, name, entries) in [
        ("orders", "CT", json!({"kind": "loop_counterterm"})),
        (
            "vertex_rules",
            "V_CT",
            json!({"role": "ct_finite", "loop_order": 1}),
        ),
    ] {
        let entry = (version_2[list].as_array_mut().unwrap().iter_mut())
            .find(|entry| entry["name"] == name)
            .unwrap();
        for (key, value) in entries.as_object().unwrap() {
            entry[key] = value.clone();
        }
    }

    let evaluate = |version: u32, model: &Value, rule: &str| -> Result<Complex<f64>> {
        let name = format!("imported_{rule}_version_{version}");
        let root = get_tests_workspace_path().join(&name);
        clean_test(&root);
        fs::create_dir_all(&root)?;
        let file = root.join("scalars.json");
        fs::write(&file, model.to_string())?;
        let mut cli = get_test_cli(None, root.join("state"), Some(name), true)?;
        let dot = format!(
            r#"digraph bubble {{
                final_state="scalar_0,scalar_0";
                ext0 [style=invis is_cut=0];
                a [int_id="V_3_SCALAR_002"];
                b [int_id="{rule}"];
                ext0 -> a [particle=scalar_2];
                b -> ext0 [particle=scalar_2];
                a -> b [particle=scalar_0];
                a -> b [particle=scalar_0];
            }}"#
        );
        run_commands(
            &mut cli,
            &[
                &format!("import model '{}'", file.display()),
                "set global kv global.generation.evaluator.compile=false global.generation.evaluator.summed=false global.generation.evaluator.iterative_orientation_optimization=false global.generation.uv.subtract_uv=false global.generation.uv.generate_integrated=false global.generation.threshold_subtraction.enable_thresholds=false",
                r#"set default-runtime string '
[general]
evaluator_method = "SingleParametric"
integral_unit = "none"
[subtraction]
disable_threshold_subtraction = true
[sampling]
graphs = "summed"
orientations = "summed"
lmb_multichanneling = false
lmb_channels = "summed"
[kinematics]
e_cm = 2.0
[kinematics.externals]
type = "constant"
[kinematics.externals.data]
momenta = [[2.0,0.0,0.0,0.0]]
helicities = [0]
'"#,
                &format!("import graphs --inline-dot \"\"\"{dot}\"\"\" -p decay -i forward"),
                "generate existing -p decay -i forward",
            ],
        )?;
        assert_eq!(cli.state.model.schema_version(), version);
        let (_, value) = Inspect {
            process: Some(ProcessRef::Unqualified("decay".to_string())),
            integrand_name: Some("forward".to_string()),
            point: vec![0.17, -0.09, 0.13],
            momentum_space: true,
            graph_id: Some(0),
            ..Default::default()
        }
        .run(&mut cli.state)?;
        clean_test(&root);
        Ok(value)
    };
    let tree = evaluate(2, &version_2, "V_3_SCALAR_002")?;
    let expected = evaluate(1, &version_1, "V_CT")?;
    let found = evaluate(2, &version_2, "V_CT")?;
    assert_eq!(found, expected);
    assert!(tree.norm_squared() > 0.0);
    let twice = tree * Complex::new(2.0, 0.0);
    assert!(
        (found - twice).norm_squared() < 1.0e-20 * twice.norm_squared(),
        "{found:e} and {twice:e}"
    );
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
