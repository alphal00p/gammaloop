//! The parts of the packed route that need no engine: its table, the choice of the classes, the settings a record states,
//! the reading of a sealed run and of the tools' documents.

use gammaloop_renorm::packed::source::{ClassEntry, EmptyClass, ExternalSpace};
use gammaloop_renorm::packed::unit::Kind;

use super::*;

const TABLE: &str = r#"
name = "multiplet-packed"
order = 3
max_vertex_loop_order = 0
checkers = ["graph"]
stages = ["1", "2a"]
engine_options = ["--loop-momentum-rule", "on", "--alias-loop-coefficients", "on"]
graphs_per_process = 256
assumed_s_per_graph = 6.0
[per_class.W_W]
graphs_per_process = 1
[record_settings]
couplings = "input_parameters"
depth_margin = "0"
insertion_roles = '["breaking"]'
loop_normalisation = '{"additional_normalization":"-1","loop_ratio":"-1","normalization":"MSbar"}'
max_split_gammas = "1000"
open_slot_threshold = "5"
record_level = "elements"
separate_term_calls_above_bytes = "not set"
symbols = "null"
"#;

fn table(change: &[(&str, &str)]) -> Result<PackedConfig> {
    let mut text = TABLE.to_owned();
    for (from, to) in change {
        assert!(text.contains(from), "{from}");
        text = text.replace(from, to);
    }
    PackedConfig::of(&toml::from_str(&text).unwrap())
}

#[test]
fn the_table_states_what_the_records_are_compared_with() {
    let c = table(&[]).unwrap();
    assert_eq!((c.graphs_per_process_of("W_W"), c.graphs_per_process_of("B_B")), (1, 256));
    assert_eq!(c.seconds_of("W_W"), 6.0);
    // a sample stands for no class
    assert!(table(&[("checkers = [\"graph\"]\n", "sample = \"every tenth graph\"\n")]).is_ok());
    let round: PackedConfig = toml::Value::try_from(&c).unwrap().try_into().unwrap();
    assert_eq!(round, c);
    for (from, to, why) in [
        ("max_vertex_loop_order = 0", "max_vertex_loop_order = 1", "UnknownVertexCut"),
        ("max_vertex_loop_order = 0\n", "", "max_vertex_loop_order"),
        ("\norder = 3\n", "\norder = 1\n", "VertexLoopOrder"),
        ("\"--loop-momentum-rule\", \"on\", ", "", "state --loop-momentum-rule"),
        ("\"--loop-momentum-rule\", \"on\", ", "\"--external-space\", \"four-dimensional\", ", "--external-space"),
        ("\"2a\"", "\"3\"", "stages"),
        ("\"2a\"", "\"1\"", "one twice"),
        ("graphs_per_process = 1\n", "graphs_per_process = 0\n", "at least 1"),
        ("order = 3\n", "order = 3\nclasses = [\"W_W\"]\n", "selection_reason"),
        ("[\"graph\"]", "[\"graph\", \"../x\"]", "letters, digits"),
        ("checkers = [\"graph\"]\n", "", "no class passes without it"),
        // every setting of a record is stated, and no other
        ("depth_margin = \"0\"\n", "", "a record is compared in"),
        ("symbols = \"null\"\n", "symbols = \"null\"\nx = \"0\"\n", "a record is compared in"),
    ] {
        let e = format!("{:#}", table(&[(from, to)]).unwrap_err());
        assert!(e.contains(why), "{from} -> {to}: {e}");
    }
}

/// A model file with an index-model block whose flavour space has the symbolic dimension `N_g`, on FeynKit's example.
fn symbolic_model(path: &Path) {
    let mut d: Value =
        serde_json::from_str(include_str!("../../../../feynkit-model/tests/fixtures/schema_v2_example.json")).unwrap();
    d["extensions"]["hepkit_renorm"] = json!({"index_model": {
        "format": feynkit_renorm::index_model::FORMAT, "conventions": {}, "gradings": [], "tensors": [], "particles": {},
        "rules": {},
        "index_spaces": [{"name": "gen", "dim": "N_g", "dual": "genbar"}, {"name": "genbar", "dim": "N_g", "dual": "gen"}],
        "groups": [{"name": "flavour", "kind": "flavour", "spaces": {"Q": "gen", "Qbar": "genbar"}}],
    }});
    std::fs::write(path, d.to_string()).unwrap();
}

fn row(id: &str, ghost: i32, stage: &str, graphs: Option<BTreeMap<usize, usize>>) -> Plan3Class {
    Plan3Class {
        id: id.into(),
        class_fields: id.split('_').map(str::to_owned).collect(),
        ghost_number: ghost,
        field_kinds: BTreeMap::new(),
        stage: Some(stage.into()),
        legs: Vec::new(),
        graphs,
        basis: None,
        status: None,
        proof: None,
        refusal: None,
        before: None,
    }
}

/// The plan of campaign A for the model `m`, with one counted class.
fn plan(m: &ModelFacts) -> Plan3 {
    Plan3 {
        header: feynkit_renorm::group_plan::plan3::Plan3Header {
            generated_utc: "2026-12-22T00:00:00Z".into(),
            order: 3,
            model_name: "m".into(),
            model_sha256: m.sha256.clone(),
            model_fingerprint: m.fingerprint.clone(),
            index_model_sha256: m.index_model.clone(),
            port_model: "sm_ng".into(),
            tool_commit: "c".into(),
            tool_binary_sha256: "b".into(),
            max_graphs_per_chunk: 256,
            stages: Value::Null,
            class_bases_sha256: None,
            stage_scope: StageScope::Stages12,
            model_admission_sha256: None,
            vertex_cut: VertexCut::LoopOrderZero,
        },
        classes: vec![row("W_W", 0, "1", Some(BTreeMap::from([(3, 40)])))],
    }
}

/// The run without a pre-use record starts only from a plan with the same vertex cut. Neither the plan nor the config turns
/// the cut on alone, a plan of another order or model does not either, and nothing is frozen by a run that is refused. A
/// worker's start is the same call: with the freeze there and the plan replaced it is refused too.
#[test]
fn nothing_is_frozen_without_the_campaign_s_own_plan() {
    let dir = tempfile::tempdir().unwrap();
    let at = |n: &str| dir.path().join(n);
    symbolic_model(&at("model.json"));
    for b in ["engine", "compare"] {
        std::fs::write(at(b), b).unwrap();
        std::fs::write(at(&format!("{b}.commit")), "0123456789abcdef0123456789abcdef01234567\n").unwrap();
    }
    std::fs::write(at("settings.toml"), "").unwrap();
    std::fs::write(at("packed_index.jsonl"), index(&[]).text().unwrap()).unwrap();
    let files = [("engine", "engine"), ("compare_tool", "compare"), ("packed_index", "packed_index.jsonl"), ("plan", "plan.json"),
        ("rules", "model.json"), ("settings", "settings.toml")];
    let inputs: BTreeMap<String, PathBuf> = files.iter().map(|(k, f)| ((*k).to_owned(), at(f))).collect();
    let (sha256, _, index_model, fingerprint) = model_identity(&at("model.json")).unwrap();
    let m = ModelFacts { bytes: std::fs::read(at("model.json")).unwrap(), sha256, index_model, fingerprint };
    let cfg = table(&[]).unwrap();
    let try_run = |name: &str, p: &Plan3| {
        std::fs::write(at("plan.json"), p.to_json().to_string()).unwrap();
        std::fs::create_dir_all(at(name)).unwrap();
        let r = freeze(&at(name), &inputs, &cfg).map(|(f, _)| f);
        (r, frozen_path(&at(name)).exists())
    };
    // the match
    let good = plan(&m);
    let (r, frozen) = try_run("good", &good);
    let f = r.unwrap();
    assert!(frozen && f["max_vertex_loop_order"] == 0 && f["plan_sha256"] == json!(file_sha256(&at("plan.json")).unwrap()));
    assert_eq!((f["record_settings"].clone(), f["regularization_sha256"].as_str().map(str::len)), (json!(cfg.record_settings), Some(64)));
    // a cut must be judged by the same: what a class's values were compared with
    let by = |cfg: PackedConfig| MultipletPacked { cfg }.judged_by(&inputs).unwrap();
    let same = by(cfg.clone());
    assert_eq!((same.len(), same["compare_tool_sha256"].clone()), (5, file_sha256(&at("compare")).unwrap()));
    for change in [("depth_margin = \"0\"", "depth_margin = \"1\""), ("[\"graph\"]", "[\"graph\", \"other\"]")] {
        let other = by(table(&[change]).unwrap());
        assert_eq!(same.iter().filter(|(k, v)| other[*k] != **v).count(), 1, "{change:?}");
    }
    // and by the same plan: no pack names it
    std::fs::write(at("plan.json"), "another").unwrap();
    let other = by(cfg.clone());
    assert_eq!(same.iter().filter(|(k, v)| other[*k] != **v).map(|(k, _)| k.as_str()).collect::<Vec<_>>(), ["plan_sha256"]);
    std::fs::write(at("plan.json"), good.to_json().to_string()).unwrap();
    // a switch beside the five: in the identity of a run over a cut, and nowhere else
    let early = BTreeMap::from([("GAMMALOOP_BMHV_EARLY_TRACES".to_owned(), "0".to_owned())]);
    let with = |other_switches: &BTreeMap<String, String>| PackedConfig { other_switches: other_switches.clone(), ..cfg.clone() };
    let freeze_with = |name: &str, switches: &BTreeMap<String, String>| {
        std::fs::create_dir_all(at(name)).unwrap();
        freeze(&at(name), &inputs, &with(switches)).map(|(f, _)| f).map_err(|e| format!("{e:#}"))
    };
    assert!(freeze_with("whole", &early).unwrap_err().contains("[OtherSwitches]"));
    let whole = std::fs::read(at("packed_index.jsonl")).unwrap();
    let cut = Index { cut_from: Some(["s".into(), "t".into()]), ..index(&[]) };
    std::fs::write(at("packed_index.jsonl"), cut.text().unwrap()).unwrap();
    let g = freeze_with("cut", &early).unwrap();
    let (five, six) = (f[ENGINE_SWITCHES].as_object().unwrap(), g[ENGINE_SWITCHES].as_object().unwrap());
    assert_eq!((five.len(), six.len(), six["GAMMALOOP_BMHV_EARLY_TRACES"].as_str()), (5, 6, Some("0")));
    assert!(five.iter().all(|(k, v)| six[k] == *v));
    // the frozen run does not go on with another value, nor without the switch
    for change in [BTreeMap::new(), BTreeMap::from([("GAMMALOOP_BMHV_EARLY_TRACES".to_owned(), "1".to_owned())])] {
        assert!(freeze_with("cut", &change).unwrap_err().contains("[FrozenIdentifier]"));
    }
    // one of the five cannot be set in this way
    let fast = BTreeMap::from([("GAMMALOOP_FAST_RESTORE".to_owned(), "off".to_owned())]);
    assert!(freeze_with("fast", &fast).unwrap_err().contains("[OtherSwitches]"));
    std::fs::write(at("packed_index.jsonl"), whole).unwrap();
    // every mismatch, on a new run and on the frozen one
    let pin = "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef";
    let change = |f: &dyn Fn(&mut Plan3)| {
        let mut p = good.clone();
        f(&mut p);
        p
    };
    for (i, (p, why)) in [
        (change(&|p| {
            p.header.vertex_cut = VertexCut::Uncut;
            p.classes[0].graphs = Some(BTreeMap::from([(1, 2), (2, 3), (3, 40)]));
        }), "max_vertex_loop_order none (the run's 0)"),
        (change(&|p| {
            p.header.order = 2;
            p.classes[0].graphs = Some(BTreeMap::from([(2, 40)]));
        }), "order 2 (the run's 3)"),
        (change(&|p| p.header.model_sha256 = "another".into()), "model sha256 another"),
        (change(&|p| p.header.index_model_sha256 = "another".into()), "index model another"),
        (change(&|p| p.header.port_model = "sm_one_family".into()), "REFUSED ["),
        (change(&|p| p.header.model_admission_sha256 = Some(pin.into())), "the cut's graphs use no counterterm"),
    ]
    .into_iter()
    .enumerate()
    {
        let (r, frozen) = try_run(&format!("bad{i}"), &p);
        let e = format!("{:#}", r.unwrap_err());
        assert!(e.contains(why) && !frozen, "{why}: {e}");
        assert!(try_run("good", &p).0.is_err(), "{why}, at a worker's start");
    }
    // a config without the cut does not come as far
    assert!(table(&[("max_vertex_loop_order = 0\n", "")]).is_err());
    // a text that is no plan
    std::fs::write(at("plan.json"), "{}").unwrap();
    std::fs::create_dir(at("none")).unwrap();
    assert!(freeze(&at("none"), &inputs, &cfg).is_err() && !frozen_path(&at("none")).exists());
}

#[test]
fn the_classes_that_run_are_the_plans() {
    let cfg = table(&[]).unwrap();
    let i = index(&[("W_W", 0, 40), ("B_gh_B", 1, 9)]);
    let run = choose(&cfg, &i).unwrap().run;
    let m = ModelFacts { bytes: Vec::new(), sha256: "m".into(), index_model: "i".into(), fingerprint: "f".into() };
    let mut p = plan(&m);
    let bad = |p: &Plan3, cfg: &PackedConfig| not_the_plans(cfg, p, &i, &run);
    assert_eq!(bad(&p, &cfg), ["B_gh_B is not in the plan"]);
    // not counted yet: no difference; another count, stage or ghost number is one
    p.classes.push(row("B_gh_B", 1, "2a", None));
    assert!(bad(&p, &cfg).is_empty());
    p.classes[1].graphs = Some(BTreeMap::from([(3, 8)]));
    assert_eq!(bad(&p, &cfg), ["B_gh_B: Some(8) graphs (the seal's 9)"]);
    let cut = Index { cut_from: Some(["s".into(), "t".into()]), ..i.clone() };
    assert!(not_the_plans(&cfg, &p, &cut, &run).is_empty());
    // the routes name every class; the seal of a cut need not hold them all, the plan does
    let mut routes = cfg.clone();
    routes.per_class.insert("G_G".into(), cfg.per_class["W_W"].clone());
    assert!(choose(&routes, &cut).is_ok());
    assert_eq!(not_the_plans(&routes, &p, &cut, &run), ["G_G is not in the plan"]);
    assert!(choose(&routes, &i).unwrap_err().to_string().contains("G_G"));
    p.classes[1] = row("B_gh_B", 0, "1", Some(BTreeMap::from([(3, 9)])));
    assert!(bad(&p, &cfg)[0].contains("ghost number 0"));
}

/// The plan and the seal have the same classes, each with the same number of graphs or without one in both; a class of a
/// stage that does not run is nobody's business.
#[test]
fn the_plan_and_the_seal_are_compared_in_both_directions() {
    let cfg = table(&[]).unwrap();
    let m = ModelFacts { bytes: Vec::new(), sha256: "m".into(), index_model: "i".into(), fingerprint: "f".into() };
    let generated = |id: &str, ghost, stage: &str, n| {
        Plan3Class { status: Some(ClassStatus::Generated), ..row(id, ghost, stage, Some(BTreeMap::from([(3, n)]))) }
    };
    let empty = |id: &str, stage: &str| Plan3Class { status: Some(ClassStatus::ProvedEmpty), ..row(id, 0, stage, None) };
    let mut p = plan(&m);
    p.classes = vec![generated("W_W", 0, "1", 40), generated("B_gh_B", 1, "2a", 9), empty("H_H", "1"), generated("G_G", 0, "2b", 7)];
    let seal = index(&[("W_W", 0, 40), ("B_gh_B", 1, 9), ("H_H", 0, 0), ("G_G", 0, 8)]);
    assert!(rosters_differ(&cfg, &p, &seal).is_empty(), "{:?}", rosters_differ(&cfg, &p, &seal));
    let with = |at: usize, row: Option<Plan3Class>| {
        let mut p = p.clone();
        p.classes.remove(at);
        p.classes.extend(row);
        rosters_differ(&cfg, &p, &seal)
    };
    for (at, row, why) in [
        (0, None, "W_W: in the plan not there, in the seal 40 graphs"),
        (0, Some(generated("W_W", 0, "1", 39)), "W_W: in the plan 39 graphs, in the seal 40 graphs"),
        (0, Some(empty("W_W", "1")), "W_W: in the plan no graph, in the seal 40 graphs"),
        (2, None, "H_H: in the plan not there, in the seal no graph"),
        (2, Some(row("H_H", 0, "1", None)), "H_H: in the plan None with None graphs, in the seal no graph"),
    ] {
        assert_eq!(with(at, row), [why]);
    }
    p.classes.push(generated("Z_Z", 0, "1", 3));
    p.classes.push(Plan3Class { stage: None, ..generated("Y_Y", 0, "1", 3) });
    assert_eq!(rosters_differ(&cfg, &p, &seal), ["Y_Y: in the plan 3 graphs, in the seal not there", "Z_Z: in the plan 3 graphs, in the seal not there"]);
}

/// A sealed graph with a counterterm vertex, or with fewer loops than the order, is refused by name; one of the bare model
/// is not.
#[test]
fn a_graph_with_a_counterterm_vertex_has_no_place_in_the_run() {
    let rule = |name: &str, role: &str, order: u64, operator: &str| {
        json!({"name": name, "role": role, "loop_order": order, "operator": operator, "particles": ["H", "H", "H", "H"]})
    };
    let model = json!({
        "schema_version": 2,
        "particles": [{"name": "H", "antiname": "H", "pdg_code": 25, "ghost_number": 0}],
        "vertex_rules": [rule("S0_4", "tree", 0, "S0"), rule("DeltaS1_4", "ct_singular", 1, "DeltaS1")],
        "extensions": {"hepkit_renorm": {"operators": {"S0": {}, "DeltaS1": {}}}},
    });
    let route = route(Value::Null, &model);
    let p = PackedPayload {
        class: "H_H".into(),
        chunk: 4,
        kind: Kind::Main,
        references: Vec::new(),
        order: 3,
        ghost_number: 0,
        external_space: ExternalSpace::DDimensional,
        stage: "1".into(),
        graphs: 1,
        graphs_per_process: 1,
        graphs_sha256: String::new(),
    };
    // two vertices of the rules a and b with n lines between them, in the generator's form
    let check = |a: &str, b: &str, n: usize| {
        let edges = (1..n).map(|e| e.to_string()).collect::<Vec<_>>().join(",");
        let mut dot = format!(
            "digraph feynkit {{\n  graph [feynkit_name=\"H_H-1\", model_fingerprint=\"f\", symmetry_factor=1, overall_factor=\"1\", \
             numerator=\"1\", numerator_prefactor=\"1\", projector=\"1\", loop_momentum_edges=\"{edges}\", \
             loop_momentum_basis=\"{{\\\"tree_edges\\\":[0],\\\"loop_edges\\\":[{edges}],\\\"external_edges\\\":[],\
             \\\"dependent_externals\\\":[],\\\"edge_signatures\\\":{{}}}}\", half_edge_order=\"[]\", cuts=\"[]\", \
             topology_threshold_candidates=\"[]\"];\n"
        );
        for (v, rule) in [a, b].iter().enumerate() {
            dot += &format!("  v{v} [id={v}, feynkit_name=\"v{v}\", interaction_id=0, interaction=\"{rule}\", numerator=\"1\"];\n");
        }
        for e in 0..n {
            let lmb = if e == 0 { String::new() } else { format!(", lmb_id={}", e - 1) };
            dot += &format!(
                "  v0 -> v1 [id={e}, particle_id=0, pdg=25, particle=\"H\", directed=false, source_slot={e}, target_slot={e}, power=1, \
                 dir=none, external=\"null\", is_dummy=false, numerator=\"1\"{lmb}];\n"
            );
        }
        dot += "}\n";
        route.check_graph(&p, &ChunkGraph { id: "H_H-1".into(), content_sha256: String::new(), dot: dot.into_bytes() }).map_err(|e| e.to_string())
    };
    assert_eq!(check("S0_4", "S0_4", 4), Ok(()));
    for (a, b, n, why) in [("S0_4", "DeltaS1_4", 3, "DeltaS1_4"), ("S0_4", "S0_4", 3, "2 integration loops"), ("S0_4", "other", 4, "rule other")] {
        let e = check(a, b, n).unwrap_err();
        assert!(e.starts_with("REFUSED [ForeignGraph] class H_H chunk 4: ") && e.contains("H_H-1") && e.contains(why), "{e}");
    }
}

#[test]
fn the_values_say_what_was_left_out() {
    let of = |c: PackedConfig| MultipletPacked { cfg: c }.values_of().into_iter().map(|(k, v)| format!("{k}={v}")).collect::<Vec<_>>();
    assert_eq!(of(table(&[]).unwrap()), ["max_vertex_loop_order=0", "order=3"]);
    let sample = table(&[("order = 3\n", "order = 3\nsample = \"one graph in a thousand\"\n")]).unwrap();
    assert_eq!(of(sample), ["max_vertex_loop_order=0", "order=3", "sample=one graph in a thousand"]);
}

/// The class with its ghost number, its graphs and its stage; without a graph: empty in the seal.
fn index(classes: &[(&str, u64, usize)]) -> Index {
    let stage = |class: &str| match class {
        "G_G" => "2b",
        c if c.contains("gh_") => "2a",
        _ => "1",
    };
    let entry = |(class, ghost, graphs): &(&str, u64, usize)| {
        let e = ClassEntry {
            class: (*class).to_owned(),
            stage: stage(class).into(),
            legs: 2,
            ghost_number: *ghost,
            external_space: ExternalSpace::of_ghost_number(*ghost).unwrap(),
            model_sha256: "m".into(),
            graphs: *graphs,
            units: 1,
            chunks_sha256: String::new(),
            manifest_sha256: String::new(),
        };
        ((*class).to_owned(), e)
    };
    let none = |(class, ghost, _): &(&str, u64, usize)| {
        let e = EmptyClass {
            class: (*class).to_owned(),
            stage: stage(class).into(),
            legs: 2,
            ghost_number: *ghost,
            zero_reason: "NO graph".into(),
        };
        ((*class).to_owned(), e)
    };
    Index {
        root: PathBuf::new(),
        seal_sha256: "s".into(),
        chunk_table_sha256: "t".into(),
        cut_from: None,
        classes: classes.iter().filter(|c| c.2 > 0).map(entry).collect(),
        empty: classes.iter().filter(|c| c.2 == 0).map(none).collect(),
        not_indexed: BTreeSet::new(),
        units: BTreeMap::new(),
    }
}

#[test]
fn every_class_of_the_stages_runs_or_is_left_out_by_name() {
    let cfg = table(&[]).unwrap();
    let good = index(&[("W_W", 0, 40), ("B_gh_B", 1, 9), ("G_G", 0, 8), ("H_H", 0, 0)]);
    let c = choose(&cfg, &good).unwrap();
    assert_eq!(c.run.iter().map(|(k, v)| (k.as_str(), v.as_str())).collect::<Vec<_>>(), [("B_gh_B", "2a"), ("W_W", "1")]);
    assert!(c.left_out.is_empty(), "{c:?}");
    let some = table(&[("order = 3\n", "order = 3\nclasses = [\"W_W\"]\nselection_reason = \"a test\"\n")]).unwrap();
    let c = choose(&some, &good).unwrap();
    assert_eq!((c.run.len(), c.left_out["B_gh_B"].as_str()), (1, "not selected"));
    // a class of the table that the seal has not, an index with a class missing, a stage nobody knows, nothing to run
    let e = |cfg: &PackedConfig, i: &Index| format!("{:#}", choose(cfg, i).unwrap_err());
    assert!(e(&cfg, &index(&[("B_gh_B", 1, 9)])).contains("no classes of the seal: [\"W_W\"]"));
    let mut short = good.clone();
    short.not_indexed.insert("Z_Z".into());
    assert!(e(&cfg, &short).contains("1 classes of the seal are not in the index: [\"Z_Z\"]"));
    short.cut_from = Some(["s".into(), "t".into()]);
    assert_eq!(choose(&cfg, &short).unwrap().run.len(), 2);
    let mut other = good.clone();
    other.classes.get_mut("G_G").unwrap().stage = "2x".into();
    assert!(e(&cfg, &other).contains("G_G: stage \"2x\""));
    assert!(e(&cfg, &index(&[("G_G", 0, 8), ("W_W", 0, 0)])).contains("no class to run"));
}

fn record(space: Option<&str>) -> Value {
    let mut r = json!({"id": "g", "status": "ok", "gammaloop_id": "e", "lorentz_scheme": "bmhv_direct",
        "key_form": "bmhv_direct/1", "direct_option": "A", "index_model": {"sha256": "i", "state": "raw"}, "loops": 3,
        "loop_momentum_rule": true, "alias_loop_coefficients": true, "couplings": "input_parameters", "depth_margin": 0,
        "insertion_roles": ["breaking"], "max_split_gammas": 1000, "open_slot_threshold": 5, "record_level": "elements", "symbols": null,
        "loop_normalisation": {"normalization": "MSbar", "loop_ratio": "-1", "additional_normalization": "-1"}, "regularization_sha256": "s"});
    if let Some(s) = space {
        r["external_space"] = json!(s);
    }
    r
}

fn route(frozen: Value, model: &Value) -> MultipletRoute {
    MultipletRoute {
        engine: PathBuf::new(),
        compare_tool: PathBuf::new(),
        model: PathBuf::new(),
        settings: PathBuf::new(),
        options: Vec::new(),
        frozen,
        planned: planned(),
        cut: table(&[]).unwrap().max_vertex_loop_order,
        scheme: Scheme::from_text(&model.to_string()).unwrap(),
    }
}

#[test]
fn an_engine_gets_the_environment_of_the_kit_and_nothing_else() {
    let five = engine_switches_of(|_| None).unwrap();
    let run = route(json!({ENGINE_SWITCHES: five}), &bare_model());
    let own = run.environment().unwrap();
    // the kit of the production run, but for what each process has of its own
    let kit = "GAMMALOOP_BMHV_MEMO_CAP_BYTES=134217728 GAMMALOOP_BMHV_WORD_MEMO=on GAMMALOOP_FAST_RESTORE=on GAMMALOOP_FAST_SCALAR_VACUUM=on \
        GL_NO_HARD_WARNINGS=1 MALLOC_MMAP_THRESHOLD_=33554432 MALLOC_TRIM_THRESHOLD_=68719476736 MIMALLOC_ALLOW_THP=off PATH=/usr/bin:/bin \
        RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1";
    let kit: BTreeMap<String, String> = kit.split_whitespace().map(|v| v.split_once('=').unwrap()).map(|(k, v)| (k.to_owned(), v.to_owned())).collect();
    assert_eq!(own, kit);
    assert_eq!(other_environment(&kit, &own), [""; 0]);
    // a switch more, another value, one that is missing
    let early = "GAMMALOOP_BMHV_EARLY_TRACES";
    let with = |k: &str, v: Option<&str>| {
        let mut env = kit.clone();
        match v {
            Some(v) => env.insert(k.to_owned(), v.to_owned()),
            None => env.remove(k),
        };
        env
    };
    for (env, why) in [
        (with(early, Some("0")), format!("the variable {early} 0 (the run's not set)")),
        (with("GL_NO_HARD_WARNINGS", None), "the variable GL_NO_HARD_WARNINGS not set (the run's 1)".to_owned()),
        (with("RAYON_NUM_THREADS", Some("2")), "the variable RAYON_NUM_THREADS 2 (the run's 1)".to_owned()),
    ] {
        assert_eq!(other_environment(&env, &own), [why]);
    }
    // a run over a cut has its other switches in the frozen identity, and so its engines get them
    let mut six = json!(five);
    six[early] = json!("0");
    let named = MultipletRoute { frozen: json!({ENGINE_SWITCHES: six}), ..run };
    assert_eq!(named.environment().unwrap(), with(early, Some("0")));
}

fn planned() -> Planned {
    Planned {
        order: 3,
        option: DirectOptionLabel::A,
        engine_commit: "e".into(),
        index_model: "i".into(),
        arithmetic: arithmetic_of("[global.generation.uv]\ngenerate_integrated = true\n").unwrap(),
        loop_momentum_rule: true,
        alias_loop_coefficients: true,
        regularization_sha256: "s".into(),
        record_settings: table(&[]).unwrap().record_settings,
    }
}

#[test]
fn a_record_made_with_other_settings_differs_from_the_plan() {
    let planned = planned();
    let begin = b"{\"event\":\"begin\"}\n{\"event\":\"finished\"}\n";
    let (full, four) = (planned.settings(ExternalSpace::DDimensional), planned.settings(ExternalSpace::FourDimensional));
    assert_eq!(settings_stated(&record(None), begin).unwrap(), full);
    assert_eq!(settings_stated(&record(Some("four_dimensional")), begin).unwrap(), four);
    // a run in d dimensions names no space, not even its own
    assert_ne!(settings_stated(&record(Some("d_dimensional")), begin).unwrap(), full);
    // a setting a record does not state at all
    for k in RECORD_SETTINGS.into_iter().filter(|k| *k != "separate_term_calls_above_bytes") {
        let mut r = record(None);
        r.as_object_mut().unwrap().remove(k).unwrap();
        assert_ne!(settings_stated(&r, begin).unwrap(), full, "{k}");
    }
    for (k, v) in [("gammaloop_id", json!("x")), ("direct_option", json!("C")), ("loops", json!(2)),
        ("loop_momentum_rule", json!(false)), ("lorentz_scheme", Value::Null), ("index_model", json!({"sha256": "j", "state": "raw"})),
        ("couplings", json!("as_given")), ("depth_margin", json!(1)), ("insertion_roles", json!([])), ("max_split_gammas", json!(999)),
        ("open_slot_threshold", json!(4)), ("record_level", json!("keys")), ("symbols", json!({})), ("separate_term_calls_above_bytes", json!(0)),
        ("loop_normalisation", json!({"normalization": "MSbar", "loop_ratio": "1", "additional_normalization": "-1"})),
        ("regularization_sha256", json!("t"))] {
        let mut r = record(None);
        r[k] = v;
        assert_ne!(settings_stated(&r, begin).unwrap(), full, "{k}");
    }
    // the exact arithmetic: chosen in the settings, stated in the journal
    let chosen = "[global.generation.uv.vakint]\nordered_weight_arithmetic = \"flint\"\n";
    assert_eq!(arithmetic_of(chosen).unwrap(), "flint");
    let begin = b"{\"event\":\"begin\",\"ordered_weight_arithmetic\":\"flint\"}\n";
    assert_eq!(settings_stated(&record(None), begin).unwrap()["ordered_weight_arithmetic"], "flint");
}

/// The digest every record of the engine on such a model states, from the names the model gives its symbols.
#[test]
fn the_regularization_digest_is_the_engines() {
    let model = |tag: &str| json!({"regularization": {"dimension": "d", "epsilon": "eps", "evanescent_tag": tag, "hat_dimension": "dh"}});
    let of = |m: &Value| regularization_sha256(m).map_err(|e| e.to_string());
    assert_eq!(of(&model("eta")).unwrap(), "5419dc8edbe9e31db2ff3bc935add72c353e98aca359f15a1ebcfc1d7b49000f");
    assert_ne!(of(&model("eta")), of(&model("tag")));
    for bad in [model(""), model("x::eta"), json!({})] {
        assert!(of(&bad).unwrap_err().contains("MissingRegularization"));
    }
}

/// A model without particles, for a route whose graphs are not looked at.
fn bare_model() -> Value {
    json!({"schema_version": 2, "particles": [], "vertex_rules": [], "extensions": {"hepkit_renorm": {"operators": {"S0": {}}}}})
}

#[test]
fn two_records_are_the_same_but_for_the_clock_of_a_reduction() {
    let route = route(Value::Null, &bare_model());
    let line = |r: &Value| format!("{r}\n").into_bytes();
    let of = |clock: Option<f64>, value: &str| {
        let mut r = record(None);
        r["keys"] = json!([{"r": 0, "k": 1, "value": value}]);
        r["exact_reduction"] = json!({"terms": 3});
        if let Some(c) = clock {
            r["exact_reduction"]["seconds"] = json!(c);
        }
        line(&r)
    };
    assert!(route.same_record(&of(Some(1.0), "x"), &of(Some(2.0), "x")).unwrap());
    assert!(!route.same_record(&of(Some(1.0), "x"), &of(Some(1.0), "y")).unwrap());
    assert!(!route.same_record(&of(Some(1.0), "x"), &of(None, "x")).unwrap());
    // the same bytes on both sides, and no record
    let twice = line(&json!({"keys": [{"r": 0, "k": 1, "value": "x"}, {"r": 0, "k": 1, "value": "x"}]}));
    assert!(route.same_record(&twice, &twice).unwrap_err().to_string().contains("[NotAWholeRecord] a pack: EntryTwice"));
}

#[test]
fn a_sealed_run_is_one_graph_with_its_reason() {
    let journal = |id: &str, status: &str| {
        format!(
            "{}\n{}\n{}\n",
            json!({"event": "begin"}),
            json!({"event": "done", "id": id, "status": status, "seconds": 2.5}),
            json!({"event": "finished"})
        )
    };
    let ok = record(None);
    assert_eq!(finished_state("g", journal("g", "ok").as_bytes(), &ok).unwrap(), (GraphState::Ok, String::new(), 2.5));
    let mut r = record(None);
    r["status"] = json!("refused");
    r["error"] = json!("open line");
    assert_eq!(finished_state("g", journal("g", "refused").as_bytes(), &r).unwrap(), (GraphState::Refused, "open line".into(), 2.5));
    assert!(finished_state("h", journal("g", "ok").as_bytes(), &ok).is_err());
    assert!(finished_state("g", journal("g", "refused").as_bytes(), &ok).is_err());
    assert!(record_in("g", b"{}\n{}\n").is_err() && record_in("g", b"{}").is_err() && record_in("g", b"{}\n").is_ok());
    let stopped = |reason: &str| format!("{}\n{}\n", json!({"event": "begin"}), json!({"event": "stopped", "reason": reason}));
    assert!(timed_out(stopped("wall limit").as_bytes()) && !timed_out(stopped("error").as_bytes()));
    assert!(!timed_out(b"") && !timed_out(b"{\"event\":\"stop"));
}

/// A run that ended at a graph without a value is sealed as that by its last line. The engine killed before that line,
/// half of the line, one that binds other bytes, one of another graph or status, and the line of the wall limit seal
/// nothing.
#[test]
fn a_run_that_stopped_at_a_graph_without_a_value_is_sealed_as_that() {
    use feynkit_renorm::direct_completion::{DIRECT_SCHEME, LORENTZ_SCHEME};
    let dir = tempfile::tempdir().unwrap();
    let route = route(Value::Null, &bare_model());
    let run = Run { graph: 0, id: "g".into(), dot: PathBuf::new(), dir: dir.path().to_owned(), attempt: 1, wall_s: 1.0 };
    let records = |status: &str| {
        format!("{}\n", json!({"id": "g", "status": status, "refusal": "OpenLine", "error": "an open line"}))
    };
    let begun = |status: &str| {
        let begin = json!({"event": "begin", LORENTZ_SCHEME: DIRECT_SCHEME});
        format!("{begin}\n{}\n", json!({"event": "done", "id": "g", "status": status, "seconds": 2.5}))
    };
    let line = |id: &str, status: &str, of: &str| {
        let line = json!({"event": "stopped", "reason": status, "void": true, "id": id, "status": status, "records_sha256": sha256_hex(of.as_bytes()), "records_bytes": of.len()});
        format!("{line}\n")
    };
    let seal = |status: &str, end: &str| {
        std::fs::write(run.records(), records(status)).unwrap();
        std::fs::write(run.journal(), begun(status) + end).unwrap();
        route.seal(&run).unwrap()
    };
    let why = "[OpenLine] an open line".to_owned();
    for (status, state) in [("refused", GraphState::Refused), ("failed", GraphState::Failed)] {
        let own = line("g", status, &records(status));
        assert_eq!(seal(status, &own), Seal::Sealed { state, detail: why.clone(), seconds: 2.5 });
        let other = if status == "refused" { "failed" } else { "refused" };
        for (what, end) in [
            ("killed", String::new()),
            ("cut", own[..own.len() / 2].to_owned()),
            ("without its end", own[..own.len() - 1].to_owned()),
            ("other bytes", line("g", status, "other bytes")),
            ("another graph", line("h", status, &records(status))),
            ("another status", line("g", other, &records(status))),
            ("not void", own.replace("\"void\":true", "\"void\":false")),
        ] {
            assert_eq!(seal(status, &end), Seal::Open { timed_out: false }, "{status}, {what}");
        }
        let limit = format!("{}\n", json!({"event": "stopped", "reason": "wall limit", "id": "g", "void": true}));
        assert_eq!(seal(status, &limit), Seal::Open { timed_out: true });
    }
    // a record with a value is sealed by the line of a finished run alone
    assert_eq!(seal("ok", &line("g", "ok", &records("ok"))), Seal::Open { timed_out: false });
}

#[test]
fn receipts_stand_only_with_the_bytes_their_journal_states() {
    let file = b"{\"event\":\"open\"}\n{\"event\":\"end\",\"calls\":1}\n";
    let n = 17;
    assert_eq!(file[n - 1], b'\n');
    let journal = |n: usize, sha: &str| {
        format!("{{\"event\":\"started\"}}\n{{\"event\":\"finished\",\"receipts_bytes_before_end\":{n},\"receipts_sha256_before_end\":\"{sha}\"}}\n")
    };
    let good = journal(n, &sha256_hex(&file[..n]));
    let plain: &[u8] = b"{\"event\":\"finished\"}\n";
    receipts_as_sealed("g", good.as_bytes(), Some(file)).unwrap();
    receipts_as_sealed("g", plain, None).unwrap();
    let longer = [&file[..], b"{\"event\":\"open\"}\n"].concat();
    for (journal, receipts) in [
        (good.as_bytes(), None),
        (plain, Some(&file[..])),
        (good.as_bytes(), Some(&file[..n])),
        (good.as_bytes(), Some(&file[..n - 3])),
        (good.as_bytes(), Some(&longer[..])),
        (journal(n, &sha256_hex(b"other")).as_bytes(), Some(&file[..])),
        (journal(n - 1, &sha256_hex(&file[..n - 1])).as_bytes(), Some(&file[..n])),
    ] {
        let e = receipts_as_sealed("g", journal, receipts).unwrap_err().to_string();
        assert!(e.contains("ReceiptsNotSealed"), "{e}");
    }
}

#[test]
fn a_comparison_is_read_strictly() {
    let of = |v: Value| compared_of(&v).unwrap();
    assert_eq!(of(json!({"id": "a", "result": "equal_bytes"})), Compared::Equal);
    let other = json!({"id": "a", "result": "equal_values_other_account", "account": ["keys", "elements[0].dod"]});
    // between two runs of one build that is no equal pair
    let other = of(other);
    assert_eq!(other, Compared::OtherAccount { detail: "2 account: keys; elements[0].dod".into() });
    assert!(!other.is_equal() && other.told().contains("elements[0].dod"));
    assert!(matches!(of(json!({"id": "a", "result": "equal_by_value", "by_value": [{"rule": "x"}]})), Compared::EqualByValue { .. }));
    assert!(matches!(of(json!({"id": "a", "result": "undecided", "undecided": ["x"]})), Compared::Undecided { .. }));
    assert!(matches!(of(json!({"id": "a", "result": "different", "differences": ["x"]})), Compared::Different { detail } if detail.contains('x')));
    assert!(compared_of(&json!({"id": "a", "result": "unpaired"})).is_err());
}
