//! The class verdict of a campaign of packs as the join and the closing read it (`feynkit_renorm::class_verdict`,
//! `campaign_join::packs`), on made-up files: good ones are taken, and one planted difference per kind is refused by name.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use feynkit_model::Model;
use feynkit_renorm::campaign_join::packs::{self, Packs, RANK_TABLE_NAMED};
use feynkit_renorm::campaign_join::{NOT_AN_INPUT, SETTINGS, bind::JOIN_INPUT_NOT_BOUND};
use feynkit_renorm::class_verdict::{
    CLASS_VERDICT_CHAIN, CLASS_VERDICT_MALFORMED, CLASS_VERDICT_NOT_PASSED, CLEAN_GRAPHS_NOT_ALL, CLEAN_GRAPHS_NOT_STATED, ClassVerdict,
    Gate, List,
};
use feynkit_renorm::group_graphs::{GroupRequest, Legs, Scheme, for_each_graph_cut};
use feynkit_renorm::group_plan::StageScope;
use feynkit_renorm::group_plan::plan3::{Plan3, Plan3Class, Plan3Header};
use feynkit_renorm::group_plan::vertex_cut::VertexCut;
use feynkit_renorm::mu_ladder::binding::{BindingInput, BindingKind, VerifiedBinding};
use serde_json::{Value, json};

#[expect(dead_code, reason = "the tests of the closing use more of it")]
mod class_verdict_support;
mod sealed_support;
use class_verdict_support::{Class, World, record, second_form, sha, write};

const ORDER: u32 = 2;
const SETTINGS_TEXT: &str = "direct_option = \"A\"\n";
const CLASS_BASES: &str = "the class bases";

/// The plan of the campaign: its classes with their numbers of graphs, and nothing decided about them.
fn plan(model: &str, classes: &[(&str, usize)]) -> String {
    let header = Plan3Header {
        generated_utc: "2026-12-23T00:00:00Z".into(),
        order: ORDER as usize,
        model_name: "m".into(),
        model_sha256: sha(model.as_bytes()),
        model_fingerprint: "fp".into(),
        index_model_sha256: "im".into(),
        port_model: "sm_ng".into(),
        tool_commit: "c".into(),
        tool_binary_sha256: "b".into(),
        max_graphs_per_chunk: 256,
        stages: json!(null),
        class_bases_sha256: Some(sha(CLASS_BASES.as_bytes())),
        stage_scope: StageScope::Stages12,
        model_admission_sha256: None,
        vertex_cut: VertexCut::LoopOrderZero,
    };
    let class = |(id, graphs): &(&str, usize)| Plan3Class {
        id: (*id).into(),
        class_fields: id.split('_').map(str::to_owned).collect(),
        ghost_number: 0,
        field_kinds: BTreeMap::new(),
        stage: Some("1".into()),
        legs: Vec::new(),
        graphs: Some(BTreeMap::from([(ORDER as usize, *graphs)])),
        basis: None,
        status: None,
        proof: None,
        refusal: None,
        before: None,
    };
    Plan3 { header, classes: classes.iter().map(class).collect() }.to_json().to_string()
}

struct Made {
    dir: PathBuf,
    model: String,
    classes: Vec<Class>,
    seal: String,
    chunks: String,
    plan: String,
}

/// The quark and the gluon at two loops, as sealed files of two chunks each, and a class without a graph. The gluon stands
/// for a class of ghost number one. `test`: the name of its folder.
fn made(test: &str) -> Made {
    let mut d: Value = serde_json::from_str(include_str!("../../feynkit-model/tests/fixtures/schema_v2_example.json")).unwrap();
    for r in d["vertex_rules"].as_array_mut().unwrap() {
        for (key, value) in [("role", json!("tree")), ("loop_order", json!(0))] {
            if r.get(key).is_none_or(Value::is_null) {
                r[key] = value;
            }
        }
    }
    d["extensions"]["hepkit_renorm"] = json!({
        "operators": {"S0": {}, "Delta_1": {}, "dS1_GG": {}, "Q_L_G": {}},
        "reverse_map": {"particles": {
            "G": {"field": "G"}, "Q": {"field": "Q"}, "Q~": {"field": "Qbar"}, "ghG": {"field": "ghG"},
            "ghG~": {"field": "ghGbar"}, "rhoG": {"field": "rhoG"}, "RQ": {"field": "RQ"}, "RQ~": {"field": "RQbar"}
        }}
    });
    let model = d.to_string();
    let (m, scheme) = (Arc::new(Model::from_json(&model).unwrap()), Scheme::from_text(&model).unwrap());
    let files = |fields: [&str; 2]| {
        let request = GroupRequest {
            order: ORDER as usize,
            legs: Legs::Fields(fields.map(str::to_owned).to_vec()),
            empty_reason: None,
            one_particle_irreducible: true,
        };
        let mut out: Vec<sealed_support::File> = Vec::new();
        for_each_graph_cut(&m, &scheme, &request, VertexCut::LoopOrderZero, &mut |g| {
            out.push((g.id, g.dot));
            Ok(())
        })
        .unwrap();
        out
    };
    let (quark, gluon) = (files(["Q", "Qbar"]), files(["G", "G"]));
    let ids = |of: &[sealed_support::File]| of.iter().map(|(id, _)| id.clone()).collect::<Vec<_>>();
    let (q, g) = (ids(&quark), ids(&gluon));
    let two = |mut of: Vec<sealed_support::File>| {
        let rest = of.split_off(1);
        vec![of, rest]
    };
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("class_verdict").join(test);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let counts = [("G_G", g.len()), ("H_H", 0), ("Q_Qbar", q.len())];
    let sealed = [("G_G", "1", 1, two(gluon)), ("H_H", "1", 0, Vec::new()), ("Q_Qbar", "1", 0, two(quark))];
    let (seal, chunks) = sealed_support::seal_files(&dir, &sha(model.as_bytes()), &sealed);
    let classes = vec![
        Class { id: "G_G", ghost: 1, clean: g, ..Class::default() },
        Class { id: "H_H", ..Class::default() },
        Class { id: "Q_Qbar", clean: q[2..].to_vec(), own_constant: q[..1].to_vec(), in_elements: q[1..2].to_vec(), ..Class::default() },
    ];
    Made { dir, plan: plan(&model, &counts), model, classes, seal, chunks }
}

impl Made {
    fn write(&self, change: &dyn Fn(&str, &mut Value)) -> Vec<u8> {
        let w = World { dir: &self.dir, order: ORDER, classes: &self.classes, model: &self.model, settings: SETTINGS_TEXT, seal: &self.seal, chunk_table: &self.chunks, plan: &self.plan };
        write(&w, change)
    }

    fn bind(&self, verdict: &[u8], change: impl Fn(&mut packs::Files)) -> Result<Packs, String> {
        let tree = self.dir.join("tree");
        let mut files = packs::Files {
            class_verdict: verdict,
            model: self.model.as_bytes(),
            settings: SETTINGS_TEXT.as_bytes(),
            class_bases: CLASS_BASES.as_bytes(),
            sealed_graphs: &tree,
            rank_table: None,
        };
        change(&mut files);
        packs::bind(&files)
    }
}

/// The change of one document at one place.
fn at<'a>(doc: &'a str, pointer: &'a str, value: Value) -> impl Fn(&str, &mut Value) + 'a {
    move |name, d| {
        if name == doc {
            let (object, key) = pointer.rsplit_once('/').unwrap();
            d.pointer_mut(object).unwrap()[key] = value.clone();
        }
    }
}

fn gate(verdict: &[u8]) -> Result<Gate, (&'static str, String)> {
    let v = ClassVerdict::admit(verdict)?;
    Gate::read(&v, &List::read(&v)?)
}

#[test]
fn a_verdict_by_which_every_class_passed_divides_the_graphs() {
    let m = made("a_verdict_by_which_every_class_passed_divides_the_graphs");
    let bytes = m.write(&|_, _| {});
    let v = ClassVerdict::admit(&bytes).unwrap();
    assert_eq!((v.stage_scope(), v.contraction_tool_sha256()), (StageScope::Stages12, &*"c".repeat(64)));
    let g = gate(&bytes).unwrap();
    let of = &g.graphs["Q_Qbar"];
    let one = |graph: &String| BTreeMap::from([(graph.clone(), 1)]);
    assert_eq!((of.clean, &of.own_constant, &of.element_zero), (2, &one(&m.classes[2].own_constant[0]), &one(&m.classes[2].in_elements[0])));
    assert!(of.element_not_zero.is_empty());
    assert_eq!(g.graphs.keys().collect::<Vec<_>>(), ["G_G", "Q_Qbar"]);
    // the report names the graphs of line 5 by class
    let named = &g.report()["retained_in_elements_only (line 5)"];
    assert_eq!(*named, json!({"Q_Qbar": m.classes[2].in_elements}));
}

/// A graph whose groups are zero only with momentum conservation is one that the class verdict names, with as many
/// groups as it has, and no name stands for two graphs.
#[test]
fn graphs_that_pass_by_momentum_conservation_are_kept_apart() {
    let mut m = made("graphs_that_pass_by_momentum_conservation_are_kept_apart");
    let moved = m.classes[2].clean.remove(0);
    m.classes[2].by_conservation.push(moved.clone());
    let zero = m.classes[2].in_elements[0].clone();
    let bytes = m.write(&|_, _| {});
    let g = gate(&bytes).unwrap();
    assert_eq!((g.graphs["Q_Qbar"].clean, &g.graphs["Q_Qbar"].element_not_zero), (1, &BTreeMap::from([(moved.clone(), 1)])));
    assert_eq!(g.report()["retained_in_elements_only (line 5)"], json!({"Q_Qbar": [&zero, &moved]}));
    assert_eq!(g.report()["of these by momentum conservation"], json!({"Q_Qbar": [&moved]}));
    m.bind(&bytes, |_| {}).unwrap();

    // each is written directly before it is read: all of them are the same files
    let table = |from: &'static str, to: &'static str| -> Box<dyn Fn(&str, &mut Value)> {
        Box::new(move |name, d| {
            if name == "held_graphs.tsv" {
                let text = d.as_str().unwrap().to_owned();
                assert!(text.contains(from));
                *d = json!(text.replace(from, to));
            }
        })
    };
    let retained = |elements: usize, by_conservation: &[&String]| -> Box<dyn Fn(&str, &mut Value)> {
        Box::new(at("verdict", "/classes/Q_Qbar/retained", json!({"held": 1, "elements": elements, "by_conservation": by_conservation})))
    };
    for (what, change, name) in [
        // the gate calls the groups zero by their terms alone, or the other graph's not zero
        ("the first", table("element_not_zero", "element_zero"), CLEAN_GRAPHS_NOT_ALL),
        ("the second", table("element_zero", "element_not_zero"), CLEAN_GRAPHS_NOT_ALL),
        // the class verdict names the other graph, or one graph for both
        ("the other", retained(1, &[&zero]), CLEAN_GRAPHS_NOT_ALL),
        ("twice", retained(0, &[&moved, &moved]), CLEAN_GRAPHS_NOT_ALL),
        // a graph with retained groups has one at least
        ("no group", table("element_not_zero\t1", "element_not_zero\t0"), CLASS_VERDICT_CHAIN),
        ("no number", table("element_not_zero\t1", "element_not_zero\tone"), CLASS_VERDICT_CHAIN),
    ] {
        let e = gate(&m.write(&*change)).unwrap_err();
        assert_eq!(e.0, name, "{what}: {}", e.1);
    }
}

/// The gate behind the class verdict passed the classes, on this campaign.
#[test]
fn a_gate_on_trial_or_of_another_campaign_is_refused() {
    let m = made("a_gate_on_trial_or_of_another_campaign_is_refused");
    let other = json!("0".repeat(64));
    let plants: [(&str, &str, Value, &str); 9] = [
        ("gate", "/trial", json!("a trial"), CLASS_VERDICT_NOT_PASSED),
        ("gate", "/not_passed", json!({"Q_Qbar": 1}), CLASS_VERDICT_NOT_PASSED),
        ("gate", "/runs", json!([]), CLASS_VERDICT_CHAIN),
        ("gate", "/runs/0/seal_sha256", other.clone(), CLASS_VERDICT_CHAIN),
        ("gate", "/runs/0/chunk_table_sha256", other.clone(), CLASS_VERDICT_CHAIN),
        ("gate", "/runs/0/inputs/rules", other.clone(), CLASS_VERDICT_CHAIN),
        ("gate", "/runs/0/inputs/plan", other, CLASS_VERDICT_CHAIN),
        ("verdict", "/scope/max_vertex_loop_order", json!(1), CLASS_VERDICT_MALFORMED),
        ("verdict", "/scope/engine_commit", json!("a"), CLASS_VERDICT_MALFORMED),
    ];
    for (doc, pointer, value, name) in plants {
        let e = gate(&m.write(&at(doc, pointer, value))).unwrap_err();
        assert_eq!(e.0, name, "{doc}{pointer}: {}", e.1);
    }
    // a class of another campaign did not pass; a run on a part of the campaign says what it was cut from
    gate(&m.write(&at("gate", "/not_passed", json!({"W_W": 2})))).unwrap();
    let part = |whole: [String; 2]| {
        m.write(&|name, d| {
            if name == "gate" {
                let run = &mut d["runs"][0];
                (run["cut_from"], run["seal_sha256"], run["chunk_table_sha256"]) = (json!(whole), json!("1".repeat(64)), json!("2".repeat(64)));
            }
        })
    };
    gate(&part([sha(m.seal.as_bytes()), sha(m.chunks.as_bytes())])).unwrap();
    assert_eq!(gate(&part([sha(m.chunks.as_bytes()), sha(m.seal.as_bytes())])).unwrap_err().0, CLASS_VERDICT_CHAIN);
}

#[test]
fn a_verdict_that_does_not_let_every_class_pass_is_refused() {
    let m = made("a_verdict_that_does_not_let_every_class_pass_is_refused");
    let plants: [(&str, Value, &str); 16] = [
        ("/classes/Q_Qbar/state", json!("waiting"), CLASS_VERDICT_NOT_PASSED),
        ("/classes/H_H/state", json!("refused"), CLASS_VERDICT_NOT_PASSED),
        ("/classes/Q_Qbar/lines/6", json!([{"why": "Interim"}]), CLASS_VERDICT_NOT_PASSED),
        ("/interim", json!(["Q_Qbar"]), CLASS_VERDICT_NOT_PASSED),
        ("/trial", json!("a trial"), CLASS_VERDICT_NOT_PASSED),
        // the second form without its member, the first one with it, and a form that nobody knows
        ("/schema", json!("gamma5.class-verdict/2"), CLASS_VERDICT_MALFORMED),
        ("/classes/Q_Qbar/equal_after_identities", json!(0), CLASS_VERDICT_MALFORMED),
        ("/classes/H_H/equal_after_identities", json!(null), CLASS_VERDICT_MALFORMED),
        ("/schema", json!("gamma5.class-verdict/3"), CLASS_VERDICT_MALFORMED),
        ("/more", json!(1), CLASS_VERDICT_MALFORMED),
        ("/counts/passed", json!(2), CLASS_VERDICT_MALFORMED),
        ("/scope/stages", json!(["1", "2a"]), CLASS_VERDICT_MALFORMED),
        ("/scope/plan_sha256", json!("abc"), CLASS_VERDICT_MALFORMED),
        ("/classes/Q_Qbar/class_record", json!(null), CLASS_VERDICT_MALFORMED),
        ("/classes/Q_Qbar/lines", json!({"9": [], "plan": []}), CLASS_VERDICT_MALFORMED),
        ("/programs", json!({}), CLASS_VERDICT_MALFORMED),
    ];
    for (pointer, value, name) in plants {
        let e = ClassVerdict::admit(&m.write(&at("verdict", pointer, value))).unwrap_err();
        assert_eq!(e.0, name, "{pointer}: {}", e.1);
    }
}

/// The second form of the verdict states for every class with graphs what agrees only after identities.
#[test]
fn the_second_form_states_what_agrees_only_after_identities() {
    let m = made("the_second_form_states_what_agrees_only_after_identities");
    let second = |change: &dyn Fn(&mut Value)| {
        m.write(&|name, d| {
            if name == "verdict" {
                second_form(d, "Q_Qbar", 3);
                change(d);
            }
        })
    };
    let of = |bytes: &[u8]| ClassVerdict::admit(bytes).map(|v| json!(v.document().equal_after_identities()));
    assert_eq!(of(&m.write(&|_, _| {})).unwrap(), json!({"G_G": 0, "Q_Qbar": 0}));
    let good = second(&|_| {});
    assert_eq!(of(&good).unwrap(), json!({"G_G": 0, "Q_Qbar": 3}));
    gate(&good).unwrap();
    let input = BindingInput { bytes: &good, pin: &sha(&good) };
    let b = VerifiedBinding::admit_typed_cut(&input, ORDER, VertexCut::LoopOrderZero).unwrap();
    assert_eq!(b.kind(), BindingKind::ClassVerdict);
    // the report of the binding names the form, by which a 0 that nobody counted is told from a counted one
    assert_eq!(b.report()["schema"], "gamma5.class-verdict/2");
    let first = m.write(&|_, _| {});
    let input = BindingInput { bytes: &first, pin: &sha(&first) };
    let b = VerifiedBinding::admit_typed_cut(&input, ORDER, VertexCut::LoopOrderZero).unwrap();
    assert_eq!(b.report()["schema"], "gamma5.class-verdict/1");

    let plants: [(&str, Option<Value>); 7] = [
        ("Q_Qbar", None),
        ("H_H", None),
        ("Q_Qbar", Some(json!(null))),
        ("H_H", Some(json!(0))),
        ("Q_Qbar", Some(json!("3"))),
        ("Q_Qbar", Some(json!(-1))),
        ("Q_Qbar", Some(json!(0.5))),
    ];
    for (class, value) in plants {
        let bytes = second(&|d| {
            let c = d["classes"][class].as_object_mut().unwrap();
            c.remove("equal_after_identities").unwrap();
            if let Some(v) = &value {
                c.insert("equal_after_identities".into(), v.clone());
            }
        });
        assert_eq!(of(&bytes).unwrap_err().0, CLASS_VERDICT_MALFORMED, "{class}: {value:?}");
    }
}

#[test]
fn numbers_that_do_not_add_up_are_refused() {
    let m = made("numbers_that_do_not_add_up_are_refused");
    let plants: [(&str, &str, Value, &str); 9] = [
        // the two numbers of the rule: one clean graph less, and one more
        ("gate", "/clean/Q_Qbar", json!(1), CLEAN_GRAPHS_NOT_ALL),
        ("gate", "/clean/Q_Qbar", json!(3), CLEAN_GRAPHS_NOT_ALL),
        ("gate", "/clean", json!({"G_G": 1}), CLEAN_GRAPHS_NOT_STATED),
        ("gate", "/clean", json!(null), CLEAN_GRAPHS_NOT_STATED),
        // the class verdict lets another number pass by line 5, or names a graph by it that the gate did not hold
        ("verdict", "/classes/Q_Qbar/retained/elements", json!(0), CLEAN_GRAPHS_NOT_ALL),
        ("verdict", "/classes/Q_Qbar/retained", json!({"held": 1, "elements": 0, "by_conservation": ["Q_Qbar-0"]}), CLEAN_GRAPHS_NOT_ALL),
        ("gate", "/schema", json!("gammaloop-renorm.gate/6"), CLASS_VERDICT_CHAIN),
        ("gate", "/files/held_graphs.tsv", json!("0".repeat(64)), CLASS_VERDICT_CHAIN),
        ("list", "/classes/Q_Qbar/class_record/sha256", json!("0".repeat(64)), CLASS_VERDICT_CHAIN),
    ];
    for (doc, pointer, value, name) in plants {
        let e = gate(&m.write(&at(doc, pointer, value))).unwrap_err();
        assert_eq!(e.0, name, "{doc}{pointer}: {}", e.1);
    }
    // a graph that the gate holds twice, and one of a class without graphs
    for more in ["Q_Qbar\telement_zero\t1\trun\t{own}\tx\n", "H_H\telement_zero\t1\trun\tH_H-0\tx\n", "Q_Qbar\tother\t1\trun\tQ_Qbar-1\tx\n"] {
        let more = more.replace("{own}", &m.classes[2].own_constant[0]);
        let e = gate(&m.write(&|name, d| {
            if name == "held_graphs.tsv" {
                *d = json!(format!("{}{more}", d.as_str().unwrap()));
            }
        }));
        assert_eq!(e.unwrap_err().0, CLASS_VERDICT_CHAIN, "{more}");
    }
}

#[test]
fn a_campaign_of_packs_is_bound_to_its_class_verdict() {
    let m = made("a_campaign_of_packs_is_bound_to_its_class_verdict");
    let verdict = m.write(&|_, _| {});
    let p = m.bind(&verdict, |f| f.rank_table = Some("7777")).unwrap();
    assert_eq!(p.bound.run.settings.keys().map(String::as_str).collect::<BTreeSet<_>>(), BTreeSet::from(SETTINGS));
    assert_eq!((&p.bound.run.settings["external_space"], &p.bound.run.settings["settings_sha256"]), (&json!("four_dimensional"), &json!(sha(SETTINGS_TEXT.as_bytes()))));
    assert_eq!(p.bound.run.engine.contraction_tool_commit, "c".repeat(40));
    assert_eq!((p.bound.sha256["rank_table"].as_str(), &p.bound.sha256["graphs"]), (NOT_AN_INPUT, &sha(m.chunks.as_bytes())));
    let quark = &p.classes["Q_Qbar"];
    assert_eq!(quark.graphs, m.classes[2].graphs().into_iter().collect::<BTreeSet<String>>());
    assert!(quark.rules.contains("V_QQG") && p.classes.len() == 2, "{:?}", quark.rules);
    let one = BTreeSet::from([m.classes[2].clean[0].clone()]);
    let of = p.records("Q_Qbar", &one).unwrap();
    assert_eq!(of.into_iter().collect::<Vec<_>>(), [(m.classes[2].clean[0].clone(), record(&m.classes[2].clean[0]))]);
}

fn refused(r: Result<Packs, String>, name: &str, about: &str) {
    let e = r.expect_err("must be refused");
    assert!(e.starts_with(name) && e.contains(about), "{name}, {about}: {e}");
}

#[test]
fn files_of_another_campaign_are_refused() {
    let m = made("files_of_another_campaign_are_refused");
    let good = m.write(&|_, _| {});
    refused(m.bind(&good, |f| f.model = b"another"), JOIN_INPUT_NOT_BOUND, "given as model");
    refused(m.bind(&good, |f| f.settings = b"another"), JOIN_INPUT_NOT_BOUND, "given as settings");
    refused(m.bind(&good, |f| f.class_bases = b"another"), JOIN_INPUT_NOT_BOUND, "given as class_bases");
    refused(m.bind(&good, |f| f.sealed_graphs = Path::new("/nonexistent")), JOIN_INPUT_NOT_BOUND, "archive");
    let plants: [(&str, &str, Value, &str); 7] = [
        // the record of one class was made by another contraction program
        ("record Q_Qbar", "/header/contraction_tool_commit", json!("d".repeat(40)), "contraction_tool_commit"),
        ("record Q_Qbar", "/header/row_form", json!("another"), "row_form"),
        ("record G_G", "/header/external_space", json!(null), "external_space"),
        ("record Q_Qbar", "/header/class", json!("G_G"), "the class record of Q_Qbar is of G_G"),
        ("verdict", "/classes/Q_Qbar/state", json!("waiting"), CLASS_VERDICT_NOT_PASSED),
        ("verdict", "/classes/Q_Qbar/class_record/sha256", json!("0".repeat(64)), CLASS_VERDICT_CHAIN),
        ("gate", "/clean/Q_Qbar", json!(1), CLEAN_GRAPHS_NOT_ALL),
    ];
    for (doc, pointer, value, about) in plants {
        refused(m.bind(&m.write(&at(doc, pointer, value)), |_| {}), JOIN_INPUT_NOT_BOUND, about);
    }
    // a graph more in the record than in the sealed files, and one less
    let more = |name: &str, d: &mut Value| {
        if name == "record Q_Qbar" {
            d["graphs"].as_array_mut().unwrap().push(json!({"id": "Q_Qbar-0123456789abcdef"}));
        }
    };
    refused(m.bind(&m.write(&more), |_| {}), JOIN_INPUT_NOT_BOUND, "Q_Qbar-0123456789abcdef");
    let less = |name: &str, d: &mut Value| {
        if name == "record Q_Qbar" {
            d["graphs"].as_array_mut().unwrap().pop();
        }
    };
    refused(m.bind(&m.write(&less), |_| {}), JOIN_INPUT_NOT_BOUND, "on one side only");
    // the list of records is not the one of the class record
    let p = m.bind(&m.write(&at("record Q_Qbar", "/header/campaign/records_sha256", json!("0".repeat(64)))), |_| {}).unwrap();
    assert!(p.records("Q_Qbar", &BTreeSet::new()).unwrap_err().contains("over all records"));
}

/// The classes and their graphs are those of the seal and of the plan, both on the model of the campaign, and every
/// class record is a sum of this campaign.
#[test]
fn a_campaign_whose_parts_are_of_different_campaigns_is_refused() {
    let mut m = made("a_campaign_whose_parts_are_of_different_campaigns_is_refused");
    let not_the_same = "not the same classes with the same graphs";
    let left_out = |name: &str, d: &mut Value| {
        if name == "verdict" {
            d["classes"].as_object_mut().unwrap().remove("H_H").unwrap();
            d["counts"]["passed"] = json!(2);
        }
    };
    refused(m.bind(&m.write(&left_out), |_| {}), JOIN_INPUT_NOT_BOUND, not_the_same);
    let n = m.classes[0].graphs().len();
    let more = |name: &str, d: &mut Value| match name {
        "verdict" => d["classes"]["G_G"]["graphs"] = json!(n + 1),
        "gate" => d["clean"]["G_G"] = json!(n + 1),
        "record G_G" => d["header"]["campaign"]["graphs"] = json!(n + 1),
        _ => {}
    };
    refused(m.bind(&m.write(&more), |_| {}), JOIN_INPUT_NOT_BOUND, not_the_same);
    let own = |digit: &str| json!(digit.repeat(64));
    for (member, value) in [("gate_verdict_sha256", own("0")), ("seal_sha256", own("0")), ("plan_sha256", own("0")), ("engine_sha256", own("0")),
        ("contract_sha256", own("0")), ("graphs", json!(1)), ("packs", json!(2))] {
        let pointer = format!("/header/campaign/{member}");
        refused(m.bind(&m.write(&at("record Q_Qbar", &pointer, value)), |_| {}), JOIN_INPUT_NOT_BOUND, "the class record of Q_Qbar was summed under");
    }
    let (good, q) = (m.plan.clone(), m.classes[2].graphs().len());
    for (plan, about) in [
        (plan(&m.model, &[("G_G", n), ("Q_Qbar", q)]), not_the_same),
        (plan(&m.model, &[("G_G", n), ("H_H", 1), ("Q_Qbar", q)]), not_the_same),
        (plan("another", &[("G_G", n), ("H_H", 0), ("Q_Qbar", q)]), "of another model"),
    ] {
        m.plan = plan;
        refused(m.bind(&m.write(&|_, _| {}), |_| {}), JOIN_INPUT_NOT_BOUND, about);
    }
    m.plan = good;
    // the seal of the same archives, made from another model; the chunk table names the seal
    let (old, seal) = (sha(m.seal.as_bytes()), m.seal.replace(&sha(m.model.as_bytes()), &"7".repeat(64)));
    (m.chunks, m.seal) = (m.chunks.replace(&old, &sha(seal.as_bytes())), seal);
    refused(m.bind(&m.write(&|_, _| {}), |_| {}), JOIN_INPUT_NOT_BOUND, "of another model");
}

/// "not an input" stands in the proof only if no run of campaign A names a rank table.
#[test]
fn a_run_that_names_a_rank_table_is_refused() {
    // the folder has another name than the test: its path stands in the files, in which the words are looked for
    let m = made("a_run_that_names_the_table");
    let config = |name: &str, d: &mut Value| {
        if name == "config.toml" {
            *d = json!(d.as_str().unwrap().to_owned() + "[engine]\noptions = [\"--rank-table\", \"ranks.json\"]\n");
        }
    };
    refused(m.bind(&m.write(&config), |_| {}), RANK_TABLE_NAMED, "config.toml");
    let plants: [(&str, &str, Value, &str); 3] = [
        ("frozen.json", "/rank_table_sha256", json!("7".repeat(64)), "frozen.json"),
        ("frozen.json", "/engine_switches/GAMMALOOP_RANK_TABLE", json!("on"), "frozen.json"),
        ("closure Q_Qbar", "/common/identity/rank_table", json!("x"), "closure-join of Q_Qbar"),
    ];
    for (doc, pointer, value, about) in plants {
        refused(m.bind(&m.write(&at(doc, pointer, value)), |_| {}), RANK_TABLE_NAMED, about);
    }
    // the closing's table under another name
    let hidden = m.write(&at("gate", "/runs/0/inputs/levels", json!("7".repeat(64))));
    m.bind(&hidden, |_| {}).unwrap();
    let digest = "7".repeat(64);
    let tree = m.dir.join("tree");
    let files = packs::Files {
        class_verdict: &hidden,
        model: m.model.as_bytes(),
        settings: SETTINGS_TEXT.as_bytes(),
        class_bases: CLASS_BASES.as_bytes(),
        sealed_graphs: &tree,
        rank_table: Some(&digest),
    };
    refused(packs::bind(&files), RANK_TABLE_NAMED, "the inputs of");
}

/// "Not an input" is said only after the files that show it were read: the build of the run, the kit whose attempts it
/// took, and for every class with graphs how and from what its records were read.
#[test]
fn a_run_that_does_not_show_how_it_was_made_is_refused() {
    let m = made("a_run_that_does_not_show_how_it_was_made_is_refused");
    let text = |doc: &'static str, from: &'static str, to: &'static str| {
        move |name: &str, d: &mut Value| {
            if name == doc {
                let t = d.as_str().unwrap();
                assert!(t.contains(from));
                *d = json!(t.replace(from, to));
            }
        }
    };
    // what the kit gives to a process of the cluster
    refused(m.bind(&m.write(&text("the kit's env.txt", "MEMO=on", "GAMMALOOP_RANKS=/a")), |_| {}), RANK_TABLE_NAMED, "GAMMALOOP_RANKS");
    refused(m.bind(&m.write(&text("the kit's commands.txt", " on@SPACE@", " on --levels in/ranks.json@SPACE@")), |_| {}), RANK_TABLE_NAMED, "in/ranks.json");
    let more = format!("{}  in/rank_table.json\n", "7".repeat(64));
    let with_a_file = |name: &str, d: &mut Value| if name == "SEALED" { *d = json!(format!("{}{more}", d.as_str().unwrap())) };
    refused(m.bind(&m.write(&with_a_file), |_| {}), RANK_TABLE_NAMED, "in/rank_table.json");
    refused(m.bind(&m.write(&at("reading Q_Qbar", "/rank_table", json!("x"))), |_| {}), RANK_TABLE_NAMED, "the reading of Q_Qbar");
    refused(m.bind(&m.write(&at("build.json", "/rank_table", json!("x"))), |_| {}), RANK_TABLE_NAMED, "build.json");
    // files that are not named, or not what is named
    let gone = json!(null);
    let plants: [(&str, &str, Value, &str); 8] = [
        ("list", "/classes/Q_Qbar/closure", gone.clone(), "no closure-join of Q_Qbar"),
        ("closure Q_Qbar", "/common", gone.clone(), "closure-join of Q_Qbar does not say"),
        ("closure Q_Qbar", "/common/kit_sha256", gone.clone(), "closure-join of Q_Qbar does not say"),
        ("closure Q_Qbar", "/common/kit_sha256", json!("0".repeat(64)), "none of the gate's runs"),
        ("closure Q_Qbar", "/entry/reading", gone, "closure-join's reading of Q_Qbar"),
        ("gate", "/runs/0/files", json!({}), "states no frozen.json"),
        ("attempts.json", "/sealed_sha256", json!("0".repeat(64)), "the kit of"),
        ("gate", "/runs/0/inputs/attempts", json!("0".repeat(64)), CLASS_VERDICT_CHAIN),
    ];
    for (doc, pointer, value, about) in plants {
        refused(m.bind(&m.write(&at(doc, pointer, value)), |_| {}), JOIN_INPUT_NOT_BOUND, about);
    }
    let unnamed = |name: &str, d: &mut Value| {
        if name == "gate" {
            d["runs"][0]["inputs"].as_object_mut().unwrap().remove("attempts").unwrap();
        }
    };
    refused(m.bind(&m.write(&unnamed), |_| {}), JOIN_INPUT_NOT_BOUND, "not both in its configuration and its inputs");
}

/// The closing binds the class records by the class verdict, for campaign A of its order only.
#[test]
fn the_class_verdict_binds_the_records_of_campaign_a_alone() {
    let m = made("the_class_verdict_binds_the_records_of_campaign_a_alone");
    let bytes = m.write(&|_, _| {});
    let pin = sha(&bytes);
    let admit = |order, cut| VerifiedBinding::admit_typed_cut(&BindingInput { bytes: &bytes, pin: &pin }, order, cut);
    let b = admit(ORDER, VertexCut::LoopOrderZero).unwrap();
    assert_eq!((b.kind(), b.stage_scope(), b.digests().len()), (BindingKind::ClassVerdict, StageScope::Stages12, 2));
    assert_eq!((b.report()["generated"].as_u64(), b.report()["proved_empty"].as_u64()), (Some(2), Some(1)));
    assert!(!b.kind().allows_final() && BindingKind::from_report_kind(b.kind().report_kind()).is_none());
    assert!(b.run_evidence().unwrap_err().contains("RunEvidenceMissing"));
    assert_eq!(b.read_records(&m.dir.join("classes"), None).unwrap().len(), 2);
    for (order, cut, name) in [(ORDER, VertexCut::Uncut, "VertexCutAlone"), (ORDER, VertexCut::Counterterms, "WrongCampaign"), (3, VertexCut::LoopOrderZero, "WrongCampaign")] {
        assert!(admit(order, cut).unwrap_err().to_string().contains(name), "{order} {cut:?}");
    }
    let waiting = m.write(&at("verdict", "/classes/Q_Qbar/state", json!("waiting")));
    let pin = sha(&waiting);
    let e = VerifiedBinding::admit_typed_cut(&BindingInput { bytes: &waiting, pin: &pin }, ORDER, VertexCut::LoopOrderZero).unwrap_err();
    assert!(e.to_string().starts_with(CLASS_VERDICT_NOT_PASSED), "{e}");
}
