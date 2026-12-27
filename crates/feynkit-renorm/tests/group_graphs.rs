//! The selection rules of `feynkit_renorm::group_graphs` on a small model:
//! FeynKit's schema-v2 example (gluon, one quark, the ghost, two BRST
//! sources, the breaking vertex, one singular and one finite counterterm),
//! with the `hepkit_renorm` annotations the entry reads and one
//! bookkeeping-A rule added.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex};

use feynkit_graph::FeynmanDiagram;
use feynkit_model::Model;
use feynkit_renorm::group_graphs::{
    Bookkeeping, GraphContent, GraphHead, GroupError, GroupRequest, Legs, Prepare, Role, Scheme, canonical_dot,
    content_key, count_group_diagrams, dot, for_each_graph, for_each_graph_prepared,
    for_each_graph_streamed, generate_group, graph_content, graph_content_of_dot, grassmann_sign,
    multiplet_key, sha256_hex, split_class,
};
use serde_json::{Value, json};

const FIXTURE: &str = include_str!("../../feynkit-model/tests/fixtures/schema_v2_example.json");

/// The fixture with explicit roles, the operators' bookkeeping, a reverse map
/// and the bookkeeping-A rule `BD1_GHG_QQ` (the breaking vertex at loop
/// order 1 under operator `bd_1`, bookkeeping `bd_book`).
fn model_value(bd_book: Option<&str>) -> Value {
    let mut d: Value = serde_json::from_str(FIXTURE).unwrap();
    let rules = d["vertex_rules"].as_array_mut().unwrap();
    for r in rules.iter_mut() {
        if r.get("role").is_none_or(Value::is_null) {
            r["role"] = json!("tree");
        }
        if r.get("loop_order").is_none_or(Value::is_null) {
            r["loop_order"] = json!(0);
        }
    }
    let mut bd = rules
        .iter()
        .find(|r| r["name"] == "V_DELTA_GHG_QQ")
        .unwrap()
        .clone();
    bd["name"] = json!("BD1_GHG_QQ");
    bd["loop_order"] = json!(1);
    bd["operator"] = json!("bd_1");
    bd["couplings"] = json!([["GC_BD1"]]);
    rules.push(bd);
    d["couplings"].as_array_mut().unwrap().push(json!({
        "name": "GC_BD1", "expression": "gs/(16*pi^2)",
        "orders": [["CT", 1], ["DELTA", 1], ["QCD", 1]], "value": null
    }));
    d["operators"].as_array_mut().unwrap().push(json!({
        "name": "bd_1", "loop_order": 1, "role": "breaking",
        "description": "a bookkeeping-A entry (test)", "vertex_rules": ["BD1_GHG_QQ"]
    }));
    let mut bd_ann = json!({});
    if let Some(b) = bd_book {
        bd_ann["bookkeeping"] = json!(b);
    }
    d["extensions"]["hepkit_renorm"] = json!({
        "operators": {"S0": {}, "Delta_1": {}, "dS1_GG": {}, "Q_L_G": {}, "bd_1": bd_ann},
        "reverse_map": {"particles": {
            "G": {"field": "G"}, "Q": {"field": "Q"}, "Q~": {"field": "Qbar"},
            "ghG": {"field": "ghG"}, "ghG~": {"field": "ghGbar"}, "rhoG": {"field": "rhoG"},
            "RQ": {"field": "RQ"}, "RQ~": {"field": "RQbar"}
        }}
    });
    d
}

fn load(v: &Value) -> (Scheme, Arc<Model>) {
    let text = serde_json::to_string(v).unwrap();
    let scheme = Scheme::from_text(&text).unwrap();
    let model = Model::from_json(&text).unwrap();
    scheme.check_model(&model).unwrap();
    (scheme, Arc::new(model))
}

fn rules_of(text: &str) -> Vec<String> {
    dot::parse(text)
        .unwrap()
        .nodes
        .iter()
        .filter_map(|(_, a)| a.get("interaction").cloned())
        .collect()
}

fn request(order: usize, legs: Legs) -> GroupRequest {
    GroupRequest {
        order,
        legs,
        empty_reason: None,
        one_particle_irreducible: true,
    }
}

#[test]
fn scheme_reads_roles_and_bookkeeping_from_the_file() {
    let (scheme, _) = load(&model_value(Some("A")));
    assert_eq!(scheme.bookkeeping_a_rules(), vec!["BD1_GHG_QQ".to_owned()]);
    assert_eq!(scheme.rules["CT1_GG"].role, Role::CtSingular);
    assert_eq!(scheme.rules["FCT1_GG"].role, Role::CtFinite);
    assert_eq!(scheme.rules["V_DELTA_GHG_QQ"].role, Role::Breaking);
    assert_eq!(scheme.rules["V_SRC_RHOG_GHG"].role, Role::Source);
    assert_eq!(scheme.particles["ghG"].ghost, 1);
    // the same rule names under other spellings would change nothing: roles
    // are read from `role`, bookkeeping from the operator annotation
    let (plain, _) = load(&model_value(None));
    assert!(plain.bookkeeping_a_rules().is_empty());
}

#[test]
fn order_one_and_two_ghost_zero() {
    let (scheme, model) = load(&model_value(Some("A")));
    let legs = Legs::Fields(vec!["G".into(), "G".into()]);
    let one = generate_group(&model, &scheme, &request(1, legs.clone())).unwrap();
    assert!(!one.graphs.is_empty());
    assert_eq!(one.per_loops.keys().copied().collect::<Vec<_>>(), vec![1]);
    for g in &one.graphs {
        for r in rules_of(&g.dot) {
            assert_eq!(scheme.rules[&r].role, Role::Tree, "{r} in an order-1 graph");
        }
    }
    // order 2: G G (no internal gluon at one loop in this model, so no
    // inserted vertex) and Q Qbar (the gluon of the one-loop self-energy
    // carries the finite counterterm)
    let mut seen = BTreeSet::new();
    for fields in [
        vec!["G".to_owned(), "G".to_owned()],
        vec!["Q".to_owned(), "Qbar".to_owned()],
    ] {
        let two =
            generate_group(&model, &scheme, &request(2, Legs::Fields(fields.clone()))).unwrap();
        assert!(two.per_loops[&2] > 0, "{fields:?}");
        for g in &two.graphs {
            let rules = rules_of(&g.dot);
            let roles: Vec<Role> = rules.iter().map(|r| scheme.rules[r].role).collect();
            assert!(
                !roles.contains(&Role::CtSingular),
                "{rules:?}: a singular counterterm"
            );
            assert!(
                !roles.contains(&Role::Breaking),
                "{rules:?}: a breaking vertex at ghost number 0"
            );
            let inserted: u64 = rules.iter().map(|r| scheme.rules[r].loop_order).sum();
            assert_eq!(
                inserted as usize + g.loops,
                2,
                "{rules:?} at {} loops",
                g.loops
            );
            seen.extend(rules);
        }
        if fields[0] == "Q" {
            assert!(
                two.per_loops[&1] > 0,
                "one-loop graphs with an inserted vertex"
            );
        }
    }
    assert!(
        seen.contains("FCT1_GG"),
        "the finite counterterm is inserted at order 2"
    );
    assert!(!seen.contains("CT1_GG"));
}

#[test]
fn ghost_one_exactly_one_breaking_and_never_bookkeeping_a() {
    let legs = Legs::Particles(vec!["ghG".into(), "Q".into(), "Q~".into()]);
    let (scheme, model) = load(&model_value(Some("A")));
    for order in [1, 2] {
        let g = generate_group(&model, &scheme, &request(order, legs.clone())).unwrap();
        assert_eq!(g.ghost, 1);
        assert!(!g.graphs.is_empty());
        for graph in &g.graphs {
            let rules = rules_of(&graph.dot);
            let breaking = rules
                .iter()
                .filter(|r| scheme.rules[*r].role == Role::Breaking)
                .count();
            assert_eq!(breaking, 1, "{rules:?}");
            assert!(!rules.contains(&"BD1_GHG_QQ".to_owned()), "{rules:?}");
            assert!(graph.sign.is_some(), "the Wick sign is written");
        }
    }
    // positive control: the same rule NOT marked bookkeeping A is inserted
    let (plain, model) = load(&model_value(None));
    let g = generate_group(&model, &plain, &request(2, legs)).unwrap();
    assert!(
        g.graphs
            .iter()
            .any(|x| rules_of(&x.dot).contains(&"BD1_GHG_QQ".to_owned())),
        "the veto is what removes the bookkeeping-A vertex"
    );
}

fn annotations(v: &mut Value) -> &mut Value {
    &mut v["extensions"]["hepkit_renorm"]["operators"]
}

fn refusal(v: &Value) -> GroupError {
    Scheme::from_text(&v.to_string()).unwrap_err()
}

/// The two breaking operators of the model are `Delta_1` and `bd_1`. `None` leaves the bookkeeping out.
fn with_marks(delta_1: Option<&str>, bd_1: Option<&str>) -> Value {
    let mut v = model_value(bd_1);
    if let Some(mark) = delta_1 {
        annotations(&mut v)["Delta_1"]["bookkeeping"] = json!(mark);
    }
    v
}

#[test]
fn the_bookkeeping_of_ordinary_breaking_rules_is_stated_for_all_or_for_none() {
    // stated for one of the two: refused, whichever it is, and the message names the other one
    for (marks, silent, stated) in [
        ((Some("ordinary"), None), ["BD1_GHG_QQ", "bd_1"], "V_DELTA_GHG_QQ"),
        ((None, Some("ordinary")), ["V_DELTA_GHG_QQ", "Delta_1"], "BD1_GHG_QQ"),
    ] {
        let error = refusal(&with_marks(marks.0, marks.1));
        assert!(
            matches!(&error, GroupError::BookkeepingNotStated { rule, operator, stated: s }
                if [rule.as_str(), operator.as_str()] == silent && s == stated),
            "{error}"
        );
    }
    // stated for all, and stated for none: the same reading and the same graphs
    let legs = Legs::Particles(vec!["ghG".into(), "Q".into(), "Q~".into()]);
    let graphs = |v: &Value| {
        let (scheme, model) = load(v);
        let books: Vec<Bookkeeping> = scheme.rules.values().map(|r| r.bookkeeping).collect();
        let group = generate_group(&model, &scheme, &request(2, legs.clone())).unwrap();
        (books, group.graphs.iter().map(|g| rules_of(&g.dot)).collect::<Vec<_>>())
    };
    let none = graphs(&with_marks(None, None));
    assert!(none.0.iter().all(|b| *b == Bookkeeping::Plain));
    assert_eq!(graphs(&with_marks(Some("ordinary"), Some("ordinary"))), none);
    // a rule of bookkeeping A is not an ordinary one: the other rule may state its bookkeeping or not
    let vetoed = graphs(&with_marks(None, Some("A")));
    assert_eq!(graphs(&with_marks(Some("ordinary"), Some("A"))), vetoed);
    // what no reader can see: without its mark the rule of `bd_1` enters, and only the number of graphs tells
    assert!(vetoed.1.len() < none.1.len(), "{} and {} graphs", vetoed.1.len(), none.1.len());
    // the mark of an operator that is no breaking one asks for nothing
    let mut v = with_marks(None, None);
    annotations(&mut v)["S0"]["bookkeeping"] = json!("ordinary");
    load(&v);
}

#[test]
fn unknown_names_beside_the_bookkeeping_are_refused() {
    let unknown = |v: &Value, place: &str, name: &str| {
        let error = refusal(v);
        assert!(
            matches!(&error, GroupError::UnknownName { place: p, name: n, .. } if p.contains(place) && n == name),
            "{error}"
        );
    };
    // a misspelt mark: read as an ordinary rule until now, so that the rule entered the graphs
    let mut v = model_value(None);
    annotations(&mut v)["bd_1"]["bookeeping"] = json!("A");
    unknown(&v, "operator bd_1", "bookeeping");
    // the same of an operator without rules
    let mut v = model_value(Some("A"));
    annotations(&mut v)["not_used"] = json!({"laurent_power": [0]});
    unknown(&v, "operator not_used", "laurent_power");
    // a misspelt block: the model was read as one without the block
    let mut v = model_value(Some("A"));
    v["extensions"]["hepkit_renorm"]["index_modell"] = json!({});
    unknown(&v, "extensions.hepkit_renorm", "index_modell");
    // an annotation that is no object
    let mut v = model_value(Some("A"));
    annotations(&mut v)["bd_1"] = json!("A");
    assert!(matches!(refusal(&v), GroupError::Model(m) if m.contains("bd_1 is not an object")));
    // the data of another tool stand under its own name and are not read
    let mut v = model_value(Some("A"));
    v["extensions"]["another_tool"] = json!({"bookeeping": "A"});
    load(&v);
}

#[test]
fn refusals_by_name() {
    let refuse = |v: Value| Scheme::from_text(&serde_json::to_string(&v).unwrap()).unwrap_err();
    let mut v = model_value(Some("A"));
    v["vertex_rules"][0]["role"] = json!("weird");
    assert!(matches!(refuse(v), GroupError::UnknownRole { .. }));
    let mut v = model_value(Some("A"));
    v["extensions"]["hepkit_renorm"]["operators"]["bd_1"]["bookkeeping"] = json!("C");
    assert!(matches!(refuse(v), GroupError::UnknownBookkeeping { .. }));
    let mut v = model_value(Some("A"));
    v["extensions"]["hepkit_renorm"]["operators"]
        .as_object_mut()
        .unwrap()
        .remove("Q_L_G");
    assert!(matches!(refuse(v), GroupError::Model(m) if m.contains("no annotation")));
    let mut v = model_value(Some("A"));
    v["vertex_rules"][0].as_object_mut().unwrap().remove("role");
    assert!(matches!(refuse(v), GroupError::Model(m) if m.contains("role")));
    let mut v = model_value(Some("A"));
    v["particles"][0]
        .as_object_mut()
        .unwrap()
        .remove("ghost_number");
    assert!(matches!(refuse(v), GroupError::Model(m) if m.contains("ghost_number")));
    let mut v = model_value(Some("A"));
    v["extensions"]["hepkit_renorm"]
        .as_object_mut()
        .unwrap()
        .remove("operators");
    assert!(matches!(refuse(v), GroupError::Model(_)));

    let (scheme, model) = load(&model_value(Some("A")));
    // an empty group is refused unless the reason is named
    let lone = Legs::Fields(vec!["Q".into()]);
    let err = generate_group(&model, &scheme, &request(1, lone.clone())).unwrap_err();
    assert!(matches!(err, GroupError::NoGraphs { .. }), "{err}");
    let mut named = request(1, lone);
    named.empty_reason = Some("test: charge violating".into());
    let g = generate_group(&model, &scheme, &named).unwrap();
    assert!(g.graphs.is_empty() && g.empty_reason.is_some());
    // ghost number 2
    let two = Legs::Particles(vec!["ghG".into(), "ghG".into(), "Q".into(), "Q~".into()]);
    assert!(matches!(
        generate_group(&model, &scheme, &request(1, two)).unwrap_err(),
        GroupError::GhostNumber { ghost: 2, .. }
    ));
    // an unknown field, an unknown particle, order 0
    assert!(matches!(
        generate_group(&model, &scheme, &request(1, Legs::Fields(vec!["X".into()]))).unwrap_err(),
        GroupError::UnknownField(_)
    ));
    assert!(matches!(
        generate_group(
            &model,
            &scheme,
            &request(1, Legs::Particles(vec!["X".into()]))
        )
        .unwrap_err(),
        GroupError::UnknownParticle(_)
    ));
    assert!(matches!(
        generate_group(
            &model,
            &scheme,
            &request(0, Legs::Fields(vec!["G".into(), "G".into()]))
        )
        .unwrap_err(),
        GroupError::Order(0)
    ));
}

#[test]
fn content_key_is_independent_of_vertex_numbering_and_ids() {
    let (scheme, model) = load(&model_value(Some("A")));
    let g = generate_group(
        &model,
        &scheme,
        &request(2, Legs::Fields(vec!["G".into(), "G".into()])),
    )
    .unwrap();
    let id = |r: &str| -> Result<String, GroupError> { Ok(r.to_owned()) };
    let mut keys = BTreeSet::new();
    for graph in &g.graphs {
        assert!(
            graph
                .dot
                .contains(&format!("feynkit_name=\"{}\"", graph.id))
        );
        let parsed = dot::parse(&graph.dot).unwrap();
        let c = content_key(&parsed, &scheme, &id).unwrap();
        assert_eq!(c.loops, graph.loops);
        assert_eq!(c.symmetry_factor, graph.symmetry_factor);
        assert_ne!(c.key, c.slot_key);
        // relabel the vertices (reverse their names) and reorder the nodes
        let names: Vec<String> = parsed
            .nodes
            .iter()
            .filter(|(_, a)| a.contains_key("interaction"))
            .map(|(n, _)| n.clone())
            .collect();
        let swap = |n: &String| -> String {
            names
                .iter()
                .position(|x| x == n)
                .map(|i| format!("w{}", names.len() - 1 - i))
                .unwrap_or_else(|| n.clone())
        };
        let mut other = parsed.clone();
        other.nodes = parsed
            .nodes
            .iter()
            .rev()
            .map(|(n, a)| (swap(n), a.clone()))
            .collect();
        other.edges = parsed
            .edges
            .iter()
            .rev()
            .map(|(a, b, x)| (swap(a), swap(b), x.clone()))
            .collect();
        let d = content_key(&other, &scheme, &id).unwrap();
        assert_eq!(c, d);
        keys.insert(c.slot_key);
    }
    // distinct diagrams have distinct keys
    assert_eq!(keys.len(), g.graphs.len());
    // a renamed rule that the scheme does not know is refused
    let parsed = dot::parse(&g.graphs[0].dot).unwrap();
    let bad = |_: &str| -> Result<String, GroupError> { Ok("NOPE".to_owned()) };
    assert!(content_key(&parsed, &scheme, &bad).is_err());
}

#[test]
fn canonical_dot_and_class_names() {
    let a = r#"x num_interface="[\"b\",\"a\"]" y num_interface="[\"d\",\"c\"]""#;
    assert_eq!(
        canonical_dot(a),
        r#"x num_interface="[\"a\",\"b\"]" y num_interface="[\"c\",\"d\"]""#
    );
    let fields: BTreeSet<String> = ["B", "gh_B", "src_G", "gh_G", "G", "H", "Hdag"]
        .iter()
        .map(|s| (*s).to_owned())
        .collect();
    assert_eq!(split_class("B_gh_B", &fields).unwrap(), vec!["B", "gh_B"]);
    assert_eq!(
        split_class("G_gh_G_src_G", &fields).unwrap(),
        vec!["G", "gh_G", "src_G"]
    );
    assert!(split_class("B_X", &fields).is_err());
}

// ------------------------------------------------------------------ one-leg groups

/// The internal bridges of a DOT graph, counted here independently of
/// Symbolica: an internal line between interaction vertices whose removal
/// disconnects them (a self loop never is one); external legs are not lines.
fn internal_bridges(text: &str) -> usize {
    let g = dot::parse(text).unwrap();
    let vertices: Vec<&String> = g
        .nodes
        .iter()
        .filter(|(_, a)| a.contains_key("interaction"))
        .map(|(n, _)| n)
        .collect();
    let index = |n: &String| vertices.iter().position(|v| *v == n);
    let lines: Vec<(usize, usize)> = g
        .edges
        .iter()
        .filter_map(|(a, b, _)| Some((index(a)?, index(b)?)))
        .collect();
    let connected_without = |skip: usize| {
        let mut seen = vec![false; vertices.len()];
        let mut stack = vec![0usize];
        seen[0] = true;
        while let Some(v) = stack.pop() {
            for (k, &(a, b)) in lines.iter().enumerate() {
                if k == skip {
                    continue;
                }
                for (x, y) in [(a, b), (b, a)] {
                    if x == v && !seen[y] {
                        seen[y] = true;
                        stack.push(y);
                    }
                }
            }
        }
        seen.iter().all(|s| *s)
    };
    (0..lines.len())
        .filter(|&k| lines[k].0 != lines[k].1 && !connected_without(k))
        .count()
}

fn externals(text: &str) -> usize {
    dot::parse(text)
        .unwrap()
        .edges
        .iter()
        .filter(|(_, _, a)| a.get("external").is_some_and(|e| e != "null"))
        .count()
}

/// A one-leg ghost-number-1 group (`ghG`, whose breaking vertex is
/// `ghG Q Qbar`) is generated at orders 1 and 2 by the one-leg route; every
/// graph has one external leg, one breaking vertex and no internal bridge
/// (counted independently); without the 1PI test the same route also gives
/// graphs WITH bridges (control: the test does something), and the 1PI set
/// is exactly their bridge-free subset.
#[test]
fn one_leg_group_is_generated_and_one_particle_irreducible() {
    let (scheme, model) = load(&model_value(Some("A")));
    let lone = Legs::Fields(vec!["ghG".into()]);
    for order in [1, 2] {
        let g = generate_group(&model, &scheme, &request(order, lone.clone())).unwrap();
        assert_eq!(g.ghost, 1);
        assert!(!g.graphs.is_empty(), "order {order}: one-point graphs");
        for graph in &g.graphs {
            assert_eq!(externals(&graph.dot), 1);
            assert_eq!(internal_bridges(&graph.dot), 0, "{}", graph.id);
            let rules = rules_of(&graph.dot);
            let breaking = rules
                .iter()
                .filter(|r| scheme.rules[*r].role == Role::Breaking)
                .count();
            assert_eq!(breaking, 1, "{rules:?}");
            assert!(!rules.contains(&"BD1_GHG_QQ".to_owned()), "{rules:?}");
            let inserted: u64 = rules.iter().map(|r| scheme.rules[r].loop_order).sum();
            assert_eq!(inserted as usize + graph.loops, order, "{rules:?}");
        }
        let mut all = request(order, lone.clone());
        all.one_particle_irreducible = false;
        let all = generate_group(&model, &scheme, &all).unwrap();
        // compared by canonical content (ids hash the DOT text, whose numbering depends on the generation)
        let id = |r: &str| -> Result<String, GroupError> { Ok(r.to_owned()) };
        let content = |t: &str| {
            content_key(&dot::parse(t).unwrap(), &scheme, &id)
                .unwrap()
                .slot_key
        };
        let bridge_free: BTreeSet<String> = all
            .graphs
            .iter()
            .filter(|x| internal_bridges(&x.dot) == 0)
            .map(|x| content(&x.dot))
            .collect();
        let irreducible: BTreeSet<String> = g.graphs.iter().map(|x| content(&x.dot)).collect();
        assert_eq!(irreducible.len(), g.graphs.len(), "distinct contents");
        assert_eq!(
            irreducible,
            bridge_free,
            "order {order}: 1PI only {:?}; bridge-free only {:?}",
            irreducible.difference(&bridge_free).collect::<Vec<_>>(),
            bridge_free.difference(&irreducible).collect::<Vec<_>>()
        );
        if order == 2 {
            assert!(
                all.graphs.len() > g.graphs.len(),
                "control: graphs with a bridge exist without the 1PI test"
            );
        }
        eprintln!(
            "ghG order {order}: 1PI {:?}, without the 1PI test {:?}",
            g.per_loops, all.per_loops
        );
    }
    // the veto acts on the one-leg route too: the bookkeeping-A breaking rule
    // of loop order 1 appears at order 2 only when it is NOT marked A
    let (plain, model) = load(&model_value(None));
    let g = generate_group(&model, &plain, &request(2, lone)).unwrap();
    assert!(
        g.graphs
            .iter()
            .any(|x| rules_of(&x.dot).contains(&"BD1_GHG_QQ".to_owned())),
        "positive control of the veto on the one-leg route"
    );
}

/// The cause, kept as a control: the options of groups with two legs or
/// more (FeynKit's 1PI filter, zero-flow edges not allowed) give NO graph for
/// one leg, with or without the 1PI filter; the one-leg options give them.
#[test]
fn the_two_leg_options_generate_no_one_point_graph() {
    let (scheme, model) = load(&model_value(Some("A")));
    let tuple = vec!["ghG".to_owned()];
    let (process, leg_order, _) = scheme.process(&tuple).unwrap();
    for one_pi in [true, false] {
        let opts =
            feynkit_renorm::group_graphs::options(&scheme, 1, 1, 1, leg_order.clone(), one_pi);
        let r = process.generate_diagrams(model.clone(), &opts).unwrap();
        assert!(r.report.completed);
        assert!(r.diagrams.is_empty(), "1PI {one_pi}");
    }
    let opts = feynkit_renorm::group_graphs::one_leg_options(&scheme, 1, 1, 1, leg_order, true);
    let r = process.generate_diagrams(model, &opts).unwrap();
    assert!(r.report.completed);
    assert!(!r.diagrams.is_empty());
}

/// The multiplet key: component diagrams of one multiplet graph share it, a
/// different graph does not, and a particle without a field is refused.
#[test]
fn multiplet_key_collapses_components_only() {
    let (scheme, model) = load(&model_value(Some("A")));
    let g = generate_group(
        &model,
        &scheme,
        &request(2, Legs::Fields(vec!["G".into(), "G".into()])),
    )
    .unwrap();
    let id = |r: &str| -> Result<String, GroupError> { Ok(r.to_owned()) };
    // the fixture has one component per field: multiplet keys = content keys
    let mut content = BTreeSet::new();
    let mut multiplet = BTreeSet::new();
    for graph in &g.graphs {
        let parsed = dot::parse(&graph.dot).unwrap();
        content.insert(content_key(&parsed, &scheme, &id).unwrap().key);
        multiplet.insert(multiplet_key(&parsed, &scheme).unwrap());
    }
    assert_eq!(content.len(), multiplet.len());
    // a particle the scheme does not know is refused
    let mut parsed = dot::parse(&g.graphs[0].dot).unwrap();
    for (_, _, at) in parsed.edges.iter_mut() {
        at.insert("particle".into(), "NOPE".into());
    }
    assert!(multiplet_key(&parsed, &scheme).is_err());
}

/// The groups of the streaming checks: two legs, three legs at ghost number 1, one leg (the one-leg route).
fn streaming_groups() -> Vec<Legs> {
    vec![
        Legs::Fields(vec!["G".into(), "G".into()]),
        Legs::Fields(vec!["Q".into(), "Qbar".into()]),
        Legs::Particles(vec!["ghG".into(), "Q".into(), "Q~".into()]),
        Legs::Fields(vec!["ghG".into()]),
    ]
}

/// The listing entry of a graph as `feynkit-group-graphs generate` wrote it before streaming: [`content_key`] and
/// the vertex rules read from the DOT (two parses).
fn content_read_from_the_dot(text: &str, scheme: &Scheme) -> (String, String, Vec<String>) {
    let parsed = dot::parse(text).unwrap();
    let c = content_key(&parsed, scheme, &|r: &str| Ok(r.to_owned())).unwrap();
    let mut rules = rules_of(text);
    rules.sort();
    (
        sha256_hex(c.key.as_bytes()),
        sha256_hex(c.slot_key.as_bytes()),
        rules,
    )
}

/// `graph_content` (read from the diagram where the generator builds it: the listing of the streamed `generate`)
/// is the reading of the graph's DOT byte for byte, on every graph of groups of one, two
/// and three legs at orders 1 and 2, on one generator thread and on three.
#[test]
fn graph_content_of_the_diagram_is_the_dot_reading() {
    let (scheme, model) = load(&model_value(Some("A")));
    let shared = Arc::new(scheme.clone());
    let prepare: Prepare<GraphContent> =
        Arc::new(move |diagram: &FeynmanDiagram, text: &str| graph_content(diagram, text, &shared));
    let mut checked = 0usize;
    for legs in streaming_groups() {
        for order in [1, 2] {
            for threads in [1, 3] {
                for_each_graph_prepared(
                    &model,
                    &scheme,
                    &request(order, legs.clone()),
                    threads,
                    Arc::clone(&prepare),
                    &mut |graph, direct| {
                        let (key, slot_key, rules) = content_read_from_the_dot(&graph.dot, &scheme);
                        assert_eq!(direct.content_sha256, key, "{}", graph.id);
                        assert_eq!(direct.slot_content_sha256, slot_key, "{}", graph.id);
                        assert_eq!(direct.vertex_rules, rules, "{}", graph.id);
                        assert_eq!(graph_content_of_dot(&graph.dot, &scheme).unwrap(), direct);
                        checked += 1;
                        Ok(())
                    },
                )
                .unwrap();
            }
        }
    }
    assert!(checked >= 16, "{checked} graphs checked");
}

/// A graph as `for_each_graph` gave it before streaming: (id, DOT, tuple, loops, position, symmetry factor, sign).
type Row = (
    String,
    String,
    Vec<String>,
    usize,
    Vec<usize>,
    u64,
    Option<i64>,
);

/// The graphs of a group as `for_each_graph` produced them before streaming (no occurrence label in the fixture):
/// the diagrams the generator COLLECTS, in its order and with its names, each id the sha256 of the canonical DOT and
/// of the model file.
fn generated_in_memory(model: &Arc<Model>, scheme: &Scheme, order: usize, legs: &Legs) -> Vec<Row> {
    let (name, tuples) = match legs {
        Legs::Fields(f) => (f.join("_"), scheme.component_tuples(f).unwrap()),
        Legs::Particles(p) => (p.join("_"), vec![p.clone()]),
        Legs::ClassTuple { .. } => panic!("not used by the streaming checks"),
    };
    let ghost = scheme.ghost_number(&tuples[0]).unwrap() as usize;
    let mut rows = Vec::new();
    for loops in 1..=order {
        for tuple in &tuples {
            let (process, leg_order, position) = scheme.process(tuple).unwrap();
            let opts = if tuple.len() == 1 {
                feynkit_renorm::group_graphs::one_leg_options(
                    scheme, order, loops, ghost, leg_order, true,
                )
            } else {
                feynkit_renorm::group_graphs::options(scheme, order, loops, ghost, leg_order, true)
            };
            let result = process.generate_diagrams(model.clone(), &opts).unwrap();
            assert!(result.report.completed);
            for diagram in result.diagrams {
                assert_eq!(diagram.loop_count(), loops);
                let text = diagram.to_dot().unwrap();
                let digest = sha256_hex(
                    format!("{}\0{}", canonical_dot(&text), scheme.model_sha256).as_bytes(),
                );
                let id = format!("{name}-{}", &digest[..16]);
                let dot = dot::set_graph_name(&text, &id).unwrap();
                rows.push((
                    id,
                    dot,
                    tuple.clone(),
                    loops,
                    position.clone(),
                    diagram.symmetry_factor(),
                    grassmann_sign(&diagram.overall_factor().to_string()),
                ));
            }
        }
    }
    rows
}

/// The streamed generation is the generation in memory byte for byte: the same graphs, ids, DOTs, signs and
/// symmetry factors in the same order, on one generator thread and on three, through `for_each_graph_prepared` and
/// through `generate_group`.
#[test]
fn streaming_is_the_generation_in_memory() {
    let (scheme, model) = load(&model_value(Some("A")));
    let nothing: Prepare<()> = Arc::new(|_: &FeynmanDiagram, _: &str| Ok::<(), GroupError>(()));
    for legs in streaming_groups() {
        for order in [1, 2] {
            let want = generated_in_memory(&model, &scheme, order, &legs);
            assert!(!want.is_empty(), "{legs:?} at order {order}");
            for threads in [1, 3] {
                let mut got: Vec<Row> = Vec::new();
                let group = for_each_graph_prepared(
                    &model,
                    &scheme,
                    &request(order, legs.clone()),
                    threads,
                    Arc::clone(&nothing),
                    &mut |g, ()| {
                        got.push((
                            g.id,
                            g.dot,
                            g.tuple,
                            g.loops,
                            g.position,
                            g.symmetry_factor,
                            g.sign,
                        ));
                        Ok(())
                    },
                )
                .unwrap();
                assert_eq!(group.per_loops.values().sum::<usize>(), want.len());
                assert_eq!(got, want, "{legs:?} at order {order} on {threads} threads");
            }
            let g = generate_group(&model, &scheme, &request(order, legs.clone())).unwrap();
            let ids: Vec<&String> = g.graphs.iter().map(|x| &x.id).collect();
            assert_eq!(ids, want.iter().map(|r| &r.0).collect::<Vec<_>>());
        }
    }
}

/// `count_group_diagrams` (the generator's count, no diagram built) is the count of the generation: per loop count,
/// the graphs `for_each_graph` hands on, for groups of one, two and three legs at orders 1 and 2, for the one-leg
/// route and two legs without the 1PI test, and for ONE component tuple of a class (the plan's requests); an empty
/// group and the request's refusals are those of the generation.
#[test]
fn counted_without_building_is_the_generation() {
    let (scheme, model) = load(&model_value(Some("A")));
    let mut requests: Vec<GroupRequest> = Vec::new();
    for legs in streaming_groups() {
        for order in [1, 2] {
            requests.push(request(order, legs.clone()));
        }
    }
    for fields in [vec!["ghG".to_owned()], vec!["G".to_owned(), "G".to_owned()]] {
        let mut all = request(2, Legs::Fields(fields));
        all.one_particle_irreducible = false;
        requests.push(all);
    }
    let class = vec!["Q".to_owned(), "Qbar".to_owned()];
    for particles in scheme.component_tuples(&class).unwrap() {
        let mut one = request(
            2,
            Legs::ClassTuple {
                fields: class.clone(),
                particles,
            },
        );
        one.empty_reason = Some("counted for the plan".into());
        requests.push(one);
    }
    for r in &requests {
        let generated = for_each_graph(&model, &scheme, r, &mut |_| Ok(())).unwrap();
        let counted = count_group_diagrams(&model, &scheme, r).unwrap();
        assert_eq!(
            counted, generated.per_loops,
            "{:?} at order {}",
            r.legs, r.order
        );
        assert_eq!(
            counted.keys().copied().collect::<Vec<_>>(),
            (1..=r.order).collect::<Vec<_>>()
        );
        if r.empty_reason.is_none() {
            assert!(counted.values().sum::<usize>() > 0, "{:?}", r.legs);
        }
    }
    // an empty group: refused unless the reason is named, then zeros per loop count
    let lone = request(2, Legs::Fields(vec!["Q".into()]));
    assert!(matches!(
        count_group_diagrams(&model, &scheme, &lone).unwrap_err(),
        GroupError::NoGraphs { order: 2, .. }
    ));
    let mut named = lone;
    named.empty_reason = Some("test: charge violating".into());
    assert_eq!(
        count_group_diagrams(&model, &scheme, &named).unwrap(),
        BTreeMap::from([(1, 0), (2, 0)])
    );
    // the request's refusals
    let two = Legs::Particles(vec!["ghG".into(), "ghG".into(), "Q".into(), "Q~".into()]);
    assert!(matches!(
        count_group_diagrams(&model, &scheme, &request(1, two)).unwrap_err(),
        GroupError::GhostNumber { ghost: 2, .. }
    ));
    assert!(matches!(
        count_group_diagrams(
            &model,
            &scheme,
            &request(0, Legs::Fields(vec!["G".into(), "G".into()]))
        )
        .unwrap_err(),
        GroupError::Order(0)
    ));
}

/// `for_each_graph_streamed` holds no DOT: `keep` is handed every graph's DOT exactly once, where the generator
/// builds it, and the heads reach the sink in the generator's order. Ids, DOTs, heads and order are those of the
/// generation in memory, on one generator thread and on four. A refusal of `keep` is the group's refusal.
#[test]
fn streamed_without_holding_the_dots_is_the_generation_in_memory() {
    let (scheme, model) = load(&model_value(Some("A")));
    for legs in streaming_groups() {
        for order in [1, 2] {
            let want = generated_in_memory(&model, &scheme, order, &legs);
            assert!(!want.is_empty(), "{legs:?} at order {order}");
            for threads in [1, 4] {
                // the DOTs `keep` was handed, by id; `keep` returns only the DOT's length
                let seen: Arc<Mutex<BTreeMap<String, String>>> = Arc::default();
                let record = Arc::clone(&seen);
                let mut heads: Vec<(GraphHead, usize)> = Vec::new();
                let group = for_each_graph_streamed(
                    &model,
                    &scheme,
                    &request(order, legs.clone()),
                    threads,
                    move |_, id, dot| {
                        let len = dot.len();
                        let mut seen = record.lock().unwrap();
                        if seen.insert(id.to_owned(), dot).is_some() {
                            return Err(GroupError::Dot(format!("{id} handed to keep twice")));
                        }
                        Ok(len)
                    },
                    &mut |head, len| {
                        heads.push((head, len));
                        Ok(())
                    },
                )
                .unwrap();
                let at = format!("{legs:?} at order {order} on {threads} threads");
                assert_eq!(group.per_loops.values().sum::<usize>(), want.len(), "{at}");
                let got: Vec<_> = heads
                    .iter()
                    .map(|(h, _)| {
                        (
                            h.id.clone(),
                            h.tuple.clone(),
                            h.loops,
                            h.position.clone(),
                            h.symmetry_factor,
                            h.sign,
                        )
                    })
                    .collect();
                let expected: Vec<_> = want
                    .iter()
                    .map(|r| (r.0.clone(), r.2.clone(), r.3, r.4.clone(), r.5, r.6))
                    .collect();
                assert_eq!(got, expected, "{at}");
                let seen = seen.lock().unwrap();
                assert_eq!(seen.len(), want.len(), "{at}");
                for (row, (head, len)) in want.iter().zip(&heads) {
                    assert_eq!(seen.get(&row.0), Some(&row.1), "{at}: the DOT of {}", row.0);
                    assert_eq!(*len, row.1.len(), "{at}: {}", head.id);
                    let graph = head.clone().with_dot(row.1.clone());
                    assert_eq!((&graph.id, &graph.dot), (&row.0, &row.1), "{at}");
                }
            }
        }
    }
    // a refusal of `keep` (on the last graph of the group) is the group's refusal, on every thread count
    let legs = Legs::Fields(vec!["G".into(), "G".into()]);
    let last = generated_in_memory(&model, &scheme, 2, &legs)
        .pop()
        .expect("graphs")
        .0;
    for threads in [1, 4] {
        let planted = last.clone();
        let err = for_each_graph_streamed(
            &model,
            &scheme,
            &request(2, legs.clone()),
            threads,
            move |_, id, _| {
                if id == planted {
                    Err(GroupError::Dot(format!("planted at {id}")))
                } else {
                    Ok(())
                }
            },
            &mut |_, ()| Ok(()),
        )
        .unwrap_err();
        assert!(
            matches!(&err, GroupError::Dot(text) if *text == format!("planted at {last}")),
            "{err} on {threads} threads"
        );
    }
}
