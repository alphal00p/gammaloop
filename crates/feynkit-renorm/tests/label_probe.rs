//! The occurrence-label carrier probe (`feynkit_renorm::label_probe`): the probe models of the run's component model
//! `model_order2_minimal.json` (the fixture of `rigid_su2`).
//!
//! - every probe model (baseline `B`, `L2-F`, `L2-W`; carrier 1's arms `L1-*` removed) loads in FeynKit, in the
//!   scheme's reader and passes `check_model`; per labelled rule rows x couplings with every label set to 1 equal
//!   the source matrix;
//! - the label table read back from each model: carrier 2, ids;
//! - the shared monomial `C1 g12 g34` of `S0_G_G_G_G` cancels in the source and in `B` and survives with labels in
//!   `L-F`, not in `L-W`;
//! - CONTROLS, refused by name: the ratio of `DeltaS1_G_G_G_G` planted as `-3/5`; a coupling that is not a rational
//!   multiple; a row in carrier 1's form `lab(<id>,dummy(n))` (refused by name by the label table, `carrier1_label`,
//!   and, in a DOT, by the checker, `index_tagged_label`).

use std::io::Read;

use feynkit_model::Model;
use feynkit_renorm::group_graphs::Scheme;
use feynkit_renorm::label_probe::{
    self, Carrier, Form, ProbeError, ProbeRule, ProbeSpec, check_rule_matrix, expanded_rule_value,
    label_table, labels_to_one, probe_model,
};
use serde_json::Value;
use symbolica::atom::{AtomCore, AtomView};

pub const S0: &str = "S0_G_G_G_G";
pub const DS1: &str = "DeltaS1_G_G_G_G";
pub const D1: &str = "Delta1_gh_G_Q1_Q1bar";

fn source_text() -> String {
    let gz: &[u8] = include_bytes!("fixtures/rigid_su2/model_order2_minimal.json.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    text
}

fn rules() -> Vec<ProbeRule> {
    vec![
        ProbeRule {
            rule: S0.into(),
            first_id: 101,
        },
        ProbeRule {
            rule: DS1.into(),
            first_id: 201,
        },
        ProbeRule {
            rule: D1.into(),
            first_id: 301,
        },
    ]
}

fn spec(carrier: Option<Carrier>, form: Form) -> ProbeSpec {
    ProbeSpec {
        carrier,
        form,
        rules: rules(),
    }
}

fn arms() -> Vec<(&'static str, ProbeSpec)> {
    vec![
        ("B", spec(None, Form::Factorised)),
        ("L2-F", spec(Some(Carrier::Bare), Form::Factorised)),
        ("L2-W", spec(Some(Carrier::Bare), Form::Written)),
    ]
}

fn terms(v: &symbolica::atom::Atom) -> usize {
    match v.as_view() {
        AtomView::Add(a) => a.get_nargs(),
        _ => 1,
    }
}

#[test]
fn probe_models_load_and_equal_the_source_matrix() {
    let text = source_text();
    let source: Value = serde_json::from_str(&text).unwrap();
    for (arm, s) in arms() {
        let m = probe_model(&text, &s).unwrap_or_else(|e| panic!("{arm}: {e}"));
        let probe: Value = serde_json::from_str(&m.text).unwrap();
        let scheme = Scheme::from_text(&m.text).unwrap_or_else(|e| panic!("{arm}: scheme: {e}"));
        let model = Model::from_json(&m.text).unwrap_or_else(|e| panic!("{arm}: FeynKit: {e}"));
        scheme
            .check_model(&model)
            .unwrap_or_else(|e| panic!("{arm}: check_model: {e}"));
        for r in [S0, DS1, D1] {
            check_rule_matrix(&source, &probe, r).unwrap_or_else(|e| panic!("{arm}: {e}"));
        }
        // everything else of the source is unchanged, value for value
        let others = |v: &Value| -> Vec<Value> {
            v["vertex_rules"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|r| ![S0, DS1, D1].contains(&r["name"].as_str().unwrap()))
                .cloned()
                .collect()
        };
        assert_eq!(others(&source), others(&probe), "{arm}");
        for key in ["particles", "couplings", "lorentz_structures", "parameters", "extensions", "orders"] {
            assert_eq!(source[key], probe[key], "{arm}: {key}");
        }
        let table = label_table(&probe).unwrap();
        match (arm, table) {
            ("B", None) => {}
            (_, Some(t)) => {
                assert_eq!(t.carrier, Carrier::Bare, "{arm}");
                let (s0, ds1) = if arm.ends_with('F') {
                    (vec![101, 102], vec![201, 202, 203])
                } else {
                    (vec![101, 102, 103], (201..=209).collect())
                };
                assert_eq!(t.rules[S0].ids, s0, "{arm}");
                assert_eq!(t.rules[DS1].ids, ds1, "{arm}");
                assert_eq!(t.rules[D1].ids, vec![301], "{arm}");
                assert_eq!(t.rules.len(), 3, "{arm}");
            }
            (a, t) => panic!("{a}: unexpected table {t:?}"),
        }
    }
    // the source itself has no label
    assert!(label_table(&source).unwrap().is_none());
}

/// Carrier 1's rows are refused by name (the carrier is frozen, carrier 2).
#[test]
fn carrier_one_rows_are_refused() {
    let text = source_text();
    let good = probe_model(&text, &spec(Some(Carrier::Bare), Form::Written)).unwrap().text;
    assert!(label_table(&serde_json::from_str(&good).unwrap()).unwrap().is_some());
    for (id, n) in [(101, 2), (301, 3)] {
        let bad = good.replace(&format!("lab({id})"), &format!("lab({id},dummy({n}))"));
        assert_ne!(bad, good);
        match label_table(&serde_json::from_str(&bad).unwrap()) {
            Err(e @ ProbeError::LabelRow { .. }) => {
                assert!(e.to_string().contains("carrier1_label"), "{e}");
                println!("refused: {e}");
            }
            other => panic!("lab({id},dummy({n})) not refused: {other:?}"),
        }
    }
}

/// The shared monomial of the four-gluon vertex.
#[test]
fn factorised_rows_keep_the_shared_monomial_with_labels() {
    let text = source_text();
    let source: Value = serde_json::from_str(&text).unwrap();
    let get = |s: ProbeSpec| -> Value { serde_json::from_str(&probe_model(&text, &s).unwrap().text).unwrap() };
    let b = get(spec(None, Form::Factorised));
    let lf = get(spec(Some(Carrier::Bare), Form::Factorised));
    let lw = get(spec(Some(Carrier::Bare), Form::Written));
    let mj = expanded_rule_value(&source, S0, true).unwrap();
    let vb = expanded_rule_value(&b, S0, true).unwrap();
    let vlw = expanded_rule_value(&lw, S0, true).unwrap();
    let vlf = expanded_rule_value(&lf, S0, true).unwrap();
    assert_eq!(terms(&mj), 6, "{mj}");
    assert_eq!(terms(&vb), 6, "{vb}");
    assert!((mj.clone() - vb.clone()).expand().is_zero());
    assert_eq!(terms(&vlw), 6, "{vlw}");
    assert_eq!(terms(&vlf), 8, "{vlf}");
    assert!((labels_to_one(&vlf) - mj.clone()).expand().is_zero());
    assert!((labels_to_one(&vlw) - mj.clone()).expand().is_zero());
    // the surviving monomial: C1 * Metric(1,2) Metric(3,4), with lab(101) and lab(102)
    let c1g: Vec<symbolica::atom::Atom> =
        ["f(-1,2,1)", "f(-1,4,3)", "Metric(idx(1,1),idx(1,2))", "Metric(idx(1,3),idx(1,4))"]
            .iter()
            .map(|t| label_probe::parse_ufo(t).unwrap())
            .collect();
    let pick = |v: &symbolica::atom::Atom| -> Vec<String> {
        let AtomView::Add(a) = v.as_view() else { return vec![] };
        a.iter()
            .filter(|t| {
                let q = c1g.iter().fold(t.to_owned(), |q, f| q / f.clone());
                !q.contains_symbol(symbolica::symbol!("UFO::f"))
                    && !q.contains_symbol(symbolica::symbol!("UFO::Metric"))
            })
            .map(|t| t.to_string())
            .collect()
    };
    assert!(pick(&mj).is_empty(), "{:?}", pick(&mj));
    assert!(pick(&vb).is_empty(), "{:?}", pick(&vb));
    assert!(pick(&vlw).is_empty(), "{:?}", pick(&vlw));
    let survived = pick(&vlf);
    assert_eq!(survived.len(), 2, "{survived:?}");
    assert!(survived.iter().any(|t| t.contains("lab(101)")) && survived.iter().any(|t| t.contains("lab(102)")));
}

#[test]
fn control_planted_ratio_is_refused() {
    let text = source_text();
    let source: Value = serde_json::from_str(&text).unwrap();
    let m = probe_model(&text, &spec(Some(Carrier::Bare), Form::Factorised)).unwrap();
    assert!(m.text.contains("(-5/3)"), "the factorised DeltaS1 rows carry -5/3");
    let planted = m.text.replace("(-5/3)", "(-3/5)");
    let probe: Value = serde_json::from_str(&planted).unwrap();
    match check_rule_matrix(&source, &probe, DS1) {
        Err(ProbeError::MatrixMismatch { rule, .. }) => assert_eq!(rule, DS1),
        other => panic!("planted -3/5 not refused: {other:?}"),
    }
    // the other rules still pass
    check_rule_matrix(&source, &probe, S0).unwrap();
}

#[test]
fn control_not_factorisable_is_refused() {
    let text = source_text();
    let mut source: Value = serde_json::from_str(&text).unwrap();
    for c in source["couplings"].as_array_mut().unwrap() {
        if c["name"] == "GC_220" {
            c["expression"] = Value::String("(5/12)*1𝑖*(g_s)^(3)*(pi)^(-2)".into());
        }
    }
    let bad = serde_json::to_string(&source).unwrap();
    match probe_model(&bad, &spec(None, Form::Factorised)) {
        Err(ProbeError::NotFactorisable { rule, coupling, reference, .. }) => {
            assert_eq!((rule.as_str(), coupling.as_str(), reference.as_str()), (DS1, "GC_220", "GC_219"));
        }
        other => panic!("not refused: {other:?}"),
    }
    // the written form does not factorise and is accepted
    probe_model(&bad, &spec(Some(Carrier::Bare), Form::Written)).unwrap();
}

// ---------------------------------------------------------------------------------------------------------------------
// The rewrite in `group_graphs::for_each_graph` and the DOT checker
// ---------------------------------------------------------------------------------------------------------------------

mod rewrite {
    use super::*;
    use std::sync::Arc;

    use feynkit_graph::{FeynmanDiagram, NumeratorInterface, VertexId};
    use feynkit_renorm::group_graphs::{GroupRequest, Legs, dot, generate_group};
    use feynkit_renorm::label_probe::{LabelTable, NO_REWRITE_STAMP, check_dot, label_symbol};
    use symbolica::atom::{Atom, FunctionBuilder};

    fn load(text: &str) -> (Scheme, Arc<Model>) {
        let scheme = Scheme::from_text(text).unwrap();
        let model = Model::from_json(text).unwrap();
        scheme.check_model(&model).unwrap();
        (scheme, Arc::new(model))
    }

    fn g_g(scheme: &Scheme, model: &Arc<Model>) -> Vec<(String, String)> {
        let request = GroupRequest {
            order: 2,
            legs: Legs::Particles(vec!["G".into(), "G".into()]),
            empty_reason: None,
            one_particle_irreducible: true,
        };
        generate_group(model, scheme, &request)
            .unwrap()
            .graphs
            .into_iter()
            .map(|g| (g.id, g.dot))
            .collect()
    }

    fn rules_at(dot_text: &str) -> Vec<(i64, String)> {
        let g = dot::parse(dot_text).unwrap();
        g.nodes
            .iter()
            .filter_map(|(_, at)| Some((at.get("id")?.parse().ok()?, at.get("interaction")?.clone())))
            .collect()
    }

    fn kind(e: ProbeError) -> &'static str {
        match e {
            ProbeError::Check { kind, .. } => kind,
            other => panic!("not a checker refusal: {other}"),
        }
    }

    /// Replace vertex numerators of a DOT through FeynKit (the graph numerator rebuilt as the product).
    fn edit(model: &Arc<Model>, text: &str, f: &dyn Fn(usize, Atom) -> Atom) -> String {
        let d = FeynmanDiagram::from_dot(model.clone(), text).unwrap();
        let name = d.name().to_owned();
        let mut changed = Vec::new();
        for (v, vertex) in d.vertices() {
            let (expr, interface) = NumeratorInterface::export(&vertex.numerator);
            let new = f(v.0, expr.clone());
            if new != expr {
                changed.push((v, NumeratorInterface::admit(new, interface).unwrap()));
            }
        }
        let d = d.with_numerator_fragments(changed, std::iter::empty()).unwrap();
        dot::set_graph_name(&d.to_dot().unwrap(), &name).unwrap()
    }

    fn lab(id: i64, v: i64) -> Atom {
        FunctionBuilder::new(label_symbol()).add_arg(Atom::num(id)).add_arg(Atom::num(v)).finish()
    }

    fn table_of(scheme: &Scheme) -> &LabelTable {
        scheme.labels.as_ref().unwrap()
    }

    #[test]
    fn every_carrier_rewritten_and_checked_on_g_g() {
        let text = source_text();
        let (s0, m0) = load(&text);
        let base = g_g(&s0, &m0);
        assert_eq!(base.len(), 137);
        assert!(base.iter().all(|(_, d)| !d.contains("lab(")));
        for (arm, s) in arms().into_iter().filter(|(a, _)| *a != "B") {
            let m = probe_model(&text, &s).unwrap();
            let (scheme, model) = load(&m.text);
            let graphs = g_g(&scheme, &model);
            assert_eq!(graphs.len(), 137, "{arm}");
            let mut occurrences = 0;
            for (id, d) in &graphs {
                assert!(!id.contains(NO_REWRITE_STAMP));
                let found = check_dot(d, &model, scheme.labels.as_ref(), false).unwrap();
                let labelled = rules_at(d)
                    .iter()
                    .filter(|(_, r)| table_of(&scheme).rules.contains_key(r))
                    .count();
                assert_eq!(found.occurrences.len(), labelled, "{arm} {id}");
                occurrences += labelled;
            }
            // 13 graphs with S0 (two with two occurrences) and one with DeltaS1
            assert_eq!(occurrences, 13 + 2 + 1, "{arm}");
        }
    }

    #[test]
    fn controls_rewrite_skipped_is_refused() {
        let text = source_text();
        for (carrier, form, expected) in [(Carrier::Bare, Form::Written, "one_argument_label")] {
            let m = probe_model(&text, &spec(Some(carrier), form)).unwrap();
            let (mut scheme, model) = load(&m.text);
            scheme.label_rewrite_off = true;
            let graphs = g_g(&scheme, &model);
            let table = scheme.labels.clone().unwrap();
            let mut seen = 0;
            for (id, d) in &graphs {
                assert!(id.starts_with(NO_REWRITE_STAMP), "{id}");
                // the stamp alone is refused
                assert_eq!(kind(check_dot(d, &model, Some(&table), false).unwrap_err()), "rewrite_off_stamp");
                let labelled = rules_at(d).iter().any(|(_, r)| table.rules.contains_key(r));
                if labelled {
                    seen += 1;
                    assert_eq!(kind(check_dot(d, &model, Some(&table), true).unwrap_err()), expected, "{id}");
                } else {
                    check_dot(d, &model, Some(&table), true).unwrap();
                }
            }
            assert!(seen >= 13, "{carrier:?}: {seen}");
        }
    }

    /// A DOT whose label is in carrier 1's form is refused by name by the DOT checker.
    #[test]
    fn control_a_dot_label_in_carrier_one_form_is_refused() {
        let text = source_text();
        let m = probe_model(&text, &spec(Some(Carrier::Bare), Form::Written)).unwrap();
        let (scheme, model) = load(&m.text);
        let table = scheme.labels.clone().unwrap();
        let graphs = g_g(&scheme, &model);
        let (id, d) = graphs
            .iter()
            .find(|(_, d)| rules_at(d).iter().any(|(_, r)| r == S0))
            .unwrap();
        let a = rules_at(d).iter().find(|(_, r)| r == S0).unwrap().0;
        check_dot(d, &model, Some(&table), false).unwrap();
        let carrier1 = label_probe::parse_ufo("lab(101,dummy(1))").unwrap();
        let bad = edit(&model, d, &|v, e| {
            if v as i64 == a {
                e.replace(lab(101, a).to_pattern()).with(carrier1.to_pattern())
            } else {
                e
            }
        });
        assert_ne!(&bad, d);
        assert_eq!(kind(check_dot(&bad, &model, Some(&table), false).unwrap_err()), "index_tagged_label", "{id}");
    }

    #[test]
    fn controls_shared_integer_dropped_and_moved_labels_are_refused() {
        let text = source_text();
        let m = probe_model(&text, &spec(Some(Carrier::Bare), Form::Written)).unwrap();
        let (scheme, model) = load(&m.text);
        let table = scheme.labels.clone().unwrap();
        let graphs = g_g(&scheme, &model);
        // a graph with two four-gluon vertices
        let (id, d) = graphs
            .iter()
            .find(|(_, d)| rules_at(d).iter().filter(|(_, r)| r == S0).count() == 2)
            .unwrap();
        let s0: Vec<i64> = rules_at(d).iter().filter(|(_, r)| r == S0).map(|(v, _)| *v).collect();
        let (a, b) = (s0[0], s0[1]);
        check_dot(d, &model, Some(&table), false).unwrap();
        // two occurrences given one integer: b's labels name a
        let shared = edit(&model, d, &|v, e| {
            if v as i64 == b {
                (101..=103).fold(e, |e, i| e.replace(lab(i, b).to_pattern()).with(lab(i, a)))
            } else {
                e
            }
        });
        assert_eq!(kind(check_dot(&shared, &model, Some(&table), false).unwrap_err()), "shared_integer", "{id}");
        // a graph with one four-gluon vertex and another rule's vertex
        let (id, d) = graphs
            .iter()
            .find(|(_, d)| {
                let r = rules_at(d);
                r.iter().filter(|(_, x)| x == S0).count() == 1 && r.iter().any(|(_, x)| !table.rules.contains_key(x))
            })
            .unwrap();
        let a = rules_at(d).iter().find(|(_, r)| r == S0).map(|(v, _)| *v).unwrap();
        let other = rules_at(d).iter().find(|(_, r)| !table.rules.contains_key(r)).map(|(v, _)| *v).unwrap();
        check_dot(d, &model, Some(&table), false).unwrap_or_else(|e| panic!("{id}: {e}"));
        // one label dropped at one occurrence
        let dropped = edit(&model, d, &|v, e| {
            if v as i64 == a {
                e.replace(lab(102, a).to_pattern()).with(Atom::num(1))
            } else {
                e
            }
        });
        assert_eq!(kind(check_dot(&dropped, &model, Some(&table), false).unwrap_err()), "missing_label");
        // a label moved to another rule's vertex
        let moved = edit(&model, d, &|v, e| {
            if v as i64 == a {
                e.replace(lab(103, a).to_pattern()).with(Atom::num(1))
            } else if v as i64 == other {
                e * lab(103, other)
            } else {
                e
            }
        });
        assert_eq!(kind(check_dot(&moved, &model, Some(&table), false).unwrap_err()), "label_elsewhere");
        // a label of the right rule naming another vertex
        let wrong = edit(&model, d, &|v, e| {
            if v as i64 == a {
                e.replace(lab(101, a).to_pattern()).with(lab(101, other))
            } else {
                e
            }
        });
        assert_eq!(kind(check_dot(&wrong, &model, Some(&table), false).unwrap_err()), "wrong_vertex");
        let _ = VertexId(0);
    }
}
