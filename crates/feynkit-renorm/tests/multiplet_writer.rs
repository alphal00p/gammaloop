//! The multiplet design's models written by the port's writer and rung M1:
//!
//! * the three index layouts (multiplet; component with colour declared;
//!   multiplet with colour native) written from the store the run's component
//!   model MJ was written from, each in the basis form, the exact-rank form and
//!   the default, pass `validate` and `admit_for_run`;
//! * each, expanded over the components with its declared values, equals MJ
//!   rule by rule (rung M1): every rule of MJ paired and equal, or zero by its
//!   own value and unpaired; the derived signs of MJ's colour heads against
//!   the declared ones are `f = -fG`, `d = +dG`;
//! * the component layout of the same store is MJ itself, table for table.

mod index_model_support;

use std::{collections::BTreeSet, io::Read};

use feynkit_renorm::{
    index_model::{Qi, admit_for_run, validate},
    multiplet_check::m1,
    spec::Model,
    store::OrderStore,
    writer::{
        WrittenModel,
        index_rules::{RowForm, directions, finish, layout_options},
        insertion_model,
    },
};
use index_model_support::mj;
use serde_json::Value;

/// The verified order-1 store MJ was written from (`multiplet/...json.gz`).
fn store(m: &Model) -> OrderStore {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet/sm_one_family_store_T2_verified.json.gz"),
    )
    .expect("store fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    OrderStore::from_json(m, &text).expect("the store")
}

fn write(m: &Model, layout: &str) -> WrittenModel {
    insertion_model(m, &store(m), &layout_options(m, layout).unwrap()).expect("written")
}

fn as_value(doc: &feynkit_renorm::store::json::Json) -> Value {
    serde_json::from_str(&doc.dumps(Some(1), false)).unwrap()
}

#[test]
fn directions_take_an_independent_subset_and_exact_coordinates() {
    let q = |n: i64| Qi::int(n);
    // v2 = v0 - v1 (a Jacobi-like dependence), v3 = i v0
    let v0 = vec![q(1), q(0), q(2)];
    let v1 = vec![q(0), q(1), q(1)];
    let v2 = vec![q(1), q(-1), q(1)];
    let v3 = vec![Qi::i(), q(0), Qi::i().mul(&q(2))];
    let (chosen, coords) = directions(&[v0, v1, v2, v3]);
    assert_eq!(chosen, vec![0, 1]);
    assert_eq!(coords[2], vec![q(1), q(-1)]);
    assert_eq!(coords[3], vec![Qi::i(), q(0)]);
}

#[test]
fn m1_of_the_component_model_against_itself() {
    let spec = Model::builtin("sm_one_family").unwrap();
    let j = mj();
    let r = m1(&spec, &j, &j).unwrap();
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert_eq!((r.mj_rules, r.mj_covered), (933, 933));
    // The report of `m1` states `pi` alone, if anything
    assert!(
        r.statement
            .is_none_or(|s| s == feynkit_renorm::closed_list::PI_STATEMENT),
        "{:?}",
        r.statement
    );
}

#[test]
fn the_component_layout_is_the_run_s_component_model() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = Model::builtin("sm_one_family").unwrap();
    let w = write(&m, "component");
    let doc = as_value(&w.document);
    let j = mj();
    for k in [
        "particles",
        "propagators",
        "lorentz_structures",
        "couplings",
        "vertex_rules",
        "parameters",
        "orders",
        "gauge_groups",
    ] {
        assert_eq!(doc[k], j[k], "table {k} differs from MJ");
    }
}

fn layout_passes(which: &str) {
    let m = Model::builtin("sm_one_family").unwrap();
    let j = mj();
    // expected rules of rank above 1, per layout
    let gggg = [
        "S0_G_G_G_G",
        "deltaS1_G_G_G_G",
        "DeltaS1_G_G_G_G",
        "bd_DeltaS1_G_G_G_gh_G",
    ];
    let wwww = [
        "S0_W_W_W_W",
        "deltaS1_W_W_W_W",
        "DeltaS1_W_W_W_W",
        "bd_DeltaS1_W_W_W_gh_W",
    ];
    for (layout, above) in [
        (
            "multiplet",
            gggg.iter().chain(&wwww).copied().collect::<BTreeSet<_>>(),
        ),
        ("component_colour", gggg.iter().copied().collect()),
        ("fallback", wwww.iter().copied().collect()),
    ] {
        if layout != which {
            continue;
        }
        let w = write(&m, layout);
        let pending = w.index.clone().expect("index data");
        for form in [RowForm::Basis, RowForm::ExactRank, RowForm::Default] {
            let fin = finish(&m, &w.document, &pending, form).unwrap();
            let evanescent: BTreeSet<String> = w
                .written
                .iter()
                .filter(|e| {
                    e.role == feynkit_renorm::store::Role::Breaking
                        || e.bookkeeping == feynkit_renorm::store::Bookkeeping::B
                })
                .map(|e| e.name.clone())
                .collect();
            feynkit_renorm::writer::index_rules::check_minimal(&fin.document, &evanescent)
                .unwrap_or_else(|e| panic!("{layout} {}: {e}", form.name()));
            let doc = as_value(&fin.document);
            validate(&doc).unwrap_or_else(|e| panic!("{layout} {}: {e}", form.name()));
            admit_for_run(&doc).unwrap_or_else(|e| panic!("{layout} {}: {e}", form.name()));
            let ranked: BTreeSet<&str> = fin
                .table
                .iter()
                .filter(|l| l.rank > 1)
                .map(|l| l.rule.as_str())
                .collect();
            assert_eq!(ranked, above, "{layout}: the rules of rank above 1");
            let r = m1(&m, &j, &doc).unwrap();
            assert!(
                r.failures.is_empty(),
                "{layout} {}: {:?}",
                form.name(),
                r.failures
            );
            assert_eq!(r.mj_covered + r.mj_zero_unpaired.len(), 933);
            if layout != "fallback" {
                assert_eq!(r.colour_signs, (Some(-1), Some(1)), "derived colour signs");
                assert_eq!(r.mj_zero_unpaired.len(), 10);
            } else {
                assert_eq!(r.mj_covered, 933);
            }
            println!(
                "{layout} {}: {} rules, M1 {} + {} zero of {}, {} values",
                form.name(),
                r.model_rules,
                r.mj_covered,
                r.mj_zero_unpaired.len(),
                r.mj_rules,
                r.values
            );
        }
    }
}

#[test]
fn the_multiplet_layout_passes_the_schema_and_rung_m1() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    layout_passes("multiplet");
}

#[test]
fn the_component_layout_with_colour_declared_passes_the_schema_and_rung_m1() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    layout_passes("component_colour");
}

#[test]
fn the_fallback_layout_passes_the_schema_and_rung_m1() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    layout_passes("fallback");
}

// ------------------------------------------------------------------------------ planted controls

fn rule_mut<'a>(doc: &'a mut Value, name: &str) -> &'a mut Value {
    doc["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|r| r["name"] == name)
        .unwrap_or_else(|| panic!("no rule {name}"))
}

fn block_rows<'a>(doc: &'a mut Value, name: &str) -> &'a mut Vec<Value> {
    doc.pointer_mut(&format!(
        "/extensions/hepkit_renorm/index_model/rules/{name}/rows"
    ))
    .and_then(Value::as_array_mut)
    .unwrap_or_else(|| panic!("no rows of {name}"))
}

fn m1_failures(m: &Model, j: &Value, doc: &Value) -> Vec<String> {
    m1(m, j, doc)
        .map(|r| r.failures)
        .unwrap_or_else(|e| vec![e])
}

/// The SU(2) group of a model written with explicit tables (exact entries).
fn su2_explicit(doc: &mut Value, flip_sigma2: bool, flip_eps: bool) {
    let b = doc
        .pointer_mut("/extensions/hepkit_renorm/index_model")
        .unwrap();
    for g in b["groups"].as_array_mut().unwrap() {
        if g["name"] == "W" {
            g["kind"] = serde_json::json!("explicit");
            g.as_object_mut().unwrap().remove("n");
        }
    }
    let s2 = if flip_sigma2 {
        serde_json::json!([["0", "1/2*i"], ["-1/2*i", "0"]])
    } else {
        serde_json::json!([["0", "-1/2*i"], ["1/2*i", "0"]])
    };
    let t = serde_json::json!([
        [["0", "1/2"], ["1/2", "0"]],
        s2,
        [["1/2", "0"], ["0", "-1/2"]]
    ]);
    let e = |a: usize, b: usize, c: usize| -> i64 {
        let s = [a, b, c];
        if s[0] == s[1] || s[1] == s[2] || s[0] == s[2] {
            0
        } else if (s[0], s[1], s[2]) == (0, 1, 2)
            || (s[0], s[1], s[2]) == (1, 2, 0)
            || (s[0], s[1], s[2]) == (2, 0, 1)
        {
            1
        } else {
            -1
        }
    };
    let sign = if flip_eps { -1 } else { 1 };
    let eps: Vec<Vec<Vec<i64>>> = (0..3)
        .map(|a| {
            (0..3)
                .map(|b| (0..3).map(|c| sign * e(a, b, c)).collect())
                .collect()
        })
        .collect();
    let v = &mut b["values"]["sm_one_family"];
    v["TW"] = serde_json::json!({"entries": t});
    v["epsA"] = serde_json::json!({"entries": eps});
    v["epsF"] = serde_json::json!({"entries": [[0, 1], [-1, 0]]});
    v["epsFb"] = serde_json::json!({"entries": [[0, 1], [-1, 0]]});
}

#[test]
fn planted_controls_fire() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = Model::builtin("sm_one_family").unwrap();
    let j = mj();
    let w = write(&m, "multiplet");
    let pending = w.index.clone().unwrap();
    let basis = as_value(
        &finish(&m, &w.document, &pending, RowForm::Basis)
            .unwrap()
            .document,
    );
    let exact = as_value(
        &finish(&m, &w.document, &pending, RowForm::ExactRank)
            .unwrap()
            .document,
    );
    let default = as_value(
        &finish(&m, &w.document, &pending, RowForm::Default)
            .unwrap()
            .document,
    );
    // positive control: the SU(2) tables as exact entries are the builtin ones
    let mut ok = basis.clone();
    su2_explicit(&mut ok, false, false);
    validate(&ok).expect("explicit SU(2) tables validate");
    assert!(
        m1_failures(&m, &j, &ok).is_empty(),
        "explicit SU(2) tables pass M1"
    );
    // (1) one sign of a generator changed: refused by the commutator, and M1 fails
    let mut p = basis.clone();
    su2_explicit(&mut p, true, false);
    let e = validate(&p).unwrap_err();
    println!("PLANT generator sign: validate refuses: {e}");
    assert_eq!(e.name(), "commutator");
    let f = m1_failures(&m, &j, &p);
    println!(
        "PLANT generator sign: M1 fails on {} comparisons, first {:?}",
        f.len(),
        f.first()
    );
    assert!(!f.is_empty());
    // (2a) the sign of fG flipped in the colour translation (the printed networks): M1 fails; the
    // values are untouched, so the commutator check passes (it tests the declared values, not a
    // translation)
    let mut p = basis.clone();
    let names: Vec<String> = p
        .pointer("/extensions/hepkit_renorm/index_model/rules")
        .unwrap()
        .as_object()
        .unwrap()
        .keys()
        .cloned()
        .collect();
    let mut flipped = 0;
    for n in &names {
        for row in block_rows(&mut p, n).iter_mut() {
            let net = row["network"].as_str().unwrap().to_owned();
            if net.contains("fG(") {
                row["network"] = serde_json::json!(
                    format!("-({net})")
                        .replace("-(", "-1*(")
                        .replace("-1*(", "(-1)*(")
                );
                flipped += 1;
            }
        }
    }
    let parsed = validate(&p);
    println!(
        "PLANT fG sign in the networks ({flipped} rows): validate {:?}",
        parsed
            .as_ref()
            .map(|_| "accepts")
            .map_err(|e| e.to_string())
    );
    let f = m1_failures(&m, &j, &p);
    println!(
        "PLANT fG sign in the networks: M1 fails on {} comparisons, first {:?}",
        f.len(),
        f.first()
    );
    assert!(flipped > 0 && !f.is_empty());
    assert!(f.iter().any(|x| x.starts_with("S0_G_G_G ")), "{f:?}");
    // (2b) the translation's sign in the VALUES of a structure tensor (SU(2): exact
    // entries; SU(3)'s table is not rational, lambda_8): commutator and M1 both fire
    let mut p = basis.clone();
    su2_explicit(&mut p, false, true);
    let e = validate(&p).unwrap_err();
    println!("PLANT structure tensor sign (values): validate refuses: {e}");
    assert_eq!(e.name(), "commutator");
    let f = m1_failures(&m, &j, &p);
    println!(
        "PLANT structure tensor sign (values): M1 fails on {} comparisons, first {:?}",
        f.len(),
        f.first()
    );
    assert!(!f.is_empty());
    // (3) one hypercharge changed: refused by the grading check at a rule holding Q
    let mut p = basis.clone();
    p.pointer_mut("/extensions/hepkit_renorm/index_model/gradings")
        .unwrap()
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|g| g["name"] == "Y")
        .unwrap()["charges"]["Q"] = serde_json::json!("1/3");
    let e = validate(&p).unwrap_err();
    println!("PLANT hypercharge of Q: validate refuses: {e}");
    assert!(e.to_string().contains("Q"), "{e}");
    // (4) one row dropped from a multi-row rule: M1 fails (both four-vector rules)
    for (doc, rule) in [(&basis, "S0_W_W_W_W"), (&default, "S0_G_G_G_G")] {
        let mut p = doc.clone();
        let r = rule_mut(&mut p, rule);
        r["color_structures"].as_array_mut().unwrap().pop();
        r["couplings"].as_array_mut().unwrap().pop();
        let rows = block_rows(&mut p, rule);
        rows.pop();
        let n = rows.len();
        if n == 1 {
            rows[0]["label"] = Value::Null;
            rule_mut(&mut p, rule)["color_structures"] = serde_json::json!(["1"]);
        }
        if let Some(x) = p.pointer_mut(&format!(
            "/extensions/hepkit_renorm/index_model/rules/{rule}/rank"
        )) {
            *x = serde_json::json!(n);
        }
        println!(
            "PLANT one row of {rule} dropped: validate {:?}",
            validate(&p).map(|_| "accepts").map_err(|e| e.to_string())
        );
        let f = m1_failures(&m, &j, &p);
        println!(
            "PLANT one row of {rule} dropped: M1 fails on {} comparisons, first {:?}",
            f.len(),
            f.first()
        );
        assert!(
            f.iter().any(|x| x.starts_with(&format!("{rule} "))),
            "{f:?}"
        );
    }
    // (5) one coefficient changed in one row form only: same_rule between the two
    // forms fails for that rule only (positive control: every other rule agrees)
    let vb = validate(&basis).unwrap();
    let ve = validate(&exact).unwrap();
    let rules: Vec<String> = vb.rule_legs.keys().cloned().collect();
    for r in &rules {
        if basis
            .pointer(&format!("/extensions/hepkit_renorm/index_model/rules/{r}"))
            .is_some()
        {
            assert!(
                feynkit_renorm::index_model::same_rule(&vb, r, &ve, r).unwrap(),
                "{r}: the two forms differ"
            );
        }
    }
    let mut p = exact.clone();
    let target = "DeltaS1_W_W_W_W";
    let g = rule_mut(&mut p, target)["couplings"][0]
        .as_array()
        .unwrap()
        .iter()
        .find_map(|x| x.as_str().map(str::to_owned))
        .unwrap();
    let cs = p["couplings"].as_array_mut().unwrap();
    let mut planted = cs.iter().find(|c| c["name"] == g.as_str()).unwrap().clone();
    planted["name"] = serde_json::json!("GC_planted");
    planted["expression"] =
        serde_json::json!(format!("(2)*({})", planted["expression"].as_str().unwrap()));
    if let Some(t) = planted["laurent"]["terms"].as_object_mut() {
        for v in t.values_mut() {
            *v = serde_json::json!(format!("(2)*({})", v.as_str().unwrap()));
        }
    }
    cs.push(planted);
    let row0 = rule_mut(&mut p, target)["couplings"][0]
        .as_array_mut()
        .unwrap();
    for x in row0.iter_mut() {
        if x.as_str() == Some(g.as_str()) {
            *x = serde_json::json!("GC_planted");
            break;
        }
    }
    let vp = validate(&p).expect("the planted form is still a valid model");
    assert!(!feynkit_renorm::index_model::same_rule(&vb, target, &vp, target).unwrap());
    println!(
        "PLANT one coefficient of {target} changed in the exact-rank form only: same_rule refuses"
    );
    // (6) the component model's dependent colour rows of the four-gluon vertex
    // (three f f products, dependent by the Jacobi identity) written as three
    // label rows: refused by validate (the physics is MJ's: M1 passes)
    let mut p = basis.clone();
    let mjr = j["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["name"] == "S0_G_G_G_G")
        .unwrap()
        .clone();
    let mut lnames = Vec::new();
    for l in mjr["lorentz_structures"].as_array().unwrap() {
        let rec = j["lorentz_structures"]
            .as_array()
            .unwrap()
            .iter()
            .find(|x| x["name"] == *l)
            .unwrap()
            .clone();
        let mut rec = rec;
        let n = format!("MJ_{}", l.as_str().unwrap());
        rec["name"] = serde_json::json!(n.clone());
        p["lorentz_structures"].as_array_mut().unwrap().push(rec);
        lnames.push(n);
    }
    let mut cmat = Vec::new();
    for row in mjr["couplings"].as_array().unwrap() {
        let mut out = Vec::new();
        for c in row.as_array().unwrap() {
            match c.as_str() {
                None => out.push(Value::Null),
                Some(c) => {
                    let mut rec = j["couplings"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .find(|x| x["name"] == c)
                        .unwrap()
                        .clone();
                    let n = format!("MJ_{c}");
                    rec["name"] = serde_json::json!(n.clone());
                    if !p["couplings"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .any(|x| x["name"] == n.as_str())
                    {
                        p["couplings"].as_array_mut().unwrap().push(rec);
                    }
                    out.push(serde_json::json!(n));
                }
            }
        }
        cmat.push(Value::Array(out));
    }
    // MJ's rows f(-1,2,1)*f(-1,4,3), ...: UFO f(a,b,c) = -fG(a,b,c) (derived above), a
    // product of two keeps its sign
    let mut rows = Vec::new();
    let mut labs = Vec::new();
    for (k, c) in mjr["color_structures"]
        .as_array()
        .unwrap()
        .iter()
        .enumerate()
    {
        let text = c.as_str().unwrap();
        let net = text
            .split('*')
            .map(|f| {
                let args: Vec<String> = f
                    .trim_start_matches("f(")
                    .trim_end_matches(')')
                    .split(',')
                    .map(|a| {
                        let n: i64 = a.parse().unwrap();
                        if n < 0 {
                            format!("sum({})", -n)
                        } else {
                            format!("leg({n})")
                        }
                    })
                    .collect();
                format!("fG({})", args.join(","))
            })
            .collect::<Vec<_>>()
            .join("*");
        let id = 9001 + k as u64;
        rows.push(serde_json::json!({"label": id, "network": net}));
        labs.push(serde_json::json!(format!("lab({id})")));
    }
    let n = rows.len();
    *block_rows(&mut p, "S0_G_G_G_G") = rows;
    *p.pointer_mut("/extensions/hepkit_renorm/index_model/rules/S0_G_G_G_G/rank")
        .unwrap() = serde_json::json!(n);
    let r = rule_mut(&mut p, "S0_G_G_G_G");
    r["color_structures"] = Value::Array(labs);
    r["lorentz_structures"] = serde_json::json!(lnames);
    r["couplings"] = Value::Array(cmat);
    assert!(
        m1_failures(&m, &j, &p).is_empty(),
        "the dependent rows are MJ's physics"
    );
    let e = validate(&p).unwrap_err();
    println!("PLANT the component model's dependent colour rows: validate refuses: {e}");
    assert!(
        matches!(e.name(), "dependent_directions" | "over_complete_shape"),
        "{e}"
    );
}

#[test]
fn planted_controls_of_m2_m3_m4_fire() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    use feynkit_renorm::multiplet_check::{m2_m3, m4, o4};
    let m = Model::builtin("sm_one_family").unwrap();
    let j = mj();
    let w = write(&m, "multiplet");
    let pending = w.index.clone().unwrap();
    let basis = as_value(
        &finish(&m, &w.document, &pending, RowForm::Basis)
            .unwrap()
            .document,
    );
    // positive controls on the model as written
    let r = m2_m3(&m, &basis).unwrap();
    assert!(r.failures.is_empty(), "{:?}", r.failures);
    assert!(r.rows > 300 && r.identities > 400);
    let (n, f) = o4(&m, &basis, &j).unwrap();
    assert!(f.is_empty() && n > 50, "{f:?}");
    let r4 = m4(&m, &basis, None).unwrap();
    assert!(r4.failures.is_empty(), "{:?}", r4.failures);
    assert_eq!(r4.fermion_sign, -1);
    // M2: one row network replaced by a non-invariant one (a declared tensor on
    // W.A^3 with the values of eps^{abc} except eps^{123} = 2)
    let mut p = basis.clone();
    {
        let b = p
            .pointer_mut("/extensions/hepkit_renorm/index_model")
            .unwrap();
        b["tensors"].as_array_mut().unwrap().push(serde_json::json!(
            {"name": "Xnon", "slots": ["W.A", "W.A", "W.A"]}
        ));
        b["values"]["sm_one_family"]["Xnon"] = serde_json::json!({"entries": [
            [[0, 0, 0], [0, 0, 2], [0, -1, 0]],
            [[0, 0, -1], [0, 0, 0], [1, 0, 0]],
            [[0, 1, 0], [-1, 0, 0], [0, 0, 0]]
        ]});
    }
    let row0 = &mut block_rows(&mut p, "S0_W_W_W_W")[0];
    let net = row0["network"].as_str().unwrap().to_owned();
    let planted = net.replacen("epsA(", "Xnon(", 1);
    assert_ne!(net, planted, "the row {net} has no epsA");
    row0["network"] = serde_json::json!(planted);
    let r = m2_m3(&m, &p).unwrap();
    println!(
        "PLANT a non-invariant row of S0_W_W_W_W: M2 {:?}",
        r.failures
    );
    assert!(
        r.failures
            .iter()
            .any(|x| x.starts_with("M2 S0_W_W_W_W row 0"))
    );
    // M3: a generator scaled by 2; the structure tensor's normalisation wrong
    for (what, scale_t, scale_f) in [("generator x 2", 2, 1), ("structure tensor x 2", 1, 2)] {
        let mut p = basis.clone();
        su2_explicit(&mut p, false, false);
        let v = p
            .pointer_mut("/extensions/hepkit_renorm/index_model/values/sm_one_family")
            .unwrap();
        let scale = |x: &mut Value, k: i64| {
            fn walk(x: &mut Value, k: i64) {
                match x {
                    Value::Array(a) => a.iter_mut().for_each(|y| walk(y, k)),
                    Value::Number(n) => *x = serde_json::json!(n.as_i64().unwrap() * k),
                    Value::String(s) => *x = serde_json::json!(format!("{k}*({s})")),
                    _ => {}
                }
            }
            walk(x, k)
        };
        scale(&mut v["TW"]["entries"], scale_t);
        scale(&mut v["epsA"]["entries"], scale_f);
        let r = m2_m3(&m, &p).unwrap();
        let m3: Vec<&String> = r.failures.iter().filter(|x| x.starts_with("M3")).collect();
        println!(
            "PLANT {what}: M3 fails {} identities, first {:?}; validate {:?}",
            m3.len(),
            m3.first(),
            validate(&p).err().map(|e| e.name())
        );
        assert!(!m3.is_empty());
    }
    // M4: one eps_ij flipped in one Yukawa rule
    let mut p = basis.clone();
    let yuk = p["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| {
            r["operator"] == "S0"
                && p.pointer(&format!(
                    "/extensions/hepkit_renorm/index_model/rules/{}/rows/0/network",
                    r["name"].as_str().unwrap()
                ))
                .and_then(Value::as_str)
                .is_some_and(|n| n.contains("epsF("))
        })
        .map(|r| r["name"].as_str().unwrap().to_owned())
        .expect("a Yukawa rule with epsF");
    let row0 = &mut block_rows(&mut p, &yuk)[0];
    let net = row0["network"].as_str().unwrap().to_owned();
    row0["network"] = serde_json::json!(format!("(-1)*({net})"));
    let r4 = m4(&m, &p, Some(-1)).unwrap();
    println!("PLANT eps flipped in {yuk}: M4 {:?}", r4.failures);
    assert!(r4.failures.iter().any(|x| x.contains(&yuk)));
}

/// Every check by value takes every field of `exact::decision_fields`, and the fields disagreeing is refused BY NAME.
/// Planted: the Yukawa rule's row times `1 + p1 p2` (the rule in the standard pair, another value in the independent
/// fields): M4 and M1 name `FieldsDisagree`; the SU(2) structure tensor times `1 + p1 p2`: M3 names it (`M2/M3:
/// FieldsDisagree`) and the value checks of the index block refuse `fields_disagree`.
#[test]
fn planted_multiples_of_the_standard_primes_are_refused_by_name() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    use feynkit_renorm::exact::PrimeField;
    use feynkit_renorm::multiplet_check::{m2_m3, m4};
    let m = Model::builtin("sm_one_family").unwrap();
    let j = mj();
    let w = write(&m, "multiplet");
    let pending = w.index.clone().unwrap();
    let basis = as_value(
        &finish(&m, &w.document, &pending, RowForm::Basis)
            .unwrap()
            .document,
    );
    let k = i64::try_from(
        i128::from(PrimeField::standard().p()) * i128::from(PrimeField::second().p()) + 1,
    )
    .unwrap();
    // M4 and M1: a Yukawa rule's row times k
    let mut p = basis.clone();
    let yuk = p["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| {
            r["operator"] == "S0"
                && p.pointer(&format!(
                    "/extensions/hepkit_renorm/index_model/rules/{}/rows/0/network",
                    r["name"].as_str().unwrap()
                ))
                .and_then(Value::as_str)
                .is_some_and(|n| n.contains("epsF("))
        })
        .map(|r| r["name"].as_str().unwrap().to_owned())
        .expect("a Yukawa rule with epsF");
    let row0 = &mut block_rows(&mut p, &yuk)[0];
    let net = row0["network"].as_str().unwrap().to_owned();
    row0["network"] = serde_json::json!(format!("({k})*({net})"));
    let r4 = m4(&m, &p, Some(-1)).unwrap();
    println!("PLANT (1 + p1 p2) in {yuk}: M4 {:?}", r4.failures);
    assert!(
        r4.failures
            .iter()
            .any(|x| x.contains(&yuk) && x.contains("FieldsDisagree")),
        "{:?}",
        r4.failures
    );
    let f1 = m1_failures(&m, &j, &p);
    println!("PLANT (1 + p1 p2) in {yuk}: M1 {f1:?}");
    assert!(
        f1.iter()
            .any(|x| x.contains(&yuk) && x.contains("FieldsDisagree")),
        "{f1:?}"
    );
    // M3 and the value checks: the SU(2) structure tensor times k
    let mut p = basis.clone();
    su2_explicit(&mut p, false, false);
    let v = p
        .pointer_mut("/extensions/hepkit_renorm/index_model/values/sm_one_family")
        .unwrap();
    fn walk(x: &mut Value, k: i64) {
        match x {
            Value::Array(a) => a.iter_mut().for_each(|y| walk(y, k)),
            Value::Number(n) => *x = serde_json::json!(n.as_i64().unwrap() * k),
            Value::String(s) => *x = serde_json::json!(format!("{k}*({s})")),
            _ => {}
        }
    }
    walk(&mut v["epsA"]["entries"], k);
    let r = m2_m3(&m, &p).unwrap();
    println!("PLANT (1 + p1 p2) epsA: M2/M3 {:?}", r.failures.last());
    assert!(
        r.failures
            .iter()
            .any(|x| x.starts_with("M2/M3: FieldsDisagree")),
        "{:?}",
        r.failures
    );
    let e = validate(&p).unwrap_err();
    println!("PLANT (1 + p1 p2) epsA: validate {e}");
    assert_eq!(e.name(), "fields_disagree", "{e}");
}
