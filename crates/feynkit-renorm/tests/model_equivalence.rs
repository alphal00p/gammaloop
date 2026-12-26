//! The model behind a record set against the loop's own insertion model of the
//! order, rule by rule and by value (`model_equivalence::compare_models`).
//!
//! The fixtures are cut from two insertion models of the one-family Standard
//! Model (the loop's own and the Python route's): the groups whose
//! rules are written differently (`hatDelta1` split into other rules and
//! written with momentum conservation, chiral projectors against `Gamma5`,
//! `D`-dimensional indices against their barred and hatted parts), one
//! `DeltaS1` and one `S0` group, and in the Python cut one `deltaS1` group the
//! loop's model never carries.

use feynkit_renorm::{
    closed_list::{ReaderRefusal, ReaderRefusalKind},
    model_equivalence::{ModelEquivalence, ModelVerdict, compare_models},
    order_loop::records_of_own_model,
    remainders::BstarError,
};
use serde_json::Value;

/// The record of [`ModelVerdict::Equal`]; any other outcome fails the test, named.
fn equal(v: Result<ModelVerdict, ReaderRefusal>) -> ModelEquivalence {
    match v {
        Ok(ModelVerdict::Equal(e)) => e,
        Ok(ModelVerdict::Differ(d)) => panic!("expected Equal, got Differ: {}", d.text),
        Err(r) => panic!("expected Equal, got the refusal {:?}: {}", r.kind, r.text),
    }
}

/// The text of a DECIDED difference ([`ModelVerdict::Differ`], the text of the refusal); Equal or a refusal
/// fails the test, named.
fn differ(v: Result<ModelVerdict, ReaderRefusal>) -> String {
    match v {
        Ok(ModelVerdict::Differ(d)) => d.text,
        Ok(ModelVerdict::Equal(e)) => panic!("expected Differ, got Equal: {e:?}"),
        Err(r) => panic!("expected Differ, got the refusal {:?}: {}", r.kind, r.text),
    }
}

/// A typed refusal of the intended `kind` (the test's stated intent); returns its text.
fn refused(v: Result<ModelVerdict, ReaderRefusal>, kind: ReaderRefusalKind) -> String {
    match v {
        Err(r) if r.kind == kind => r.text,
        Err(r) => panic!(
            "expected the refusal {kind:?}, got {:?}: {}",
            r.kind, r.text
        ),
        Ok(v) => panic!("expected the refusal {kind:?}, got the verdict {v:?}"),
    }
}

/// The caller [`records_of_own_model`]: a DIFFERENCE is still refused there (`BstarError::Input`); returns the
/// text.
fn caller_refuses_difference(r: Result<ModelEquivalence, BstarError>) -> String {
    match r {
        Err(BstarError::Input(t)) => t,
        Err(e) => panic!("expected the refusal of a difference (Input), got {e:?}"),
        Ok(e) => panic!("expected the refusal of a difference, got the admission {e:?}"),
    }
}

/// The caller [`records_of_own_model`]: the comparison's typed refusal of the intended `kind` comes through as
/// `BstarError::Refused`; returns the text.
fn caller_refused(r: Result<ModelEquivalence, BstarError>, kind: ReaderRefusalKind) -> String {
    match r {
        Err(BstarError::Refused(x)) if x.kind == kind => x.text,
        Err(e) => panic!("expected the typed refusal {kind:?}, got {e:?}"),
        Ok(e) => panic!("expected the typed refusal {kind:?}, got the admission {e:?}"),
    }
}

fn fixture(name: &str) -> String {
    std::fs::read_to_string(format!(
        "{}/tests/fixtures/model_equivalence/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

fn without_operator(text: &str, op: &str) -> String {
    let mut doc: Value = serde_json::from_str(text).unwrap();
    doc["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .retain(|r| r["operator"].as_str() != Some(op));
    doc.to_string()
}

fn edited(text: &str, f: impl FnOnce(&mut Value)) -> String {
    let mut doc: Value = serde_json::from_str(text).unwrap();
    f(&mut doc);
    doc.to_string()
}

fn coupling_of<'a>(doc: &'a mut Value, rule: &str) -> &'a mut Value {
    let name = doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["name"] == rule)
        .unwrap_or_else(|| panic!("{rule}"))["couplings"][0]
        .as_array()
        .unwrap()
        .iter()
        .find_map(|c| c.as_str().map(str::to_owned))
        .unwrap();
    doc["couplings"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|c| c["name"] == name.as_str())
        .unwrap()
}

/// The two real files cut to the same groups: equal by value although the
/// rules are written differently; the Python cut's extra `deltaS1` group is
/// refused by name, and without it the two cuts are admitted.
#[test]
fn the_same_vertices_written_differently_are_admitted_by_value() {
    let own = fixture("loop_order2_cut.json");
    let py = fixture("python_order2_cut.json");
    let err = caller_refuses_difference(records_of_own_model(&own, &py));
    assert!(
        err.contains("deltaS1 [B B]: only in the records' model")
            && err.contains("not the same model by value")
            && !err.contains("differs by value"),
        "{err}"
    );
    let eq = records_of_own_model(&own, &without_operator(&py, "deltaS1")).unwrap();
    assert!(!eq.identical);
    assert_eq!(eq.groups, 7);
    assert_eq!(eq.by_operator["hatDelta1"].2, 3);
    assert_eq!(eq.by_operator["Delta1"].2, 2);
    assert_eq!((eq.rules_own, eq.rules_records), (9, 7));
    // the same file: identical
    assert!(equal(compare_models(&own, &own)).identical);
    // the order of the rules and the names of couplings and rules are free
    let shuffled = edited(&own, |d| {
        d["vertex_rules"].as_array_mut().unwrap().reverse();
        for r in d["vertex_rules"].as_array_mut().unwrap() {
            let n = format!("renamed_{}", r["name"].as_str().unwrap());
            r["name"] = Value::String(n);
        }
        let renamed: Vec<(String, String)> = d["couplings"]
            .as_array()
            .unwrap()
            .iter()
            .map(|c| {
                let n = c["name"].as_str().unwrap().to_owned();
                (n.clone(), format!("X{n}"))
            })
            .collect();
        for c in d["couplings"].as_array_mut().unwrap() {
            let n = format!("X{}", c["name"].as_str().unwrap());
            c["name"] = Value::String(n);
        }
        for r in d["vertex_rules"].as_array_mut().unwrap() {
            for row in r["couplings"].as_array_mut().unwrap() {
                for c in row.as_array_mut().unwrap() {
                    if let Some(s) = c.as_str()
                        && let Some((_, new)) = renamed.iter().find(|(o, _)| o == s)
                    {
                        *c = Value::String(new.clone());
                    }
                }
            }
        }
    });
    assert!(equal(compare_models(&own, &shuffled)).groups == 7);
}

/// The plant (every `hatDelta1` rule deleted) and three more plants (a changed coupling
/// value, a permuted leg order, a dropped Laurent term): each refused by name with its rule.
#[test]
fn planted_differences_are_refused_by_name() {
    let own = fixture("loop_order2_cut.json");
    let py = without_operator(&fixture("python_order2_cut.json"), "deltaS1");
    // every hatDelta1 rule deleted from the records' model
    let err = caller_refuses_difference(records_of_own_model(
        &own,
        &without_operator(&py, "hatDelta1"),
    ));
    for g in [
        "hatDelta1 [B gh_B]",
        "hatDelta1 [G gh_G]",
        "hatDelta1 [gh_G D D~]",
    ] {
        assert!(
            err.contains(&format!("{g}: only in the loop's model")),
            "{g}: {err}"
        );
    }
    // a changed coupling value (5/72 -> 5/71 on hatDelta1 B gh_B) in the expression only: the
    // Laurent block (what the reader substitutes) disagrees with it, refused by name
    let expression_only = edited(&py, |d| {
        let c = coupling_of(d, "hatDelta1_B_gh_B");
        let e = c["expression"]
            .as_str()
            .unwrap()
            .replace("(5/72)", "(5/71)");
        c["expression"] = Value::String(e);
    });
    let err = caller_refused(
        records_of_own_model(&own, &expression_only),
        ReaderRefusalKind::LaurentBlockDisagrees,
    );
    assert!(
        err.contains("expression and Laurent block disagree by value")
            && err.contains("vertex rule hatDelta1_B_gh_B uses coupling"),
        "{err}"
    );
    // the same change in the expression and in its Laurent block: differs by value
    let changed = edited(&py, |d| {
        let c = coupling_of(d, "hatDelta1_B_gh_B");
        let e = c["expression"]
            .as_str()
            .unwrap()
            .replace("(5/72)", "(5/71)");
        c["expression"] = Value::String(e);
        if let Some(t) = c["laurent"]["terms"].as_object_mut() {
            for v in t.values_mut() {
                let e = v.as_str().unwrap().replace("(5/72)", "(5/71)");
                *v = Value::String(e);
            }
        }
    });
    let err = caller_refuses_difference(records_of_own_model(&own, &changed));
    assert!(
        err.contains("hatDelta1 [B gh_B]: differs by value") && err.contains("hatDelta1_B_gh_B"),
        "{err}"
    );
    // a permuted leg order (the two legs of DeltaS1 B B kept, those of hatDelta1 B gh_B swapped)
    let permuted = edited(&py, |d| {
        for r in d["vertex_rules"].as_array_mut().unwrap() {
            if r["name"] == "hatDelta1_B_gh_B" {
                r["particles"].as_array_mut().unwrap().reverse();
            }
        }
    });
    let err = caller_refuses_difference(records_of_own_model(&own, &permuted));
    assert!(
        err.contains("hatDelta1 [gh_B B]: only in the records' model")
            && err.contains("hatDelta1 [B gh_B]: only in the loop's model"),
        "{err}"
    );
    // a dropped Laurent term: a coupling with blocks eps^-1 and eps^0 against the same coupling
    // without its eps^-1 block
    // (the expression and its Laurent block written alike: a block that disagrees with its
    // expression is refused by itself)
    let laurent = |expr: &str, terms: Value| {
        edited(&py, |d| {
            let c = coupling_of(d, "DeltaS1_B_B");
            c["expression"] = Value::String(expr.to_owned());
            c["laurent"] = serde_json::json!({"variable": "eps", "terms": terms});
        })
    };
    let full = laurent(
        "(5/144)*1𝑖*(gp)^(2)*(pi)^(-2)+(1/7)*1𝑖*(eps)^(-1)*(gp)^(2)*(pi)^(-2)",
        serde_json::json!({"0": "(5/144)*1𝑖*(gp)^(2)*(pi)^(-2)", "-1": "(1/7)*1𝑖*(gp)^(2)*(pi)^(-2)"}),
    );
    let dropped = laurent(
        "(5/144)*1𝑖*(gp)^(2)*(pi)^(-2)",
        serde_json::json!({"0": "(5/144)*1𝑖*(gp)^(2)*(pi)^(-2)"}),
    );
    assert!(equal(compare_models(&full, &full)).identical);
    let err = differ(compare_models(&full, &dropped));
    assert!(
        err.contains("DeltaS1 [B B]: differs by value") && err.contains("eps"),
        "{err}"
    );
    // a coupling order is not a value (the gates compare vertex VALUES): the group is admitted as
    // equal by value and the order difference recorded
    let order = edited(&py, |d| {
        let c = coupling_of(d, "DeltaS1_B_B");
        c["orders"] = serde_json::json!([["CT", 1], ["CTFIN", 1], ["GB", 3]]);
    });
    let eq = equal(compare_models(&own, &order));
    assert!(
        eq.orders_differ
            .iter()
            .any(|g| g.starts_with("DeltaS1 [B B]")),
        "{eq:?}"
    );
    // the role of a rule is compared
    let role = edited(&py, |d| {
        for r in d["vertex_rules"].as_array_mut().unwrap() {
            if r["name"] == "DeltaS1_B_B" {
                r["role"] = Value::String("ct_singular".into());
            }
        }
    });
    let err = differ(compare_models(&own, &role));
    assert!(
        err.contains("DeltaS1 [B B]: {") && err.contains("ct_singular"),
        "{err}"
    );
    // a particle that differs in the particle table
    let particle = edited(&py, |d| {
        d["particles"][0]["spin"] = serde_json::json!(1);
    });
    let err = differ(compare_models(&own, &particle));
    assert!(
        err.contains("particle ") && err.contains("differs"),
        "{err}"
    );
}

/// A term with more dummy labels than the canonical form handles is refused,
/// never taken as equal.
#[test]
fn a_term_beyond_the_canonical_form_is_refused() {
    let own = fixture("loop_order2_cut.json");
    let many = (1..=9)
        .map(|k| format!("P(dummy({k}),1)*P(dummy({k}),2)"))
        .collect::<Vec<_>>()
        .join("*");
    let big = edited(&own, |d| {
        d["lorentz_structures"][0]["structure"] = Value::String(many);
    });
    let err = refused(compare_models(&own, &big), ReaderRefusalKind::Unreadable);
    assert!(err.contains("dummy labels"), "{err}");
}

fn gz_fixture(name: &str) -> String {
    let raw = std::fs::read(format!(
        "{}/tests/fixtures/model_equivalence/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let mut t = String::new();
    std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(&raw[..]), &mut t).unwrap();
    t
}

/// The records' model with one coupling edited (`f` on its JSON object).
fn with_coupling(text: &str, name: &str, f: impl Fn(&mut Value)) -> String {
    edited(text, |d| {
        let c = d["couplings"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|c| c["name"] == name)
            .unwrap();
        f(c);
    })
}

/// On two order-2 model files (the loop's and the Python route's):
/// condition (i) compares what the record reader substitutes, a coupling's
/// LAURENT BLOCK, term by term. plant 3b (the eps^0 term of `GC_321`, a
/// `DeltaS1 [B U U~]` coupling, doubled, the expression kept): refused, the
/// coupling and the rule that uses it named. plant 3a (block and expression
/// doubled together): `DeltaS1 [B U U~]` differs by value. A consistent extra
/// term at eps^1 in both: differs by value (term by term). A block in another
/// variable: refused. Control: the unedited files differ only by the extra
/// groups of the Python route.
#[test]
fn the_laurent_block_is_what_condition_i_compares() {
    let own = gz_fixture("loop_order2.json.gz");
    let py = gz_fixture("python_order2.json.gz");
    let control = differ(compare_models(&own, &py));
    assert!(
        !control.contains("differs by value") && !control.contains("Laurent block disagree"),
        "{control:.600}"
    );
    let doc: Value = serde_json::from_str(&py).unwrap();
    let c = doc["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["name"] == "GC_321")
        .unwrap();
    let t0 = c["laurent"]["terms"]["0"].as_str().unwrap().to_owned();
    let expr = c["expression"].as_str().unwrap().to_owned();
    // plant 3b
    let p03b = with_coupling(&py, "GC_321", |c| {
        c["laurent"]["terms"]["0"] = format!("(2)*({t0})").into();
    });
    let err = refused(
        compare_models(&own, &p03b),
        ReaderRefusalKind::LaurentBlockDisagrees,
    );
    assert!(
        err.contains(
            "the records' model: 1 coupling(s) whose expression and Laurent block disagree by value"
        ) && err.contains("uses coupling GC_321")
            && err.contains("DeltaS1_B_U_Ubar_1"),
        "{err:.1200}"
    );
    // plant 3a
    let p03a = with_coupling(&py, "GC_321", |c| {
        c["laurent"]["terms"]["0"] = format!("(2)*({t0})").into();
        c["expression"] = format!("(2)*({expr})").into();
    });
    let err = differ(compare_models(&own, &p03a));
    assert!(
        err.contains("DeltaS1 [B U U~]: differs by value"),
        "{err:.1200}"
    );
    // a term at eps^1, consistent with the expression: another value, term by term
    let p03c = with_coupling(&py, "GC_321", |c| {
        c["laurent"]["terms"]["1"] = format!("({t0})").into();
        c["expression"] = format!("({expr})+eps*({t0})").into();
    });
    let err = differ(compare_models(&own, &p03c));
    assert!(
        err.contains("DeltaS1 [B U U~]: differs by value"),
        "{err:.1200}"
    );
    // a block in another variable: refused by name (the epsilon is read from the file; a Laurent variable that
    // differs from regularization.epsilon is refused `EpsilonDeclaration`, before any comparison)
    let other = with_coupling(&py, "GC_321", |c| {
        c["laurent"]["variable"] = "ep".into();
    });
    let err = refused(
        compare_models(&own, &other),
        ReaderRefusalKind::EpsilonDeclaration,
    );
    assert!(
        err.contains("EpsilonDeclaration") && err.contains("\"ep\""),
        "{err:.1200}"
    );
}

