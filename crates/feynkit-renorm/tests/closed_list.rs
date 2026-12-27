//! THE CLOSED LIST on every zero-deciding path, with ONE named refusal (`NotInClosedList`, `closed_list`).
//!
//! Plants (each must be refused by that one name on every path: M13 (A) both ways, the public comparison helpers, model
//! equivalence, M1 = M13 (B) on both inputs, the file side of `store-values`): `9^(1/2) + 3`;
//! `complexconjugate(n^(1/2)) - n^(1/2)` with `n = -1` internal; `exp(𝑖) - 𝑖`; an internal `one = 1` inside a
//! conjugation; `02` as a denominator spelling. Each of them reads ZERO in the reader before this check (the fixed
//! branch `sqrt(9) = -3`; the radical rule's conjugate of a radicand with names; the Cayley transform `(1 + 𝑖)/(1 - 𝑖)
//! = 𝑖`; the conjugation of a real internal; `1/02 = 1/2`), so a model carrying it compared EQUAL to one carrying `0`.
//!
//! `pi` a named indeterminate by name only (`eta` is not; a parameter named `pi` is refused; never inside a head; the
//! statement on every use); the heads by kind of text and arity (one plant per kind; the store's HEAD `eps` and the
//! file's SYMBOL `eps` kept apart, a plant for each confusion); the epsilon read from the file (a `laurent.variable`
//! that differs from `regularization.epsilon`, a parameter of that name: refused by name). And how model equivalence
//! (`Atom::parse`, then `expand().is_zero()`) holds `pi`.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use feynkit_renorm::{
    certificate,
    closed_list::{
        self, HEADS, INTERNAL_SPELLINGS, Kind, NO_RESULT, PI_STATEMENT,
        RULED_HEADS, ReaderRefusal, ReaderRefusalKind, RecordKind, StoreDeclared,
    },
    model_equivalence::{
        AdmissionMode, ModelAdmission, ModelEquivalence, ModelVerdict, RecordRules, VertexLeg,
        VertexRule, admit_records_model, compare_models,
    },
    model_values::{
        ExpectedVertex, Scope, compare, compare_in_family, compare_keys, compare_with_vertices,
        compared_groups, group_keys,
    },
    mu_ladder::order_l::m13_in_family,
    multiplet_check::m1,
    remainders::BstarError,
    spec::Model,
};
use serde_json::{Value, json};

const SCOPE: Scope<'static> = Scope {
    dims: &[4, 6, 8],
    seeds: &[1, 2],
    operators: None,
    groups_of_a: false,
};

fn declare() {
    certificate::set_producer_fields(&certificate::engine_and_fit_window(0).unwrap());
}

/// The TYPED refusal of a reader, of the intended `kind` (matched by its variant, never by its text).
fn typed<T>(r: Result<T, ReaderRefusal>, kind: ReaderRefusalKind) -> ReaderRefusal {
    match r {
        Err(e) if e.kind == kind => e,
        Err(e) => panic!(
            "expected the refusal {kind:?}, got {:?}: {}",
            e.kind, e.text
        ),
        Ok(_) => panic!("expected the refusal {kind:?}, got a result"),
    }
}

/// Model equivalence's verdict [`ModelVerdict::Equal`]; any other outcome fails the test, named.
fn me_equal(r: Result<ModelVerdict, ReaderRefusal>, what: &str) -> ModelEquivalence {
    match r {
        Ok(ModelVerdict::Equal(e)) => e,
        Ok(ModelVerdict::Differ(d)) => panic!("{what}: expected Equal, got Differ: {}", d.text),
        Err(e) => panic!(
            "{what}: expected Equal, got the refusal {:?}: {}",
            e.kind, e.text
        ),
    }
}

/// Model equivalence's DECIDED difference [`ModelVerdict::Differ`] (its text); any other outcome fails the test.
fn me_differ(r: Result<ModelVerdict, ReaderRefusal>, what: &str) -> String {
    match r {
        Ok(ModelVerdict::Differ(d)) => d.text,
        Ok(ModelVerdict::Equal(e)) => panic!("{what}: expected Differ, got Equal: {e:?}"),
        Err(e) => panic!(
            "{what}: expected Differ, got the refusal {:?}: {}",
            e.kind, e.text
        ),
    }
}

/// A reader's outcome as one line for the path tables: `Err(text)` when refused by the typed `kind`, `Ok(..)`
/// naming what happened otherwise.
fn by_kind<T>(
    r: Result<T, ReaderRefusal>,
    kind: ReaderRefusalKind,
) -> Option<Result<String, String>> {
    match r {
        Ok(_) => None,
        Err(e) if e.kind == kind => Some(Err(e.text)),
        Err(e) => Some(Ok(format!("the refusal {:?}: {}", e.kind, e.text))),
    }
}

/// Model equivalence's typed refusal of `kind` (the stated intent); EQUAL (the false zero), a decided difference or
/// another kind fails the test, named.
fn me_refused(
    r: Result<ModelVerdict, ReaderRefusal>,
    kind: ReaderRefusalKind,
    what: &str,
) -> ReaderRefusal {
    match r {
        Ok(ModelVerdict::Equal(_)) => panic!("{what} read the pair EQUAL (a false zero)"),
        Ok(ModelVerdict::Differ(d)) => panic!(
            "{what}: a decided difference, not the refusal {kind:?}: {:.300}",
            d.text
        ),
        Err(e) if e.kind == kind => e,
        Err(e) => panic!(
            "{what}: the refusal {:?}, not {kind:?}: {:.300}",
            e.kind, e.text
        ),
    }
}

/// One path's outcome when it does not read the pair EQUAL: model equivalence's DECIDED difference (its text) or a
/// reader's typed refusal.
#[derive(Debug)]
enum PathOutcome {
    Differ(String),
    Refused(ReaderRefusal),
}

impl PathOutcome {
    fn text(&self) -> &str {
        match self {
            PathOutcome::Differ(t) => t,
            PathOutcome::Refused(r) => &r.text,
        }
    }
}

/// Model equivalence's outcome as a [`PathOutcome`] (`None`: EQUAL).
fn me_outcome(r: Result<ModelVerdict, ReaderRefusal>) -> Option<PathOutcome> {
    match r {
        Ok(ModelVerdict::Equal(_)) => None,
        Ok(ModelVerdict::Differ(d)) => Some(PathOutcome::Differ(d.text)),
        Err(e) => Some(PathOutcome::Refused(e)),
    }
}

/// Refused by the typed `kind`, its text naming one of `names`.
fn refused_naming(o: &PathOutcome, kind: ReaderRefusalKind, names: &[&str]) -> bool {
    matches!(o, PathOutcome::Refused(r) if r.kind == kind && names.iter().any(|n| r.text.contains(n)))
}

/// A written model with one scalar `phi` and one rule `(op_k, [phi, phi])` per coupling expression (colour and Lorentz
/// structure `1`), an external real parameter `g`, and the given further parameters. An admitted empty store
/// (`compare_with_vertices` takes the store's admission).
fn no_store() -> closed_list::AdmittedStore {
    closed_list::admit_store_file(br#"{"entries": []}"#, &StoreDeclared::default())
        .expect("the empty store admitted")
}

fn model(couplings: &[&str], parameters: &[Value]) -> Value {
    let mut ps = vec![json!({"name": "g", "nature": "external", "parameter_type": "real"})];
    ps.extend(parameters.iter().cloned());
    let cpl: Vec<Value> = couplings
        .iter()
        .enumerate()
        .map(|(k, e)| json!({"name": format!("GC_{k}"), "expression": e, "orders": [], "value": null}))
        .collect();
    let rules: Vec<Value> = (0..couplings.len())
        .map(|k| {
            json!({"name": format!("V_{k}"), "particles": ["phi", "phi"], "color_structures": ["1"],
                   "lorentz_structures": ["L1"], "couplings": [[format!("GC_{k}")]], "loop_order": 0,
                   "role": "tree", "operator": format!("op_{k}"), "grassmann_order": []})
        })
        .collect();
    json!({
        "parameters": ps,
        "particles": [{"name": "phi", "antiname": "phi", "color": 1}],
        "lorentz_structures": [{"name": "L1", "structure": "1"}],
        "couplings": cpl,
        "vertex_rules": rules,
    })
}

fn internal(name: &str, t: &str, expression: &str) -> Value {
    json!({"name": name, "nature": "internal", "parameter_type": t, "expression": expression})
}

/// Every zero-deciding path refuses `a` (against `b`, which is admitted) by the ONE name; `what` names the node.
fn refused_everywhere(a: &Value, b: &Value, node: &str) {
    refused_everywhere_by(a, b, ReaderRefusalKind::NotInClosedList, node);
}

/// Every zero-deciding path refuses `a` (against `b`) by the named refusal `kind`, naming `node`.
fn refused_everywhere_by(a: &Value, b: &Value, kind: ReaderRefusalKind, node: &str) {
    let f = refusal_failures(a, b, kind, node);
    assert!(f.is_empty(), "{node}: {}", f.join("; "));
}

/// The paths that do NOT refuse `a` (against `b`) by `kind` naming `node` (empty: refused on every path). The two
/// readers' paths (model values, model equivalence) by the TYPED kind; the paths with a text error (M13 (A), M1) by
/// the kind's name at the start of the text's refusal.
fn refusal_failures(a: &Value, b: &Value, kind: ReaderRefusalKind, node: &str) -> Vec<String> {
    let refusal = kind.name();
    declare();
    let (at, bt) = (a.to_string(), b.to_string());
    let sha = |t: &str| certificate::sha256_hex(t.as_bytes());
    let keys = group_keys(b);
    assert!(!keys.is_empty(), "the admitted side has its groups");
    let spec = Model::builtin("sm_one_family").unwrap();
    // the text paths: Err(text) when the text names the refusal, Ok(..) otherwise
    let text = |r: Option<String>| r.map(|e| if e.contains(refusal) { Err(e) } else { Ok(e) });
    let paths: Vec<(&str, Option<Result<String, String>>)> = vec![
        (
            "model_values::compare",
            by_kind(compare(a, b, &SCOPE), kind),
        ),
        (
            "model_values::compare, reversed",
            by_kind(compare(b, a, &SCOPE), kind),
        ),
        (
            "model_values::compare_keys",
            by_kind(compare_keys(a, b, &keys), kind),
        ),
        (
            "model_values::compared_groups",
            by_kind(compared_groups(a, b, &SCOPE), kind),
        ),
        (
            "model_values::compare_in_family",
            by_kind(compare_in_family(a, b, &SCOPE), kind),
        ),
        (
            "M13 (A), the written side",
            text(m13_in_family(&at, &sha(&at), &bt, &sha(&bt)).err()),
        ),
        (
            "M13 (A), the run's side",
            text(m13_in_family(&bt, &sha(&bt), &at, &sha(&at)).err()),
        ),
        ("model equivalence", by_kind(compare_models(&at, &bt), kind)),
        (
            "model equivalence, reversed",
            by_kind(compare_models(&bt, &at), kind),
        ),
        ("M1 = M13 (B), the model", text(m1(&spec, b, a).err())),
        ("M1 = M13 (B), MJ", text(m1(&spec, a, b).err())),
        (
            "store-values, the file's side",
            by_kind(
                compare_with_vertices(
                    &no_store(),
                    a,
                    &[],
                    &HashMap::new(),
                    &HashMap::new(),
                    &[4],
                    &[1],
                ),
                kind,
            ),
        ),
    ];
    let mut out = Vec::new();
    for (path, e) in paths {
        match e {
            None => out.push(format!("{path} ADMITTED it")),
            Some(Ok(e)) => out.push(format!("{path} refused it, but not by {refusal}: {e:.300}")),
            Some(Err(e)) if !e.contains(node) => out.push(format!(
                "{path} refused it by {refusal}, but not naming the node: {e:.300}"
            )),
            Some(Err(_)) => {}
        }
    }
    out
}

/// `a` against `b` on every zero-deciding path between two files: NOT ZERO (a failure, a difference) or refused; never
/// called equal.
fn not_zero_or_refused_everywhere(a: &Value, b: &Value, what: &str) {
    declare();
    let (at, bt) = (a.to_string(), b.to_string());
    let sha = |t: &str| certificate::sha256_hex(t.as_bytes());
    let spec = Model::builtin("sm_one_family").unwrap();
    let mv = |r: Result<feynkit_renorm::model_values::Comparison, ReaderRefusal>| match r {
        Ok(c) if c.failures.is_empty() => Err("compared EQUAL".to_owned()),
        Ok(c) => Ok(format!("NOT ZERO ({} failures)", c.failures.len())),
        Err(e) => Ok(format!("refused: {e:.160}")),
    };
    let mf = |r: Result<feynkit_renorm::model_values::FamilyComparison, ReaderRefusal>| match r {
        Ok(c) if c.per_field.iter().all(|(_, _, c)| c.failures.is_empty()) => {
            Err("compared EQUAL in every field".to_owned())
        }
        Ok(c) => Ok(format!(
            "NOT ZERO ({} failures)",
            c.per_field
                .iter()
                .map(|(_, _, c)| c.failures.len())
                .sum::<usize>()
        )),
        Err(e) => Ok(format!("refused: {e:.160}")),
    };
    // Equal is the false zero; Differ (a decided difference) and a refusal are not
    let me = |r: Result<ModelVerdict, ReaderRefusal>| match r {
        Ok(ModelVerdict::Equal(_)) => Err("the same model".to_owned()),
        Ok(ModelVerdict::Differ(d)) => Ok(format!("differs: {:.160}", d.text)),
        Err(e) => Ok(format!("refused {:?}: {:.160}", e.kind, e.text)),
    };
    let m13 = |r: Result<feynkit_renorm::mu_ladder::order_l::M13Family, String>| match r {
        Ok(m) if m.first.failures.is_empty() => Err("M13 (A) admitted".to_owned()),
        Ok(m) => Ok(format!("NOT ZERO ({} failures)", m.first.failures.len())),
        Err(e) => Ok(format!("refused: {e:.160}")),
    };
    let outcomes: Vec<(&str, Result<String, String>)> = vec![
        ("model_values::compare", mv(compare(a, b, &SCOPE))),
        ("model_values::compare, reversed", mv(compare(b, a, &SCOPE))),
        (
            "model_values::compare_in_family",
            mf(compare_in_family(a, b, &SCOPE)),
        ),
        ("model equivalence", me(compare_models(&at, &bt))),
        ("model equivalence, reversed", me(compare_models(&bt, &at))),
        (
            "M13 (A)",
            m13(m13_in_family(&at, &sha(&at), &bt, &sha(&bt))),
        ),
        (
            "M13 (A), reversed",
            m13(m13_in_family(&bt, &sha(&bt), &at, &sha(&at))),
        ),
        (
            "M1 = M13 (B)",
            match m1(&spec, a, b) {
                Ok(r) if r.failures.is_empty() => Err("M1 admitted".to_owned()),
                Ok(r) => Ok(format!("NOT ZERO ({} failures)", r.failures.len())),
                Err(e) => Ok(format!("refused: {e:.160}")),
            },
        ),
    ];
    for (path, o) in outcomes {
        if let Err(e) = o {
            panic!("{what}: {path}: {e} (a false zero)");
        }
    }
}

/// THE ORDER'S FIVE PLANTS: each is refused by the one name, naming its node, on every path; without this check
/// each read ZERO and compared equal to `0`.
#[test]
fn the_five_plants_are_refused_by_the_one_name_on_every_path() {
    let minus_one = internal("n", "real", "-1");
    let one = internal("one", "real", "1");
    for (plant, params, node) in [
        ("9^(1/2) + 3", vec![], "a non-integer power"),
        (
            "complexconjugate(n^(1/2)) - n^(1/2)",
            vec![minus_one.clone()],
            "the function head complexconjugate",
        ),
        ("exp(𝑖) - 𝑖", vec![], "the function head exp"),
        (
            "complexconjugate(one) - one",
            vec![one.clone()],
            "the function head complexconjugate",
        ),
        ("1/02 - 1/2", vec![], "the integer spelled \"02\""),
    ] {
        let a = model(&[plant, "g"], &params);
        let b = model(&["0", "g"], &params);
        refused_everywhere(&a, &b, node);
    }
    // n^(1/2) reached through an internal parameter's definition: refused at the definition
    let a = model(&["r - r"], &[minus_one, internal("r", "real", "n^(1/2)")]);
    let b = model(&["0"], &[internal("n", "real", "-1")]);
    refused_everywhere(&a, &b, "a non-integer power");
}

/// `pi` is admitted by name as an indeterminate and the comparison carries the statement verbatim; `eta` is NOT
/// admitted (even where the file's regularization names it its evanescent tag); a parameter named `pi` is refused by
/// name; `pi` never inside a head.
#[test]
fn pi_is_a_named_indeterminate_by_name_only() {
    let a = model(&["g*pi^(-2)", "(pi + 1)^2 - pi^2 - 2*pi - 1"], &[]);
    let b = model(&["g*pi^(-2)", "0"], &[]);
    let c = compare(&a, &b, &SCOPE).expect("pi admitted");
    assert!(c.failures.is_empty(), "{:?}", c.failures);
    assert_eq!(c.statement, Some(PI_STATEMENT));
    assert_eq!(
        PI_STATEMENT,
        "zero as an identity in `pi` taken as an indeterminate; relations between named constants are not seen"
    );
    // a file without pi states nothing
    let plain = model(&["g"], &[]);
    assert_eq!(compare(&plain, &plain, &SCOPE).unwrap().statement, None);
    // pi is an indeterminate: pi against 3 (or any number) is NOT ZERO
    let c = compare(&model(&["pi"], &[]), &model(&["3"], &[]), &SCOPE).unwrap();
    assert!(!c.failures.is_empty(), "pi read as a number");
    // eta: not admitted, whatever the file's regularization says
    let mut e = model(&["g*eta"], &[]);
    e["regularization"] = json!({"epsilon": "eps", "evanescent_tag": "eta"});
    refused_everywhere(&e, &model(&["g"], &[]), "the undeclared name eta");
    // a parameter named pi: refused by name
    let p = model(
        &["g*pi"],
        &[json!({"name": "pi", "nature": "external", "parameter_type": "real"})],
    );
    typed(
        compare(&p, &p, &SCOPE),
        ReaderRefusalKind::DeclaredIndeterminate,
    );
    // pi inside a head: refused (a store's text; a model's structure admits no name at all)
    let d = StoreDeclared {
        parameters: ["g".to_owned()].into(),
        fields: ["Q".to_owned()].into(),
        factors: ["G".to_owned()].into(),
    };
    typed(
        closed_list::admit_store_text(
            "feynkit_renorm::{real}::lor(𝜋)*feynkit_renorm_param::{real}::g",
            &d,
            "a plant",
        ),
        ReaderRefusalKind::NotInClosedList,
    );
    let mut l = model(&["g"], &[]);
    l["lorentz_structures"][0]["structure"] = json!("pi*Metric(idx(1,1),idx(1,2))");
    typed(compare(&l, &l, &SCOPE), ReaderRefusalKind::NotInClosedList);
    // 𝜋 as a leaf of a store's text: admitted, and stated
    let ok = closed_list::admit_store_text(
        "(-3𝑖/128)*feynkit_renorm::{real}::lor(0)*feynkit_renorm_param::{real}::g^2*𝜋^(-2)",
        &d,
        "a store text",
    );
    if HEADS.contains(&(Kind::Store, "feynkit_renorm::lor", 1)) {
        assert_eq!(ok.unwrap().statement(), Some(PI_STATEMENT));
    }
}

/// one plant per kind of text: a head outside the vocabulary is refused by the one name (an unlisted Lorentz head
/// the reader evaluates, `Identity`; a colour head the reader evaluates, `d`; a store head), and a listed head with
/// another arity too.
#[test]
fn a_head_outside_the_vocabulary_is_refused_per_kind_of_text() {
    let b = model(&["g"], &[]);
    for (structure, head) in [
        ("Identity(idx(1,1),idx(1,2))", "Identity"),
        ("Metric(idx(1,1),idx(1,2),idx(1,1))", "Metric"),
        ("Sigma(idx(1,1),idx(1,2))", "Sigma"),
    ] {
        let mut a = model(&["g"], &[]);
        a["lorentz_structures"][0]["structure"] = json!(structure);
        refused_everywhere(&a, &b, &format!("the head {head}"));
    }
    for (structure, head) in [("d(1,2,3)", "d"), ("T(1,2)", "T")] {
        let mut a = model(&["g"], &[]);
        a["vertex_rules"][0]["color_structures"] = json!([structure]);
        refused_everywhere(&a, &b, &format!("the head {head}"));
    }
    let d = StoreDeclared {
        parameters: ["g".to_owned()].into(),
        fields: ["Q".to_owned()].into(),
        factors: ["G".to_owned()].into(),
    };
    for text in [
        "feynkit_renorm::{real}::sigma(feynkit_renorm::{real}::lor(0))*feynkit_renorm_param::{real}::g",
        "feynkit_renorm::{real}::lor(0,1)*feynkit_renorm_param::{real}::g",
        "feynkit_renorm::{real}::lor(0)*feynkit_renorm_param::{real}::y",
        "feynkit_renorm::{}::occ(0,feynkit_renorm_field::{}::X)",
        "sqrt(feynkit_renorm_param::{real}::g)",
    ] {
        typed(
            closed_list::admit_store_text(text, &d, "a plant"),
            ReaderRefusalKind::NotInClosedList,
        );
        let store = json!({"entries": [{"name": "deltaS1", "laurent": {"-1": text}}]});
        typed(
            closed_list::admit_store(&store, &d),
            ReaderRefusalKind::NotInClosedList,
        );
    }
}

/// the HEAD `eps` (the order-2 store's Levi-Civita symbol on four `lor`) and the SYMBOL `eps` (the file's epsilon) are
/// two entries, kept apart by kind of text and by syntax: the symbol written as a head in a coupling, the head written
/// as a symbol (or with another arity) in a store: each refused by the one name.
#[test]
fn the_head_eps_and_the_symbol_eps_are_kept_apart() {
    let mut a = model(&["g*eps(1)"], &[]);
    a["regularization"] = json!({"epsilon": "eps"});
    let mut b = model(&["g*eps"], &[]);
    b["regularization"] = json!({"epsilon": "eps"});
    compare(&b, &b, &SCOPE).expect("the symbol eps, the file's epsilon");
    refused_everywhere(&a, &b, "the function head eps");
    let d = StoreDeclared {
        parameters: ["g".to_owned()].into(),
        fields: BTreeSet::new(),
        factors: BTreeSet::new(),
    };
    let lor = "feynkit_renorm::{real}::lor";
    for text in [
        "feynkit_renorm::{antisymmetric,real}::eps*feynkit_renorm_param::{real}::g".to_owned(),
        format!(
            "feynkit_renorm::{{antisymmetric,real}}::eps({lor}(0),{lor}(1),{lor}(2))*feynkit_renorm_param::{{real}}::g"
        ),
        "eps*feynkit_renorm_param::{real}::g".to_owned(),
    ] {
        typed(
            closed_list::admit_store_text(&text, &d, "a plant"),
            ReaderRefusalKind::NotInClosedList,
        );
    }
    if HEADS.contains(&(Kind::Store, "feynkit_renorm::eps", 4))
        && HEADS.contains(&(Kind::Store, "feynkit_renorm::lor", 1))
    {
        closed_list::admit_store_text(
            &format!("feynkit_renorm::{{antisymmetric,real}}::eps({lor}(0),{lor}(1),{lor}(2),{lor}(3))*feynkit_renorm_param::{{real}}::g"),
            &d,
            "the head eps",
        )
        .expect("the store's head eps on four lor");
    }
}

/// the epsilon is READ FROM THE FILE (another name is read as well, by every reader); a `laurent.variable` that
/// differs from `regularization.epsilon` and a parameter of the same name are refused by name.
#[test]
fn the_epsilon_is_read_from_the_file() {
    let file = |reg: Option<&str>, var: &str, expr: &str, params: &[Value]| {
        let mut m = model(&[expr], params);
        m["couplings"][0]["laurent"] = json!({"variable": var, "terms": {"-1": "g", "0": "g"}});
        if let Some(r) = reg {
            m["regularization"] = json!({"epsilon": r});
        }
        m
    };
    let ep = file(Some("ep"), "ep", "g*ep^(-1) + g", &[]);
    let c = compare(&ep, &ep, &SCOPE).expect("the file's epsilon ep");
    assert!(c.failures.is_empty(), "{:?}", c.failures);
    me_equal(
        compare_models(&ep.to_string(), &ep.to_string()),
        "model equivalence reads ep",
    );
    // the epsilon declared by the Laurent variables alone
    let lv = file(None, "ep", "g*ep^(-1) + g", &[]);
    compare(&lv, &lv, &SCOPE).expect("the Laurent variable declares it");
    // eps where the file's epsilon is ep: undeclared
    let wrong = file(Some("ep"), "ep", "g*eps^(-1) + g", &[]);
    refused_everywhere(&wrong, &model(&["g"], &[]), "the undeclared name eps");
    // a Laurent variable that differs from regularization.epsilon; a parameter named as the epsilon
    for bad in [
        file(Some("ep"), "eps", "g*eps^(-1) + g", &[]),
        file(
            Some("ep"),
            "ep",
            "g*ep^(-1) + g",
            &[json!({"name": "ep", "nature": "external", "parameter_type": "real"})],
        ),
    ] {
        typed(
            compare(&bad, &bad, &SCOPE),
            ReaderRefusalKind::EpsilonDeclaration,
        );
        typed(
            compare_models(&bad.to_string(), &bad.to_string()),
            ReaderRefusalKind::EpsilonDeclaration,
        );
    }
}

fn fixture(name: &str) -> String {
    std::fs::read_to_string(format!(
        "{}/tests/fixtures/model_equivalence/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

/// How model equivalence (`Atom::parse`, then `expand().is_zero()`) holds `pi`. Reading: in Symbolica `pi` is a
/// built-in name, an alias of its constant `𝜋` (`State::BUILTIN_NAMES_AND_ALIASES`), so a bare `pi` parses to
/// `Symbol::PI`; model equivalence does not hand Symbolica the bare name: `closed_list::reserve_names` writes it
/// `feynkit_renorm_reserved::indeterminate_pi`, a plain variable of the readers' reserved namespace (no declared name
/// can be it). `expand` treats it as a variable, so `is_zero` sees an identity in `pi` taken as an indeterminate, never
/// a numeric relation. The plant: `pi` renamed on ONE side (`pj`) comes out refused (undeclared) or, both files
/// declaring `pj`, NOT ZERO (the files differ by value).
#[test]
fn model_equivalence_holds_pi_as_a_reserved_indeterminate_and_a_renamed_pi_is_not_zero_or_refused()
{
    use symbolica::atom::{Atom, AtomCore, Symbol};
    let parse = |t: &str| Atom::parse(t, "feynkit_renorm_model_eq", Default::default()).unwrap();
    // Symbolica's facts (why the bare name is not handed to it)
    assert_eq!(parse("pi"), Atom::var(Symbol::PI), "pi is Symbolica's 𝜋");
    assert_eq!(parse("𝜋"), Atom::var(Symbol::PI));
    assert_ne!(parse("pj"), Atom::var(Symbol::PI));
    // the reserved spelling model equivalence reads: a variable, not Symbolica's constant
    let r = closed_list::reserve_names("g*pi^(-2)", None);
    assert_eq!(r, format!("g*{}^(-2)", closed_list::RESERVED_PI));
    let pp = closed_list::RESERVED_PI;
    assert_ne!(parse(pp), Atom::var(Symbol::PI));
    assert!(
        !(parse(&format!("{pp}^(-2)*g")) - parse("pj^(-2)*g"))
            .expand()
            .is_zero()
    );
    assert!(
        !(parse(pp) - parse("3")).expand().is_zero(),
        "pi is no number"
    );
    assert!(
        (parse(&format!("({pp}+1)^2")) - parse(&format!("{pp}^2+2*{pp}+1")))
            .expand()
            .is_zero(),
        "an identity in pi"
    );
    // through the module: the fixture's couplings carry pi
    let own = fixture("loop_order2_cut.json");
    let eq = me_equal(compare_models(&own, &own), "the fixture against itself");
    assert_eq!(eq.statement.as_deref(), Some(PI_STATEMENT));
    let mut doc: Value = serde_json::from_str(&own).unwrap();
    let renamed = {
        let c = doc["couplings"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|c| {
                c["expression"].as_str().is_some_and(|e| {
                    e.split(|x: char| !(x.is_ascii_alphanumeric() || x == '_'))
                        .any(|w| w == "pi")
                })
            })
            .expect("a coupling with pi");
        let re = |t: &str| {
            let mut out = String::new();
            let mut word = String::new();
            for x in t.chars().chain(std::iter::once(' ')) {
                if x.is_ascii_alphanumeric() || x == '_' {
                    word.push(x);
                } else {
                    out.push_str(if word == "pi" { "pj" } else { &word });
                    word.clear();
                    out.push(x);
                }
            }
            out.pop();
            out
        };
        let e = re(c["expression"].as_str().unwrap());
        c["expression"] = json!(e);
        if let Some(ts) = c["laurent"]["terms"].as_object_mut() {
            for t in ts.values_mut() {
                let r = re(t.as_str().unwrap());
                *t = json!(r);
            }
        }
        c["name"].as_str().unwrap().to_owned()
    };
    let b = doc.to_string();
    let err = typed(compare_models(&own, &b), ReaderRefusalKind::NotInClosedList).text;
    assert!(
        err.contains("pj"),
        "pi renamed pj on one side ({renamed}): {err}"
    );
    // both files declare pj: the renamed coupling is NOT ZERO against the original (the files differ by value)
    let with_pj = |t: &str| {
        let mut d: Value = serde_json::from_str(t).unwrap();
        d["parameters"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name": "pj", "nature": "external", "parameter_type": "real", "value": [1.0, 0.0]}));
        d.to_string()
    };
    // A DECIDED difference (the verdict Differ), not a refusal
    let err = me_differ(
        compare_models(&with_pj(&own), &with_pj(&b)),
        "pi against pj, both declared",
    );
    assert!(
        err.contains("not the same model by value"),
        "pi against pj, both declared: {err}"
    );
}

// ------------------------------------------------------------------- the readers' own symbols

fn external(name: &str) -> Value {
    json!({"name": name, "nature": "external", "parameter_type": "real"})
}

/// THE `I_` PAIR: both files declare `I_`; `g + I_ - 𝑖` against `g` (by value `I_ - 𝑖` is not zero: `I_` is a random
/// external) is NOT ZERO or refused in model equivalence AND in model values, on every path; a formal unit written
/// as the plain `I_` would make them the same model. Its CONTROL, `g + I_` against `g`: refused (`ReservedSpelling`)
/// everywhere.
#[test]
fn the_i_pair_is_not_zero_or_refused_in_both_readers() {
    let i_ = external("I_");
    let a = model(&["g + I_ - 𝑖"], std::slice::from_ref(&i_));
    let b = model(&["g"], std::slice::from_ref(&i_));
    not_zero_or_refused_everywhere(&a, &b, "g + I_ - 𝑖 against g, I_ declared");
    // the refusal is the declaration's, by name, in both readers
    let e = typed(compare(&a, &b, &SCOPE), ReaderRefusalKind::ReservedSpelling);
    assert!(e.text.contains("\"I_\""), "{e}");
    let e = typed(
        compare_models(&a.to_string(), &b.to_string()),
        ReaderRefusalKind::ReservedSpelling,
    );
    assert!(e.text.contains("\"I_\""), "{e}");
    // the control
    let c = model(&["g + I_"], std::slice::from_ref(&i_));
    refused_everywhere_by(
        &c,
        &model(&["g"], &[]),
        ReaderRefusalKind::ReservedSpelling,
        "\"I_\"",
    );
}

/// THE `dim` PAIR (a symbol `dim` made up for a traced metric in the parameters' namespace would collide with a
/// parameter): both files declare `dim`; `g*dim` on the structure `1` against `g` on the traced metric `Metric(-1,-1)`
/// (by value the parameter `dim` is not the dimension) is NOT ZERO or refused on every path. Its CONTROL, `g*dim`
/// against `g` on the structure `1`: refused (`ReservedSpelling`) everywhere.
#[test]
fn the_traced_metric_dim_is_not_zero_or_refused_in_both_readers() {
    let dim = external("dim");
    let a = model(&["g*dim"], std::slice::from_ref(&dim));
    let mut b = model(&["g"], std::slice::from_ref(&dim));
    b["lorentz_structures"][0]["structure"] = json!("Metric(-1,-1)");
    not_zero_or_refused_everywhere(
        &a,
        &b,
        "g*dim on 1 against g on Metric(-1,-1), dim declared",
    );
    // the refusal is the declaration's, by name, in both readers
    let e = typed(compare(&a, &b, &SCOPE), ReaderRefusalKind::ReservedSpelling);
    assert!(e.text.contains("\"dim\""), "{e}");
    let e = typed(
        compare_models(&a.to_string(), &b.to_string()),
        ReaderRefusalKind::ReservedSpelling,
    );
    assert!(e.text.contains("\"dim\""), "{e}");
    // the control
    let c = model(&["g*dim"], std::slice::from_ref(&dim));
    refused_everywhere_by(
        &c,
        &model(&["g"], &[]),
        ReaderRefusalKind::ReservedSpelling,
        "\"dim\"",
    );
}

/// `ZERO`: read from its DECLARATION, never by its name: declared external, it is a random external (NOT ZERO
/// against `0`); declared internal with the value 1 and no expression, it is refused (nothing to read); declared
/// internal with the expression `1`, it is 1; undeclared, it meets the closed list's refusal. The chain's
/// declaration (internal, value 0, no expression, read by no coupling) is admitted.
#[test]
fn zero_is_read_from_its_declaration_never_by_its_name() {
    let ext = external("ZERO");
    not_zero_or_refused_everywhere(
        &model(&["g + ZERO"], std::slice::from_ref(&ext)),
        &model(&["g"], std::slice::from_ref(&ext)),
        "ZERO declared external",
    );
    let one_by_value = json!({"name": "ZERO", "nature": "internal", "parameter_type": "real", "value": [1.0, 0.0], "expression": null});
    let a = model(&["g + ZERO"], std::slice::from_ref(&one_by_value));
    let b = model(&["g"], std::slice::from_ref(&one_by_value));
    not_zero_or_refused_everywhere(&a, &b, "ZERO internal with the value 1, no expression");
    // Nothing to read (an internal parameter without an expression): Unreadable
    let e = typed(compare(&a, &b, &SCOPE), ReaderRefusalKind::Unreadable);
    assert!(
        e.text.contains("ZERO") && e.text.contains("without an expression"),
        "{e}"
    );
    let one = internal("ZERO", "real", "1");
    not_zero_or_refused_everywhere(
        &model(&["g + ZERO"], std::slice::from_ref(&one)),
        &model(&["g"], std::slice::from_ref(&one)),
        "ZERO internal with the expression 1",
    );
    let c = compare(
        &model(&["g*ZERO"], std::slice::from_ref(&one)),
        &model(&["g"], std::slice::from_ref(&one)),
        &SCOPE,
    )
    .unwrap();
    assert!(
        c.failures.is_empty(),
        "ZERO = 1 read as 1: {:?}",
        c.failures
    );
    refused_everywhere(
        &model(&["g + ZERO"], &[]),
        &model(&["g"], &[]),
        "the undeclared name ZERO",
    );
    // the chain's declaration: admitted, read by no coupling
    let chain = json!({"name": "ZERO", "nature": "internal", "parameter_type": "real", "value": [0.0, 0.0], "expression": null});
    let m = model(&["g"], std::slice::from_ref(&chain));
    let c = compare(&m, &m, &SCOPE).expect("the chain's ZERO");
    assert!(c.failures.is_empty());
    me_equal(
        compare_models(&m.to_string(), &m.to_string()),
        "the chain's ZERO in model equivalence",
    );
}

/// A DECLARED name that contains `::`, or that is ANY internal spelling of the census
/// (`closed_list::INTERNAL_SPELLINGS`; `I_` first; the old plain spellings, and the reserved ones through `::`), is
/// refused by name (`ReservedSpelling`) on every path, as a parameter and as the epsilon (the epsilon may carry its own
/// old spelling `eps`). One plant per census spelling: a file that declares it cannot make a false zero.
#[test]
fn a_declared_name_with_double_colon_or_a_census_spelling_is_refused() {
    assert_eq!(INTERNAL_SPELLINGS[0].0, "I_", "I_ first");
    let b = model(&["g"], &[]);
    // every plant reported (one `PLANT` line each), then one assertion: a raw run shows each plant's outcome
    let mut not_refused: Vec<String> = Vec::new();
    let mut plant = |what: String, a: &Value, node: &str| {
        let f = refusal_failures(a, &b, ReaderRefusalKind::ReservedSpelling, node);
        if f.is_empty() {
            println!("PLANT\t{what}\trefused ReservedSpelling on every path");
        } else {
            println!("PLANT\t{what}\tNOT REFUSED BY NAME: {}", f.join("; "));
            not_refused.push(what);
        }
    };
    for (spelling, role, _) in INTERNAL_SPELLINGS {
        let text = format!("g + {spelling}");
        let a = model(&[text.as_str()], &[external(spelling)]);
        plant(
            format!("{spelling:?} declared as a parameter"),
            &a,
            &format!("{spelling:?}"),
        );
        if *role != "epsilon" {
            // as the epsilon
            let mut e = model(&["g"], &[]);
            e["regularization"] = json!({"epsilon": spelling});
            plant(
                format!("{spelling:?} declared as the epsilon"),
                &e,
                &format!("{spelling:?}"),
            );
        }
    }
    // the epsilon's own old spelling: admitted as the epsilon
    let mut own = model(&["g*eps"], &[]);
    own["regularization"] = json!({"epsilon": "eps"});
    compare(&own, &own, &SCOPE).expect("the epsilon named eps");
    // `::`: the reserved spellings themselves, another namespace's, any
    for name in [
        closed_list::RESERVED_UNIT,
        closed_list::RESERVED_PI,
        closed_list::RESERVED_EPSILON,
        closed_list::RESERVED_EVANESCENT,
        closed_list::RESERVED_DIMENSION,
        "feynkit_renorm_param::g",
        "a::b",
    ] {
        let a = model(&["g"], &[external(name)]);
        plant(
            format!("{name:?} declared as a parameter"),
            &a,
            "contains `::`",
        );
        let mut e = model(&["g"], &[]);
        e["regularization"] = json!({"epsilon": name});
        plant(
            format!("{name:?} declared as the epsilon"),
            &e,
            "contains `::`",
        );
    }
    assert!(
        not_refused.is_empty(),
        "plants NOT refused by name ({}): {not_refused:?}",
        not_refused.len()
    );
}

/// The epsilon by its ROLE: one file's epsilon `ep`, the other's PARAMETER `ep`: NOT ZERO or refused on every path
/// (model values and model equivalence hold the epsilon under its reserved spelling; M1's reader reads both files by
/// name: `closed_list::admit_pair` refuses it, `EpsilonDeclaration`).
#[test]
fn one_files_epsilon_is_never_the_other_files_parameter() {
    let mut a = model(&["g*ep"], &[]);
    a["regularization"] = json!({"epsilon": "ep"});
    let b = model(&["g*ep"], &[external("ep")]);
    not_zero_or_refused_everywhere(&a, &b, "the epsilon ep against the parameter ep");
    let spec = Model::builtin("sm_one_family").unwrap();
    for e in [
        m1(&spec, &a, &b).unwrap_err(),
        m1(&spec, &b, &a).unwrap_err(),
    ] {
        assert!(
            e.contains(closed_list::EPSILON_DECLARATION) && e.contains("\"ep\""),
            "{e}"
        );
    }
    // two epsilons of different names are the same epsilon by role in the readers that hold it so
    let mut c = model(&["g*eps"], &[]);
    c["regularization"] = json!({"epsilon": "eps"});
    let r = compare(&a, &c, &SCOPE).unwrap();
    assert!(
        r.failures.is_empty(),
        "ep and eps, both the epsilon: {:?}",
        r.failures
    );
}

// ------------------------------------------------------------------------------------------- the census of the heads

// ------------------------------------------------------- the declared tag and the honest inputs

// ---------------------------------------------------------------------------- the BMHV bar, the head lab, the heads

/// `bmhv::bar` is admitted with ONE argument in a LORENTZ structure only ([`RULED_HEADS`]). Plants, each refused by
/// the one name naming it on every path: another `bmhv::<x>`, the bar with two arguments and with none, the bare
/// name, the bar in a colour structure, the bar in a coupling.
#[test]
fn bmhv_bar_is_admitted_with_one_argument_in_a_lorentz_structure_only() {
    for r in RULED_HEADS {
        assert!(HEADS.contains(r), "{r:?} is in the readers' table");
    }
    for structure in [
        "Gamma(idx(1,1),idx(1,3),dummy(1))*ProjM(dummy(1),idx(1,2))*bmhv::bar(idx(1,1))",
        "Metric(idx(1,1),dummy(1))*bmhv::bar(dummy(1))",
        "P(dummy(1),2)*Gamma(dummy(1),idx(1,3),dummy(2))*bmhv::hat(dummy(1))",
    ] {
        closed_list::admit_structure(Kind::Lorentz, structure, "a Lorentz structure")
            .unwrap_or_else(|e| panic!("{structure}: {e}"));
    }
}

/// A plant in a Lorentz structure: the model whose structure is `structure` is refused by the one name naming
/// `node` on every path (ONE test per plant, so that each without-fix run reaches its own plant).
fn bmhv_lorentz_plant(structure: &str, node: &str) {
    let b = model(&["g"], &[]);
    let mut a = model(&["g"], &[]);
    a["lorentz_structures"][0]["structure"] = json!(structure);
    refused_everywhere(&a, &b, node);
    println!("PLANT\tLorentz {structure}\trefused naming {node:?}");
}

/// A plant in a colour structure: the BMHV `head` with one argument, refused naming it on every path.
fn bmhv_colour_plant(head: &str) {
    let b = model(&["g"], &[]);
    let mut a = model(&["g"], &[]);
    a["vertex_rules"][0]["color_structures"] = json!([format!("{head}(1)")]);
    refused_everywhere(
        &a,
        &b,
        &format!("the head {head} with 1 argument(s), not in the colour"),
    );
    println!("PLANT\tcolour {head}(1)\trefused");
}

/// A plant in a coupling: `g*head(1)`, refused naming the undeclared name `bmhv` on every path.
fn bmhv_coupling_plant(head: &str) {
    let b = model(&["g"], &[]);
    let a = model(&[&format!("g*{head}(1)")], &[]);
    refused_everywhere(&a, &b, "the undeclared name bmhv ");
    println!("PLANT\tcoupling g*{head}(1)\trefused");
}

/// The bar: another `bmhv::<x>` (`bmhv::tilde`) refused naming it on every path.
#[test]
fn bmhv_bar_plant_another_bmhv_head_is_refused() {
    bmhv_lorentz_plant(
        "bmhv::tilde(idx(1,1))",
        "the head bmhv::tilde with 1 argument(s), not in the Lorentz",
    );
}

/// The bar: two arguments, refused naming it on every path.
#[test]
fn bmhv_bar_plant_two_arguments_is_refused() {
    bmhv_lorentz_plant(
        "bmhv::bar(idx(1,1),idx(1,2))",
        "the head bmhv::bar with 2 argument(s), not in the Lorentz",
    );
}

/// The bar: no argument, refused naming it on every path.
#[test]
fn bmhv_bar_plant_no_argument_is_refused() {
    bmhv_lorentz_plant(
        "bmhv::bar()",
        "the head bmhv::bar with 0 argument(s), not in the Lorentz",
    );
}

/// The bar: the bare name, refused naming it on every path.
#[test]
fn bmhv_bar_plant_the_bare_name_is_refused() {
    bmhv_lorentz_plant("bmhv::bar", "the name bmhv::bar outside a head");
}

/// The bar: in a colour structure, refused naming it on every path.
#[test]
fn bmhv_bar_plant_in_a_colour_structure_is_refused() {
    bmhv_colour_plant("bmhv::bar");
}

/// The bar: in a coupling, refused naming `bmhv` on every path.
#[test]
fn bmhv_bar_plant_in_a_coupling_is_refused() {
    bmhv_coupling_plant("bmhv::bar");
}

/// The fixture `loop_order2_cut.json` with the Lorentz structure `L32` (rule `DeltaS1_B_B`) times `extra`.
fn with_bar(extra: &str) -> Value {
    let mut doc: Value = serde_json::from_str(&fixture("loop_order2_cut.json")).unwrap();
    if !extra.is_empty() {
        let l = doc["lorentz_structures"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|l| l["name"] == "L32")
            .unwrap();
        let s = format!("{}*{extra}", l["structure"].as_str().unwrap());
        l["structure"] = json!(s);
    }
    doc
}

/// `bmhv::bar` is OPAQUE (no identity is applied to it) and model values gives NO RESULT on it ([`NO_RESULT`]). On a
/// written model (the fixture `loop_order2_cut.json`, Lorentz structure `L32` of rule `DeltaS1_B_B`): the same
/// structure with and without the bar, and the bar on another index. On every path between the two files the pair is
/// never EQUAL: model values refuses each file with the bar by [`NO_RESULT_IN_THIS_READER`] naming `bmhv::bar` (in each
/// prime field: `compare_in_family`), and model equivalence, which decides a group whose canonical texts differ by
/// model values, refuses it by that name. The file with the bar against itself: model equivalence reads it EQUAL (the
/// same canonical texts; the head carried as an unknown factor), model values refuses it by name.
#[test]
fn bmhv_bar_is_opaque_and_model_values_gives_no_result_on_it() {
    declare();
    let named = |o: &PathOutcome| {
        refused_naming(o, ReaderRefusalKind::NoResultInThisReader, &["bmhv::bar"])
    };
    let plain = with_bar("");
    let on1 = with_bar("bmhv::bar(idx(1,1))");
    closed_list::admit_model(&on1).expect("the bar admitted");
    // The bar on another index is its own test (bmhv_bar_on_another_index_is_never_equal)
    let what = "with and without the bar";
    not_zero_or_refused_everywhere(&on1, &plain, what);
    named_on_every_pair_path(&on1, &plain, what, &named);
    let t = on1.to_string();
    me_equal(
        compare_models(&t, &t),
        "the file with the bar against itself: model equivalence EQUAL",
    );
    let Err(e) = compare(&on1, &on1, &SCOPE) else {
        panic!("model values read the file with the bar")
    };
    let e = PathOutcome::Refused(e);
    assert!(named(&e), "model values on the file with the bar: {e:?}");
    println!(
        "SELF\tmodel equivalence EQUAL\tmodel values {:.240}",
        e.text()
    );
}

/// The bar, the bar on ANOTHER index (`idx(1,1)` against `idx(1,2)`): never EQUAL on any path between the two
/// files, refused by [`NO_RESULT_IN_THIS_READER`] naming `bmhv::bar` (its own test, so that each without-fix run
/// reaches it).
#[test]
fn bmhv_bar_on_another_index_is_never_equal() {
    declare();
    let named = |o: &PathOutcome| {
        refused_naming(o, ReaderRefusalKind::NoResultInThisReader, &["bmhv::bar"])
    };
    let on1 = with_bar("bmhv::bar(idx(1,1))");
    let on2 = with_bar("bmhv::bar(idx(1,2))");
    let what = "the bar on another index";
    not_zero_or_refused_everywhere(&on1, &on2, what);
    named_on_every_pair_path(&on1, &on2, what, &named);
}

/// The pair paths of the BMHV plants between two files: model equivalence both ways, model values both ways, model
/// values in each prime field (`compare_in_family`). Each must refuse the pair by a name `named` accepts: never EQUAL.
fn named_on_every_pair_path(
    a: &Value,
    b: &Value,
    what: &str,
    named: &dyn Fn(&PathOutcome) -> bool,
) {
    let (at, bt) = (a.to_string(), b.to_string());
    for (path, e) in [
        ("model equivalence", me_outcome(compare_models(&at, &bt))),
        (
            "model equivalence, reversed",
            me_outcome(compare_models(&bt, &at)),
        ),
        (
            "model values",
            compare(a, b, &SCOPE).err().map(PathOutcome::Refused),
        ),
        (
            "model values, reversed",
            compare(b, a, &SCOPE).err().map(PathOutcome::Refused),
        ),
        (
            "model values, each prime field",
            compare_in_family(a, b, &SCOPE)
                .err()
                .map(PathOutcome::Refused),
        ),
    ] {
        let e = e.unwrap_or_else(|| panic!("{what}: {path} read it without the named refusal"));
        assert!(named(&e), "{what}: {path}: {e:?}");
        println!("PLANT\t{what}\t{path}\t{:.240}", e.text());
    }
}

/// `bmhv::hat` with ONE argument is admitted EXACTLY as `bmhv::bar` under the same rules ([`RULED_HEADS`]). The hat
/// with two arguments and with none, the bare name, the hat in a colour structure and the hat in a coupling, each
/// refused by the one name naming it on every path (each prime field included).
#[test]
fn bmhv_hat_is_admitted_with_one_argument_in_a_lorentz_structure_only() {
    assert!(RULED_HEADS.contains(&(Kind::Lorentz, "bmhv::hat", 1)));
    assert!(HEADS.contains(&(Kind::Lorentz, "bmhv::hat", 1)));
    for structure in [
        "Metric(idx(1,1),dummy(1))*bmhv::hat(dummy(1))",
        "Metric(idx(1,1),dummy(1))*bmhv::bar(dummy(1))*bmhv::hat(idx(1,1))",
    ] {
        closed_list::admit_structure(Kind::Lorentz, structure, "a Lorentz structure")
            .unwrap_or_else(|e| panic!("{structure}: {e}"));
    }
}

/// The hat: two arguments, refused naming it on every path (one test per plant).
#[test]
fn bmhv_hat_plant_two_arguments_is_refused() {
    bmhv_lorentz_plant(
        "bmhv::hat(idx(1,1),idx(1,2))",
        "the head bmhv::hat with 2 argument(s), not in the Lorentz",
    );
}

/// The hat: no argument, refused naming it on every path.
#[test]
fn bmhv_hat_plant_no_argument_is_refused() {
    bmhv_lorentz_plant(
        "bmhv::hat()",
        "the head bmhv::hat with 0 argument(s), not in the Lorentz",
    );
}

/// The hat: the bare name, refused naming it on every path.
#[test]
fn bmhv_hat_plant_the_bare_name_is_refused() {
    bmhv_lorentz_plant("bmhv::hat", "the name bmhv::hat outside a head");
}

/// The hat: in a colour structure, refused naming it on every path.
#[test]
fn bmhv_hat_plant_in_a_colour_structure_is_refused() {
    bmhv_colour_plant("bmhv::hat");
}

/// The hat: in a coupling, refused naming `bmhv` on every path.
#[test]
fn bmhv_hat_plant_in_a_coupling_is_refused() {
    bmhv_coupling_plant("bmhv::hat");
}

/// The same for the hat, as [`bmhv_bar_is_opaque_and_model_values_gives_no_result_on_it`] for the bar: on the written
/// model (`loop_order2_cut.json`, `L32`), with and without the hat, and the hat on another index, are never EQUAL on
/// any path between the two files (each prime field included): model values refuses by [`NO_RESULT_IN_THIS_READER`]
/// naming `bmhv::hat`, model equivalence by that name. The file with the hat against itself: model equivalence EQUAL
/// (the head opaque), model values refused by name.
#[test]
fn bmhv_hat_is_opaque_and_model_values_gives_no_result_on_it() {
    declare();
    let named = |o: &PathOutcome| {
        refused_naming(o, ReaderRefusalKind::NoResultInThisReader, &["bmhv::hat"])
    };
    let plain = with_bar("");
    let on1 = with_bar("bmhv::hat(idx(1,1))");
    closed_list::admit_model(&on1).expect("the hat admitted");
    // The hat on another index is its own test (bmhv_hat_on_another_index_is_never_equal)
    let what = "with and without the hat";
    not_zero_or_refused_everywhere(&on1, &plain, what);
    named_on_every_pair_path(&on1, &plain, what, &named);
    let t = on1.to_string();
    me_equal(
        compare_models(&t, &t),
        "the file with the hat against itself: model equivalence EQUAL",
    );
    let Err(e) = compare(&on1, &on1, &SCOPE) else {
        panic!("model values read the file with the hat")
    };
    let e = PathOutcome::Refused(e);
    assert!(named(&e), "model values on the file with the hat: {e:?}");
    println!(
        "SELF\tmodel equivalence EQUAL\tmodel values {:.240}",
        e.text()
    );
}

/// The hat, the hat on ANOTHER index (`idx(1,1)` against `idx(1,2)`): never EQUAL on any path between the two
/// files, refused by [`NO_RESULT_IN_THIS_READER`] naming `bmhv::hat`.
#[test]
fn bmhv_hat_on_another_index_is_never_equal() {
    declare();
    let named = |o: &PathOutcome| {
        refused_naming(o, ReaderRefusalKind::NoResultInThisReader, &["bmhv::hat"])
    };
    let on1 = with_bar("bmhv::hat(idx(1,1))");
    let on2 = with_bar("bmhv::hat(idx(1,2))");
    let what = "the hat on another index";
    not_zero_or_refused_everywhere(&on1, &on2, what);
    named_on_every_pair_path(&on1, &on2, what, &named);
}

/// A further plant: `bmhv::hat(x)` replaced by `bmhv::bar(x)` on the SAME argument is never EQUAL on any path, each
/// prime field included: two opaque heads never share a key. Model equivalence keeps the two heads apart in its
/// canonical texts (else it would read the pair EQUAL), so the group goes to model values, which refuses by
/// [`NO_RESULT_IN_THIS_READER`] naming the BMHV head its walk meets first.
#[test]
fn bmhv_hat_and_bmhv_bar_on_the_same_argument_never_share_a_key() {
    declare();
    let named = |o: &PathOutcome| {
        refused_naming(
            o,
            ReaderRefusalKind::NoResultInThisReader,
            &["bmhv::hat", "bmhv::bar"],
        )
    };
    for x in ["idx(1,1)", "idx(1,2)"] {
        let hat = with_bar(&format!("bmhv::hat({x})"));
        let bar = with_bar(&format!("bmhv::bar({x})"));
        let what = format!("bmhv::hat({x}) against bmhv::bar({x})");
        not_zero_or_refused_everywhere(&hat, &bar, &what);
        named_on_every_pair_path(&hat, &bar, &what, &named);
    }
}

// plants on the bar and the hat inside labels and on contracted indices

/// The fixture `loop_order2_cut.json` with the Lorentz structure `L32` (rule `DeltaS1_B_B`, two vector legs) REPLACED
/// by `text`.
fn with_structure(text: &str) -> Value {
    let mut doc: Value = serde_json::from_str(&fixture("loop_order2_cut.json")).unwrap();
    let l = doc["lorentz_structures"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|l| l["name"] == "L32")
        .unwrap();
    l["structure"] = json!(text);
    doc
}

/// The two-leg structure (the writer's form) times `head`.
fn d1_two_legs(head: &str) -> String {
    format!(
        "Metric(idx(1,1),dummy(1))*P(dummy(1),2)*Metric(idx(1,2),dummy(2))*P(dummy(2),1)*{head}"
    )
}

/// DIFFER (model equivalence's differences) or model values' named refusal of a BMHV head (the group whose canonical
/// texts differ goes to model values).
fn differ_or_no_result(o: &PathOutcome) -> bool {
    matches!(o, PathOutcome::Differ(_))
        || refused_naming(o, ReaderRefusalKind::NoResultInThisReader, &["bmhv::"])
}

/// `a` against `b` is never EQUAL. Model equivalence, the deciding path (both ways), gives a text `named` accepts;
/// then every path between the two files is NOT ZERO or refused. Each outcome printed (a PLANT line).
fn d1_never_equal(a: &Value, b: &Value, what: &str, named: &dyn Fn(&PathOutcome) -> bool) {
    declare();
    let (at, bt) = (a.to_string(), b.to_string());
    for (path, r) in [
        ("model equivalence", compare_models(&at, &bt)),
        ("model equivalence, reversed", compare_models(&bt, &at)),
    ] {
        let e = me_outcome(r)
            .unwrap_or_else(|| panic!("{what}: {path} read the pair EQUAL (a false zero)"));
        assert!(
            named(&e),
            "{what}: {path}: neither DIFFER nor the named refusal: {e:?}"
        );
        println!("PLANT\t{what}\t{path}\t{:.240}", e.text());
    }
    not_zero_or_refused_everywhere(a, b, what);
}

/// The bar on the OTHER contracted index, `bmhv::bar(dummy(1))` against `bmhv::bar(dummy(2))`, each dummy contracted by
/// a metric with a leg's index. Without the fix model equivalence moved the index only into the metric's partner slot,
/// left the bar on a dangling dummy and renamed it `dummy(100)` on both sides: EQUAL. With it the label is carried into
/// the bar's argument (`bmhv::bar(idx(1,1))` against `bmhv::bar(idx(1,2))`): never EQUAL.
#[test]
fn the_bar_on_the_other_contracted_index_is_never_equal() {
    let a = with_structure(&d1_two_legs("bmhv::bar(dummy(1))"));
    let b = with_structure(&d1_two_legs("bmhv::bar(dummy(2))"));
    closed_list::admit_model(&a).expect("P1's A admitted (the writer's form)");
    closed_list::admit_model(&b).expect("P1's B admitted");
    d1_never_equal(
        &a,
        &b,
        "P1 bmhv::bar(dummy(1)) against bmhv::bar(dummy(2))",
        &differ_or_no_result,
    );
}

/// A label wrapping a head, `Metric(idx(1,1),dummy(X))*P(dummy(X),2)` with `X` = `bmhv::bar(1)` or `bmhv::hat(1)`,
/// against the same with `dummy(1)` and against each other. Without the fix the closed list admitted it and both
/// readers read `dummy(..)` as a bare label (EQUAL to `dummy(1)`). With it the closed list refuses each
/// `NotInClosedList` naming the label, on every path (each reader called directly: the unit tests
/// `model_values::r88f_d1_tests` and `model_equivalence::tests::p2_*`).
#[test]
fn a_label_wrapping_a_head_is_refused_by_name_on_every_path() {
    let p2 = |x: &str| {
        let mut m = model(&["g"], &[]);
        m["lorentz_structures"][0]["structure"] =
            json!(format!("Metric(idx(1,1),dummy({x}))*P(dummy({x}),2)"));
        m
    };
    let (bar, plain, hat) = (p2("bmhv::bar(1)"), p2("1"), p2("bmhv::hat(1)"));
    closed_list::admit_model(&plain).expect("dummy(1) admitted (the census shape)");
    for (what, a) in [("dummy(bmhv::bar(1))", &bar), ("dummy(bmhv::hat(1))", &hat)] {
        let e = typed(
            closed_list::admit_model(a),
            ReaderRefusalKind::NotInClosedList,
        );
        assert!(e.text.contains("the label dummy"), "{what}: {e:.400}");
        refused_everywhere_by(
            a,
            &plain,
            ReaderRefusalKind::NotInClosedList,
            "the label dummy",
        );
        println!("PLANT\tP2 {what} against dummy(1)\trefused naming the label dummy on every path");
    }
    // the two refused files against each other: the pair paths (neither side admitted, so no group keys)
    named_on_every_pair_path(
        &bar,
        &hat,
        "P2 dummy(bmhv::bar(1)) against dummy(bmhv::hat(1))",
        &|o: &PathOutcome| {
            refused_naming(o, ReaderRefusalKind::NotInClosedList, &["the label dummy"])
        },
    );
}

/// The bar against the hat on the SAME contracted index (A against A with `bmhv::hat(dummy(1))`): never
/// EQUAL (a guard: the two heads keep apart with and without the carried label).
#[test]
fn bar_against_hat_on_the_same_contracted_index_is_never_equal() {
    let a = with_structure(&d1_two_legs("bmhv::bar(dummy(1))"));
    let b = with_structure(&d1_two_legs("bmhv::hat(dummy(1))"));
    d1_never_equal(
        &a,
        &b,
        "P3 bmhv::bar(dummy(1)) against bmhv::hat(dummy(1))",
        &differ_or_no_result,
    );
}

/// A dangling dummy, A times `bmhv::bar(dummy(3))` where `dummy(3)` occurs nowhere else. Without the fix model
/// equivalence renamed it `dummy(100)`: the file read EQUAL with itself and with the same file whose dangling label is
/// `dummy(4)`. With it model equivalence refuses it `DanglingDummy` (both ways), never renamed.
#[test]
fn a_dangling_dummy_is_refused_by_name() {
    declare();
    let a = with_structure(&format!(
        "{}*bmhv::bar(dummy(3))",
        d1_two_legs("bmhv::bar(dummy(1))")
    ));
    let b = with_structure(&format!(
        "{}*bmhv::bar(dummy(4))",
        d1_two_legs("bmhv::bar(dummy(1))")
    ));
    closed_list::admit_model(&a)
        .expect("P4 admitted by the closed list (a label's count is the reader's)");
    for (what, x, y) in [
        ("P4 against itself", &a, &a),
        ("P4 against dummy(4)", &a, &b),
    ] {
        let (xt, yt) = (x.to_string(), y.to_string());
        for (path, r) in [
            ("model equivalence", compare_models(&xt, &yt)),
            ("model equivalence, reversed", compare_models(&yt, &xt)),
        ] {
            let e = me_refused(
                r,
                ReaderRefusalKind::DanglingDummy,
                &format!("{what}: {path} (the dangling dummy renamed)"),
            );
            assert!(
                (e.name == "dummy(3)" || e.name == "dummy(4)") && e.text.contains(&e.name),
                "{what}: {path}: DanglingDummy not naming the dummy: {} {:.400}",
                e.name,
                e.text
            );
            println!("PLANT\t{what}\t{path}\t{}\t{:.240}", e.name, e.text);
        }
    }
    not_zero_or_refused_everywhere(&a, &b, "P4 against dummy(4)");
}

// the plants

/// `a` against `b` is refused `NotInClosedList` naming `node`: model equivalence both ways (never EQUAL), the closed
/// list on each side, and every pair path. Each outcome printed (a PLANT line).
fn n1_refused_by_name(a: &Value, b: &Value, what: &str, node: &str) {
    declare();
    let named = |o: &PathOutcome| refused_naming(o, ReaderRefusalKind::NotInClosedList, &[node]);
    let (at, bt) = (a.to_string(), b.to_string());
    for (path, r) in [
        ("model equivalence", compare_models(&at, &bt)),
        ("model equivalence, reversed", compare_models(&bt, &at)),
    ] {
        let e = me_refused(
            r,
            ReaderRefusalKind::NotInClosedList,
            &format!("{what}: {path}"),
        );
        assert!(
            e.text.contains(node),
            "{what}: {path}: NotInClosedList not naming {node}: {e:.400}"
        );
    }
    for (side, x) in [("A", a), ("B", b)] {
        let e = closed_list::admit_model(x)
            .err()
            .unwrap_or_else(|| panic!("{what}: {side} ADMITTED by the closed list"));
        let e = PathOutcome::Refused(e);
        assert!(named(&e), "{what}: {side}: {e:?}");
        println!("PLANT\t{what}\tthe closed list, {side}\t{:.240}", e.text());
    }
    named_on_every_pair_path(a, b, what, &named);
}

/// The bar and the hat on the bare negative integers `-3`, `-4`, swapped. Without the fix the closed list admitted
/// a BMHV head on `-n` and model equivalence renamed `-3`, `-4` as a pair: EQUAL. With it an opaque head's argument
/// is a label: refused naming the opaque head on every path.
#[test]
fn bar_and_hat_on_bare_negative_integers_are_refused_by_name() {
    let a = with_structure(&d1_two_legs("bmhv::bar(-3)*bmhv::hat(-4)"));
    let b = with_structure(&d1_two_legs("bmhv::hat(-3)*bmhv::bar(-4)"));
    n1_refused_by_name(
        &a,
        &b,
        "N1a bmhv::bar(-3)*bmhv::hat(-4) against bmhv::hat(-3)*bmhv::bar(-4)",
        "the opaque head bmhv::",
    );
}

/// The same inside a label, `idx(-3,1)`, `idx(-4,1)`. Without the fix the label took a negative integer and model
/// equivalence renamed the `-n` inside it: EQUAL. With it a label's integers are positive: refused naming the label
/// `idx` on every path.
#[test]
fn a_label_with_a_negative_integer_is_refused_by_name() {
    let a = with_structure(&d1_two_legs("bmhv::bar(idx(-3,1))*bmhv::hat(idx(-4,1))"));
    let b = with_structure(&d1_two_legs("bmhv::hat(idx(-3,1))*bmhv::bar(idx(-4,1))"));
    n1_refused_by_name(
        &a,
        &b,
        "N1b bmhv::bar(idx(-3,1))*bmhv::hat(idx(-4,1)) against the swap",
        "the label idx",
    );
}

/// A second bar on a bare `-3` against the same on `-4`, each occurring once. Without the fix the `-n` was renamed
/// as if it were paired: EQUAL. With it: refused naming the opaque head on every path.
#[test]
fn a_second_bar_on_a_bare_negative_integer_is_refused_by_name() {
    let a = with_structure(&d1_two_legs("bmhv::bar(dummy(1))*bmhv::bar(-3)"));
    let b = with_structure(&d1_two_legs("bmhv::bar(dummy(1))*bmhv::bar(-4)"));
    n1_refused_by_name(
        &a,
        &b,
        "N1c bmhv::bar(dummy(1))*bmhv::bar(-3) against bmhv::bar(-4)",
        "the opaque head bmhv::bar",
    );
}

/// The same root with no BMHV head: `P(-3,1)*P(-4,2)` against `P(-4,1)*P(-3,2)`, each `-n` occurring once. The closed
/// list admits both (a label's count is the reader's). Without the fix the count saw `dummy(n)` only and model
/// equivalence renamed `-3`, `-4`: EQUAL. With it the count sees every renamed label: `DanglingDummy` naming the `-n`,
/// both ways.
#[test]
fn a_bare_negative_integer_that_occurs_once_is_refused_by_name() {
    declare();
    let what = "N1d P(-3,1)*P(-4,2) against P(-4,1)*P(-3,2)";
    let a = with_structure(&d1_two_legs("P(-3,1)*P(-4,2)"));
    let b = with_structure(&d1_two_legs("P(-4,1)*P(-3,2)"));
    closed_list::admit_model(&a).expect("N1d's A admitted by the closed list");
    closed_list::admit_model(&b).expect("N1d's B admitted by the closed list");
    let (at, bt) = (a.to_string(), b.to_string());
    for (path, r) in [
        ("model equivalence", compare_models(&at, &bt)),
        ("model equivalence, reversed", compare_models(&bt, &at)),
    ] {
        let e = me_refused(
            r,
            ReaderRefusalKind::DanglingDummy,
            &format!("{what}: {path} (the bare -n renamed)"),
        );
        assert!(
            (e.name == "-3" || e.name == "-4") && e.text.contains(&format!("dummy {}", e.name)),
            "{what}: {path}: DanglingDummy not naming the -n: {} {:.400}",
            e.name,
            e.text
        );
        println!("PLANT\t{what}\t{path}\t{}\t{:.240}", e.name, e.text);
    }
    not_zero_or_refused_everywhere(&a, &b, what);
}

/// The bar and the hat swapped on the two contracted indices. If the labels were not carried, both dummies would
/// dangle and be renamed: EQUAL. The labels are carried (`bmhv::bar(idx(1,1))*bmhv::hat(idx(1,2))` against
/// `bmhv::hat(idx(1,1))*bmhv::bar(idx(1,2))`): never EQUAL.
#[test]
fn bar_and_hat_swapped_on_the_contracted_indices_is_never_equal() {
    let a = with_structure(&d1_two_legs("bmhv::bar(dummy(1))*bmhv::hat(dummy(2))"));
    let b = with_structure(&d1_two_legs("bmhv::hat(dummy(1))*bmhv::bar(dummy(2))"));
    closed_list::admit_model(&a).expect("P3' A admitted (the writer's form)");
    closed_list::admit_model(&b).expect("P3' B admitted");
    d1_never_equal(
        &a,
        &b,
        "P3' bmhv::bar(dummy(1))*bmhv::hat(dummy(2)) against the swap",
        &differ_or_no_result,
    );
}

/// An attribute group `{` that is not closed in a store's text is refused by name, never a panic (it left the
/// scanner past the end, and `Scan::end` sliced past it).
#[test]
fn an_unclosed_attribute_group_is_refused_by_name_not_a_panic() {
    let d = StoreDeclared {
        parameters: BTreeSet::from(["g".to_owned()]),
        ..StoreDeclared::default()
    };
    closed_list::admit_store_text("feynkit_renorm_param::g", &d, "a store's value")
        .expect("the declared parameter admitted (the control)");
    let e = closed_list::admit_store_text("feynkit_renorm_param::g::{x", &d, "a store's value")
        .expect_err("an unclosed attribute group ADMITTED");
    assert!(
        e.kind == ReaderRefusalKind::NotInClosedList && e.text.contains("not closed"),
        "{:?} {e:.400}",
        e.kind
    );
    println!("PLANT\tD4 feynkit_renorm_param::g::{{x\t{e:.200}");
}

/// A file with a reserved-spelled parameter (`I_`) and a Laurent block. The closed list's `declared` refuses it
/// `ReservedSpelling`; an engine reader that read it with `.ok()` failed instead as "not the file's epsilon None".
fn file_with_two_heads() -> Value {
    let mut doc = model(
        &["g"],
        &[json!({"name": "I_", "nature": "external", "parameter_type": "real"})],
    );
    doc["couplings"][0]["laurent"] = json!({"variable": "eps", "terms": {"0": "g"}});
    doc["particles"][0]["multiplet"] = json!({"name": "phi"});
    let e = closed_list::declared(&doc).expect_err("I_ is a reserved spelling");
    assert_eq!(e.kind, ReaderRefusalKind::ReservedSpelling, "{e:.300}");
    doc
}

/// `second_contraction::vertex::ModelData::read` passes on the named refusal of the declarations.
#[test]
fn second_contraction_passes_on_the_named_refusal() {
    let Err(e) =
        feynkit_renorm::second_contraction::vertex::ModelData::read(&file_with_two_heads().to_string(), false)
    else {
        panic!("the file read by second_contraction")
    };
    let e = e.to_string();
    assert!(
        e.contains(closed_list::RESERVED_SPELLING),
        "not ReservedSpelling: {e:.400}"
    );
    println!("PLANT\tD7 second_contraction\t{e:.200}");
}

/// `rigid_su2::premise` passes on the named refusal of the declarations.
#[test]
fn rigid_su2_passes_on_the_named_refusal() {
    let table = feynkit_renorm::rigid_su2::Su2Table {
        factor: "W".into(),
        particles: BTreeMap::new(),
    };
    let Err(e) = feynkit_renorm::rigid_su2::premise(&file_with_two_heads(), &table) else {
        panic!("the file read by rigid_su2")
    };
    let e = e.to_string();
    assert!(
        e.contains(closed_list::RESERVED_SPELLING),
        "not ReservedSpelling: {e:.400}"
    );
    println!("PLANT\tD7 rigid_su2\t{e:.200}");
}

/// NAMED LIMIT: model values gives no result on a model in multiplet form: the colour head `lab` (admitted by the
/// closed list, in the census) is refused by [`NO_RESULT_IN_THIS_READER`] naming it, with its reason, never
/// evaluated (no `lab` arm).
#[test]
fn model_values_gives_no_result_on_the_colour_head_lab_by_name() {
    declare();
    let mut a = model(&["g"], &[]);
    a["vertex_rules"][0]["color_structures"] = json!(["lab(1)"]);
    closed_list::admit_model(&a).expect("lab admitted by the closed list");
    for (path, e) in [
        ("compare", compare(&a, &a, &SCOPE).err()),
        ("compare_in_family", compare_in_family(&a, &a, &SCOPE).err()),
        ("compare_keys", compare_keys(&a, &a, &group_keys(&a)).err()),
    ] {
        let e = e.unwrap_or_else(|| panic!("{path} read lab"));
        assert!(
            e.kind == ReaderRefusalKind::NoResultInThisReader
                && e.name == "lab"
                && e.text.contains("colour head lab")
                && e.text.contains("multiplet form"),
            "{path}: {:?} {} {:.400}",
            e.kind,
            e.name,
            e.text
        );
    }
}

/// The names of `functional::Heads` (`functional.rs`, `Heads` and `heads()`), every field: the destructuring has no
/// `..`, so a field added to `Heads` fails to compile here until it is listed.
fn functional_head_names() -> Vec<String> {
    let feynkit_renorm::functional::Heads {
        lor,
        spin,
        adj,
        fund,
        flav,
        g,
        gbar,
        ghat,
        eps,
        p,
        sp,
        spbar,
        sphat,
        gamma,
        gammabar,
        gammahat,
        gamma5,
        pl,
        pr,
        delta,
        t,
        f,
        dsym,
        epsf,
        d,
        occ,
        dv,
    } = feynkit_renorm::functional::heads();
    [
        lor, spin, adj, fund, flav, g, gbar, ghat, eps, p, sp, spbar, sphat, gamma, gammabar,
        gammahat, gamma5, pl, pr, delta, t, f, dsym, epsf, d, occ, dv,
    ]
    .iter()
    .map(|s| s.get_name().to_owned())
    .collect()
}

/// the heads of a source the readers' table does not hold: (kind, head, arity) not in [`HEADS`] (a name without an
/// arity: any arity) and not named in [`NO_RESULT`] with its reason.
fn uncovered(found: &BTreeSet<(Kind, String, Option<usize>)>) -> Vec<String> {
    found
        .iter()
        .filter(|(k, h, a)| {
            let held = HEADS
                .iter()
                .any(|(k2, h2, a2)| k2 == k && h2 == h && a.is_none_or(|a| a == *a2));
            let named = NO_RESULT
                .iter()
                .any(|(_, k2, h2, why)| k2 == k && h2 == h && !why.is_empty());
            !held && !named
        })
        .map(|(k, h, a)| format!("{k:?} {h} {a:?}"))
        .collect()
}

/// every name of `functional::Heads` is a store head of the readers' table ([`HEADS`]) or named in [`NO_RESULT`] with
/// its reason; a name missing fails by name.
#[test]
fn the_head_table_holds_every_name_of_functional_heads() {
    let names = functional_head_names();
    for n in &names {
        assert!(n.starts_with("feynkit_renorm::"), "{n}");
    }
    let found = names.into_iter().map(|n| (Kind::Store, n, None)).collect();
    let u = uncovered(&found);
    assert!(u.is_empty(), "missing from the readers' table: {u:?}");
}

/// a head added to a source fails the check by its name (one in each kind of source: a name of
/// `functional::Heads`, a Lorentz head of a file).
#[test]
fn a_head_added_to_a_source_fails_the_check_by_name() {
    let mut found: BTreeSet<(Kind, String, Option<usize>)> = functional_head_names()
        .into_iter()
        .map(|n| (Kind::Store, n, None))
        .collect();
    found.insert((Kind::Store, "feynkit_renorm::plant".to_owned(), None));
    found.insert((Kind::Lorentz, "Sigma".to_owned(), Some(2)));
    found.insert((Kind::Lorentz, "Gamma".to_owned(), Some(3)));
    assert_eq!(
        uncovered(&found),
        vec![
            "Lorentz Sigma Some(2)".to_owned(),
            "Store feynkit_renorm::plant None".to_owned()
        ]
    );
}

/// The readers' table holds BOTH BMHV heads, `bmhv::bar` and `bmhv::hat`, one argument, Lorentz, each in [`HEADS`],
/// [`RULED_HEADS`] and [`NO_RESULT`] for model values with its reason (the writer table must hold both); another
/// `bmhv::<x>` is uncovered, by name.
#[test]
fn the_head_table_holds_both_bmhv_heads() {
    let found: BTreeSet<(Kind, String, Option<usize>)> = ["bmhv::bar", "bmhv::hat", "bmhv::tilde"]
        .iter()
        .map(|h| (Kind::Lorentz, (*h).to_owned(), Some(1)))
        .collect();
    assert_eq!(
        uncovered(&found),
        vec!["Lorentz bmhv::tilde Some(1)".to_owned()]
    );
    for h in ["bmhv::bar", "bmhv::hat"] {
        assert!(HEADS.contains(&(Kind::Lorentz, h, 1)), "{h} in HEADS");
        assert!(
            RULED_HEADS.contains(&(Kind::Lorentz, h, 1)),
            "{h} in RULED_HEADS"
        );
        assert!(
            NO_RESULT
                .iter()
                .any(|(r, k, n, why)| *r == closed_list::MODEL_VALUES
                    && *k == Kind::Lorentz
                    && *n == h
                    && !why.is_empty()),
            "{h}: no result in model values, with its reason"
        );
    }
}

// ---------------------------------------------------------------------- the honest files, their heads, their program

// ------------------------------------------------------------- Every refusal kind, typed, through both readers

/// The crate test of each refusal kind. Through `compare_models` and through model values, each matching the TYPED
/// variant, never the text. The match has no `_` arm, so a kind added to [`ReaderRefusalKind`] fails to compile here
/// until its test is named. A kind one reader cannot raise is named with the reader that raises it.
fn test_of_kind(kind: ReaderRefusalKind) -> &'static str {
    match kind {
        ReaderRefusalKind::NotInClosedList => "closed_list::kind_not_in_closed_list",
        ReaderRefusalKind::DeclaredIndeterminate => "closed_list::kind_declared_indeterminate",
        ReaderRefusalKind::EpsilonDeclaration => "closed_list::kind_epsilon_declaration",
        ReaderRefusalKind::ReservedSpelling => "closed_list::kind_reserved_spelling",
        ReaderRefusalKind::NoResultInThisReader => {
            "closed_list::kind_no_result_in_this_reader (model equivalence: inside the fallback)"
        }
        ReaderRefusalKind::RepeatedName(_) => {
            "closed_list::kind_repeated_name (model equivalence and model values)"
        }
        ReaderRefusalKind::LaurentBlockDisagrees => {
            "closed_list::kind_laurent_block_disagrees (model equivalence only: it reads the block)"
        }
        ReaderRefusalKind::EmptyDomain => {
            "comparison_domain::a_comparison_with_no_dimension_or_no_seed_is_refused (model values only; model \
             equivalence's fallback maps it: model_equivalence::tests::a_refusal_inside_the_fallback_comes_out_typed)"
        }
        ReaderRefusalKind::UnvisitedGroup => {
            "comparison_domain::an_unexamined_group_is_never_called_equal_and_every_claimed_group_carries_its_visits \
             (model values only; model equivalence's fallback maps it to NotComparedByValue)"
        }
        ReaderRefusalKind::NotComparedByValue => {
            "model_equivalence::tests::a_refusal_inside_the_fallback_comes_out_typed (model equivalence only)"
        }
        ReaderRefusalKind::DanglingDummy => {
            "closed_list::a_dangling_dummy_is_refused_by_name and closed_list::a_bare_negative_integer_that_occurs_once_is_refused_by_name \
             (model equivalence only)"
        }
        ReaderRefusalKind::Unreadable => "closed_list::kind_unreadable",
        ReaderRefusalKind::StoreMismatch => {
            "closed_list::a_token_does_not_unlock_another_stores_expected_vertices (model values' \
             compare_with_vertices only)"
        }
        ReaderRefusalKind::ColourArgument => {
            "multiplet_check::tests::a_colour_factor_naming_a_leg_without_colour_is_refused_by_name (M1's colour reader)"
        }
        ReaderRefusalKind::UnknownBookkeeping => {
            "closed_list::bookkeeping_plain_is_refused_by_name and closed_list::bookkeeping_null_is_refused_by_name (model \
             equivalence only)"
        }
        ReaderRefusalKind::UnknownName => {
            "closed_list::a_misspelt_bookkeeping_is_refused_by_name (model equivalence only)"
        }
        ReaderRefusalKind::MissingField => {
            "closed_list::a_null_lorentz_structure_is_refused_not_read_as_one and the four tests after it (structures), \
             closed_list::two_couplings_without_a_name_are_refused_by_name and the two after it (names, rule cells): \
             model equivalence, model values and the closed list's admit_model"
        }
    }
}

/// The list of kinds with their tests (one `KIND` line each).
#[test]
fn every_refusal_kind_names_its_test() {
    let kinds = [
        ReaderRefusalKind::NotInClosedList,
        ReaderRefusalKind::DeclaredIndeterminate,
        ReaderRefusalKind::EpsilonDeclaration,
        ReaderRefusalKind::ReservedSpelling,
        ReaderRefusalKind::NoResultInThisReader,
        ReaderRefusalKind::RepeatedName(closed_list::RecordKind::VertexRules),
        ReaderRefusalKind::LaurentBlockDisagrees,
        ReaderRefusalKind::EmptyDomain,
        ReaderRefusalKind::UnvisitedGroup,
        ReaderRefusalKind::NotComparedByValue,
        ReaderRefusalKind::DanglingDummy,
        ReaderRefusalKind::Unreadable,
        ReaderRefusalKind::MissingField,
        ReaderRefusalKind::UnknownBookkeeping,
        ReaderRefusalKind::UnknownName,
        ReaderRefusalKind::ColourArgument,
        ReaderRefusalKind::StoreMismatch,
    ];
    let names: BTreeSet<&str> = kinds.iter().map(|k| k.name()).collect();
    assert_eq!(names.len(), kinds.len(), "each kind its own name");
    for k in kinds {
        println!("KIND\t{}\t{}", k.name(), test_of_kind(k));
    }
}

/// `kind` through model equivalence (`a` against `b`, an admitted control) and through model values' three public
/// comparisons (`compare_keys` on the control's groups), each matched by the typed variant; the refusals, printed.
fn both_readers(
    a: &Value,
    b: &Value,
    kind: ReaderRefusalKind,
    what: &str,
) -> Vec<ReaderRefusal> {
    declare();
    let mut out = vec![me_refused(
        compare_models(&a.to_string(), &b.to_string()),
        kind,
        &format!("{what}: model equivalence"),
    )];
    out.push(typed(compare(a, b, &SCOPE), kind));
    out.push(typed(compare_in_family(a, b, &SCOPE), kind));
    out.push(typed(compare_keys(a, b, &group_keys(b)), kind));
    for (path, e) in [
        "model equivalence",
        "model values compare",
        "model values compare_in_family",
        "model values compare_keys",
    ]
    .iter()
    .zip(&out)
    {
        println!(
            "KIND\t{}\t{what}\t{path}\t{}\t{:.200}",
            kind.name(),
            e.name,
            e.text
        );
    }
    out
}

/// `NotInClosedList`: an undeclared name (`eta`) in a coupling.
#[test]
fn kind_not_in_closed_list() {
    let a = model(&["g*eta"], &[]);
    for e in both_readers(
        &a,
        &model(&["g"], &[]),
        ReaderRefusalKind::NotInClosedList,
        "g*eta",
    ) {
        assert!(e.text.contains("eta"), "{e}");
    }
}

/// `DeclaredIndeterminate`: a parameter named `pi`.
#[test]
fn kind_declared_indeterminate() {
    let a = model(
        &["g*pi"],
        &[json!({"name": "pi", "nature": "external", "parameter_type": "real"})],
    );
    both_readers(
        &a,
        &model(&["g"], &[]),
        ReaderRefusalKind::DeclaredIndeterminate,
        "a parameter pi",
    );
}

/// `EpsilonDeclaration`: a Laurent variable `eps` where the file's epsilon is `ep`.
#[test]
fn kind_epsilon_declaration() {
    let mut a = model(&["g*eps^(-1) + g"], &[]);
    a["couplings"][0]["laurent"] = json!({"variable": "eps", "terms": {"-1": "g", "0": "g"}});
    a["regularization"] = json!({"epsilon": "ep"});
    both_readers(
        &a,
        &model(&["g"], &[]),
        ReaderRefusalKind::EpsilonDeclaration,
        "variable eps, epsilon ep",
    );
}

/// `ReservedSpelling`: a parameter spelled `I_`.
#[test]
fn kind_reserved_spelling() {
    let a = model(
        &["g + I_"],
        &[json!({"name": "I_", "nature": "external", "parameter_type": "real"})],
    );
    for e in both_readers(
        &a,
        &model(&["g"], &[]),
        ReaderRefusalKind::ReservedSpelling,
        "a parameter I_",
    ) {
        assert!(e.text.contains("\"I_\""), "{e}");
    }
}

/// `NoResultInThisReader`: model values on the colour head `lab` (the head named), and model equivalence on the bar,
/// a refusal RAISED INSIDE ITS VERTEX-VALUE FALLBACK (the group whose texts differ goes to model values).
#[test]
fn kind_no_result_in_this_reader() {
    declare();
    let mut a = model(&["g"], &[]);
    a["vertex_rules"][0]["color_structures"] = json!(["lab(1)"]);
    for (path, e) in [
        ("compare", compare(&a, &a, &SCOPE).map(|_| ())),
        (
            "compare_in_family",
            compare_in_family(&a, &a, &SCOPE).map(|_| ()),
        ),
        (
            "compare_keys",
            compare_keys(&a, &a, &group_keys(&a)).map(|_| ()),
        ),
    ] {
        let e = typed(e, ReaderRefusalKind::NoResultInThisReader);
        assert_eq!(e.name, "lab", "{path}: {e}");
        println!(
            "KIND\tNoResultInThisReader\tlab\tmodel values {path}\t{}\t{:.200}",
            e.name, e.text
        );
    }
    let (on1, plain) = (with_bar("bmhv::bar(idx(1,1))"), with_bar(""));
    let e = me_refused(
        compare_models(&on1.to_string(), &plain.to_string()),
        ReaderRefusalKind::NoResultInThisReader,
        "the bar against the plain file: model equivalence (inside the fallback)",
    );
    assert!(
        e.name == "bmhv::bar" && e.text.contains("could not be compared by vertex value"),
        "{} {e}",
        e.name
    );
    println!(
        "KIND\tNoResultInThisReader\tbmhv::bar\tmodel equivalence (fallback)\t{}\t{:.200}",
        e.name, e.text
    );
}

/// `RepeatedName(VertexRules)`: two vertex rules named `V_0` (model equivalence; model values refuses a repeated
/// name).
#[test]
fn kind_repeated_name() {
    declare();
    let mut a = model(&["g", "g"], &[]);
    a["vertex_rules"][1]["name"] = json!("V_0");
    let e = me_refused(
        compare_models(&a.to_string(), &a.to_string()),
        ReaderRefusalKind::RepeatedName(closed_list::RecordKind::VertexRules),
        "two rules V_0: model equivalence",
    );
    assert_eq!(e.name, "V_0", "{e}");
    println!(
        "KIND\tRepeatedName\tV_0\tmodel equivalence\t{}\t{:.200}",
        e.name, e.text
    );
}

/// `LaurentBlockDisagrees`: a coupling whose Laurent block (`2*g`) disagrees with its expression (`g`) by value
/// (model equivalence reads the block; model values reads the expression).
#[test]
fn kind_laurent_block_disagrees() {
    declare();
    let mut a = model(&["g"], &[]);
    a["couplings"][0]["laurent"] = json!({"variable": "eps", "terms": {"0": "2*g"}});
    let e = me_refused(
        compare_models(&a.to_string(), &a.to_string()),
        ReaderRefusalKind::LaurentBlockDisagrees,
        "block 2*g, expression g: model equivalence",
    );
    assert_eq!(e.name, "GC_0", "{e}");
    println!(
        "KIND\tLaurentBlockDisagrees\tGC_0\tmodel equivalence\t{}\t{:.200}",
        e.name, e.text
    );
}

/// `Unreadable`: a text that is not JSON (model equivalence) and an internal parameter without an expression
/// (model values: nothing to evaluate).
#[test]
fn kind_unreadable() {
    declare();
    let e = me_refused(
        compare_models("{", "{"),
        ReaderRefusalKind::Unreadable,
        "not JSON: model equivalence",
    );
    println!(
        "KIND\tUnreadable\tnot JSON\tmodel equivalence\t{}\t{:.200}",
        e.name, e.text
    );
    let one_by_value = json!({"name": "ZERO", "nature": "internal", "parameter_type": "real", "value": [1.0, 0.0], "expression": null});
    let a = model(&["g + ZERO"], std::slice::from_ref(&one_by_value));
    let b = model(&["g"], std::slice::from_ref(&one_by_value));
    let e = typed(compare(&a, &b, &SCOPE), ReaderRefusalKind::Unreadable);
    assert!(e.text.contains("without an expression"), "{e}");
    println!(
        "KIND\tUnreadable\tZERO without an expression\tmodel values compare\t{}\t{:.200}",
        e.name, e.text
    );
}

/// Every result "equal by these readers" states `pi` alone: [`PI_STATEMENT`] when it read `pi`, nothing
/// otherwise, on every path (model values' `compare`, `compare_in_family` per field and `compare_with_vertices`,
/// model equivalence's verdict EQUAL; M1's report: `multiplet_writer.rs`).
#[test]
fn the_repeated_name_limit_ended_and_pi_is_stated_alone() {
    let reverse = json!({"hepkit_renorm": {"reverse_map": {"particles": {"phi": {"field": "phi", "components": []}}}}});
    let mut missed: Vec<String> = Vec::new();
    for (couplings, want) in [(["g"], None), (["g*pi^(-2)"], Some(PI_STATEMENT))] {
        let mut doc = model(&couplings, &[]);
        doc["extensions"] = reverse.clone();
        let c = compare(&doc, &doc, &SCOPE).expect("compare");
        assert!(c.failures.is_empty(), "{:?}", c.failures);
        let cf = compare_in_family(&doc, &doc, &SCOPE).expect("compare_in_family");
        let cv = compare_with_vertices(
            &no_store(),
            &doc,
            &[],
            &HashMap::new(),
            &HashMap::new(),
            &[4],
            &[1],
        )
        .expect("compare_with_vertices");
        let mut paths: Vec<(String, Option<&str>)> = vec![("compare".to_owned(), c.statement)];
        if cf.per_field.is_empty() {
            missed.push(format!("compare_in_family on {couplings:?}: no field"));
        }
        for (name, _, field) in &cf.per_field {
            paths.push((format!("compare_in_family {name}"), field.statement));
        }
        paths.push(("compare_with_vertices".to_owned(), cv.statement));
        for (path, got) in paths {
            if got == want {
                println!("R9D\t{path} on {couplings:?}\t{got:?}");
            } else {
                missed.push(format!("{path} on {couplings:?}: {got:?}"));
            }
        }
    }
    let own = fixture("loop_order2_cut.json");
    let eq = me_equal(compare_models(&own, &own), "the fixture against itself");
    if eq.statement.as_deref() == Some(PI_STATEMENT) {
        println!(
            "R9D\tmodel equivalence on loop_order2_cut.json\t{:?}",
            eq.statement
        );
    } else {
        missed.push(format!(
            "model equivalence on loop_order2_cut.json: {:?}",
            eq.statement
        ));
    }
    assert!(missed.is_empty(), "{missed:#?}");
}

/// PLANTS: one per record kind and per reader. Each file repeats ONE name with two DIFFERENT records (a reader that
/// keeps the last record would read it EQUAL to itself): a particle `phi` of colour 1 and of colour 3, a parameter `g`
/// real and complex, a Lorentz structure `L1` of structure 1 and 2, a coupling `GC_0` of expression `g` and `2*g`.
/// Every reader refuses `RepeatedName(kind)` naming the name: model equivalence (`compare_models`), model values
/// (`compare`), the closed list (`declared`, and `admit_model` through it). Without the fix each passes (EQUAL, a
/// comparison, a declaration). Every plant runs before the assertion.
#[test]
fn a_name_repeated_within_a_kind_is_refused_by_every_reader() {
    declare();
    let plants: [(RecordKind, &str, Value); 4] = [
        (
            RecordKind::Particles,
            "phi",
            json!({"name": "phi", "antiname": "phi", "color": 3}),
        ),
        (
            RecordKind::Parameters,
            "g",
            json!({"name": "g", "nature": "external", "parameter_type": "complex"}),
        ),
        (
            RecordKind::LorentzStructures,
            "L1",
            json!({"name": "L1", "structure": "2"}),
        ),
        (
            RecordKind::Couplings,
            "GC_0",
            json!({"name": "GC_0", "expression": "2*g", "orders": [], "value": null}),
        ),
    ];
    let mut missed: Vec<String> = Vec::new();
    for (kind, name, second) in plants {
        let mut doc = model(&["g"], &[]);
        doc[kind.name()].as_array_mut().unwrap().push(second);
        let text = doc.to_string();
        let readers: [(&str, Result<String, ReaderRefusal>); 4] = [
            (
                "model equivalence",
                compare_models(&text, &text).map(|v| match v {
                    ModelVerdict::Equal(_) => "EQUAL".to_owned(),
                    ModelVerdict::Differ(d) => format!("DIFFER {}", d.text),
                }),
            ),
            (
                "model values",
                compare(&doc, &doc, &SCOPE).map(|c| format!("{} failures", c.failures.len())),
            ),
            (
                "closed list declared",
                closed_list::declared(&doc).map(|d| format!("{} parameters", d.parameters.len())),
            ),
            (
                "closed list admit_model",
                closed_list::admit_model(&doc).map(|a| format!("{:?}", a.statement())),
            ),
        ];
        for (reader, got) in readers {
            match got {
                Err(e) if e.kind == ReaderRefusalKind::RepeatedName(kind) && e.name == name => {
                    println!("R9D\t{reader}\t{}\t{name}\t{:.200}", kind.name(), e.text);
                }
                Err(e) => missed.push(format!(
                    "{reader}, {} {name}: refused {:?} {:?}: {e}",
                    kind.name(),
                    e.kind,
                    e.name
                )),
                Ok(r) => missed.push(format!("{reader}, {} {name}: a RESULT ({r})", kind.name())),
            }
        }
    }
    assert!(missed.is_empty(), "{missed:#?}");
}

/// PLANT through the reader: an internal parameter `sqrt` used in a coupling as `sqrt(g)`. Model equivalence
/// refuses it (the closed list, on the original syntax, comes first; `substitute_internals` never substitutes the
/// head: its unit test `an_internal_parameter_named_like_a_head_is_refused_not_substituted`); never EQUAL.
#[test]
fn an_internal_parameter_named_like_a_head_is_never_read_as_one() {
    declare();
    let doc = model(&["sqrt(g)"], &[internal("sqrt", "real", "2")]);
    let text = doc.to_string();
    match compare_models(&text, &text) {
        Err(e) => println!(
            "R9D\tmodel equivalence\tsqrt(g)\t{:?}\t{:.200}",
            e.kind, e.text
        ),
        Ok(ModelVerdict::Equal(_)) => {
            panic!("the head sqrt( read as the internal parameter: EQUAL")
        }
        Ok(ModelVerdict::Differ(d)) => panic!("a DIFFER instead of a refusal: {}", d.text),
    }
}

/// The store grammar matches a name AS WRITTEN. THE PLANTS, each read as its normalized name before
/// (`feynkit_renorm::PL`, `::f`, the parameter `g`) and admitted, now refused `NotInClosedList` naming the group or
/// the segment: a group outside the closed set, an empty segment, a group other than the head's declared one, two
/// groups, a group after the name, a name ending in a group, a parameter's group other than `real`. The controls: the
/// honest spellings (the census's) and the name without a group.
#[test]
fn a_store_name_is_matched_as_written_not_normalized() {
    let d = StoreDeclared {
        parameters: ["g".to_owned()].into(),
        fields: ["Q".to_owned()].into(),
        factors: ["G".to_owned()].into(),
    };
    let spin = "feynkit_renorm::{real}::spin";
    let pl = |name: &str| format!("{name}({spin}(1),{spin}(2))*feynkit_renorm_param::{{real}}::g");
    let adj = "feynkit_renorm::{real}::adj(feynkit_renorm_factor::{real}::G";
    let f = |name: &str| format!("{name}({adj},0),{adj},1),{adj},2))");
    // the controls
    for text in [
        pl("feynkit_renorm::{real}::PL"),
        pl("feynkit_renorm::PL"),
        f("feynkit_renorm::{antisymmetric,real}::f"),
        "feynkit_renorm::{}::occ(0,feynkit_renorm_field::{}::Q)*feynkit_renorm_param::g".to_owned(),
    ] {
        closed_list::admit_store_text(&text, &d, "a control")
            .unwrap_or_else(|e| panic!("the control {text}: {e}"));
    }
    let mut missed: Vec<String> = Vec::new();
    for (text, named) in [
        (
            pl("feynkit_renorm::{x}::PL"),
            "the attribute group {x}, not in the closed set",
        ),
        (pl("feynkit_renorm::::PL"), "an empty segment of a name"),
        (
            pl("feynkit_renorm::{symmetric,real}::PL"),
            "the attribute group {symmetric,real} of feynkit_renorm::PL, not its declared group {real}",
        ),
        (
            f("feynkit_renorm::{real}::f"),
            "the attribute group {real} of feynkit_renorm::f, not its declared group {antisymmetric,real}",
        ),
        (
            pl("feynkit_renorm::{real}::{real}::PL"),
            "a second attribute group {real}",
        ),
        (
            pl("feynkit_renorm::PL::{real}"),
            "not directly after the namespace",
        ),
        (
            "feynkit_renorm_param::{real}*2".to_owned(),
            "a name that ends in an attribute group",
        ),
        (
            "feynkit_renorm_param::{}::g".to_owned(),
            "the attribute group {} of feynkit_renorm_param::g, not its declared group {real}",
        ),
    ] {
        // every plant run (without the fix each one was admitted)
        match closed_list::admit_store_text(&text, &d, "a plant") {
            Err(e) if e.kind == ReaderRefusalKind::NotInClosedList && e.text.contains(named) => {
                println!("PLANT\tD4a {text}\t{e:.200}");
            }
            Err(e) => missed.push(format!(
                "{text}: refused, not by {named:?}: {:?} {e:.300}",
                e.kind
            )),
            Ok(_) => missed.push(format!("{text}: ADMITTED (read as its normalized name)")),
        }
    }
    assert!(missed.is_empty(), "{missed:#?}");
}

/// The table of attribute groups is the ENGINE's: every head of the store's vocabulary has its group in
/// `closed_list::STORE_ATTRIBUTE_GROUPS`, and Symbolica writes each engine head (`functional::heads`) and each
/// namespace's symbol with exactly that group.
#[test]
fn the_attribute_groups_are_the_engines() {
    let h = feynkit_renorm::functional::heads();
    let engine = [
        h.lor, h.spin, h.adj, h.fund, h.flav, h.g, h.gbar, h.ghat, h.eps, h.p, h.sp, h.spbar,
        h.sphat, h.gamma, h.gammabar, h.gammahat, h.gamma5, h.pl, h.pr, h.delta, h.t, h.f, h.dsym,
        h.epsf, h.d, h.occ, h.dv,
    ];
    let written = |s: symbolica::atom::Symbol| {
        symbolica::atom::AtomCore::to_canonical_string(&symbolica::atom::Atom::var(s))
    };
    let store_heads: BTreeSet<&str> = HEADS
        .iter()
        .filter(|(k, _, _)| *k == Kind::Store)
        .map(|(_, n, _)| *n)
        .collect();
    for n in &store_heads {
        let g = closed_list::attribute_group_of(n)
            .unwrap_or_else(|| panic!("the store's head {n} has no attribute group"));
        let (ns, stripped) = n.split_once("::").unwrap();
        let s = engine
            .iter()
            .find(|s| s.get_name() == *n)
            .unwrap_or_else(|| panic!("the store's head {n} is no engine head"));
        assert_eq!(written(*s), format!("{ns}::{{{g}}}::{stripped}"), "{n}");
    }
    assert_eq!(
        closed_list::STORE_ATTRIBUTE_GROUPS.len(),
        store_heads.len(),
        "one group per head of the store's vocabulary"
    );
    for (s, name) in [
        (feynkit_renorm::functional::parameter_symbol("g", true), "g"),
        (feynkit_renorm::functional::factor_symbol("G"), "G"),
        (feynkit_renorm::functional::field_symbol("Q"), "Q"),
    ] {
        let n = s.get_name().to_owned();
        let (ns, _) = n.split_once("::").unwrap();
        let g = closed_list::attribute_group_of(&n).expect("a namespace's group");
        assert_eq!(written(s), format!("{ns}::{{{g}}}::{name}"), "{n}");
    }
}

/// A store refused by the closed list gives no `AdmittedStore`, so its vertices reach no `compare_with_vertices` (the
/// token's private fields: the `compile_fail` doc test on `closed_list::AdmittedStore`). The control: an honest
/// store's text admitted, its digest the bytes'.
#[test]
fn no_admitted_store_without_the_closed_list() {
    let d = StoreDeclared {
        parameters: ["g".to_owned()].into(),
        ..StoreDeclared::default()
    };
    let store = |t: &str| {
        serde_json::to_vec(&json!({"entries": [{"name": "deltaS1", "laurent": {"-1": t}}]}))
            .unwrap()
    };
    let ok = store("feynkit_renorm_param::{real}::g");
    let s = closed_list::admit_store_file(&ok, &d).expect("the control");
    assert_eq!(s.sha256(), certificate::sha256_hex(&ok));
    let mut missed: Vec<String> = Vec::new();
    for t in [
        "feynkit_renorm_param::{x}::g",
        "feynkit_renorm_param::::g",
        "feynkit_renorm_param::{}::g",
    ] {
        match closed_list::admit_store_file(&store(t), &d) {
            Err(e) if e.kind == ReaderRefusalKind::NotInClosedList => {
                println!("PLANT\tD4b no token for {t}\t{e:.200}");
            }
            Err(e) => missed.push(format!("{t}: refused {:?}: {e:.300}", e.kind)),
            Ok(_) => missed.push(format!("{t}: a TOKEN made")),
        }
    }
    assert!(missed.is_empty(), "{missed:#?}");
    let e = closed_list::admit_store_file(b"{", &d).expect_err("no JSON");
    assert_eq!(e.kind, ReaderRefusalKind::Unreadable, "{e:.300}");
}

/// The readers' head table [`HEADS`] holds exactly two `bmhv::` heads, `bmhv::bar`/1 and `bmhv::hat`/1, in Lorentz
/// structures only, both OPAQUE (the ruled heads, [`RULED_HEADS`]): the later equality with the writer table is then
/// a check, not a change.
#[test]
fn the_readers_hold_exactly_the_two_opaque_bmhv_heads() {
    let want = [
        (Kind::Lorentz, "bmhv::bar", 1),
        (Kind::Lorentz, "bmhv::hat", 1),
    ];
    let bmhv: Vec<(Kind, &str, usize)> = HEADS
        .iter()
        .copied()
        .filter(|(_, h, _)| h.starts_with("bmhv::"))
        .collect();
    assert_eq!(bmhv, want, "the bmhv:: heads of the readers' table");
    assert_eq!(RULED_HEADS, want, "the opaque (ruled) heads");
}

// -------------------------------------------------------- Fields read as values, refused by name

/// Model equivalence's outcome as one line of the plant table.
fn equivalence_line(r: &Result<ModelVerdict, ReaderRefusal>) -> String {
    match r {
        Ok(ModelVerdict::Equal(_)) => "Equal".to_owned(),
        Ok(ModelVerdict::Differ(d)) => format!("Differ: {:.200}", d.text),
        Err(e) => format!("{:?}\t{}\t{:.200}", e.kind, e.name, e.text),
    }
}

/// A reader's outcome as one line of the plant table (`ok` when it reads the file).
fn verdict_line<T>(r: &Result<T, ReaderRefusal>, ok: &str) -> String {
    match r {
        Ok(_) => ok.to_owned(),
        Err(e) => format!("{:?}\t{}\t{:.200}", e.kind, e.name, e.text),
    }
}

/// The pair `a` (honest) against `b`, in which one member (`member`: a structure, a record's name) is missing, null,
/// not a string or `""`: model equivalence refuses it by name ([`ReaderRefusalKind::MissingField`], naming `"<place>:
/// <member>"`), both ways, and so does the closed list's `admit_model` (the first step of model values' readers).
/// Every outcome is printed before any assertion.
fn missing_field_refused(a: &Value, b: &Value, member: &str, what: &str) {
    declare();
    let ab = compare_models(&a.to_string(), &b.to_string());
    let ba = compare_models(&b.to_string(), &a.to_string());
    let admitted = closed_list::admit_model(b);
    println!(
        "PLANT\t{what}\tmodel equivalence (a, b)\t{}",
        equivalence_line(&ab)
    );
    println!(
        "PLANT\t{what}\tmodel equivalence (b, a)\t{}",
        equivalence_line(&ba)
    );
    println!(
        "PLANT\t{what}\tadmit_model\t{}",
        verdict_line(&admitted, "admitted")
    );
    for (r, way) in [(ab, "a, b"), (ba, "b, a")] {
        let e = me_refused(
            r,
            ReaderRefusalKind::MissingField,
            &format!("{what} ({way}): model equivalence"),
        );
        assert!(e.name.ends_with(&format!(": {member}")), "{what}: {e:?}");
    }
    let e = typed(admitted, ReaderRefusalKind::MissingField);
    assert!(e.name.ends_with(&format!(": {member}")), "{what}: {e:?}");
}

/// The Lorentz structure `"1"` against `null`.
#[test]
fn a_null_lorentz_structure_is_refused_not_read_as_one() {
    let a = model(&["g"], &[]);
    let mut b = a.clone();
    b["lorentz_structures"][0]["structure"] = Value::Null;
    missing_field_refused(&a, &b, "structure", "B1a structure null");
}

/// The Lorentz structure `"1"` against the member deleted.
#[test]
fn a_missing_lorentz_structure_is_refused_not_read_as_one() {
    let a = model(&["g"], &[]);
    let mut b = a.clone();
    b["lorentz_structures"][0]
        .as_object_mut()
        .unwrap()
        .remove("structure");
    missing_field_refused(&a, &b, "structure", "B1b structure deleted");
}

/// The Lorentz structure `"1"` against `0` (not a string).
#[test]
fn a_lorentz_structure_that_is_no_string_is_refused() {
    let a = model(&["g"], &[]);
    let mut b = a.clone();
    b["lorentz_structures"][0]["structure"] = json!(0);
    missing_field_refused(&a, &b, "structure", "B1c structure 0");
}

/// The Lorentz structure `"1"` against `""`.
#[test]
fn an_empty_lorentz_structure_is_refused_not_read_as_one() {
    let a = model(&["g"], &[]);
    let mut b = a.clone();
    b["lorentz_structures"][0]["structure"] = json!("");
    missing_field_refused(&a, &b, "structure", "B1d structure empty");
}

/// The rule's colour structure `"1"` against `null`.
#[test]
fn a_null_colour_structure_is_refused_not_read_as_one() {
    let a = model(&["g"], &[]);
    let mut b = a.clone();
    b["vertex_rules"][0]["color_structures"][0] = Value::Null;
    missing_field_refused(&a, &b, "color_structures", "B1e colour structure null");
}

/// Two couplings without a name (not used by any rule) added to the honest model: refused by name (`couplings 1:
/// name`) by model equivalence both ways and by `admit_model`.
#[test]
fn two_couplings_without_a_name_are_refused_by_name() {
    let a = model(&["g"], &[]);
    let mut b = a.clone();
    let cs = b["couplings"].as_array_mut().unwrap();
    cs.push(json!({"expression": "g", "orders": [], "value": null}));
    cs.push(json!({"expression": "2*g", "orders": [], "value": null}));
    missing_field_refused(&a, &b, "name", "S2a two couplings without a name");
}

/// A coupling named `7` (not a string; not used by any rule) added to the honest model: refused by name.
#[test]
fn a_coupling_named_by_a_number_is_refused_by_name() {
    let a = model(&["g"], &[]);
    let mut b = a.clone();
    b["couplings"]
        .as_array_mut()
        .unwrap()
        .push(json!({"name": 7, "expression": "g", "orders": [], "value": null}));
    missing_field_refused(&a, &b, "name", "S2b a coupling named 7");
}

/// A rule's coupling cell `""` (the honest rule's cell is `GC_0` = `0`): refused by name (`... cell (0, 0):
/// couplings`) by model equivalence both ways and by model values (`compare`) both ways.
#[test]
fn an_empty_rule_cell_is_refused_by_name() {
    declare();
    let a = model(&["0"], &[]);
    let mut b = a.clone();
    b["vertex_rules"][0]["couplings"] = json!([[""]]);
    let me = [
        compare_models(&a.to_string(), &b.to_string()),
        compare_models(&b.to_string(), &a.to_string()),
    ];
    let mv = [compare(&a, &b, &SCOPE), compare(&b, &a, &SCOPE)];
    for (r, way) in me.iter().zip(["a, b", "b, a"]) {
        println!(
            "PLANT\tS2c rule cell \"\"\tmodel equivalence ({way})\t{}",
            equivalence_line(r)
        );
    }
    for (r, way) in mv.iter().zip(["a, b", "b, a"]) {
        let line = match r {
            Ok(c) => format!(
                "admitted ({} comparisons, {} failures)",
                c.compared(),
                c.failures.len()
            ),
            Err(_) => verdict_line(r, ""),
        };
        println!("PLANT\tS2c rule cell \"\"\tmodel values compare ({way})\t{line}");
    }
    for (r, way) in me.into_iter().zip(["a, b", "b, a"]) {
        let e = me_refused(r, ReaderRefusalKind::MissingField, &format!("S2c ({way})"));
        assert!(e.name.ends_with(": couplings"), "S2c ({way}): {e:?}");
    }
    for (r, way) in mv.into_iter().zip(["a, b", "b, a"]) {
        let e = typed(r, ReaderRefusalKind::MissingField);
        assert!(e.name.ends_with(": couplings"), "S2c ({way}): {e:?}");
    }
}

/// The token binds the compared store. An expected vertex made under another admitted store (the bytes
/// `{"entries":[]}`) compared under the `{"entries": []}` store's token is refused by name (`StoreMismatch`, naming its
/// operator) before anything is read. The control: the same vertex made under the comparison's own token runs.
#[test]
fn a_token_does_not_unlock_another_stores_expected_vertices() {
    let token = no_store();
    let other = closed_list::admit_store_file(br#"{"entries":[]}"#, &StoreDeclared::default())
        .expect("another store admitted");
    assert_ne!(other.sha256(), token.sha256(), "two stores");
    let mut doc = model(&["g"], &[]);
    doc["extensions"] = json!({"hepkit_renorm": {"reverse_map": {"particles": {"phi": {"field": "phi", "components": []}}}}});
    let vertex = |s: &closed_list::AdmittedStore| {
        ExpectedVertex::new(s, "op_x".to_owned(), vec![], vec![], vec![], 0, vec![])
    };
    let run = |v: ExpectedVertex| {
        compare_with_vertices(
            &token,
            &doc,
            &[v],
            &HashMap::new(),
            &HashMap::new(),
            &[4],
            &[1],
        )
    };
    let line = |r: &Result<feynkit_renorm::model_values::Comparison, ReaderRefusal>| match r {
        Ok(c) => format!(
            "admitted (the comparison ran: {} comparisons, {} failures)",
            c.compared(),
            c.failures.len()
        ),
        Err(e) => format!("{:?}\t{}\t{:.200}", e.kind, e.name, e.text),
    };
    let foreign = run(vertex(&other));
    let own = run(vertex(&token));
    println!(
        "PLANT\tS1 another store's expected vertex under the empty store's token\t{}",
        line(&foreign)
    );
    println!(
        "PLANT\tS1 control: the token's own expected vertex\t{}",
        line(&own)
    );
    let e = typed(foreign, ReaderRefusalKind::StoreMismatch);
    assert_eq!(e.name, "op_x", "{e:?}");
    assert!(
        e.text.contains(other.sha256()) && e.text.contains(token.sha256()),
        "{e:?}"
    );
    own.expect("the control: the token's own vertex");
}

/// Model equivalence's DECIDED difference: the coupling `g` against `2*g` reads `Differ` both ways, never a
/// refusal.
#[test]
fn a_decided_difference_reads_differ_not_a_refusal() {
    declare();
    let a = model(&["g"], &[]);
    let b = model(&["2*g"], &[]);
    for (x, y, way) in [(&a, &b, "a, b"), (&b, &a, "b, a")] {
        let t = me_differ(
            compare_models(&x.to_string(), &y.to_string()),
            &format!("g against 2*g ({way})"),
        );
        assert!(t.contains("op_0"), "{way}: {t}");
        println!("DIFFER\t{way}\t{t:.300}");
    }
}

/// Model values' `groups()` gives a typed refusal, never a panic, on a malformed rule: a rule without `particles`
/// (refused `MissingField`, naming the rule and the member) and a rule naming a Lorentz structure the file does not
/// have (refused `Unreadable`, naming it). Every outcome is printed before any assertion; a panic is caught and
/// printed.
#[test]
fn a_malformed_rule_is_a_typed_refusal_not_a_panic() {
    let a = model(&["g"], &[]);
    let mut no_particles = a.clone();
    no_particles["vertex_rules"][0]
        .as_object_mut()
        .unwrap()
        .remove("particles");
    let mut unknown_lorentz = a.clone();
    unknown_lorentz["vertex_rules"][0]["lorentz_structures"] = json!(["L9"]);
    let mut missed = Vec::new();
    for (what, b, kind, named) in [
        (
            "M1 a rule without particles",
            &no_particles,
            ReaderRefusalKind::MissingField,
            ": particles",
        ),
        (
            "M1 a rule naming L9",
            &unknown_lorentz,
            ReaderRefusalKind::Unreadable,
            "unknown Lorentz structure L9",
        ),
    ] {
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| compare(&a, b, &SCOPE)));
        match r {
            Ok(Err(e)) => {
                println!(
                    "PLANT\t{what}\tmodel values compare\t{:?}\t{}\t{:.200}",
                    e.kind, e.name, e.text
                );
                if e.kind != kind || !(e.name.ends_with(named) || e.text.contains(named)) {
                    missed.push(format!("{what}: {:?} {}: {}", e.kind, e.name, e.text));
                }
            }
            Ok(Ok(c)) => {
                println!(
                    "PLANT\t{what}\tmodel values compare\tadmitted ({} failures)",
                    c.failures.len()
                );
                missed.push(format!("{what}: READ"));
            }
            Err(_) => {
                println!("PLANT\t{what}\tmodel values compare\tPANICKED");
                missed.push(format!("{what}: PANICKED"));
            }
        }
    }
    assert!(missed.is_empty(), "{missed:#?}");
}

/// The honest toy model with the operators `ops` (name, `bookkeeping` as written; `None`: absent).
fn with_operators(ops: &[(&str, Option<Value>)]) -> Value {
    let mut m = model(&["g"], &[]);
    let o: serde_json::Map<String, Value> = ops
        .iter()
        .map(|(n, b)| {
            (
                (*n).to_owned(),
                b.as_ref()
                    .map_or_else(|| json!({}), |b| json!({ "bookkeeping": b })),
            )
        })
        .collect();
    m["extensions"] = json!({"hepkit_renorm": {"operators": o}});
    m
}

/// Model equivalence on (a, b) and (b, a), every outcome printed before any assertion; each way must read `want`:
/// `"Equal"`, `"Differ"` (a difference naming the operator `op`) or `"Refused"` (`UnknownBookkeeping` naming `operator
/// <op>: bookkeeping`). (The rules of the pairs are identical: only the bookkeeping tells them apart.)
fn bookkeeping_plant(a: &Value, b: &Value, op: &str, want: &str, what: &str) {
    declare();
    let ways = [
        (compare_models(&a.to_string(), &b.to_string()), "a, b"),
        (compare_models(&b.to_string(), &a.to_string()), "b, a"),
    ];
    for (r, way) in &ways {
        println!(
            "PLANT\t{what}\tmodel equivalence ({way})\t{}",
            equivalence_line(r)
        );
    }
    for (r, way) in ways {
        let what = format!("{what} ({way})");
        match want {
            "Equal" => {
                me_equal(r, &what);
            }
            "Differ" => {
                let t = me_differ(r, &what);
                assert!(t.contains(&format!("operator {op}:")), "{what}: {t}");
            }
            _ => {
                let e = me_refused(r, ReaderRefusalKind::UnknownBookkeeping, &what);
                assert_eq!(
                    e.name,
                    format!("operator {op}: bookkeeping"),
                    "{what}: {e:?}"
                );
            }
        }
    }
}

/// The bookkeeping `"A"` against `"B"`: a difference.
#[test]
fn bookkeeping_a_against_b_differs() {
    let a = with_operators(&[("op_0", Some(json!("A")))]);
    let b = with_operators(&[("op_0", Some(json!("B")))]);
    bookkeeping_plant(&a, &b, "op_0", "Differ", "B2a \"A\" vs \"B\"");
}

/// The bookkeeping `"A"` against `"plain"` (outside the closed set): refused by name.
#[test]
fn bookkeeping_plain_is_refused_by_name() {
    let a = with_operators(&[("op_0", Some(json!("A")))]);
    let b = with_operators(&[("op_0", Some(json!("plain")))]);
    bookkeeping_plant(&a, &b, "op_0", "Refused", "B2a' \"A\" vs \"plain\"");
}

/// The bookkeeping `"A"` against absent: a difference (absence is its own value).
#[test]
fn bookkeeping_a_against_absent_differs() {
    let a = with_operators(&[("op_0", Some(json!("A")))]);
    let b = with_operators(&[("op_0", None)]);
    bookkeeping_plant(&a, &b, "op_0", "Differ", "B2b \"A\" vs absent");
}

/// The bookkeeping `"ordinary"` against absent, which mean the same: equal. Against `"A"`: a difference.
#[test]
fn bookkeeping_ordinary_is_the_absent_one() {
    let stated = with_operators(&[("op_0", Some(json!("ordinary")))]);
    let absent = with_operators(&[("op_0", None)]);
    bookkeeping_plant(&stated, &absent, "op_0", "Equal", "B2d \"ordinary\" vs absent");
    let a = with_operators(&[("op_0", Some(json!("A")))]);
    bookkeeping_plant(&stated, &a, "op_0", "Differ", "B2d \"ordinary\" vs \"A\"");
}

/// An operator in one file only (its bookkeeping absent): a difference.
#[test]
fn an_operator_in_one_file_only_differs() {
    let a = with_operators(&[("op_0", None)]);
    let b = with_operators(&[("op_0", None), ("op_9", None)]);
    bookkeeping_plant(
        &a,
        &b,
        "op_9",
        "Differ",
        "B2c operator op_9 in one file only",
    );
}

/// The bookkeeping `null` (outside the closed set) against absent: refused by name.
#[test]
fn bookkeeping_null_is_refused_by_name() {
    let a = with_operators(&[("op_0", None)]);
    let b = with_operators(&[("op_0", Some(Value::Null))]);
    bookkeeping_plant(&a, &b, "op_0", "Refused", "B2d absent vs null");
}

/// A mark under a misspelt name against no mark: refused by name, never read as no mark.
#[test]
fn a_misspelt_bookkeeping_is_refused_by_name() {
    declare();
    let a = with_operators(&[("op_0", None)]);
    let mut b = a.clone();
    b["extensions"]["hepkit_renorm"]["operators"]["op_0"] = json!({ "bookeeping": "A" });
    for (x, y, way) in [(&a, &b, "a, b"), (&b, &a, "b, a")] {
        let r = compare_models(&x.to_string(), &y.to_string());
        let e = me_refused(r, ReaderRefusalKind::UnknownName, way);
        assert_eq!(e.name, "operator op_0: bookeeping", "{way}: {e:?}");
    }
}

/// Absent against absent reads EQUAL.
#[test]
fn control_absent_against_absent_is_equal() {
    let a = with_operators(&[("op_0", None)]);
    let b = with_operators(&[("op_0", None)]);
    bookkeeping_plant(&a, &b, "op_0", "Equal", "B2 control absent vs absent");
}

/// The superset admission on the toy model: `own` against `records` with ONE record whose graph has one vertex
/// of the rule `V_0` (`phi phi`, coupling `GC_0`), every outcome printed before any assertion (the without-fix
/// run prints its table too).
fn admit_with_records(own: &Value, records: &Value) -> Result<ModelAdmission, BstarError> {
    let leg = |slot| VertexLeg {
        slot,
        particle: "phi".to_owned(),
        ends_here: true,
    };
    let recs: BTreeMap<String, RecordRules> = [(
        "r1".to_owned(),
        Ok(vec![VertexRule {
            vertex: "v1".to_owned(),
            rule: "V_0".to_owned(),
            index: Some(0),
            legs: vec![leg(0), leg(1)],
        }]),
    )]
    .into_iter()
    .collect();
    let couplings: BTreeMap<String, BTreeSet<String>> =
        [("r1".to_owned(), ["GC_0".to_owned()].into_iter().collect())]
            .into_iter()
            .collect();
    admit_records_model(&own.to_string(), &records.to_string(), &recs, &couplings)
}

/// The admission's outcome as one line of the plant table.
fn admission_line(r: &Result<ModelAdmission, BstarError>) -> String {
    match r {
        Ok(m) => format!("admitted {:?}; extra {:?}", m.mode, m.extra_groups),
        Err(BstarError::Refused(e)) => format!("refused {:?}\t{}\t{:.300}", e.kind, e.name, e.text),
        Err(e) => format!("refused: {:.400}", e.to_string()),
    }
}

/// The toy model with the operators `ops` and, when `extra` is set, a rule `V_x` of the operator `op_x` (`phi phi
/// phi`, coupling `GC_x` = `g`, not zero) appended.
fn model_with_operators(ops: &[(&str, Option<Value>)], extra: bool) -> Value {
    let mut m = with_operators(ops);
    if extra {
        m["couplings"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name": "GC_x", "expression": "g", "orders": [], "value": null}));
        m["vertex_rules"].as_array_mut().unwrap().push(json!({
            "name": "V_x", "particles": ["phi", "phi", "phi"], "color_structures": ["1"],
            "lorentz_structures": ["L1"], "couplings": [["GC_x"]], "loop_order": 0,
            "role": "tree", "operator": "op_x", "grassmann_order": []
        }));
    }
    m
}

/// An operator only in the RECORDS' model (`op_x`, bookkeeping "A"), every group of which is extra: the superset
/// admission admits it and names it with its bookkeeping in the extra list; the strict comparison of the same pair
/// reads `Differ`.
#[test]
fn a_records_only_operator_whose_groups_are_extra_is_admitted_and_named() {
    declare();
    let own = model_with_operators(&[("op_0", None)], false);
    let records = model_with_operators(&[("op_0", None), ("op_x", Some(json!("A")))], true);
    let adm = admit_with_records(&own, &records);
    let strict = compare_models(&own.to_string(), &records.to_string());
    println!(
        "PLANT\tB2am (a) records-only op_x \"A\"\tadmit_records_model\t{}",
        admission_line(&adm)
    );
    println!(
        "PLANT\tB2am (a) records-only op_x \"A\"\tcompare_models\t{}",
        equivalence_line(&strict)
    );
    let m = adm.unwrap_or_else(|e| panic!("(a) refused: {e}"));
    assert_eq!(m.mode, AdmissionMode::Superset);
    assert!(
        m.extra_groups.iter().any(|g| g.starts_with(
            "operator op_x: only in the records' model's operators (bookkeeping \"A\""
        )),
        "{:?}",
        m.extra_groups
    );
    let t = me_differ(strict, "(a) strict");
    assert!(t.contains("operator op_x:"), "{t}");
}

/// An operator only in the LOOP's model (`op_y`, annotated, no rule): refused.
#[test]
fn a_loop_only_operator_is_refused() {
    declare();
    let own = model_with_operators(&[("op_0", None), ("op_y", None)], false);
    let records = model_with_operators(&[("op_0", None)], false);
    let adm = admit_with_records(&own, &records);
    println!(
        "PLANT\tB2am (b) loop-only op_y\tadmit_records_model\t{}",
        admission_line(&adm)
    );
    match adm {
        Err(BstarError::Input(t)) => assert!(
            t.contains("operator op_y: only in the loop's model's operators"),
            "{t}"
        ),
        other => panic!("(b): {}", admission_line(&other)),
    }
}

/// The annotation of `op_0` only in the records' model while the loop's model has a rule of `op_0` (absent against
/// a value): refused.
#[test]
fn an_annotation_only_in_the_records_model_of_an_operator_the_loop_uses_is_refused() {
    declare();
    let own = model_with_operators(&[], false);
    let records = model_with_operators(&[("op_0", Some(json!("A")))], false);
    let adm = admit_with_records(&own, &records);
    println!(
        "PLANT\tB2am (c) op_0 annotated only in the records' model\tadmit_records_model\t{}",
        admission_line(&adm)
    );
    match adm {
        Err(BstarError::Input(t)) => assert!(
            t.contains("operator op_0: bookkeeping absent in the loop's model, whose rules carry the operator"),
            "{t}"
        ),
        other => panic!("(c): {}", admission_line(&other)),
    }
}

/// An extra operator (`op_x`, only in the records' model) with the bookkeeping "plain": refused by name.
#[test]
fn an_extra_operator_with_plain_is_refused_by_name() {
    declare();
    let own = model_with_operators(&[("op_0", None)], false);
    let records = model_with_operators(&[("op_0", None), ("op_x", Some(json!("plain")))], true);
    let adm = admit_with_records(&own, &records);
    println!(
        "PLANT\tB2am (d) extra op_x \"plain\"\tadmit_records_model\t{}",
        admission_line(&adm)
    );
    match adm {
        Err(BstarError::Refused(e)) => {
            assert_eq!(e.kind, ReaderRefusalKind::UnknownBookkeeping, "{e:?}");
            assert_eq!(e.name, "operator op_x: bookkeeping", "{e:?}");
        }
        other => panic!("(d): {}", admission_line(&other)),
    }
}

// ----------------------------------------------------- Malformed files, refused by name

/// The fixture `loop_order2_cut.json` edited by `f`.
fn edited_model(f: impl FnOnce(&mut Value)) -> Value {
    let mut d: Value = serde_json::from_str(&fixture("loop_order2_cut.json")).unwrap();
    f(&mut d);
    d
}

/// The position of the record `name` in the table `table`.
fn index_of_name(d: &Value, table: &str, name: &str) -> usize {
    d[table]
        .as_array()
        .unwrap()
        .iter()
        .position(|x| x["name"] == name)
        .unwrap_or_else(|| panic!("{table} {name}"))
}

/// The vertex rule `name`.
fn rule_of_name<'a>(d: &'a mut Value, name: &str) -> &'a mut Value {
    let i = index_of_name(d, "vertex_rules", name);
    &mut d["vertex_rules"][i]
}

/// The file with the coupling GC_117 (rule DeltaS1_B_B) written twice without a usable name (`name` removed, or given
/// `name`), once honest and once with the coefficient 7/144 for 5/144, `planted_first` or last; the rule's cells name
/// `""`.
fn two_parameters(planted_first: bool, name: Option<Value>) -> Value {
    edited_model(|d| {
        let i = index_of_name(d, "couplings", "GC_117");
        let mut honest = d["couplings"][i].clone();
        match &name {
            None => {
                honest.as_object_mut().unwrap().remove("name");
            }
            Some(n) => honest["name"] = n.clone(),
        }
        let mut planted = honest.clone();
        let e = planted["expression"]
            .as_str()
            .unwrap()
            .replace("(5/144)", "(7/144)");
        planted["expression"] = Value::String(e);
        let t = planted["laurent"]["terms"]["0"]
            .as_str()
            .unwrap()
            .replace("(5/144)", "(7/144)");
        planted["laurent"]["terms"]["0"] = Value::String(t);
        let cs = d["couplings"].as_array_mut().unwrap();
        cs.remove(i);
        if planted_first {
            cs.push(planted);
            cs.push(honest);
        } else {
            cs.push(honest);
            cs.push(planted);
        }
        for row in rule_of_name(d, "DeltaS1_B_B")["couplings"]
            .as_array_mut()
            .unwrap()
        {
            for c in row.as_array_mut().unwrap() {
                if *c == "GC_117" {
                    *c = Value::String(String::new());
                }
            }
        }
    })
}

/// A reader on a plant under `catch_unwind`; prints `PLANT<TAB>what<TAB>reader<TAB>outcome` and returns whether it
/// panicked.
fn panicked_or_verdict<T>(
    what: &str,
    reader: &str,
    f: impl FnOnce() -> Result<T, ReaderRefusal>,
    read: impl Fn(&T) -> String,
) -> bool {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)) {
        Ok(Ok(v)) => {
            println!("PLANT\t{what}\t{reader}\t{}", read(&v));
            false
        }
        Ok(Err(e)) => {
            println!(
                "PLANT\t{what}\t{reader}\t{:?}\t{}\t{:.200}",
                e.kind, e.name, e.text
            );
            false
        }
        Err(_) => {
            println!("PLANT\t{what}\t{reader}\tPANICKED");
            true
        }
    }
}

/// Two couplings without a usable name, planted first and last, and the structure L32 left out, through model
/// equivalence, its plants (a-g) through model values, and two more sites (a Laurent block whose `terms` is not an
/// object, or is a text; an `Identity` naming leg 5 of a three-leg rule), all under `catch_unwind`: NONE panics
/// (each outcome printed).
#[test]
fn no_plant_panics_in_either_reader() {
    declare();
    let own = edited_model(|_| {});
    let me = |r: &ModelVerdict| match r {
        ModelVerdict::Equal(_) => "Equal".to_owned(),
        ModelVerdict::Differ(d) => format!("Differ: {:.160}", d.text),
    };
    let mv = |c: &feynkit_renorm::model_values::Comparison| {
        format!("read ({} failures)", c.failures.len())
    };
    let mut panicked = Vec::new();
    let mut me_plant = |what: &str, b: &Value| {
        for (reader, x, y) in [
            ("model equivalence (own, b)", &own, b),
            ("model equivalence (b, own)", b, &own),
        ] {
            if panicked_or_verdict(
                what,
                reader,
                || compare_models(&x.to_string(), &y.to_string()),
                me,
            ) {
                panicked.push(format!("{what}: {reader}"));
            }
        }
    };
    me_plant(
        "P01a nameless GC_117 twice, planted first",
        &two_parameters(true, None),
    );
    me_plant(
        "P01b nameless GC_117 twice, planted last",
        &two_parameters(false, None),
    );
    me_plant(
        "P01c GC_117 named null twice, planted first",
        &two_parameters(true, Some(Value::Null)),
    );
    me_plant(
        "P01c' GC_117 named null twice, planted last",
        &two_parameters(false, Some(Value::Null)),
    );
    me_plant(
        "P01d GC_117 named 117 twice, planted first",
        &two_parameters(true, Some(json!(117))),
    );
    me_plant(
        "P01d' GC_117 named 117 twice, planted last",
        &two_parameters(false, Some(json!(117))),
    );
    let l32_bare = edited_model(|d| {
        let i = index_of_name(d, "lorentz_structures", "L32");
        d["lorentz_structures"][i]
            .as_object_mut()
            .unwrap()
            .remove("structure");
    });
    me_plant("P04a L32 without its structure", &l32_bare);
    let laurent_terms_number = edited_model(|d| {
        let i = index_of_name(d, "couplings", "GC_117");
        d["couplings"][i]["laurent"]["terms"] = json!(5);
    });
    let laurent_text = edited_model(|d| {
        let i = index_of_name(d, "couplings", "GC_117");
        d["couplings"][i]["laurent"] = json!("5/144");
    });
    me_plant("GC_117 Laurent terms 5", &laurent_terms_number);
    me_plant("GC_117 Laurent block a text", &laurent_text);
    let s0 = |f: &dyn Fn(&mut Value)| edited_model(|d| f(rule_of_name(d, "S0_G_G_G")));
    let mv_plants: Vec<(&str, Value, bool)> = vec![
        (
            "P11a GC_1 without a name",
            edited_model(|d| {
                let i = index_of_name(d, "couplings", "GC_1");
                d["couplings"][i].as_object_mut().unwrap().remove("name");
            }),
            true,
        ),
        (
            "P11b L1 without its structure",
            edited_model(|d| {
                let i = index_of_name(d, "lorentz_structures", "L1");
                d["lorentz_structures"][i]
                    .as_object_mut()
                    .unwrap()
                    .remove("structure");
            }),
            true,
        ),
        (
            "P11c S0_G_G_G naming L999",
            s0(&|r| r["lorentz_structures"][0] = json!("L999")),
            true,
        ),
        (
            "P11d S0_G_G_G without a colour structure",
            s0(&|r| r["color_structures"] = json!([])),
            true,
        ),
        (
            "P11e G without color",
            edited_model(|d| {
                let i = index_of_name(d, "particles", "G");
                d["particles"][i].as_object_mut().unwrap().remove("color");
            }),
            false,
        ),
        (
            "P11f G with color \"8\"",
            edited_model(|d| {
                let i = index_of_name(d, "particles", "G");
                d["particles"][i]["color"] = json!("8");
            }),
            false,
        ),
        (
            "P11g the parameter ZERO without a name",
            edited_model(|d| {
                let i = index_of_name(d, "parameters", "ZERO");
                d["parameters"][i].as_object_mut().unwrap().remove("name");
            }),
            true,
        ),
        ("GC_117 Laurent terms 5", laurent_terms_number, false),
        ("GC_117 Laurent block a text", laurent_text, false),
        (
            "S0_G_G_G colour Identity(1,5)",
            s0(&|r| r["color_structures"] = json!(["Identity(1,5)"])),
            false,
        ),
    ];
    for (what, b, itself) in &mv_plants {
        let (x, y, reader) = if *itself {
            (b, b, "model values (b, b)")
        } else {
            (&own, b, "model values (own, b)")
        };
        if panicked_or_verdict(what, reader, || compare(x, y, &SCOPE), mv) {
            panicked.push(format!("{what}: {reader}"));
        }
    }
    assert!(panicked.is_empty(), "PANICKED: {panicked:#?}");
}

/// A plant `b` against the honest file, through model equivalence (both ways) and model values (own, b), every outcome
/// printed first; `want` (the member of a `MissingField` refusal) is asserted on the readers in `on`.
fn member_type_plant(what: &str, b: &Value, member: &str, on: &[&str]) {
    declare();
    let own = edited_model(|_| {});
    let ab = compare_models(&own.to_string(), &b.to_string());
    let ba = compare_models(&b.to_string(), &own.to_string());
    let mv = compare(&own, b, &SCOPE);
    println!(
        "PLANT\t{what}\tmodel equivalence (own, b)\t{}",
        equivalence_line(&ab)
    );
    println!(
        "PLANT\t{what}\tmodel equivalence (b, own)\t{}",
        equivalence_line(&ba)
    );
    println!(
        "PLANT\t{what}\tmodel values (own, b)\t{}",
        verdict_line(&mv, "read")
    );
    let mut missed = Vec::new();
    for (reader, e) in [
        ("me", ab.err()),
        ("me reversed", ba.err()),
        ("mv", mv.err()),
    ] {
        if !on.contains(&reader) {
            continue;
        }
        match e {
            Some(e)
                if e.kind == ReaderRefusalKind::MissingField
                    && e.name.ends_with(&format!(": {member}")) => {}
            other => missed.push(format!("{reader}: {other:?}")),
        }
    }
    assert!(missed.is_empty(), "{what}: {missed:#?}");
}

const ALL_READERS: [&str; 3] = ["me", "me reversed", "mv"];

/// GC_117's `orders` an object, a text, null, or removed: refused by name by model equivalence (`MissingField`, "...:
/// orders"; before: read as no orders, EQUAL with `orders_differ`). Model values does not read `orders` (the vertex
/// values carry no order): printed only.
#[test]
fn orders_not_a_list_or_absent_are_refused_by_name() {
    for (w, o) in [
        ("an object", Some(json!({"CT": 1, "CTFIN": 1, "GB": 2}))),
        ("a text", Some(json!("CT^1 CTFIN^1 GB^2"))),
        ("null", Some(Value::Null)),
        ("removed", None),
    ] {
        let b = edited_model(|d| {
            let i = index_of_name(d, "couplings", "GC_117");
            match &o {
                Some(o) => d["couplings"][i]["orders"] = o.clone(),
                None => {
                    d["couplings"][i].as_object_mut().unwrap().remove("orders");
                }
            }
        });
        member_type_plant(
            &format!("GC_117 orders {w}"),
            &b,
            "orders",
            &["me", "me reversed"],
        );
    }
}

/// The particle G without `color`, or with the colour "8" (a text): refused by name by model values (`MissingField`,
/// "particle G: color"; before: read as 1, a singlet). Model equivalence compares the particle records as written:
/// printed only (never EQUAL).
#[test]
fn a_particle_colour_missing_or_no_integer_is_refused_by_name() {
    let removed = edited_model(|d| {
        let i = index_of_name(d, "particles", "G");
        d["particles"][i].as_object_mut().unwrap().remove("color");
    });
    let text = edited_model(|d| {
        let i = index_of_name(d, "particles", "G");
        d["particles"][i]["color"] = json!("8");
    });
    for (what, b) in [
        ("P11e G without color", &removed),
        ("P11f G color \"8\"", &text),
    ] {
        member_type_plant(what, b, "color", &["mv"]);
        let ab = compare_models(&edited_model(|_| {}).to_string(), &b.to_string());
        assert!(
            !matches!(ab, Ok(ModelVerdict::Equal(_))),
            "{what}: model equivalence EQUAL"
        );
    }
}

/// A vertex rule's members of another type: `particles` removed or with a number, `couplings` a text, a row a text,
/// `lorentz_structures` removed, `color_structures` removed (each read before as none, `""` or no cells in model
/// equivalence), and `operator` a number (read as `""` in model values): refused by name (`MissingField`, the member
/// named).
#[test]
fn a_rules_members_of_another_type_are_refused_by_name() {
    let rule = |f: &dyn Fn(&mut Value)| edited_model(|d| f(rule_of_name(d, "DeltaS1_B_B")));
    let remove = |m: &'static str| {
        move |r: &mut Value| {
            r.as_object_mut().unwrap().remove(m);
        }
    };
    member_type_plant(
        "DeltaS1_B_B without particles",
        &rule(&remove("particles")),
        "particles",
        &ALL_READERS,
    );
    member_type_plant(
        "DeltaS1_B_B particle 7",
        &rule(&|r| r["particles"][0] = json!(7)),
        "particles",
        &ALL_READERS,
    );
    member_type_plant(
        "DeltaS1_B_B couplings a text",
        &rule(&|r| r["couplings"] = json!("GC_117")),
        "couplings",
        &ALL_READERS,
    );
    member_type_plant(
        "DeltaS1_B_B couplings row a text",
        &rule(&|r| r["couplings"][0] = json!("GC_117")),
        "couplings",
        &ALL_READERS,
    );
    member_type_plant(
        "DeltaS1_B_B without lorentz_structures",
        &rule(&remove("lorentz_structures")),
        "lorentz_structures",
        &ALL_READERS,
    );
    member_type_plant(
        "DeltaS1_B_B without color_structures",
        &rule(&remove("color_structures")),
        "color_structures",
        &ALL_READERS,
    );
    member_type_plant(
        "DeltaS1_B_B operator 7",
        &rule(&|r| r["operator"] = json!(7)),
        "operator",
        &["mv"],
    );
}

/// A null cell is the DECLARED absence of a coupling (feynkit-model model.rs:248, `Vec<Vec<Option<String>>>`;
/// index_model/validate.rs:305-308) and stays a value: the cells of GC_117 in DeltaS1_B_B set to null read as a
/// DIFFERENCE by value (a term against no term), never EQUAL and never refused; a cell 117 or an object is refused by
/// name (`MissingField`, "...: couplings").
#[test]
fn a_null_cell_is_compared_by_value_and_other_cells_are_refused() {
    let cells = |v: Value| {
        edited_model(|d| {
            for row in rule_of_name(d, "DeltaS1_B_B")["couplings"]
                .as_array_mut()
                .unwrap()
            {
                for c in row.as_array_mut().unwrap() {
                    if *c == "GC_117" {
                        *c = v.clone();
                    }
                }
            }
        })
    };
    let null = cells(Value::Null);
    let own = edited_model(|_| {});
    let ab = compare_models(&own.to_string(), &null.to_string());
    let mv = compare(&own, &null, &SCOPE);
    println!(
        "PLANT\tGC_117 cells null\tmodel equivalence (own, b)\t{}",
        equivalence_line(&ab)
    );
    println!(
        "PLANT\tGC_117 cells null\tmodel values (own, b)\t{}",
        match &mv {
            Ok(c) => format!("read ({} failures)", c.failures.len()),
            Err(e) => format!("{:?}\t{}\t{:.200}", e.kind, e.name, e.text),
        }
    );
    assert!(
        matches!(ab, Ok(ModelVerdict::Differ(_))),
        "null cells: {}",
        equivalence_line(&ab)
    );
    assert!(
        matches!(&mv, Ok(c) if !c.failures.is_empty()),
        "null cells: model values"
    );
    member_type_plant(
        "P05a GC_117 cells 117",
        &cells(json!(117)),
        "couplings",
        &ALL_READERS,
    );
    member_type_plant(
        "P05b GC_117 cells an object",
        &cells(json!({"name": "GC_117"})),
        "couplings",
        &ALL_READERS,
    );
}

/// The colour check by representation is reached FROM A MODEL FILE: the MJ fixture
/// (`tests/fixtures/rigid_su2/model_order2_minimal.json.gz`) with the rule S0_G_U_Ubar's colour `T(1,2,3)` (legs G,
/// U, U~: 8, 3, -3) written `T(1,3,2)` (the triplet and antitriplet slots swapped: the same dimensions).
/// `multiplet_check::m1` (M1 = M13 (B)) refuses it by the name `ColourArgument`, naming the factor; the control (MJ
/// against itself) is read. Printed first.
#[test]
fn a_colour_of_another_representation_in_a_model_file_is_refused_by_m1() {
    use std::io::Read;
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/rigid_su2/model_order2_minimal.json.gz"),
    )
    .expect("MJ fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    let mj: Value = serde_json::from_str(&text).unwrap();
    let mut planted = mj.clone();
    let rule = rule_of_name(&mut planted, "S0_G_U_Ubar");
    assert_eq!(
        rule["color_structures"],
        json!(["T(1,2,3)"]),
        "the fixture's rule"
    );
    rule["color_structures"] = json!(["T(1,3,2)"]);
    let spec = Model::builtin("sm_one_family").unwrap();
    let control = m1(&spec, &mj, &mj);
    let r = m1(&spec, &mj, &planted);
    let line = |r: &Result<feynkit_renorm::multiplet_check::M1Report, String>| match r {
        Ok(rep) => format!("read ({} failures)", rep.failures.len()),
        Err(e) => format!("refused: {e:.300}"),
    };
    println!(
        "PLANT\tMJ against itself (control)\tm1\t{}",
        line(&control)
    );
    println!("PLANT\tMJ S0_G_U_Ubar T(1,3,2)\tm1\t{}", line(&r));
    assert!(
        matches!(&control, Ok(rep) if rep.failures.is_empty()),
        "the control"
    );
    match r {
        Err(e) => assert!(
            e.contains(feynkit_renorm::multiplet_check::COLOUR_ARGUMENT)
                && e.contains("T[1, 3, 2]"),
            "{e}"
        ),
        Ok(rep) => panic!(
            "read ({} failures): {:?}",
            rep.failures.len(),
            rep.failures.first()
        ),
    }
}

/// The nine malformed stores: null, 42, `{}`, a top-level list, `entries` an object, `entries` numbers, an entry
/// without `laurent`, `laurent` a text, `laurent` a list: `admit_store_file` issues NO token and refuses each by name
/// (`MissingField`, naming the member); the controls: an empty list of entries is admitted, a head outside the list is
/// refused `NotInClosedList`. Printed first.
#[test]
fn a_store_of_the_wrong_shape_gets_no_token() {
    let d = StoreDeclared::default();
    let line = |r: &Result<closed_list::AdmittedStore, ReaderRefusal>| match r {
        Ok(s) => format!("token (sha256 {})", &s.sha256()[..16]),
        Err(e) => format!("{:?}\t{}\t{:.200}", e.kind, e.name, e.text),
    };
    let empty = closed_list::admit_store_file(br#"{"entries": []}"#, &d);
    let bad_head = closed_list::admit_store_file(
        br#"{"entries": [{"name": "x", "laurent": {"0": "atk9_no_such_head(1)"}}]}"#,
        &d,
    );
    println!(
        "PLANT\tcontrol: entries []\tadmit_store_file\t{}",
        line(&empty)
    );
    println!(
        "PLANT\tcontrol: a head outside the list\tadmit_store_file\t{}",
        line(&bad_head)
    );
    let plants: [(&str, &[u8], &str); 9] = [
        ("null", b"null", "the store: entries"),
        ("42", b"42", "the store: entries"),
        ("{}", b"{}", "the store: entries"),
        (
            "a top-level list",
            br#"[{"name": "x", "laurent": {"0": "atk9_no_such_head(1)"}}]"#,
            "the store: entries",
        ),
        (
            "entries an object",
            br#"{"entries": {"x": {"laurent": {"0": "atk9_no_such_head(1)"}}}}"#,
            "the store: entries",
        ),
        (
            "entries numbers",
            br#"{"entries": [1, 2]}"#,
            "store entry 0: name",
        ),
        (
            "an entry without laurent",
            br#"{"entries": [{"name": "x"}]}"#,
            "store entry x: laurent",
        ),
        (
            "laurent a text",
            br#"{"entries": [{"name": "x", "laurent": "atk9_no_such_head(1)"}]}"#,
            "store entry x: laurent",
        ),
        (
            "laurent a list",
            br#"{"entries": [{"name": "x", "laurent": ["atk9_no_such_head(1)"]}]}"#,
            "store entry x: laurent",
        ),
    ];
    let mut missed = Vec::new();
    for (what, bytes, name) in plants {
        let r = closed_list::admit_store_file(bytes, &d);
        println!("PLANT\tstore {what}\tadmit_store_file\t{}", line(&r));
        match r {
            Err(e) if e.kind == ReaderRefusalKind::MissingField && e.name == name => {}
            other => missed.push(format!("{what}: {}", line(&other))),
        }
    }
    assert!(empty.is_ok(), "the control: entries []");
    assert!(
        matches!(&bad_head, Err(e) if e.kind == ReaderRefusalKind::NotInClosedList),
        "the control: a head outside the list"
    );
    assert!(missed.is_empty(), "{missed:#?}");
}

/// A leading minus on L32 (`-` + L32) and the coefficient written `-1*` + L32 are SIGNS: model equivalence reads a
/// difference (Differ, not NotComparedByValue or DanglingDummy "-1") and model values reads failures; the control
/// `-1*` + L32 against `(-1)*` + L32 is EQUAL in model equivalence and has no failure in model values. Printed first.
#[test]
fn a_leading_minus_is_a_sign_in_both_readers() {
    declare();
    let l32 = |f: &dyn Fn(&str) -> String| {
        edited_model(|d| {
            let i = index_of_name(d, "lorentz_structures", "L32");
            let s = f(d["lorentz_structures"][i]["structure"].as_str().unwrap());
            d["lorentz_structures"][i]["structure"] = Value::String(s);
        })
    };
    let own = edited_model(|_| {});
    let minus = l32(&|s| format!("-{s}"));
    let minus_one = l32(&|s| format!("-1*{s}"));
    let paren = l32(&|s| format!("(-1)*{s}"));
    let mut missed = Vec::new();
    for (what, a, b, equal) in [
        ("P06d - + L32", &own, &minus, false),
        ("P09d -1* + L32", &own, &minus_one, false),
        (
            "control -1* + L32 vs (-1)* + L32",
            &minus_one,
            &paren,
            true,
        ),
    ] {
        let me = compare_models(&a.to_string(), &b.to_string());
        let mv = compare(a, b, &SCOPE);
        println!("PLANT\t{what}\tmodel equivalence\t{}", equivalence_line(&me));
        println!(
            "PLANT\t{what}\tmodel values\t{}",
            match &mv {
                Ok(c) => format!("read ({} failures)", c.failures.len()),
                Err(e) => format!("{:?}\t{}\t{:.200}", e.kind, e.name, e.text),
            }
        );
        let me_ok = if equal {
            matches!(me, Ok(ModelVerdict::Equal(_)))
        } else {
            matches!(me, Ok(ModelVerdict::Differ(_)))
        };
        let mv_ok = matches!(&mv, Ok(c) if c.failures.is_empty() == equal);
        if !(me_ok && mv_ok) {
            missed.push(what);
        }
    }
    assert!(missed.is_empty(), "{missed:?}");
}

/// The parameter m2 written twice without a name (one copy with the value [2.0, 0] and the code [99]) against the
/// file with one nameless copy: refused by name (`MissingField`, "...: name") by model equivalence both ways and by
/// the closed list's `admit_model`: S2 refuses a nameless record in every table keyed by `name` (parameters,
/// couplings, Lorentz structures, particles, vertex rules). Before, the records were merged under "" (last wins) and
/// the pair read EQUAL. Printed first.
#[test]
fn two_parameters_without_a_name_are_refused_by_name() {
    let nameless = |d: &Value| {
        let i = index_of_name(d, "parameters", "m2");
        let mut p = d["parameters"][i].clone();
        p.as_object_mut().unwrap().remove("name");
        p
    };
    let planted = edited_model(|d| {
        let p = nameless(d);
        let mut q = p.clone();
        q["value"] = json!([2.0, 0.0]);
        q["lhacode"] = json!([99]);
        let ps = d["parameters"].as_array_mut().unwrap();
        ps.push(q);
        ps.push(p);
    });
    let one = edited_model(|d| {
        let p = nameless(d);
        d["parameters"].as_array_mut().unwrap().push(p);
    });
    missing_field_refused(
        &one,
        &planted,
        "name",
        "two nameless parameters (planted first) vs one",
    );
}
