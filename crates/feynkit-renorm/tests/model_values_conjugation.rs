//! The closed list admits neither radicals nor `complexconjugate` on a zero-deciding path. The plants are REFUSED by
//! its one name (`NotInClosedList`) before anything is read; the reading of radicals stays in the audit
//! (`model_values::conjugation_agreement`, `tests/conjugation_census.rs`), which decides nothing. The plant (the
//! model admission checks the final hashes) stays.

use feynkit_renorm::{
    certificate,
    closed_list::{NOT_IN_CLOSED_LIST, ReaderRefusalKind},
    model_values::{Scope, compare},
    mu_ladder::order_l::m13_in_family,
};
use serde_json::{Value, json};

/// A written model with one scalar `phi` and one rule `(op_k, [phi, phi])` per coupling expression (colour and
/// Lorentz structure `1`), and the given internal parameters `(name, parameter_type, expression)`.
fn model(couplings: &[&str], internal: &[(&str, &str, &str)]) -> (Value, String) {
    let parameters: Vec<Value> = internal
        .iter()
        .map(|(n, t, e)| json!({"name": n, "nature": "internal", "parameter_type": t, "expression": e}))
        .collect();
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
    let doc = json!({
        "parameters": parameters,
        "particles": [{"name": "phi", "color": 1}],
        "lorentz_structures": [{"name": "L1", "structure": "1"}],
        "couplings": cpl,
        "vertex_rules": rules,
    });
    let text = serde_json::to_string(&doc).unwrap();
    (doc, text)
}

const SCOPE: Scope<'static> = Scope {
    dims: &[4, 6, 8],
    seeds: &[1, 2],
    operators: None,
    groups_of_a: false,
};

fn declare() {
    certificate::set_producer_fields(&certificate::engine_and_fit_window(0).unwrap());
}

/// The radical rule's PLANT, now refused by the closed list in the exact model admission:
/// `complexconjugate(3^(1/2)) + 3^(1/2)` against `0`, and the same through a real internal parameter `r3 = 3^(1/2)`;
/// a listed model against itself is admitted in the two fields of the companion family; the plant on the final hashes
/// stays.
#[test]
fn a_conjugated_real_radical_is_refused_by_the_closed_list_in_m13() {
    declare();
    let (_, at) = model(
        &[
            "complexconjugate(3^(1/2)) + 3^(1/2)",
            "complexconjugate(r3) + r3",
        ],
        &[("r3", "real", "3^(1/2)")],
    );
    let (_, bt) = model(&["0", "0"], &[]);
    let sha = certificate::sha256_hex;
    let e = match m13_in_family(&at, &sha(at.as_bytes()), &bt, &sha(bt.as_bytes())) {
        Ok(m) => panic!(
            "M13 (A) ADMITTED a conjugated radical (outside the closed list); failures {:?}",
            m.first.failures
        ),
        Err(e) => e,
    };
    assert!(e.contains(NOT_IN_CLOSED_LIST), "{e}");
    let s = sha(bt.as_bytes());
    let m =
        m13_in_family(&bt, &s, &bt, &s).unwrap_or_else(|e| panic!("a model against itself: {e}"));
    assert!(m.first.failures.is_empty());
    assert_eq!(m.family.len(), 2, "the companion family");
    assert_eq!(m.records, 2, "one record per group");
    // PLANT: the model admission checks the final hashes: a text that is not the final bytes named is refused
    // before any comparison, on either side
    let other = sha(b"another text");
    let Err(e) = m13_in_family(&at, &sha(at.as_bytes()), &at, &other) else {
        panic!("M13 (A) compared a component model that is not the final bytes named")
    };
    assert!(
        e.contains("the run's component model's bytes") && e.contains(&other),
        "{e}"
    );
    let Err(e) = m13_in_family(&at, &other, &at, &sha(at.as_bytes())) else {
        panic!("M13 (A) compared a comparison model that is not its gated text")
    };
    assert!(
        e.contains("the comparison model's bytes") && e.contains(&other),
        "{e}"
    );
}

/// The radical rule's identities (which compared equal) are refused, each by the closed list's one
/// name: no conjugation, no radical decides a zero.
#[test]
fn the_conjugate_of_a_real_radical_is_refused() {
    for (text, other) in [
        ("complexconjugate(3^(1/2))", "3^(1/2)"),
        ("complexconjugate(r3) - r3", "0"),
        ("complexconjugate(𝑖*3^(1/2))", "-𝑖*3^(1/2)"),
        (
            "complexconjugate(2^(-1/2)*complexconjugate(3^(1/2)))",
            "2^(-1/2)*3^(1/2)",
        ),
        ("complexconjugate(complexconjugate(𝑖*r3))", "𝑖*r3"),
    ] {
        let (a, _) = model(&[text], &[("r3", "real", "3^(1/2)")]);
        let (b, _) = model(&[other], &[("r3", "real", "3^(1/2)")]);
        let Err(e) = compare(&a, &b, &SCOPE) else {
            panic!("{text} against {other}: compared (outside the closed list)")
        };
        assert!(
            e.kind == ReaderRefusalKind::NotInClosedList && e.text.starts_with(NOT_IN_CLOSED_LIST),
            "{text}: {:?} {e}",
            e.kind
        );
    }
}

/// A conjugated radicand of numbers with a minus sign, and the same radical unconjugated: both refused by the one name.
#[test]
fn a_conjugated_radicand_with_a_minus_sign_is_refused() {
    let (b, _) = model(&["0"], &[]);
    for text in ["complexconjugate((-3)^(1/2)) - (-3)^(1/2)", "(-3)^(1/2)"] {
        let (a, _) = model(&[text], &[]);
        let Err(e) = compare(&a, &b, &SCOPE) else {
            panic!("{text}: read")
        };
        assert!(
            e.kind == ReaderRefusalKind::NotInClosedList && e.text.starts_with(NOT_IN_CLOSED_LIST),
            "{text}: {:?} {e}",
            e.kind
        );
    }
}
