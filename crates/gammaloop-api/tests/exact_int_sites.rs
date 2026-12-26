//! Exact integers: the group sum (`renormalize::sum_members`) refuses by name, never reads as a default: a missing
//! or mistyped key list, a negative loop count and a key coordinate beyond u32. Data: the group-sum records of
//! `multiplet_guard.rs`.

use gammaloop_api::commands::{compare_records::bmhv_settings, renormalize::group_sum};
use gammalooprs::initialisation::test_initialise;
use gammalooprs::model::Model;
use serde_json::{Value, json};

const MODEL: &str = include_str!(
    "../../gammalooprs/tests/resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json"
);

fn group_record(id: &str, loops: Value, r: Value) -> Value {
    json!({
        "schema": "gammaloop.renormalize.record/1", "id": id, "status": "ok", "loops": loops,
        "legs": [{"momentum": 0, "particle": "B"}, {"momentum": 1, "particle": "B"}],
        "key_form": "bmhv_blocks/2",
        "keys": [{"k": 1, "r": r, "value": "UFO::gp^2"}],
    })
}

#[test]
fn the_group_sum_refuses_by_name_a_key_list_a_loop_count_and_a_key_coordinate() {
    test_initialise().unwrap();
    let model = Model::from_json(MODEL).unwrap();
    let settings = bmhv_settings();
    let sum = |records: &[Value]| -> Result<Value, String> {
        let refs: Vec<&Value> = records.iter().collect();
        group_sum(&refs, Some(1), &settings, &model)
            .map(|s| s.document()["keys"].clone())
            .map_err(|e| format!("{e:#}"))
    };
    // the planted control: one record is summed
    assert!(sum(&[group_record("a", json!(1), json!(0))]).is_ok());

    // a missing, null or mistyped key list is refused by name, never read as an empty list
    let missing = "REFUSED [MissingList] at renormalize::group_sum: record 'b' has no list `keys`".to_owned();
    let not_a_list = |text: &str| {
        format!("REFUSED [NotAList] at renormalize::group_sum: record 'b' has a `keys` that is not a list: {text}")
    };
    for (bad, refusal) in [
        (None, missing.clone()),
        (Some(Value::Null), missing.clone()),
        (Some(json!("not a list")), not_a_list("\"not a list\"")),
        (
            Some(json!({"k": 1, "r": 0, "value": "UFO::gp^2"})),
            not_a_list(r#"{"k":1,"r":0,"value":"UFO::gp^2"}"#),
        ),
    ] {
        let a = group_record("a", json!(1), json!(0));
        let mut b = group_record("b", json!(1), json!(0));
        match &bad {
            None => {
                b.as_object_mut().unwrap().remove("keys");
            }
            Some(v) => b["keys"] = v.clone(),
        }
        assert_eq!(sum(&[a, b]), Err(refusal), "b's key list {bad:?}");
    }
    // an EMPTY list is a list: the sum is `a`'s key, as `a` summed alone
    let a = group_record("a", json!(1), json!(0));
    let mut b = group_record("b", json!(1), json!(0));
    b["keys"] = json!([]);
    let alone = sum(&[a.clone()]).unwrap();
    assert_eq!(alone.as_array().map(Vec::len), Some(1), "{alone}");
    assert_eq!(sum(&[a, b]), Ok(alone));

    // a negative loop count is refused by name (loops >= 0); for loops = i64::MIN an unchecked
    // `order - loops` would overflow 64 bits
    for loops in [-1, i64::MIN] {
        assert_eq!(
            sum(&[group_record("a", json!(loops), json!(0))]),
            Err(format!(
                "REFUSED [NotExactInteger] at renormalize::group_sum: graph 'a' has a negative loop count: {loops}"
            ))
        );
    }

    // a key coordinate beyond u32 is refused by the ONE key reader (direct_admission::key_coordinate), never
    // truncated onto r = 0
    let e = sum(&[
        group_record("a", json!(1), json!(0)),
        group_record("b", json!(1), json!(1u64 << 32)),
    ])
    .unwrap_err();
    assert!(e.contains("a key without a coordinate (r, k) of u32"), "{e}");
}

/// A member record of the class `B B` (ghost number 0) with its legs' flows (the ghost number of the class is read on
/// them when a key holds a constant) and the keys `keys` (`(r, k, value)`).
fn record_with_loops(id: &str, loops: i64, keys: &[(u32, u32, &str)]) -> Value {
    json!({
        "schema": "gammaloop.renormalize.record/1", "id": id, "status": "ok", "loops": loops,
        "legs": [{"momentum": 0, "particle": "B", "flow": "sink"}, {"momentum": 1, "particle": "B", "flow": "source"}],
        "key_form": "bmhv_blocks/2",
        "checks": {"auxiliary_mass": false, "logarithm": false, "master_constant": false, "float": false, "clean": true},
        "keys": keys.iter().map(|(r, k, v)| json!({"r": r, "k": k, "value": v})).collect::<Vec<_>>(),
    })
}

/// The summation route: the group sum (`renormalize::group_sum`, which the class sum runs on every contracted member,
/// invariant by invariant) checks EVERY member's own key under the member's own loop count before it adds, whatever
/// its flags say, and narrows the order exactly. The cases at order 3, class `B B` (ghost number 0): positive L=3
/// (`(0, 1)` times `1 + zeta(3)`: summed); the witness, an L=1 member's `(0, 1)` times `1 + zeta(3)` beside an L=3
/// member (refused at L = 1, which the order-3 sum admits at `(0, 1)`); the same at L=2; the witness with every
/// engine flag written cleared; two opposite illegal parts that cancel in the sum, at `(0, 1)` of two L=1 members and
/// at `(0, 2)`, disallowed even at L=3, of two L=3 members; a non-linear constant (`zeta(3)^2` at `(0, 1)` of an L=3
/// member); the order 4294967299. In an earlier version every refusal below is a sum (no member key is checked; the
/// order is written as given and a reader of the group record casts it `as u32`).
#[test]
fn the_group_sum_checks_every_member_under_its_own_loops() {
    test_initialise().unwrap();
    let model = Model::from_json(MODEL).unwrap();
    let settings = bmhv_settings();
    let sum = |order: i64, records: &[Value]| -> Result<(), String> {
        let refs: Vec<&Value> = records.iter().collect();
        group_sum(&refs, Some(order), &settings, &model).map(|_| ()).map_err(|e| format!("{e:#}"))
    };
    let witness = "UFO::gp^2*(1+symbolica::zeta(3))";
    let plain = "UFO::gp^2";
    let at = |id: &str, loops: u32, (r, k): (u32, u32)| {
        format!(
            "no group record: graph '{id}': the graph's own key ({r}, {k}) before any sum: the constant zeta3 at the engine key (r, k) = ({r}, {k}) of a tagged record, ghost number 0, L = {loops}"
        )
    };
    let cases: Vec<(&str, i64, Vec<Value>, Option<String>)> = vec![
        ("control", 3, vec![record_with_loops("a", 1, &[(0, 1, plain)]), record_with_loops("c", 3, &[(0, 1, plain)])], None),
        ("positive L=3: (0, 1) times 1 + zeta(3)", 3, vec![record_with_loops("c", 3, &[(0, 1, witness)])], None),
        (
            "the witness: L=1 at order 3",
            3,
            vec![record_with_loops("w", 1, &[(0, 1, witness)]), record_with_loops("c", 3, &[(0, 1, plain)])],
            Some(at("w", 1, (0, 1))),
        ),
        (
            "L=2 at order 3",
            3,
            vec![record_with_loops("w", 2, &[(0, 1, witness)]), record_with_loops("c", 3, &[(0, 1, plain)])],
            Some(at("w", 2, (0, 1))),
        ),
        (
            "cleared flags: the witness, every engine flag false and clean",
            3,
            vec![record_with_loops("w", 1, &[(0, 1, witness)])],
            Some(at("w", 1, (0, 1))),
        ),
        (
            "opposite-sign cancellation at (0, 1), two L=1 members",
            3,
            vec![
                record_with_loops("a", 1, &[(0, 1, "UFO::gp^2+UFO::gp^2*symbolica::zeta(3)")]),
                record_with_loops("b", 1, &[(0, 1, "UFO::gp^2-UFO::gp^2*symbolica::zeta(3)")]),
            ],
            Some(at("a", 1, (0, 1))),
        ),
        (
            "opposite-sign cancellation at (0, 2), disallowed even at L=3",
            3,
            vec![
                record_with_loops("a", 3, &[(0, 2, "UFO::gp^2*symbolica::zeta(3)")]),
                record_with_loops("b", 3, &[(0, 2, "-UFO::gp^2*symbolica::zeta(3)")]),
            ],
            Some(at("a", 3, (0, 2))),
        ),
        (
            "non-linear: zeta(3)^2 at (0, 1) of L=3",
            3,
            vec![record_with_loops("n", 3, &[(0, 1, "UFO::gp^2*symbolica::zeta(3)^2")])],
            Some(
                "no group record: graph 'n': the graph's own key (0, 1) before any sum: not linear in the declared constants"
                    .to_owned(),
            ),
        ),
        (
            "the order 4294967299",
            4294967299,
            vec![record_with_loops("c", 3, &[(0, 1, plain)])],
            Some("REFUSED [NotExactInteger] at renormalize::group_sum: the group's order does not fit u32: 4294967299".to_owned()),
        ),
    ];
    for (name, order, records, want) in &cases {
        match (sum(*order, records), want) {
            (Ok(()), None) => {}
            (Err(e), Some(w)) => assert!(e.contains(w.as_str()), "{name}: {e}\n  wanted: {w}"),
            (got, want) => panic!("{name}: {got:?}, wanted {want:?}"),
        }
    }
}

/// Two couplings of one value, `GC_FL = 0.5` (a float) and `GC_Q = 1/2` (exact), in two one-loop members of the group
/// sum, `+GC_FL` and `-GC_Q` at `(0, 1)`: after the translation they cancel into a zero decided by float arithmetic. A
/// float coupling carries no constant, so it would be no carrier and both members would be summed. Carrier discovery
/// therefore also takes an expression that `constants::check_native` refuses: the member holding `GC_FL` is refused at
/// its OWN key before the sum, first or second. Control: the exact pair (`-GC_Q`, `+GC_H`, `GC_H = 1/2`) is summed.
#[test]
fn fb_a_float_coupling_is_refused_per_member_before_the_group_sum() {
    test_initialise().unwrap();
    let mut doc: Value = serde_json::from_str(MODEL).unwrap();
    for (name, expression) in [("GC_FL", "0.5"), ("GC_Q", "1/2"), ("GC_H", "1/2")] {
        doc["couplings"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name": name, "expression": expression, "orders": [], "value": null}));
    }
    let model = Model::from_json(&doc.to_string()).unwrap();
    let settings = bmhv_settings();
    let sum = |records: &[Value]| -> Result<(), String> {
        let refs: Vec<&Value> = records.iter().collect();
        group_sum(&refs, Some(1), &settings, &model).map(|_| ()).map_err(|e| format!("{e:#}"))
    };
    let refused = |e: &str, id: &str| {
        e.contains(&format!("no group record: graph '{id}': the graph's own key (0, 1) before any sum:"))
            && e.contains("an inexact (floating-point) coefficient (refused)")
    };
    let float = record_with_loops("f", 1, &[(0, 1, "UFO::gp^2+UFO::GC_FL")]);
    let exact = record_with_loops("q", 1, &[(0, 1, "UFO::gp^2-UFO::GC_Q")]);
    let e = sum(&[float.clone(), exact.clone()]).unwrap_err();
    assert!(refused(&e, "f"), "the float member first: {e}");
    let e = sum(&[exact.clone(), float.clone()]).unwrap_err();
    assert!(refused(&e, "f"), "the float member second: {e}");
    // the control: the exact pair
    sum(&[exact, record_with_loops("h", 1, &[(0, 1, "UFO::gp^2+UFO::GC_H")])]).expect("the exact pair is summed");
}

/// A coupling `GC_X = vakint::ForeignScalar`, a foreign scalar outside the engine's master list, loaded through
/// `Model::from_json`. Carrier discovery registers it (`check_native` refuses the namespace `vakint`), and the refusal
/// must be enforced: two one-loop members `x` (`+GC_X`) and `y` (`-GC_X`) at `(0, 1)` would cancel `GC_X` in the sum
/// (`2*UFO::gp^2`). So the model replacement of every carrier a key uses passes the native check before the
/// substitution (`member_check::check_used_carriers`). The sum checks its members in the order given and returns the
/// first refusal, and both members use `GC_X`: in the order (x, y) the refusal names `x`, in the order (y, x) it names
/// `y`, never the other. SETUP (a precondition, apart from the refusals): the reader keeps the loaded `GC_X` in the
/// namespace `vakint`. Controls: the exact pair (`-GC_Q`, `+GC_H`, both 1/2) is summed; a legal declared constant
/// (`declared_constants_port::fa_`, P = zeta3: L = 1 refused, L = 3 admitted) is unchanged.
#[test]
fn fb_a_foreign_scalar_coupling_is_refused_per_member_before_the_group_sum() {
    use symbolica::atom::{AtomCore, AtomView};
    test_initialise().unwrap();
    let mut doc: Value = serde_json::from_str(MODEL).unwrap();
    for (name, expression) in [("GC_X", "vakint::ForeignScalar"), ("GC_Q", "1/2"), ("GC_H", "1/2")] {
        doc["couplings"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name": name, "expression": expression, "orders": [], "value": null}));
    }
    let model = Model::from_json(&doc.to_string()).unwrap();
    // SETUP: the loaded GC_X is the one symbol `ForeignScalar` of the namespace `vakint`
    let gc_x = model.couplings().iter().find(|c| c.name == "GC_X").expect("SETUP: the coupling GC_X is loaded");
    let mut symbols = Vec::new();
    gc_x.expression.visitor(&mut |view| {
        if let AtomView::Var(v) = view {
            symbols.push((v.get_symbol().get_namespace().to_owned(), v.get_symbol().get_stripped_name().to_owned()));
        }
        true
    });
    assert_eq!(
        symbols,
        vec![("vakint".to_owned(), "ForeignScalar".to_owned())],
        "SETUP: the reader keeps GC_X in the namespace vakint"
    );
    let settings = bmhv_settings();
    let sum = |records: &[Value]| -> Result<(), String> {
        let refs: Vec<&Value> = records.iter().collect();
        group_sum(&refs, Some(1), &settings, &model).map(|_| ()).map_err(|e| format!("{e:#}"))
    };
    let refused = |e: &str, id: &str, other: &str| {
        e.contains(&format!(
            "no group record: graph '{id}': the graph's own key (0, 1) before any sum: the carrier GC_X: "
        )) && e.contains("a foreign constant in a stored or translated value (refused)")
            && !e.contains(&format!("graph '{other}'"))
    };
    let x = record_with_loops("x", 1, &[(0, 1, "UFO::gp^2+UFO::GC_X")]);
    let y = record_with_loops("y", 1, &[(0, 1, "UFO::gp^2-UFO::GC_X")]);
    // (x, y): x is checked first and refused, the sum stops there
    let e = sum(&[x.clone(), y.clone()]).unwrap_err();
    assert!(refused(&e, "x", "y"), "the order (x, y), x expected: {e}");
    // (y, x): y is checked first and refused
    let e = sum(&[y, x]).unwrap_err();
    assert!(refused(&e, "y", "x"), "the order (y, x), y expected: {e}");
    // the control: the exact pair
    sum(&[record_with_loops("q", 1, &[(0, 1, "UFO::gp^2-UFO::GC_Q")]), record_with_loops("h", 1, &[(0, 1, "UFO::gp^2+UFO::GC_H")])])
        .expect("the exact pair is summed");
}
