//! Every coordinate of a decision typed, none folded into another. `Identity` states the eta power `r` and the gauge
//! component tuple as members of their own (record schema `/5`, the only schema read), and the boundary
//! `model_values_ng` derives its obligations from a synthetic axes table (made-up factor names `GA`, `GB`; no model is
//! named): one honest record per obligation passes `verify`, and every planted defect is refused by its exact name,
//! naming the identity concerned.

use feynkit_renorm::certificate::{
    self, Boundary, Certificate, Disposition, Evidence, Identity, Operand, Verdict,
};
use serde_json::json;

/// A record of `identity`: exact evidence, its operand the exact zero form (the JSON form only is read here).
fn exact_record(identity: Identity) -> Certificate {
    Certificate {
        schema: certificate::CERTIFICATE_SCHEMA.to_owned(),
        identity,
        proposition: "a proposition".to_owned(),
        disposition: Disposition::Admitted,
        verdict: Verdict::Holds,
        operand: Some(Operand::of_text(certificate::EXACT_ZERO_TEXT, &[])),
        producer_fields: Some(vec![]),
        evidence: Evidence::Exact {
            witness: "w".to_owned(),
        },
    }
}

/// An identity with every coordinate set, the two included.
fn full_identity() -> Identity {
    Identity {
        key: "op_a".to_owned(),
        power: Some(-1),
        word: Some("1".to_owned()),
        multiplicity: 1,
        eta_power: 2,
        components: vec![1, 0],
        ..Identity::new(
            Boundary::OrderCheck,
            "scope-t3",
            "test",
            "value",
            &["x1".to_owned(), "x2".to_owned()],
        )
    }
}

/// JSON: a record round-trips with both members, which every boundary writes (`0` and `[]` where they do not
/// apply); a record without `"eta_power"` or `"components"`, or with an ill-typed one, is a read error naming it; a
/// record of schema `/3` or of schema `/4`, or of `/2`, is refused by its schema even when it states both members
/// (nothing is defaulted).
#[test]
fn a_record_states_eta_power_and_components_and_only_schema_5_is_read() {
    let c = exact_record(full_identity());
    let v = c.to_json();
    assert_eq!(v["schema"], json!("gamma5-zero-cert/5"));
    assert_eq!(v["identity"]["eta_power"], json!(2));
    assert_eq!(v["identity"]["components"], json!([1, 0]));
    assert_eq!(v["identity"]["multiplicity"], json!(1));
    assert_eq!(Certificate::from_json(&v).unwrap(), c);
    // written for every boundary: not applicable is 0 and []
    let plain = exact_record(Identity::new(
        Boundary::Prune,
        "scope-t3",
        "construction",
        "prune",
        &[],
    ))
    .to_json();
    assert_eq!(plain["identity"]["eta_power"], json!(0));
    assert_eq!(plain["identity"]["components"], json!([]));
    // a missing member is a read error naming it (no default)
    for m in ["eta_power", "components"] {
        let mut w = v.clone();
        w["identity"].as_object_mut().unwrap().remove(m);
        let e = Certificate::from_json(&w).map(|_| ()).unwrap_err();
        assert!(e.contains(m), "{m}: {e}");
    }
    // an ill-typed member is a read error naming it
    for (m, bad) in [
        ("eta_power", json!(-1)),
        ("eta_power", json!("2")),
        ("eta_power", json!(null)),
        ("eta_power", json!(u64::from(u32::MAX) + 1)),
        ("components", json!(null)),
        ("components", json!("1,0")),
        ("components", json!([-1])),
        ("components", json!([1.5])),
        ("components", json!([u64::from(u32::MAX) + 1])),
    ] {
        let mut w = v.clone();
        w["identity"][m] = bad.clone();
        let e = Certificate::from_json(&w).map(|_| ()).unwrap_err();
        assert!(e.contains(m), "{m} = {bad}: {e}");
    }
    // the earlier schemas are refused, the record stating both members or not
    for schema in [
        certificate::CERTIFICATE_SCHEMA_R8,
        certificate::CERTIFICATE_SCHEMA_R7,
        certificate::CERTIFICATE_SCHEMA_R6,
    ] {
        let mut w = v.clone();
        w["schema"] = json!(schema);
        let e = Certificate::from_json(&w).map(|_| ()).unwrap_err();
        assert!(e.contains("schema"), "{schema}: {e}");
        for m in ["eta_power", "components"] {
            w["identity"].as_object_mut().unwrap().remove(m);
        }
        let e = Certificate::from_json(&w).map(|_| ()).unwrap_err();
        assert!(e.contains("schema"), "{schema}: {e}");
    }
}

/// The two coordinates take part in the identity (`Eq`, `Ord`, `Hash` derived over every field): two identities that
/// differ only by the eta power, or only by the component tuple, are two decisions; `Identity::new` sets `0` and `[]`.
#[test]
fn eta_power_and_components_are_coordinates_of_the_identity() {
    let a = full_identity();
    let fresh = Identity::new(Boundary::OrderCheck, "s", "t", "c", &[]);
    assert_eq!((fresh.eta_power, fresh.components.len()), (0, 0));
    let mut b = a.clone();
    b.eta_power = 0;
    assert_ne!(a, b, "the eta power is a coordinate");
    let mut c = a.clone();
    c.components = vec![0, 1];
    assert_ne!(a, c, "the component tuple is a coordinate");
    assert_eq!(
        (&a.key, &a.word, &a.scope),
        (&c.key, &c.word, &c.scope),
        "folded into neither key, word nor scope"
    );
    // Ord follows declaration order: the multiplicity first, then the eta power, then the tuple
    let mut d = a.clone();
    d.multiplicity = 0;
    d.eta_power = 9;
    assert!(d < a);
    let mut e = a.clone();
    e.components = vec![0, 9];
    assert!(e < a);
}

// ------------------------------------------------------------------------------ the boundary model_values_ng (commit 2)

use feynkit_renorm::certificate::{
    AxesTable, FieldOutcome, GateRefusal, GaugeAxis, NgGroup, RefusalName, ng_nonzero_obligations,
    ng_operand_text, ng_scope, ng_value_obligations,
};

/// The run model's and the lower input's digests (made up: the boundary binds whatever digests the consumer states).
const MODEL: &str = "1111111111111111111111111111111111111111111111111111111111111111";
const LOWER: &str = "2222222222222222222222222222222222222222222222222222222222222222";
/// The stage: the order of the LOWER input.
const STAGE: &str = "M13-ng order 1";
const VALUE: &str = "the printed rules equal the expected vertex at this gauge component tuple";
const NONZERO: &str = "the expected vertex of the coverage group is zero";

fn class(fields: &[&str]) -> Vec<String> {
    fields.iter().map(|f| (*f).to_owned()).collect()
}

fn axis(leg: u32, group: &str, adjoint: bool, dimension: u32) -> GaugeAxis {
    GaugeAxis {
        leg,
        group: group.to_owned(),
        adjoint,
        dimension,
    }
}

/// The synthetic two-row table: row 1 (`op_a`) has `GA` fundamental of dimension 3 on leg 1 and `GB` adjoint of
/// dimension 2 on leg 2; row 2 (`op_b`) has no axes.
fn table() -> AxesTable {
    let mut t = AxesTable::default();
    t.rows.insert(
        ("op_a".to_owned(), class(&["x1", "x2"])),
        vec![axis(1, "GA", false, 3), axis(2, "GB", true, 2)],
    );
    t.rows
        .insert(("op_b".to_owned(), class(&["x3", "x3"])), vec![]);
    t
}

fn group(operator: &str, cls: &[&str], k: u32, r: u32, e: i64) -> NgGroup {
    NgGroup {
        operator: operator.to_owned(),
        class: class(cls),
        word: "1".to_owned(),
        multiplicity: k,
        eta_power: r,
        eps_power: e,
    }
}

/// Two groups on row 1 (one with `k = 1`, `r = 1`), one on row 2, and the first given twice (merged).
fn groups() -> Vec<NgGroup> {
    vec![
        group("op_b", &["x3", "x3"], 0, 0, -1),
        group("op_a", &["x1", "x2"], 1, 1, -1),
        group("op_a", &["x1", "x2"], 0, 0, 0),
        group("op_a", &["x1", "x2"], 1, 1, -1),
    ]
}

fn window() -> Vec<u64> {
    certificate::engine_and_fit_window(0).unwrap()
}

struct Call {
    axes: String,
    scope: String,
    value: Vec<Identity>,
    nonzero: Vec<Identity>,
}

fn call_of(t: &AxesTable) -> Call {
    let axes = t.sha256();
    let scope = ng_scope(MODEL, LOWER, &axes);
    let value = ng_value_obligations(&scope, STAGE, &groups(), t).unwrap();
    let nonzero = ng_nonzero_obligations(&scope, STAGE, &groups());
    Call {
        axes,
        scope,
        value,
        nonzero,
    }
}

/// What a decision records: the four fields' outcomes (or the one-field non-zero witness), its verdict and its
/// disposition.
#[derive(Clone)]
struct Says {
    zero: Vec<bool>,
    verdict: Verdict,
    disposition: Disposition,
}

fn holds_value() -> Says {
    Says {
        zero: vec![true; 4],
        verdict: Verdict::Holds,
        disposition: Disposition::Admitted,
    }
}

/// The records of `ids`, each made by `certify_family` exactly as a consumer of `decide_in_fields` makes them, inside
/// one bound scope (the producers' fields of the call), with its operand of `ng_operand_text` under `axes`.
fn records(ids: &[(Identity, Says)], axes: &str) -> Vec<Certificate> {
    let _g = certificate::ScopeGuard::hold_bound(&window());
    for (id, says) in ids {
        let text = ng_operand_text(id, MODEL, LOWER, axes);
        let proposition = if id.check == "expected_nonzero" {
            NONZERO
        } else {
            VALUE
        };
        certificate::certify_family(
            id.clone(),
            proposition,
            says.disposition,
            says.verdict.clone(),
            Some(Operand::of_text(
                &text,
                &[MODEL.to_owned(), LOWER.to_owned(), axes.to_owned()],
            )),
            &says.zero,
            &[4, 6],
            "made-up samples",
        );
    }
    certificate::take()
}

fn honest_value(c: &Call) -> Vec<Certificate> {
    let ids: Vec<(Identity, Says)> = c.value.iter().map(|i| (i.clone(), holds_value())).collect();
    records(&ids, &c.axes)
}

/// The coverage records: the first group zero (`Holds`, discarded), the second non-zero (`Fails`, kept, the faithful
/// one-field witness).
fn honest_nonzero(c: &Call) -> Vec<Certificate> {
    let ids: Vec<(Identity, Says)> = c
        .nonzero
        .iter()
        .enumerate()
        .map(|(n, i)| {
            let says = if n == 0 {
                Says {
                    zero: vec![true; 4],
                    verdict: Verdict::Holds,
                    disposition: Disposition::Discarded,
                }
            } else {
                Says {
                    zero: vec![false],
                    verdict: Verdict::Fails,
                    disposition: Disposition::Kept,
                }
            };
            (i.clone(), says)
        })
        .collect();
    records(&ids, &c.axes)
}

/// The consumer's verification of the value records: `verify` with `must_hold`, the replay recomputing the operand
/// from the consumer's OWN obligation and its bound digests.
fn verify_value(c: &Call, certs: &[Certificate]) -> Result<certificate::GateReport, GateRefusal> {
    let axes = c.axes.clone();
    let replay = move |r: &Certificate| -> Option<String> {
        Some(certificate::sha256_hex(
            ng_operand_text(&r.identity, MODEL, LOWER, &axes).as_bytes(),
        ))
    };
    certificate::verify(&c.value, &[], certs, &window(), &replay, true)
}

fn verify_nonzero(c: &Call, certs: &[Certificate]) -> Result<certificate::GateReport, GateRefusal> {
    let axes = c.axes.clone();
    let replay = move |r: &Certificate| -> Option<String> {
        Some(certificate::sha256_hex(
            ng_operand_text(&r.identity, MODEL, LOWER, &axes).as_bytes(),
        ))
    };
    certificate::verify(&c.nonzero, &[], certs, &window(), &replay, false)
}

/// The refusal's name and the identity it names.
fn refused(r: Result<certificate::GateReport, GateRefusal>) -> (RefusalName, Identity) {
    let e = r.expect_err("refused");
    (
        e.name,
        *e.identity
            .unwrap_or_else(|| panic!("{}: names no identity", e.detail)),
    )
}

/// The boundary's name, kind and family: `model_values_ng`, a check boundary, the four fields of `decision_fields()`
/// (roles `standard` and `independent`), NOT the companion family of `model_values`.
#[test]
fn model_values_ng_is_the_nineteenth_boundary_with_the_decision_fields() {
    let b = Boundary::ModelValuesNg;
    assert_eq!(b.name(), "model_values_ng");
    assert_eq!(Boundary::from_name("model_values_ng"), Some(b));
    assert_eq!(b.kind(), certificate::BoundaryKind::Check);
    let f = certificate::family(b);
    assert_eq!(f.len(), feynkit_renorm::exact::decision_fields().len());
    assert!(
        f.iter()
            .all(|x| x.role == "standard" || x.role == "independent")
    );
    assert_ne!(f, certificate::family(Boundary::ModelValues));
    // appended LAST: every earlier boundary keeps its name
    assert_eq!(
        Boundary::from_name("flavour_covariance"),
        Some(Boundary::FlavourCovariance)
    );
    assert!(Boundary::FlavourCovariance < b);
}

/// An honest record: row 1 gives 6 obligations per group, in mixed radix with the LAST axis fastest (the order
/// asserted); row 2 gives exactly 1 with `components = []`; duplicate groups are merged; one coverage obligation per
/// (operator, class, word, multiplicity). One honest record per obligation, made through `certify_family`, passes
/// both verify calls (the value list with `must_hold`, the coverage list without).
#[test]
fn honest_records_pass_both_verify_calls_in_mixed_radix_last_axis_fastest() {
    let c = call_of(&table());
    assert_eq!(
        c.value.len(),
        6 + 6 + 1,
        "two groups of row 1, one of row 2"
    );
    let of = |k: u32, r: u32, e: i64| -> Vec<Vec<u32>> {
        c.value
            .iter()
            .filter(|i| {
                i.key == "op_a" && i.multiplicity == k && i.eta_power == r && i.power == Some(e)
            })
            .map(|i| i.components.clone())
            .collect()
    };
    let radix = vec![
        vec![0, 0],
        vec![0, 1],
        vec![1, 0],
        vec![1, 1],
        vec![2, 0],
        vec![2, 1],
    ];
    assert_eq!(of(0, 0, 0), radix);
    assert_eq!(of(1, 1, -1), radix);
    let row2: Vec<&Identity> = c.value.iter().filter(|i| i.key == "op_b").collect();
    assert_eq!(row2.len(), 1);
    assert!(row2[0].components.is_empty());
    for i in &c.value {
        assert_eq!(
            (
                i.boundary,
                i.check.as_str(),
                i.stage.as_str(),
                i.scope.as_str()
            ),
            (Boundary::ModelValuesNg, "value", STAGE, c.scope.as_str())
        );
        assert_eq!((i.word.as_deref(), i.occurrence), (Some("1"), 0));
    }
    assert_eq!(c.nonzero.len(), 3, "(op_a, k 0), (op_a, k 1), (op_b, k 0)");
    for i in &c.nonzero {
        assert_eq!(
            (i.check.as_str(), i.power, i.eta_power, i.components.len()),
            ("expected_nonzero", None, 0, 0)
        );
    }
    let report = verify_value(&c, &honest_value(&c)).unwrap();
    assert_eq!((report.obligations, report.holds), (13, 13));
    let report = verify_nonzero(&c, &honest_nonzero(&c)).unwrap();
    assert_eq!((report.obligations, report.holds, report.fails), (3, 1, 2));
}

/// The table's digests: `text()` is pinned byte for byte (with its row digests and the table digest); a change of any
/// ONE axis member (leg, group, adjoint, dimension) changes the row's digest and the table's; the rows come out sorted
/// by (operator, class) whatever the insertion order.
#[test]
fn the_axes_table_text_is_pinned_and_every_axis_member_moves_its_digests() {
    let t = table();
    let text = r#"{"schema":"gamma5-ng-axes/1","rows":[{"operator":"op_a","class":["x1","x2"],"axes":[{"leg":1,"group":"GA","adjoint":false,"dimension":3},{"leg":2,"group":"GB","adjoint":true,"dimension":2}],"sha256":"f4548fb02377fff7f59e42171d551329f5adbe008ac9f8be398f41c769ad6df2"},{"operator":"op_b","class":["x3","x3"],"axes":[],"sha256":"8863950e75a4f8bd68b6ef7571c087db9e10b3705e5dcf3443bc8c1a4365f0f1"}]}"#;
    assert_eq!(t.text(), text);
    assert_eq!(
        t.sha256(),
        "e27a75db5ce68e2786bb3ae66ccd8674381cab1d10518d78c929b274f3fd545b"
    );
    let row = t.row_sha256("op_a", &class(&["x1", "x2"])).unwrap();
    assert_eq!(
        row,
        "f4548fb02377fff7f59e42171d551329f5adbe008ac9f8be398f41c769ad6df2"
    );
    let key = ("op_a".to_owned(), class(&["x1", "x2"]));
    type Edit = (&'static str, fn(&mut GaugeAxis));
    let edits: [Edit; 4] = [
        ("leg", |a| a.leg = 3),
        ("group", |a| a.group = "GC".to_owned()),
        ("adjoint", |a| a.adjoint = !a.adjoint),
        ("dimension", |a| a.dimension = 4),
    ];
    for (member, edit) in edits {
        for i in 0..2 {
            let mut u = table();
            edit(&mut u.rows.get_mut(&key).unwrap()[i]);
            assert_ne!(
                u.row_sha256("op_a", &key.1).unwrap(),
                row,
                "axis {i}'s {member}: the row digest"
            );
            assert_ne!(
                u.sha256(),
                t.sha256(),
                "axis {i}'s {member}: the table digest"
            );
            assert_eq!(
                u.row_sha256("op_b", &class(&["x3", "x3"])),
                t.row_sha256("op_b", &class(&["x3", "x3"])),
                "another row's digest does not move"
            );
        }
    }
    // the rows sorted whatever the insertion order
    let mut r = AxesTable::default();
    r.rows
        .insert(("op_b".to_owned(), class(&["x3", "x3"])), vec![]);
    r.rows.insert(
        ("op_a".to_owned(), class(&["x1", "x2"])),
        vec![axis(1, "GA", false, 3), axis(2, "GB", true, 2)],
    );
    assert_eq!(r.text(), text);
    assert!(t.row_sha256("op_c", &[]).is_none());
}

/// `AxesTable::write` opens its path `create_new`: a second write to the same path is refused, naming the path,
/// and the first file's bytes and sha256 are unchanged; the first write returns the sha256 of the bytes on disk.
#[test]
fn c8_the_axes_table_is_written_once_and_never_overwritten() {
    let dir = std::env::temp_dir().join(format!("r9_axes_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("axes.json");
    let t = table();
    let sha = t.write(&path).unwrap();
    assert_eq!(sha, t.sha256());
    let before = std::fs::read(&path).unwrap();
    assert_eq!(before, t.text().as_bytes());
    let mut other = table();
    other.rows.clear();
    let e = other.write(&path).unwrap_err();
    assert!(e.contains(&path.display().to_string()), "{e}");
    assert!(e.contains("refused"), "{e}");
    let after = std::fs::read(&path).unwrap();
    assert_eq!(after, before, "the first file's bytes are unchanged");
    assert_eq!(certificate::sha256_hex(&after), sha);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The honest value records with the record of the row-1 obligation `at` REPLACED by a record of `planted`.
fn with_planted(c: &Call, at: usize, planted: Identity) -> (Vec<Certificate>, Identity) {
    let mut ids: Vec<(Identity, Says)> =
        c.value.iter().map(|i| (i.clone(), holds_value())).collect();
    ids[at].0 = planted.clone();
    (records(&ids, &c.axes), planted)
}

/// The index of a row-1 obligation of the group `(k 1, r 1, e -1)` with the tuple `t`.
fn at_tuple(c: &Call, t: &[u32]) -> usize {
    c.value
        .iter()
        .position(|i| i.key == "op_a" && i.multiplicity == 1 && i.components == t)
        .unwrap()
}

/// PLANTS: every folded or substituted coordinate is `SubstitutedEvidence` naming the record; an omitted tuple is
/// `UnaccountedDecision` naming its `components`; records of another axes table are `SubstitutedEvidence`.
#[test]
fn a_folded_or_substituted_coordinate_is_refused_by_name() {
    let c = call_of(&table());
    let at = at_tuple(&c, &[2, 1]);
    let base = c.value[at].clone();
    let mut fails = Vec::new();
    let mut check = |what: &str, got: (RefusalName, Identity), want: (RefusalName, &Identity)| {
        println!("PLANT\t{what}\t{}", got.0);
        if (got.0, &got.1) != want {
            fails.push(format!("{what}: {:?} naming {:?}", got.0, got.1));
        }
    };
    // the WRONG AXIS COUNT (length 1 on row 1)
    let (certs, p) = with_planted(
        &c,
        at,
        Identity {
            components: vec![2],
            ..base.clone()
        },
    );
    check(
        "axis count",
        refused(verify_value(&c, &certs)),
        (RefusalName::SubstitutedEvidence, &p),
    );
    // a COMPONENT OUT OF RANGE
    let (certs, p) = with_planted(
        &c,
        at,
        Identity {
            components: vec![3, 0],
            ..base.clone()
        },
    );
    check(
        "out of range",
        refused(verify_value(&c, &certs)),
        (RefusalName::SubstitutedEvidence, &p),
    );
    // the tuple FOLDED INTO key
    let (certs, p) = with_planted(
        &c,
        at,
        Identity {
            key: "op_a|2,1".to_owned(),
            components: vec![],
            ..base.clone()
        },
    );
    check(
        "tuple in key",
        refused(verify_value(&c, &certs)),
        (RefusalName::SubstitutedEvidence, &p),
    );
    // r FOLDED INTO key
    let (certs, p) = with_planted(
        &c,
        at,
        Identity {
            key: "op_a|r1".to_owned(),
            eta_power: 0,
            ..base.clone()
        },
    );
    check(
        "r in key",
        refused(verify_value(&c, &certs)),
        (RefusalName::SubstitutedEvidence, &p),
    );
    // N_g^k FOLDED INTO word
    let (certs, p) = with_planted(
        &c,
        at,
        Identity {
            word: Some("N_g^1*1".to_owned()),
            multiplicity: 0,
            ..base.clone()
        },
    );
    check(
        "k in word",
        refused(verify_value(&c, &certs)),
        (RefusalName::SubstitutedEvidence, &p),
    );
    // one tuple's record OMITTED
    let omitted = c.value[at_tuple(&c, &[1, 0])].clone();
    let ids: Vec<(Identity, Says)> = c
        .value
        .iter()
        .filter(|i| **i != omitted)
        .map(|i| (i.clone(), holds_value()))
        .collect();
    let got = refused(verify_value(&c, &records(&ids, &c.axes)));
    check(
        "omitted",
        got.clone(),
        (RefusalName::UnaccountedDecision, &omitted),
    );
    assert_eq!(got.1.components, vec![1, 0], "names its components");
    // records made under ANOTHER axes table (GB's leg moved: the same tuples, another table digest, another scope)
    let mut t2 = table();
    t2.rows
        .get_mut(&("op_a".to_owned(), class(&["x1", "x2"])))
        .unwrap()[1]
        .leg = 1;
    let c2 = call_of(&t2);
    assert_ne!(c2.scope, c.scope);
    let other = honest_value(&c2);
    let got = refused(verify_value(&c, &other));
    check(
        "another table",
        got.clone(),
        (RefusalName::SubstitutedEvidence, &other[0].identity),
    );
    // the expected_nonzero record verified with the VALUE list
    let mut certs = honest_value(&c);
    let nz = honest_nonzero(&c);
    certs.push(nz[0].clone());
    check(
        "nonzero with values",
        refused(verify_value(&c, &certs)),
        (RefusalName::SubstitutedEvidence, &nz[0].identity),
    );
    assert!(fails.is_empty(), "{fails:#?}");
}

/// PLANTS: a record evaluated in the companion family is `FieldFamily`; evaluations `[true, true, false, false]`
/// (recorded `Refused`, as `fields_verdict` gives) are `FieldsDisagree`; a failing value tuple is `CheckFails`.
#[test]
fn the_family_a_disagreement_and_a_failing_tuple_are_refused_by_name() {
    let c = call_of(&table());
    let at = at_tuple(&c, &[0, 1]);
    let o = c.value[at].clone();
    let mut fails = Vec::new();
    let mut check = |what: &str, got: (RefusalName, Identity), want: RefusalName| {
        println!("PLANT\t{what}\t{}", got.0);
        if (got.0, &got.1) != (want, &o) {
            fails.push(format!("{what}: {:?} naming {:?}", got.0, got.1));
        }
    };
    // a model_values_ng record evaluated in the COMPANION family
    let mut certs = honest_value(&c);
    let r = certs.iter_mut().find(|r| r.identity == o).unwrap();
    r.evidence = Evidence::Modular {
        fields: certificate::family(Boundary::ModelValues)
            .into_iter()
            .map(|f| FieldOutcome {
                name: f.name,
                role: f.role,
                prime: f.prime,
                zero: true,
            })
            .collect(),
        dims: vec![4, 6],
        samples: "made-up samples".to_owned(),
    };
    check(
        "companion family",
        refused(verify_value(&c, &certs)),
        RefusalName::FieldFamily,
    );
    // evaluations [true, true, false, false]: the verdict fields_verdict gives
    let zero = vec![true, true, false, false];
    let refusal = feynkit_renorm::exact::fields_verdict(&zero).unwrap_err();
    let mut ids: Vec<(Identity, Says)> =
        c.value.iter().map(|i| (i.clone(), holds_value())).collect();
    ids[at].1 = Says {
        zero,
        verdict: Verdict::Refused {
            name: RefusalName::from(&refusal),
            detail: refusal.to_string(),
        },
        disposition: Disposition::Published,
    };
    check(
        "fields disagree",
        refused(verify_value(&c, &records(&ids, &c.axes))),
        RefusalName::FieldsDisagree,
    );
    // a FAILING value tuple (the faithful non-zero witness), must_hold
    let mut ids: Vec<(Identity, Says)> =
        c.value.iter().map(|i| (i.clone(), holds_value())).collect();
    ids[at].1 = Says {
        zero: vec![false],
        verdict: Verdict::Fails,
        disposition: Disposition::Published,
    };
    check(
        "failing tuple",
        refused(verify_value(&c, &records(&ids, &c.axes))),
        RefusalName::CheckFails,
    );
    assert!(fails.is_empty(), "{fails:#?}");
}

/// PLANTS (the builder): a group without a row, an axis of dimension 0 and a product that overflows `u32` are each
/// `UnaccountedDecision`, naming the group.
#[test]
fn the_builder_refuses_what_it_cannot_derive() {
    let t = table();
    let scope = ng_scope(MODEL, LOWER, &t.sha256());
    let mut fails = Vec::new();
    let mut check = |what: &str, groups: Vec<NgGroup>, t: &AxesTable, op: &str| {
        let e = ng_value_obligations(&scope, STAGE, &groups, t).expect_err(what);
        println!("PLANT\t{what}\t{}", e.name);
        let named = e.identity.as_deref().map(|i| i.key.as_str());
        if e.name != RefusalName::UnaccountedDecision || named != Some(op) || !e.detail.contains(op)
        {
            fails.push(format!("{what}: {} {named:?} {}", e.name, e.detail));
        }
    };
    let mut gs = groups();
    gs.push(group("op_c", &["x1", "x1"], 0, 0, 0));
    check("no row", gs, &t, "op_c");
    let mut zero = table();
    zero.rows
        .get_mut(&("op_a".to_owned(), class(&["x1", "x2"])))
        .unwrap()[0]
        .dimension = 0;
    check("dimension 0", groups(), &zero, "op_a");
    let mut big = table();
    big.rows.insert(
        ("op_b".to_owned(), class(&["x3", "x3"])),
        vec![axis(1, "GA", true, 65_536), axis(2, "GA", true, 65_536)],
    );
    check("overflow", groups(), &big, "op_b");
    assert!(fails.is_empty(), "{fails:#?}");
}

/// One plant's outcome as one line of the plant table.
fn certificate_line(r: &Result<Certificate, String>) -> String {
    match r {
        Ok(c) => format!(
            "admitted (power {:?}, word {:?}, operand {})",
            c.identity.power,
            c.identity.word,
            if c.operand.is_some() {
                "present"
            } else {
                "absent"
            }
        ),
        Err(e) => format!("refused: {e:.200}"),
    }
}

/// `deleted` (the member removed) is refused by the member's name; `null` (the member an explicit `null`) reads as
/// the declared absence. Both outcomes are printed before any assertion (the without-fix run prints them).
fn absence_plant(
    what: &str,
    member: &str,
    deleted: &serde_json::Value,
    null: &serde_json::Value,
    absent: impl Fn(&Certificate) -> bool,
) {
    let d = Certificate::from_json(deleted);
    let n = Certificate::from_json(null);
    println!("PLANT\t{what}\t{member} deleted\t{}", certificate_line(&d));
    println!("PLANT\t{what}\t{member}: null\t{}", certificate_line(&n));
    let e = match d {
        Ok(_) => panic!("{what}: the record without {member} was admitted"),
        Err(e) => e,
    };
    assert!(e.starts_with(&format!("{member}: missing")), "{what}: {e}");
    let c =
        n.unwrap_or_else(|e| panic!("{what}: {member}: null (the declared absence) refused: {e}"));
    assert!(absent(&c), "{what}: {member}: null not read as the absence");
}

/// The identity's `power` deleted is refused by name; `power: null` is the declared absence.
#[test]
fn a_deleted_power_is_refused_an_explicit_null_is_the_absence() {
    let v = exact_record(full_identity()).to_json();
    let mut deleted = v.clone();
    deleted["identity"].as_object_mut().unwrap().remove("power");
    let mut null = v;
    null["identity"]["power"] = serde_json::Value::Null;
    absence_plant("S3a", "power", &deleted, &null, |c| {
        c.identity.power.is_none()
    });
}

/// The identity's `word` deleted is refused by name; `word: null` is the declared absence.
#[test]
fn a_deleted_word_is_refused_an_explicit_null_is_the_absence() {
    let v = exact_record(full_identity()).to_json();
    let mut deleted = v.clone();
    deleted["identity"].as_object_mut().unwrap().remove("word");
    let mut null = v;
    null["identity"]["word"] = serde_json::Value::Null;
    absence_plant("S3b", "word", &deleted, &null, |c| {
        c.identity.word.is_none()
    });
}

/// The record's `operand` deleted is refused by name; `operand: null` is the declared absence.
#[test]
fn a_deleted_operand_is_refused_an_explicit_null_is_the_absence() {
    let v = exact_record(full_identity()).to_json();
    let mut deleted = v.clone();
    deleted.as_object_mut().unwrap().remove("operand");
    let mut null = v;
    null["operand"] = serde_json::Value::Null;
    absence_plant("S3c", "operand", &deleted, &null, |c| c.operand.is_none());
}

/// The record's `producer_fields` deleted is refused by name (it read as None); an explicit `null` is the declared
/// absence. And an UNKNOWN member is refused by name in each object of the record: the record (`atk9`), the identity
/// (`r = 3`, the plant), the verdict, the evidence, an operand and a modular evidence field. The control: the record as
/// written reads. Every outcome printed first.
#[test]
fn a_missing_producer_fields_and_an_unknown_member_are_refused_by_name() {
    let v = exact_record(full_identity()).to_json();
    assert!(Certificate::from_json(&v).is_ok(), "the control");
    let mut deleted = v.clone();
    deleted.as_object_mut().unwrap().remove("producer_fields");
    let mut null = v.clone();
    null["producer_fields"] = serde_json::Value::Null;
    absence_plant("a certificate", "producer_fields", &deleted, &null, |c| {
        c.producer_fields.is_none()
    });
    let with = |f: &dyn Fn(&mut serde_json::Value)| {
        let mut x = v.clone();
        f(&mut x);
        x
    };
    let plants = [
        ("record.atk9", with(&|x| x["atk9"] = serde_json::json!(1))),
        (
            "identity.r",
            with(&|x| x["identity"]["r"] = serde_json::json!(3)),
        ),
        (
            "verdict.note",
            with(&|x| x["verdict"]["note"] = serde_json::json!("x")),
        ),
        (
            "evidence.extra",
            with(&|x| x["evidence"]["extra"] = serde_json::json!(0)),
        ),
        (
            "operand.size",
            with(&|x| x["operand"] = serde_json::json!({"sha256": "00", "inputs": [], "size": 1})),
        ),
        (
            "evidence.fields[].x",
            with(&|x| {
                x["evidence"] = serde_json::json!({"kind": "modular", "dims": [1], "samples": "s",
                    "fields": [{"name": "a", "role": "r", "prime": 7, "zero": true, "x": 1}]})
            }),
        ),
    ];
    let mut missed = Vec::new();
    for (path, rec) in &plants {
        let r = Certificate::from_json(rec);
        println!(
            "PLANT\tunknown member {path}\tCertificate::from_json\t{}",
            certificate_line(&r)
        );
        match r {
            Err(e) if e.starts_with(&format!("UnknownMember: {path}")) => {}
            other => missed.push(format!("{path}: {}", certificate_line(&other))),
        }
    }
    assert!(missed.is_empty(), "{missed:#?}");
}
