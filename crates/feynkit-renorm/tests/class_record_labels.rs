//! The port's reader of class records. The leg labels bound per (class leg, slot) and per factor (the old
//! `Labels::leg` took the first label of a kind whatever its factor), the basis translation, the admission.
//! Every test has its PLANTED control, named `planted_*` in the test.

use std::collections::BTreeMap;

use feynkit_renorm::fields::Space;
use feynkit_renorm::forest_keys::class_records::{admit_record, basis_atom, slot_label};
use feynkit_renorm::forest_keys::{ForestCouplings, ForestLegs, to_package};
use feynkit_renorm::functional::{
    LabelKind, Leg, heads, label, label_factor, label_kind, standard_legs,
};
use feynkit_renorm::index_model::Qi;
use feynkit_renorm::networks::formats::{
    BasisElement, BasisFactor, BasisTerm, ClassLeg, LabelRef, SlotInfo,
};
use feynkit_renorm::spec::Model;
use serde_json::json;
use symbolica::atom::{Atom, AtomCore};

fn slot(space: &str, group: &str, rep: &str) -> SlotInfo {
    SlotInfo {
        space: space.into(),
        group: Some(group.into()),
        rep: Some(rep.into()),
    }
}

fn class_leg(k: u32, particle: &str, slots: Vec<SlotInfo>) -> ClassLeg {
    ClassLeg {
        leg: k,
        particle: particle.into(),
        state: "incoming".into(),
        external_index: k - 1,
        slots,
        graph: None,
        record: None,
    }
}

/// `W gh_W Q Qbar` with the slots of the multiplet model (each leg's SU(2) slot first, colour second).
fn w_ghw_q_qbar() -> (Vec<Leg>, Vec<ClassLeg>, BTreeMap<String, usize>) {
    let model = Model::builtin("sm_one_family").unwrap();
    let legs = standard_legs(model.fields(), &["W", "gh_W", "Q", "Qbar"]).unwrap();
    let cl = vec![
        class_leg(1, "W", vec![slot("W.A", "W", "A")]),
        class_leg(2, "gh_W", vec![slot("W.A", "W", "A")]),
        class_leg(3, "Q", vec![slot("W.F", "W", "F"), slot("G.F", "G", "F")]),
        class_leg(
            4,
            "Qbar",
            vec![slot("W.Fbar", "W", "Fbar"), slot("G.Fbar", "G", "Fbar")],
        ),
    ];
    let declared = BTreeMap::from([("W".to_owned(), 2), ("G".to_owned(), 3)]);
    (legs, cl, declared)
}

#[test]
fn each_slot_binds_to_the_label_of_its_own_factor_and_planted_the_first_label_of_the_kind_is_the_wrong_factor()
 {
    let (legs, cl, declared) = w_ghw_q_qbar();
    for (leg, s, group) in [
        (3, 0, "W"),
        (3, 1, "G"),
        (4, 0, "W"),
        (4, 1, "G"),
        (1, 0, "W"),
    ] {
        let (a, _) = slot_label(&legs, &cl, &declared, leg, s).unwrap();
        assert_eq!(
            label_factor(a.as_view()).as_deref(),
            Some(group),
            "leg {leg} slot {s}"
        );
    }
    // PLANTED: the old notion of a leg label (the FIRST fundamental label of the leg, whatever its factor) on
    // the SU(2) slot of Q binds the colour label: it differs from the slot's own
    let first_fund = legs[2]
        .labels
        .iter()
        .find(|a| label_kind(a.as_view()) == Some(LabelKind::Fundamental))
        .unwrap()
        .clone();
    let (su2, _) = slot_label(&legs, &cl, &declared, 3, 0).unwrap();
    assert_ne!(
        first_fund, su2,
        "the factor-blind label is the wrong factor's"
    );
    assert_eq!(label_factor(first_fund.as_view()).as_deref(), Some("G"));
    // a slot of an undeclared group, a missing slot: refused by name
    assert!(
        slot_label(&legs, &cl, &BTreeMap::new(), 3, 0)
            .unwrap_err()
            .to_string()
            .contains("not a declared")
    );
    assert!(
        slot_label(&legs, &cl, &declared, 3, 7)
            .unwrap_err()
            .to_string()
            .contains("no slot")
    );
}

#[test]
fn the_basis_element_is_written_in_the_port_heads_on_the_slot_labels() {
    let (legs, cl, declared) = w_ghw_q_qbar();
    // B = T[W](o(1,0), o(4,0), o(3,0)) delta[G](o(4,1), o(3,1)) and a summed W adjoint between two T's
    let o = |leg, slot| LabelRef::Open { leg, slot };
    let e = BasisElement {
        j: 0,
        name: "B0".into(),
        per_group: vec![0, 0],
        expression: vec![BasisTerm {
            coef: Qi::parse("1/2").unwrap(),
            factors: vec![
                BasisFactor {
                    head: "T".into(),
                    group: "W".into(),
                    args: vec![o(1, 0), o(4, 0), o(3, 0)],
                },
                BasisFactor {
                    head: "delta".into(),
                    group: "G".into(),
                    args: vec![o(4, 1), o(3, 1)],
                },
            ],
        }],
        normalisation: Qi::parse("1").unwrap(),
    };
    let a = basis_atom(&e, &legs, &cl, &declared, "none").unwrap();
    let h = heads();
    let l = |leg, s| slot_label(&legs, &cl, &declared, leg, s).unwrap().0;
    let want = (Atom::num((1, 2))
        * h.t.call((&l(1, 0), &l(4, 0), &l(3, 0)))
        * h.delta.call((&l(4, 1), &l(3, 1))))
    .expand();
    assert_eq!(a, want);
    // a summed label between two factors of one group gets the adjoint space from the T positions
    let s2 = BasisElement {
        expression: vec![BasisTerm {
            coef: Qi::parse("1").unwrap(),
            factors: vec![
                BasisFactor {
                    head: "T".into(),
                    group: "W".into(),
                    args: vec![LabelRef::Sum(1), o(4, 0), o(3, 0)],
                },
                BasisFactor {
                    head: "delta".into(),
                    group: "W".into(),
                    args: vec![LabelRef::Sum(1), o(1, 0)],
                },
            ],
        }],
        ..e.clone()
    };
    assert!(basis_atom(&s2, &legs, &cl, &declared, "none").is_ok());
    // PLANTED: a head the port does not know, a summed label used once, a group not declared: refused
    let mut bad = e.clone();
    bad.expression[0].factors[0].head = "f".into();
    assert!(
        basis_atom(&bad, &legs, &cl, &declared, "none")
            .unwrap_err()
            .to_string()
            .contains("head f")
    );
    let mut bad = s2.clone();
    bad.expression[0].factors.pop();
    assert!(
        basis_atom(&bad, &legs, &cl, &declared, "none")
            .unwrap_err()
            .to_string()
            .contains("used 1 times")
    );
    let only_w = BTreeMap::from([("W".to_owned(), 2)]);
    assert!(
        basis_atom(&e, &legs, &cl, &only_w, "none")
            .unwrap_err()
            .to_string()
            .contains("not a declared group")
    );
}

#[test]
fn a_colour_slot_in_a_value_binds_to_the_native_factor_and_planted_a_leg_without_it_is_refused() {
    let fund = |f: &str, n: u64| {
        label(
            &Space::Fundamental {
                factor: f.into(),
                dim: 3,
            },
            n,
        )
    };
    // a leg whose FIRST fundamental label is SU(2)'s, its second colour's
    let legs = vec![
        Leg {
            field: "Q".into(),
            labels: vec![fund("W", 10_011), fund("G", 10_012)],
            momentum: 1,
        },
        Leg {
            field: "Qbar".into(),
            labels: vec![fund("W", 10_021), fund("G", 10_022)],
            momentum: 2,
        },
    ];
    let fl = ForestLegs {
        hedge_leg: BTreeMap::from([(0, 1), (1, 2)]),
        momentum: BTreeMap::new(),
        edge: BTreeMap::new(),
    };
    let value = Atom::parse(
        "g(cof(3,hedge(0,1)),dind(cof(3,hedge(1,1))))",
        "feynkit_renorm_forest",
        Default::default(),
    )
    .unwrap();
    let p = to_package(&value, &legs, &fl, &ForestCouplings::default(), ("G", 3)).unwrap();
    assert_eq!(
        p,
        heads().delta.call((&fund("G", 10_012), &fund("G", 10_022))),
        "the colour labels"
    );
    // PLANTED: legs that carry only an SU(2) fundamental: the colour slot is refused, never bound to it
    let su2_only: Vec<Leg> = legs
        .iter()
        .map(|l| Leg {
            labels: vec![l.labels[0].clone()],
            ..l.clone()
        })
        .collect();
    let e = to_package(
        &value,
        &su2_only,
        &fl,
        &ForestCouplings::default(),
        ("G", 3),
    )
    .unwrap_err();
    assert!(e.to_string().contains("native factor G"), "{e}");
}

#[test]
fn the_one_admission_function_refuses_each_record_by_its_name_and_its_file_is_pinned() {
    use feynkit_renorm::record_admission::stamp;
    let block_model = json!({"extensions": {"hepkit_renorm": {"index_model": {"format": "x"}}}});
    let fp = feynkit_renorm::index_model::model_fingerprint(&block_model).unwrap();
    let plain = json!({"particles": []});
    let rec = |st: Option<serde_json::Value>, keys: serde_json::Value| {
        let mut r = json!({"id": "g", "keys": keys});
        if let Some(s) = st {
            r["index_model"] = s;
        }
        r
    };
    let name = |r: &serde_json::Value, m: &serde_json::Value| admit_record(r, m).unwrap_err();
    // PLANTED records, each refused by its name
    assert!(name(&rec(Some(stamp(&fp, "raw")), json!({})), &block_model).starts_with("RawRecord"));
    assert!(name(&rec(None, json!({})), &block_model).starts_with("UnstampedRecordOfIndexModel"));
    assert!(
        name(
            &rec(Some(stamp(&"1".repeat(64), "contracted")), json!({})),
            &block_model
        )
        .starts_with("ForeignIndexModel")
    );
    assert!(
        name(&rec(Some(stamp(&fp, "raw")), json!({})), &plain)
            .starts_with("StampedRecordWithoutIndexModel")
    );
    assert!(
        name(
            &rec(Some(json!({"sha256": fp, "state": "other"})), json!({})),
            &block_model
        )
        .starts_with("MalformedStamp")
    );
    assert!(name(&rec(None, json!({"0,1": "UFO::lab(101,3)*x"})), &plain).starts_with("LabelHead"));
    // admitted: a contracted record of the model's own fingerprint; an unstamped record of a model without the block
    assert!(
        admit_record(
            &rec(Some(stamp(&fp, "contracted")), json!({})),
            &block_model
        )
        .is_ok()
    );
    assert!(admit_record(&rec(None, json!({"0,1": "x"})), &plain).is_ok());
    // the pinned file (`record_admission_pin.rs`): a later edit is seen here
    use sha2::{Digest, Sha256};
    let text = include_bytes!("../src/record_admission.rs");
    let sha: String = Sha256::digest(text)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    assert_eq!(
        sha,
        "a666514591d4c10de83ac4d09cf7c50aa579e5d807c00bb1314bbd71a2ebd1a4"
    );
}

#[test]
fn the_engine_record_reader_refuses_a_raw_record_of_a_block_model_by_name() {
    // a work directory with a model file with the block and one raw record: read_engine_set refuses it by name
    let dir = std::env::temp_dir().join(format!("mu_reader_raw_{}", std::process::id()));
    let set = dir.join("sets").join("s1");
    std::fs::create_dir_all(set.join("dots")).unwrap();
    let model = json!({"particles": [], "extensions": {"hepkit_renorm": {"index_model": {"format": "x"},
        "reverse_map": {"particles": {}}}}});
    let fp = feynkit_renorm::index_model::model_fingerprint(&model).unwrap();
    std::fs::write(dir.join("model_abc.json"), model.to_string()).unwrap();
    let raw = json!({"id": "W_W-0000000000000000", "status": "ok",
        "index_model": feynkit_renorm::record_admission::stamp(&fp, "raw")});
    std::fs::write(set.join("records.jsonl"), raw.to_string() + "\n").unwrap();
    // a tagged run's journal: its `begin` line
    std::fs::write(set.join("records.jsonl.journal"), "{\"event\":\"begin\"}\n").unwrap();
    let e = feynkit_renorm::engine_sets::read_engine_set(&dir, 1)
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default();
    std::fs::remove_dir_all(&dir).ok();
    assert!(e.contains("RawRecord"), "{e}");
}

#[test]
fn the_loop_ratio_is_read_from_the_class_header_and_planted_another_ratio_is_refused_by_name() {
    use feynkit_renorm::forest_keys::class_records::header_admission;
    use feynkit_renorm::networks::formats::ClassHeader;
    let h = ClassHeader {
        class: "B_gh_B".into(),
        order: 2,
        legs: Vec::new(),
        model_fingerprint: "fp".into(),
        model_file_sha256: "file".into(),
        index_model_sha256: "im".into(),
        concrete_model: "sm_one_family".into(),
        engine_commit: "e".into(),
        contraction_tool_commit: "c".into(),
        conventions: json!({}),
        heads: json!({}),
        momentum_eliminated: None,
        dimensions: BTreeMap::new(),
        row_form: None,
        loop_ratio: "-1".into(),
        loop_ratio_from: "records".into(),
        direct: None,
        external_space: None,
    };
    assert!(header_admission(&h, "fp", "file", "im").is_ok());
    // PLANTED: another ratio, an unknown source, another model, another index model: refused by name
    let mut x = h.clone();
    x.loop_ratio = "1".into();
    assert!(
        header_admission(&x, "fp", "file", "im")
            .unwrap_err()
            .starts_with("LoopRatio")
    );
    let mut x = h.clone();
    x.loop_ratio = "-2/2".into();
    assert!(
        header_admission(&x, "fp", "file", "im").is_ok(),
        "the ratio is compared by value"
    );
    let mut x = h.clone();
    x.loop_ratio_from = "assumed".into();
    assert!(
        header_admission(&x, "fp", "file", "im")
            .unwrap_err()
            .starts_with("LoopRatio")
    );
    assert!(
        header_admission(&h, "other", "file", "im")
            .unwrap_err()
            .starts_with("ForeignModel")
    );
    assert!(
        header_admission(&h, "fp", "file", "other")
            .unwrap_err()
            .starts_with("ForeignIndexModel")
    );
}
