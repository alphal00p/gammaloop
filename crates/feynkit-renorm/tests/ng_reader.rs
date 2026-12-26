//! The tagged class-record reader for the model with a symbolic number of generations `sm_ng`
//! (`forest_keys::class_records`, module docs "Flavour") on REAL class records of the order-1 run of `sm_ng`: the
//! joint view read back by the flavour split; every refusal planted in a copy of a real record and asserted by its
//! exact name, first: zero and one start legs read, two refused (`StartLegs`); a letter the model lacks and an untyped
//! chain (the parser's names through the strict reader); a chain whose ends are not the class's start and end legs
//! (`ChainEnds`); a dimension factor of another symbol (`UnboundDimension`); a numeric port model (`FlavourFactor`).

mod ng_reader_support;

use std::collections::BTreeSet;

use feynkit_renorm::{
    flavour_split::split_vertex, flavour_words::FlavourFactor, forest_keys::class_records::ClassRecordSource,
    functional::standard_legs, spec::Model,
};
use ng_reader_support::*;
use serde_json::Value;

#[test]
fn the_reader_decodes_the_real_records_in_the_joint_view() {
    let text = model_text();
    let port = port();
    for c in CLASSES {
        let v = record(c);
        let mut src = ClassRecordSource::new(&port, &text).unwrap();
        let class = src.add(&v.to_string()).unwrap_or_else(|e| panic!("{c}: {e}"));
        let legs = standard_legs(port.fields(), &class).unwrap();
        let (_, atoms) = src.class_atoms(&class, &legs).unwrap_or_else(|e| panic!("{c}: {e}"));
        let decoded = src.decoded_flavours(&class, &legs).unwrap();
        let n: usize = v["keys"].as_array().unwrap().iter().map(|k| k["by_invariant"].as_array().unwrap().len()).sum();
        assert_eq!(decoded.len(), n, "{c}: every invariant decoded");
        // the joint view, read back by the flavour split (an independent inverse): the flavour factors of the keys'
        // atoms are exactly the words written on the record's invariants
        let written: BTreeSet<FlavourFactor> = flavour_texts(&v).iter().map(|t| FlavourFactor::parse(t).unwrap()).collect();
        let mut split: BTreeSet<FlavourFactor> = BTreeSet::new();
        for atom in atoms.values() {
            split.extend(split_vertex(&port, atom, &legs).unwrap().into_keys());
        }
        assert_eq!(split, written, "{c}");
        assert!(!written.is_empty(), "{c}");
    }
}

#[test]
fn zero_and_one_start_legs_are_read_and_two_are_refused_start_legs() {
    let text = model_text();
    let port = port();
    // zero start legs (bosonic: traces only) and one start leg (one open chain): read
    for c in ["H_Hdag", "Q_Ubar_H"] {
        let mut src = ClassRecordSource::new(&port, &text).unwrap();
        src.add(&record(c).to_string()).unwrap_or_else(|e| panic!("{c}: {e}"));
    }
    // two start legs, consistent with the model (the slots are the model's): the Q leg of Q Qbar made a Qbar leg,
    // its field and its slots as the model declares Qbar (particle Q~: G.Fbar, W.Fbar, gen.Qbar)
    let mut v = record("Q_Qbar");
    v["header"]["legs"][0]["particle"] = Value::from("Qbar");
    v["header"]["legs"][0]["slots"] = serde_json::json!([
        {"group": "G", "rep": "Fbar", "space": "G.Fbar"},
        {"group": "W", "rep": "Fbar", "space": "W.Fbar"},
        {"group": "Fl", "rep": "Qbar", "space": "gen.Qbar"}
    ]);
    let e = refused_name(&port, &text, &v);
    assert!(e.starts_with("record: StartLegs:"), "{e}");
}

#[test]
fn a_letter_the_model_lacks_and_an_untyped_chain_are_refused_by_name() {
    let text = model_text();
    let port = port();
    let v = record("Q_Ubar_H");
    assert!(flavour_texts(&v).contains("[y_u^dag]_(0,0)"));
    let e = refused_name(&port, &text, &replace_word(&v, "[y_u^dag]_(0,0)", "[y_t^dag]_(0,0)"));
    assert!(e.starts_with("record: MalformedClassRecord:") && e.contains("[flavour_unknown_letter]"), "{e}");
    let e = refused_name(&port, &text, &replace_word(&v, "[y_u^dag]_(0,0)", "[y_d^dag]_(0,0)"));
    assert!(e.starts_with("record: MalformedClassRecord:") && e.contains("[flavour_type]"), "{e}");
}

#[test]
fn a_chain_whose_ends_are_not_the_class_legs_is_refused_by_the_models_slots_first() {
    let text = model_text();
    let port = port();
    // the generation spaces of the two legs of Q Qbar exchanged (the record's chain would run from leg 1 to leg 2,
    // the class's start leg is Qbar, leg 2): the record's slots are bound to the model's particles first,
    // `LegSlots`; `ChainEnds` stays the guard between the model's flavour labels and the port's roles
    let mut v = record("Q_Qbar");
    set_generation_space(&mut v, 1, "gen.Qbar");
    set_generation_space(&mut v, 2, "gen.Q");
    let e = refused_name(&port, &text, &v);
    assert!(e.starts_with("record: LegSlots:"), "{e}");
}

/// The external Ubar of Q Ubar H claimed in the down-type generation space with down-type letters (`gen.Dbar`, rep
/// `Dbar`, `y_d^dag`): every word types on the claimed spaces, the particle, leg, class and digests are the genuine
/// ones; the model declares Ubar on gen.Ubar: refused `LegSlots`, before any word.
#[test]
fn a_generation_space_other_than_the_models_is_refused_leg_slots() {
    let text = model_text();
    let port = port();
    let mut v = record("Q_Ubar_H");
    {
        let slots = v["header"]["legs"][1]["slots"].as_array_mut().unwrap();
        let s = slots.iter_mut().find(|s| s["space"] == "gen.Ubar").unwrap();
        s["space"] = Value::from("gen.Dbar");
        s["rep"] = Value::from("Dbar");
    }
    let v = replace_word(&v, "[y_u^dag]_(0,0)", "[y_d^dag]_(0,0)");
    let v = replace_word(&v, "[y_u^dag y_d y_d^dag]_(0,0)", "[y_d^dag y_d y_d^dag]_(0,0)");
    let e = refused_name(&port, &text, &v);
    assert!(e.starts_with("record: LegSlots:") && e.contains("gen.Dbar") && e.contains("gen.Ubar"), "{e}");
    // the genuine record reads
    let mut src = ClassRecordSource::new(&port, &text).unwrap();
    src.add(&record("Q_Ubar_H").to_string()).unwrap();
}

#[test]
fn a_dimension_factor_of_the_multiplicity_is_a_power_of_n_g_and_another_symbol_is_refused() {
    let text = model_text();
    let port = port();
    let v = record("Q_Qbar");
    let mut other = v.clone();
    other["keys"][0]["by_invariant"][0]["dimension_factor"] = serde_json::json!({"N_x": 1});
    let e = refused_name(&port, &text, &other);
    assert!(e.starts_with("record: UnboundDimension:"), "{e}");
    let mut ng = v.clone();
    ng["keys"][0]["by_invariant"][0]["dimension_factor"] = serde_json::json!({"N_g": 2});
    let mut src = ClassRecordSource::new(&port, &text).unwrap();
    let class = src.add(&ng.to_string()).unwrap();
    let legs = standard_legs(port.fields(), &class).unwrap();
    let d = &src.decoded_flavours(&class, &legs).unwrap()[0];
    let written = FlavourFactor::parse(&d.text).unwrap();
    let power = written.powers.get("N_g").copied().unwrap_or(0) + 2;
    let back = split_vertex(&port, &d.atom, &legs).unwrap();
    let f = back.keys().next().unwrap();
    assert_eq!(f.powers.get("N_g").copied().unwrap_or(0), power);
}

#[test]
fn a_numeric_port_model_refuses_the_flavoured_model_file() {
    let text = model_text();
    let one = Model::builtin("sm_one_family").unwrap();
    let e = ClassRecordSource::new(&one, &text).err().expect("refused").to_string();
    assert!(e.contains("FlavourFactor"), "{e}");
}


/// The space of every slot kept, its GROUP forged (`G.F` and `W.F` of the Q leg of Q Ubar H exchange their groups)
/// or its LABEL forged (`gen.Q` with rep `Qbar`): refused `LegSlots` at the read, before any later reader trusts
/// the forged group (`slot_label`).
#[test]
fn a_forged_slot_group_or_label_is_refused_leg_slots() {
    let text = model_text();
    let port = port();
    let mut v = record("Q_Ubar_H");
    v["header"]["legs"][0]["slots"][0]["group"] = Value::from("W");
    v["header"]["legs"][0]["slots"][1]["group"] = Value::from("G");
    let e = refused_name(&port, &text, &v);
    assert!(e.starts_with("record: LegSlots:") && e.contains("group Some(\"W\")"), "{e}");
    let mut v = record("Q_Ubar_H");
    v["header"]["legs"][0]["slots"][2]["rep"] = Value::from("Qbar");
    let e = refused_name(&port, &text, &v);
    assert!(e.starts_with("record: LegSlots:") && e.contains("rep Some(\"Qbar\")"), "{e}");
    let mut v = record("H_Hdag");
    v["header"]["legs"][0]["slots"][0]["group"] = Value::Null;
    let e = refused_name(&port, &text, &v);
    assert!(e.starts_with("record: LegSlots:"), "{e}");
}

/// The leg numbers of Q Qbar exchanged (`2, 1` in array order Q, Qbar): refused `LegNumber` at the read (before
/// the later check `ChainEnds`).
#[test]
fn class_legs_numbered_out_of_position_are_refused_leg_number() {
    let text = model_text();
    let port = port();
    let mut v = record("Q_Qbar");
    v["header"]["legs"][0]["leg"] = Value::from(2);
    v["header"]["legs"][1]["leg"] = Value::from(1);
    let e = refused_name(&port, &text, &v);
    assert!(e.starts_with("record: LegNumber:") && e.contains("legs[0]"), "{e}");
    let mut v = record("Q_Ubar_H");
    v["header"]["legs"][2]["leg"] = Value::from(4);
    let e = refused_name(&port, &text, &v);
    assert!(e.starts_with("record: LegNumber:") && e.contains("legs[2]"), "{e}");
}
