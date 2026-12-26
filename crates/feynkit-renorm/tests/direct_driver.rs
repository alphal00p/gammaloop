//! The driver reads the DIRECT key form (`feynkit_renorm::direct`): the record's form and stamp, the admission of each
//! key, the readouts on direct data, the class records of the multiplet formulation in the direct form, the component
//! reader's run fields and coupling routing, and the order step's restoring input `X_L = calX_L + [tree]_0`.
//!
//! Every direct record here is SYNTHETIC: written by the test in memory from a copy of a tagged fixture (the real
//! keyless class record of `gh_G gh_B D src_D` at order 1, `tests/fixtures/multiplet/`), never into a run. Each planted
//! defect is refused by its own check with its exact refusal name:
//! - a constant without the certificate (`ConstantWithoutCertificate`),
//! - a mixed sum (`MixedKeyForms`, `DirectOptionMix`, `CertificateMix`),
//! - a key with `r != 0` (`InvalidDirectKey`) and a value holding the tag (`StrayEta`),
//! - a `not_requested` record read as a constant (`ConstantNotCertified`),
//! - a wrong option (`UnknownDirectOption`), an incomplete constant (`IncompleteConstant`),
//! - a tagged readout on direct data and the reverse (`TaggedReadoutOnDirectData`, `DirectReadoutOnTaggedData`).

mod matching_support;

use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};

use feynkit_renorm::direct::{
    self, DirectCertificate, DIRECT_KEY_FORM, DataForm, DirectError, DirectOptionLabel, admit_key, join,
    record_form, stamp_of,
};
use feynkit_renorm::exact::PrimeField;
use feynkit_renorm::forest_keys::class_records::ClassRecordSource;
use feynkit_renorm::matching::OrderContext;
use feynkit_renorm::networks::formats::{ClassRecord, StampedClassRecordNotWritten};
use feynkit_renorm::order_loop::{restoring_input, restoring_input_direct};
use feynkit_renorm::readout::{Laurent, Readout};
use feynkit_renorm::spec::Model;
use feynkit_renorm::store::OrderStore;
use matching_support::*;
use serde_json::{Value, json};

const A_COMPLETE: DataForm = DataForm::Direct {
    option: DirectOptionLabel::A,
    constant: DirectCertificate::Complete,
    space: None,
};
const A_POLES: DataForm = DataForm::Direct {
    option: DirectOptionLabel::A,
    constant: DirectCertificate::NotRequested,
    space: None,
};
const C_COMPLETE: DataForm = DataForm::Direct {
    option: DirectOptionLabel::C,
    constant: DirectCertificate::Complete,
    space: None,
};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/multiplet")
        .join(name)
}

fn run_model() -> String {
    let mut text = String::new();
    flate2::read::GzDecoder::new(
        std::fs::File::open(fixture("sm1f_multiplet_exact_rank.json.gz")).unwrap(),
    )
    .read_to_string(&mut text)
    .unwrap();
    text
}

/// The tagged fixture (a real class record without a key).
fn tagged_record() -> Value {
    serde_json::from_str(
        &std::fs::read_to_string(fixture("class_record_keyless_gh_G_gh_B_D_src_D_o1.json")).unwrap(),
    )
    .unwrap()
}

/// A value of the fixture's order (the planted value of the class-data comparison's control).
fn value() -> String {
    feynkit_renorm::forest_keys::class_records::planted_zero_class_value(1)
}

fn key(r: u32, k: u32, v: &str) -> Value {
    json!({"r": r, "k": k, "by_invariant": [{"j": 0, "dimension_factor": {}, "value": v, "terms": 1}]})
}

/// A SYNTHETIC direct class record from a copy of the fixture: the stamp, and the keys given.
fn direct_record(option: &str, constant: &str, keys: Vec<Value>) -> Value {
    let mut doc = tagged_record();
    // a document with the direct stamp is schema /2
    doc["schema"] = json!(feynkit_renorm::networks::formats::CLASS_RECORD_SCHEMA_V2);
    doc["header"]["value_form"] = json!(DIRECT_KEY_FORM);
    doc["header"][direct::OPTION_FIELD] = json!(option);
    doc["header"][direct::CONSTANT_FIELD] = json!(constant);
    // the three flagged-group fields of a /2 header (the admission)
    for (f, x) in feynkit_renorm::direct_admission::d21_empty() {
        doc["header"][f] = x;
    }
    doc["keys"] = Value::Array(keys);
    doc
}

fn refusal_of_source(docs: &[Value]) -> String {
    let port = Model::builtin("sm_one_family").unwrap();
    let model = run_model();
    let mut src = ClassRecordSource::new(&port, &model).unwrap();
    for d in docs {
        if let Err(e) = src.add(&d.to_string()) {
            return e.to_string();
        }
    }
    panic!("no refusal")
}

fn laurent(form: DataForm, keys: &[((i32, i32), u64)]) -> Laurent {
    let f = PrimeField::new(1_000_003).unwrap();
    let c: BTreeMap<(i32, i32), Vec<u64>> = keys.iter().map(|(k, v)| (*k, vec![*v])).collect();
    Laurent::new_stamped(2, f, 1, c, false, form).unwrap()
}

// ------------------------------------------------------------------------------------------------ the form

#[test]
fn the_form_of_a_record_is_read_from_its_key_form_and_stamp() {
    let tagged = ["bmhv_blocks/2", "raw"];
    let rec = json!({"key_form": DIRECT_KEY_FORM, "direct_option": "A", "constant": "complete"});
    assert_eq!(record_form(DIRECT_KEY_FORM, &rec, &tagged).unwrap(), A_COMPLETE);
    let rec = json!({"key_form": "bmhv_blocks/2"});
    assert_eq!(record_form("bmhv_blocks/2", &rec, &tagged).unwrap(), DataForm::Tagged);
    // an unknown form, a direct field on a tagged record, a missing field: refused by name
    let e = record_form("bmhv_blocks/3", &rec, &tagged).unwrap_err();
    assert_eq!(e.name(), "UnknownKeyForm", "{e}");
    let rec = json!({"key_form": "bmhv_blocks/2", "direct_option": "A"});
    let e = record_form("bmhv_blocks/2", &rec, &tagged).unwrap_err();
    assert_eq!(e.name(), "DirectFieldOnTaggedRecord", "{e}");
    let rec = json!({"key_form": DIRECT_KEY_FORM, "direct_option": "A"});
    let e = record_form(DIRECT_KEY_FORM, &rec, &tagged).unwrap_err();
    assert_eq!(e.name(), "MissingDirectField", "{e}");
    assert!(e.to_string().contains("\"constant\""), "{e}");
}

#[test]
fn planted_a_wrong_option_and_an_incomplete_constant_are_refused() {
    for bad in [json!("B"), json!("a"), json!(1), Value::Null] {
        let rec = json!({"direct_option": bad, "constant": "complete"});
        let e = stamp_of(|f| rec.get(f).cloned()).unwrap_err();
        assert_eq!(e.name(), "UnknownDirectOption", "{e}");
    }
    let rec = json!({"direct_option": "C", "constant": "incomplete"});
    let e = stamp_of(|f| rec.get(f).cloned()).unwrap_err();
    assert_eq!(e, DirectError::IncompleteConstant);
    assert!(e.to_string().starts_with("IncompleteConstant: "), "{e}");
    let rec = json!({"direct_option": "C", "constant": "full"});
    let e = stamp_of(|f| rec.get(f).cloned()).unwrap_err();
    assert_eq!(e.name(), "UnknownCertificate", "{e}");
    for (c, want) in [
        ("complete", DirectCertificate::Complete),
        ("not_requested", DirectCertificate::NotRequested),
        ("zero_convergent_root", DirectCertificate::ZeroConvergentRoot),
    ] {
        let rec = json!({"direct_option": "C", "constant": c});
        assert_eq!(
            stamp_of(|f| rec.get(f).cloned()).unwrap(),
            DataForm::Direct {
                option: DirectOptionLabel::C,
                constant: want,
                space: None,
            }
        );
    }
}

#[test]
fn keys_of_direct_data_are_admitted_by_their_own_rule_and_tagged_keys_by_the_old_one() {
    // tagged: the old rule (k <= 0 not read), whatever r
    for (r, k, want) in [(0, 1, true), (1, 1, true), (0, 0, false), (2, -1, false)] {
        assert_eq!(admit_key(DataForm::Tagged, r, k, 2).unwrap(), want, "({r}, {k})");
    }
    // direct: (0, k >= 1) and the certified constant (0, 0)
    assert!(admit_key(A_COMPLETE, 0, 2, 2).unwrap());
    assert!(admit_key(A_COMPLETE, 0, 0, 2).unwrap());
    assert!(admit_key(A_POLES, 0, 1, 2).unwrap());
    // planted: a constant without the certificate, a stray eta, a positive power, a key of a convergent root
    let e = admit_key(A_POLES, 0, 0, 2).unwrap_err();
    assert_eq!(e.name(), "ConstantWithoutCertificate", "{e}");
    assert!(e.to_string().contains("\"not_requested\""), "{e}");
    let e = admit_key(A_COMPLETE, 1, 1, 2).unwrap_err();
    assert_eq!(e.name(), "InvalidDirectKey", "{e}");
    let e = admit_key(A_COMPLETE, 0, -1, 2).unwrap_err();
    assert_eq!(e.name(), "PositivePower", "{e}");
    let zcr = DataForm::Direct {
        option: DirectOptionLabel::A,
        constant: DirectCertificate::ZeroConvergentRoot,
        space: None,
    };
    let e = admit_key(zcr, 0, 1, 2).unwrap_err();
    assert_eq!(e.name(), "ZeroConvergentRootWithKey", "{e}");
}

#[test]
fn planted_mixed_sums_are_refused() {
    let e = join(DataForm::Tagged, A_COMPLETE).unwrap_err();
    assert_eq!(e.name(), "MixedKeyForms", "{e}");
    let e = join(A_COMPLETE, C_COMPLETE).unwrap_err();
    assert_eq!(e.name(), "DirectOptionMix", "{e}");
    let e = join(A_COMPLETE, A_POLES).unwrap_err();
    assert_eq!(e.name(), "CertificateMix", "{e}");
    // Complete with zero_convergent_root is complete
    let zcr = DataForm::Direct {
        option: DirectOptionLabel::A,
        constant: DirectCertificate::ZeroConvergentRoot,
        space: None,
    };
    assert_eq!(join(A_COMPLETE, zcr).unwrap(), A_COMPLETE);
    assert_eq!(join(zcr, A_COMPLETE).unwrap(), A_COMPLETE);
    // the stricter wins, the join: two zero_convergent_root parts are a complete sum
    assert_eq!(join(zcr, zcr).unwrap(), A_COMPLETE);
    assert_eq!(direct::same_form([zcr, A_COMPLETE, zcr]).unwrap(), A_COMPLETE);
    // the Laurent data of two forms are never added
    let e = laurent(DataForm::Tagged, &[((0, 1), 1)])
        .add(&laurent(A_COMPLETE, &[((0, 1), 1)]))
        .unwrap_err();
    assert!(e.to_string().starts_with("MixedKeyForms: "), "{e}");
    let e = laurent(A_COMPLETE, &[((0, 1), 1)])
        .add(&laurent(C_COMPLETE, &[((0, 1), 1)]))
        .unwrap_err();
    assert!(e.to_string().starts_with("DirectOptionMix: "), "{e}");
}

// ------------------------------------------------------------------------------------------------ readouts

#[test]
fn readouts_on_direct_data_read_c0j_and_the_certified_constant() {
    // The class rule of the data (rational data: no constant channel consulted)
    let none = feynkit_renorm::constants::ClassAdmission { order: 2, scheme: feynkit_renorm::constants::Scheme::Direct, ghost: feynkit_renorm::constants::Ghost::One };
    let d = laurent(A_COMPLETE, &[((0, 0), 7), ((0, 1), 11), ((0, 2), 13)]);
    assert_eq!(Readout::pole(1).unwrap().value(&d, &none).unwrap(), vec![11]);
    assert_eq!(Readout::pole(2).unwrap().value(&d, &none).unwrap(), vec![13]);
    assert_eq!(Readout::constant().value(&d, &none).unwrap(), vec![7]);
    assert_eq!(Readout::kf(0, 2).unwrap().value(&d, &none).unwrap(), vec![13]);
    // a missing (0, 0) key of certified data is zero
    let d0 = laurent(A_COMPLETE, &[((0, 1), 11)]);
    assert_eq!(Readout::constant().value(&d0, &none).unwrap(), vec![0]);
    // the fit key (0, 0) of direct data is read by constant(); every other key by kf
    assert_eq!(Readout::of_key(A_COMPLETE, 0, 0).unwrap(), Readout::constant());
    assert_eq!(Readout::of_key(A_COMPLETE, 0, 1).unwrap(), Readout::kf(0, 1).unwrap());
    assert_eq!(Readout::of_key(DataForm::Tagged, 0, 0).unwrap(), Readout::kf(0, 0).unwrap());
}

#[test]
fn planted_tagged_readouts_on_direct_data_and_the_reverse_are_refused() {
    // The class rule of the data (rational data: no constant channel consulted)
    let none = feynkit_renorm::constants::ClassAdmission { order: 2, scheme: feynkit_renorm::constants::Scheme::Direct, ghost: feynkit_renorm::constants::Ghost::One };
    let d = laurent(A_COMPLETE, &[((0, 0), 7), ((0, 1), 11)]);
    for ro in [
        Readout::finite(),
        Readout::at_eta_eps(0),
        Readout::at_eta_eps(-1),
        Readout::kf(1, 1).unwrap(),
        Readout::kf(0, 0).unwrap(),
    ] {
        let e = ro.value(&d, &none).unwrap_err().to_string();
        assert!(e.starts_with("TaggedReadoutOnDirectData: "), "{ro}: {e}");
    }
    let t = laurent(DataForm::Tagged, &[((1, 1), 7), ((0, 1), 11)]);
    let e = Readout::constant().value(&t, &none).unwrap_err().to_string();
    assert!(e.starts_with("DirectReadoutOnTaggedData: "), "{e}");
    // tagged readouts on tagged data: unchanged
    assert_eq!(Readout::finite().value(&t, &none).unwrap(), vec![7]);
    assert_eq!(Readout::pole(1).unwrap().value(&t, &none).unwrap(), vec![11]);
}

#[test]
fn planted_a_not_requested_record_read_as_a_constant_is_refused() {
    // The class rule of the data (rational data: no constant channel consulted)
    let none = feynkit_renorm::constants::ClassAdmission { order: 2, scheme: feynkit_renorm::constants::Scheme::Direct, ghost: feynkit_renorm::constants::Ghost::One };
    let d = laurent(A_POLES, &[((0, 1), 11)]);
    let e = Readout::constant().value(&d, &none).unwrap_err().to_string();
    assert!(e.starts_with("ConstantNotCertified: "), "{e}");
    // its poles are read
    assert_eq!(Readout::pole(1).unwrap().value(&d, &none).unwrap(), vec![11]);
}

// ------------------------------------------------------------------------------------------------ class records

#[test]
fn a_direct_class_record_reads_with_its_stamp_and_its_constant() {
    let v = value();
    let doc = direct_record("A", "complete", vec![key(0, 0, &v), key(0, 1, &v)]);
    // the strict tagged reader refuses it by name; the form-aware reader reads it (the class sum is the one writer
    // of /2)
    let e = ClassRecord::read(&doc, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("DirectClassRecord"), "{e}");
    let rec = ClassRecord::read_any(&doc, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap();
    assert_eq!(rec.header.form(), A_COMPLETE);
    // a stamped class record is written by the class sum only; this writer refuses it by name
    let e = rec.to_json().unwrap_err();
    assert_eq!(e, StampedClassRecordNotWritten { class: rec.header.class.clone() });
    assert!(e.to_string().starts_with(&format!("StampedClassRecordNotWritten: class {}: ", rec.header.class)), "{e}");
    // a tagged record: read_any is read; its header has no stamp and is written as before
    let t = tagged_record();
    let rt = ClassRecord::read_any(&t, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap();
    assert_eq!(rt.header.direct, None);
    assert_eq!(rt, ClassRecord::read(&t, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap());
    assert_eq!(rt.to_json().unwrap(), t);
    // through the port's reader: the constant key (0, 0) is kept beside the pole
    let port = Model::builtin("sm_one_family").unwrap();
    let model = run_model();
    let mut src = ClassRecordSource::new(&port, &model).unwrap();
    let class = src.add(&doc.to_string()).unwrap();
    assert_eq!(src.run_form(), A_COMPLETE);
    let legs = feynkit_renorm::functional::standard_legs(port.fields(), &class).unwrap();
    let (order, atoms) = src.class_atoms(&class, &legs).unwrap();
    assert_eq!(order, 1);
    assert_eq!(atoms.keys().copied().collect::<Vec<_>>(), vec![(0, 0), (0, 1)]);
    assert_eq!(atoms[&(0, 0)], atoms[&(0, 1)], "the same planted value");
}

#[test]
fn a_tagged_class_record_with_a_k0_key_keeps_the_old_rule() {
    // B*: a key with k <= 0 is not read (the old rule of package_keys_at), unchanged
    let v = value();
    let mut doc = tagged_record();
    doc["keys"] = json!([key(0, 0, &v), key(0, 1, &v)]);
    let port = Model::builtin("sm_one_family").unwrap();
    let model = run_model();
    let mut src = ClassRecordSource::new(&port, &model).unwrap();
    let class = src.add(&doc.to_string()).unwrap();
    assert_eq!(src.run_form(), DataForm::Tagged);
    let legs = feynkit_renorm::functional::standard_legs(port.fields(), &class).unwrap();
    let (_, atoms) = src.class_atoms(&class, &legs).unwrap();
    assert_eq!(atoms.keys().copied().collect::<Vec<_>>(), vec![(0, 1)]);
}

#[test]
fn planted_defects_in_direct_class_records_are_refused_by_name() {
    let v = value();
    // a constant without the certificate
    let e = refusal_of_source(&[direct_record("A", "not_requested", vec![key(0, 0, &v)])]);
    assert!(e.contains("ConstantWithoutCertificate: "), "{e}");
    // a key r = 1: refused by the admission (`InvalidDirectKey`, `StrayEta` names a tag symbol only); a value
    // holding the tag: `StrayEta`
    let e = refusal_of_source(&[direct_record("A", "complete", vec![key(1, 1, &v)])]);
    assert!(e.contains("InvalidDirectKey: ") && e.contains("(r 1, k 1)"), "{e}");
    let doc = direct_record("A", "complete", vec![key(0, 1, &format!("({v})*eta"))]);
    let port = Model::builtin("sm_one_family").unwrap();
    let model = run_model();
    let mut src = ClassRecordSource::new(&port, &model).unwrap();
    let class = src.add(&doc.to_string()).unwrap();
    let legs = feynkit_renorm::functional::standard_legs(port.fields(), &class).unwrap();
    let e = src.class_atoms(&class, &legs).unwrap_err().to_string();
    assert!(e.contains("StrayEta: the symbol eta in key (0, 1)"), "{e}");
    // a wrong option; an incomplete constant
    let e = refusal_of_source(&[direct_record("B", "complete", vec![key(0, 1, &v)])]);
    assert!(e.contains("UnknownDirectOption: "), "{e}");
    let e = refusal_of_source(&[direct_record("A", "incomplete", vec![key(0, 1, &v)])]);
    assert!(e.contains("IncompleteConstant: "), "{e}");
    // two forms and two options in one run, on two DISTINCT classes (the same class twice would be refused as
    // read twice even without the check): refused at the second record
    let e = refusal_of_source(&[tagged_record(), other_class(direct_record("A", "not_requested", vec![]))]);
    assert!(e.contains("MixedKeyForms: "), "{e}");
    let e = refusal_of_source(&[
        direct_record("A", "complete", vec![key(0, 1, &v)]),
        other_class(direct_record("C", "not_requested", vec![])),
    ]);
    assert!(e.contains("DirectOptionMix: "), "{e}");
}

/// The fixture as a SECOND, distinct class: leg 2 `gh_B` replaced by `B` (neither has a group slot; the class
/// `gh_G B D src_D` has ghost number 0; the header's class name is kept: the basis's identity is sealed on it).
fn other_class(mut doc: Value) -> Value {
    assert_eq!(doc["header"]["legs"][1]["particle"], json!("gh_B"));
    doc["header"]["legs"][1]["particle"] = json!("B");
    doc
}

/// The positive control of the mixed runs: two distinct classes of ONE form and option are read together,
/// whatever their certificates (ghost 1 complete, ghost 0 not_requested), and so are two tagged ones.
#[test]
fn two_distinct_classes_of_one_form_are_read_together() {
    let port = Model::builtin("sm_one_family").unwrap();
    let model = run_model();
    let v = value();
    for docs in [
        [tagged_record(), other_class(tagged_record())],
        [
            direct_record("A", "complete", vec![key(0, 1, &v)]),
            other_class(direct_record("A", "not_requested", vec![])),
        ],
    ] {
        let mut src = ClassRecordSource::new(&port, &model).unwrap();
        for d in &docs {
            src.add(&d.to_string()).unwrap();
        }
        assert_eq!(src.classes().len(), 2);
    }
}

// ------------------------------------------------------------------------------------------------ component reader

/// The component reader REFUSES the direct form by name (the direct mode is deleted on the component route;
/// `tests/direct_component.rs` tests every entry point); the tagged forms are routed explicitly.
#[test]
fn the_component_readers_coupling_field_refuses_the_direct_form_by_name() {
    use feynkit_renorm::engine_sets::coupling_field;
    let e = coupling_field(DIRECT_KEY_FORM).unwrap_err();
    assert!(e.starts_with("DirectOnComponentRoute"), "{e}");
    assert_eq!(
        coupling_field("bmhv_blocks/2").unwrap(),
        ("couplings", "\"input_parameters\"")
    );
    for old in ["bmhv_canonical/1", "raw_dummies_renamed/1", "raw"] {
        assert_eq!(coupling_field(old).unwrap(), ("symbolic_couplings", "true"));
    }
    let e = coupling_field("bmhv_direct/2").unwrap_err();
    assert!(e.contains("not one the reader knows"), "{e}");
}

// ------------------------------------------------------------------------------------------------ the order step

fn toy() -> (&'static Model, OrderContext<'static>) {
    let model: &'static Model = Box::leak(Box::new(Model::builtin("toy_flavour").unwrap()));
    let q = oracle_basis(model, "bases/toy_flavour_counterterm_Q.json.gz");
    let ctx = OrderContext::new(model, 1, q, None, None).unwrap();
    (model, ctx)
}

/// `X_L = calX_L + [tree]_0` on direct data: the constant key `(0, 0)` takes the place of the diagonal sum of the
/// tagged step, with the SAME tree side (here the toy's, zero at `eps^0`; a NON-ZERO one: `tests/direct_closer.rs`,
/// which also runs the full closer on fitted direct data); a missing constant is refused.
#[test]
fn the_direct_restoring_input_is_the_constant_plus_the_same_tree_side() {
    let (model, ctx) = toy();
    let (pole, x) = order_data(model, "golden/toy_flavour_order_data.json.gz");
    let lower = OrderStore::new(model.name(), 2).unwrap();
    let neg = |f: &feynkit_renorm::functional::LocalFunctional| {
        feynkit_renorm::functional::LocalFunctional::integrate(-f.density()).unwrap()
    };
    let singular = BTreeMap::from([(1u32, neg(&pole))]);
    // a test is a non-closing entry: the not-carried scope, its producers' fields bound as `main` does
    let _bound = feynkit_renorm::certificate::bind_producers(&feynkit_renorm::certificate::engine_and_fit_window(0).expect("offset 0"));
    feynkit_renorm::certificate::bd_prunes_not_carried("tests/direct_driver.rs", || -> Result<(), ()> {
        let tree = feynkit_renorm::tree_side::tree_series(model, &ctx.brst, 1, &lower, Some(&singular), None, 0).unwrap();
        let t0 = tree.get(0).unwrap();
        let direct = BTreeMap::from([((0u32, 0u32), x.clone()), ((0, 1), x.clone())]);
        let xd = restoring_input_direct(&ctx, &lower, &direct, &singular).unwrap();
        let tagged = BTreeMap::from([((1u32, 1u32), x.clone())]);
        let xt = restoring_input(&ctx, &lower, &tagged, &singular).unwrap();
        assert!(equal_value(model, &xd, &xt), "the same X from (0, 0) and from (1, 1)");
        let want = feynkit_renorm::functional::LocalFunctional::integrate(x.density() + t0.density()).unwrap();
        assert!(equal_value(model, &xd, &want), "X = c1[0, 0] + [T]_0");
        let e = restoring_input_direct(&ctx, &lower, &BTreeMap::from([((0u32, 1u32), x)]), &BTreeMap::new())
            .unwrap_err()
            .to_string();
        assert!(e.contains("constant key (0, 0)") && e.contains("never zero"), "{e}");
        Ok(())
    })
    .unwrap();
}

/// The direct fits close an order only at `L = T`, and only on direct data.
#[test]
fn the_direct_step_refuses_below_the_target_and_on_tagged_data() {
    use feynkit_renorm::order_loop::fit_order_direct;
    use feynkit_renorm::orders::{ClassSelection, FitOptions, KeyData};
    let (model, ctx) = toy();
    let data = KeyData::new(1, BTreeMap::new(), BTreeMap::new(), false, BTreeMap::new()).unwrap();
    let _ = model;
    let all = ClassSelection::Enumeration;
    let e = fit_order_direct(&ctx, &data, [&all, &all], 2, &FitOptions::default())
        .unwrap_err()
        .to_string();
    assert!(e.contains("DirectBelowTarget: order 1 at target 2"), "{e}");
    let e = fit_order_direct(&ctx, &data, [&all, &all], 1, &FitOptions::default())
        .unwrap_err()
        .to_string();
    assert!(e.contains("TaggedDataInDirectStep: order 1"), "{e}");
}
