//! One test per defect that was repaired. Direct records and data here are SYNTHETIC (written in memory from
//! copies of the tagged fixtures of `tests/fixtures/multiplet/`).

mod orders_support;

use std::io::Read;
use std::path::{Path, PathBuf};

use feynkit_renorm::{
    direct::{DirectCertificate, DIRECT_KEY_FORM, DataForm, DirectOptionLabel, admit_certificate},
    exact::PrimeField,
    fingerprint::{Fingerprinter, ISign, Samples},
    forest_keys::class_records::ClassRecordSource,
    laurent_data::{LaurentData, LaurentSource, ParametricLaurent},
    matching::{ClassData, MatchingError, OrderContext},
    readout::Readout,
    spec::Model,
};
use orders_support::chiral_qed;
use serde_json::{Value, json};

const A_POLES: DataForm = DataForm::Direct {
    option: DirectOptionLabel::A,
    constant: DirectCertificate::NotRequested,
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

fn tagged_record() -> Value {
    serde_json::from_str(
        &std::fs::read_to_string(fixture("class_record_keyless_gh_G_gh_B_D_src_D_o1.json")).unwrap(),
    )
    .unwrap()
}

fn direct_record(option: &str, constant: &str, keys: Vec<Value>) -> Value {
    let mut doc = tagged_record();
    // a document with the direct stamp is schema /2
    doc["schema"] = json!(feynkit_renorm::networks::formats::CLASS_RECORD_SCHEMA_V2);
    doc["header"]["value_form"] = json!(DIRECT_KEY_FORM);
    doc["header"]["direct_option"] = json!(option);
    doc["header"]["constant"] = json!(constant);
    // the three flagged-group fields of a /2 header (the admission)
    for (f, x) in feynkit_renorm::direct_admission::d21_empty() {
        doc["header"][f] = x;
    }
    doc["keys"] = Value::Array(keys);
    doc
}

fn add(doc: &Value) -> Result<Vec<String>, String> {
    let port = Model::builtin("sm_one_family").unwrap();
    let model = run_model();
    let mut src = ClassRecordSource::new(&port, &model).unwrap();
    src.add(&doc.to_string()).map_err(|e| e.to_string())
}

/// A source whose every class holds EMPTY data of one form (a keyless class record of that form).
struct Empty {
    form: DataForm,
    order: u32,
}

impl LaurentSource for Empty {
    fn classes(&self) -> Vec<Vec<String>> {
        Vec::new()
    }
    fn laurent(
        &self,
        _class: &[String],
        fp: &Fingerprinter,
        _names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        Ok(ParametricLaurent::zero_of(self.form, self.order, fp.field().clone(), samples.n()))
    }
    fn has_key_text(&self) -> bool {
        true
    }
    fn form(&self) -> Result<DataForm, MatchingError> {
        Ok(self.form)
    }
}

/// A pole-only (not_requested) class without a key, asked for its constant, is refused on the parametric route as on
/// the point-value route (it was read as a zero matrix); a tagged readout on empty direct data likewise.
#[test]
fn empty_pole_only_data_asked_for_a_constant_are_refused_on_both_routes() {
    let model = chiral_qed();
    let q = feynkit_renorm::matching::Basis::from_operator_basis(
        &feynkit_renorm::bases::counterterm_basis(
            &model,
            &Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap(),
            1,
        )
        .unwrap(),
    );
    let ctx = OrderContext::new(&model, 1, q, None, None).unwrap();
    let class = feynkit_renorm::orders::fit_classes(&ctx, 1).unwrap()[0].clone();
    let field = PrimeField::standard();
    let fp = ctx.fingerprinter(&field, 6, ISign::Plus).unwrap();
    let smp = fp.samples(&class, 2, 19).unwrap();
    let src = Empty {
        form: A_POLES,
        order: 1,
    };
    let data = LaurentData::new(&src, 1, &ctx.space).unwrap();
    for ro in [Readout::constant(), Readout::kf(1, 1).unwrap(), Readout::finite()] {
        let e = data
            .parametric(&ro, &class, &fp, &ctx.space, &smp)
            .unwrap_err()
            .to_string();
        assert!(
            e.contains("ConstantNotCertified") || e.contains("TaggedReadoutOnDirectData"),
            "parametric {ro}: {e}"
        );
        let e = data.values(&ro, &class, &fp, &smp).unwrap_err().to_string();
        assert!(
            e.contains("ConstantNotCertified") || e.contains("TaggedReadoutOnDirectData"),
            "values {ro}: {e}"
        );
    }
    // the poles of the same empty data are read (zero)
    let m = data
        .parametric(&Readout::pole(1).unwrap(), &class, &fp, &ctx.space, &smp)
        .unwrap();
    assert!(m.terms().is_empty());
}

/// The certificate belongs to the class's ghost number: ghost 1 `complete` or `zero_convergent_root`, every other
/// ghost number `not_requested`; the real keyless ghost-number-1 class record `gh_G gh_B D src_D` in the direct form
/// is refused when marked `not_requested`, read when `complete` or `zero_convergent_root`.
#[test]
fn a_certificate_must_belong_to_the_class_ghost_number() {
    let d = |constant| DataForm::Direct {
        option: DirectOptionLabel::A,
        constant,
        space: None,
    };
    assert!(admit_certificate(d(DirectCertificate::Complete), 1).is_ok());
    assert!(admit_certificate(d(DirectCertificate::ZeroConvergentRoot), 1).is_ok());
    assert!(admit_certificate(d(DirectCertificate::NotRequested), 0).is_ok());
    assert!(admit_certificate(DataForm::Tagged, 0).is_ok());
    for (c, g) in [
        (DirectCertificate::NotRequested, 1),
        (DirectCertificate::Complete, 0),
        (DirectCertificate::ZeroConvergentRoot, 0),
        (DirectCertificate::Complete, 2),
    ] {
        let e = admit_certificate(d(c), g).unwrap_err();
        assert_eq!(e.name(), "CertificateGhostMismatch", "{c:?} on ghost {g}: {e}");
    }
    let port = Model::builtin("sm_one_family").unwrap();
    let class = ["gh_G", "gh_B", "D", "src_D"].map(String::from);
    assert_eq!(feynkit_renorm::matching::ghost_number(&port, &class).unwrap(), 1);
    let e = add(&direct_record("A", "not_requested", vec![])).unwrap_err();
    assert!(e.contains("CertificateGhostMismatch"), "{e}");
    add(&direct_record("A", "complete", vec![])).unwrap();
    // a class record never states zero_convergent_root (the join makes a sum of such parts complete); the
    // admission refuses it by name
    let e = add(&direct_record("A", "zero_convergent_root", vec![])).unwrap_err();
    assert!(e.contains("UnknownCertificate") && e.contains("zero_convergent_root"), "{e}");
}


fn key(r: u64, k: u64) -> Value {
    let v = feynkit_renorm::forest_keys::class_records::planted_zero_class_value(1);
    json!({"r": r, "k": k, "by_invariant": [{"j": 0, "dimension_factor": {}, "value": v, "terms": 1}]})
}

/// (a) a key number outside `u32` is refused by both class-record readers, never narrowed (`r = 2^32` was read as the
/// direct simple pole `(0, 1)`); (b) a direct pole beyond the window (a double pole in a record of order 1) is
/// refused at admission, never dropped by the fits.
#[test]
fn out_of_range_numbers_and_poles_beyond_the_window_are_refused() {
    use feynkit_renorm::networks::formats::ClassRecord;
    let big = direct_record("A", "complete", vec![key(4_294_967_296, 1)]);
    let e = ClassRecord::read_any(&big, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    // the admission refuses a key number outside u32 first, by name, never narrowed
    assert!(e.contains("InvalidDirectKey") && e.contains("4294967296"), "{e}");
    let mut tagged = tagged_record();
    tagged["keys"] = json!([key(0, 4_294_967_297)]);
    let e = ClassRecord::read(&tagged, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("out of range"), "{e}");
    assert_eq!(tagged_record()["header"]["order"], json!(1));
    let double = direct_record("A", "complete", vec![key(0, 1), key(0, 2)]);
    let e = ClassRecord::read_any(&double, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("PoleOutsideWindow: key (0, 2)"), "{e}");
    let e = add(&double).unwrap_err();
    assert!(e.contains("PoleOutsideWindow"), "{e}");
    // the window itself is read
    ClassRecord::read_any(&direct_record("A", "complete", vec![key(0, 0), key(0, 1)]), feynkit_renorm::networks::formats::ValueForm::Plain).unwrap();
}

/// The readouts check stamped data against the stamp: a `zero_convergent_root` Laurent with a non-zero `(0, 0)`
/// returns no constant, a stamped `(1, 2)` term does not reach `pole(1)` (both through `Readout::value`).
#[test]
fn stamped_data_that_contradict_their_stamp_are_refused_by_the_readouts() {
    use feynkit_renorm::readout::Laurent;
    // The class rule of the data (rational data: no constant channel consulted)
    let none = feynkit_renorm::constants::ClassAdmission { order: 2, scheme: feynkit_renorm::constants::Scheme::Direct, ghost: feynkit_renorm::constants::Ghost::One };
    let f = PrimeField::new(1_000_003).unwrap();
    // the stamp is admitted at construction: data that contradict their stamp are refused there (the readouts
    // keep their own check)
    let lau = |form, keys: &[((i32, i32), u64)]| {
        Laurent::new_stamped(2, f.clone(), 1, keys.iter().map(|(k, v)| (*k, vec![*v])).collect(), false, form)
    };
    let zcr = DataForm::Direct {
        option: DirectOptionLabel::A,
        constant: DirectCertificate::ZeroConvergentRoot,
        space: None,
    };
    let e = lau(zcr, &[((0, 0), 7)]).unwrap_err().to_string();
    assert!(e.starts_with("ZeroConvergentRootWithKey"), "{e}");
    // a convergent root without a key reads its zero constant; an explicit zero is a key, refused at
    // construction
    assert_eq!(Readout::constant().value(&lau(zcr, &[]).unwrap(), &none).unwrap(), vec![0]);
    let e = lau(zcr, &[((0, 0), 0)]).unwrap_err().to_string();
    assert!(e.starts_with("ZeroConvergentRootWithKey"), "{e}");
    let complete = DataForm::Direct {
        option: DirectOptionLabel::A,
        constant: DirectCertificate::Complete,
        space: None,
    };
    let e = lau(complete, &[((0, 1), 3), ((1, 2), 5)]).unwrap_err().to_string();
    assert!(e.starts_with("InvalidDirectKey: key (1, 2)"), "{e}");
    let e = lau(complete, &[((0, 1), 3), ((0, 3), 5)]).unwrap_err().to_string();
    assert!(e.starts_with("PoleOutsideWindow"), "{e}");
    assert_eq!(
        Readout::pole(1).unwrap().value(&lau(complete, &[((0, 1), 3), ((0, 2), 5)]).unwrap(), &none).unwrap(),
        vec![3]
    );
}

/// The stray-tag guard of direct records uses the tag the model file DECLARES: with the run model's
/// `regularization.evanescent_tag` renamed `tau` (an in-memory copy; the record's header re-stamped for that copy),
/// a direct value holding `tau` is refused as a stray tag; with the declared `eta`, a value holding `eta` is.
#[test]
fn the_stray_tag_guard_uses_the_declared_tag_name() {
    let port = Model::builtin("sm_one_family").unwrap();
    let v = feynkit_renorm::forest_keys::class_records::planted_zero_class_value(1);
    let refusal = |model_text: &str, value: &str| -> String {
        let mv: Value = serde_json::from_str(model_text).unwrap();
        let mut doc = direct_record(
            "A",
            "complete",
            vec![json!({"r": 0, "k": 1, "by_invariant": [{"j": 0, "dimension_factor": {}, "value": value, "terms": 1}]})],
        );
        doc["header"]["model_file_sha256"] =
            json!(feynkit_renorm::group_graphs::sha256_hex(model_text.as_bytes()));
        doc["header"]["model_fingerprint"] =
            json!(feynkit_model::Model::from_json(model_text).unwrap().fingerprint().to_string());
        doc["header"]["index_model_sha256"] =
            json!(feynkit_renorm::index_model::model_fingerprint(&mv).unwrap());
        let mut src = ClassRecordSource::new(&port, model_text).unwrap();
        let class = src.add(&doc.to_string()).unwrap();
        let legs = feynkit_renorm::functional::standard_legs(port.fields(), &class).unwrap();
        match src.class_atoms(&class, &legs) {
            Ok(_) => "read".to_owned(),
            Err(e) => e.to_string(),
        }
    };
    let original = run_model();
    let e = refusal(&original, &format!("({v})*eta"));
    assert!(e.contains("StrayEta: the symbol eta"), "{e}");
    let mut renamed: Value = serde_json::from_str(&original).unwrap();
    assert_eq!(renamed["regularization"]["evanescent_tag"], json!("eta"));
    renamed["regularization"]["evanescent_tag"] = json!("tau");
    let renamed = serde_json::to_string(&renamed).unwrap();
    let e = refusal(&renamed, &format!("({v})*tau"));
    assert!(e.contains("StrayEta: the symbol tau"), "{e}");
}

/// The numbers that fix the pole window and the units of a class record (the header's order, a member graph's loop
/// count) are range-checked, never narrowed: order `2^32 + 1` was read as order 1 (and a binding saying one admitted
/// it), a member of `2^32 + 1` loops as one loop.
#[test]
fn the_window_numbers_of_a_class_record_are_range_checked() {
    use feynkit_renorm::networks::formats::ClassRecord;
    let mut big_order = direct_record("A", "complete", vec![key(0, 1)]);
    big_order["header"]["order"] = json!(4_294_967_297u64);
    let e = ClassRecord::read_any(&big_order, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("order: 4294967297 is out of range"), "{e}");
    let mut big_loops = direct_record("A", "complete", vec![key(0, 1)]);
    big_loops["graphs"][0]["loops"] = json!(4_294_967_297u64);
    let e = ClassRecord::read_any(&big_loops, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("loops: 4294967297 is out of range"), "{e}");
    // the control reads
    ClassRecord::read_any(&direct_record("A", "complete", vec![key(0, 1)]), feynkit_renorm::networks::formats::ValueForm::Plain).unwrap();
}

/// A class record with the direct stamp is written and read as schema `gamma5.multiplet.class/2`; a `/1` document
/// carrying the stamp is refused by name (with the direct value form, or a direct field alone); a `/2` document
/// without the stamp is refused by name (`flavour` key is not read here); a tagged record stays `/1` and writes back
/// byte for byte; a contracted line follows the same rule.
#[test]
fn a_direct_class_record_is_schema_v2_and_a_v1_document_with_the_stamp_is_refused() {
    use feynkit_renorm::networks::formats::{
        CLASS_RECORD_SCHEMA, CLASS_RECORD_SCHEMA_V2, CONTRACTED_SCHEMA, ClassRecord, ContractedLine, schemas,
    };
    assert_eq!(schemas(true), (CLASS_RECORD_SCHEMA_V2, "gamma5.multiplet.contracted/2"));
    assert_eq!(schemas(false), (CLASS_RECORD_SCHEMA, CONTRACTED_SCHEMA));
    let direct = direct_record("A", "complete", vec![key(0, 1)]);
    let rec = ClassRecord::read_any(&direct, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap();
    // a /2 record is read with its stamp; the class sum is the one writer of /2
    assert!(rec.header.direct.is_some(), "a /2 record reads with its stamp");
    // a /1 document with the stamp: refused by name, by both readers' rule
    let mut v1 = direct.clone();
    v1["schema"] = json!(CLASS_RECORD_SCHEMA);
    let e = ClassRecord::read_any(&v1, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("DirectStampInSchemaV1"), "{e}");
    let mut field_only = tagged_record();
    field_only["header"]["direct_option"] = json!("A");
    let e = ClassRecord::read_any(&field_only, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("DirectStampInSchemaV1"), "a direct field on a /1 record: {e}");
    // a /2 document without the stamp
    let mut v2 = tagged_record();
    v2["schema"] = json!(CLASS_RECORD_SCHEMA_V2);
    let e = ClassRecord::read_any(&v2, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("SchemaV2WithoutDirectStamp"), "{e}");
    // the tagged record: /1, written back byte for byte
    let t = tagged_record();
    let tr = ClassRecord::read(&t, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap();
    assert_eq!(tr.to_json().unwrap(), t);
    assert_eq!(tr.to_json().unwrap()["schema"], CLASS_RECORD_SCHEMA);
    // a contracted line: /1 with the direct stamp refused by name before any other check; /2 not read here
    let line = |schema: &str, stamped: bool| {
        let mut l = json!({"contraction": {"schema": schema}, "key_form": "x"});
        if stamped {
            l["direct_option"] = json!("A");
        }
        l
    };
    let e = ContractedLine::read(&line(CONTRACTED_SCHEMA, true), feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("DirectStampInSchemaV1"), "{e}");
    let e = ContractedLine::read(&line("gamma5.multiplet.contracted/2", false), feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("SchemaV2WithoutDirectStamp"), "{e}");
    let e = ContractedLine::read(&line("gamma5.multiplet.contracted/2", true), feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("ContractedV2NotRead"), "{e}");
}

/// The range of `Pole(j)` is checked in the shared admission, before any data path: a public `Pole(0)` on EMPTY
/// pole-only data on the parametric route was read as zero (it returned after `admit_form`); and data stamped direct
/// are not restamped (`complete` over `not_requested` made a constant readable; another option evaded the mixed-option
/// join).
#[test]
fn pole_zero_on_empty_parametric_data_and_restamping_are_refused() {
    use feynkit_renorm::readout::{Kind, Laurent, RATIONAL};
    let model = chiral_qed();
    let q = feynkit_renorm::matching::Basis::from_operator_basis(
        &feynkit_renorm::bases::counterterm_basis(
            &model,
            &Fingerprinter::new(&model, PrimeField::standard(), 4).unwrap(),
            1,
        )
        .unwrap(),
    );
    let ctx = OrderContext::new(&model, 1, q, None, None).unwrap();
    let class = feynkit_renorm::orders::fit_classes(&ctx, 1).unwrap()[0].clone();
    let field = PrimeField::standard();
    let fp = ctx.fingerprinter(&field, 6, ISign::Plus).unwrap();
    let smp = fp.samples(&class, 2, 19).unwrap();
    let data = LaurentData::new(&Empty { form: A_POLES, order: 1 }, 1, &ctx.space).unwrap();
    let p0 = Readout { kind: Kind::Pole(0), monomial: RATIONAL.to_owned() };
    let e = data.parametric(&p0, &class, &fp, &ctx.space, &smp).unwrap_err().to_string();
    assert!(e.contains("pole(0) needs j >= 1"), "parametric: {e}");
    let e = data.values(&p0, &class, &fp, &smp).unwrap_err().to_string();
    assert!(e.contains("pole(0) needs j >= 1"), "values: {e}");
    let km = Readout { kind: Kind::Key(-1, 0), monomial: RATIONAL.to_owned() };
    let e = data.parametric(&km, &class, &fp, &ctx.space, &smp).unwrap_err().to_string();
    assert!(e.contains("kf(-1, 0) needs r >= 0"), "parametric kf(-1, 0): {e}");
    // no public restamping at all: `Laurent::with_form` is crate-private (its Restamp guard is tested inside the
    // crate, `readout::restamp`); the one public stamp is at construction, on new data, and admits its keys there
    Laurent::new_stamped(1, field.clone(), 1, std::collections::BTreeMap::new(), false, A_POLES).unwrap();
    let constant = std::collections::BTreeMap::from([((0, 0), vec![7u64])]);
    let e = Laurent::new_stamped(1, field.clone(), 1, constant, false, A_POLES).unwrap_err().to_string();
    assert!(e.contains("(0, 0)") || e.contains("ConstantWithoutCertificate"), "a constant under not_requested: {e}");
}

/// ONE invariant of a class record's entries, both forms (the refusal `duplicate_key` of `no_duplicates`): one entry
/// per (r, k); one per (r, k, invariant coordinate) across the non-zero entries AND the zero list; a zero key's `j`
/// inside the basis; graph ids unique. Each plant was read before the fix (an already-summed coefficient added
/// twice). The control: distinct keys.
#[test]
fn a_repeated_class_coordinate_is_refused_in_both_forms() {
    use feynkit_renorm::networks::formats::ClassRecord;
    ClassRecord::read_any(&direct_record("A", "complete", vec![key(0, 0), key(0, 1)]), feynkit_renorm::networks::formats::ValueForm::Plain).unwrap();
    // a repeated key or coordinate is `duplicate_key` in the admission too; a basis index outside the basis is
    // the contraction's `BasisIndexOutOfRange` (the admission's) or the strict reader's check
    let refused = |what: &str, doc: &Value| {
        let e = ClassRecord::read_any(doc, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
        let names = ["duplicate_key", "is not an element of the basis", "BasisIndexOutOfRange"];
        assert!(names.iter().any(|name| e.contains(name)), "{what}: {e}");
    };
    refused("a key twice", &direct_record("A", "complete", vec![key(0, 0), key(0, 0)]));
    let mut k = key(0, 0);
    let row = k["by_invariant"][0].clone();
    k["by_invariant"].as_array_mut().unwrap().push(row);
    refused("a row twice", &direct_record("A", "complete", vec![k]));
    let mut split = key(0, 1);
    split["by_invariant"][0]["dimension_factor"] = json!({"d": 1});
    refused("a split (r, k) block", &direct_record("A", "complete", vec![key(0, 1), split]));
    let z = json!({"r": 0, "k": 1, "j": 0, "dimension_factor": {}});
    let mut both = direct_record("A", "complete", vec![key(0, 1)]);
    both["keys_zero_in_sum"] = json!([z.clone()]);
    refused("non-zero and zero", &both);
    let mut zeros = direct_record("A", "complete", vec![]);
    zeros["keys_zero_in_sum"] = json!([z.clone(), z.clone()]);
    refused("a zero key twice", &zeros);
    let mut far = direct_record("A", "complete", vec![]);
    far["keys_zero_in_sum"] = json!([{"r": 0, "k": 1, "j": 7, "dimension_factor": {}}]);
    refused("a zero key outside the basis", &far);
    let mut graphs = direct_record("A", "complete", vec![key(0, 1)]);
    let g = graphs["graphs"][0].clone();
    graphs["graphs"].as_array_mut().unwrap().push(g);
    refused("a graph id twice", &graphs);
    let mut tagged = tagged_record();
    tagged["keys"] = json!([key(1, 1), key(1, 1)]);
    let e = ClassRecord::read(&tagged, feynkit_renorm::networks::formats::ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("duplicate_key"), "tagged: {e}");
}


/// A named limit: `one_graph_record` (direct_qual/run.rs) stays an in-memory `/2`-shaped document read by THE
/// header-only admission. A class with a `zero_convergent_root` member is therefore refused by name
/// (`UnknownCertificate`), where before the merge it was bound (fail-closed). The steps are `bind_graphs`'s own per
/// member: `one_graph_record` with the member's form, then `ClassRecordSource::add` of a source of the run model. The
/// typed per-graph pathis not covered here.
#[test]
fn a_class_with_a_zero_convergent_root_member_is_refused_by_name() {
    use feynkit_renorm::direct_qual::run::one_graph_record;
    use feynkit_renorm::networks::formats::ContractedLine;
    // the class: its record is `complete` (the join of its members), one graph, keyless
    let record = direct_record("A", "complete", vec![]);
    add(&record).expect("the class record is admitted");
    let graph = record["graphs"][0].clone();
    // the member's contracted line: keyless (a `zero_convergent_root` member holds no key)
    let line = ContractedLine {
        raw: serde_json::Map::new(),
        index_model_sha256: String::new(),
        class_legs: vec![],
        decorations: vec![],
        tool_commit: String::new(),
        basis_id: String::new(),
        basis_sha256: String::new(),
        removed_fields: vec![],
        // Direct-run's line is of the /1 format (no flavour group)
        version: feynkit_renorm::networks::formats::FormatVersion::V1,
        keys: vec![],
    };
    let member = |constant| DataForm::Direct { option: DirectOptionLabel::A, constant, space: None };
    // a `zero_convergent_root` member: its one-graph document states its own certificate and is refused by name
    let text = one_graph_record(&record, &line, member(DirectCertificate::ZeroConvergentRoot), &graph).unwrap();
    let doc: Value = serde_json::from_str(&text).unwrap();
    assert_eq!(doc["header"]["constant"], json!("zero_convergent_root"));
    let e = add(&doc).unwrap_err();
    assert!(e.contains("UnknownCertificate") && e.contains("zero_convergent_root"), "{e}");
    // the control: a `complete` member's one-graph document is admitted
    let text = one_graph_record(&record, &line, member(DirectCertificate::Complete), &graph).unwrap();
    add(&serde_json::from_str(&text).unwrap()).expect("a complete member's one-graph document");
}

/// The direct class admission takes the LOADED MODEL's value form explicitly. Under the plain form a value or a zero
/// entry carrying `flavour` refuses `InvalidClassCoordinate`; the same document without it is admitted as before; under
/// the flavoured form the flavoured value is admitted (unchanged).
#[test]
fn the_direct_class_admission_refuses_a_flavour_under_the_plain_form() {
    use feynkit_renorm::direct_admission::admit_direct_class_record;
    use feynkit_renorm::networks::formats::{FlavourAdmission, ValueForm};
    struct Any;
    impl FlavourAdmission for Any {
        fn admit(&self, _: &str) -> Result<(), String> {
            Ok(())
        }
    }
    let plain = direct_record("A", "complete", vec![key(0, 1)]);
    admit_direct_class_record(&plain, ValueForm::Plain).expect("a plain record under the plain form");
    let mut flavoured = plain.clone();
    flavoured["keys"][0]["by_invariant"][0]["flavour"] = json!("1");
    let e = admit_direct_class_record(&flavoured, ValueForm::Plain).unwrap_err();
    assert!(e.starts_with("InvalidClassCoordinate:") && e.contains("a flavour on a value of a plain-form record"), "{e}");
    admit_direct_class_record(&flavoured, ValueForm::Flavoured(&Any)).expect("the flavoured form is unchanged");
    let mut zero = plain.clone();
    zero["keys_zero_in_sum"] = json!([{"r": 0, "k": 0, "j": 0, "dimension_factor": {}, "flavour": "1"}]);
    let e = admit_direct_class_record(&zero, ValueForm::Plain).unwrap_err();
    assert!(e.starts_with("InvalidClassCoordinate:"), "a zero entry too: {e}");
}

/// Step 4d: a direct class sum over ONE chunk (`class-sum --chunk`, the constant `partial`) is read by
/// `ClassRecord::read_chunk_sum` with its members' join (THE admission in its chunk mode, then `read_any`'s strict
/// reader and key window); a sum whose constant is not `partial` and a `/1` document are refused by their names; every
/// final reader still refuses the `partial` sum (`PartialClassRecord`).
#[test]
fn a_partial_chunk_sum_is_read_with_its_join_and_the_controls_are_refused_by_name() {
    use feynkit_renorm::direct_admission::{admit_direct_member, join_direct_stamps};
    use feynkit_renorm::networks::formats::{ClassRecord, PARTIAL_CONSTANT, ValueForm};
    // one member of the chunk, as the admission reads it (a contracted line's stamp is the same admission's)
    let raw = json!({
        "id": "g", "key_form": DIRECT_KEY_FORM, "direct_option": "A", "constant": "complete", "keys": [],
        "insertion_roles": ["breaking"], "symbols": null, "regularization_sha256": "0".repeat(64),
        "loop_normalisation": {"normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1"},
        "constant_flagged_groups": "no_flagged_group", "retained_constant_groups": [],
        "coloured_elements_clean": true, "record_level": "elements", "elements": [],
    });
    let stamp = admit_direct_member(&raw, "key_form").unwrap().expect("a direct member");
    let join = join_direct_stamps(&[stamp]).unwrap();
    let sum = direct_record("A", PARTIAL_CONSTANT, vec![key(0, 1)]);
    let rec = ClassRecord::read_chunk_sum(&sum, &join, ValueForm::Plain).unwrap();
    assert_eq!((rec.keys.len(), rec.keys[0].r, rec.keys[0].k), (1, 0, 1));
    let stamp = rec.header.direct.as_ref().expect("the join's class stamp");
    assert_eq!((stamp.option, stamp.constant), (DirectOptionLabel::A, DirectCertificate::Complete));
    // a final reader refuses the same document by name
    let e = ClassRecord::read_any(&sum, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("PartialClassRecord"), "{e}");
    // a sum whose constant is not `partial` (a class record's): refused by the chunk mode
    let whole = direct_record("A", "complete", vec![key(0, 1)]);
    let e = ClassRecord::read_chunk_sum(&whole, &join, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("ClassStampMismatch") && e.contains("partial"), "{e}");
    // a `/1` document: not a direct class document
    let e = ClassRecord::read_chunk_sum(&tagged_record(), &join, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("NotADirectClassDocument"), "{e}");
}

/// A direct class record's header states its external space, read into the header and the record's form; an unknown
/// spelling is refused by name; a TAGGED header stating one is refused by the strict reader (an unknown key); the
/// tagged writer refuses a header carrying one.
#[test]
fn a_direct_class_header_carries_its_external_space() {
    use feynkit_renorm::direct::{EXTERNAL_SPACE_FIELD, ExternalSpace};
    use feynkit_renorm::networks::formats::{ClassRecord, ValueForm};
    let mut four = direct_record("A", "complete", vec![key(0, 1)]);
    four["header"][EXTERNAL_SPACE_FIELD] = json!("four_dimensional");
    let rec = ClassRecord::read_any(&four, ValueForm::Plain).unwrap();
    assert_eq!(rec.header.external_space, Some(ExternalSpace::FourDimensional));
    assert_eq!(rec.header.form().space(), Some(ExternalSpace::FourDimensional));
    // none stated: the record states none (the direct step's rules decide it)
    let none = ClassRecord::read_any(&direct_record("A", "complete", vec![key(0, 1)]), ValueForm::Plain).unwrap();
    assert_eq!((none.header.external_space, none.header.form().space()), (None, None));
    let mut bad = four.clone();
    bad["header"][EXTERNAL_SPACE_FIELD] = json!("four-dimensional");
    let e = ClassRecord::read_any(&bad, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("UnknownExternalSpace"), "{e}");
    let mut tagged = tagged_record();
    tagged["header"][EXTERNAL_SPACE_FIELD] = json!("four_dimensional");
    let e = ClassRecord::read_any(&tagged, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains(EXTERNAL_SPACE_FIELD), "{e}");
    let mut t = ClassRecord::read(&tagged_record(), ValueForm::Plain).unwrap();
    t.header.external_space = Some(ExternalSpace::FourDimensional);
    assert!(t.to_json().unwrap_err().to_string().starts_with("StampedClassRecordNotWritten"));
}
