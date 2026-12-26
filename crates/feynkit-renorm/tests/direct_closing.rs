//! `feynkit_renorm::direct_closing` through its public API: the order-`l` direct store's shape and its admission
//! at the consuming order (checks 0-9 in their order). Check 9 runs on the certified prune. Every refusal is
//! asserted BY NAME (`DirectClosingError::name`), on the smallest input that reaches it.
//!
//! Fixture: the order-1 counterterms `deltaS1` (pole), `DeltaS1` of the verified one-family target-2 store
//! (`tests/fixtures/multiplet/sm_one_family_store_T2_verified.json.gz`, a tagged B* store), placed into a direct
//! order-1 store of target 2 with its source `a1` computed by `direct_sources::sources_a` (the store is then
//! consistent by construction; the plants break one thing each).

use std::io::Read as _;
use std::path::PathBuf;

use feynkit_renorm::{
    certificate::sha256_hex,
    direct::DirectOptionLabel,
    direct_closing::{self as dc, DirectClosingError},
    direct_sources::sources_a,
    functional::LocalFunctional,
    mu_ladder::order_l::LowerInput,
    spec::Model,
    store::{Bookkeeping, Normalisation, OrderStore, Role, StoreEntry},
    tree_side::with_loop_factor,
};
use serde_json::{Value, json};

fn model() -> Model {
    Model::builtin("sm_one_family").expect("model")
}

fn tagged(m: &Model) -> OrderStore {
    OrderStore::from_json(m, &tagged_text()).expect("the tagged store")
}

fn tagged_text() -> String {
    let raw = std::fs::read(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet/sm_one_family_store_T2_verified.json.gz"),
    )
    .expect("store fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    text
}

fn entry(name: &str, order: u32, role: Role, slots: Vec<((u32, i32), LocalFunctional)>) -> StoreEntry {
    StoreEntry::new(name, order, role, slots, "direct_closing test fixture").expect("entry")
}

/// The order-1 direct store's entries for `target`: `deltaS1`, `DeltaS1` from the tagged fixture, `a1` computed.
fn entries1(m: &Model, target: u32) -> Vec<StoreEntry> {
    let t = tagged(m);
    let ds = entry("deltaS1", 1, Role::CtSingular, vec![((0, -1), t.entry("deltaS1").unwrap().coefficient((0, -1)))]);
    let rs = entry("DeltaS1", 1, Role::CtFinite, vec![((0, 0), t.entry("DeltaS1").unwrap().coefficient((0, 0)))]);
    let mut base = OrderStore::new(m.name(), target).unwrap();
    base.add(ds.clone()).unwrap();
    base.add(rs.clone()).unwrap();
    // a test fixture is a non-closing entry: the not-carried scope, its producers' fields bound as `main` does
    let _bound = feynkit_renorm::certificate::bind_producers(&feynkit_renorm::certificate::engine_and_fit_window(0).expect("offset 0"));
    let a = feynkit_renorm::certificate::bd_prunes_not_carried("tests/direct_closing.rs:entries1", || {
        sources_a(m, &base, 1, target - 1)
    })
    .expect("a1");
    let slots = (0..target)
        .map(|n| ((0, n as i32), with_loop_factor(m, &a.get(n).unwrap(), 1).unwrap()))
        .collect();
    vec![ds, rs, entry("a1", 1, Role::Breaking, slots)]
}

/// The provenance of an order-`order` direct store, every key of the provenance (check 6 compares it
/// whole).
fn stamp(order: u32, target: u32) -> Value {
    let spaces: serde_json::Map<String, Value> = (1..=order).map(|j| (j.to_string(), json!("d_dimensional"))).collect();
    let mut p = json!({"producer": dc::PRODUCER, "order": order, "target": target, "value_form": dc::VALUE_FORM,
        "direct_option": "A", "binding": {"kind": feynkit_renorm::mu_ladder::binding::BindingKind::GateVerdictDirect.report_kind(), "pin": "7".repeat(64)}, "final": true,
        "prime_sampling": {"seed": 0, "prime_offset": 0, "default": true}, "external_space": spaces});
    if order >= 2 {
        for (k, c) in [("lower_store_sha256", "1"), ("producer_report_sha256", "2"), ("producer_report_pin", "3")] {
            p[k] = json!(c.repeat(64));
        }
    }
    p
}

/// The files of one lower chain: the store (with `prov`), the report (stamp, digest, fields), its pin.
struct Chain {
    store: PathBuf,
    report: PathBuf,
    pin: String,
}

impl Chain {
    fn input(&self) -> LowerInput<'_> {
        LowerInput {
            store: &self.store,
            producer: &self.report,
            producer_pin: &self.pin,
        }
    }
}

fn dir(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("direct_closing").join(name);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Writes a chain: `entries` into a store of `target` (DeltaS<j> Strict with the exact rule unless `norm` changes it),
/// provenance `prov`; the report from `stamp(order, target)` changed by `edit`.
fn write_chain(
    name: &str,
    m: &Model,
    target: u32,
    entries: Vec<StoreEntry>,
    prov: Value,
    norm: impl FnOnce(&mut OrderStore),
    edit: impl FnOnce(&mut Value),
) -> Chain {
    let d = dir(name);
    let mut s = OrderStore::new(m.name(), target).unwrap();
    for e in entries {
        let restoring = e.name.starts_with("DeltaS");
        let n = e.name.clone();
        let j: u32 = n.trim_start_matches("DeltaS").parse().unwrap_or(1);
        s.add(e).unwrap();
        if restoring {
            s.set_restoring_normalisation(&n, Normalisation::Strict).unwrap();
            s.set_restoring_rule(&n, &dc::rule_text(j)).unwrap();
        }
    }
    norm(&mut s);
    s.set_provenance(prov.clone());
    let text = s.to_native_json().unwrap();
    let store = d.join("store.json");
    std::fs::write(&store, &text).unwrap();
    let mut r = prov.clone();
    r["store"] = json!({"sha256": sha256_hex(text.as_bytes())});
    r["producer_fields"] = json!([998_244_353_u64, 1_000_000_007_u64]);
    r["provenance"] = prov;
    edit(&mut r);
    let bytes = serde_json::to_vec_pretty(&r).unwrap();
    let report = d.join("report.json");
    std::fs::write(&report, &bytes).unwrap();
    Chain {
        store,
        report,
        pin: sha256_hex(&bytes),
    }
}

fn good(name: &str, m: &Model) -> Chain {
    write_chain(name, m, 2, entries1(m, 2), stamp(1, 2), |_| {}, |_| {})
}

fn refused(r: Result<dc::AdmittedLower, DirectClosingError>) -> String {
    match r {
        Ok(_) => panic!("admitted; a refusal was expected"),
        Err(e) => e.name(),
    }
}

fn admit(m: &Model, c: &Chain, consumer: u32, target: u32) -> Result<dc::AdmittedLower, DirectClosingError> {
    dc::admit_lower(m, &c.input(), consumer, target, DirectOptionLabel::A, &[])
}

// ----------------------------------------------------------------------------------------- the shape

#[test]
fn the_shape_of_an_order_two_store_of_target_three() {
    let s = dc::store_shape(2, 3);
    let names: Vec<&str> = s.iter().map(|e| e.name.as_str()).collect();
    assert_eq!(names, ["deltaS1", "DeltaS1", "a1", "deltaS2", "DeltaS2", "a2"]);
    let a1 = &s[2];
    assert_eq!(a1.keys.iter().copied().collect::<Vec<_>>(), [(0, 0), (0, 1), (0, 2)]);
    assert_eq!(s[3].keys.iter().copied().collect::<Vec<_>>(), [(0, -2), (0, -1)]);
    assert!(s.iter().all(|e| e.bookkeeping == Bookkeeping::Common && e.vertex));
    // no a<T>
    assert!(!dc::store_shape(2, 2).iter().any(|e| e.name == "a2"));
    assert_eq!(dc::rule_text(2), feynkit_renorm::order_loop::d24_default_rule(2));
    assert!(dc::is_tagged_remainder("hatDelta1") && dc::is_tagged_remainder("deltaS1_eta"));
    assert!(!dc::is_tagged_remainder("deltaS1") && !dc::is_tagged_remainder("Errata"));
}

/// The names NOT built here: each name comes WITH its feature and a firing test; none is a variant.
/// `DirectRecordsInTaggedStep` stays the tagged door's own text
/// (`mu_ladder::order_l::refuse_direct_in_tagged_step`), out of this module's list.
const NOT_BUILT: [&str; 14] = [
    "OutOfNgSupport",
    "NgEvidenceMismatch",
    "SymbolicReaderOwed",
    "FlavourCovarianceFails",
    "NonHermitianRestoring",
    "RestoringUndecided",
    "RestoringReconstruction",
    "MultiplicityInOperator",
    "BreakingOutOfSupport",
    "NotStrict",
    "FlavourStructureMissing",
    "DirectRecordsInTaggedStep",
    "ReaderMismatch",
    "BasesSampling",
];

#[test]
fn every_refusal_name_of_section_ten_is_a_variant_or_listed_not_built() {
    // The composition's order cap is named `DirectAdmissionBeyondOrderThree`
    let section10 ="OrderOutsideTarget LowerProducerNotPinned LowerProducerNotThePin LowerStoreNotTheProducers \
        LowerProducerOrder LowerProducerTarget LowerProducerUnbound TaggedLowerStore LowerProducerNotDirectClosing \
        DirectLowerOptionMismatch LowerStoreTarget LowerStampMismatch TaggedRemainderInDirectStore LowerStoreWrongOrder \
        UnexpectedLowerEntry MissingLowerRecord MissingSource LowerEntryShape LowerKeySet LowerNormalisationNotStrict \
        SourceNotOfStore N1Fails OutOfNgSupport NgEvidenceMismatch ModelAdmission SymbolicModelAdmissionOwed \
        DirectAdmissionBeyondOrderThree EpsTermInSource SourceOneLegClassOwed OrderThreeTreeTermsOwed NoLowerStore \
        LowerAtOrderOne TaggedDataInDirectStep MixedForms OptionNotTheRecords IncompleteConstant \
        RunEvidenceMissing FlaggedConstant OneDeciderErasure ReceiptsNotInVerdict MixedExternalSpace \
        PhysicalOnlyOnGhostZero HattedInPhysicalOnly DirectBindingNotGateVerdict ProducerFieldsMissing ForeignSource \
        SourceAghClass DeltaSNotFourDimensional CountertermAghClass NonAdmittedConstant SymbolicSamplingCheckOwed \
        SymbolicSupportCheckOwed SymbolicReaderOwed PhysicalOnlyCarrierOwed AdmittedLowerMismatch ReaderMismatch \
        PublicationManifestMismatch ExactComparisonUnavailable ExternalSpaceUnattested WriterCertificatesOwed BasesSampling \
        MissingPoleFit NamedConstantInPole \
        NamedConstantInConstant PoleIdentityFails ConstantNotFitted HattedPartInConstant D4Fails SourceProjectionFails \
        FlavourCovarianceFails NoSolutionUnderN4 N1N3Obstruction ExistenceUntyped NonHermitianRestoring Anomaly \
        NotUnique RestoringUndecided RestoringReconstruction VerificationFails MultiplicityInOperator \
        BreakingOutOfSupport NotStrict FlavourStructureMissing SolveMatching ResidualFails DirectRecordsInTaggedStep \
        OutputNotEmpty";
    let names: Vec<&str> = section10.split_whitespace().collect();
    // the names not built, each NOT a variant
    for n in NOT_BUILT {
        assert!(names.contains(&n), "{n} is a section-10 name");
        assert!(!dc::REFUSAL_NAMES.contains(&n), "{n} is listed not built and is a variant");
    }
    let missing: Vec<&&str> =
        names.iter().filter(|n| !dc::REFUSAL_NAMES.contains(n) && !NOT_BUILT.contains(n)).collect();
    assert!(missing.is_empty(), "section-10 names neither a variant nor listed not built: {missing:?}");
    let e = DirectClosingError::TaggedLowerStore("x".into());
    assert_eq!(e.name(), "TaggedLowerStore");
    assert!(e.to_string().starts_with("TaggedLowerStore: "));
}

#[test]
fn the_model_identity_is_the_sha256_of_the_models_canonical_bytes() {
    // The identity an AdmittedLower binds is the sha256 of the model's canonical bytes, never of a derived `Debug` text
    let m = model();
    let bytes = dc::model_canonical_bytes(&m);
    assert_eq!(dc::model_identity(&m), sha256_hex(&bytes));
    assert_ne!(dc::model_identity(&m), sha256_hex(format!("{:?}", m.spec()).as_bytes()));
    // canonical JSON (its canonical form is itself) of the specification's fields
    let v: Value = serde_json::from_slice(&bytes).expect("JSON");
    assert_eq!(feynkit_renorm::index_model::canonical_json_bytes(&v), bytes);
    let mut keys: Vec<&str> = v.as_object().expect("an object").keys().map(String::as_str).collect();
    keys.sort_unstable();
    assert_eq!(
        keys,
        ["fermions", "gauge", "gauge_fixing", "generations", "name", "parameters", "potential", "regularisation",
            "scalars", "yukawa"]
    );
    assert_eq!((v["name"].as_str(), v["generations"].as_u64()), (Some("sm_one_family"), Some(1)));
    // the same model loaded again: the same bytes; another model: another identity
    assert_eq!(dc::model_canonical_bytes(&model()), bytes);
    assert_ne!(dc::model_identity(&Model::builtin("sm").expect("sm")), dc::model_identity(&m));
}

// ----------------------------------------------------------------------------------------- checks 0-9

#[test]
fn check_0_refuses_outside_the_target_before_anything_is_read() {
    let m = model();
    let nowhere = PathBuf::from("/nonexistent/direct_closing/never_read");
    let input = LowerInput {
        store: &nowhere,
        producer: &nowhere,
        producer_pin: "",
    };
    for (c, t) in [(3, 2), (1, 2), (0, 3), (4, 3)] {
        let e = dc::admit_lower(&m, &input, c, t, DirectOptionLabel::A, &[]).unwrap_err();
        assert_eq!(e.name(), "OrderOutsideTarget", "(c, T) = ({c}, {t}): {e}");
    }
}

#[test]
fn checks_1_and_2_read_each_file_against_its_digest_first() {
    let m = model();
    let c = good("c12", &m);
    let unpinned = LowerInput {
        store: &c.store,
        producer: &c.report,
        producer_pin: "",
    };
    let e = dc::admit_lower(&m, &unpinned, 2, 2, DirectOptionLabel::A, &[]).unwrap_err();
    assert_eq!(e.name(), "LowerProducerNotPinned");
    let wrong = "0".repeat(64);
    let e = dc::admit_lower(
        &m,
        &LowerInput {
            producer_pin: &wrong,
            ..c.input()
        },
        2,
        2,
        DirectOptionLabel::A,
        &[],
    )
    .unwrap_err();
    assert_eq!(e.name(), "LowerProducerNotThePin");
    let gone = c.report.with_extension("absent");
    let e = dc::admit_lower(
        &m,
        &LowerInput {
            producer: &gone,
            ..c.input()
        },
        2,
        2,
        DirectOptionLabel::A,
        &[],
    )
    .unwrap_err();
    assert_eq!(e.name(), "LowerProducerUnreadable");
    // the store's bytes changed after the report was written
    let mut text = std::fs::read_to_string(&c.store).unwrap();
    text.push('\n');
    std::fs::write(&c.store, text).unwrap();
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerStoreNotTheProducers");
    std::fs::remove_file(&c.store).unwrap();
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerStoreUnreadable");
}

#[test]
fn the_report_form_and_check_4() {
    let m = model();
    let es = || entries1(&m, 2);
    let c = write_chain("form", &m, 2, es(), stamp(1, 2), |_| {}, |r| r["provenance"]["final"] = json!("yes"));
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerProducerMalformed");
    let c = write_chain("order", &m, 2, es(), stamp(1, 2), |_| {}, |r| r["order"] = json!(2));
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerProducerOrder");
    // S2(A, 2) at (c, T) = (3, 3): a target-two store never feeds a target-three chain
    let c = write_chain("target", &m, 2, es(), stamp(2, 2), |_| {}, |_| {});
    assert_eq!(refused(admit(&m, &c, 3, 3)), "LowerProducerTarget");
    let c = write_chain("unbound", &m, 2, es(), stamp(1, 2), |_| {}, |r| {
        r["binding"]["kind"] = json!(feynkit_renorm::mu_ladder::binding::BindingKind::RehearsalIndex.report_kind());
        r["provenance"]["final"] = json!(false);
        r.as_object_mut().unwrap().remove("producer_fields");
    });
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerProducerUnbound");
    // revisions 13, 14: a tagged gate verdict (`/2`) never binds a direct chain
    let c = write_chain("tagged_kind", &m, 2, es(), stamp(1, 2), |_| {}, |r| {
        r["binding"]["kind"] = json!(feynkit_renorm::mu_ladder::binding::BindingKind::GateVerdict.report_kind());
    });
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerProducerUnbound");
    // The kind is read from the BOUND copy (provenance.binding, the one the store repeats); a direct kind only at
    // the unbound top level over a rehearsal-bound chain read as final is refused
    let mut rehearsal = stamp(1, 2);
    rehearsal["binding"]["kind"] = json!(feynkit_renorm::mu_ladder::binding::BindingKind::RehearsalIndex.report_kind());
    let c = write_chain("unbound_copy", &m, 2, es(), rehearsal, |_| {}, |r| {
        r["binding"]["kind"] = json!(feynkit_renorm::mu_ladder::binding::BindingKind::GateVerdictDirect.report_kind());
    });
    let e = admit(&m, &c, 2, 2).unwrap_err();
    assert_eq!(e.name(), "LowerProducerUnbound", "{e}");
    // the bound copy direct, the top level another pin: two bindings in one chain
    let c = write_chain("two_bindings", &m, 2, es(), stamp(1, 2), |_| {}, |r| r["binding"]["pin"] = json!("8".repeat(64)));
    let e = admit(&m, &c, 2, 2).unwrap_err();
    assert_eq!(e.name(), "LowerProducerUnbound", "{e}");
    assert!(e.detail().contains("top-level binding"), "{e}");
}

#[test]
fn checks_3_and_5_the_stamp_the_producer_and_the_option_before_any_producer_field() {
    let m = model();
    // the tagged (B*) store itself, gate-bound, without producer fields: TaggedLowerStore, never ProducerFieldsMissing
    let d = dir("tagged");
    let text = tagged_text();
    std::fs::write(d.join("store.json"), &text).unwrap();
    let report = json!({"order": 1, "target": 2, "store": {"sha256": sha256_hex(text.as_bytes())},
        "binding": {"kind": "gate verdict"}, "provenance": {"final": true}});
    let bytes = serde_json::to_vec(&report).unwrap();
    std::fs::write(d.join("report.json"), &bytes).unwrap();
    let c = Chain {
        store: d.join("store.json"),
        report: d.join("report.json"),
        pin: sha256_hex(&bytes),
    };
    assert_eq!(refused(admit(&m, &c, 2, 2)), "TaggedLowerStore");
    // The retained form: the stamp under `direct`, another producer, its target its own order (so the target comparison
    // would refuse first if it came first), no producer fields
    let mut prov = stamp(1, 1);
    prov["producer"] = json!("direct_driver");
    let c = write_chain("r_artifact", &m, 2, entries1(&m, 2), prov, |_| {}, |r| {
        r["direct"] = json!({"value_form": dc::VALUE_FORM});
        r.as_object_mut().unwrap().remove("value_form");
        r.as_object_mut().unwrap().remove("producer_fields");
    });
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerProducerNotDirectClosing");
    let c = good("option", &m);
    let e = dc::admit_lower(&m, &c.input(), 2, 2, DirectOptionLabel::C, &[]).unwrap_err();
    assert_eq!(e.name(), "DirectLowerOptionMismatch");
}

#[test]
fn check_6_the_store_target_and_the_stamps() {
    let m = model();
    // a store of target 3 under a target-2 stamp
    let c = write_chain("store_target", &m, 3, entries1(&m, 2), stamp(1, 2), |_| {}, |_| {});
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerStoreTarget");
    // the report's one binding (top level and provenance, check 4) is not the store's
    let c = write_chain("stamps", &m, 2, entries1(&m, 2), stamp(1, 2), |_| {}, |r| {
        r["binding"]["pin"] = json!("8".repeat(64));
        r["provenance"]["binding"]["pin"] = json!("8".repeat(64));
    });
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerStampMismatch");
    // The WHOLE provenance, not six fields; the step would use the store's space while finality comes from the
    // report
    let c = write_chain("space", &m, 2, entries1(&m, 2), stamp(1, 2), |_| {}, |r| {
        r["provenance"]["external_space"] = json!({"1": "four_dimensional"});
    });
    let e = admit(&m, &c, 2, 2).unwrap_err();
    assert_eq!(e.name(), "LowerStampMismatch", "{e}");
    assert!(e.detail().contains("external_space"), "{e}");
    let c = write_chain("sampling", &m, 2, entries1(&m, 2), stamp(1, 2), |_| {}, |r| {
        r["provenance"]["prime_sampling"]["seed"] = json!(1);
    });
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerStampMismatch");
    // all required: absent from both (equal), still refused
    let mut bare = stamp(1, 2);
    bare.as_object_mut().unwrap().remove("prime_sampling");
    let c = write_chain("bare", &m, 2, entries1(&m, 2), bare, |_| {}, |_| {});
    let e = admit(&m, &c, 2, 2).unwrap_err();
    assert_eq!(e.name(), "LowerStampMismatch", "{e}");
    assert!(e.detail().contains("lacks prime_sampling"), "{e}");
    let mut spaces = stamp(1, 2);
    spaces["external_space"] = json!({"1": "d_dimensional", "2": "d_dimensional"});
    let c = write_chain("spaces", &m, 2, entries1(&m, 2), spaces, |_| {}, |_| {});
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerStampMismatch");
    // the report's own keys (the seal's outcome, the step's inputs_allow_final) are not the store's
    let c = write_chain("sealed", &m, 2, entries1(&m, 2), stamp(1, 2), |_| {}, |r| {
        r["provenance"]["inputs_allow_final"] = json!(true);
        r["provenance"]["outcome"] = json!("step: store written, checks passed");
    });
    // (past check 6: admitted; check 9 runs on the certified prune merge)
    admit(&m, &c, 2, 2).expect("the report's own keys are not the store's: admitted");
    let d = dir("malformed");
    let bad = b"{\"header\": {\"provenance\": {\"value_form\": \"bmhv_direct/1\", \"producer\": \"direct_closing\", \"direct_option\": \"A\"}}, \"entries\": 7}";
    std::fs::write(d.join("store.json"), bad).unwrap();
    let mut r = stamp(1, 2);
    r["store"] = json!({"sha256": sha256_hex(bad)});
    r["provenance"] = stamp(1, 2);
    let bytes = serde_json::to_vec(&r).unwrap();
    std::fs::write(d.join("report.json"), &bytes).unwrap();
    let c = Chain {
        store: d.join("store.json"),
        report: d.join("report.json"),
        pin: sha256_hex(&bytes),
    };
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerStoreMalformed");
}

#[test]
fn checks_7_and_8_the_names_and_the_exact_shape() {
    let m = model();
    let t = tagged(&m);
    let with = |name: &str, extra: StoreEntry| {
        let mut es = entries1(&m, 2);
        es.push(extra);
        write_chain(name, &m, 2, es, stamp(1, 2), |_| {}, |_| {})
    };
    let hat = t.entry("hatDelta1").unwrap().clone();
    assert_eq!(refused(admit(&m, &with("remainder", hat), 2, 2)), "TaggedRemainderInDirectStore");
    let two = entry("deltaS2", 2, Role::CtSingular, vec![((0, -1), LocalFunctional::default())]);
    assert_eq!(refused(admit(&m, &with("wrong_order", two), 2, 2)), "LowerStoreWrongOrder");
    let s0 = t.entry("S0").unwrap().clone();
    assert_eq!(refused(admit(&m, &with("unexpected", s0), 2, 2)), "UnexpectedLowerEntry");
    let without = |name: &str, drop: &str| {
        let es: Vec<StoreEntry> = entries1(&m, 2).into_iter().filter(|e| e.name != drop).collect();
        write_chain(name, &m, 2, es, stamp(1, 2), |_| {}, |_| {})
    };
    assert_eq!(refused(admit(&m, &without("no_DeltaS1", "DeltaS1"), 2, 2)), "MissingLowerRecord");
    assert_eq!(refused(admit(&m, &without("no_a1", "a1"), 2, 2)), "MissingSource");
    let changed = |name: &str, f: &dyn Fn(&mut StoreEntry)| {
        let mut es = entries1(&m, 2);
        for e in &mut es {
            if e.name == "a1" {
                f(e);
            }
        }
        write_chain(name, &m, 2, es, stamp(1, 2), |_| {}, |_| {})
    };
    assert_eq!(refused(admit(&m, &changed("bookkeeping", &|e| e.bookkeeping = Bookkeeping::A), 2, 2)), "LowerEntryShape");
    assert_eq!(refused(admit(&m, &changed("vertex", &|e| e.vertex = false), 2, 2)), "LowerEntryShape");
    // an (0, n) beyond T - j
    assert_eq!(
        refused(admit(&m, &changed("extra_key", &|e| {
            e.laurent.insert((0, 2), LocalFunctional::default());
        }), 2, 2)),
        "LowerKeySet"
    );
    assert_eq!(
        refused(admit(&m, &changed("missing_key", &|e| {
            e.laurent.remove(&(0, 1));
        }), 2, 2)),
        "LowerKeySet"
    );
    let c = write_chain("relaxed", &m, 2, entries1(&m, 2), stamp(1, 2), |s| {
        s.set_restoring_normalisation("DeltaS1", Normalisation::Relaxed(vec!["N4".into()])).unwrap();
    }, |_| {});
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerNormalisationNotStrict");
    let c = write_chain("rule", &m, 2, entries1(&m, 2), stamp(1, 2), |s| {
        s.set_restoring_rule("DeltaS1", &dc::rule_text(2)).unwrap();
    }, |_| {});
    assert_eq!(refused(admit(&m, &c, 2, 2)), "LowerNormalisationNotStrict");
}

#[test]
fn step_4b_b_the_producer_fields_are_read_after_check_8() {
    let m = model();
    let c = write_chain("no_fields", &m, 2, entries1(&m, 2), stamp(1, 2), |_| {}, |r| {
        r.as_object_mut().unwrap().remove("producer_fields");
    });
    assert_eq!(refused(admit(&m, &c, 2, 2)), "ProducerFieldsMissing");
    // a malformed store without fields: the store's own refusal, not the fields'
    let es: Vec<StoreEntry> = entries1(&m, 2).into_iter().filter(|e| e.name != "a1").collect();
    let c = write_chain("no_fields_no_a1", &m, 2, es, stamp(1, 2), |_| {}, |r| {
        r.as_object_mut().unwrap().remove("producer_fields");
    });
    assert_eq!(refused(admit(&m, &c, 2, 2)), "MissingSource");
}

#[test]
fn in_production_check_9_admits_on_the_certified_prune_after_8b() {
    // Check 9's recomputation reaches Brst::bd_image inside the collector; the honest store is admitted in
    // production (before the merge: `CertifiedPruneOwed`, refused at the call)
    let m = model();
    let c = good("pass", &m);
    admit(&m, &c, 2, 2).expect("check 9 passes on the certified prune");
    // 8b is decided before: DeltaS1 plus the evanescent remainder hatDelta1[0] (hatted objects) refuses by its name
    let t = tagged(&m);
    let hat = t.entry("hatDelta1").unwrap().coefficient((0, 0));
    let mut es = entries1(&m, 2);
    for e in &mut es {
        if e.name == "DeltaS1" {
            let f = e.laurent[&(0, 0)].clone();
            e.laurent.insert((0, 0), LocalFunctional::integrate(f.density() + hat.density()).unwrap());
        }
    }
    let c = write_chain("hatted_plant", &m, 2, es, stamp(1, 2), |_| {}, |_| {});
    assert_eq!(refused(admit(&m, &c, 2, 2)), "DeltaSNotFourDimensional");
}
