//! Unit tests of the step's reading: every refusal by name, in the order of the checks. Those that need no file run on
//! the pure functions; the order of steps 0 and 2 (nothing read, then the binding's kind and option before the plan)
//! runs on `read_step` itself.

use std::path::Path;

use serde_json::{Value, json};

use super::*;
use crate::direct::DirectCertificate::{Complete, NotRequested};
use crate::direct::DirectOptionLabel::{A, C};
use crate::mu_ladder::binding::{
    ColouredElements, ConstantCategories, Coverage, DIRECT_RUN_EVIDENCE_SCHEMA, ErasedGroup, ErasureIdentity,
    OptionCCounters, Receipts, RunBindings, VERDICT_FORMAT, test_direct_verdict, test_run,
};

/// An erased group with `deciders` and the identity of its erasure: two full commits, the second decider's and the
/// side file's sha256, its terms' sha256.
fn erased(group: &str, deciders: &[(&str, &str)]) -> ErasedGroup {
    ErasedGroup {
        group: group.into(),
        terms_sha256: Some("a".repeat(64)),
        deciders: deciders.iter().map(|(d, o)| ((*d).to_owned(), (*o).to_owned())).collect(),
        identity: Some(ErasureIdentity {
            engine_commit: "5555555555555555555555555555555555555555".into(),
            contraction_tool_commit: "6666666666666666666666666666666666666666".into(),
            second_decider_sha256: "1111111111111111111111111111111111111111111111111111111111111111".into(),
            side_file_sha256: "2222222222222222222222222222222222222222222222222222222222222222".into(),
        }),
        gate: None,
    }
}

/// The two named deciders, both `zero`.
const BOTH_ZERO: [(&str, &str); 2] = [("exact_reduction", "zero"), ("second_decider", "zero")];

const FULL: Option<ExternalSpace> = Some(ExternalSpace::DDimensional);
const PHYSICAL: Option<ExternalSpace> = Some(ExternalSpace::FourDimensional);

pub(in crate::direct_closing) fn model() -> Model {
    Model::builtin("sm_one_family").expect("model")
}

fn nowhere() -> &'static Path {
    Path::new("/nonexistent/dc_step_unit")
}

pub(in crate::direct_closing) fn inputs<'a>(m: &'a Model, bytes: &'a [u8], pin: &'a str, l: u32, t: u32, option: DirectOptionLabel) -> DirectStepInputs<'a> {
    DirectStepInputs {
        model: m,
        model_file: nowhere(),
        classes_dir: nowhere(),
        bases: BasesPaths {
            counterterm: nowhere().into(),
            breaking: nowhere().into(),
            singular: nowhere().into(),
        },
        class_bases: nowhere(),
        order: l,
        target: t,
        option,
        lower: None,
        plan_file: nowhere(),
        row_form: "unit",
        binding: BindingInput { bytes, pin },
        component_model: None,
        publication: None,
        provisional: false,
        admission_only: true,
        sampling: Sampling::default(),
        bases_dir: None,
        stage_scope: Default::default(),
        model_admission: None,
        joined: None,
    }
}

pub(in crate::direct_closing) fn refused(inp: &DirectStepInputs<'_>) -> Refused {
    let _serial = super::super::serial();
    match read_step(inp) {
        Err(r) => r,
        Ok(_) => panic!("read_step passed on a unit input"),
    }
}

pub(in crate::direct_closing) fn pinned(v: &Value) -> (Vec<u8>, String) {
    let bytes = serde_json::to_vec(v).unwrap();
    let pin = certificate::sha256_hex(&bytes);
    (bytes, pin)
}

#[test]
fn step_0_refuses_the_order_before_anything_is_read() {
    let m = model();
    // no pin: had the binding been read, it would refuse BindingNotPinned
    for (l, t, name) in [(0, 2, "OrderOutsideTarget"), (3, 2, "OrderOutsideTarget")] {
        let r = refused(&inputs(&m, b"never read", "", l, t, A));
        assert_eq!(r.refusal.name(), name, "({l}, {t}): {}", r.refusal);
        assert!(r.evidence.get("binding").is_none(), "nothing is read before step 0");
        assert_eq!(r.evidence["order"], json!(l));
    }
}

/// Step 0 no longer refuses an order-3 step; it is read (the binding at step 2, then the plan) and its closing is
/// refused after the reading (`closing::tree_terms_reviewed`).
#[test]
fn an_order_three_step_passes_step_0_and_is_read() {
    let m = model();
    // no pin: step 0 passes, step 2 reads the binding and refuses it by name
    let r = refused(&inputs(&m, b"never read", "", 3, 3, A));
    assert_eq!(r.refusal.name(), "BindingNotPinned", "{}", r.refusal);
    assert_eq!(r.evidence["order"], json!(3));
    // a passing direct verdict of the run's option is admitted at order 3; the reading goes on to the plan (not there)
    let (b, p) = pinned(&test_direct_verdict(&evidence()));
    let r = refused(&inputs(&m, &b, &p, 3, 3, A));
    assert_eq!(r.refusal.name(), "Layer", "{}", r.refusal);
    assert!(r.refusal.detail().contains("PlanUnreadable"), "{}", r.refusal);
    assert_eq!(r.evidence["binding"]["pin"], json!(p), "the binding is in the evidence");
}

#[test]
fn step_2_takes_only_a_passing_direct_verdict_of_the_runs_option_before_the_plan() {
    let m = model();
    // a tagged gate verdict (/2)
    let (b, p) = pinned(&json!({
        "format": VERDICT_FORMAT, "verdict": "pass", "refusals_total": 0, "refusals": [], "refusals_by_name": {},
        "plan_sha256": "a".repeat(64),
        "classes": [{"id": "B_gh_B", "status": "generated", "class_record_sha256": "b".repeat(64)}],
    }));
    let r = refused(&inputs(&m, &b, &p, 2, 2, A));
    assert_eq!(r.refusal.name(), "DirectBindingNotGateVerdict", "{}", r.refusal);
    assert_eq!(r.evidence["binding"]["pin"], json!(p));
    // the rehearsal index at order 1 (admitted by the binding, refused by the direct step)
    let (b, p) = pinned(&json!({"groups": [{"id": "B_gh_B", "state": "done", "sha256": "b".repeat(64)}]}));
    let r = refused(&inputs(&m, &b, &p, 1, 2, A));
    assert_eq!(r.refusal.name(), "DirectBindingNotGateVerdict", "{}", r.refusal);
    // a passing direct verdict of option A for a run configured with option C
    let (b, p) = pinned(&test_direct_verdict(&evidence()));
    let r = refused(&inputs(&m, &b, &p, 2, 2, C));
    assert_eq!(r.refusal.name(), "DirectBindingOptionMismatch", "{}", r.refusal);
    assert!(r.refusal.detail().contains("option A") && r.refusal.detail().contains("with C"), "{}", r.refusal);
    // of the run's option: only now is the plan read (it is not there: the plan's own refusal)
    let r = refused(&inputs(&m, &b, &p, 2, 2, A));
    assert_eq!(r.refusal.name(), "Layer", "{}", r.refusal);
    assert!(r.refusal.detail().contains("PlanUnreadable"), "{}", r.refusal);
}

// ---------------------------------------------------------------------------------------------- step 3: the forms

fn rec(class: &str, ghost: i32, constant: DirectCertificate, space: Option<ExternalSpace>) -> RecordForm {
    RecordForm {
        class: class.split(' ').map(str::to_owned).collect(),
        ghost,
        form: DataForm::Direct {
            option: A,
            constant,
            space,
        },
        hatted: Vec::new(),
    }
}

#[test]
fn step_3_the_forms_and_the_external_space_are_refused_by_name() {
    let fixture = Carrier::Fixture;
    let g0 = rec("A A", 0, NotRequested, FULL);
    let g1 = rec("B gh_B", 1, Complete, PHYSICAL);
    // the legitimate run: ghost zero full beside ghost one physical-only (fixture carrier)
    let ok = admit_forms(&[g0.clone(), g1.clone()], A, fixture).expect("full ghost zero, physical-only ghost one");
    assert_eq!(ok.ghost_one, PHYSICAL);
    assert_eq!(ok.report["ghost_one"]["external_space"], json!("four_dimensional"));
    let name = |records: &[RecordForm], option, carrier| admit_forms(records, option, carrier).unwrap_err().name();
    // a tagged record
    let mut tagged = g0.clone();
    tagged.form = DataForm::Tagged;
    assert_eq!(name(&[tagged, g1.clone()], A, fixture), "TaggedDataInDirectStep");
    // records of another option than the run's
    assert_eq!(name(&[g0.clone(), g1.clone()], C, fixture), "OptionNotTheRecords");
    // a certificate of another ghost number: the layer's name
    let e = admit_forms(&[g0.clone(), rec("B gh_B", 1, NotRequested, PHYSICAL)], A, fixture).unwrap_err();
    assert_eq!(e.name(), "Layer");
    assert!(e.detail().contains("CertificateGhostMismatch"), "{e}");
    // an unattested record (what the reader of this tree gives every record)
    assert_eq!(name(&[rec("A A", 0, NotRequested, None), g1.clone()], A, Carrier::Reader), "ExternalSpaceUnattested");
    assert_eq!(name(&[g0.clone(), rec("B gh_B", 1, Complete, None)], A, fixture), "ExternalSpaceUnattested");
    // a physical-only ghost-zero record
    assert_eq!(name(&[rec("A A", 0, NotRequested, PHYSICAL), g1.clone()], A, fixture), "PhysicalOnlyOnGhostZero");
    // two spaces within ghost one (run-wide)
    assert_eq!(name(&[g0.clone(), g1.clone(), rec("B B gh_B", 1, Complete, FULL)], A, fixture), "MixedExternalSpace");
    // physical-only ghost one through the reader: carried, read like the fixture's, with every guard above
    // still refusing through the reader
    let through_reader = admit_forms(&[g0.clone(), g1.clone()], A, Carrier::Reader).expect("physical-only ghost one");
    assert_eq!(through_reader.ghost_one, PHYSICAL);
    assert_eq!(name(&[rec("A A", 0, NotRequested, PHYSICAL), g1.clone()], A, Carrier::Reader), "PhysicalOnlyOnGhostZero");
    assert_eq!(
        name(&[g0.clone(), g1.clone(), rec("B B gh_B", 1, Complete, FULL)], A, Carrier::Reader),
        "MixedExternalSpace"
    );
    // full ghost one through the reader: the real runs
    let full = admit_forms(&[g0.clone(), rec("B gh_B", 1, Complete, FULL)], A, Carrier::Reader).expect("full");
    assert_eq!(full.ghost_one, FULL);
    // a hatted head in a physical-only record's key text; the same head in a full record is read
    let mut hatted = g1.clone();
    hatted.hatted = vec!["ghat"];
    let e = admit_forms(&[g0.clone(), hatted], A, fixture).unwrap_err();
    assert_eq!(e.name(), "HattedInPhysicalOnly");
    assert!(e.detail().contains("B gh_B (ghat)"), "{e}");
    let mut full_hatted = rec("B gh_B", 1, Complete, FULL);
    full_hatted.hatted = vec!["ghat"];
    admit_forms(&[g0, full_hatted], A, fixture).expect("a full record may hold hatted heads");
}

#[test]
fn the_hatted_heads_are_read_from_the_key_text() {
    let doc = json!({"keys": [{"by_invariant": [{"value": "x*ghat(1,2)"}, {"value": "y*gammahat(3)*PiHat(1)"}]},
        {"by_invariant": [{"value": "gbar(1,2)*p(1)"}]}]});
    assert_eq!(hatted_heads(&doc), vec!["PiHat", "gammahat", "ghat"]);
    assert!(hatted_heads(&json!({"keys": [{"by_invariant": [{"value": "gbar(1,2)"}]}]})).is_empty());
    assert_eq!(evidence_refusal("RunEvidenceMalformed: x".into()).name(), "RunEvidenceMissing");
}

/// A record's text with the header's form fields only (`typed_forms` reads nothing else).
fn header_only(form: &str, fields: &[(&str, &str)]) -> (String, String) {
    let mut h = json!({"value_form": form, "class": "B_gh_B"});
    for (k, v) in fields {
        h[*k] = json!(v);
    }
    ("r.json".to_owned(), json!({"header": h}).to_string())
}

#[test]
fn step_3_the_run_forms_are_typed_never_read_from_a_text() {
    // The names come from the typed forms of the headers, never from the reader's text
    let d = |o: &str, c: &str| header_only(crate::direct::DIRECT_KEY_FORM, &[("direct_option", o), ("constant", c)]);
    let tagged = header_only("dirac_basis/1", &[]);
    typed_forms(&[d("A", "complete"), d("A", "not_requested")]).expect("one run");
    typed_forms(&[tagged.clone(), tagged.clone()]).expect("tagged only: admit_forms refuses it by its own name");
    let name = |r: &[(String, String)]| typed_forms(r).unwrap_err().name();
    assert_eq!(name(&[d("A", "complete"), tagged.clone()]), "MixedForms");
    assert_eq!(name(&[d("A", "complete"), d("C", "complete")]), "MixedForms");
    assert_eq!(name(&[d("A", "complete"), d("A", "incomplete")]), "IncompleteConstant");
    assert_eq!(name(&[d("A", "incomplete")]), "IncompleteConstant");
    // a one-chunk sum (`partial`) is refused by the name
    let e = typed_forms(&[d("A", "complete"), d("A", "partial")]).unwrap_err().to_string();
    assert!(e.contains("PartialClassRecord"), "{e}");
    // a TEXT naming a refusal is not a refusal: a record whose class name spells one is one run
    let spelled = (
        "MixedKeyForms: IncompleteConstant".to_owned(),
        json!({"header": {"value_form": crate::direct::DIRECT_KEY_FORM, "direct_option": "A", "constant": "complete",
            "class": "MixedKeyForms: IncompleteConstant MixedExternalSpace:"}})
        .to_string(),
    );
    typed_forms(&[spelled, d("A", "complete")]).expect("names are typed");
    // a header it cannot read is left to the reader
    typed_forms(&[d("B", "complete"), d("A", "complete")]).expect("an unknown option is the reader's refusal");
}

// -------------------------------------------------------------------------------------------- step 4: the evidence

/// The class of a fixture graph by its ghost number (the model gives `B_gh_B` ghost one, `B_B` ghost zero).
fn class_of(ghost: u8) -> &'static str {
    if ghost == 1 { "B_gh_B" } else { "B_B" }
}

fn graph(name: &str, ghost: u8, loops: u32, ops: &[(&str, u32)], breaking: u32, vertex_loop_orders: u32) -> GraphEligibility {
    GraphEligibility {
        class: class_of(ghost).into(),
        graph: name.into(),
        ghost,
        loops,
        operators: ops.iter().map(|(o, n)| ((*o).to_owned(), *n)).collect(),
        breaking,
        ct_singular: 0,
        vertex_loop_orders,
        eligible: true,
        refusal: None,
    }
}

/// A complete passing evidence of an order-2 run of option A, full ghost one.
pub(in crate::direct_closing) fn evidence() -> DirectRunEvidence {
    DirectRunEvidence {
        schema: DIRECT_RUN_EVIDENCE_SCHEMA.into(),
        run: Some(test_run()),
        raw_graphs: Some(Coverage { planned: 2, covered: 2 }),
        coloured_elements: Some(ColouredElements { lines: 3, clean: 3, unclean: 0, not_measured: 0 }),
        constants: Some(ConstantCategories { no_flagged_group: 3, flagged_all_resolved: 0, unresolved: 0 }),
        unresolved_groups: Some(Vec::new()),
        erased_groups: Some(vec![erased("g7", &BOTH_ZERO)]),
        receipts: Some(Receipts { report_sha256: "f".repeat(64), engine: true, chunk_sums: true, class_sums: true, passed: true }),
        option_c: None,
        eligibility: Some(vec![
            graph("g1", 1, 1, &[("S0", 2), ("DeltaS1", 1)], 1, 1),
            graph("g2", 0, 2, &[("S0", 4)], 0, 0),
        ]),
        ghost_one_external_space: Some("d_dimensional".into()),
        publication_manifest_sha256: None,
        replayed_from: None,
    }
}

/// The run's graph list of the fixture: the evidence's own rows, each class's ghost number by the model's
/// ([`class_of`]).
fn bound_of(ev: &DirectRunEvidence) -> RunGraphs {
    let mut b = RunGraphs::default();
    for g in ev.eligibility.as_deref().unwrap_or(&[]) {
        let ghost = u8::from(g.class == "B_gh_B");
        b.0.entry(g.class.clone()).or_insert_with(|| (ghost, BTreeSet::new())).1.insert(g.graph.clone());
    }
    // The bound headers carry exactly the evidence's retained proofs (no pole removal)
    for g in ev.erased_groups.as_deref().unwrap_or(&[]).iter().filter(|g| g.pole_removal().is_err()) {
        *b.1.entry(super::erased_key(g)).or_default() += 1;
    }
    b
}

/// The attestation of the direct records of `run`.
fn attestation(run: &RunBindings) -> Value {
    json!({"direct_option": run.option.label(), "plan_sha256": run.plan_sha256.as_str(),
        "barrier_sha256": run.barrier_sha256.as_str(), "outputs_digest": run.outputs_digest.as_str(), "run_id": run.run_id})
}

/// `admit_evidence` on the fixture's own inventory, attested for its run unless `attested` is false.
fn admit(ev: &DirectRunEvidence, attested: bool, option: DirectOptionLabel, space: Option<ExternalSpace>, carrier: Carrier) -> Res<Evidence> {
    let a = attestation(ev.run.as_ref().unwrap_or(&test_run()));
    admit_evidence(ev, attested.then_some(&a), option, 2, space, carrier, &bound_of(ev))
}

fn evidence_name(ev: &DirectRunEvidence, attested: bool, option: DirectOptionLabel) -> String {
    admit(ev, attested, option, FULL, Carrier::Reader).unwrap_err().name()
}

#[test]
fn step_4_the_run_evidence_is_required_for_the_runs_exact_inventory() {
    let ok = admit(&evidence(), true, A, FULL, Carrier::Reader).expect("a complete evidence");
    assert_eq!(ok.ghost_one, ExternalSpace::DDimensional);
    assert_eq!(ok.report["graphs_eligible"], json!(2));
    // every section absent: RunEvidenceMissing, never zero
    let cases: [(&str, fn(&mut DirectRunEvidence)); 7] = [
        ("raw graphs", |e| e.raw_graphs = None),
        ("coloured elements", |e| e.coloured_elements = None),
        ("constants", |e| e.constants = None),
        ("unresolved groups", |e| e.unresolved_groups = None),
        ("erased groups", |e| e.erased_groups = None),
        ("eligibility", |e| e.eligibility = None),
        ("declaration", |e| e.ghost_one_external_space = None),
    ];
    for (what, cut) in cases {
        let mut e = evidence();
        cut(&mut e);
        assert_eq!(evidence_name(&e, true, A), "RunEvidenceMissing", "{what}");
    }
    // the attestation of the direct records absent
    assert_eq!(evidence_name(&evidence(), false, A), "RunEvidenceMissing");
    // a coverage short of the plan
    let mut e = evidence();
    e.raw_graphs = Some(Coverage { planned: 2, covered: 1 });
    assert_eq!(evidence_name(&e, true, A), "RunEvidenceMissing");
    // option C needs its counters; with them (and an evidence and attestation of an option-C run) it passes
    let mut e = evidence();
    e.run = Some(RunBindings { option: C, ..test_run() });
    assert_eq!(evidence_name(&e, true, C), "RunEvidenceMissing");
    e.option_c = Some(OptionCCounters::default());
    admit(&e, true, C, FULL, Carrier::Reader).expect("option C with its counters");
    // an unresolved group
    let mut e = evidence();
    e.unresolved_groups = Some(vec!["g3".into()]);
    assert_eq!(evidence_name(&e, true, A), "FlaggedConstant");
    // an unresolved constant refuses; a resolved one is the seam-2 lift (its own test below)
    for (resolved, unresolved) in [(0, 1), (1, 1)] {
        let mut e = evidence();
        e.constants = Some(ConstantCategories { no_flagged_group: 2, flagged_all_resolved: resolved, unresolved });
        assert_eq!(evidence_name(&e, true, A), "FlaggedConstant", "resolved {resolved}, unresolved {unresolved}");
    }
    // an erased group with one decider's outcome, then with two that disagree
    let mut e = evidence();
    e.erased_groups = Some(vec![erased("g7", &[("exact_reduction", "zero")])]);
    assert_eq!(evidence_name(&e, true, A), "RunEvidenceMissing");
    let mut e = evidence();
    e.erased_groups = Some(vec![erased("g7", &[("exact_reduction", "zero"), ("second_decider", "nonzero")])]);
    assert_eq!(evidence_name(&e, true, A), "OneDeciderErasure");
    // the receipts: absent, failed, or not covering the class sums
    let mut e = evidence();
    e.receipts = None;
    assert_eq!(evidence_name(&e, true, A), "ReceiptsNotInVerdict");
    let cuts: [fn(&mut Receipts); 2] = [|r| r.passed = false, |r| r.class_sums = false];
    for cut in cuts {
        let mut e = evidence();
        cut(e.receipts.as_mut().unwrap());
        assert_eq!(evidence_name(&e, true, A), "ReceiptsNotInVerdict");
    }
}

#[test]
fn step_4_the_declared_space_is_the_records_and_physical_only_needs_its_carrier() {
    let mut e = evidence();
    e.ghost_one_external_space = Some("four_dimensional".into());
    // the declaration against step 3's ghost-one records
    let err = admit(&e, true, A, FULL, Carrier::Fixture).unwrap_err();
    assert_eq!(err.name(), "MixedExternalSpace");
    // a physical-only declaration through the reader: carried; against full records it is still
    // MixedExternalSpace
    assert_eq!(admit(&e, true, A, FULL, Carrier::Reader).unwrap_err().name(), "MixedExternalSpace");
    // an unreadable declaration is missing evidence
    let mut bad = evidence();
    bad.ghost_one_external_space = Some("FourDimensional".into());
    assert_eq!(evidence_name(&bad, true, A), "RunEvidenceMissing");
    // full ghost zero with EVERY ghost-one class proved empty: the ghost-one space is the verified declaration's
    let forms = admit_forms(&[rec("A A", 0, NotRequested, FULL)], A, Carrier::Fixture).expect("ghost zero only");
    assert_eq!(forms.ghost_one, None);
    let ev = admit(&e, true, A, forms.ghost_one, Carrier::Fixture).expect("declared physical-only");
    assert_eq!(ev.ghost_one, ExternalSpace::FourDimensional);
    assert_eq!(
        proved_empty_form(A, 1, ev.ghost_one),
        DataForm::Direct { option: A, constant: Complete, space: PHYSICAL }
    );
    assert_eq!(
        proved_empty_form(A, 0, ev.ghost_one),
        DataForm::Direct { option: A, constant: NotRequested, space: FULL }
    );
}

#[test]
fn step_4_foreign_source_names_the_graph_beside_a_legal_one_in_its_class() {
    assert_eq!(admitted_operators(1).into_iter().collect::<Vec<_>>(), ["Delta1", "S0"]);
    assert_eq!(admitted_operators(2).into_iter().collect::<Vec<_>>(), ["Delta1", "DeltaS1", "S0", "a1"]);
    // plant: the order-two ghost-one TREE with one a1 and one DeltaS1 meets the role counts and the order sum
    // and is refused by the loop range, even when the gate attested it eligible
    let tree = graph("t1", 1, 0, &[("a1", 1), ("DeltaS1", 1)], 1, 2);
    assert!(graph_eligibility(&tree, 2).unwrap_err().contains("0 loops outside 1..=2"));
    let mut e = evidence();
    e.eligibility.as_mut().unwrap().push(tree);
    e.raw_graphs = Some(Coverage { planned: 3, covered: 3 });
    let err = admit(&e, true, A, FULL, Carrier::Reader).unwrap_err();
    assert_eq!(err.name(), "ForeignSource");
    assert!(err.detail().contains("t1 in class B_gh_B") && !err.detail().contains("g1 in class"), "{err}");
    // an ordinary action pole as a loop vertex; a CtSingular vertex; a graph the gate itself refused
    let mut pole = graph("g3", 1, 1, &[("S0", 2), ("deltaS1", 1)], 1, 1);
    assert!(graph_eligibility(&pole, 2).unwrap_err().contains("deltaS1"));
    pole.operators = [("S0".to_owned(), 2), ("DeltaS1".to_owned(), 1)].into();
    pole.ct_singular = 1;
    assert!(graph_eligibility(&pole, 2).unwrap_err().contains("CtSingular 1"));
    let mut refused_by_gate = graph("g4", 0, 2, &[("S0", 4)], 0, 0);
    refused_by_gate.eligible = false;
    refused_by_gate.refusal = Some("its own reason".into());
    let mut e = evidence();
    e.eligibility = Some(vec![refused_by_gate]);
    e.raw_graphs = Some(Coverage { planned: 1, covered: 1 });
    let err = admit(&e, true, A, FULL, Carrier::Reader).unwrap_err();
    assert_eq!(err.name(), "ForeignSource");
    assert!(err.detail().contains("its own reason"), "{err}");
}

// ------------------------------------------------------------------------------------- steps 4b and 5 (structural)

#[test]
fn step_4b_the_steps_own_fields_are_the_context_and_the_engines_primes() {
    let with = |arithmetic: Value| json!({"header": {"class": "B_gh_B", "arithmetic": arithmetic}}).to_string();
    let engine_decl = crate::networks::formats::arithmetic_json();
    let rec = || with(engine_decl.clone());
    let records = vec![("a.json".to_owned(), rec()), ("b.json".to_owned(), rec())];
    let bases: BTreeMap<String, Option<Vec<u64>>> = [("B_gh_B".to_owned(), Some(vec![11]))].into();
    let (fields, report) = declared_fields(&[5, 7], &records, &bases).expect("stated");
    let n = usize::try_from(engine_decl["max_primes"].as_u64().unwrap()).unwrap();
    let engine: Vec<u64> = PrimeSequence::standard().take(n).map(|p| p.p()).collect();
    let mut want: Vec<u64> = engine.iter().copied().chain([5, 7, 11]).collect();
    want.sort_unstable();
    want.dedup();
    assert_eq!(fields, want);
    assert_eq!(report["engine"]["max_primes"], json!(n));
    assert_eq!(report["engine"]["primes"], json!(engine));
    assert_eq!(report["class_bases"]["primes"], json!([11]));
    // The declaration is compared EXACTLY with the engine's, typed; a text that quotes the engine's primes inside a
    // negated or a longer phrase, or another max_primes, is refused
    let text = engine_decl["text"].as_str().unwrap().to_owned();
    for (what, arithmetic) in [
        ("negated", json!({"text": format!("not {text}"), "max_primes": engine_decl["max_primes"]})),
        ("negated phrase", json!({"text": "not the primes of exact::PrimeSequence::standard", "max_primes": 8})),
        ("longer", json!({"text": format!("{text} (and other primes)"), "max_primes": engine_decl["max_primes"]})),
        ("max_primes", json!({"text": text.clone(), "max_primes": n + 1})),
        ("max_primes as text", json!({"text": text.clone(), "max_primes": n.to_string()})),
    ] {
        let planted = vec![("a.json".to_owned(), rec()), ("p.json".to_owned(), with(arithmetic))];
        let e = declared_fields(&[5], &planted, &bases).unwrap_err();
        assert_eq!(e.name(), "ProducerFieldsMissing", "{what}: {e}");
        assert!(e.detail().starts_with("p.json:"), "{what}: {e}");
    }
    // a record that does not state its primes
    let mut more = records.clone();
    more.push(("c.json".to_owned(), json!({"header": {"class": "B_gh_B"}}).to_string()));
    let e = declared_fields(&[5], &more, &bases).unwrap_err();
    assert_eq!(e.name(), "ProducerFieldsMissing");
    assert!(e.detail().starts_with("c.json:"), "{e}");
    // a class whose basis line states no primes, or that has no line
    let unstated: BTreeMap<String, Option<Vec<u64>>> = [("B_gh_B".to_owned(), None)].into();
    let e = declared_fields(&[5], &records, &unstated).unwrap_err();
    assert_eq!(e.name(), "ProducerFieldsMissing");
    assert!(e.detail().contains("basis_primes"), "{e}");
    let e = declared_fields(&[5], &records, &BTreeMap::new()).unwrap_err();
    assert_eq!(e.name(), "ProducerFieldsMissing");
    // the class bases are verified against the plan's digest; none stated, or not readable: named, never skipped
    assert_eq!(read_class_bases(nowhere(), None).unwrap_err().name(), "ProducerFieldsMissing");
    assert_eq!(read_class_bases(nowhere(), Some(&"a".repeat(64))).unwrap_err().name(), "ProducerFieldsMissing");
}

#[test]
fn step_5_the_lower_case_is_structural() {
    let li = LowerInput {
        store: nowhere(),
        producer: nowhere(),
        producer_pin: "",
    };
    assert!(lower_case(1, None).expect("order 1 without a lower store").is_none());
    assert_eq!(lower_case(1, Some(&li)).unwrap_err().name(), "LowerAtOrderOne");
    assert_eq!(lower_case(2, None).unwrap_err().name(), "NoLowerStore");
    assert!(lower_case(2, Some(&li)).expect("admitted next").is_some());
}

// ------------------------------------------------------------------------------------------ step 4

#[test]
fn step_4_foreign_source_checks_the_rows_against_the_runs_exact_inventory() {
    // One row per planned graph, distinct, the set of the run's bound graphs, the ghost number recomputed from
    // the model
    let e = evidence();
    let b = bound_of(&e);
    admit_inventory(e.eligibility.as_deref().unwrap(), 2, &b, 2).expect("the run's inventory");
    let name = |rows: &[GraphEligibility], planned: u64| admit_inventory(rows, planned, &b, 2).unwrap_err();
    let rows = e.eligibility.clone().unwrap();
    // a row omitted (the coverage still says 2 of 2)
    let err = name(&rows[..1], 2);
    assert_eq!(err.name(), "ForeignSource");
    assert!(err.detail().contains("g2 in class B_B") && err.detail().contains("without a row"), "{err}");
    // the same through admit_evidence: the evidence's own count of rows is not trusted
    let mut cut = evidence();
    cut.eligibility.as_mut().unwrap().truncate(1);
    let a = attestation(&test_run());
    assert_eq!(
        admit_evidence(&cut, Some(&a), A, 2, FULL, Carrier::Reader, &b).unwrap_err().name(),
        "ForeignSource"
    );
    // a row duplicated in place of another (the count still 2)
    let err = name(&[rows[0].clone(), rows[0].clone()], 2);
    assert!(err.detail().contains("twice") && err.detail().contains("g2 in class B_B"), "{err}");
    // a row duplicated beside every other
    let err = name(&[rows[0].clone(), rows[1].clone(), rows[0].clone()], 3);
    assert!(err.detail().contains("twice"), "{err}");
    // an empty list
    let err = name(&[], 2);
    assert!(err.detail().contains("0 per-graph rows for 2"), "{err}");
    // a row of a graph the bound records do not hold
    let mut stranger = rows[0].clone();
    stranger.graph = "g9".into();
    let err = name(&[rows[0].clone(), rows[1].clone(), stranger], 3);
    assert!(err.detail().contains("g9 in class B_gh_B") && err.detail().contains("not in the run's bound"), "{err}");
    // a row stating another ghost number than the model's: refused even if eligible under the stated one
    let mut ghost = rows[1].clone();
    ghost.ghost = 1;
    ghost.breaking = 1;
    let err = name(&[rows[0].clone(), ghost], 2);
    assert!(err.detail().contains("states ghost number 1; the model gives the class 0"), "{err}");
}

#[test]
fn run_graphs_are_read_from_the_bound_records_with_the_models_ghost_number() {
    let m = model();
    let mut b = RunGraphs::default();
    let doc = json!({"header": {"class": "B_gh_B"}, "graphs": [{"id": "g1"}, {"id": "g2"}]});
    let ghost = crate::matching::ghost_number(&m, &["B".to_owned(), "gh_B".to_owned()]).expect("ghost");
    b.add("r.json", &doc, ghost).expect("one record");
    assert_eq!(b.0["B_gh_B"], (1, ["g1".to_owned(), "g2".to_owned()].into()));
    assert_eq!(b.add("r.json", &doc, ghost).unwrap_err().name(), "Layer", "a class twice");
    let twice = json!({"header": {"class": "B_B"}, "graphs": [{"id": "g1"}, {"id": "g1"}]});
    assert!(RunGraphs::default().add("s.json", &twice, 0).unwrap_err().detail().contains("twice"));
    // A class of 0 planned graphs states "graphs": []; a record WITHOUT the key (or with no list under it) is refused
    // Layer, never read as empty
    let mut zero = RunGraphs::default();
    zero.add("z.json", &json!({"header": {"class": "B_B"}, "graphs": []}), 0).expect("an empty list, stated");
    assert_eq!(zero.0["B_B"], (0, BTreeSet::new()));
    for (what, doc) in [
        ("absent", json!({"header": {"class": "B_B"}})),
        ("null", json!({"header": {"class": "B_B"}, "graphs": null})),
    ] {
        let e = RunGraphs::default().add("z.json", &doc, 0).unwrap_err();
        assert_eq!(e.name(), "Layer", "{what}: {e}");
        assert!(e.detail().contains("states no graphs list"), "{what}: {e}");
    }
}

#[test]
fn step_4_the_attestation_is_typed_and_of_the_evidences_run() {
    // Never "non-null"
    let e = evidence();
    let b = bound_of(&e);
    let good = attestation(&test_run());
    admit_evidence(&e, Some(&good), A, 2, FULL, Carrier::Reader, &b).expect("typed");
    let name = |v: Option<&Value>| admit_evidence(&e, v, A, 2, FULL, Carrier::Reader, &b).unwrap_err();
    assert_eq!(name(None).name(), "RunEvidenceMissing");
    assert_eq!(name(Some(&Value::Null)).name(), "RunEvidenceMissing");
    let mut extra = good.clone();
    extra["note"] = json!("x");
    let mut short = good.clone();
    short.as_object_mut().unwrap().remove("barrier_sha256");
    let mut hex = good.clone();
    hex["outputs_digest"] = json!("E".repeat(64));
    let mut empty = good.clone();
    empty["run_id"] = json!("");
    for (what, bad) in [("true", json!(true)), ("{}", json!({})), ("extra", extra), ("short", short), ("hex", hex), ("empty", empty)] {
        let err = name(Some(&bad));
        assert_eq!(err.name(), "RunEvidenceMissing", "{what}");
        assert!(err.detail().contains("not of its schema"), "{what}: {err}");
    }
    // of another run, of another option
    let other = attestation(&RunBindings { run_id: "run-other".into(), ..test_run() });
    assert!(name(Some(&other)).detail().contains("another run"), "{}", name(Some(&other)));
    let c = attestation(&RunBindings { option: C, ..test_run() });
    assert!(name(Some(&c)).detail().contains("direct option C"), "{}", name(Some(&c)));
}

#[test]
fn step_4_c1_and_the_two_named_deciders_are_read_by_value() {
    // Unclean 0 and nothing unmeasured, by value; the deciders exactly the two named ones
    for (clean, unclean, not_measured) in [(2, 1, 0), (2, 0, 1), (2, 0, 0)] {
        let mut e = evidence();
        e.coloured_elements = Some(ColouredElements { lines: 3, clean, unclean, not_measured });
        let err = admit(&e, true, A, FULL, Carrier::Reader).unwrap_err();
        assert_eq!(err.name(), "RunEvidenceMissing", "{err}");
        assert!(err.detail().contains("C1"), "{err}");
    }
    let named = |d: &[(&str, &str)]| {
        let mut e = evidence();
        e.erased_groups = Some(vec![erased("g7", d)]);
        admit(&e, true, A, FULL, Carrier::Reader).unwrap_err()
    };
    let err = named(&[("exact", "zero"), ("modular", "zero")]);
    assert_eq!(err.name(), "RunEvidenceMissing");
    assert!(err.detail().contains("exact_reduction") && err.detail().contains("second_decider"), "{err}");
    // the names of the older set are refused like any other set
    assert_eq!(named(&[("wz2", "zero"), ("wzb", "zero")]).name(), "RunEvidenceMissing");
    assert_eq!(
        named(&[("exact_reduction", "zero"), ("second_decider", "zero"), ("other", "zero")]).name(),
        "RunEvidenceMissing"
    );
    assert_eq!(named(&[("exact_reduction", "zero"), ("other", "zero")]).name(), "RunEvidenceMissing");
}

/// An erased group with both named deciders `zero` is admitted only with the complete identity of its erasure and its
/// terms' sha256; without one, or with a short commit or a malformed digest, the step refuses it
/// `RunEvidenceMissing`. (The step's refusal of a run with any flagged group, the flagged-group rule, is untouched:
/// this evidence has none.)
#[test]
fn step_4_an_erased_group_needs_the_complete_identity_of_its_erasure() {
    let mut e = evidence();
    e.erased_groups = Some(vec![erased("g7", &BOTH_ZERO)]);
    admit(&e, true, A, FULL, Carrier::Reader).expect("both deciders zero with the complete identity");
    let cuts: [(&str, fn(&mut ErasedGroup)); 6] = [
        ("no identity", |g| g.identity = None),
        ("no terms_sha256", |g| g.terms_sha256 = None),
        ("a short terms_sha256", |g| g.terms_sha256 = Some("a".repeat(16))),
        ("a short engine commit", |g| g.identity.as_mut().unwrap().engine_commit = "5e4a934726".into()),
        ("a short tool commit", |g| g.identity.as_mut().unwrap().contraction_tool_commit = "3889d58e7c".into()),
        ("an upper-case digest", |g| g.identity.as_mut().unwrap().side_file_sha256 = "A".repeat(64)),
    ];
    for (what, cut) in cuts {
        let mut group = erased("g7", &BOTH_ZERO);
        cut(&mut group);
        let mut e = evidence();
        e.erased_groups = Some(vec![group]);
        let err = admit(&e, true, A, FULL, Carrier::Reader).unwrap_err();
        assert_eq!(err.name(), "RunEvidenceMissing", "{what}: {err}");
        assert!(err.detail().contains("identity"), "{what}: {err}");
    }
}

/// A run whose constants say `flagged_all_resolved` passes the step ONLY when no constant is unresolved, no group is
/// unresolved, and its erased groups hold two-decider erasures, each with both named deciders `zero` and the complete
/// identity; every other case is refused by name.
#[test]
fn step_4_seam2_lift_admits_flagged_all_resolved_only_with_complete_two_decider_erasures() {
    let resolved = |erased_groups: Option<Vec<ErasedGroup>>| {
        let mut e = evidence();
        e.constants = Some(ConstantCategories { no_flagged_group: 2, flagged_all_resolved: 1, unresolved: 0 });
        e.erased_groups = erased_groups;
        admit(&e, true, A, FULL, Carrier::Reader)
    };
    resolved(Some(vec![erased("g7", &BOTH_ZERO)])).expect("a resolved constant with a complete two-decider erasure");
    // no erased groups at all; only a removal-array entry; one decider; a non-zero; no identity
    assert_eq!(resolved(None).unwrap_err().name(), "RunEvidenceMissing");
    let removal = ErasedGroup { group: "g1|record|identified|{}".into(), ..ErasedGroup::default() };
    assert_eq!(resolved(Some(vec![removal])).unwrap_err().name(), "FlaggedConstant");
    assert_eq!(resolved(Some(vec![erased("g7", &[("exact_reduction", "zero")])])).unwrap_err().name(), "FlaggedConstant");
    let nonzero = erased("g7", &[("exact_reduction", "zero"), ("second_decider", "nonzero")]);
    assert_eq!(resolved(Some(vec![nonzero])).unwrap_err().name(), "FlaggedConstant");
    let mut bare = erased("g7", &BOTH_ZERO);
    bare.identity = None;
    assert_eq!(resolved(Some(vec![bare])).unwrap_err().name(), "FlaggedConstant");
    // an unresolved group beside it
    let mut e = evidence();
    e.constants = Some(ConstantCategories { no_flagged_group: 2, flagged_all_resolved: 1, unresolved: 0 });
    e.unresolved_groups = Some(vec!["g3".into()]);
    assert_eq!(evidence_name(&e, true, A), "FlaggedConstant");
}

/// `admit_evidence_with` on the fixture's own inventory, attested for its run, full ghost one, with `provisional`.
fn admit_provisional(ev: &DirectRunEvidence, provisional: bool) -> Res<Evidence> {
    let a = attestation(ev.run.as_ref().unwrap_or(&test_run()));
    admit_evidence_with(ev, Some(&a), A, 2, FULL, Carrier::Reader, &bound_of(ev), provisional)
}

/// The gate writes `receipts` null (it verifies no writer receipt). Without `provisional` that is
/// `ReceiptsNotInVerdict`, as before; with it, the admission names ONE documented limit. A receipt outcome that is
/// present and not all true is refused either way.
#[test]
fn step_4c_ruling_1_null_receipts_are_a_documented_limit_only_provisionally() {
    let mut e = evidence();
    e.receipts = None;
    assert_eq!(admit_provisional(&e, false).unwrap_err().name(), "ReceiptsNotInVerdict");
    let ok = admit_provisional(&e, true).expect("a provisional admission");
    assert_eq!(ok.limits, vec![LIMIT_RECEIPTS_UNVERIFIED.to_owned()]);
    assert_eq!(ok.report["receipts"], Value::Null);
    for provisional in [false, true] {
        assert!(admit_provisional(&evidence(), provisional).expect("complete").limits.is_empty());
        let mut bad = evidence();
        bad.receipts.as_mut().unwrap().chunk_sums = false;
        assert_eq!(admit_provisional(&bad, provisional).unwrap_err().name(), "ReceiptsNotInVerdict");
    }
}

/// The gate's per-graph rows (computed by `graph_eligibility`, the one rule) are checked against the run's
/// inventory with and without `provisional`. The flag never admits an ineligible graph.
#[test]
fn step_4c_ruling_3_the_gates_eligibility_rows_are_checked_with_and_without_the_flag() {
    let mut e = evidence();
    e.receipts = None;
    // what the gate writes for a graph of 3 loops at order 2: not eligible, with the rule's own reason
    let mut row = graph("g2", 0, 3, &[("S0", 4)], 0, 0);
    row.refusal = Some(graph_eligibility(&row, 2).unwrap_err());
    row.eligible = false;
    e.eligibility.as_mut().unwrap()[1] = row;
    for provisional in [false, true] {
        let err = admit_provisional(&e, provisional).unwrap_err();
        let want = if provisional { "ForeignSource" } else { "ReceiptsNotInVerdict" };
        assert_eq!(err.name(), want, "{err}");
    }
    e.receipts = evidence().receipts;
    for provisional in [false, true] {
        let err = admit_provisional(&e, provisional).unwrap_err();
        assert_eq!(err.name(), "ForeignSource", "{err}");
        assert!(err.detail().contains("g2"), "{err}");
    }
}

/// The gate lists every removal entry with an EMPTY deciders map. Without `provisional` such a group is refused as
/// before (the two named deciders are required); with it, the groups are admitted under ONE documented limit. The
/// flag relaxes nothing else: one decider, or a decider's non-zero outcome, is refused either way.
#[test]
fn step_4c_ruling_4_erased_groups_without_deciders_are_a_documented_limit_only_provisionally() {
    let exact_only = |group: &str| ErasedGroup { group: group.into(), ..ErasedGroup::default() };
    let mut e = evidence();
    e.erased_groups = Some(vec![
        exact_only(r#"g1|record|after_mass_identification|{"k":1,"r":0,"terms":3}"#),
        exact_only(r#"g1|0|before_mass_identification|{"k":1,"r":0,"terms":3}"#),
    ]);
    let err = admit_provisional(&e, false).unwrap_err();
    assert_eq!(err.name(), "RunEvidenceMissing");
    assert!(err.detail().contains("exact_reduction") && err.detail().contains("second_decider"), "{err}");
    let ok = admit_provisional(&e, true).expect("a provisional admission");
    assert_eq!(ok.limits, vec![LIMIT_ERASED_EXACT_ONLY.to_owned()]);
    assert_eq!((&ok.report["erased_groups"], &ok.report["erased_groups_exact_only"]), (&json!(2), &json!(2)));
    // both limits at once, in the order of the checks
    e.receipts = None;
    let both = admit_provisional(&e, true).expect("a provisional admission").limits;
    assert_eq!(both, vec![LIMIT_ERASED_EXACT_ONLY.to_owned(), LIMIT_RECEIPTS_UNVERIFIED.to_owned()]);
    for (deciders, name) in [
        (vec![("exact_reduction", "zero")], "RunEvidenceMissing"),
        (vec![("exact_reduction", "zero"), ("second_decider", "nonzero")], "OneDeciderErasure"),
    ] {
        let mut e = evidence();
        e.erased_groups = Some(vec![erased("g7", &deciders)]);
        for provisional in [false, true] {
            assert_eq!(admit_provisional(&e, provisional).unwrap_err().name(), name, "{deciders:?}");
        }
    }
}

/// Retained-group names (`<graph>/<location>/(r,k)/<mass_state>/<sha16>`).
const RETAINED_A: &str = "g7/record/(0,0)/identified/aaaaaaaaaaaaaaaa";
const RETAINED_B: &str = "g7/element:1/(0,0)/before_mass_identification/bbbbbbbbbbbbbbbb";
const RETAINED_C: &str = "g7/element:1/(0,0)/identified/cccccccccccccccc";
/// An engine pole removal as the gate's fill writes it (`<id>|<at>|<mass state>|<the engine's entry>`).
const POLE: &str = r#"g1|record|after_mass_identification|{"k":1,"r":0,"terms":3}"#;

/// An entry with an empty decider map, no terms_sha256 and no identity.
fn empty_map(group: &str) -> ErasedGroup {
    ErasedGroup { group: group.into(), ..ErasedGroup::default() }
}

/// ONE complete two-decider erasure beside retained entries with an EMPTY decider map (and neither terms_sha256 nor
/// identity) is refused in BOTH modes, by the rule (`FlaggedConstant`); an unknown empty entry with no constant
/// flagged_all_resolved is refused in both modes too.
#[test]
fn an_empty_map_retained_entry_beside_a_complete_erasure_is_refused_in_both_modes() {
    let mut e = evidence();
    e.constants = Some(ConstantCategories { no_flagged_group: 2, flagged_all_resolved: 1, unresolved: 0 });
    e.erased_groups = Some(vec![erased(RETAINED_A, &BOTH_ZERO), empty_map(RETAINED_B), empty_map(RETAINED_C)]);
    for provisional in [false, true] {
        let err = admit_provisional(&e, provisional).unwrap_err();
        assert_eq!(err.name(), "FlaggedConstant", "provisional {provisional}: {err}");
        assert!(err.detail().contains(RETAINED_B), "provisional {provisional}: {err}");
    }
    let mut e = evidence();
    e.erased_groups = Some(vec![erased(RETAINED_A, &BOTH_ZERO), empty_map(RETAINED_B)]);
    for provisional in [false, true] {
        let err = admit_provisional(&e, provisional).unwrap_err();
        assert_eq!(err.name(), "RunEvidenceMissing", "provisional {provisional}: {err}");
        assert!(err.detail().contains(RETAINED_B), "provisional {provisional}: {err}");
    }
    // the pole form itself: anything but the engine's own removal entry with k >= 1 is no pole
    for not_pole in [
        r#"g1|record|after_mass_identification|{"k":0,"r":0,"terms":3}"#,
        r#"g1|record|identified|{"k":1,"r":0,"terms":3}"#,
        r#"g1|x1|after_mass_identification|{"k":1,"r":0,"terms":3}"#,
        r#"|record|after_mass_identification|{"k":1,"r":0,"terms":3}"#,
        r#"g1|record|after_mass_identification|{"k":1,"r":0,"terms":3,"x":1}"#,
        r#"g1|record|after_mass_identification|{"k":1,"r":0,"terms":0}"#,
        r#"g1|record|after_mass_identification|{"k":1,"r":0,"terms":["t"]}"#,
        r#"g1|record|after_mass_identification|{"k":1,"r":0}"#,
        RETAINED_B,
    ] {
        assert!(empty_map(not_pole).pole_removal().is_err(), "{not_pole}");
        let mut e = evidence();
        e.erased_groups = Some(vec![empty_map(not_pole)]);
        assert_eq!(admit_provisional(&e, true).unwrap_err().name(), "RunEvidenceMissing", "{not_pole}");
    }
    assert_eq!(empty_map(POLE).pole_removal(), Ok(()));
    assert_eq!(empty_map(r#"g1|12|before_mass_identification|{"k":2,"r":1,"terms":1}"#).pole_removal(), Ok(()));
    assert!(erased(POLE, &BOTH_ZERO).pole_removal().is_err(), "a pole states no deciders");
}

/// A GENUINE engine pole removal beside complete retained erasures is admitted under `provisional` with the one
/// documented limit (and refused strictly, as before: a pole states no deciders); the retained proofs must be
/// EXACTLY the bound class records' headers' erased groups (`ForeignSource` otherwise): one the headers carry and
/// the evidence lacks, one the evidence states and no header carries, one stated twice.
#[test]
fn a_pole_removal_beside_complete_retained_erasures_is_admitted_and_reconciled_with_the_headers() {
    let mut e = evidence();
    e.constants = Some(ConstantCategories { no_flagged_group: 2, flagged_all_resolved: 1, unresolved: 0 });
    e.erased_groups = Some(vec![empty_map(POLE), erased(RETAINED_A, &BOTH_ZERO), erased(RETAINED_B, &BOTH_ZERO)]);
    let ok = admit_provisional(&e, true).expect("a pole removal and two complete retained erasures");
    assert_eq!(ok.limits, vec![LIMIT_ERASED_EXACT_ONLY.to_owned()]);
    assert_eq!((&ok.report["erased_groups"], &ok.report["erased_groups_exact_only"]), (&json!(3), &json!(1)));
    assert_eq!(admit_provisional(&e, false).unwrap_err().name(), "RunEvidenceMissing");
    let a = attestation(e.run.as_ref().unwrap_or(&test_run()));
    let with_bound = |ev: &DirectRunEvidence, bound: &RunGraphs| {
        admit_evidence_with(ev, Some(&a), A, 2, FULL, Carrier::Reader, bound, true)
    };
    let refused = |ev: &DirectRunEvidence, bound: &RunGraphs, name: &str| {
        let err = with_bound(ev, bound).unwrap_err();
        assert_eq!(err.name(), "ForeignSource", "{err}");
        assert!(err.detail().contains(name) && err.detail().contains("bound class records"), "{err}");
    };
    // a proof the headers carry and the evidence lacks (MISSING evidence)
    let mut more = bound_of(&e);
    *more.1.entry(erased_key(&erased(RETAINED_C, &BOTH_ZERO))).or_default() += 1;
    refused(&e, &more, RETAINED_C);
    // a proof no header carries
    let mut fewer = bound_of(&e);
    fewer.1.remove(&erased_key(&erased(RETAINED_B, &BOTH_ZERO)));
    refused(&e, &fewer, RETAINED_B);
    // a proof stated twice, carried once
    let mut twice = e.clone();
    twice.erased_groups.as_mut().unwrap().push(erased(RETAINED_A, &BOTH_ZERO));
    refused(&twice, &bound_of(&e), RETAINED_A);
    // the headers as RunGraphs::add reads them from a bound record (header.erased_groups)
    let doc = json!({"header": {"class": "B_B", "erased_groups": [erased(RETAINED_A, &BOTH_ZERO).json(),
        erased(RETAINED_B, &BOTH_ZERO).json()]}, "graphs": [{"id": "g7"}]});
    let mut read = RunGraphs::default();
    read.add("r.json", &doc, 0).unwrap();
    assert_eq!(read.1, bound_of(&e).1);
    // a group of a graph that stands in another record
    let mut other = doc.clone();
    other["graphs"][0]["id"] = json!("g1");
    assert!(RunGraphs::default().add("r.json", &other, 0).unwrap_err().detail().contains("of no graph of the record"));
    let bad = json!({"header": {"class": "B_B", "erased_groups": [{"group": "x"}]}, "graphs": []});
    assert!(RunGraphs::default().add("b.json", &bad, 0).unwrap_err().detail().contains("erased_groups"));
}

/// A networks-only `class_bases.jsonl` line of `class` (the strict reader's format), with `primes` its basis call's
/// primes when given.
fn basis_line(class: &str, primes: Option<&[u64]>) -> String {
    use crate::networks::formats::{CLASS_LINE_PRIMES_KEY, ClassBasisLine, ClassCounts, basis_primes_json};
    let line = ClassBasisLine {
        class: class.to_owned(),
        legs: Vec::new(),
        model_fingerprint: "f".repeat(16),
        model_file_sha256: "a".repeat(64),
        index_model_sha256: "b".repeat(64),
        concrete_model: None,
        conventions: json!({}),
        heads: json!({"text": null, "groups": []}),
        status: "generated".into(),
        refusal: None,
        counts: ClassCounts::default(),
        basis: None,
        networks_only: true,
    };
    let mut v = line.to_json();
    if let Some(p) = primes {
        v[CLASS_LINE_PRIMES_KEY] = basis_primes_json(&[("select".to_owned(), p.to_vec())]);
    }
    v.to_string()
}

#[test]
fn step_4b_the_class_bases_primes_are_read_strictly() {
    let text = format!("{}\n{}\n", basis_line("B_gh_B", Some(&[13, 11])), basis_line("B_B", None));
    let p = class_bases_primes(&text).expect("two lines");
    assert_eq!(p["B_gh_B"], Some(vec![11, 13]));
    assert_eq!(p["B_B"], None);
    let twice = format!("{}\n{}\n", basis_line("B_B", None), basis_line("B_B", None));
    assert_eq!(class_bases_primes(&twice).unwrap_err().name(), "ProducerFieldsMissing");
    assert_eq!(class_bases_primes("{\"schema\": 1}\n").unwrap_err().name(), "ProducerFieldsMissing");
}

// The PUBLIC step

/// The PUBLIC `step` at order `l` (target 2) on a worker thread, through the admission
/// (`DirectVerdict::admit`): its refusal's name, detail and evidence through the channel (or "passed").
fn public_step(l: u32, admission_only: bool) -> (std::sync::mpsc::Receiver<(String, String, Value)>, std::thread::JoinHandle<()>) {
    let (b, p) = pinned(&test_direct_verdict(&evidence()));
    let (tx, rx) = std::sync::mpsc::channel();
    let h = std::thread::spawn(move || {
        let m = model();
        let mut inp = inputs(&m, &b, &p, l, 2, A);
        inp.admission_only = admission_only;
        let out = match crate::direct_closing::step(&inp) {
            Err(r) => (r.refusal.name(), r.refusal.detail(), r.evidence),
            Ok(o) => ("passed".to_owned(), String::new(), o.report),
        };
        let _ = tx.send(out);
    });
    (rx, h)
}

#[test]
fn the_public_step_refuses_plan_unreadable_right_after_step_two_on_its_one_offline_input() {
    // What the PUBLIC `step` does on ONE offline input (order 1, target 2, option A, a direct verdict admitted by the
    // admission (`DirectVerdict::admit`), every file absent), and nothing more: steps 0 to 2 run (the binding admitted,
    // its kind and option checked) and the plan file is then read and is absent: `Layer` (PlanUnreadable), with the
    // evidence of steps 0 to 2 only. The complete close through `step`, "step completes under the lock" and the
    // deadlock mutant at the step's own call sites are OWED.
    let _d = crate::direct_closing::decide::test_double::guard();
    let (rx, h) = public_step(1, false);
    let (name, detail, ev) = rx
        .recv_timeout(std::time::Duration::from_secs(120))
        .unwrap_or_else(|e| panic!("the public step did not return: {e}"));
    h.join().expect("the worker");
    assert_eq!(name, "Layer", "{detail}");
    assert!(detail.contains("PlanUnreadable"), "{detail}");
    // the evidence is that of steps 0 to 2, exactly: nothing of the plan, the inputs or the sampling (step 2's chain
    // read is the refusal)
    let mut keys: Vec<&str> = ev.as_object().expect("the evidence").keys().map(String::as_str).collect();
    keys.sort_unstable();
    assert_eq!(keys, ["binding", "option", "order", "producer", "target"], "{ev}");
    assert_eq!(ev["binding"]["kind"], json!(BindingKind::GateVerdictDirect.as_str()));
    assert_eq!(ev["order"], json!(1));
    // the lock was released with the step
    drop(crate::direct_closing::serial());
}

#[test]
fn a_locking_entry_under_the_steps_lock_is_ended_by_the_reentry_detector() {
    // the re-entry detector of the `#[cfg(test)]` lock, on a hook at the TOP of `step` (before step 0): `admit_lower`
    // called under the step's own lock. The test sees no answer within its timeout; the detector then ends the
    // deadlocked worker, so the suite goes on. This is the detector's test, NOT the deadlock mutant at the step's own
    // call sites (step 5's admission, check 10's M13), which is OWED with the complete close through `step`
    let _d = crate::direct_closing::decide::test_double::guard();
    crate::direct_closing::decide::test_double::step_reentry_on();
    let (rx, h) = public_step(1, false);
    let got = rx.recv_timeout(std::time::Duration::from_secs(10));
    assert!(
        matches!(got, Err(std::sync::mpsc::RecvTimeoutError::Timeout)),
        "the mutant step answered: {got:?}"
    );
    assert!(h.join().is_err(), "the detector ended the deadlocked worker");
    drop(crate::direct_closing::serial());
}

#[test]
fn the_step_model_is_the_builtin_one_family_and_a_symbolic_step_without_a_bases_dir_refuses_bases_sampling() {
    // The bins derive the port model by `classes::step_model`; on the one-family model it is
    // `Model::builtin`'s model, so the one-family path reads the same model
    let (one, sampled) = crate::classes::step_model("sm_one_family", 1, None).expect("one-family");
    assert_eq!(one, model());
    assert!(sampled.is_none());
    // The symbolic arm admits the bases against their manifest; no directory refuses by the existing name
    // `BasesSampling` (through `Layer`), no longer `SymbolicSamplingCheckOwed`
    let (ng, sampled) = crate::classes::step_model("sm_ng", 1, None).expect("sm_ng");
    assert!(ng.is_symbolic() && sampled.is_some());
    let bases = BasesPaths { counterterm: nowhere().into(), breaking: nowhere().into(), singular: nowhere().into() };
    let e = order_l::admit_bases_sampling(&ng, 1, None, &bases).expect_err("no bases directory");
    assert!(e.starts_with("BasesSampling: "), "{e}");
    assert_eq!(super::super::DirectClosingError::Layer(e).name(), "Layer");
}

// ------------------------------------------- `--provisional-direct`: the four limits

/// The four limits of `--provisional-direct`: under the flag each is admitted with its limit named; without it each
/// refuses as before. The closing runs on the closing fixture of `close::tests` WITHOUT the test double of the fit
/// verification.
#[test]
fn provisional_direct_four_limits_and_without_the_flag_nothing_changes() {
    use crate::direct_closing::close::tests::{Case, ctx_of, hold, neg, sum};
    use crate::direct_closing::closing::{Core, close_order, finish, fit_guard, producer_scope_step, release_with};
    use crate::direct_closing::decide::{Decider, test_double};
    use crate::direct_closing::gate;
    use crate::orders::Verification;

    // 1. external_space_from_run_evidence: every direct record (ghost 0 and 1) stating no space
    let unstated = || vec![rec("A A", 0, NotRequested, None), rec("B gh_B", 1, Complete, None)];
    let mut forms = unstated();
    let limit = space_from_run_evidence(&mut forms, || Ok(evidence()), true).expect("d_dimensional declared");
    assert_eq!(limit, Some(LIMIT_EXTERNAL_SPACE_FROM_RUN_EVIDENCE));
    assert_eq!(LIMIT_EXTERNAL_SPACE_FROM_RUN_EVIDENCE, "external_space_from_run_evidence");
    assert_eq!(admit_forms(&forms, A, Carrier::Reader).expect("full space").ghost_one, FULL);
    let mut forms = unstated();
    let unread = || Err(E::Layer("read without the flag".into()));
    assert_eq!(space_from_run_evidence(&mut forms, unread, false).expect("nothing read"), None);
    assert_eq!(admit_forms(&forms, A, Carrier::Reader).unwrap_err().name(), "ExternalSpaceUnattested");
    let mut physical = evidence();
    physical.ghost_one_external_space = Some(direct::FOUR_DIMENSIONAL.into());
    let mut forms = unstated();
    let e = space_from_run_evidence(&mut forms, || Ok(physical.clone()), true).unwrap_err();
    assert_eq!(e.name(), "PhysicalOnlyCarrierOwed", "{e}");
    assert!(e.to_string().contains("B gh_B") && !e.to_string().contains("A A"), "{e}");
    // Under the physical-only declaration a ghost-zero record stating none is full and a ghost-one record carrying
    // four_dimensional is read through the reader
    let mut forms = vec![rec("A A", 0, NotRequested, None), rec("B gh_B", 1, Complete, PHYSICAL)];
    let limit = space_from_run_evidence(&mut forms, || Ok(physical.clone()), true).expect("ghost zero full");
    assert_eq!(limit, Some(LIMIT_EXTERNAL_SPACE_FROM_RUN_EVIDENCE));
    assert_eq!((forms[0].form.space(), forms[1].form.space()), (FULL, PHYSICAL));
    assert_eq!(admit_forms(&forms, A, Carrier::Reader).expect("physical-only ghost one").ghost_one, PHYSICAL);
    // a ghost-one record of the full space beside a physical-only one: one space per run, refused
    let mut forms = vec![rec("B gh_B", 1, Complete, PHYSICAL), rec("C gh_C", 1, Complete, FULL)];
    assert_eq!(space_from_run_evidence(&mut forms, || Ok(physical), true).expect("all stated"), None);
    assert_eq!(admit_forms(&forms, A, Carrier::Reader).unwrap_err().name(), "MixedExternalSpace");

    // 2. basis_primes_from_line_arithmetic: a class_bases line without basis_primes
    let engine_decl = crate::networks::formats::arithmetic_json();
    let n = usize::try_from(engine_decl["max_primes"].as_u64().unwrap()).unwrap();
    let engine: Vec<u64> = PrimeSequence::standard().take(n).map(|p| p.p()).collect();
    let line = json!({"class": "B_gh_B", "arithmetic": engine_decl.clone()});
    let record = vec![("a.json".to_owned(), json!({"header": {"class": "B_gh_B", "arithmetic": engine_decl}}).to_string())];
    let (primes, limit) = line_primes(&line, true);
    assert_eq!((&primes, limit), (&Some(engine.clone()), Some(LIMIT_BASIS_PRIMES_FROM_LINE_ARITHMETIC)));
    assert_eq!(LIMIT_BASIS_PRIMES_FROM_LINE_ARITHMETIC, "basis_primes_from_line_arithmetic");
    let bases: BTreeMap<String, Option<Vec<u64>>> = [("B_gh_B".to_owned(), primes)].into();
    let (fields, _) = declared_fields(&[5], &record, &bases).expect("declared from the line's arithmetic");
    assert!(engine.iter().all(|p| fields.contains(p)), "{fields:?}");
    // provisional, an arithmetic that is not the engine's (the networks-only line's null): refused as without the flag
    let (bases, limit) = class_bases_primes_with(&format!("{}\n", basis_line("B_gh_B", None)), true).expect("read");
    assert_eq!(limit, None);
    assert_eq!(declared_fields(&[5], &record, &bases).unwrap_err().name(), "ProducerFieldsMissing");
    // not provisional: the engine's arithmetic declares nothing
    let (primes, limit) = line_primes(&line, false);
    assert_eq!((&primes, limit), (&None, None));
    let bases: BTreeMap<String, Option<Vec<u64>>> = [("B_gh_B".to_owned(), primes)].into();
    assert_eq!(declared_fields(&[5], &record, &bases).unwrap_err().name(), "ProducerFieldsMissing");

    // 3. fit_verification_boundary_owed: the tagged step's guard; a fit not verified refuses UnverifiedFit
    let (verified, not_run) = (Verification::Verified(2), Verification::NotRun);
    let e = fit_guard([("ghost 0 key (0, 1)".to_owned(), &verified), ("ghost 1 key (0, 0)".to_owned(), &not_run)], 0)
        .unwrap_err();
    assert_eq!(e.name(), "UnverifiedFit", "{e}");
    assert_eq!(fit_guard([("ghost 0 key (0, 1)".to_owned(), &verified)], 1).unwrap_err().name(), "UnverifiedFit");

    // 3 and 4 on the closing fixture: steps 6 to 14 under the flag, then step 15 with and without it
    let _d = test_double::guard();
    let case = Case::new();
    let m = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    let data = case.data(vec![((0, 1), sum(&[&f, &neg(m, &tm1)])), ((0, 0), sum(&[&x, &neg(m, &t0)]))], vec![]);
    let (_lock, _scope) = hold();
    certificate::set_producer_fields(&[998_244_353]);
    let ctx = ctx_of(m, 1);
    let core_of = |provisional: bool| Core {
        target: 2,
        option: A,
        space: ExternalSpace::DDimensional,
        lower: None,
        run_model: None,
        binding: (BindingKind::GateVerdictDirect, "7".repeat(64)),
        join: None,
        sampling: json!({"seed": 0, "prime_offset": 0, "default": true}),
        fields: vec![998_244_353],
        symbolic: false,
        provisional,
        scope: crate::direct_closing::StepScope::full(),
    };
    let (yes, no) = (core_of(true), core_of(false));
    let mut dec = Decider::new(m, &producer_scope_step(1, 2));
    let mut ev = json!({"order": 1, "documented_limits": []});
    let closed = close_order(&ctx, &data, &yes, &mut dec, &mut ev)
        .unwrap_or_else(|r| panic!("{}: {}", r.refusal.name(), r.refusal));
    assert!(closed.fits_guarded && closed.fitted_keys.iter().sum::<usize>() > 0);
    assert_eq!(ev["fit_verification"]["unverified"], json!(0), "{}", ev["fit_verification"]);
    let records = gate::drain().expect("drained");
    // not provisional: the fit verification refuses (before the sink is drained) ...
    let e = release_with(&no, &dec, closed.fitted_keys, closed.fits_guarded).unwrap_err();
    assert_eq!(e.name(), "UnaccountedDecision", "{e}");
    assert!(e.to_string().contains("FitVerification"), "{e}");
    // ... and, with no fitted key, step 11's first obligation
    for c in &records {
        certificate::record(c.clone());
    }
    let e = release_with(&no, &dec, [0, 0], false).unwrap_err();
    assert_eq!(e.name(), "UnaccountedDecision", "{e}");
    assert!(e.detail().contains("stage: \"restoring_solve\""), "{e}");
    // provisional: released; step 11's two obligations set apart by identity, both limits named, the store not final
    for c in &records {
        certificate::record(c.clone());
    }
    let out = finish(1, &yes, &dec, closed, ev).unwrap_or_else(|r| panic!("{}: {}", r.refusal.name(), r.refusal));
    let apart: Vec<&str> = out.report["gate"]["set_apart_obligations"]
        .as_array()
        .expect("listed by identity")
        .iter()
        .map(|i| i["stage"].as_str().expect("a stage"))
        .collect();
    assert_eq!(apart, ["restoring_solve", "restoring_verification"]);
    assert_eq!(
        out.report["documented_limits"],
        json!([LIMIT_FIT_VERIFICATION_BOUNDARY_OWED, LIMIT_RESTORING_SOLVE_RECORDS_OWED])
    );
    assert_eq!(LIMIT_FIT_VERIFICATION_BOUNDARY_OWED, "fit_verification_boundary_owed");
    assert_eq!(LIMIT_RESTORING_SOLVE_RECORDS_OWED, "restoring_solve_records_owed");
    assert_eq!(out.report["provenance"]["final"], json!(false));
    assert_eq!(out.report["provenance"]["inputs_allow_final"], json!(false));
    certificate::take();
}

/// The post-solve stage-4 check refuses by name before anything of the run is read: another scope than
/// `no_stage5`, a solved store that is not its pin, a store not solved under `stages_1_2`, a store of another run.
#[test]
fn the_stage4_check_refuses_by_name_before_reading_the_run() {
    use crate::direct_closing::{SolvedStore, stage4_check};
    use crate::group_plan::StageScope;
    let m = model();
    let dir = std::env::temp_dir().join(format!("dc_stage4_unit_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let write = |file: &str, prov: &Value| {
        let p = dir.join(file);
        let b = serde_json::to_vec(&json!({"header": {"provenance": prov}, "entries": []})).unwrap();
        std::fs::write(&p, &b).unwrap();
        (p, crate::certificate::sha256_hex(&b))
    };
    let pin = "7".repeat(64);
    let mut inp = inputs(&m, b"{}", &pin, 2, 2, A);
    inp.admission_only = false;
    let prov = json!({"producer": crate::direct_closing::PRODUCER, "order": 2, "target": 2,
        crate::direct::OPTION_FIELD: "A", "binding": {"pin": pin}, "stage_scope": "stages_1_2"});
    let name = |inp: &DirectStepInputs<'_>, path: &Path, pin: &str| {
        stage4_check(inp, &SolvedStore { path, pin }).unwrap_err().refusal.name()
    };
    let (ok, ok_pin) = write("solved.json", &prov);
    // the check reruns under no_stage5 only
    assert_eq!(name(&inp, &ok, &ok_pin), "Stage4CheckScopeMismatch");
    inp.stage_scope = StageScope::NoStage5;
    // PLANTED: the pin
    assert_eq!(name(&inp, &ok, &"0".repeat(64)), "SolvedStoreNotThePin");
    assert_eq!(name(&inp, &dir.join("none.json"), &ok_pin), "SolvedStoreNotThePin");
    // PLANTED: a store of the full scope, of no_stage5
    for s in [Value::Null, json!("no_stage5")] {
        let mut p = prov.clone();
        p["stage_scope"] = s;
        let (f, f_pin) = write("other_scope.json", &p);
        assert_eq!(name(&inp, &f, &f_pin), "Stage4CheckScopeMismatch");
    }
    // PLANTED: another order, option, binding
    for (k, v) in [("order", json!(1)), (crate::direct::OPTION_FIELD, json!("C")), ("binding", json!({"pin": "8".repeat(64)}))] {
        let mut p = prov.clone();
        p[k] = v;
        let (f, f_pin) = write("other_run.json", &p);
        assert_eq!(name(&inp, &f, &f_pin), "Stage4CheckNotThisRun", "{k}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
