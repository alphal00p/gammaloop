//! Unit tests of `direct_closing` that need the crate's internals or the `#[cfg(test)]` double of the owed certified
//! prune. Certificate tests run serially under `cargo test` (one process-wide sink and producer list): they take THE
//! test guard [`test_double::guard`] (one lock in every test module, every double off on drop).

use std::io::Read as _;

use symbolica::atom::Atom;

use super::admission::{check_8b, check_n1};
use super::decide::{Ask, Decider, test_double};
use crate::certificate::{self, Boundary, Evidence, ScopeGuard};
use crate::functional::LocalFunctional;
use crate::spec::Model;
use crate::store::{OrderStore, StoreEntry};

fn model() -> Model {
    Model::builtin("sm_one_family").expect("model")
}

fn tagged(m: &Model) -> OrderStore {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet/sm_one_family_store_T2_verified.json.gz"),
    )
    .expect("store fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    OrderStore::from_json(m, &text).expect("store")
}

fn stored(s: &OrderStore, name: &str, key: (u32, i32)) -> LocalFunctional {
    s.entry(name).expect(name).coefficient(key)
}

fn strip(m: &Model, f: &LocalFunctional) -> LocalFunctional {
    crate::brst::without_loop_factor(m.fields(), f, 1).unwrap()
}

#[test]
fn check_8b_passes_on_the_restoring_counterterm_and_refuses_eps_structurally() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let ds = stored(&t, "DeltaS1", (0, 0));
    let mut dec = Decider::new(&m, "test/8b");
    let n = check_8b(&m, 1, &ds, &mut dec).expect("DeltaS1 is four-dimensional");
    assert_eq!(n, dec.ledger.obligations().len());
    // (ii): the regularisation symbol in a coefficient refuses BEFORE any decision
    let eps = Atom::var(crate::tree_side::eps());
    let planted = LocalFunctional::integrate(ds.density().scale(m.fields(), &(&eps + &Atom::num(1))).unwrap()).unwrap();
    let mut dec = Decider::new(&m, "test/8b-eps");
    let e = check_8b(&m, 1, &planted, &mut dec).unwrap_err();
    assert_eq!(e.name(), "DeltaSNotFourDimensional");
    assert!(dec.ledger.obligations().is_empty(), "a decision was made before the structural scan");
}

#[test]
fn n1_refuses_a_four_dimensional_term_and_passes_on_the_evanescent_source() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    // DeltaS1 is four-dimensional and not zero: as a "source" it fails N1
    let physical = strip(&m, &stored(&t, "DeltaS1", (0, 0)));
    let mut dec = Decider::new(&m, "test/n1");
    let e = check_n1(&m, 1, &physical, &mut dec).unwrap_err();
    assert_eq!(e.name(), "N1Fails");
    assert!(!dec.ledger.obligations().is_empty());
    // the tagged remainder hatDelta1[0] is evanescent: P of it vanishes
    let hat = strip(&m, &stored(&t, "hatDelta1", (0, 0)));
    let mut dec = Decider::new(&m, "test/n1-hat");
    check_n1(&m, 1, &hat, &mut dec).expect("an evanescent source passes N1");
}

#[test]
fn the_certified_decider_records_one_modular_record_per_obligation_under_the_modules_identity() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    certificate::take();
    certificate::set_producer_fields(&[998_244_353]);
    let scope = "test/double";
    let _g = ScopeGuard::hold();
    let mut dec = Decider::new(&m, scope);
    let ask = Ask::new(Boundary::Vanishes, "n1", "N1", "a1", Some(0));
    let f = strip(&m, &stored(&t, "DeltaS1", (0, 0)));
    let out = dec.decide_by_class(&ask, &f, "a physical term").unwrap();
    assert!(!out.is_empty() && out.iter().all(|(_, z)| !z));
    // an empty operand: counted, no obligation, no record
    dec.decide_by_class(&ask, &LocalFunctional::default(), "nothing").unwrap();
    assert_eq!(dec.ledger.report()["empty_operands_by_stage"]["n1"], 1);
    let recs = certificate::take_scope(scope);
    assert_eq!(recs.len(), dec.ledger.obligations().len());
    for (r, o) in recs.iter().zip(dec.ledger.obligations()) {
        assert_eq!(&r.identity, o);
        assert_eq!(r.operand.as_ref().map(|x| &x.sha256), dec.ledger.operand(o));
        assert!(matches!(r.evidence, Evidence::Modular { .. }));
        assert_eq!(r.producer_fields.as_deref(), Some(&[998_244_353][..]));
    }
    // the gate: a check that may fail releases; the same records under must_hold refuse CheckFails
    let replay = |c: &certificate::Certificate| dec.ledger.operand(&c.identity).cloned();
    certificate::verify(dec.ledger.obligations(), &[], &recs, &[998_244_353], &replay, false).expect("released");
    let e = certificate::verify(dec.ledger.obligations(), &[], &recs, &[998_244_353], &replay, true).unwrap_err();
    assert_eq!(e.name, certificate::RefusalName::CheckFails);
    // an obligation without its record (the production state while the emitter is owed)
    let e = certificate::verify(dec.ledger.obligations(), &[], &recs[1..], &[998_244_353], &replay, false).unwrap_err();
    assert_eq!(e.name, certificate::RefusalName::UnaccountedDecision);
}

// ------------------------------------------------------------------------------ positive admission

/// A direct order-1 store of target 2 written to files with its report (the integration tests' fixture, here so that
/// the `#[cfg(test)]` double of the certified prune can let check 9 through).
mod chain {
    use std::path::PathBuf;

    use serde_json::{Value, json};

    use crate::certificate::sha256_hex;
    use crate::direct_closing::{PRODUCER, VALUE_FORM, rule_text};
    use crate::functional::LocalFunctional;
    use crate::mu_ladder::order_l::LowerInput;
    use crate::spec::Model;
    use crate::store::{Normalisation, OrderStore, Role, StoreEntry};

    pub(super) struct Chain {
        pub dir: PathBuf,
        pub store: PathBuf,
        pub report: PathBuf,
        pub pin: String,
    }

    impl Chain {
        pub fn input(&self) -> LowerInput<'_> {
            LowerInput {
                store: &self.store,
                producer: &self.report,
                producer_pin: &self.pin,
            }
        }
    }

    impl Drop for Chain {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.dir);
        }
    }

    fn entry(name: &str, order: u32, role: Role, slots: Vec<((u32, i32), LocalFunctional)>) -> StoreEntry {
        StoreEntry::new(name, order, role, slots, "direct_closing unit fixture").expect("entry")
    }

    pub(super) fn entries1(m: &Model, t: &OrderStore) -> Vec<StoreEntry> {
        let ds = entry("deltaS1", 1, Role::CtSingular, vec![((0, -1), t.entry("deltaS1").unwrap().coefficient((0, -1)))]);
        let rs = entry("DeltaS1", 1, Role::CtFinite, vec![((0, 0), t.entry("DeltaS1").unwrap().coefficient((0, 0)))]);
        let mut base = OrderStore::new(m.name(), 2).unwrap();
        base.add(ds.clone()).unwrap();
        base.add(rs.clone()).unwrap();
        let a = crate::direct_closing::close::tests::fixture("direct_closing/tests.rs:chain::entries1", || {
            crate::direct_sources::sources_a(m, &base, 1, 1)
        })
        .expect("a1");
        let slots = (0..2)
            .map(|n| ((0, n as i32), crate::tree_side::with_loop_factor(m, &a.get(n).unwrap(), 1).unwrap()))
            .collect();
        vec![ds, rs, entry("a1", 1, Role::Breaking, slots)]
    }

    /// The entries of a direct order-2 store of target 3 (`store_shape(2, 3)`): `deltaS1`, `DeltaS1` of the tagged
    /// store; `deltaS2` its `deltaS1` pole carried at loop order 2 (`(0, -2)` a stored zero) and `DeltaS2` its
    /// `DeltaS1` carried at loop order 2 (unit fixtures, non-closing entries); `a1` through `eps^2` and `a2`
    /// through `eps^1` by `direct_sources::sources_a` on them, with their loop factors.
    pub(super) fn entries2(m: &Model, t: &OrderStore) -> Vec<StoreEntry> {
        let relabel = |f: &LocalFunctional| {
            let bare = crate::brst::without_loop_factor(m.fields(), f, 1).unwrap();
            crate::tree_side::with_loop_factor(m, &bare, 2).unwrap()
        };
        let pole = t.entry("deltaS1").unwrap().coefficient((0, -1));
        let finite = t.entry("DeltaS1").unwrap().coefficient((0, 0));
        let ds1 = entry("deltaS1", 1, Role::CtSingular, vec![((0, -1), pole.clone())]);
        let rs1 = entry("DeltaS1", 1, Role::CtFinite, vec![((0, 0), finite.clone())]);
        let ds2 = entry(
            "deltaS2",
            2,
            Role::CtSingular,
            vec![((0, -1), relabel(&pole)), ((0, -2), LocalFunctional::default())],
        );
        let rs2 = entry("DeltaS2", 2, Role::CtFinite, vec![((0, 0), relabel(&finite))]);
        let mut base = OrderStore::new(m.name(), 3).unwrap();
        for e in [&ds1, &rs1, &ds2, &rs2] {
            base.add(e.clone()).unwrap();
        }
        let source = |j: u32, upto: u32| -> Vec<((u32, i32), LocalFunctional)> {
            let a = crate::direct_closing::close::tests::fixture("direct_closing/tests.rs:chain::entries2", || {
                crate::direct_sources::sources_a(m, &base, j, upto)
            })
            .expect("a source");
            (0..=upto)
                .map(|n| ((0u32, n as i32), crate::tree_side::with_loop_factor(m, &a.get(n).unwrap(), j).unwrap()))
                .collect()
        };
        let (a1, a2) = (source(1, 2), source(2, 1));
        vec![ds1, rs1, entry("a1", 1, Role::Breaking, a1), ds2, rs2, entry("a2", 2, Role::Breaking, a2)]
    }

    pub(super) fn write(name: &str, m: &Model, entries: Vec<StoreEntry>) -> Chain {
        write_at(name, m, entries, 1, 2)
    }

    /// [`write`] with the provenance (store and report) edited by `edit` (a planted stage scope).
    pub(super) fn write_with(name: &str, m: &Model, entries: Vec<StoreEntry>, edit: impl Fn(&mut Value)) -> Chain {
        write_with_at(name, m, entries, 1, 2, edit)
    }

    /// [`write`] for a store of order `order` and target `target`: from order 2 its provenance carries the lower
    /// chain's three digests (check 6, `PROVENANCE_LOWER_CHAIN`) and its report the `producer_offsets` (a
    /// report-only key, `PROVENANCE_REPORT_ONLY`); one external space per order `1..=order`.
    pub(super) fn write_at(name: &str, m: &Model, entries: Vec<StoreEntry>, order: u32, target: u32) -> Chain {
        write_with_at(name, m, entries, order, target, |_| {})
    }

    /// THE one helper: a store of order `order` and target `target`, its provenance (store and report) edited last
    /// by `edit`.
    pub(super) fn write_with_at(
        name: &str,
        m: &Model,
        entries: Vec<StoreEntry>,
        order: u32,
        target: u32,
        edit: impl Fn(&mut Value),
    ) -> Chain {
        let dir = std::env::temp_dir().join(format!("dc_unit_{}_{name}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let spaces: serde_json::Map<String, Value> =
            (1..=order).map(|j| (j.to_string(), json!(crate::direct::D_DIMENSIONAL))).collect();
        let mut prov = json!({"producer": PRODUCER, "order": order, "target": target, "value_form": VALUE_FORM,
            "direct_option": "A", "binding": {"kind": crate::mu_ladder::binding::BindingKind::GateVerdictDirect.report_kind(), "pin": "7".repeat(64)},
            "final": crate::mu_ladder::provenance::decide(
                crate::mu_ladder::provenance::Outcome::Step { store_written: true, checks_passed: true }, true),
            "prime_sampling": {"seed": 0, "prime_offset": 0, "default": true},
            "external_space": Value::Object(spaces)});
        if order >= 2 {
            prov["lower_store_sha256"] = json!("1".repeat(64));
            prov["producer_report_sha256"] = json!("2".repeat(64));
            prov["producer_report_pin"] = json!("2".repeat(64));
        }
        edit(&mut prov);
        let mut s = OrderStore::new(m.name(), target).unwrap();
        for e in entries {
            let restoring = e.name.strip_prefix("DeltaS").and_then(|j| j.parse::<u32>().ok());
            let entry_name = e.name.clone();
            s.add(e).unwrap();
            if let Some(j) = restoring {
                s.set_restoring_normalisation(&entry_name, Normalisation::Strict).unwrap();
                s.set_restoring_rule(&entry_name, &rule_text(j)).unwrap();
            }
        }
        s.set_provenance(prov.clone());
        let text = s.to_native_json().unwrap();
        let store = dir.join("store.json");
        std::fs::write(&store, &text).unwrap();
        let mut r: Value = prov.clone();
        r["store"] = json!({"sha256": sha256_hex(text.as_bytes())});
        r["producer_fields"] = json!([998_244_353_u64]);
        r["provenance"] = prov;
        if order >= 2 {
            r["provenance"]["producer_offsets"] = json!([0]);
        }
        let bytes = serde_json::to_vec(&r).unwrap();
        let report = dir.join("report.json");
        std::fs::write(&report, &bytes).unwrap();
        Chain {
            dir,
            store,
            report,
            pin: sha256_hex(&bytes),
        }
    }
}

#[test]
fn with_the_prune_double_a_consistent_store_is_admitted_and_check_9_refuses_its_plant() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let c = chain::write("pass", &m, chain::entries1(&m, &t));
    let a = super::admit_lower(&m, &c.input(), 2, 2, crate::direct::DirectOptionLabel::A, &[1_000_000_007]).expect("admitted");
    assert_eq!((a.order(), a.consumer(), a.target()), (1, 2, 2));
    assert_eq!(a.producer_fields(), [998_244_353]);
    assert_eq!(a.report()["producer_fields"]["declared"], serde_json::json!([998_244_353_u64, 1_000_000_007_u64]));
    let obl = a.ledger().obligations();
    let empty = &a.report()["decisions"]["empty_operands_by_stage"];
    let seen = |stage: &str| obl.iter().filter(|o| o.stage == stage).count() as u64 + empty[stage].as_u64().unwrap_or(0);
    // DeltaS1 is four-dimensional: its difference with its limit is syntactically zero, counted, no obligation
    assert!(seen("deltaS_four_dim") >= 1, "8b was not asked");
    assert!(seen("source_of_store") >= 2, "check 9 saw fewer than the two slots of a1");
    assert!(seen("n1") >= 1, "N1 was not asked");
    let scope = super::producer_scope_admission(a.report()["lower_store_sha256"].as_str().unwrap());
    assert!(obl.iter().all(|o| o.scope == scope));
    // the production decider (orders::zero_in_check_certified) records one record per obligation; the gate releases
    // them as checks that must hold (8b, 9 and N1 held)
    assert_eq!(a.records().len(), obl.len());
    let replay = |c: &certificate::Certificate| a.ledger().operand(&c.identity).cloned();
    certificate::verify(obl, &[], a.records(), a.required_fields(), &replay, true).expect("the admission's records verify");
    // the token is bound: another order or another model refuses AdmittedLowerMismatch
    a.bound_to(&m, 2, "test").expect("the same order and model");
    assert_eq!(a.bound_to(&m, 3, "test").unwrap_err().name(), "AdmittedLowerMismatch");
    let other = Model::builtin("sm").expect("sm");
    assert_eq!(a.bound_to(&other, 2, "test").unwrap_err().name(), "AdmittedLowerMismatch");
    // the required producer fields are bound to the token: after another admission with other primes, installing
    // A's fields restores them (the A-B-A sequence; its composition half is tested with the composition)
    assert_eq!(a.required_fields(), [998_244_353, 1_000_000_007]);
    let c2 = chain::write("pass_b", &m, chain::entries1(&m, &t));
    let b = super::admit_lower(&m, &c2.input(), 2, 2, crate::direct::DirectOptionLabel::A, &[1_000_003]).expect("admitted");
    assert_eq!(certificate::producer_fields(), Some(vec![1_000_003, 998_244_353]));
    a.install_fields();
    assert_eq!(certificate::producer_fields(), Some(vec![998_244_353, 1_000_000_007]));
    assert_eq!(b.required_fields(), [1_000_003, 998_244_353]);
    // SourceNotOfStore: a1[0] doubled
    let mut es = chain::entries1(&m, &t);
    for e in &mut es {
        if e.name == "a1" {
            let f = e.laurent[&(0, 0)].clone();
            assert!(!f.is_zero(), "the fixture's a1[0] is not zero");
            e.laurent.insert((0, 0), LocalFunctional::integrate(f.density() + f.density()).unwrap());
        }
    }
    let c = chain::write("source_plant", &m, es);
    let e = super::admit_lower(&m, &c.input(), 2, 2, crate::direct::DirectOptionLabel::A, &[]).unwrap_err();
    assert_eq!(e.name(), "SourceNotOfStore");
}

/// A lower store solved under `stages_1_2` is never read as checked by stage 4 (refused before order, target and
/// binding); an unreadable scope is refused by name; a `no_stage5` store (stage 4 checked) is admitted.
#[test]
fn a_stages_1_2_lower_store_is_never_admitted_as_checked_by_stage_4() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let a = crate::direct::DirectOptionLabel::A;
    let scoped = |name: &str, v: serde_json::Value| {
        chain::write_with(name, &m, chain::entries1(&m, &t), move |p| p["stage_scope"] = v.clone())
    };
    let c = scoped("scope12", serde_json::json!("stages_1_2"));
    let e = super::admit_lower(&m, &c.input(), 2, 2, a, &[]).unwrap_err();
    assert_eq!(e.name(), "LowerStoreStage4Unchecked", "{e}");
    let c = scoped("scope_bad", serde_json::json!("everything"));
    assert_eq!(super::admit_lower(&m, &c.input(), 2, 2, a, &[]).unwrap_err().name(), "UnknownStageScope");
    let c = scoped("scope_ns5", serde_json::json!("no_stage5"));
    super::admit_lower(&m, &c.input(), 2, 2, a, &[1_000_000_007]).expect("a no_stage5 store checked stage 4");
}

#[test]
fn check_9_refuses_a_recomputed_slot_it_did_not_reach_and_never_reads_it_as_zero() {
    // Check 9's recomputed slot a^(j)[eps^n] above the recomputation's `upto` is refused SourceNotOfStore (it was
    // `unwrap_or_default()`: zero); the plant is a test through the function (a real recomputation reaches every slot
    // it is asked for)
    let a = crate::direct_sources::SourceSeries { terms: std::collections::BTreeMap::new(), upto: 0 };
    assert!(super::admission::recomputed_slot(&a, "a1", 1, 0).expect("slot 0, a computed zero").is_zero());
    let e = super::admission::recomputed_slot(&a, "a1", 1, 1).unwrap_err();
    assert_eq!(e.name(), "SourceNotOfStore");
    assert!(e.detail().contains("a1 at eps^1") && e.detail().contains("never read as zero"), "{e}");
}


// ------------------------------------------------------------------------------ c2: the composition and M13 (revisions 10-13)

fn admitted(name: &str, m: &Model, t: &OrderStore, primes: &[u64]) -> (chain::Chain, super::AdmittedLower) {
    let c = chain::write(name, m, chain::entries1(m, t));
    let a = super::admit_lower(m, &c.input(), 2, 2, crate::direct::DirectOptionLabel::A, primes).expect("admitted");
    (c, a)
}

/// The order-2 store of target 3 ([`chain::entries2`]) written and admitted for the consuming order 3.
fn admitted2(name: &str, m: &Model, t: &OrderStore, primes: &[u64]) -> (chain::Chain, super::AdmittedLower) {
    let c = chain::write_at(name, m, chain::entries2(m, t), 2, 3);
    let a = super::admit_lower(m, &c.input(), 3, 3, crate::direct::DirectOptionLabel::A, primes).expect("admitted");
    (c, a)
}

#[test]
fn the_composition_of_order_two_holds_exactly_the_contracts_entries() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let (_c, a) = admitted("compose", &m, &t, &[]);
    let composed = super::composition(&m, &a, 2).expect("the composition");
    let s = composed.store();
    let names: Vec<&str> = s.entries().iter().map(|e| e.name.as_str()).collect();
    assert_eq!(names, ["S0", "Delta1", "deltaS1", "DeltaS1", "a1", "bd_deltaS1", "bd_DeltaS1"]);
    let a1 = s.entry("a1").unwrap();
    assert_eq!(a1.laurent.keys().copied().collect::<Vec<_>>(), [(0, 0)]);
    assert_eq!(a1.laurent[&(0, 0)], a.store().entry("a1").unwrap().laurent[&(0, 0)], "the stored value, unchanged");
    assert_eq!(s.restoring_rule("DeltaS1"), Some(super::rule_text(1).as_str()));
    // the images are the writer's own (full_store's) construction
    let images = crate::writer::bd_images(&m, a.store()).unwrap();
    assert_eq!(s.entry("bd_deltaS1").unwrap(), &images[0]);
    assert_eq!(s.entry("bd_DeltaS1").unwrap(), &images[1]);
    // The composition carries its certified prune BY VALUE: Delta1's, bound exact_from_model / brst_breaking;
    // the b_d images make none (writer::bd_images applies b_d directly)
    let ev = composed.prunes().evidence();
    assert_eq!(ev.len(), 1, "the composition's prunes: {ev:?}");
    let exact: Vec<_> = ev
        .iter()
        .filter(|e| e.binding == certificate::PruneBinding::ExactFromModel { source: "brst_breaking" })
        .collect();
    assert_eq!(exact.len(), 1, "Delta1's one prune: {ev:?}");
    assert!(exact[0].invocation.producer_fields.is_empty());
}

#[test]
fn the_token_is_bound_to_its_order_model_and_fields_a_b_a() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let (_ca, a) = admitted("aba_a", &m, &t, &[1_000_000_007]);
    let (_cb, b) = admitted("aba_b", &m, &t, &[1_000_003]);
    assert_eq!(certificate::producer_fields(), Some(vec![1_000_003, 998_244_353]));
    // composition on A's token installs A's fields under the lock
    super::composition(&m, &a, 2).expect("A's composition");
    assert_eq!(certificate::producer_fields().as_deref(), Some(a.required_fields()));
    super::composition(&m, &b, 2).expect("B's composition");
    assert_eq!(certificate::producer_fields().as_deref(), Some(b.required_fields()));
    // reuse for another order or another model (c > REVIEWED_COMPOSITION_ORDER is refused before the token is looked
    // at)
    assert_eq!(super::composition(&m, &a, 1).unwrap_err().name(), "AdmittedLowerMismatch");
    let other = Model::builtin("sm").unwrap();
    assert_eq!(super::composition(&other, &a, 2).unwrap_err().name(), "AdmittedLowerMismatch");
    let (dir, p) = bound("aba_pub", &serde_json::json!({}));
    let e = super::admit_run_model(&m, &a, 1, "{}", "{}", &p).unwrap_err();
    assert_eq!(e.name(), "AdmittedLowerMismatch");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn m13_of_an_order_four_step_is_refused_before_its_inputs_are_read() {
    // The cap is REVIEWED_COMPOSITION_ORDER = 3
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let (_c, a) = admitted("m13_o4", &m, &t, &[1_000_000_007]);
    let (dir, p) = bound("m13_o4_pub", &serde_json::json!({}));
    // the step's path (its own lock, binding check and fields): c > 3 is refused first; the publication and the
    // model texts (here not even JSON models) are never read
    let e = super::compose::admit_run_model_locked(&m, &a, 4, "not a model", "not a model", Some(&p), None).unwrap_err();
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(e.name(), "DirectAdmissionBeyondOrderThree", "{e}");
    assert_eq!(super::compose::REVIEWED_COMPOSITION_ORDER, 3);
}

#[test]
fn order_four_is_refused_first_by_every_entry_that_composes() {
    // composition, admit_run_model and composition_step refuse c > 3 FIRST, before any admission
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let (_c, a) = admitted("o4_first", &m, &t, &[]);
    // the token is for order 2: its binding check would refuse AdmittedLowerMismatch; c > 3 comes first
    let e = super::composition(&m, &a, 4).unwrap_err();
    assert_eq!(e.name(), "DirectAdmissionBeyondOrderThree");
    assert!(
        e.detail().contains("the order-4 composition (a3 and loop-order-3 constants in the model) is not verified in this build"),
        "{e}"
    );
    let (dir, p) = bound("o4_first_pub", &serde_json::json!({}));
    let e = super::admit_run_model(&m, &a, 4, "{}", "{}", &p).unwrap_err();
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(e.name(), "DirectAdmissionBeyondOrderThree");
    // composition_step: nothing admitted (an admission would refuse LowerProducerUnreadable on these paths)
    let none = std::path::Path::new("/nonexistent/dc_unit_o4_first");
    let pin = "a".repeat(64);
    let r = super::composition_step(&super::CompositionInputs {
        model: &m,
        lower: crate::mu_ladder::order_l::LowerInput { store: none, producer: none, producer_pin: &pin },
        order: 4,
        target: 4,
        option: crate::direct::DirectOptionLabel::A,
    })
    .err()
    .expect("refused");
    assert_eq!(r.refusal.name(), "DirectAdmissionBeyondOrderThree", "{}", r.refusal);
    assert!(r.evidence.get("lower").is_none(), "nothing admitted: {}", r.evidence);
    // the order-3 composition is NOT refused by the gate: on these paths composition_step goes on to the admission,
    // which refuses by its own name (LowerProducerUnreadable: the report is not there)
    let r = super::composition_step(&super::CompositionInputs {
        model: &m,
        lower: crate::mu_ladder::order_l::LowerInput { store: none, producer: none, producer_pin: &pin },
        order: 3,
        target: 3,
        option: crate::direct::DirectOptionLabel::A,
    })
    .err()
    .expect("refused");
    assert_eq!(r.refusal.name(), "LowerProducerUnreadable", "{}", r.refusal);
}

/// The composition `C_3` from an admitted order-2 store of target 3 holds exactly the twelve entries in that order;
/// the token is bound to its consuming order; the admission's target checks.
#[test]
fn the_composition_of_order_three_holds_exactly_the_contracts_entries() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    // admit_lower(S2(., 3), 3, 3) passes
    let (c, a) = admitted2("compose_o3", &m, &t, &[]);
    assert_eq!((a.order(), a.consumer(), a.target()), (2, 3, 3));
    let composed = super::composition(&m, &a, 3).expect("the composition of order 3");
    let s = composed.store();
    let names: Vec<&str> = s.entries().iter().map(|e| e.name.as_str()).collect();
    assert_eq!(
        names,
        [
            "S0", "Delta1", "deltaS1", "DeltaS1", "deltaS2", "DeltaS2", "a1", "a2", "bd_deltaS1", "bd_DeltaS1",
            "bd_deltaS2", "bd_DeltaS2"
        ]
    );
    assert!(s.entries().iter().all(|e| e.vertex), "every entry is a vertex");
    // a1 and a2 at key (0, 0) only, the stored values unchanged (loop factors kept)
    for name in ["a1", "a2"] {
        let e = s.entry(name).unwrap();
        assert_eq!(e.laurent.keys().copied().collect::<Vec<_>>(), [(0, 0)], "{name}");
        assert_eq!(e.laurent[&(0, 0)], a.store().entry(name).unwrap().laurent[&(0, 0)], "{name}: the stored value");
    }
    // the counterterms copied with their normalisation and rule
    for j in [1, 2] {
        let name = super::restoring_name(j);
        assert_eq!(s.entry(&name).unwrap(), a.store().entry(&name).unwrap(), "{name}");
        assert!(matches!(s.restoring_normalisation(&name), Some(crate::store::Normalisation::Strict)), "{name}");
        assert_eq!(s.restoring_rule(&name), Some(super::rule_text(j).as_str()), "{name}");
        let singular = super::singular_name(j);
        assert_eq!(s.entry(&singular).unwrap(), a.store().entry(&singular).unwrap(), "{singular}");
    }
    // the images are the writer's own construction, in its order
    let images = crate::writer::bd_images(&m, a.store()).unwrap();
    assert_eq!(images.len(), 4);
    for (i, name) in ["bd_deltaS1", "bd_DeltaS1", "bd_deltaS2", "bd_DeltaS2"].into_iter().enumerate() {
        assert_eq!(s.entry(name).unwrap(), &images[i], "{name}");
    }
    // the provenance: order 3, target 3, the two sources with their class counts
    let prov = s.provenance().expect("the composition's provenance");
    assert_eq!((prov["order"].as_u64(), prov["target"].as_u64()), (Some(3), Some(3)));
    let sources: Vec<&str> = prov["sources"].as_array().unwrap().iter().map(|x| x["entry"].as_str().unwrap()).collect();
    assert_eq!(sources, ["a1", "a2"]);
    assert!(prov["sources"].as_array().unwrap().iter().all(|x| x["classes"].is_u64()), "{prov}");
    // one prune: Delta1's
    let ev = composed.prunes().evidence();
    assert_eq!(ev.len(), 1, "the composition's prunes: {ev:?}");
    assert_eq!(ev[0].binding, certificate::PruneBinding::ExactFromModel { source: "brst_breaking" });
    // The token admitted for c = 3 used at c = 2, and a token admitted for c = 2 used at c = 3, refuse
    assert_eq!(super::composition(&m, &a, 2).unwrap_err().name(), "AdmittedLowerMismatch");
    let (_c1, a1) = admitted("compose_o3_low", &m, &t, &[]);
    assert_eq!(super::composition(&m, &a1, 3).unwrap_err().name(), "AdmittedLowerMismatch");
    let (dir, p) = bound("compose_o3_pub", &serde_json::json!({}));
    let e = super::admit_run_model(&m, &a1, 3, "{}", "{}", &p).unwrap_err();
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(e.name(), "AdmittedLowerMismatch", "{e}");
    // An order-2 report of target 2 consumed at (3, 3) refuses by check 4 (before its store is decoded); (3, 2)
    // refuses before anything is read
    let low = chain::write_at("compose_o3_t2", &m, Vec::new(), 2, 2);
    let e = super::admit_lower(&m, &low.input(), 3, 3, crate::direct::DirectOptionLabel::A, &[]).unwrap_err();
    assert_eq!(e.name(), "LowerProducerTarget", "{e}");
    let e = super::admit_lower(&m, &c.input(), 3, 2, crate::direct::DirectOptionLabel::A, &[]).unwrap_err();
    assert_eq!(e.name(), "OrderOutsideTarget", "{e}");
}

/// The sources' structural refusals at c = 3, on planted stores through `source_entry` (the composition's first
/// statements).
#[test]
fn the_sources_eps_terms_and_one_leg_classes_are_refused_at_order_three() {
    let m = model();
    let t = tagged(&m);
    let nonzero = stored(&t, "DeltaS1", (0, 0));
    assert!(!nonzero.is_zero());
    let zero = LocalFunctional::default;
    let source = |target: u32, j: u32, slots: Vec<((u32, i32), LocalFunctional)>| {
        let mut s = OrderStore::new(m.name(), target).unwrap();
        let name = super::source_name(j);
        s.add(StoreEntry::new(&name, j, crate::store::Role::Breaking, slots, "plant").unwrap()).unwrap();
        s
    };
    // A non-zero a1[2] is refused at c = 3 (n <= c - j = 2), not at c = 2
    let s = source(3, 1, vec![((0, 0), zero()), ((0, 1), zero()), ((0, 2), nonzero.clone())]);
    let e = super::compose::source_entry(&s, 1, 3).unwrap_err();
    assert_eq!(e.name(), "EpsTermInSource");
    assert!(e.detail().contains("a1 has a non-zero eps^2 slot"), "{e}");
    super::compose::source_entry(&s, 1, 2).expect("a1[2] is not read at c = 2");
    // a non-zero a2[1] is refused at c = 3
    let s = source(3, 2, vec![((0, 0), zero()), ((0, 1), nonzero.clone())]);
    let e = super::compose::source_entry(&s, 2, 3).unwrap_err();
    assert_eq!(e.name(), "EpsTermInSource");
    assert!(e.detail().contains("a2 has a non-zero eps^1 slot"), "{e}");
    // in a store of target 4, a non-zero a1[3] is not read at c = 3 (n > c - j)
    let s = source(4, 1, vec![((0, 0), zero()), ((0, 1), zero()), ((0, 2), zero()), ((0, 3), nonzero.clone())]);
    super::compose::source_entry(&s, 1, 3).expect("a1[3] is not read at c = 3");
    // A one-leg class in a2 is refused at c = 3; the same class in a1 is still refused at c = 2
    let one_leg = || {
        LocalFunctional::from_oracle(m.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)").unwrap()
    };
    let s = source(3, 2, vec![((0, 0), one_leg()), ((0, 1), zero())]);
    let e = super::compose::source_entry(&s, 2, 3).unwrap_err();
    assert_eq!(e.name(), "SourceOneLegClassOwed");
    assert!(e.detail().starts_with("a2 has the one-leg classes"), "{e}");
    let s = source(2, 1, vec![((0, 0), one_leg()), ((0, 1), zero())]);
    assert_eq!(super::compose::source_entry(&s, 1, 2).unwrap_err().name(), "SourceOneLegClassOwed");
}

#[test]
fn the_symbolic_arms_refuse_by_their_owed_names() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    // the token and the chain made on the numeric model; then the double makes the same model "symbolic"
    let (c, a) = admitted("symbolic_arms", &m, &t, &[1_000_000_007]);
    let (dir, p) = bound("symbolic_arms_pub", &serde_json::json!({}));
    test_double::symbolic_on();
    let admission =
        super::admit_lower(&m, &c.input(), 2, 2, crate::direct::DirectOptionLabel::A, &[1_000_000_007]).err().map(|e| e.name());
    let composition = super::composition(&m, &a, 2).err().map(|e| e.name());
    let m13 = super::admit_run_model(&m, &a, 2, "{}", "{}", &p).err().map(|e| e.name());
    test_double::symbolic_off();
    let _ = std::fs::remove_dir_all(&dir);
    // admission check 9 (after checks 0 to 8b); the composition and M13 before anything is composed or
    // read; check 9 runs on a symbolic model as on a numeric one (the arm lifted; no owed refusal)
    assert_eq!(admission, None);
    // The composition is formed on a symbolic model (its store carries the multiplicity's symbol; none on this
    // numeric model under the double)
    assert_eq!(composition, None);
    assert_eq!(m13.as_deref(), Some("SymbolicModelAdmissionOwed"));
}

#[test]
fn o3a_the_steps_prime_survives_the_admission_and_an_independent_one_is_refused_by_the_gate() {
    // The caller's independent prime is KEPT among the declared producers (caller ∪ lower, not replaced) and so
    // reaches the prune gate inside check 9's recomputation, which refuses it FieldsOverlap before the step's gate
    // is reached (it was refused at the step's release before the merge); the fail-closed bd_image reaches the
    // report as `Layer`, its inner name asserted through the Display
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let independent = crate::exact::decision_fields()
        .iter()
        .find(|f| f.role == crate::exact::FieldRole::Independent)
        .expect("an independent decision field")
        .field
        .p();
    let c = chain::write("o3a", &m, chain::entries1(&m, &t));
    let e = super::admit_lower(&m, &c.input(), 2, 2, crate::direct::DirectOptionLabel::A, &[independent]).unwrap_err();
    assert_eq!(e.name(), "Layer", "{e}");
    let text = e.to_string();
    assert!(text.contains("check 9"), "{e}");
    assert!(text.contains(&certificate::RefusalName::FieldsOverlap.to_string()), "{e}");
    assert!(text.contains(&format!("the independent field {independent} ")), "the caller's prime survived: {e}");
}

#[test]
fn n3a_a_class_bases_prime_at_the_ninth_prime_is_declared_and_refused_by_the_gate() {
    // The primes class_bases.jsonl was sampled at are the step's producing fields; a basis sampled at the 9th
    // prime (the first independent decision field) fires FieldsOverlap at the gate (the fixture's tree side runs
    // on the certified prune merge)
    let _s = test_double::guard();
    let ninth = crate::exact::PrimeSequence::standard()
        .nth(crate::exact::RECONSTRUCTION_PRIMES)
        .expect("the sequence is infinite")
        .p();
    assert!(
        crate::exact::decision_fields()
            .iter()
            .any(|f| f.role == crate::exact::FieldRole::Independent && f.field.p() == ninth),
        "the 9th prime is an independent decision field"
    );
    // the class record's arithmetic is the engine's declaration, exactly
    let record = serde_json::json!({"header": {"class": "B_gh_B", "arithmetic": crate::networks::formats::arithmetic_json()}})
        .to_string();
    let bases: std::collections::BTreeMap<String, Option<Vec<u64>>> = [("B_gh_B".to_owned(), Some(vec![ninth]))].into();
    let (fields, report) =
        super::step::declared_fields(&[], &[("r.json".to_owned(), record)], &bases).expect("declared");
    assert!(fields.contains(&ninth), "{report}");
    // the closing fixture under these fields, installed as the step installs them at l = 1
    let case = super::close::tests::Case::new();
    let cm = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    let (neg, sum) = (super::close::tests::neg, super::close::tests::sum);
    let data = case.data(vec![((0, 1), sum(&[&f, &neg(cm, &tm1)])), ((0, 0), sum(&[&x, &neg(cm, &t0)]))], vec![]);
    let (_lock, _scope) = super::close::tests::hold();
    certificate::set_producer_fields(&fields);
    test_double::fit_on();
    let ctx = super::close::tests::ctx_of(cm, 1);
    let core = super::closing::Core {
        target: 2,
        option: crate::direct::DirectOptionLabel::A,
        space: crate::direct::ExternalSpace::DDimensional,
        lower: None,
        run_model: None,
        binding: (crate::mu_ladder::binding::BindingKind::GateVerdictDirect, "7".repeat(64)),
        join: None,
        sampling: serde_json::json!({"seed": 0, "prime_offset": 0, "default": true}),
        fields: fields.clone(),
        symbolic: false,
        provisional: false,
        scope: crate::direct_closing::StepScope::full(),
    };
    let mut dec = Decider::new(cm, &super::closing::producer_scope_step(1, 2));
    let mut ev = serde_json::json!({});
    let closed = super::closing::close_order(&ctx, &data, &core, &mut dec, &mut ev)
        .unwrap_or_else(|r| panic!("{}: {}", r.refusal.name(), r.refusal));
    let e = super::closing::release(&core, &dec, closed.fitted_keys).unwrap_err();
    test_double::fit_off();
    certificate::take();
    assert_eq!(e.name(), "FieldsOverlap", "{e}");
}

/// `Delta1` of the composition is the certified prune, carried by value and bound `exact_from_model` /
/// `brst_breaking`; its input RECOMPUTES from the model (`PruneEvidence::check_binding`), and against another
/// model it is `ExactInputMismatch`. (Before the merge this test asserted `CertifiedPruneOwed`, the deleted
/// double's refusal.)
#[test]
fn delta1_of_the_composition_is_the_certified_prune_bound_exact_from_model() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let (_c, a) = admitted("prune", &m, &t, &[]);
    let composed = super::composition(&m, &a, 2).expect("the composition");
    let delta1 = composed
        .prunes()
        .evidence()
        .into_iter()
        .find(|e| e.binding == certificate::PruneBinding::ExactFromModel { source: "brst_breaking" })
        .expect("Delta1's prune");
    delta1.check_binding(&m).expect("its input recomputes from the model");
    let other = Model::builtin("sm").expect("sm");
    let e = delta1.check_binding(&other).unwrap_err();
    assert!(e.starts_with("ExactInputMismatch:"), "{e}");
}

/// `fixture_eps_source`: `deltaS1` with a coefficient `1 + d^2`, so that the tree side's expansion `d = 4 - 2 eps`
/// gives `a1` a genuine non-zero `eps^1` slot; written, read back and admitted by check 9; the composition of order
/// two refuses it.
#[test]
fn a_genuine_positive_power_source_is_admitted_and_refused_by_the_composition() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let d = Atom::var(crate::functional::heads().d);
    let pole = t.entry("deltaS1").unwrap().coefficient((0, -1));
    let factor = &Atom::num(1) + &(&d * &d);
    let planted = LocalFunctional::integrate(pole.density().scale(m.fields(), &factor).unwrap()).unwrap();
    let mut es = chain::entries1(&m, &t);
    es[0].laurent.insert((0, -1), planted.clone());
    // the source recomputed from the planted pole (a unit-test fixture: a non-closing entry)
    let mut base = OrderStore::new(m.name(), 2).unwrap();
    base.add(es[0].clone()).unwrap();
    base.add(es[1].clone()).unwrap();
    let a = super::close::tests::fixture("direct_closing/tests.rs:a_genuine_positive_power_source", || {
        crate::direct_sources::sources_a(&m, &base, 1, 1)
    })
    .unwrap();
    assert!(!a.get(1).unwrap().is_zero(), "the fixture has no eps^1 term");
    es[2] = StoreEntry::new(
        "a1",
        1,
        crate::store::Role::Breaking,
        (0..2).map(|n| ((0, n as i32), crate::tree_side::with_loop_factor(&m, &a.get(n).unwrap(), 1).unwrap())).collect::<Vec<_>>(),
        "fixture_eps_source",
    )
    .unwrap();
    let c = chain::write("eps_source", &m, es);
    let tok = super::admit_lower(&m, &c.input(), 2, 2, crate::direct::DirectOptionLabel::A, &[]).expect("check 9 admits it");
    assert!(!tok.store().entry("a1").unwrap().laurent[&(0, 1)].is_zero(), "the slot survived write and read");
    assert_eq!(super::composition(&m, &tok, 2).unwrap_err().name(), "EpsTermInSource");
}

#[test]
fn a_one_leg_source_class_is_refused_by_the_composition() {
    let m = model();
    let one_leg = LocalFunctional::from_oracle(m.fields(), "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)").unwrap();
    let mut s = OrderStore::new(m.name(), 2).unwrap();
    s.add(
        StoreEntry::new("a1", 1, crate::store::Role::Breaking, [((0, 0), one_leg), ((0, 1), LocalFunctional::default())], "plant")
            .unwrap(),
    )
    .unwrap();
    assert_eq!(super::compose::source_entry(&s, 1, 2).unwrap_err().name(), "SourceOneLegClassOwed");
}

/// The consuming run's verified verdict: a passing `gamma5-groups-gate-verdict/3` (admitted through the
/// `DirectVerdict::admit`) whose direct run evidence, of the verdict's own run, pins `pin` as
/// `publication_manifest_sha256` (`None`: null); admitted at order 2.
fn consuming_verdict(pin: Option<&str>) -> crate::mu_ladder::binding::VerifiedBinding {
    consuming_verdict_at(pin, 2)
}

/// [`consuming_verdict`] admitted for records of order `order`.
fn consuming_verdict_at(pin: Option<&str>, order: u32) -> crate::mu_ladder::binding::VerifiedBinding {
    use crate::mu_ladder::binding::{
        BindingInput, DIRECT_RUN_EVIDENCE_SCHEMA, DirectRunEvidence, Sha256Hex, VerifiedBinding, test_direct_verdict,
        test_run,
    };
    let ev = DirectRunEvidence {
        schema: DIRECT_RUN_EVIDENCE_SCHEMA.into(),
        run: Some(test_run()),
        publication_manifest_sha256: pin.map(|p| Sha256Hex::parse(p).expect("a sha256 pin")),
        ..Default::default()
    };
    let bytes = serde_json::to_vec(&test_direct_verdict(&ev)).unwrap();
    let pin = certificate::sha256_hex(&bytes);
    VerifiedBinding::admit(&BindingInput { bytes: &bytes, pin: &pin }, order).expect("a /3 verdict")
}

/// A manifest file `doc` in a fresh directory, bound by a verdict that pins it (the refusals of a test come before its
/// files are read).
fn bound(name: &str, doc: &serde_json::Value) -> (std::path::PathBuf, super::BoundPublication) {
    let dir = std::env::temp_dir().join(format!("dc_unit_{}_{name}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let bytes = serde_json::to_vec(doc).unwrap();
    let path = dir.join("manifest.json");
    std::fs::write(&path, &bytes).unwrap();
    let b = super::bind_publication(&consuming_verdict(Some(&certificate::sha256_hex(&bytes))), &path).expect("bound");
    (dir, b)
}

/// A publication of a test (check 10), made as the publishing process makes it: the ORIGINAL composition written to
/// its file; the component model written from that file READ BACK (`feynkit-multiplet-writer write --as-is --layout
/// component`, whose tool block states the store's sha256); its decision file; the manifest by
/// [`super::publication_manifest`] from the publishing token and its chain's producer report; the manifest's pin.
struct Published {
    dir: std::path::PathBuf,
    manifest: std::path::PathBuf,
    doc: serde_json::Value,
    pin: String,
    model_text: String,
    composition_sha256: String,
}

impl Published {
    /// The manifest bound by the consuming run's verdict that pins it.
    fn bind(&self) -> super::BoundPublication {
        super::bind_publication(&consuming_verdict(Some(&self.pin)), &self.manifest).expect("bound")
    }

    /// Writes `doc` as the manifest and pins it.
    fn repin(&mut self, doc: serde_json::Value) {
        let bytes = serde_json::to_vec(&doc).unwrap();
        std::fs::write(&self.manifest, &bytes).unwrap();
        self.pin = certificate::sha256_hex(&bytes);
        self.doc = doc;
    }

    /// `text` as the published component model, pinned.
    fn with_model(&mut self, text: &str) {
        let mut doc = self.doc.clone();
        doc["models"][0]["model_sha256"] = certificate::sha256_hex(text.as_bytes()).into();
        self.repin(doc);
    }
}

impl Drop for Published {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

fn publish(name: &str, m: &Model, a: &super::AdmittedLower, c: &chain::Chain) -> Published {
    use serde_json::json;
    let dir = std::env::temp_dir().join(format!("dc_unit_{}_{name}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let comp = super::composition(m, a, a.consumer()).unwrap().store().to_json().unwrap();
    std::fs::write(dir.join("composition.json"), &comp).unwrap();
    let sha = certificate::sha256_hex(comp.as_bytes());
    let read = OrderStore::from_json(m, &comp).unwrap();
    // the publishing CLI's options on its --as-is path (with the antighost rule)
    let opts = super::compose::publishing_options(m).unwrap();
    let text = crate::writer::insertion_model(m, &read, &opts).unwrap().json_text();
    let mut v: serde_json::Value = serde_json::from_str(&text).unwrap();
    v["extensions"]["hepkit_renorm"]["provenance"] =
        json!({"tool": "feynkit-multiplet-writer write", "store": {"path": "composition.json", "sha256": sha}});
    let model_text = serde_json::to_string(&v).unwrap();
    std::fs::write(dir.join("model.json"), &model_text).unwrap();
    std::fs::write(dir.join("writer_decisions.jsonl"), "{\"layout\": \"component\"}\n").unwrap();
    let files = [super::PublishedFiles { layout: "component", model: "model.json", writer_decisions: "writer_decisions.jsonl" }];
    let bytes = super::publication_manifest(m, a, &dir, c.report.to_str().unwrap(), "composition.json", &files)
        .expect("the publishing process's manifest");
    let manifest = dir.join("manifest.json");
    std::fs::write(&manifest, &bytes).unwrap();
    Published {
        dir,
        manifest,
        doc: serde_json::from_slice(&bytes).unwrap(),
        pin: certificate::sha256_hex(&bytes),
        model_text,
        composition_sha256: sha,
    }
}

/// A published component model with its first coupling planted: `f(expression)`.
fn planted(text: &str, f: impl Fn(&str) -> String) -> String {
    let mut v: serde_json::Value = serde_json::from_str(text).unwrap();
    let c0 = v["couplings"][0]["expression"].as_str().unwrap().to_owned();
    v["couplings"][0]["expression"] = f(&c0).into();
    serde_json::to_string(&v).unwrap()
}

/// The ONE layout hash and the actual layout of a model text.
#[test]
fn the_one_layout_hash_has_the_contracts_vector() {
    use std::collections::BTreeSet;
    assert_eq!(super::layout_hash(None), "74234e98afe7498fb5daf1f36ac2d78acc339464f950703b8c019892f982b90b");
    let l = crate::writer::index_rules::IndexLayout { declared: BTreeSet::from(["W".to_owned(), "G".to_owned()]) };
    assert_eq!(super::layout_hash(Some(&l)), certificate::sha256_hex(br#"{"declared":["G","W"]}"#));
    assert_eq!(super::actual_layout(&serde_json::json!({"vertex_rules": []})), Ok(None));
    let block = serde_json::json!({"extensions": {"hepkit_renorm": {"index_model": {"groups": [
        {"name": "G", "kind": "SU", "n": 3, "native": false, "spaces": {"A": "G.A"}},
        {"name": "Y", "kind": "U1", "native": false, "spaces": {}},
        {"name": "C", "kind": "SU", "n": 3, "native": true}]}}}});
    assert_eq!(
        super::actual_layout(&block),
        Ok(Some(crate::writer::index_rules::IndexLayout { declared: BTreeSet::from(["G".to_owned()]) }))
    );
    let m = model();
    for name in ["component", "multiplet", "fallback"] {
        let o = crate::writer::index_rules::layout_options(&m, name).unwrap();
        assert_eq!(o.index_layout.is_none(), name == "component");
    }
    // The writer's multiplet layout
    let o = crate::writer::index_rules::layout_options(&m, "multiplet").unwrap();
    assert_eq!(
        super::layout_hash(o.index_layout.as_ref()),
        "a27a5f18b0fcea40d1e322c0d8d969e98b98084725abb95af4134de4395ed273"
    );
}

/// The manifest is bound ONLY by the consuming verdict's pin.
#[test]
fn bind_publication_takes_only_the_pinned_manifest() {
    use crate::mu_ladder::binding::{BindingInput, VERDICT_FORMAT, VerifiedBinding};
    let (dir, b) = bound("bind", &serde_json::json!({"models": []}));
    let path = dir.join("manifest.json");
    assert_eq!(b.sha256(), certificate::sha256_hex(&std::fs::read(&path).unwrap()));
    // the pin absent from a direct verdict, or the verdict a tagged one
    let e = super::bind_publication(&consuming_verdict(None), &path).unwrap_err();
    assert_eq!(e.name(), "RunEvidenceMissing");
    let tagged = serde_json::to_vec(&serde_json::json!({
        "format": VERDICT_FORMAT, "verdict": "pass", "refusals_total": 0, "refusals": [], "refusals_by_name": {}, "plan_sha256": "a".repeat(64),
        "classes": [{"id": "B_gh_B", "status": "generated", "class_record_sha256": "b".repeat(64)}]})).unwrap();
    let t = VerifiedBinding::admit(&BindingInput { bytes: &tagged, pin: &certificate::sha256_hex(&tagged) }, 2).unwrap();
    assert_eq!(super::bind_publication(&t, &path).unwrap_err().name(), "RunEvidenceMissing");
    // another manifest than the pinned one, or none
    let e = super::bind_publication(&consuming_verdict(Some(&"0".repeat(64))), &path).unwrap_err();
    assert_eq!(e.name(), "PublicationManifestMismatch");
    let e = super::bind_publication(&consuming_verdict(Some(b.sha256())), &dir.join("none.json")).unwrap_err();
    assert_eq!(e.name(), "PublicationManifestMismatch");
    // a bound manifest naming no composition refuses at check 10
    let e = super::verify_publication(&model(), &b, 2, "{}", "{}").unwrap_err();
    assert_eq!(e.name(), "PublicationManifestMismatch");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn m13_verifies_the_bound_publication_and_its_predecessor() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    test_double::writer_off();
    let (c, a) = admitted("m13", &m, &t, &[]);
    let mut p = publish("m13_pub", &m, &a, &c);
    let text = p.model_text.clone();
    let manifest = p.doc.clone();
    assert_eq!(manifest["lower"]["producer_report_sha256"], c.pin.as_str(), "the verified LowerInput's pin");
    assert_eq!(manifest["lower"]["store_sha256"], a.report()["lower_store_sha256"]);
    assert_eq!(manifest["models"][0]["index_layout_sha256"], super::layout_hash(None).as_str());
    // real runs: the publication verified, then the writer's certificates are owed
    let e = super::admit_run_model(&m, &a, 2, &text, &text, &p.bind()).unwrap_err();
    assert_eq!(e.name(), "WriterCertificatesOwed");
    let check = |p: &Published, run: &str, what: &str| {
        let e = super::verify_publication(&m, &p.bind(), 2, run, &text).unwrap_err();
        assert_eq!(e.name(), "PublicationManifestMismatch", "{what}: {e}");
        e.to_string()
    };
    // plant 1: a decision file substituted from another publication
    std::fs::write(p.dir.join("writer_decisions.jsonl"), "{\"layout\": \"multiplet\"}\n").unwrap();
    check(&p, &text, "decisions");
    std::fs::write(p.dir.join("writer_decisions.jsonl"), "{\"layout\": \"component\"}\n").unwrap();
    // plant 2: another target in the manifest than the original composition states
    let mut other = manifest.clone();
    other["composition"]["target"] = serde_json::json!(3);
    p.repin(other);
    check(&p, &text, "target");
    // plant 3: a multiplet run whose model the manifest does not pin
    p.repin(manifest.clone());
    check(&p, "{\"other\": 1}", "run model");
    // plant 4: the pinned index layout is not the model's actual one
    let mut other = manifest.clone();
    other["models"][0]["index_layout_sha256"] = "1".repeat(64).into();
    p.repin(other);
    check(&p, &text, "layout");
    // plant 5: a composition claiming another lower store than the recorded predecessor, with a valid manifest pin
    let mut comp: serde_json::Value =
        serde_json::from_slice(&std::fs::read(p.dir.join("composition.json")).unwrap()).unwrap();
    comp["header"]["provenance"]["lower_store_sha256"] = "ab".repeat(32).into();
    let bytes = serde_json::to_vec(&comp).unwrap();
    std::fs::write(p.dir.join("other_composition.json"), &bytes).unwrap();
    let mut other = manifest.clone();
    other["composition"]["file"] = "other_composition.json".into();
    other["composition"]["sha256"] = certificate::sha256_hex(&bytes).into();
    p.repin(other);
    assert!(check(&p, &text, "(i)").contains("(i) the original composition is made from the lower store"));
    // plant 6: the recorded report is not the recorded pin; its output store is another; it is a tagged report
    let mut other = manifest.clone();
    other["lower"]["producer_report_sha256"] = "cd".repeat(32).into();
    p.repin(other);
    assert!(check(&p, &text, "(ii) pin").contains("LowerProducerNotThePin"));
    let mut r: serde_json::Value = serde_json::from_slice(&std::fs::read(&c.report).unwrap()).unwrap();
    r["store"]["sha256"] = "ef".repeat(32).into();
    let rb = serde_json::to_vec(&r).unwrap();
    std::fs::write(p.dir.join("other_report.json"), &rb).unwrap();
    let mut other = manifest.clone();
    other["lower"]["producer_report"] = "other_report.json".into();
    other["lower"]["producer_report_sha256"] = certificate::sha256_hex(&rb).into();
    p.repin(other.clone());
    assert!(check(&p, &text, "(ii) store").contains("outputs the store"));
    r["store"]["sha256"] = manifest["lower"]["store_sha256"].clone();
    // a TAGGED report: no direct stamp where a report carries it (its top level, `has_direct_stamp`), nor in its
    // provenance
    r["value_form"] = "tagged".into();
    r["provenance"]["value_form"] = "tagged".into();
    let rb = serde_json::to_vec(&r).unwrap();
    std::fs::write(p.dir.join("other_report.json"), &rb).unwrap();
    other["lower"]["producer_report_sha256"] = certificate::sha256_hex(&rb).into();
    p.repin(other);
    assert!(check(&p, &text, "(ii) tagged").contains("TaggedLowerStore"));
    // plant 7: a second publication with identical model bytes and its own valid manifest is not the pinned one
    p.repin(manifest.clone());
    let second = p.dir.join("second");
    std::fs::create_dir_all(&second).unwrap();
    let mut doc2 = manifest.clone();
    doc2["composition"]["file"] = "../composition.json".into();
    doc2["models"][0]["writer_decisions"] = "../writer_decisions.jsonl".into();
    std::fs::write(second.join("manifest.json"), serde_json::to_vec(&doc2).unwrap()).unwrap();
    let e = super::bind_publication(&consuming_verdict(Some(&p.pin)), &second.join("manifest.json")).unwrap_err();
    assert_eq!(e.name(), "PublicationManifestMismatch");
    // The publication serves the CONSUMING order: a target-2 publication refuses for c = 3 (C_orig.target() >=
    // c), the same bound manifest passes this check for c = 2
    let e = super::verify_publication(&m, &p.bind(), 3, &text, &text).unwrap_err();
    assert_eq!(e.name(), "PublicationManifestMismatch");
    assert!(e.detail().contains("below the consuming order 3"), "{e}");
    // The composition's order is the consuming order: this order-2 publication offered to a consumer of order
    // 1 (its target 2 >= 1) refuses by name
    let e = super::verify_publication(&m, &p.bind(), 1, &text, &text).unwrap_err();
    assert_eq!(e.name(), "PublicationManifestMismatch");
    assert!(e.detail().contains("of order 2; the consuming order is 1"), "{e}");
    // the writer's double: M13 passes, (A) exact with groups compared
    test_double::writer_on();
    let r = super::admit_run_model(&m, &a, 2, &text, &text, &p.bind()).expect("M13");
    assert_eq!(r.equivalence.as_ref().expect("(A)").equal_by_vertex_value, 0);
    assert!(r.equivalence.as_ref().expect("(A)").groups > 0, "an equal non-empty group");
    assert_eq!(r.report["A"]["groups"], r.equivalence.as_ref().expect("(A)").groups);
    assert_eq!(r.report["publication"]["manifest_sha256"], p.pin.as_str());
    assert_eq!(r.report["writer_decisions"]["published"]["composition_sha256"], p.composition_sha256.as_str());
    assert_eq!(r.report["writer_decisions"]["regenerated"]["composition_sha256"], p.composition_sha256.as_str());
    assert_eq!(r.report["B"], "the run's model is the component model itself (same bytes)");
    // M13 regenerates with the antighost rule, the publishing CLI's options
    assert!(super::compose::publishing_options(&m).unwrap().antighost.is_some());
    // The report's `written_with` is READ OFF the options M13 passed to the writer (no literal): M13 regenerating
    // with `layout_options(model, "component")` alone (no antighost rule) would report `antighost_rule: false` here
    assert_eq!(
        r.report["written_with"],
        serde_json::json!({"layout": "component", "antighost_rule": true}),
        "{}",
        r.report["written_with"]
    );
    let bare = crate::writer::index_rules::layout_options(&m, "component").unwrap();
    assert_eq!(super::compose::written_with(&bare), serde_json::json!({"layout": "component", "antighost_rule": false}));
    test_double::writer_off();
}

/// The writer's double on: the component model written from `C_3` admits itself by M13 (`equal_by_vertex_value ==
/// 0`); models written from `C_3` with `DeltaS2` doubled, with `a2` changed, or without `a2`, are DECIDED different
/// (`ModelAdmission`, "ForeignModel (A)"); `verify_publication` at the consuming order 3 passes on the order-3
/// publication and refuses a composition of order 2. (The publication of target 2 at the consuming order 3 is refused
/// in `m13_verifies_the_bound_publication_and_its_predecessor`.)
#[test]
fn m13_at_order_three_admits_the_composition_and_refuses_a_changed_order_two_entry() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    test_double::writer_on();
    let (c, a) = admitted2("m13_c3", &m, &t, &[]);
    let mut p = publish("m13_c3_pub", &m, &a, &c);
    let text = p.model_text.clone();
    let manifest = p.doc.clone();
    // The order-3 publication of target 3 serves the consuming order 3
    super::verify_publication(&m, &p.bind(), 3, &text, &text).expect("the order-3 publication at c = 3");
    // M13 at c = 3, (A) exact on itself, (B) the same bytes
    let r = super::admit_run_model(&m, &a, 3, &text, &text, &p.bind()).expect("M13 at c = 3");
    let eq = r.equivalence.as_ref().expect("(A)");
    assert_eq!(eq.equal_by_vertex_value, 0);
    assert!(eq.groups > 0, "an equal non-empty group");
    assert_eq!(r.report["B"], "the run's model is the component model itself (same bytes)");
    // models written, as the publication's, from C_3 with one order-2 entry changed
    let composed = super::composition(&m, &a, 3).expect("C_3").into_store();
    let opts = super::compose::publishing_options(&m).unwrap();
    let a1 = composed.entry("a1").unwrap().laurent[&(0, 0)].clone();
    assert!(!a1.is_zero(), "the fixture's a1[0] is not zero");
    let written = |edit: &dyn Fn(&StoreEntry) -> Option<StoreEntry>| {
        let mut s = OrderStore::new(composed.model(), composed.target()).unwrap();
        for b in composed.basis() {
            s.add_basis(b.clone(), m.fields()).unwrap();
        }
        for e in composed.entries() {
            if let Some(e) = edit(e) {
                s.add(e).unwrap();
            }
        }
        for j in [1, 2] {
            let name = super::restoring_name(j);
            if let Some(rule) = composed.restoring_rule(&name) {
                s.set_restoring_rule(&name, rule).unwrap();
            }
        }
        crate::writer::insertion_model(&m, &s, &opts).unwrap().json_text()
    };
    let added = |e: &StoreEntry, name: &str, f: &LocalFunctional| {
        let mut e = e.clone();
        if e.name == name {
            let g = e.laurent[&(0, 0)].clone();
            e.laurent.insert((0, 0), LocalFunctional::integrate(g.density() + f.density()).unwrap());
        }
        Some(e)
    };
    let foreign = |planted: &str, what: &str| {
        let e = super::compose::exact_comparison(&text, planted).unwrap_err();
        assert_eq!(e.name(), "ModelAdmission", "{what}: {e}");
        assert!(e.to_string().contains("ForeignModel (A)"), "{what}: {e}");
    };
    // DeltaS2 doubled (DeltaS2 is DeltaS1 at loop order 2, not zero), through M13 with the planted model pinned
    let delta_s2 = composed.entry("DeltaS2").unwrap().laurent[&(0, 0)].clone();
    assert!(!delta_s2.is_zero());
    let doubled = written(&|e: &StoreEntry| added(e, "DeltaS2", &delta_s2));
    foreign(&doubled, "DeltaS2 doubled");
    p.with_model(&doubled);
    let e = super::admit_run_model(&m, &a, 3, &doubled, &doubled, &p.bind()).unwrap_err();
    assert_eq!(e.name(), "ModelAdmission", "{e}");
    assert!(e.to_string().contains("ForeignModel (A)"), "{e}");
    p.repin(manifest.clone());
    // a2 changed: a2[0] + a1[0]
    foreign(&written(&|e: &StoreEntry| added(e, "a2", &a1)), "a2 changed");
    // a2 dropped: a different model whenever the stored a2[0] is not zero (a2[0] is data of the fixture, not planted)
    if !composed.entry("a2").unwrap().laurent[&(0, 0)].is_zero() {
        foreign(&written(&|e: &StoreEntry| (e.name != "a2").then(|| e.clone())), "without a2");
    }
    // A composition of order 2 (its provenance planted, the manifest re-pinned) at the consuming order 3
    let mut comp: serde_json::Value =
        serde_json::from_slice(&std::fs::read(p.dir.join("composition.json")).unwrap()).unwrap();
    comp["header"]["provenance"]["order"] = serde_json::json!(2);
    let bytes = serde_json::to_vec(&comp).unwrap();
    std::fs::write(p.dir.join("order2_composition.json"), &bytes).unwrap();
    let mut other = manifest.clone();
    other["composition"]["file"] = "order2_composition.json".into();
    other["composition"]["sha256"] = certificate::sha256_hex(&bytes).into();
    p.repin(other);
    let e = super::verify_publication(&m, &p.bind(), 3, &text, &text).unwrap_err();
    assert_eq!(e.name(), "PublicationManifestMismatch");
    assert!(e.detail().contains("of order 2; the consuming order is 3"), "{e}");
    test_double::writer_off();
}

/// M13 (A) by THE exact comparison: an equal non-empty set of groups passes with `equal_by_vertex_value == 0` (the
/// evidence step 15 consumes); the test: the coefficients `1` and `1 + (2^61 - 1)` on one non-zero rule, equal in
/// `model_values`' one prime field, refuse `ExactComparisonUnavailable` and never pass, also through M13 itself; every
/// refusal of the reader (a decimal number, an undeclared name: `NotInClosedList` at the merge head) is a STOP naming
/// its kind; a dropped rule is DECIDED different (`Differ`, the only `ForeignModel`, `ModelAdmission`).
#[test]
fn m13_a_is_the_exact_comparison_without_the_single_prime_fallback() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    test_double::writer_on();
    let (c, a) = admitted("m13_x", &m, &t, &[]);
    let mut p = publish("m13_x_pub", &m, &a, &c);
    let text = p.model_text.clone();
    let eq = super::compose::exact_comparison(&text, &text).expect("equal");
    assert!(eq.groups > 0 && eq.equal_by_vertex_value == 0, "{eq:?}");
    let one_plus_p = planted(&text, |c0| format!("({c0})*(1+2305843009213693951)"));
    let e = super::compose::exact_comparison(&text, &one_plus_p).unwrap_err();
    assert_eq!(e.name(), "ExactComparisonUnavailable", "{e}");
    assert!(e.to_string().contains("equal_by_vertex_value = "), "{e}");
    // a decimal number (the reader refuses it NotInClosedList at the merge head): every reader refusal is a STOP
    // carrying its kind's name, never a foreign model
    let undecidable = planted(&text, |c0| format!("({c0})*1.5"));
    let e = super::compose::exact_comparison(&text, &undecidable).unwrap_err();
    assert_eq!(e.name(), "Layer", "{e}");
    assert!(e.to_string().contains("refused NotInClosedList"), "{e}");
    assert!(e.to_string().contains("a STOP, never a foreign model"), "{e}");
    // an undeclared name: the closed list refuses it NotInClosedList: a STOP carrying the kind's name, never a
    // foreign model
    let other = planted(&text, |c0| format!("({c0})*dc_unit_undeclared_parameter"));
    let e = super::compose::exact_comparison(&text, &other).unwrap_err();
    assert_eq!(e.name(), "Layer", "{e}");
    assert!(e.to_string().contains("refused NotInClosedList"), "{e}");
    assert!(e.to_string().contains("a STOP, never a foreign model"), "{e}");
    let mut v: serde_json::Value = serde_json::from_str(&text).unwrap();
    v["vertex_rules"].as_array_mut().unwrap().pop();
    let e = super::compose::exact_comparison(&text, &serde_json::to_string(&v).unwrap()).unwrap_err();
    assert_eq!(e.name(), "ModelAdmission", "{e}");
    assert!(e.to_string().contains("ForeignModel (A): model_equivalence::compare_models"), "{e}");
    // through M13: the published 1 + P model, pinned, never passes
    p.with_model(&one_plus_p);
    let e = super::admit_run_model(&m, &a, 2, &one_plus_p, &one_plus_p, &p.bind()).unwrap_err();
    assert_eq!(e.name(), "ExactComparisonUnavailable", "{e}");
    test_double::writer_off();
}

/// Plants: one `ReaderRefusal` of EACH kind of `ReaderRefusalKind` (`RepeatedName` once per `RecordKind`,
/// `DanglingDummy` included) through M13 (A)'s ONE mapping: each is a STOP carrying its kind's name and the refused
/// name, never `ModelAdmission` (`ForeignModel` comes only from `Differ`, planted in
/// `m13_a_is_the_exact_comparison_without_the_single_prime_fallback`); a real-text `RepeatedName` plant (a coupling's
/// record twice) through `compare_models` itself. The planted kinds come from ONE match over `ReaderRefusalKind`
/// without a wildcard (`after`): a new kind, or a new `RecordKind`, does not compile here until it is planted, and the
/// counts below follow from that match, not from a hand list.
#[test]
fn every_reader_refusal_kind_is_a_stop_naming_it_and_never_a_foreign_model() {
    use crate::closed_list::{ReaderRefusal, ReaderRefusalKind as K, RecordKind as R};
    // every kind, each arm naming the kind planted after it (`None`: the first; the last arm ends the chain). No
    // wildcard: a kind without an arm is a compile error (E0004), here and in the nested `RecordKind` patterns.
    fn after(k: Option<K>) -> Option<K> {
        match k {
            None => Some(K::NotInClosedList),
            Some(K::NotInClosedList) => Some(K::DeclaredIndeterminate),
            Some(K::DeclaredIndeterminate) => Some(K::EpsilonDeclaration),
            Some(K::EpsilonDeclaration) => Some(K::ReservedSpelling),
            Some(K::ReservedSpelling) => Some(K::NoResultInThisReader),
            Some(K::NoResultInThisReader) => Some(K::RepeatedName(R::Particles)),
            Some(K::RepeatedName(R::Particles)) => Some(K::RepeatedName(R::Parameters)),
            Some(K::RepeatedName(R::Parameters)) => Some(K::RepeatedName(R::LorentzStructures)),
            Some(K::RepeatedName(R::LorentzStructures)) => Some(K::RepeatedName(R::Couplings)),
            Some(K::RepeatedName(R::Couplings)) => Some(K::RepeatedName(R::VertexRules)),
            Some(K::RepeatedName(R::VertexRules)) => Some(K::LaurentBlockDisagrees),
            Some(K::LaurentBlockDisagrees) => Some(K::EmptyDomain),
            Some(K::EmptyDomain) => Some(K::UnvisitedGroup),
            Some(K::UnvisitedGroup) => Some(K::NotComparedByValue),
            Some(K::NotComparedByValue) => Some(K::DanglingDummy),
            Some(K::DanglingDummy) => Some(K::Unreadable),
            Some(K::Unreadable) => Some(K::MissingField),
            Some(K::MissingField) => Some(K::StoreMismatch),
            Some(K::StoreMismatch) => Some(K::ColourArgument),
            Some(K::ColourArgument) => Some(K::UnknownBookkeeping),
            Some(K::UnknownBookkeeping) => Some(K::UnknownName),
            Some(K::UnknownName) => None,
        }
    }
    // the chain of the match; bounded, so that an arm pointing back fails here instead of looping
    let kinds: Vec<K> = std::iter::successors(after(None), |k| after(Some(*k))).take(1000).collect();
    assert!(kinds.len() < 1000, "the chain of `after` does not end: {kinds:?}");
    // the arms are written as one chain (each arm's value is the next arm's key); no kind twice
    let distinct: std::collections::BTreeSet<K> = kinds.iter().copied().collect();
    assert_eq!(distinct.len(), kinds.len(), "a kind twice in the chain: {kinds:?}");
    // one name per kind; `RepeatedName` has one name for every `RecordKind`
    let names: std::collections::BTreeSet<&str> = kinds.iter().map(|k| k.name()).collect();
    let repeated = kinds.iter().filter(|k| matches!(k, K::RepeatedName(_))).count();
    assert_eq!(names.len(), kinds.len() - repeated + 1, "two kinds share a name: {names:?}");
    for k in kinds {
        let r = ReaderRefusal::new(k, "dc_plant_name", format!("the reader's text of {}", k.name()));
        let e = super::compose::reader_stop(&r);
        let want = if k == K::NotComparedByValue { "ExactComparisonUnavailable" } else { "Layer" };
        assert_eq!(e.name(), want, "{k:?}: {e}");
        let text = e.to_string();
        assert!(text.contains(&format!("refused {} (\"dc_plant_name\")", k.name())), "{k:?}: {e}");
        assert!(text.contains("a STOP"), "{k:?}: {e}");
        assert!(!text.contains("ForeignModel"), "{k:?}: {e}");
    }
    // the real text: a coupling's record twice, refused by compare_models, a STOP
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    test_double::writer_on();
    let (c, a) = admitted("r9t_x", &m, &t, &[]);
    let p = publish("r9t_x_pub", &m, &a, &c);
    let mut v: serde_json::Value = serde_json::from_str(&p.model_text).unwrap();
    let first = v["couplings"][0].clone();
    v["couplings"].as_array_mut().unwrap().push(first);
    let e = super::compose::exact_comparison(&p.model_text, &serde_json::to_string(&v).unwrap()).unwrap_err();
    test_double::writer_off();
    assert_eq!(e.name(), "Layer", "{e}");
    assert!(e.to_string().contains(&format!("refused {} (", K::RepeatedName(R::Couplings).name())), "{e}");
    assert!(e.to_string().contains("a STOP, never a foreign model"), "{e}");
}

// ------------------------------------------------------------------------------ c3: the solve's typed outcome (step 11)

fn existence(failed: bool) -> crate::st_solve::ExistenceTest {
    crate::st_solve::ExistenceTest {
        conditions: vec!["N1".into(), "N2".into(), "N3".into(), "N4".into()],
        rank: 3,
        rank_with_x: if failed { 4 } else { 3 },
        per_direction: vec![crate::st_solve::ExistenceCondition {
            direction: "Q7".into(),
            classes: vec![vec!["A".into(), "A".into()]],
            met: !failed,
            x_nonzero_in: vec![],
            completion: false,
        }],
    }
}

fn solved(
    outcome: crate::st_solve::ExistenceOutcome,
    allowed: usize,
    rank_allowed: usize,
    relaxed: Vec<String>,
) -> crate::st_solve::RestoringResult {
    crate::st_solve::RestoringResult {
        basis: Default::default(),
        coefficients: Default::default(),
        conditions: vec![],
        unknowns: allowed,
        allowed,
        rank_allowed,
        rank_all: rank_allowed,
        existence: vec![],
        existence_total: 0,
        rows: 0,
        relaxed,
        outcome,
        graded: None,
    }
}

/// Step 11: the solve's outcome is matched by variant before any string conversion, the failing condition's NAME
/// chooses the refusal, uniqueness is checked on an existence too, and the existence record is returned on success
/// and refusal.
#[test]
fn the_solves_outcome_is_matched_by_variant_and_by_the_failing_conditions_name() {
    use crate::st_solve::{ExistenceOutcome, NoSolution, StError};
    use super::solve::solve_outcome;
    let name = |s| solve_outcome(2, s).1.map(|_| ()).unwrap_err().name();
    let (record, ok) = solve_outcome(2, Ok(solved(ExistenceOutcome::Exists(existence(false)), 3, 3, vec![])));
    assert!(ok.is_ok(), "an existence with a unique solution is the solution");
    assert_eq!(record["outcome"], "exists");
    assert_eq!(record["unique"], true);
    let (record, e) = solve_outcome(2, Ok(solved(ExistenceOutcome::Exists(existence(false)), 3, 2, vec![])));
    assert_eq!(e.unwrap_err().name(), "NotUnique");
    assert_eq!(record["outcome"], "exists", "the record is kept on a refusal");
    assert_eq!(
        name(Ok(solved(ExistenceOutcome::Exists(existence(false)), 3, 3, vec!["N3".into()]))),
        "ExistenceUntyped"
    );
    for (failing, want) in [
        ("N4", "NoSolutionUnderN4"),
        ("N1", "N1N3Obstruction"),
        ("N2", "N1N3Obstruction"),
        ("N3", "N1N3Obstruction"),
        ("N5", "ExistenceUntyped"),
    ] {
        let only = ExistenceOutcome::OnlyRelaxed {
            stated: NoSolution {
                failing: failing.into(),
                failing_part: crate::st_solve::FailingPart::Whole,
                test: existence(true),
            },
            relaxed: existence(false),
            values: Default::default(),
            values_text: [("Q7".to_owned(), "1/2".to_owned())].into(),
        };
        let (record, e) = solve_outcome(2, Ok(solved(only, 3, 3, vec![failing.into()])));
        let e = e.unwrap_err();
        assert_eq!(e.name(), want, "OnlyRelaxed failing {failing}");
        assert!(e.to_string().contains("Q7 = 1/2") || e.to_string().contains("\"Q7\":\"1/2\""), "{e}");
        assert_eq!(record["outcome"], "only_relaxed");
        assert_eq!(record["failing"], failing);
        let ns = NoSolution {
            failing: failing.into(),
            failing_part: crate::st_solve::FailingPart::Whole,
            test: existence(true),
        };
        assert_eq!(name(Err(StError::NoSolution(Box::new(ns)))), want, "NoSolution failing {failing}");
    }
    assert_eq!(name(Err(StError::Verification(vec![vec!["A".into()]]))), "VerificationFails");
    assert_eq!(
        name(Err(StError::Matching(crate::matching::MatchingError::Layer("x".into())))),
        "SolveMatching"
    );
    let a = crate::matching::AnomalyReport {
        complement: vec!["Q9".into()],
        coefficients: vec![1],
        image_rank: 2,
    };
    assert_eq!(name(Err(StError::Anomaly(a))), "Anomaly");
}

/// Step 11 with the failing part: the refusal names the part from its TYPE (factors and leg class) and records it;
/// where no leg class exists it names the stage and the component without one and never demands one: a condition
/// without parts (N1, N4: `FailingPart::Whole`), a part naming no leg class, and the fallback-ON path where a relaxed
/// solve that does not reconstruct fails closed as `StError::Matching` (the "Grading ... elements [...]" refusal) or
/// `Verification`, both WITHOUT a failing part.
#[test]
fn the_solve_refusal_names_the_failing_part_and_never_demands_a_leg_class() {
    use super::solve::solve_outcome;
    use crate::matching::MatchingError;
    use crate::st_solve::{ConditionPart, ExistenceOutcome, FailingPart, NoSolution, StError};
    use serde_json::json;
    let part = |f: &[&str], leg: &[&str]| ConditionPart {
        factors: f.iter().map(|s| (*s).to_owned()).collect(),
        leg_class: leg.iter().map(|s| (*s).to_owned()).collect(),
        description: "a unit fixture".into(),
    };
    let ns = |failing: &str, failing_part: FailingPart| NoSolution {
        failing: failing.into(),
        failing_part,
        test: existence(true),
    };
    // one part of N2 at the gauge factor B: named from the type, on Err(NoSolution) and on OnlyRelaxed alike
    let (record, e) = solve_outcome(2, Err(StError::NoSolution(Box::new(ns("N2", FailingPart::One(part(&["B"], &["B", "B"])))))));
    let e = e.unwrap_err();
    assert_eq!(e.name(), "N1N3Obstruction");
    assert!(e.to_string().contains("one part [B; B B]"), "{e}");
    assert!(e.to_string().contains("stage N2"), "{e}");
    assert_eq!(record["failing_part"]["kind"], "one");
    assert_eq!(record["failing_part"]["factors"], json!(["B"]));
    assert_eq!(record["failing_part"]["parts"][0]["leg_class"], json!(["B", "B"]));
    let only = ExistenceOutcome::OnlyRelaxed {
        stated: ns("N3", FailingPart::Jointly(vec![part(&["A"], &["gh_A", "src_A"]), part(&["B"], &["gh_B", "src_B"])])),
        relaxed: existence(false),
        values: Default::default(),
        values_text: Default::default(),
    };
    let (record, e) = solve_outcome(2, Ok(solved(only, 3, 3, vec!["N3".into(), "N4".into()])));
    let e = e.unwrap_err();
    assert_eq!(e.name(), "N1N3Obstruction");
    assert!(e.to_string().contains("only jointly, the parts [A; gh_A src_A], [B; gh_B src_B]"), "{e}");
    assert_eq!(record["failing_part"]["kind"], "jointly");
    assert_eq!(record["failing_part"]["factors"], json!(["A", "B"]));
    // THE LEG CLASS ABSENT (i): a condition without parts names the stage and the component, no leg class
    for (failing, want) in [("N1", "N1N3Obstruction"), ("N4", "NoSolutionUnderN4")] {
        let (record, e) = solve_outcome(2, Err(StError::NoSolution(Box::new(ns(failing, FailingPart::Whole)))));
        let e = e.unwrap_err();
        assert_eq!(e.name(), want, "{failing}");
        let text = e.to_string();
        assert!(text.contains(&format!("stage {failing}")), "{text}");
        assert!(text.contains(&format!("the whole condition ({failing} has no parts)")), "{text}");
        assert!(text.contains("the measured component"), "{text}");
        assert!(!text.contains("leg class"), "no leg class is demanded or invented: {text}");
        assert_eq!(record["failing_part"]["kind"], "whole");
        assert_eq!(record["failing_part"]["parts"], json!([]));
    }
    // (ii) a part that names no leg class (a child of a Group naming none)
    let (record, e) = solve_outcome(2, Err(StError::NoSolution(Box::new(ns("N3", FailingPart::One(part(&[], &[])))))));
    let e = e.unwrap_err();
    assert_eq!(e.name(), "N1N3Obstruction");
    assert!(e.to_string().contains("one part [no gauge factor named; no leg class named]"), "{e}");
    assert_eq!(record["failing_part"]["parts"][0]["leg_class"], json!([]));
    // (iii) the fallback ON, a relaxed solve that does not reconstruct: the reconstruction refusal, no part
    let z = "Grading of the restoring counterterm failed at its reconstruction: elements [Q16[gh_B src_A]] (a unit fixture standing for the wording of the decider)";
    let (record, e) = solve_outcome(2, Err(StError::Matching(MatchingError::Layer(z.into()))));
    let e = e.unwrap_err();
    assert_eq!(e.name(), "SolveMatching", "never a leg-class refusal");
    let text = e.to_string();
    assert!(text.contains("the restoring solve (step 11)"), "the stage: {text}");
    assert!(text.contains("Q16[gh_B src_A]"), "the component as the solve names it: {text}");
    assert!(text.contains("no failing part is attached on this path"), "{text}");
    assert!(text.contains("component not measured") && !text.contains("leg class"), "named, no leg class: {text}");
    assert_eq!(record["outcome"], "matching");
    assert!(record["failing_part"].is_null(), "persisted without a part");
    // (iv) the same path ending in the verification
    let (record, e) = solve_outcome(2, Err(StError::Verification(vec![vec!["gh_B".into(), "src_A".into()]])));
    let e = e.unwrap_err();
    assert_eq!(e.name(), "VerificationFails");
    assert!(e.to_string().contains("[\"gh_B\", \"src_A\"]"), "{e}");
    assert!(e.to_string().contains("component not measured") && !e.to_string().contains("leg class"), "{e}");
    assert!(record["failing_part"].is_null());
}

// ------------------------------------------------------------------------------ c4: the release gate (step 15)

/// A gate fixture: a MODULAR record over the whole decision family (zero in every field for `Holds`, non-zero in every
/// field otherwise), produced in the fields [`GATE_PRODUCERS`], with an operand the honest replay re-establishes
/// (`verify`: an exact witness must carry the zero form, so the fixture is modular).
fn gate_record(boundary: Boundary, stage: &str, check: &str, verdict: certificate::Verdict) -> certificate::Certificate {
    let zero = matches!(verdict, certificate::Verdict::Holds);
    let fields = crate::exact::decision_fields()
        .iter()
        .map(|f| certificate::FieldOutcome {
            name: f.name.into(),
            role: (if f.role == crate::exact::FieldRole::Independent { "independent" } else { "standard" }).into(),
            prime: f.field.p(),
            zero,
        })
        .collect();
    certificate::Certificate {
        schema: certificate::CERTIFICATE_SCHEMA.into(),
        identity: certificate::Identity::new(boundary, "dc_unit_gate", stage, check, &[]),
        proposition: "a unit fixture".into(),
        disposition: certificate::Disposition::Admitted,
        verdict,
        operand: Some(certificate::Operand::of_text("a unit fixture operand", &[])),
        producer_fields: Some(GATE_PRODUCERS.to_vec()),
        evidence: Evidence::Modular { fields, dims: vec![4], samples: "a unit fixture".into() },
    }
}

/// The producers' fields of the gate fixtures.
const GATE_PRODUCERS: &[u64] = &[998_244_353];

/// The honest replay of a gate fixture: its own operand.
fn honest(c: &certificate::Certificate) -> Option<String> {
    c.operand.as_ref().map(|o| o.sha256.clone())
}

#[test]
fn the_release_gate_partitions_by_boundary_and_stage() {
    use super::gate::must_hold;
    for b in [
        Boundary::OrderCheck,
        Boundary::CompareStores,
        Boundary::ReadBack,
        Boundary::StrictNormalisation,
        Boundary::ModelValues,
        Boundary::MultipletCheck,
        Boundary::FlavourCovariance,
        Boundary::WriterGroupZero,
        Boundary::WriterNonzero,
        Boundary::WriterIndexProduct,
        Boundary::WriterCoordinates,
    ] {
        assert_eq!(must_hold(b, "any"), Some(true), "{b:?}");
    }
    for s in ["hatted", "deltaS_four_dim", "agh_image", "n1"] {
        assert_eq!(must_hold(Boundary::Vanishes, s), Some(true), "{s}");
    }
    assert_eq!(must_hold(Boundary::Vanishes, "eps_terms"), Some(false));
    assert_eq!(must_hold(Boundary::TreeSideErasure, "tree_side"), Some(false));
    // an unknown stage or boundary MUST HOLD; only Prune is outside
    assert_eq!(must_hold(Boundary::Vanishes, "another"), Some(true));
    assert_eq!(super::gate::of_the_step(Boundary::Vanishes, "another"), None);
    for b in [Boundary::KeyZero, Boundary::C9, Boundary::Support, Boundary::RulesMin, Boundary::ModelValuesNg] {
        assert_eq!(must_hold(b, "any"), Some(true), "{b:?}");
        assert_eq!(super::gate::of_the_step(b, "any"), None, "{b:?}");
    }
    assert_eq!(must_hold(Boundary::Prune, "any"), None);
}

#[test]
fn the_release_gate_holds_invariants_and_records_classifications() {
    use certificate::Verdict::{Fails, Holds};
    let c2 = gate_record(Boundary::OrderCheck, "order 2", "C2", Holds);
    let eps = gate_record(Boundary::Vanishes, "eps_terms", "a2 (0,2)", Fails);
    let ids = [c2.identity.clone(), eps.identity.clone()];
    let r = super::gate::release(&ids, &[], &[c2.clone(), eps.clone()], GATE_PRODUCERS, &honest).expect("released");
    assert_eq!((r.invariants.obligations, r.invariants.holds), (1, 1));
    assert_eq!((r.classifications.obligations, r.classifications.fails), (1, 1), "a Fails classification is recorded");
    // an invariant that fails
    let bad = gate_record(Boundary::OrderCheck, "order 2", "C2", Fails);
    let e = super::gate::release(&ids[..1], &[], &[bad], GATE_PRODUCERS, &honest).unwrap_err();
    assert_eq!(e.name(), "CheckFails");
    // an obligation without its record
    let e = super::gate::release(&ids, &[], &[eps.clone()], GATE_PRODUCERS, &honest).unwrap_err();
    assert_eq!(e.name(), "UnaccountedDecision");
    // a stray record
    let e = super::gate::release(&ids[1..], &[], &[c2.clone(), eps.clone()], GATE_PRODUCERS, &honest).unwrap_err();
    assert_eq!(e.name(), "SubstitutedEvidence");
    // an OBLIGATION on a boundary the step does not use: the step never makes one
    let kz = gate_record(Boundary::KeyZero, "keys", "k", Holds);
    let e = super::gate::release(&[kz.identity.clone()], &[], &[kz.clone()], GATE_PRODUCERS, &honest).unwrap_err();
    assert_eq!(e.name(), "UnaccountedDecision");
    // a stray RECORD on a boundary or stage the step does not make goes to the must-hold call and refuses
    // SubstitutedEvidence, even beside the step's legitimate records
    for stray in [kz, gate_record(Boundary::C9, "c9", "x", Holds), gate_record(Boundary::Vanishes, "another", "y", Holds)] {
        let e = super::gate::release(&ids, &[], &[c2.clone(), eps.clone(), stray.clone()], GATE_PRODUCERS, &honest).unwrap_err();
        assert_eq!(e.name(), "SubstitutedEvidence", "{:?}", stray.identity.boundary);
    }
}

#[test]
fn a_prune_record_in_the_sink_is_refused() {
    let _s = test_double::guard();
    let _g = ScopeGuard::hold();
    let _ = certificate::take();
    let prune = gate_record(Boundary::Prune, "brst", "prune", certificate::Verdict::Holds);
    let other = gate_record(Boundary::OrderCheck, "order 2", "C2", certificate::Verdict::Holds);
    certificate::record(prune.clone());
    certificate::record(other.clone());
    let e = super::gate::drain().unwrap_err();
    assert_eq!(e.name(), "UnaccountedDecision");
    assert!(certificate::take().is_empty(), "the whole sink was drained");
    // No marker and no double; a certified prune returns its records by value, so the sink without a Prune record
    // drains, and a Prune record there is refused again
    certificate::record(other.clone());
    assert_eq!(super::gate::drain().expect("no Prune record"), vec![other.clone()]);
    certificate::record(prune);
    assert_eq!(super::gate::drain().unwrap_err().name(), "UnaccountedDecision");
}

// ------------------------------------------------------------------------------ c5p: the caller's fields after checks 0-8

/// The step's own producer fields are computed only once checks 0-8 have accepted the lower store, so a structural
/// refusal is never pre-empted by the step's `ProducerFieldsMissing`.
#[test]
fn the_callers_fields_are_asked_only_after_checks_0_8() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let c = chain::write("c5p", &m, chain::entries1(&m, &t));
    let asked = std::cell::Cell::new(0u32);
    let missing = || -> super::Res<Vec<u64>> {
        asked.set(asked.get() + 1);
        Err(super::DirectClosingError::ProducerFieldsMissing("the step's records state no primes (test)".into()))
    };
    let _serial = super::serial();
    let a = crate::direct::DirectOptionLabel::A;
    // check 4 (the producer's target) refuses by its own name; the caller's fields were never asked
    let e = super::admission::admit_lower_locked_with(&m, &c.input(), 2, 3, a, &missing).unwrap_err();
    assert_eq!(e.name(), "LowerProducerTarget");
    assert_eq!(asked.get(), 0);
    // checks 0-8 pass: then, and only then, the caller's refusal, before any decision
    let e = super::admission::admit_lower_locked_with(&m, &c.input(), 2, 2, a, &missing).unwrap_err();
    assert_eq!(e.name(), "ProducerFieldsMissing");
    assert_eq!(asked.get(), 1);
    // the caller's primes join the lower producer's
    let adm = super::admission::admit_lower_locked_with(&m, &c.input(), 2, 2, a, &|| Ok(vec![1_000_000_007])).expect("admitted");
    assert_eq!(adm.required_fields(), [998_244_353, 1_000_000_007]);
    assert_eq!(certificate::producer_fields(), Some(vec![998_244_353, 1_000_000_007]));
}

#[test]
fn the_one_test_guard_turns_every_double_off_on_drop_even_on_a_panic() {
    // A test that panics with its doubles on leaves none on for the next
    let planted = std::thread::spawn(|| {
        let _d = test_double::guard();
        test_double::writer_on();
        test_double::fit_on();
        test_double::symbolic_on();
        assert!(!test_double::all_are_off());
        panic!("a planted failure with every double on");
    })
    .join();
    assert!(planted.is_err());
    let _d = test_double::guard();
    assert!(test_double::all_are_off(), "the guard restored every double on the panic");
    // a nested guard on the same thread is a no-op: the outer one restores
    {
        let _inner = test_double::guard();
        test_double::writer_on();
    }
    assert!(!test_double::all_are_off(), "the inner guard did not end the outer one");
    // a double turned on outside the guard (another thread) is refused, and nothing is left on by it
    test_double::writer_off();
    let outside = std::thread::spawn(test_double::writer_on).join();
    assert!(outside.is_err(), "a double is turned on only under the guard");
    assert!(test_double::all_are_off());
}

#[test]
fn a_standalone_m13_overlapping_a_composition_step_is_serialised_by_the_one_lock() {
    // two threads, admit_run_model against composition_step, released together; the process-wide sink, scope and
    // producer fields are the lock's, so each passes as it does alone (an interleaving would hand one's records to
    // the other's gate: SubstitutedEvidence or UnaccountedDecision)
    let _s = test_double::guard();
    test_double::writer_on();
    let start = std::sync::Arc::new(std::sync::Barrier::new(2));
    let (go_a, go_b) = (start.clone(), start);
    let m13 = std::thread::spawn(move || {
        let m = model();
        let t = tagged(&m);
        let (c, a) = admitted("overlap_m13", &m, &t, &[]);
        let p = publish("overlap_m13_pub", &m, &a, &c);
        let (text, bound) = (p.model_text.clone(), p.bind());
        go_a.wait();
        super::admit_run_model(&m, &a, 2, &text, &text, &bound)
            .map(|r| r.equivalence.expect("(A)").groups)
            .map_err(|e| format!("{}: {e}", e.name()))
    });
    let composing = std::thread::spawn(move || {
        let m = model();
        let t = tagged(&m);
        let c = chain::write("overlap_step", &m, chain::entries1(&m, &t));
        go_b.wait();
        super::composition_step(&super::CompositionInputs {
            model: &m,
            lower: c.input(),
            order: 2,
            target: 2,
            option: crate::direct::DirectOptionLabel::A,
        })
        .map(|o| o.report["gate"].clone())
        .map_err(|r| format!("{}: {}", r.refusal.name(), r.refusal))
    });
    let groups = m13.join().expect("the M13 thread").expect("M13 passes beside the composition");
    let gate = composing.join().expect("the composition thread").expect("the composition passes beside M13");
    assert!(groups > 0);
    assert!(gate["invariants"]["obligations"].as_u64().is_some(), "{gate}");
}

#[test]
fn the_gate_refuses_a_substituted_operand_and_a_residual_nonzero_only_outside_the_producing_fields() {
    // plants on the release gate of step 15
    use certificate::Verdict::Holds;
    // a substituted operand: the record's operand is not the one its inputs replay
    let mut c2 = gate_record(Boundary::OrderCheck, "order 2", "C2", Holds);
    c2.operand = Some(certificate::Operand::of_text("the decided operand", &[]));
    let ids = [c2.identity.clone()];
    let replayed = certificate::Operand::of_text("a substituted operand", &[]).sha256;
    let replay = move |_: &certificate::Certificate| Some(replayed.clone());
    assert_eq!(super::gate::release(&ids, &[], &[c2.clone()], GATE_PRODUCERS, &replay).unwrap_err().name(), "OperandUnbound");
    super::gate::release(&ids, &[], &[c2], GATE_PRODUCERS, &honest).expect("the operand it replays");
    // a residual non-zero only outside the producing fields: zero in the standard pair, non-zero in the independent
    // pair; stated as holding it is SubstitutedEvidence, stated as the decider states it (FieldsDisagree) it is that
    // refusal (never a pass)
    let fields: Vec<certificate::FieldOutcome> = crate::exact::decision_fields()
        .iter()
        .map(|f| certificate::FieldOutcome {
            name: f.name.into(),
            role: (if f.role == crate::exact::FieldRole::Independent { "independent" } else { "standard" }).into(),
            prime: f.field.p(),
            zero: f.role != crate::exact::FieldRole::Independent,
        })
        .collect();
    let disagree = certificate::Verdict::Refused {
        name: certificate::RefusalName::FieldsDisagree,
        detail: "the standard pair zero, the independent pair not".into(),
    };
    for (verdict, refusal) in [(Holds, "SubstitutedEvidence"), (disagree, "FieldsDisagree")] {
        let mut r = gate_record(Boundary::OrderCheck, "order 2", "the residual", verdict);
        r.producer_fields = Some(vec![998_244_353]);
        r.evidence = Evidence::Modular { fields: fields.clone(), dims: vec![4], samples: "a unit plant".into() };
        let e = super::gate::release(&[r.identity.clone()], &[], &[r], GATE_PRODUCERS, &honest).unwrap_err();
        assert_eq!(e.name(), refusal, "{e}");
    }
}

/// A Gate refusal's `detail()` is built from its typed fields without its name, so the binary's stderr line (`name:
/// detail`) and the report's `refusal` (`name`, `detail`) carry the name EXACTLY once.
#[test]
fn a_gate_refusals_name_appears_once_in_the_stderr_line_and_the_report() {
    let g = certificate::GateRefusal {
        name: certificate::RefusalName::UnaccountedDecision,
        identity: Some(Box::new(certificate::Identity::new(Boundary::OrderCheck, "dc_unit_gate", "order 2", "C2", &[]))),
        detail: "an obligation without evidence (a unit plant)".into(),
    };
    let e = super::DirectClosingError::Gate(g.clone());
    let name = e.name();
    assert_eq!(name, "UnaccountedDecision");
    assert_eq!(e.detail(), format!("{} ({:?})", g.detail, g.identity), "the typed fields, nothing stripped");
    let stderr = format!("{}: {}", e.name(), e.detail());
    assert_eq!(stderr.matches(name.as_str()).count(), 1, "{stderr}");
    let report = serde_json::json!({"refusal": {"name": e.name(), "detail": e.detail()}}).to_string();
    assert_eq!(report.matches(name.as_str()).count(), 1, "{report}");
}

/// The graded outcome of a symbolic model is read from its `GradedReport` (recorded by its `to_json`): unique
/// at every power is the solution; a power not unique refuses `NotUnique`; no report refuses
/// `ExistenceUntyped`; never `SymbolicSamplingCheckOwed`.
#[test]
fn the_graded_outcome_is_read_from_its_graded_report() {
    use super::solve::solve_outcome;
    use crate::st_solve::ExistenceOutcome;
    use crate::st_solve::graded::{GradedReport, PowerCertificate};
    let report = |unique: [bool; 2]| GradedReport {
        fields: vec![998_244_353, 1_000_000_007],
        powers: (0..2u32)
            .map(|k| PowerCertificate { power: k, columns: 3, excluded: vec![], stages: vec![], unique: unique[k as usize] })
            .collect(),
        rank_complex: [3, 3],
        verified_classes: 1,
        verified_samples: 2,
        verified_condition_rows: 3,
    };
    let graded = |g: Option<GradedReport>| {
        let mut rs = solved(ExistenceOutcome::Graded, 3, 3, vec![]);
        rs.graded = g;
        rs
    };
    let (record, ok) = solve_outcome(2, Ok(graded(Some(report([true, true])))));
    assert!(ok.is_ok(), "a graded solution unique at every power is the solution");
    assert_eq!(record["outcome"], "graded");
    assert_eq!(record["unique"], true);
    assert_eq!(record["graded"], report([true, true]).to_json());
    let (record, e) = solve_outcome(2, Ok(graded(Some(report([true, false])))));
    assert_eq!(e.map(|_| ()).unwrap_err().name(), "NotUnique");
    assert_eq!(record["unique"], false, "the record is kept on a refusal");
    let (_, e) = solve_outcome(2, Ok(graded(None)));
    assert_eq!(e.map(|_| ()).unwrap_err().name(), "ExistenceUntyped");
}

/// `m13_ng` of a direct step admits the run model against the step's OWN composition (`m13_ng::admit_composed`, no
/// `port_model`, the stages on the composed store): a model written from the composed store is admitted, its
/// `store_sha256` the composition's `to_json`; a model written from the same store with one value changed
/// (`deltaS1` doubled) is refused; on a symbolic model (the double) the public entry, which has no binding, refuses
/// `SymbolicModelAdmissionOwed`.
#[test]
fn m13_ng_admits_the_run_model_against_the_steps_own_composition() {
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let (c, a) = admitted("p43_m13ng", &m, &t, &[1_000_000_007]);
    let composed = super::composition(&m, &a, 2).expect("the composition").into_store();
    let opts = crate::writer::index_rules::layout_options(&m, "multiplet").expect("options");
    // The run model as the real models are written, with its index_model block (the writer's `finish`, exact rank):
    // M13-ng's network reader refuses a model without it (`no_index_model`, networks/build.rs:159)
    let write = |s: &OrderStore| {
        let w = crate::writer::insertion_model(&m, s, &opts).expect("written");
        let pending = w.index.as_ref().expect("the multiplet layout's index data");
        crate::writer::index_rules::finish(&m, &w.document, pending, crate::writer::index_rules::RowForm::ExactRank)
            .expect("finished")
            .document
            .dumps(Some(1), false)
    };
    let binding = consuming_verdict(None);
    let adm = crate::m13_ng::admit_composed(&m, &write(&composed), &composed, &binding, 2).expect("admitted");
    assert_eq!(adm.store_sha256(), certificate::sha256_hex(composed.to_json().unwrap().as_bytes()));
    assert!(adm.operators().contains("deltaS1"), "{:?}", adm.operators());
    // the same store with one value changed
    let mut changed = OrderStore::new(composed.model(), composed.target()).unwrap();
    for b in composed.basis() {
        changed.add_basis(b.clone(), m.fields()).unwrap();
    }
    for e in composed.entries() {
        let mut e = e.clone();
        if e.name == "deltaS1" {
            let (key, f) = e.laurent.iter().find(|(_, f)| !f.is_zero()).map(|(k, f)| (*k, f.clone())).expect("a value");
            e.laurent.insert(key, LocalFunctional::integrate(f.density() + f.density()).unwrap());
        }
        changed.add(e).unwrap();
    }
    if let Some(rule) = composed.restoring_rule("DeltaS1") {
        changed.set_restoring_rule("DeltaS1", rule).unwrap();
    }
    let e = crate::m13_ng::admit_composed(&m, &write(&changed), &composed, &binding, 2).unwrap_err();
    assert!(!e.name.is_empty(), "refused by name: {}", e.detail);
    // the public entry passes no binding: a symbolic model refuses by the existing owed name
    let (dir, p) = bound("p43_m13ng_pub", &serde_json::json!({}));
    test_double::symbolic_on();
    let r = super::admit_run_model(&m, &a, 2, "{}", "{}", &p).err().map(|e| e.name());
    test_double::symbolic_off();
    let _ = std::fs::remove_dir_all(&dir);
    let _ = c;
    assert_eq!(r.as_deref(), Some("SymbolicModelAdmissionOwed"));
}

/// M13-ng of a direct step binds records of the CONSUMING order `c`, the composition's target `T >= c`: at `c = 2`, `T
/// = 3` a binding of order 2 passes the binding test and one of order 3 refuses `m13ng_binding`; at `c = 3`, `T = 3`
/// order 3 passes it; `c` above the target refuses. (The stages after the binding test refuse this empty composition
/// and model by their own names.)
#[test]
fn m13_ng_binds_the_records_of_the_consuming_order() {
    let _s = test_double::guard();
    let m = model();
    let composed = OrderStore::new(m.name(), 3).unwrap();
    let name = |order: u32, c: u32| {
        crate::m13_ng::admit_composed(&m, "{}", &composed, &consuming_verdict_at(None, order), c).err().map(|e| e.name)
    };
    let binding = Some(crate::m13_ng::BINDING.to_owned());
    assert_ne!(name(2, 2), binding, "c = 2, T = 3, records of order 2");
    assert_eq!(name(3, 2), binding, "c = 2, T = 3, records of order 3");
    assert_ne!(name(3, 3), binding, "c = 3, T = 3, records of order 3");
    assert_eq!(name(4, 4), binding, "c = 4 above the target 3");
    let e = crate::m13_ng::admit_composed(&m, "{}", &composed, &consuming_verdict_at(None, 3), 2).unwrap_err();
    assert!(
        e.detail.contains("binds records of order 3; the step consumes the composition of order 2 (target 3"),
        "{}",
        e.detail
    );
}

/// `--provisional-direct` at check 10. With it (`publication` None) M13 neither binds nor verifies the publication
/// nor asks for the writer's certificates: it admits with the publication fields null, the physics ((A), (B))
/// unchanged. Without it the same inputs refuse `WriterCertificatesOwed` (no writer double), as before. The step's
/// limits: check 10's two only when it ran under the flag, a symbolic model's two with or without.
#[test]
fn provisional_direct_skips_the_publication_and_names_its_limits() {
    use super::step::{
        LIMIT_FLAVOUR_COVARIANCE, LIMIT_NG_SUPPORT_ENVELOPE, LIMIT_PUBLICATION_MANIFEST_SKIPPED,
        LIMIT_WRITER_CERTIFICATES_NOT_EMITTED, step_limits,
    };
    let _s = test_double::guard();
    let m = model();
    let t = tagged(&m);
    let (c, a) = admitted("p43_prov", &m, &t, &[1_000_000_007]);
    let p = publish("p43_prov_pub", &m, &a, &c);
    let text = p.model_text.clone();
    let bound = p.bind();
    let _serial = super::serial();
    a.bound_to(&m, 2, "M13").unwrap();
    a.install_fields();
    // flag on: admitted, the publication fields null
    let r = super::compose::admit_run_model_locked(&m, &a, 2, &text, &text, None, None).expect("M13 under the flag");
    assert_eq!(r.equivalence.as_ref().expect("(A)").equal_by_vertex_value, 0);
    assert!(r.report["publication"].is_null());
    assert!(r.report["writer_decisions"]["published"].is_null());
    // flag off: the writer's certificates are asked for, as before
    let e = super::compose::admit_run_model_locked(&m, &a, 2, &text, &text, Some(&bound), None).unwrap_err();
    assert_eq!(e.name(), "WriterCertificatesOwed", "{e}");
    // the limits pushed by the reading
    let (w, s) = (LIMIT_WRITER_CERTIFICATES_NOT_EMITTED, LIMIT_PUBLICATION_MANIFEST_SKIPPED);
    let (n, f) = (LIMIT_NG_SUPPORT_ENVELOPE, LIMIT_FLAVOUR_COVARIANCE);
    assert_eq!(step_limits(false, false), Vec::<&str>::new(), "flag absent, numeric: nothing changes");
    assert_eq!(step_limits(true, false), [w, s]);
    assert_eq!(step_limits(false, true), [n, f]);
    assert_eq!(step_limits(true, true), [w, s, n, f]);
    assert_eq!(
        [w, s, n, f],
        ["writer_certificates_not_emitted", "publication_manifest_skipped", "ng_support_envelope_not_checked", "flavour_covariance_owed"]
    );
}

#[test]
fn direct_reports_state_r7_5_producer_offsets_for_the_writer() {
    // The writer (`feynkit-multiplet-writer write`, its :260 and :930) binds a producer report's offsets
    // (`order_l::producer_offsets`): a direct composition and a direct step state them
    use crate::direct::{DirectOptionLabel::A, ExternalSpace};
    use crate::direct_closing::admission::{producer_offsets_of, same_provenance};
    use crate::direct_closing::close::tests::{Case, ctx_of, hold, neg, sum};
    use crate::direct_closing::closing::{Core, close_order, finish, producer_scope_step, step_offsets};
    use crate::mu_ladder::binding::BindingKind;
    use crate::mu_ladder::order_l::producer_offsets;
    use serde_json::json;
    let sampling = json!({"seed": 0, "prime_offset": 0, "default": true});
    let _s = test_double::guard();
    // 1. a composition whose lower report carries only prime_sampling (as chain::write writes it): its provenance
    //    states the lower's sampling and offsets, and the writer's reading passes on it
    test_double::writer_on();
    let m = model();
    let t = tagged(&m);
    let c = chain::write("r7_5", &m, chain::entries1(&m, &t));
    let inputs =
        super::CompositionInputs { model: &m, lower: c.input(), order: 2, target: 2, option: A };
    let o = super::composition_step(&inputs).unwrap_or_else(|r| panic!("{}: {}", r.refusal.name(), r.refusal));
    assert_eq!(o.report["provenance"]["sampling"], sampling);
    assert_eq!(o.report["provenance"]["producer_offsets"], json!([0]));
    assert_eq!(producer_offsets(&o.report), Ok(vec![0]));
    // 2. a step report at order 2 on that lower: the offsets `finish` states (its own and the admitted lower's)
    let a = super::admit_lower(&m, &c.input(), 2, 2, A, &[]).expect("admitted");
    let (s2, o2) = step_offsets(&sampling, Some(&a)).expect("the order-2 offsets");
    assert_eq!(producer_offsets(&json!({"order": 2, "provenance": {"sampling": s2, "producer_offsets": o2}})), Ok(vec![0]));
    test_double::writer_off();
    // never a default: neither offset stated; an order-2 report without producer_offsets
    let missing = |prov: serde_json::Value, order: u64| producer_offsets_of(&prov, order).unwrap_err().name();
    assert_eq!(missing(json!({"final": false}), 1), "ProducerFieldsMissing");
    assert_eq!(missing(json!({"prime_sampling": sampling}), 2), "ProducerFieldsMissing");
    // 3. a step report at order 1 (steps 6 to 16 on the closing fixture, provisional): the report states them, the
    //    store keeps prime_sampling only (its bytes unchanged), and check 6 at the next order compares as before
    let case = Case::new();
    let cm = &case.model;
    let (f, x, tm1, t0) = case.pieces();
    let data = case.data(vec![((0, 1), sum(&[&f, &neg(cm, &tm1)])), ((0, 0), sum(&[&x, &neg(cm, &t0)]))], vec![]);
    let (_lock, _scope) = hold();
    // the sink under the lock holds nothing of another step (parts 1 and 2 took their own records)
    certificate::take();
    certificate::set_producer_fields(&[998_244_353]);
    let ctx = ctx_of(cm, 1);
    let core = Core {
        target: 2,
        option: A,
        space: ExternalSpace::DDimensional,
        lower: None,
        run_model: None,
        binding: (BindingKind::GateVerdictDirect, "7".repeat(64)),
        join: None,
        sampling: sampling.clone(),
        fields: vec![998_244_353],
        symbolic: false,
        provisional: true,
        scope: crate::direct_closing::StepScope::full(),
    };
    let mut dec = Decider::new(cm, &producer_scope_step(1, 2));
    let mut ev = json!({"order": 1, "documented_limits": []});
    let closed = close_order(&ctx, &data, &core, &mut dec, &mut ev)
        .unwrap_or_else(|r| panic!("{}: {}", r.refusal.name(), r.refusal));
    let out = finish(1, &core, &dec, closed, ev).unwrap_or_else(|r| panic!("{}: {}", r.refusal.name(), r.refusal));
    assert_eq!(out.report["provenance"]["sampling"], sampling);
    assert_eq!(out.report["provenance"]["producer_offsets"], json!([0]));
    assert_eq!(producer_offsets(&out.report), Ok(vec![0]));
    let store_prov = out.store.as_ref().expect("a store").provenance().expect("its provenance").clone();
    assert!(store_prov.get("sampling").is_none() && store_prov.get("producer_offsets").is_none(), "{store_prov}");
    assert_eq!(store_prov["prime_sampling"], sampling);
    same_provenance(&store_prov, &out.report["provenance"], 1).expect("check 6 compares as before");
    certificate::take();
}

#[test]
fn an_order_one_store_of_a_symbolic_model_reads_back_with_its_generations() {
    // The order-1 empty lower (closing.rs step 8) is `OrderStore::for_model`; `restore::source` reads its clone back
    // with `OrderStore::from_json` (header check)
    use crate::direct_closing::closing::order_one_lower;
    let (ng, _) = crate::classes::step_model("sm_ng", 1, None).expect("sm_ng");
    assert!(ng.is_symbolic());
    let lower = order_one_lower(&ng, 2).expect("the order-1 lower");
    assert_eq!(lower.generations(), Some("N_g"));
    let back = OrderStore::from_json(&ng, &lower.to_native_json().expect("written")).expect("read back");
    assert_eq!(back.generations(), Some("N_g"));
    // the construction before the fix is the defect: refused by the read-back's header check
    let unnamed = OrderStore::new(ng.name(), 2).expect("new");
    let e = OrderStore::from_json(&ng, &unnamed.to_native_json().expect("written")).expect_err("generations null");
    assert!(e.to_string().contains("generations"), "{e}");
    // a numeric model: for_model is new (the one-family path and its stores unchanged)
    let m = model();
    let numeric = order_one_lower(&m, 2).expect("one-family");
    assert_eq!(numeric.generations(), None);
    assert_eq!(
        numeric.to_native_json().expect("written"),
        OrderStore::new(m.name(), 2).expect("new").to_native_json().expect("written")
    );
    // compare-stores' port model: an sm_ng pair loads the producers' sampled model (step_model at the stores' loop
    // order); headers that disagree are refused by name; a numeric pair loads Model::builtin as before
    use crate::mu_ladder::order1::compare_port_model;
    let (t_ng, t_unnamed) = (lower.to_native_json().expect("written"), unnamed.to_native_json().expect("written"));
    assert_eq!(compare_port_model("sm_ng", &t_ng, &t_ng).expect("an sm_ng pair"), ng);
    let e = compare_port_model("sm_ng", &t_ng, &t_unnamed).expect_err("generations null on --b");
    assert!(e.starts_with("StoreHeaderMismatch: "), "{e}");
    let t_one = numeric.to_native_json().expect("written");
    assert_eq!(compare_port_model("sm_one_family", &t_one, &t_one).expect("a numeric pair"), Model::builtin("sm_one_family").unwrap());
    let e = compare_port_model("sm_one_family", &t_one, &t_ng).expect_err("--b names sm_ng");
    assert!(e.starts_with("StoreHeaderMismatch: "), "{e}");
}

#[test]
fn admission_preserves_each_decision_for_step_15() {
    let _binding = ScopeGuard::hold_bound(&[]);
    let _s = test_double::guard();
    let m = model();
    let scope = "test/admission/own";
    let mut dec = Decider::new(&m, scope);
    let ask = Ask::new(
        Boundary::CompareStores,
        "source_of_store",
        "9 SourceNotOfStore",
        "a1",
        Some(1),
    );
    // Force two decisions on a known operand. The usual class split on zero makes no obligation at all.
    let (_, records) = super::admission::with_admission_records(scope, || {
        for _ in 0..2 {
            assert!(dec.decide_one(&ask, &[], &LocalFunctional::default(), "exact zero")?);
        }
        Ok(())
    })
    .unwrap();
    let obligations = dec.ledger.obligations();
    assert_eq!(obligations.len(), 2);
    assert_ne!(obligations[0], obligations[1]);
    assert_eq!(records.len(), 2);
    assert_eq!(records[0].identity, obligations[0]);
    assert_eq!(records[1].identity, obligations[1]);
    let replay = |c: &certificate::Certificate| dec.ledger.operand(&c.identity).cloned();
    let release =
        |r: &[certificate::Certificate]| super::gate::release(obligations, &[], r, &[], &replay);
    assert_eq!(release(&records).unwrap().invariants.holds, 2);
    assert_eq!(
        release(&records[1..]).unwrap_err().name(),
        "UnaccountedDecision"
    );
}

#[test]
fn admission_leaves_the_callers_same_store_record_alone() {
    let _s = test_double::guard();
    let m = model();
    let c = chain::write("same_scope", &m, chain::entries1(&m, &tagged(&m)));
    let scope = super::producer_scope_admission(&certificate::sha256_hex(
        &std::fs::read(&c.store).unwrap(),
    ));
    let outer = ScopeGuard::hold();
    let mut caller = gate_record(
        Boundary::CompareStores,
        "source_of_store",
        "outer",
        certificate::Verdict::Holds,
    );
    caller.identity.scope.clone_from(&scope);
    certificate::record(caller.clone());
    let a = super::admit_lower(
        &m,
        &c.input(),
        2,
        2,
        crate::direct::DirectOptionLabel::A,
        &[1_000_000_007],
    )
    .unwrap();
    assert_eq!(a.report()["scope"], scope);
    assert!(!a.records().contains(&caller));
    assert_eq!(outer.finish(&scope).unwrap(), vec![caller]);
    assert_eq!(a.records().len(), a.ledger().obligations().len());
}

#[test]
fn admission_refuses_another_scope_and_isolates_early_errors() {
    let _s = test_double::guard();
    let outer = ScopeGuard::hold();
    let scope = "test/admission/inner";
    let mut own = gate_record(Boundary::Vanishes, "n1", "N1", certificate::Verdict::Holds);
    own.identity.scope = scope.to_owned();
    let stray = gate_record(
        Boundary::CompareStores,
        "source_of_store",
        "foreign",
        certificate::Verdict::Holds,
    );
    let err = super::admission::with_admission_records(scope, || {
        certificate::record(own.clone());
        certificate::record(stray.clone());
        Ok(())
    })
    .unwrap_err();
    let super::DirectClosingError::Gate(g) = err else {
        panic!("the foreign record must be a certificate refusal");
    };
    assert_eq!(g.name, certificate::RefusalName::SubstitutedEvidence);
    assert_eq!(g.identity.as_deref(), Some(&stray.identity));
    let failed = super::admission::with_admission_records::<()>(scope, || {
        certificate::record(own);
        Err(super::DirectClosingError::SourceNotOfStore(
            "planted".into(),
        ))
    });
    assert_eq!(failed.unwrap_err().name(), "SourceNotOfStore");
    assert!(outer.finish(scope).unwrap().is_empty());
}

#[test]
fn admission_releases_a_nonempty_source_check_for_a_total_derivative() {
    use crate::fields::Space;
    use crate::functional::{Density, Occurrence, fresh};

    let _s = test_double::guard();
    let m = model();
    let mut es = chain::entries1(&m, &tagged(&m));
    // Add d_mu(B^mu gh_B) to a1[0]. The density is nonempty, but its integral vanishes by
    // momentum conservation. This exercises the real class split and the modular decision.
    let mu = fresh(&Space::Lorentz);
    let current = Density::monomial(
        m.fields(),
        Atom::num(1),
        vec![
            Occurrence::new("B", vec![mu.clone()]),
            Occurrence::new("gh_B", vec![]),
        ],
    )
    .unwrap();
    let divergence =
        LocalFunctional::integrate(current.total_derivative(m.fields(), &mu).unwrap()).unwrap();
    assert!(!divergence.is_zero());
    let shifted = crate::tree_side::with_loop_factor(&m, &divergence, 1).unwrap();
    let source = es.iter_mut().find(|e| e.name == "a1").unwrap();
    let old = source.laurent[&(0, 0)].clone();
    source.laurent.insert(
        (0, 0),
        LocalFunctional::integrate(old.density() + shifted.density()).unwrap(),
    );

    let c = chain::write("source_divergence", &m, es);
    let lower = super::admit_lower(
        &m,
        &c.input(),
        2,
        2,
        crate::direct::DirectOptionLabel::A,
        &[1_000_000_007],
    )
    .unwrap();
    let ledger = lower.ledger();
    let obligations = ledger.obligations();
    let records = lower.records();
    assert!(obligations.iter().any(|o| o.stage == "source_of_store"));
    assert_eq!(records.len(), obligations.len());
    assert!(
        records.iter().any(|r| r.identity.stage == "source_of_store"
            && matches!(r.evidence, Evidence::Modular { .. }))
    );
    let replay = |c: &certificate::Certificate| ledger.operand(&c.identity).cloned();
    let release = |rows: &[certificate::Certificate]| {
        super::gate::release(
            obligations,
            ledger.kept(),
            rows,
            lower.required_fields(),
            &replay,
        )
    };
    assert_eq!(
        release(records).unwrap().invariants.holds,
        obligations.len()
    );
    let mut missing = records.to_vec();
    missing.remove(
        missing
            .iter()
            .position(|r| r.identity.stage == "source_of_store")
            .unwrap(),
    );
    assert_eq!(release(&missing).unwrap_err().name(), "UnaccountedDecision");
}
