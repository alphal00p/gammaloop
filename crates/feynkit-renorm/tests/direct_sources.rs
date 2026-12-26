//! The checks of the direct source `a^(1)` (`feynkit_renorm::direct_sources`), each with a planted failure that it
//! catches. The inputs are the verified order-1 store the B\* model was written from
//! (`tests/fixtures/multiplet/sm_one_family_store_T2_verified.json.gz`) and the port model's own tree action and tree
//! breaking; every planted source is SYNTHETIC (built here in memory).
//! - N1: the tree breaking `Delta1` (hatted) passes; a source with a physical term (the tree action's `B B` part)
//!   is refused (`N1Fails`).
//! - P-B: a planted `eps^1` term is listed as a non-zero explicit `eps^n` term, and the direct store refuses it
//!   (`EpsTermInSource`).
//! - The equality with a store's `hatDelta1`: the stored rule itself is equal on every class (the comparator's
//!   positive control); twice the stored rule differs on every class it has a term on.
//! - The B\*-only supports: the stored rule has a term on `W gh_W` and `G gh_G` (a planted source with such a term
//!   is seen there).
//! - The direct store: the B\* entries removed, `a1` added with role `breaking`.

use std::collections::BTreeMap;
use std::io::Read;

/// A test is a non-closing entry: its body runs in the not-carried scope, its producers' fields bound (where a
/// `bd_image` outside every scope refuses `BdPrunesNotCollected`). A panic inside unwinds through it.
fn not_carried(f: impl FnOnce()) {
    // with the producers' fields a binary's `main` declares for its own inputs (the engine's and the fits' window)
    let _bound = feynkit_renorm::certificate::bind_producers(&feynkit_renorm::certificate::engine_and_fit_window(0).expect("offset 0"));
    feynkit_renorm::certificate::bd_prunes_not_carried("tests/direct_sources.rs", || -> Result<(), ()> {
        f();
        Ok(())
    })
    .expect("the body returns Ok");
}

use feynkit_renorm::{
    brst::{Brst, without_loop_factor},
    direct_sources::{
        A1_ENTRY, BSTAR_ENTRIES, SourceSeries, check_n1, compare_with_store, direct_store,
        eps_terms, on_classes, restrict, sources_a1,
    },
    functional::LocalFunctional,
    spec::Model,
    store::{OrderStore, Role},
};

fn store(m: &Model) -> OrderStore {
    OrderStore::from_json(m, &store_text()).expect("the store")
}

fn store_text() -> String {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet/sm_one_family_store_T2_verified.json.gz"),
    )
    .expect("store fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    text
}

fn series(terms: Vec<(u32, LocalFunctional)>, upto: u32) -> SourceSeries {
    SourceSeries {
        terms: terms.into_iter().filter(|(_, f)| !f.is_zero()).collect::<BTreeMap<_, _>>(),
        upto,
    }
}

fn stored_hat(m: &Model, s: &OrderStore, n: u32) -> LocalFunctional {
    let hat = s.entry("hatDelta1").expect("hatDelta1");
    without_loop_factor(m.fields(), &hat.coefficient((n, 0)), 1).unwrap()
}

fn class(fields: &[&str]) -> Vec<String> {
    fields.iter().map(|x| (*x).to_owned()).collect()
}

#[test]
fn n1_passes_on_the_tree_breaking_and_refuses_a_physical_term() {
    let m = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&m);
    let breaking = brst.breaking().unwrap().clone();
    let ok = check_n1(&m, &series(vec![(0, breaking)], 0)).unwrap();
    assert!(ok.iter().all(|d| d.zero));
    // planted: the tree action's B B part (physical) in the source at eps^0
    let action = brst.action().unwrap().clone();
    let bb = restrict(&action, &class(&["B", "B"])).unwrap();
    assert!(!bb.is_zero());
    let e = check_n1(&m, &series(vec![(0, bb)], 0)).unwrap_err();
    assert!(e.starts_with("N1Fails: P a^(1) is not zero at eps^0 on the classes"), "{e}");
}

#[test]
fn pb_lists_a_planted_eps_term_and_the_direct_store_refuses_it() {
    let m = Model::builtin("sm_one_family").unwrap();
    let s = store(&m);
    let h0 = stored_hat(&m, &s, 0);
    let none = eps_terms(&m, &series(vec![(0, h0.clone())], 2)).unwrap();
    assert!(none.is_empty(), "no term at eps^1, eps^2: nothing decided");
    let planted = series(vec![(0, h0.clone()), (1, h0)], 2);
    let listed = eps_terms(&m, &planted).unwrap();
    assert!(!listed.is_empty() && listed.iter().all(|(n, d)| *n == 1 && !d.zero), "{listed:?}");
    let e = direct_store(&m, &s, &planted).unwrap_err();
    assert!(e.starts_with("EpsTermInSource: a^(1) has an explicit eps^1 term"), "{e}");
    // The refusal says why (not built; none exists on the one-family action)
    assert!(e.contains("INTO THE VERTEX NUMERATOR is not built") && e.contains("none exists on the one-family action"), "{e}");
}

#[test]
fn the_equality_with_the_stored_rule_holds_on_itself_and_fails_on_a_planted_factor() {
    let m = Model::builtin("sm_one_family").unwrap();
    let s = store(&m);
    let (h0, h1) = (stored_hat(&m, &s, 0), stored_hat(&m, &s, 1));
    // positive control: the stored rule against itself, equal class by class at eps^0 (the fixture's hatDelta1 has no
    // key (1, 0); a missing reference key is refused)
    let _ = h1;
    let same = compare_with_store(&m, &series(vec![(0, h0.clone())], 1), &s, 0).unwrap();
    assert!(!same.is_empty());
    assert!(same.iter().all(|r| r.difference.zero), "{same:?}");
    // planted: twice the stored rule at eps^0
    let twice = LocalFunctional::integrate(h0.density() + h0.density()).unwrap();
    let diff = compare_with_store(&m, &series(vec![(0, twice)], 1), &s, 0).unwrap();
    let at0: Vec<_> = diff.iter().filter(|r| r.n == 0).collect();
    assert!(!at0.is_empty());
    for r in at0 {
        assert_eq!(!r.difference.zero, r.stored_nonzero, "{r:?}");
    }
}

#[test]
fn the_bstar_only_supports_are_seen_when_a_source_has_a_term_there() {
    let m = Model::builtin("sm_one_family").unwrap();
    let s = store(&m);
    let h0 = stored_hat(&m, &s, 0);
    let supports = h0.by_class().unwrap();
    let wanted: Vec<Vec<String>> = supports
        .keys()
        .filter(|c| {
            let mut x = (*c).clone();
            x.sort();
            x == class(&["W", "gh_W"]) || x == class(&["G", "gh_G"])
        })
        .cloned()
        .collect();
    assert_eq!(wanted.len(), 2, "the stored rule has terms on W gh_W and G gh_G: {:?}", supports.keys());
    // planted: the stored rule (which has the B*-only terms) as a source: seen on both supports
    let seen = on_classes(&m, &series(vec![(0, h0)], 0), &wanted).unwrap();
    assert!(seen.iter().all(|(_, d)| !d.zero), "{seen:?}");
    // a source without a term there: zero on both
    let brst = Brst::new(&m);
    let quiet = on_classes(&m, &series(vec![(0, brst.breaking().unwrap().clone())], 0), &wanted).unwrap();
    assert!(quiet.iter().all(|(_, d)| d.zero), "{quiet:?}");
}

#[test]
fn the_direct_store_drops_the_bstar_entries_and_adds_the_source() {
    not_carried(|| {
        let m = Model::builtin("sm_one_family").unwrap();
        let s = store(&m);
        // the base's own source (the store is written only with it)
        let d = direct_store(&m, &s, &sources_a1(&m, &s, 2).unwrap()).unwrap();
        for b in BSTAR_ENTRIES {
            assert!(d.entry(b).is_none(), "{b} removed");
        }
        let a1 = d.entry(A1_ENTRY).expect("a1 added");
        assert_eq!(a1.role, Role::Breaking);
        assert_eq!(a1.loop_order, 1);
        assert_eq!(a1.laurent.keys().copied().collect::<Vec<_>>(), vec![(0, 0)]);
        for e in s.entries() {
            if !BSTAR_ENTRIES.contains(&e.name.as_str()) {
                assert!(d.entry(&e.name).is_some(), "{} kept", e.name);
            }
        }
    });
}

/// A source asked or written shallower than the target's depth is refused (an uncomputed order is never read as
/// zero), and a comparison outside the source's computed depth or the stored rule's certified depth is refused.
/// Before the fix `a^(1)` through `eps^0` was accepted for a target-2 store, the direct store was written from it,
/// and a comparison at `eps^2` read both sides as zero.
#[test]
fn shallow_sources_and_out_of_window_comparisons_are_refused() {
    let m = Model::builtin("sm_one_family").unwrap();
    let s = store(&m);
    let e = sources_a1(&m, &s, 0).unwrap_err();
    assert!(e.starts_with("InsufficientDepth"), "{e}");
    let brst = Brst::new(&m);
    let shallow = series(vec![(0, brst.breaking().unwrap().clone())], 0);
    let e = direct_store(&m, &s, &shallow).unwrap_err();
    assert!(e.starts_with("InsufficientDepth"), "{e}");
    let h0 = stored_hat(&m, &s, 0);
    let e = compare_with_store(&m, &series(vec![(0, h0.clone())], 2), &s, 2).unwrap_err();
    assert!(e.starts_with("OutOfWindowComparison"), "beyond the stored depth: {e}");
    let e = compare_with_store(&m, &series(vec![(0, h0)], 0), &s, 1).unwrap_err();
    assert!(e.starts_with("OutOfWindowComparison"), "beyond the source's depth: {e}");
}

/// The direct insertion store is made only when N1 holds and the source from the accepted store equals the source from
/// the base store; a base whose restoring counterterm differs (planted: `DeltaS1` doubled: the evanescent part of `b_d
/// DeltaS1` is the source; doubling `deltaS1` leaves it unchanged) gives a negative report and no store. The control
/// (the same store twice) makes the store.
#[test]
fn no_store_is_made_when_the_source_does_not_belong_to_the_base() {
    // a test is a non-closing entry: the not-carried scope, producers bound as `main` does
    not_carried(|| {
        use feynkit_renorm::direct_sources::sources_run;
        let m = Model::builtin("sm_one_family").unwrap();
        let s = store(&m);
        let ok = sources_run(&m, &s, &s, 1).unwrap();
        assert_eq!(ok.report["pass"], true, "{}", ok.report);
        assert!(ok.store.is_some());
        let mut doc: serde_json::Value = serde_json::from_str(&store_text()).unwrap();
        let ds = doc["entries"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|e| e["name"] == "DeltaS1")
            .unwrap();
        let v = ds["laurent"]["0"].as_str().unwrap().to_owned();
        ds["laurent"]["0"] = serde_json::json!(format!("2*({v})"));
        let planted = OrderStore::from_json(&m, &doc.to_string()).unwrap();
        let bad = sources_run(&m, &s, &planted, 1).unwrap();
        assert_eq!(bad.report["sources_equal"], false, "{}", bad.report["same_source_from_both_stores"]);
        assert_eq!(bad.report["pass"], false);
        assert!(bad.store.is_none(), "a store made from a source that is not the base's");
        assert!(bad.report["direct_store"]["not_published"].is_string(), "{}", bad.report["direct_store"]);
    });
}

/// The public store constructor validates the source: a source that passes N1 but is not the base's own `a^(1)`
/// (planted: the tree breaking `Delta1`) is refused by name (it was written); the direct M13 composer refuses a
/// lower store holding an entry of loop order 2 (`a2` and its admission are not built).
#[test]
fn the_store_takes_only_the_bases_own_source_and_m13_stops_at_order_two() {
    not_carried(|| {
        use feynkit_renorm::mu_ladder::order_l::admit_run_model_direct;
        use feynkit_renorm::store::StoreEntry;
        let m = Model::builtin("sm_one_family").unwrap();
        let s = store(&m);
        let brst = Brst::new(&m);
        let e = direct_store(&m, &s, &series(vec![(0, brst.breaking().unwrap().clone())], 2)).unwrap_err();
        assert!(e.starts_with("SourceNotOfBase"), "{e}");
        // a lower store as the order step receives it (the order-1 entries only: no tree entries, no b_d images), with
        // an order-2 entry planted: refused by the ONE composition contract of direct_store
        let mut doc: serde_json::Value = serde_json::from_str(&store_text()).unwrap();
        doc["entries"]
            .as_array_mut()
            .unwrap()
            .retain(|e| !["S0", "Delta1", "bd_deltaS1", "bd_DeltaS1"].contains(&e["name"].as_str().unwrap()));
        let lower = OrderStore::from_json(&m, &doc.to_string()).unwrap();
        let mut higher = lower.clone();
        let f = s.entry("deltaS1").unwrap().coefficient((0, -1));
        higher
            .add(StoreEntry::new("deltaS2", 2, Role::CtSingular, [((0u32, -1i32), f)], "planted").unwrap())
            .unwrap();
        let g = s.entry("DeltaS1").unwrap().coefficient((0, 0));
        higher
            .add(StoreEntry::new("DeltaS2", 2, Role::CtFinite, [((0u32, 0i32), g)], "planted").unwrap())
            .unwrap();
        let e = admit_run_model_direct(&m, &higher, "{}", "{}").unwrap_err();
        assert!(e.contains("BaseNotAComposition") && e.contains("deltaS2"), "{e}");
        // the control: the same lower store without the order-2 entry passes the contract through M13's own steps up to
        // it (`full_store`, `sources_a1` at depth 2, `direct_store`); the rest of M13 (writing and comparing the models)
        // is not repeated here
        let full = feynkit_renorm::writer::full_store(&m, &lower).unwrap();
        let a1 = feynkit_renorm::direct_sources::sources_a1(&m, &lower, 2).unwrap();
        direct_store(&m, &full, &a1).unwrap();
    });
}

/// `admit_run_model_direct` (the older path, kept as reference) passes NO publication to `admit_written`, whose report
/// would write `receipt` and `pin` as null. Called as a non-closing entry calls it (the not-carried scope) and with NO
/// producers' binding (the older path binds none), M13 REFUSES FIRST, where it needs the producers (its source's tree
/// side, before `admit_written`), by the name `ProducerFieldsMissing`: the null form is not reached on this path, and
/// this test pins that refusal.
#[test]
fn without_a_publication_m13_refuses_first_without_a_binding() {
    let m = Model::builtin("sm_one_family").unwrap();
    let mut doc: serde_json::Value = serde_json::from_str(&store_text()).unwrap();
    doc["entries"]
        .as_array_mut()
        .unwrap()
        .retain(|e| !["S0", "Delta1", "bd_deltaS1", "bd_DeltaS1"].contains(&e["name"].as_str().unwrap()));
    let lower = OrderStore::from_json(&m, &doc.to_string()).unwrap();
    assert_eq!(feynkit_renorm::certificate::producer_fields(), None, "no binding and no declaration in this test");
    let e = feynkit_renorm::certificate::bd_prunes_not_carried("tests/direct_sources.rs:s2", || {
        feynkit_renorm::mu_ladder::order_l::admit_run_model_direct(&m, &lower, "{}", "{}")
    })
    .unwrap_err();
    assert!(e.starts_with("ModelAdmission: the direct source: "), "M13 refuses at its source, before admit_written: {e}");
    let name = feynkit_renorm::certificate::RefusalName::ProducerFieldsMissing.to_string();
    assert!(e.contains(&name), "{e}");
}
