//! The rest of the three certified calls (`brst::prune_certified`, the writer's run and gate, `m13_in_family`)
//! REFUSES at its source. `ScopeGuard::finish` takes the call's own scope and refuses `StrayRest` on any record of
//! another scope, WITH or WITHOUT an enclosing guard; the rest is never dropped, never forwarded to the enclosing
//! guard and never sent to the process's sink. The in-call plant `plant_in_call` at a `CallSite` writes a record of
//! another scope inside the call through `record()` only, and its guard counts the firings and names the first one's
//! site and stack depth. Every test calls the certified call DIRECTLY (its inputs made before the plant is set),
//! never through another call. Per call: (a') with an enclosing guard, (b') without, (c') no plant: the own-scope
//! result byte-identical to the one written before the rest was refused; and the test of the sites.

mod store_support;

use feynkit_renorm::{
    brst::{self, Brst},
    certificate::{
        self, Boundary, CallSite, Certificate, Disposition, Evidence, Identity, InCallPlant,
        ScopeGuard, Verdict,
    },
    mu_ladder::order_l::m13_in_family,
    spec::Model,
    store::OrderStore,
    writer::{WriterOptions, insertion_model},
};
use store_support::text;

/// The scope of the planted record: no call's own.
const STRAY_SCOPE: &str = "r9f-stray-scope";

/// The own-scope result of a call: (records, records sha256, invocation sha256).
type Own = (usize, String, String);

/// (c'): the own-scope results with no plant set: (records, records sha256, invocation sha256). Captured before the
/// rest was refused; a change of the records' members moves the digests, never the record counts.
const TODAY: [(CallSite, usize, &str, &str); 3] = [
    (
        CallSite::PruneCertified,
        67,
        "923ac2518c4c3154253662c8ce531aeddb2db6d6133b4bc164f8e4746235fef5",
        "d72190ede63e68217e1c27d5ac2e7dadfd92bdf3e8f575ad0a2063c43ef8bb3b",
    ),
    // The digest of the records binds `Writer::composition()`, which hashes the Rust Debug text of the toy spec: a
    // change of that text ("generations: Number(1)") moves the records digest and the invocation digest, with the same
    // 26 records.
    (
        CallSite::WriterRunGate,
        26,
        "4f0170fa0977dfcacaadf85eea5a187f724e3a18040c582b5571eea65fa46de9",
        "344a1b0711034e1a0c5cb8631ab5176c956c49c9a09935aa0f7298877f6dc3bf",
    ),
    (
        CallSite::M13InFamily,
        2,
        "f6398a3e47ef7ee5f222aab3fa0b0863343b3e905e7843a5973b0b42e33008ca",
        "74234e98afe7498fb5daf1f36ac2d78acc339464f950703b8c019892f982b90b",
    ),
];

fn window() -> Vec<u64> {
    certificate::engine_and_fit_window(0).unwrap()
}

fn sha(v: &serde_json::Value) -> String {
    certificate::sha256_hex(v.to_string().as_bytes())
}

/// A written model with one scalar and two rules of coupling `0` (M13 (A) admits it against itself).
fn m13_text() -> String {
    let rule = |k: usize| {
        serde_json::json!({"name": format!("V_{k}"), "particles": ["phi", "phi"], "color_structures": ["1"],
                           "lorentz_structures": ["L1"], "couplings": [[format!("GC_{k}")]], "loop_order": 0,
                           "role": "tree", "operator": format!("op_{k}"), "grassmann_order": []})
    };
    let coupling = |k: usize| serde_json::json!({"name": format!("GC_{k}"), "expression": "0", "orders": [], "value": null});
    serde_json::to_string(&serde_json::json!({
        "parameters": [],
        "particles": [{"name": "phi", "color": 1}],
        "lorentz_structures": [{"name": "L1", "structure": "1"}],
        "couplings": [coupling(0), coupling(1)],
        "vertex_rules": [rule(0), rule(1)],
    }))
    .unwrap()
}

/// The certified call at `site`, called DIRECTLY: its inputs are made here, before any plant is set (the producers'
/// fields of this process declared); the closure returns the own-scope result or the refusal's text.
fn certified_call(site: CallSite) -> Box<dyn Fn() -> Result<Own, String>> {
    certificate::set_producer_fields(&window());
    match site {
        CallSite::PruneCertified => {
            let model = Model::builtin("sm_one_family").unwrap();
            let raw = Brst::new(&model).breaking_raw().unwrap().clone();
            Box::new(move || {
                let p =
                    brst::prune_certified(&model, &raw, &window()).map_err(|e| e.to_string())?;
                Ok((
                    p.records.len(),
                    certificate::records_sha256(&p.records),
                    sha(&p.invocation.to_json()),
                ))
            })
        }
        CallSite::WriterRunGate => {
            let m = Model::from_toml(&text("written/toy/toy_two_loop.toml")).expect("toy model");
            let s = OrderStore::from_json(&m, &text("written/toy/toy_store_hatted.json.gz"))
                .expect("toy store");
            Box::new(move || {
                let w = insertion_model(&m, &s, &WriterOptions::couplings(&m))
                    .map_err(|e| e.to_string())?;
                Ok((
                    w.certificate.records.len(),
                    certificate::records_sha256(&w.certificate.records),
                    sha(&w.certificate.invocation.to_json()),
                ))
            })
        }
        CallSite::M13InFamily => {
            let t = m13_text();
            let h = certificate::sha256_hex(t.as_bytes());
            Box::new(move || {
                let f = m13_in_family(&t, &h, &t, &h)?;
                Ok((f.records, f.records_sha256.clone(), sha(&f.writer)))
            })
        }
    }
}

/// The planted record: of [`STRAY_SCOPE`], written through `record()` only.
fn stray() -> Certificate {
    Certificate {
        schema: certificate::CERTIFICATE_SCHEMA.to_owned(),
        identity: Identity::new(
            Boundary::OrderCheck,
            STRAY_SCOPE,
            "r9f",
            "a stray record",
            &[],
        ),
        proposition: "a record of another scope".into(),
        disposition: Disposition::Admitted,
        verdict: Verdict::Holds,
        operand: None,
        producer_fields: certificate::producer_fields(),
        evidence: Evidence::Exact {
            witness: "planted".into(),
        },
    }
}

/// The in-call plant at `site`: one record of [`STRAY_SCOPE`].
fn plant(site: CallSite) -> InCallPlant {
    certificate::plant_in_call(site, Box::new(|| certificate::record(stray())))
}

/// The refusal names `StrayRest`, the site's kind, the stray record's scope and the site.
fn assert_stray(e: &str, site: CallSite) {
    let kind = site.stray_refusal().to_string();
    assert!(
        e.contains("StrayRest")
            && e.contains(&kind)
            && e.contains(STRAY_SCOPE)
            && e.contains(site.name()),
        "{}: {e}",
        site.name()
    );
    println!("R9F\t{}\t{kind}\t{e:.400}", site.name());
}

/// (a'): a planted record of another scope inside the call, WITH an enclosing guard: `StrayRest` naming scope, site and
/// kind; the enclosing guard's rest stays EMPTY (nothing forwarded); the hook fired ONCE, at this site, directly inside
/// the call (stack depth 2: the enclosing guard and the call's own).
fn with_an_enclosing_guard(site: CallSite) {
    let call = certified_call(site);
    certificate::plant_clear();
    let p = plant(site);
    let outer = ScopeGuard::hold();
    let got = call();
    let rest = certificate::take();
    drop(outer);
    certificate::plant_clear();
    let e = match got {
        Ok(own) => panic!(
            "{}: ACCEPTED with a stray record planted: {own:?}",
            site.name()
        ),
        Err(e) => e,
    };
    assert_stray(&e, site);
    let scopes: Vec<&str> = rest.iter().map(|c| c.identity.scope.as_str()).collect();
    assert!(
        scopes.is_empty(),
        "{}: the enclosing guard's rest is not empty: {scopes:?}",
        site.name()
    );
    assert_eq!(
        (p.fired(), p.first()),
        (1, Some((site, 2))),
        "{}",
        site.name()
    );
}

/// (b'): the same WITHOUT an enclosing guard: `StrayRest`, and nothing of the rest in the process's sink (read by
/// `take()` outside every guard); the hook fired ONCE, at this site, at stack depth 1 (the call's own guard).
fn without_an_enclosing_guard(site: CallSite) {
    let call = certified_call(site);
    certificate::plant_clear();
    let _ = certificate::take();
    let p = plant(site);
    let got = call();
    let sink = certificate::take();
    certificate::plant_clear();
    let e = match got {
        Ok(own) => panic!(
            "{}: ACCEPTED with a stray record planted: {own:?}",
            site.name()
        ),
        Err(e) => e,
    };
    assert_stray(&e, site);
    let strays = sink
        .iter()
        .filter(|c| c.identity.scope == STRAY_SCOPE)
        .count();
    assert_eq!(
        strays,
        0,
        "{}: the rest was sent to the process's sink",
        site.name()
    );
    assert_eq!(
        (p.fired(), p.first()),
        (1, Some((site, 1))),
        "{}",
        site.name()
    );
}

/// (c'): no plant set: the call's own-scope result is byte-identical to the one captured in [`TODAY`].
fn without_a_plant(site: CallSite) {
    let call = certified_call(site);
    certificate::plant_clear();
    let (records, records_sha256, invocation) =
        call().unwrap_or_else(|e| panic!("{}: {e}", site.name()));
    let today = TODAY
        .iter()
        .find(|t| t.0 == site)
        .map(|t| (t.1, t.2, t.3))
        .unwrap();
    assert_eq!(
        (records, records_sha256.as_str(), invocation.as_str()),
        today,
        "{}",
        site.name()
    );
    println!(
        "R9F\t{}\tc'\t{records}\t{records_sha256}\t{invocation}",
        site.name()
    );
}

/// C11: a hook planted for ANOTHER site never fires at this one; planted for this site it fires ONCE (the call refuses,
/// a second call finds it spent and admits); it never fires after `plant_clear()`.
fn at_its_site_only(site: CallSite) {
    let call = certified_call(site);
    let mut missed: Vec<String> = Vec::new();
    for other in CallSite::ALL.into_iter().filter(|o| *o != site) {
        certificate::plant_clear();
        let p = plant(other);
        let got = call();
        certificate::plant_clear();
        if got.is_err() || p.fired() != 0 {
            missed.push(format!(
                "a hook planted at {} fired at {} ({} firings, first {:?}): {got:?}",
                other.name(),
                site.name(),
                p.fired(),
                p.first()
            ));
        }
    }
    certificate::plant_clear();
    let p = plant(site);
    let first = call();
    let second = call();
    certificate::plant_clear();
    if first.is_ok() || second.is_err() || p.fired() != 1 {
        missed.push(format!(
            "planted at {}: {} firings; first call {first:?}; second call {second:?}",
            site.name(),
            p.fired()
        ));
    }
    let p = plant(site);
    certificate::plant_clear();
    let got = call();
    if got.is_err() || p.fired() != 0 {
        missed.push(format!(
            "after plant_clear at {}: {} firings: {got:?}",
            site.name(),
            p.fired()
        ));
    }
    assert!(missed.is_empty(), "{missed:#?}");
    println!("SITE\t{}\tonce, at its site only", site.name());
}

#[test]
fn prune_certified_refuses_a_stray_rest_inside_an_enclosing_guard() {
    with_an_enclosing_guard(CallSite::PruneCertified);
}

#[test]
fn prune_certified_refuses_a_stray_rest_without_an_enclosing_guard() {
    without_an_enclosing_guard(CallSite::PruneCertified);
}

#[test]
fn prune_certified_without_a_plant_is_byte_identical() {
    without_a_plant(CallSite::PruneCertified);
}

#[test]
fn c11_the_plant_fires_once_at_prune_certified_only() {
    at_its_site_only(CallSite::PruneCertified);
}

#[test]
fn the_writer_refuses_a_stray_rest_inside_an_enclosing_guard() {
    with_an_enclosing_guard(CallSite::WriterRunGate);
}

#[test]
fn the_writer_refuses_a_stray_rest_without_an_enclosing_guard() {
    without_an_enclosing_guard(CallSite::WriterRunGate);
}

#[test]
fn the_writer_without_a_plant_is_byte_identical() {
    without_a_plant(CallSite::WriterRunGate);
}

#[test]
fn c11_the_plant_fires_once_at_the_writer_only() {
    at_its_site_only(CallSite::WriterRunGate);
}

#[test]
fn m13_refuses_a_stray_rest_inside_an_enclosing_guard() {
    with_an_enclosing_guard(CallSite::M13InFamily);
}

#[test]
fn m13_refuses_a_stray_rest_without_an_enclosing_guard() {
    without_an_enclosing_guard(CallSite::M13InFamily);
}

#[test]
fn m13_without_a_plant_is_byte_identical() {
    without_a_plant(CallSite::M13InFamily);
}

#[test]
fn c11_the_plant_fires_once_at_m13_only() {
    at_its_site_only(CallSite::M13InFamily);
}

/// The site names and kinds (the rule of C11, as the direct closing's gate (iii)): a prune's stray rest is
/// `UnaccountedDecision`, any other `SubstitutedEvidence`; every site once.
#[test]
fn every_site_has_its_name_and_kind() {
    let got: Vec<(&str, String)> = CallSite::ALL
        .iter()
        .map(|s| (s.name(), s.stray_refusal().to_string()))
        .collect();
    assert_eq!(
        got,
        [
            ("PruneCertified", "UnaccountedDecision".to_owned()),
            ("WriterRunGate", "SubstitutedEvidence".to_owned()),
            ("M13InFamily", "SubstitutedEvidence".to_owned()),
        ]
    );
}
