//! The WRITTEN rules by value: what the writer prints, read back from the
//! file's text and evaluated by an own reader (`store_support::values`:
//! own gamma matrices in `D` dimensions, BMHV
//! `gamma5`, own SU(3), couplings and internal parameters parsed from the
//! text), in `D = 4, 6, 8` on two sample sets, against the committed file of
//! the Python writer (`golden/sm_one_family_bmhv.json.gz`) and against the
//! coupling form. Default tests on the one-family store restricted to a few
//! classes; the full files are compared in the ignored tests of `writer.rs`,
//! `writer_flavour.rs` and `writer_params.rs`.

mod store_support;

use feynkit_renorm::{
    functional::LocalFunctional,
    spec::Model,
    store::{BasisRecord, OrderStore, Role, StoreEntry, json::Json},
    writer::{WriterOptions, insertion_model, write_model},
};
use serde_json::Value;
use store_support::{
    bases_of, frozen_store, json, model, order_two_store, restricted_store,
    values::{Scope, compare},
};
use symbolica::atom::{Atom, AtomCore};

fn to_value(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(None, false)).expect("valid JSON")
}

const DIMS: [usize; 3] = [4, 6, 8];
const SEEDS: [u64; 2] = [1, 2];

fn scope(groups_of_a: bool) -> Scope<'static> {
    Scope {
        dims: &DIMS,
        seeds: &SEEDS,
        operators: None,
        groups_of_a,
    }
}

/// The evanescent fermion classes whose hatted rules carry projectors (the groups the Dirac
/// mutation changes: `Delta1` and the `bd_` images).
const EVANESCENT: [&[&str]; 4] = [
    &["gh_G", "Q", "Qbar"],
    &["gh_G", "U", "Ubar"],
    &["gh_B", "D", "Dbar"],
    &["gh_W", "L", "Lbar"],
];

fn evanescent_store(m: &Model) -> OrderStore {
    restricted_store(m, &frozen_store(m), &EVANESCENT)
}

fn assert_equal(what: &str, c: &store_support::values::Comparison, min_nonzero: usize) {
    assert!(
        c.failures.is_empty(),
        "{what}: {} failures of {} comparisons: {:#?}",
        c.failures.len(),
        c.compared(),
        &c.failures[..c.failures.len().min(12)]
    );
    assert!(
        c.nonzero() >= min_nonzero,
        "{what}: only {} non-zero comparisons ({:?})",
        c.nonzero(),
        c.per_operator
    );
}

#[test]
fn hatted_evanescent_rules_equal_the_committed_file_by_value() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let store = evanescent_store(&m);
    let golden = json("golden/sm_one_family_bmhv.json.gz");
    let mut o = WriterOptions::couplings(&m);
    o.split_full_objects = true; // the frozen store is full minus barred
    let written = to_value(&write_model(&m, &store, &o).unwrap().document);
    let c = compare(&written, &golden, &scope(true)).unwrap();
    // every operator of the restricted store, on every group of the committed file it touches
    for op in ["Delta1", "bd_deltaS1", "bd_DeltaS1"] {
        assert!(
            c.per_operator.get(op).is_some_and(|x| x.1 > 0),
            "{op}: {:?}",
            c.per_operator
        );
    }
    assert_equal("hatted form", &c, 60);
}

#[test]
fn the_oracle_form_and_the_hatted_form_are_the_same_rules_by_value() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    // the same restricted store written in both forms: equal by value, and the
    // oracle form equals the committed file
    let m = model("sm_one_family");
    let store = evanescent_store(&m);
    let golden = json("golden/sm_one_family_bmhv.json.gz");
    let mut hatted = WriterOptions::couplings(&m);
    hatted.split_full_objects = true;
    let mut oracle = WriterOptions::couplings(&m);
    oracle.hatted_form = false;
    let a = to_value(&write_model(&m, &store, &hatted).unwrap().document);
    let b = to_value(&write_model(&m, &store, &oracle).unwrap().document);
    assert_equal(
        "hatted vs oracle form",
        &compare(&a, &b, &scope(false)).unwrap(),
        60,
    );
    assert_equal(
        "oracle form vs committed",
        &compare(&b, &golden, &scope(true)).unwrap(),
        60,
    );
}

#[test]
fn a_wrong_written_coefficient_is_caught_by_the_reader() {
    // negative controls of the reader: a coupling of the committed file scaled, a
    // hatted projector moved to the wrong side in the printed text
    let golden = json("golden/sm_one_family_bmhv.json.gz");
    let keep = |r: &Value| {
        matches!(r["operator"].as_str(), Some("Delta1" | "bd_deltaS1"))
            && r["particles"][0] == "gh_G"
    };
    let mut small = golden.clone();
    small["vertex_rules"] = Value::Array(
        golden["vertex_rules"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|r| keep(r))
            .cloned()
            .collect(),
    );
    let same = compare(&small, &golden, &scope(true)).unwrap();
    assert_equal("the file against itself", &same, 20);
    // a coupling times 2
    let mut scaled = small.clone();
    let name = scaled["vertex_rules"][0]["couplings"][0][0]
        .as_str()
        .unwrap()
        .to_owned();
    for c in scaled["couplings"].as_array_mut().unwrap() {
        if c["name"] == name.as_str() {
            let e = c["expression"].as_str().unwrap().to_owned();
            c["expression"] = Value::String(format!("2*({e})"));
            c.as_object_mut().unwrap().remove("laurent");
        }
    }
    assert!(
        !compare(&scaled, &golden, &scope(true))
            .unwrap()
            .failures
            .is_empty()
    );
    // ProjP Gamma(Hat) -> ProjM Gamma(Hat) (the Dirac mutation, in the text)
    let mut moved = small.clone();
    let mut changed = 0;
    for l in moved["lorentz_structures"].as_array_mut().unwrap() {
        let s = l["structure"].as_str().unwrap().to_owned();
        if s.starts_with("ProjP(") && s.contains("Gamma(Hat(") {
            l["structure"] = Value::String(s.replacen("ProjP(", "ProjM(", 1));
            changed += 1;
        }
    }
    assert!(changed > 0);
    let c = compare(&moved, &golden, &scope(true)).unwrap();
    assert!(!c.failures.is_empty(), "{:?}", c.per_operator);
    assert!(
        c.failures.iter().all(|f| !f.starts_with("D = 4")),
        "a hatted error is invisible in D = 4: {:?}",
        c.failures
    );
}

/// The classes of the parameter-form test: a quark-gluon vertex with its
/// quadratic forms, the gluon two- and three-point functions, the ghost class
/// of `Delta1`. The `bd_` images are left out: restricted to classes they are
/// not `b_d` of the restricted sources (the parameter form refuses that).
const PARAMETER_CLASSES: [&[&str]; 5] = [
    &["G", "G"],
    &["G", "G", "G"],
    &["Q", "Qbar"],
    &["G", "Q", "Qbar"],
    &["gh_G", "Q", "Qbar"],
];

fn parameter_store(m: &Model) -> OrderStore {
    let r = restricted_store(m, &frozen_store(m), &PARAMETER_CLASSES);
    let mut out = OrderStore::new(r.model(), r.target()).unwrap();
    for e in r.entries().iter().filter(|e| !e.name.starts_with("bd_")) {
        out.add(e.clone()).unwrap();
    }
    out
}

/// The DEDICATED plant of the parameter-identity fix (`writer/params.rs`). Two coefficient parameters with ONE basis
/// label are two parts: two candidates, each of its own identity (the parameter's name with the label), registered,
/// decided and recorded; the decision of ONE of them withheld (a silent drop, `plant_skip`: registered, never
/// recorded, never kept) is refused naming that part. (A withheld record of a part decided non-zero and kept is no
/// plant: a kept candidate needs no record at a discard.) With the label alone as the identity (before the fix) both
/// parts were one identity: `DuplicateEvidence` on the honest writing.
#[test]
fn two_coefficient_parameters_with_one_basis_label_are_two_parts() {
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let store = parameter_store(&m);
    let oracle = json("orders/writer_parameters_one_family.json.gz");
    let mut params = WriterOptions::feynman_gauge(&m);
    params.split_full_objects = true;
    params.bases = Some(bases_of(&m, &oracle));
    let w = write_model(&m, &store, &params).unwrap_or_else(|e| {
        panic!("the parameter form (two parts of one label must be two identities): {e}")
    });
    // the part candidates: key `<entry>|<Laurent key>|part <parameter> (<label>)`
    type ByLabel<'a> = std::collections::BTreeMap<
        (Vec<String>, String, String),
        Vec<(String, &'a feynkit_renorm::certificate::Identity)>,
    >;
    let mut by_label: ByLabel<'_> = std::collections::BTreeMap::new();
    for r in &w.certificate.records {
        if r.identity.boundary != feynkit_renorm::certificate::Boundary::WriterGroupZero {
            continue;
        }
        if let Some((head, part)) = r.identity.key.split_once("|part ")
            && let Some((parameter, label)) = part.split_once(" (")
        {
            by_label
                .entry((r.identity.class.clone(), head.to_owned(), label.to_owned()))
                .or_default()
                .push((parameter.to_owned(), &r.identity));
        }
    }
    let ((class, head, label), shared) = by_label
        .iter()
        .find(|(_, v)| v.len() >= 2)
        .expect("two coefficient parameters with one basis label in one rule");
    let names: std::collections::BTreeSet<&String> = shared.iter().map(|(p, _)| p).collect();
    assert_eq!(
        names.len(),
        shared.len(),
        "{class:?} {head} ({label}: {names:?})"
    );
    let ids: std::collections::BTreeSet<_> = shared.iter().map(|(_, i)| *i).collect();
    assert_eq!(ids.len(), shared.len(), "one identity per part");
    // the plant: the decision of ONE of the two parts withheld (the other part decided as before)
    let (parameter, identity) = &shared[0];
    feynkit_renorm::certificate::plant_skip((*identity).clone());
    let err = write_model(&m, &store, &params)
        .map(|_| ())
        .err()
        .map(|e| e.to_string())
        .unwrap_or_else(|| "ACCEPTED: a part's decision withheld went unnoticed".into());
    feynkit_renorm::certificate::plant_clear();
    assert!(
        err.contains("UnaccountedDecision") && err.contains(&format!("part {parameter} (")),
        "{parameter}: {err}"
    );
    let (other, _) = &shared[1];
    assert!(!err.contains(&format!("part {other} (")), "{other}: {err}");
}

/// The honest side of the filter: with SU(2) in components (the one-family model's native colour is SU(3)), the
/// components of the Q Qbar classes off the SU(2) diagonal vanish exactly. Each such candidate is an obligation
/// registered BEFORE the filter and witnessed exactly (the exact zero form as its operand, replayed by the gate),
/// never dropped unregistered. Its plant (a live candidate read as erased) is
/// `writer_certificate.rs::a_live_candidate_erased_by_the_filter_is_refused`.
#[test]
fn the_exact_erasures_of_the_components_are_witnessed_exactly() {
    use feynkit_renorm::certificate::{self, Boundary, Evidence, Verdict};
    certificate::set_producer_fields(&certificate::engine_and_fit_window(0).unwrap());
    let m = model("sm_one_family");
    let store = parameter_store(&m);
    let w = write_model(&m, &store, &coupling_options(&m)).expect("written");
    let zero = certificate::sha256_hex(certificate::EXACT_ZERO_TEXT.as_bytes());
    let exact: Vec<_> = w
        .certificate
        .records
        .iter()
        .filter(|r| {
            r.identity.boundary == Boundary::WriterNonzero
                && matches!(r.evidence, Evidence::Exact { .. })
        })
        .collect();
    let rules = exact
        .iter()
        .filter(|r| !r.identity.key.contains("|cell|"))
        .count();
    assert!(
        rules > 0,
        "the exact erasures of the rules at their components are witnessed ({} records)",
        exact.len()
    );
    for r in &exact {
        assert!(
            r.verdict == Verdict::Holds && r.operand.as_ref().is_some_and(|o| o.sha256 == zero),
            "{:?}: {:?}",
            r.identity,
            r.verdict
        );
    }
    let q: Vec<_> = exact
        .iter()
        .filter(|r| r.identity.class.iter().any(|f| f == "Q"))
        .collect();
    assert!(
        !q.is_empty(),
        "an erasure of a Q Qbar class off the SU(2) diagonal"
    );
}

#[test]
fn the_parameter_form_equals_the_coupling_form_by_value() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let store = parameter_store(&m);
    let golden = json("golden/sm_one_family_bmhv.json.gz");
    let oracle = json("orders/writer_parameters_one_family.json.gz");
    let mut couplings = WriterOptions::couplings(&m);
    couplings.split_full_objects = true;
    let mut params = WriterOptions::feynman_gauge(&m);
    params.split_full_objects = true;
    assert!(
        params.coefficient_parameters,
        "the parameter form is the default"
    );
    params.bases = Some(bases_of(&m, &oracle));
    let a = to_value(&write_model(&m, &store, &params).unwrap().document);
    let b = to_value(&write_model(&m, &store, &couplings).unwrap().document);
    let internal = a["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|p| {
            let n = p["name"].as_str().unwrap();
            n.starts_with("deltaS1__") || n.starts_with("DeltaS1__")
        })
        .count();
    assert!(internal >= 4, "coefficient parameters written: {internal}");
    // the names depend on the basis: the file records which one
    let names = &a["extensions"]["hepkit_renorm"]["lagrangian"]["names"];
    assert!(
        names["0"].as_str().unwrap().starts_with("pinned"),
        "{names}"
    );
    let c = compare(&a, &b, &scope(false)).unwrap();
    for op in ["deltaS1", "DeltaS1", "Delta1"] {
        assert!(
            c.per_operator.get(op).is_some_and(|x| x.1 > 0),
            "{op}: {:?}",
            c.per_operator
        );
    }
    assert_equal("parameter form vs coupling form", &c, 30);
    assert_equal(
        "parameter form vs committed",
        &compare(&a, &golden, &scope(true)).unwrap(),
        30,
    );
}

/// A group whose couplings vanish at the coefficients of the store entry is
/// not written in the parameter form (the oracle drops it): `deltaS1` on the
/// class `W W W W` of the one-family store has three such rules
/// (`deltaS1_W<i>_W<i>_W<i>_W<i>`); the rule heads equal the oracle's file.
#[test]
fn a_group_that_vanishes_at_the_coefficients_is_not_written() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let r = restricted_store(&m, &frozen_store(&m), &[&["W", "W", "W", "W"]]);
    let mut store = OrderStore::new(r.model(), r.target()).unwrap();
    for e in r.entries().iter().filter(|e| !e.name.starts_with("bd_")) {
        store.add(e.clone()).unwrap();
    }
    let oracle = json("orders/writer_parameters_one_family.json.gz");
    let a = to_value(
        &write_model(&m, &store, &parameter_options(&m, &oracle))
            .unwrap()
            .document,
    );
    let heads = |d: &Value| -> std::collections::BTreeSet<String> {
        d["vertex_rules"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|r| {
                let p = r["particles"].as_array().unwrap();
                ["deltaS1", "DeltaS1"].contains(&r["operator"].as_str().unwrap())
                    && p.len() == 4
                    && p.iter().all(|x| x.as_str().unwrap().starts_with('W'))
            })
            .map(|r| format!("{} {} {}", r["name"], r["operator"], r["particles"]))
            .collect()
    };
    let ours = heads(&a);
    assert!(ours.len() >= 3, "{ours:?}");
    assert_eq!(ours, heads(&oracle));
}

// ------------------------------------------------------------------------------------------ guards of the parameter form

fn parameter_options(m: &Model, oracle: &Value) -> WriterOptions {
    let mut o = WriterOptions::feynman_gauge(m);
    o.split_full_objects = true;
    o.bases = Some(bases_of(m, oracle));
    o
}

fn coupling_options(m: &Model) -> WriterOptions {
    let mut o = WriterOptions::couplings(m);
    o.split_full_objects = true;
    o
}

/// A store with one entry replaced.
fn replaced(store: &OrderStore, name: &str, f: impl Fn(&StoreEntry) -> StoreEntry) -> OrderStore {
    let mut out = OrderStore::new(store.model(), store.target()).unwrap();
    for e in store.entries() {
        out.add(if e.name == name { f(e) } else { e.clone() })
            .unwrap();
    }
    out
}

fn scaled_entry(m: &Model, e: &StoreEntry, by: &Atom) -> StoreEntry {
    let mut e = e.clone();
    for f in e.laurent.values_mut() {
        *f = LocalFunctional::integrate(f.density().scale(m.fields(), by).unwrap()).unwrap();
    }
    e
}

/// The gluon two-point store with its `bd_` entries made exactly `b_d` of
/// their (restricted) sources, the stored form of the frozen `bd_` entries kept.
fn bd_store(m: &Model) -> OrderStore {
    bd_store_on(m, &[&["G", "G"]])
}

/// The one-family store restricted to `classes` with its `bd_` entries made exactly `b_d` of their (restricted)
/// sources, the stored form of the frozen `bd_` entries kept.
fn bd_store_on(m: &Model, classes: &[&[&str]]) -> OrderStore {
    let fields = m.fields();
    let frozen = frozen_store(m);
    let base = restricted_store(m, &frozen, classes);
    let brst = feynkit_renorm::brst::Brst::new(m);
    let bd = brst.b_d().unwrap();
    let mut out = OrderStore::new(base.model(), base.target()).unwrap();
    for e in base.entries().iter().filter(|e| !e.name.starts_with("bd_")) {
        out.add(e.clone()).unwrap();
    }
    for name in ["bd_deltaS1", "bd_DeltaS1"] {
        // a source left empty by the restriction has no image
        let Some(source) = base.entry(&name[3..]) else {
            continue;
        };
        let mut e = frozen.entry(name).unwrap().clone();
        e.laurent = source
            .laurent
            .iter()
            .map(|(k, f)| {
                (
                    *k,
                    LocalFunctional::integrate(bd.apply(fields, f.density()).unwrap()).unwrap(),
                )
            })
            .collect();
        out.add(e).unwrap();
    }
    out
}

#[test]
fn bd_entries_are_written_through_their_source_and_a_wrong_one_is_refused() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let store = bd_store(&m);
    let oracle = json("orders/writer_parameters_one_family.json.gz");
    let a = to_value(
        &write_model(&m, &store, &parameter_options(&m, &oracle))
            .unwrap()
            .document,
    );
    let b = to_value(
        &write_model(&m, &store, &coupling_options(&m))
            .unwrap()
            .document,
    );
    let c = compare(&a, &b, &scope(false)).unwrap();
    assert!(
        c.per_operator.get("bd_deltaS1").is_some_and(|x| x.1 > 0),
        "{:?}",
        c.per_operator
    );
    assert_equal("bd_ through the source's parameters", &c, 10);
    // a bd_ entry that is not b_d of its source is refused, never written through its parameters
    let wrong = replaced(&store, "bd_deltaS1", |e| scaled_entry(&m, e, &Atom::num(2)));
    let err = write_model(&m, &wrong, &parameter_options(&m, &oracle))
        .unwrap_err()
        .to_string();
    assert!(err.contains("is not that of b_d deltaS1"), "{err}");
}

/// In the parameter form, the rule of the ghost-one class `G G G G gh_G` of `bd_deltaS1` at its pole `(0, -1)`
/// vanishes because EVERY part (one per coefficient parameter of the source) is dropped by its own `WriterGroupZero`
/// record. The rule's exact witness is bound to the RECOMPUTED residual, the zero form. (a) The honest writing passes
/// the gate, and the case is reached: the rule's record is exact, holds, with the zero form as its operand, and each
/// of its parts has its own record that holds. (b) The same writing with ONE part's decision withheld (`plant_skip`:
/// registered, never recorded) is refused naming that part. Plant (c), the check on an exact record whose operand is
/// not the zero form: `tests/certificate.rs::a_residual_proportional_to_the_first_prime_is_not_a_zero`.
#[test]
fn a_rule_whose_every_part_is_dropped_is_witnessed_by_its_recomputed_residual() {
    use feynkit_renorm::certificate::{self, Boundary, Evidence, Verdict};
    certificate::set_producer_fields(&certificate::engine_and_fit_window(0).unwrap());
    let m = model("sm_one_family");
    let store = bd_store_on(&m, &[&["G", "G", "G", "G"]]);
    let oracle = json("orders/writer_parameters_one_family.json.gz");
    let params = parameter_options(&m, &oracle);
    let w = write_model(&m, &store, &params)
        .unwrap_or_else(|e| panic!("(a) the honest all-parts-erased writing: {e}"));
    let zero = certificate::sha256_hex(certificate::EXACT_ZERO_TEXT.as_bytes());
    let class = |c: &[String]| {
        let mut v = c.to_vec();
        v.sort();
        v == ["G", "G", "G", "G", "gh_G"]
    };
    let key = "bd_deltaS1|(0, -1)";
    let ours: Vec<_> = w
        .certificate
        .records
        .iter()
        .filter(|r| r.identity.boundary == Boundary::WriterGroupZero && class(&r.identity.class))
        .collect();
    let rule: Vec<_> = ours.iter().filter(|r| r.identity.key == key).collect();
    assert_eq!(rule.len(), 1, "(a) the rule's one record: {ours:?}");
    assert!(
        matches!(rule[0].evidence, Evidence::Exact { .. })
            && rule[0].verdict == Verdict::Holds
            && rule[0].operand.as_ref().is_some_and(|o| o.sha256 == zero),
        "(a) the rule's record is exact on the zero form: {:?}",
        rule[0]
    );
    let parts: Vec<_> = ours
        .iter()
        .filter(|r| r.identity.key.starts_with(&format!("{key}|part ")))
        .collect();
    assert!(
        !parts.is_empty(),
        "(a) the case is reached: the rule's value has parts, each dropped by its own record: {ours:?}"
    );
    for p in &parts {
        assert!(
            p.verdict == Verdict::Holds && !matches!(p.evidence, Evidence::Exact { .. }),
            "(a) a part's own decision holds in the fields: {p:?}"
        );
    }
    // (b) ONE part's decision withheld
    let withheld = parts[0].identity.clone();
    let part = withheld.key[key.len() + 1..].to_owned();
    certificate::plant_skip(withheld);
    let err = write_model(&m, &store, &params)
        .map(|_| ())
        .err()
        .map(|e| e.to_string())
        .unwrap_or_else(|| "ACCEPTED: a part's decision withheld went unnoticed".into());
    certificate::plant_clear();
    assert!(
        err.contains("UnaccountedDecision") && err.contains(&part),
        "(b) {part}: {err}"
    );
}

#[test]
fn a_ghost_zero_entry_that_is_not_hermitian_is_refused() {
    let m = model("sm_one_family");
    let store = parameter_store(&m);
    let oracle = json("orders/writer_parameters_one_family.json.gz");
    let wrong = replaced(&store, "DeltaS1", |e| scaled_entry(&m, e, &Atom::i()));
    let err = write_model(&m, &wrong, &parameter_options(&m, &oracle))
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("DeltaS1") && err.contains("not hermitian"),
        "{err}"
    );
}

/// A basis record named `name` with the definition of the oracle's element `of`.
fn record(name: &str, of: &str) -> BasisRecord {
    let doc = json("bases/sm_one_family_all_order_g0.json.gz");
    let e = doc["elements"]
        .as_array()
        .unwrap()
        .iter()
        .find(|e| e["name"] == of)
        .expect(of);
    BasisRecord::new(
        name,
        e["density"].as_str().unwrap(),
        0,
        e["form"].as_str().unwrap(),
        e["hermiticity"].as_str().unwrap(),
        e["sterile"]
            .as_array()
            .unwrap()
            .first()
            .and_then(|x| x.as_str()),
        &[],
    )
    .unwrap()
}

const GG: [&str; 9] = [
    "G_G_b1", "G_G_b2", "G_G_b3", "G_G_e1", "G_G_e2", "G_G_e3", "G_G_e4", "G_G_e5", "G_G_e6",
];

/// A target-2 store: the tree's two-point part and `DeltaS2 = 3/7 G_G_b1 - 2 G_G_b2`
/// stored with that decomposition on basis records whose definitions are
/// those of `defs` (the oracle's for `["G_G_b1", "G_G_b2"]`).
fn decomposed_store(m: &Model, defs: [&str; 2]) -> OrderStore {
    let fields = m.fields();
    let (r1, r2) = (record("G_G_b1", defs[0]), record("G_G_b2", defs[1]));
    let f = |r: &BasisRecord, c: i64, d: i64| {
        r.functional(fields)
            .unwrap()
            .density()
            .scale(fields, &(Atom::num(c) / Atom::num(d)))
            .unwrap()
    };
    // the value carries the loop factor (16 pi^2)^-2, the coordinates are in loop-factor units
    let units = (Atom::num(16) * Atom::var(symbolica::atom::Symbol::PI).pow(Atom::num(2)))
        .pow(Atom::num(-2));
    let total = LocalFunctional::integrate(
        (&f(&r1, 3, 7) + &f(&r2, -2, 1))
            .scale(fields, &units)
            .unwrap(),
    )
    .unwrap();
    let mut e = StoreEntry::new("DeltaS2", 2, Role::CtFinite, [((0, 0), total)], "").unwrap();
    e.coefficients = Some(
        [(
            (0, 0),
            [
                ("G_G_b1".to_owned(), "3/7".to_owned()),
                ("G_G_b2".to_owned(), "-2".to_owned()),
            ]
            .into(),
        )]
        .into(),
    );
    let mut store = OrderStore::new(m.name(), 2).unwrap();
    store.add_basis(r1, fields).unwrap();
    store.add_basis(r2, fields).unwrap();
    let tree = restricted_store(m, &frozen_store(m), &[]);
    store.add(tree.entry("S0").unwrap().clone()).unwrap();
    store.add(e).unwrap();
    store
}

#[test]
fn a_stored_decomposition_is_the_writers_coordinates() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = model("sm_one_family");
    let names: Vec<String> = GG.iter().map(|x| (*x).to_owned()).collect();
    let mut o = WriterOptions::feynman_gauge(&m);
    o.split_full_objects = true;
    o.bases = Some(
        [(
            0,
            std::sync::Arc::new(store_support::oracle_basis(&m, 0, Some(&names))),
        )]
        .into(),
    );
    // the oracle's definitions: written, and equal to the coupling form by value
    let right = decomposed_store(&m, ["G_G_b1", "G_G_b2"]);
    let a = to_value(&write_model(&m, &right, &o).unwrap().document);
    let b = to_value(
        &write_model(&m, &right, &coupling_options(&m))
            .unwrap()
            .document,
    );
    let c = compare(&a, &b, &scope(false)).unwrap();
    assert!(
        c.per_operator.get("DeltaS2").is_some_and(|x| x.1 > 0),
        "{:?}",
        c.per_operator
    );
    assert_equal("a decomposed DeltaS2", &c, 6);
    // records with the definitions swapped: the store is consistent with its own
    // records, but its coordinates are not the writer's on the pinned basis
    let swapped = decomposed_store(&m, ["G_G_b2", "G_G_b1"]);
    swapped
        .check_decompositions(&m, &feynkit_renorm::store::DECOMPOSITION_DIMENSIONS)
        .unwrap();
    let err = write_model(&m, &swapped, &o).unwrap_err().to_string();
    assert!(err.contains("stored coordinate of G_G_b"), "{err}");
}

#[test]
fn the_remainders_of_the_insertion_model_carry_their_marker_order() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    // the order-2 store on the gluon two-point class, insertion model, both forms
    let m = model("sm_one_family");
    let full = restricted_store(&m, &order_two_store(&m), &[&["G", "G"]]);
    assert!(full.entry("E2").is_some());
    let files = json("orders/writer_order2.json.gz")["files"].clone();
    // a non-zero part eta^n, n >= 1, of a remainder is refused by name in the parameter form (the
    // coupling form of eta is pending)
    let err = insertion_model(
        &m,
        &full,
        &parameter_options(&m, &files["insertion_parameters"]),
    )
    .unwrap_err()
    .to_string();
    assert!(
        err.contains("a part eta^1 of a remainder is not written"),
        "{err}"
    );
    // the same store without its eta^n (n >= 1) parts: markers and values
    let mut store = OrderStore::new(full.model(), full.target()).unwrap();
    for b in full.basis() {
        store.add_basis(b.clone(), m.fields()).unwrap();
    }
    for e in full.entries() {
        let mut e = e.clone();
        if e.bookkeeping == feynkit_renorm::store::Bookkeeping::B && e.vertex {
            e.laurent.retain(|k, _| k.0 == 0);
        }
        if let Some(cs) = full.remainder_classes().get(&e.name) {
            let name = e.name.clone();
            store.add(e).unwrap();
            store.record_classes(&name, cs, m.fields()).unwrap();
        } else {
            store.add(e).unwrap();
        }
    }
    let a = to_value(
        &insertion_model(
            &m,
            &store,
            &parameter_options(&m, &files["insertion_parameters"]),
        )
        .unwrap()
        .document,
    );
    let b = to_value(
        &insertion_model(&m, &store, &coupling_options(&m))
            .unwrap()
            .document,
    );
    let couplings: std::collections::HashMap<&str, &Value> = a["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| (c["name"].as_str().unwrap(), c))
        .collect();
    let mut remainder_cells = 0;
    for r in a["vertex_rules"].as_array().unwrap() {
        if r["operator"] != "E2" {
            continue;
        }
        for g in r["couplings"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|row| row.as_array().unwrap())
        {
            let Some(g) = g.as_str() else { continue };
            let orders = couplings[g]["orders"].to_string();
            assert!(orders.contains("\"REMB\""), "{}: {g} {orders}", r["name"]);
            remainder_cells += 1;
        }
    }
    assert!(remainder_cells > 0, "E2 rules written");
    assert_equal(
        "insertion model, both forms",
        &compare(&a, &b, &scope(false)).unwrap(),
        4,
    );
}

// ------------------------------------------------------------------------------- the Python package's test of the same

/// `f` with the coupling `g_s` set to `value`, times `16 pi^2` (loop-factor units).
fn at_coupling(m: &Model, f: &LocalFunctional, value: i64) -> feynkit_renorm::functional::Density {
    let expr = f.density().expression();
    let g = expr
        .get_all_symbols(false)
        .into_iter()
        .find(|s| s.get_name().rsplit("::").next() == Some("g_s"))
        .expect("the coupling g_s in the stored coefficient");
    let sixteen_pi2 = Atom::num(16) * Atom::var(symbolica::atom::Symbol::PI).pow(Atom::num(2));
    let e = expr
        .replace(Atom::var(g).to_pattern())
        .with(Atom::num(value).to_pattern())
        * sixteen_pi2;
    feynkit_renorm::functional::Density::from_expression(m.fields(), &e).unwrap()
}

/// The antighost rule as a stand-in for the order-l driver's: every key of a B* vertex entry
/// continued in `src_A~` (`shift_gauge_sources`), no record.
struct Shift;

impl feynkit_renorm::writer::AntighostRule for Shift {
    fn identity(&self) -> String {
        "Shift (test)".into()
    }

    fn images(
        &self,
        m: &Model,
        entry: &StoreEntry,
    ) -> Result<(StoreEntry, Option<Json>), feynkit_renorm::writer::WriterError> {
        let mut e = entry.clone();
        for f in e.laurent.values_mut() {
            *f = feynkit_renorm::store::shift_gauge_sources(m, f)?;
        }
        Ok((e, None))
    }
}

/// As the Python package tests it: the auxiliary entry `deltaS1_eta` of a
/// non-abelian target-2 store has a part on a gauge-source class, stored
/// without its antighost class, while every all-order basis element carries its
/// `src_A~` image; the parameter form (the default) refused it. The writer now
/// decomposes an auxiliary bookkeeping-B* entry continued in `src_A~`. Chiral
/// SU(2), the synthetic order-1 store of the Python test (`written/su2`,
/// provenance there): both models in both forms are written; the coordinate the
/// document holds, times the basis element, equals the stored coefficient
/// continued in `src_A~` BY VALUE (`g_s = 7`, zero test in `D = 4, 6, 8`), and
/// differs from the stored coefficient.
#[test]
fn an_auxiliary_remainder_entry_is_decomposed_in_the_shifted_source() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let m = Model::from_toml(&store_support::text("written/su2/chiral_su2.toml"))
        .expect("chiral SU(2)");
    let store = OrderStore::from_json(
        &m,
        &store_support::text("written/su2/chiral_su2_target2_store.json.gz"),
    )
    .expect("the synthetic store");
    let mut params = WriterOptions::feynman_gauge(&m);
    params.split_full_objects = true;
    let mut couplings = WriterOptions::couplings(&m);
    couplings.split_full_objects = true;
    let mut written = Vec::new();
    for o in [&mut params, &mut couplings] {
        let w = write_model(&m, &store, o).unwrap_or_else(|e| panic!("physical: {e}"));
        o.antighost = Some(std::sync::Arc::new(Shift));
        let i = insertion_model(&m, &store, o).unwrap_or_else(|e| panic!("insertion: {e}"));
        written.push((to_value(&w.document), to_value(&i.document)));
    }
    let (doc, ins) = &written[0];
    let coords = &doc["extensions"]["hepkit_renorm"]["auxiliary"]["deltaS1_eta"]["coefficients"];
    assert_eq!(
        coords,
        &ins["extensions"]["hepkit_renorm"]["auxiliary"]["deltaS1_eta"]["coefficients"]
    );
    let per = coords.as_object().expect("coordinates of deltaS1_eta");
    assert_eq!(
        per.keys().collect::<Vec<_>>(),
        ["gh_G_src_G_b1"],
        "{coords}"
    );
    let keyed = per["gh_G_src_G_b1"].as_object().unwrap();
    assert_eq!(keyed.keys().collect::<Vec<_>>(), ["t1em1"], "{coords}");
    let c = keyed["t1em1"].as_str().unwrap();
    let c7 = symbolica::parse!(&c.replace("g_s", "(7)")).expand();
    assert_eq!(c7, Atom::num(49), "coordinate {c}");
    // by value: 49 Q (the element with its antighost image) equals the stored
    // coefficient continued in src_A~ at g_s = 7, and not the stored one
    let basis = feynkit_renorm::bases::all_order_basis(&m, 0).unwrap();
    let q = &basis
        .elements
        .iter()
        .find(|e| e.name == "gh_G_src_G_b1")
        .expect("the element")
        .functional;
    let fields = m.fields();
    let has_agh = |f: &LocalFunctional| {
        f.leg_classes(fields)
            .unwrap()
            .iter()
            .any(|c| c.iter().any(|x| x == "agh_G"))
    };
    let stored = &store.entry("deltaS1_eta").unwrap().laurent[&(1, -1)];
    assert!(has_agh(q) && !has_agh(stored));
    let continued = feynkit_renorm::store::shift_gauge_sources(&m, stored).unwrap();
    let q49 = q.density().scale(fields, &Atom::num(49)).unwrap();
    let field = feynkit_renorm::exact::PrimeField::standard();
    let zero = |d: feynkit_renorm::functional::Density| {
        feynkit_renorm::fingerprint::is_zero(
            &m,
            &LocalFunctional::integrate(d).unwrap(),
            field.clone(),
            &DIMS,
            3,
        )
        .unwrap()
    };
    assert!(zero(&at_coupling(&m, &continued, 7) - &q49));
    assert!(!zero(&at_coupling(&m, stored, 7) - &q49));
}

/// The FINAL matrix is reconciled with the expected contributions by exact value. PLANTS (b) a null and (c) a wrong
/// coupling (another coupling of the document, of another expression) in one of two written cells of a final rule
/// (`certificate::plant_final_cell`: the first written cell of the first rule with two written cells, after the
/// minimisation, before the gate, which verifies records and reads no cell), on the one-family store of the four-gluon
/// class (`G G G G`: its rules carry several colour structures) in the parameter form: each is refused
/// `UnreconciledContribution` naming that rule; the unplanted writing passes. Plant (a), a contribution lost at an
/// occupied cell:
/// `tests/writer_certificate.rs::a_contribution_lost_at_an_occupied_cell_is_refused_by_the_reconciliation`.
#[test]
fn a_null_or_wrong_coupling_in_one_of_two_final_cells_is_refused_by_the_reconciliation() {
    use feynkit_renorm::{certificate, store::json::Json};
    certificate::set_producer_fields(&certificate::engine_and_fit_window(0).unwrap());
    let m = model("sm_one_family");
    let store = bd_store_on(&m, &[&["G", "G", "G", "G"]]);
    let oracle = json("orders/writer_parameters_one_family.json.gz");
    let params = parameter_options(&m, &oracle);
    let honest =
        write_model(&m, &store, &params).unwrap_or_else(|e| panic!("the honest writing: {e}"));
    let rules = match honest.document.get("vertex_rules") {
        Some(Json::Array(rs)) => rs.clone(),
        other => panic!("the final rules: {other:?}"),
    };
    let written = |r: &Json| -> usize {
        match r.get("couplings") {
            Some(Json::Array(rows)) => rows
                .iter()
                .map(|row| match row {
                    Json::Array(row) => row.iter().filter(|g| matches!(g, Json::Str(_))).count(),
                    _ => 0,
                })
                .sum(),
            _ => 0,
        }
    };
    let name = |r: &Json| match r.get("name") {
        Some(Json::Str(n)) => n.clone(),
        other => format!("{other:?}"),
    };
    let two = rules
        .iter()
        .find(|r| written(r) >= 2)
        .map(name)
        .unwrap_or_else(|| {
            panic!(
                "a final rule with two written cells: {:?}",
                rules
                    .iter()
                    .map(|r| (name(r), written(r)))
                    .collect::<Vec<_>>()
            )
        });
    for (wrong, what) in [(false, "(b) a null cell"), (true, "(c) a wrong coupling")] {
        certificate::plant_final_cell(wrong);
        let err = write_model(&m, &store, &params)
            .map(|_| ())
            .err()
            .map(|e| e.to_string())
            .unwrap_or_else(|| format!("ACCEPTED: {what} went unnoticed"));
        certificate::plant_clear();
        assert!(
            err.contains("UnreconciledContribution")
                && err.contains(&format!("the rule {two} "))
                && err.contains("is not the sum of its expected contributions"),
            "{what} in the final rule {two}: {err}"
        );
    }
    write_model(&m, &store, &params).expect("the unplanted writing passes");
}
