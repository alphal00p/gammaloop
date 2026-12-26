//! The comparison tool for the `sm_ng` stores: the self-test on the in-repo one-family T2 store and the three-family
//! store (every plant gives exactly its refusal), the decoder on hand-made terms, the key table, and the per-class
//! decision (the planted disagreement of the two criteria).

use std::collections::BTreeMap;
use std::io::Read;

use feynkit_renorm::fields::Space;
use feynkit_renorm::flavour_words::FlavourFactor;
use feynkit_renorm::functional::{Monomial, Occurrence, fresh, heads, parameter};
use feynkit_renorm::ng_compare::{self, FlavourDecoder, Ledger, fixtures};
use feynkit_renorm::spec::Model;
use feynkit_renorm::store::OrderStore;
use symbolica::atom::{Atom, AtomCore, FunctionBuilder};

fn fixture(rel: &str) -> String {
    let path = format!("{}/tests/fixtures/{rel}", env!("CARGO_MANIFEST_DIR"));
    let bytes = std::fs::read(&path).expect("fixture");
    let mut s = String::new();
    flate2::read::GzDecoder::new(&bytes[..]).read_to_string(&mut s).expect("gzip");
    s
}

/// The self-test runs every plant of the order and evaluates by value: over a minute, so in the crate's `slow::`
/// convention (the gate runs it with `--ignore-default-filter`).
mod slow {
    use super::*;

    #[test]
    fn selftest_on_the_in_repo_stores() {
        let one = Model::builtin("sm_one_family").unwrap();
        let sm = Model::builtin("sm").unwrap();
        let pin = OrderStore::from_json(&one, &fixture("order_loop/sm_loop_store_T2.json.gz")).unwrap();
        let three = OrderStore::from_json(&sm, &fixture("golden/sm_store.json.gz")).unwrap();
        let ledger = Ledger::Declared("in-repo fixture sm_loop_store_T2: every class computed".into());
        let cases = fixtures::selftest(&pin, None, vec![ledger], &three).unwrap();
        let mut bad = Vec::new();
        for c in &cases {
            println!("{} {} expected={:?} got={:?} {}", if c.ok() { "OK  " } else { "FAIL" }, c.domain, c.expected, c.got, c.name);
            if !c.ok() {
                bad.push(format!("{}: expected {:?}, got {:?}: {}", c.name, c.expected, c.got, c.verdict));
            }
        }
        assert!(bad.is_empty(), "{bad:#?}");
        // the verdict carries the digests and the two verification fields (below 2^30)
        let v = &cases[0].verdict;
        assert!(v["digests"]["A"]["store_sha256"].as_str().is_some_and(|s| s.len() == 64));
        let fields: Vec<u64> = v["prime_fields"].as_array().unwrap().iter().map(|x| x.as_u64().unwrap()).collect();
        assert!(fields.len() == 2 && fields.iter().all(|p| *p < 1 << 30));
        // the four antisymmetric gauge classes are compared and equal (by value where their forms differ)
        let f5 = cases.iter().find(|c| c.name.starts_with("D2: c -> (4 N_g - 11) c")).expect("the F5 case");
        assert_eq!(f5.verdict["pass"], serde_json::json!(true), "{}", f5.verdict);
        let by_value: Vec<String> = f5.verdict["by_value"].as_array().unwrap().iter().map(|x| x.as_str().unwrap().to_owned()).collect();
        for class in ["class G G G:", "class W W W:", "class G G G G:", "class W W W W:"] {
            assert!(by_value.iter().any(|b| b.contains(class)), "{class} not decided by value: {by_value:?}");
        }
        // every refusal of a comparison is planted (the disagreement of the criteria below)
        let planted: std::collections::BTreeSet<&str> = cases.iter().filter_map(|c| c.expected).collect();
        for name in [
            ng_compare::ENTRY_MISSING,
            ng_compare::ENTRY_METADATA,
            ng_compare::WINDOW_DIFFERS,
            ng_compare::KEY_MISSING,
            ng_compare::KEY_UNEXPECTED,
            ng_compare::FLAVOUR_SPLIT,
            ng_compare::CLASS_OUTSIDE,
            ng_compare::LEDGER,
            ng_compare::CLASS_ONE_SIDED,
            ng_compare::VALUE_DIFFERS,
            ng_compare::NOT_EXACT,
            ng_compare::INPUT,
        ] {
            assert!(planted.contains(name), "{name} is not planted");
        }
        // A provenance that names another store as `lifted_from_sha256` admits no absent key; the store with a zero
        // key omitted is refused exactly as the same store without that provenance (same side label)
        let strict = cases.iter().find(|c| c.name.starts_with("D1: the zero key") && c.name.ends_with("omitted (strict)"));
        let prov = cases.iter().find(|c| c.name.starts_with("D1: the zero key") && c.name.contains("provenance lifted_from_sha256"));
        let (strict, prov) = (strict.expect("the strict zero-key case"), prov.expect("plant 1"));
        assert!(matches!(prov.expected, Some(n) if n == ng_compare::KEY_MISSING || n == ng_compare::WINDOW_DIFFERS), "{:?}", prov.expected);
        assert_eq!(prov.expected, strict.expected);
        assert!(prov.ok() && strict.ok(), "{}\n{}", prov.verdict, strict.verdict);
        for field in ["pass", "refusal", "failures_total", "failures", "stages", "counts", "declared"] {
            assert_eq!(prov.verdict[field], strict.verdict[field], "plant 1: {field} differs from the strict case");
        }
        assert_ne!(prov.verdict["digests"], strict.verdict["digests"], "plant 1: the provenance is not in the store");
        // A NON-zero key of Lambda1 omitted, with the same provenance: `key_missing`, and nothing else
        let nonzero = cases.iter().find(|c| c.name.contains("non-zero key") && c.name.contains("provenance lifted_from_sha256"));
        let nonzero = nonzero.expect("plant 2");
        assert_eq!(nonzero.expected, Some(ng_compare::KEY_MISSING));
        assert!(nonzero.ok(), "{}", nonzero.verdict);
    }
}

/// The deleted option `--sparse-zero-keys` given to `compare` is refused BY NAME by the one option parser
/// (`cli_args`), exit 2, before any input is read: every other argument is a complete and valid `compare` call (the
/// in-repo stores and declared ledgers), and the option comes last, so no other check can refuse first.
#[test]
fn compare_refuses_the_deleted_option_by_name() {
    let store = format!("{}/tests/fixtures/order_loop/sm_loop_store_T2.json.gz", env!("CARGO_MANIFEST_DIR"));
    let flag = "--sparse-zero-keys".to_owned();
    let args: [&str; 12] = [
        "compare", "--domain", "d1", "--a", store.as_str(), "--b", store.as_str(), "--ledger-a", "declared:plant 3",
        "--ledger-b", "declared:plant 3", flag.as_str(),
    ];
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_feynkit-ng-compare")).args(args).output().unwrap();
    let (stdout, stderr) = (String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr));
    assert_eq!(o.status.code(), Some(2), "stdout {stdout}\nstderr {stderr}");
    assert!(stdout.is_empty(), "something ran before the refusal: {stdout}");
    let want = format!("feynkit-ng-compare: option {flag} is not an option of this subcommand: REFUSED (it would be accepted and ignored)");
    assert_eq!(stderr.lines().count(), 1, "{stderr}");
    assert!(stderr.starts_with(&want), "{stderr}");
    // the parser's own refusal of an unknown flag, by name (the same text without the binary)
    let e = feynkit_renorm::cli_args::Args::parse(std::slice::from_ref(&flag), &["no-restoring-metadata"], &["domain"]).unwrap_err();
    assert!(e.starts_with(&format!("option {flag} is not an option of this subcommand: REFUSED")), "{e}");
}

fn letter(ng: &Model, name: &str, row: &Atom, col: &Atom) -> Atom {
    FunctionBuilder::new(parameter(ng, name).unwrap()).add_arg(row.as_view()).add_arg(col.as_view()).finish()
}

/// `Qbar_a y_u(a, b) conj(y_u(c, b)) Q_c`: the chain `[y_u y_u^dag]_(0,0)` (conj(y(i, j)) = y^dag(j, i)).
#[test]
fn decoder_reads_a_chain_with_an_adjoint() {
    let ng = fixtures::sm_ng().unwrap();
    let dec = FlavourDecoder::new(&ng).unwrap();
    let f = Space::Flavour { dim: 4 };
    let (a, b, c) = (fresh(&f), fresh(&f), fresh(&f));
    let s = fresh(&Space::Spinor);
    let (g, w) = (fresh(&Space::Fundamental { factor: "G".into(), dim: 3 }), fresh(&Space::Fundamental { factor: "W".into(), dim: 2 }));
    let coeff = letter(&ng, "y_u", &a, &b) * letter(&ng, "y_u", &c, &b).conj();
    let m = Monomial {
        coefficient: coeff,
        occurrences: vec![
            Occurrence::new("Qbar", vec![s.clone(), g.clone(), w.clone(), a]),
            Occurrence::new("Q", vec![s, g, w, c]),
        ],
    };
    let d = dec.decode(&m).unwrap();
    assert_eq!(d.factor.to_string(), "[y_u y_u^dag]_(0,0)");
    // the same chain written with a flavour delta in the middle, and a power of N_g
    let (a, b, c, e) = (fresh(&f), fresh(&f), fresh(&f), fresh(&f));
    let h = heads();
    let ngs = Atom::var(parameter(&ng, "N_g").unwrap());
    let coeff = letter(&ng, "y_u", &a, &b) * h.delta.call((&c, &e)) * letter(&ng, "y_u", &c, &b).conj() * ngs.clone() * ngs;
    let s = fresh(&Space::Spinor);
    let (g, w) = (fresh(&Space::Fundamental { factor: "G".into(), dim: 3 }), fresh(&Space::Fundamental { factor: "W".into(), dim: 2 }));
    let m = Monomial {
        coefficient: coeff,
        occurrences: vec![
            Occurrence::new("Qbar", vec![s.clone(), g.clone(), w.clone(), a]),
            Occurrence::new("Q", vec![s, g, w, e]),
        ],
    };
    assert_eq!(dec.decode(&m).unwrap().factor.to_string(), "N_g^2 [y_u y_u^dag]_(0,0)");
}

/// A chain that runs backwards (`y_u` entered by its column) and a closed loop of deltas are refused by name.
#[test]
fn decoder_refusals() {
    let ng = fixtures::sm_ng().unwrap();
    let dec = FlavourDecoder::new(&ng).unwrap();
    let f = Space::Flavour { dim: 4 };
    let (a, b) = (fresh(&f), fresh(&f));
    let s = fresh(&Space::Spinor);
    let (g, w) = (fresh(&Space::Fundamental { factor: "G".into(), dim: 3 }), fresh(&Space::Fundamental { factor: "W".into(), dim: 2 }));
    let m = Monomial {
        coefficient: letter(&ng, "y_u", &b, &a),
        occurrences: vec![
            Occurrence::new("Qbar", vec![s.clone(), g.clone(), w.clone(), a]),
            Occurrence::new("Q", vec![s.clone(), g.clone(), w.clone(), b]),
        ],
    };
    assert_eq!(dec.decode(&m).unwrap_err().name, ng_compare::FLAVOUR_SPLIT);
    let (a, b, c) = (fresh(&f), fresh(&f), fresh(&f));
    let h = heads();
    let m = Monomial {
        coefficient: h.delta.call((&b, &c)) * h.delta.call((&c, &b)),
        occurrences: vec![
            Occurrence::new("Qbar", vec![s.clone(), g.clone(), w.clone(), a.clone()]),
            Occurrence::new("Q", vec![s, g, w, a]),
        ],
    };
    assert_eq!(dec.decode(&m).unwrap_err().name, ng_compare::FLAVOUR_SPLIT);
}

#[test]
fn key_table() {
    let one = Model::builtin("sm_one_family").unwrap();
    let pin = OrderStore::from_json(&one, &fixture("order_loop/sm_loop_store_T2.json.gz")).unwrap();
    for e in pin.entries() {
        let want = ng_compare::expected_keys(e, 2).expect("a table");
        let have: std::collections::BTreeSet<_> = e.keys().into_iter().collect();
        assert_eq!(want, have, "{}", e.name);
    }
}

/// The first decision on a class: equal canonical forms (and words) -> equal; equal canonical densities with
/// different words -> `criteria_disagree` (a planted decoder defect); different canonical forms -> by value.
#[test]
fn per_class_decision() {
    use ng_compare::Outcome;
    let x = Atom::num(1);
    let y = Atom::num(2);
    let w1: BTreeMap<String, Atom> = [("[y_u]_(0,0) | 1 | ".to_owned(), Atom::num(1))].into_iter().collect();
    let w2: BTreeMap<String, Atom> = [("[y_d]_(0,0) | 1 | ".to_owned(), Atom::num(1))].into_iter().collect();
    assert_eq!(ng_compare::decide_class("at", true, (&x, &x), (&w1, &w1)), Outcome::Equal);
    assert_eq!(ng_compare::decide_class("at", true, (&x, &y), (&w1, &w2)), Outcome::ByValue);
    assert_eq!(ng_compare::decide_class("at", true, (&x, &y), (&w1, &w1)), Outcome::ByValue);
    match ng_compare::decide_class("at", true, (&x, &x), (&w1, &w2)) {
        Outcome::Refused(r) => assert_eq!(r.name, ng_compare::CRITERIA_DISAGREE),
        o => panic!("{o:?}"),
    }
    // D1 compares densities only
    assert_eq!(ng_compare::decide_class("at", false, (&x, &x), (&w1, &w2)), Outcome::Equal);
    let _ = FlavourFactor::one();
}

fn record() -> serde_json::Value {
    serde_json::json!({
        "pass": true, "order": 1, "target": 2, "provenance": {"final": true},
        "completeness": {"named_by_the_binding": 2, "records_read_and_verified": 2,
                         "rows_against_the_plan": {"one_to_one": true, "plan_classes": 3, "rows": 3}},
        "proved_empty": [{"class": "gh_B src_B", "route": "no-loop-vertex"}],
        "store": {"sha256": "ab".repeat(32)},
        "lower_store": {"admitted": true, "entries": [], "provenance": null},
    })
}

/// a step record binds by digest and must have passed, complete; refused by name otherwise.
#[test]
fn step_record_refusals() {
    let ok = |v: &serde_json::Value| Ledger::from_step_record("r", v, None);
    assert!(ok(&record()).is_ok());
    let refused = |v: serde_json::Value| ok(&v).unwrap_err().name;
    let mut v = record();
    v["pass"] = serde_json::json!(false);
    assert_eq!(refused(v), ng_compare::LEDGER);
    let mut v = record();
    v["completeness"]["records_read_and_verified"] = serde_json::json!(0);
    assert_eq!(refused(v), ng_compare::LEDGER);
    let mut v = record();
    v["completeness"]["rows_against_the_plan"]["rows"] = serde_json::json!(2);
    assert_eq!(refused(v), ng_compare::LEDGER);
    let mut v = record();
    v["store"] = serde_json::json!({});
    assert_eq!(refused(v), ng_compare::LEDGER);
    let mut v = record();
    v["store"]["sha256"] = serde_json::json!("not a digest");
    assert_eq!(refused(v), ng_compare::LEDGER);
    let mut v = record();
    v["order"] = serde_json::json!(2);
    assert_eq!(refused(v.clone()), ng_compare::LEDGER);
    v["lower_store"]["provenance"] = serde_json::json!({"lower_store_sha256": "cd".repeat(32)});
    assert!(ok(&v).is_ok());
}

/// A step record that is not final, whose step declares the sampling of its model without the admission of its
/// bases (or with other digests than it decoded), or that states unverified fits, is refused `class_ledger` by
/// name, each alone and together.
#[test]
fn a_record_not_final_without_bases_admission_or_with_unverified_fits_is_refused() {
    let ok = |v: &serde_json::Value| Ledger::from_step_record("r", v, None);
    let refused = |v: serde_json::Value, what: &str| {
        let e = ok(&v).unwrap_err();
        assert_eq!(e.name, ng_compare::LEDGER, "{what}: {e}");
        assert!(e.detail.contains(what), "{what}: {e}");
    };
    let digests = serde_json::json!({"breaking": "aa", "counterterm": "bb", "singular": "cc"});
    let mut sampled = record();
    sampled["header"] = serde_json::json!({"port_sampling": {"size": 6}, "bases_sampling": {"files": digests.clone()},
        "bases_sha256": digests.clone()});
    sampled["fit_verification"] = serde_json::json!({"fits": 2, "verified": 2, "unverified": 0});
    assert!(ok(&sampled).is_ok());
    let mut v = sampled.clone();
    v["provenance"]["final"] = serde_json::json!(false);
    refused(v, "not final");
    let mut v = sampled.clone();
    v["provenance"] = serde_json::Value::Null;
    refused(v, "not final");
    let mut v = sampled.clone();
    v["header"].as_object_mut().unwrap().remove("bases_sampling");
    refused(v, "no admission of its bases");
    let mut v = sampled.clone();
    v["header"]["bases_sha256"]["singular"] = serde_json::json!("dd");
    refused(v, "not those the step decoded");
    let mut v = sampled.clone();
    v["fit_verification"]["unverified"] = serde_json::json!(5);
    refused(v, "unverified fits");
    let mut v = sampled.clone();
    v["fit_verification"] = serde_json::json!({});
    refused(v, "unverified fits");
    // a numeric model's step declares no sampling: no bases admission is stated or required
    let mut v = record();
    v["header"] = serde_json::json!({"bases_sha256": digests});
    assert!(ok(&v).is_ok());
    // pass true, not final, the bases admission removed, five unverified fits
    let mut v = sampled;
    v["provenance"]["final"] = serde_json::json!(false);
    v["header"].as_object_mut().unwrap().remove("bases_sampling");
    v["fit_verification"]["unverified"] = serde_json::json!(5);
    refused(v, "not final");
}

/// The verification fields: two primes below every prime of the library (>= 2^30), different, none excluded,
/// determined by the seed text.
#[test]
fn verification_fields_are_independent() {
    use feynkit_renorm::exact::PrimeField;
    let [a, b] = ng_compare::value::verification_fields("D1|x|y", &Default::default());
    assert!(a.p() < 1 << 30 && b.p() < 1 << 30 && a.p() != b.p());
    for p in [PrimeField::standard().p(), PrimeField::second().p()] {
        assert!(p >= 1 << 30);
    }
    let first = feynkit_renorm::exact::PrimeSequence::standard().take(20).map(|f| f.p()).min().unwrap();
    assert!(first >= 1 << 30, "the library's sequence starts below 2^30: {first}");
    let excluded: std::collections::BTreeSet<u64> = [a.p()].into_iter().collect();
    let [c, _] = ng_compare::value::verification_fields("D1|x|y", &excluded);
    assert_ne!(c.p(), a.p());
    assert_eq!(ng_compare::value::verification_fields("D1|x|y", &Default::default())[0], a);
}

/// The word certificate at a sampling size: [AB] and [BA] are separated by random 5 x 5 tables, not by 1 x 1 ones
/// (`value_undecided`, never a pass).
#[test]
fn word_certificate_at_the_sampling_size() {
    let ng = fixtures::sm_ng().unwrap();
    let dec = FlavourDecoder::new(&ng).unwrap();
    let field = feynkit_renorm::exact::PrimeField::find(1 << 29, &feynkit_renorm::exact::STANDARD_SQUARES);
    let words: std::collections::BTreeSet<String> =
        ["[y_u y_u^dag y_d y_d^dag]_(0,0)".to_owned(), "[y_d y_d^dag y_u y_u^dag]_(0,0)".to_owned()].into_iter().collect();
    let (s, e) = (vec!["gen.Qbar".to_owned()], vec!["gen.Q".to_owned()]);
    assert!(ng_compare::value::word_certificate(dec.alphabet(), &words, &s, &e, 5, &field, 7).is_ok());
    let r = ng_compare::value::word_certificate(dec.alphabet(), &words, &s, &e, 1, &field, 7).unwrap_err();
    assert_eq!(r.name, ng_compare::VALUE_UNDECIDED);
    // the words of Q Qbar in the lift with its pair: the identity, two of degree two, [AB] and [BA]
    for set in [
        vec!["[1]_(0,0)", "[y_u y_u^dag]_(0,0)"],
        vec!["[y_u y_u^dag]_(0,0)", "[y_d y_d^dag]_(0,0)"],
        vec!["[1]_(0,0)", "[y_u y_u^dag]_(0,0)", "[y_d y_d^dag]_(0,0)"],
        vec!["[1]_(0,0)", "[y_u y_u^dag]_(0,0)", "[y_d y_d^dag]_(0,0)", "[y_u y_u^dag y_d y_d^dag]_(0,0)", "[y_d y_d^dag y_u y_u^dag]_(0,0)"],
        vec!["[1]_(0,0)", "[1]_(0,0) Tr(y_d y_d^dag)", "[1]_(0,0) Tr(y_u y_u^dag)", "[y_d y_d^dag y_u y_u^dag]_(0,0)", "[y_u y_u^dag y_d y_d^dag]_(0,0)"],
    ] {
        let words: std::collections::BTreeSet<String> = set.iter().map(|x| (*x).to_owned()).collect();
        let got = ng_compare::value::word_certificate(dec.alphabet(), &words, &s, &e, 5, &field, 7);
        assert!(got.is_ok(), "{set:?}: {got:?}");
    }
}

// ---- the certificate is non-vacuous, the pure-gauge exclusion is confined, string
// primes are collected ----

/// The values of `cols` columns of true rank `r` on samples `0..m` (deterministic in the sample index), zero on the
/// first `zero_rows` samples.
fn synthetic(field: &feynkit_renorm::exact::PrimeField, cols: usize, r: usize, m: usize, zero_rows: usize) -> Vec<Vec<u64>> {
    let mix = |x: u64| {
        let mut z = x.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0xD1B5_4A32_D192_ED03;
        z = (z ^ (z >> 31)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        (z ^ (z >> 29)) % field.p()
    };
    (0..cols)
        .map(|c| {
            (0..m)
                .map(|j| {
                    if j < zero_rows {
                        return 0;
                    }
                    // column c = sum_t a(c, t) u_t(j): r basis functions u_t of the sample index
                    (0..r).fold(0, |acc, t| field.add(acc, field.mul(mix((c * 1000 + t) as u64 + 7), mix((((j * 1000 + t) as u64) << 20) + 1))))
                })
                .collect()
        })
        .collect()
}

/// The certificate starts at 8 samples and doubles while the samples do not over-determine the span: true rank 20
/// needs 32; 1023 columns of rank 2 close at 8 (the old start at `columns + 2` refused them beyond 1024 samples); a
/// draw whose first rows are degenerate is caught by the stability samples (16, not 8); a column of the wrong length
/// is refused.
#[test]
fn certificate_size_is_non_vacuous() {
    use ng_compare::value::{FIRST_SAMPLES, STABILITY_SAMPLES, certificate_size};
    let field = feynkit_renorm::exact::PrimeField::find(1 << 29, &feynkit_renorm::exact::STANDARD_SQUARES);
    let size = |cols: usize, r: usize, zero_rows: usize| {
        certificate_size(&field, |m| Ok(((), synthetic(&field, cols, r, m, zero_rows)))).map(|(n, rank, ())| (n, rank))
    };
    assert_eq!(size(30, 20, 0), Ok((32, 20)));
    assert_eq!(size(1023, 2, 0), Ok((FIRST_SAMPLES, 2)));
    assert_eq!(size(5, 3, 0), Ok((FIRST_SAMPLES, 3)));
    assert_eq!(size(0, 0, 0), Ok((FIRST_SAMPLES, 0)));
    // degenerate first rows: rank 0 on the first 8 samples, the stability samples raise it
    assert_eq!(size(5, 3, FIRST_SAMPLES), Ok((2 * FIRST_SAMPLES, 3)));
    // without the stability samples the first 8 rows (all zero) would have closed the certificate at rank 0
    assert_eq!(feynkit_renorm::ng_compare::value::rank(&field, &synthetic(&field, 5, 3, FIRST_SAMPLES, FIRST_SAMPLES)), 0);
    let short = certificate_size(&field, |m| Ok(((), vec![vec![1; m - 1]]))).unwrap_err();
    assert!(short.contains("values on"), "{short}");
    assert_eq!(STABILITY_SAMPLES, 4);
}

fn one_entry(m: &Model, name: &str, loop_order: u32, role: feynkit_renorm::store::Role, d: feynkit_renorm::functional::Density) -> OrderStore {
    use feynkit_renorm::functional::LocalFunctional;
    use feynkit_renorm::store::StoreEntry;
    let mut s = OrderStore::for_model(m, loop_order.max(1)).unwrap();
    s.add(StoreEntry::new(name, loop_order, role, [((0, 0), LocalFunctional::integrate(d).unwrap())], "a8 test").unwrap()).unwrap();
    s
}

/// A non-zero difference without certificate columns is refused (`value_undecided`), even when it vanishes by value
/// (`g - gbar - ghat`); the zero functional without columns is zero.
#[test]
fn value_zero_refuses_a_difference_without_columns() {
    use feynkit_renorm::functional::{Density, LocalFunctional};
    let one = Model::builtin("sm_one_family").unwrap();
    let h = heads();
    let (a, b) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    let bb = vec![Occurrence::new("B", vec![a.clone()]), Occurrence::new("B", vec![b.clone()])];
    let fields = ng_compare::value::verification_fields("a8-direct", &Default::default());
    let d = Density::monomial(one.fields(), h.g.call((&a, &b)) - h.gbar.call((&a, &b)) - h.ghat.call((&a, &b)), bb).unwrap();
    let delta = LocalFunctional::integrate(d).unwrap();
    let r = ng_compare::value::value_zero(&one, &delta, &[], &fields, 42).unwrap_err();
    assert_eq!(r.name, ng_compare::VALUE_UNDECIDED);
    assert!(r.detail.contains("without certificate columns"), "{}", r.detail);
    let zero = ng_compare::value::value_zero(&one, &LocalFunctional::default(), &[], &fields, 42).unwrap();
    assert!(zero.zero);
}

/// `--exclude-classes pure-gauge` is refused (`ng_compare_input`) on a two-loop entry (else a differing
/// `B B` of `DeltaS2` would pass) and on a one-loop breaking entry; on a one-loop finite entry it still excludes `B B`.
#[test]
fn pure_gauge_exclusion_only_on_one_loop_entries_that_are_not_breaking() {
    use feynkit_renorm::functional::Density;
    use feynkit_renorm::store::Role;
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = fixtures::sm_ng().unwrap();
    let h = heads();
    let (a, b) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    let bb = || vec![Occurrence::new("B", vec![a.clone()]), Occurrence::new("B", vec![b.clone()])];
    let led = vec![Ledger::Declared("a8 test".into())];
    let opts = ng_compare::Options { exclude_pure_gauge: true, ..Default::default() };
    let pair = |name: &str, lo: u32, role: Role| {
        let x = Density::monomial(ng.fields(), h.gbar.call((&a, &b)), bb()).unwrap();
        let y = Density::monomial(one.fields(), Atom::num(99) * h.gbar.call((&a, &b)), bb()).unwrap();
        let sa = fixtures::side_of("A", ng.clone(), &one_entry(&ng, name, lo, role, x), led.clone()).unwrap();
        let sb = fixtures::side_of("B", one.clone(), &one_entry(&one, name, lo, role, y), led.clone()).unwrap();
        ng_compare::compare(ng_compare::Domain::OneFamily, &sa, &sb, None, &opts)
    };
    let r = pair("DeltaS2", 2, Role::CtFinite).map(|v| v.pass).unwrap_err();
    assert_eq!(r.name, ng_compare::INPUT);
    assert!(r.detail.contains("loop order 2"), "{}", r.detail);
    let r = pair("hatDelta1", 1, Role::Breaking).map(|v| v.pass).unwrap_err();
    assert_eq!(r.name, ng_compare::INPUT);
    assert!(r.detail.contains("Breaking"), "{}", r.detail);
    let v = pair("DeltaS1", 1, Role::CtFinite).unwrap();
    assert!(v.pass, "{:?}", v.failures);
    assert_eq!(v.counts["classes_compared"], 0);
}

/// `collect_primes` reads primes inside strings as well as numbers: a ledger excludes both from the verification fields.
#[test]
fn ledger_collects_primes_in_strings() {
    let p = feynkit_renorm::exact::PrimeField::standard().p();
    let q = feynkit_renorm::exact::PrimeField::second().p();
    let mut v = record();
    v["custom_prime_str"] = serde_json::json!(format!("p = {p}"));
    v["fields"] = serde_json::json!([format!("[{q}, 12]")]);
    v["number"] = serde_json::json!(2305843009213693951u64);
    let Ledger::Step { primes, .. } = Ledger::from_step_record("r", &v, None).unwrap() else { panic!("a step ledger") };
    for x in [p, q, 2305843009213693951] {
        assert!(primes.contains(&x), "{x} not collected: {primes:?}");
    }
    assert!(!primes.contains(&12));
}

/// An equal pair whose sides have 1023 distinct monomials of rank 2 (`g^k g` against
/// `g^k gbar + g^k ghat`, k = 1..341) is EQUAL by value with 8 + 4 samples (the old certificate refused it at 2048).
#[test]
fn equal_pair_with_1023_columns_is_decided() {
    use feynkit_renorm::functional::Density;
    use feynkit_renorm::store::Role;
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = fixtures::sm_ng().unwrap();
    let h = heads();
    let g = Atom::var(parameter(&one, "g").unwrap());
    let (a, b) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    let bb = || vec![Occurrence::new("B", vec![a.clone()]), Occurrence::new("B", vec![b.clone()])];
    let (mut xa, mut xb) = (Vec::new(), Vec::new());
    for k in 1..=341i64 {
        let gk = g.pow(Atom::num(k));
        xa.push(Monomial { coefficient: &gk * &h.g.call((&a, &b)), occurrences: bb() });
        xb.push(Monomial { coefficient: &gk * &h.gbar.call((&a, &b)), occurrences: bb() });
        xb.push(Monomial { coefficient: &gk * &h.ghat.call((&a, &b)), occurrences: bb() });
    }
    let led = vec![Ledger::Declared("a8 test".into())];
    let da = Density::from_monomials(ng.fields(), xa).unwrap();
    let db = Density::from_monomials(one.fields(), xb).unwrap();
    let sa = fixtures::side_of("A", ng.clone(), &one_entry(&ng, "DeltaS1", 1, Role::CtFinite, da), led.clone()).unwrap();
    let sb = fixtures::side_of("B", one.clone(), &one_entry(&one, "DeltaS1", 1, Role::CtFinite, db), led).unwrap();
    let v = ng_compare::compare(ng_compare::Domain::OneFamily, &sa, &sb, None, &ng_compare::Options::default()).unwrap();
    assert!(v.pass, "{:?}", v.failures);
    assert_eq!(v.counts["classes_equal_by_value"], 1);
    // every (field, D) closed at 8 samples (rank 1 at D = 4 where ghat vanishes, 2 above)
    for x in &v.by_value {
        assert_eq!(x.matches(" + 4 samples").count(), 6, "{x}");
        assert_eq!(x.matches(": 8 + 4 samples").count(), 6, "{x}");
    }
}

// ---- the READ-ONLY reality check of the values in given files ----

fn reality_doc(exprs: &[(&str, &str)], external_type: &str) -> serde_json::Value {
    let mut ps = vec![
        serde_json::json!({"name": "g", "nature": "external", "parameter_type": external_type, "value": [1.0, 0.0], "expression": null}),
        serde_json::json!({"name": "ZERO", "nature": "internal", "parameter_type": "real", "value": [0.0, 0.0], "expression": null}),
    ];
    for (n, e) in exprs {
        ps.push(serde_json::json!({"name": n, "nature": "internal", "parameter_type": "real", "value": [0.0, 0.0], "expression": e}));
    }
    serde_json::json!({ "parameters": ps })
}

/// (a): a parameter whose closure carries the imaginary unit is NOT real (named, with a non-zero imaginary part);
/// one where it cancels, or that never meets it, is real; refused: a complex external, a decimal, a function, an
/// unknown name.
#[test]
fn reality_of_model_parameters_is_planted() {
    use ng_compare::reality::model_parameters;
    let fields = ng_compare::value::verification_fields("reality-a", &Default::default());
    let doc = reality_doc(
        &[("DeltaS1_a", "(-2/3)*(g)^(2) + ZERO"), ("DeltaS1_b", "DeltaS1_a*I*g"), ("DeltaS2_c", "I*g - I*g + (g)^(-1)"), ("other", "I")],
        "real",
    );
    let r = model_parameters(&doc, &["DeltaS1", "DeltaS2"], &fields, "s").unwrap();
    assert_eq!((r.tested, r.real, r.meets_i), (3, 2, 2));
    assert_eq!(r.not_real.len(), 1);
    assert_eq!(r.not_real[0].name, "DeltaS1_b");
    assert!(r.not_real[0].images.iter().all(|(_, _, a, b, im)| a != b && *im != 0));
    let refused = |doc: serde_json::Value| model_parameters(&doc, &["DeltaS1"], &fields, "s").unwrap_err().name;
    assert_eq!(refused(reality_doc(&[("DeltaS1_a", "g")], "complex")), ng_compare::INPUT);
    assert_eq!(refused(reality_doc(&[("DeltaS1_a", "1.5*g")], "real")), ng_compare::INPUT);
    assert_eq!(refused(reality_doc(&[("DeltaS1_a", "sqrt(g)")], "real")), ng_compare::INPUT);
    assert_eq!(refused(reality_doc(&[("DeltaS1_a", "g*h")], "real")), ng_compare::INPUT);
    assert_eq!(refused(reality_doc(&[("DeltaS1_a", "(g)^(x)")], "real")), ng_compare::INPUT);
}

/// (b): a store whose DeltaS1 is `3 Q_j` (a column of the one-family Q basis): every coefficient of its class real;
/// `i Q_j`: exactly the coefficient of `Q_j` NOT real, named with its column.
#[test]
fn reality_of_store_coefficients_is_planted() {
    use feynkit_renorm::functional::{Density, LocalFunctional};
    use feynkit_renorm::store::{Role, StoreEntry};
    use ng_compare::reality::store_coefficients;
    let one = Model::builtin("sm_one_family").unwrap();
    let qdoc: serde_json::Value = serde_json::from_str(&fixture("bases/sm_one_family_counterterm_Q.json.gz")).unwrap();
    let q = feynkit_renorm::order_loop::basis_from_json(&one, &qdoc).unwrap();
    let el = q.elements.iter().find(|e| e.classes == vec![vec!["B".to_owned(), "B".to_owned()]]).expect("a B B column");
    let fields = ng_compare::value::verification_fields("reality-b", &Default::default());
    let store_of = |factor: Atom| {
        let expr = el.functional.density().expression() * &factor;
        let f = LocalFunctional::integrate(Density::from_expression(one.fields(), &expr).unwrap()).unwrap();
        let mut s = OrderStore::for_model(&one, 2).unwrap();
        s.add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "planted").unwrap()).unwrap();
        s
    };
    let real = store_coefficients(&one, &store_of(Atom::num(3)), &["DeltaS1"], &q, &fields, &[6, 8], "s").unwrap();
    assert!(real.undecided.is_empty(), "{:?}", real.undecided);
    assert!(real.tested >= 1 && real.real == real.tested && real.not_real.is_empty(), "{real:?}");
    let imag = store_coefficients(&one, &store_of(Atom::i()), &["DeltaS1"], &q, &fields, &[6, 8], "s").unwrap();
    assert!(imag.undecided.is_empty(), "{:?}", imag.undecided);
    assert_eq!(imag.tested, real.tested);
    assert_eq!(imag.not_real.len(), 1, "{:?}", imag.not_real);
    assert!(imag.not_real[0].name.ends_with(&format!("column {}", el.name)), "{}", imag.not_real[0].name);
    // its imaginary part is 1 (the coefficient is i)
    assert!(imag.not_real[0].images.iter().all(|(_, _, _, _, im)| *im == 1), "{:?}", imag.not_real[0]);
    // a column living in a class AND its conjugate (a ghost-fermion-source pair): fitted jointly over both classes;
    // 3 Q_k real, i Q_k exactly that column not real
    let pair = q.elements.iter().find(|e| e.classes.len() == 2 && e.classes.iter().any(|c| c.iter().any(|x| x.starts_with("src_")))).expect("a column on a class pair");
    let store_of_pair = |factor: Atom| {
        let expr = pair.functional.density().expression() * &factor;
        let f = LocalFunctional::integrate(Density::from_expression(one.fields(), &expr).unwrap()).unwrap();
        let mut s = OrderStore::for_model(&one, 2).unwrap();
        s.add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "planted").unwrap()).unwrap();
        s
    };
    let real = store_coefficients(&one, &store_of_pair(Atom::num(3)), &["DeltaS1"], &q, &fields, &[6, 8], "s").unwrap();
    assert!(real.undecided.is_empty() && real.not_real.is_empty() && real.real == real.tested && real.tested >= 2, "{real:?}");
    assert_eq!(real.classes["DeltaS1"], 2);
    let imag = store_coefficients(&one, &store_of_pair(Atom::i()), &["DeltaS1"], &q, &fields, &[6, 8], "s").unwrap();
    assert!(imag.undecided.is_empty(), "{:?}", imag.undecided);
    assert_eq!(imag.not_real.len(), 1, "{:?}", imag.not_real);
    assert!(imag.not_real[0].name.ends_with(&format!("column {}", pair.name)), "{}", imag.not_real[0].name);
}
