//! The zero decisions of an order step of `sm_ng` take the step's fields through `ZeroFields`
//! (`orders::step_zero_fields`: the standard pair of a numeric model,
//! `ZeroFields::after_reconstruction(SYMBOLIC_STEP_PRIMES)` of a symbolic one) and name them in their record; the
//! reconstructions of a symbolic model stay inside the window before them; no other standard-pair zero call is left
//! in the crate except the named exemptions (a scan with a planted control); the guards stay live.

mod ng_fits_support;

use feynkit_renorm::{
    bases::all_order_basis_on,
    classes::canonical,
    dirac_basis::DecisionRule,
    exact::{PrimeSequence, ZeroFields},
    functional::LocalFunctional,
    order_loop::wess_zumino_check,
    orders::{
        ClassSelection, FitOptions, OrderError, SYMBOLIC_STEP_PRIMES, certified_zero_in, elements,
        match_local, recorded_zero_decision, step_zero_fields,
    },
    readout::Readout,
    spec::Model,
};
use ng_fits_support::*;

/// The rule: the numeric route keeps the standard pair; a symbolic model takes the two primes at positions 8 and
/// 9 of the standard sequence, outside the first eight (the reconstructions' window).
#[test]
fn the_step_zero_fields_come_after_the_reconstructions_window() {
    assert_eq!(SYMBOLIC_STEP_PRIMES, 8);
    let one = Model::builtin("sm_one_family").unwrap();
    assert_eq!(
        step_zero_fields(&one).primes(),
        ZeroFields::standard().primes()
    );
    let ng = sm_ng(1);
    let f = step_zero_fields(&ng);
    assert_eq!(f.primes(), ZeroFields::after_reconstruction(8).primes());
    let window: Vec<u64> = PrimeSequence::standard().take(8).map(|p| p.p()).collect();
    assert!(
        f.primes().iter().all(|p| !window.contains(p)),
        "{:?} in {window:?}",
        f.primes()
    );
    assert!(f.check_independent(ng.name(), true).is_ok());
}

/// The closing's decisions on `sm_ng` are TAKEN (not refused for their fields): the Wess-Zumino check of `b E`
/// (`b^2 = 0`) passes, decided zero per class; of the first barred ghost-1 elements of `Qbar Q gh_W` one fails
/// by name, every failure being `D-4 fails`; `brst::vanishes` decides a written zero and a non-zero functional;
/// a decision on the step's fields names them in its record; the guard still refuses the producing pair when a
/// caller passes it.
#[test]
fn the_closing_zero_decisions_of_sm_ng_are_taken_on_the_step_fields() {
    let ng = sm_ng(1);
    let ctx = context(&ng, 1);
    let q = canonical(&ng, &class(&["Qbar", "Q", "B"]));
    let b0 = all_order_basis_on(&ng, 0, 1, Some(std::slice::from_ref(&q))).unwrap();
    let e0 = b0.elements.iter().find(|e| e.form == 'b').unwrap();
    let image = ctx.image("b", &e0.name, &e0.functional).unwrap();
    assert!(!image.is_zero());
    let touched = wess_zumino_check(&ctx, &image).unwrap();
    assert!(
        !touched.is_empty(),
        "b b E touches classes, each decided zero"
    );
    // a ghost-1 element that is not b-closed: the check fails by name (a non-zero decision on the step's fields)
    let g = canonical(&ng, &class(&["Qbar", "Q", "gh_W"]));
    let b1 = all_order_basis_on(&ng, 1, 1, Some(std::slice::from_ref(&g))).unwrap();
    let failed: Vec<String> = b1
        .elements
        .iter()
        .filter(|e| e.form == 'b')
        .take(6)
        .filter_map(|e| {
            wess_zumino_check(&ctx, &e.functional)
                .err()
                .map(|x| x.to_string())
        })
        .collect();
    assert!(!failed.is_empty(), "no element of {g:?} fails D-4");
    assert!(failed.iter().all(|e| e.contains("D-4 fails")), "{failed:?}");
    assert!(feynkit_renorm::brst::vanishes(&ng, &LocalFunctional::default()).unwrap());
    assert!(!feynkit_renorm::brst::vanishes(&ng, &e0.functional).unwrap());
    // the record names the fields
    let fields = step_zero_fields(&ng);
    let d =
        certified_zero_in(&ng, &e0.functional, &DecisionRule::interim(), None, &fields).unwrap();
    assert!(!d.zero());
    let rec = d.record();
    for p in fields.primes() {
        assert!(rec.contains(&p.to_string()), "{rec}");
    }
    // the guard stays live: the producing pair is refused on sm_ng
    let refused = recorded_zero_decision(
        &ng,
        &e0.functional,
        &[],
        &DecisionRule::interim(),
        None,
        &ZeroFields::standard(),
    );
    assert!(
        matches!(refused, Err(OrderError::ZeroFields(_))),
        "{refused:?}"
    );
}

/// A reconstruction of `sm_ng` whose primes and verification prime would reach the zero fields (prime offset 2 with
/// 6 primes) is refused. The admitted prime offsets are exactly {0} (`certificate::ADMITTED_PRIME_OFFSETS`), so the
/// fit runs at offset 0 (the order-1 store's). By the order of the two checks: the window check of
/// `OrderContext::reconstruct_with` (offset + primes >= SYMBOLIC_STEP_PRIMES) runs before `params::reconstruct`
/// admits the offset, so offset 1 (1 + 6 = 7 < 8) passes the window and is refused `UnsupportedPrimeOffset`, while
/// offset 2 (2 + 6 = 8) is refused `ReconstructionWindow` first.
#[test]
fn a_reconstruction_of_sm_ng_beyond_the_window_is_refused() {
    let ng = sm_ng(1);
    let lead = canonical(&ng, &class(&["B", "B"]));
    let basis = all_order_basis_on(&ng, 0, 1, Some(std::slice::from_ref(&lead))).unwrap();
    let els = elements(&basis);
    let plain = basis
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|s| s.degree() == 0) && e.form == 'b')
        .unwrap();
    let sel = ClassSelection::subset(std::slice::from_ref(&lead), "the window test");
    let ro = [Readout::kf(0, 1).unwrap()];
    for (offset, refusal) in [
        (0usize, None),
        (1, Some("UnsupportedPrimeOffset: the reconstruction's prime offset 1 ")),
        (2, Some("ReconstructionWindow: a reconstruction of ")),
    ] {
        let mut ctx = context(&ng, 1);
        ctx.prime_offset = offset;
        let data = scale(
            &ng,
            &plain.functional,
            &monomial(&ctx, &plain.functional, 0),
        );
        let r = match_local(
            &ctx,
            &pole_data(&ng, 1, &data),
            &ro,
            &els,
            &sel,
            &FitOptions::default(),
        );
        match (refusal, r) {
            (None, Ok(_)) => {}
            (Some(name), Err(e)) => assert!(e.to_string().contains(name), "offset {offset}: {e}"),
            (refusal, r) => panic!("offset {offset}: expected refusal {refusal:?}, got {r:?}"),
        }
    }
}

// ------------------------------------------------------------------------------ the scan

/// Calls that decide a zero on the STANDARD pair (the numeric-route wrappers and the pair itself).
const PATTERNS: [&str; 9] = [
    "ZeroFields::standard()",
    "certified_zero(",
    "certified_zero_under(",
    "zero_in_check(",
    "zero_in_construction(",
    "functional_is_zero(",
    "decide_key_difference(",
    "decide_text_zero(",
    "vanishes_modulo_group(",
];

/// The occurrences of `pattern` in `text` that are calls: not in a comment line, not a definition (`fn name(`),
/// not a method call (`.name(`) and not a longer name ending in it.
fn calls(text: &str, pattern: &str) -> usize {
    let mut n = 0;
    for line in text.lines() {
        let t = line.trim_start();
        if t.starts_with("//") {
            continue;
        }
        let mut from = 0;
        while let Some(k) = line[from..].find(pattern) {
            let at = from + k;
            let before = line[..at].chars().last();
            let word = pattern.starts_with(char::is_lowercase);
            let is_call = !word
                || !matches!(before, Some(c) if c.is_alphanumeric() || c == '_' || c == '.')
                    && !line[..at].trim_end().ends_with("fn");
            if is_call {
                n += 1;
            }
            from = at + pattern.len();
        }
    }
    n
}

/// Every remaining standard-pair zero call of the crate, by (file, pattern, count) with the reason it is not on the
/// `sm_ng` step path (each refuses a symbolic model by name, or is the numeric branch of the rule).
const EXEMPT: [(&str, &str, usize, &str); 16] = [
    (
        "ng_cert.rs",
        "ZeroFields::standard()",
        1,
        "the in-crate test in_decision_opens_no_numeric_route_of_a_symbolic_model (cfg(test)): the standard pair is its plant, refused on a symbolic model inside in_decision",
    ),
    (
        "orders.rs",
        "ZeroFields::standard()",
        4,
        "the numeric branch of step_zero_fields; the bodies of the wrappers certified_zero_under, zero_in_check, zero_in_construction (now zero_in_construction_evidence) (their guard refuses a symbolic model); zero_in_check_certified takes step_zero_fields",
    ),
    (
        "direct_sources.rs",
        "certified_zero(",
        1,
        "the direct sources' decide: the wrapper orders::certified_zero (refuses a symbolic model) (the standard pair stands for the four fields of exact::decision_fields, and ng_cert::admit_fields / text_zero_rules refuse it on a symbolic model, ZeroFieldsNotTheStep)",
    ),
    (
        "direct_qual.rs",
        "ZeroFields::standard()",
        1,
        "feynkit-direct-qual's decider: orders::recorded_zero_decision, whose admit_fields refuses the pair on a symbolic model (the standard pair stands for the four fields of exact::decision_fields, and ng_cert::admit_fields / text_zero_rules refuse it on a symbolic model, ZeroFieldsNotTheStep)",
    ),
    (
        "direct_qual/keytext.rs",
        "ZeroFields::standard()",
        1,
        "feynkit-direct-qual's key-text decider: order_l::text_zero_rules, which decides in the four decision fields and refuses any other pair (the standard pair stands for the four fields of exact::decision_fields, and ng_cert::admit_fields / text_zero_rules refuse it on a symbolic model, ZeroFieldsNotTheStep)",
    ),
    (
        "direct_closing/close/tests.rs",
        "certified_zero(",
        2,
        "the in-crate unit tests of the closing (cfg(test)), on the one-family model: never on a step path (the standard pair stands for the four fields of exact::decision_fields, and ng_cert::admit_fields / text_zero_rules refuse it on a symbolic model, ZeroFieldsNotTheStep)",
    ),
    (
        "orders.rs",
        "certified_zero_under(",
        1,
        "the body of the wrapper certified_zero (refuses a symbolic model)",
    ),
    (
        "baction.rs",
        "certified_zero_under(",
        2,
        "the bodies of baction's wrappers certified_zero, certified_zero_under (refuse a symbolic model)",
    ),
    (
        "constants.rs",
        "certified_zero_under(",
        1,
        "an in-crate test (cfg(test)): the order guard of the zero decision on the builtin numeric model sm_one_family (order 3 decided, order 4 refused NotStated); a decision under test, not a route",
    ),
    (
        "dirac_basis.rs",
        "ZeroFields::standard()",
        5,
        "the wrappers functional_is_zero, vanishes_modulo_group and the entries decide_key_difference, decide_text_zero, which refuse a symbolic model at entry",
    ),
    (
        "dirac_basis.rs",
        "vanishes_modulo_group(",
        1,
        "inside decide_text_zero, which refuses a symbolic model at entry",
    ),
    (
        "mu_ladder/order_l.rs",
        "ZeroFields::standard()",
        3,
        "key_zero_tests refuses a symbolic model at entry (check_independent), and its zero_test_row (called only inside it); dimension_rule names the step's pair in its ZeroFieldsNotTheStep refusal only (no decision) (the standard pair stands for the four fields of exact::decision_fields, and ng_cert::admit_fields / text_zero_rules refuse it on a symbolic model, ZeroFieldsNotTheStep)",
    ),
    (
        "mu_ladder/order_l.rs",
        "vanishes_modulo_group(",
        1,
        "inside key_zero_tests (refuses a symbolic model at entry)",
    ),
    (
        "forest_keys.rs",
        "decide_text_zero(",
        1,
        "the forest-key admission: decide_text_zero refuses a symbolic model at entry",
    ),
    (
        "writer/params.rs",
        "zero_in_check(",
        1,
        "the writer refuses a symbolic model at its entry (NumericFlavourTrace)",
    ),
    (
        "bin/multiplet_writer/model2.rs",
        "zero_in_check(",
        2,
        "the physical model file: the one-family model only; the numeric route decides in every field of exact::decision_fields",
    ),
];

fn sources(dir: &std::path::Path, root: &std::path::Path, out: &mut Vec<(String, String)>) {
    for e in std::fs::read_dir(dir).unwrap() {
        let p = e.unwrap().path();
        if p.is_dir() {
            sources(&p, root, out);
        } else if p.extension().is_some_and(|x| x == "rs") {
            let rel = p
                .strip_prefix(root)
                .unwrap()
                .to_string_lossy()
                .replace('\\', "/");
            out.push((rel, std::fs::read_to_string(&p).unwrap()));
        }
    }
}

/// The scan (planted control first): every standard-pair zero call of the crate's sources outside `exact.rs` is one
/// of the named exemptions, with exactly the exempted count; anything else fails naming the file and the call.
#[test]
fn no_standard_pair_zero_call_is_left_outside_the_named_exemptions() {
    // planted control: a call, a definition, a comment, a method and a longer name
    let planted = "let z = crate::orders::certified_zero(model, &f)?;\npub fn certified_zero(\n// certified_zero(\nev.vanishes_modulo_group(&e)\ncertified_zero_in(model)\nlet f = ZeroFields::standard();";
    assert_eq!(calls(planted, "certified_zero("), 1);
    assert_eq!(calls(planted, "vanishes_modulo_group("), 0);
    assert_eq!(calls(planted, "ZeroFields::standard()"), 1);
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut files = Vec::new();
    sources(&root, &root, &mut files);
    assert!(files.len() > 50);
    let mut bad = Vec::new();
    for (path, text) in &files {
        if path == "exact.rs" {
            continue;
        }
        for pat in PATTERNS {
            let found = calls(text, pat);
            let allowed = EXEMPT
                .iter()
                .find(|(f, p, _, _)| f == path && *p == pat)
                .map_or(0, |e| e.2);
            if found != allowed {
                bad.push(format!("{path}: {pat} x {found} (exempt {allowed})"));
            }
        }
    }
    assert!(
        bad.is_empty(),
        "standard-pair zero calls outside the exemptions: {bad:#?}"
    );
}
