//! zside on records of the engine with a planted numerator (`vectors/README.md`): one-loop graphs whose vertex was
//! given a factor that is zero by the algebra of the four dimensions and not as a text. The groups that such a record
//! retains have to decide zero, and their controls must not: the plain record; one with a momentum in a slot of the
//! epsilon; one with `N_g` and one with the row labels `lab(a,b)` in every term; one with the constant
//! `3^(1/2)*HI(1,0,om1)` in every term; and two whose groups, of the factors zeta(3) and that constant, are not shown zero.

use std::collections::BTreeSet;

use serde_json::{json, Value};
use zside::second_decider::{decide, SecondDecision, POLYLOG, ROOT3};
use zside::sha256::sha256_hex;
use zside::{decider_sha256, groups_of_record, verdicts_of_record};

const VECTOR: &str = include_str!("vectors/record_zero.json");
const VECTOR_SHA256: &str = "57df0e2388ce42947473af1639ec8a29907ce6a8ca140431a88b3cfe3299e160";
/// `src/second_decider.rs` with the three-loop extensions (E1 to E5 and the witness label), the bracket rule for
/// mixed numbers, the momentum in a slot of the epsilon, the number of generations, the row labels and the constant
/// `3^(1/2)*HI(1,0,om1)`.
const DECIDER_SHA256: &str = "1a0dbb4a4b23d1b4579bec5ac9f70b03b55707dfe6c36029e2492083510f3fde";
const ZETA3_VECTOR: &str = include_str!("vectors/record_zeta3.json");
const ZETA3_VECTOR_SHA256: &str = "0771f5f2b8d01a7eb782cda0765cb4d4bf4852618266177c236603db4cd98bb4";
const MOMENTUM_VECTOR: &str = include_str!("vectors/record_momentum.json");
const MOMENTUM_VECTOR_SHA256: &str = "ccf40498d0d4b1816cc3e5a297bc99256e10b1d0410400a0c0b0e1805d2426f6";
const GENERATIONS_VECTOR: &str = include_str!("vectors/record_generations.json");
const GENERATIONS_VECTOR_SHA256: &str = "9c628e11b181c766d9e2c9a9563fcc789cc95932133a7ca69f42f3a8590ba182";
const ROWS_VECTOR: &str = include_str!("vectors/record_rows.json");
const ROWS_VECTOR_SHA256: &str = "b22fdfdc5d6ac4da9d37e52eff5dd09b944a2b3b8555960e3ab72e8283e449ed";
const ROOT_VECTOR: &str = include_str!("vectors/record_root.json");
const ROOT_VECTOR_SHA256: &str = "3b01c02a6eadd8355ba45743b810d23b0e88c2febbeabedbec2e56914a1da67b";
const ROOT_ZETA3_VECTOR: &str = include_str!("vectors/record_root_zeta3.json");
const ROOT_ZETA3_VECTOR_SHA256: &str = "5d7356892605b2ab81e1302097293f13597d91397676444e0ddde65da46df2c7";
/// The graph of the records whose groups are zero, but for the one with a momentum: `B gh_B e e^c` with one inserted
/// breaking vertex.
const BOX: &str = "B_gh_B_E_Ebar-916b30fbf2e31d6b";
/// The graph of the others, `gh_B e e^c` with one inserted breaking vertex.
const TRIANGLE: &str = "gh_B_E_Ebar-c4d7cae4b1acb83a";
const PROJP: &str = "spenso::{spenso::tensor}::projp(";

fn record() -> Value {
    serde_json::from_str(VECTOR).expect("the vector reads")
}

/// The terms of a sum at top level (outside every bracket).
fn top_level_terms(text: &str) -> Vec<&str> {
    let (mut out, mut depth, mut start) = (Vec::new(), 0i32, 0usize);
    for (i, c) in text.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => depth -= 1,
            '+' if depth == 0 => {
                out.push(&text[start..i]);
                start = i + 1;
            }
            _ => {}
        }
    }
    out.push(&text[start..]);
    out
}

#[test]
fn the_vectors_and_the_decider_are_pinned() {
    assert_eq!(sha256_hex(VECTOR.as_bytes()), VECTOR_SHA256);
    assert_eq!(sha256_hex(ZETA3_VECTOR.as_bytes()), ZETA3_VECTOR_SHA256);
    assert_eq!(sha256_hex(MOMENTUM_VECTOR.as_bytes()), MOMENTUM_VECTOR_SHA256);
    assert_eq!(sha256_hex(GENERATIONS_VECTOR.as_bytes()), GENERATIONS_VECTOR_SHA256);
    assert_eq!(sha256_hex(ROWS_VECTOR.as_bytes()), ROWS_VECTOR_SHA256);
    assert_eq!(sha256_hex(ROOT_VECTOR.as_bytes()), ROOT_VECTOR_SHA256);
    assert_eq!(sha256_hex(ROOT_ZETA3_VECTOR.as_bytes()), ROOT_ZETA3_VECTOR_SHA256);
    assert_eq!(decider_sha256(), DECIDER_SHA256);
}

/// The texts of the six retained groups of a record, each of which must be zero.
fn six_zero_groups(vector: &str, graph: &str) -> Vec<String> {
    let record: Value = serde_json::from_str(vector).expect("the vector reads");
    let verdicts = verdicts_of_record(&record).expect("the record's groups read");
    assert_eq!(verdicts.len(), 6);
    for v in &verdicts {
        assert_eq!(v.outcome, "zero", "{} {} {}: {}", v.group.location, v.group.mass_state, v.group.factor, v.detail);
        assert_eq!((v.group.r, v.group.k, v.group.graph.as_str()), (0, 0, graph));
    }
    verdicts.into_iter().map(|v| v.group.terms).collect()
}

fn not_shown_zero(what: &str, text: &str) {
    match decide(text) {
        SecondDecision::NonZero(w) => assert!(!w.admitted, "{what}: {w}"),
        other => panic!("{what}: {other}"),
    }
}

/// `N_g` in every term of the groups: zero for every number of generations; with the number 3 in the place of
/// `N_g` in one term only, a sum that is zero at `N_g = 3` alone and must not be zero here.
#[test]
fn the_groups_with_the_number_of_generations_decide_zero_for_every_number() {
    const N_G: &str = "*UFO::{}::N_g*";
    for terms in six_zero_groups(GENERATIONS_VECTOR, BOX) {
        let parts = top_level_terms(&terms);
        assert_eq!(parts.len(), 3);
        assert!(parts.iter().all(|t| t.matches("N_g").count() == 1 && t.contains(N_G)), "{terms}");
        assert_eq!(decide(&terms.replace(N_G, "*3*")), SecondDecision::Zero);
        for at in 0..3 {
            let mut changed: Vec<String> = parts.iter().map(|t| t.to_string()).collect();
            changed[at] = changed[at].replace(N_G, "*3*");
            not_shown_zero("zero at three generations only", &changed.join("+"));
            changed.remove(at);
            assert!(matches!(decide(&changed.join("+")), SecondDecision::NonZero(w) if w.admitted), "without term {at}");
        }
    }
}

/// Two labels `lab(18,3)` and `lab(19,3)` in the groups, three terms each: zero row by row. With one term moved
/// from one row to the other the sum is zero only if the two labels are taken as equal, and must not be zero here.
#[test]
fn the_groups_with_row_labels_decide_zero_row_by_row() {
    let (a, b) = ("*UFO::{}::lab(18,3)*", "*UFO::{}::lab(19,3)*");
    for terms in six_zero_groups(ROWS_VECTOR, BOX) {
        let parts = top_level_terms(&terms);
        assert_eq!(parts.len(), 6);
        assert!(parts.iter().all(|t| t.matches("::lab(").count() == 1), "{terms}");
        for (row, other) in [(a, b), (b, a)] {
            let own: Vec<&str> = parts.iter().filter(|t| t.contains(row)).copied().collect();
            assert_eq!(own.len(), 3);
            assert_eq!(decide(&own.join("+")), SecondDecision::Zero);
            for term in own {
                let moved = terms.replace(term, &term.replace(row, other));
                not_shown_zero("one term in the other row", &moved);
                assert_eq!(decide(&moved.replace(b, a)), SecondDecision::Zero);
                assert_eq!(decide(&moved.replace(a, "*").replace(b, "*")), SecondDecision::Zero);
            }
        }
    }
}

/// The constant `3^(1/2)*HI(1,0,om1)` in every term of the groups: zero. A group is not zero any more, and it alone, as
/// soon as one of its terms stands there twice; nor is it without one term, or with the constant left out of one.
#[test]
fn the_groups_with_the_constant_decide_zero() {
    for terms in six_zero_groups(ROOT_VECTOR, BOX) {
        assert_eq!((terms.matches(ROOT3).count(), terms.matches(POLYLOG).count()), (3, 3), "{terms}");
    }
    let plain: Value = serde_json::from_str(ROOT_VECTOR).expect("the vector reads");
    for at in 0..2 {
        let terms = plain["retained_constant_groups"][at]["terms"].as_str().expect("the terms");
        let parts = top_level_terms(terms);
        assert_eq!(parts.len(), 3);
        for (n, term) in parts.iter().enumerate() {
            let mut record = plain.clone();
            record["retained_constant_groups"][at]["terms"] = json!(format!("{terms}+{term}"));
            let verdicts = verdicts_of_record(&record).expect("the changed record's groups read");
            let changed: Vec<usize> = (0..verdicts.len()).filter(|i| verdicts[*i].outcome != "zero").collect();
            assert_eq!((changed.as_slice(), verdicts[at].outcome), ([at].as_slice(), "nonzero"), "term {n} twice");
            let bare = term.replace(&format!("*{POLYLOG}"), "").replace(&format!("{ROOT3}*"), "");
            assert!(!bare.contains("vakint") && !bare.contains("^(1/2)"), "{bare}");
            not_shown_zero("one term without the constant", &terms.replace(term, &bare));
            let rest: Vec<&str> = parts.iter().filter(|t| *t != term).copied().collect();
            not_shown_zero("one term left out", &rest.join("+"));
        }
    }
}

/// The record with the number `zeta(3) + 3^(1/2)*HI(1,0,om1)`: three groups of each, and none is shown zero. That is no
/// proof that one of them is not zero, since they hold open momenta.
#[test]
fn the_groups_of_zeta3_and_of_the_constant_are_not_shown_zero() {
    let record: Value = serde_json::from_str(ROOT_ZETA3_VECTOR).expect("the vector reads");
    let verdicts = verdicts_of_record(&record).expect("the record's groups read");
    assert_eq!(verdicts.len(), 6);
    for v in &verdicts {
        assert_eq!(v.outcome, "nonzero", "{} {} {}: {}", v.group.location, v.group.mass_state, v.group.factor, v.detail);
        assert!(v.detail.starts_with("not_shown_zero; ") && v.detail.contains(", momentum components p"), "{}", v.detail);
        assert_eq!((v.group.r, v.group.k, v.group.graph.as_str()), (0, 0, TRIANGLE));
        assert_eq!(v.group.terms.contains(ROOT3), v.group.factor == POLYLOG, "{}", v.group.factor);
    }
    for factor in [POLYLOG, "symbolica::{}::zeta(3)"] {
        assert_eq!(verdicts.iter().filter(|v| v.group.factor == factor).count(), 3, "{factor}");
    }
}

/// The six groups of the record with a momentum in a slot of the epsilon: zero, and not zero once the coefficient of one term is
/// another. Each is refused without the rule for a momentum in a slot.
#[test]
fn the_groups_with_a_momentum_in_an_epsilon_decide_zero() {
    let mut record: Value = serde_json::from_str(MOMENTUM_VECTOR).expect("the vector reads");
    let verdicts = verdicts_of_record(&record).expect("the record's groups read");
    assert_eq!(verdicts.len(), 6);
    for v in &verdicts {
        assert_eq!(v.outcome, "zero", "{} {} {}: {}", v.group.location, v.group.mass_state, v.group.factor, v.detail);
        assert_eq!((v.group.r, v.group.k, v.group.graph.as_str()), (0, 0, TRIANGLE));
    }
    for at in 0..2 {
        let terms = record["retained_constant_groups"][at]["terms"].as_str().expect("the terms").to_owned();
        let parts = top_level_terms(&terms);
        assert!(parts.len() > 1 && parts.iter().any(|t| t.contains("::P(")), "{terms}");
        for left_out in 0..parts.len() {
            let rest: Vec<&str> = parts.iter().enumerate().filter(|(i, _)| *i != left_out).map(|(_, t)| *t).collect();
            assert!(matches!(decide(&rest.join("+")), SecondDecision::NonZero(_)), "group {at} without term {left_out}");
        }
        record["retained_constant_groups"][at]["terms"] = json!(format!("{terms}+{}", parts[0]));
    }
    let changed = verdicts_of_record(&record).expect("the changed record's groups read");
    assert!(changed.iter().filter(|v| v.group.location == "record").all(|v| v.outcome == "nonzero"));
    assert_eq!(changed.iter().filter(|v| v.outcome == "zero").count(), 4);
}

/// The record with zeta(3): its three retained groups carry external momenta and no external full slot. The second
/// decider finds them non-zero, NOT SHOWN ZERO (momentum components in every free part).
#[test]
fn the_three_groups_of_zeta3_are_non_zero_not_shown_zero() {
    let record: Value = serde_json::from_str(ZETA3_VECTOR).expect("the vector reads");
    let verdicts = verdicts_of_record(&record).expect("the record's groups read");
    assert_eq!(verdicts.len(), 3);
    for v in &verdicts {
        assert_eq!(v.outcome, "nonzero", "{} {}: {}", v.group.location, v.group.mass_state, v.detail);
        assert!(v.detail.starts_with("not_shown_zero; external components [], blade "), "{}", v.detail);
        assert!(v.detail.contains(", momentum components p"), "{}", v.detail);
        assert_eq!(v.group.factor, "symbolica::{}::zeta(3)");
        assert_eq!((v.group.r, v.group.k), (0, 0));
        assert_eq!(v.group.graph, TRIANGLE);
    }
    let places: Vec<(&str, &str)> =
        verdicts.iter().map(|v| (v.group.location.as_str(), v.group.mass_state.as_str())).collect();
    assert_eq!(
        places,
        [("record", "identified"), ("element:0", "identified"), ("element:0", "before_mass_identification")]
    );
}

#[test]
fn the_six_retained_groups_decide_zero() {
    let verdicts = verdicts_of_record(&record()).expect("the record's groups read");
    assert_eq!(verdicts.len(), 6);
    for v in &verdicts {
        assert_eq!(v.outcome, "zero", "{} {} {}: {}", v.group.location, v.group.mass_state, v.group.factor, v.detail);
        assert_eq!((v.group.r, v.group.k), (0, 0));
        assert_eq!(v.group.graph, BOX);
    }
    let places: Vec<(&str, &str)> =
        verdicts.iter().map(|v| (v.group.location.as_str(), v.group.mass_state.as_str())).collect();
    assert_eq!(
        places,
        [
            ("record", "identified"),
            ("record", "identified"),
            ("element:0", "identified"),
            ("element:0", "identified"),
            ("element:0", "before_mass_identification"),
            ("element:0", "before_mass_identification"),
        ]
    );
    let texts: BTreeSet<&str> = verdicts.iter().map(|v| &v.terms_sha256[..16]).collect();
    assert_eq!(texts, BTreeSet::from(["078e57ffd62ead32", "45416f7ed9df99e1", "7c200ea38f0eb0df", "a567f0f737045ef7"]));
}

#[test]
fn control_the_first_term_alone_is_a_non_zero() {
    let groups = groups_of_record(&record()).unwrap();
    for g in &groups {
        let terms = top_level_terms(&g.terms);
        assert_eq!(terms.len(), 3, "{}", g.factor);
        match decide(terms[0]) {
            SecondDecision::NonZero(_) => {}
            other => panic!("T0 alone of {} {}: {other}", g.location, g.factor),
        }
    }
}

#[test]
fn control_a_foreign_head_is_a_named_refusal() {
    let groups = groups_of_record(&record()).unwrap();
    for g in &groups {
        assert!(g.terms.contains(PROJP));
        let foreign = g.terms.replace(PROJP, "spenso::{spenso::tensor}::projx(");
        match decide(&foreign) {
            SecondDecision::Refused(r) => assert_eq!(r.name(), "Head", "{r}"),
            other => panic!("foreign head of {} {}: {other}", g.location, g.factor),
        }
    }
}

#[test]
fn control_one_term_dropped_is_a_non_zero() {
    let groups = groups_of_record(&record()).unwrap();
    for g in &groups {
        let terms = top_level_terms(&g.terms);
        match decide(&terms[..2].join("+")) {
            SecondDecision::NonZero(_) => {}
            other => panic!("T0+T1 of {} {}: {other}", g.location, g.factor),
        }
    }
}

/// Content outside the barred algebra is REFUSED by name, never projected away. From one admitted term (epsilon
/// with the external full slot, three barred gammas on one open line), each variant puts one piece of content
/// outside the algebra.
#[test]
fn control_content_outside_the_barred_algebra_is_refused_never_projected() {
    use zside::second_decider::{BIS, DUMMY, EPS, EXTERNAL, FULL_DIMENSION, GAMMA, MINK, PIBAR};
    let mink = |dim: &str, label: &str| format!("{MINK}({dim},{label})");
    let d = |n: u32| format!("{DUMMY}{n}");
    let hedge = |n: u32| format!("{EXTERNAL}({n},1)");
    let bis = |label: &str| format!("{BIS}(4,{label})");
    let gamma = |a: &str, b: &str, mu: &str| format!("{GAMMA}({},{},{mu})", bis(a), bis(b));
    let eps = |s: [&str; 4]| format!("{EPS}({},{},{},{})", s[0], s[1], s[2], s[3]);
    let (bar, full) = ("4", FULL_DIMENSION);
    let term = |eps_slots: [String; 4], mus: [String; 3], extra: &str| {
        let mut t = format!(
            "{}*{}*{}*{}",
            eps([&eps_slots[0], &eps_slots[1], &eps_slots[2], &eps_slots[3]]),
            gamma(&hedge(3), &d(3), &mus[0]),
            gamma(&d(3), &d(4), &mus[1]),
            gamma(&d(4), &hedge(2), &mus[2]),
        );
        if !extra.is_empty() {
            t.push('*');
            t.push_str(extra);
        }
        t
    };
    let eps_ok = || [mink(bar, &d(0)), mink(bar, &d(1)), mink(bar, &d(2)), mink(full, &hedge(0))];
    let mus_ok = || [mink(bar, &d(0)), mink(bar, &d(1)), mink(bar, &d(2))];
    // the admitted base term is decided (epsilon contracted with three barred gammas: not zero)
    match decide(&term(eps_ok(), mus_ok(), "")) {
        SecondDecision::NonZero(_) => {}
        other => panic!("the admitted base term: {other}"),
    }
    let refused = |what: &str, text: String, name: &str, detail: &str| match decide(&text) {
        SecondDecision::Refused(r) => {
            assert_eq!(r.name(), name, "{what}: {r}");
            assert!(r.to_string().contains(detail), "{what}: {r}");
        }
        other => panic!("{what} was decided ({other}), not refused"),
    };
    // a hatted gamma: a gamma whose contracted index keeps its hatted part (full dummy)
    let mut mus = mus_ok();
    mus[2] = mink(full, &d(2));
    refused("hatted gamma (full dummy)", term(eps_ok(), mus, ""), "Slot", "gamma whose Lorentz slot is not a barred dummy");
    // a hatted gamma: an evanescent dimension
    let mut mus = mus_ok();
    mus[2] = mink("-4+gammalooprs::{}::dim", &d(2));
    refused("hatted gamma (dim-4)", term(eps_ok(), mus, ""), "Slot", "gamma whose Lorentz slot is not a barred dummy");
    // a free D-dimensional index on a gamma (not projected by the epsilon or PiBar)
    let mut mus = mus_ok();
    mus[2] = mink(full, &hedge(1));
    refused("free full index on a gamma", term(eps_ok(), mus, ""), "Slot", "gamma whose Lorentz slot is not a barred dummy");
    // a contracted index of the epsilon that keeps its hatted part
    let mut slots = eps_ok();
    slots[2] = mink(full, &d(2));
    refused("full dummy on the epsilon", term(slots, mus_ok(), ""), "Slot", "full dummy slot (hatted part not admitted)");
    // one external full slot used twice (several external slots are admitted, each used exactly once)
    let slots = [mink(bar, &d(0)), mink(bar, &d(1)), mink(full, &hedge(0)), mink(full, &hedge(0))];
    let twice = format!(
        "{}*{}*{}",
        eps([&slots[0], &slots[1], &slots[2], &slots[3]]),
        gamma(&hedge(3), &d(3), &mink(bar, &d(0))),
        gamma(&d(3), &hedge(2), &mink(bar, &d(1))),
    );
    refused("one external full slot used twice", twice, "Incidence", "external full Lorentz slot hedge");
    // PiBar whose first slot is a full dummy (a hatted contraction)
    let pibar = format!("{PIBAR}({},{})", mink(full, &d(5)), mink(bar, &d(6)));
    refused("PiBar on a full dummy", term(eps_ok(), mus_ok(), &pibar), "Slot", "full dummy slot (hatted part not admitted)");
    // a hatted metric and a hatted vector component: heads outside the grammar
    let metric = format!("spenso::{{spenso::tensor}}::g({},{})", mink(full, &d(5)), mink(full, &d(6)));
    refused("hatted metric", term(eps_ok(), mus_ok(), &metric), "Head", "a factor outside the grammar");
    let vector = format!("gammalooprs::{{}}::p({})", mink(full, &d(5)));
    refused("hatted vector component", term(eps_ok(), mus_ok(), &vector), "Head", "a factor outside the grammar");
}

#[test]
fn control_a_record_that_is_not_direct_or_names_another_graph_is_refused() {
    let mut r = record();
    r.as_object_mut().unwrap().remove("retained_constant_groups");
    assert!(groups_of_record(&r).unwrap_err().contains("not a direct record"));
    let mut r = record();
    r["retained_constant_groups"][0]["graph"] = json!("another");
    assert!(groups_of_record(&r).unwrap_err().contains("names the graph another"));
    let mut r = record();
    r["elements"][0]["retained_constant_groups"][0]["mass_state"] = json!("both");
    assert!(groups_of_record(&r).unwrap_err().contains("unknown mass_state"));
}
