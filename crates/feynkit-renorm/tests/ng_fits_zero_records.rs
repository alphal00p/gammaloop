//! The closing's zero decisions keep their typed record with the fields they were taken in
//! (`order_loop::ClosingZero`); the Wess-Zumino check returns them per class and the step publishes them
//! (`order_loop::published_zero_decisions`, which refuses a missing record, a record on other fields and a non-zero
//! one by name); a source scan of the `sm_ng` step's files enumerates every raw field constructor, alias and
//! prime-sized literal (any spelling the normaliser reduces), each outside the named exemptions refused, and refuses
//! the plant (`PrimeField::new(2_146_435_201)` in `decided_zero`).

mod ng_fits_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    bases::all_order_basis_on,
    classes::canonical,
    exact::ZeroFields,
    order_loop::{ClosingZero, published_zero_decisions, wess_zumino_check},
    orders::step_zero_fields,
};
use ng_fits_support::*;

/// The Wess-Zumino check of `b E` (`b^2 = 0`) on `sm_ng` returns, per class it touched, the typed decision with
/// the step's fields (after the reconstructions' window, not the standard pair), whose record names them; the
/// boundary publishes them, and refuses by name a record on the standard pair (`ZeroRecordFields`), a class without
/// its own record (`ZeroRecordMissing`: dropped, or another class's) and a non-zero record (`ZeroRecordNonZero`).
#[test]
fn the_closing_keeps_and_publishes_its_typed_zero_decisions_per_class() {
    let ng = sm_ng(1);
    let ctx = context(&ng, 1);
    let q = canonical(&ng, &class(&["Qbar", "Q", "B"]));
    let b0 = all_order_basis_on(&ng, 0, 1, Some(std::slice::from_ref(&q))).unwrap();
    let e0 = b0.elements.iter().find(|e| e.form == 'b').unwrap();
    let image = ctx.image("b", &e0.name, &e0.functional).unwrap();
    let touched = wess_zumino_check(&ctx, &image).unwrap();
    assert!(touched.len() >= 2, "{}", touched.len());
    let step = step_zero_fields(&ng).primes();
    assert_ne!(step, ZeroFields::standard().primes());
    // the fields of every decision: the four of the one function
    let fields: Vec<u64> = feynkit_renorm::exact::decision_fields().iter().map(|f| f.field.p()).collect();
    for (c, z) in &touched {
        assert!(z.zero());
        // the decision's own fields, the record's derive from them
        assert_eq!(z.decision.as_ref().unwrap().fields().primes(), fields.as_slice());
        assert_eq!(z.primes(), fields);
        assert!(z.what.contains("D-4"), "{}", z.what);
        let rec = z.record();
        for p in step {
            assert!(rec.contains(&p.to_string()), "{rec}");
        }
        // a written zero has no decision of the rule; a decided one names the fields in its own record too
        if let Some(d) = &z.decision {
            assert!(d.record().contains(&step[0].to_string()), "{}", d.record());
        }
        assert!(!c.is_empty());
    }
    // the classes the closing expects a record of, computed apart from the decisions
    let expected = feynkit_renorm::order_loop::wess_zumino_classes(&ctx, &image).unwrap();
    assert_eq!(expected.len(), touched.len());
    let published = published_zero_decisions(&ng, &expected, &touched).unwrap();
    let rows = published.as_array().unwrap();
    assert_eq!(rows.len(), touched.len());
    for (row, (c, _)) in rows.iter().zip(&touched) {
        assert_eq!(row["class"], serde_json::json!(c));
        assert_eq!(row["primes"], serde_json::json!(fields));
        assert_eq!(row["zero"], true);
    }
    let refused = |records: Vec<(Vec<String>, ClosingZero)>, name: &str| {
        let e = published_zero_decisions(&ng, &expected, &records)
            .unwrap_err()
            .to_string();
        assert!(e.contains(name), "{e}");
    };
    // The fields are the decision's own, so a record can carry no fields but those its decision was taken in. (3C-a)
    // a genuine decision taken in other fields: no such decision can be made, the two-prime numeric route that made
    // it (sm_one_family, after_reconstruction(10)) is removed and refused ZeroFieldsNotTheStep before any evaluation;
    // every decision is taken in the four fields of the one function
    let one = feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap();
    let other_fields = feynkit_renorm::orders::certified_zero_in(
        &one,
        &feynkit_renorm::functional::LocalFunctional::default(),
        &feynkit_renorm::dirac_basis::DecisionRule::interim(),
        None,
        &ZeroFields::after_reconstruction(10),
    );
    assert!(
        other_fields.as_ref().is_err_and(|e| e.to_string().contains("ZeroFieldsNotTheStep")),
        "{other_fields:?}"
    );
    // (3C-b) a decision by numbers (no cross-check; outside the crate no fields can be stated for it)
    let mut planted = touched.clone();
    planted[0].1.decision = Some(feynkit_renorm::dirac_basis::ZeroDecision::Numbers {
        zero: true,
        dimensions: "D = [4]".into(),
        fields: Default::default(),
    });
    refused(planted, "ZeroRecordNotCertified");
    // (3C-c) a decision of the dimensions alone after the exact reduction refused
    let mut planted = touched.clone();
    planted[0].1.decision = Some(feynkit_renorm::dirac_basis::ZeroDecision::DimensionsAfterRefusal {
        zero: true,
        dimensions: "D = [4]".into(),
        refusal: feynkit_renorm::dirac_basis::ExactRefusal::Size {
            step: "reduction",
            what: "terms",
            size: 100,
            limit: 10,
        },
        fields: Default::default(),
    });
    refused(planted, "ZeroRecordNotCertified");
    // a decision cross-checked by both rules but whose fields were not evaluated by the decision (decide_zero called
    // directly; its caller evaluated the dimension rule): no fields, refused by its fields
    let mut planted = touched.clone();
    planted[0].1.decision = Some(feynkit_renorm::dirac_basis::ZeroDecision::Dimensions {
        zero: true,
        dimensions: "D = [4]".into(),
        fields: Default::default(),
    });
    assert!(planted[0].1.primes().is_empty());
    refused(planted, "ZeroRecordFields");
    // plant 2: the first class's record dropped (the second class's record in its place)
    let mut planted = touched.clone();
    planted[0].1 = touched[1].1.clone();
    refused(planted, "ZeroRecordMissing");
    // plant 3: a class twice
    let mut planted = touched.clone();
    planted.push(touched[0].clone());
    refused(planted, "ZeroRecordDuplicate");
    // Records genuinely dropped, and a record not expected
    refused(touched[1..].to_vec(), "ZeroRecordMissing");
    refused(Vec::new(), "ZeroRecordMissing");
    let mut planted = touched.clone();
    let mut other = touched[0].clone();
    other.0 = vec!["X".to_owned(), "Y".to_owned()];
    planted.push(other);
    refused(planted, "ZeroRecordExtra");
    // A record of a longer class whose text ends with the offered class's text is refused (the class is
    // compared structurally)
    let mut planted = touched.clone();
    let mut longer = vec!["B".to_owned()];
    longer.extend(touched[0].0.iter().cloned());
    planted[0].1.class = longer.clone();
    planted[0].1.what = format!("D-4: b P X_1 on {}", longer.join(" "));
    refused(planted, "ZeroRecordMissing");
    // plant 4: a non-zero decision published as consumed
    let g = canonical(&ng, &class(&["Qbar", "Q", "gh_W"]));
    let b1 = all_order_basis_on(&ng, 1, 1, Some(std::slice::from_ref(&g))).unwrap();
    let e1 = b1.elements.iter().find(|e| e.form == 'b').unwrap();
    let d = feynkit_renorm::orders::certified_zero_in(
        &ng,
        &e1.functional,
        &feynkit_renorm::dirac_basis::DecisionRule::interim(),
        None,
        &step_zero_fields(&ng),
    )
    .unwrap();
    assert!(!d.zero());
    let mut planted = touched.clone();
    planted[0].1.decision = Some(d);
    refused(planted, "ZeroRecordNonZero");
    // Every decided record reached the boundary's record hook with its own identity (the typed decision's `what`)
    let hooked = feynkit_renorm::ng_cert::identified_records();
    for (_, z) in touched.iter().filter(|(_, z)| z.decision.is_some()) {
        assert!(
            hooked.iter().any(|(b, id, o)| *b == feynkit_renorm::ng_cert::Boundary::ZeroDecision
                && *id == z.what
                && *o == feynkit_renorm::ng_cert::Outcome::Zero),
            "{}: {hooked:?}",
            z.what
        );
    }
}

// ------------------------------------------------------------------------------ the raw-constructor scan

/// The files of the `sm_ng` step's zero decisions and fits: the closing, the reader of the step's inputs, the tree
/// side, the step of the ladder, the fits and their verification, the BRST decisions, the decisions themselves; and
/// the restoring solve and its graded route, the flavour checks, the sm_ng reader's decoding, the Laurent data, the
/// order-1 step and the native bases.
const PATH_FILES: [&str; 15] = [
    "order_loop.rs",
    "order_loop/order_step.rs",
    "tree_side.rs",
    "mu_ladder/order_l.rs",
    "orders.rs",
    "matching.rs",
    "brst.rs",
    "dirac_basis.rs",
    "st_solve.rs",
    "st_solve/graded.rs",
    "flavour_checks.rs",
    "forest_keys/ng_decode.rs",
    "laurent_data.rs",
    "mu_ladder/order1.rs",
    "bases/native.rs",
];

/// The raw constructors of a prime field, a prime sequence or a pair of zero fields, as the normaliser writes them
/// (whitespace removed, `<T>::` written `T::`), each followed by a non-identifier character (a call, a function
/// value).
const RAW: [&str; 11] = [
    "PrimeField::new",
    "PrimeField::find",
    "PrimeField::standard",
    "PrimeField::second",
    "PrimeSequence::new",
    "PrimeSequence::standard",
    "ZeroFields::new",
    "ZeroFields::standard",
    "ZeroFields::after_reconstruction",
    "ZeroFields::after_primes",
    "Zp64::new",
];

/// The field types whose alias (`use ... PrimeField as X`) would hide a constructor from the scan.
const TYPES: [&str; 4] = ["PrimeField", "PrimeSequence", "ZeroFields", "Zp64"];

/// Literals from this value on (decimal, hexadecimal, octal, binary; underscores and type suffixes dropped; in code
/// or in a string) count as prime-sized.
const PRIME_SIZED: u128 = 1 << 24;

/// The line without its `//` comment.
fn without_comment(line: &str) -> &str {
    match line.find("//") {
        Some(k) => &line[..k],
        None => line,
    }
}

/// The numeric literals of a line with their values (a literal starts at a digit not preceded by an identifier
/// character).
fn literals(line: &str) -> Vec<u128> {
    let b = line.as_bytes();
    let mut out = Vec::new();
    let mut k = 0;
    while k < b.len() {
        let starts = b[k].is_ascii_digit()
            && (k == 0
                || !(b[k - 1].is_ascii_alphanumeric() || b[k - 1] == b'_' || b[k - 1] == b'.'));
        if !starts {
            k += 1;
            continue;
        }
        let (radix, mut j) = match (b[k], b.get(k + 1)) {
            (b'0', Some(b'x' | b'X')) => (16, k + 2),
            (b'0', Some(b'o' | b'O')) => (8, k + 2),
            (b'0', Some(b'b' | b'B')) => (2, k + 2),
            _ => (10, k),
        };
        let mut digits = String::new();
        while j < b.len() && ((b[j] as char).is_digit(radix) || b[j] == b'_') {
            if b[j] != b'_' {
                digits.push(b[j] as char);
            }
            j += 1;
        }
        if let Ok(v) = u128::from_str_radix(&digits, radix) {
            out.push(v);
        } else if !digits.is_empty() {
            out.push(u128::MAX);
        }
        // a suffix (u64, usize, ...) is part of the literal
        while j < b.len() && (b[j].is_ascii_alphanumeric() || b[j] == b'_') {
            j += 1;
        }
        k = j;
    }
    out
}

/// Every offence of a source text by spelling: raw constructors (normalised), aliases of the field types and
/// prime-sized literals (`literal <value>`).
fn offences(text: &str) -> BTreeMap<String, usize> {
    let mut out: BTreeMap<String, usize> = BTreeMap::new();
    // the raw constructors on the WHOLE text, comments dropped line by line, whitespace and newlines removed
    // (a constructor split over two lines is one constructor)
    let joined: String = text.lines().map(without_comment).collect::<Vec<_>>().join("\n");
    {
        let mut code: String = joined.chars().filter(|c| !c.is_whitespace()).collect();
        for t in TYPES {
            code = code.replace(&format!("<{t}>::"), &format!("{t}::"));
        }
        for raw in RAW {
            let mut from = 0;
            while let Some(k) = code[from..].find(raw) {
                let at = from + k;
                let before = code[..at].chars().last();
                let after = code[at + raw.len()..].chars().next();
                let own = !matches!(before, Some(c) if c.is_alphanumeric() || c == '_')
                    && !matches!(after, Some(c) if c.is_alphanumeric() || c == '_');
                if own {
                    *out.entry(raw.to_owned()).or_default() += 1;
                }
                from = at + raw.len();
            }
        }
    }
    // the aliases on the WHOLE text, comments dropped line by line (an alias split over two lines is one alias)
    let words: Vec<&str> = joined
        .split(|c: char| !(c.is_alphanumeric() || c == '_'))
        .filter(|w| !w.is_empty())
        .collect();
    for w in words.windows(2) {
        if TYPES.contains(&w[0]) && w[1] == "as" {
            *out.entry(format!("{} as", w[0])).or_default() += 1;
        }
    }
    for line in text.lines() {
        let line = without_comment(line);
        for v in literals(line) {
            if v >= PRIME_SIZED {
                *out.entry(format!("literal {v}")).or_default() += 1;
            }
        }
    }
    out
}

/// The named exemptions of the step's files: (file, spelling, count, why it does not choose the fields of a
/// decision on the `sm_ng` path).
const EXEMPT: [(&str, &str, usize, &str); 21] = [
    (
        "tree_side.rs",
        "PrimeField::standard",
        1,
        "component_of: a diagnostic label of a refusal message (which chiral component is non-zero), no decision",
    ),
    (
        "mu_ladder/order_l.rs",
        "ZeroFields::standard",
        3,
        "key_zero_tests refuses a symbolic model at entry (check_independent), and its zero_test_row (called only inside it); dimension_rule names the step's pair in its ZeroFieldsNotTheStep refusal only (no decision) (the standard pair stands for the four fields of exact::decision_fields, and ng_cert::admit_fields / text_zero_rules refuse it on a symbolic model, ZeroFieldsNotTheStep)",
    ),
    (
        "orders.rs",
        "ZeroFields::standard",
        4,
        "the numeric branch of step_zero_fields; the bodies of the wrappers certified_zero_under, zero_in_check, zero_in_construction (now zero_in_construction_evidence) (their guard refuses a symbolic model); zero_in_check_certified takes step_zero_fields",
    ),
    (
        "st_solve.rs",
        "PrimeField::standard",
        3,
        "the in-crate unit tests of the solve (cfg(test) mod tests: the_class_condition_is_not_sufficient, the_failing_part_is_located, uncovered_failing_rows_are_refused): fixed small systems, never on the step path",
    ),
    (
        "orders.rs",
        "ZeroFields::after_reconstruction",
        1,
        "step_zero_fields: THE step's fields of a symbolic model; a symbolic decision takes no other (ZeroFieldsNotTheStep)",
    ),
    (
        "orders.rs",
        "PrimeSequence::standard",
        1,
        "verification_prime: the reconstructions' sequence (the window before the step's zero fields)",
    ),
    (
        "matching.rs",
        "PrimeSequence::standard",
        2,
        "OrderContext::prime and verification_field: the reconstructions' sequence (the window before the step's zero fields; reconstruct_with refuses a reconstruction that reaches them)",
    ),
    (
        "matching.rs",
        "literal 8531350866139611136",
        1,
        "VERIFICATION_SEED: the seed offset of the verification points, no field",
    ),
    (
        "matching.rs",
        "PrimeField::new",
        7,
        "the in-crate unit tests of the elimination (cfg(test) mod linalg_fast_tests): fixed small systems, never on the step path",
    ),
    (
        "matching.rs",
        "PrimeField::standard",
        5,
        "the same unit tests",
    ),
    (
        "matching.rs",
        "literal 6364136223846793005",
        1,
        "a constant of the generator of the same unit tests, no field",
    ),
    (
        "matching.rs",
        "literal 1442695040888963407",
        1,
        "a constant of the generator of the same unit tests, no field",
    ),
    (
        "matching.rs",
        "literal 1311768467463790320",
        1,
        "a seed of the same unit tests, no field",
    ),
    (
        "matching.rs",
        "literal 18369614221190020847",
        1,
        "a seed of the same unit tests, no field",
    ),
    (
        "matching.rs",
        "literal 11063223766036525858",
        1,
        "a seed of the same unit tests, no field",
    ),
    (
        "dirac_basis.rs",
        "ZeroFields::standard",
        5,
        "the wrappers functional_is_zero, vanishes_modulo_group and the entries decide_key_difference, decide_text_zero, which refuse a symbolic model at entry",
    ),
    // the files added to PATH_FILES
    (
        "flavour_checks.rs",
        "PrimeField::standard",
        2,
        "covariance's numeric route (a symbolic model returns covariance_in_fields, through ng_cert, first); diagonal_reduction, a check of the flavour checks' own runs (run_checks), not on the step's path",
    ),
    (
        "flavour_checks.rs",
        "literal 90500669461573",
        1,
        "random_rotations: the seed tag \"ROTATE\" of a sample stream, no field",
    ),
    (
        "flavour_checks.rs",
        "literal 77246283467865",
        1,
        "family_points: the seed tag \"FAMILY\" of a sample stream, no field",
    ),
    (
        "bases/native.rs",
        "PrimeField::standard",
        2,
        "OrderBases::generate_at (the bases' generation, an input of the step written apart: a full-rank selection, fail-safe) and compare (a comparison of two bases, not on the step's path)",
    ),
    (
        "bases/native.rs",
        "PrimeField::second",
        1,
        "compare: the second prime of a comparison of two bases, not on the step's path",
    ),
];

fn read(path: &str) -> String {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    std::fs::read_to_string(root.join(path)).unwrap()
}

/// The offences of a file outside its exemptions (spelling, found, exempt).
fn outside(path: &str, text: &str) -> Vec<String> {
    let found = offences(text);
    let mut bad = Vec::new();
    for (spelling, n) in &found {
        let allowed = EXEMPT
            .iter()
            .find(|(f, s, _, _)| *f == path && s == spelling)
            .map_or(0, |e| e.2);
        if *n != allowed {
            bad.push(format!("{path}: {spelling} x {n} (exempt {allowed})"));
        }
    }
    for (f, s, n, _) in EXEMPT {
        if f == path && n > 0 && !found.contains_key(s) {
            bad.push(format!("{path}: {s} x 0 (exempt {n}: a stale exemption)"));
        }
    }
    bad
}

/// The scan, planted controls first (every spelling counted, comments not), then every file of the step's path:
/// each offence is one of the named exemptions with exactly its count.
#[test]
fn no_raw_field_constructor_or_prime_literal_on_the_sm_ng_step_path() {
    let planted = [
        (
            "let f = crate::exact::PrimeField :: new (7);",
            "PrimeField::new",
        ),
        ("let f = <PrimeField>::standard();", "PrimeField::standard"),
        ("let fs = ps.map(PrimeField::new);", "PrimeField::new"),
        (
            "let s = exact::PrimeSequence::new(3, 9);",
            "PrimeSequence::new",
        ),
        ("let z = ZeroFields::new(a, b)?;", "ZeroFields::new"),
        // a call over two lines, and one of the fields after the reconstruction
        ("let _ = crate::exact::PrimeField::\n second();", "PrimeField::second"),
        ("let f = crate::exact::ZeroFields::after_reconstruction(2);", "ZeroFields::after_reconstruction"),
        ("let f = ZeroFields ::\n    after_primes(&used)?;", "ZeroFields::after_primes"),
        ("let z = Zp64::new(5);", "Zp64::new"),
        ("use crate::exact::PrimeField as Field;", "PrimeField as"),
        ("use crate::exact::{ZeroFields as Z};", "ZeroFields as"),
        // an alias split over two lines
        ("use crate::exact::PrimeField\n    as Field;", "PrimeField as"),
        ("let p = 2_146_435_201u64;", "literal 2146435201"),
        ("let p = 0x7FEF_FFC1;", "literal 2146435009"),
        (
            "let p: u64 = \"2146435201\".parse()?;",
            "literal 2146435201",
        ),
    ];
    for (text, spelling) in planted {
        assert_eq!(
            offences(text).get(spelling),
            Some(&1),
            "{text}: {:?}",
            offences(text)
        );
    }
    for quiet in [
        "// PrimeField::new(2_146_435_201)",
        "let x = PrimeField::newer(1);",
        "let n = 16_777_215;",
        "fn y_2146435201() {}",
        "let v = 1.5e10;",
    ] {
        assert!(offences(quiet).is_empty(), "{quiet}: {:?}", offences(quiet));
    }
    let mut bad = Vec::new();
    for path in PATH_FILES {
        bad.extend(outside(path, &read(path)));
    }
    assert!(
        bad.is_empty(),
        "raw field constructors or prime literals on the sm_ng step path: {bad:#?}"
    );
}

/// The plant, reproduced in memory on `order_loop.rs` (the source on disk is not touched): a symbolic branch in
/// `decided_zero` that takes `ZeroFields::new(PrimeField::new(2_146_435_201), PrimeField::second())` is refused
/// by the scan, naming each spelling.
#[test]
fn the_reviews_plant_in_decided_zero_is_refused() {
    let text = read("order_loop.rs");
    let anchor = "    let fields = crate::orders::step_zero_fields(model);\n";
    assert_eq!(text.matches(anchor).count(), 1);
    let plant = "    let fields = if model.is_symbolic() { crate::exact::ZeroFields::new(crate::exact::PrimeField::new(2_146_435_201).unwrap(), crate::exact::PrimeField::second()).unwrap() } else { fields };\n";
    let mutated = text.replacen(anchor, &format!("{anchor}{plant}"), 1);
    assert!(outside("order_loop.rs", &text).is_empty());
    let bad = outside("order_loop.rs", &mutated);
    for spelling in [
        "ZeroFields::new",
        "PrimeField::new",
        "PrimeField::second",
        "literal 2146435201",
    ] {
        assert!(
            bad.iter().any(|b| b.contains(&format!("{spelling} x 1"))),
            "{spelling}: {bad:#?}"
        );
    }
}
