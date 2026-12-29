//! The rules E8 and E9 of the decider together: the constant `3^(1/2)*HI(1,0,om1)` of massive integrals, and the number
//! of generations with the row labels; and the refusal of two labels of one vertex.

use serde_json::Value;
use zside::second_decider::{
    decide, decide_terms, NonZeroWitness, SecondDecision, COUPLINGS, GENERATIONS, MAX_LABEL, PI, POLYLOG, ROOT3,
    ROW_LABEL, ZETA3,
};
use zside::sha256::sha256_hex;
use zside::verdicts_of_record;

/// A made-up record with both (`vectors/README.md`): in each group the terms with `lab(18,3)` and those with
/// `lab(19,3)` are the same.
const VECTOR: &str = include_str!("vectors/record_root_rows.json");
const VECTOR_SHA256: &str = "fbbc7035818c7c5c0fee53bba8c03951b9120e582c6f60905b9d75b5a65df3b7";

/// `PiBar(hedge(3), d_mu) gammabar(d_mu)` on the open line, a tensor that is not zero; `mu` only names the dummy.
fn x(mu: u32) -> String {
    let bar = format!(
        "spenso::{{spenso::representation,spenso::self_dual}}::mink(4,spenso::{{spenso::dummy-index}}::d_{mu})"
    );
    let hedge = |n: u32| format!("gammalooprs::{{spenso::index}}::hedge({n},1)");
    let bis = |n: u32| format!("spenso::{{spenso::representation,spenso::self_dual}}::bis(4,{})", hedge(n));
    let full = format!("spenso::{{spenso::representation,spenso::self_dual}}::mink(gammalooprs::{{}}::dim,{})", hedge(3));
    format!(
        "spenso::{{spenso::tensor}}::PiBar({full},{bar})*spenso::{{linear,spenso::tensor}}::gamma({},{},{bar})",
        bis(2),
        bis(1)
    )
}

fn lab(a: u32, b: u32) -> String {
    format!("{ROW_LABEL}({a},{b})")
}

fn zero(what: &str, text: &str) {
    assert_eq!(decide(text), SecondDecision::Zero, "{what}");
}

fn non_zero(what: &str, text: &str) -> NonZeroWitness {
    match decide(text) {
        SecondDecision::NonZero(w) => w,
        other => panic!("{what}: {other}"),
    }
}

fn not_shown_zero(what: &str, text: &str) {
    let w = non_zero(what, text);
    assert!(!w.admitted, "{what}: {w}");
}

fn refused(what: &str, text: &str, name: &str) {
    match decide(text) {
        SecondDecision::Refused(r) => assert_eq!(r.name(), name, "{what}: {r}"),
        other => panic!("{what} was decided ({other}), not refused"),
    }
}

/// `first X - second X'`: zero exactly if the two products of scalars are the same.
fn difference(first: &str, second: &str) -> String {
    format!("{first}*{}+-1*{second}*{}", x(0), x(5))
}

#[test]
fn two_labels_of_one_vertex_are_refused() {
    let with = |rows: &[String]| format!("{}*{}", rows.join("*"), x(0));
    for rows in [[lab(18, 3), lab(19, 3)], [lab(19, 3), lab(18, 3)], [lab(0, 0), lab(1, 0)]] {
        refused("two rows of one vertex", &with(&rows), "Scalar");
    }
    let both = with(&[lab(1, 6), lab(2, 6)]);
    refused("with the constant and N_g", &format!("{GENERATIONS}*{ROOT3}*{POLYLOG}*{both}"), "Scalar");
    refused("the third label is of the first one's vertex", &with(&[lab(1, 2), lab(1, 3), lab(4, 2)]), "Scalar");
    refused("the same label twice", &with(&[lab(18, 3), lab(18, 3)]), "Scalar");
    refused("three vertices", &with(&[lab(1, 2), lab(1, 3), lab(1, 4)]), "Limit");
    // two vertices, with the same first number or not; and the two rows of one vertex in two terms
    not_shown_zero("two vertices", &with(&[lab(18, 3), lab(18, 5)]));
    not_shown_zero("two vertices", &with(&[lab(18, 3), lab(19, 5)]));
    let (first, second) = (difference(&lab(1, 6), &lab(1, 6)), difference(&lab(2, 6), &lab(2, 6)));
    zero("both rows, each zero", &format!("{first}+{second}"));
}

#[test]
fn the_constant_n_g_and_the_labels_are_variables_beside_each_other() {
    let (c, a, b) = (format!("{ROOT3}*{POLYLOG}"), lab(1, 6), lab(2, 6));
    let all = format!("{c}*{GENERATIONS}^2*{a}*{ZETA3}");
    let turned = format!("{a}*{ZETA3}*{POLYLOG}*{GENERATIONS}*{ROOT3}*{GENERATIONS}");
    zero("the same product in another order", &difference(&all, &turned));
    for (what, first, second) in [
        ("the other row", format!("{c}*{a}"), format!("{c}*{b}")),
        ("a label or none", format!("{c}*{a}"), c.clone()),
        ("N_g or none", format!("{c}*{GENERATIONS}"), c.clone()),
        ("N_g or 3", format!("{c}*{GENERATIONS}"), format!("3*{c}")),
        ("the constant or none, with a label", format!("{c}*{a}"), a.clone()),
        ("the root or none, with a label", format!("{c}*{a}"), format!("{POLYLOG}*{a}")),
        ("the constant or zeta(3), with a label", format!("{c}*{a}"), format!("{ZETA3}*{a}")),
        ("the constant or N_g", c.clone(), GENERATIONS.into()),
        ("the constant or a label", c.clone(), a.clone()),
        ("N_g or a label", GENERATIONS.into(), a.clone()),
    ] {
        not_shown_zero(what, &difference(&first, &second));
    }
    // none is shown zero alone, and only N_g alone is a proof
    for (what, scalars, admitted) in [
        ("c", c.clone(), false),
        ("a label", a.clone(), false),
        ("N_g", GENERATIONS.into(), true),
        ("N_g c", format!("{GENERATIONS}*{c}"), false),
        ("N_g and a label", format!("{GENERATIONS}*{a}"), false),
    ] {
        let w = non_zero(what, &format!("{scalars}*{}", x(0)));
        assert_eq!(w.admitted, admitted, "{what}: {w}");
    }
    // a term that is a proof by itself is one beside them only if they stand with another coupling
    let g = COUPLINGS[0];
    for scalars in [&c, &a, &format!("{GENERATIONS}*{a}"), &format!("{c}*{b}")] {
        not_shown_zero("the same rest", &format!("{}+{scalars}*{}", x(0), x(5)));
        let w = non_zero("another coupling", &format!("{g}*{}+{scalars}*{}", x(0), x(5)));
        assert!(w.admitted && w.monomial == g, "{w}");
    }
}

/// The made-up record: every group is zero, and each row by itself. No term is refused or shown zero alone, and with
/// one term in the other row, without the constant or with `N_g` the group is not shown zero. The two labels as one
/// leave it zero.
#[test]
fn a_record_with_labels_and_the_constant_is_zero_row_by_row() {
    assert_eq!(sha256_hex(VECTOR.as_bytes()), VECTOR_SHA256);
    let record: Value = serde_json::from_str(VECTOR).expect("the vector reads");
    let verdicts = verdicts_of_record(&record).expect("the record's groups read");
    assert_eq!(verdicts.len(), 12);
    let rows = [lab(18, 3), lab(19, 3)];
    let (mut with_the_constant, mut moved) = (0, 0);
    for v in &verdicts {
        let (what, terms) = (format!("{} {} {}", v.group.location, v.group.mass_state, v.group.factor), &v.group.terms);
        assert_eq!(v.outcome, "zero", "{what}: {}", v.detail);
        let parts: Vec<&str> = terms.split_inclusive("𝜋^(-2)").map(|t| t.trim_start_matches('+')).collect();
        assert_eq!((parts.len(), parts.join("+")), (6, terms.clone()), "{what}");
        assert_eq!(decide_terms(&parts), SecondDecision::Zero, "{what}");
        let constant = parts.iter().filter(|t| t.contains(ROOT3) && t.contains(POLYLOG)).count();
        assert!(constant == if v.group.factor.contains(POLYLOG) { 6 } else { 0 }, "{what}: {constant}");
        with_the_constant += usize::from(constant == 6);
        for (row, other) in [(&rows[0], &rows[1]), (&rows[1], &rows[0])] {
            let own: Vec<&str> = parts.iter().filter(|t| t.contains(row.as_str())).copied().collect();
            assert_eq!(own.len(), 3, "{what} {row}");
            assert_eq!(decide_terms(&own), SecondDecision::Zero, "{what} {row}");
            for term in own {
                not_shown_zero(&format!("{what}: a term alone"), term);
                moved += 1;
                let more = term.replace(row.as_str(), &format!("{GENERATIONS}*{row}"));
                let mut changed = vec![term.replace(row.as_str(), other), more];
                if constant == 6 {
                    changed.push(term.replace(&format!("*{POLYLOG}"), ""));
                }
                for by in changed {
                    assert_ne!(by, term);
                    not_shown_zero(&what, &terms.replace(term, &by));
                }
            }
        }
        let one_row = terms.replace(rows[0].as_str(), &rows[1]);
        assert_ne!(&one_row, terms);
        assert_eq!(decide(&one_row), SecondDecision::Zero, "{what}: the rows as one");
    }
    assert_eq!((with_the_constant, moved), (6, 72));
}

#[test]
fn products_of_labels_are_told_apart_by_every_number() {
    let two = |p: (u32, u32), q: (u32, u32)| format!("{}*{}", lab(p.0, p.1), lab(q.0, q.1));
    for (what, first, second) in [
        ("one label the same, the other's a", two((18, 3), (19, 5)), two((18, 3), (18, 5))),
        ("one label the same, the other's b", two((18, 3), (19, 5)), two((18, 3), (19, 7))),
        ("the pairing changed", two((1, 2), (3, 4)), two((1, 4), (3, 2))),
        ("a and b changed", two((1, 2), (3, 4)), two((2, 1), (4, 3))),
        ("only b, one label", lab(18, 3), lab(18, 5)),
    ] {
        not_shown_zero(what, &difference(&first, &second));
        match decide_terms(&[format!("{first}*{}", x(0)), format!("-1*{second}*{}", x(5))]) {
            SecondDecision::NonZero(w) => assert!(!w.admitted, "{what}: {w}"),
            other => panic!("{what}: {other}"),
        }
    }
    zero("the same product", &difference(&two((1, 2), (3, 4)), &two((3, 4), (1, 2))));
}

/// A label beside a term without one, at another power of pi, zeta(3) or N_g: the rest is the same, so no proof.
#[test]
fn a_label_at_another_power_of_a_number_takes_the_proof_away() {
    for other in [format!("{PI}^(-2)"), PI.into(), ZETA3.into(), GENERATIONS.into(), format!("{GENERATIONS}^2")] {
        let row = lab(18, 3);
        for text in [format!("{row}*{other}*{}+{}", x(0), x(5)), format!("{row}*{}+{other}*{}", x(0), x(5))] {
            not_shown_zero(&other, &text);
        }
        assert!(non_zero(&other, &format!("{other}*{}", x(0))).admitted, "{other} alone");
    }
    let n = format!("{GENERATIONS}*{}", lab(18, 3));
    not_shown_zero("(N_g - 1) lab X", &difference(&n, &lab(18, 3)));
    not_shown_zero("N_g lab X", &format!("{n}*{}", x(0)));
}

#[test]
fn the_spellings_and_the_largest_numbers() {
    let top = MAX_LABEL - 1;
    for (what, factor, name) in [
        ("a label in brackets", "(UFO::{}::lab(18,3))".into(), "Head"),
        ("a label in brackets to the first power", "(UFO::{}::lab(18,3))^1".into(), "Scalar"),
        ("letters after a label", "UFO::{}::lab(18,3)extra".into(), "Scalar"),
        ("a second pair of brackets", "UFO::{}::lab(18,3)(1,2)".into(), "Scalar"),
        ("N_g in brackets", "(UFO::{}::N_g)".into(), "Head"),
        ("N_g without its name space, with a power", "N_g^(2)".into(), "Scalar"),
        ("the first number too large", lab(MAX_LABEL, 0), "Label"),
        ("the second number too large", lab(0, MAX_LABEL), "Label"),
        ("N_g to the power 65", format!("{GENERATIONS}^65"), "Scalar"),
    ] {
        let text = format!("{factor}*{}", x(0));
        refused(what, &text, name);
        assert_eq!(decide_terms(&[text.as_str()]), decide(&text), "{what}");
    }
    for factor in [lab(0, 0), lab(top, top), format!("{}*{}", lab(top, 0), lab(0, top))] {
        not_shown_zero(&factor, &format!("{factor}*{}", x(0)));
        zero(&factor, &difference(&factor, &factor));
    }
    not_shown_zero("the largest numbers apart", &difference(&lab(top, top), &lab(top, top - 1)));
    assert!(non_zero("N_g^64", &format!("{GENERATIONS}^64*{}", x(0))).admitted);
    for square in [format!("{GENERATIONS}^(2)"), format!("({GENERATIONS})^2"), format!("{GENERATIONS}*{GENERATIONS}")] {
        zero(&square, &difference(&square, &format!("{GENERATIONS}^2")));
    }
}

/// `3^(1/2)` alone and `HI(1,0,om1)` alone each take the proof away, at every power, with `N_g` or a coupling; the
/// reader of a verdict must not take such a sum for a proof that the group is not zero.
#[test]
fn one_constant_alone_is_never_a_proof() {
    let (root, square) = (ROOT3.to_string(), format!("({ROOT3})^2"));
    let polylog = [POLYLOG.to_string(), format!("{POLYLOG}^2")];
    for scalars in [&root, &square, &polylog[0], &polylog[1]] {
        for with in ["", COUPLINGS[0], GENERATIONS, ZETA3, PI] {
            let all = if with.is_empty() { scalars.clone() } else { format!("{with}*{scalars}") };
            not_shown_zero(&all, &format!("{all}*{}", x(0)));
            // beside a term that is a proof alone: the same free part, so none either, whichever comes first
            let plain = if with == COUPLINGS[0] { format!("{with}*{}", x(5)) } else { x(5) };
            assert!(non_zero("the term without the constant", &plain).admitted);
            not_shown_zero(&all, &format!("{plain}+{all}*{}", x(0)));
            not_shown_zero(&all, &format!("{all}*{}+{plain}", x(0)));
        }
    }
    not_shown_zero("the square of the root less 3", &format!("{square}*{}+-3*{}", x(0), x(5)));
    not_shown_zero("the root less a number near it", &format!("{root}*{}+-97/56*{}", x(0), x(5)));
    not_shown_zero("the fourth power of the root less 9", &format!("({ROOT3})^4*{}+-9*{}", x(0), x(5)));
}

/// The scalars of a witness in the order of the table, each under its own name and with its own power.
#[test]
fn the_scalars_of_a_witness_are_written_in_one_order() {
    let labels = format!("{}*{}", lab(1, 6), lab(2, 7));
    let expected = [
        COUPLINGS[0].to_string(),
        format!("{}^2", COUPLINGS[2]),
        format!("{PI}^-6"),
        ZETA3.into(),
        ROOT3.into(),
        format!("{POLYLOG}^3"),
        format!("{GENERATIONS}^4"),
        lab(1, 6),
        lab(2, 7),
    ]
    .join("*");
    let (g, g_s) = (COUPLINGS[0], COUPLINGS[2]);
    let rest = format!("{ZETA3}*{PI}^(-6)");
    for text in [
        format!("{labels}*{GENERATIONS}^4*{POLYLOG}^3*{ROOT3}*{rest}*{g_s}^2*{g}*{}", x(0)),
        format!("{ROOT3}*{GENERATIONS}*{POLYLOG}^3*{labels}*{g}*{rest}*{GENERATIONS}^3*{g_s}^2*{}", x(0)),
    ] {
        let w = non_zero("all of them", &text);
        assert_eq!((w.monomial.as_str(), w.admitted), (expected.as_str(), false));
        match decide_terms(&[text.as_str()]) {
            SecondDecision::NonZero(w) => assert_eq!(w.monomial, expected),
            other => panic!("{other}"),
        }
    }
    for (first, second) in [(ROOT3, GENERATIONS), (POLYLOG, GENERATIONS), (ROOT3, POLYLOG)] {
        let w = non_zero("two of them", &format!("{second}*{first}*{}", x(0)));
        assert_eq!(w.monomial, format!("{first}*{second}"));
    }
}

/// The root alone and the polylogarithm alone against `N_g`, a label and each other; and the square of the root.
#[test]
fn each_constant_alone_is_not_n_g_not_a_label_and_not_the_other() {
    let (n, a, square) = (GENERATIONS, lab(1, 6), format!("({ROOT3})^2"));
    let two = format!("*{}*{a}", lab(2, 7));
    for more in ["".to_string(), format!("*{a}"), format!("*{n}"), format!("*{n}*{a}"), two] {
        for (first, second) in [
            (ROOT3, n),
            (POLYLOG, n),
            (ROOT3, POLYLOG),
            (ROOT3, "1"),
            (POLYLOG, "1"),
            (ROOT3, ZETA3),
            (POLYLOG, ZETA3),
            (&square, ROOT3),
            (&square, "3"),
            (&square, "1"),
            (&square, n),
            (&square, POLYLOG),
        ] {
            let what = format!("{first} or {second}, times {more}");
            not_shown_zero(&what, &difference(&format!("{first}{more}"), &format!("{second}{more}")));
        }
        for (first, second) in [
            (format!("{square}{more}"), format!("{ROOT3}{more}*{ROOT3}")),
            (format!("{ROOT3}{more}*{POLYLOG}"), format!("{POLYLOG}{more}*{ROOT3}")),
        ] {
            zero(&first, &difference(&first, &second));
        }
    }
    let [one, two] = [lab(1, 6), lab(2, 6)].map(|row| format!("{square}*{row}"));
    not_shown_zero("the square and the other row", &difference(&one, &two));
}

/// Two labels of two vertices beside both constants and `N_g`: each of the five factors counts.
#[test]
fn two_labels_of_two_vertices_beside_both_constants_and_n_g() {
    let factors = [ROOT3.to_string(), POLYLOG.into(), GENERATIONS.into(), lab(1, 6), lab(2, 7)];
    let all = factors.join("*");
    let turned = factors.iter().rev().cloned().collect::<Vec<_>>().join("*");
    zero("the same product in another order", &difference(&all, &turned));
    not_shown_zero("the product", &format!("{all}*{}", x(0)));
    for left_out in 0..factors.len() {
        let mut fewer = factors.to_vec();
        let gone = fewer.remove(left_out);
        not_shown_zero(&format!("without {gone}"), &difference(&all, &fewer.join("*")));
        if left_out < 3 {
            not_shown_zero(&format!("{gone} twice"), &difference(&all, &format!("{all}*{gone}")));
        } else {
            refused(&format!("{gone} twice"), &format!("{all}*{gone}*{}", x(0)), "Scalar");
        }
    }
    for other in [lab(2, 6), lab(1, 8), lab(3, 6)] {
        let changed = format!("{ROOT3}*{POLYLOG}*{GENERATIONS}*{other}*{}", lab(2, 7));
        not_shown_zero(&other, &difference(&all, &changed));
    }
    refused("a second row of one vertex", &format!("{all}*{}*{}", lab(3, 7), x(0)), "Scalar");
}

/// The power of the root is bounded like that of every scalar, written at once or as a product, alone or not.
#[test]
fn the_largest_power_of_the_root() {
    for more in ["".to_string(), format!("*{}", lab(1, 6)), format!("*{GENERATIONS}"), format!("*{POLYLOG}")] {
        let top = format!("({ROOT3})^64{more}");
        not_shown_zero("the power 64", &format!("{top}*{}", x(0)));
        zero("64 = 1 + 63", &difference(&top, &format!("{ROOT3}{more}*({ROOT3})^63")));
        not_shown_zero("64 or 63", &difference(&top, &format!("({ROOT3})^63{more}")));
        for beyond in [
            format!("({ROOT3})^65{more}"),
            format!("{ROOT3}*({ROOT3})^64{more}"),
            format!("({ROOT3})^64{more}*{ROOT3}"),
            format!("({ROOT3})^33{more}*({ROOT3})^32"),
        ] {
            refused(&beyond, &format!("{beyond}*{}", x(0)), "Scalar");
        }
    }
}

/// `decide_terms` holds the rules of a term too: two labels of one vertex, and labels in brackets.
#[test]
fn a_list_of_terms_is_held_to_the_same_rules() {
    let (a, b) = (lab(1, 6), lab(2, 6));
    let (one, two) = (format!("{a}*{}", x(0)), format!("-1*{b}*{}", x(5)));
    for (what, factor, name) in [
        ("two labels of one vertex", format!("{a}*{b}"), "Scalar"),
        ("the other order", format!("{b}*{a}"), "Scalar"),
        ("with the constants and N_g", format!("{a}*{ROOT3}*{POLYLOG}*{GENERATIONS}*{b}"), "Scalar"),
        ("two labels of one vertex in brackets", format!("({a})*({b})"), "Head"),
        ("two labels of two vertices in brackets", format!("({a})*({})", lab(2, 7)), "Head"),
        ("one of two in brackets", format!("{a}*({})", lab(2, 7)), "Head"),
        ("both in one pair of brackets", format!("({a}*{b})"), "Head"),
    ] {
        let term = format!("{factor}*{}", x(7));
        refused(what, &term, name);
        for list in [vec![&term], vec![&one, &term], vec![&term, &two], vec![&one, &term, &two]] {
            match decide_terms(&list) {
                SecondDecision::Refused(r) => assert_eq!(r.name(), name, "{what}: {r}"),
                other => panic!("{what}: {other}"),
            }
        }
    }
    // the two rows of one vertex in two terms of the list are no clash, and they do not cancel
    match decide_terms(&[&one, &two]) {
        SecondDecision::NonZero(w) => assert!(!w.admitted, "{w}"),
        other => panic!("{other}"),
    }
}
