//! One term of an action with two anticommuting fields can be written into a
//! model file in several ways, and all of them have to give the same
//! diagrams with the same values.
//!
//! The term is `g Fbar X B`: a conjugate field, a field and a boson. A file
//! chooses two things: which of the two odd legs stands first in `particles`,
//! and the order of the monomial that the coupling belongs to
//! (`grassmann_order`), which it may leave out. With the field first in the
//! monomial the coupling is `-g`. Without a declaration the monomial is
//! `Fbar X`, the antiparticle first, whether `X` is the field conjugate to
//! `Fbar` or another one.
//!
//! The model is made up: two Dirac fermions, two ghosts and three vectors,
//! with every term once and a coupling of its own. Each test writes one term
//! in another way and leaves the others alone, so that diagrams with an odd
//! number of rewritten vertices occur, also in loops and in interferences.
//!
//! A second model has a self-conjugate fermion, which may be one of the two
//! odd legs.

use std::sync::Arc;

use feynkit_generator::{GenerationError, GenerationOptions, GrassmannSignMode, Process};
use feynkit_graph::FeynmanDiagram;
use feynkit_graph::expressions::evaluate_overall_factor;
use feynkit_model::Model;
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore};
use symbolica::{function, symbol};

/// `(rule, conjugate field, field, vector, coupling)`: every term of the model.
const TERMS: [(&str, &str, &str, &str, &str); 12] = [
    ("V_ffA", "f~", "f", "A", "g_ffA"),
    ("V_ffB", "f~", "f", "B", "g_ffB"),
    ("V_hhA", "h~", "h", "A", "g_hhA"),
    ("V_hhB", "h~", "h", "B", "g_hhB"),
    ("V_hfW", "h~", "f", "W", "g_hfW"),
    ("V_fhW", "f~", "h", "W~", "g_fhW"),
    ("V_ccA", "c~", "c", "A", "g_ccA"),
    ("V_ccB", "c~", "c", "B", "g_ccB"),
    ("V_ddA", "d~", "d", "A", "g_ddA"),
    ("V_ddB", "d~", "d", "B", "g_ddB"),
    ("V_dcW", "d~", "c", "W", "g_dcW"),
    ("V_cdW", "c~", "d", "W~", "g_cdW"),
];

/// How a term is written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Writing {
    /// Whether the field stands before the conjugate field in `particles`.
    field_leg_first: bool,
    /// Whether the declared monomial has the field first; `None` declares
    /// nothing.
    field_first_in_monomial: Option<bool>,
}

const PLAIN: Writing = Writing {
    field_leg_first: false,
    field_first_in_monomial: None,
};

const WRITINGS: [Writing; 6] = [
    PLAIN,
    Writing {
        field_leg_first: false,
        field_first_in_monomial: Some(false),
    },
    Writing {
        field_leg_first: false,
        field_first_in_monomial: Some(true),
    },
    Writing {
        field_leg_first: true,
        field_first_in_monomial: None,
    },
    Writing {
        field_leg_first: true,
        field_first_in_monomial: Some(false),
    },
    Writing {
        field_leg_first: true,
        field_first_in_monomial: Some(true),
    },
];

fn particle(name: &str, antiname: &str, pdg: i64, spin: i64, ghost_number: i64) -> Value {
    json!({
        "pdg_code": pdg, "name": name, "antiname": antiname, "spin": spin, "color": 1,
        "mass": "ZERO", "width": "ZERO", "texname": name, "antitexname": antiname,
        "charge": 0.0, "ghost_number": ghost_number, "lepton_number": 0, "y_charge": 0,
        "propagating": true
    })
}

/// The model with the term `rewritten` written as `writing` and all others
/// plainly. `keep_coupling` leaves the coupling at `g` where it has to be
/// `-g`: the planted mistake of the control.
fn definition(rewritten: &str, writing: Writing, keep_coupling: bool) -> Value {
    let mut particles = Vec::new();
    let mut propagators = Vec::new();
    for (name, pdg) in [("f", 11), ("h", 13)] {
        let anti = format!("{name}~");
        particles.push(particle(name, &anti, pdg, 2, 0));
        particles.push(particle(&anti, name, -pdg, 2, 0));
        propagators.push(json!({"name": format!("{name}_prop"), "particle": name,
            "numerator": "1𝑖*PSlash(idx(1,2),idx(1,1))", "denominator": "P(idx(1,1))^2"}));
        propagators.push(json!({"name": format!("{anti}_prop"), "particle": anti,
            "numerator": "-1𝑖*PSlash(idx(1,1),idx(1,2))", "denominator": "P(idx(1,1))^2"}));
    }
    for (name, pdg) in [("c", 9001), ("d", 9002)] {
        let anti = format!("{name}~");
        particles.push(particle(name, &anti, pdg, -1, 1));
        particles.push(particle(&anti, name, -pdg, -1, -1));
        for name in [name, &anti] {
            propagators.push(json!({"name": format!("{name}_prop"), "particle": name,
                "numerator": "1𝑖", "denominator": "P(idx(1,1))^2"}));
        }
    }
    for (name, anti, pdg) in [("A", "A", 22), ("B", "B", 23), ("W", "W~", 24), ("W~", "W", -24)] {
        particles.push(particle(name, anti, pdg, 3, 0));
        propagators.push(json!({"name": format!("{name}_prop"), "particle": name,
            "numerator": "-1𝑖*Metric(idx(1,1),idx(1,2))", "denominator": "P(idx(1,1))^2"}));
    }
    let mut parameters = vec![
        json!({"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal",
        "parameter_type": "real", "value": [0.0, 0.0], "expression": null}),
    ];
    let mut couplings = Vec::new();
    let mut rules = Vec::new();
    for (index, (rule, conjugate, field, vector, coupling)) in TERMS.into_iter().enumerate() {
        let writing = if rule == rewritten { writing } else { PLAIN };
        parameters.push(json!({"name": coupling, "lhablock": "TOY", "lhacode": [index + 1],
            "nature": "external", "parameter_type": "real", "value": [0.5, 0.0],
            "expression": null}));
        let field_first = writing.field_first_in_monomial == Some(true);
        let sign = if field_first && !keep_coupling { "-1" } else { "1" };
        couplings.push(json!({"name": format!("GC_{coupling}"),
            "expression": format!("{sign}𝑖*{coupling}"), "orders": [["TOY", 1]],
            "value": null}));
        let kind = if matches!(field, "f" | "h") { "FFV" } else { "UUV" };
        let (legs, structure, conjugate_leg, field_leg) = if writing.field_leg_first {
            ([field, conjugate, vector], format!("{kind}_field_first"), 1, 0)
        } else {
            ([conjugate, field, vector], format!("{kind}_conjugate_first"), 0, 1)
        };
        let mut definition = json!({"name": rule, "particles": legs, "color_structures": ["1"],
            "lorentz_structures": [structure], "couplings": [[format!("GC_{coupling}")]]});
        if writing.field_first_in_monomial.is_some() {
            definition["grassmann_order"] = if field_first {
                json!([field_leg, conjugate_leg])
            } else {
                json!([conjugate_leg, field_leg])
            };
        }
        rules.push(definition);
    }
    json!({
        "schema_version": 2,
        "name": "two_odd_legs",
        "restriction": null,
        "orders": [{"name": "TOY", "expansion_order": 99, "hierarchy": 1}],
        "parameters": parameters,
        "particles": particles,
        "propagators": propagators,
        // Neither structure is symmetric in its two odd legs: the row of the
        // gamma matrix and the momentum of the ghost vertex belong to the
        // conjugate field.
        "lorentz_structures": [
            {"name": "FFV_conjugate_first", "spins": [2, 2, 3],
             "structure": "Gamma(idx(1,3),idx(1,1),idx(1,2))"},
            {"name": "FFV_field_first", "spins": [2, 2, 3],
             "structure": "Gamma(idx(1,3),idx(1,2),idx(1,1))"},
            {"name": "UUV_conjugate_first", "spins": [-1, -1, 3], "structure": "P(idx(1,3),1)"},
            {"name": "UUV_field_first", "spins": [-1, -1, 3], "structure": "P(idx(1,3),2)"}
        ],
        "couplings": couplings,
        "vertex_rules": rules
    })
}

fn model(rewritten: &str, writing: Writing) -> Arc<Model> {
    Arc::new(Model::from_json(&definition(rewritten, writing, false).to_string()).unwrap())
}

#[derive(Debug, Clone, Copy)]
struct Case {
    incoming: &'static [&'static str],
    outgoing: &'static [&'static str],
    loops: usize,
    /// A squared amplitude; `loops` then counts those of the forward graph.
    squared: bool,
    /// Outgoing legs of the same kind are not told apart, fermions included.
    symmetrized: bool,
    /// The signs of the diagrams of the plain model, sorted. For an amplitude
    /// they are worked out by hand: `Fbar X` at every vertex, the pairs
    /// `X Xbar` taken out, the external legs put into their order.
    signs: &'static [i64],
}

const fn amplitude(
    incoming: &'static [&'static str],
    outgoing: &'static [&'static str],
    loops: usize,
    signs: &'static [i64],
) -> Case {
    Case {
        incoming,
        outgoing,
        loops,
        squared: false,
        symmetrized: false,
        signs,
    }
}

const AMPLITUDES: [Case; 11] = [
    // One vertex, legs 0 and 1: `fbar f` is `θ1 θ0 = -θ0 θ1`.
    amplitude(&["f", "f~"], &["A"], 0, &[-1]),
    // One vertex: `hbar f` is `θ2 θ0`.
    amplitude(&["f", "W"], &["h"], 0, &[-1]),
    amplitude(&["c", "W"], &["d"], 0, &[-1]),
    // One line with two vertices, the A on either side of the W.
    amplitude(&["f", "W"], &["h", "A"], 0, &[-1, -1]),
    amplitude(&["c", "W"], &["d", "A"], 0, &[-1, -1]),
    // Two lines. A and B between them: `(fbar f)(hbar h)` is `θ2 θ0 θ1 θ3`,
    // even. The W in between: `(hbar f)(fbar h)` is `θ1 θ0 θ2 θ3`, odd.
    amplitude(&["f", "h~"], &["f", "h~"], 0, &[-1, 1, 1]),
    amplitude(&["c", "d~"], &["c", "d~"], 0, &[-1, 1, 1]),
    // One closed loop each: f, h, c, d; the last two with an f and an h, or a
    // c and a d.
    amplitude(&["A"], &["A"], 1, &[-1, -1, -1, -1]),
    amplitude(&["A"], &["B"], 1, &[-1, -1, -1, -1]),
    amplitude(&["W"], &["W"], 1, &[-1, -1]),
    // The A on one of the two lines of the loop.
    amplitude(&["W"], &["W", "A"], 1, &[-1, -1, -1, -1]),
];

/// Three vertices of the fermion `f`; the two outgoing `f` have no order, so
/// that only the chain factors give a sign.
const SYMMETRIZED: Case = Case {
    incoming: &["f", "f"],
    outgoing: &["f", "f", "A"],
    loops: 0,
    squared: false,
    symmetrized: true,
    signs: &[],
};

/// Squared amplitudes: A, B and the W exchanged, with their interferences.
const SQUARES: [Case; 2] = [
    Case {
        incoming: &["f", "f~"],
        outgoing: &["h", "h~"],
        loops: 1,
        squared: true,
        symmetrized: false,
        signs: &[],
    },
    Case {
        incoming: &["f", "h~"],
        outgoing: &["f", "h~"],
        loops: 1,
        squared: true,
        symmetrized: false,
        signs: &[],
    },
];

fn generate(
    model: &Arc<Model>,
    case: Case,
    mode: GrassmannSignMode,
) -> Result<Vec<FeynmanDiagram>, GenerationError> {
    let options = GenerationOptions::default()
        .with_loop_count(case.loops, case.loops)
        .unwrap()
        .threads(4)
        .grassmann_signs(mode)
        .symmetrize_final(case.symmetrized)
        .symmetrize_external_fermions(case.symmetrized);
    let process = Process::new(case.incoming.iter().copied(), case.outgoing.iter().copied());
    let generated = if case.squared {
        process.generate_cross_section(Arc::clone(model), &options)
    } else {
        process.generate_diagrams(Arc::clone(model), &options)
    };
    generated.map(|generated| generated.diagrams)
}

fn diagrams(model: &Arc<Model>, case: Case, mode: GrassmannSignMode) -> Vec<FeynmanDiagram> {
    generate(model, case, mode).unwrap_or_else(|error| panic!("{case:?} {mode:?}: {error}"))
}

/// The value of every diagram: the overall factor times the numerator with the
/// couplings written out, sorted.
fn values(model: &Arc<Model>, case: Case, mode: GrassmannSignMode) -> Vec<String> {
    let mut values = diagrams(model, case, mode)
        .iter()
        .map(|diagram| {
            let factor = evaluate_overall_factor(diagram.overall_factor().as_view());
            let value: Atom = model.expand_couplings(&(factor * diagram.numerator().expression()));
            value.expand().to_canonical_string()
        })
        .collect::<Vec<_>>();
    assert!(!values.is_empty(), "{case:?} {mode:?}: no diagrams");
    assert!(values.iter().all(|value| value != "0"), "{case:?} {mode:?}");
    values.sort();
    values
}

/// The product of the sign factors of a diagram.
fn sign(diagram: &FeynmanDiagram) -> i64 {
    let factor = diagram.overall_factor();
    let mut without = factor.clone();
    for head in [
        "InternalFermionLoopSign",
        "ExternalFermionOrderingSign",
        "GrassmannSign",
    ] {
        let pattern = function!(
            symbol!(&format!("feynkit_generator_factor::{head}")),
            Atom::var(symbol!("x_"))
        );
        without = without
            .replace(pattern.to_pattern())
            .with(Atom::one().to_pattern());
    }
    let ratio =
        evaluate_overall_factor(factor.as_view()) / evaluate_overall_factor(without.as_view());
    if ratio == Atom::num(1) {
        1
    } else {
        assert_eq!(ratio, Atom::num(-1), "{factor}");
        -1
    }
}

fn cases_and_modes() -> Vec<(Case, GrassmannSignMode)> {
    let amplitudes = AMPLITUDES.iter().flat_map(|case| {
        [
            GrassmannSignMode::Wick,
            GrassmannSignMode::Auto,
            GrassmannSignMode::Chain,
        ]
        .map(|mode| (*case, mode))
    });
    // The one global sign of the Wick mode is not defined for the others.
    let others = SQUARES.iter().chain([&SYMMETRIZED]).flat_map(|case| {
        [GrassmannSignMode::Auto, GrassmannSignMode::Chain].map(|mode| (*case, mode))
    });
    amplitudes.chain(others).collect()
}

/// The plain model has the signs worked out by hand, in every mode.
#[test]
fn the_plain_model_has_the_signs_worked_out_by_hand() {
    let plain = model("", PLAIN);
    for case in AMPLITUDES {
        for mode in [
            GrassmannSignMode::Wick,
            GrassmannSignMode::Auto,
            GrassmannSignMode::Chain,
        ] {
            let mut signs = diagrams(&plain, case, mode)
                .iter()
                .map(sign)
                .collect::<Vec<_>>();
            signs.sort_unstable();
            assert_eq!(signs, case.signs, "{case:?} {mode:?}");
        }
    }
}

/// Every term in every writing gives the values of the plain model.
#[test]
fn every_writing_of_a_term_gives_the_same_values() {
    let plain = model("", PLAIN);
    let expected = cases_and_modes()
        .into_iter()
        .map(|(case, mode)| (case, mode, values(&plain, case, mode)))
        .collect::<Vec<_>>();
    let mut compared = 0;
    let mut different = Vec::new();
    for (rule, ..) in TERMS {
        for writing in WRITINGS {
            let model = model(rule, writing);
            for (case, mode, expected) in &expected {
                compared += 1;
                if values(&model, *case, *mode) != *expected {
                    different.push(format!(
                        "{rule}, field leg first {}, field first in the monomial {:?}: {:?} -> {:?}, {} loops, squared {}, symmetrized {}, {mode:?}",
                        writing.field_leg_first,
                        writing.field_first_in_monomial,
                        case.incoming,
                        case.outgoing,
                        case.loops,
                        case.squared,
                        case.symmetrized,
                    ));
                }
            }
        }
    }
    assert_eq!(compared, 12 * 6 * (11 * 3 + 3 * 2));
    assert!(
        different.is_empty(),
        "{} of {compared} comparisons differ:\n{}",
        different.len(),
        different.join("\n")
    );
}

/// The control: a coupling that keeps its sign though the monomial is declared
/// the other way round gives another value, in every mode, wherever the rule
/// stands an odd number of times in a diagram.
#[test]
fn a_coupling_of_the_other_monomial_is_seen() {
    let plain = model("", PLAIN);
    let writing = Writing {
        field_leg_first: false,
        field_first_in_monomial: Some(true),
    };
    let once = [
        ("V_ffA", AMPLITUDES[0]),
        ("V_hfW", AMPLITUDES[1]),
        ("V_dcW", AMPLITUDES[2]),
        ("V_ffA", AMPLITUDES[8]),
        ("V_fhW", AMPLITUDES[9]),
        ("V_cdW", AMPLITUDES[9]),
        ("V_ffA", SQUARES[0]),
        ("V_hfW", SQUARES[0]),
        ("V_hfW", SQUARES[1]),
        ("V_ffA", SYMMETRIZED),
    ];
    for (rule, case) in once {
        let wrong = definition(rule, writing, true).to_string();
        let wrong = Arc::new(Model::from_json(&wrong).unwrap());
        for mode in [
            GrassmannSignMode::Wick,
            GrassmannSignMode::Auto,
            GrassmannSignMode::Chain,
        ] {
            if (case.squared || case.symmetrized) && mode == GrassmannSignMode::Wick {
                continue;
            }
            assert_ne!(
                values(&wrong, case, mode),
                values(&plain, case, mode),
                "{rule} {case:?} {mode:?}"
            );
        }
    }
}

/// The order that a rule without a declaration is read in.
#[test]
fn an_undeclared_pair_is_read_antiparticle_first() {
    for (rule, ..) in TERMS {
        for (field_leg_first, expected) in [(false, [0, 1]), (true, [1, 0])] {
            let model = model(
                rule,
                Writing {
                    field_leg_first,
                    field_first_in_monomial: None,
                },
            );
            let read = model.vertex_rule(rule).unwrap();
            assert_eq!(read.grassmann_order, None);
            assert_eq!(
                read.odd_leg_order(&model),
                expected,
                "{rule}, field leg first {field_leg_first}"
            );
        }
    }
    // A self-conjugate fermion `x` stands between an antiparticle and a
    // particle. Two legs of the same kind keep their order, and so do four.
    let rows: [(&[&str], &[usize]); 13] = [
        (&["f~", "x", "A"], &[0, 1]),
        (&["x", "f~", "A"], &[1, 0]),
        (&["x", "f", "A"], &[0, 1]),
        (&["f", "x", "A"], &[1, 0]),
        (&["f", "h", "A"], &[0, 1]),
        (&["h", "f", "A"], &[0, 1]),
        (&["f~", "h~", "A"], &[0, 1]),
        (&["h~", "f~", "A"], &[0, 1]),
        (&["x", "x", "A"], &[0, 1]),
        (&["x", "y", "A"], &[0, 1]),
        (&["y", "x", "A"], &[0, 1]),
        (&["f", "f~", "h", "h~"], &[0, 1, 2, 3]),
        (&["f", "x", "x", "h~"], &[0, 1, 2, 3]),
    ];
    for (legs, expected) in rows {
        let mut definition = definition("", PLAIN, false);
        let particles = definition["particles"].as_array_mut().unwrap();
        particles.push(particle("x", "x", 15, 2, 0));
        particles.push(particle("y", "y", 16, 2, 0));
        if legs.len() == 4 {
            definition["lorentz_structures"].as_array_mut().unwrap().push(
                json!({"name": "FFFF", "spins": [2, 2, 2, 2],
                    "structure": "Identity(idx(1,1),idx(1,2))*Identity(idx(1,3),idx(1,4))"}),
            );
            definition["vertex_rules"][0]["lorentz_structures"] = json!(["FFFF"]);
        }
        definition["vertex_rules"][0]["particles"] = json!(legs);
        let model = Model::from_json(&definition.to_string()).unwrap();
        let read = model.vertex_rule("V_ffA").unwrap();
        assert_eq!(read.odd_leg_order(&model), expected, "{legs:?}");
    }
}

// One of the two legs can be a self-conjugate fermion `x`. The line leaves
// such a vertex through `Fbar x` or enters it through `xbar F`: the
// antiparticle stands before `x` and `x` before the particle, wherever the
// legs are in the file.

/// `(rule, legs, declared order, sign)`: the four ways to declare a term with
/// one `x`, for both terms. The sign is that of the declared monomial against
/// the one along the line, `Fbar x` or `xbar F`: exchanging the two fields
/// gives `-1`, exchanging the two legs in the file gives nothing.
const WITH_SELF_CONJUGATE: [(&str, [&str; 3], [usize; 2], i64); 8] = [
    ("V_xfs", ["x", "f", "s"], [0, 1], 1),
    ("V_xfs", ["x", "f", "s"], [1, 0], -1),
    ("V_xfs", ["f", "x", "s"], [1, 0], 1),
    ("V_xfs", ["f", "x", "s"], [0, 1], -1),
    ("V_fxs", ["f~", "x", "s"], [0, 1], 1),
    ("V_fxs", ["f~", "x", "s"], [1, 0], -1),
    ("V_fxs", ["x", "f~", "s"], [1, 0], 1),
    ("V_fxs", ["x", "f~", "s"], [0, 1], -1),
];

/// A Dirac fermion `f`, a self-conjugate one `x` and a scalar `s`, with the
/// terms `Fbar F s`, `xbar x s`, `xbar F s` and `Fbar x s`. The rule
/// `rewritten` has the given legs, declared order and sign of the coupling.
fn self_conjugate_model(
    rewritten: &str,
    legs: [&str; 3],
    declared: Option<[usize; 2]>,
    sign: i64,
) -> Arc<Model> {
    self_conjugate_model_with_row(rewritten, legs, false, declared, sign)
}

/// The same; with `row_on_the_second` the row of the structure of `rewritten`
/// belongs to the second leg of the file, although the first one is the same.
fn self_conjugate_model_with_row(
    rewritten: &str,
    legs: [&str; 3],
    row_on_the_second: bool,
    declared: Option<[usize; 2]>,
    sign: i64,
) -> Arc<Model> {
    let mut parameters = vec![
        json!({"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal",
        "parameter_type": "real", "value": [0.0, 0.0], "expression": null}),
    ];
    let mut couplings = Vec::new();
    let mut rules = Vec::new();
    for (index, (rule, plain)) in [
        ("V_ffs", ["f~", "f", "s"]),
        ("V_xxs", ["x", "x", "s"]),
        ("V_xfs", ["x", "f", "s"]),
        ("V_fxs", ["f~", "x", "s"]),
    ]
    .into_iter()
    .enumerate()
    {
        let (legs, row_on_the_second, declared, sign) = if rule == rewritten {
            (legs, row_on_the_second, declared, sign)
        } else {
            (plain, false, None, 1)
        };
        parameters.push(json!({"name": format!("g{rule}"), "lhablock": "TOY",
            "lhacode": [index + 1], "nature": "external", "parameter_type": "real",
            "value": [0.5, 0.0], "expression": null}));
        couplings.push(json!({"name": format!("GC_{rule}"),
            "expression": format!("{sign}*1𝑖*g{rule}"), "orders": [["TOY", 1]], "value": null}));
        // The row of the projector belongs to the first field along the line.
        let structure = if legs[0] == plain[0] && !row_on_the_second {
            "FFS"
        } else {
            "FFS_exchanged"
        };
        let mut definition = json!({"name": rule, "particles": legs, "color_structures": ["1"],
            "lorentz_structures": [structure], "couplings": [[format!("GC_{rule}")]]});
        if let Some(declared) = declared {
            definition["grassmann_order"] = json!(declared);
        }
        rules.push(definition);
    }
    let propagator = |name: &str, numerator: &str| {
        json!({"name": format!("{name}_prop"), "particle": name, "numerator": numerator,
            "denominator": "P(idx(1,1))^2"})
    };
    let definition = json!({
        "schema_version": 2,
        "name": "one_self_conjugate_leg",
        "restriction": null,
        "orders": [{"name": "TOY", "expansion_order": 99, "hierarchy": 1}],
        "parameters": parameters,
        "particles": [
            particle("f", "f~", 11, 2, 0),
            particle("f~", "f", -11, 2, 0),
            particle("x", "x", 15, 2, 0),
            particle("s", "s", 25, 1, 0),
        ],
        "propagators": [
            propagator("f", "1𝑖*PSlash(idx(1,2),idx(1,1))"),
            propagator("f~", "-1𝑖*PSlash(idx(1,1),idx(1,2))"),
            propagator("x", "1𝑖*PSlash(idx(1,2),idx(1,1))"),
            propagator("s", "1𝑖"),
        ],
        "lorentz_structures": [
            {"name": "FFS", "spins": [2, 2, 1], "structure": "ProjP(idx(1,1),idx(1,2))"},
            {"name": "FFS_exchanged", "spins": [2, 2, 1],
             "structure": "ProjP(idx(1,2),idx(1,1))"}
        ],
        "couplings": couplings,
        "vertex_rules": rules
    });
    Arc::new(Model::from_json(&definition.to_string()).unwrap())
}

/// `f s -> f s` with an `f` or an `x` between the two vertices. The legs are
/// `f` 0 and `s` 1 going in, `f` 2 and `s` 3 going out.
///
/// The signs by hand: with an `f` between them the vertices are
/// `(Fbar F)(Fbar F)`, with an `x` they are `(Fbar x)(xbar F)`. The pair in
/// the middle taken out leaves `Fbar F`, which is `θ2 θ0 = -θ0 θ2`: each of
/// the four diagrams has `-1`. In the squared amplitude two such signs
/// multiply to `+1`. A rule that declares the other monomial gives its `-1`
/// once for each time that it stands in the diagram.
#[test]
fn a_declared_order_with_one_self_conjugate_leg_has_the_sign_worked_out_by_hand() {
    let amplitude = amplitude(&["f", "s"], &["f", "s"], 0, &[-1, -1, -1, -1]);
    let square = Case {
        loops: 1,
        squared: true,
        signs: &[],
        ..amplitude
    };
    let plain = self_conjugate_model("", ["", "", ""], None, 1);
    let mut compared = 0;
    let mut different = Vec::new();
    for (case, by_hand) in [(amplitude, -1), (square, 1)] {
        for mode in [GrassmannSignMode::Chain, GrassmannSignMode::Auto] {
            let expected = values(&plain, case, mode);
            assert!(diagrams(&plain, case, mode).iter().all(|diagram| sign(diagram) == by_hand));
            for (rule, legs, declared, factor) in WITH_SELF_CONJUGATE {
                let model = self_conjugate_model(rule, legs, Some(declared), factor);
                let mut signs = Vec::new();
                let mut wrong = 0;
                for diagram in diagrams(&model, case, mode) {
                    let times = diagram
                        .vertices()
                        .filter_map(|(_, vertex)| vertex.interaction)
                        .filter(|id| model.vertex_rule_by_id(*id).unwrap().name == rule)
                        .count();
                    let expected = by_hand * if times % 2 == 1 { factor } else { 1 };
                    signs.push((times, sign(&diagram)));
                    wrong += usize::from(sign(&diagram) != expected);
                }
                assert!(signs.iter().any(|(times, _)| times % 2 == 1));
                if !case.squared {
                    assert_eq!(signs.len(), case.signs.len());
                }
                compared += 1;
                if wrong > 0 || values(&model, case, mode) != expected {
                    different.push(format!(
                        "{rule} {legs:?} declared {declared:?}, squared {}, {mode:?}: {wrong} of {} signs",
                        case.squared,
                        signs.len()
                    ));
                }
            }
        }
    }
    assert_eq!(compared, 2 * 2 * 8);
    assert!(
        different.is_empty(),
        "{} of {compared} rows differ:\n{}",
        different.len(),
        different.join("\n")
    );
}

/// Without a declaration the order is the one along the line, whichever of
/// the two legs stands first in the file: every writing gives the signs and
/// the values of the plain one, in every mode that defines them.
///
/// The signs by hand, the legs numbered from 0, incoming first: `f s -> f s`
/// is `θ2 θ0`, as above. `x s -> f s` has `(Fbar F)(Fbar x)` or
/// `(Fbar x)(xbar x)`, which leaves `Fbar x`, again `θ2 θ0`. `x s -> f` and
/// `f s -> x` are the single vertices `Fbar x` and `xbar F`, `θ2 θ0` too. So
/// every diagram has `-1`. With an `x` between the vertices only the chain
/// factors are defined, with an `x` going out only the Wick sign.
#[test]
fn an_undeclared_order_with_one_self_conjugate_leg_is_the_one_along_the_line() {
    use GrassmannSignMode::{Auto, Chain, Wick};
    let through = amplitude(&["f", "s"], &["f", "s"], 0, &[-1, -1, -1, -1]);
    let square = Case {
        loops: 1,
        squared: true,
        ..through
    };
    let cases: [(Case, &[GrassmannSignMode]); 5] = [
        (through, &[Chain, Auto]),
        (square, &[Chain, Auto]),
        (
            amplitude(&["x", "s"], &["f", "s"], 0, &[-1, -1, -1, -1]),
            &[Chain, Auto],
        ),
        (amplitude(&["x", "s"], &["f"], 0, &[-1]), &[Chain, Auto, Wick]),
        (amplitude(&["f", "s"], &["x"], 0, &[-1]), &[Auto, Wick]),
    ];
    let plain = self_conjugate_model("", ["", "", ""], None, 1);
    let mut different = Vec::new();
    for (case, modes) in cases {
        for mode in modes {
            let expected = values(&plain, case, *mode);
            for (rule, legs) in [
                ("V_xfs", ["x", "f", "s"]),
                ("V_xfs", ["f", "x", "s"]),
                ("V_fxs", ["f~", "x", "s"]),
                ("V_fxs", ["x", "f~", "s"]),
            ] {
                let model = self_conjugate_model(rule, legs, None, 1);
                let signs = diagrams(&model, case, *mode).iter().map(sign).collect::<Vec<_>>();
                let right = if case.squared {
                    signs.iter().all(|sign| *sign == 1)
                } else {
                    signs == case.signs
                };
                if !right || values(&model, case, *mode) != expected {
                    different.push(format!(
                        "{legs:?}: {:?} -> {:?}, squared {}, {mode:?}: {signs:?}",
                        case.incoming, case.outgoing, case.squared
                    ));
                }
            }
        }
    }
    assert!(different.is_empty(), "{}", different.join("\n"));
}

/// The term `xbar x s` has the same field twice. Its four ways to declare an
/// order differ in the leg that is the row of the structure, and the legs do
/// not say which one that is. The chain factors would give two of the four a
/// wrong sign, so they are refused for all of them, by the name of the rule.
/// The Wick sign needs no direction and takes the declared order.
#[test]
fn a_declared_order_of_two_self_conjugate_legs_has_no_chain_sign() {
    use GrassmannSignMode::{Auto, Chain, Wick};
    // `f` turns into `x`, which emits an `s` or not, and back.
    let inside = amplitude(&["f", "s"], &["f", "s", "s"], 0, &[]);
    let without = amplitude(&["f", "s"], &["f", "s"], 0, &[-1, -1, -1, -1]);
    let outside = amplitude(&["x", "s"], &["x"], 0, &[]);
    let squared = Case {
        incoming: &["f", "s", "s"],
        outgoing: &["f", "s"],
        loops: 1,
        squared: true,
        ..inside
    };
    let plain = self_conjugate_model("", ["", "", ""], None, 1);
    assert!(!diagrams(&plain, inside, Chain).is_empty());
    // FeynKit refuses this square in the plain model as well, for its cuts and
    // not for the order of a rule.
    for mode in [Chain, Auto] {
        assert!(!matches!(
            generate(&plain, squared, mode),
            Err(GenerationError::SelfConjugateDeclaredOrder { .. })
        ));
    }
    let legs = ["x", "x", "s"];
    for row_on_the_second in [false, true] {
        let mut outside_signs = Vec::new();
        for declared in [[0, 1], [1, 0]] {
            // The coupling belongs to the row before the column.
            let sign_of_the_coupling = if (declared == [1, 0]) == row_on_the_second { 1 } else { -1 };
            let model = self_conjugate_model_with_row(
                "V_xxs",
                legs,
                row_on_the_second,
                Some(declared),
                sign_of_the_coupling,
            );
            let row = format!("row on the second {row_on_the_second}, declared {declared:?}");
            for (case, mode) in [(inside, Chain), (squared, Chain), (squared, Auto)] {
                let error = generate(&model, case, mode).unwrap_err();
                assert!(
                    matches!(&error, GenerationError::SelfConjugateDeclaredOrder { rule } if rule == "V_xxs"),
                    "{row}, {case:?}, {mode:?}: {error}"
                );
            }
            // `auto` asks for the Wick sign then, which is not defined with
            // the line of `x` inside.
            let error = generate(&model, inside, Auto).unwrap_err();
            assert!(
                matches!(&error, GenerationError::SelfConjugateGrassmannLine { particle } if particle == "x"),
                "{row}: {error}"
            );
            // Diagrams without the rule do not ask for its order.
            for mode in [Chain, Auto] {
                assert_eq!(values(&model, without, mode), values(&plain, without, mode), "{row}");
            }
            let signs = [Wick, Auto]
                .map(|mode| diagrams(&model, outside, mode).iter().map(sign).collect::<Vec<_>>());
            assert_eq!(signs[0], signs[1], "{row}");
            outside_signs.push(signs[0].clone());
        }
        let opposite = outside_signs[1].iter().map(|sign| -sign).collect::<Vec<_>>();
        assert!(!opposite.is_empty());
        assert_eq!(outside_signs[0], opposite, "row on the second {row_on_the_second}");
    }
}
