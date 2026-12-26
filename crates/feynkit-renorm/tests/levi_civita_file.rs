//! The model file's Levi-Civita convention, `Epsilon = file_sign() * eps` (UFO: `epsilon^{0123} = -1`; THE function
//! `feynkit_model::levi_civita::file_sign`), at every place of the port that writes or reads a model file's
//! `Epsilon`: the model writer (`writer`), the minimiser (`rules_min`: its canonical split and its explicit
//! matrices), and the two value readers (`dirac_basis::lorentz`, `model_values`).
//!
//! The known identity is the open-line form of the trace `tr[g^mu g^nu g^rho g^sigma g5] = -4 i eps^{mu nu rho
//! sigma}` (`eps^{0123} = +1`, `g5 = i g^0 g^1 g^2 g^3`): `sum over the orderings (sign) gbar^a gbar^b gbar^c =
//! 6 i eps^{abc sigma} gbar_sigma g5`, checked first in the readout's own representation (the port's fingerprints,
//! whose `eps` and `gamma5` are checked against the convention here too). Every check names the place.

use feynkit_renorm::{
    brst::Brst,
    dirac_basis::{lorentz_terms, reduce},
    exact::PrimeField,
    fingerprint::{Fingerprinter, Representation},
    functional::LocalFunctional,
    model_values::{Scope, compare},
    rules_min::{
        check_equal, check_samples,
        lorentz::{Shape, split_structure},
        poly,
    },
    spec::Model,
    store::{OrderStore, Role, StoreEntry},
    writer::{WriterOptions, write_model},
};
use serde_json::Value;
use symbolica::domains::rational::Rational;

const FILE_SIGN: &str =
    "THE model-file sign feynkit-model/src/levi_civita.rs file_sign (UFO epsilon^{0123} = -1)";
const WRITER: &str =
    "the MODEL WRITER's eps -> Epsilon: feynkit-renorm/src/writer.rs (its call of file_sign)";
const MODEL_VALUES: &str = "the file VALUE READER model_values: feynkit-renorm/src/model_values.rs (its call of file_sign)";
const DIRAC_BASIS: &str = "the file READER of the exact reduction: feynkit-renorm/src/dirac_basis/lorentz.rs (its call of file_sign)";
const READOUT: &str =
    "the READOUT's representation (gamma5, eps): feynkit-renorm/src/fingerprint.rs";

/// The two conventions the checks rely on, each by its name: the readout's (`eps^{0123} = +1`,
/// `tr[g0 g1 g2 g3 g5] = -4 i`) and the file's (`Epsilon(1,2,3,4)` reads as `-eps(1,2,3,4)`).
fn the_conventions() {
    let rep = Representation::new(PrimeField::standard(), 4).unwrap();
    let f = rep.field().clone();
    let n = rep.spinor_dim();
    let mut m: Vec<Vec<u64>> = (0..n)
        .map(|a| (0..n).map(|b| u64::from(a == b)).collect())
        .collect();
    for mu in 0..4 {
        m = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        (0..n).fold(0, |s, k| {
                            f.add(s, f.mul(m[i][k], rep.gamma().get(&[mu, k, j])))
                        })
                    })
                    .collect()
            })
            .collect();
    }
    let trace = (0..n).fold(0, |s, i| {
        (0..n).fold(s, |s, k| {
            f.add(s, f.mul(m[i][k], rep.gamma5().get(&[k, i])))
        })
    });
    assert_eq!(
        rep.eps().get(&[0, 1, 2, 3]),
        1,
        "{READOUT}: eps^{{0123}} is not +1"
    );
    assert_eq!(
        trace,
        f.sub(0, f.mul(4, rep.i())),
        "{READOUT}: tr[g0 g1 g2 g3 g5] is not -4 i"
    );
    let split = split_structure("Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)))")
        .unwrap();
    let (mono, c) = split.iter().next().unwrap();
    assert!(
        split.len() == 1 && matches!(mono.atoms[0].shape, Shape::Eps(_)),
        "{split:?}"
    );
    assert!(
        c.re == Rational::new(-1, 1) && c.im == Rational::new(0, 1),
        "{FILE_SIGN}: the file's Epsilon(1,2,3,4) reads as {c:?} eps(1,2,3,4), not -1"
    );
}

/// `1` if `a == b`, `-1` if `a == -b`, `0` otherwise.
fn relative_sign(a: &[u64], b: &[u64]) -> i32 {
    let p = PrimeField::standard().p();
    if a == b {
        1
    } else if a.iter().zip(b).all(|(x, y)| (*x + *y) % p == 0) {
        -1
    } else {
        0
    }
}

/// Two finite counterterms equal BY VALUE in the port: `i Ebar PL gammabar^[a b c] PR E B_a d_b B_c` (the six
/// orderings, no Levi-Civita tensor) and `-6 eps^{abc sigma} Ebar PL gammabar_sigma PR E B_a d_b B_c` (the identity
/// above, `gamma5 PR = PR`); equal on the readout's samples in `D = 4` and `6`.
fn the_two_operators(port: &Model) -> (LocalFunctional, LocalFunctional) {
    let fields = port.fields();
    let h = |s: &str| format!("hepkit_renorm::{{real}}::{s}");
    let lor = |k: usize| h(&format!("lor({k})"));
    let spin = |k: usize| h(&format!("spin({k})"));
    let occ = |i: usize, f: &str, slot: String| {
        format!("hepkit_renorm::{{}}::occ({i},hepkit_renorm_field::{{}}::{f},{slot})")
    };
    let gbar = |mu: usize, a: usize, b: usize| {
        format!("{}({},{},{})", h("gammabar"), lor(mu), spin(a), spin(b))
    };
    let ends = format!(
        "{}({},{})*{}({},{})*{}*{}*{}*{}*hepkit_renorm::{{}}::dv(3,{})",
        h("PL"),
        spin(2),
        spin(0),
        h("PR"),
        spin(1),
        spin(3),
        occ(0, "E", spin(3)),
        occ(1, "Ebar", spin(2)),
        occ(2, "B", lor(0)),
        occ(3, "B", lor(2)),
        lor(1)
    );
    let orderings = [
        ([0, 1, 2], 1),
        ([1, 2, 0], 1),
        ([2, 0, 1], 1),
        ([1, 0, 2], -1),
        ([0, 2, 1], -1),
        ([2, 1, 0], -1),
    ];
    let gammas: Vec<String> = orderings
        .iter()
        .map(|(o, s)| {
            format!(
                "({s}*𝑖)*{}*{}*{}*{ends}",
                gbar(o[0], 0, 4),
                gbar(o[1], 4, 5),
                gbar(o[2], 5, 1)
            )
        })
        .collect();
    let with_gammas = LocalFunctional::from_oracle(fields, &gammas.join("+")).unwrap();
    let with_eps = LocalFunctional::from_oracle(
        fields,
        &format!(
            "(-6)*hepkit_renorm::{{antisymmetric,real}}::eps({},{},{},{})*{}*{ends}",
            lor(0),
            lor(1),
            lor(2),
            lor(3),
            gbar(3, 0, 1)
        ),
    )
    .unwrap();
    for class in with_gammas.leg_classes(fields).unwrap() {
        for d in [4, 6] {
            let fp = Fingerprinter::new(port, PrimeField::standard(), d).unwrap();
            let s = fp.samples(&class, 8, 0x0e96).unwrap();
            let (a, b) = (
                fp.functional(&with_eps, &s).unwrap(),
                fp.functional(&with_gammas, &s).unwrap(),
            );
            assert!(
                a.iter().any(|v| *v != 0),
                "{class:?}: the operator vanishes on the samples: no test"
            );
            assert_eq!(
                relative_sign(&a, &b),
                1,
                "{READOUT}: the identity fails in the port ({class:?}, D = {d})"
            );
        }
    }
    (with_eps, with_gammas)
}

/// The model the port's writer writes from `S0` and `x` as the finite counterterm `DeltaS1`.
fn written(port: &Model, x: &LocalFunctional) -> Value {
    let brst = Brst::new(port);
    let mut store = OrderStore::new("sm_one_family", 1).unwrap();
    store
        .add(
            StoreEntry::new(
                "S0",
                0,
                Role::Tree,
                [((0, 0), brst.action().unwrap().clone())],
                "tree",
            )
            .unwrap(),
        )
        .unwrap();
    store
        .add(
            StoreEntry::new(
                "DeltaS1",
                1,
                Role::CtFinite,
                [((0, 0), x.clone())],
                "o2_small eps anchor",
            )
            .unwrap(),
        )
        .unwrap();
    let w = write_model(port, &store, &WriterOptions::couplings(port)).unwrap();
    serde_json::from_str(&w.document.dumps(None, false)).unwrap()
}

/// The written rules of `DeltaS1`: (particles, couplings by colour and structure, structure texts).
type Rule = (String, Vec<Vec<Option<poly::Poly>>>, Vec<String>);

fn rules(doc: &Value) -> Vec<Rule> {
    let table = |key: &str, field: &str| -> std::collections::BTreeMap<String, String> {
        doc[key]
            .as_array()
            .unwrap()
            .iter()
            .map(|c| {
                (
                    c["name"].as_str().unwrap().to_owned(),
                    c[field].as_str().unwrap().to_owned(),
                )
            })
            .collect()
    };
    let (couplings, lorentz) = (
        table("couplings", "expression"),
        table("lorentz_structures", "structure"),
    );
    let mut out: Vec<Rule> = doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["operator"] == "DeltaS1")
        .map(|r| {
            let rows = r["couplings"]
                .as_array()
                .unwrap()
                .iter()
                .map(|row| {
                    row.as_array()
                        .unwrap()
                        .iter()
                        .map(|c| c.as_str().map(|n| poly::parse(&couplings[n]).unwrap()))
                        .collect()
                })
                .collect();
            let texts = r["lorentz_structures"]
                .as_array()
                .unwrap()
                .iter()
                .map(|n| lorentz[n.as_str().unwrap()].clone())
                .collect();
            (r["particles"].to_string(), rows, texts)
        })
        .collect();
    out.sort_by(|a, b| a.0.cmp(&b.0));
    out
}

/// The writer's check: the written rules of the two operators are equal by the minimiser's explicit matrices
/// (which read `Epsilon` with `FILE_EPSILON_SIGN`, the value of `file_sign`); a difference names the writer.
fn the_written_rules_are_equal(e_doc: &Value, g_doc: &Value) {
    let (e, g) = (rules(e_doc), rules(g_doc));
    assert!(
        !e.is_empty() && e.len() == g.len(),
        "the written rules of DeltaS1: {} and {}",
        e.len(),
        g.len()
    );
    let samples = check_samples(4).unwrap();
    for (re, rg) in e.iter().zip(&g) {
        assert_eq!(re.0, rg.0);
        assert!(
            re.2.iter().any(|t| t.contains("Epsilon(")),
            "the eps operator is written with Epsilon: {:?}",
            re.2
        );
        assert!(
            rg.2.iter().all(|t| !t.contains("Epsilon(")),
            "the gamma operator without: {:?}",
            rg.2
        );
        let (_, explicit) = check_equal(&samples, (&re.1, &re.2), (&rg.1, &rg.2));
        println!("written rule {}: explicit equal {explicit:?}", re.0);
        assert_eq!(
            explicit,
            Ok(true),
            "the Levi-Civita sign is WRONG at {WRITER}: the written eps rule {} differs from the written gamma rule",
            re.0
        );
    }
}

/// The writer: the two operators, equal by value in the port, are written as rules equal by the minimiser's
/// explicit matrices.
#[test]
fn the_model_writer_writes_eps_with_the_files_sign() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    the_conventions();
    let port = Model::builtin("sm_one_family").unwrap();
    let (with_eps, with_gammas) = the_two_operators(&port);
    the_written_rules_are_equal(&written(&port, &with_eps), &written(&port, &with_gammas));
}

/// `model_values`: the two written models (one with `Epsilon`, one with three gamma matrices; the writer checked
/// first) are the same model by value (`compare`, `D = 4, 6, 8`, two sample sets), and not trivially (a non-zero comparison).
#[test]
fn model_values_reads_epsilon_with_the_files_sign() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    the_conventions();
    let port = Model::builtin("sm_one_family").unwrap();
    let (with_eps, with_gammas) = the_two_operators(&port);
    let (a, b) = (written(&port, &with_eps), written(&port, &with_gammas));
    // its input first: the writer's two rules (a writer's error is named there, not here)
    the_written_rules_are_equal(&a, &b);
    let ops = ["DeltaS1"];
    let c = compare(
        &a,
        &b,
        &Scope {
            dims: &[4, 6, 8],
            seeds: &[1, 2],
            operators: Some(&ops),
            groups_of_a: false,
        },
    )
    .unwrap();
    println!(
        "model_values: compared {}, non-zero {}, failures {:?}",
        c.compared(),
        c.nonzero(),
        c.failures
    );
    assert!(c.nonzero() > 0, "the comparison is not trivial");
    assert!(
        c.failures.is_empty(),
        "the Levi-Civita sign is WRONG at {MODEL_VALUES}: the Epsilon rule and the gamma rule differ: {:?}",
        c.failures
    );
}

/// `model_values` keeps an `Epsilon` slot's `Hat` restriction. The written model with every `Epsilon(Bar(` planted
/// as `Epsilon(Hat(`: hatted against barred DIFFER (before the fix they compared equal: the restriction was
/// dropped), and the hatted model is zero (eps has barred components only).
#[test]
fn model_values_keeps_a_hatted_slot_of_epsilon() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let port = Model::builtin("sm_one_family").unwrap();
    let (with_eps, _) = the_two_operators(&port);
    let a = written(&port, &with_eps);
    let text = serde_json::to_string(&a).unwrap();
    assert!(
        text.contains("Epsilon(Bar("),
        "the written model has barred Epsilon slots"
    );
    let hatted: Value =
        serde_json::from_str(&text.replace("Epsilon(Bar(", "Epsilon(Hat(")).unwrap();
    let ops = ["DeltaS1"];
    let scope = Scope {
        dims: &[4, 6, 8],
        seeds: &[1, 2],
        operators: Some(&ops),
        groups_of_a: false,
    };
    let c = compare(&a, &hatted, &scope).unwrap();
    assert!(
        !c.failures.is_empty(),
        "a hatted Epsilon slot reads as a barred one"
    );
    let z = compare(&hatted, &hatted, &scope).unwrap();
    assert_eq!(z.nonzero(), 0, "the hatted Epsilon is not zero");
    assert!(
        compare(&a, &a, &scope).unwrap().nonzero() > 0,
        "the control is trivial"
    );
}

/// `dirac_basis::lorentz` (the exact reduction of a file's Lorentz structure): `sum (sign) Gamma Gamma Gamma -
/// 6 i eps Gamma Gamma5` is zero exactly, written with the file's `Epsilon` (`eps = -Epsilon`, so the file's form
/// of the identity carries `-6 i Epsilon`); with the opposite sign it is not zero (the control).
#[test]
fn the_exact_reduction_reads_epsilon_with_the_files_sign() {
    the_conventions();
    let line = |a: usize, b: usize, c: usize| {
        format!(
            "Gamma(Bar(idx(1,{a})),idx(1,5),dummy(1))*Gamma(Bar(idx(1,{b})),dummy(1),dummy(2))*Gamma(Bar(idx(1,{c})),dummy(2),idx(1,4))"
        )
    };
    let orderings = [
        ([1, 2, 3], 1),
        ([2, 3, 1], 1),
        ([3, 1, 2], 1),
        ([2, 1, 3], -1),
        ([1, 3, 2], -1),
        ([3, 2, 1], -1),
    ];
    let gammas: Vec<String> = orderings
        .iter()
        .map(|(o, s)| format!("({s})*{}", line(o[0], o[1], o[2])))
        .collect();
    let eps = |c: &str| {
        format!(
            "{c}*Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(dummy(3)))*Gamma(Bar(dummy(3)),idx(1,5),dummy(4))*Gamma5(dummy(4),idx(1,4))"
        )
    };
    let zero = |text: &str| -> bool {
        reduce(&lorentz_terms(text).unwrap(), false)
            .unwrap()
            .0
            .values()
            .all(|p| p.0.values().all(|c| c.is_zero()))
    };
    assert!(
        !zero(&gammas.join("+")),
        "the gamma side is not zero: no test"
    );
    // the identity in the file's form: sum = -6 i Epsilon gamma_sigma gamma5; the difference must vanish
    let difference = format!("{}+{}", gammas.join("+"), eps("complex(0,6)"));
    let control = format!("{}+{}", gammas.join("+"), eps("complex(0,-6)"));
    println!(
        "dirac_basis: difference zero {}, control zero {}",
        zero(&difference),
        zero(&control)
    );
    assert!(
        !zero(&control),
        "the control (the opposite sign) vanishes: no test"
    );
    assert!(
        zero(&difference),
        "the Levi-Civita sign is WRONG at {DIRAC_BASIS}: the file's identity does not reduce to zero"
    );
}
