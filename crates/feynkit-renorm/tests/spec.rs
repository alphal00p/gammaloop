//! The model specification and the field registry against the Python oracle:
//! the exported field tables (`tests/fixtures/fields`), the cases of
//! `test_spec.py` and the model half of `test_independent_groups_linalg.py`,
//! and the refusals by name of what the oracle mishandles.
//!
//! Cited numbers: report `03_setup` tab:invariants and eq:SLR (the invariants
//! `S_f^(r)`, `C_f`, `C_ad^(r)` of the one-family Standard Model at unit
//! couplings, as the oracle's independent test types them).

mod support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    exact::PrimeField,
    fields::{Chirality, FieldError, FieldInfo, FieldTable, Space},
    groups::{GaugeGroupKind, Rep},
    spec::{Invariant, Model, ModelSpec, Regularisation, SpecError, YukawaContraction},
};
use serde_json::Value;
use sha2::{Digest, Sha256};
use support::{json, rational};
use symbolica::domains::rational::Rational;

const MODELS: [&str; 3] = ["sm_one_family", "sm", "toy_flavour"];

/// The models of the field-table fixtures: the shipped ones and an anomalous one
/// (`sm_one_family_without_E`, specification in `tests/fixtures/specs`).
fn dumped_models() -> Vec<(String, Model)> {
    let mut out: Vec<(String, Model)> = MODELS
        .iter()
        .map(|n| (n.to_string(), Model::builtin(n).unwrap()))
        .collect();
    let name = "sm_one_family_without_E";
    let spec =
        std::fs::read_to_string(support::fixtures().join(format!("specs/{name}.toml"))).unwrap();
    out.push((name.to_owned(), Model::from_toml(&spec).unwrap()));
    out
}

fn q(n: i64, d: i64) -> Rational {
    Rational::new(n, d)
}

fn text(name: &str) -> &'static str {
    Model::builtin_text(name).unwrap()
}

/// The slot of the oracle's dump: `(space, space_factor, space_dim, factor, rep)`.
fn slot_record(space: &Space) -> (&'static str, Option<String>, Option<u64>) {
    let dim = space.dim().map(|d| d as u64);
    match space {
        Space::Lorentz => ("lorentz", None, dim),
        Space::Spinor => ("spinor", None, dim),
        Space::Adjoint { factor, .. } => ("adjoint", Some(factor.clone()), dim),
        Space::Fundamental { factor, .. } => ("fund", Some(factor.clone()), dim),
        Space::Flavour { .. } => ("flavour", None, dim),
    }
}

fn compare_field(ours: &FieldInfo, theirs: &Value) -> usize {
    let name = &ours.name;
    let s = |key: &str| theirs[key].as_str().map(str::to_owned);
    assert_eq!(Some(name.clone()), s("name"));
    assert_eq!(Some(ours.kind.as_str().to_owned()), s("kind"), "{name}");
    assert_eq!(Some(ours.odd), theirs["odd"].as_bool(), "{name}");
    assert_eq!(
        Some(ours.ghost_number as i64),
        theirs["ghost_number"].as_i64(),
        "{name}"
    );
    assert_eq!(ours.dimension, rational(&theirs["dimension"]), "{name}");
    let slots = theirs["slots"].as_array().unwrap();
    assert_eq!(ours.slots.len(), slots.len(), "{name}");
    for (slot, record) in ours.slots.iter().zip(slots) {
        let (space, space_factor, space_dim) = slot_record(&slot.space);
        assert_eq!(Some(space), record["space"].as_str(), "{name}");
        assert_eq!(
            space_factor.as_deref(),
            record["space_factor"].as_str(),
            "{name}"
        );
        assert_eq!(space_dim, record["space_dim"].as_u64(), "{name}");
        assert_eq!(slot.factor.as_deref(), record["factor"].as_str(), "{name}");
        assert_eq!(
            slot.rep.as_ref().map(Rep::to_string).as_deref(),
            record["rep"].as_str(),
            "{name}"
        );
    }
    let charges: BTreeMap<String, Rational> = theirs["charges"]
        .as_object()
        .unwrap()
        .iter()
        .map(|(k, v)| (k.clone(), rational(v)))
        .collect();
    assert_eq!(ours.charges, charges, "{name}");
    assert_eq!(Some(ours.conjugate.clone()), s("conjugate"), "{name}");
    assert_eq!(
        Some(ours.conj_sign as i64),
        theirs["conj_sign"].as_i64(),
        "{name}"
    );
    assert_eq!(ours.factor, s("factor"), "{name}");
    assert_eq!(ours.multiplet, s("multiplet"), "{name}");
    assert_eq!(
        ours.chirality.map(|c| c.to_string()),
        s("chirality"),
        "{name}"
    );
    assert_eq!(ours.source_of, s("source_of"), "{name}");
    assert_eq!(ours.source, s("source"), "{name}");
    15 + 5 * slots.len()
}

#[test]
fn field_tables_equal_the_python_dump() {
    let field = PrimeField::standard();
    let mut compared = 0;
    let mut anomalous = 0;
    for (name, model) in dumped_models() {
        let name = name.as_str();
        let dump = json(&format!("fields/{name}.json"));
        assert_eq!(dump["model"].as_str(), Some(name));
        assert_eq!(
            dump["generations"].as_u64(),
            Some(model.generations() as u64)
        );
        assert_eq!(dump["prime"].as_u64(), Some(field.p()));
        let fields = dump["fields"].as_array().unwrap();
        assert_eq!(model.fields().len(), fields.len(), "{name}");
        for (ours, theirs) in model.fields().iter().zip(fields) {
            compared += compare_field(ours, theirs);
        }
        // factors with their Dynkin indices and Casimirs
        let factors = dump["factors"].as_object().unwrap();
        assert_eq!(factors.len(), model.group().factors().len());
        for factor in model.group().factors() {
            let d = &factors[factor.name()];
            assert_eq!(d["group"].as_str(), Some(factor.group_name().as_str()));
            assert_eq!(d["coupling"].as_str(), Some(factor.coupling()));
            assert_eq!(d["abelian"].as_bool(), Some(factor.is_abelian()));
            assert_eq!(d["n"].as_u64(), Some(factor.n() as u64));
            assert_eq!(d["dim_adjoint"].as_u64(), Some(factor.dim_adjoint() as u64));
            for key in ["dynkin_index", "casimir"] {
                let table = d[key].as_object().unwrap();
                assert_eq!(table.is_empty(), factor.is_abelian());
                for (rep, value) in table {
                    let rep = factor.parse_rep(rep).unwrap();
                    let ours = if key == "dynkin_index" {
                        factor.dynkin_index(&rep, &field).unwrap()
                    } else {
                        factor.casimir(&rep, &field).unwrap()
                    };
                    assert_eq!(
                        ours,
                        rational(value),
                        "{name} {} {key} {rep}",
                        factor.name()
                    );
                    compared += 1;
                }
            }
        }
        // parameters, their dimensions, flavour matrices
        let params = dump["parameters"].as_object().unwrap();
        assert_eq!(params.len(), model.spec().parameters.len());
        for p in &model.spec().parameters {
            assert_eq!(
                params[&p.name]["real"].as_bool(),
                Some(p.real),
                "{name} {}",
                p.name
            );
            assert_eq!(
                params[&p.name]["flavour"].as_bool(),
                Some(p.flavour),
                "{name} {}",
                p.name
            );
        }
        let dims = dump["parameter_dimensions"].as_object().unwrap();
        assert_eq!(dims.len(), model.parameter_dimensions().len());
        for (p, v) in model.parameter_dimensions() {
            assert_eq!(rational(&dims[p]), *v, "{name} {p}");
        }
        let matrices = dump["flavour_matrices"].as_object().unwrap();
        assert_eq!(matrices.len(), model.flavour_matrices().len());
        for m in model.flavour_matrices() {
            assert_eq!(matrices[&m.name]["row"].as_str(), Some(m.row.as_str()));
            assert_eq!(
                matrices[&m.name]["column"].as_str(),
                Some(m.column.as_str())
            );
        }
        // multiplets as declared
        let fermions = dump["fermions"].as_object().unwrap();
        assert_eq!(fermions.len(), model.spec().fermions.len());
        for m in &model.spec().fermions {
            let d = &fermions[&m.name];
            assert_eq!(
                d["chirality"].as_str(),
                Some(m.chirality.to_string().as_str())
            );
            assert_eq!(d["flavoured"].as_bool(), Some(m.flavoured));
            compare_reps(&model, &m.reps, &d["reps"]);
        }
        let scalars = dump["scalars"].as_object().unwrap();
        assert_eq!(scalars.len(), model.spec().scalars.len());
        for m in &model.spec().scalars {
            let d = &scalars[&m.name];
            assert_eq!(d["complex"].as_bool(), Some(m.complex));
            assert_eq!(d["flavoured"].as_bool(), Some(m.flavoured));
            compare_reps(&model, &m.reps, &d["reps"]);
        }
        // the anomaly tensor, entry by entry
        let n = model.group().dim_adjoint();
        let shape: Vec<usize> = dump["anomaly_shape"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap() as usize)
            .collect();
        assert_eq!(shape, vec![n, n, n]);
        let theirs: Vec<u64> = dump["anomaly_tensor"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_u64().unwrap())
            .collect();
        assert_eq!(
            model.anomaly_tensor(&field).unwrap().data(),
            theirs.as_slice(),
            "{name}"
        );
        compared += theirs.len();
        anomalous += theirs.iter().filter(|&&x| x != 0).count();
    }
    // the anomalous model makes the anomaly comparison non-vacuous: D^{BBB} = -2 without E
    assert_eq!(anomalous, 1);
    // 42 + 98 + 21 + 38 fields with their slots, Dynkin indices and Casimirs, 3 x 1728 + 1 anomaly entries
    assert!(compared > 5_000, "{compared}");
}

fn compare_reps(model: &Model, reps: &[(String, Rep)], theirs: &Value) {
    let theirs = theirs.as_object().unwrap();
    assert_eq!(reps.len(), theirs.len());
    for (factor, rep) in reps {
        let f = model.group().factor(factor).unwrap();
        assert_eq!(&f.parse_rep(theirs[factor].as_str().unwrap()).unwrap(), rep);
    }
}

#[test]
fn builtin_specifications_are_the_oracles() {
    // sha256 of python/hepkit_renorm/hepkit_renorm/models/<name>.toml at 85a68ac6a, from `git
    // show 85a68ac6a:<path> | sha256sum`
    let pins = [
        (
            "sm_one_family",
            "ba1c1d4eabccd711a89942a76686f8aa39a21bde8339de843eea7ab0e2908c42",
        ),
        (
            "sm",
            "55b1a6f3036830cc734917b543302c02cb43b4ec56c1693301d701d04f9b31ed",
        ),
        (
            "toy_flavour",
            "112b61b5f382b40e115e226e5b1b10b312a99d90df10c15cc47b63d149d103d6",
        ),
    ];
    for (name, pin) in pins {
        // also byte for byte the oracle's specifications exported from it (tests/fixtures/specs)
        let exported =
            std::fs::read_to_string(support::fixtures().join(format!("specs/{name}.toml")))
                .unwrap();
        assert_eq!(text(name), exported, "{name}");
        let digest: String = Sha256::digest(text(name).as_bytes())
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        assert_eq!(digest, pin, "{name}");
    }
}

// ---------------------------------------------------------------------------------------------- test_spec.py

#[test]
fn field_content_is_derived() {
    let model = Model::builtin("sm_one_family").unwrap();
    let names: Vec<&str> = model.fields().iter().map(|f| f.name.as_str()).collect();
    let mut expected: Vec<String> = Vec::new();
    for r in ["G", "W", "B"] {
        for p in ["", "gh_", "agh_", "b_"] {
            expected.push(format!("{p}{r}"));
        }
    }
    let matter = [
        "Q", "Qbar", "U", "Ubar", "D", "Dbar", "L", "Lbar", "E", "Ebar", "H", "Hdag",
    ];
    expected.extend(matter.iter().map(|m| m.to_string()));
    for x in ["G", "gh_G", "W", "gh_W", "B", "gh_B"]
        .iter()
        .chain(&matter)
    {
        expected.push(format!("src_{x}"));
    }
    assert_eq!(names, expected);
    let f = model.fields();
    assert!(
        model.group().factor("B").unwrap().is_abelian() && f.get("B").unwrap().slots.len() == 1
    );
    let keys: Vec<String> = f
        .get("Q")
        .unwrap()
        .slots
        .iter()
        .map(|s| s.space.key())
        .collect();
    assert_eq!(keys, vec!["spinor", "fund:G", "fund:W"]);
    let qbar = f.get("Qbar").unwrap();
    assert_eq!(
        qbar.slots[1..]
            .iter()
            .map(|s| s.rep.clone())
            .collect::<Vec<_>>(),
        vec![Some(Rep::Antifundamental), Some(Rep::Antifundamental)]
    );
    assert_eq!(qbar.charges, BTreeMap::from([("B".to_owned(), q(-1, 6))]));
    // the source of Q transforms like Qbar
    let src_q = f.get("src_Q").unwrap();
    assert_eq!(
        src_q.slots[1..]
            .iter()
            .map(|s| s.rep.clone())
            .collect::<Vec<_>>(),
        vec![Some(Rep::Antifundamental), Some(Rep::Antifundamental)]
    );
}

#[test]
fn quantum_numbers() {
    // report tab:quantum-numbers
    let model = Model::builtin("sm_one_family").unwrap();
    let cases = [
        ("G", false, 0, q(1, 1)),
        ("Q", true, 0, q(3, 2)),
        ("H", false, 0, q(1, 1)),
        ("gh_G", true, 1, q(1, 1)),
        ("agh_G", true, -1, q(1, 1)),
        ("b_G", false, 0, q(2, 1)),
        ("src_G", true, -1, q(2, 1)),
        ("src_gh_G", false, -2, q(2, 1)),
        ("src_Qbar", false, -1, q(3, 2)),
        ("src_Hdag", true, -1, q(2, 1)),
        ("src_H", true, -1, q(2, 1)),
    ];
    for (name, odd, gh, dim) in cases {
        let f = model.fields().get(name).unwrap();
        assert_eq!(
            (f.odd, f.ghost_number, f.dimension.clone()),
            (odd, gh, dim),
            "{name}"
        );
    }
}

#[test]
fn conjugation_conventions() {
    // report 03b sec:Qbasis: gh^dag = gh, agh^dag = -agh, rho^dag = -rho, zeta^dag = -zeta, Rbar = R^dag gamma0
    let model = Model::builtin("sm_one_family").unwrap();
    let f = |n: &str| model.fields().get(n).unwrap();
    let conj = |n: &str| (f(n).conjugate.as_str(), f(n).conj_sign);
    assert_eq!(conj("gh_W"), ("gh_W", 1));
    assert_eq!(conj("agh_W"), ("agh_W", -1));
    assert_eq!(conj("src_W"), ("src_W", -1));
    assert_eq!(conj("src_gh_G"), ("src_gh_G", -1));
    assert_eq!(conj("src_Q"), ("src_Qbar", 1));
    assert_eq!(
        (
            f("src_H").conjugate.as_str(),
            f("src_Hdag").conjugate.as_str()
        ),
        ("src_Hdag", "src_H")
    );
    assert_eq!(f("src_Q").source_of.as_deref(), Some("Q"));
    assert_eq!(f("Q").source.as_deref(), Some("src_Q"));
    assert_eq!(f("agh_G").source, None);
}

#[test]
fn yukawa_contractions_are_derived() {
    let model = Model::builtin("sm_one_family").unwrap();
    let c = |factor: &str, invariant, legs| YukawaContraction {
        factor: factor.into(),
        invariant,
        legs,
    };
    let by: BTreeMap<&str, _> = model
        .spec()
        .yukawas
        .iter()
        .map(|y| (y.coupling.as_str(), model.yukawa_structure(y).unwrap()))
        .collect();
    for y in by.values() {
        assert_eq!(y.projector, Chirality::Right);
    }
    assert_eq!(
        by["y_u"].contractions,
        vec![
            c("G", Invariant::Delta, [(0, 1), (2, 1)]),
            c("W", Invariant::Epsilon, [(0, 2), (1, 0)])
        ]
    );
    assert_eq!(
        by["y_d"].contractions,
        vec![
            c("G", Invariant::Delta, [(0, 1), (2, 1)]),
            c("W", Invariant::Delta, [(0, 2), (1, 0)])
        ]
    );
    assert_eq!(
        by["y_e"].contractions,
        vec![c("W", Invariant::Delta, [(0, 1), (1, 0)])]
    );
}

/// `S_f^(r)` by (multiplet, factor), at unit couplings.
type DynkinTable = Vec<((&'static str, &'static str), Rational)>;
/// `C_f` per factor (G, W, B), at unit couplings.
type CasimirTable = Vec<(&'static str, [Rational; 3])>;
/// A specification and the refusal it must meet.
type RefusalCase = (String, fn(&SpecError) -> bool);

/// report tab:invariants at unit couplings: `S_f^(r)` and `C_f` per factor (G, W, B).
fn report_invariants() -> (DynkinTable, CasimirTable) {
    let s = vec![
        (("Q", "G"), q(1, 1)),
        (("U", "G"), q(1, 2)),
        (("D", "G"), q(1, 2)),
        (("Q", "W"), q(3, 2)),
        (("L", "W"), q(1, 2)),
        (("H", "W"), q(1, 2)),
        (("Q", "B"), q(1, 6)),
        (("U", "B"), q(4, 3)),
        (("D", "B"), q(1, 3)),
        (("L", "B"), q(1, 2)),
        (("E", "B"), q(1, 1)),
        (("H", "B"), q(1, 2)),
    ];
    let c = vec![
        ("Q", [q(4, 3), q(3, 4), q(1, 36)]),
        ("U", [q(4, 3), q(0, 1), q(4, 9)]),
        ("D", [q(4, 3), q(0, 1), q(1, 9)]),
        ("L", [q(0, 1), q(3, 4), q(1, 4)]),
        ("E", [q(0, 1), q(0, 1), q(1, 1)]),
        ("H", [q(0, 1), q(3, 4), q(1, 4)]),
    ];
    (s, c)
}

#[test]
fn invariants_table() {
    let model = Model::builtin("sm_one_family").unwrap();
    let inv = model.group_invariants(&PrimeField::standard()).unwrap();
    let (s_table, c_table) = report_invariants();
    for m in ["Q", "U", "D", "L", "E", "H"] {
        for r in ["G", "W", "B"] {
            let expected = s_table
                .iter()
                .find(|(k, _)| *k == (m, r))
                .map_or(q(0, 1), |(_, v)| v.clone());
            assert_eq!(inv.dynkin(m, r), Some(expected), "S_{m}^({r})");
        }
    }
    for (m, cs) in c_table {
        for (r, c) in ["G", "W", "B"].iter().zip(cs) {
            assert_eq!(inv.casimir(m, r), Some(c), "C_{m} {r}");
        }
    }
    assert_eq!(inv.adjoint, vec![q(3, 1), q(2, 1), q(0, 1)]);
    // sums over the fermions and eq:SLR (left- and right-handed sums)
    let total = |r: &str, ms: &[&str]| {
        ms.iter()
            .fold(q(0, 1), |acc, m| acc + inv.dynkin(m, r).unwrap())
    };
    let fermions = ["Q", "U", "D", "L", "E"];
    assert_eq!(
        ["G", "W", "B"].map(|r| total(r, &fermions)),
        [q(2, 1), q(2, 1), q(10, 3)]
    );
    assert_eq!(
        ["G", "W", "B"].map(|r| total(r, &["Q", "L"])),
        [q(1, 1), q(2, 1), q(2, 3)]
    );
    assert_eq!(
        ["G", "W", "B"].map(|r| total(r, &["U", "D", "E"])),
        [q(1, 1), q(0, 1), q(8, 3)]
    );
}

#[test]
fn invariants_match_the_golden_evanescent_coefficients() {
    // E_A^(r) = -1/3 S^(r) and Etilde_F^(r) = -2/3 S^(r) (final_counterterms.json: delta_S.evanescent.SM)
    let model = Model::builtin("sm_one_family").unwrap();
    let inv = model.group_invariants(&PrimeField::standard()).unwrap();
    let golden = json("golden/final_counterterms.json");
    let golden = &golden["delta_S"]["evanescent"]["SM"];
    for (r, coupling) in [("G", "g_s"), ("W", "g"), ("B", "gp")] {
        let s_r = ["Q", "U", "D", "L", "E"]
            .iter()
            .fold(q(0, 1), |acc, m| acc + inv.dynkin(m, r).unwrap());
        for (key, factor) in [
            (format!("E_A^({r})"), q(-1, 3)),
            (format!("Etilde_F^({r})"), q(-2, 3)),
        ] {
            // "-2*g_s**2/3": the coefficient of the squared coupling
            let value = golden[&key]
                .as_str()
                .unwrap()
                .replace(&format!("*{coupling}**2"), "");
            let value = feynkit_renorm::exact::parse_rational(&value).unwrap();
            assert_eq!(factor * s_r.clone(), value, "{key}");
        }
    }
}

#[test]
fn three_generations_use_a_flavour_index() {
    let doc = text("sm_one_family").replace("generations = 1", "generations = 3");
    let m3 = Model::from_toml(&doc).unwrap();
    let keys: Vec<String> = m3
        .fields()
        .get("Q")
        .unwrap()
        .slots
        .iter()
        .map(|s| s.space.key())
        .collect();
    assert_eq!(keys, vec!["spinor", "fund:G", "fund:W", "flavour"]);
    assert_eq!(m3.fields().get("H").unwrap().slots.len(), 1);
    assert!(m3.is_matrix("y_u"));
    assert_eq!(
        m3.fields().get("Q").unwrap().slots[3].space,
        Space::Flavour { dim: 3 }
    );
}

// ---------------------------------------------------------------------------------------------- refusals

fn refused(doc: &str) -> SpecError {
    Model::from_toml(doc).expect_err("the specification must be refused")
}

#[test]
fn invalid_specifications_are_rejected() {
    let base = text("sm_one_family");
    // the five cases of test_spec.py
    let equal = base.replace(r#"U = { chirality = "R""#, r#"U = { chirality = "L""#);
    assert!(matches!(refused(&equal), SpecError::EqualChiralities(c) if c == "y_u"));
    let charge = base.replace(r#"B = "-1/3""#, r#"B = "1/3""#);
    assert!(
        matches!(refused(&charge), SpecError::ChargesNotConserved { coupling, factor } if coupling == "y_d" && factor == "B")
    );
    let unknown_factor = base.replace(
        r#"E = { chirality = "R", B = "-1" }"#,
        r#"E = { chirality = "R", B = "-1", X = "F" }"#,
    );
    assert!(
        matches!(refused(&unknown_factor), SpecError::UnknownFactor { multiplet, factor } if multiplet == "E" && factor == "X")
    );
    let vertex = base.replace(
        r#"gauge_vertex = "barred_physical""#,
        r#"gauge_vertex = "full""#,
    );
    assert!(
        matches!(refused(&vertex), SpecError::UnsupportedRegularisation { option, .. } if option == "gauge_vertex")
    );
    let chirality = base.replace(r#"E = { chirality = "R""#, r#"E = { chirality = "D""#);
    assert!(
        matches!(refused(&chirality), SpecError::UnsupportedChirality { multiplet, .. } if multiplet == "E")
    );
}

/// What the oracle mishandles is refused here by name: an unsupported
/// representation (the oracle stops with a bare `KeyError('6')`) and an
/// operator of mass dimension six (the oracle accepts `(H^dag H)^3` with a
/// coupling of dimension -2 and passes it on).
#[test]
fn unsupported_representations_and_dimension_six_operators_are_refused_by_name() {
    let base = text("sm_one_family");
    let sextet = base.replace(
        r#"Q = { chirality = "L", G = "F""#,
        r#"Q = { chirality = "L", G = "6""#,
    );
    match refused(&sextet) {
        SpecError::Representation { multiplet, source } => {
            assert_eq!(multiplet, "Q");
            assert!(source.to_string().contains("\"6\""), "{source}");
        }
        other => panic!("{other}"),
    }
    for (old, new) in [
        (
            r#"L = { chirality = "L", W = "F""#,
            r#"L = { chirality = "L", W = "S""#,
        ),
        (
            r#"H = { complex = true, W = "F""#,
            r#"H = { complex = true, W = "Abar""#,
        ),
        (
            r#"Q = { chirality = "L", G = "F""#,
            r#"Q = { chirality = "L", G = 3"#,
        ),
        (
            r#"E = { chirality = "R", B = "-1" }"#,
            r#"E = { chirality = "R", B = "F" }"#,
        ),
        (
            r#"U = { chirality = "R", G = "F""#,
            r#"U = { chirality = "R", G = "2/3""#,
        ),
        (
            r#"D = { chirality = "R", G = "F""#,
            r#"D = { chirality = "R", G = true"#,
        ),
    ] {
        assert!(
            matches!(
                refused(&base.replace(old, new)),
                SpecError::Representation { .. }
            ),
            "{new}"
        );
    }
    let pairs = r#"[["H", "H"], ["H", "H"], ["H", "H"]]"#;
    let dim6 = format!(
        "{}\n[[potential]]\ncoupling = \"c6\"\nbilinears = {pairs}\n",
        base.replace("lambda = {}", "lambda = {}\nc6 = {}")
    );
    match refused(&dim6) {
        SpecError::NonRenormalisable { parameters, .. } => {
            assert_eq!(parameters, vec![("c6".to_owned(), "-2".to_owned())]);
        }
        other => panic!("{other}"),
    }
    let dim8 = dim6.replace(pairs, r#"[["H", "H"], ["H", "H"], ["H", "H"], ["H", "H"]]"#);
    assert!(matches!(
        refused(&dim8),
        SpecError::NonRenormalisable { .. }
    ));
}

#[test]
fn other_refusals_are_named() {
    let base = text("sm_one_family");
    let cases: Vec<RefusalCase> = vec![
        (
            format!("{base}\nextra = 1\n"),
            |e| matches!(e, SpecError::UnknownKey { key, .. } if key == "extra"),
        ),
        (
            base.replace(
                "y_u = { flavour = true }",
                "y_u = { flavour = true, complx = true }",
            ),
            |e| matches!(e, SpecError::UnknownKey { key, .. } if key == "complx"),
        ),
        (
            base.replace(r#"group = "SU(3)""#, r#"group = "SO(10)""#),
            |e| matches!(e, SpecError::Group { factor, .. } if factor == "G"),
        ),
        (base.replace("generations = 1", "generations = 0"), |e| {
            matches!(e, SpecError::Generations(0))
        }),
        (
            base.replace(r#"kind = "linear_covariant""#, r#"kind = "axial""#),
            |e| matches!(e, SpecError::UnsupportedGaugeFixing(k) if k == "axial"),
        ),
        (
            base.replace(r#"scheme = "BMHV""#, r#"scheme = "NDR""#),
            |e| matches!(e, SpecError::UnsupportedRegularisation { option, .. } if option == "scheme"),
        ),
        (
            base.replace("sterile_partners = true", r#"sterile_partners = "true""#),
            |e| matches!(e, SpecError::UnsupportedRegularisation { option, .. } if option == "sterile_partners"),
        ),
        (
            base.replace("y_e = { flavour = true }\n", ""),
            |e| matches!(e, SpecError::UndeclaredParameter(p) if p == "y_e"),
        ),
        (
            base.replace(r#"bilinears = [["H", "H"]]"#, "bilinears = []"),
            |e| matches!(e, SpecError::EmptyPotentialTerm(c) if c == "m2"),
        ),
        (
            base.replace(r#"bilinears = [["H", "H"]]"#, r#"bilinears = [["H", "Q"]]"#),
            |e| matches!(e, SpecError::PotentialNotScalars { .. }),
        ),
        (
            base.replace(r#"scalar = "Hdag""#, r#"scalar = "Phi""#),
            |e| matches!(e, SpecError::YukawaUnknownField { what: "scalar", .. }),
        ),
        (
            base.replace(r#"g_s" }"#, r#"lambda" }"#),
            |e| matches!(e, SpecError::CouplingIsParameter(c) if c == "lambda"),
        ),
        ("this is not toml".to_owned(), |e| {
            matches!(e, SpecError::Toml(_))
        }),
        (
            base.replace(r#"name = "sm_one_family""#, ""),
            |e| matches!(e, SpecError::MissingKey { key, .. } if key == "name"),
        ),
    ];
    for (doc, expected) in cases {
        let error = refused(&doc);
        assert!(expected(&error), "unexpected refusal: {error}");
    }
    // a real scalar must be in a real representation
    let real = base
        .split("# L_Yuk")
        .next()
        .unwrap()
        .replace("H = { complex = true", "H = { complex = false")
        .replace(
            "y_u = { flavour = true }\ny_d = { flavour = true }\ny_e = { flavour = true }\n",
            "",
        );
    assert!(matches!(refused(&real), SpecError::RealScalarComplexRep(s) if s == "H"));
    // flavour: a Yukawa term between flavoured fermions needs a matrix
    let sm = text("sm").replace(
        "y_e = { flavour = true, real = false }",
        "y_e = { real = false }",
    );
    assert!(matches!(refused(&sm), SpecError::Flavour(_)));
}

#[test]
fn specification_order_is_the_order_of_the_document() {
    // tables are read in source order, whatever the map type of the TOML reader
    let model = Model::builtin("sm_one_family").unwrap();
    let factors: Vec<&str> = model.group().factors().iter().map(|f| f.name()).collect();
    assert_eq!(factors, vec!["G", "W", "B"]);
    let fermions: Vec<&str> = model
        .spec()
        .fermions
        .iter()
        .map(|m| m.name.as_str())
        .collect();
    assert_eq!(fermions, vec!["Q", "U", "D", "L", "E"]);
    let params: Vec<&str> = model
        .spec()
        .parameters
        .iter()
        .map(|p| p.name.as_str())
        .collect();
    assert_eq!(params, vec!["m2", "lambda", "y_u", "y_d", "y_e", "xi"]);
    let dims: Vec<&str> = model
        .parameter_dimensions()
        .iter()
        .map(|(p, _)| p.as_str())
        .collect();
    assert_eq!(
        dims,
        vec!["g_s", "g", "gp", "m2", "lambda", "y_u", "y_d", "y_e", "xi"]
    );
    // a reordered gauge table reorders the combined adjoint index
    let swapped = text("sm_one_family").replace(
        "G = { group = \"SU(3)\", coupling = \"g_s\" }\nW = { group = \"SU(2)\", coupling = \"g\" }",
        "W = { group = \"SU(2)\", coupling = \"g\" }\nG = { group = \"SU(3)\", coupling = \"g_s\" }",
    );
    let spec = ModelSpec::from_toml(&swapped).unwrap();
    assert_eq!(spec.group.adjoint_range("W"), Some(0..3));
}

// ---------------------------------------------------------------------------------------------- refusals

/// The group invariants of a specification with U(1) charges `1/256` are exact (one-prime
/// reconstruction gave `S = C = -32752/129`).
#[test]
fn group_invariants_of_small_charges_are_exact() {
    let doc = r#"
name = "small_charges"
generations = 1
[gauge]
B = { group = "U(1)", coupling = "e" }
[fermions]
L = { chirality = "L", B = "1/256" }
R = { chirality = "R", B = "1/256" }
[scalars]
phi = { complex = true, B = "1/256" }
[parameters]
m2 = {}
[[potential]]
coupling = "m2"
bilinears = [["phi", "phi"]]
"#;
    let model = Model::from_toml(doc).unwrap();
    let inv = model.group_invariants(&PrimeField::standard()).unwrap();
    for m in ["L", "R", "phi"] {
        assert_eq!(inv.dynkin(m, "B"), Some(q(1, 65_536)), "{m}");
        assert_eq!(inv.casimir(m, "B"), Some(q(1, 65_536)), "{m}");
    }
    assert_eq!(inv.adjoint, vec![q(0, 1)]);
}

/// A declared name that collides with a derived field name is a specification error by name, not an
/// internal error of the field table.
#[test]
fn names_of_derived_fields_are_reserved() {
    let base = text("sm_one_family");
    let cases = [
        // a scalar Ubar (the conjugate of the fermion U)
        (
            base.replace(
                r#"H = { complex = true, W = "F", B = "1/2" }"#,
                "H = { complex = true, W = \"F\", B = \"1/2\" }\nUbar = { complex = true }",
            ),
            "Ubar",
        ),
        // a fermion Hdag (the conjugate of the scalar H)
        (
            base.replace(
                r#"E = { chirality = "R", B = "-1" }"#,
                "E = { chirality = \"R\", B = \"-1\" }\nHdag = { chirality = \"L\" }",
            ),
            "Hdag",
        ),
        // a scalar src_H (the source of H)
        (
            base.replace(
                r#"H = { complex = true, W = "F", B = "1/2" }"#,
                "H = { complex = true, W = \"F\", B = \"1/2\" }\nsrc_H = { complex = true }",
            ),
            "src_H",
        ),
        // a fermion gh_G (the ghost of the gluon)
        (
            base.replace(
                r#"E = { chirality = "R", B = "-1" }"#,
                "E = { chirality = \"R\", B = \"-1\" }\ngh_G = { chirality = \"L\" }",
            ),
            "gh_G",
        ),
    ];
    for (doc, name) in cases {
        assert_ne!(doc, base, "{name}: the replacement must apply");
        match refused(&doc) {
            SpecError::ReservedName(n) => assert_eq!(n, name),
            other => panic!("{name}: {other:?}"),
        }
    }
}

/// The local copies of `feynkit_model`'s enums stay in step. The matches are
/// exhaustive in both directions, so a new variant on either side stops this
/// test from compiling. (`feynkit_model::RegularizationScheme::Ndr` has no
/// counterpart: NDR is refused by the specification.)
#[test]
fn local_enums_are_in_step_with_feynkit_model() {
    use feynkit_model::{GaugeGroupKind as ModelKind, RegularizationScheme as ModelScheme};
    fn to_model(kind: GaugeGroupKind) -> ModelKind {
        match kind {
            GaugeGroupKind::Su => ModelKind::Su,
            GaugeGroupKind::U1 => ModelKind::U1,
        }
    }
    fn from_model(kind: ModelKind) -> GaugeGroupKind {
        match kind {
            ModelKind::Su => GaugeGroupKind::Su,
            ModelKind::U1 => GaugeGroupKind::U1,
        }
    }
    fn scheme_to_model(scheme: Regularisation) -> ModelScheme {
        match scheme {
            Regularisation::Bmhv => ModelScheme::Bmhv,
        }
    }
    fn scheme_from_model(scheme: ModelScheme) -> Option<Regularisation> {
        match scheme {
            ModelScheme::Bmhv => Some(Regularisation::Bmhv),
            ModelScheme::Ndr => None,
        }
    }
    for kind in [GaugeGroupKind::Su, GaugeGroupKind::U1] {
        assert_eq!(from_model(to_model(kind)), kind);
    }
    assert_eq!(
        scheme_from_model(scheme_to_model(Regularisation::Bmhv)),
        Some(Regularisation::Bmhv)
    );
    assert_eq!(scheme_from_model(ModelScheme::Ndr), None);
    // and the specification refuses NDR by name
    let ndr = text("sm_one_family").replace(r#"scheme = "BMHV""#, r#"scheme = "NDR""#);
    assert!(matches!(
        refused(&ndr),
        SpecError::UnsupportedRegularisation { .. }
    ));
}

/// `dim s = 4 - dim X^* - dim X`, the same for every source (1 in the report's conventions), and
/// refused when inconsistent or absent.
#[test]
fn brst_dimension_from_the_sources() {
    for name in MODELS {
        let model = Model::builtin(name).unwrap();
        assert_eq!(model.fields().brst_dimension().unwrap(), q(1, 1), "{name}");
    }
    let model = Model::builtin("toy_flavour").unwrap();
    let mut infos: Vec<FieldInfo> = model.fields().iter().cloned().collect();
    let k = infos.iter().position(|f| f.name == "src_phi").unwrap();
    infos[k].dimension = q(1, 1);
    let broken = FieldTable::new(infos).unwrap();
    assert!(
        matches!(broken.brst_dimension(), Err(FieldError::BrstDimension(values)) if values.len() == 2)
    );
    let no_sources = FieldTable::new(
        model
            .fields()
            .iter()
            .filter(|f| f.name == "phi" || f.name == "phidag")
            .cloned()
            .map(|mut f| {
                f.source = None;
                f
            })
            .collect(),
    )
    .unwrap();
    assert!(
        matches!(no_sources.brst_dimension(), Err(FieldError::BrstDimension(values)) if values.is_empty())
    );
}
