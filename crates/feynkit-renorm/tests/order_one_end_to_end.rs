//! Order 1 end to end: the reference configurations of the gate.
//!
//! `golden/class_results_golden.json` holds 842 explicit configurations (every
//! derived class of ghost number 0 and 1 of the one-family model; the pole
//! `V_G` / `V_{b_d G}` in `D = 6` on full spinors and `V_{X_1}` in `D = 4` on
//! physical spinors), computed by the stand-alone reference engines, not by the
//! package. Here they are read as explicit samples of the port's
//! fingerprinter and checked through `LaurentData` (the readouts `pole(1)` =
//! `c[0, 1]` and `finite()` = `c[1, 1]`) against a back-end that serves the
//! oracle's frozen order data (`c[0, 1] = -V_C`, `c[1, 1] = V_X`). This pins
//! the conventions the forest's class sums must meet on the same samples
//! (sign, units, leg order, Grassmann order, spinor projection, couplings).

mod flavour_support;
mod matching_support;
mod order1_support;
mod store_support;

use std::collections::BTreeMap;

use feynkit_renorm::{
    exact::PrimeField,
    functional::LocalFunctional,
    laurent_data::LaurentData,
    matching::{ClassData, OrderContext},
    spec::Model,
    store::OrderStore,
    writer::{WriterOptions, write_model},
};
use order1_support::*;
use symbolica::atom::{Atom, AtomCore};

fn context(model: &Model) -> OrderContext<'_> {
    let q = matching_support::oracle_basis(
        model,
        if model.name() == "sm" {
            "bases/sm_counterterm_Q.json.gz"
        } else {
            "bases/sm_one_family_counterterm_Q.json.gz"
        },
    );
    OrderContext::new(model, 1, q, None, None).unwrap()
}

/// Checks the cases selected by `keep` and returns (checked, failures);
/// `sign` multiplies the frozen `C` (a negative control with `-1`).
fn check_with(keep: impl Fn(&GoldenCase) -> bool, sign: i64) -> (usize, Vec<String>) {
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let (c, x) = matching_support::order_data(&model, "golden/sm_one_family_order_data.json.gz");
    let c = feynkit_renorm::functional::LocalFunctional::integrate(
        c.density()
            .scale(model.fields(), &symbolica::atom::Atom::num(sign))
            .unwrap(),
    )
    .unwrap();
    let src = FrozenBackend {
        model: &model,
        space: &ctx.space,
        pole0: Some(c.clone()),
        pole1: Some(matching_support::bd(&model, &c)),
        breaking: Some(x),
    };
    let data = LaurentData::new(&src, 1, &ctx.space).unwrap();
    let (cases, couplings) = golden_cases();
    let field = PrimeField::standard();
    let mut fps = BTreeMap::new();
    let (mut checked, mut bad) = (0, Vec::new());
    for case in cases.iter().filter(|c| keep(c)) {
        let fp = fps
            .entry(case.dimension)
            .or_insert_with(|| golden_fingerprinter(&ctx, &field, case.dimension, &couplings));
        let (smp, want) = golden_sample(fp, case);
        let got = data
            .values(&case.quantity.readout(), &case.fields, fp, &smp)
            .unwrap()[0];
        checked += 1;
        if got != want {
            bad.push(format!(
                "case {} {:?} {:?} (ghost {})",
                case.index, case.fields, case.quantity, case.ghost_number
            ));
        }
    }
    (checked, bad)
}

fn check(keep: impl Fn(&GoldenCase) -> bool) -> (usize, Vec<String>) {
    check_with(keep, 1)
}

/// The file itself: 842 configurations, 170 poles at ghost number 0, 336 at
/// ghost number 1, 336 breakings; every class of a configuration is a class
/// of the model.
#[test]
fn the_reference_configurations_are_read() {
    let (cases, couplings) = golden_cases();
    assert_eq!(cases.len(), 842);
    let count = |q: Quantity, g: i32| {
        cases
            .iter()
            .filter(|c| c.quantity == q && c.ghost_number == g)
            .count()
    };
    assert_eq!(count(Quantity::Pole, 0), 170);
    assert_eq!(count(Quantity::Pole, 1), 336);
    assert_eq!(count(Quantity::Breaking, 1), 336);
    assert_eq!(couplings.len(), 8);
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let mut classes: Vec<Vec<String>> = Vec::new();
    for g in [0, 1] {
        classes.extend(ctx.classes(g).unwrap());
    }
    let sorted = |v: &[String]| {
        let mut v = v.to_vec();
        v.sort();
        v
    };
    let known: std::collections::BTreeSet<Vec<String>> =
        classes.iter().map(|c| sorted(c)).collect();
    for c in &cases {
        assert!(
            known.contains(&sorted(&c.fields)),
            "case {}: {:?} is not a fitted class",
            c.index,
            c.fields
        );
        assert_eq!(
            c.dimension,
            if c.quantity == Quantity::Pole { 6 } else { 4 }
        );
        assert_eq!(c.physical, c.quantity == Quantity::Breaking);
    }
}

/// A sample of the configurations (the first of every kind and every 25th):
/// the frozen order data through `LaurentData` give the reference values.
#[test]
#[ignore = "slow: over 60 s in a debug build (110 s, 71 s, 60 s timed out under load)"]
fn sample_configurations_from_the_frozen_order_data() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let (checked, bad) = check(|c| c.index.is_multiple_of(25) || [0, 170, 506].contains(&c.index));
    assert!(checked >= 30);
    assert!(
        bad.is_empty(),
        "{} of {checked} differ: {bad:#?}",
        bad.len()
    );
}

/// All 842 configurations from the frozen order data through `LaurentData`.
#[test]
#[ignore = "slow (842 evaluations of the frozen C, b_d C and X_1)"]
fn every_configuration_from_the_frozen_order_data() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let (checked, bad) = check(|_| true);
    assert_eq!(checked, 842);
    assert!(
        bad.is_empty(),
        "{} of {checked} differ: {bad:#?}",
        bad.len()
    );
}

/// Negative control: the opposite sign of the pole data (a back-end that
/// carries its own sign) fails on every sampled pole configuration with a
/// non-zero reference value, and on no other configuration.
#[test]
#[ignore = "slow: over 60 s in a debug build (110 s, 71 s, 60 s timed out under load)"]
fn the_opposite_sign_of_the_pole_data_is_seen() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let keep = |c: &GoldenCase| c.index.is_multiple_of(25) || [0, 170, 506].contains(&c.index);
    let (checked, bad) = check_with(keep, -1);
    let (cases, _) = golden_cases();
    let nonzero = |c: &GoldenCase| c.raw["value"] != serde_json::json!(["0", "0"]);
    let poles: Vec<usize> = cases
        .iter()
        .filter(|c| keep(c) && c.quantity == Quantity::Pole && nonzero(c))
        .map(|c| c.index)
        .collect();
    assert!(poles.len() >= 5);
    assert!(checked > poles.len());
    let got: Vec<usize> = bad
        .iter()
        .map(|b| b.split_whitespace().nth(1).unwrap().parse().unwrap())
        .collect();
    assert_eq!(got, poles, "{bad:#?}");
}

// ------------------------------------------------------------------------------------------ the forest's records

/// The graph of the package's enumeration of `W H Hdag` that the generator does
/// not produce (`[S0: W W H Hdag @1,2][S0: W W W @0]`, a W bubble) is zero on
/// every key: its `SU(2)` factor is `f^{a b c} {T^a, T^b}_{i j}` (the triple
/// vertex carries `f^{abc}`, the quartic one `{T^a, T^b}` symmetrised over its
/// two `W` legs), and the Lorentz-Dirac factor multiplies it. Evaluated
/// independently with the port's explicit `SU(2)` tables on samples of `W H
/// Hdag` (the `W` leg's Lorentz label contracted with its momentum): exactly
/// zero; control: the commutator `[T^a, T^b]` in its place is not zero. The
/// route of this package does not enumerate multiplet graphs (it sums every
/// generated component diagram and compares the counts with the independent
/// enumeration, which has no such graph either); this test is the record of the
/// zero for the package's own enumeration, which has that graph.
#[test]
fn the_w_bubble_of_w_h_hdag_has_a_zero_group_factor() {
    use feynkit_renorm::{
        fields::Space,
        functional::{fresh, heads},
    };
    let model = Model::builtin("sm_one_family").unwrap();
    let h = heads();
    for d in [4, 6] {
        let fp = feynkit_renorm::fingerprint::Fingerprinter::new(&model, PrimeField::standard(), d)
            .unwrap();
        let smp = fp.samples(&["W", "H", "Hdag"], 3, 5).unwrap();
        let legs = smp.legs();
        let pick = |k: usize, kind: feynkit_renorm::functional::LabelKind| {
            legs[k]
                .labels
                .iter()
                .find(|l| feynkit_renorm::functional::label_kind(l.as_view()) == Some(kind))
                .unwrap()
                .clone()
        };
        use feynkit_renorm::functional::LabelKind;
        let (mu, c) = (pick(0, LabelKind::Lorentz), pick(0, LabelKind::Adjoint));
        let (i, j) = (
            pick(1, LabelKind::Fundamental),
            pick(2, LabelKind::Fundamental),
        );
        let adj = Space::Adjoint {
            factor: "W".into(),
            dim: 3,
        };
        let fund = Space::Fundamental {
            factor: "W".into(),
            dim: 2,
        };
        let (a, b, k) = (fresh(&adj), fresh(&adj), fresh(&fund));
        let ta_tb = h.t.call((&a, &i, &k)) * h.t.call((&b, &k, &j));
        let tb_ta = h.t.call((&b, &i, &k)) * h.t.call((&a, &k, &j));
        let lorentz = h.p.call((1, &mu));
        let triple = h.f.call((&a, &b, &c));
        let anti = fp
            .evaluate(&(&triple * (&ta_tb + &tb_ta) * &lorentz), &smp)
            .unwrap();
        assert!(anti.iter().all(|x| *x == 0), "D = {d}: {anti:?}");
        let control = fp
            .evaluate(&(&triple * (&ta_tb - &tb_ta) * &lorentz), &smp)
            .unwrap();
        assert!(
            control.iter().any(|x| *x != 0),
            "D = {d}: the control vanishes"
        );
    }
}

type Bundle = BTreeMap<String, BTreeMap<String, String>>;

/// The frozen forest records of four classes (`forest_records/records_sample.json.gz`):
/// the model file text and the bundle of class directories.
fn sample_bundle() -> (String, Bundle) {
    let doc = json("forest_records/records_sample.json.gz");
    let model = doc["model_json"].as_str().unwrap().to_owned();
    let bundle = doc["classes"]
        .as_object()
        .unwrap()
        .iter()
        .map(|(c, files)| {
            (
                c.clone(),
                files
                    .as_object()
                    .unwrap()
                    .iter()
                    .map(|(f, t)| (f.clone(), t.as_str().unwrap().to_owned()))
                    .collect(),
            )
        })
        .collect();
    (model, bundle)
}

fn sample_values(bundle: Bundle, model_json: &str) -> (usize, Vec<String>, Vec<String>) {
    sample_values_with(bundle, model_json, &[])
}

/// As [`sample_values`], with the classes in `accept` accepted as empty
/// (`RecordSource::accept_empty`).
fn sample_values_with(
    bundle: Bundle,
    model_json: &str,
    accept: &[&[&str]],
) -> (usize, Vec<String>, Vec<String>) {
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let mut src =
        feynkit_renorm::forest_keys::RecordSource::from_bundle(&model, model_json, bundle).unwrap();
    for class in accept {
        let class: Vec<String> = class.iter().map(|x| (*x).to_owned()).collect();
        src.accept_empty(&class, "a test's proof");
    }
    let data = LaurentData::new(&src, 1, &ctx.space).unwrap();
    let (cases, couplings) = golden_cases();
    let field = PrimeField::standard();
    let mut fps = BTreeMap::new();
    let classes = [
        vec!["B", "B"],
        vec!["W", "H", "Hdag"],
        vec!["G", "Q", "Qbar"],
        vec!["gh_W", "Q", "src_Q"],
    ];
    let (mut equal, mut bad, mut refused) = (0, Vec::new(), Vec::new());
    for case in cases
        .iter()
        .filter(|c| classes.iter().any(|k| *k == c.fields))
    {
        let fp = fps
            .entry(case.dimension)
            .or_insert_with(|| golden_fingerprinter(&ctx, &field, case.dimension, &couplings));
        let (smp, want) = golden_sample(fp, case);
        match data.values(&case.quantity.readout(), &case.fields, fp, &smp) {
            Ok(v) if v[0] == want => equal += 1,
            Ok(_) => bad.push(format!("case {}", case.index)),
            Err(e) => refused.push(format!("case {}: {e}", case.index)),
        }
    }
    (equal, bad, refused)
}

/// Sample classes of the forest in the default tests: the frozen records of
/// four classes (gauge, scalar with SU(2) components, quarks with colour, a
/// ghost-number-1 class with a BRST source; 125 component diagrams)
/// translated and summed on the reference configurations of those classes:
/// all equal. Controls: a missing record and a refused graph each refuse the
/// class by name (never a sum without them).
#[test]
fn sample_classes_from_the_frozen_forest_records() {
    let (model_json, bundle) = sample_bundle();
    let (equal, bad, refused) = sample_values(bundle.clone(), &model_json);
    assert!(bad.is_empty() && refused.is_empty(), "{bad:?} {refused:?}");
    assert!(equal >= 8, "{equal}");
    // a record removed
    let mut missing = bundle.clone();
    missing.get_mut("W_H_Hdag").unwrap().remove("00005.json");
    let (_, _, refused) = sample_values(missing, &model_json);
    assert!(
        !refused.is_empty()
            && refused
                .iter()
                .all(|r| r.contains("W H Hdag") && r.contains("no record")),
        "{refused:?}"
    );
    // a refused graph
    let mut no = bundle;
    let rec = no
        .get_mut("G_Q_Qbar")
        .unwrap()
        .get_mut("00003.json")
        .unwrap();
    let mut v: serde_json::Value = serde_json::from_str(rec).unwrap();
    v["status"] = serde_json::json!("refused");
    *rec = v.to_string();
    let (_, _, refused) = sample_values(no, &model_json);
    assert!(
        !refused.is_empty()
            && refused
                .iter()
                .all(|r| r.contains("G Q Qbar") && r.contains("refused")),
        "{refused:?}"
    );
}

/// The reader fails closed on what it cannot trust: each planted defect in one
/// record (or in the graph list) of one class of the frozen sample refuses THAT
/// class by name and with the reason, never a sum: a graph listed twice, a
/// record that names another position, a loop ratio other than the run's,
/// unclean engine checks, unclean `engine_c12` checks (and missing ones), keys
/// in raw form without the recorded canonicalisation error. A class whose run
/// lists no diagram is refused unless the caller accepts it with a proof, and
/// then it is zero (here wrongly: the reference values of `B B` are not zero).
#[test]
fn the_reader_refuses_what_it_cannot_trust() {
    let (model_json, bundle) = sample_bundle();
    let edit = |class: &str, file: &str, f: &dyn Fn(&mut serde_json::Value)| -> Bundle {
        let mut b = bundle.clone();
        let rec = b.get_mut(class).unwrap().get_mut(file).unwrap();
        let mut v: serde_json::Value = serde_json::from_str(rec).unwrap();
        f(&mut v);
        *rec = v.to_string();
        b
    };
    let refused_by = |b: Bundle, class: &str, why: &str| {
        let (_, bad, refused) = sample_values(b, &model_json);
        assert!(bad.is_empty(), "{why}: values instead of a refusal {bad:?}");
        assert!(
            !refused.is_empty() && refused.iter().all(|r| r.contains(class) && r.contains(why)),
            "{why}: {refused:?}"
        );
    };
    let listed_twice = edit("W_H_Hdag", "graphs.json", &|v| {
        let g = v["graphs"][0].clone();
        v["graphs"].as_array_mut().unwrap().push(g);
    });
    refused_by(listed_twice, "W H Hdag", "listed twice");
    let position = edit("W_H_Hdag", "00002.json", &|v| {
        v["position"] = serde_json::json!(3)
    });
    refused_by(position, "W H Hdag", "the record says position");
    let ratio = edit("G_Q_Qbar", "00001.json", &|v| {
        v["loop_ratio"] = serde_json::json!("1")
    });
    refused_by(ratio, "G Q Qbar", "loop ratio 1");
    let checks = edit("B_B", "00000.json", &|v| {
        v["engine_checks"]["clean"] = serde_json::json!(false)
    });
    refused_by(checks, "B B", "engine checks not clean");
    let c12 = edit("B_B", "00000.json", &|v| {
        v["engine_c12"]["clean"] = serde_json::json!(false)
    });
    refused_by(c12, "B B", "engine_c12 checks not clean");
    let no_c12 = edit("B_B", "00000.json", &|v| {
        v.as_object_mut().unwrap().remove("engine_c12");
    });
    refused_by(no_c12, "B B", "engine_c12 checks not clean");
    let raw = edit("gh_W_Q_src_Q", "00000.json", &|v| {
        v["key_form"] = serde_json::json!("raw")
    });
    refused_by(
        raw,
        "gh_W Q src_Q",
        "without a recorded canonicalisation error",
    );
    // raw keys WITH the recorded error are read (the run's 1,621 such records)
    let raw_ok = edit("gh_W_Q_src_Q", "00000.json", &|v| {
        v["key_form"] = serde_json::json!("raw");
        v["canonical_error"] = serde_json::json!("a recorded error");
    });
    let (_, bad, refused) = sample_values(raw_ok, &model_json);
    assert!(bad.is_empty() && refused.is_empty(), "{bad:?} {refused:?}");
    // an empty class: refused without a proof; accepted with one, it is zero
    let mut empty = bundle.clone();
    let list = empty.get_mut("B_B").unwrap();
    let mut v: serde_json::Value = serde_json::from_str(&list["graphs.json"]).unwrap();
    v["graphs"] = serde_json::json!([]);
    list.insert("graphs.json".into(), v.to_string());
    refused_by(empty.clone(), "B B", "the generator produced no diagram");
    let (_, bad, refused) = sample_values_with(empty, &model_json, &[&["B", "B"]]);
    assert!(refused.is_empty(), "{refused:?}");
    assert!(
        !bad.is_empty(),
        "the accepted empty class B B must read as zero"
    );
}

/// The one-leg theorem's conditions for `gh_B`, as `empty_classes` tests them:
/// the class has exactly FIVE one-loop graphs (the `Delta_1` vertices `gh_B F
/// Fbar` with the `F` line closed, `F` = `Q, U, D, L, E`), and the loop
/// propagator of EACH is read from the port's action: no parameter. Control:
/// the Higgs propagator carries one (its mass term), so a massive one-vertex
/// loop is not accepted.
#[test]
fn the_one_leg_theorem_reads_every_propagator() {
    let model = Model::builtin("sm_one_family").unwrap();
    let graphs = single_vertex_graphs(&model, &["gh_B".to_owned()], 1);
    assert_eq!(graphs.len(), 5, "{graphs:?}");
    let mut loops: Vec<String> = Vec::new();
    for (delta, _, a, b) in &graphs {
        assert!(*delta);
        assert_eq!(
            propagator_parameters(&model, a, b).unwrap(),
            Vec::<String>::new(),
            "<{a} {b}>"
        );
        let mut pair = [a.clone(), b.clone()];
        pair.sort();
        loops.push(pair.join(" "));
    }
    loops.sort();
    assert_eq!(loops, ["D Dbar", "E Ebar", "L Lbar", "Q Qbar", "U Ubar"]);
    let higgs = propagator_parameters(&model, "H", "Hdag").unwrap();
    assert!(
        !higgs.is_empty(),
        "the control: the Higgs propagator has a mass parameter"
    );
}

/// The reader and the algebra library's own Levi-Civita tensor. A synthetic record of `B B B B`
/// whose key is Idenso's closed spinor chain `tr(gamma^a gamma^b gamma^c gamma^d gamma5)` (`a..d`
/// the Lorentz labels of the four legs) is read by `RecordSource` (the port's `gamma`, `gamma5`)
/// and is not zero in `D = 4`, `6`; the same record after Idenso's own simplification of that key
/// (`4 epsilon(a, b, c, d)`, Idenso's convention) is REFUSED by the name `IdensoLeviCivita`: no
/// current writer emits that form (the engine writes `levi_civita`), and the reader's conversion of
/// it was removed (no legacy support). The sign of the engine's form is pinned end to end by
/// `gammalooprs/tests/eps_anchor.rs`.
#[test]
fn the_levi_civita_sign_is_pinned_by_a_gamma5_trace() {
    use idenso::{
        dirac::{AGS, GammaSimplifySettings},
        tensor::{AlgebraSettings, ContractSettings, SymbolicTensor},
    };
    use symbolica::atom::FunctionBuilder;
    let (model_json, _) = sample_bundle();
    let parse = |t: &str| Atom::parse(t, "feynkit_renorm_forest", Default::default()).unwrap();
    let bis = |i: &str| {
        parse(&format!(
            "spenso::{{spenso::representation,spenso::self_dual}}::bis(4,spenso::{{spenso::dummy-index}}::{i})"
        ))
    };
    let mink = |k: usize| {
        parse(&format!(
            "spenso::{{spenso::representation,spenso::self_dual}}::mink(4,gammalooprs::{{spenso::index}}::hedge({k},1))"
        ))
    };
    let s: Vec<Atom> = (0..5).map(|i| bis(&format!("d_{}", 11 + i))).collect();
    let mut chain = Atom::num(1);
    for k in 0..4 {
        chain *= FunctionBuilder::new(AGS.gamma)
            .add_arg(&s[k])
            .add_arg(&s[k + 1])
            .add_arg(mink(k))
            .finish();
    }
    chain *= FunctionBuilder::new(AGS.gamma5)
        .add_arg(&s[4])
        .add_arg(&s[0])
        .finish();
    let simplified = SymbolicTensor::infer(chain.as_view().to_owned())
        .unwrap()
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default()),
            epsilon: true,
            ..Default::default()
        })
        .unwrap()
        .contract(ContractSettings {
            collect_chains: false,
            collect_traces: false,
            ..Default::default()
        })
        .unwrap()
        .into_expression();
    let text = simplified.to_canonical_string();
    assert!(
        text.contains("::epsilon(") && !text.contains("::gamma(") && !text.contains("::gamma5("),
        "{text}"
    );
    let record = |key: &Atom| -> Bundle {
        let legs: Vec<serde_json::Value> = (0..4)
            .map(|k| {
                serde_json::json!({"edge": k, "flow": "sink", "hedge": k, "leg": k, "momentum": k,
                "particle": "B", "tuple_particle": "B"})
            })
            .collect();
        let rec = serde_json::json!({"class": "B B B B", "fields": ["B", "B", "B", "B"],
            "particles": ["B", "B", "B", "B"], "ghost_number": 0, "loops": 1, "order": 1, "position": 0,
            "loop_ratio": "-1", "status": "ok", "key_form": "canonical",
            "engine_checks": {"auxiliary_mass": false, "logarithm": false, "master_constant": false, "float": false,
                "clean": true},
            "engine_c12": {"clean": true},
            "keys": {"0,1": format!("({})*𝜋^(-2)", key.to_canonical_string())}, "legs": legs});
        let list = serde_json::json!({"class": "B B B B", "fields": ["B", "B", "B", "B"],
            "graphs": [{"position": 0, "particles": ["B", "B", "B", "B"]}]});
        BTreeMap::from([(
            "B_B_B_B".to_owned(),
            BTreeMap::from([
                ("graphs.json".to_owned(), list.to_string()),
                ("00000.json".to_owned(), rec.to_string()),
            ]),
        )])
    };
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let names = ctx.space.names().to_vec();
    let field = PrimeField::standard();
    let class: Vec<String> = ["B", "B", "B", "B"]
        .iter()
        .map(|x| (*x).to_owned())
        .collect();
    let (a, b) = (record(&chain), record(&simplified));
    let src_a =
        feynkit_renorm::forest_keys::RecordSource::from_bundle(&model, &model_json, a).unwrap();
    let only = std::collections::BTreeSet::from([0u64]);
    let mut nonzero = 0;
    for d in [4, 6] {
        let fp = ctx
            .fingerprinter(&field, d, feynkit_renorm::fingerprint::ISign::Plus)
            .unwrap();
        let smp = fp.samples(&class, 3, 5).unwrap();
        let point: Vec<u64> = names.iter().map(|n| fp.scalar_value(n).unwrap()).collect();
        let va = src_a
            .laurent_of_graphs(&class, &only, &fp, &names, &smp)
            .unwrap()
            .at(&point)
            .unwrap();
        nonzero += va.coefficient(0, 1).unwrap().iter().filter(|x| **x != 0).count();
        // the algebra library's own form: refused by name
        let refusal = match feynkit_renorm::forest_keys::RecordSource::from_bundle(
            &model,
            &model_json,
            b.clone(),
        ) {
            Err(e) => e.to_string(),
            Ok(src_b) => match src_b.laurent_of_graphs(&class, &only, &fp, &names, &smp) {
                Err(e) => e.to_string(),
                Ok(_) => String::new(),
            },
        };
        assert!(
            refusal.contains(feynkit_renorm::forest_keys::IDENSO_LEVI_CIVITA),
            "D = {d}: the algebra library's epsilon is not refused by name: {refusal:?}"
        );
    }
    assert!(nonzero > 0, "the trace is zero on every sample");
}

/// Only keys with `k >= 1` are local data (module documentation of
/// `forest_keys`): a record's `(r, 0)` keys (finite parts of the forest, not
/// counterterm data) are dropped by `package_keys`, the `(r, k >= 1)` keys
/// divided by `-c^L`.
#[test]
fn only_keys_with_a_pole_index_are_read() {
    let keys: BTreeMap<String, String> = [
        ("0,0", "𝜋^(-2)"),
        ("1,0", "3*𝜋^(-2)"),
        ("0,1", "𝜋^(-2)"),
        ("1,1", "2*𝜋^(-2)"),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_owned(), v.to_owned()))
    .collect();
    let out = feynkit_renorm::forest_keys::package_keys(&keys, 1, "-1").unwrap();
    assert_eq!(
        out.keys().copied().collect::<Vec<_>>(),
        vec![(0, 1), (1, 1)]
    );
    // -keys / c with c = (i / (16 pi^2)) / (-1): (16 pi^2 / i) pi^(-2) = -16 i
    assert_eq!(out[&(0, 1)], Atom::num(-16) * Atom::i());
    assert_eq!(out[&(1, 1)], Atom::num(-32) * Atom::i());
}

/// The frozen store rebuilt entry by entry writes the committed model.
#[test]
#[ignore = "over 60 s: the one-family model written"]
fn the_rebuilt_frozen_store_writes_the_committed_model() {
    // The producers' fields of this process's fits (the engine's first eight, prime offset 0), declared as a
    // binary's main declares them: the writer refuses an undeclared store.
    feynkit_renorm::certificate::set_producer_fields(
        &feynkit_renorm::certificate::engine_and_fit_window(0).unwrap(),
    );
    let model = Model::builtin("sm_one_family").unwrap();
    let frozen = store_support::frozen_store(&model);
    let mut store = OrderStore::new(model.name(), 1).unwrap();
    for e in frozen.entries() {
        store.add(e.clone()).unwrap();
    }
    let mut oracle_form = WriterOptions::couplings(&model);
    oracle_form.hatted_form = false;
    let written = write_model(&model, &store, &oracle_form).unwrap();
    let golden =
        store_support::canonical_model(&store_support::json("golden/sm_one_family_bmhv.json.gz"));
    let ours = store_support::canonical_model(
        &serde_json::from_str::<serde_json::Value>(&written.document.dumps(None, false)).unwrap(),
    );
    assert_eq!(store_support::report(&ours, &golden), "");
}

/// The slice's class sums (`gammaloop_renorm::classsum`: the keys of every
/// graph of a component tuple in `K_f T Rbar_eta G` form, summed as atoms) and
/// this route's (every record translated, then summed as values on the
/// samples) are the same object on the same records: for each class of the
/// frozen sample (four classes, 125 diagrams), the classsum's total of each
/// component tuple, translated ONCE with the legs of the tuple's first record
/// (every record of a tuple has the same external legs: asserted) and
/// evaluated on the samples, equals `RecordSource`'s data, key by key, in
/// `D = 6` and `D = 4` on two sample sets. Units: classsum's keys are `K_f T
/// Rbar_eta G` of the Minkowski amplitude, `(i/(16 pi^2))^L c_package`.
#[test]
fn the_slice_class_sums_equal_the_translated_values() {
    use feynkit_renorm::forest_keys::{ForestCouplings, ForestLegs, RecordSource, to_package};
    use feynkit_renorm::laurent_data::LaurentSource;
    use gammaloop_renorm::classsum::{ClassSum, GraphRecord};
    let (model_json, bundle) = sample_bundle();
    let model = Model::builtin("sm_one_family").unwrap();
    let ctx = context(&model);
    let names = ctx.space.names().to_vec();
    let src = RecordSource::from_bundle(&model, &model_json, bundle.clone()).unwrap();
    let couplings = ForestCouplings::from_model_json(&model_json, &model).unwrap();
    let doc: serde_json::Value = serde_json::from_str(&model_json).unwrap();
    let comps = |p: &str| -> Vec<(usize, usize)> {
        doc["extensions"]["hepkit_renorm"]["reverse_map"]["particles"][p]["components"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| {
                (
                    x[0].as_u64().unwrap() as usize,
                    x[1].as_u64().unwrap() as usize,
                )
            })
            .collect()
    };
    let field = PrimeField::standard();
    let pi = Atom::var(symbolica::atom::Symbol::PI);
    let unit = Atom::i() / (Atom::num(16) * pi.pow(Atom::num(2)));
    let mut compared = 0;
    for (dir, files) in &bundle {
        let list: serde_json::Value = serde_json::from_str(&files["graphs.json"]).unwrap();
        let fields: Vec<String> = list["fields"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_str().unwrap().to_owned())
            .collect();
        let mut sum = ClassSum::new(fields.join(" "));
        let mut legs_of: BTreeMap<Vec<String>, serde_json::Value> = BTreeMap::new();
        for (name, text) in files.iter().filter(|(n, _)| *n != "graphs.json") {
            let rec: GraphRecord = serde_json::from_str(text).unwrap();
            let raw: serde_json::Value = serde_json::from_str(text).unwrap();
            let legs = raw["legs"].clone();
            let first = legs_of.entry(rec.particles.clone()).or_insert(legs.clone());
            assert_eq!(
                *first, legs,
                "{dir}/{name}: the legs differ within a component tuple"
            );
            sum.add_record(&rec).unwrap();
        }
        for d in [6, 4] {
            let base = ctx
                .fingerprinter(&field, d, feynkit_renorm::fingerprint::ISign::Plus)
                .unwrap();
            let other = base.with_seed(23).unwrap();
            for fp in [&*base, &other] {
                let smp = fp.samples(&fields, 2, 7).unwrap();
                let point: Vec<u64> = names.iter().map(|n| fp.scalar_value(n).unwrap()).collect();
                let mine = src
                    .laurent(&fields, fp, &names, &smp)
                    .unwrap()
                    .at(&point)
                    .unwrap();
                let mut theirs: BTreeMap<(i32, i32), Vec<u64>> = BTreeMap::new();
                for (tuple, keys) in sum.components() {
                    let c: Vec<Vec<(usize, usize)>> = tuple.iter().map(|p| comps(p)).collect();
                    let reduced = smp.reduced(&c).unwrap();
                    let fl = ForestLegs::from_json(&legs_of[tuple]).unwrap();
                    for ((r, k), value) in keys {
                        if k == 0 {
                            continue;
                        }
                        // K_f T Rbar_eta G = (i/(16 pi^2))^L c_package, L = 1 here
                        let pkg = (value / &unit).expand();
                        let expr =
                            to_package(&pkg, reduced.legs(), &fl, &couplings, ("G", 3)).unwrap();
                        let v = fp.evaluate(&expr, &reduced).unwrap();
                        let e = theirs
                            .entry((r as i32, k as i32))
                            .or_insert(vec![0; smp.n()]);
                        for (a, b) in e.iter_mut().zip(v) {
                            *a = field.add(*a, b);
                        }
                    }
                }
                let keys: std::collections::BTreeSet<(i32, i32)> = theirs
                    .keys()
                    .chain(mine.tagged_channels().unwrap()[0].1.keys())
                    .copied()
                    .collect();
                for key in keys {
                    let a = mine.coefficient(key.0, key.1).unwrap();
                    let b = theirs.get(&key).cloned().unwrap_or(vec![0; smp.n()]);
                    assert_eq!(a, b, "{dir} D = {d} key {key:?}");
                    compared += 1;
                }
            }
        }
    }
    assert!(compared >= 16, "{compared}");
}

// No test here closes an order from outside: the loop's closers `order_loop::loop_order_step` and
// `loop_order_step_solving` are crate-private (no public function closes an order on fit maps without the same-call
// model admission). The door is `mu_ladder::order_l::order_step`, on a run's own records.
