//! The sign of the Levi-Civita tensor END TO END (the solve plan's M16).
//!
//! The project's convention: `epsilon^{0123} = +1`, `gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3`, hence `tr[gamma^mu
//! gamma^nu gamma^rho gamma^sigma gamma5] = -4 i epsilon^{mu nu rho sigma}`. Idenso's tensor is normalised
//! `epsilon^{0123} = -i` and the model file's (UFO) `Epsilon` has `epsilon^{0123} = -1`; each is converted to the
//! convention by the code at the places named below.
//!
//! The known trace is carried along the path a class record takes from the engine to the solve's readout:
//! `T = g^2 pi^-2 tr[pslash_0 pslash_1 pslash_2 gamma^s gamma5] (gamma_s)_{D, src_D}` (three independent external
//! momenta and the open quark line of the class `gh_G gh_B D src_D`, so that one Levi-Civita tensor survives and
//! its sign is seen) is
//! 1. written by THE engine key writer (`gammalooprs::uv::blocks::keys_in_building_blocks`: Idenso's BMHV trace,
//!    the building blocks, `blocks::convert_idenso_levi_civita`) under the run's own model file;
//! 2. planted as key `(0, 1)` into a real class record (a fixture of this repository, read with the model file of
//!    the same run) and read by THE class-record reader (`ClassRecordSource::add`, the strict admission,
//!    `class_atoms`, `to_package`);
//! 3. evaluated by THE readout's fingerprints (`Fingerprinter::evaluate`, `D = 4` and `6`, on the class's samples).
//!
//! The anchor is the same trace planted UNSIMPLIFIED: the reader translates its gamma matrices and `gamma5` into
//! the port's explicit matrices, with no Levi-Civita tensor and no conversion involved; its sign is fixed by
//! `gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3` alone. Step 0 checks the readout's representation itself against the
//! convention, component by component. A sign flip at a conversion place makes its link differ from the anchor by
//! exactly `-1`, and the test names the place (the links are checked in the order in which they depend on each
//! other, the first differing link is the one named).
//!
//! The conventions are converted by THE two functions of `feynkit_model::levi_civita`; the places this test names:
//! * [`ENGINE_IDENSO`]: the algebra library's factor, `feynkit_model::levi_civita::idenso_factor`, as the engine
//!   calls it (`gammalooprs/src/uv/blocks.rs`, `convert_idenso_levi_civita`);
//! * [`READER_LC`]: `feynkit-renorm/src/forest_keys.rs` (`levi_civita` -> the port's `eps`, no factor);
//! * [`READER_IDENSO`]: a record that holds the algebra library's own `epsilon` is REFUSED by the reader by the name
//!   `IdensoLeviCivita` (no current writer emits it; the reader's conversion of it was removed, no legacy support);
//! * [`FILE_UFO`]: the model file's sign, `feynkit_model::levi_civita::file_sign` (its value is
//!   `rules_min::lorentz::FILE_EPSILON_SIGN`); the writer and the two file readers are checked against it in
//!   `feynkit-renorm/tests/levi_civita_file.rs`.
//!
//! The test's own statement of Idenso's normalisation (`by_hand`, `-i`) is a literal on purpose: an anchor that
//! called the function it checks would not see a flip of it.

use feynkit_renorm::{
    exact::PrimeField,
    fingerprint::{Fingerprinter, Representation},
    forest_keys::class_records::ClassRecordSource,
    rules_min::lorentz::{Shape, split_structure},
    spec::Model as PortModel,
};
use gammalooprs::{
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{BmhvSchemeSettings, UVgenerationSettings, UvLorentzScheme, blocks},
};
use idenso::{
    dirac::{AGS, GammaSimplifySettings},
    epsilon::EPSILON_SYMBOL,
    representations::Bispinor,
    tensor::{AlgebraSettings, ContractSettings, SymbolicTensor},
};
use spenso::structure::representation::{Minkowski, RepName};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    function, symbol,
};

const ENGINE_IDENSO: &str = "THE algebra-library factor (epsilon^{0123} = -i) feynkit-model/src/levi_civita.rs \
    idenso_factor, as the ENGINE calls it: gammalooprs/src/uv/blocks.rs convert_idenso_levi_civita";
const READER_LC: &str =
    "the READER's levi_civita -> eps (no factor): feynkit-renorm/src/forest_keys.rs to_package";
const READER_IDENSO: &str = "the READER's refusal of the algebra library's own epsilon in a record (IdensoLeviCivita): \
    feynkit-renorm/src/forest_keys.rs to_package";
const FILE_UFO: &str = "THE model-file sign (UFO epsilon^{0123} = -1) feynkit-model/src/levi_civita.rs file_sign \
    (its value rules_min::lorentz::FILE_EPSILON_SIGN)";
const READOUT: &str =
    "the READOUT's representation (gamma5, eps): feynkit-renorm/src/fingerprint.rs";

fn fixture(name: &str) -> String {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../feynkit-renorm/tests/fixtures/multiplet")
        .join(name);
    feynkit_renorm::order_loop::read_input_text(&path, name).unwrap()
}

/// Step 0: `tr[g^mu g^nu g^rho g^sigma g5] = -4 i eps^{mu nu rho sigma}` and `eps^{0123} = +1` in the readout's
/// representation (`D = 4`, `GF(p)`, every component).
fn the_readouts_representation_follows_the_convention() {
    let rep = Representation::new(PrimeField::standard(), 4).unwrap();
    let f = rep.field().clone();
    let n = rep.spinor_dim();
    let mat = |m: &dyn Fn(usize, usize) -> u64| {
        (0..n).map(|a| (0..n).map(|b| m(a, b)).collect()).collect()
    };
    let mul = |a: &Vec<Vec<u64>>, b: &Vec<Vec<u64>>| -> Vec<Vec<u64>> {
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| (0..n).fold(0, |s, k| f.add(s, f.mul(a[i][k], b[k][j]))))
                    .collect()
            })
            .collect()
    };
    let g: Vec<Vec<Vec<u64>>> = (0..4)
        .map(|mu| mat(&|a, b| rep.gamma().get(&[mu, a, b])))
        .collect();
    let g5 = mat(&|a, b| rep.gamma5().get(&[a, b]));
    let minus_4i = f.sub(0, f.mul(4, rep.i()));
    assert_eq!(
        rep.eps().get(&[0, 1, 2, 3]),
        1,
        "{READOUT}: eps^{{0123}} is not +1"
    );
    for c in 0..256usize {
        let ix = [c / 64, (c / 16) % 4, (c / 4) % 4, c % 4];
        let m = mul(
            &mul(&mul(&mul(&g[ix[0]], &g[ix[1]]), &g[ix[2]]), &g[ix[3]]),
            &g5,
        );
        let trace = (0..n).fold(0, |s, k| f.add(s, m[k][k]));
        assert_eq!(
            trace,
            f.mul(minus_4i, rep.eps().get(&ix)),
            "{READOUT}: tr[g^{ix:?} g5] != -4 i eps^{ix:?}"
        );
    }
}

/// The model file's `Epsilon(1,2,3,4)` reads as `-eps(1,2,3,4)` (UFO: `epsilon^{0123} = -1`; [`FILE_UFO`]).
fn the_files_epsilon_is_minus_eps() {
    let split = split_structure("Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)))")
        .unwrap();
    let (mono, c) = split.iter().next().unwrap();
    assert!(
        split.len() == 1 && matches!(mono.atoms[0].shape, Shape::Eps(_)),
        "{split:?}"
    );
    assert!(
        c.re == symbolica::domains::rational::Rational::new(-1, 1)
            && c.im == symbolica::domains::rational::Rational::new(0, 1),
        "{FILE_UFO}: the file's Epsilon(1,2,3,4) reads as {c:?} eps(1,2,3,4), not -1"
    );
}

/// The trace `T` in the engine's vocabulary, unsimplified (see the module).
fn the_trace() -> Atom {
    let label = |s: &str| Atom::var(symbol!(format!("eps_anchor::{s}")));
    let mink = |s: &str| Minkowski {}.to_symbolic([Atom::num(4), label(s)]);
    let bis = |a: Atom| Bispinor {}.to_symbolic([Atom::num(4), a]);
    let leg = |hedge: i64| function!(GS.hedgeaind, Atom::num(hedge), Atom::num(1));
    let gamma = |row: Atom, col: Atom, mu: Atom| function!(AGS.gamma, bis(row), bis(col), mu);
    let i = |k: usize| label(&format!("i{k}"));
    let mut t =
        Atom::var(symbol!("UFO::g")).pow(Atom::num(2)) * Atom::var(Symbol::PI).pow(Atom::num(-2));
    for (k, mu) in ["a0", "a1", "a2"].iter().enumerate() {
        t = t
            * gamma(i(k), i(k + 1), mink(mu))
            * function!(GS.external_mom, Atom::num(k as i64), mink(mu));
    }
    t = t * gamma(i(3), i(4), mink("s")) * function!(AGS.gamma5, bis(i(4)), bis(i(0)));
    // the open line of the class's quark legs D (hedge 2) and src_D (hedge 3)
    t * gamma(leg(2), leg(3), mink("s"))
}

/// Idenso's own simplification of `T` (no code of the project): its trace as Idenso's `epsilon`.
fn idensos_form(t: &Atom) -> Atom {
    let simplified = SymbolicTensor::infer(t.clone())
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
        text.contains("::epsilon(") && !text.contains("::gamma5("),
        "Idenso's form keeps no gamma5 and holds its epsilon: {text}"
    );
    simplified
}

/// Idenso's `epsilon` as `-i levi_civita` by the test's own hand (Idenso's documented normalisation
/// `epsilon^{0123} = -i`, `idenso::epsilon::EPSILON_SYMBOL`): no code of the project.
fn by_hand(idenso: &Atom) -> Atom {
    idenso.replace_map(|view, _, out| {
        if let AtomView::Fun(f) = view
            && f.get_symbol() == *EPSILON_SYMBOL
        {
            let lc = f.iter().fold(
                FunctionBuilder::new(blocks::levi_civita_symbol()),
                |b, a| b.add_arg(a.to_owned()),
            );
            **out = -Atom::i() * lc.finish();
        }
    })
}

/// The values on the readout's samples (`D = 4`, `6`) of a class record whose only key `(0, 1)` is `value`.
fn readout(
    port: &PortModel,
    model_text: &str,
    record: &serde_json::Value,
    value: &Atom,
) -> Vec<u64> {
    let mut doc = record.clone();
    doc["keys"] = serde_json::json!([{"r": 0, "k": 1, "by_invariant": [
        {"j": 0, "dimension_factor": {}, "value": value.to_canonical_string(), "terms": 1}]}]);
    let mut src = ClassRecordSource::new(port, model_text).unwrap();
    let class = src.add(&doc.to_string()).unwrap();
    let mut out = Vec::new();
    for d in [4, 6] {
        let fp = Fingerprinter::new(port, PrimeField::standard(), d).unwrap();
        let samples = fp.samples(&class, 6, 0x0e95).unwrap();
        let (_, atoms) = src
            .class_atoms(&class, samples.legs())
            .unwrap_or_else(|e| panic!("the reader refuses the record: {e}"));
        let atom = atoms.get(&(0, 1)).cloned().unwrap_or(Atom::Zero);
        out.extend(fp.evaluate(&atom, &samples).unwrap());
    }
    out
}

/// The reader's refusal of a class record whose only key `(0, 1)` is `value` (`None`: admitted and translated).
fn refusal(
    port: &PortModel,
    model_text: &str,
    record: &serde_json::Value,
    value: &Atom,
) -> Option<String> {
    let mut doc = record.clone();
    doc["keys"] = serde_json::json!([{"r": 0, "k": 1, "by_invariant": [
        {"j": 0, "dimension_factor": {}, "value": value.to_canonical_string(), "terms": 1}]}]);
    let mut src = ClassRecordSource::new(port, model_text).unwrap();
    let class = match src.add(&doc.to_string()) {
        Ok(c) => c,
        Err(e) => return Some(e.to_string()),
    };
    let legs = feynkit_renorm::functional::standard_legs(port.fields(), &class).unwrap();
    src.class_atoms(&class, &legs).err().map(|e| e.to_string())
}

/// `1` if `a == b`, `-1` if `a == -b`, `0` otherwise (`p` the standard prime).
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

#[test]
fn the_levi_civita_sign_is_epsilon_0123_plus_one_from_the_engine_to_the_readout() {
    // step 0: the readout's own representation
    the_readouts_representation_follows_the_convention();

    the_files_epsilon_is_minus_eps();

    test_initialise().unwrap();
    let model_text = fixture("sm1f_multiplet_exact_rank.json.gz");
    let record: serde_json::Value =
        serde_json::from_str(&fixture("class_record_keyless_gh_G_gh_B_D_src_D_o1.json")).unwrap();
    let port = PortModel::builtin("sm_one_family").unwrap();
    let engine_model =
        Model::from_json(&model_text).expect("the run's model file loads in the engine");
    let settings = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
            max_split_gammas: 1000,
            ..Default::default()
        }),
        ..Default::default()
    };

    let raw = the_trace();
    let engine = blocks::keys_in_building_blocks(
        &settings,
        &engine_model,
        &std::collections::BTreeMap::from([((0, 1), raw.clone())]),
    )
    .unwrap()
    .remove(&(0, 1))
    .expect("the engine's key is not zero");
    let engine_text = engine.to_canonical_string();
    assert!(
        engine_text.contains("::levi_civita(")
            && !engine_text.contains("::gamma5(")
            && !engine_text.contains("::epsilon("),
        "the engine writes the Levi-Civita tensor as levi_civita: {engine_text}"
    );
    let idenso = idensos_form(&raw);
    let hand = by_hand(&idenso);

    let anchor = readout(&port, &model_text, &record, &raw);
    assert!(
        anchor.iter().any(|v| *v != 0),
        "the anchor vanishes on the samples: no test"
    );
    let links = [
        (
            READER_LC,
            relative_sign(&readout(&port, &model_text, &record, &hand), &anchor),
        ),
        (
            ENGINE_IDENSO,
            relative_sign(&readout(&port, &model_text, &record, &engine), &anchor),
        ),
    ];
    println!("anchor (unsimplified trace, D = 4 and 6): {anchor:?}");
    println!("engine key: {engine_text}");
    for (place, sign) in &links {
        println!("relative sign {sign:+} through {place}");
    }
    // the first link that differs names its place (READER_LC is read by the engine's link as well)
    if let Some((place, sign)) = links.iter().find(|(_, s)| *s != 1) {
        panic!(
            "the Levi-Civita sign is WRONG at {place}: the value is {} the convention's (relative sign {sign})",
            if *sign == -1 {
                "minus"
            } else {
                "not proportional to"
            }
        );
    }
    // the algebra library's own form in a record is refused by name (no legacy support)
    let refused = refusal(&port, &model_text, &record, &idenso);
    println!("the record in the algebra library's form: {refused:?}");
    assert!(
        refused
            .as_deref()
            .is_some_and(|e| e.contains(feynkit_renorm::forest_keys::IDENSO_LEVI_CIVITA)),
        "{READER_IDENSO}: not refused by name: {refused:?}"
    );
}
