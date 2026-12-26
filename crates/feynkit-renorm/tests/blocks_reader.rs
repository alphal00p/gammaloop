//! The port reads the engine's records (key form `bmhv_blocks/2`,
//! [`feynkit_renorm::forest_keys::BLOCKS_KEY_FORM`]) through the one translator
//! [`to_package`].
//!
//! Every building block against the vocabulary the port already reads (`P` with
//! a `mink(4)` / `mink(dh)` slot, `PiBar`, `PiHat`, Idenso's `epsilon` with
//! `-i`), and the units of a key with inserted couplings (`pi` gone, a `pi` left
//! refused).

use std::{collections::BTreeMap, io::Read};

use feynkit_renorm::{
    exact::PrimeField,
    fingerprint::Fingerprinter,
    forest_keys::{ForestCouplings, ForestLegs, package_keys_blocks, to_package},
    functional::standard_legs,
    spec::Model,
};
use symbolica::atom::{Atom, AtomCore};

const MINK: &str = "spenso::{spenso::representation,spenso::self_dual}::mink";
const HEDGE: &str = "gammalooprs::{spenso::index}::hedge";
const DUMMY: &str = "spenso::{spenso::dummy-index}::d";

fn parse(t: &str) -> Atom {
    Atom::parse(t, "feynkit_renorm_forest", Default::default()).unwrap()
}

fn full(h: i64) -> String {
    format!("{MINK}(gammalooprs::{{}}::dim,{HEDGE}({h},1))")
}

fn p(n: i64, space: &str, ix: &str) -> String {
    format!(
        "gammalooprs::{{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:p}}::P({n},{MINK}({space},{ix}))"
    )
}

/// The minimal model of the group run (reverse map, couplings) and the legs of
/// a `B B` class with the half-edges 0 and 1 on legs 1 and 2.
fn setup() -> (Model, String) {
    let gz: &[u8] = include_bytes!("fixtures/rigid_su2/model_order2_minimal.json.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    (Model::builtin("sm_one_family").unwrap(), text)
}

fn translate(model: &Model, mj: &str, text: &str) -> Atom {
    translate_on(model, mj, text, 2)
}

/// The translation on the class of `n` legs `B`, half-edges and momenta `0..n` on legs `1..=n`.
fn translate_on(model: &Model, mj: &str, text: &str, n: usize) -> Atom {
    let couplings = ForestCouplings::from_model_json(mj, model).unwrap();
    let class = vec!["B".to_owned(); n];
    let legs = standard_legs(model.fields(), &class).unwrap();
    let lj: Vec<serde_json::Value> = (0..n)
        .map(
            |k| serde_json::json!({"edge": k, "hedge": k, "momentum": k, "flow": "sink", "leg": k}),
        )
        .collect();
    let fl = ForestLegs::from_json(&serde_json::Value::Array(lj)).unwrap();
    to_package(&parse(text), &legs, &fl, &couplings, ("G", 3)).unwrap()
}

/// Two port expressions equal as values: their difference evaluated on samples
/// of the class `B B` in `D = 6` and `D = 8` is zero.
fn equal_on_samples(model: &Model, a: &Atom, b: &Atom) -> bool {
    equal_on(model, a, b, 2)
}

fn equal_on(model: &Model, a: &Atom, b: &Atom, n: usize) -> bool {
    let class = vec!["B"; n];
    let diff = (a - b).expand();
    if diff.is_zero() {
        return true;
    }
    for d in [6usize, 8] {
        let fp = Fingerprinter::new(model, PrimeField::standard(), d).unwrap();
        let s = fp.samples(&class, 4, 17).unwrap();
        let v = fp.evaluate(&diff, &s).unwrap();
        if v.iter().any(|x| *x != 0) {
            return false;
        }
    }
    true
}

#[test]
fn building_blocks_read_as_the_older_vocabulary() {
    let (model, mj) = setup();
    let gs = "UFO::{}::gp";
    // pbar(0, mu1) gbar(mu1, mu2)-like products against P(.., mink(4)) and PiBar
    let cases = [
        (
            format!(
                "{gs}^2*gammalooprs::{{spenso::tensor}}::pbar(0,{})*gammalooprs::{{spenso::tensor}}::pbar(1,{})",
                full(0),
                full(1)
            ),
            format!(
                "{gs}^2*{}*{}*spenso::{{spenso::tensor}}::PiBar({},{MINK}(4,{DUMMY}_0))*spenso::{{spenso::tensor}}::PiBar({},{MINK}(4,{DUMMY}_1))",
                p(0, "4", &format!("{DUMMY}_0")),
                p(1, "4", &format!("{DUMMY}_1")),
                full(0),
                full(1)
            ),
        ),
        (
            format!(
                "{gs}^2*gammalooprs::{{spenso::tensor}}::phat(0,{})*gammalooprs::{{spenso::tensor}}::phat(0,{})",
                full(0),
                full(1)
            ),
            format!(
                "{gs}^2*{}*{}*spenso::{{spenso::tensor}}::PiHat({},{MINK}(UFO::{{}}::dh,{DUMMY}_0))*spenso::{{spenso::tensor}}::PiHat({},{MINK}(UFO::{{}}::dh,{DUMMY}_1))",
                p(0, "UFO::{}::dh", &format!("{DUMMY}_0")),
                p(0, "UFO::{}::dh", &format!("{DUMMY}_1")),
                full(0),
                full(1)
            ),
        ),
        (
            format!(
                "{gs}^2*gammalooprs::{{spenso::tensor}}::gbar({},{})*spenso::{{symmetric,linear,scalar}}::dot({},{})",
                full(0),
                full(1),
                p(0, "4", "").replace(",)", ")"),
                p(0, "4", "").replace(",)", ")")
            ),
            format!(
                "{gs}^2*spenso::{{spenso::tensor}}::PiBar({},{})*{}*{}",
                full(0),
                full(1),
                p(0, "4", &format!("{DUMMY}_3")),
                p(0, "4", &format!("{DUMMY}_3"))
            ),
        ),
        (
            format!(
                "{gs}^2*gammalooprs::{{spenso::tensor}}::ghat({},{})",
                full(0),
                full(1)
            ),
            format!(
                "{gs}^2*spenso::{{spenso::tensor}}::PiHat({},{})",
                full(0),
                full(1)
            ),
        ),
    ];
    for (new, old) in &cases {
        let a = translate(&model, &mj, new);
        let b = translate(&model, &mj, old);
        assert!(equal_on_samples(&model, &a, &b), "{new}\n  vs\n{old}");
    }
    // a planted error is seen: pbar against the hatted vocabulary
    let wrong = translate(
        &model,
        &mj,
        &format!(
            "{gs}^2*{}*spenso::{{spenso::tensor}}::PiHat({},{MINK}(UFO::{{}}::dh,{DUMMY}_0))*gammalooprs::{{spenso::tensor}}::pbar(1,{})",
            p(0, "UFO::{}::dh", &format!("{DUMMY}_0")),
            full(0),
            full(1)
        ),
    );
    let right = translate(&model, &mj, &cases[0].0);
    assert!(!equal_on_samples(&model, &wrong, &right));
}

#[test]
fn levi_civita_is_the_ports_eps_and_idensos_epsilon_is_refused() {
    let (model, mj) = setup();
    // three legs B: eps(e1, e2, e3, p0) is not zero on the samples
    let slots = |head: &str| {
        format!(
            "UFO::{{}}::gp^2*{head}({MINK}(4,{HEDGE}(0,1)),{MINK}(4,{HEDGE}(1,1)),{MINK}(4,{HEDGE}(2,1)),{MINK}(4,{DUMMY}_0))*{}",
            p(0, "4", &format!("{DUMMY}_0"))
        )
    };
    let new = translate_on(
        &model,
        &mj,
        &slots("gammalooprs::{spenso::tensor}::levi_civita"),
        3,
    );
    assert!(
        !equal_on(&model, &new, &Atom::Zero, 3),
        "the tensor vanishes on the samples: no test"
    );
    // the algebra library's own tensor in a record: refused by name (no current writer emits it; the
    // engine converts it once, feynkit_model::levi_civita::idenso_factor)
    let couplings = ForestCouplings::from_model_json(&mj, &model).unwrap();
    let class = vec!["B".to_owned(); 3];
    let legs = standard_legs(model.fields(), &class).unwrap();
    let lj: Vec<serde_json::Value> = (0..3)
        .map(
            |k| serde_json::json!({"edge": k, "hedge": k, "momentum": k, "flow": "sink", "leg": k}),
        )
        .collect();
    let fl = ForestLegs::from_json(&serde_json::Value::Array(lj)).unwrap();
    let refused = to_package(
        &parse(&slots("spenso::{spenso::tensor}::epsilon")),
        &legs,
        &fl,
        &couplings,
        ("G", 3),
    )
    .unwrap_err()
    .to_string();
    assert!(
        refused.contains(feynkit_renorm::forest_keys::IDENSO_LEVI_CIVITA),
        "{refused}"
    );
}

#[test]
fn units_of_a_blocks_key_with_inserted_couplings() {
    // a one-loop graph with an inserted vertex of loop order 1, at order 2: the key holds
    // i (16 pi^2)^-1 of the inserted coupling and the loop's pi^-2
    let mut keys = BTreeMap::new();
    keys.insert("0,1".to_owned(), "3*𝑖*𝜋^(-4)*UFO::{}::gp^2".to_owned());
    let pk = package_keys_blocks(&keys, 1, 2, "-1").unwrap();
    let v = &pk[&(0, 1)];
    assert!(!v.to_canonical_string().contains("pi") && !v.to_canonical_string().contains('𝜋'));
    // -1/c (-i) (16 pi^2) with c = -i/(16 pi^2): -(16 pi^2)^2; times 3 i pi^-4 gp^2: -768 i gp^2
    let want = parse("-768*𝑖*UFO::{}::gp^2").expand();
    assert_eq!((v - &want).expand(), Atom::Zero, "{v}");
    // a key whose inserted coupling lacks its loop factor leaves pi: refused
    keys.insert("0,1".to_owned(), "3*𝜋^(-2)*UFO::{}::gp^2".to_owned());
    assert!(package_keys_blocks(&keys, 1, 2, "-1").is_err());
}

