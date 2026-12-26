//! Vertex rules and propagators of `rules.rs` against the hand-written model of
//! the report (`tests/fixtures/golden/sm_unbroken_bmhv.json`, 174 rules, SU(2)
//! components as separate particles) and against
//! hand-typed propagators (the conventions of the BRST transformations).
//!
//! The hand rules are evaluated by an evaluator of this file (UFO structures
//! `Gamma`, `ProjM`, `ProjP`, `Metric`, `P`, `bar`/`hat` marks, `T`, `f`,
//! `Identity`, contracted by brute force over explicit components), the
//! derived rules by the crate's fingerprint engine, on the same explicit
//! momenta and polarisations in `D = 6` (SU(2) components as unit vectors).

mod engine_support;

use std::collections::{BTreeMap, HashMap};

use engine_support::{json, model};
use feynkit_renorm::{
    brst::Brst,
    exact::{FieldArray, PrimeField},
    fields::Space,
    fingerprint::{Fingerprinter, Samples},
    functional::{canonical_relabel, fresh, heads, parameter},
    rules::{Eliminate, Propagator, RuleError, VertexRule, propagators, tree_rules, vertex_rule},
    spec::Model,
};
use serde_json::Value;
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    domains::rational::Rational,
    parse,
};

const D: usize = 6;

// ---------------------------------------------------------------------------------------------- the hand model

/// The component function of an explicit tensor.
type Component<'a> = Box<dyn Fn(&[usize]) -> u64 + 'a>;

/// (field of this crate, SU(2) component) of a particle of the hand-written model.
fn hand_field(name: &str) -> (String, Option<usize>) {
    let bar = name.ends_with('~');
    let base = name.trim_end_matches('~');
    let stems = [
        "Q", "L", "H", "W", "ghW", "rhoW", "zetaW", "RQ", "RL", "sigma",
    ];
    let (stem, comp) = match base.char_indices().last() {
        Some((i, c)) if c.is_ascii_digit() && stems.contains(&&base[..i]) => {
            (&base[..i], Some(c.to_digit(10).unwrap() as usize - 1))
        }
        _ => (base, None),
    };
    let field = match stem {
        "Q" | "U" | "D" | "L" | "E" => {
            if bar {
                format!("{stem}bar")
            } else {
                stem.to_owned()
            }
        }
        "H" => if bar { "Hdag" } else { "H" }.to_owned(),
        "G" | "W" | "B" => stem.to_owned(),
        _ if stem.starts_with("gh") => {
            format!("{}_{}", if bar { "agh" } else { "gh" }, &stem[2..3])
        }
        _ if stem.starts_with("rho") => format!("src_{}", &stem[3..4]),
        _ if stem.starts_with("zeta") => format!("src_gh_{}", &stem[4..5]),
        _ if stem.starts_with('R') => {
            // R_f = (Psibar_f)^*, Rbar_f = (Psi_f)^*
            if bar {
                format!("src_{}", &stem[1..])
            } else {
                format!("src_{}bar", &stem[1..])
            }
        }
        "sigma" => if bar { "src_H" } else { "src_Hdag" }.to_owned(),
        _ => panic!("hand particle {name}"),
    };
    (field, comp)
}

/// The particle name of the hand model of a field and an SU(2) component.
fn hand_name(field: &str, comp: Option<usize>) -> String {
    let c = comp.map(|c| (c + 1).to_string()).unwrap_or_default();
    let fermions = ["Q", "U", "D", "L", "E"];
    if fermions.contains(&field) || field == "H" || ["G", "W", "B"].contains(&field) {
        return format!("{field}{c}");
    }
    if let Some(f) = field.strip_suffix("bar").filter(|f| fermions.contains(f)) {
        return format!("{f}{c}~");
    }
    if field == "Hdag" {
        return format!("H{c}~");
    }
    if let Some(f) = field.strip_prefix("gh_") {
        return format!("gh{f}{c}");
    }
    if let Some(f) = field.strip_prefix("agh_") {
        return format!("gh{f}{c}~");
    }
    if let Some(f) = field.strip_prefix("src_gh_") {
        return format!("zeta{f}{c}");
    }
    if field == "src_H" {
        return format!("sigma{c}~");
    }
    if field == "src_Hdag" {
        return format!("sigma{c}");
    }
    let stem = field.strip_prefix("src_").unwrap();
    if ["G", "W", "B"].contains(&stem) {
        return format!("rho{stem}{c}");
    }
    match stem.strip_suffix("bar") {
        Some(f) => format!("R{f}{c}"),
        None => format!("R{stem}{c}~"),
    }
}

/// Positions of the hand legs in the order in which the report writes the rule.
fn report_order(m: &Model, fields: &[String]) -> Vec<usize> {
    let kinds: Vec<&str> = fields
        .iter()
        .map(|f| m.fields().field(f).unwrap().kind.as_str())
        .collect();
    match kinds.as_slice() {
        ["ghost", "antighost", "gauge"] => vec![1, 2, 0],
        ["fermion_bar", "ghost", "source"] | ["scalar_conj", "ghost", "source"] => vec![1, 0, 2],
        _ => (0..fields.len()).collect(),
    }
}

struct Hand {
    rules: Vec<Value>,
    lorentz: HashMap<String, String>,
    couplings: HashMap<String, String>,
}

fn hand() -> Hand {
    let doc = json("golden/sm_unbroken_bmhv.json");
    let rules = doc["vertex_rules"].as_array().unwrap().clone();
    let lorentz = doc["lorentz_structures"]
        .as_array()
        .unwrap()
        .iter()
        .map(|l| {
            (
                l["name"].as_str().unwrap().to_owned(),
                l["structure"].as_str().unwrap().to_owned(),
            )
        })
        .collect();
    let couplings = doc["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| {
            (
                c["name"].as_str().unwrap().to_owned(),
                c["expression"].as_str().unwrap().to_owned(),
            )
        })
        .collect();
    Hand {
        rules,
        lorentz,
        couplings,
    }
}

/// Explicit data of one configuration: per hand leg its Lorentz, spinor and colour vectors, colour
/// representation; momenta per leg.
struct Config {
    lor: Vec<Vec<u64>>,
    spin: Vec<Vec<u64>>,
    col: Vec<Option<(Vec<u64>, bool)>>, // (vector, adjoint?)
    momenta: Vec<Vec<u64>>,
}

struct Words(u64);

impl Words {
    fn next(&mut self, f: &PrimeField) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        (z ^ (z >> 31)) % f.p()
    }
    fn vector(&mut self, f: &PrimeField, n: usize) -> Vec<u64> {
        (0..n).map(|_| self.next(f)).collect()
    }
}

/// The explicit evaluator of the hand model.
struct Evaluator<'a> {
    fp: &'a Fingerprinter<'a>,
    t3: FieldArray,
    f3: FieldArray,
    colour_row_is_barred: bool,
}

#[derive(Clone)]
enum Index {
    Lorentz(String),
    Spinor(String),
    Colour(String, usize),
}

impl Index {
    fn key(&self) -> &str {
        match self {
            Index::Lorentz(k) | Index::Spinor(k) | Index::Colour(k, _) => k,
        }
    }
}

impl Evaluator<'_> {
    fn f(&self) -> &PrimeField {
        self.fp.field()
    }

    fn number(&self, view: AtomView) -> u64 {
        let f = self.f();
        let q = Rational::try_from(view).unwrap_or_else(|_| panic!("a number: {view}"));
        let (n, d) = (q.numerator(), q.denominator());
        let n = (n.to_i64().unwrap().rem_euclid(f.p() as i64)) as u64;
        f.mul(n, f.inv(d.to_i64().unwrap() as u64).unwrap())
    }

    /// A coupling of the hand model (`(r)*1i*UFO::{}::gs*...`).
    fn coupling(&self, text: &str) -> u64 {
        let f = self.f();
        let names = [
            ("gs", "g_s"),
            ("gw", "g"),
            ("gp", "gp"),
            ("yu", "y_u"),
            ("yd", "y_d"),
            ("ye", "y_e"),
            ("lam", "lambda"),
        ];
        let mut value = 1;
        for token in text.split('*') {
            let token = token.trim();
            if let Some(q) = token.strip_prefix('(').and_then(|t| t.strip_suffix(')')) {
                let (n, d) = q.split_once('/').unwrap_or((q, "1"));
                let n: i64 = n.parse().unwrap();
                let d: u64 = d.parse().unwrap();
                value = f.mul(
                    value,
                    f.mul((n.rem_euclid(f.p() as i64)) as u64, f.inv(d).unwrap()),
                );
            } else if token == "1𝑖" {
                value = f.mul(value, self.fp.representation().i());
            } else if token == "1" {
            } else {
                let name = token.trim_start_matches("UFO::{}::");
                let spec = names.iter().find(|(h, _)| *h == name).unwrap().1;
                value = f.mul(value, self.fp.scalar_value(spec).unwrap());
            }
        }
        value
    }

    /// The value of a UFO structure contracted with the configuration.
    fn structure(&self, text: &str, lorentz: bool, cfg: &Config) -> u64 {
        let f = self.f();
        let rep = self.fp.representation();
        let clean = text.replace("UFO::{}::", "").replace("bmhv::", "");
        let expr = parse!(&clean).expand();
        let terms: Vec<AtomView> = match expr.as_view() {
            AtomView::Add(a) => a.iter().collect(),
            v => vec![v],
        };
        let mut total = 0;
        for term in terms {
            let factors: Vec<AtomView> = match term {
                AtomView::Mul(m) => m.iter().collect(),
                v => vec![v],
            };
            let mut scalar = 1;
            // tensors: (component function, indices)
            let mut tensors: Vec<(Component<'_>, Vec<Index>)> = Vec::new();
            let mut marks: Vec<(bool, String)> = Vec::new();
            for fa in factors {
                let AtomView::Fun(fun) = fa else {
                    scalar = f.mul(scalar, self.number(fa));
                    continue;
                };
                let name = fun.get_symbol().get_stripped_name().to_owned();
                let args: Vec<AtomView> = fun.iter().collect();
                let ints = |a: AtomView| -> Vec<i64> {
                    match a {
                        AtomView::Fun(g) => g.iter().map(|x| i64::try_from(x).unwrap()).collect(),
                        v => vec![i64::try_from(v).unwrap()],
                    }
                };
                let label = |a: AtomView, space: &str| -> String {
                    let AtomView::Fun(g) = a else {
                        panic!("an index")
                    };
                    let n = ints(a);
                    if g.get_symbol().get_stripped_name() == "idx" {
                        format!("{space}{}", n[1])
                    } else {
                        format!("{space}d{}", n[0])
                    }
                };
                if lorentz {
                    match name.as_str() {
                        "Gamma" => {
                            let g = rep.gamma();
                            tensors.push((
                                Box::new(move |x: &[usize]| g.get(&[x[0], x[1], x[2]])),
                                vec![
                                    Index::Lorentz(label(args[0], "L")),
                                    Index::Spinor(label(args[1], "S")),
                                    Index::Spinor(label(args[2], "S")),
                                ],
                            ));
                        }
                        "ProjM" | "ProjP" => {
                            let (pl, pr) = rep.projectors();
                            let p = if name == "ProjM" { pl } else { pr };
                            tensors.push((
                                Box::new(move |x: &[usize]| p.get(&[x[0], x[1]])),
                                vec![
                                    Index::Spinor(label(args[0], "S")),
                                    Index::Spinor(label(args[1], "S")),
                                ],
                            ));
                        }
                        "Metric" => {
                            let metric = rep.metric();
                            tensors.push((
                                Box::new(
                                    move |x: &[usize]| if x[0] == x[1] { metric[x[0]] } else { 0 },
                                ),
                                vec![
                                    Index::Lorentz(label(args[0], "L")),
                                    Index::Lorentz(label(args[1], "L")),
                                ],
                            ));
                        }
                        "P" => {
                            let k = i64::try_from(args[1]).unwrap() as usize;
                            let p = cfg.momenta[k - 1].clone();
                            tensors.push((
                                Box::new(move |x: &[usize]| p[x[0]]),
                                vec![Index::Lorentz(label(args[0], "L"))],
                            ));
                        }
                        "bar" | "hat" => marks.push((name == "hat", label(args[0], "L"))),
                        other => panic!("Lorentz structure {other}"),
                    }
                } else {
                    let clab = |a: AtomView| -> Index {
                        let k = i64::try_from(a).unwrap();
                        if k < 0 {
                            Index::Colour(format!("Cd{}", -k), 8)
                        } else {
                            let adjoint = cfg.col[k as usize - 1].as_ref().unwrap().1;
                            Index::Colour(format!("C{k}"), if adjoint { 8 } else { 3 })
                        }
                    };
                    match name.as_str() {
                        "T" => {
                            // T(a, i, jb) = (T^a)_{jb i}: the row is the antiquark leg
                            let t = &self.t3;
                            let barred = self.colour_row_is_barred;
                            tensors.push((
                                Box::new(move |x: &[usize]| {
                                    if barred {
                                        t.get(&[x[0], x[2], x[1]])
                                    } else {
                                        t.get(&[x[0], x[1], x[2]])
                                    }
                                }),
                                args.iter().map(|a| clab(*a)).collect(),
                            ));
                        }
                        "f" => {
                            let fabc = &self.f3;
                            tensors.push((
                                Box::new(move |x: &[usize]| fabc.get(x)),
                                args.iter().map(|a| clab(*a)).collect(),
                            ));
                        }
                        "Identity" => {
                            tensors.push((
                                Box::new(|x: &[usize]| u64::from(x[0] == x[1])),
                                args.iter().map(|a| clab(*a)).collect(),
                            ));
                        }
                        other => panic!("colour structure {other}"),
                    }
                }
            }
            total = f.add(total, f.mul(scalar, self.contract(&tensors, &marks, cfg)));
        }
        total
    }

    /// Brute-force contraction: a leg index takes its polarisation, a dummy is summed, Lorentz pairs with the metric.
    #[allow(clippy::type_complexity)]
    fn contract(
        &self,
        tensors: &[(Box<dyn Fn(&[usize]) -> u64 + '_>, Vec<Index>)],
        marks: &[(bool, String)],
        cfg: &Config,
    ) -> u64 {
        let f = self.f();
        let rep = self.fp.representation();
        let mut labels: Vec<Index> = Vec::new();
        for (_, idx) in tensors {
            for i in idx {
                if !labels.iter().any(|l| l.key() == i.key()) {
                    labels.push(i.clone());
                }
            }
        }
        let dims: Vec<usize> = labels
            .iter()
            .map(|l| match l {
                Index::Lorentz(_) => D,
                Index::Spinor(_) => rep.spinor_dim(),
                Index::Colour(_, n) => *n,
            })
            .collect();
        let (bar, hat) = (rep.bar(), rep.hat());
        let total: usize = dims.iter().product();
        let mut sum = 0;
        let mut value = vec![0usize; labels.len()];
        for flat in 0..total {
            let mut rem = flat;
            for (v, d) in value.iter_mut().zip(&dims).rev() {
                *v = rem % d;
                rem /= d;
            }
            let mut prod = 1;
            for (l, &x) in labels.iter().zip(&value) {
                let key = l.key();
                let is_leg = !key.contains('d') || key.starts_with('C') && !key.starts_with("Cd");
                if let Index::Lorentz(_) = l {
                    prod = f.mul(prod, rep.metric()[x]);
                    for (h, k) in marks {
                        if k == key {
                            prod = f.mul(prod, if *h { hat[x] } else { bar[x] });
                        }
                    }
                }
                if is_leg {
                    let leg: usize = key
                        .trim_start_matches(|c: char| c.is_alphabetic())
                        .parse()
                        .unwrap();
                    let pol = match l {
                        Index::Lorentz(_) => cfg.lor[leg - 1][x],
                        Index::Spinor(_) => cfg.spin[leg - 1][x],
                        Index::Colour(..) => cfg.col[leg - 1].as_ref().unwrap().0[x],
                    };
                    prod = f.mul(prod, pol);
                }
                if prod == 0 {
                    break;
                }
            }
            if prod == 0 {
                continue;
            }
            for (t, idx) in tensors {
                let x: Vec<usize> = idx
                    .iter()
                    .map(|i| value[labels.iter().position(|l| l.key() == i.key()).unwrap()])
                    .collect();
                prod = f.mul(prod, t(&x));
                if prod == 0 {
                    break;
                }
            }
            sum = f.add(sum, prod);
        }
        sum
    }

    fn rule(&self, hand: &Hand, rule: &Value, cfg: &Config) -> u64 {
        let f = self.f();
        let mut total = 0;
        for (ci, col) in rule["color_structures"]
            .as_array()
            .unwrap()
            .iter()
            .enumerate()
        {
            let cval = self.structure(col.as_str().unwrap(), false, cfg);
            for (li, lname) in rule["lorentz_structures"]
                .as_array()
                .unwrap()
                .iter()
                .enumerate()
            {
                let gc = &rule["couplings"][ci][li];
                if gc.is_null() {
                    continue;
                }
                let lval = self.structure(&hand.lorentz[lname.as_str().unwrap()], true, cfg);
                let cpl = self.coupling(&hand.couplings[gc.as_str().unwrap()]);
                total = f.add(total, f.mul(cpl, f.mul(cval, lval)));
            }
        }
        total
    }
}

fn evaluator<'a>(fp: &'a Fingerprinter<'a>, colour_row_is_barred: bool) -> Evaluator<'a> {
    let su3 = feynkit_renorm::groups::SpecialUnitary::new(3);
    Evaluator {
        fp,
        t3: su3.generators(fp.field()).unwrap(),
        f3: su3.structure_constants(fp.field()).unwrap(),
        colour_row_is_barred,
    }
}

/// A random configuration for the fields (with SU(2) components) and the samples of this crate built from it.
fn configuration(
    fp: &Fingerprinter,
    m: &Model,
    fc: &[(String, Option<usize>)],
    words: &mut Words,
) -> (Config, Samples) {
    let f = fp.field();
    let n = fc.len();
    let spin_dim = fp.representation().spinor_dim();
    let mut momenta: Vec<Vec<u64>> = (0..n - 1).map(|_| words.vector(f, D)).collect();
    let last: Vec<u64> = (0..D)
        .map(|mu| f.neg(momenta.iter().fold(0, |acc, p| f.add(acc, p[mu]))))
        .collect();
    momenta.push(last);
    let mut cfg = Config {
        lor: vec![],
        spin: vec![],
        col: vec![],
        momenta: momenta.clone(),
    };
    let mut pols = Vec::new();
    for (field, comp) in fc {
        let info = m.fields().field(field).unwrap();
        let (lor, spin) = (words.vector(f, D), words.vector(f, spin_dim));
        let mut col = None;
        let mut factors: Vec<Vec<u64>> = Vec::new();
        for slot in &info.slots {
            factors.push(match &slot.space {
                Space::Lorentz => lor.clone(),
                Space::Spinor => spin.clone(),
                Space::Adjoint { factor, dim } | Space::Fundamental { factor, dim }
                    if factor == "W" =>
                {
                    let mut e = vec![0; *dim];
                    e[comp.expect("an SU(2) component")] = 1;
                    e
                }
                Space::Adjoint { dim, .. } | Space::Fundamental { dim, .. } => {
                    let v = words.vector(f, *dim);
                    col = Some((v.clone(), matches!(slot.space, Space::Adjoint { .. })));
                    v
                }
                Space::Flavour { .. } => vec![1],
            });
        }
        let mut shape = vec![1];
        shape.extend(factors.iter().map(Vec::len));
        pols.push(FieldArray::from_fn(&shape, |x| {
            x[1..]
                .iter()
                .zip(&factors)
                .fold(1, |acc, (&i, v)| f.mul(acc, v[i]))
        }));
        cfg.lor.push(lor);
        cfg.spin.push(spin);
        cfg.col.push(col);
    }
    let names: Vec<&str> = fc.iter().map(|(f, _)| f.as_str()).collect();
    let samples = fp.explicit_samples(&names, &[momenta], pols, None).unwrap();
    (cfg, samples)
}

/// `(i V of the crate, hand value)` of a hand rule on one random configuration.
#[allow(clippy::too_many_arguments)]
fn compare(
    m: &Model,
    fp: &Fingerprinter,
    ev: &Evaluator,
    hand: &Hand,
    functional: &feynkit_renorm::functional::LocalFunctional,
    rule: &Value,
    words: &mut Words,
    reorder: bool,
) -> (u64, u64) {
    let fc: Vec<(String, Option<usize>)> = rule["particles"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| hand_field(p.as_str().unwrap()))
        .collect();
    let fields: Vec<String> = fc.iter().map(|(f, _)| f.clone()).collect();
    let (cfg, samples) = configuration(fp, m, &fc, words);
    let mine: VertexRule = vertex_rule(m, functional, &fields, &[], Eliminate::None).unwrap();
    // the complete rule as a consumer gets it: `feynman_rule()` (i V), never `i` applied here
    let rule_atom = if reorder {
        mine.reordered(&report_order(m, &fields))
            .unwrap()
            .feynman_rule()
    } else {
        mine.feynman_rule()
    };
    let v = fp.evaluate(&rule_atom, &samples).unwrap()[0];
    (v, ev.rule(hand, rule, &cfg))
}

fn setup(m: &Model) -> Fingerprinter<'_> {
    Fingerprinter::new(m, PrimeField::standard(), D).unwrap()
}

#[test]
fn the_hand_written_rules_equal_the_derived_rules() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let fp = setup(&m);
    let ev = evaluator(&fp, true);
    let hand = hand();
    assert_eq!(hand.rules.len(), 174);
    let mut words = Words(7);
    let mut bad = Vec::new();
    for rule in &hand.rules {
        let name = rule["name"].as_str().unwrap();
        let functional = if name.starts_with("V_DELTA") {
            brst.breaking().unwrap()
        } else {
            brst.action().unwrap()
        };
        for _ in 0..2 {
            let (mine, theirs) = compare(&m, &fp, &ev, &hand, functional, rule, &mut words, true);
            if mine != theirs || theirs == 0 {
                bad.push(name.to_owned());
                break;
            }
        }
    }
    assert!(bad.is_empty(), "{} hand rules disagree: {bad:?}", bad.len());
    println!(
        "174 hand-written rules equal the derived rules (S_0 and the stored Delta_1) on 2 configurations each, D = {D}"
    );
}

#[test]
fn the_hand_rule_comparison_sees_the_leg_order_and_the_colour_reading() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let fp = setup(&m);
    let hand = hand();
    let mut words = Words(8);
    // with the hand leg order (ghost not moved) exactly the 7 ghost vertices and the 23 Psibar-omega-R vertices flip
    let ev = evaluator(&fp, true);
    let mut flipped = Vec::new();
    for rule in &hand.rules {
        let name = rule["name"].as_str().unwrap();
        let functional = if name.starts_with("V_DELTA") {
            brst.breaking().unwrap()
        } else {
            brst.action().unwrap()
        };
        let (mine, theirs) = compare(&m, &fp, &ev, &hand, functional, rule, &mut words, false);
        if mine != theirs {
            assert_eq!(mine, fp.field().neg(theirs), "{name}: not a sign");
            flipped.push(name.to_owned());
        }
    }
    assert_eq!(flipped.len(), 7 + 23, "{flipped:?}");
    // with the other reading of T(a, i, jb) exactly the rules with T fail
    let ev = evaluator(&fp, false);
    let mut failing = Vec::new();
    for rule in &hand.rules {
        let name = rule["name"].as_str().unwrap();
        let functional = if name.starts_with("V_DELTA") {
            brst.breaking().unwrap()
        } else {
            brst.action().unwrap()
        };
        let (mine, theirs) = compare(&m, &fp, &ev, &hand, functional, rule, &mut words, true);
        if mine != theirs {
            failing.push(name.to_owned());
        }
    }
    let with_t: Vec<String> = hand
        .rules
        .iter()
        .filter(|r| {
            r["color_structures"]
                .as_array()
                .unwrap()
                .iter()
                .any(|c| c.as_str().unwrap().contains("T("))
        })
        .map(|r| r["name"].as_str().unwrap().to_owned())
        .collect();
    assert_eq!(failing, with_t);
    assert_eq!(with_t.len(), 4 + 2 * 4 + 4);
}

/// Every SU(2) component of every derived vertex class either has a hand rule with the same value or vanishes;
/// every hand rule is reached.
#[test]
fn the_hand_written_rules_are_complete() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let fp = setup(&m);
    let ev = evaluator(&fp, true);
    let hand = hand();
    let mut by_key: BTreeMap<Vec<String>, &Value> = BTreeMap::new();
    for r in &hand.rules {
        let mut key: Vec<String> = r["particles"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| p.as_str().unwrap().to_owned())
            .collect();
        key.sort();
        assert!(by_key.insert(key, r).is_none());
    }
    let mut words = Words(11);
    let mut reached = std::collections::BTreeSet::new();
    let mut missing = Vec::new();
    for (functional, delta) in [
        (brst.action().unwrap(), false),
        (brst.breaking().unwrap(), true),
    ] {
        for class in tree_rules(&m, functional).unwrap().keys() {
            if class
                .iter()
                .any(|f| m.fields().field(f).unwrap().kind.as_str() == "auxiliary")
            {
                continue;
            }
            let ranges: Vec<Vec<Option<usize>>> = class
                .iter()
                .map(|f| {
                    let w = m
                        .fields()
                        .field(f)
                        .unwrap()
                        .slots
                        .iter()
                        .find(|s| s.factor.as_deref() == Some("W"))
                        .cloned();
                    match w.map(|s| s.space) {
                        Some(Space::Adjoint { .. }) => (0..3).map(Some).collect(),
                        Some(_) => (0..2).map(Some).collect(),
                        None => vec![None],
                    }
                })
                .collect();
            let mut combos: Vec<Vec<Option<usize>>> = vec![vec![]];
            for r in &ranges {
                combos = combos
                    .iter()
                    .flat_map(|c| {
                        r.iter().map(move |x| {
                            let mut v = c.clone();
                            v.push(*x);
                            v
                        })
                    })
                    .collect();
            }
            for comps in combos {
                let mut key: Vec<String> = class
                    .iter()
                    .zip(&comps)
                    .map(|(f, c)| hand_name(f, *c))
                    .collect();
                key.sort();
                match by_key.get(&key) {
                    Some(rule) => {
                        assert_eq!(
                            rule["name"].as_str().unwrap().starts_with("V_DELTA"),
                            delta,
                            "{key:?}"
                        );
                        reached.insert(key.clone());
                    }
                    None => {
                        // no hand rule: the component must vanish
                        let fc: Vec<(String, Option<usize>)> =
                            class.iter().cloned().zip(comps.iter().copied()).collect();
                        let (_, samples) = configuration(&fp, &m, &fc, &mut words);
                        let rule =
                            vertex_rule(&m, functional, class, &[], Eliminate::None).unwrap();
                        if fp.evaluate(&rule.value, &samples).unwrap()[0] != 0 {
                            missing.push(key);
                        }
                    }
                }
            }
        }
    }
    let _ = ev;
    assert!(
        missing.is_empty(),
        "non-zero components without a hand rule: {missing:?}"
    );
    assert_eq!(
        reached.len(),
        174,
        "hand rules not reached: {:?}",
        by_key
            .keys()
            .filter(|k| !reached.contains(*k))
            .collect::<Vec<_>>()
    );
}

#[test]
fn the_rule_sets_of_both_models() {
    for name in ["sm_one_family", "sm"] {
        let m = model(name);
        let brst = Brst::new(&m);
        let tree = tree_rules(&m, brst.action().unwrap()).unwrap();
        let delta = tree_rules(&m, brst.breaking().unwrap()).unwrap();
        println!(
            "{name}: {} tree rules (S_0, sources included), {} Delta_1 rules",
            tree.len(),
            delta.len()
        );
        assert_eq!(delta.len(), 10);
        // a vertex has three legs or a source; the two-point source vertices are there
        assert!(
            tree.keys()
                .all(|k| k.len() >= 3 || k.iter().any(|f| f.starts_with("src_")))
        );
        assert!(tree.contains_key(&vec!["G".to_owned(), "gh_G".to_owned(), "src_G".to_owned()]));
        assert!(tree.contains_key(&vec!["gh_B".to_owned(), "src_B".to_owned()]));
    }
}

// ---------------------------------------------------------------------------------------------- propagators

/// `x` with every full gamma and `sp` split into barred plus hatted, over the common denominator `den^power`,
/// with every term relabelled canonically (open labels `keep`).
fn numerator(x: &Atom, den: &Atom, power: u32, keep: &[Atom]) -> Atom {
    let h = heads();
    let split = x.replace_map(|view, _, out| {
        let AtomView::Fun(fun) = view else { return };
        let s = fun.get_symbol();
        let args: Vec<AtomView> = fun.iter().collect();
        if s == h.gamma && args.len() == 3 {
            **out = h.gammabar.call((args[0], args[1], args[2]))
                + h.gammahat.call((args[0], args[1], args[2]));
        } else if s == h.sp && args.len() == 2 {
            **out = h.spbar.call((args[0], args[1])) + h.sphat.call((args[0], args[1]));
        }
    });
    let den = numerator_den(den);
    let poly = (split * den.pow(Atom::num(power as i64)))
        .together()
        .expand();
    let terms: Vec<Atom> = match poly.as_view() {
        AtomView::Add(a) => a.iter().map(|t| t.to_owned()).collect(),
        v => vec![v.to_owned()],
    };
    terms
        .iter()
        .map(|t| canonical_relabel(t, keep).unwrap())
        .sum::<Atom>()
}

fn numerator_den(den: &Atom) -> Atom {
    let h = heads();
    den.replace_map(|view, _, out| {
        let AtomView::Fun(fun) = view else { return };
        if fun.get_symbol() == h.sp {
            let args: Vec<AtomView> = fun.iter().collect();
            **out = h.spbar.call((args[0], args[1])) + h.sphat.call((args[0], args[1]));
        }
    })
}

fn same(mine: &Propagator, expected: &Atom, den: &Atom, power: u32) -> bool {
    let keep: Vec<Atom> = mine
        .labels
        .0
        .iter()
        .chain(&mine.labels.1)
        .cloned()
        .collect();
    let a = numerator(&mine.value, den, power, &keep);
    let b = numerator(expected, den, power, &keep);
    (a - b).expand().is_zero()
}

#[test]
fn the_propagators_are_the_hand_values() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let props = propagators(&m, brst.action().unwrap()).unwrap();
    let by: BTreeMap<(String, String), &Propagator> =
        props.iter().map(|p| (p.fields.clone(), p)).collect();
    let mut expected_set: Vec<(String, String)> = ["Q", "U", "D", "L", "E"]
        .iter()
        .map(|f| (f.to_string(), format!("{f}bar")))
        .collect();
    expected_set.push(("H".into(), "Hdag".into()));
    expected_set.push(("Hdag".into(), "H".into()));
    for r in ["G", "W", "B"] {
        expected_set.push((r.into(), r.into()));
        expected_set.push((r.into(), format!("b_{r}")));
        expected_set.push((format!("b_{r}"), r.into()));
        expected_set.push((format!("gh_{r}"), format!("agh_{r}")));
    }
    let mut got: Vec<_> = by.keys().cloned().collect();
    got.sort();
    expected_set.sort();
    assert_eq!(got, expected_set);
    let h = heads();
    let i = Atom::i();
    let k = 0i64;
    let k2 = h.sp.call((k, k));
    let xi = Atom::var(parameter(&m, "xi").unwrap());
    let deltas = |a: &[Atom], b: &[Atom]| -> Atom {
        a.iter()
            .zip(b)
            .filter(|(x, _)| {
                feynkit_renorm::functional::label_kind(x.as_view())
                    != Some(feynkit_renorm::functional::LabelKind::Lorentz)
                    && feynkit_renorm::functional::label_kind(x.as_view())
                        != Some(feynkit_renorm::functional::LabelKind::Spinor)
            })
            .fold(Atom::num(1), |acc, (x, y)| acc * h.delta.call((x, y)))
    };
    for r in ["G", "W", "B"] {
        // -i (g - (1 - xi) k k / k^2) delta / k^2
        let p = by[&(r.to_owned(), r.to_owned())];
        let (mu, nu) = (&p.labels.0[0], &p.labels.1[0]);
        let d = deltas(&p.labels.0[1..], &p.labels.1[1..]);
        let reference = -&i
            * (h.g.call((mu, nu))
                - (Atom::num(1) - &xi) * h.p.call((k, mu)) * h.p.call((k, nu)) / &k2)
            / &k2
            * &d;
        assert!(same(p, &reference, &k2, 2), "<{r} {r}>: {}", p.value);
        // +i delta / k^2 for w wbar (the antighost first in V)
        let g = by[&(format!("gh_{r}"), format!("agh_{r}"))];
        assert!(
            same(g, &(&i / &k2 * deltas(&g.labels.0, &g.labels.1)), &k2, 1),
            "<gh_{r} agh_{r}>"
        );
        // <A b> = -k^mu / k^2, <b A> = +k^nu / k^2
        let ab = by[&(r.to_owned(), format!("b_{r}"))];
        let d = deltas(&ab.labels.0[1..], &ab.labels.1);
        assert!(
            same(ab, &(-h.p.call((k, &ab.labels.0[0])) / &k2 * &d), &k2, 1),
            "<{r} b_{r}>: {}",
            ab.value
        );
        let ba = by[&(format!("b_{r}"), r.to_owned())];
        let d = deltas(&ba.labels.0, &ba.labels.1[1..]);
        assert!(
            same(ba, &(h.p.call((k, &ba.labels.1[0])) / &k2 * &d), &k2, 1),
            "<b_{r} {r}>: {}",
            ba.value
        );
        // a wrong reference is seen
        assert!(!same(
            ab,
            &(h.p.call((k, &ab.labels.0[0])) / &k2 * deltas(&ab.labels.0[1..], &ab.labels.1)),
            &k2,
            1
        ));
    }
    for f in ["Q", "U", "D", "L", "E"] {
        // i kslash / k^2 (full: the Dirac field with its sterile partner)
        let p = by[&(f.to_owned(), format!("{f}bar"))];
        let (s, t) = (&p.labels.0[0], &p.labels.1[0]);
        let mu = feynkit_renorm::functional::fresh(&Space::Lorentz);
        let d = deltas(&p.labels.0[1..], &p.labels.1[1..]);
        let reference = &i * h.gamma.call((&mu, s, t)) * h.p.call((k, &mu)) / &k2 * &d;
        assert!(same(p, &reference, &k2, 1), "<{f} {f}bar>: {}", p.value);
        let barred_only = &i * h.gammabar.call((&mu, s, t)) * h.p.call((k, &mu)) / &k2 * &d;
        assert!(!same(p, &barred_only, &k2, 1));
    }
    // i delta / (k^2 - m^2) for H H^dag
    let p = by[&("H".to_owned(), "Hdag".to_owned())];
    let m2 = Atom::var(parameter(&m, "m2").unwrap());
    let den = &k2 - &m2;
    assert!(
        same(
            p,
            &(&i * h.delta.call((&p.labels.0[0], &p.labels.1[0])) / &den),
            &den,
            1
        ),
        "<H Hdag>: {}",
        p.value
    );
}

// ---------------------------------------------------------------------------------------------- singular forms

const TWO_U1: &str = r#"
name = "two_u1"
generations = 1
[gauge]
B = { group = "U(1)", coupling = "gp" }
X = { group = "U(1)", coupling = "gx" }
[fermions]
E = { chirality = "R", B = "-1", X = "1" }
[scalars]
S = { complex = true, B = "1", X = "-1" }
[parameters]
m2 = {}
[[potential]]
coupling = "m2"
bilinears = [["S", "S"]]
[gauge_fixing]
kind = "linear_covariant"
xi = "xi"
[regularisation]
scheme = "BMHV"
sterile_partners = true
fermion_kinetic = "d_dimensional"
gauge_vertex = "barred_physical"
bosonic = "d_dimensional"
"#;

fn integ(d: feynkit_renorm::functional::Density) -> feynkit_renorm::functional::LocalFunctional {
    feynkit_renorm::functional::LocalFunctional::integrate(d).unwrap()
}

/// `k^2` as the propagators write it.
fn k2() -> Atom {
    heads().spbar.call((0, 0)) + heads().sphat.call((0, 0))
}

/// The classical action of `two_u1` with the kinetic mixing `-e/2 F_B F_X` (a probe of the propagators).
fn mixed(e: &Rational) -> (Model, Result<Vec<Propagator>, RuleError>) {
    let m = Model::from_toml(TWO_U1).unwrap();
    let f = m.fields();
    let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    let fb = feynkit_renorm::action::field_strength(&m, "B", &mu, &nu, None).unwrap();
    let fx = feynkit_renorm::action::field_strength(&m, "X", &mu, &nu, None).unwrap();
    let mix = fb
        .product(f, &fx)
        .unwrap()
        .scale(f, &(-Atom::num(e.clone()) / Atom::num(2)))
        .unwrap();
    let classical = integ(
        feynkit_renorm::action::classical_action(&m)
            .unwrap()
            .density()
            + &mix,
    );
    let brst = Brst::with_classical(&m, classical).unwrap();
    let props = propagators(&m, brst.action().unwrap());
    (m, props)
}

/// Kinetic mixing `e = 1/3`: `<B B> = <X X> = -i T/(k^2 (1 - e^2)) - i xi L/k^2`, `<B X> = <X B> = i e T/(k^2 (1 - e^2))`
/// [by hand]; `e = 1` (`-1/4 (F_B + F_X)^2`): the transverse block is singular, refused by name.
#[test]
fn a_mixed_form_of_two_gauge_fields() {
    let e = Rational::new(1, 3);
    let (m, props) = mixed(&e);
    let props = props.unwrap();
    let h = heads();
    let xi = Atom::var(parameter(&m, "xi").unwrap());
    let ee = Atom::num(e.clone());
    let mut checked = 0;
    for p in &props {
        let (a, c) = (p.fields.0.as_str(), p.fields.1.as_str());
        if !matches!(a, "B" | "X") || !matches!(c, "B" | "X") {
            continue;
        }
        let (m1, m2) = (&p.labels.0[0], &p.labels.1[0]);
        let kk = h.p.call((0, m1)) * h.p.call((0, m2)) / k2();
        let t = h.g.call((m1, m2)) - &kk;
        let den = k2() * (Atom::num(1) - &ee * &ee);
        let expected = if a == c {
            -Atom::i() * &t / &den - Atom::i() * &xi * &kk / k2()
        } else {
            Atom::i() * &ee * &t / &den
        };
        assert!(
            (&p.value - &expected).together().expand().is_zero(),
            "<{a} {c}>: {}",
            p.value
        );
        assert!(!(&p.value + &expected).together().expand().is_zero());
        checked += 1;
    }
    assert_eq!(checked, 4);
    let (_, singular) = mixed(&Rational::from(1));
    let err = singular.unwrap_err();
    assert!(
        matches!(&err, RuleError::SingularForm { block, .. } if block.contains("transverse")),
        "{err}"
    );
}

/// The classical action of `two_u1` with the scalar kinetic term `metric(mu, nu) d_mu Sdag d_nu S`.
fn scalar_with_metric(metric: impl Fn(&Atom, &Atom) -> Atom) -> Result<Vec<Propagator>, RuleError> {
    let m = Model::from_toml(TWO_U1).unwrap();
    let f = m.fields();
    let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    let kin = feynkit_renorm::functional::Density::monomial(
        f,
        metric(&mu, &nu),
        vec![
            feynkit_renorm::functional::Occurrence::new("Sdag", vec![])
                .with_derivatives(vec![mu.clone()]),
            feynkit_renorm::functional::Occurrence::new("S", vec![])
                .with_derivatives(vec![nu.clone()]),
        ],
    )
    .unwrap();
    let classical = integ(
        &(feynkit_renorm::action::gauge_kinetic(&m).unwrap().density()
            + feynkit_renorm::action::fermion_terms(&m).unwrap().density())
            + &kin,
    );
    let brst = Brst::with_classical(&m, classical).unwrap();
    propagators(&m, brst.action().unwrap())
}

/// Singular forms are refused by their names: no gauge fixing; a scalar kinetic metric
/// `g - gbar - ghat` (zero in every dimension, not symbolically before `k^2 = kbar^2 + khat^2`); a kinetic term in
/// the hatted directions only (a scalar with `ghat`, a fermion with `gammahat`: invertible in `d` dimensions,
/// singular at `D = 4`); the control with the full metric gives `<S Sdag> = i/k^2`.
#[test]
fn singular_quadratic_forms_are_refused_by_name() {
    let m = model("sm_one_family");
    let classical = feynkit_renorm::action::classical_action(&m).unwrap();
    let err = propagators(&m, &classical).unwrap_err();
    assert!(matches!(err, RuleError::NoGaugeFixing(_)), "{err}");
    let h = heads();
    let control = scalar_with_metric(|a, b| h.g.call((a, b))).unwrap();
    let s = control.iter().find(|p| p.fields.0 == "S").unwrap();
    assert!(
        (&s.value - Atom::i() / k2()).together().expand().is_zero(),
        "{}",
        s.value
    );
    let zero =
        scalar_with_metric(|a, b| h.g.call((a, b)) - h.gbar.call((a, b)) - h.ghat.call((a, b)))
            .unwrap_err();
    assert!(matches!(zero, RuleError::SingularForm { .. }), "{zero}");
    let hatted = scalar_with_metric(|a, b| h.ghat.call((a, b))).unwrap_err();
    assert!(
        matches!(hatted, RuleError::SingularInFourDimensions { .. }),
        "{hatted}"
    );
    // a fermion whose kinetic term is hatted only
    let mt = Model::from_toml(TWO_U1).unwrap();
    let f = mt.fields();
    let (mu, sp, t) = (
        fresh(&Space::Lorentz),
        fresh(&Space::Spinor),
        fresh(&Space::Spinor),
    );
    let kin = feynkit_renorm::functional::Density::monomial(
        f,
        Atom::i() * h.gammahat.call((&mu, &sp, &t)),
        vec![
            feynkit_renorm::functional::Occurrence::new("Ebar", vec![sp.clone()]),
            feynkit_renorm::functional::Occurrence::new("E", vec![t.clone()])
                .with_derivatives(vec![mu.clone()]),
        ],
    )
    .unwrap();
    let classical = integ(
        feynkit_renorm::action::gauge_kinetic(&mt)
            .unwrap()
            .density()
            + &kin,
    );
    let brst = Brst::with_classical(&mt, classical).unwrap();
    let err = propagators(&mt, brst.action().unwrap()).unwrap_err();
    assert!(
        matches!(&err, RuleError::SingularInFourDimensions { block, .. } if block.contains("spinor")),
        "{err}"
    );
}

// ---------------------------------------------------------------------------------------------- complete rules by hand

/// The labels of leg `k` (1-based), slot `j`.
fn lab(legs: &[feynkit_renorm::functional::Leg], k: usize, j: usize) -> Atom {
    legs[k - 1].labels[j].clone()
}

fn pk(k: usize, mu: &Atom) -> Atom {
    heads().p.call((k as i64, mu))
}

fn cpl(m: &Model, f: &str) -> Atom {
    Atom::var(feynkit_renorm::functional::coupling(m, f).unwrap())
}

fn par(m: &Model, f: &str) -> Atom {
    Atom::var(parameter(m, f).unwrap())
}

fn permutations4() -> Vec<[usize; 4]> {
    let mut out = Vec::new();
    for a in 1..=4 {
        for b in 1..=4 {
            for c in 1..=4 {
                for d in 1..=4 {
                    let mut v = vec![a, b, c, d];
                    v.sort_unstable();
                    v.dedup();
                    if v.len() == 4 {
                        out.push([a, b, c, d]);
                    }
                }
            }
        }
    }
    out
}

/// The Feynman rule `i V` of a class, by hand from the conventions sheet (the derivations are an independent
/// derivation): all momenta incoming, `d_mu -> -i p_mu`, legs (and odd legs) in the order written, the symmetry
/// factors of identical legs included.
fn hand_rule(m: &Model, class: &[&str]) -> Atom {
    let h = heads();
    let f = m.fields();
    let legs = feynkit_renorm::functional::standard_legs(f, class).unwrap();
    let l = |k: usize, j: usize| lab(&legs, k, j);
    let i = Atom::i();
    match class.join(" ").as_str() {
        // -g f^{abc} wbar^a d^mu (A^b_mu w^c)
        "agh_G gh_G G" | "agh_W gh_W W" => {
            let g = cpl(m, class[2]);
            &i * (-&g
                * h.f.call((&l(1, 0), &l(3, 1), &l(2, 0)))
                * (-&i)
                * (pk(2, &l(3, 0)) + pk(3, &l(3, 0))))
        }
        // -g f^{abc} (d_mu A^a_nu) A^b_mu A^c_nu over the six assignments
        "G G G" | "W W W" => {
            let g = cpl(m, class[0]);
            let mut v = Atom::Zero;
            for (x, y, z) in [
                (1, 2, 3),
                (1, 3, 2),
                (2, 1, 3),
                (2, 3, 1),
                (3, 1, 2),
                (3, 2, 1),
            ] {
                v += -&g
                    * h.f.call((&l(x, 1), &l(y, 1), &l(z, 1)))
                    * (-&i)
                    * pk(x, &l(y, 0))
                    * h.g.call((&l(x, 0), &l(z, 0)));
            }
            &i * v
        }
        // -1/4 g^2 f^{abe} f^{cde} A^a_mu A^b_nu A^c_mu A^d_nu over the 24 assignments
        "G G G G" | "W W W W" => {
            let g = cpl(m, class[0]);
            let e = fresh(&f.field(class[0]).unwrap().slots[1].space);
            let mut v = Atom::Zero;
            for [a, b, c, d] in permutations4() {
                v += Atom::num(Rational::new(-1, 4))
                    * &g
                    * &g
                    * h.f.call((&l(a, 1), &l(b, 1), &e))
                    * h.f.call((&l(c, 1), &l(d, 1), &e))
                    * h.g.call((&l(a, 0), &l(c, 0)))
                    * h.g.call((&l(b, 0), &l(d, 0)));
            }
            &i * v
        }
        // -y_d Qbar_{c i} H_i P_R D_c - y_u Qbar_{c i} eps_ij Hdag_j P_R U_c + h.c. (y real)
        "Qbar H D" => {
            -&i * par(m, "y_d")
                * h.pr.call((&l(1, 0), &l(3, 0)))
                * h.delta.call((&l(1, 1), &l(3, 1)))
                * h.delta.call((&l(1, 2), &l(2, 0)))
        }
        "Qbar Hdag U" => {
            -&i * par(m, "y_u")
                * h.pr.call((&l(1, 0), &l(3, 0)))
                * h.delta.call((&l(1, 1), &l(3, 1)))
                * h.epsf.call((&l(1, 2), &l(2, 0)))
        }
        "Dbar Hdag Q" => {
            -&i * par(m, "y_d")
                * h.pl.call((&l(1, 0), &l(3, 0)))
                * h.delta.call((&l(1, 1), &l(3, 1)))
                * h.delta.call((&l(2, 0), &l(3, 2)))
        }
        "Ubar H Q" => {
            -&i * par(m, "y_u")
                * h.pl.call((&l(1, 0), &l(3, 0)))
                * h.delta.call((&l(1, 1), &l(3, 1)))
                * h.epsf.call((&l(3, 2), &l(2, 0)))
        }
        // Psibar gammabar g T P_L Psi A
        "Qbar Q G" => {
            let u = fresh(&Space::Spinor);
            &i * cpl(m, "G")
                * h.t.call((&l(3, 1), &l(1, 1), &l(2, 1)))
                * h.gammabar.call((&l(3, 0), &l(1, 0), &u))
                * h.pl.call((&u, &l(2, 0)))
                * h.delta.call((&l(1, 2), &l(2, 2)))
        }
        // (D H)^dag D H
        "Hdag H W" => {
            &i * cpl(m, "W")
                * h.t.call((&l(3, 1), &l(1, 0), &l(2, 0)))
                * (pk(2, &l(3, 0)) - pk(1, &l(3, 0)))
        }
        // the source terms
        "src_Q gh_G Q" => {
            -cpl(m, "G")
                * h.t.call((&l(2, 0), &l(1, 1), &l(3, 1)))
                * h.pl.call((&l(1, 0), &l(3, 0)))
                * h.delta.call((&l(1, 2), &l(3, 2)))
        }
        "src_Qbar gh_G Qbar" => {
            -cpl(m, "G")
                * h.t.call((&l(2, 0), &l(3, 1), &l(1, 1)))
                * h.pr.call((&l(3, 0), &l(1, 0)))
                * h.delta.call((&l(1, 2), &l(3, 2)))
        }
        "src_G G gh_G" => {
            &i * cpl(m, "G")
                * h.f.call((&l(1, 1), &l(2, 1), &l(3, 0)))
                * h.g.call((&l(1, 0), &l(2, 0)))
        }
        "src_gh_G gh_G gh_G" => -&i * cpl(m, "G") * h.f.call((&l(1, 0), &l(2, 0), &l(3, 0))),
        "src_H gh_W H" => -cpl(m, "W") * h.t.call((&l(2, 0), &l(1, 0), &l(3, 0))),
        "src_Hdag gh_W Hdag" => -cpl(m, "W") * h.t.call((&l(2, 0), &l(3, 0), &l(1, 0))),
        // the gauge fixing b d.A + xi/2 b b
        "b_G G" => &i * h.delta.call((&l(1, 0), &l(2, 1))) * (-&i) * pk(2, &l(2, 0)),
        "b_W b_W" => &i * par(m, "xi") * h.delta.call((&l(1, 0), &l(2, 0))),
        "b_B B" => &i * (-&i) * pk(2, &l(2, 0)),
        other => panic!("no hand rule for {other}"),
    }
}

const HAND_CLASSES: &[&[&str]] = &[
    &["agh_G", "gh_G", "G"],
    &["agh_W", "gh_W", "W"],
    &["G", "G", "G"],
    &["W", "W", "W"],
    &["G", "G", "G", "G"],
    &["W", "W", "W", "W"],
    &["Qbar", "H", "D"],
    &["Qbar", "Hdag", "U"],
    &["Dbar", "Hdag", "Q"],
    &["Ubar", "H", "Q"],
    &["Qbar", "Q", "G"],
    &["Hdag", "H", "W"],
    &["src_Q", "gh_G", "Q"],
    &["src_Qbar", "gh_G", "Qbar"],
    &["src_G", "G", "gh_G"],
    &["src_gh_G", "gh_G", "gh_G"],
    &["src_H", "gh_W", "H"],
    &["src_Hdag", "gh_W", "Hdag"],
    &["b_G", "G"],
    &["b_W", "b_W"],
    &["b_B", "B"],
];

/// The complete rule as a consumer gets it, `VertexRule::feynman_rule()` (the `i`, the sign, the symmetry factor), equals
/// the hand-written `i V` on 21 vertices (gauge self-couplings with their 6 and 24 assignments, ghosts, Yukawa couplings
/// and their conjugates, fermion and scalar gauge vertices, the source vertices of every kind, the gauge fixing with
/// `xi/2 b b`) by value in `D = 4, 6`; each is non-zero and differs from its negative and from `-i` times itself.
#[test]
fn the_complete_rules_equal_hand_written_rules() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let s0 = brst.action().unwrap();
    for class in HAND_CLASSES {
        let rule = vertex_rule(&m, s0, class, &[], Eliminate::None).unwrap();
        let hand = hand_rule(&m, class);
        for d in [4, 6] {
            let fp = Fingerprinter::new(&m, PrimeField::standard(), d).unwrap();
            let smp = fp.samples(class, 4, 3).unwrap();
            let p = fp.field().p();
            let got = fp.evaluate(&rule.feynman_rule(), &smp).unwrap();
            let want = fp.evaluate(&hand, &smp).unwrap();
            assert!(
                want.iter().any(|&x| x != 0),
                "{class:?} D = {d}: the hand rule vanishes"
            );
            assert_eq!(got, want, "{class:?} D = {d}");
            let negative: Vec<u64> = want.iter().map(|&x| (p - x) % p).collect();
            assert_ne!(got, negative);
            let without_i = fp.evaluate(&rule.value, &smp).unwrap();
            assert_ne!(without_i, want, "{class:?}: V itself equals the rule i V");
        }
    }
    // no direct ghost-scalar coupling in S_0 (unbroken phase, linear covariant gauge fixing)
    let classes = s0.leg_classes(m.fields()).unwrap();
    assert!(
        !classes
            .iter()
            .any(|c| c.iter().any(|x| x.starts_with("gh_"))
                && c.iter().any(|x| x == "H" || x == "Hdag")
                && !c.iter().any(|x| x.starts_with("src_")))
    );
}
