//! The index model: OUR OWN canonical form of networks.

mod index_model_support;

use std::collections::BTreeMap;

use feynkit_renorm::exact::PrimeField;
use feynkit_renorm::index_model::canon::{Declarations, Knobs, canonical, canonical_impl};
use feynkit_renorm::index_model::values::{ConcreteTables, Dense, evaluate};
use feynkit_renorm::index_model::{
    Arg, Dim, ExplicitFactor, ExplicitNetwork, ExplicitTerm, Head, IndexModel, Label, Network,
    OpenLabel, Qi,
};
use index_model_support::*;
use serde_json::{Value, json};

/// A deterministic generator (xorshift64*).
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// The blocks of the fragment and of the whole models.
fn blocks() -> Vec<(String, Value)> {
    let mut out = vec![(
        "a part of the Standard Model".to_owned(),
        block(&fixture("fragment_multiplets.json")).clone(),
    )];
    for (name, m) in models() {
        out.push((name.to_owned(), block(&m).clone()));
    }
    out
}

/// The declarations of all [`blocks`] together, and of three tensors with symmetries that no tensor of a model has:
/// the symmetrised trace of four colour matrices (`d4G`), the coefficient of an operator of four lepton doublets,
/// symmetric in each pair (`cLLLL`), and one that is antisymmetric in its last two slots only, as the transition
/// moments of Majorana neutrinos are (`muLL`).
fn decl() -> Declarations {
    let mut more = block(&generations_model()).clone();
    more["tensors"].as_array_mut().unwrap().extend([
        json!({"name": "d4G", "slots": ["G.A", "G.A", "G.A", "G.A"], "symmetric": [[0, 1, 2, 3]]}),
        json!({"name": "cLLLL", "slots": ["gen.L", "gen.L", "gen.Lbar", "gen.Lbar"], "symmetric": [[0, 1], [2, 3]]}),
        json!({"name": "muLL", "slots": ["W.A", "gen.L", "gen.L"], "antisymmetric": [[1, 2]]}),
    ]);
    let mut d = Declarations::default();
    for b in blocks().into_iter().map(|(_, b)| b).chain([more]) {
        let m = IndexModel::read(&b).unwrap();
        let x = Declarations::from_model(&m);
        d.tensors.extend(x.tensors);
        d.spaces.extend(x.spaces);
    }
    d
}

/// A grammar network as an explicit one: `leg(k[, n])` in a slot of space
/// `s` -> the open label (k, slot) where `slot` numbers the leg's distinct
/// (space, n) in order of appearance (no particle entries are needed).
fn x(text: &str) -> ExplicitNetwork {
    static DECL: std::sync::OnceLock<Declarations> = std::sync::OnceLock::new();
    let d = DECL.get_or_init(decl);
    let n = Network::parse(text).unwrap();
    let mut slots: BTreeMap<(u32, String, u32), u32> = BTreeMap::new();
    let mut count: BTreeMap<u32, u32> = BTreeMap::new();
    let mut terms = Vec::new();
    for t in &n.terms {
        let mut factors = Vec::new();
        for f in &t.factors {
            let spaces: Vec<String> = match &f.head {
                Head::Tensor(h) => d.tensors[h].0.clone(),
                Head::Delta(s) => vec![s.clone(), d.spaces[s].1.clone()],
            };
            let args = f
                .args
                .iter()
                .zip(&spaces)
                .map(|(a, s)| match *a {
                    Arg::Leg { leg, nth } => {
                        let key = (leg, s.clone(), nth.unwrap_or(1));
                        let slot = *slots.entry(key).or_insert_with(|| {
                            let c = count.entry(leg).or_insert(0);
                            *c += 1;
                            *c - 1
                        });
                        Label::Open(OpenLabel { leg, slot })
                    }
                    Arg::Sum(k) => Label::Summed(k),
                })
                .collect();
            factors.push(ExplicitFactor {
                head: f.head.clone(),
                args,
            });
        }
        terms.push(ExplicitTerm {
            coef: t.coef.clone(),
            params: t.params.clone(),
            dims: Default::default(),
            factors,
        });
    }
    ExplicitNetwork { terms }
}

fn same(d: &Declarations, a: &str, b: &str) -> bool {
    canonical(d, &x(a)).unwrap() == canonical(d, &x(b)).unwrap()
}

#[test]
fn the_design_cases() {
    let d = decl();
    assert!(
        same(&d, "fG(leg(1),leg(2),leg(3))", "-fG(leg(2),leg(1),leg(3))"),
        "fG(a,b,c) = -fG(b,a,c)"
    );
    for text in [
        "cLL(leg(1),leg(2)) - cLL(leg(2),leg(1))",
        "cLLLL(leg(1),leg(2),leg(3),leg(4)) - cLLLL(leg(1),leg(2),leg(4),leg(3))",
        "muLL(leg(1),leg(2),leg(3)) + muLL(leg(1),leg(3),leg(2))",
        "d4G(leg(1),leg(2),leg(3),leg(4)) - d4G(leg(2),leg(1),leg(4),leg(3))",
    ] {
        assert!(canonical(&d, &x(text)).unwrap().is_zero(), "{text} = 0");
        println!("{text} = 0");
    }
    // the fG fG channels of S0_G_G_G_G stay three forms (no Jacobi)
    let ch = [
        "fG(sum(1),leg(1),leg(2))*fG(sum(1),leg(3),leg(4))",
        "fG(sum(1),leg(1),leg(3))*fG(sum(1),leg(2),leg(4))",
        "fG(sum(1),leg(1),leg(4))*fG(sum(1),leg(2),leg(3))",
    ];
    let c = canonical(&d, &x(&ch.join(" + "))).unwrap();
    assert_eq!(c.terms.len(), 3, "three forms");
    // closed loops: delta[gen.L](x, x) = N_g, and 3 with a space of dimension 3
    let c = canonical(&d, &x("delta[gen.L](sum(1),sum(1))")).unwrap();
    assert_eq!(
        c.terms[0].dims.symbols,
        BTreeMap::from([("N_g".to_owned(), 1)])
    );
    assert_eq!(
        c.terms[0].coef,
        Qi::one(),
        "the dimension stays apart from the coefficient"
    );
    let c = canonical(&d, &x("delta[G.F](sum(1),sum(1))")).unwrap();
    assert_eq!(
        (c.terms[0].dims.number, c.terms[0].dims.symbols.len()),
        (3, 0)
    );
    let c = canonical(&d, &x("TG(leg(1),sum(1),sum(2))*delta[G.F](sum(2),sum(3))*delta[G.Fbar](sum(4),sum(3))*delta[G.F](sum(4),sum(5))*TG(leg(2),sum(5),sum(1))")).unwrap();
    let t = canonical(&d, &x("TG(leg(1),sum(1),sum(2))*TG(leg(2),sum(2),sum(1))")).unwrap();
    assert_eq!(c, t, "a chain of deltas contracts");
    let c = canonical(&d, &x("delta[G.F](leg(1),leg(2))")).unwrap();
    let e = canonical(&d, &x("delta[G.Fbar](leg(2),leg(1))")).unwrap();
    assert_eq!(
        c, e,
        "an open-open delta is one pairing in either orientation"
    );
    // disconnected parts and products without open slots
    assert!(same(
        &d,
        "TG(sum(1),sum(2),sum(3))*TG(sum(1),sum(3),sum(2))*fG(leg(1),leg(2),leg(3))",
        "fG(leg(1),leg(2),leg(3))*TG(sum(7),sum(9),sum(8))*TG(sum(7),sum(8),sum(9))"
    ));
    assert!(same(
        &d,
        "TG(sum(1),sum(2),sum(3))*TG(sum(1),sum(3),sum(2))",
        "TG(sum(5),sum(6),sum(4))*TG(sum(5),sum(4),sum(6))"
    ));
    assert!(
        !same(
            &d,
            "TG(sum(1),sum(2),sum(3))*TG(sum(1),sum(3),sum(2))",
            "TG(sum(1),sum(2),sum(2))*TG(sum(1),sum(3),sum(3))"
        ),
        "the trace of a product differs from the product of traces"
    );
    // more than 63 slots: a chain of 40 TG
    let n = 40;
    let chain: Vec<String> = (0..n)
        .map(|k| {
            format!(
                "TG(sum({}),sum({}),sum({}))",
                100 + k,
                k + 1,
                (k + 1) % n + 1
            )
        })
        .collect();
    let adj: Vec<String> = (0..n / 2)
        .map(|k| format!("delta[G.A](sum({}),sum({}))", 100 + 2 * k, 101 + 2 * k))
        .collect();
    let big = format!("{}*{}", chain.join("*"), adj.join("*"));
    let c = canonical(&d, &x(&big)).unwrap();
    println!(
        "a network of {} slots: {} factors in canonical form",
        3 * n + n,
        c.terms[0].factors.len()
    );
}

#[test]
fn tensor_content_and_orders_are_apart() {
    let v = accepted("free coefficients", &free_coefficients_model());
    let a = v.product_data("deltaS1_W_gh_W_gh_Wbar", 0, 0).unwrap();
    let b = v.product_data("deltaS1_W_gh_W_gh_Wbar", 2, 0).unwrap();
    println!("TW TW TW: {a:?}\nepsA epsA epsA: {b:?}");
    assert_ne!(
        a.content, b.content,
        "three generators and three structure constants differ in content"
    );
    assert_eq!(a.orders.physical, b.orders.physical, "and share GW^3");
    assert_eq!(a.orders.physical.get("GW"), Some(&3));
}

/// Random tables over GF(p) obeying ONLY the declared symmetries.
fn random_tables(
    d: &Declarations,
    field: &PrimeField,
    dims: &BTreeMap<String, usize>,
    rng: &mut Rng,
) -> ConcreteTables {
    let mut plus = BTreeMap::new();
    for (name, (slots, groups)) in &d.tensors {
        let shape: Vec<usize> = slots.iter().map(|s| dims[s]).collect();
        let total: usize = shape.iter().product();
        let raw: Vec<u64> = (0..total).map(|_| rng.next() % field.p()).collect();
        let idx = |i: &[usize]| i.iter().zip(&shape).fold(0, |acc, (x, n)| acc * n + x);
        let mut data = vec![0u64; total];
        // sum over the group of the declared subsets, with the sign of the antisymmetric ones
        let mut perms: Vec<(Vec<usize>, bool)> = vec![((0..slots.len()).collect(), false)];
        for (subset, anti) in groups {
            let mut next = Vec::new();
            for (base, sign) in &perms {
                for (p, odd) in permutations(subset.len()) {
                    let mut q = base.clone();
                    for (k, &pos) in subset.iter().enumerate() {
                        q[pos] = base[subset[p[k]]];
                    }
                    next.push((q, *sign ^ (*anti && odd)));
                }
            }
            perms = next;
        }
        let mut index = vec![0usize; shape.len()];
        for slot in data.iter_mut() {
            let mut acc = 0;
            for (p, odd) in &perms {
                let j: Vec<usize> = p.iter().map(|&k| index[k]).collect();
                let v = raw[idx(&j)];
                acc = if *odd {
                    field.sub(acc, v)
                } else {
                    field.add(acc, v)
                };
            }
            *slot = acc;
            for k in (0..shape.len()).rev() {
                index[k] += 1;
                if index[k] < shape[k] {
                    break;
                }
                index[k] = 0;
            }
        }
        plus.insert(name.clone(), Dense { shape, data });
    }
    ConcreteTables {
        field: field.clone(),
        minus: plus.clone(),
        plus,
        dims: dims.clone(),
    }
}

fn permutations(n: usize) -> Vec<(Vec<usize>, bool)> {
    fn rec(k: usize, p: &mut Vec<usize>, odd: bool, out: &mut Vec<(Vec<usize>, bool)>) {
        if k == p.len() {
            out.push((p.clone(), odd));
            return;
        }
        for i in k..p.len() {
            p.swap(k, i);
            rec(k + 1, p, odd ^ (i != k), out);
            p.swap(k, i);
        }
    }
    let mut out = Vec::new();
    rec(0, &mut (0..n).collect(), false, &mut out);
    out
}

/// The corpus: every row of all [`blocks`].
fn corpus() -> Vec<(String, ExplicitNetwork)> {
    let mut out = Vec::new();
    for (name, b) in blocks() {
        let m = IndexModel::read(&b).unwrap();
        for (rule, e) in &m.rules {
            for (k, row) in e.rows.iter().enumerate() {
                out.push((format!("{name} {rule} row {k}"), x(&row.network.to_text())));
            }
        }
    }
    out
}

fn space_dims(d: &Declarations) -> BTreeMap<String, usize> {
    d.spaces
        .iter()
        .map(|(s, (dim, _))| {
            let n = match dim {
                Dim::Int(n) => (*n as usize).min(3),
                Dim::Symbol(_) => 2,
            };
            (s.clone(), n)
        })
        .collect()
}

/// The open labels of a network with their spaces.
fn opens(d: &Declarations, n: &ExplicitNetwork) -> Vec<(OpenLabel, String)> {
    let mut out: BTreeMap<OpenLabel, String> = BTreeMap::new();
    for t in &n.terms {
        for f in &t.factors {
            let spaces: Vec<String> = match &f.head {
                Head::Tensor(name) => d.tensors[name].0.clone(),
                Head::Delta(s) => vec![s.clone(), d.spaces[s].1.clone()],
            };
            for (a, s) in f.args.iter().zip(spaces) {
                if let Label::Open(o) = a {
                    out.insert(*o, s);
                }
            }
        }
    }
    out.into_iter().collect()
}

/// A random network: random factors, slots paired on dual spaces into
/// summed labels or left open.
fn random_network(d: &Declarations, rng: &mut Rng) -> ExplicitNetwork {
    let heads: Vec<&String> = d.tensors.keys().collect();
    let mut terms = Vec::new();
    for _ in 0..1 + rng.below(3) {
        let nf = 1 + rng.below(4);
        let mut factors: Vec<ExplicitFactor> = Vec::new();
        let mut slots: Vec<(usize, usize, String)> = Vec::new();
        for f in 0..nf {
            let h = heads[rng.below(heads.len())];
            let sp = &d.tensors[h.as_str()].0;
            for (k, s) in sp.iter().enumerate() {
                slots.push((f, k, s.clone()));
            }
            factors.push(ExplicitFactor {
                head: Head::Tensor(h.clone()),
                args: vec![Label::Summed(0); sp.len()],
            });
        }
        let mut done = vec![false; slots.len()];
        let (mut next_sum, mut next_open) = (1u32, 1u32);
        for i in 0..slots.len() {
            if done[i] {
                continue;
            }
            done[i] = true;
            let dual = &d.spaces[&slots[i].2].1;
            let partner = (i + 1..slots.len())
                .filter(|&j| !done[j] && &slots[j].2 == dual)
                .collect::<Vec<_>>();
            if !partner.is_empty() && rng.below(10) < 7 {
                let j = partner[rng.below(partner.len())];
                done[j] = true;
                factors[slots[i].0].args[slots[i].1] = Label::Summed(next_sum);
                factors[slots[j].0].args[slots[j].1] = Label::Summed(next_sum);
                next_sum += 1;
            } else {
                factors[slots[i].0].args[slots[i].1] = Label::Open(OpenLabel {
                    leg: next_open,
                    slot: 0,
                });
                next_open += 1;
            }
        }
        terms.push(ExplicitTerm {
            coef: Qi::int(1 + rng.below(5) as i64),
            params: Default::default(),
            dims: Default::default(),
            factors,
        });
    }
    ExplicitNetwork { terms }
}

/// A random relabelling: summed labels renamed, factors shuffled, a random
/// declared symmetry permutation applied to each factor (with its sign),
/// deltas flipped.
fn relabel(d: &Declarations, n: &ExplicitNetwork, rng: &mut Rng) -> ExplicitNetwork {
    let mut out = n.clone();
    for t in out.terms.iter_mut() {
        let offset = 1000 + rng.below(1000) as u32;
        let stride = 1 + rng.below(3) as u32;
        for f in t.factors.iter_mut() {
            for a in f.args.iter_mut() {
                if let Label::Summed(s) = a {
                    *s = offset + stride * *s;
                }
            }
            match &f.head {
                Head::Tensor(name) => {
                    for (subset, anti) in &d.tensors[name].1 {
                        let perms = permutations(subset.len());
                        let (p, odd) = &perms[rng.below(perms.len())];
                        let old = f.args.clone();
                        for (k, &pos) in subset.iter().enumerate() {
                            f.args[pos] = old[subset[p[k]]];
                        }
                        if *anti && *odd {
                            t.coef = t.coef.neg();
                        }
                    }
                }
                Head::Delta(s) => {
                    if rng.below(2) == 1 {
                        let dual = d.spaces[s].1.clone();
                        f.head = Head::Delta(dual);
                        f.args.swap(0, 1);
                    }
                }
            }
        }
        for k in (1..t.factors.len()).rev() {
            t.factors.swap(k, rng.below(k + 1));
        }
    }
    for k in (1..out.terms.len()).rev() {
        out.terms.swap(k, rng.below(k + 1));
    }
    out
}

fn run_corpus(knobs: &Knobs, rounds: usize) -> (usize, usize, usize, usize) {
    let d = decl();
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let mut nets = corpus();
    for k in 0..200 {
        nets.push((format!("random {k}"), random_network(&d, &mut rng)));
    }
    let dims = space_dims(&d);
    let fields = [PrimeField::standard(), PrimeField::second()];
    let tables: Vec<ConcreteTables> = fields
        .iter()
        .map(|f| random_tables(&d, f, &dims, &mut rng))
        .collect();
    let (mut form_changes, mut value_errors, mut largest, mut checked) = (0, 0, 0, 0);
    for (name, n) in &nets {
        let Ok((c, ties)) = canonical_impl(&d, n, knobs) else {
            continue;
        };
        largest = largest.max(ties);
        let open = opens(&d, n);
        let size: usize = open.iter().map(|(_, s)| dims[s]).product();
        for t in tables.iter().filter(|_| size <= 3000) {
            let (Some(a), Some(b)) = (
                evaluate(t, &d, n, &open),
                evaluate(t, &d, &c.to_explicit(), &open),
            ) else {
                continue;
            };
            if a != b {
                value_errors += 1;
                if value_errors < 3 {
                    println!(
                        "value differs: {name}\n  network   {n}\n  canonical {}",
                        c.to_explicit()
                    );
                }
            }
        }
        for _ in 0..rounds {
            let r = relabel(&d, n, &mut rng);
            let (cr, _) = canonical_impl(&d, &r, knobs).unwrap();
            checked += 1;
            if cr != c {
                form_changes += 1;
                if form_changes < 3 {
                    println!(
                        "form changed by a relabelling: {name}\n  network {n}\n  relabelled {r}\n  forms {} | {}",
                        c.to_explicit(),
                        cr.to_explicit()
                    );
                }
            }
        }
    }
    (form_changes, value_errors, largest, checked)
}

#[test]
fn evaluation_and_relabelling_never_change_the_form() {
    let (changes, errors, largest, checked) = run_corpus(&Knobs::default(), 20);
    println!(
        "{} relabellings checked: {changes} changed the form; {errors} value differences; largest tie set {largest}",
        checked
    );
    assert_eq!((changes, errors), (0, 0));
}

#[test]
fn controls_of_the_canonical_form() {
    let d = decl();
    let drop = Knobs {
        drop_sign: true,
        ..Knobs::default()
    };
    let a = canonical_impl(&d, &x("fG(leg(1),leg(2),leg(3))"), &drop)
        .unwrap()
        .0;
    let b = canonical_impl(&d, &x("-fG(leg(2),leg(1),leg(3))"), &drop)
        .unwrap()
        .0;
    assert_ne!(a, b, "CONTROL: the sign dropped breaks the antisymmetry of fG");
    let (_, errors, _, _) = run_corpus(&drop, 0);
    println!("CONTROL sign dropped: {errors} value differences");
    assert!(errors > 0);
    let one = Knobs {
        one_path: true,
        ..Knobs::default()
    };
    let (changes, _, _, _) = run_corpus(&one, 10);
    println!("CONTROL tie search cut to one path: {changes} relabellings changed the form");
    assert!(changes > 0);
    let sub = Knobs {
        drop_symmetry_of: [
            "d4G".to_owned(),
            "fG".to_owned(),
            "dG".to_owned(),
            "cLLLL".to_owned(),
            "muLL".to_owned(),
        ]
        .into(),
        ..Knobs::default()
    };
    let (changes, _, _, _) = run_corpus(&sub, 10);
    println!("CONTROL symmetry subsets dropped: {changes} relabellings changed the form");
    assert!(changes > 0);
}
