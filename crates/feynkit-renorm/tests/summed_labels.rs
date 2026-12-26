//! The one canonical form of summed labels (`feynkit_renorm::summed_labels`):
//! invariance under renamings on real keys, adversarial symmetric terms,
//! refusals by name, the reducer's merge, the reader of older records; the
//! ignored tests decide two whole forest runs record by record and compare
//! the exact decisions with and without the form.

use std::collections::BTreeMap;

use feynkit_renorm::summed_labels::{
    KEY_FORM, MAX_TIE_ORDERS, SummedLabelError, Vocabulary, canonical, canonical_term,
    canonical_text, equal, keys_equal, merge_terms, parse,
};
use spenso::structure::abstract_index::{AbstractIndex, DUMMY_INDEX_TAG};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};

// ------------------------------------------------------------------ helpers

/// A small deterministic generator (xorshift64*).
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
    fn shuffle<T>(&mut self, v: &mut [T]) {
        for i in (1..v.len()).rev() {
            let j = self.below(i + 1);
            v.swap(i, j);
        }
    }
}

fn d(n: usize) -> Atom {
    Atom::from(AbstractIndex::Dummy(n))
}

fn is_tagged(v: AtomView) -> bool {
    matches!(v, AtomView::Var(x) if x.get_symbol().has_tag(DUMMY_INDEX_TAG))
}

fn rebuild(view: AtomView, map: &dyn Fn(AtomView) -> Option<Atom>) -> Atom {
    if let Some(a) = map(view) {
        return a;
    }
    match view {
        AtomView::Fun(f) => {
            let mut b = FunctionBuilder::new(f.get_symbol());
            for x in f.iter() {
                b = b.add_arg(rebuild(x, map));
            }
            b.finish()
        }
        AtomView::Mul(m) => {
            let mut out = Atom::num(1);
            for x in m.iter() {
                out *= rebuild(x, map);
            }
            out
        }
        AtomView::Add(a) => {
            let mut out = Atom::Zero;
            for x in a.iter() {
                out += rebuild(x, map);
            }
            out
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            rebuild(b, map).pow(rebuild(e, map))
        }
        other => other.to_owned(),
    }
}

fn tagged_in(view: AtomView) -> Vec<Atom> {
    let mut out: Vec<Atom> = Vec::new();
    view.visitor(&mut |v| {
        if is_tagged(v) && !out.iter().any(|x| x.as_view() == v) {
            out.push(v.to_owned());
        }
        true
    });
    out
}

/// `expr` with the summed labels of every term renamed by an independent
/// random permutation onto fresh labels (labels shared between terms renamed
/// independently: they are bound per term).
fn rename_randomly(expr: &Atom, rng: &mut Rng) -> Atom {
    let e = expr.expand();
    let terms: Vec<AtomView> = match e.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        v => vec![v],
    };
    let mut out = Atom::Zero;
    for t in terms {
        let labels = tagged_in(t);
        let mut targets: Vec<usize> = (0..labels.len())
            .map(|k| 1000 + 7 * k + rng.below(5))
            .collect();
        rng.shuffle(&mut targets);
        let map = |v: AtomView| {
            labels
                .iter()
                .position(|l| l.as_view() == v)
                .map(|i| d(targets[i]))
        };
        out += rebuild(t, &map);
    }
    out
}

fn forest(text: &str) -> Atom {
    parse(text).unwrap()
}

fn canon(a: &Atom) -> Atom {
    canonical(a, Vocabulary::Forest).unwrap()
}

fn fx(name: &str, args: &[Atom]) -> Atom {
    let mut b = FunctionBuilder::new(symbolica::symbol!(format!("test_summed::{name}")));
    for a in args {
        b = b.add_arg(a);
    }
    b.finish()
}

fn records_sample() -> serde_json::Value {
    use std::io::Read;
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/forest_records/records_sample.json.gz");
    let raw = std::fs::read(&path).unwrap();
    let mut s = String::new();
    flate2::read::GzDecoder::new(&raw[..])
        .read_to_string(&mut s)
        .unwrap();
    serde_json::from_str(&s).unwrap()
}

/// Every key text of the frozen one-loop records (`(file, key, text)`).
fn sample_keys() -> Vec<(String, String, String)> {
    let doc = records_sample();
    let mut out = Vec::new();
    for (class, files) in doc["classes"].as_object().unwrap() {
        for (file, text) in files.as_object().unwrap() {
            if file == "graphs.json" {
                continue;
            }
            let rec: serde_json::Value = serde_json::from_str(text.as_str().unwrap()).unwrap();
            for (k, v) in rec["keys"].as_object().into_iter().flatten() {
                out.push((
                    format!("{class}/{file}"),
                    k.clone(),
                    v.as_str().unwrap().to_owned(),
                ));
            }
        }
    }
    out
}

// ------------------------------------------------------------------ the form

#[test]
fn a_renaming_of_summed_labels_never_changes_the_canonical_text_of_a_real_key() {
    let keys = sample_keys();
    assert!(keys.len() >= 100, "{} keys", keys.len());
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let (mut with_labels, mut renamed_differently) = (0usize, 0usize);
    for (file, key, text) in &keys {
        let a = forest(text);
        let c = canonical_text(text).unwrap();
        // idempotent, and equal as a value-preserving renaming of the input
        assert_eq!(
            canonical_text(&c).unwrap(),
            c,
            "{file} {key}: not idempotent"
        );
        if tagged_in(a.as_view()).is_empty() {
            continue;
        }
        with_labels += 1;
        for _ in 0..10 {
            let b = rename_randomly(&a, &mut rng);
            // through text, as another process would write it
            let bt = b.to_canonical_string();
            renamed_differently += usize::from(bt != a.to_canonical_string());
            assert_eq!(
                canonical_text(&bt).unwrap(),
                c,
                "{file} {key}: the form changed"
            );
            assert!(keys_equal(&bt, text).unwrap());
        }
    }
    assert!(with_labels >= 40, "{with_labels} keys with summed labels");
    assert!(renamed_differently >= 300, "{renamed_differently}");
    eprintln!(
        "PROPERTY one loop: {} keys, {with_labels} with summed labels, {renamed_differently} renamed texts that differ from the input: canonical text unchanged",
        keys.len()
    );
}

#[test]
fn the_driver_examples_differ_only_by_per_term_labels_and_get_one_text() {
    // the pattern of the driver's three examples: labels chosen per term
    let (p0, h0, h1) = (
        |l: &Atom| fx("P", &[Atom::num(0), l.clone()]),
        |l: &Atom| fx("PiBar", &[fx("hedge", &[Atom::num(0)]), l.clone()]),
        |l: &Atom| fx("PiBar", &[fx("hedge", &[Atom::num(1)]), l.clone()]),
    );
    let t1 = |a: &Atom, b: &Atom| p0(a) * p0(b) * h0(a) * h1(b);
    let t3 = |a: &Atom, c: &Atom| p0(c) * p0(c) * h0(a) * h1(a);
    let driver = t1(&d(0), &d(1)) + t3(&d(1), &d(2));
    let other = t1(&d(1), &d(0)) + t3(&d(1), &d(2));
    // no single renaming of the whole key maps one onto the other ...
    assert_ne!(driver, other);
    let swap = |a: &Atom| {
        rebuild(a.as_view(), &|v| {
            if v == d(0).as_view() {
                Some(d(1))
            } else if v == d(1).as_view() {
                Some(d(0))
            } else {
                None
            }
        })
    };
    assert_ne!(swap(&driver), other);
    // ... but the canonical forms are one
    assert_eq!(canon(&driver), canon(&other));
    assert!(equal(&driver, &other).unwrap());
    // the B B B B pattern
    let h = |k: i64, l: &Atom| fx("PiBar", &[fx("hedge", &[Atom::num(k)]), l.clone()]);
    let a = h(0, &d(1)) * h(1, &d(0)) * h(2, &d(0)) * h(3, &d(1));
    let b = h(0, &d(0)) * h(1, &d(1)) * h(2, &d(1)) * h(3, &d(0));
    assert_eq!(canon(&a), canon(&b));
    // and a different contraction stays different
    let c = h(0, &d(0)) * h(1, &d(0)) * h(2, &d(1)) * h(3, &d(1));
    assert_ne!(canon(&a), canon(&c));
}

#[test]
fn terms_equal_up_to_renaming_merge_and_cancel() {
    let x = |l: &Atom| fx("x", std::slice::from_ref(l));
    let y = |l: &Atom| fx("y", std::slice::from_ref(l));
    let t = |l: &Atom| x(l) * y(l);
    let sum = t(&d(0)) + t(&d(1)) * Atom::num(2) + t(&d(5));
    let c = canon(&sum);
    assert_eq!(c, Atom::num(4) * t(&d(0)));
    assert!(canon(&(t(&d(3)) - t(&d(4)))).is_zero());
    // a power of a function counts its labels with multiplicity
    let p = |l: &Atom| fx("P", &[Atom::num(0), l.clone()]);
    assert_eq!(
        canon(&(p(&d(7)).pow(Atom::num(2)))),
        p(&d(0)).pow(Atom::num(2))
    );
}

// ------------------------------------------------------------------ adversarial symmetric terms

fn g(a: &Atom, b: &Atom) -> Atom {
    fx("g", &[a.clone(), b.clone()])
}

/// A cycle of `g` through the labels in order.
fn ring(labels: &[usize]) -> Atom {
    let mut out = Atom::num(1);
    for k in 0..labels.len() {
        out *= g(&d(labels[k]), &d(labels[(k + 1) % labels.len()]));
    }
    out
}

#[test]
fn symmetric_contractions_are_searched_completely() {
    let mut rng = Rng(42);
    // a hexagon against two triangles: every label has the same local context, so
    // the signatures cannot split them; the complete search must
    let hexagon = ring(&[0, 1, 2, 3, 4, 5]);
    let triangles = ring(&[0, 1, 2]) * ring(&[3, 4, 5]);
    let (ch, ct) = (canon(&hexagon), canon(&triangles));
    assert_ne!(ch, ct, "a hexagon is not two triangles");
    for _ in 0..20 {
        let mut p: Vec<usize> = (10..16).collect();
        rng.shuffle(&mut p);
        assert_eq!(canon(&ring(&p)), ch);
        let mut q: Vec<usize> = (20..26).collect();
        rng.shuffle(&mut q);
        assert_eq!(canon(&(ring(&q[..3]) * ring(&q[3..]))), ct);
    }
    // orientation: a directed ring and its reverse are equal up to renaming
    assert_eq!(canon(&ring(&[0, 1, 2, 3])), canon(&ring(&[3, 2, 1, 0])));
    // a structure-constant-like square f(a,b,c) f(a,b,c) (all labels tied)
    let f3 = |a: usize, b: usize, c: usize| fx("f", &[d(a), d(b), d(c)]);
    let sq = f3(0, 1, 2) * f3(0, 1, 2);
    let tw = f3(0, 1, 2) * f3(1, 0, 2);
    assert_eq!(canon(&sq), canon(&(f3(7, 4, 9) * f3(7, 4, 9))));
    assert_eq!(canon(&tw), canon(&(f3(4, 7, 9) * f3(7, 4, 9))));
    // f(a,b,c) f(b,a,c) is NOT a renaming of f(a,b,c)^2 (only of itself)
    assert_ne!(canon(&sq), canon(&tw));
    // eps-like, four tied labels in two factors
    let e = |a: usize, b: usize, c: usize, x: usize| fx("e", &[d(a), d(b), d(c), d(x)]);
    let ee = e(0, 1, 2, 3) * e(0, 1, 2, 3);
    let ef = e(0, 1, 2, 3) * e(1, 0, 2, 3);
    let eg = e(0, 1, 2, 3) * e(1, 2, 3, 0);
    assert_ne!(canon(&ee), canon(&ef));
    assert_ne!(canon(&ef), canon(&eg));
    for _ in 0..10 {
        let mut p: Vec<usize> = (30..34).collect();
        rng.shuffle(&mut p);
        assert_eq!(
            canon(&(e(p[0], p[1], p[2], p[3]) * e(p[1], p[0], p[2], p[3]))),
            canon(&ef)
        );
        assert_eq!(
            canon(&(e(p[0], p[1], p[2], p[3]) * e(p[1], p[2], p[3], p[0]))),
            canon(&eg)
        );
    }
}

#[test]
fn the_form_is_the_least_text_and_positions_tell_labels_apart() {
    // a ring of four: every label tied, so every order is a candidate and the form is
    // the least text over all 24 renamings onto d_0..d_3
    let r = ring(&[10, 11, 12, 13]);
    let c = canon(&r).to_canonical_string();
    let mut least: Option<String> = None;
    let mut perm = vec![0usize, 1, 2, 3];
    let mut all = Vec::new();
    fn heap(k: usize, p: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if k == 1 {
            out.push(p.clone());
            return;
        }
        for i in 0..k {
            heap(k - 1, p, out);
            if k.is_multiple_of(2) {
                p.swap(i, k - 1);
            } else {
                p.swap(0, k - 1);
            }
        }
    }
    heap(4, &mut perm, &mut all);
    assert_eq!(all.len(), 24);
    for p in &all {
        let t = rebuild(r.as_view(), &|v| {
            (10..14)
                .find(|k| d(*k).as_view() == v)
                .map(|k| d(p[k - 10]))
        })
        .to_canonical_string();
        if least.as_ref().is_none_or(|l| t < *l) {
            least = Some(t);
        }
    }
    assert_eq!(Some(c), least);
    // nine labels in one factor (and its partner), told apart only by their positions:
    // one candidate, no refusal
    let labels: Vec<Atom> = (0..9).map(|k| d(20 + k)).collect();
    let t = fx("F", &labels) * fx("G", &labels);
    let c = canon(&t);
    // the classes in the order of their signatures (here the last position first)
    let rev: Vec<Atom> = (0..9).rev().map(d).collect();
    assert_eq!(c, fx("F", &rev) * fx("G", &rev));
    let mut rng = Rng(5);
    let mut p: Vec<usize> = (40..49).collect();
    rng.shuffle(&mut p);
    let shuffled: Vec<Atom> = p.iter().map(|k| d(*k)).collect();
    assert_eq!(canon(&(fx("F", &shuffled) * fx("G", &shuffled))), c);
}

#[test]
fn a_symmetry_symbolica_knows_carries_its_sign_and_one_it_does_not_is_not_used() {
    // Symbolica's symmetric `dot` (as in the keys) is normalised by Symbolica itself
    let dot = symbolica::symbol!("test_summed::dot"; Symmetric);
    let asym = symbolica::symbol!("test_summed::asym"; Antisymmetric);
    let p = |l: usize| fx("p", &[d(l)]);
    let q = |l: usize| fx("q", &[d(l)]);
    let s1 = FunctionBuilder::new(dot)
        .add_arg(p(0))
        .add_arg(q(1))
        .finish()
        * fx("w", &[d(0), d(1)]);
    let s2 = FunctionBuilder::new(dot)
        .add_arg(q(5))
        .add_arg(p(4))
        .finish()
        * fx("w", &[d(4), d(5)]);
    assert_eq!(canon(&s1), canon(&s2));
    // antisymmetric: A(d1, d0) = -A(d0, d1) by Symbolica; the form keeps the sign
    let a = |x: usize, y: usize| {
        FunctionBuilder::new(asym)
            .add_arg(d(x))
            .add_arg(d(y))
            .finish()
    };
    let t1 = a(0, 1) * fx("u", &[d(0)]) * fx("v", &[d(1)]);
    let t2 = a(3, 2) * fx("u", &[d(2)]) * fx("v", &[d(3)]);
    assert_eq!(canon(&t2), -canon(&t1));
    assert!(canon(&(t1.clone() + t2.clone())).is_zero());
    // a plain symmetric metric is NOT used: g(a,b) u(a) v(b) and g(b,a) u(a) v(b)
    // are equal values but not renamings of each other
    let m1 = g(&d(0), &d(1)) * fx("u", &[d(0)]) * fx("v", &[d(1)]);
    let m2 = g(&d(1), &d(0)) * fx("u", &[d(0)]) * fx("v", &[d(1)]);
    assert_ne!(canon(&m1), canon(&m2));
}

#[test]
fn the_text_of_an_antisymmetric_term_does_not_depend_on_the_order_symbols_were_made() {
    // the labels made in reverse order in this process: Symbolica orders the
    // arguments of a symmetric or antisymmetric symbol by its own symbol order
    for k in (0..6).rev() {
        let _ = d(k + 40);
    }
    let asym = symbolica::symbol!("test_summed::asym"; Antisymmetric);
    let a = |x: usize, y: usize| {
        FunctionBuilder::new(asym)
            .add_arg(d(x))
            .add_arg(d(y))
            .finish()
    };
    let t = a(45, 44) * fx("u", &[d(44)]) * fx("v", &[d(45)])
        + a(40, 41) * fx("u", &[d(41)]) * fx("v", &[d(40)]);
    let c = canon(&t).to_canonical_string();
    println!("ANTISYMMETRIC reverse {c}");
    assert_eq!(canonical_text(&c).unwrap(), c);
    assert_eq!(c, ANTISYMMETRIC_TEXT);
}

/// The canonical text of `-2 asym(a, b) u(a) v(b)`, whatever the order in which
/// a process made its symbols.
const ANTISYMMETRIC_TEXT: &str = "-2*test_summed::{antisymmetric}::asym(spenso::{spenso::dummy-index}::d_0,spenso::{spenso::dummy-index}::d_1)*test_summed::{}::u(spenso::{spenso::dummy-index}::d_0)*test_summed::{}::v(spenso::{spenso::dummy-index}::d_1)";

#[test]
fn the_text_of_an_antisymmetric_term_made_in_the_natural_order() {
    let asym = symbolica::symbol!("test_summed::asym"; Antisymmetric);
    let a = |x: usize, y: usize| {
        FunctionBuilder::new(asym)
            .add_arg(d(x))
            .add_arg(d(y))
            .finish()
    };
    let t = Atom::num(-2) * a(0, 1) * fx("u", &[d(0)]) * fx("v", &[d(1)]);
    let c = canon(&t).to_canonical_string();
    println!("ANTISYMMETRIC natural {c}");
    assert_eq!(c, ANTISYMMETRIC_TEXT);
}

#[test]
fn a_term_equal_to_its_own_negative_under_a_renaming_is_zero() {
    // asym(a, b) sym(a, b): the renaming a <-> b gives minus the term
    let asym = symbolica::symbol!("test_summed::asym"; Antisymmetric);
    let sym = symbolica::symbol!("test_summed::sym"; Symmetric);
    let f = |s, x: usize, y: usize| FunctionBuilder::new(s).add_arg(d(x)).add_arg(d(y)).finish();
    let t = f(asym, 0, 1) * f(sym, 0, 1) * fx("w", &[]);
    assert!(canon(&t).is_zero());
    // a product of two equal plain factors is such a partner too; two different ones are not
    let u = f(asym, 0, 1) * fx("u", &[d(0)]) * fx("u", &[d(1)]) * Atom::num(3);
    assert!(canon(&u).is_zero());
    let v = f(asym, 0, 1) * fx("u", &[d(0)]) * fx("v", &[d(1)]);
    assert!(!canon(&v).is_zero());
}

#[test]
fn the_group_step_factors_are_renamed_factor_by_factor() {
    use feynkit_renorm::{fields::Space, functional::label, summed_labels::canonical_factors};
    let adj = |n: u64| {
        label(
            &Space::Adjoint {
                factor: "SU3".into(),
                dim: 8,
            },
            n,
        )
    };
    let f3 = |a: u64, b: u64, c: u64| fx("f", &[adj(a), adj(b), adj(c)]);
    let x = vec![f3(5, 6, 1), f3(5, 6, 2)];
    let y = vec![f3(17, 3, 2), f3(17, 3, 1)];
    let (cx, cy) = (
        canonical_factors(&x).unwrap(),
        canonical_factors(&y).unwrap(),
    );
    // the factors stay factors (two of them), with the open labels 1 and 2 kept
    assert_eq!(cx.len(), 2);
    let text = |v: &[Atom]| {
        let mut t: Vec<String> = v.iter().map(AtomCore::to_canonical_string).collect();
        t.sort();
        t
    };
    assert_eq!(text(&cx), text(&cy));
    assert!(
        text(&cx)
            .iter()
            .all(|t| t.contains("9000000000") && t.contains("9000000001"))
    );
    // a different contraction stays different
    let z = vec![f3(5, 6, 1), f3(6, 5, 2)];
    assert_ne!(text(&canonical_factors(&z).unwrap()), text(&cx));
}

// ------------------------------------------------------------------ refusals by name

#[test]
fn the_form_refuses_by_name() {
    // a label marked summed that occurs once
    let one = fx("x", &[d(0)]) * fx("y", &[d(1)]) * fx("z", &[d(1)]);
    match canonical(&one, Vocabulary::Forest) {
        Err(SummedLabelError::Unpaired { label }) => assert!(label.contains("d_0"), "{label}"),
        other => panic!("{other:?}"),
    }
    // a label under a symbolic power
    let n = Atom::var(symbolica::symbol!("test_summed::n"));
    let pw = fx("x", &[d(0)]).pow(n) * fx("y", &[d(0)]);
    assert!(matches!(
        canonical(&pw, Vocabulary::Forest),
        Err(SummedLabelError::UnderPower { .. })
    ));
    // nine fully tied labels: 9! orders, above the bound
    let mut nine = Atom::num(1);
    for k in 0..9 {
        nine *= fx("t", &[d(k), d(k)]);
    }
    match canonical(&nine, Vocabulary::Forest) {
        Err(SummedLabelError::TooManyTies {
            labels,
            orders,
            bound,
        }) => {
            assert_eq!((labels, orders, bound), (9, 362_880, MAX_TIE_ORDERS));
        }
        other => panic!("{other:?}"),
    }
    // eight are searched (8! = the bound)
    let mut eight = Atom::num(1);
    for k in 0..8 {
        eight *= fx("t", &[d(k), d(k)]);
    }
    assert!(canonical(&eight, Vocabulary::Forest).is_ok());
    // the reducer keeps a refused term unmerged instead
    let kept = merge_terms(&(nine.clone() * Atom::num(2)));
    assert_eq!(kept, nine * Atom::num(2));
    // a text that does not parse
    assert!(matches!(
        canonical_text("f(("),
        Err(SummedLabelError::Parse(_))
    ));
}

// ------------------------------------------------------------------ the port's vocabulary

#[test]
fn port_labels_summed_twice_are_renamed_and_open_ones_are_kept() {
    use feynkit_renorm::{fields::Space, functional::label};
    let lor = |n: u64| label(&Space::Lorentz, n);
    let p = |k: i64, l: &Atom| fx("p", &[Atom::num(k), l.clone()]);
    let t1 = g(&lor(5), &lor(7)) * p(1, &lor(5)) * p(2, &lor(7)) * fx("open", &[lor(1)]);
    let t2 = g(&lor(70), &lor(30)) * p(1, &lor(70)) * p(2, &lor(30)) * fx("open", &[lor(1)]);
    let (c1, c2) = (
        canonical_term(t1.as_view(), Vocabulary::Port).unwrap(),
        canonical_term(t2.as_view(), Vocabulary::Port).unwrap(),
    );
    assert_eq!(c1, c2);
    assert!(c1.to_canonical_string().contains("9000000000"));
    // the open label is untouched
    assert!(
        c1.as_view()
            .to_owned()
            .to_canonical_string()
            .contains(&lor(1).to_canonical_string())
    );
    // an open label at the canonical numbers is skipped, never captured
    let taken = label(&Space::Lorentz, 9_000_000_000);
    let t3 = g(&lor(5), &lor(5)) * fx("open", std::slice::from_ref(&taken));
    let c3 = canonical_term(t3.as_view(), Vocabulary::Port).unwrap();
    assert_eq!(
        c3,
        g(
            &label(&Space::Lorentz, 9_000_000_001),
            &label(&Space::Lorentz, 9_000_000_001)
        ) * fx("open", &[taken])
    );
    // the reducer's merge
    let merged = merge_terms(&(t1.clone() + t2.clone()));
    assert_eq!(merged, Atom::num(2) * c1);
}

// ------------------------------------------------------------------ the reader and the writer

#[test]
fn records_of_both_versions_read_to_the_same_values_and_a_false_version_2_is_refused() {
    use feynkit_renorm::forest_keys::{package_keys, package_keys_of};
    let keys = sample_keys();
    let mut by_file: BTreeMap<String, BTreeMap<String, String>> = BTreeMap::new();
    for (file, k, t) in &keys {
        by_file
            .entry(file.clone())
            .or_default()
            .insert(k.clone(), t.clone());
    }
    let (mut checked, mut refused) = (0usize, 0usize);
    for (file, ks) in by_file.iter().take(40) {
        // version 1, read (canonicalised)
        let v1 = package_keys(ks, 1, "-1").unwrap();
        // the writer's version 2: canonical texts
        let v2_texts: BTreeMap<String, String> = ks
            .iter()
            .map(|(k, t)| (k.clone(), canonical_text(t).unwrap()))
            .collect();
        let v2 = package_keys_of(&v2_texts, 1, "-1", true).unwrap();
        assert_eq!(v1, v2, "{file}");
        // a version-2 record whose key is renamed (not the form) is refused by name
        let mut rng = Rng(7);
        let bad: BTreeMap<String, String> = ks
            .iter()
            .map(|(k, t)| {
                (
                    k.clone(),
                    rename_randomly(&forest(t), &mut rng).to_canonical_string(),
                )
            })
            .collect();
        if bad != v2_texts {
            let e = package_keys_of(&bad, 1, "-1", true).unwrap_err();
            assert!(e.to_string().contains("not in it"), "{e}");
            refused += 1;
            // and read as version 1 it gives the same values
            assert_eq!(package_keys(&bad, 1, "-1").unwrap(), v1);
        }
        checked += 1;
    }
    assert!(checked >= 20 && refused >= 10, "{checked} {refused}");
    assert_eq!(KEY_FORM, "canonical_summed_labels/2");
}

#[test]
fn the_reader_reads_a_bundle_of_version_2_records_and_refuses_a_forged_one() {
    use feynkit_renorm::forest_keys::RecordSource;
    use feynkit_renorm::spec::Model;
    let doc = records_sample();
    let model_json = doc["model_json"].as_str().unwrap().to_owned();
    let model = Model::builtin("sm_one_family").unwrap();
    let class = "B_B";
    let files = doc["classes"][class].as_object().unwrap().clone();
    let rewrite = |forge: bool| -> BTreeMap<String, BTreeMap<String, String>> {
        let mut out = BTreeMap::new();
        let mut c = BTreeMap::new();
        let mut rng = Rng(11);
        for (f, t) in &files {
            let t = t.as_str().unwrap();
            if f == "graphs.json" {
                c.insert(f.clone(), t.to_owned());
                continue;
            }
            let mut rec: serde_json::Value = serde_json::from_str(t).unwrap();
            let keys = rec["keys"].as_object().unwrap().clone();
            let mut new = serde_json::Map::new();
            for (k, v) in keys {
                let text = v.as_str().unwrap();
                let w = if forge {
                    rename_randomly(&forest(text), &mut rng).to_canonical_string()
                } else {
                    canonical_text(text).unwrap()
                };
                new.insert(k, serde_json::Value::String(w));
            }
            rec["keys"] = serde_json::Value::Object(new);
            rec["key_form"] = serde_json::Value::String(KEY_FORM.into());
            c.insert(f.clone(), rec.to_string());
        }
        out.insert(class.to_owned(), c);
        out
    };
    let class_v: Vec<String> = vec!["B".into(), "B".into()];
    let legs = feynkit_renorm::functional::standard_legs(model.fields(), &class_v).unwrap();
    // version 1 as frozen
    let mut orig = BTreeMap::new();
    orig.insert(
        class.to_owned(),
        files
            .iter()
            .map(|(f, t)| (f.clone(), t.as_str().unwrap().to_owned()))
            .collect::<BTreeMap<_, _>>(),
    );
    let src1 = RecordSource::from_bundle(&model, &model_json, orig).unwrap();
    let a1 = src1.package_atoms(&class_v, &legs).unwrap();
    let src2 = RecordSource::from_bundle(&model, &model_json, rewrite(false)).unwrap();
    let a2 = src2.package_atoms(&class_v, &legs).unwrap();
    assert_eq!(a1.len(), a2.len());
    for (x, y) in a1.iter().zip(&a2) {
        assert_eq!((x.0, x.1), (y.0, y.1));
        // the translation's own summed labels are fresh per call: compared through the form
        assert!(merge_terms(&(&x.2 - &y.2)).is_zero(), "{:?}", x.1);
    }
    let src3 = RecordSource::from_bundle(&model, &model_json, rewrite(true)).unwrap();
    let e = src3.package_atoms(&class_v, &legs).unwrap_err();
    assert!(e.to_string().contains("not in it"), "{e}");
}

// ------------------------------------------------------------------ the full runs (ignored)

// ------------------------------------------------------------------ above the tie bound: a refusal, never a dropped term

#[test]
fn above_the_tie_bound_the_reducer_keeps_the_term_and_the_form_refuses_by_name() {
    use feynkit_renorm::{
        dirac_basis::reduce_text,
        fields::Space,
        functional::{heads, label},
        summed_labels::{merge_fallbacks, with_form_disabled},
    };
    let h = heads();
    let lor = |n: u64| label(&Space::Lorentz, n);
    let metric = |a: u64, b: u64| {
        FunctionBuilder::new(h.g)
            .add_arg(lor(a))
            .add_arg(lor(b))
            .finish()
    };
    // a ring of nine full metrics: one class of nine tied labels (9! orders)
    let mut ring9 = Atom::num(3);
    for k in 0..9u64 {
        ring9 *= metric(100 + k, 100 + (k + 1) % 9);
    }
    match canonical(&ring9, Vocabulary::Port) {
        Err(SummedLabelError::TooManyTies {
            labels: 9,
            orders: 362_880,
            ..
        }) => {}
        other => panic!("{other:?}"),
    }
    // the reducer's merge keeps the term (counted), so the reduction is not a zero
    let before = merge_fallbacks();
    assert_eq!(merge_terms(&ring9), ring9.expand());
    assert!(merge_fallbacks() > before);
    let c = reduce_text(&ring9, false).unwrap();
    assert!(!c.is_zero(), "a ring of metrics reduced to zero");
    assert_eq!(
        c,
        with_form_disabled(|| reduce_text(&ring9, false).unwrap())
    );
    // and two copies under other names reduce to twice that (nothing dropped, nothing merged wrongly)
    let mut other = Atom::num(3);
    for k in 0..9u64 {
        other *= metric(200 + k, 200 + (k + 1) % 9);
    }
    let two = reduce_text(&(ring9.clone() + other), false).unwrap();
    let twice = reduce_text(&(ring9.clone() * Atom::num(2)), false).unwrap();
    assert_eq!(two, twice);
    // the forest vocabulary: a key with nine tied labels is refused by name by the reader
    let mut f9 = Atom::num(1);
    for k in 0..9 {
        f9 *= g(&d(k), &d((k + 1) % 9));
    }
    let mut keys = BTreeMap::new();
    keys.insert("0,1".to_owned(), f9.to_canonical_string());
    let e = feynkit_renorm::forest_keys::package_keys(&keys, 1, "-1").unwrap_err();
    assert!(e.to_string().contains("above the bound"), "{e}");
}

#[test]
fn two_tied_classes_are_both_searched() {
    // two directed rings of four with different heads: two classes of four tied labels
    let r = |h: &str, l: &[usize]| {
        let mut out = Atom::num(1);
        for k in 0..l.len() {
            out *= fx(h, &[d(l[k]), d(l[(k + 1) % l.len()])]);
        }
        out
    };
    let t = r("R", &[0, 1, 2, 3]) * r("S", &[4, 5, 6, 7]);
    let c = canon(&t);
    let mut rng = Rng(77);
    for _ in 0..40 {
        let mut p: Vec<usize> = (50..58).collect();
        rng.shuffle(&mut p);
        assert_eq!(canon(&(r("R", &p[..4]) * r("S", &p[4..]))), c);
        assert_eq!(canon(&(r("S", &p[..4]) * r("R", &p[4..]))), c);
    }
}

// ------------------------------------------------------------------ a sum with different open labels per term

#[test]
fn a_port_sum_whose_terms_have_different_open_labels_is_refused_by_name() {
    use feynkit_renorm::{fields::Space, functional::label};
    let asym = symbolica::symbol!("test_summed::As"; Antisymmetric);
    let sy = symbolica::symbol!("test_summed::Sy"; Symmetric);
    let flav = |n: u64| label(&Space::Flavour { dim: 3 }, n);
    let lor = |n: u64| label(&Space::Lorentz, n);
    // As(l, f21, l, f28) is zero: f21 and f28 lose their partners and read as open
    let t1 = |x: u64, y: u64| {
        let a = FunctionBuilder::new(asym)
            .add_arg(lor(18))
            .add_arg(flav(x))
            .add_arg(lor(18))
            .add_arg(flav(y))
            .finish();
        FunctionBuilder::new(sy)
            .add_arg(flav(700))
            .add_arg(flav(y))
            .add_arg(a)
            .finish()
            * fx("H", &[flav(x)])
            * Atom::num(6)
    };
    let other = fx("C", &[flav(701)]);
    let (a, b) = (t1(21, 28) + other.clone(), t1(43, 34) + other.clone());
    for x in [&a, &b] {
        match canonical(x, Vocabulary::Port) {
            Err(SummedLabelError::InconsistentOpen { label }) => {
                assert!(label.contains("flav"), "{label}")
            }
            other => panic!("{other:?}"),
        }
        let before = feynkit_renorm::summed_labels::merge_fallbacks();
        assert_eq!(merge_terms(x), x.expand());
        assert_eq!(
            feynkit_renorm::summed_labels::merge_fallbacks(),
            before + 2,
            "both terms kept unmerged"
        );
    }
    // a sum with one set of open labels is still merged
    let m = |l: u64| fx("u", &[flav(1), lor(l)]) * fx("v", &[lor(l)]);
    assert_eq!(
        merge_terms(&(m(5) + m(9))),
        Atom::num(2) * canonical_term(m(5).as_view(), Vocabulary::Port).unwrap()
    );
}

// ------------------------------------------------------------------ independence of the process's symbol order

const ORDER_ENV: &str = "FEYNKIT_RENORM_SUMMED_LABELS_SYMBOL_ORDER";

/// The objects of the order test, made after the symbols were created in the
/// order `ORDER_ENV` names (`fwd` or `rev`): a deterministic stream of random
/// terms with plain, symmetric, antisymmetric and cyclically symmetric heads,
/// nested functions and open variables, the shape found in a verification, and
/// the frozen one-loop keys.
fn order_objects() -> Vec<String> {
    let rev = std::env::var(ORDER_ENV).as_deref() == Ok("rev");
    let mut ks: Vec<usize> = (0..64).collect();
    if rev {
        ks.reverse();
    }
    let sym = |n: &str| match n {
        "Sy" => symbolica::symbol!("test_order::Sy"; Symmetric),
        "As" => symbolica::symbol!("test_order::As"; Antisymmetric),
        "Cy" => symbolica::symbol!("test_order::Cy"; Cyclesymmetric),
        "o0" => symbolica::symbol!("test_order::o0"),
        "o1" => symbolica::symbol!("test_order::o1"),
        p => symbolica::symbol!(format!("test_order::{p}")),
    };
    let mut all: Vec<&str> = vec!["A", "B", "C", "H", "Sy", "As", "Cy", "o0", "o1"];
    if rev {
        all.reverse();
    }
    for (i, k) in ks.iter().enumerate() {
        let _ = d(*k);
        if let Some(n) = all.get(i) {
            let _ = sym(n);
        }
    }
    let f = |n: &str, args: Vec<Atom>| {
        let mut b = FunctionBuilder::new(sym(n));
        for a in &args {
            b = b.add_arg(a);
        }
        b.finish()
    };
    let o = |n: &str| Atom::var(sym(n));
    let mut out = Vec::new();
    // the verification's shape
    let shape = f(
        "As",
        vec![
            d(57),
            o("o0"),
            o("o1"),
            d(61),
            f("B", vec![d(48), d(61), d(57)]),
        ],
    ) * f("A", vec![d(48)])
        * Atom::num(6);
    out.push(shape.to_canonical_string());
    // random terms: m labels used twice each, spread over 2-4 factors (some nested)
    let mut rng = Rng(2026);
    let heads = ["A", "B", "C", "H", "Sy", "As", "Cy"];
    for _ in 0..1500 {
        let m = 2 + rng.below(5);
        let mut slots: Vec<Atom> = (0..m).flat_map(|k| [d(10 + k), d(10 + k)]).collect();
        if rng.below(2) == 0 {
            slots.push(o("o0"));
        }
        if rng.below(3) == 0 {
            slots.push(o("o1"));
        }
        rng.shuffle(&mut slots);
        let nf = 2 + rng.below(3);
        let mut groups: Vec<Vec<Atom>> = vec![Vec::new(); nf];
        for (i, s) in slots.into_iter().enumerate() {
            let g = if i < nf { i } else { rng.below(nf) };
            groups[g].push(s);
        }
        let mut term = Atom::num(1 + rng.below(5) as i64);
        let mut nested: Option<Atom> = None;
        for g in groups {
            let h = heads[rng.below(heads.len())];
            let mut args = g;
            if let Some(n) = nested.take() {
                args.push(n);
            }
            let fa = f(h, args);
            if rng.below(4) == 0 {
                nested = Some(fa);
            } else {
                term *= fa;
            }
        }
        if let Some(n) = nested {
            term *= f("C", vec![n]);
        }
        let sum = if rng.below(3) == 0 {
            term.clone() + f("A", vec![d(30), d(30)]) * Atom::num(2)
        } else {
            term
        };
        out.push(sum.to_canonical_string());
    }
    for (_, _, t) in sample_keys() {
        out.push(t);
    }
    out
}

#[test]
#[ignore = "the child of the symbol order test (run by it)"]
fn zz_child_prints_canonical_texts() {
    for (i, t) in order_objects().iter().enumerate() {
        let a = parse(t).unwrap();
        match canonical(&a, Vocabulary::Forest) {
            Ok(c) => println!("CANON\t{i}\t{}", c.to_canonical_string()),
            Err(e) => println!("CANON\t{i}\tREFUSED {e}"),
        }
    }
}

#[test]
fn the_canonical_text_does_not_depend_on_the_order_in_which_the_process_made_its_symbols() {
    let run = |order: &str| -> BTreeMap<usize, String> {
        let out = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "zz_child_prints_canonical_texts",
                "--ignored",
                "--nocapture",
                "--test-threads",
                "1",
            ])
            .env(ORDER_ENV, order)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8_lossy(&out.stdout)
            .lines()
            .filter_map(|l| {
                let mut p = l.splitn(3, '\t');
                (p.next() == Some("CANON")).then(|| {
                    (
                        p.next().unwrap().parse().unwrap(),
                        p.next().unwrap().to_owned(),
                    )
                })
            })
            .collect()
    };
    let (fwd, rev) = (run("fwd"), run("rev"));
    assert!(fwd.len() > 1500, "{}", fwd.len());
    assert_eq!(fwd.len(), rev.len());
    let differ: Vec<(&usize, &String, &String)> = fwd
        .iter()
        .filter(|(k, v)| rev[*k] != **v)
        .map(|(k, v)| (k, v, &rev[k]))
        .collect();
    let refused = fwd.values().filter(|v| v.starts_with("REFUSED")).count();
    println!(
        "ORDER objects={} differ={} refused={refused}",
        fwd.len(),
        differ.len()
    );
    assert!(
        differ.is_empty(),
        "{} of {} texts differ, first: {:?}",
        differ.len(),
        fwd.len(),
        differ.first()
    );
    // the parent's own reading: every child text is the form of the object
    let objects = order_objects();
    for (i, t) in &fwd {
        if !t.starts_with("REFUSED") {
            assert_eq!(&canonical_text(&objects[*i]).unwrap(), t, "object {i}");
        }
    }
}

#[test]
fn the_structural_text_sorts_arguments_by_text_and_keeps_the_sign() {
    use feynkit_renorm::summed_labels::structural_text;
    // two variables made so that Symbolica's own order (made first, first) is not the order of their texts
    let z = Atom::var(symbolica::symbol!("zzz_structural::a"));
    let a = Atom::var(symbolica::symbol!("aaa_structural::b"));
    let asym = symbolica::symbol!("test_structural::As"; Antisymmetric);
    let sym = symbolica::symbol!("test_structural::Sy"; Symmetric);
    let f = |s, x: &Atom, y: &Atom| FunctionBuilder::new(s).add_arg(x).add_arg(y).finish();
    let (sa, sb) = (
        structural_text(&f(asym, &z, &a)),
        structural_text(&f(asym, &a, &z)),
    );
    // As(z, a) = -As(a, z): the same text, opposite signs, whatever Symbolica stored
    assert_eq!(sa.1, sb.1);
    assert_eq!(sa.0, -sb.0);
    assert!(sb.1.find("aaa_structural").unwrap() < sb.1.find("zzz_structural").unwrap());
    assert_eq!(sb.0, 1, "As(a, z) is written in text order: no sign");
    let (ya, yb) = (
        structural_text(&f(sym, &z, &a)),
        structural_text(&f(sym, &a, &z)),
    );
    assert_eq!(ya, yb);
    assert!(ya.1.find("aaa_structural").unwrap() < ya.1.find("zzz_structural").unwrap());
    // Symbolica itself makes As(a, a) zero
    assert_eq!(structural_text(&f(asym, &a, &a)).1, "0");
}

/// The group step above the tie bound: a product of opaque flavour factors whose summed labels the form cannot
/// order (a ring of nine) is refused by size and by name, never decided. Without the refusal, `C9 - C4 C5` (two
/// different contractions) read as zero when the factors are dropped, and `C9 - C9'` (one product, two names of its
/// summed labels) read as non-zero when they are kept. Below the bound (rings of three) both are decided.
#[test]
fn the_group_step_refuses_a_product_above_the_tie_bound_by_name() {
    use feynkit_renorm::{
        dirac_basis::{ReduceError, reduce_text, vanishes_modulo_group},
        functional::heads,
        spec::Model,
        summed_labels::canonical_factors,
    };
    let h = heads();
    let model = Model::builtin("sm").unwrap();
    let flav = |n: u64| h.flav.call((Atom::num(n as i64),));
    let y = symbolica::symbol!("feynkit_renorm::Yring");
    let ring = |base: u64, n: u64| -> Vec<Atom> {
        (0..n)
            .map(|i| y.call((flav(base + i), flav(base + (i + 1) % n))))
            .collect()
    };
    let pre = |fs: &[Atom]| {
        let mut p = h
            .gammabar
            .call((h.lor.call((1,)), h.spin.call((1,)), h.spin.call((2,))));
        for f in fs {
            p *= f;
        }
        p
    };
    let group = |x: &Atom| {
        // the reduction merges terms equal up to their summed labels below the bound (a
        // zero there is its decision); above the bound it keeps every term
        let c = reduce_text(x, true).unwrap();
        if c.is_zero() {
            Ok(true)
        } else {
            vanishes_modulo_group(&c, &model)
        }
    };
    // above the bound
    let c9 = ring(100, 9);
    let mut c45 = ring(200, 4);
    c45.extend(ring(300, 5));
    assert!(canonical_factors(&c9).is_err());
    for x in [pre(&c9) - pre(&c45), pre(&c9) - pre(&ring(500, 9))] {
        assert!(!reduce_text(&x, true).unwrap().is_zero(), "a term dropped");
    }
    for (what, x) in [
        ("C9 - C4 C5", pre(&c9) - pre(&c45)),
        ("C9 - C9'", pre(&c9) - pre(&ring(500, 9))),
        ("C9", pre(&c9)),
    ] {
        match group(&x) {
            Err(ReduceError::TooLarge {
                what: "orders of tied summed labels",
                size: 362_880,
                ..
            }) => {}
            other => panic!("{what}: the group step must refuse by name: {other:?}"),
        }
    }
    // below the bound: decided both ways
    let mut c12 = ring(200, 1);
    c12.extend(ring(300, 2));
    assert!(group(&(pre(&ring(100, 3)) - pre(&ring(500, 3)))).unwrap());
    assert!(!group(&(pre(&ring(100, 3)) - pre(&c12))).unwrap());
}

/// A difference of two keys is decided as an identity, never by their texts: `gammabar^nu gammabar^mu
/// gammabar_nu` and `-2 gammabar^mu` are different texts after the form and equal by value (exact zero,
/// agreeing with a dimension decision "zero"; a dimension decision "non-zero" is a disagreement, refused);
/// `+2 gammabar^mu` differs by value; equal canonical forms are equal; a product above the tie bound is never
/// decided exactly.
#[test]
fn a_difference_of_two_keys_is_decided_as_an_identity() {
    use feynkit_renorm::{
        dirac_basis::{DecisionRule, ReduceError, ZeroDecision, decide_key_difference},
        functional::heads,
        spec::Model,
        summed_labels::equal,
    };
    let h = heads();
    let model = Model::builtin("sm").unwrap();
    let gb = |l: i64, a: i64, b: i64| {
        h.gammabar
            .call((h.lor.call((l,)), h.spin.call((a,)), h.spin.call((b,))))
    };
    let sandwich = gb(5, 1, 3) * gb(1, 3, 4) * gb(5, 4, 2);
    let minus_two = Atom::num(-2) * gb(1, 1, 2);
    let plus_two = Atom::num(2) * gb(1, 1, 2);
    assert!(!equal(&sandwich, &minus_two).unwrap(), "different texts");
    let d = decide_key_difference(
        &sandwich,
        &minus_two,
        &model,
        true,
        "D = 4, 6",
        &DecisionRule::interim(),
        Some(2),
    )
    .unwrap();
    assert_eq!(d.agreed(), Some(true), "{}", d.record());
    assert!(matches!(
        decide_key_difference(
            &sandwich,
            &minus_two,
            &model,
            false,
            "D = 4, 6",
            &DecisionRule::interim(),
            Some(2)
        ),
        Err(ReduceError::Disagree { exact: true, .. })
    ));
    let d = decide_key_difference(
        &sandwich,
        &plus_two,
        &model,
        false,
        "D = 4, 6",
        &DecisionRule::interim(),
        Some(2),
    )
    .unwrap();
    assert_eq!(d.agreed(), Some(false), "{}", d.record());
    // equal canonical forms: one key under two names of its summed labels
    let renamed = gb(7, 1, 3) * gb(1, 3, 4) * gb(7, 4, 2);
    let d = decide_key_difference(
        &sandwich,
        &renamed,
        &model,
        true,
        "D = 4",
        &DecisionRule::interim(),
        Some(2),
    )
    .unwrap();
    assert_eq!(d.agreed(), Some(true));
    // above the tie bound: the dimension rule decides alone, with the reason
    let flav = |n: u64| h.flav.call((Atom::num(n as i64),));
    let y = symbolica::symbol!("feynkit_renorm::Yring");
    let ring = |base: u64| -> Atom {
        let mut p = gb(1, 1, 2);
        for i in 0..9 {
            p *= y.call((flav(base + i), flav(base + (i + 1) % 9)));
        }
        p
    };
    // never an exact decision: the form refuses the key (the class is then refused) or the dimension
    // rule decides alone with the reason
    match decide_key_difference(
        &ring(100),
        &(Atom::num(2) * ring(500)),
        &model,
        false,
        "D = 4",
        &DecisionRule::interim(),
        Some(2),
    ) {
        Err(_) | Ok(ZeroDecision::DimensionsAfterRefusal { .. }) => {}
        other => panic!("above the tie bound: {other:?}"),
    }
}
