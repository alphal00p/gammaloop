//! The words library (`feynkit_renorm::flavour_words`): the alphabet of the five generation spaces with the six
//! Yukawa tensors; the canonical print and parse (round trips, non-canonical texts refused by name); typing and
//! composition; the map to one family; the evaluation over `GF(p)` against explicit matrix products; the
//! alphabet's refusals.

use std::collections::BTreeMap;

use feynkit_renorm::exact::PrimeField;
use feynkit_renorm::flavour_words::{
    ALPHABET, Alphabet, FlavourFactor, FlavourSpace, LABELS, Letter, MIXED, NOT_CANONICAL, OVERFLOW, Role, SYNTAX, TYPE,
    TensorDecl, UNKNOWN_LETTER,
};
use feynkit_renorm::index_model::{Dim, Qi};
use feynkit_renorm::networks::contract::Arr;

const FIELDS: [&str; 5] = ["Q", "U", "D", "L", "E"];

fn spaces() -> BTreeMap<String, FlavourSpace> {
    let mut s = BTreeMap::new();
    for f in FIELDS {
        let (a, b) = (format!("gen.{f}"), format!("gen.{f}bar"));
        let sp = |dual: &str, role| FlavourSpace {
            dual: dual.to_owned(),
            dim: Dim::Symbol("N_g".into()),
            role,
        };
        s.insert(a.clone(), sp(&b, Role::End));
        s.insert(b, sp(&a, Role::Start));
    }
    s
}

fn yukawa(name: &str, row: &str, col: &str) -> Vec<TensorDecl> {
    let dag = format!("{name}_dag");
    vec![
        TensorDecl {
            name: name.into(),
            slots: vec![format!("gen.{row}bar"), format!("gen.{col}")],
            conjugate: Some((dag.clone(), vec![1, 0], Qi::one(), true)),
        },
        TensorDecl {
            name: dag,
            slots: vec![format!("gen.{col}bar"), format!("gen.{row}")],
            conjugate: Some((name.into(), vec![1, 0], Qi::one(), false)),
        },
    ]
}

fn tensors() -> Vec<TensorDecl> {
    let mut t = yukawa("y_u", "Q", "U");
    t.extend(yukawa("y_d", "Q", "D"));
    t.extend(yukawa("y_e", "L", "E"));
    // a gauge tensor: not a letter
    t.push(TensorDecl {
        name: "TG".into(),
        slots: vec!["G.A".into(), "G.Fbar".into(), "G.F".into()],
        conjugate: None,
    });
    t
}

fn alphabet() -> Alphabet {
    Alphabet::new(&spaces(), &tensors()).unwrap()
}

fn l(name: &str, dagger: bool) -> Letter {
    Letter {
        name: name.into(),
        dagger,
    }
}

#[test]
fn the_alphabet_of_the_five_spaces() {
    let a = alphabet();
    assert_eq!(a.letters.len(), 6);
    assert_eq!(a.tensors["y_u_dag"], l("y_u", true));
    assert_eq!(a.letters[&l("y_e", false)].row, "gen.Lbar");
    for f in FIELDS {
        assert_eq!(a.spaces[&format!("gen.{f}bar")].role, Role::Start, "{f}");
        assert_eq!(a.spaces[&format!("gen.{f}")].role, Role::End, "{f}");
    }
    assert_eq!(a.dimension_symbols().into_iter().collect::<Vec<_>>(), vec!["N_g".to_owned()]);
}

#[test]
fn the_interface_example_prints_and_parses() {
    let a = alphabet();
    let text = "N_g^2 [y_u^dag y_d y_d^dag]_(0,0) Tr(y_e y_e^dag) Tr(y_u y_u^dag)";
    let f = a.parse(text).unwrap();
    assert_eq!(f.powers, BTreeMap::from([("N_g".to_owned(), 2)]));
    assert_eq!(f.structure.chains, vec![(0, vec![l("y_u", true), l("y_d", false), l("y_d", true)], 0)]);
    assert_eq!(f.structure.traces.len(), 2);
    assert_eq!(f.to_string(), text);
    // typed on the class Q Ubar H: start Ubar, end Q
    a.check(&f, Some((&["gen.Ubar".to_owned()], &["gen.Q".to_owned()]))).unwrap();
}

#[test]
fn print_parse_round_trips() {
    let texts = [
        "1",
        "N_g^1",
        "N_g^3",
        "[1]_(0,0)",
        "[y_u]_(0,0)",
        "[1]_(0,1) [y_e^dag]_(1,0)",
        "Tr(y_u y_u^dag)",
        "Tr(y_d y_d^dag y_u y_u^dag)",
        "N_g^1 Tr(y_e y_e^dag)",
        "N_g^2 [y_u^dag y_d y_d^dag]_(0,0) Tr(y_e y_e^dag) Tr(y_u y_u^dag)",
        "[y_u y_u^dag]_(0,0) Tr(y_d y_d^dag) Tr(y_d y_d^dag)",
    ];
    for t in texts {
        let f = FlavourFactor::parse(t).unwrap_or_else(|e| panic!("{t}: {e}"));
        assert_eq!(f.to_string(), t, "print(parse(t)) = t");
        assert_eq!(FlavourFactor::parse(&f.to_string()).unwrap(), f, "parse(print(x)) = x");
        assert!(f.is_canonical());
    }
    // built in a non-canonical order, printed canonically, parsed back to the same value
    let raw = FlavourFactor {
        powers: BTreeMap::from([("N_g".to_owned(), 1)]),
        structure: feynkit_renorm::flavour_words::Structure {
            chains: vec![(1, vec![], 0), (0, vec![l("y_u", false)], 1)],
            traces: vec![vec![l("y_u", true), l("y_u", false)], vec![l("y_e", true), l("y_e", false)]],
        },
    };
    let c = raw.canonical().unwrap();
    assert_eq!(c.to_string(), "N_g^1 [y_u]_(0,1) [1]_(1,0) Tr(y_e y_e^dag) Tr(y_u y_u^dag)");
    assert_eq!(FlavourFactor::parse(&c.to_string()).unwrap(), c);
}

#[test]
fn non_canonical_and_malformed_texts_are_refused_by_name() {
    let not_canonical = [
        "Tr(y_u^dag y_u)",                    // not the smallest rotation
        "Tr(y_u y_u^dag) Tr(y_e y_e^dag)",    // traces not sorted
        "[1]_(1,1) [1]_(0,0)",                // chains not sorted
        "N_g^1 N_g^1",                        // powers not merged
        "N_g^0",                              // a power 0
        "Tr(1)",                              // an empty trace
        "[y_u]_(0,0) N_g^1",                  // the power not first
    ];
    for t in not_canonical {
        let e = FlavourFactor::parse(t).unwrap_err();
        assert_eq!(e.name, NOT_CANONICAL, "{t}: {e}");
    }
    let syntax = ["", "N_g", "[y_u]_(0)", "Tr(y_u", "N_g^1  Tr(y_u y_u^dag)", "[y_u]_(00,1)", " 1", "y_u", "[y-u]_(0,0)"];
    for t in syntax {
        let e = FlavourFactor::parse(t).unwrap_err();
        assert_eq!(e.name, SYNTAX, "{t:?}: {e}");
    }
    let e = FlavourFactor::parse("[y_u]_(0,0) [y_d]_(0,1)").unwrap_err();
    assert_eq!(e.name, LABELS, "{e}");
}

#[test]
fn typing_and_composition() {
    let a = alphabet();
    let w = a.compose(&[l("y_u", false)], &[l("y_u", true)]).unwrap();
    assert_eq!(a.word_type(&w).unwrap(), Some(("gen.Qbar".into(), "gen.Q".into())));
    let e = a.compose(&[l("y_u", false)], &[l("y_d", false)]).unwrap_err();
    assert_eq!(e.name, TYPE, "{e}");
    let e = a.compose(&[l("y_e", true)], &[l("y_u", false)]).unwrap_err();
    assert_eq!(e.name, TYPE, "{e}");
    for (t, name) in [
        ("Tr(y_d^dag y_u)", TYPE),       // y_d^dag ends on gen.Q, y_u starts on gen.Qbar: composes; closes? no
        ("Tr(y_u)", TYPE),               // does not close
        ("Tr(y_t y_t^dag)", UNKNOWN_LETTER),
        ("N_f^1", TYPE),                 // not the dimension of a flavour space
        ("[y_u y_d]_(0,0)", TYPE),
    ] {
        let e = a.parse(t).unwrap_err();
        assert_eq!(e.name, name, "{t}: {e}");
    }
    // chains on the class's labels
    let f = a.parse("[y_u^dag]_(0,0)").unwrap();
    a.check(&f, Some((&["gen.Ubar".into()], &["gen.Q".into()]))).unwrap();
    assert_eq!(a.check(&f, Some((&["gen.Ubar".into()], &["gen.D".into()]))).unwrap_err().name, TYPE);
    let id = a.parse("[1]_(0,0)").unwrap();
    a.check(&id, Some((&["gen.Qbar".into()], &["gen.Q".into()]))).unwrap();
    assert_eq!(a.check(&id, Some((&["gen.Qbar".into()], &["gen.U".into()]))).unwrap_err().name, TYPE);
    let two: [String; 2] = ["gen.Qbar".into(), "gen.Lbar".into()];
    let e = a.check(&id, Some((&two, &["gen.Q".into(), "gen.L".into()]))).unwrap_err();
    assert_eq!(e.name, LABELS, "one chain for two start labels: {e}");
    // products
    let p = a.parse("[y_u]_(0,0)").unwrap().mul(&a.parse("N_g^1 Tr(y_u y_u^dag)").unwrap()).unwrap();
    assert_eq!(p.to_string(), "N_g^1 [y_u]_(0,0) Tr(y_u y_u^dag)");
    let e = a.parse("[y_u]_(0,0)").unwrap().mul(&a.parse("[1]_(0,1)").unwrap()).unwrap_err();
    assert_eq!(e.name, LABELS, "{e}");
}

#[test]
fn the_map_to_one_family() {
    let a = alphabet();
    let f = a.parse("N_g^2 [y_u^dag]_(0,0) Tr(y_u y_u^dag)").unwrap();
    assert_eq!(a.to_one_family(&f).unwrap(), BTreeMap::from([("y_u".to_owned(), 3)]));
    let g = a.parse("[y_d y_d^dag y_u]_(0,0) Tr(y_e y_e^dag)").unwrap();
    assert_eq!(
        a.to_one_family(&g).unwrap(),
        BTreeMap::from([("y_d".to_owned(), 2), ("y_e".to_owned(), 2), ("y_u".to_owned(), 1)])
    );
    assert!(a.to_one_family(&a.parse("N_g^1").unwrap()).unwrap().is_empty());
    // two factors that coincide at one family stay apart
    let x = a.parse("Tr(y_d y_d^dag y_u y_u^dag)").unwrap();
    let y = a.parse("Tr(y_d y_d^dag) Tr(y_u y_u^dag)").unwrap();
    assert_ne!(x, y);
    assert_eq!(a.to_one_family(&x).unwrap(), a.to_one_family(&y).unwrap());
}

/// A deterministic exact "random" table over GF(p).
fn table(field: &PrimeField, n: usize, seed: u64) -> Arr {
    let mut a = Arr::zeros(&[n, n]);
    let mut s = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
    for x in a.data.iter_mut() {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        *x = s % field.p();
    }
    a
}

fn matmul(field: &PrimeField, a: &[Vec<u64>], b: &Arr) -> Vec<Vec<u64>> {
    let n = b.dims[1];
    a.iter()
        .map(|r| (0..n).map(|c| (0..r.len()).fold(0, |acc, k| field.add(acc, field.mul(r[k], b.get(&[k, c]))))).collect())
        .collect()
}

fn mat(a: &Arr) -> Vec<Vec<u64>> {
    (0..a.dims[0]).map(|r| (0..a.dims[1]).map(|c| a.get(&[r, c])).collect()).collect()
}

#[test]
#[allow(clippy::needless_range_loop)]
fn evaluation_over_gf_p_equals_explicit_products() {
    let a = alphabet();
    let field = PrimeField::standard();
    let n = 3usize;
    let mut tables = BTreeMap::new();
    for (k, t) in ["y_u", "y_u_dag", "y_d", "y_d_dag", "y_e", "y_e_dag"].iter().enumerate() {
        tables.insert((*t).to_owned(), table(&field, n, 17 + k as u64));
    }
    let symbols = BTreeMap::from([("N_g".to_owned(), n as u64)]);
    // Tr(y_u y_u^dag) N_g^2
    let f = a.parse("N_g^2 Tr(y_u y_u^dag)").unwrap();
    let v = a.evaluate(&f, &field, &symbols, &tables, &[], &[], &[]).unwrap();
    let m = matmul(&field, &mat(&tables["y_u"]), &tables["y_u_dag"]);
    let tr = (0..n).fold(0, |acc, k| field.add(acc, m[k][k]));
    assert_eq!(v.data, vec![field.mul(tr, 9)]);
    // a chain on axes (start 1, end 0) of a two-axis array
    let g = a.parse("[y_u^dag y_d y_d^dag]_(0,0)").unwrap();
    let v = a.evaluate(&g, &field, &symbols, &tables, &[1], &[0], &[n, n]).unwrap();
    let m = matmul(&field, &matmul(&field, &mat(&tables["y_u_dag"]), &tables["y_d"]), &tables["y_d_dag"]);
    for e in 0..n {
        for s in 0..n {
            assert_eq!(v.get(&[e, s]), m[s][e], "out[end][start] = M[start][end]");
        }
    }
    // the reversed word differs (the check of a reversed walk has something to see)
    let r = FlavourFactor::parse("[y_d^dag y_d y_u^dag]_(0,0)").unwrap();
    let vr = a.evaluate(&r, &field, &symbols, &tables, &[1], &[0], &[n, n]).unwrap();
    assert_ne!(v, vr);
    // a rotated trace has the same value (only the canonical form tells them apart)
    let t1 = FlavourFactor {
        structure: feynkit_renorm::flavour_words::Structure {
            chains: vec![],
            traces: vec![vec![l("y_u", true), l("y_d", false), l("y_d", true), l("y_u", false)]],
        },
        ..Default::default()
    };
    assert!(!t1.is_canonical());
    let t2 = t1.clone().canonical().unwrap();
    assert_eq!(
        a.evaluate(&t1, &field, &symbols, &tables, &[], &[], &[]).unwrap(),
        a.evaluate(&t2, &field, &symbols, &tables, &[], &[], &[]).unwrap()
    );
    // the identity chain
    let id = a.parse("[1]_(0,0)").unwrap();
    let v = a.evaluate(&id, &field, &symbols, &tables, &[0], &[1], &[n, n]).unwrap();
    for i in 0..n {
        for j in 0..n {
            assert_eq!(v.get(&[i, j]), u64::from(i == j));
        }
    }
}

#[test]
fn the_alphabet_refuses_by_name() {
    let s = spaces();
    // both tensors declare their conjugate
    let mut t = tensors();
    t[1].conjugate.as_mut().unwrap().3 = true;
    assert_eq!(Alphabet::new(&s, &t).unwrap_err().name, ALPHABET);
    // a flavour tensor with three slots
    let mut t = tensors();
    t.push(TensorDecl {
        name: "x3".into(),
        slots: vec!["gen.Qbar".into(), "gen.U".into(), "gen.Q".into()],
        conjugate: None,
    });
    assert_eq!(Alphabet::new(&s, &t).unwrap_err().name, ALPHABET);
    // a tensor mixing a generation slot with a gauge slot
    let mut t = tensors();
    t.push(TensorDecl {
        name: "mix".into(),
        slots: vec!["gen.Qbar".into(), "G.F".into()],
        conjugate: None,
    });
    assert_eq!(Alphabet::new(&s, &t).unwrap_err().name, MIXED);
    // a conjugate that is not the adjoint
    let mut t = tensors();
    t[0].conjugate.as_mut().unwrap().1 = vec![0, 1];
    assert_eq!(Alphabet::new(&s, &t).unwrap_err().name, ALPHABET);
    let mut t = tensors();
    t[0].conjugate.as_mut().unwrap().2 = Qi::int(-1);
    assert_eq!(Alphabet::new(&s, &t).unwrap_err().name, ALPHABET);
    // a letter whose row is a field's space: z on (gen.Q, gen.Ubar)
    let mut t = tensors();
    t.push(TensorDecl {
        name: "z".into(),
        slots: vec!["gen.Q".into(), "gen.Ubar".into()],
        conjugate: Some(("z_dag".into(), vec![1, 0], Qi::one(), true)),
    });
    t.push(TensorDecl {
        name: "z_dag".into(),
        slots: vec!["gen.U".into(), "gen.Qbar".into()],
        conjugate: Some(("z".into(), vec![1, 0], Qi::one(), false)),
    });
    let e = Alphabet::new(&s, &t).unwrap_err();
    assert_eq!(e.name, ALPHABET, "{e}");
    assert!(e.detail.contains("are not a conjugate's space and a field's space"), "{e}");
    // a space whose dual has the same role
    let mut s2 = s.clone();
    s2.get_mut("gen.Qbar").unwrap().role = Role::End;
    let e = Alphabet::new(&s2, &tensors()).unwrap_err();
    assert_eq!(e.name, ALPHABET, "{e}");
    assert!(e.detail.contains("is not its pair of the other role"), "{e}");
}

/// No text and no product panics. A symbol written twice is not canonical (one power per symbol), a power beyond
/// `u32` is a syntax refusal, a product whose power exceeds `u32` is refused `flavour_overflow`.
#[test]
fn repeated_and_overflowing_powers_are_refused_by_name_never_a_panic() {
    for text in ["N_g^4294967295 N_g^1 [1]_(0,0)", "N_g^1 N_g^1", "N_g^2 [1]_(0,0) N_g^1"] {
        let e = FlavourFactor::parse(text).unwrap_err();
        assert!(e.name == NOT_CANONICAL || e.name == SYNTAX, "{text}: {e:?}");
    }
    assert_eq!(FlavourFactor::parse("N_g^1 N_g^1").unwrap_err().name, NOT_CANONICAL);
    assert_eq!(FlavourFactor::parse("N_g^4294967296").unwrap_err().name, SYNTAX);
    let big = FlavourFactor::parse("N_g^4294967295").unwrap();
    let one = FlavourFactor::parse("N_g^1").unwrap();
    assert_eq!(big.mul(&one).unwrap_err().name, OVERFLOW);
    assert_eq!(one.mul(&one).unwrap().to_string(), "N_g^2");
}
