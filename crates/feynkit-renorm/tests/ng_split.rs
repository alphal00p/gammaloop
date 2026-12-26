//! The flavour split of `sm_ng` (the zero route is in `ng_zero_route.rs`):
//!
//! - `flavour_split` / `flavour_join` are inverse on the classical action of
//!   `sm_ng`, on synthetic densities (keys with chains, traces and powers of
//!   `N_g` attached on fresh slots, two fermion lines, a repeated flavoured
//!   field) and on the three-family golden store read as `sm_ng` data;
//!   `bases::attach` of every piece gives the density back;
//! - every refusal is planted and asserted by name, on the density side (the
//!   density and its vertex functions) and on the key side.

use std::collections::BTreeMap;

use feynkit_renorm::{
    action::{classical_action, fermion_terms, potential, yukawa_terms},
    bases::attach,
    fields::Space,
    flavour::{Letter, Structure, class_multiplets},
    flavour_split::{
        END_LABEL, FlavourSplit, START_LABEL, SplitError, flavour_join, flavour_split, split_vertex,
    },
    flavour_words::FlavourFactor,
    functional::{
        Density, LocalFunctional, Monomial, fresh, heads, label, parameter, standard_legs,
    },
    spec::{Model, SamplingSize},
};
use symbolica::atom::{Atom, AtomCore};

fn sampled(minimum: usize) -> Model {
    Model::builtin_sampled("sm_ng", SamplingSize { minimum, margin: 0 }).unwrap()
}

fn flav(model: &Model) -> Space {
    Space::Flavour {
        dim: model.generations(),
    }
}

fn ng(model: &Model) -> Atom {
    Atom::var(parameter(model, "N_g").unwrap())
}

fn key(text: &str) -> FlavourFactor {
    FlavourFactor::parse(text).unwrap_or_else(|e| panic!("{text}: {e}"))
}

fn letter(name: &str, dagger: bool) -> Letter {
    Letter {
        name: name.to_owned(),
        dagger,
    }
}

/// The fields `[y_r y_r^dag ...]` as a word.
fn word(letters: &[(&str, bool)]) -> Vec<Letter> {
    letters.iter().map(|(n, d)| letter(n, *d)).collect()
}

/// The piece of `text` of the split of `d`, restricted to the class `class`.
fn piece(model: &Model, d: &Density, text: &str, class: &[&str]) -> Density {
    let split = flavour_split(model, d).unwrap();
    let p = split
        .get(&key(text))
        .unwrap_or_else(|| panic!("no piece {text}: {:?}", split.texts()));
    let r = p.restricted(class).unwrap();
    assert!(!r.is_zero(), "the piece {text} has no monomial of {class:?}");
    r
}

/// `bases::attach` of every piece monomial with its key's structure, times
/// `N_g^k`: the construction order of the design (attach on fresh slots).
/// Attach writes an empty chain as `delta(a, b)`: the result is compared in
/// absorbed form ([`absorbed`]).
fn attach_back(model: &Model, split: &FlavourSplit) -> Density {
    let ng = ng(model);
    let mut out = Vec::new();
    for (f, d) in split.pieces() {
        for m in d.monomials().unwrap() {
            let mut a = attach(model, true, &m, &f.structure).unwrap();
            for _ in 0..f.powers.get("N_g").copied().unwrap_or(0) {
                a.coefficient = &a.coefficient * &ng;
            }
            out.push(a);
        }
    }
    absorbed(model, &Density::from_monomials(model.fields(), out).unwrap())
}

/// True if a monomial's coefficient has a Kronecker delta of flavour labels.
fn has_flavour_delta(d: &Density) -> bool {
    use feynkit_renorm::functional::{LabelKind, label_kind};
    use symbolica::atom::AtomView;
    let h = heads();
    let is_delta = |v: AtomView| match v {
        AtomView::Fun(f) => {
            f.get_symbol() == h.delta && f.iter().all(|a| label_kind(a) == Some(LabelKind::Flavour))
        }
        AtomView::Pow(p) => matches!(p.get_base_exp().0, AtomView::Fun(f)
            if f.get_symbol() == h.delta && f.iter().all(|a| label_kind(a) == Some(LabelKind::Flavour))),
        _ => false,
    };
    d.monomials().unwrap().iter().any(|m| match m.coefficient.as_view() {
        AtomView::Mul(mul) => mul.iter().any(is_delta),
        other => is_delta(other),
    })
}

/// The density with its deltas absorbed into the slots and letters they contract.
fn absorbed(model: &Model, d: &Density) -> Density {
    d.absorbed(model.fields()).unwrap()
}

/// A density of one monomial: the monomial `m` with its coefficient times `extra`.
fn planted(model: &Model, m: &Monomial, extra: &Atom) -> Density {
    Density::monomial(model.fields(), &m.coefficient * extra, m.occurrences.clone()).unwrap()
}

/// The free label of the `i`-th start (`start = true`) or end occurrence of a piece.
fn free(model: &Model, start: bool, i: u64) -> Atom {
    label(&flav(model), if start { START_LABEL } else { END_LABEL } + i)
}

fn y(model: &Model, name: &str, row: &Atom, column: &Atom) -> Atom {
    parameter(model, name).unwrap().call((row, column))
}

/// `y^dag` from `a` to `b`: `conj(y(b, a))`.
fn ydag(model: &Model, name: &str, a: &Atom, b: &Atom) -> Atom {
    parameter(model, name).unwrap().call((b, a)).conj()
}

// ------------------------------------------------------------------------------------------ split and join

#[test]
fn the_classical_action_splits_into_canonical_keys_and_joins_back() {
    let model = sampled(4);
    let s = classical_action(&model).unwrap();
    let x = s.density();
    let split = flavour_split(&model, x).unwrap();
    let texts = split.texts();
    let want = [
        "1",
        "[1]_(0,0)",
        "[y_d]_(0,0)",
        "[y_d^dag]_(0,0)",
        "[y_e]_(0,0)",
        "[y_e^dag]_(0,0)",
        "[y_u]_(0,0)",
        "[y_u^dag]_(0,0)",
    ];
    let mut sorted = texts.clone();
    sorted.sort();
    assert_eq!(sorted, want.map(str::to_owned).to_vec());
    // every key is the canonical print and reads back through the words library's parser
    for (f, t) in split.pieces().keys().zip(&texts) {
        assert_eq!(&FlavourFactor::parse(t).unwrap(), f);
    }
    // no piece holds a flavour factor: its flavoured slots carry the free labels
    for d in split.pieces().values() {
        let text = d.expression().to_canonical_string();
        for head in ["::y_u(", "::y_d(", "::y_e(", "::N_g"] {
            assert!(!text.contains(head), "{head} in a piece");
        }
    }
    // the inverse, and attach on fresh slots
    assert_eq!(&flavour_join(&model, &split).unwrap(), x);
    assert_eq!(attach_back(&model, &split), absorbed(&model, x));
    // the Yukawa piece of y_u: one class, the scalar of the Yukawa term
    let yu = split.get(&key("[y_u]_(0,0)")).unwrap();
    assert_eq!(yu.leg_classes(model.fields()).unwrap().len(), 1);
}

/// Synthetic densities: flavour-free candidates on fresh slots (pieces of the
/// action) with keys attached that carry chains, traces and powers of `N_g`;
/// the split returns exactly these keys and pieces.
#[test]
fn synthetic_keys_on_fresh_slots_come_back_exactly() {
    let model = sampled(6);
    let f = model.fields();
    let qq = piece(&model, fermion_terms(&model).unwrap().density(), "[1]_(0,0)", &["Qbar", "Q"]);
    let hh = piece(&model, potential(&model).unwrap().density(), "1", &["H", "Hdag"]);
    let quh = piece(&model, yukawa_terms(&model).unwrap().density(), "[y_u]_(0,0)", &["Qbar", "U", "Hdag"]);
    let two = Atom::num(2);
    let pieces = vec![
        (key("N_g^1 [y_u y_u^dag]_(0,0) Tr(y_e y_e^dag)"), qq.clone()),
        (key("[y_d y_d^dag]_(0,0)"), qq.scale(f, &two).unwrap()),
        (key("N_g^2 [1]_(0,0)"), qq.clone()),
        (key("N_g^2 Tr(y_d y_d^dag) Tr(y_u y_u^dag)"), hh.clone()),
        (key("Tr(y_d y_d^dag y_u y_u^dag)"), hh.clone()),
        (key("Tr(y_d y_d^dag) Tr(y_u y_u^dag)"), hh.scale(f, &Atom::num(-3)).unwrap()),
        (key("[y_u y_u^dag y_u]_(0,0) Tr(y_d y_d^dag)"), quh.clone()),
    ];
    let given = FlavourSplit::from_pieces(f, pieces.clone()).unwrap();
    let x = flavour_join(&model, &given).unwrap();
    // x is a local functional (every flavour label summed)
    assert!(LocalFunctional::integrate(x.clone()).is_ok());
    let split = flavour_split(&model, &x).unwrap();
    assert_eq!(split, given);
    assert_eq!(split.len(), pieces.len());
    assert_eq!(attach_back(&model, &split), absorbed(&model, &x));
    // two traces that coincide at one family stay apart
    assert_ne!(
        split.get(&key("Tr(y_d y_d^dag y_u y_u^dag)")),
        split.get(&key("Tr(y_d y_d^dag) Tr(y_u y_u^dag)"))
    );
}

/// Two fermion lines (the crossing chains) and a repeated flavoured field.
#[test]
fn two_lines_and_a_repeated_flavoured_field() {
    let model = sampled(6);
    let f = model.fields();
    let ferm = fermion_terms(&model).unwrap();
    let qq = ferm.density().restricted(&["Qbar", "Q"]).unwrap();
    let uu = ferm.density().restricted(&["Ubar", "U"]).unwrap();
    // two lines: (Qbar Q)(Ubar U), identity chains; the positions of the start and
    // end legs of each multiplet are read from the class (field-table order)
    let x = qq.product(f, &uu).unwrap();
    let class: Vec<String> = x.leg_classes(f).unwrap().remove(0);
    let (starts, ends) = class_multiplets(&model, &class);
    let pos = |list: &[String], m: &str| list.iter().position(|x| x == m).unwrap();
    let (sq, su, eq, eu) = (pos(&starts, "Q"), pos(&starts, "U"), pos(&ends, "Q"), pos(&ends, "U"));
    let mut ident = vec![(sq, vec![], eq), (su, vec![], eu)];
    ident.sort();
    let ident = FlavourFactor {
        powers: BTreeMap::new(),
        structure: Structure {
            chains: ident,
            traces: vec![],
        },
    };
    let split = flavour_split(&model, &x).unwrap();
    assert_eq!(split.pieces().keys().collect::<Vec<_>>(), vec![&ident]);
    assert_eq!(flavour_join(&model, &split).unwrap(), x);
    assert_eq!(attach_back(&model, &split), absorbed(&model, &x));
    // re-keyed with the crossing chains (Q -> U by y_u, U -> Q by y_u^dag)
    let mut chains = vec![
        (sq, word(&[("y_u", false)]), eu),
        (su, word(&[("y_u", true)]), eq),
    ];
    chains.sort();
    let crossing = FlavourFactor {
        powers: BTreeMap::new(),
        structure: Structure {
            chains,
            traces: vec![],
        },
    };
    let piece = split.pieces().values().next().unwrap().clone();
    let given = FlavourSplit::from_pieces(f, vec![(crossing.clone(), piece)]).unwrap();
    let y = flavour_join(&model, &given).unwrap();
    assert_eq!(flavour_split(&model, &y).unwrap(), given);
    // a repeated flavoured field: (Qbar Q)(Qbar Q); the join of the split is exact
    let z = qq.product(f, &qq).unwrap();
    let split = flavour_split(&model, &z).unwrap();
    assert!(!split.is_empty());
    assert_eq!(flavour_join(&model, &split).unwrap(), z);
}

/// The three-family golden store (`tests/fixtures/golden/sm_store.json.gz`)
/// READ AS `sm_ng` DATA: every entry and Laurent order parsed with `sm_ng`'s
/// field table (the same fields, slots and complex matrices `y_u, y_d, y_e` as
/// `sm`; a flavour label carries no dimension). The split is structural, so it
/// is meaningful on every monomial: numbers that came from `N_f = 3` (closed
/// generation loops, Cayley-Hamilton) stay numbers in the flavour-free pieces
/// (they are NOT powers of `N_g`). `join(split(x)) = x` and `attach` of the
/// pieces gives `x` back on every entry.
#[test]
fn the_three_family_golden_store_read_as_sm_ng_data_splits_and_joins_back() {
    let model = sampled(6);
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/golden/sm_store.json.gz");
    let file = std::fs::File::open(path).unwrap();
    let store: serde_json::Value = serde_json::from_reader(flate2::read::GzDecoder::new(file)).unwrap();
    let mut seen = 0;
    let mut keys = BTreeMap::new();
    for entry in store["entries"].as_array().unwrap() {
        let name = entry["name"].as_str().unwrap();
        for (order, text) in entry["laurent"].as_object().unwrap() {
            let x = Density::from_oracle(model.fields(), text.as_str().unwrap()).unwrap();
            let split = flavour_split(&model, &x).unwrap_or_else(|e| panic!("{name} [{order}]: {e}"));
            let joined = flavour_join(&model, &split).unwrap();
            let ax = absorbed(&model, &x);
            assert_eq!(absorbed(&model, &joined), ax, "{name} [{order}]");
            assert_eq!(attach_back(&model, &split), ax, "{name} [{order}]");
            // exact wherever the entry writes no flavour delta; else the join writes them as
            // shared labels
            assert_eq!(joined == x, !has_flavour_delta(&x), "{name} [{order}]");
            keys.insert(format!("{name} [{order}]"), (split.len(), x.len(), joined == x));
            seen += 1;
        }
    }
    assert_eq!(seen, 6, "{keys:?}");
    eprintln!("golden store read as sm_ng data: pieces per entry {keys:?}");
}

// ------------------------------------------------------------------------------------------ refusals, density side

/// The Yukawa monomial of `y_u` with its flavour split off (the free labels on Qbar and U).
fn yukawa_piece(model: &Model) -> Monomial {
    let quh = piece(model, yukawa_terms(model).unwrap().density(), "[y_u]_(0,0)", &["Qbar", "U", "Hdag"]);
    quh.monomials().unwrap().remove(0)
}

fn mass_piece(model: &Model) -> Monomial {
    let hh = piece(model, potential(model).unwrap().density(), "1", &["H", "Hdag"]);
    hh.monomials().unwrap().remove(0)
}

fn refused(model: &Model, d: &Density) -> SplitError {
    flavour_split(model, d).expect_err("refused")
}

#[test]
fn a_reversed_chain_is_refused_by_name() {
    let model = sampled(4);
    let m = yukawa_piece(&model);
    let (s, e) = (free(&model, true, 0), free(&model, false, 0));
    // control: the right letter splits
    assert!(flavour_split(&model, &planted(&model, &m, &y(&model, "y_u", &s, &e))).is_ok());
    // the arguments exchanged: y_u met at its column
    let r = refused(&model, &planted(&model, &m, &y(&model, "y_u", &e, &s)));
    assert_eq!(r.name(), "ReversedChain", "{r}");
    // the conjugate instead of the letter: y_u^dag met at its column
    let r = refused(&model, &planted(&model, &m, &parameter(&model, "y_u").unwrap().call((&s, &e)).conj()));
    assert_eq!(r.name(), "ReversedChain", "{r}");
    // a chain from a start to a start (and one from an end to an end)
    let ferm = fermion_terms(&model).unwrap();
    let f = model.fields();
    let two = ferm
        .density()
        .restricted(&["Qbar", "Q"])
        .unwrap()
        .product(f, &ferm.density().restricted(&["Ubar", "U"]).unwrap())
        .unwrap();
    let p = flavour_split(&model, &two).unwrap().pieces().values().next().unwrap().monomials().unwrap().remove(0);
    let h = heads();
    let joined = h.delta.call((&free(&model, true, 0), &free(&model, true, 1)))
        * h.delta.call((&free(&model, false, 0), &free(&model, false, 1)));
    let r = refused(&model, &planted(&model, &p, &joined));
    assert_eq!(r.name(), "ReversedChain", "{r}");
}

/// A density refuses a label used three times at construction (its canonical
/// form); the vertex function of a class, an expression on the legs' labels,
/// reaches the split with it.
#[test]
fn two_open_chains_on_one_fermion_line_are_refused_by_name() {
    let model = sampled(4);
    let m = yukawa_piece(&model);
    let (s, e) = (free(&model, true, 0), free(&model, false, 0));
    let c = fresh(&flav(&model));
    let two = y(&model, "y_u", &s, &e) * y(&model, "y_d", &s, &c);
    let r = Density::monomial(model.fields(), &m.coefficient * &two, m.occurrences.clone()).unwrap_err();
    assert!(r.to_string().contains("contracted more than once"), "{r}");
    // the start leg of Qbar carries the chain to U and a second chain (y_d) on the vertex function
    let legs = standard_legs(model.fields(), &["Qbar", "U", "Hdag"]).unwrap();
    let (lq, lu) = (legs[0].labels.last().unwrap(), legs[1].labels.last().unwrap());
    let one = y(&model, "y_u", lq, lu);
    assert_eq!(
        split_vertex(&model, &one, &legs).unwrap().keys().map(ToString::to_string).collect::<Vec<_>>(),
        vec!["[y_u]_(0,0)".to_owned()]
    );
    let r = split_vertex(&model, &(&one * y(&model, "y_d", lq, &c)), &legs).unwrap_err();
    assert_eq!(r.name(), "TwoChainsOnOneLine", "{r}");
}

#[test]
fn a_closed_empty_generation_cycle_is_refused_by_name() {
    let model = sampled(4);
    let m = mass_piece(&model);
    let h = heads();
    let (a, b) = (fresh(&flav(&model)), fresh(&flav(&model)));
    for cycle in [h.delta.call((&a, &a)), h.delta.call((&a, &b)) * h.delta.call((&b, &a))] {
        let r = refused(&model, &planted(&model, &m, &cycle));
        assert_eq!(r.name(), "NumericFlavourTrace", "{r}");
        assert!(r.to_string().contains("closed empty generation cycle"), "{r}");
    }
    // control: the same cycle with a letter is a trace
    let tr = y(&model, "y_u", &a, &b) * ydag(&model, "y_u", &b, &a);
    let split = flavour_split(&model, &planted(&model, &m, &tr)).unwrap();
    assert_eq!(split.texts(), vec!["Tr(y_u y_u^dag)".to_owned()]);
}

#[test]
fn a_letter_of_the_wrong_type_is_refused_by_name() {
    let model = sampled(4);
    let m = yukawa_piece(&model);
    let (s, e) = (free(&model, true, 0), free(&model, false, 0));
    // y_d maps Q to D: not from Qbar to U
    let r = refused(&model, &planted(&model, &m, &y(&model, "y_d", &s, &e)));
    assert_eq!(r.name(), "FlavourLetterType", "{r}");
    // a trace that does not close by type: Tr(y_u y_d^dag)
    let mm = mass_piece(&model);
    let (a, b) = (fresh(&flav(&model)), fresh(&flav(&model)));
    let r = refused(&model, &planted(&model, &mm, &(y(&model, "y_u", &a, &b) * ydag(&model, "y_d", &b, &a))));
    assert_eq!(r.name(), "FlavourLetterType", "{r}");
}

#[test]
fn a_split_output_is_never_split_again() {
    let model = sampled(4);
    let split = flavour_split(&model, yukawa_terms(&model).unwrap().density()).unwrap();
    let p = split.get(&key("[y_u]_(0,0)")).unwrap();
    let r = refused(&model, p);
    assert_eq!(r.name(), "FreeFlavourLabel", "{r}");
}

#[test]
fn an_unknown_flavour_factor_and_a_numeric_model_are_refused_by_name() {
    let model = sampled(4);
    let m = yukawa_piece(&model);
    let (s, e) = (free(&model, true, 0), free(&model, false, 0));
    let yu = y(&model, "y_u", &s, &e);
    // a bare matrix symbol
    let bare = Atom::var(parameter(&model, "y_d").unwrap());
    let r = refused(&model, &planted(&model, &m, &(&yu * &bare)));
    assert_eq!(r.name(), "UnknownFlavourFactor", "{r}");
    // a flavour label in another head
    let c = fresh(&flav(&model));
    let other = heads().p.call((1, &c)) * heads().p.call((2, &c));
    let r = refused(&model, &planted(&model, &m, &(&yu * other)));
    assert_eq!(r.name(), "UnknownFlavourFactor", "{r}");
    // a negative power of N_g
    let r = refused(&model, &planted(&model, &mass_piece(&model), &(Atom::num(1) / ng(&model))));
    assert_eq!(r.name(), "UnknownFlavourFactor", "{r}");
    // a numeric model has no N_g to split off
    let one = Model::builtin("sm_one_family").unwrap();
    let r = flavour_split(&one, classical_action(&one).unwrap().density()).unwrap_err();
    assert_eq!(r.name(), "NotSymbolic", "{r}");
}

// ------------------------------------------------------------------------------------------ refusals, key side

#[test]
fn keys_are_checked_by_name_before_they_are_joined() {
    let model = sampled(4);
    let f = model.fields();
    let quh = piece(&model, yukawa_terms(&model).unwrap().density(), "[y_u]_(0,0)", &["Qbar", "U", "Hdag"]);
    let hh = piece(&model, potential(&model).unwrap().density(), "1", &["H", "Hdag"]);
    let join = |k: FlavourFactor, d: &Density| {
        flavour_join(&model, &FlavourSplit::from_pieces(f, vec![(k, d.clone())]).unwrap())
    };
    let st = |chains: Vec<(usize, Vec<Letter>, usize)>, traces: Vec<Vec<Letter>>| FlavourFactor {
        powers: BTreeMap::new(),
        structure: Structure { chains, traces },
    };
    // control
    assert!(join(key("[y_u]_(0,0)"), &quh).is_ok());
    // a trace written in a rotation other than its smallest: refused by the parser and by the join
    let r = FlavourSplit::from_texts(f, vec![("Tr(y_d^dag y_d)".into(), hh.clone())]).unwrap_err();
    assert_eq!(r.name(), "NonCanonicalFlavourFactor", "{r}");
    let r = join(st(vec![], vec![word(&[("y_d", true), ("y_d", false)])]), &hh).unwrap_err();
    assert_eq!(r.name(), "NonCanonicalFlavourFactor", "{r}");
    // a reversed chain: y_u^dag where y_u runs from Qbar to U
    let r = join(key("[y_u^dag]_(0,0)"), &quh).unwrap_err();
    assert_eq!(r.name(), "ReversedChain", "{r}");
    // a letter of the wrong type
    let r = join(key("[y_d]_(0,0)"), &quh).unwrap_err();
    assert_eq!(r.name(), "FlavourLetterType", "{r}");
    // an empty trace: the multiplicity itself
    let r = join(st(vec![], vec![vec![]]), &hh).unwrap_err();
    assert_eq!(r.name(), "NumericFlavourTrace", "{r}");
    // two chains on one start label (on a piece with two lines)
    let ferm = fermion_terms(&model).unwrap();
    let two = ferm
        .density()
        .restricted(&["Qbar", "Q"])
        .unwrap()
        .product(f, &ferm.density().restricted(&["Ubar", "U"]).unwrap())
        .unwrap();
    let p2 = flavour_split(&model, &two).unwrap().pieces().values().next().unwrap().clone();
    let r = join(st(vec![(0, vec![], 0), (0, vec![], 1)], vec![]), &p2).unwrap_err();
    assert_eq!(r.name(), "TwoChainsOnOneLine", "{r}");
    // a power of another symbol
    let mut k = key("Tr(y_u y_u^dag)");
    k.powers.insert("N_f".into(), 1);
    let r = join(k, &hh).unwrap_err();
    assert_eq!(r.name(), "UnknownFlavourFactor", "{r}");
}

/// An unknown letter in a parsed key, two chains on one label written as text, and a piece that still holds a
/// flavour factor are refused by name (never a panic, never joined).
#[test]
fn unknown_letters_text_labels_and_flavoured_pieces_are_refused_by_name() {
    let model = sampled(4);
    let f = model.fields();
    let quh = piece(&model, yukawa_terms(&model).unwrap().density(), "[y_u]_(0,0)", &["Qbar", "U", "Hdag"]);
    let hh = piece(&model, potential(&model).unwrap().density(), "1", &["H", "Hdag"]);
    let join_text = |text: &str, d: &Density| {
        let split = FlavourSplit::from_texts(f, vec![(text.to_owned(), d.clone())])?;
        flavour_join(&model, &split)
    };
    // A letter that is not a flavour matrix of the model (chain and trace)
    for (text, d) in [("[y_bogus]_(0,0)", &quh), ("Tr(y_bogus y_bogus^dag)", &hh)] {
        let r = join_text(text, d).unwrap_err();
        assert_eq!(r.name(), "UnknownFlavourFactor", "{text}: {r}");
        assert!(r.to_string().contains("y_bogus"), "{r}");
    }
    // Two chains on one label, written as text
    let ferm = fermion_terms(&model).unwrap();
    let lines = ferm
        .density()
        .restricted(&["Qbar", "Q"])
        .unwrap()
        .product(f, &ferm.density().restricted(&["Ubar", "U"]).unwrap())
        .unwrap();
    let two = flavour_split(&model, &lines).unwrap().pieces().values().next().unwrap().clone();
    for text in ["[1]_(0,0) [1]_(0,1)", "[1]_(0,0) [1]_(1,0)"] {
        let r = FlavourSplit::from_texts(f, vec![(text.to_owned(), two.clone())]).unwrap_err();
        assert_eq!(r.name(), "TwoChainsOnOneLine", "{text}: {r}");
    }
    // Tr(1) as text is the non-canonical spelling of N_g^1 (an empty trace in a built key: NumericFlavourTrace)
    let r = FlavourSplit::from_texts(f, vec![("Tr(1)".to_owned(), hh.clone())]).unwrap_err();
    assert_eq!(r.name(), "NonCanonicalFlavourFactor", "{r}");
    // A piece that still holds a flavour factor
    assert!(join_text("1", &hh).is_ok());
    let m = hh.monomials().unwrap().remove(0);
    let (a, b) = (fresh(&flav(&model)), fresh(&flav(&model)));
    let with = |extra: Atom| planted(&model, &m, &extra);
    let r = join_text("1", &with(ng(&model))).unwrap_err();
    assert_eq!(r.name(), "UnknownFlavourFactor", "{r}");
    let r = join_text("1", &with(heads().delta.call((&a, &a)))).unwrap_err();
    assert_eq!(r.name(), "NumericFlavourTrace", "{r}");
    let r = join_text("1", &with(heads().delta.call((&a, &b)) * heads().delta.call((&b, &a)))).unwrap_err();
    assert_eq!(r.name(), "NumericFlavourTrace", "{r}");
    let r = join_text("1", &with(y(&model, "y_u", &a, &b) * ydag(&model, "y_u", &b, &a))).unwrap_err();
    assert_eq!(r.name(), "UnknownFlavourFactor", "{r}");
}
