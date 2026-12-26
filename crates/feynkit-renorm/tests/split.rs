//! The vertex-term split of `rules.rs` (the input of the forest with the
//! group factors outside): every vertex rule is
//! `V = sum_t G_t L_t` with a group term `G_t` (couplings, parameters, group and
//! flavour tensors, Kronecker deltas of group and flavour labels; no number, no
//! Lorentz or spinor label, no `d`) and a Lorentz-Dirac term `L_t` (numbers, U(1)
//! charges, metrics, momenta, gammas, projectors; no parameter, no group or
//! flavour label).
//!
//! Checked on every vertex of the one-family and the three-family Standard Model: the tree rules of
//! `S_0` (sources included), of `Delta_1`, and of the one-loop counterterms `deltaS1`, `DeltaS1` of
//! the Python oracle's stores. Recombination `sum_t G_t L_t = V` is checked by exact fingerprints
//! in `D = 4, 6, 8`, where the fingerprint engine evaluates every group tensor in explicit
//! matrices, SU(2) included (the Idenso/Spenso map of the harness covers only the vertex functions
//! without SU(2) labels; this check does not go through it).

mod action_support;
mod engine_support;

use std::collections::{BTreeMap, BTreeSet};

use engine_support::{model, store_functional};
use feynkit_renorm::{
    brst::Brst,
    exact::PrimeField,
    fields::Chirality,
    fingerprint::Fingerprinter,
    functional::{
        COMPLEX_PARAMETER_NAMESPACE, LabelKind, LocalFunctional, PARAMETER_NAMESPACE, heads,
        label_kind, labels_in,
    },
    rules::{VertexRule, VertexSplit, split_rule, tree_rules},
    spec::Model,
};

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

/// A store coefficient without its loop factor.
fn unit(store: &str, m: &Model, name: &str, e: i64) -> LocalFunctional {
    let raw = store_functional(store, m, name, e);
    feynkit_renorm::brst::without_loop_factor(m.fields(), &raw, 1).unwrap()
}

fn is_parameter(s: Symbol) -> bool {
    let n = s.get_name();
    n.starts_with(&format!("{PARAMETER_NAMESPACE}::"))
        || n.starts_with(&format!("{COMPLEX_PARAMETER_NAMESPACE}::"))
}

/// Every head and variable of an expression (`conj` looked through).
fn symbols(view: AtomView, out: &mut BTreeSet<Symbol>) {
    match view {
        AtomView::Var(v) => {
            out.insert(v.get_symbol());
        }
        AtomView::Fun(f) => {
            out.insert(f.get_symbol());
            for a in f.iter() {
                symbols(a, out);
            }
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            symbols(b, out);
            symbols(e, out);
        }
        AtomView::Mul(m) => m.iter().for_each(|a| symbols(a, out)),
        AtomView::Add(a) => a.iter().for_each(|x| symbols(x, out)),
        AtomView::Num(_) => {}
    }
}

fn group_label(l: &Atom) -> bool {
    matches!(
        label_kind(l.as_view()),
        Some(LabelKind::Adjoint | LabelKind::Fundamental | LabelKind::Flavour)
    )
}

fn lorentz_label(l: &Atom) -> bool {
    matches!(
        label_kind(l.as_view()),
        Some(LabelKind::Lorentz | LabelKind::Spinor)
    )
}

/// The structural conditions of the split on one rule (module documentation).
fn check_structure(what: &str, split: &VertexSplit) {
    let h = heads();
    let label_heads: BTreeSet<Symbol> =
        [h.lor, h.spin, h.adj, h.fund, h.flav].into_iter().collect();
    let group_heads: BTreeSet<Symbol> = [h.t, h.f, h.dsym, h.epsf, h.delta, Symbol::CONJ]
        .into_iter()
        .collect();
    let mut seen = BTreeSet::new();
    for term in &split.terms {
        let g = &term.group;
        assert!(
            seen.insert(g.to_canonical_string()),
            "{what}: two terms with the group term {g}"
        );
        let gv = g.as_view();
        let has_number = match gv {
            AtomView::Num(_) => true,
            AtomView::Mul(m) => m.iter().any(|f| matches!(f, AtomView::Num(_))),
            _ => false,
        };
        assert!(
            !has_number || g == &Atom::num(1),
            "{what}: a number in the group term {g}"
        );
        assert!(
            labels_in(gv).iter().all(group_label),
            "{what}: a Lorentz or spinor label in the group term {g}"
        );
        let mut gs = BTreeSet::new();
        symbols(gv, &mut gs);
        for s in &gs {
            assert!(
                is_parameter(*s)
                    || group_heads.contains(s)
                    || label_heads.contains(s)
                    || s.get_name().starts_with("feynkit_renorm_factor::"),
                "{what}: the group term {g} has {}",
                s.get_name()
            );
        }
        let lv = term.lorentz.as_view();
        assert!(
            labels_in(lv).iter().all(lorentz_label),
            "{what}: a group or flavour label in the Lorentz term {}",
            term.lorentz
        );
        let mut ls = BTreeSet::new();
        symbols(lv, &mut ls);
        assert!(
            !ls.iter().any(|s| is_parameter(*s)),
            "{what}: a parameter in the Lorentz term {}",
            term.lorentz
        );
    }
}

/// `sum_t G_t L_t` equals `V` by exact fingerprints (`D = 4, 6, 8`); `labelled` with `G_t` is the recombination.
fn check_recombination(
    m: &Model,
    fps: &[Fingerprinter],
    what: &str,
    rule: &VertexRule,
    split: &VertexSplit,
) -> bool {
    let recombined = split.recombine();
    assert_eq!(split.labelled(|t| split.terms[t].group.clone()), recombined);
    let class: Vec<&str> = rule.fields();
    let mut nonzero = false;
    for fp in fps {
        let smp = fp.samples(&class, 2, 23).unwrap();
        let want = fp.evaluate(&rule.value, &smp).unwrap();
        let got = fp.evaluate(&recombined, &smp).unwrap();
        assert_eq!(
            got,
            want,
            "{what}: recombination differs in D = {}",
            fp.dimension()
        );
        nonzero |= want.iter().any(|&x| x != 0);
    }
    let _ = m;
    nonzero
}

fn has_su2(m: &Model, rule: &VertexRule) -> bool {
    rule.legs.iter().any(|leg| {
        m.fields()
            .field(&leg.field)
            .unwrap()
            .slots
            .iter()
            .any(|s| s.factor.as_deref() == Some("W"))
    })
}

/// The split of every vertex of a model (module documentation); returns (rules, with SU(2) labels, terms by count).
fn split_every_vertex(name: &str, store: &str) -> (usize, usize, BTreeMap<usize, usize>) {
    let m = model(name);
    let brst = Brst::new(&m);
    let functionals: Vec<(&str, LocalFunctional)> = vec![
        ("S_0", brst.action().unwrap().clone()),
        ("Delta_1", brst.breaking().unwrap().clone()),
        ("deltaS1", unit(store, &m, "deltaS1", -1)),
        ("DeltaS1", unit(store, &m, "DeltaS1", 0)),
    ];
    let fps: Vec<Fingerprinter> = [4, 6, 8]
        .iter()
        .map(|&d| Fingerprinter::new(&m, PrimeField::standard(), d).unwrap())
        .collect();
    let (mut rules, mut su2) = (0, 0);
    let mut by_count: BTreeMap<usize, usize> = BTreeMap::new();
    for (what, f) in &functionals {
        let set = tree_rules(&m, f).unwrap();
        assert!(!set.is_empty(), "{name} {what}: no vertex");
        let mut nonzero = 0;
        for (class, rule) in &set {
            let tag = format!("{name} {what} {class:?}");
            let split = split_rule(rule).unwrap();
            assert!(!split.terms.is_empty(), "{tag}: no term");
            check_structure(&tag, &split);
            nonzero += usize::from(check_recombination(&m, &fps, &tag, rule, &split));
            rules += 1;
            su2 += usize::from(has_su2(&m, rule));
            *by_count.entry(split.terms.len()).or_default() += 1;
        }
        println!(
            "{name} {what}: {} vertex rules split and recombined, {nonzero} non-zero in D = 4, 6 or 8",
            set.len()
        );
        assert_eq!(
            nonzero,
            set.len(),
            "{name} {what}: a rule that vanishes on the samples cannot check its split"
        );
    }
    (rules, su2, by_count)
}

#[test]
fn the_split_recombines_on_every_vertex_of_the_one_family_model() {
    let (rules, su2, by_count) = split_every_vertex("sm_one_family", "sm_one_family_store");
    println!(
        "sm_one_family: {rules} vertex rules ({su2} with SU(2) labels); rules by number of group terms {by_count:?}"
    );
    assert!(su2 > 0 && rules > su2);
}

#[test]
fn the_split_recombines_on_every_vertex_of_the_three_family_model() {
    let (rules, su2, by_count) = split_every_vertex("sm", "sm_store");
    println!(
        "sm: {rules} vertex rules ({su2} with SU(2) labels); rules by number of group terms {by_count:?}"
    );
    assert!(su2 > 0 && rules > su2);
}

/// Hand-checked group terms: `G G G G` has the three `f f` channels, `G Q Qbar` the one term `g_s T^a delta_W`,
/// `W W W` one term `g f`; the hypercharge vertex of every fermion has the group term `gp` times Kronecker deltas,
/// the SAME for every chirality, and its Lorentz-Dirac term carries the charge `q_f` and the projector of the
/// physical chirality: a chirality-dependent charge is never read as a group factor.
#[test]
fn the_group_terms_of_selected_vertices() {
    let m = model("sm_one_family");
    let brst = Brst::new(&m);
    let rules = tree_rules(&m, brst.action().unwrap()).unwrap();
    let h = heads();
    let get = |c: &[&str]| -> VertexSplit {
        let key: Vec<String> = c.iter().map(|s| s.to_string()).collect();
        split_rule(&rules[&key]).unwrap()
    };
    let gggg = get(&["G", "G", "G", "G"]);
    assert_eq!(gggg.terms.len(), 3);
    for t in &gggg.terms {
        let mut s = BTreeSet::new();
        symbols(t.group.as_view(), &mut s);
        assert!(s.contains(&h.f) && !s.contains(&h.t));
    }
    let gqq = get(&["G", "Q", "Qbar"]);
    assert_eq!(gqq.terms.len(), 1);
    let mut s = BTreeSet::new();
    symbols(gqq.terms[0].group.as_view(), &mut s);
    assert!(s.contains(&h.t) && s.contains(&h.delta));
    assert_eq!(get(&["W", "W", "W"]).terms.len(), 1);
    // the hypercharge vertices
    let mut groups: BTreeMap<String, String> = BTreeMap::new();
    for fm in &m.spec().fermions {
        let f = fm.name.as_str();
        let info = m.fields().field(f).unwrap();
        let q = info.charges.get("B").cloned().expect("a hypercharge");
        let bar = info.conjugate.clone();
        let split = get(&["B", f, bar.as_str()]);
        assert_eq!(split.terms.len(), 1, "B {f}");
        let term = &split.terms[0];
        groups.insert(f.to_owned(), term.group.to_canonical_string());
        let mut syms = BTreeSet::new();
        symbols(term.group.as_view(), &mut syms);
        let allowed: BTreeSet<Symbol> = [h.delta, h.fund, h.lor, Symbol::CONJ]
            .into_iter()
            .chain([feynkit_renorm::functional::parameter(&m, "gp").unwrap()])
            .collect();
        assert!(syms.iter().all(|x| allowed.contains(x) || x.get_name().starts_with("feynkit_renorm_factor::")), "B {f}: {}", term.group);
        // L = +-q gammabar P_c: its number is +-q, its projector the physical chirality
        let mut number = Atom::num(1);
        let mut projectors = BTreeSet::new();
        if let AtomView::Mul(mul) = term.lorentz.as_view() {
            for fa in mul.iter() {
                match fa {
                    AtomView::Num(_) => number *= fa.to_owned(),
                    AtomView::Fun(fun) => {
                        projectors.insert(fun.get_symbol());
                    }
                    _ => {}
                }
            }
        }
        let qa = Atom::num(q);
        assert!(
            number == qa || number == -&qa,
            "B {f}: the Lorentz term {} does not carry the charge {qa}",
            term.lorentz
        );
        let want = match fm.chirality {
            Chirality::Left => h.pl,
            Chirality::Right => h.pr,
        };
        assert!(
            projectors.contains(&want)
                && !projectors.contains(if want == h.pl { &h.pr } else { &h.pl }),
            "B {f}"
        );
    }
    // U and D: charges 2/3 and -1/3, the same group term gp delta_colour (the charge is not a group factor)
    assert_eq!(groups["U"], groups["D"]);
    assert_eq!(
        groups.values().collect::<BTreeSet<_>>().len(),
        4,
        "Q, U = D, L, E: {groups:?}"
    );
}

/// A factor the split cannot assign (a function of a group and a Lorentz label) is refused by name.
#[test]
fn a_factor_with_mixed_labels_is_refused() {
    let m = model("sm_one_family");
    let legs = feynkit_renorm::functional::standard_legs(m.fields(), &["G", "Q", "Qbar"]).unwrap();
    let h = heads();
    let mixed =
        h.t.call((&legs[0].labels[0], &legs[1].labels[1], &legs[2].labels[1]));
    let err = feynkit_renorm::rules::split_value(&mixed, &legs).unwrap_err();
    assert!(
        matches!(err, feynkit_renorm::rules::RuleError::Split(_)),
        "{err}"
    );
}
