//! The relations of the higher poles in B\* form (check C7) and the higher-pole form of the pole
//! identity, on abstract data (port of the reference specification of the derivation of C7).
//!
//! Nothing here knows a model or an integral. The inputs are exact local
//! polynomials (atoms in `eta` and external invariants); every comparison is
//! a comparison of values (the expanded difference is zero).
//!
//! # Data of an order-`l` step at fixed `eta`
//!
//! * A [`Stratum`] `s = (c, g, l, m, w, b)`: the class `c` (external legs;
//!   `None` in the one-class-per-ghost-number form of the toys), ghost number
//!   `g`, total order `l`, loop number `m`, content `w` of the inserted finite
//!   vertices (counts, compared componentwise), mark `b` (`None`, or the id of
//!   the residue vertex `B` the graphs carry exactly once, at any depth).
//! * [`Data`]: `C[s][k]` = the class sum over the graphs of `s`, with their
//!   symmetry factors, of `kappa_k = [K_f Rbar_eta G]_{eps^-k}` (all `eta`
//!   powers), `k >= 1`.
//! * [`Residues`]: `BT[bid] = (child stratum s', residue C[s'][1])`, the vertex
//!   `B_bid` in place (the in-place child's `V` form, never re-fitted on `W`).
//!
//! # The relation (per stratum, every `k >= 1`)
//!
//! ```text
//! m C[(c,g,l,m,w,None)][k+1] = - sum_{bid: L' < l, m' < m, w' <= w} m' C[(c, g, l, m-m', w-w', bid)][k]
//! ```
//!
//! and the class prediction `c^(c,l,g)[k+1]` = the sum over the strata of the
//! left side divided by `m` ([`predict_class`]). The weight (the grade) is the
//! loop number because every inserted vertex is `eps`-free and carries no
//! `mu^(2 L eps)`; [`Grade`] may be replaced to test other conventions.
//!
//! # Windows (target `T`)
//!
//! The order-`l` class data are exact in `r - k <= T - l`; the check compares
//! the target keys `r - (k+1) <= T - l` ([`in_target_window`]) and needs the
//! insertion sums at `r - k <= T - l + 1` ([`in_insertion_window`]: one more
//! power of `eta` than the class data of the same order) and the residues at
//! `r' - 1 <= T - L'` ([`in_residue_window`]).

//!
//! # Status
//!
//! C7 is a **gate on the exact toy fixtures** of its derivation (every stored
//! verdict reproduced) and a **diagnostic on Standard-Model classes**: it
//! cannot see an error common to the order-`l` run and the insertion run, nor
//! the stored remainders, simple poles or finite parts. [`C7Verdict`] carries
//! the kind of its data; [`C7Verdict::certificate`] refuses to certify
//! anything on Standard-Model data.

use std::collections::{BTreeMap, BTreeSet};

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

/// A stratum of class sums (module documentation).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Stratum {
    /// The class (`None`: one class per ghost number).
    pub class: Option<String>,
    /// Ghost number.
    pub g: i64,
    /// Total order.
    pub l: i64,
    /// Loop number.
    pub m: i64,
    /// Content of the inserted finite vertices.
    pub w: Vec<i64>,
    /// The residue vertex the graphs carry once (`None`: unmarked).
    pub b: Option<String>,
}

/// `C[s][k]`.
pub type Data = BTreeMap<Stratum, BTreeMap<i64, Atom>>;

/// `BT[bid] = (child stratum, residue)`.
pub type Residues = BTreeMap<String, (Stratum, Atom)>;

/// A grade: `(stratum, order of the residue vertex it carries)` -> weight.
pub type Grade<'a> = &'a dyn Fn(&Stratum, i64) -> i64;

/// The B\* grade: the loop number (inserted vertices have grade 0).
pub fn loop_grade(s: &Stratum, _b_order: i64) -> i64 {
    s.m
}

fn wle(a: &[i64], b: &[i64]) -> bool {
    a.iter().zip(b).all(|(x, y)| x <= y)
}

fn wsub(a: &[i64], b: &[i64]) -> Vec<i64> {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}

fn coeff(data: &BTreeMap<i64, Atom>, k: i64) -> Atom {
    data.get(&k).cloned().unwrap_or_else(|| Atom::num(0))
}

/// `(lhs, rhs)` of the relation for one unmarked stratum and the pole order
/// `kp1 >= 2` (the class index decides which insertion strata belong to it;
/// without it a ghost-`g` target carries children of ghost number `<= g`).
///
/// # Panics
///
/// For a marked stratum or `kp1 < 2`.
pub fn stratum_check(c: &Data, bt: &Residues, s: &Stratum, kp1: i64, grade: Grade) -> (Atom, Atom) {
    assert!(
        s.b.is_none() && kp1 >= 2,
        "an unmarked stratum and kp1 >= 2"
    );
    let y = grade(s, 0);
    let lhs = (Atom::num(y) * coeff(&c[s], kp1)).expand();
    let mut rhs = Atom::num(0);
    for (bid, (sc, _)) in bt {
        let partner = s.class.is_some() || sc.g <= s.g;
        if sc.l >= s.l || sc.m >= s.m || !wle(&sc.w, &s.w) || !partner {
            continue;
        }
        let h = Stratum {
            class: s.class.clone(),
            g: s.g,
            l: s.l,
            m: s.m - sc.m,
            w: wsub(&s.w, &sc.w),
            b: Some(bid.clone()),
        };
        if let Some(hd) = c.get(&h) {
            rhs -= Atom::num(grade(sc, 0)) * coeff(hd, kp1 - 1);
        }
    }
    (lhs, rhs.expand())
}

/// The predicted `eps^-kp1` coefficient (all `eta` powers) of the order-`l`
/// ghost-`g` class sum (of class `cls` when the strata carry the class
/// index). With a grade other than the loop number the strata of equal grade
/// are merged first (what another convention would do).
pub fn predict_class(
    c: &Data,
    bt: &Residues,
    g: i64,
    l: i64,
    kp1: i64,
    grade: Grade,
    cls: Option<&str>,
) -> Atom {
    let cls = cls.map(str::to_owned);
    let mut by_grade: BTreeMap<i64, Vec<&Stratum>> = BTreeMap::new();
    for s in c.keys() {
        if s.class == cls && s.g == g && s.l == l && s.b.is_none() {
            by_grade.entry(grade(s, 0)).or_default().push(s);
        }
    }
    let mut total = Atom::num(0);
    for y in by_grade.keys() {
        let mut rhs = Atom::num(0);
        for (bid, (sc, _)) in bt {
            if sc.l >= l {
                continue;
            }
            let yp = grade(sc, 0);
            for (sh, hd) in c {
                if sh.b.as_deref() != Some(bid.as_str())
                    || sh.class != cls
                    || sh.g != g
                    || sh.l != l
                {
                    continue;
                }
                if grade(sh, sc.l) + yp != *y {
                    continue;
                }
                rhs -= Atom::num(yp) * coeff(hd, kp1 - 1);
            }
        }
        total += rhs.expand() / Atom::num(*y);
    }
    total.expand()
}

/// The wrong implementations of the specification (negative fixtures).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Variant {
    /// The correct relation (equals [`predict_class`]).
    Correct,
    /// Each term weighted by the cograph loop number `h = m - m'` instead of `m'`.
    CographWeight,
    /// Residues only from child strata without finite vertices (`m' = L'`).
    PureResidues,
    /// Residues weighted by their order `L'` (targets still split by loops).
    OrderWeightedResidues,
    /// Targets not split by loop number: divided by the order `l` instead of `m`.
    UnsplitTargets,
    /// One insertion stratum missing (the argument `drop`).
    DropStratum,
}

impl Variant {
    /// The wrong variants of the counting rule, by name: each is a plant the check has to refuse.
    pub const WRONG: [(Variant, &'static str); 5] = [
        (Variant::CographWeight, "cograph_weight"),
        (Variant::PureResidues, "pure_residues"),
        (Variant::OrderWeightedResidues, "order_weighted_residues"),
        (Variant::UnsplitTargets, "unsplit_targets"),
        (Variant::DropStratum, "drop_stratum"),
    ];
}

/// The class prediction written per insertion stratum (each marked stratum
/// `(c, g, l, h, w_h, bid)` with a child of `m'` loops contributes `-m'/(h +
/// m') kappa_k`); [`Variant::Correct`] equals [`predict_class`].
#[allow(clippy::too_many_arguments)]
pub fn predict_variant(
    c: &Data,
    bt: &Residues,
    g: i64,
    l: i64,
    kp1: i64,
    variant: Variant,
    cls: Option<&str>,
    drop: Option<&Stratum>,
) -> Atom {
    let cls = cls.map(str::to_owned);
    let mut tot = Atom::num(0);
    for (sh, hd) in c {
        let Some(hb) = &sh.b else { continue };
        let Some((sc, _)) = bt.get(hb) else { continue };
        if sh.class != cls || sh.g != g || sh.l != l || Some(sh) == drop {
            continue;
        }
        if sc.l >= l {
            continue;
        }
        if variant == Variant::PureResidues && sc.m != sc.l {
            continue;
        }
        let num = match variant {
            Variant::CographWeight => sh.m,
            Variant::OrderWeightedResidues => sc.l,
            _ => sc.m,
        };
        let den = if variant == Variant::UnsplitTargets {
            l
        } else {
            sh.m + sc.m
        };
        tot -= Atom::num(num) / Atom::num(den) * coeff(hd, kp1 - 1);
    }
    tot.expand()
}

/// `eta^r` coefficients: `{k: expr}` -> `{(r, k): coefficient}` (zero ones omitted).
pub fn eta_keys(by_k: &BTreeMap<i64, Atom>, eta: Symbol) -> BTreeMap<(i64, i64), Atom> {
    let x = Atom::var(eta);
    let mut out = BTreeMap::new();
    for (k, v) in by_k {
        let v = v.expand();
        if v.is_zero() {
            continue;
        }
        for (mono, c) in v.coefficient_list::<u16>(std::slice::from_ref(&x)) {
            let r = eta_power(mono.as_view(), eta);
            let c = c.expand();
            if !c.is_zero() {
                let e = out.entry((r, *k)).or_insert_with(|| Atom::num(0));
                *e = (e.clone() + c).expand();
            }
        }
    }
    out.retain(|_, c: &mut Atom| !c.is_zero());
    out
}

fn eta_power(view: AtomView, eta: Symbol) -> i64 {
    match view {
        AtomView::Var(v) if v.get_symbol() == eta => 1,
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            if matches!(b, AtomView::Var(v) if v.get_symbol() == eta) {
                format!("{e}").parse().unwrap_or(0)
            } else {
                0
            }
        }
        _ => 0,
    }
}

/// The keys `(r, K)` of an order-`l` class sum that C7 compares at target `T`:
/// `r - K <= T - l`.
pub fn in_target_window(t: i64, l: i64) -> impl Fn(i64, i64) -> bool {
    move |r, k| r - k <= t - l
}

/// The keys `(r, k)` of the order-`l` insertion sums the target window needs:
/// `r - k <= T - l + 1`.
pub fn in_insertion_window(t: i64, l: i64) -> impl Fn(i64, i64) -> bool {
    move |r, k| r - k <= t - l + 1
}

/// The powers `r'` of a residue vertex of order `L'` the target window needs:
/// `r' - 1 <= T - L'`.
pub fn in_residue_window(t: i64, lp: i64) -> impl Fn(i64) -> bool {
    move |r| r - 1 <= t - lp
}

/// The `eta^r` terms of an `eps^-k` coefficient with `keep(r, k)`.
pub fn truncate(expr: &Atom, k: i64, keep: &dyn Fn(i64, i64) -> bool, eta: Symbol) -> Atom {
    let keys = eta_keys(&BTreeMap::from([(k, expr.clone())]), eta);
    let x = Atom::var(eta);
    let mut out = Atom::num(0);
    for ((r, kk), c) in keys {
        if keep(r, kk) {
            out += c * x.pow(Atom::num(r));
        }
    }
    out.expand()
}

/// A copy of `c` in which every marked stratum of order `l` is truncated key
/// by key with `keep(r, k)`.
pub fn truncate_marked(c: &Data, l: i64, keep: &dyn Fn(i64, i64) -> bool, eta: Symbol) -> Data {
    c.iter()
        .map(|(s, kd)| {
            if s.b.is_some() && s.l == l {
                (
                    s.clone(),
                    kd.iter()
                        .map(|(k, v)| (*k, truncate(v, *k, keep, eta)))
                        .collect(),
                )
            } else {
                (s.clone(), kd.clone())
            }
        })
        .collect()
}

/// `(r, k) -> predicted - computed`, the non-zero differences only (values,
/// not texts); with `keep` only the keys inside that window.
pub fn compare_keys(
    pred: &BTreeMap<(i64, i64), Atom>,
    comp: &BTreeMap<(i64, i64), Atom>,
    keep: Option<&dyn Fn(i64, i64) -> bool>,
) -> BTreeMap<(i64, i64), Atom> {
    let keys: BTreeSet<&(i64, i64)> = pred.keys().chain(comp.keys()).collect();
    let mut out = BTreeMap::new();
    for rk in keys {
        if let Some(keep) = keep
            && !keep(rk.0, rk.1)
        {
            continue;
        }
        let a = pred.get(rk).cloned().unwrap_or_else(|| Atom::num(0));
        let b = comp.get(rk).cloned().unwrap_or_else(|| Atom::num(0));
        let d = (a - b).expand();
        if !d.is_zero() {
            out.insert(*rk, d);
        }
    }
    out
}

/// The diagonal (`eta = eps`) pole coefficients `sum_{k-r=j} c[r,k]`, `j >= 1`,
/// of a key map, each key projected with `project` (e.g. on `W`).
pub fn diagonal_poles(
    keys: &BTreeMap<(i64, i64), Atom>,
    project: &dyn Fn(&Atom) -> Atom,
) -> BTreeMap<i64, Atom> {
    let mut out: BTreeMap<i64, Atom> = BTreeMap::new();
    for ((r, k), v) in keys {
        if r < k {
            let e = out.entry(k - r).or_insert_with(|| Atom::num(0));
            *e = (e.clone() + project(v)).expand();
        }
    }
    out
}

/// The ghost-number-1 link (`pole_identity_higher`): `sum_{k-r=j}
/// P_W(c1[r,k]) + [V_T]_{eps^-j} = 0` for `j >= jmin`, with `T^(l) = b_d
/// deltaS^(l) + [S_q(C)]^(l)`. For `j >= 2` every key on the left is a
/// predicted key and the tree side is `b_d` of the predicted higher poles of
/// `deltaS^(l)` plus the `S_q` products of lower orders: a relation among
/// lower-order data and the order-`l` insertion sums. `project` is REQUIRED
/// (the predicted keys are generic-`V` keys whose `V_r` part is not on the
/// tree side); the identity is right only for keys without a `V_r`
/// component. Returns the non-zero residuals.
pub fn pole_identity_higher(
    c1_keys: &BTreeMap<(i64, i64), Atom>,
    tree_poles: &BTreeMap<i64, Atom>,
    project: &dyn Fn(&Atom) -> Atom,
    jmin: i64,
) -> BTreeMap<i64, Atom> {
    let d = diagonal_poles(c1_keys, project);
    let js: BTreeSet<&i64> = d.keys().chain(tree_poles.keys()).collect();
    let mut out = BTreeMap::new();
    for j in js {
        if *j < jmin {
            continue;
        }
        let a = d.get(j).cloned().unwrap_or_else(|| Atom::num(0));
        let b = tree_poles.get(j).cloned().unwrap_or_else(|| Atom::num(0));
        let r = (a + b).expand();
        if !r.is_zero() {
            out.insert(*j, r);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::{atom::Atom, parser::ParseSettings};

    fn p(s: &str) -> Atom {
        Atom::parse(s, "c7test", ParseSettings::symbolica()).unwrap()
    }

    fn st(c: &str, g: i64, l: i64, m: i64, b: Option<&str>) -> Stratum {
        Stratum {
            class: Some(c.into()),
            g,
            l,
            m,
            w: vec![0],
            b: b.map(Into::into),
        }
    }

    /// The specification's self-test (two classes, the class index decides).
    #[test]
    fn selftest_of_the_specification() {
        let eta = symbolica::symbol!("c7test::eta");
        let (x1, x2, y1) = (p("1 + 2*eta"), p("3 - eta^2"), p("5*eta"));
        let bt: Residues = BTreeMap::from([
            ("bA".to_owned(), (st("A", 0, 1, 1, None), x1.clone())),
            ("bV".to_owned(), (st("V", 0, 1, 1, None), x2.clone())),
        ]);
        let mut c: Data = BTreeMap::new();
        c.insert(st("A", 0, 1, 1, None), BTreeMap::from([(1, x1.clone())]));
        c.insert(st("V", 0, 1, 1, None), BTreeMap::from([(1, x2.clone())]));
        c.insert(
            st("A", 0, 2, 1, Some("bA")),
            BTreeMap::from([(1, Atom::num(7) * &x1)]),
        );
        c.insert(
            st("A", 0, 2, 1, Some("bV")),
            BTreeMap::from([(1, Atom::num(11) * &x2)]),
        );
        c.insert(
            st("V", 0, 2, 1, Some("bA")),
            BTreeMap::from([(1, Atom::num(13) * &y1)]),
        );
        c.insert(
            st("A", 0, 2, 2, None),
            BTreeMap::from([(
                2,
                (-(Atom::num(7) * &x1 + Atom::num(11) * &x2) / Atom::num(2)).expand(),
            )]),
        );
        c.insert(
            st("V", 0, 2, 2, None),
            BTreeMap::from([(2, (-(Atom::num(13) * &y1) / Atom::num(2)).expand())]),
        );
        for cl in ["A", "V"] {
            let s = st(cl, 0, 2, 2, None);
            let (lhs, rhs) = stratum_check(&c, &bt, &s, 2, &loop_grade);
            assert!((lhs - rhs).expand().is_zero(), "{cl}");
            let pred = predict_class(&c, &bt, 0, 2, 2, &loop_grade, Some(cl));
            assert!((pred - &c[&s][&2]).expand().is_zero(), "{cl}");
            let var = predict_variant(&c, &bt, 0, 2, 2, Variant::Correct, Some(cl), None);
            assert!((var - &c[&s][&2]).expand().is_zero(), "{cl}");
        }
        // mislabelled insertion stratum: detected in both classes
        let mut bad = c.clone();
        let moved = bad.remove(&st("A", 0, 2, 1, Some("bV"))).unwrap();
        bad.insert(st("V", 0, 2, 1, Some("bV")), moved);
        for cl in ["A", "V"] {
            let s = st(cl, 0, 2, 2, None);
            let pred = predict_class(&bad, &bt, 0, 2, 2, &loop_grade, Some(cl));
            assert!(!(pred - &c[&s][&2]).expand().is_zero(), "{cl}");
        }
        // windows
        let keep = in_insertion_window(3, 3);
        let tr = truncate(&p("1 + eta + eta^2 + eta^3"), 1, &keep, eta);
        assert!((tr - p("1 + eta + eta^2")).expand().is_zero());
        assert!(in_target_window(3, 3)(3, 3) && !in_target_window(3, 3)(4, 3));
        assert!(in_residue_window(3, 1)(3) && !in_residue_window(3, 1)(4));
        // the pole identity needs the projection
        let qr = symbolica::symbol!("c7test::qr");
        let keys = BTreeMap::from([((0, 2), p("1 + qr")), ((0, 1), Atom::num(3))]);
        let tree = BTreeMap::from([(2, Atom::num(-1))]);
        let proj = move |e: &Atom| {
            e.replace(Atom::var(qr).to_pattern())
                .with(Atom::num(0).to_pattern())
                .expand()
        };
        assert!(pole_identity_higher(&keys, &tree, &proj, 2).is_empty());
        assert!(!pole_identity_higher(&keys, &tree, &|e: &Atom| e.clone(), 2).is_empty());
    }
}

/// What C7 was evaluated on.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum C7Data {
    /// An exact toy fixture of the derivation (named): C7 is a gate there.
    ExactToyFixture(String),
    /// Standard-Model classes (named): C7 is a diagnostic only.
    StandardModel(String),
}

/// The result of C7 on one class and pole order ([`check_class`]).
#[derive(Clone, Debug)]
pub struct C7Verdict {
    /// The data.
    pub data: C7Data,
    /// `(r, k + 1) -> predicted - computed` in the window, non-zero only.
    pub residuals: BTreeMap<(i64, i64), Atom>,
    /// Why nothing was compared (`kp1 < 2`, no computed stratum of the class
    /// at this pole order, a blank data name): such a verdict never holds.
    pub vacuous: Option<String>,
}

impl C7Verdict {
    /// True if something was compared and no residual is left.
    pub fn holds(&self) -> bool {
        self.vacuous.is_none() && self.residuals.is_empty()
    }

    /// The verdict as a certificate: only on an exact toy fixture and only if
    /// it holds.
    ///
    /// # Errors
    ///
    /// On Standard-Model data always (C7 is a diagnostic there, never a
    /// certificate); on a toy fixture when a residual is left.
    pub fn certificate(&self) -> Result<(), String> {
        if let Some(why) = &self.vacuous {
            return Err(format!("C7 compared nothing ({why}): no certificate"));
        }
        match &self.data {
            C7Data::StandardModel(name) => Err(format!(
                "C7 on the Standard-Model data {name} is a diagnostic, never a certificate (GENERAL_BOOKKEEPING 2.9 C7)"
            )),
            C7Data::ExactToyFixture(name) if !self.holds() => Err(format!(
                "C7 fails on the toy fixture {name}: {:?}",
                self.residuals.keys().collect::<Vec<_>>()
            )),
            C7Data::ExactToyFixture(_) => Ok(()),
        }
    }
}

/// C7 for one class (`cls`, ghost number `g`, order `l`) and pole order
/// `kp1 >= 2`: the predicted class keys against the computed ones (the sum of
/// the unmarked strata), in the window `keep` if given.
#[allow(clippy::too_many_arguments)]
pub fn check_class(
    c: &Data,
    bt: &Residues,
    g: i64,
    l: i64,
    kp1: i64,
    cls: Option<&str>,
    eta: Symbol,
    keep: Option<&dyn Fn(i64, i64) -> bool>,
    data: C7Data,
) -> C7Verdict {
    let name = match &data {
        C7Data::ExactToyFixture(n) | C7Data::StandardModel(n) => n.clone(),
    };
    if kp1 < 2 || name.trim().is_empty() {
        return C7Verdict {
            data,
            residuals: BTreeMap::new(),
            vacuous: Some(if kp1 < 2 {
                format!("pole order {kp1} < 2: C7 relates the higher poles only")
            } else {
                "the data have no name".to_owned()
            }),
        };
    }
    let pred = predict_class(c, bt, g, l, kp1, &loop_grade, cls);
    let want = cls.map(str::to_owned);
    let mut comp = Atom::num(0);
    let mut found = 0usize;
    for (s, kd) in c {
        if s.class == want
            && s.g == g
            && s.l == l
            && s.b.is_none()
            && let Some(x) = kd.get(&kp1)
        {
            comp += x;
            found += 1;
        }
    }
    if found == 0 {
        return C7Verdict {
            data,
            residuals: BTreeMap::new(),
            vacuous: Some(format!(
                "no computed unmarked stratum of class {cls:?} (g = {g}, l = {l}) at eps^-{kp1}"
            )),
        };
    }
    let residuals = compare_keys(
        &eta_keys(&BTreeMap::from([(kp1, pred)]), eta),
        &eta_keys(&BTreeMap::from([(kp1, comp)]), eta),
        keep,
    );
    C7Verdict {
        data,
        residuals,
        vacuous: None,
    }
}

/// The finite read-off `sum_{r = k >= 1} c[r, k]` of a key map, each key
/// projected (bookkeeping B's `X` before the tree part).
pub fn diagonal_finite(keys: &BTreeMap<(i64, i64), Atom>, project: &dyn Fn(&Atom) -> Atom) -> Atom {
    let mut out = Atom::num(0);
    for ((r, k), v) in keys {
        if r == k && *k >= 1 {
            out += project(v);
        }
    }
    out.expand()
}
