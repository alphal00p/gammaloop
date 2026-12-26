//! The reducer: products built left to right directly on the basis.
//!
//! One term is reduced as follows.
//!
//! 1. Symbolic contractions first (identities in `d` dimensions, no split): a
//!    metric contracted with anything is substituted (`g^{ab} X_b = X^a`, the
//!    space of the result the intersection of both, a barred-hatted meeting is
//!    zero), a metric trace is `4`, `dh` or `4 + dh`, a momentum contracted with
//!    a gamma is a slash, two contracted momenta a scalar product, an index
//!    contracted with `eps` is barred.
//! 2. Every Dirac line is multiplied left to right on `E(S, T)`: `S` a bitmask of
//!    the barred directions, `T` the sorted hatted slots, the states of all
//!    lines and the bosonic factors in ONE map that merges equal states after
//!    every factor (nothing is enumerated per space assignment). A full gamma
//!    with an index label branches into its barred components and its hatted
//!    slot only while the label is open; a contracted pair of gammas on one line
//!    that no other pair crosses is applied in closed form to the product it
//!    encloses: `gamma^a E(S, T) gamma_a = (-1)^(|S| + |T|) ((4 - 2|S|) + (dh -
//!    2|T|)) E(S, T)` (barred part, hatted part; one of them for a barred or
//!    hatted pair).
//! 3. The bosonic factors left (open indices, `eps`, scalar products), then the
//!    canonical key.
//!
//! States are integer coded: labels and momenta are numbered in the order of
//! their names, so that sorted codes are sorted [`Slot`]s.

use std::cell::Cell;
use std::collections::{BTreeMap, HashMap};
use std::hash::{BuildHasherDefault, Hasher};
use std::sync::atomic::{AtomicUsize, Ordering};

use super::{
    BarFactor, Bosonic, C, Coordinates, Dirac, HatFactor, Key, Poly, ReduceError, Slot, Space,
    Term, Whole, canon_cross, eta,
};

/// A small multiplicative hasher (the states are short integer vectors).
#[derive(Default)]
struct Fx(u64);

impl Hasher for Fx {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for b in bytes {
            self.0 =
                (self.0.rotate_left(5) ^ u64::from(*b)).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
        }
    }
    fn write_u8(&mut self, i: u8) {
        self.0 = (self.0.rotate_left(5) ^ u64::from(i)).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
    fn write_u16(&mut self, i: u16) {
        self.0 = (self.0.rotate_left(5) ^ u64::from(i)).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
    fn write_usize(&mut self, i: usize) {
        self.0 = (self.0.rotate_left(5) ^ i as u64).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
}

type Map = HashMap<St, Poly, BuildHasherDefault<Fx>>;

/// The code of a momentum slot (labels are below it).
const MOM: u16 = 0x8000;
/// An unassigned label.
const UNSET: u8 = 0xff;
/// A label in the hatted space.
const HAT: u8 = 4;

/// A hatted bosonic factor: kind (0 dot, 1 metric, 2 momentum) and two codes.
type Hf = (u8, u16, u16);

/// One state: per line the barred bitmask and the hatted slots; the label
/// assignments; the barred component monomial (`mom * 4 + component`, sorted);
/// the hatted bosonic factors (sorted).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct St {
    s: Vec<u8>,
    t: Vec<Vec<u16>>,
    asg: Vec<u8>,
    bm: Vec<u16>,
    hm: Vec<Hf>,
}

/// How a label occurrence is met in the order of processing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Occ {
    /// The only occurrence (an open index).
    Open,
    /// The first of two.
    First,
    /// The second of two (contracted).
    Second,
}

/// One factor of a line, ready to process.
#[derive(Clone, Debug)]
enum Ev {
    /// A gamma with an index label.
    Lab(Space, u16, Occ),
    /// A slash (momentum code).
    Slash(Space, u16),
    G5,
    Proj(bool),
    /// A contracted pair in closed form around its inner product.
    Pair(Space, Vec<Ev>),
}

/// A bosonic factor left after the contractions, ready to process.
#[derive(Clone, Debug)]
enum Bev {
    Metric(Space, (u16, Occ), (u16, Occ)),
    Mom(Space, u16, (u16, Occ)),
    Dot(Space, u16, u16),
    Eps([(u16, Occ); 4]),
}

fn meet(a: Space, b: Space) -> Option<Space> {
    match (a, b) {
        (Space::Full, x) | (x, Space::Full) => Some(x),
        (x, y) if x == y => Some(x),
        _ => None,
    }
}

/// The largest state map of this process (for the timing records).
static PEAK_STATES: AtomicUsize = AtomicUsize::new(0);

thread_local! {
    /// The limit of the products of one step on this thread
    /// ([`super::MAX_STEP_PRODUCTS`] unless a test sets another).
    static STATE_LIMIT: Cell<usize> = const { Cell::new(super::MAX_STEP_PRODUCTS) };
}

pub(super) fn peak_states() -> usize {
    PEAK_STATES.load(Ordering::Relaxed)
}

pub(super) fn with_state_limit<R>(limit: usize, f: impl FnOnce() -> R) -> R {
    let old = STATE_LIMIT.with(|c| c.replace(limit));
    let r = f();
    STATE_LIMIT.with(|c| c.set(old));
    r
}

/// The state map after a step: its size recorded (the timing records). The
/// bound is [`before_step`], tested before the step; the map can never hold
/// more states than the products counted there, so the check here is only a
/// backstop against a miscount (it refuses, never passes).
fn guard(m: Map) -> Result<Map, ReduceError> {
    let n = m.len();
    PEAK_STATES.fetch_max(n, Ordering::Relaxed);
    let limit = STATE_LIMIT.with(Cell::get);
    if n > limit {
        return Err(ReduceError::TooLarge {
            what: "states of one step (a miscount of its products)",
            size: n,
            limit,
        });
    }
    Ok(m)
}

/// The options of one label occurrence (`opts` counted without building them):
/// (barred options, a hatted option).
fn n_opts(asg: &[u8], c: u16, sp: Space, occ: Occ) -> (usize, bool) {
    let (v, n) = opt_values(asg, c, sp, occ);
    let hat = v[..n].contains(&HAT);
    (n - usize::from(hat), hat)
}

/// The values one label occurrence can take (`opts` without building the
/// assignments): barred `0..4` and/or `HAT`.
fn opt_values(asg: &[u8], c: u16, sp: Space, occ: Occ) -> ([u8; 5], usize) {
    let mut out = [0u8; 5];
    let mut n = 0;
    match occ {
        Occ::Open | Occ::First => {
            if sp != Space::Hat {
                for v in 0..4u8 {
                    out[n] = v;
                    n += 1;
                }
            }
            if sp != Space::Bar {
                out[n] = HAT;
                n += 1;
            }
        }
        Occ::Second => {
            let v = asg[usize::from(c)];
            let ok = match sp {
                Space::Bar => v < HAT,
                Space::Hat => v == HAT,
                Space::Full => true,
            };
            if ok {
                out[0] = v;
                n = 1;
            }
        }
    }
    (out, n)
}

/// The products `hat_mul_antisym` forms for `n` antisymmetrised hatted slots
/// on a line that holds `k` (counted before `normalize` drops any).
fn antisym_products(k: usize, n: usize, memo: &mut HashMap<(usize, usize), usize>) -> usize {
    if n == 0 {
        return 1;
    }
    if let Some(x) = memo.get(&(k, n)) {
        return *x;
    }
    // hat_mul: one product with k + 1 slots and k with k - 1, each followed by
    // the rest; plus the n - 1 contractions of the first slot with the rest
    let mut x = antisym_products(k + 1, n - 1, memo);
    if k > 0 {
        x = x.saturating_add(k.saturating_mul(antisym_products(k - 1, n - 1, memo)));
    }
    if n >= 2 {
        x = x.saturating_add((n - 1).saturating_mul(antisym_products(k, n - 2, memo)));
    }
    memo.insert((k, n), x);
    x
}

/// The products one step of a word forms, counted exactly as `run_word` forms
/// them (before `normalize`), before the step: the new map holds at most this
/// many states, and the step's time is proportional to it. A contracted pair
/// is counted on its inner result (in `run_word`).
fn word_products(m: &Map, li: usize, e: &Ev) -> usize {
    let mut total = 0usize;
    for st in m.keys() {
        let k = st.t[li].len();
        let b = match e {
            Ev::Lab(sp, c, occ) => {
                let (bar, hat) = n_opts(&st.asg, *c, *sp, *occ);
                bar + if hat { 1 + k } else { 0 }
            }
            Ev::Slash(sp, _) => {
                (if *sp == Space::Hat { 0 } else { 4 }) + if *sp == Space::Bar { 0 } else { 1 + k }
            }
            Ev::G5 => 1,
            Ev::Proj(_) => 2,
            Ev::Pair(..) => 0,
        };
        total = total.saturating_add(b);
    }
    total
}

/// The products one bosonic factor forms, counted exactly as `run_bosonic`
/// forms them (before `normalize`), before the step.
fn bosonic_products(m: &Map, b: &Bev) -> usize {
    let mut total = 0usize;
    for st in m.keys() {
        let x = match b {
            Bev::Metric(sp, (a, oa), (c, oc)) => {
                let (va, na) = opt_values(&st.asg, *a, *sp, *oa);
                let mut x = 0usize;
                for v1 in &va[..na] {
                    // the second slot after the first is assigned (a trace: the same label)
                    let mut asg = st.asg.clone();
                    asg[usize::from(*a)] = *v1;
                    let (vc, nc) = opt_values(&asg, *c, *sp, *oc);
                    x += vc[..nc]
                        .iter()
                        .filter(|v2| (*v1 < HAT && **v2 == *v1) || (*v1 == HAT && **v2 == HAT))
                        .count();
                }
                x
            }
            Bev::Mom(sp, _, (l, ol)) => opt_values(&st.asg, *l, *sp, *ol).1,
            Bev::Dot(sp, _, _) => {
                (if *sp == Space::Hat { 0 } else { 4 }) + usize::from(*sp != Space::Bar)
            }
            Bev::Eps(ls) => {
                // distinct barred values on the four slots: the fixed ones must differ,
                // the free ones take the values left
                let mut fixed: Vec<u8> = Vec::new();
                let mut free = 0usize;
                let mut ok = true;
                for (c, o) in ls {
                    let (v, n) = opt_values(&st.asg, *c, Space::Bar, *o);
                    match (o, n) {
                        (Occ::Second, 1) => fixed.push(v[0]),
                        (Occ::Second, _) => ok = false,
                        _ => free += 1,
                    }
                }
                fixed.sort_unstable();
                let distinct = fixed.windows(2).all(|w| w[0] != w[1]);
                if ok && distinct {
                    let left = 4 - fixed.len();
                    (0..free).map(|j| left.saturating_sub(j)).product()
                } else {
                    0
                }
            }
        };
        total = total.saturating_add(x);
    }
    total
}

/// The size guard of a term's reduction, tested BEFORE a step: the products
/// the step would form (the states of its new map are at most that many, and
/// its time is proportional to it). Above the limit the term is refused by
/// name and nothing is grown.
fn before_step(products: usize) -> Result<(), ReduceError> {
    let limit = STATE_LIMIT.with(Cell::get);
    if products > limit {
        return Err(ReduceError::TooLarge {
            what: "products of one step",
            size: products,
            limit,
        });
    }
    Ok(())
}

fn add_to(m: &mut Map, k: St, v: Poly) {
    if v.is_zero() {
        return;
    }
    match m.get_mut(&k) {
        Some(e) => {
            e.add_assign(&v);
            if e.is_zero() {
                m.remove(&k);
            }
        }
        None => {
            m.insert(k, v);
        }
    }
}

fn dh_times(p: &Poly) -> Poly {
    Poly(p.0.iter().map(|(k, v)| (k + 1, v.clone())).collect())
}

fn neg(p: &Poly) -> Poly {
    p.scale(&C::int(-1))
}

// ------------------------------------------------------------------------------------------ step 1

/// Where a label occurs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Place {
    Gamma(usize, usize),
    Metric(usize, usize),
    Mom(usize),
    Eps(usize, usize),
}

fn places(t: &Term) -> BTreeMap<String, Vec<Place>> {
    let mut occ: BTreeMap<String, Vec<Place>> = BTreeMap::new();
    for (li, line) in t.lines.iter().enumerate() {
        for (fi, f) in line.iter().enumerate() {
            if let Dirac::Gamma(_, Slot::Index(l)) = f {
                occ.entry(l.clone()).or_default().push(Place::Gamma(li, fi));
            }
        }
    }
    for (bi, f) in t.bosonic.iter().enumerate() {
        match f {
            Bosonic::Metric(_, a, b) => {
                occ.entry(a.clone()).or_default().push(Place::Metric(bi, 0));
                occ.entry(b.clone()).or_default().push(Place::Metric(bi, 1));
            }
            Bosonic::Mom(_, _, l) => occ.entry(l.clone()).or_default().push(Place::Mom(bi)),
            Bosonic::Eps(ls) => {
                for (k, l) in ls.iter().enumerate() {
                    occ.entry(l.clone()).or_default().push(Place::Eps(bi, k));
                }
            }
            _ => {}
        }
    }
    occ
}

/// The space of a place.
fn space_at(t: &Term, p: Place) -> Space {
    match p {
        Place::Gamma(li, fi) => match &t.lines[li][fi] {
            Dirac::Gamma(sp, _) => *sp,
            _ => unreachable!("a gamma"),
        },
        Place::Metric(bi, _) | Place::Mom(bi) => match &t.bosonic[bi] {
            Bosonic::Metric(sp, ..) | Bosonic::Mom(sp, ..) => *sp,
            _ => unreachable!("a metric or a momentum"),
        },
        Place::Eps(..) => Space::Bar,
    }
}

/// Puts label `new` with space `sp` (intersected) at place `p`; `false` for a zero.
fn relabel(t: &mut Term, p: Place, new: &str, sp: Space) -> bool {
    let Some(m) = meet(space_at(t, p), sp) else {
        return false;
    };
    match p {
        Place::Gamma(li, fi) => t.lines[li][fi] = Dirac::Gamma(m, Slot::Index(new.to_owned())),
        Place::Metric(bi, k) => {
            if let Bosonic::Metric(_, a, b) = &t.bosonic[bi] {
                let (a, b) = if k == 0 {
                    (new.to_owned(), b.clone())
                } else {
                    (a.clone(), new.to_owned())
                };
                t.bosonic[bi] = Bosonic::Metric(m, a, b);
            }
        }
        Place::Mom(bi) => {
            if let Bosonic::Mom(_, q, _) = &t.bosonic[bi] {
                t.bosonic[bi] = Bosonic::Mom(m, q.clone(), new.to_owned());
            }
        }
        Place::Eps(bi, k) => {
            if let Bosonic::Eps(ls) = &mut t.bosonic[bi] {
                ls[k] = new.to_owned();
            }
        }
    }
    true
}

/// Step 1 on one term: the terms after every symbolic contraction (a full
/// metric trace gives two).
fn contract(t: Term) -> Vec<Term> {
    let mut t = t;
    'outer: loop {
        let occ = places(&t);
        for bi in 0..t.bosonic.len() {
            match t.bosonic[bi].clone() {
                Bosonic::Metric(sp, a, b) if a == b => {
                    t.bosonic.remove(bi);
                    match sp {
                        Space::Bar => t.coef = t.coef.scale(4),
                        Space::Hat => t.bosonic.push(Bosonic::Dh),
                        Space::Full => {
                            let mut t4 = t.clone();
                            t4.coef = t4.coef.scale(4);
                            t.bosonic.push(Bosonic::Dh);
                            let mut out = contract(t4);
                            out.extend(contract(t));
                            return out;
                        }
                    }
                    continue 'outer;
                }
                Bosonic::Metric(sp, a, b) => {
                    for (k, (lab, other)) in [(&a, &b), (&b, &a)].into_iter().enumerate() {
                        let Some(x) = occ[lab]
                            .iter()
                            .copied()
                            .find(|p| *p != Place::Metric(bi, k))
                        else {
                            continue;
                        };
                        if matches!(x, Place::Metric(bj, _) if bj == bi) {
                            unreachable!("a == b handled above");
                        }
                        let ok = relabel(&mut t, x, other, sp);
                        t.bosonic.remove(bi);
                        if !ok {
                            return Vec::new();
                        }
                        continue 'outer;
                    }
                }
                Bosonic::Mom(sp, p, l) => {
                    let Some(x) = occ[&l].iter().copied().find(|q| *q != Place::Mom(bi)) else {
                        continue;
                    };
                    match x {
                        Place::Gamma(li, fi) => {
                            let Some(m) = meet(sp, space_at(&t, x)) else {
                                return Vec::new();
                            };
                            t.lines[li][fi] = Dirac::Gamma(m, Slot::Mom(p));
                            t.bosonic.remove(bi);
                            continue 'outer;
                        }
                        Place::Mom(bj) => {
                            let Bosonic::Mom(sp2, q, _) = t.bosonic[bj].clone() else {
                                unreachable!("a momentum");
                            };
                            let Some(m) = meet(sp, sp2) else {
                                return Vec::new();
                            };
                            let (hi, lo) = if bi > bj { (bi, bj) } else { (bj, bi) };
                            t.bosonic.remove(hi);
                            t.bosonic.remove(lo);
                            t.bosonic.push(Bosonic::Dot(m, p, q));
                            continue 'outer;
                        }
                        Place::Eps(..) if sp != Space::Bar => {
                            if sp == Space::Hat {
                                return Vec::new();
                            }
                            t.bosonic[bi] = Bosonic::Mom(Space::Bar, p, l);
                            continue 'outer;
                        }
                        _ => {}
                    }
                }
                _ => {}
            }
        }
        // gammas contracted with eps are barred
        for ps in occ.values() {
            if ps.len() == 2 && ps.iter().any(|p| matches!(p, Place::Eps(..))) {
                for p in ps {
                    if let Place::Gamma(li, fi) = *p
                        && let Dirac::Gamma(sp, s) = t.lines[li][fi].clone()
                        && sp != Space::Bar
                    {
                        if sp == Space::Hat {
                            return Vec::new();
                        }
                        t.lines[li][fi] = Dirac::Gamma(Space::Bar, s);
                    }
                }
            }
        }
        return vec![t];
    }
}

// ------------------------------------------------------------------------------------------ the term

struct Names {
    labels: Vec<String>,
    moms: Vec<String>,
}

impl Names {
    fn lab(&self, l: &str) -> u16 {
        u16::try_from(
            self.labels
                .binary_search_by(|x| x.as_str().cmp(l))
                .expect("a label"),
        )
        .expect("fewer labels")
    }
    fn mom(&self, m: &str) -> u16 {
        MOM | u16::try_from(
            self.moms
                .binary_search_by(|x| x.as_str().cmp(m))
                .expect("a momentum"),
        )
        .expect("fewer momenta")
    }
    fn slot(&self, c: u16) -> Slot {
        if c & MOM != 0 {
            Slot::Mom(self.moms[usize::from(c & !MOM)].clone())
        } else {
            Slot::Index(self.labels[usize::from(c)].clone())
        }
    }
    fn name(&self, c: u16) -> String {
        match self.slot(c) {
            Slot::Index(s) | Slot::Mom(s) => s,
        }
    }
}

/// The reductions of the Lorentz and Dirac part of the terms met so far
/// (dummy labels renamed): terms that differ only in their coefficient, their
/// named scalars (colour, couplings) and the names of their dummy labels are
/// reduced once.
/// The memo key: lines, bosonic factors, the split flag, the trace lines.
type MemoKey = (Vec<Vec<Dirac>>, Vec<Bosonic>, bool, Option<usize>);

#[derive(Default)]
pub(super) struct Memo {
    map: HashMap<MemoKey, Vec<(Key, Poly)>>,
    /// the coordinates held in `map` (bounded by [`MEMO_COORDINATES`])
    held: usize,
    /// the size limit of the result (`None`: none); tested at every key added
    pub(super) max_out: Option<usize>,
}

/// The coordinates the memo of one reduction holds at most: a term shape
/// with more is used once and not kept, and the memo is emptied before it
/// would grow past the limit (slower, never larger; no refusal).
const MEMO_COORDINATES: usize = 1 << 20;

/// Renames every contracted label by its first appearance (lines, then bosonic factors).
fn rename_dummies(t: &mut Term) {
    let occ = places(t);
    let mut order: Vec<(Place, &String)> = occ
        .iter()
        .filter(|(_, ps)| ps.len() == 2)
        .map(|(l, ps)| (ps[0], l))
        .collect();
    let rank = |p: &Place| match *p {
        Place::Gamma(li, fi) => (0, li, fi),
        Place::Metric(bi, k) | Place::Eps(bi, k) => (1, bi, k),
        Place::Mom(bi) => (1, bi, 0),
    };
    order.sort_by_key(|(p, _)| rank(p));
    let ren: BTreeMap<String, String> = order
        .iter()
        .enumerate()
        .map(|(i, (_, l))| ((*l).clone(), format!("\u{2}{i:03}")))
        .collect();
    if ren.is_empty() {
        return;
    }
    let r = |l: &mut String| {
        if let Some(n) = ren.get(l) {
            *l = n.clone();
        }
    };
    for line in &mut t.lines {
        for f in line {
            if let Dirac::Gamma(_, Slot::Index(l)) = f {
                r(l);
            }
        }
    }
    for f in &mut t.bosonic {
        match f {
            Bosonic::Metric(_, a, b) => {
                r(a);
                r(b);
            }
            Bosonic::Mom(_, _, l) => r(l),
            Bosonic::Eps(ls) => ls.iter_mut().for_each(r),
            _ => {}
        }
    }
}

/// The reduction of one term, added to `out`. With `traces = Some(n)`, the
/// lines from `n` on are traces: only `E(0, 0)` has a trace (`4`), and the keys
/// keep the first `n` lines.
pub(super) fn reduce_term(
    t: &Term,
    split_bosonic: bool,
    traces: Option<usize>,
    memo: &mut Memo,
    out: &mut Coordinates,
) -> Result<(), ReduceError> {
    for (l, ps) in places(t) {
        if ps.len() > 2 {
            return Err(ReduceError::Label {
                label: l,
                count: ps.len(),
            });
        }
    }
    for t in contract(t.clone()) {
        // a label summed between a barred and a hatted place: the term is zero
        // (orthogonal subspaces), decided before any enumeration (across
        // lines, traces and bosonic factors alike)
        if places(&t)
            .values()
            .any(|ps| ps.len() == 2 && meet(space_at(&t, ps[0]), space_at(&t, ps[1])).is_none())
        {
            continue;
        }
        // the named scalars, dh and the coefficient apart
        let mut opaque: Vec<Whole> = Vec::new();
        let mut coef = Poly::constant(t.coef.clone());
        let mut lor = Term {
            coef: C::int(1),
            lines: t.lines,
            bosonic: Vec::new(),
        };
        for f in t.bosonic {
            match f {
                Bosonic::Opaque(s) => opaque.push(Whole::Opaque(s)),
                Bosonic::Dh => coef = dh_times(&coef),
                other => lor.bosonic.push(other),
            }
        }
        lor.bosonic.sort();
        rename_dummies(&mut lor);
        lor.bosonic.sort();
        let mkey = (lor.lines, lor.bosonic, split_bosonic, traces);
        let mut local: Option<Vec<(Key, Poly)>> = None;
        if !memo.map.contains_key(&mkey) {
            let one = Term {
                coef: C::int(1),
                lines: mkey.0.clone(),
                bosonic: mkey.1.clone(),
            };
            let mut c = Coordinates::default();
            reduce_contracted(&one, split_bosonic, &mut c)?;
            let coords: Vec<(Key, Poly)> = match traces {
                None => c.0.into_iter().collect(),
                Some(nopen) => {
                    c.0.into_iter()
                        .filter(|(k, _)| {
                            k.lines[nopen..]
                                .iter()
                                .all(|(s, t)| s.is_empty() && t.is_empty())
                        })
                        .map(|(mut k, v)| {
                            let ntr = k.lines.len() - nopen;
                            k.lines.truncate(nopen);
                            let mut v = v;
                            for _ in 0..ntr {
                                v = v.scale(&C::int(4));
                            }
                            (k, v)
                        })
                        .collect()
                }
            };
            if coords.len() > MEMO_COORDINATES {
                local = Some(coords);
            } else {
                if memo.held + coords.len() > MEMO_COORDINATES {
                    memo.map.clear();
                    memo.held = 0;
                }
                memo.held += coords.len();
                memo.map.insert(mkey.clone(), coords);
            }
        }
        let max_out = memo.max_out;
        let coords = match &local {
            Some(c) => c,
            None => &memo.map[&mkey],
        };
        // the whole factors are those of the term: merged with its named scalars once
        let whole: Option<Vec<Whole>> =
            coords.first().filter(|_| !opaque.is_empty()).map(|(k, _)| {
                let mut w = k.whole.clone();
                w.extend(opaque.iter().cloned());
                w.sort();
                w
            });
        for (k, v) in coords {
            let key = match &whole {
                Some(w) => Key {
                    lines: k.lines.clone(),
                    barred: k.barred.clone(),
                    hatted: k.hatted.clone(),
                    whole: w.clone(),
                },
                None => k.clone(),
            };
            out.add(key, v.mul(&coef));
            // the size of the result, tested as it grows (never above the limit)
            if let Some(limit) = max_out
                && out.0.len() > limit
            {
                return Err(ReduceError::TooLarge {
                    what: "coordinates",
                    size: out.0.len(),
                    limit,
                });
            }
        }
    }
    Ok(())
}

fn reduce_contracted(t: &Term, split: bool, out: &mut Coordinates) -> Result<(), ReduceError> {
    // names
    let mut labels: Vec<String> = places(t).into_keys().collect();
    labels.sort();
    let mut moms: Vec<String> = Vec::new();
    for line in &t.lines {
        for f in line {
            if let Dirac::Gamma(_, Slot::Mom(m)) = f {
                moms.push(m.clone());
            }
        }
    }
    for f in &t.bosonic {
        match f {
            Bosonic::Mom(_, m, _) => moms.push(m.clone()),
            Bosonic::Dot(_, a, b) => moms.extend([a.clone(), b.clone()]),
            _ => {}
        }
    }
    moms.sort();
    moms.dedup();
    let nm = Names { labels, moms };
    let occ = places(t);
    // the whole factors (never split) and the coefficient
    let mut whole: Vec<Whole> = Vec::new();
    let mut coef = Poly::constant(t.coef.clone());
    let mut bos: Vec<&Bosonic> = Vec::new();
    for f in &t.bosonic {
        match f {
            Bosonic::Opaque(s) => whole.push(Whole::Opaque(s.clone())),
            Bosonic::Dh => coef = dh_times(&coef),
            Bosonic::Metric(Space::Full, a, b)
                if !split && occ[a].len() == 1 && occ[b].len() == 1 =>
            {
                whole.push(Whole::Metric(a.clone(), b.clone()));
            }
            Bosonic::Mom(Space::Full, m, l) if !split && occ[l].len() == 1 => {
                whole.push(Whole::Mom(m.clone(), l.clone()));
            }
            Bosonic::Dot(Space::Full, a, b) if !split => {
                let (x, y) = if a <= b { (a, b) } else { (b, a) };
                whole.push(Whole::Dot(x.clone(), y.clone()));
            }
            other => bos.push(other),
        }
    }
    whole.sort();
    // the order of processing: lines (pairs nested), then bosonic factors
    let mut seen: HashMap<u16, usize> = HashMap::new();
    let total = |l: &str| occ[l].len();
    let mut occ_of = |c: u16, n: usize| -> Occ {
        let k = seen.entry(c).or_insert(0);
        *k += 1;
        match (n, *k) {
            (1, _) => Occ::Open,
            (_, 1) => Occ::First,
            _ => Occ::Second,
        }
    };
    let mut lines: Vec<Vec<Ev>> = Vec::new();
    for (li, line) in t.lines.iter().enumerate() {
        // pairs on this line, closed form when no other pair crosses them
        let mut cands: Vec<(usize, usize, Space)> = Vec::new();
        for (l, ps) in &occ {
            if let [Place::Gamma(l1, i), Place::Gamma(l2, j)] = ps[..]
                && l1 == li
                && l2 == li
            {
                let (Dirac::Gamma(s1, _), Dirac::Gamma(s2, _)) = (&line[i], &line[j]) else {
                    unreachable!("gammas")
                };
                let Some(sp) = meet(*s1, *s2) else {
                    return Ok(());
                };
                let _ = l;
                cands.push((i.min(j), i.max(j), sp));
            }
        }
        cands.sort_by_key(|(i, j, _)| j - i);
        let mut pairs: Vec<(usize, usize, Space)> = Vec::new();
        for c in cands {
            if pairs.iter().all(|p| {
                !((c.0 < p.0 && p.0 < c.1 && c.1 < p.1) || (p.0 < c.0 && c.0 < p.1 && p.1 < c.1))
            }) {
                pairs.push(c);
            }
        }
        let opener: BTreeMap<usize, (usize, Space)> =
            pairs.iter().map(|(i, j, s)| (*i, (*j, *s))).collect();
        fn build(
            line: &[Dirac],
            lo: usize,
            hi: usize,
            opener: &BTreeMap<usize, (usize, Space)>,
            nm: &Names,
            occ_of: &mut dyn FnMut(u16, usize) -> Occ,
            total: &dyn Fn(&str) -> usize,
        ) -> Vec<Ev> {
            let mut out = Vec::new();
            let mut i = lo;
            while i < hi {
                if let Some((j, sp)) = opener.get(&i) {
                    out.push(Ev::Pair(
                        *sp,
                        build(line, i + 1, *j, opener, nm, occ_of, total),
                    ));
                    i = j + 1;
                    continue;
                }
                out.push(match &line[i] {
                    Dirac::Gamma(sp, Slot::Index(l)) => {
                        let c = nm.lab(l);
                        Ev::Lab(*sp, c, occ_of(c, total(l)))
                    }
                    Dirac::Gamma(sp, Slot::Mom(m)) => Ev::Slash(*sp, nm.mom(m)),
                    Dirac::Gamma5 => Ev::G5,
                    Dirac::PL => Ev::Proj(false),
                    Dirac::PR => Ev::Proj(true),
                });
                i += 1;
            }
            out
        }
        lines.push(build(
            line,
            0,
            line.len(),
            &opener,
            &nm,
            &mut occ_of,
            &total,
        ));
    }
    let mut bevs: Vec<Bev> = Vec::new();
    for f in bos {
        let mut lab = |l: &String| {
            let c = nm.lab(l);
            (c, occ_of(c, total(l)))
        };
        bevs.push(match f {
            Bosonic::Metric(sp, a, b) => {
                let x = lab(a);
                Bev::Metric(*sp, x, lab(b))
            }
            Bosonic::Mom(sp, m, l) => Bev::Mom(*sp, nm.mom(m), lab(l)),
            Bosonic::Dot(sp, a, b) => Bev::Dot(*sp, nm.mom(a), nm.mom(b)),
            Bosonic::Eps(ls) => {
                let a = lab(&ls[0]);
                let b = lab(&ls[1]);
                let c = lab(&ls[2]);
                Bev::Eps([a, b, c, lab(&ls[3])])
            }
            _ => unreachable!("sorted out above"),
        });
    }
    // run
    let n = t.lines.len();
    let st0 = St {
        s: vec![0; n],
        t: vec![Vec::new(); n],
        asg: vec![UNSET; nm.labels.len()],
        bm: Vec::new(),
        hm: Vec::new(),
    };
    let mut m: Map = Map::default();
    m.insert(st0, coef);
    for (li, evs) in lines.iter().enumerate() {
        m = run_word(m, li, evs)?;
    }
    for b in &bevs {
        m = run_bosonic(m, b)?;
    }
    // keys
    for (st, v) in m {
        let mut ts: Vec<Vec<Slot>> = Vec::with_capacity(n);
        for t in &st.t {
            ts.push(t.iter().map(|c| nm.slot(*c)).collect());
        }
        let (ts2, sign) = canon_cross(&ts);
        let mut barred: Vec<BarFactor> = st
            .bm
            .iter()
            .map(|c| BarFactor::Mom(nm.name(MOM | (c / 4)), (c % 4) as u8))
            .collect();
        for (l, a) in st.asg.iter().enumerate() {
            if *a < HAT {
                barred.push(BarFactor::Index(nm.labels[l].clone(), *a));
            }
        }
        barred.sort();
        let mut hatted: Vec<HatFactor> = st
            .hm
            .iter()
            .map(|(k, a, b)| match k {
                0 => HatFactor::Dot(nm.name(*a), nm.name(*b)),
                1 => HatFactor::Metric(nm.name(*a), nm.name(*b)),
                _ => HatFactor::Mom(nm.name(*a), nm.name(*b)),
            })
            .collect();
        hatted.sort();
        let key = Key {
            lines: st
                .s
                .iter()
                .map(|s| (0..4u8).filter(|v| s & (1 << v) != 0).collect())
                .zip(ts2)
                .collect(),
            barred,
            hatted,
            whole: whole.clone(),
        };
        out.add(key, if sign < 0 { neg(&v) } else { v });
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------ the algebra

/// The options of one label occurrence of space `sp`: (value: component or
/// [`HAT`], the new assignments, the lowering sign).
fn opts(asg: &[u8], c: u16, sp: Space, occ: Occ) -> Vec<(u8, Vec<u8>, i64)> {
    let l = usize::from(c);
    let mut out = Vec::new();
    match occ {
        Occ::Open | Occ::First => {
            if sp != Space::Hat {
                for v in 0..4u8 {
                    let mut a = asg.to_vec();
                    a[l] = v;
                    out.push((v, a, 1));
                }
            }
            if sp != Space::Bar {
                let mut a = asg.to_vec();
                a[l] = HAT;
                out.push((HAT, a, 1));
            }
        }
        Occ::Second => {
            let v = asg[l];
            let ok = match sp {
                Space::Bar => v < HAT,
                Space::Hat => v == HAT,
                Space::Full => true,
            };
            if ok {
                let mut a = asg.to_vec();
                a[l] = UNSET;
                out.push((v, a, if v < HAT { eta(v) } else { 1 }));
            }
        }
    }
    out
}

/// `E(S, T) gammabar^v`: the sign; `S` updated.
fn bar_mul(st: &mut St, li: usize, v: u8) -> i64 {
    let s = st.s[li];
    let larger = (s >> (v + 1)).count_ones() as usize + st.t[li].len();
    let mut sign = if larger % 2 == 1 { -1 } else { 1 };
    if s & (1 << v) != 0 {
        sign *= eta(v);
    }
    st.s[li] = s ^ (1 << v);
    sign
}

fn gfactor(a: u16, b: u16) -> Option<Hf> {
    let (x, y) = if a <= b { (a, b) } else { (b, a) };
    match (x & MOM != 0, y & MOM != 0) {
        (false, false) if x == y => None,
        (false, false) => Some((1, x, y)),
        (true, true) => Some((0, x, y)),
        // a label is below a momentum: (momentum, label)
        _ => Some((2, y, x)),
    }
}

/// A place in a state: (0, line, slot) or (1, factor, side).
type At = (u8, usize, usize);

/// Resolves every label that occurs twice among the hatted slots and factors
/// (a label on two lines stays); `false` for a zero.
fn normalize(st: &mut St, coef: &mut Poly) -> bool {
    loop {
        // occurrences: (code) -> places: T(line, pos) or M(factor, side)
        let mut found: Option<(At, At)> = None;
        let mut first: Vec<(u16, At)> = Vec::new();
        let mut push = |c: u16, p: At| -> Option<(At, At)> {
            if let Some((_, q)) = first.iter().find(|(x, _)| *x == c) {
                return Some((*q, p));
            }
            first.push((c, p));
            None
        };
        'scan: {
            for (fi, f) in st.hm.iter().enumerate() {
                match f.0 {
                    1 => {
                        if let Some(x) = push(f.1, (1, fi, 1)) {
                            found = Some(x);
                            break 'scan;
                        }
                        if let Some(x) = push(f.2, (1, fi, 2)) {
                            found = Some(x);
                            break 'scan;
                        }
                    }
                    2 => {
                        if let Some(x) = push(f.2, (1, fi, 2)) {
                            found = Some(x);
                            break 'scan;
                        }
                    }
                    _ => {}
                }
            }
            for (li, t) in st.t.iter().enumerate() {
                for (si, c) in t.iter().enumerate() {
                    if c & MOM == 0
                        && let Some(x) = push(*c, (0, li, si))
                    {
                        if x.0.0 == 0 && x.1.0 == 0 {
                            if x.0.1 == x.1.1 {
                                return false;
                            }
                            // across two lines: stays
                            continue;
                        }
                        found = Some(x);
                        break 'scan;
                    }
                }
            }
        }
        let Some((x, y)) = found else {
            break;
        };
        let rest = |f: &Hf, side: usize| -> u16 {
            match f.0 {
                1 => {
                    if side == 1 {
                        f.2
                    } else {
                        f.1
                    }
                }
                _ => f.1,
            }
        };
        match (x, y) {
            ((1, fi, b), (0, li, si)) | ((0, li, si), (1, fi, b)) => {
                let r = rest(&st.hm[fi], b);
                st.t[li][si] = r;
                st.hm.remove(fi);
            }
            ((1, f1, b1), (1, f2, b2)) => {
                if f1 == f2 {
                    st.hm.remove(f1);
                    *coef = dh_times(coef);
                } else {
                    let (s1, s2) = (rest(&st.hm[f1], b1), rest(&st.hm[f2], b2));
                    let (hi, lo) = if f1 > f2 { (f1, f2) } else { (f2, f1) };
                    st.hm.remove(hi);
                    st.hm.remove(lo);
                    match gfactor(s1, s2) {
                        None => *coef = dh_times(coef),
                        Some(g) => st.hm.push(g),
                    }
                }
            }
            _ => unreachable!("two slots are handled in the scan"),
        }
    }
    for li in 0..st.t.len() {
        let t = &mut st.t[li];
        let n = t.len();
        let mut swaps = 0;
        for i in 0..n {
            for j in 0..n.saturating_sub(1 + i) {
                if t[j] > t[j + 1] {
                    t.swap(j, j + 1);
                    swaps += 1;
                }
            }
        }
        if t.windows(2).any(|w| w[0] == w[1]) {
            return false;
        }
        if swaps % 2 == 1 {
            *coef = neg(coef);
        }
    }
    st.hm.sort_unstable();
    true
}

/// `E(S, T) gammahat^x` on line `li`, into `out` with coefficient `c`.
fn hat_mul(st: &St, li: usize, x: u16, c: &Poly, out: &mut Map) {
    let k = st.t[li].len();
    let mut ext = st.clone();
    ext.t[li].push(x);
    let mut c0 = c.clone();
    if normalize(&mut ext, &mut c0) {
        add_to(out, ext, c0);
    }
    for i in 0..k {
        let mut s2 = st.clone();
        let ti = s2.t[li].remove(i);
        let mut c1 = if (k - 1 - i) % 2 == 1 {
            neg(c)
        } else {
            c.clone()
        };
        match gfactor(ti, x) {
            None => c1 = dh_times(&c1),
            Some(g) => s2.hm.push(g),
        }
        if normalize(&mut s2, &mut c1) {
            add_to(out, s2, c1);
        }
    }
}

/// `X gammahat^[tp]` on line `li` for one state (`gammahat^[t1 R] = gammahat^t1
/// gammahat^[R] - sum_j (-1)^j ghat^{t1 r_j} gammahat^[R \ r_j]`).
fn hat_mul_antisym(st: &St, c: &Poly, li: usize, tp: &[u16], out: &mut Map) {
    if tp.is_empty() {
        add_to(out, st.clone(), c.clone());
        return;
    }
    let (t1, rest) = (tp[0], &tp[1..]);
    let mut one = Map::default();
    hat_mul(st, li, t1, c, &mut one);
    for (s2, c2) in &one {
        hat_mul_antisym(s2, c2, li, rest, out);
    }
    for j in 0..rest.len() {
        let mut s2 = st.clone();
        let mut c2 = if j % 2 == 0 { neg(c) } else { c.clone() };
        match gfactor(t1, rest[j]) {
            None => c2 = dh_times(&c2),
            Some(g) => s2.hm.push(g),
        }
        if !normalize(&mut s2, &mut c2) {
            continue;
        }
        let mut r: Vec<u16> = rest.to_vec();
        r.remove(j);
        hat_mul_antisym(&s2, &c2, li, &r, out);
    }
}

fn run_word(m: Map, li: usize, evs: &[Ev]) -> Result<Map, ReduceError> {
    let mut m = m;
    for e in evs {
        if !matches!(e, Ev::Pair(..)) {
            before_step(word_products(&m, li, e))?;
        }
        let mut new = Map::default();
        match e {
            Ev::Lab(sp, c, occ) => {
                for (st, v) in &m {
                    for (val, asg, w) in opts(&st.asg, *c, *sp, *occ) {
                        let mut s2 = st.clone();
                        s2.asg = asg;
                        if val < HAT {
                            let sg = bar_mul(&mut s2, li, val) * w;
                            add_to(&mut new, s2, if sg < 0 { neg(v) } else { v.clone() });
                        } else {
                            hat_mul(&s2, li, *c, v, &mut new);
                        }
                    }
                }
            }
            Ev::Slash(sp, mc) => {
                for (st, v) in &m {
                    if *sp != Space::Hat {
                        for val in 0..4u8 {
                            let mut s2 = st.clone();
                            let code = (mc & !MOM) * 4 + u16::from(val);
                            let pos = s2.bm.partition_point(|x| *x < code);
                            s2.bm.insert(pos, code);
                            let sg = bar_mul(&mut s2, li, val) * eta(val);
                            add_to(&mut new, s2, if sg < 0 { neg(v) } else { v.clone() });
                        }
                    }
                    if *sp != Space::Bar {
                        hat_mul(st, li, *mc, v, &mut new);
                    }
                }
            }
            Ev::G5 => {
                for (st, v) in &m {
                    let mut s2 = st.clone();
                    let mut sg = 1;
                    for val in 0..4u8 {
                        sg *= bar_mul(&mut s2, li, val);
                    }
                    let iv = v.scale(&C::i());
                    add_to(&mut new, s2, if sg < 0 { neg(&iv) } else { iv });
                }
            }
            Ev::Proj(right) => {
                // (1 -+ gamma5)/2
                let half = C::frac(1, 2);
                for (st, v) in &m {
                    add_to(&mut new, st.clone(), v.scale(&half));
                    let mut s2 = st.clone();
                    let mut sg = if *right { 1 } else { -1 };
                    for val in 0..4u8 {
                        sg *= bar_mul(&mut s2, li, val);
                    }
                    let iv = v.scale(&C::i().mul(&half));
                    add_to(&mut new, s2, if sg < 0 { neg(&iv) } else { iv });
                }
            }
            Ev::Pair(sp, inner) => {
                // the inner product on a temporary line
                let tmp = m
                    .iter()
                    .map(|(st, v)| {
                        let mut s2 = st.clone();
                        s2.s.push(0);
                        s2.t.push(Vec::new());
                        (s2, v.clone())
                    })
                    .collect::<Map>();
                let lt = m.keys().next().map_or(0, |s| s.s.len());
                let tmp = run_word(tmp, lt, inner)?;
                // the products of the closed form, counted before they are formed
                let mut memo = HashMap::new();
                let products = tmp.keys().fold(0usize, |acc, st| {
                    let n = st.t.last().map_or(0, Vec::len);
                    acc.saturating_add(antisym_products(st.t[li].len(), n, &mut memo))
                });
                before_step(products)?;
                for (mut st, v) in tmp {
                    let sp_bits = st.s.pop().expect("the temporary line");
                    let tp = st.t.pop().expect("the temporary line");
                    let a = sp_bits.count_ones() as i64;
                    let b = tp.len() as i64;
                    let sg = if (a + b) % 2 == 1 { -1 } else { 1 };
                    // closed form: (-1)^(a + b) [(4 - 2a) + (dh - 2b)]
                    let mut f = Poly::default();
                    if *sp != Space::Hat {
                        f.add_assign(&Poly::constant(C::int(sg * (4 - 2 * a))));
                    }
                    if *sp != Space::Bar {
                        f.add_assign(&Poly::constant(C::int(-2 * sg * b)));
                        f.add_assign(&Poly::dh().scale(&C::int(sg)));
                    }
                    let v = v.mul(&f);
                    if v.is_zero() {
                        continue;
                    }
                    // times E(S', T') on line li
                    let mut s2 = st;
                    let mut sgn = 1;
                    for val in 0..4u8 {
                        if sp_bits & (1 << val) != 0 {
                            sgn *= bar_mul(&mut s2, li, val);
                        }
                    }
                    let v = if sgn < 0 { neg(&v) } else { v };
                    hat_mul_antisym(&s2, &v, li, &tp, &mut new);
                }
            }
        }
        m = guard(new)?;
    }
    Ok(m)
}

fn run_bosonic(m: Map, b: &Bev) -> Result<Map, ReduceError> {
    before_step(bosonic_products(&m, b))?;
    let mut new = Map::default();
    for (st, v) in &m {
        match b {
            Bev::Metric(sp, (a, oa), (c, oc)) => {
                for (v1, a1, w1) in opts(&st.asg, *a, *sp, *oa) {
                    for (v2, a2, w2) in opts(&a1, *c, *sp, *oc) {
                        let mut s2 = st.clone();
                        s2.asg = a2;
                        if v1 < HAT && v2 < HAT {
                            if v1 == v2 {
                                let w = eta(v1) * w1 * w2;
                                add_to(&mut new, s2, if w < 0 { neg(v) } else { v.clone() });
                            }
                        } else if v1 == HAT && v2 == HAT {
                            let mut c2 = v.clone();
                            match gfactor(*a, *c) {
                                None => c2 = dh_times(&c2),
                                Some(g) => s2.hm.push(g),
                            }
                            if normalize(&mut s2, &mut c2) {
                                add_to(&mut new, s2, c2);
                            }
                        }
                    }
                }
            }
            Bev::Mom(sp, mc, (l, ol)) => {
                for (val, asg, w) in opts(&st.asg, *l, *sp, *ol) {
                    let mut s2 = st.clone();
                    s2.asg = asg;
                    let mut c2 = if w < 0 { neg(v) } else { v.clone() };
                    if val < HAT {
                        let code = (mc & !MOM) * 4 + u16::from(val);
                        let pos = s2.bm.partition_point(|x| *x < code);
                        s2.bm.insert(pos, code);
                    } else {
                        s2.hm.push((2, *mc, *l));
                        if !normalize(&mut s2, &mut c2) {
                            continue;
                        }
                    }
                    add_to(&mut new, s2, c2);
                }
            }
            Bev::Dot(sp, p, q) => {
                if *sp != Space::Hat {
                    for val in 0..4u8 {
                        let mut s2 = st.clone();
                        for mc in [p, q] {
                            let code = (mc & !MOM) * 4 + u16::from(val);
                            let pos = s2.bm.partition_point(|x| *x < code);
                            s2.bm.insert(pos, code);
                        }
                        add_to(&mut new, s2, if eta(val) < 0 { neg(v) } else { v.clone() });
                    }
                }
                if *sp != Space::Bar {
                    let mut s2 = st.clone();
                    s2.hm.push(gfactor(*p, *q).expect("two momenta"));
                    s2.hm.sort_unstable();
                    add_to(&mut new, s2, v.clone());
                }
            }
            Bev::Eps(ls) => {
                // walk the four labels
                let mut stack: Vec<(usize, Vec<u8>, Vec<u8>, i64)> =
                    vec![(0, st.asg.clone(), Vec::new(), 1)];
                while let Some((i, a, vals, w)) = stack.pop() {
                    if i == 4 {
                        let mut sg = w;
                        for x in 0..4 {
                            for y in x + 1..4 {
                                if vals[x] == vals[y] {
                                    sg = 0;
                                }
                                if vals[x] > vals[y] {
                                    sg = -sg;
                                }
                            }
                        }
                        if sg != 0 {
                            let mut s2 = st.clone();
                            s2.asg = a;
                            add_to(&mut new, s2, if sg < 0 { neg(v) } else { v.clone() });
                        }
                        continue;
                    }
                    let (c, o) = ls[i];
                    for (val, a2, e) in opts(&a, c, Space::Bar, o) {
                        let mut v2 = vals.clone();
                        v2.push(val);
                        stack.push((i + 1, a2, v2, w * e));
                    }
                }
            }
        }
    }
    guard(new)
}
