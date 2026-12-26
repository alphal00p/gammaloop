//! Basis expressions WRITTEN in production's `class_bases.jsonl`, evaluated with the second contraction's own tables,
//! in the form of `networks::formats`.
//!
//! An element is a sum of terms `{"coef": <Q(i) text>, "factors": [{"head", "group", "args"}]}`. What a head MEANS
//! comes only from the reference text (the `heads` text copied into every line) and the conventions: `T(a, i, j) =
//! (T_F^a)_{ij}` of the group (`a` adjoint, `i` the ROW on the barred side: an `Fbar` leg slot or a `T`'s column; `j`
//! the COLUMN, an `F` side); `delta(x, y) = delta_xy` (an F side with an Fbar side, or two adjoint labels); `epsf(i_1,
//! .., i_N)` the Levi-Civita symbol with `epsf(1, .., N) = +1` on N labels all F or all Fbar. A label is `{"leg": k,
//! "slot": s}` (slot `s`, 0-based, of class leg `k`, 1-based: its group and representation are the class line's
//! `legs[k].slots[s]`) or `{"sum": n}` (summed exactly twice in its term, on dual sides). The group of a factor is the
//! class line's `basis.groups[]` entry of that name (`kind` SU and `n` 2 or 3 are the two groups this implementation
//! has tables for). Anything else is refused by name. The values are the second contraction's tables (`tables.rs`), in
//! which the component basis of SU(2) is the model's (`W1 W2 W3`) and that of SU(3) the Gell-Mann order
//! `lambda_1..lambda_8`; the coordinates compared do not depend on that choice (both sides of the comparison use the
//! same tables).

use std::collections::BTreeMap;

use serde_json::Value;

use super::invariance::{LegSpace, decode};
use super::num::K;
use super::tables::{Group, Rep, Tables};
use super::{Result, SecondError};

fn bad(what: &str, why: impl Into<String>) -> SecondError {
    SecondError::Record(format!("{what}: {}", why.into()))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Head {
    T,
    Delta,
    Epsf,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Lab {
    Open { leg: usize, slot: usize },
    Sum(u64),
}

#[derive(Clone, Debug)]
struct Factor {
    head: Head,
    group: Group,
    /// The representation of each argument position of `T` (from `heads`); unused for the other heads.
    t_slots: [Rep; 3],
    /// The representations that carry a declared epsilon of the group (from `heads`).
    epsf_reps: Vec<Rep>,
    args: Vec<Lab>,
}

#[derive(Clone, Debug)]
struct Term {
    coef: K,
    factors: Vec<Factor>,
    /// summed label -> dimension
    summed: Vec<(u64, usize)>,
}

/// One slot of a class leg as the class line writes it: its group (by kind) and representation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Slot {
    pub group: Group,
    pub rep: Rep,
}

/// A written basis element, parsed and checked against the class legs.
#[derive(Clone, Debug)]
pub struct Element {
    pub j: usize,
    pub name: String,
    pub text: String,
    terms: Vec<Term>,
    /// Format findings of the written element (named, not refusals).
    pub notes: Vec<String>,
}

fn rep_of(s: &str) -> Option<Rep> {
    match s {
        "A" => Some(Rep::Adjoint),
        "F" => Some(Rep::Fundamental),
        "Fbar" => Some(Rep::Antifundamental),
        _ => None,
    }
}

/// One group of the class line's `heads.groups`: the group (by `kind`, `n`), its spaces with their
/// representation, the slot order of the declared generator that `T[G]` IS, and the representations whose
/// declared epsilon `epsf[G]` can be.
#[derive(Clone, Debug)]
pub struct HeadGroup {
    pub group: Group,
    pub spaces: BTreeMap<String, Rep>,
    /// The representation of each slot of `T[G]`, in argument order (adjoint, Fbar = row, F = column).
    pub t_slots: Option<[Rep; 3]>,
    /// The spaces (as representations) that carry a declared epsilon of the group.
    pub epsf: Vec<Rep>,
    /// The slots of the built-in delta that `delta[G]` IS: `[F, Fbar]`.
    pub delta: [Rep; 2],
}

/// The groups of a class line's `heads` object: name -> [`HeadGroup`] (SU(2) and SU(3) only: the groups this
/// implementation has tables for). A `heads` that is not the object of the reference text is refused.
///
/// # Errors
///
/// Another kind or rank, a slot of `T` or `epsf` in an undeclared space, by name.
pub fn groups_of(line: &Value, what: &str) -> Result<BTreeMap<String, HeadGroup>> {
    let heads = &line["heads"];
    let groups = heads["groups"].as_array().ok_or_else(|| {
        bad(
            what,
            "`heads` is not the object {text, groups} of the reference text",
        )
    })?;
    let mut out = BTreeMap::new();
    for g in groups {
        let name = g["group"]
            .as_str()
            .ok_or_else(|| bad(what, "a heads group without name"))?;
        if g["kind"].as_str() == Some("U1") {
            // a U(1) group has no space and no head: it contributes nothing to a basis (FORMATS: factor 1)
            let empty = g["spaces"].as_object().is_none_or(|m| m.is_empty())
                && g["T"]["slots"].is_null()
                && g["epsf"].as_array().is_none_or(Vec::is_empty)
                && g["delta"]["slots"]
                    .as_array()
                    .is_none_or(|s| s.iter().all(Value::is_null));
            if !empty {
                return Err(bad(
                    what,
                    format!("heads group {name} of kind U1 with a space or a head"),
                ));
            }
            continue;
        }
        let group = match (g["kind"].as_str(), g["n"].as_u64()) {
            (Some("SU"), Some(2)) => Group::Su2,
            (Some("SU"), Some(3)) => Group::Su3,
            (k, n) => {
                return Err(bad(
                    what,
                    format!("heads group {name} of kind {k:?}, n {n:?}: no table for it"),
                ));
            }
        };
        let mut spaces = BTreeMap::new();
        for (r, s) in g["spaces"].as_object().into_iter().flatten() {
            let rep =
                rep_of(r).ok_or_else(|| bad(what, format!("heads group {name}: space key {r}")))?;
            let s = s
                .as_str()
                .ok_or_else(|| bad(what, format!("heads group {name}: space of {r}")))?;
            spaces.insert(s.to_owned(), rep);
        }
        let rep_of_space = |s: &Value| -> Result<Rep> {
            s.as_str()
                .and_then(|s| spaces.get(s).copied())
                .ok_or_else(|| {
                    bad(
                        what,
                        format!("heads group {name}: slot {s} in no space of the group"),
                    )
                })
        };
        let t_slots = match g["T"]["slots"].as_array() {
            None => None,
            Some(sl) => {
                let r: Vec<Rep> = sl.iter().map(rep_of_space).collect::<Result<_>>()?;
                // T keeps its written order, fixed by the text as (A, Fbar, F)
                if r != [Rep::Adjoint, Rep::Antifundamental, Rep::Fundamental] {
                    return Err(bad(
                        what,
                        format!(
                            "heads group {name}: T's slots {r:?} are not (A, Fbar, F) as the text fixes them"
                        ),
                    ));
                }
                Some([r[0], r[1], r[2]])
            }
        };
        let mut epsf = Vec::new();
        for e in g["epsf"].as_array().into_iter().flatten() {
            let r: Vec<Rep> = e["slots"]
                .as_array()
                .into_iter()
                .flatten()
                .map(rep_of_space)
                .collect::<Result<_>>()?;
            match r.as_slice() {
                [first, rest @ ..]
                    if r.len() == group.n()
                        && rest.iter().all(|x| x == first)
                        && *first != Rep::Adjoint =>
                {
                    epsf.push(*first)
                }
                _ => return Err(bad(what, format!("heads group {name}: epsf slots {r:?}"))),
            }
        }
        let delta: Vec<Rep> = g["delta"]["slots"]
            .as_array()
            .ok_or_else(|| {
                bad(
                    what,
                    format!("heads group {name} without its delta entry"),
                )
            })?
            .iter()
            .map(rep_of_space)
            .collect::<Result<_>>()?;
        if delta != [Rep::Fundamental, Rep::Antifundamental] {
            return Err(bad(
                what,
                format!("heads group {name}: delta slots {delta:?} are not (F, Fbar)"),
            ));
        }
        out.insert(
            name.to_owned(),
            HeadGroup {
                group,
                spaces,
                t_slots,
                epsf,
                delta: [delta[0], delta[1]],
            },
        );
    }
    Ok(out)
}

/// The slots of a class leg (`legs[k].slots`), each with its group and representation; a slot of a space of no group
/// or of a group without a table is refused.
///
/// # Errors
///
/// See above.
pub fn slots_of(
    leg: &Value,
    groups: &BTreeMap<String, HeadGroup>,
    what: &str,
) -> Result<Vec<Slot>> {
    leg["slots"]
        .as_array()
        .ok_or_else(|| bad(what, "a class leg without slots"))?
        .iter()
        .map(|s| {
            let g = s["group"]
                .as_str()
                .ok_or_else(|| bad(what, format!("slot {s} of no group")))?;
            let hg = groups.get(g).ok_or_else(|| {
                bad(
                    what,
                    format!("slot {s}: group {g} not among the heads groups"),
                )
            })?;
            let group = hg.group;
            let rep = s["rep"]
                .as_str()
                .and_then(rep_of)
                .ok_or_else(|| bad(what, format!("slot {s}: representation")))?;
            if s["space"].as_str().and_then(|x| hg.spaces.get(x)) != Some(&rep) {
                return Err(bad(
                    what,
                    format!(
                        "slot {s}: its space is not the {} space of group {g} in heads",
                        rep.as_str()
                    ),
                ));
            }
            Ok(Slot { group, rep })
        })
        .collect()
}

fn parse_lab(v: &Value, what: &str) -> Result<Lab> {
    if let Some(n) = v.get("sum") {
        let n = n
            .as_u64()
            .filter(|n| *n >= 1)
            .ok_or_else(|| bad(what, format!("label {v}")))?;
        return Ok(Lab::Sum(n));
    }
    let leg = v["leg"]
        .as_u64()
        .filter(|k| *k >= 1)
        .ok_or_else(|| bad(what, format!("label {v}")))?;
    let slot = v["slot"]
        .as_u64()
        .ok_or_else(|| bad(what, format!("label {v}")))?;
    Ok(Lab::Open {
        leg: leg as usize,
        slot: slot as usize,
    })
}

/// The side a use of a label needs: F, Fbar or A (`None`: not yet known).
type Side = Option<Rep>;

impl Element {
    /// Parses one written element (`basis.elements[]`) against the class legs' slots.
    ///
    /// # Errors
    ///
    /// An unknown head or group, an argument count, an open label on a slot of another group or representation than
    /// its use needs, a summed label not used exactly twice on dual sides of one group, a delta or epsf whose sides
    /// cannot be decided, a class leg slot not bound exactly once in a term, by name.
    pub fn parse(
        e: &Value,
        groups: &BTreeMap<String, HeadGroup>,
        legs: &[Vec<Slot>],
        class: &str,
    ) -> Result<Element> {
        let j = e["j"]
            .as_u64()
            .ok_or_else(|| bad(class, "an element without j"))? as usize;
        let what = format!("class {class} basis element j={j}");
        let mut terms = Vec::new();
        let notes = Vec::new();
        for t in e["expression"]
            .as_array()
            .ok_or_else(|| bad(&what, "no expression"))?
        {
            let coef = K::parse(
                t["coef"]
                    .as_str()
                    .ok_or_else(|| bad(&what, "a term without coef"))?,
            )
            .map_err(|x| bad(&what, x.to_string()))?;
            let mut factors = Vec::new();
            for f in t["factors"]
                .as_array()
                .ok_or_else(|| bad(&what, "a term without factors"))?
            {
                let head = match f["head"].as_str() {
                    Some("T") => Head::T,
                    Some("delta") => Head::Delta,
                    Some("epsf") => Head::Epsf,
                    other => {
                        return Err(bad(
                            &what,
                            format!(
                                "unknown head {other:?} (the reference text names T, delta, epsf)"
                            ),
                        ));
                    }
                };
                let gname = f["group"]
                    .as_str()
                    .ok_or_else(|| bad(&what, format!("factor {f} without group")))?;
                let hg = groups.get(gname).ok_or_else(|| {
                    bad(
                        &what,
                        format!("factor of group {gname}, which heads does not name"),
                    )
                })?;
                let group = hg.group;
                let t_slots = match (head, hg.t_slots) {
                    (Head::T, None) => {
                        return Err(bad(
                            &what,
                            format!("T of group {gname}, whose heads names no generator"),
                        ));
                    }
                    (_, s) => s.unwrap_or([Rep::Adjoint, Rep::Antifundamental, Rep::Fundamental]),
                };
                let args: Vec<Lab> = f["args"]
                    .as_array()
                    .ok_or_else(|| bad(&what, format!("factor {f} without args")))?
                    .iter()
                    .map(|a| parse_lab(a, &what))
                    .collect::<Result<_>>()?;
                let want = match head {
                    Head::T => 3,
                    Head::Delta => 2,
                    Head::Epsf => group.n(),
                };
                if args.len() != want {
                    return Err(bad(
                        &what,
                        format!(
                            "{head:?} of {gname} with {} arguments (want {want})",
                            args.len()
                        ),
                    ));
                }
                factors.push(Factor {
                    head,
                    group,
                    t_slots,
                    epsf_reps: hg.epsf.clone(),
                    args,
                });
            }
            let summed = check_term(&factors, legs, &what)?;
            terms.push(Term {
                coef,
                factors,
                summed,
            });
        }
        Ok(Element {
            j,
            name: e["name"].as_str().unwrap_or_default().to_owned(),
            text: e["text"].as_str().unwrap_or_default().to_owned(),
            terms,
            notes,
        })
    }

    /// The dense tensor over the class legs (each leg's joint component `su2 * colour_dim + colour`).
    ///
    /// # Errors
    ///
    /// An overflow.
    pub fn evaluate(&self, t: &Tables, legs: &[LegSpace], slots: &[Vec<Slot>]) -> Result<Vec<K>> {
        let dims: Vec<usize> = legs.iter().map(LegSpace::dim).collect();
        let total: usize = dims.iter().product();
        let mut out = vec![K::ZERO; total];
        for (flat, o) in out.iter_mut().enumerate() {
            let tuple = decode(flat, &dims);
            let mut acc = K::ZERO;
            for term in &self.terms {
                acc = acc.add(&term_value(term, t, legs, slots, &tuple)?)?;
            }
            *o = acc;
        }
        Ok(out)
    }
}

/// Checks a term's labels and returns its summed labels with their dimensions.
fn check_term(factors: &[Factor], legs: &[Vec<Slot>], what: &str) -> Result<Vec<(u64, usize)>> {
    // uses: per (factor, arg) its needed side; T fixes it, delta and epsf get it from their open labels or partners
    let mut side: Vec<Vec<Side>> = factors
        .iter()
        .map(|f| match f.head {
            Head::T => f.t_slots.iter().map(|r| Some(*r)).collect(),
            _ => vec![None; f.args.len()],
        })
        .collect();
    let open_rep = |f: &Factor, l: &Lab| -> Result<Option<Rep>> {
        match l {
            Lab::Open { leg, slot } => {
                let s = legs
                    .get(leg - 1)
                    .and_then(|x| x.get(*slot))
                    .ok_or_else(|| {
                        bad(
                            what,
                            format!("label o({leg},{slot}) is no slot of the class"),
                        )
                    })?;
                if s.group != f.group {
                    return Err(bad(
                        what,
                        format!(
                            "label o({leg},{slot}) is a slot of {:?}, used in {:?}",
                            s.group, f.group
                        ),
                    ));
                }
                Ok(Some(s.rep))
            }
            Lab::Sum(_) => Ok(None),
        }
    };
    // seed delta / epsf sides from open labels; propagate through summed partners until nothing changes
    for _ in 0..=factors.len() * 3 {
        let mut changed = false;
        for (fi, f) in factors.iter().enumerate() {
            if f.head == Head::T {
                continue;
            }
            let mut known: Option<Rep> = None;
            for (ai, a) in f.args.iter().enumerate() {
                let r = match open_rep(f, a)? {
                    Some(r) => Some(r),
                    None => side[fi][ai],
                };
                if let Some(r) = r {
                    // the side of this argument determines the factor's: delta(x, y) pairs r with conj r
                    let r0 = if f.head == Head::Delta && ai == 1 {
                        r.conjugate()
                    } else {
                        r
                    };
                    known = Some(r0);
                }
            }
            if let Some(r0) = known {
                for ai in 0..f.args.len() {
                    let r = if f.head == Head::Delta && ai == 1 {
                        r0.conjugate()
                    } else {
                        r0
                    };
                    if side[fi][ai] != Some(r) {
                        side[fi][ai] = Some(r);
                        changed = true;
                    }
                }
            }
            // a summed label's partner use fixes this one
            for (ai, a) in f.args.iter().enumerate() {
                if let (Lab::Sum(n), None) = (a, side[fi][ai]) {
                    for (gj, g) in factors.iter().enumerate() {
                        for (bj, b) in g.args.iter().enumerate() {
                            if (gj, bj) != (fi, ai)
                                && *b == Lab::Sum(*n)
                                && let Some(r) = side[gj][bj]
                            {
                                side[fi][ai] = Some(r.conjugate());
                                changed = true;
                            }
                        }
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
    let mut leg_uses: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut sums: BTreeMap<u64, Vec<(Group, Rep)>> = BTreeMap::new();
    for (fi, f) in factors.iter().enumerate() {
        // delta[G](x, y): x an F label, y an Fbar label (heads delta slots), or two adjoint labels; a delta joins
        // one F and one Fbar label IN EITHER ORDER (two of one space are refused below by the sides check); nothing
        // to note
        if f.head == Head::Epsf && side[fi].contains(&Some(Rep::Adjoint)) {
            return Err(bad(what, "epsf on adjoint labels"));
        }
        if f.head == Head::Epsf && side[fi].windows(2).any(|w| w[0] != w[1]) {
            return Err(bad(what, "epsf on labels of different sides"));
        }
        if f.head == Head::Epsf
            && side[fi]
                .first()
                .copied()
                .flatten()
                .is_some_and(|r| !f.epsf_reps.contains(&r))
        {
            return Err(bad(
                what,
                format!(
                    "epsf of {:?} on {:?} labels: heads declares no epsilon on that space",
                    f.group, side[fi][0]
                ),
            ));
        }
        for (ai, a) in f.args.iter().enumerate() {
            let need = side[fi][ai].ok_or_else(|| {
                bad(
                    what,
                    format!("the side of {a:?} in {:?} cannot be decided", f.head),
                )
            })?;
            match a {
                Lab::Open { leg, slot } => {
                    let r = open_rep(f, a)?.expect("open");
                    if r != need {
                        return Err(bad(
                            what,
                            format!(
                                "label o({leg},{slot}) is {} but its use in {:?} needs {}",
                                r.as_str(),
                                f.head,
                                need.as_str()
                            ),
                        ));
                    }
                    *leg_uses.entry((*leg, *slot)).or_default() += 1;
                }
                Lab::Sum(n) => sums.entry(*n).or_default().push((f.group, need)),
            }
        }
    }
    for (k, l) in legs.iter().enumerate() {
        for s in 0..l.len() {
            let u = leg_uses.get(&(k + 1, s)).copied().unwrap_or(0);
            if u != 1 {
                return Err(bad(
                    what,
                    format!("slot o({},{s}) bound {u} times in a term", k + 1),
                ));
            }
        }
    }
    if leg_uses
        .keys()
        .any(|(k, s)| legs.get(k - 1).is_none_or(|l| *s >= l.len()))
    {
        return Err(bad(what, "a label beyond the class's slots"));
    }
    let mut summed = Vec::new();
    for (n, uses) in &sums {
        match uses.as_slice() {
            [(g1, r1), (g2, r2)] if g1 == g2 && r1.conjugate() == *r2 => {
                summed.push((*n, r1.dim(*g1)))
            }
            _ => {
                return Err(bad(
                    what,
                    format!(
                        "s({n}) used on {uses:?} (twice, on dual sides of one group, is required)"
                    ),
                ));
            }
        }
    }
    Ok(summed)
}

fn levi_civita(x: &[usize]) -> i128 {
    let n = x.len();
    let mut sign = 1;
    for i in 0..n {
        for j in i + 1..n {
            if x[i] == x[j] {
                return 0;
            }
            if x[i] > x[j] {
                sign = -sign;
            }
        }
    }
    sign
}

fn term_value(
    term: &Term,
    t: &Tables,
    legs: &[LegSpace],
    slots: &[Vec<Slot>],
    tuple: &[usize],
) -> Result<K> {
    let m = term.summed.len();
    let mut idx = vec![0usize; m];
    let mut total = K::ZERO;
    loop {
        let comp = |l: &Lab| -> usize {
            match l {
                Lab::Open { leg, slot } => {
                    let (s, c) = legs[leg - 1].split(tuple[leg - 1]);
                    match slots[leg - 1][*slot].group {
                        Group::Su2 => s,
                        Group::Su3 => c,
                    }
                }
                Lab::Sum(n) => {
                    idx[term
                        .summed
                        .iter()
                        .position(|(l, _)| l == n)
                        .expect("summed")]
                }
            }
        };
        let mut v = term.coef;
        for f in &term.factors {
            let x: Vec<usize> = f.args.iter().map(comp).collect();
            let val = match f.head {
                Head::T => {
                    // (T^a)_{row col}: a on the A slot, the row on the Fbar slot, the column on the F slot
                    let at =
                        |r: Rep| x[f.t_slots.iter().position(|s| *s == r).expect("one of each")];
                    t.group(f.group).fund[at(Rep::Adjoint)][at(Rep::Antifundamental)]
                        [at(Rep::Fundamental)]
                }
                Head::Delta => {
                    if x[0] == x[1] {
                        K::ONE
                    } else {
                        K::ZERO
                    }
                }
                Head::Epsf => K::int(levi_civita(&x)),
            };
            if val.is_zero() {
                v = K::ZERO;
                break;
            }
            v = v.mul(&val)?;
        }
        if !v.is_zero() {
            total = total.add(&v)?;
        }
        let mut p = 0;
        loop {
            if p == m {
                return Ok(total);
            }
            idx[p] += 1;
            if idx[p] < term.summed[p].1 {
                break;
            }
            idx[p] = 0;
            p += 1;
        }
    }
}

/// `<B_j*, B_k> = sum over components of conj(B_j) B_k`.
///
/// # Errors
///
/// An overflow.
pub fn inner(a: &[K], b: &[K]) -> Result<K> {
    let mut acc = K::ZERO;
    for (x, y) in a.iter().zip(b) {
        if !x.is_zero() && !y.is_zero() {
            acc = acc.add(&x.conj().mul(y)?)?;
        }
    }
    Ok(acc)
}
