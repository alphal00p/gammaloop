//! Test stores and planted defects for [`super`]: an `sm_ng` store LIFTED from an accepted one-family store by a
//! DECLARED choice of words, an `sm_ng` store LOWERED from a three-family store, and the plants of the order (a
//! deleted entry, a missing key, a wrong window, a coefficient shifted by the producer's primes, a word interchange,
//! `N_g -> 2 N_g - 1`, ...). [`selftest`] runs every comparison and records the refusal each one
//! gives. NEVER used to produce a result: the stores exist only to show what the comparison sees.
//!
//! The declared lift ([`LiftRule`]): every one-family monomial gets the SMALLEST typed flavour factor (by its print)
//! whose chains join its start legs to its end legs and whose letters give its Yukawa monomial at one family (`y_u^2`
//! on `Q Qbar` -> `[y_u y_u^dag]_(0,0)`); the monomials of the declared classes get the factor `N_g`; declared pairs
//! `+c [A]_(0,0) m - c [B]_(0,0) m` (zero at one family) are added on a Yukawa-free monomial `m` of a declared class.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use symbolica::atom::{Atom, AtomCore, AtomView};

use super::{Domain, FlavourDecoder, Ledger, Options, Side, compare};
use crate::fields::Space;
use crate::flavour_words::{FlavourFactor, Letter, Structure, Word};
use crate::functional::{Density, LocalFunctional, Monomial, Occurrence, fresh, parameter, parameter_symbol};
use crate::spec::{Model, SamplingSize};
use crate::store::{LaurentKey, Normalisation, OrderStore, StoreEntry};

type Res<T> = Result<T, String>;

/// Flavoured legs: (position among the occurrences, generation space).
type Legs = Vec<(usize, String)>;

/// Words found with the letter counts left after each.
type Found = Vec<(Word, BTreeMap<String, u32>)>;

/// The sampling size the tool reads `sm_ng` with: it never enters a comparison (no evaluation), only the label
/// space of the field table.
pub const READ_SAMPLING: SamplingSize = SamplingSize { minimum: 4, margin: 0 };

/// The sha256 of the verified one-family T2 store of the Python package's dialect, which omits its zero keys. The
/// self-test plants it as a store's provenance `lifted_from_sha256` (what the CLI's `lift` writes): a provenance is a
/// record, it admits no absent key, so such a store is refused exactly as the same store without it.
pub const PROVENANCE_PLANT_SHA256: &str = "6c173efa3366ea5b0b7690778cee9c9d2d0df4d1ad2b093147d21a2217d2d3ad";

/// The `sm_ng` model as the tool reads it.
pub fn sm_ng() -> Res<Model> {
    Model::builtin_sampled("sm_ng", READ_SAMPLING).map_err(|e| e.to_string())
}

/// The declared choices of a lift.
#[derive(Clone, Debug, Default)]
pub struct LiftRule {
    /// Classes (field names sorted) whose every monomial is lifted with the factor `N_g`.
    pub ng_classes: BTreeSet<Vec<String>>,
    /// Pairs `(entry, key, class, A, B)`: `+c A m - c B m` on the first Yukawa-free monomial `m` of the class (A and B
    /// factor texts with the same one-family image).
    pub pairs: Vec<(String, LaurentKey, Vec<String>, String, String)>,
}

fn class_of(fields: &[&str]) -> Vec<String> {
    super::sorted_class(fields)
}

/// The rule of the self-test: `B B` with `N_g`; on `Q Qbar` of `deltaS1` at `(0, -1)` the pair
/// `[y_u y_u^dag y_d y_d^dag]_(0,0)` / `[y_d y_d^dag y_u y_u^dag]_(0,0)` (an `[AB] <-> [BA]` that one family cannot see).
pub fn standard_rule() -> LiftRule {
    LiftRule {
        ng_classes: [class_of(&["B", "B"])].into_iter().collect(),
        pairs: vec![(
            "deltaS1".into(),
            (0, -1),
            class_of(&["Q", "Qbar"]),
            "[y_u y_u^dag y_d y_d^dag]_(0,0)".into(),
            "[y_d y_d^dag y_u y_u^dag]_(0,0)".into(),
        )],
    }
}

/// The Yukawa monomial of a one-family coefficient: (the coefficient without it, letter name -> power).
fn yukawa_content(one: &Model, names: &[String], c: &Atom) -> Res<(Atom, BTreeMap<String, u32>)> {
    let syms: Vec<(symbolica::atom::Symbol, String)> = names
        .iter()
        .map(|n| parameter(one, n).map(|s| (s, n.clone())).map_err(|e| e.to_string()))
        .collect::<Res<_>>()?;
    let factors: Vec<AtomView> = match c.as_view() {
        AtomView::Mul(m) => m.iter().collect(),
        v => vec![v],
    };
    let mut rest = Atom::num(1);
    let mut counts = BTreeMap::new();
    for f in factors {
        let hit = match f {
            AtomView::Var(v) => syms.iter().find(|(s, _)| *s == v.get_symbol()).map(|(_, n)| (n.clone(), 1)),
            AtomView::Pow(p) => match p.get_base_exp() {
                (AtomView::Var(v), e) => syms
                    .iter()
                    .find(|(s, _)| *s == v.get_symbol())
                    .and_then(|(_, n)| crate::functional::small_integer(e).map(|k| (n.clone(), k))),
                _ => None,
            },
            _ => None,
        };
        match hit {
            Some((n, k)) => *counts.entry(n).or_insert(0) += u32::try_from(k).map_err(|_| format!("power {k}"))?,
            None => rest = &rest * f.to_owned(),
        }
    }
    Ok((rest, counts))
}

/// The start and end spaces of the flavoured legs of an occurrence list, in order (positions in the list too).
fn leg_spaces(dec: &FlavourDecoder, occ: &[Occurrence]) -> (Legs, Legs) {
    let (mut s, mut e) = (Vec::new(), Vec::new());
    for (k, o) in occ.iter().enumerate() {
        if let Some((space, role)) = dec.legs.get(&o.field) {
            match role {
                crate::flavour_words::Role::Start => s.push((k, space.clone())),
                crate::flavour_words::Role::End => e.push((k, space.clone())),
            }
        }
    }
    (s, e)
}

/// Every typed factor with these legs and letter counts (smallest print first).
fn typed_factors(dec: &FlavourDecoder, starts: &[String], ends: &[String], counts: &BTreeMap<String, u32>) -> Vec<FlavourFactor> {
    let a = dec.alphabet();
    let letters: Vec<Letter> = a.letters.keys().cloned().collect();
    // words from `row` ending at column `end` (or None: closed at `row`'s dual for traces handled separately)
    #[allow(clippy::too_many_arguments)]
    fn words(
        a: &crate::flavour_words::Alphabet,
        letters: &[Letter],
        want_row: &str,
        start_row: &str,
        end: Option<&str>,
        cur: &mut Word,
        left: &mut BTreeMap<String, u32>,
        out: &mut Found,
    ) {
        let done = match (cur.last(), end) {
            (None, Some(e)) => a.spaces[start_row].dual == e,
            (Some(l), Some(e)) => a.letters[l].column == e,
            (Some(l), None) => a.spaces[&a.letters[l].column].dual == start_row,
            (None, None) => false,
        };
        if done {
            out.push((cur.clone(), left.clone()));
        }
        for l in letters {
            let ty = &a.letters[l];
            if ty.row != want_row || left.get(&l.name).copied().unwrap_or(0) == 0 {
                continue;
            }
            *left.get_mut(&l.name).expect("counted") -= 1;
            cur.push(l.clone());
            let next = a.spaces[&ty.column].dual.clone();
            words(a, letters, &next, start_row, end, cur, left, out);
            cur.pop();
            *left.get_mut(&l.name).expect("counted") += 1;
        }
    }
    fn traces(
        a: &crate::flavour_words::Alphabet,
        letters: &[Letter],
        left: &mut BTreeMap<String, u32>,
        acc: &mut Vec<Word>,
        out: &mut Vec<Vec<Word>>,
    ) {
        if left.values().all(|n| *n == 0) {
            out.push(acc.clone());
            return;
        }
        // the trace that holds the smallest remaining letter name starts with a letter of that name
        let first = left.iter().find(|(_, n)| **n > 0).map(|(k, _)| k.clone()).expect("a letter left");
        for l in letters.iter().filter(|l| l.name == first) {
            let row = a.letters[l].row.clone();
            *left.get_mut(&l.name).expect("counted") -= 1;
            let mut cur = vec![l.clone()];
            let mut found = Vec::new();
            let next = a.spaces[&a.letters[l].column].dual.clone();
            words(a, letters, &next, &row, None, &mut cur, left, &mut found);
            *left.get_mut(&l.name).expect("counted") += 1;
            for (w, rest) in found {
                let mut rest = rest;
                acc.push(w);
                traces(a, letters, &mut rest, acc, out);
                acc.pop();
            }
        }
    }
    #[allow(clippy::too_many_arguments)]
    fn chains(
        a: &crate::flavour_words::Alphabet,
        letters: &[Letter],
        starts: &[String],
        ends: &[String],
        i: usize,
        used: &mut Vec<bool>,
        left: &mut BTreeMap<String, u32>,
        acc: &mut Vec<(usize, Word, usize)>,
        out: &mut Vec<FlavourFactor>,
    ) {
        if i == starts.len() {
            let mut ts = Vec::new();
            traces(a, letters, &mut left.clone(), &mut Vec::new(), &mut ts);
            for t in ts {
                let f = FlavourFactor { powers: BTreeMap::new(), structure: Structure { chains: acc.clone(), traces: t } };
                if let Ok(f) = f.canonical()
                    && a.check(&f, Some((starts, ends))).is_ok()
                {
                    out.push(f);
                }
            }
            return;
        }
        for j in 0..ends.len() {
            if used[j] {
                continue;
            }
            let mut found = Vec::new();
            words(a, letters, &starts[i], &starts[i], Some(&ends[j]), &mut Vec::new(), left, &mut found);
            used[j] = true;
            for (w, rest) in found {
                let mut rest = rest;
                acc.push((i, w, j));
                chains(a, letters, starts, ends, i + 1, used, &mut rest, acc, out);
                acc.pop();
            }
            used[j] = false;
        }
    }
    let mut left = counts.clone();
    let mut out = Vec::new();
    chains(a, &letters, starts, ends, 0, &mut vec![false; ends.len()], &mut left, &mut Vec::new(), &mut out);
    let set: BTreeMap<String, FlavourFactor> = out.into_iter().map(|f| (f.to_string(), f)).collect();
    set.into_values().collect()
}

/// The `sm_ng` monomial of a flavour-free coefficient and occurrences (one-family form: no flavour slots), a flavour
/// factor (its chains on the flavoured legs in order) and a power of `N_g`.
fn attach(dec: &FlavourDecoder, ng: &Model, coefficient: &Atom, occ: &[Occurrence], f: &FlavourFactor, k: u32) -> Res<Monomial> {
    let (starts, ends) = leg_spaces(dec, occ);
    let space = Space::Flavour { dim: ng.generations() };
    let mut slot: BTreeMap<usize, Atom> = BTreeMap::new();
    let mut c = coefficient.clone();
    let letter_atom = |l: &Letter, row: &Atom, col: &Atom| -> Res<Atom> {
        let s = parameter(ng, &l.name).map_err(|e| e.to_string())?;
        Ok(if l.dagger {
            // y^dag(row, col) = conj(y(col, row))
            symbolica::atom::FunctionBuilder::new(s).add_arg(col.as_view()).add_arg(row.as_view()).finish().conj()
        } else {
            symbolica::atom::FunctionBuilder::new(s).add_arg(row.as_view()).add_arg(col.as_view()).finish()
        })
    };
    for (i, w, j) in &f.structure.chains {
        let (Some((ks, _)), Some((ke, _))) = (starts.get(*i), ends.get(*j)) else {
            return Err(format!("chain ({i},{j}) without its legs"));
        };
        let mut cur = fresh(&space);
        slot.insert(*ks, cur.clone());
        for l in w {
            let next = fresh(&space);
            c *= letter_atom(l, &cur, &next)?;
            cur = next;
        }
        slot.insert(*ke, cur);
    }
    for t in &f.structure.traces {
        let first = fresh(&space);
        let mut cur = first.clone();
        for (n, l) in t.iter().enumerate() {
            let next = if n + 1 == t.len() { first.clone() } else { fresh(&space) };
            c *= letter_atom(l, &cur, &next)?;
            cur = next;
        }
    }
    if slot.len() != starts.len() + ends.len() {
        return Err(format!("{f}: {} flavoured legs, {} carry a chain end", starts.len() + ends.len(), slot.len()));
    }
    if k > 0 {
        c *= Atom::var(parameter_symbol("N_g", true)).pow(Atom::num(i64::from(k)));
    }
    let occurrences = occ
        .iter()
        .enumerate()
        .map(|(n, o)| {
            let mut o = o.clone();
            if let Some(l) = slot.get(&n) {
                o.slots.push(l.clone());
            }
            o
        })
        .collect();
    Ok(Monomial { coefficient: c, occurrences })
}

fn letter_names(ng: &Model) -> Vec<String> {
    ng.flavour_matrices().iter().map(|m| m.name.clone()).collect()
}

/// A copy of `store` with each entry replaced by `f(entry)` (`None` drops it), at target `target` (the store's when
/// `None`), the restoring normalisations and remainder classes of the entries kept.
pub fn rebuild(
    store: &OrderStore,
    model: &Model,
    target: Option<u32>,
    mut f: impl FnMut(&StoreEntry) -> Res<Option<StoreEntry>>,
) -> Res<OrderStore> {
    let mut out = OrderStore::for_model(model, target.unwrap_or(store.target())).map_err(|e| e.to_string())?;
    for e in store.entries() {
        let Some(n) = f(e)? else { continue };
        out.add(n).map_err(|x| x.to_string())?;
        if let Some(r) = store.restoring_normalisation(&e.name) {
            out.set_restoring_normalisation(&e.name, r.clone()).map_err(|x| x.to_string())?;
        }
        if let Some(r) = store.restoring_rule(&e.name) {
            out.set_restoring_rule(&e.name, r).map_err(|x| x.to_string())?;
        }
    }
    for (name, classes) in store.remainder_classes() {
        if out.entry(name).is_some() {
            out.record_classes(name, classes, model.fields()).map_err(|x| x.to_string())?;
        }
    }
    Ok(out)
}

fn with_laurent(e: &StoreEntry, laurent: BTreeMap<LaurentKey, LocalFunctional>, note: &str) -> StoreEntry {
    let mut n = e.clone();
    n.laurent = laurent;
    n.description = format!("{} [TEST FIXTURE: {note}]", e.description);
    n
}

/// The `sm_ng` store lifted from the one-family store `pin` by the declared rule (module documentation).
pub fn lift(pin: &OrderStore, one: &Model, ng: &Model, rule: &LiftRule) -> Res<OrderStore> {
    let dec = FlavourDecoder::new(ng).map_err(|e| e.to_string())?;
    let names = letter_names(ng);
    rebuild(pin, ng, None, |e| {
        let mut laurent = BTreeMap::new();
        for (key, f) in &e.laurent {
            let mut out = Vec::new();
            for m in f.density().monomials().map_err(|x| x.to_string())? {
                let (rest, counts) = yukawa_content(one, &names, &m.coefficient)?;
                let (s, en) = leg_spaces(&dec, &m.occurrences);
                let starts: Vec<String> = s.into_iter().map(|x| x.1).collect();
                let ends: Vec<String> = en.into_iter().map(|x| x.1).collect();
                let all = typed_factors(&dec, &starts, &ends, &counts);
                let Some(choice) = all.first() else {
                    return Err(format!("{} {key:?}: no typed lift of {counts:?} on legs {starts:?} -> {ends:?}", e.name));
                };
                let class = super::sorted_class(m.fields());
                let k = u32::from(rule.ng_classes.contains(&class));
                out.push(attach(&dec, ng, &rest, &m.occurrences, choice, k)?);
            }
            for (pe, pk, pc, pa, pb) in &rule.pairs {
                if pe != &e.name || pk != key {
                    continue;
                }
                let m = f
                    .density()
                    .monomials()
                    .map_err(|x| x.to_string())?
                    .into_iter()
                    .find(|m| {
                        &super::sorted_class(m.fields()) == pc
                            && yukawa_content(one, &names, &m.coefficient).is_ok_and(|(_, c)| c.is_empty())
                    })
                    .ok_or_else(|| format!("pair on {pe} {pk:?} {pc:?}: no Yukawa-free monomial"))?;
                let fa = FlavourFactor::parse(pa).map_err(|x| x.to_string())?;
                let fb = FlavourFactor::parse(pb).map_err(|x| x.to_string())?;
                out.push(attach(&dec, ng, &m.coefficient, &m.occurrences, &fa, 0)?);
                out.push(attach(&dec, ng, &(&m.coefficient * &Atom::num(-1)), &m.occurrences, &fb, 0)?);
            }
            let d = Density::from_monomials(ng.fields(), out).map_err(|x| x.to_string())?;
            laurent.insert(*key, LocalFunctional::integrate(d).map_err(|x| x.to_string())?);
        }
        Ok(Some(with_laurent(e, laurent, "lifted from a one-family store by a declared choice of words")))
    })
}

/// The `sm_ng` store lowered from a three-family store on `scope`: every term re-read in `sm_ng`, the monomials of
/// the declared classes multiplied by `N_g / n` (equal at `N_g = n`).
pub fn lower(three: &OrderStore, n: u64, ng: &Model, scope: &[String], ng_classes: &BTreeSet<Vec<String>>) -> Res<OrderStore> {
    let ngs = Atom::var(parameter_symbol("N_g", true));
    let scale = ngs.clone() / Atom::num(i64::try_from(n).map_err(|_| "n".to_owned())?);
    rebuild(three, ng, None, |e| {
        if !scope.contains(&e.name) {
            return Ok(None);
        }
        let mut laurent = BTreeMap::new();
        for (key, f) in &e.laurent {
            let mut out = Vec::new();
            for m in f.density().monomials().map_err(|x| x.to_string())? {
                let class = super::sorted_class(m.fields());
                let c = if ng_classes.contains(&class) { &m.coefficient * &scale } else { m.coefficient.clone() };
                out.push(Monomial { coefficient: c, occurrences: m.occurrences });
            }
            let d = Density::from_monomials(ng.fields(), out).map_err(|x| x.to_string())?;
            laurent.insert(*key, LocalFunctional::integrate(d).map_err(|x| x.to_string())?);
        }
        Ok(Some(with_laurent(e, laurent, "lowered from a three-family store")))
    })
}

/// Rewrites every term of an `sm_ng` store whose factor (powers aside) is a key of `map` with the value's factor.
pub fn rewrite(store: &OrderStore, ng: &Model, map: &BTreeMap<String, FlavourFactor>, note: &str) -> Res<OrderStore> {
    let dec = FlavourDecoder::new(ng).map_err(|e| e.to_string())?;
    rebuild(store, ng, None, |e| {
        let mut laurent = BTreeMap::new();
        for (key, f) in &e.laurent {
            let mut out = Vec::new();
            for m in f.density().monomials().map_err(|x| x.to_string())? {
                let d = dec.decode(&m).map_err(|x| x.to_string())?;
                let mut bare = d.factor.clone();
                let k = bare.powers.values().copied().sum::<u32>();
                bare.powers.clear();
                match map.get(&bare.to_string()) {
                    Some(to) => out.push(attach(&dec, ng, &(&d.number * &d.rest), &d.stripped, to, k)?),
                    None => out.push(m),
                }
            }
            let d = Density::from_monomials(ng.fields(), out).map_err(|x| x.to_string())?;
            laurent.insert(*key, LocalFunctional::integrate(d).map_err(|x| x.to_string())?);
        }
        Ok(Some(with_laurent(e, laurent, note)))
    })
}

/// `N_g -> 2 N_g - 1` in every term (invisible at `N_g = 1`).
pub fn shift_ng(store: &OrderStore, ng: &Model) -> Res<OrderStore> {
    let sym = parameter_symbol("N_g", true);
    let shifted = Atom::var(sym) * Atom::num(2) - Atom::num(1);
    map_terms(store, ng, "N_g -> 2 N_g - 1", |m| {
        let coefficient = m.coefficient.replace_map(|view, _, out| {
            if let AtomView::Var(v) = view
                && v.get_symbol() == sym
            {
                **out = shifted.clone();
            }
        });
        Ok(vec![Monomial { coefficient, occurrences: m.occurrences.clone() }])
    })
}

fn map_terms(store: &OrderStore, model: &Model, note: &str, mut f: impl FnMut(&Monomial) -> Res<Vec<Monomial>>) -> Res<OrderStore> {
    rebuild(store, model, None, |e| {
        let mut laurent = BTreeMap::new();
        for (key, x) in &e.laurent {
            let mut out = Vec::new();
            for m in x.density().monomials().map_err(|y| y.to_string())? {
                out.extend(f(&m)?);
            }
            let d = Density::from_monomials(model.fields(), out).map_err(|y| y.to_string())?;
            laurent.insert(*key, LocalFunctional::integrate(d).map_err(|y| y.to_string())?);
        }
        Ok(Some(with_laurent(e, laurent, note)))
    })
}

/// Replaces one key of one entry by `f(old)` (`None` drops the key).
pub fn edit_key(
    store: &OrderStore,
    model: &Model,
    entry: &str,
    key: LaurentKey,
    note: &str,
    f: impl Fn(&LocalFunctional) -> Res<Option<LocalFunctional>>,
) -> Res<OrderStore> {
    rebuild(store, model, None, |e| {
        if e.name != entry {
            return Ok(Some(e.clone()));
        }
        let mut laurent = e.laurent.clone();
        let old = laurent.remove(&key).ok_or_else(|| format!("{entry} has no key {key:?}"))?;
        if let Some(new) = f(&old)? {
            laurent.insert(key, new);
        }
        Ok(Some(with_laurent(e, laurent, note)))
    })
}

/// The functional without the monomials of one class.
pub fn without_class(f: &LocalFunctional, class: &[String]) -> Res<LocalFunctional> {
    let parts = f.by_class().map_err(|e| e.to_string())?;
    let mut total = Density::zero();
    for (c, p) in parts {
        if super::sorted_class(&c) != class {
            total = &total + p.density();
        }
    }
    LocalFunctional::integrate(total).map_err(|e| e.to_string())
}

/// The functional with the number of the first monomial of `class` shifted by `by`.
pub fn shifted(fields: &crate::fields::FieldTable, f: &LocalFunctional, class: &[String], by: &Atom) -> Res<LocalFunctional> {
    let ms = f.density().monomials().map_err(|e| e.to_string())?;
    let m = ms
        .iter()
        .find(|m| super::sorted_class(m.fields()) == class)
        .ok_or_else(|| format!("no monomial of class {class:?}"))?;
    // the monomial's structure: its coefficient divided by its number
    let number = match m.coefficient.as_view() {
        AtomView::Mul(x) => x.iter().find(|v| matches!(v, AtomView::Num(_))).map(|v| v.to_owned()),
        AtomView::Num(_) => Some(m.coefficient.clone()),
        _ => None,
    }
    .unwrap_or_else(|| Atom::num(1));
    let unit = m.coefficient.clone() / number;
    let extra = Density::monomial(fields, &unit * by, m.occurrences.clone()).map_err(|e| e.to_string())?;
    LocalFunctional::integrate(f.density() + &extra).map_err(|e| e.to_string())
}

// ------------------------------------------------------------------------------------------ the self-test

/// The sha256 of a text.
pub fn sha256(text: &str) -> String {
    format!("{:x}", Sha256::digest(text.as_bytes()))
}

/// A side read back from its native JSON (the tool's reader path), with its sha256.
pub fn side_of(label: &str, model: Model, store: &OrderStore, ledgers: Vec<Ledger>) -> Res<Side> {
    let text = store.to_native_json().map_err(|e| e.to_string())?;
    let back = OrderStore::from_json(&model, &text).map_err(|e| e.to_string())?;
    Ok(Side { label: label.to_owned(), model, store: back, sha256: Some(sha256(&text)), ledgers })
}

/// One case of the self-test.
#[derive(Clone, Debug)]
pub struct Case {
    /// What is planted.
    pub name: String,
    /// `D1`, `D2`, `D3`.
    pub domain: &'static str,
    /// The refusal expected (`None`: pass).
    pub expected: Option<&'static str>,
    /// What the comparison gave (`None`: pass; `Some("ERR ...")` for an input refusal).
    pub got: Option<String>,
    /// Every failure of the failing stage carries the expected name.
    pub only_expected: bool,
    /// The verdict.
    pub verdict: Value,
}

impl Case {
    /// The case holds.
    pub fn ok(&self) -> bool {
        self.got.as_deref() == self.expected && (self.expected.is_none() || self.only_expected)
    }
}

fn run(name: &str, domain: Domain, a: &Side, b: &Side, scope: Option<&[String]>, expected: Option<&'static str>) -> Case {
    run_with(name, domain, a, b, scope, &Options::default(), expected)
}

fn run_with(
    name: &str,
    domain: Domain,
    a: &Side,
    b: &Side,
    scope: Option<&[String]>,
    options: &Options,
    expected: Option<&'static str>,
) -> Case {
    match compare(domain, a, b, scope, options) {
        Ok(v) => Case {
            name: name.to_owned(),
            domain: domain.as_str(),
            expected,
            got: v.refusal.map(str::to_owned),
            only_expected: v.names().len() <= 1,
            verdict: v.to_json(),
        },
        Err(r) => Case {
            name: name.to_owned(),
            domain: domain.as_str(),
            expected,
            got: Some(r.name.to_owned()),
            only_expected: true,
            verdict: json!({"input_refusal": r.to_string()}),
        },
    }
}

/// The interchange pair of a store: two factors of one class, one key, with the same one-family image and different
/// (number of terms, sum of numbers) ("where the data allow"); a pair of chains preferred.
pub fn interchange_pair(store: &OrderStore, ng: &Model, scope: &[String]) -> Res<Option<(String, String, String)>> {
    let dec = FlavourDecoder::new(ng).map_err(|e| e.to_string())?;
    let mut best: Option<(usize, String, String, String)> = None;
    for e in store.entries().iter().filter(|e| scope.contains(&e.name)) {
        for (key, f) in &e.laurent {
            for (class, part) in f.by_class().map_err(|x| x.to_string())? {
                // one-family image -> factor -> (terms, sum of numbers)
                let mut by: BTreeMap<String, BTreeMap<String, (usize, Atom)>> = BTreeMap::new();
                for m in part.density().monomials().map_err(|x| x.to_string())? {
                    let d = dec.decode(&m).map_err(|x| x.to_string())?;
                    let mut bare = d.factor.clone();
                    bare.powers.clear();
                    let image = format!("{:?}", dec.alphabet().to_one_family(&bare).map_err(|x| x.to_string())?);
                    let slot = by.entry(image).or_default().entry(bare.to_string()).or_insert((0, Atom::new()));
                    slot.0 += 1;
                    slot.1 = &slot.1 + &d.number;
                }
                for ws in by.values() {
                    let ws: Vec<(&String, &(usize, Atom))> = ws.iter().collect();
                    for x in 0..ws.len() {
                        for y in x + 1..ws.len() {
                            if ws[x].1 == ws[y].1 {
                                continue;
                            }
                            let (wa, wb) = (ws[x].0, ws[y].0);
                            let rank = usize::from(!(wa.starts_with('[') && wb.starts_with('[')));
                            if best.as_ref().is_none_or(|b| rank < b.0) {
                                best = Some((rank, wa.clone(), wb.clone(), format!("{} {key:?} {}", e.name, class.join(" "))));
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(best.map(|(_, a, b, at)| (a, b, at)))
}

/// Every comparison of the order on a one-family store `pin` (with its ledger) and a three-family store `three`
/// (`sm`): the lift passes D1, each plant gives exactly its refusal; D3 sees the interchange and the `N_g` shift that
/// D1 cannot; D2 passes on the lowered store and refuses its plants where the data allow.
pub fn selftest(pin: &OrderStore, pin_sha256: Option<String>, pin_ledgers: Vec<Ledger>, three: &OrderStore) -> Res<Vec<Case>> {
    let one = Model::builtin("sm_one_family").map_err(|e| e.to_string())?;
    let sm = Model::builtin("sm").map_err(|e| e.to_string())?;
    let ng = sm_ng()?;
    let rule = standard_rule();
    let lifted = lift(pin, &one, &ng, &rule)?;
    let declared = |s: &str| vec![Ledger::Declared(s.to_owned())];
    let lift_ledger = declared("TEST FIXTURE: the lift of the pin carries the pin's classes; every class computed");
    let a = side_of("A (lift of the pin)", ng.clone(), &lifted, lift_ledger.clone())?;
    // the pin read back through the native writer: the same values; the ledgers are bound to the pin FILE's sha256
    let b = Side { sha256: pin_sha256, ..side_of("B (pin)", one.clone(), pin, pin_ledgers.clone())? };
    let mut cases = vec![run("D1: the lift of the pin", Domain::OneFamily, &a, &b, None, None)];
    let plant = |name: &str, st: Res<OrderStore>| -> Res<Side> { side_of(&format!("A ({name})"), ng.clone(), &st?, lift_ledger.clone()) };
    // entry
    let gone = rebuild(&lifted, &ng, None, |e| Ok((e.name != "E1").then(|| e.clone())));
    cases.push(run("D1: entry E1 deleted", Domain::OneFamily, &plant("no E1", gone)?, &b, None, Some(super::ENTRY_MISSING)));
    // metadata: a relaxed normalisation
    let mut relaxed = lifted.clone();
    relaxed
        .set_restoring_normalisation("DeltaS1", Normalisation::Relaxed(vec!["N4".into()]))
        .map_err(|e| e.to_string())?;
    cases.push(run("D1: DeltaS1 relaxed (N4)", Domain::OneFamily, &plant("relaxed", Ok(relaxed))?, &b, None, Some(super::ENTRY_METADATA)));
    // window
    let t3 = rebuild(&lifted, &ng, Some(3), |e| Ok(Some(e.clone())));
    cases.push(run("D1: target 3 (wrong windows)", Domain::OneFamily, &plant("target 3", t3)?, &b, None, Some(super::WINDOW_DIFFERS)));
    // key
    let nokey = edit_key(&lifted, &ng, "deltaS1_eta", (1, -1), "key (1, -1) deleted", |_| Ok(None));
    cases.push(run("D1: deltaS1_eta key (1, -1) deleted", Domain::OneFamily, &plant("no key", nokey)?, &b, None, Some(super::KEY_MISSING)));
    // an entry without a key table, on both sides
    let extra = |s: &OrderStore, m: &Model| -> Res<OrderStore> {
        let mut out = s.clone();
        let e = s.entry("DeltaS1").ok_or("DeltaS1")?;
        let mut n = e.clone();
        n.name = "Xi1".into();
        out.add(n).map_err(|x| x.to_string())?;
        let _ = m;
        Ok(out)
    };
    let a_x = plant("entry Xi1", extra(&lifted, &ng))?;
    let b_x = Side { sha256: None, ..side_of("B (pin + Xi1)", one.clone(), &extra(pin, &one)?, pin_ledgers.clone())? };
    cases.push(run("D1: an entry without a key table", Domain::OneFamily, &a_x, &b_x, None, Some(super::KEY_UNEXPECTED)));
    // decode: an untyped word ([y_u]_(0,0) -> [y_d]_(0,0) on Q Ubar H... )
    let map: BTreeMap<String, FlavourFactor> =
        [("[y_u]_(0,0)".to_owned(), FlavourFactor::parse("[y_d]_(0,0)").map_err(|e| e.to_string())?)].into_iter().collect();
    let untyped = rewrite(&lifted, &ng, &map, "[y_u] -> [y_d] (untyped)");
    cases.push(run("D1: an untyped word", Domain::OneFamily, &plant("untyped", untyped)?, &b, None, Some(super::FLAVOUR_SPLIT)));
    // classes: a class outside the enumeration (H H H Hdag Hdag Hdag, dimension 6)
    let outside = edit_key(&lifted, &ng, "deltaS1", (0, -1), "a dimension-6 class added", |f| {
        let w = Space::Fundamental { factor: "W".into(), dim: 2 };
        let mut occ = Vec::new();
        for _ in 0..3 {
            let l = fresh(&w);
            occ.push(Occurrence::new("H", vec![l.clone()]));
            occ.push(Occurrence::new("Hdag", vec![l]));
        }
        let d = Density::monomial(ng.fields(), Atom::num(1), occ).map_err(|e| e.to_string())?;
        Ok(Some(LocalFunctional::integrate(f.density() + &d).map_err(|e| e.to_string())?))
    });
    cases.push(run("D1: a class outside the enumeration", Domain::OneFamily, &plant("outside", outside)?, &b, None, Some(super::CLASS_OUTSIDE)));
    // ledger: none, and a class with data recorded as proved empty
    let no_ledger = side_of("A (no ledger)", ng.clone(), &lifted, Vec::new())?;
    cases.push(run("D1: no class ledger", Domain::OneFamily, &no_ledger, &b, None, Some(super::LEDGER)));
    let every = super::enumeration(&ng).map_err(|e| e.to_string())?;
    let total = every[0].len() + every[1].len();
    let a_plain = side_of("A (Q Qbar proved empty)", ng.clone(), &lifted, Vec::new())?;
    let step = |proved_empty: BTreeSet<Vec<String>>, store_sha256: Option<String>| Ledger::Step {
        source: "TEST FIXTURE".into(),
        record_sha256: None,
        target: lifted.target(),
        primes: BTreeSet::new(),
        order: 1,
        lower_sha256: None,
        store_sha256,
        plan_classes: total,
        one_to_one: true,
        proved_empty,
    };
    let bad = step([class_of(&["Q", "Qbar"])].into_iter().collect(), a_plain.sha256.clone());
    let a_bad = Side { ledgers: vec![bad], ..side_of("A (Q Qbar proved empty)", ng.clone(), &lifted, Vec::new())? };
    cases.push(run("D1: a class with data recorded as proved empty", Domain::OneFamily, &a_bad, &b, None, Some(super::LEDGER)));
    // ledger binding: the lowest step ledger of the pin bound to another store
    let mut chain = pin_ledgers.clone();
    let lowest = chain
        .iter_mut()
        .filter_map(|l| match l {
            Ledger::Step { order, store_sha256, .. } => Some((*order, store_sha256)),
            Ledger::Declared(_) => None,
        })
        .min_by_key(|x| x.0);
    match lowest {
        Some((order, sha)) => {
            *sha = Some("0".repeat(64));
            let b_chain = Side { ledgers: chain.clone(), sha256: b.sha256.clone(), ..side_of("B (pin, ledger bound elsewhere)", one.clone(), pin, Vec::new())? };
            cases.push(run(
                &format!("D1: the order-{order} ledger of the pin bound to another store"),
                Domain::OneFamily,
                &a,
                &b_chain,
                None,
                Some(super::LEDGER),
            ));
        }
        None => cases.push(Case {
            name: "D1: a ledger bound to another store: the pin has no step ledger (not run)".into(),
            domain: "D1",
            expected: None,
            got: None,
            only_expected: true,
            verdict: json!({"not_run": "declared ledgers only"}),
        }),
    }
    // A step ledger on a side without a file digest cannot be bound
    let good = step(BTreeSet::new(), a_plain.sha256.clone());
    let a_nosha = Side { ledgers: vec![good.clone()], sha256: None, ..side_of("A (no digest)", ng.clone(), &lifted, Vec::new())? };
    cases.push(run("D1: a step ledger on a store without a file digest (F1)", Domain::OneFamily, &a_nosha, &b, None, Some(super::LEDGER)));
    // ... and a bound one passes the ledger stage (control)
    let others = Ledger::Declared("TEST FIXTURE: entries of other loop orders".into());
    let a_bound = Side { ledgers: vec![good, others], ..side_of("A (bound step ledger)", ng.clone(), &lifted, Vec::new())? };
    cases.push(run("D1: the lift with a bound step ledger (control)", Domain::OneFamily, &a_bound, &b, None, None));
    // An entry whose every coefficient is zero still needs its ledger (scope = that entry, no ledgers)
    let zero_e1 = rebuild(&lifted, &ng, None, |e| {
        if e.name != "E1" {
            return Ok(Some(e.clone()));
        }
        let laurent: BTreeMap<LaurentKey, LocalFunctional> = e.laurent.keys().map(|k| (*k, LocalFunctional::default())).collect();
        Ok(Some(with_laurent(e, laurent, "every coefficient zero")))
    })?;
    let zero_pin = rebuild(pin, &one, None, |e| {
        if e.name != "E1" {
            return Ok(Some(e.clone()));
        }
        let laurent: BTreeMap<LaurentKey, LocalFunctional> = e.laurent.keys().map(|k| (*k, LocalFunctional::default())).collect();
        Ok(Some(with_laurent(e, laurent, "every coefficient zero")))
    })?;
    let a_z = side_of("A (E1 zero, no ledger)", ng.clone(), &zero_e1, Vec::new())?;
    let b_z = Side { sha256: None, ..side_of("B (E1 zero, no ledger)", one.clone(), &zero_pin, Vec::new())? };
    let only_e1 = vec!["E1".to_owned()];
    cases.push(run("D1: an all-zero entry without ledgers", Domain::OneFamily, &a_z, &b_z, Some(&only_e1), Some(super::LEDGER)));
    // Flavour content leaking into the rest
    let dec = FlavourDecoder::new(&ng).map_err(|e| e.to_string())?;
    let leak = |what: &str, by: Atom| -> Res<Side> {
        let st = edit_key(&lifted, &ng, "deltaS1", (0, -1), what, |f| {
            let mut out = Vec::new();
            for m in f.density().monomials().map_err(|e| e.to_string())? {
                let d = dec.decode(&m).map_err(|e| e.to_string())?;
                if d.factor.to_string() == "Tr(y_u y_u^dag)" {
                    out.push(Monomial { coefficient: &(&d.number * &d.rest) * &by, occurrences: d.stripped });
                } else {
                    out.push(m);
                }
            }
            let d = Density::from_monomials(ng.fields(), out).map_err(|e| e.to_string())?;
            Ok(Some(LocalFunctional::integrate(d).map_err(|e| e.to_string())?))
        });
        plant(what, st)
    };
    let real_y = Atom::var(parameter(&one, "y_u").map_err(|e| e.to_string())?);
    let complex_y = Atom::var(parameter_symbol("y_u", false));
    cases.push(run(
        "D1: Tr(y_u y_u^dag) replaced by the one-family real scalar y_u^2",
        Domain::OneFamily,
        &leak("real y_u^2", &real_y * &real_y)?,
        &b,
        None,
        Some(super::FLAVOUR_SPLIT),
    ));
    cases.push(run(
        "D3: Tr(y_u y_u^dag) replaced by a bare complex y_u^2",
        Domain::Words,
        &leak("bare complex y_u^2", &complex_y * &complex_y)?,
        &a,
        None,
        Some(super::FLAVOUR_SPLIT),
    ));
    let ngs = Atom::var(parameter_symbol("N_g", true));
    let inverse = map_terms(&lifted, &ng, "N_g -> N_g^-1", |m| {
        let coefficient = m.coefficient.replace_map(|view, _, out| {
            if view == ngs.as_view() {
                **out = Atom::num(1) / ngs.clone();
            }
        });
        Ok(vec![Monomial { coefficient, occurrences: m.occurrences.clone() }])
    });
    cases.push(run("D3: N_g -> N_g^-1", Domain::Words, &plant("N_g^-1", inverse)?, &a, None, Some(super::FLAVOUR_SPLIT)));
    // A power of N_g beyond the loop order (no panic) and a floating-point coefficient
    let high = map_terms(&lifted, &ng, "N_g -> N_g^41", |m| {
        let coefficient = m.coefficient.replace_map(|view, _, out| {
            if view == ngs.as_view() {
                **out = ngs.pow(Atom::num(41));
            }
        });
        Ok(vec![Monomial { coefficient, occurrences: m.occurrences.clone() }])
    });
    cases.push(run("D3: N_g -> N_g^41", Domain::Words, &plant("N_g^41", high)?, &a, None, Some(super::FLAVOUR_SPLIT)));
    let float = edit_key(&lifted, &ng, "deltaS1", (0, -1), "a floating-point coefficient", |f| {
        let mut ms = f.density().monomials().map_err(|e| e.to_string())?;
        let half = Atom::num(symbolica::domains::float::Float::with_val(53, 0.5));
        if let Some(m) = ms.first_mut() {
            m.coefficient = &m.coefficient * &half;
        }
        let d = Density::from_monomials(ng.fields(), ms).map_err(|e| e.to_string())?;
        Ok(Some(LocalFunctional::integrate(d).map_err(|e| e.to_string())?))
    });
    // The store itself refuses such a coefficient, so the comparison never meets one: its own refusal is a second guard
    let (got, text) = match float {
        Ok(_) => (None, "the store took it".to_owned()),
        Err(e) if e.contains("an inexact (floating-point) coefficient (refused)") => (Some(super::NOT_EXACT.to_owned()), e),
        Err(e) => (Some(format!("ERR {e}")), e),
    };
    cases.push(Case {
        name: "D3: a floating-point coefficient, refused by the store".into(),
        domain: Domain::Words.as_str(),
        expected: Some(super::NOT_EXACT),
        got,
        only_expected: true,
        verdict: json!({"refused_by_the_store": text}),
    });
    // A bookkeeping-B entry with an unknown name on both sides; an empty scope; an entry twice in the scope
    let bogus = |s: &OrderStore| -> Res<OrderStore> {
        let mut out = s.clone();
        let mut n = s.entry("E1").ok_or("E1")?.clone();
        n.name = "Bogus1".into();
        out.add(n).map_err(|x| x.to_string())?;
        Ok(out)
    };
    let a_bogus = plant("Bogus1", bogus(&lifted))?;
    let b_bogus = Side { sha256: None, ..side_of("B (pin + Bogus1)", one.clone(), &bogus(pin)?, pin_ledgers.clone())? };
    cases.push(run("D1: a bookkeeping-B entry named Bogus1 on both sides", Domain::OneFamily, &a_bogus, &b_bogus, None, Some(super::KEY_UNEXPECTED)));
    let none: Vec<String> = Vec::new();
    cases.push(run("D1: an empty scope", Domain::OneFamily, &a, &b, Some(&none), Some(super::INPUT)));
    let twice = vec!["deltaS1".to_owned(), "deltaS1".to_owned()];
    cases.push(run("D1: an entry twice in the scope", Domain::OneFamily, &a, &b, Some(&twice), Some(super::INPUT)));
    // An empty declared ledger
    let a_empty = side_of("A (empty declared ledger)", ng.clone(), &lifted, vec![Ledger::Declared("  ".into())])?;
    cases.push(run("D1: an empty declared ledger", Domain::OneFamily, &a_empty, &b, None, Some(super::LEDGER)));
    // a zero key omitted: refused under strict coverage, with or without a provenance (no option admits an absent key)
    // the zero key of largest tag power among the entries with two keys or more (its omission may move the window)
    let zero_key = lifted
        .entries()
        .iter()
        .filter(|e| e.laurent.len() > 1)
        .flat_map(|e| e.laurent.iter().filter(|(_, c)| c.is_zero()).map(move |(k, _)| (e.name.clone(), *k)))
        .max_by_key(|(_, k)| k.0);
    if let Some((ze, zk)) = zero_key {
        let st0 = edit_key(&lifted, &ng, &ze, zk, "a zero key omitted", |_| Ok(None))?;
        let moved = st0.entry(&ze).map(|e| e.window(st0.target())) != lifted.entry(&ze).map(|e| e.window(lifted.target()));
        let st = plant("zero key omitted", Ok(st0))?;
        let expect = if moved { super::WINDOW_DIFFERS } else { super::KEY_MISSING };
        let strict = run(&format!("D1: the zero key {zk:?} of {ze} omitted (strict)"), Domain::OneFamily, &st, &b, None, Some(expect));
        cases.push(strict);
        // The same store, its provenance naming the store that omits its zero keys as `lifted_from_sha256` (what the
        // CLI's `lift` writes); the same side label, so that the verdict can be compared with the strict one
        let mut prov0 = edit_key(&lifted, &ng, &ze, zk, "a zero key omitted", |_| Ok(None))?;
        prov0.set_provenance(json!({"test_fixture": "provenance naming 6c173efa...", "lifted_from_sha256": PROVENANCE_PLANT_SHA256}));
        let prov = plant("zero key omitted", Ok(prov0))?;
        let name = format!("D1: the zero key {zk:?} of {ze} omitted, provenance lifted_from_sha256 6c173efa... (it admits nothing)");
        cases.push(run(&name, Domain::OneFamily, &prov, &b, None, Some(expect)));
        // A NON-zero key of Lambda1 omitted, with the same provenance
        let nonzero = {
            let e = lifted.entry("Lambda1").ok_or("Lambda1")?;
            e.laurent.iter().filter(|(k, c)| !c.is_zero() && k.0 > 0).map(|(k, _)| *k).next()
        };
        if let Some(nk) = nonzero {
            let mut st0 = edit_key(&lifted, &ng, "Lambda1", nk, "a non-zero key omitted", |_| Ok(None))?;
            st0.set_provenance(json!({"test_fixture": "provenance naming 6c173efa...", "lifted_from_sha256": PROVENANCE_PLANT_SHA256}));
            let st = plant("Lambda1 key omitted", Ok(st0))?;
            let name = format!("D1: the non-zero key {nk:?} of Lambda1 omitted, provenance lifted_from_sha256 6c173efa...");
            cases.push(run(&name, Domain::OneFamily, &st, &b, None, Some(super::KEY_MISSING)));
        }
    }
    // presence: one class of one key deleted
    let qq = class_of(&["Q", "Qbar"]);
    let noclass = edit_key(&lifted, &ng, "deltaS1", (0, -1), "class Q Qbar deleted", |f| Ok(Some(without_class(f, &qq)?)));
    cases.push(run("D1: class Q Qbar of deltaS1 (0, -1) deleted", Domain::OneFamily, &plant("no class", noclass)?, &b, None, Some(super::CLASS_ONE_SIDED)));
    // values: a coefficient shifted by the product of the producer's two primes
    let p = crate::exact::PrimeField::standard().p() as i64;
    let q = crate::exact::PrimeField::second().p() as i64;
    let by = Atom::num(p) * Atom::num(q);
    let shift = edit_key(&lifted, &ng, "deltaS1", (0, -1), "a coefficient shifted by p_standard * p_second", |f| {
        Ok(Some(shifted(ng.fields(), f, &qq, &by)?))
    });
    cases.push(run("D1: a coefficient shifted by p_standard * p_second", Domain::OneFamily, &plant("shifted", shift)?, &b, None, Some(super::VALUE_DIFFERS)));
    // the interchange [AB] <-> [BA] and the N_g shift: D1 passes, D3 refuses
    let (ab, ba) = (rule.pairs[0].3.clone(), rule.pairs[0].4.clone());
    let swap: BTreeMap<String, FlavourFactor> = [
        (ab.clone(), FlavourFactor::parse(&ba).map_err(|e| e.to_string())?),
        (ba.clone(), FlavourFactor::parse(&ab).map_err(|e| e.to_string())?),
    ]
    .into_iter()
    .collect();
    let swapped = plant("[AB] <-> [BA]", rewrite(&lifted, &ng, &swap, "[AB] <-> [BA]"))?;
    cases.push(run("D1: [AB] <-> [BA] (invisible at one family)", Domain::OneFamily, &swapped, &b, None, None));
    let a3 = side_of("B (the lift, unswapped)", ng.clone(), &lifted, lift_ledger.clone())?;
    cases.push(run("D3: the lift against itself", Domain::Words, &a, &a3, None, None));
    cases.push(run("D3: [AB] <-> [BA] against the unswapped lift", Domain::Words, &swapped, &a3, None, Some(super::VALUE_DIFFERS)));
    let ngs = plant("N_g -> 2 N_g - 1", shift_ng(&lifted, &ng))?;
    cases.push(run("D1: N_g -> 2 N_g - 1 (invisible at one family)", Domain::OneFamily, &ngs, &b, None, None));
    cases.push(run("D3: N_g -> 2 N_g - 1 against the lift", Domain::Words, &ngs, &a3, None, Some(super::VALUE_DIFFERS)));
    // D2 on the lowered three-family store
    let scope: Vec<String> = vec!["deltaS1".into(), "DeltaS1".into()];
    let bb: BTreeSet<Vec<String>> = rule.ng_classes.clone();
    let lowered = lower(three, 3, &ng, &scope, &bb)?;
    let three_ledger = declared("TEST FIXTURE: the three-family fixture; every class computed");
    let a2 = side_of("A (lowered from three families)", ng.clone(), &lowered, three_ledger.clone())?;
    let b2 = Side { sha256: None, ..side_of("B (three families)", sm.clone(), three, three_ledger.clone())? };
    cases.push(run("D2: the lowered store", Domain::ThreeFamily, &a2, &b2, Some(&scope), None));
    // (B B already carries (c/3) N_g in the lowered store: the bound k + #traces <= 1 keeps it out)
    let gauge: Vec<Vec<String>> = [vec!["G", "G", "G"], vec!["W", "W", "W"], vec!["G", "G", "G", "G"], vec!["W", "W", "W", "W"]]
        .iter()
        .map(|c| class_of(c))
        .collect();
    let ngs3 = Atom::var(parameter_symbol("N_g", true));
    let split = &(&Atom::num(4) * &ngs3) - &Atom::num(11);
    let split_store = edit_key(&lowered, &ng, "deltaS1", (0, -1), "c -> (4 N_g - 11) c on the pure-gauge classes", |f| {
        let mut out = Vec::new();
        for m in f.density().monomials().map_err(|e| e.to_string())? {
            if gauge.contains(&super::sorted_class(m.fields())) {
                out.push(Monomial { coefficient: &m.coefficient * &split, occurrences: m.occurrences.clone() });
            } else {
                out.push(m);
            }
        }
        let d = Density::from_monomials(ng.fields(), out).map_err(|e| e.to_string())?;
        Ok(Some(LocalFunctional::integrate(d).map_err(|e| e.to_string())?))
    });
    let f5 = run(
        "D2: c -> (4 N_g - 11) c on G G G, W W W, G G G G, W W W W of deltaS1 (equal at N_g = 3)",
        Domain::ThreeFamily,
        &plant("lowered, (4 N_g - 11) c", split_store)?,
        &b2,
        Some(&scope),
        None,
    );
    cases.push(f5);
    let ng2 = plant("lowered, N_g -> 2 N_g - 1", shift_ng(&lowered, &ng))?;
    cases.push(run("D2: N_g -> 2 N_g - 1", Domain::ThreeFamily, &ng2, &b2, Some(&scope), Some(super::VALUE_DIFFERS)));
    // (an order-1 common entry has one key: a missing key is a missing entry)
    let nok = plant("lowered, no DeltaS1", rebuild(&lowered, &ng, None, |e| Ok((e.name != "DeltaS1").then(|| e.clone()))))?;
    cases.push(run("D2: entry DeltaS1 deleted", Domain::ThreeFamily, &nok, &b2, Some(&scope), Some(super::ENTRY_MISSING)));
    match interchange_pair(&lowered, &ng, &scope)? {
        Some((wa, wb, at)) => {
            let swap: BTreeMap<String, FlavourFactor> = [
                (wa.clone(), FlavourFactor::parse(&wb).map_err(|e| e.to_string())?),
                (wb.clone(), FlavourFactor::parse(&wa).map_err(|e| e.to_string())?),
            ]
            .into_iter()
            .collect();
            let sw = plant("lowered, interchange", rewrite(&lowered, &ng, &swap, "interchange"))?;
            cases.push(run(&format!("D2: {wa} <-> {wb} (found at {at})"), Domain::ThreeFamily, &sw, &b2, Some(&scope), Some(super::VALUE_DIFFERS)));
        }
        None => cases.push(Case {
            name: "D2: interchange: the data hold no pair of words with one one-family image (not run)".into(),
            domain: "D2",
            expected: None,
            got: None,
            only_expected: true,
            verdict: json!({"not_run": "the data do not allow"}),
        }),
    }
    // input: a domain whose reference model does not fit
    cases.push(run("D1 against a three-family store (input)", Domain::OneFamily, &a, &b2, None, Some(super::INPUT)));
    Ok(cases)
}
