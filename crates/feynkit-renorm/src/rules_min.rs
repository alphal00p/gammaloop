//! Vertex rules in their minimal form ("minimal number of Lorentz structures
//! per vertex rule", "never splitting with projectors unnecessarily", an
//! evanescent rule evanescent at sight).
//!
//! Every rule the model writer emits goes through [`minimise_document`]
//! ([`crate::writer`] calls it on the document it built), and the same pass
//! turns an existing model file into its minimal form ([`minimise_model_text`],
//! the command `feynkit-rules-min`). There is no option to keep the old form.
//!
//! # The minimal form
//!
//! A rule is ONE object, `sum_ij coupling_ij colour_i Lorentz_j`. It is
//! brought to its canonical form ([`lorentz`]: the FULL SPLIT; momentum
//! conservation is not used, no momentum is traded) with its couplings as
//! Laurent polynomials in the input parameters ([`poly`]). Then:
//!
//! 1. couplings: a basis of the rule's coupling polynomials (the distinct
//!    polynomials up to an exact number, fewest monomials first); the rule is
//!    a set of Lorentz vectors `V(colour, basis polynomial)`;
//! 2. structures: three decompositions are built, (a) one coupling per basis
//!    polynomial and the distinct `V` as structures, (b) the distinct `V` up to
//!    an exact number, (c) a basis of the span of all `V` (the fewest possible
//!    structures), chosen greedily from the `V` and their single-shape pieces;
//!    kept: the fewest Lorentz structures, then no two proportional couplings
//!    in one colour structure, then the fewest couplings, then the fewest
//!    terms (`coupling x colour x term` products);
//! 3. inside a structure the fewest terms ([`search`]): full objects where the
//!    barred and the hatted part carry the same coefficient, no projector
//!    where the coupling is vector-like, `gamma5` for `PR - PL`, a projector
//!    only where it removes a term; an evanescent shape is written with a
//!    hatted object in every term where that costs no term;
//! 4. the Levi-Civita tensor is held with `eps^{0123} = +1`, the file head
//!    `Epsilon` being `-eps` ([`lorentz::FILE_EPSILON_SIGN`], the value of
//!    `feynkit_model::levi_civita::file_sign`).
//!
//! # Exactness (fail closed)
//!
//! Every minimised rule is checked against the rule it replaces (a) by an
//! exact difference of canonical forms (the written minimal structures are
//! parsed and split again) and (b) by explicit matrices ([`explicit`]) in
//! `D = 6` and `D = 8` over two primes (two sample sets). A rule that fails
//! either check, or that the pass cannot read, is kept as it is and listed by
//! name with the reason in [`Minimised::kept`].

pub mod explicit;
pub mod lorentz;
pub mod num;
pub mod poly;
pub mod review;
pub mod search;

use std::collections::{BTreeMap, BTreeSet};

use thiserror::Error;

use crate::exact::PrimeField;
use crate::store::json::Json;

use lorentz::{Mono, Split, WTerm, shape_of, split_structure, structure_text};
use num::Q;
use poly::Poly;

/// Errors of the pass (a document it cannot read at all).
#[derive(Debug, Error, PartialEq, Eq)]
pub enum RulesMinError {
    /// The document lacks a table or has an unreadable record.
    #[error("rules_min: {0}")]
    Input(String),
    /// The explicit check's fields disagree: refused by name, never a rule kept as if the check had
    /// simply failed.
    #[error("rules_min: the explicit check is refused: {0}")]
    Fields(crate::exact::FieldsRefusal),
}

/// Why the explicit check of a replacement did not decide.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum ExplicitError {
    /// A structure or a coupling cannot be evaluated.
    #[error("{0}")]
    Structure(String),
    /// The fields of [`crate::exact::decision_fields`] disagree.
    #[error(transparent)]
    Fields(crate::exact::FieldsRefusal),
}

fn input(m: impl Into<String>) -> RulesMinError {
    RulesMinError::Input(m.into())
}

/// The record of one rule.
#[derive(Clone, Debug, PartialEq)]
pub struct RuleRecord {
    /// The rule's name (unchanged by the pass).
    pub name: String,
    /// Lorentz structures, couplings and terms before.
    pub before: (usize, usize, usize),
    /// The same after.
    pub after: (usize, usize, usize),
    /// The exact difference vanished.
    pub exact: bool,
    /// The explicit-matrix check agreed on every sample.
    pub explicit: bool,
    /// Notes of the search.
    pub flags: Vec<String>,
}

/// The result of the pass.
#[derive(Clone, Debug)]
pub struct Minimised {
    /// The minimal document.
    pub document: Json,
    /// One record per rule, in file order.
    pub rules: Vec<RuleRecord>,
    /// Rules kept as they are, with the reason.
    pub kept: Vec<(String, String)>,
}

/// A rule in minimal form, before naming.
#[derive(Clone, Debug)]
pub struct MinimalRule {
    /// Structures: written terms with exact coefficients.
    pub structures: Vec<Vec<(Q, WTerm)>>,
    /// Couplings per (colour, structure).
    pub table: BTreeMap<(usize, usize), Poly>,
    /// Notes.
    pub flags: Vec<String>,
}

type Vector = BTreeMap<String, Q>;

/// Rank of a set of vectors and, with a target, the coefficients that give it.
fn rank_solve(vectors: &[Vector], target: Option<&Vector>) -> (usize, Option<Vec<Q>>) {
    let mut keys: BTreeSet<&String> = vectors.iter().flat_map(|v| v.keys()).collect();
    if let Some(t) = target {
        keys.extend(t.keys());
    }
    let n = vectors.len();
    let mut rows: Vec<Vec<Q>> = keys
        .iter()
        .map(|k| {
            let mut r: Vec<Q> = vectors
                .iter()
                .map(|v| v.get(*k).cloned().unwrap_or_else(Q::zero))
                .collect();
            if let Some(t) = target {
                r.push(t.get(*k).cloned().unwrap_or_else(Q::zero));
            }
            r
        })
        .collect();
    let m = rows.len();
    let mut piv = Vec::new();
    let mut r = 0;
    for col in 0..n {
        let Some(pr) = (r..m).find(|&i| !rows[i][col].is_zero()) else {
            continue;
        };
        rows.swap(r, pr);
        let inv = rows[r][col].inv();
        rows[r] = rows[r].iter().map(|x| x.mul(&inv)).collect();
        for i in 0..m {
            if i != r && !rows[i][col].is_zero() {
                let fct = rows[i][col].clone();
                let rr = rows[r].clone();
                rows[i] = rows[i]
                    .iter()
                    .zip(&rr)
                    .map(|(a, b)| a.sub(&fct.mul(b)))
                    .collect();
            }
        }
        piv.push(col);
        r += 1;
    }
    if target.is_none() {
        return (r, None);
    }
    if (r..m).any(|i| !rows[i][n].is_zero()) {
        return (r, None);
    }
    let mut x = vec![Q::zero(); n];
    for (i, col) in piv.iter().enumerate() {
        x[*col] = rows[i][n].clone();
    }
    (r, Some(x))
}

fn pvec(p: &Poly) -> Vector {
    p.iter()
        .map(|(m, c)| (poly::mono_text(m), c.clone()))
        .collect()
}

fn svec(v: &Split) -> Vector {
    v.iter()
        .map(|(m, c)| (format!("{m:?}"), c.clone()))
        .collect()
}

/// The coefficients of a written structure made coprime integers with the
/// first one positive (real ratios), and the factor taken out.
fn normalise(terms: &[(Q, WTerm)]) -> (Q, Vec<(Q, WTerm)>) {
    let c0 = terms[0].0.clone();
    let rel: Vec<Q> = terms.iter().map(|(c, _)| c.div(&c0)).collect();
    if rel.iter().any(|q| !q.is_real()) {
        return (
            c0.clone(),
            terms.iter().map(|(c, t)| (c.div(&c0), t.clone())).collect(),
        );
    }
    let mut g = rel[0].re.clone();
    for q in &rel[1..] {
        g = g.gcd(&q.re);
    }
    let g = Q::real(g.abs());
    (
        c0.mul(&g),
        rel.iter()
            .zip(terms)
            .map(|(q, (_, t))| (q.div(&g), t.clone()))
            .collect(),
    )
}

/// The value of a rule in canonical form: `(colour, term) -> coupling polynomial`.
pub fn rule_value(
    couplings: &[Vec<Option<Poly>>],
    structures: &[Split],
) -> BTreeMap<(usize, Mono), Poly> {
    let mut r: BTreeMap<(usize, Mono), Poly> = BTreeMap::new();
    for (ci, row) in couplings.iter().enumerate() {
        for (li, g) in row.iter().enumerate() {
            let Some(g) = g else { continue };
            for (m, c) in &structures[li] {
                let e = r.entry((ci, m.clone())).or_default();
                *e = poly::add(e, g, c);
            }
        }
    }
    r.retain(|_, p| !p.is_empty());
    r
}

/// The minimal form of one rule (couplings by colour and old structure).
pub fn minimise_rule(couplings: &[Vec<Option<Poly>>], structures: &[Split]) -> MinimalRule {
    let r = rule_value(couplings, structures);
    let mut flags = Vec::new();
    // basis of the coupling polynomials
    let mut distinct: BTreeMap<String, Poly> = BTreeMap::new();
    for p in r.values() {
        let (k, _) = poly::normal(p);
        distinct.entry(k).or_insert_with(|| p.clone());
    }
    let mut cands: Vec<Poly> = distinct.into_values().collect();
    cands.sort_by_key(|p| (p.len(), poly::text(p)));
    let mut basis: Vec<Poly> = Vec::new();
    for p in cands {
        let mut vs: Vec<Vector> = basis.iter().map(pvec).collect();
        vs.push(pvec(&p));
        if rank_solve(&vs, None).0 == vs.len() {
            let (_, c0) = poly::normal(&p);
            basis.push(poly::scale(&p, &c0.inv()));
        }
    }
    let bv: Vec<Vector> = basis.iter().map(pvec).collect();
    let mut v: BTreeMap<(usize, usize), Split> = BTreeMap::new();
    for ((ci, m), p) in &r {
        let x = rank_solve(&bv, Some(&pvec(p)))
            .1
            .expect("in the span of its own basis");
        for (k, xk) in x.iter().enumerate() {
            if !xk.is_zero() {
                let e = v
                    .entry((*ci, k))
                    .or_default()
                    .entry(m.clone())
                    .or_insert_with(Q::zero);
                *e = e.add(xk);
            }
        }
    }
    for s in v.values_mut() {
        s.retain(|_, c| !c.is_zero());
    }
    v.retain(|_, s| !s.is_empty());

    let score = |structs: &[(Vec<(Q, WTerm)>, Split)], table: &BTreeMap<(usize, usize), Poly>| {
        let ncoup = table
            .values()
            .map(poly::text)
            .collect::<BTreeSet<_>>()
            .len();
        let colours: BTreeSet<usize> = table.keys().map(|k| k.0).collect();
        let mut viol = 0;
        for c in colours {
            let ps: Vec<&Poly> = table
                .iter()
                .filter(|(k, _)| k.0 == c)
                .map(|(_, p)| p)
                .collect();
            viol += ps
                .iter()
                .map(|p| poly::text(p))
                .collect::<BTreeSet<_>>()
                .len()
                - ps.iter()
                    .map(|p| poly::normal(p).0)
                    .collect::<BTreeSet<_>>()
                    .len();
        }
        let nterms: usize = table.keys().map(|(_, j)| structs[*j].0.len()).sum();
        (structs.len(), viol > 0, ncoup, nterms)
    };
    type Built = (
        (usize, bool, usize, usize),
        Vec<(Vec<(Q, WTerm)>, Split)>,
        BTreeMap<(usize, usize), Poly>,
    );
    let build = |chosen: &[(Vec<(Q, WTerm)>, Split)]| -> Built {
        let mut structs = Vec::new();
        for (terms, sv) in chosen {
            let (lam, tn) = normalise(terms);
            let inv = lam.inv();
            structs.push((
                tn,
                sv.iter()
                    .map(|(m, c)| (m.clone(), c.mul(&inv)))
                    .collect::<Split>(),
            ));
        }
        let svs: Vec<Vector> = structs.iter().map(|(_, s)| svec(s)).collect();
        let mut table: BTreeMap<(usize, usize), Poly> = BTreeMap::new();
        for ((ci, k), vv) in &v {
            let x = rank_solve(&svs, Some(&svec(vv)))
                .1
                .expect("in the span of the chosen structures");
            for (j, xj) in x.iter().enumerate() {
                if !xj.is_zero() {
                    let e = table.entry((*ci, j)).or_default();
                    *e = poly::add(e, &basis[*k], xj);
                }
            }
        }
        table.retain(|_, p| !p.is_empty());
        (score(&structs, &table), structs, table)
    };
    // (a) one coupling per basis polynomial
    let strict = || -> Built {
        let mut scale_of: BTreeMap<usize, Q> = BTreeMap::new();
        let mut structs: Vec<(Vec<(Q, WTerm)>, Split)> = Vec::new();
        let mut seen: BTreeMap<String, usize> = BTreeMap::new();
        let mut table: BTreeMap<(usize, usize), Poly> = BTreeMap::new();
        for ((ci, k), vv) in &v {
            let (terms, _) = search::minimal_writing(vv);
            let sc = scale_of
                .entry(*k)
                .or_insert_with(|| normalise(&terms).0)
                .clone();
            let inv = sc.inv();
            let sv: Split = vv.iter().map(|(m, c)| (m.clone(), c.mul(&inv))).collect();
            let key = format!("{:?}", svec(&sv));
            let j = *seen.entry(key).or_insert_with(|| {
                structs.push((
                    terms
                        .iter()
                        .map(|(c, t)| (c.mul(&inv), t.clone()))
                        .collect(),
                    sv.clone(),
                ));
                structs.len() - 1
            });
            let e = table.entry((*ci, j)).or_default();
            *e = poly::add(e, &basis[*k], &sc);
        }
        table.retain(|_, p| !p.is_empty());
        (score(&structs, &table), structs, table)
    };
    let mut writings: Vec<(Vec<(Q, WTerm)>, Split)> = Vec::new();
    for vv in v.values() {
        let (terms, fl) = search::minimal_writing(vv);
        flags.extend(fl);
        writings.push((terms, vv.clone()));
    }
    let all: Vec<Vector> = v.values().map(svec).collect();
    let rank = rank_solve(&all, None).0;
    let mut distinct_w: Vec<(Vec<(Q, WTerm)>, Split)> = Vec::new();
    for w in &writings {
        if distinct_w
            .iter()
            .all(|d| rank_solve(&[svec(&d.1), svec(&w.1)], None).0 == 2)
        {
            distinct_w.push(w.clone());
        }
    }
    let mut best = strict();
    let b = build(&distinct_w);
    if b.0 < best.0 {
        best = b;
    }
    if distinct_w.len() > rank {
        type Candidate = (usize, usize, Vec<(Q, WTerm)>, Split);
        let mut pool: Vec<Candidate> = distinct_w
            .iter()
            .map(|(t, s)| (t.len(), 0, t.clone(), s.clone()))
            .collect();
        for vv in v.values() {
            let mut by: BTreeMap<lorentz::ShapeKey, Split> = BTreeMap::new();
            for (m, c) in vv {
                by.entry(shape_of(m).0)
                    .or_default()
                    .insert(m.clone(), c.clone());
            }
            for piece in by.into_values() {
                let (t, _) = search::minimal_writing(&piece);
                pool.push((t.len(), 1, t, piece));
            }
        }
        pool.sort_by_key(|c| (c.0, c.1, format!("{:?}", c.2)));
        let mut chosen: Vec<(Vec<(Q, WTerm)>, Split)> = Vec::new();
        for c in pool {
            if chosen.len() == rank {
                break;
            }
            let mut trial: Vec<Vector> = chosen.iter().map(|x| svec(&x.1)).collect();
            trial.push(svec(&c.3));
            let mut with_all = all.clone();
            with_all.push(svec(&c.3));
            if rank_solve(&trial, None).0 == trial.len() && rank_solve(&with_all, None).0 == rank {
                chosen.push((c.2, c.3));
            }
        }
        if chosen.len() == rank {
            let b = build(&chosen);
            if b.0 < best.0 {
                best = b;
                flags.push("structures chosen as a basis of the span".into());
            }
        }
    }
    if best.0.1 {
        flags.push("the fewest structures need two proportional couplings in one colour structure (taken: structures first)".into());
    }
    flags.sort();
    flags.dedup();
    MinimalRule {
        structures: best.1.into_iter().map(|(t, _)| t).collect(),
        table: best.2,
        flags,
    }
}

// ------------------------------------------------------------------------------------------ documents

fn as_str(j: Option<&Json>) -> Option<&str> {
    match j {
        Some(Json::Str(s)) => Some(s),
        _ => None,
    }
}

fn as_arr(j: Option<&Json>) -> Option<&Vec<Json>> {
    match j {
        Some(Json::Array(a)) => Some(a),
        _ => None,
    }
}

struct Coupling {
    poly: Poly,
    orders: Json,
    laurent: bool,
}

/// The samples of the explicit check: `D = 6, 8` in every field of
/// [`crate::exact::decision_fields`] (a check passes only on every sample).
fn samples(legs: usize) -> Result<Vec<explicit::Sample>, String> {
    let mut out = Vec::new();
    const SEEDS: [u64; 4] = [0x5eed_0001, 0x5eed_0002, 0x5eed_0003, 0x5eed_0004];
    for (df, &seed) in crate::exact::decision_fields().iter().zip(SEEDS.iter()) {
        for d in [6usize, 8] {
            out.push(explicit::Sample::new(df.field.clone(), d, seed, legs)?);
        }
    }
    Ok(out)
}

/// The explicit check of one rule: old and new, colour by colour, equal on
/// every sample; per field of [`crate::exact::decision_fields`] (its samples),
/// equal only if equal in every field, the fields disagreeing refused by name.
/// A field without a sample is refused.
fn explicit_equal(
    samples: &[explicit::Sample],
    old: &[Vec<Option<(Poly, String)>>],
    new: &[Vec<Option<(Poly, String)>>],
) -> Result<bool, ExplicitError> {
    let structure = ExplicitError::Structure;
    // every field has its samples, also where the first field decides alone
    for df in crate::exact::decision_fields() {
        if !samples.iter().any(|s| s_field(s) == df.field) {
            return Err(structure(format!(
                "no sample in the field {}",
                df.field.p()
            )));
        }
    }
    if old.len() != new.len() {
        return Ok(false);
    }
    crate::exact::decide_in_fields(
        |_, field| {
            let mine: Vec<&explicit::Sample> =
                samples.iter().filter(|s| s_field(s) == *field).collect();
            for s in mine {
                let f = s_field(s);
                for (ro, rn) in old.iter().zip(new) {
                    let mut a = 0;
                    for (p, t) in ro.iter().flatten() {
                        a = f.add(
                            a,
                            f.mul(
                                s.poly(p).map_err(structure)?,
                                s.structure(t).map_err(structure)?,
                            ),
                        );
                    }
                    let mut b = 0;
                    for (p, t) in rn.iter().flatten() {
                        b = f.add(
                            b,
                            f.mul(
                                s.poly(p).map_err(structure)?,
                                s.structure(t).map_err(structure)?,
                            ),
                        );
                    }
                    if a != b {
                        return Ok(false);
                    }
                }
            }
            Ok(true)
        },
        ExplicitError::Fields,
    )
}

fn s_field(s: &explicit::Sample) -> PrimeField {
    s.field().clone()
}

/// A rule as couplings by (colour, structure) and structure texts.
pub type RuleForm<'a> = (&'a [Vec<Option<Poly>>], &'a [String]);

/// The two checks of a replacement: (exact difference of canonical forms is
/// zero, explicit matrices agree on every sample). The explicit check is an
/// `Err` when a structure cannot be evaluated.
pub fn check_equal(
    samples: &[explicit::Sample],
    old: RuleForm<'_>,
    new: RuleForm<'_>,
) -> (bool, Result<bool, ExplicitError>) {
    let split = |texts: &[String]| -> Result<Vec<Split>, String> {
        texts.iter().map(|t| split_structure(t)).collect()
    };
    let exact = match (split(old.1), split(new.1)) {
        (Ok(a), Ok(b)) => rule_value(old.0, &a) == rule_value(new.0, &b),
        _ => false,
    };
    let form = |f: RuleForm<'_>| -> Vec<Vec<Option<(Poly, String)>>> {
        f.0.iter()
            .map(|r| {
                r.iter()
                    .enumerate()
                    .map(|(j, p)| p.as_ref().map(|p| (p.clone(), f.1[j].clone())))
                    .collect()
            })
            .collect()
    };
    let explicit = explicit_equal(samples, &form(old), &form(new));
    (exact, explicit)
}

/// The samples of the explicit check for vertices of up to `legs` legs.
pub fn check_samples(legs: usize) -> Result<Vec<explicit::Sample>, String> {
    samples(legs)
}

/// The laurent block of a coupling polynomial (terms by power of `eps`).
fn laurent_block(p: &Poly) -> Json {
    let mut blocks: BTreeMap<i64, Poly> = BTreeMap::new();
    for (m, c) in p {
        let e = m.iter().find(|(s, _)| s == "eps").map(|x| x.1).unwrap_or(0);
        let rest: poly::Mono = m.iter().filter(|(s, _)| s != "eps").cloned().collect();
        blocks.entry(e).or_default().insert(rest, c.clone());
    }
    Json::Object(vec![
        ("variable".into(), Json::str("eps")),
        (
            "terms".into(),
            Json::Object(
                blocks
                    .iter()
                    .map(|(e, b)| (e.to_string(), Json::str(poly::text(b))))
                    .collect(),
            ),
        ),
    ])
}

/// The minimal form of a model document (format version 2): every vertex
/// rule minimised and checked; Lorentz structures and couplings renamed
/// `L<n>` and `GC_<n>` in order of first use (shared where equal: a structure
/// by its text, a coupling by its expression, orders and Laurent form).
pub fn minimise_document(doc: &Json) -> Result<Minimised, RulesMinError> {
    let lor_tab: BTreeMap<String, (Json, String)> = as_arr(doc.get("lorentz_structures"))
        .ok_or_else(|| input("no lorentz_structures"))?
        .iter()
        .map(|l| {
            let n =
                as_str(l.get("name")).ok_or_else(|| input("a Lorentz structure without name"))?;
            let s = as_str(l.get("structure"))
                .ok_or_else(|| input(format!("structure {n} without text")))?;
            Ok((
                n.to_owned(),
                (l.get("spins").cloned().unwrap_or(Json::Null), s.to_owned()),
            ))
        })
        .collect::<Result<_, RulesMinError>>()?;
    let coup_tab: BTreeMap<String, Result<Coupling, String>> = as_arr(doc.get("couplings"))
        .ok_or_else(|| input("no couplings"))?
        .iter()
        .map(|c| {
            let n = as_str(c.get("name")).unwrap_or("").to_owned();
            let rec = (|| {
                let e = as_str(c.get("expression")).ok_or("no expression")?;
                let p = poly::parse(e)?;
                let laurent = c.get("laurent").is_some_and(|l| !matches!(l, Json::Null));
                if laurent {
                    // the block must be the expression
                    let mut tot = Poly::new();
                    if let Some(Json::Object(ts)) = c.get("laurent").and_then(|l| l.get("terms")) {
                        for (k, t) in ts {
                            let Json::Str(t) = t else {
                                return Err("laurent term not text".to_owned());
                            };
                            let e: i64 = k.parse().map_err(|_| "laurent key")?;
                            let mut b = poly::parse(t)?;
                            if e != 0 {
                                b = poly::mul(
                                    &b,
                                    &Poly::from([(vec![("eps".to_owned(), e)], Q::one())]),
                                );
                            }
                            tot = poly::add(&tot, &b, &Q::one());
                        }
                    }
                    if tot != p {
                        return Err(format!(
                            "coupling {n}: Laurent block differs from the expression"
                        ));
                    }
                }
                Ok(Coupling {
                    poly: p,
                    orders: c.get("orders").cloned().unwrap_or(Json::Array(vec![])),
                    laurent,
                })
            })();
            (n, rec)
        })
        .collect();
    let mut split_cache: BTreeMap<String, Result<Split, String>> = BTreeMap::new();
    for (n, (_, s)) in &lor_tab {
        split_cache.insert(n.clone(), split_structure(s));
    }
    let rules = as_arr(doc.get("vertex_rules")).ok_or_else(|| input("no vertex_rules"))?;
    let max_legs = rules
        .iter()
        .filter_map(|r| as_arr(r.get("particles")).map(|p| p.len()))
        .max()
        .unwrap_or(0);
    let smp = samples(max_legs.max(1)).map_err(input)?;

    // new tables (by text / by key), in order of first use
    let mut new_l: Vec<(String, Json, String)> = Vec::new();
    let mut l_index: BTreeMap<(String, String), usize> = BTreeMap::new();
    let mut new_c: Vec<Json> = Vec::new();
    let mut c_index: BTreeMap<String, String> = BTreeMap::new();
    let mut add_l = |text: &str, spins: &Json, new_l: &mut Vec<(String, Json, String)>| -> String {
        let key = (text.to_owned(), spins.dumps(None, false));
        let i = *l_index.entry(key).or_insert_with(|| {
            new_l.push((
                format!("L{}", new_l.len() + 1),
                spins.clone(),
                text.to_owned(),
            ));
            new_l.len() - 1
        });
        new_l[i].0.clone()
    };
    let mut add_c = |p: &Poly, orders: &Json, laurent: bool, new_c: &mut Vec<Json>| -> String {
        let key = format!(
            "{}|{}|{}",
            poly::text(p),
            orders.dumps(None, false),
            laurent
        );
        c_index
            .entry(key)
            .or_insert_with(|| {
                let name = format!("GC_{}", new_c.len() + 1);
                let mut rec = vec![
                    ("name".to_owned(), Json::str(name.clone())),
                    ("expression".to_owned(), Json::str(poly::text(p))),
                    ("orders".to_owned(), orders.clone()),
                    ("value".to_owned(), Json::Null),
                ];
                if laurent {
                    rec.push(("laurent".to_owned(), laurent_block(p)));
                }
                new_c.push(Json::Object(rec));
                name
            })
            .clone()
    };

    let mut out_rules = Vec::new();
    let mut records = Vec::new();
    let mut kept = Vec::new();
    for rule in rules {
        let name = as_str(rule.get("name")).unwrap_or("").to_owned();
        let lnames: Vec<String> = as_arr(rule.get("lorentz_structures"))
            .ok_or_else(|| input(format!("rule {name}: no lorentz_structures")))?
            .iter()
            .map(|x| as_str(Some(x)).unwrap_or("").to_owned())
            .collect();
        let crows: Vec<Vec<Option<String>>> = as_arr(rule.get("couplings"))
            .ok_or_else(|| input(format!("rule {name}: no couplings")))?
            .iter()
            .map(|row| {
                as_arr(Some(row))
                    .map(|r| {
                        r.iter()
                            .map(|x| as_str(Some(x)).map(str::to_owned))
                            .collect()
                    })
                    .unwrap_or_default()
            })
            .collect();
        let spins = lnames
            .first()
            .and_then(|l| lor_tab.get(l))
            .map(|x| x.0.clone())
            .unwrap_or(Json::Null);
        let before_terms: usize = crows
            .iter()
            .flat_map(|row| {
                row.iter()
                    .enumerate()
                    .filter(|(_, g)| g.is_some())
                    .map(|(j, _)| j)
            })
            .map(|j| {
                lor_tab
                    .get(&lnames[j])
                    .map(|x| lorentz::split_top(&x.1, '+').len())
                    .unwrap_or(1)
            })
            .sum();
        let before = (
            lnames.iter().collect::<BTreeSet<_>>().len(),
            crows
                .iter()
                .flatten()
                .flatten()
                .collect::<BTreeSet<_>>()
                .len(),
            before_terms,
        );
        // keep the rule as it is (its old structures and couplings, renamed)
        let mut keep_as_is = |reason: String,
                              records: &mut Vec<RuleRecord>,
                              kept: &mut Vec<(String, String)>,
                              new_l: &mut Vec<(String, Json, String)>,
                              new_c: &mut Vec<Json>|
         -> Result<Json, RulesMinError> {
            let ln: Vec<Json> = lnames
                .iter()
                .map(|l| {
                    let (sp, t) = lor_tab
                        .get(l)
                        .ok_or_else(|| input(format!("rule {name}: unknown structure {l}")))?;
                    Ok(Json::str(add_l(t, sp, new_l)))
                })
                .collect::<Result<_, RulesMinError>>()?;
            let mut rows = Vec::new();
            for row in &crows {
                let mut r = Vec::new();
                for g in row {
                    r.push(match g {
                        None => Json::Null,
                        Some(g) => {
                            let c = coup_tab.get(g).and_then(|c| c.as_ref().ok());
                            match c {
                                Some(c) => Json::str(add_c(&c.poly, &c.orders, c.laurent, new_c)),
                                None => return Err(input(format!("rule {name}: coupling {g} unreadable and the rule cannot be kept"))),
                            }
                        }
                    });
                }
                rows.push(Json::Array(r));
            }
            let mut nr = rule.clone();
            nr.set("lorentz_structures", Json::Array(ln));
            nr.set("couplings", Json::Array(rows));
            kept.push((name.clone(), reason.clone()));
            records.push(RuleRecord {
                name: name.clone(),
                before,
                after: before,
                exact: false,
                explicit: false,
                flags: vec![reason],
            });
            Ok(nr)
        };
        // read the rule
        type Read = (Vec<Vec<Option<Poly>>>, Vec<Split>, Json, bool);
        let read = (|| -> Result<Read, String> {
            let mut structures = Vec::new();
            for l in &lnames {
                structures.push(
                    split_cache
                        .get(l)
                        .ok_or(format!("unknown structure {l}"))?
                        .clone()?,
                );
            }
            let mut orders: Option<Json> = None;
            let mut laurent = false;
            let mut rows = Vec::new();
            for row in &crows {
                let mut r = Vec::new();
                for g in row {
                    r.push(match g {
                        None => None,
                        Some(g) => {
                            let c = coup_tab
                                .get(g)
                                .ok_or(format!("unknown coupling {g}"))?
                                .as_ref()
                                .map_err(|e| e.clone())?;
                            if orders.as_ref().is_some_and(|o| *o != c.orders) {
                                return Err("couplings of different orders in one rule".into());
                            }
                            orders = Some(c.orders.clone());
                            laurent |= c.laurent;
                            Some(c.poly.clone())
                        }
                    });
                }
                rows.push(r);
            }
            Ok((
                rows,
                structures,
                orders.unwrap_or(Json::Array(vec![])),
                laurent,
            ))
        })();
        let (rows, structures, orders, laurent) = match read {
            Ok(x) => x,
            Err(e) => {
                out_rules.push(keep_as_is(
                    format!("unreadable: {e}"),
                    &mut records,
                    &mut kept,
                    &mut new_l,
                    &mut new_c,
                )?);
                continue;
            }
        };
        let min = minimise_rule(&rows, &structures);
        let texts: Vec<String> = min.structures.iter().map(|t| structure_text(t)).collect();
        let ncol = crows.len();
        let new_rows: Vec<Vec<Option<Poly>>> = (0..ncol)
            .map(|ci| {
                (0..texts.len())
                    .map(|j| min.table.get(&(ci, j)).cloned())
                    .collect()
            })
            .collect();
        let old_texts: Vec<String> = lnames.iter().map(|l| lor_tab[l].1.clone()).collect();
        let (exact, explicit_ok) = check_equal(&smp, (&rows, &old_texts), (&new_rows, &texts));
        if let Err(ExplicitError::Fields(refusal)) = &explicit_ok {
            return Err(RulesMinError::Fields(refusal.clone()));
        }
        let explicit = matches!(explicit_ok, Ok(true));
        if !exact || !explicit {
            let why = format!(
                "check failed: exact {exact}, explicit {}",
                match &explicit_ok {
                    Ok(b) => b.to_string(),
                    Err(e) => format!("error {e}"),
                }
            );
            out_rules.push(keep_as_is(
                why,
                &mut records,
                &mut kept,
                &mut new_l,
                &mut new_c,
            )?);
            continue;
        }
        let ln: Vec<Json> = texts
            .iter()
            .map(|t| Json::str(add_l(t, &spins, &mut new_l)))
            .collect();
        let mut crow_json = Vec::new();
        let mut used = BTreeSet::new();
        for r in &new_rows {
            let mut row = Vec::new();
            for p in r {
                row.push(match p {
                    None => Json::Null,
                    Some(p) => {
                        let n = add_c(p, &orders, laurent, &mut new_c);
                        used.insert(n.clone());
                        Json::str(n)
                    }
                });
            }
            crow_json.push(Json::Array(row));
        }
        let mut nr = rule.clone();
        nr.set("lorentz_structures", Json::Array(ln));
        nr.set("couplings", Json::Array(crow_json));
        let after_terms: usize = min
            .table
            .keys()
            .map(|(_, j)| min.structures[*j].len())
            .sum();
        records.push(RuleRecord {
            name,
            before,
            after: (texts.len(), used.len(), after_terms),
            exact,
            explicit,
            flags: min.flags,
        });
        out_rules.push(nr);
    }
    let mut out = doc.clone();
    out.set(
        "lorentz_structures",
        Json::Array(
            new_l
                .into_iter()
                .map(|(n, sp, t)| {
                    Json::Object(vec![
                        ("name".into(), Json::str(n)),
                        ("spins".into(), sp),
                        ("structure".into(), Json::str(t)),
                    ])
                })
                .collect(),
        ),
    );
    out.set("couplings", Json::Array(new_c));
    out.set("vertex_rules", Json::Array(out_rules));
    Ok(Minimised {
        document: out,
        rules: records,
        kept,
    })
}

impl Minimised {
    /// The document, with the rules kept as they are named in
    /// `extensions.hepkit_renorm.rules_min_kept` (only when there are any).
    pub fn into_document(self) -> Json {
        let mut doc = self.document;
        if !self.kept.is_empty() {
            let rec = Json::Array(
                self.kept
                    .iter()
                    .map(|(n, w)| Json::Array(vec![Json::str(n.clone()), Json::str(w.clone())]))
                    .collect(),
            );
            if let Json::Object(items) = &mut doc
                && let Some((_, Json::Object(e))) =
                    items.iter_mut().find(|(k, _)| k == "extensions")
                && let Some((_, h)) = e.iter_mut().find(|(k, _)| k == "hepkit_renorm")
            {
                h.set("rules_min_kept", rec);
            }
        }
        doc
    }
}

/// The number of Lorentz structures of the rules of the given operators; an
/// error names a structure with a full slash `PSlash`.
pub fn evanescent_structures(doc: &Json, operators: &BTreeSet<String>) -> Result<usize, String> {
    let lor: BTreeMap<String, String> = as_arr(doc.get("lorentz_structures"))
        .map(|ls| {
            ls.iter()
                .filter_map(|l| {
                    Some((
                        as_str(l.get("name"))?.to_owned(),
                        as_str(l.get("structure"))?.to_owned(),
                    ))
                })
                .collect()
        })
        .unwrap_or_default();
    let mut n = 0;
    for r in as_arr(doc.get("vertex_rules")).into_iter().flatten() {
        if !as_str(r.get("operator")).is_some_and(|o| operators.contains(o)) {
            continue;
        }
        for l in as_arr(r.get("lorentz_structures")).into_iter().flatten() {
            let l = as_str(Some(l)).unwrap_or("");
            if lor.get(l).is_some_and(|s| s.contains("PSlash")) {
                return Err(format!(
                    "rule {:?}: structure {l} has a full slash",
                    as_str(r.get("name"))
                ));
            }
            n += 1;
        }
    }
    Ok(n)
}

/// The model-to-model command's core: a model file's text in, the minimal
/// model's text (`json.dumps(indent=1, ensure_ascii=False)`) and the records out.
pub fn minimise_model_text(text: &str) -> Result<(String, Minimised), RulesMinError> {
    let v: serde_json::Value =
        serde_json::from_str(text).map_err(|e| input(format!("not JSON: {e}")))?;
    let doc = from_serde_ordered(&v)?;
    let m = minimise_document(&doc)?;
    Ok((m.document.dumps(Some(1), false), m))
}

/// The document with the format's key order (serde's maps may be sorted):
/// the keys of the format first, in the writer's order, the others after.
fn from_serde_ordered(v: &serde_json::Value) -> Result<Json, RulesMinError> {
    fn conv(v: &serde_json::Value) -> Json {
        match v {
            serde_json::Value::Object(o) => {
                let mut items: Vec<(String, Json)> =
                    o.iter().map(|(k, x)| (k.clone(), conv(x))).collect();
                // stable order of the format's records
                const ORDER: &[&str] = &[
                    "schema_version",
                    "name",
                    "restriction",
                    "orders",
                    "parameters",
                    "particles",
                    "propagators",
                    "lorentz_structures",
                    "couplings",
                    "vertex_rules",
                    "regularization",
                    "gauge_groups",
                    "operators",
                    "flavour",
                    "extensions",
                    "spins",
                    "structure",
                    "expression",
                    "value",
                    "laurent",
                    "variable",
                    "terms",
                    "particles",
                    "color_structures",
                    "couplings",
                    "loop_order",
                    "role",
                    "operator",
                    "grassmann_order",
                ];
                items.sort_by_key(|(k, _)| ORDER.iter().position(|x| x == k).unwrap_or(usize::MAX));
                Json::Object(items)
            }
            serde_json::Value::Array(a) => Json::Array(a.iter().map(conv).collect()),
            other => Json::from_serde(other),
        }
    }
    Ok(conv(v))
}
