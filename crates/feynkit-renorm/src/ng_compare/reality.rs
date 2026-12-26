//! The READ-ONLY reality check of the values in given files (CHECK-ONLY: it reads files and decides nothing for a
//! producer).
//!
//! A complex number `z = a + i b` is real iff its images under the two embeddings of `i` into `GF(p)`
//! (`i -> +s`, `i -> -s`, `s^2 = -1`, `p = 1 mod 4`) agree: they differ by `2 s b`. Every value is evaluated with the
//! SAME random values of the real parameters under both embeddings, on two primes drawn below `2^30` from the inputs'
//! digests ([`super::value::verification_fields`]: independent of every prime the library draws).
//!
//! - **(a) the model file** ([`model_parameters`]): every parameter whose name starts with one of the given prefixes
//!   (`DeltaS1`, `DeltaS2`), its expression resolved through the internal parameters down to the external ones, each
//!   external one REAL by its declaration (a complex external parameter is refused) and given a random value. The
//!   expressions are read by a small exact parser of the file's grammar (integers, names, `+ - * / ^` with an integer
//!   exponent, parentheses; the names `I` and `i`, when they are no parameter, are the imaginary unit; any other
//!   function, a decimal number, an unknown name is refused). Internal parameters without an expression take their
//!   `value` `[re, im]` (integers only).
//! - **(b) the stores** ([`store_coefficients`]): every named entry (`DeltaS1`, `DeltaS2`), per Laurent key and leg
//!   class, fitted onto the columns of the Hermitian basis the order steps used (`Q`, the counterterm basis file) that
//!   live in the class, JOINTLY over the component of the class (every class a column of it lives in: a column `X +
//!   X^dag` lives in a class and its conjugate, where the pieces of `X + X^dag` and `i (X - X^dag)` coincide up to `i`,
//!   so a fit on one class alone cannot separate them): on `columns + 8` fingerprint samples per class, in each of the
//!   given dimensions, each field and each embedding, by exact elimination (a class whose columns are not independent
//!   on the samples, or whose density is not in their span, is recorded as undecided: no coefficient of it counts as
//!   tested). Each coefficient is real iff its images under the two embeddings agree in every field and dimension (as
//!   `NonHermitianRestoring` asks of a restoring coefficient). `pi` gets one random value per field (real).

use std::collections::{BTreeMap, BTreeSet, HashMap};

use serde_json::{Value, json};
use sha2::{Digest, Sha256};

use super::{INPUT, Refusal, VALUE_UNDECIDED, refuse};
use crate::exact::PrimeField;
use crate::fingerprint::{Fingerprinter, ISign};
use crate::matching::Basis;
use crate::spec::Model;
use crate::store::OrderStore;

fn draw(seed: &str, what: &str, p: u64) -> u64 {
    let d = Sha256::digest(format!("{seed}|{what}|{p}").as_bytes());
    1 + u64::from_le_bytes(d[..8].try_into().expect("eight bytes")) % (p - 1)
}

// ------------------------------------------------------------------------------------------------ (a) parameters

#[derive(Clone, Debug, PartialEq, Eq)]
enum Tok {
    Int(u64),
    Name(String),
    Op(char),
}

fn tokens(text: &str) -> Result<Vec<Tok>, String> {
    let c: Vec<char> = text.chars().collect();
    let mut out = Vec::new();
    let mut k = 0;
    while k < c.len() {
        let x = c[k];
        if x.is_whitespace() {
            k += 1;
        } else if x.is_ascii_digit() {
            let s = k;
            while k < c.len() && c[k].is_ascii_digit() {
                k += 1;
            }
            if k < c.len() && (c[k] == '.' || c[k] == 'e' || c[k] == 'E') {
                return Err(format!("a decimal number at {s} in {text:?} (not exact)"));
            }
            let t: String = c[s..k].iter().collect();
            out.push(Tok::Int(t.parse().map_err(|e| format!("{t}: {e}"))?));
        } else if x.is_ascii_alphabetic() || x == '_' {
            let s = k;
            while k < c.len() && (c[k].is_ascii_alphanumeric() || c[k] == '_') {
                k += 1;
            }
            out.push(Tok::Name(c[s..k].iter().collect()));
        } else if "+-*/^()".contains(x) {
            out.push(Tok::Op(x));
            k += 1;
        } else {
            return Err(format!("the character {x:?} in {text:?}"));
        }
    }
    Ok(out)
}

/// One evaluation of the parameters in one field and one embedding of `i`.
struct Eval<'a> {
    f: &'a PrimeField,
    i: u64,
    exprs: &'a BTreeMap<String, Vec<Tok>>,
    fixed: &'a BTreeMap<String, u64>,
    memo: HashMap<String, u64>,
    open: BTreeSet<String>,
}

impl Eval<'_> {
    fn name(&mut self, n: &str) -> Result<u64, String> {
        if let Some(v) = self.fixed.get(n) {
            return Ok(*v);
        }
        if let Some(v) = self.memo.get(n) {
            return Ok(*v);
        }
        let Some(toks) = self.exprs.get(n) else {
            if n == "I" || n == "i" {
                return Ok(self.i);
            }
            return Err(format!("the name {n} is no parameter of the model"));
        };
        if !self.open.insert(n.to_owned()) {
            return Err(format!("the parameter {n} depends on itself"));
        }
        let toks = toks.clone();
        let mut k = 0;
        let v = self.expr(&toks, &mut k).map_err(|e| format!("{n}: {e}"))?;
        if k != toks.len() {
            return Err(format!("{n}: trailing tokens after position {k}"));
        }
        self.open.remove(n);
        self.memo.insert(n.to_owned(), v);
        Ok(v)
    }

    fn expr(&mut self, t: &[Tok], k: &mut usize) -> Result<u64, String> {
        let mut v = self.term(t, k)?;
        while let Some(Tok::Op(o @ ('+' | '-'))) = t.get(*k) {
            *k += 1;
            let w = self.term(t, k)?;
            v = if *o == '+' { self.f.add(v, w) } else { self.f.sub(v, w) };
        }
        Ok(v)
    }

    fn term(&mut self, t: &[Tok], k: &mut usize) -> Result<u64, String> {
        let mut v = self.unary(t, k)?;
        while let Some(Tok::Op(o @ ('*' | '/'))) = t.get(*k) {
            *k += 1;
            let w = self.unary(t, k)?;
            v = if *o == '*' {
                self.f.mul(v, w)
            } else {
                self.f.div(v, w).map_err(|e| format!("a division by zero in GF({}): {e}", self.f.p()))?
            };
        }
        Ok(v)
    }

    fn unary(&mut self, t: &[Tok], k: &mut usize) -> Result<u64, String> {
        match t.get(*k) {
            Some(Tok::Op('-')) => {
                *k += 1;
                let v = self.unary(t, k)?;
                Ok(self.f.sub(0, v))
            }
            Some(Tok::Op('+')) => {
                *k += 1;
                self.unary(t, k)
            }
            _ => self.power(t, k),
        }
    }

    fn power(&mut self, t: &[Tok], k: &mut usize) -> Result<u64, String> {
        let base = self.atom(t, k)?;
        if t.get(*k) != Some(&Tok::Op('^')) {
            return Ok(base);
        }
        *k += 1;
        // the exponent: an integer, optionally signed and parenthesised
        let paren = t.get(*k) == Some(&Tok::Op('('));
        if paren {
            *k += 1;
        }
        let neg = t.get(*k) == Some(&Tok::Op('-'));
        if neg {
            *k += 1;
        }
        let Some(Tok::Int(e)) = t.get(*k) else {
            return Err(format!("a non-integer exponent at token {k}"));
        };
        *k += 1;
        if paren {
            if t.get(*k) != Some(&Tok::Op(')')) {
                return Err(format!("an exponent without its ')' at token {k}"));
            }
            *k += 1;
        }
        let v = self.f.pow(base, *e);
        if neg {
            self.f.inv(v).map_err(|x| format!("a negative power of zero: {x}"))
        } else {
            Ok(v)
        }
    }

    fn atom(&mut self, t: &[Tok], k: &mut usize) -> Result<u64, String> {
        match t.get(*k).cloned() {
            Some(Tok::Int(n)) => {
                *k += 1;
                Ok(self.f.int(i64::try_from(n % self.f.p()).expect("below p")))
            }
            Some(Tok::Name(n)) => {
                *k += 1;
                if t.get(*k) == Some(&Tok::Op('(')) {
                    return Err(format!("the function {n}( is not read (refused)"));
                }
                self.name(&n)
            }
            Some(Tok::Op('(')) => {
                *k += 1;
                let v = self.expr(t, k)?;
                if t.get(*k) != Some(&Tok::Op(')')) {
                    return Err(format!("a '(' without its ')' at token {k}"));
                }
                *k += 1;
                Ok(v)
            }
            other => Err(format!("unexpected {other:?} at token {k}")),
        }
    }
}

/// A value that is not real: where and its images.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NotReal {
    /// Its name (a parameter, or `entry key class column`).
    pub name: String,
    /// Per field and dimension (`0` for a parameter): `(p, D, image under +i, image under -i, imaginary part)`.
    pub images: Vec<(u64, usize, u64, u64, u64)>,
}

/// The result of (a).
#[derive(Clone, Debug)]
pub struct ParamReport {
    /// Parameters tested (names with a prefix).
    pub tested: usize,
    /// Of them real.
    pub real: usize,
    /// Of them whose closure meets the imaginary unit (`I`, `i`, a complex `value`).
    pub meets_i: usize,
    /// The ones that are not real.
    pub not_real: Vec<NotReal>,
    /// The external parameters (real by declaration) and the internal ones resolved.
    pub externals: Vec<String>,
}

fn int_of(x: &Value, what: &str) -> Result<i64, String> {
    let f = x.as_f64().ok_or_else(|| format!("{what}: not a number"))?;
    if f.fract() != 0.0 || f.abs() > 1e15 {
        return Err(format!("{what}: {f} is not an exact integer"));
    }
    Ok(f as i64)
}

/// (a): the parameters of `doc` (a model file's `parameters`) whose names start with a prefix (module documentation).
///
/// # Errors
///
/// [`INPUT`]: no parameter list, a complex external parameter, an expression the parser does not read, a name that
/// is no parameter, a dependency cycle; [`VALUE_UNDECIDED`]: a division by zero in a field.
pub fn model_parameters(doc: &Value, prefixes: &[&str], fields: &[PrimeField; 2], seed: &str) -> Result<ParamReport, Refusal> {
    let bad = |d: String| refuse(INPUT, d);
    let params = doc["parameters"].as_array().ok_or_else(|| bad("the model file has no parameter list".into()))?;
    let mut exprs: BTreeMap<String, Vec<Tok>> = BTreeMap::new();
    let mut externals = Vec::new();
    let mut constants: BTreeMap<String, (i64, i64)> = BTreeMap::new();
    for p in params {
        let name = p["name"].as_str().ok_or_else(|| bad(format!("a parameter without its name: {p}")))?.to_owned();
        match (p["nature"].as_str(), p["expression"].as_str()) {
            (Some("external"), _) => {
                if p["parameter_type"].as_str() != Some("real") {
                    return Err(bad(format!("the external parameter {name} is not declared real ({})", p["parameter_type"])));
                }
                externals.push(name);
            }
            (Some("internal"), Some(e)) => {
                exprs.insert(name.clone(), tokens(e).map_err(|x| bad(format!("{name}: {x}")))?);
            }
            (Some("internal"), None) => {
                let v = &p["value"];
                let re = int_of(&v[0], &format!("{name}.value[0]")).map_err(bad)?;
                let im = int_of(&v[1], &format!("{name}.value[1]")).map_err(bad)?;
                constants.insert(name, (re, im));
            }
            (n, _) => return Err(bad(format!("the parameter {name} has the nature {n:?}"))),
        }
    }
    let targets: Vec<String> = exprs.keys().chain(constants.keys()).filter(|n| prefixes.iter().any(|p| n.starts_with(p))).cloned().collect();
    // per field: the images under +i and -i of every target, with ONE draw of the external values
    let mut images: BTreeMap<String, Vec<(u64, u64, u64)>> = BTreeMap::new();
    let mut meets: BTreeSet<String> = BTreeSet::new();
    for f in fields {
        let s = f.i().map_err(|e| bad(format!("GF({}) has no sqrt(-1): {e}", f.p())))?;
        let mut fixed: BTreeMap<String, u64> = externals.iter().map(|n| (n.clone(), draw(seed, n, f.p()))).collect();
        let mut per_sign = Vec::new();
        for i in [s, f.sub(0, s)] {
            for (n, (re, im)) in &constants {
                fixed.insert(n.clone(), f.add(f.int(*re), f.mul(f.int(*im), i)));
            }
            let mut ev = Eval { f, i, exprs: &exprs, fixed: &fixed, memo: HashMap::new(), open: BTreeSet::new() };
            let mut vals = Vec::new();
            for t in &targets {
                let v = ev.name(t).map_err(|e| {
                    if e.contains("division by zero") || e.contains("power of zero") { refuse(VALUE_UNDECIDED, e) } else { bad(e) }
                })?;
                vals.push(v);
            }
            per_sign.push(vals);
        }
        for (k, t) in targets.iter().enumerate() {
            images.entry(t.clone()).or_default().push((f.p(), per_sign[0][k], per_sign[1][k]));
        }
    }
    // which targets meet the imaginary unit: a symbolic pass over the dependency closure
    for t in &targets {
        let mut stack = vec![t.clone()];
        let mut seen = BTreeSet::new();
        while let Some(n) = stack.pop() {
            if !seen.insert(n.clone()) {
                continue;
            }
            if constants.get(&n).is_some_and(|(_, im)| *im != 0) {
                meets.insert(t.clone());
            }
            if let Some(toks) = exprs.get(&n) {
                for tok in toks {
                    if let Tok::Name(m) = tok {
                        if !exprs.contains_key(m) && !constants.contains_key(m) && (m == "I" || m == "i") {
                            meets.insert(t.clone());
                        }
                        stack.push(m.clone());
                    }
                }
            }
        }
    }
    let mut not_real = Vec::new();
    for (t, im) in &images {
        if im.iter().any(|(_, a, b)| a != b) {
            let fs: BTreeMap<u64, &PrimeField> = fields.iter().map(|f| (f.p(), f)).collect();
            not_real.push(NotReal {
                name: t.clone(),
                images: im.iter().map(|(p, a, b)| (*p, 0, *a, *b, imaginary_part(fs[p], *a, *b))).collect(),
            });
        }
    }
    Ok(ParamReport { tested: targets.len(), real: targets.len() - not_real.len(), meets_i: meets.len(), not_real, externals })
}

/// The imaginary part `(z(+i) - z(-i)) / (2 s)` of a value from its two images.
fn imaginary_part(f: &PrimeField, plus: u64, minus: u64) -> u64 {
    let s = f.i().expect("a field with sqrt(-1)");
    f.div(f.sub(plus, minus), f.mul(f.int(2), s)).expect("2 s is invertible")
}

// ------------------------------------------------------------------------------------------------ (b) stores

/// The result of (b) for one store.
#[derive(Clone, Debug, Default)]
pub struct StoreReport {
    /// Coefficients tested (entry, key, class, column), each in every field, dimension and embedding.
    pub tested: usize,
    /// Of them real.
    pub real: usize,
    /// The ones that are not real.
    pub not_real: Vec<NotReal>,
    /// Classes fitted, per entry (each in its component: the classes the columns of a class connect, fitted jointly).
    pub classes: BTreeMap<String, usize>,
    /// Classes that could not be fitted (columns dependent on the samples, density outside their span, no column):
    /// none of their coefficients counts as tested.
    pub undecided: Vec<String>,
}

/// Solves `A c = b` over `GF(p)` (`a`: columns, each of `rows` values): `Ok(Some(c))` the unique solution,
/// `Ok(None)` the columns dependent, `Err` the system inconsistent (`b` outside the span).
fn solve(f: &PrimeField, a: &[Vec<u64>], b: &[u64]) -> Result<Option<Vec<u64>>, ()> {
    let rows = b.len();
    let cols = a.len();
    let mut m: Vec<Vec<u64>> = (0..rows).map(|r| a.iter().map(|c| c[r]).chain([b[r]]).collect()).collect();
    let mut piv = Vec::new();
    let mut r = 0;
    for c in 0..=cols {
        let Some(p) = (r..rows).find(|x| m[*x][c] != 0) else { continue };
        if c == cols {
            return Err(());
        }
        m.swap(r, p);
        let inv = f.inv(m[r][c]).expect("a non-zero pivot");
        for x in m[r].iter_mut() {
            *x = f.mul(*x, inv);
        }
        let pivot = m[r].clone();
        for (k, row) in m.iter_mut().enumerate() {
            if k != r && row[c] != 0 {
                let g = row[c];
                for (x, y) in row.iter_mut().zip(&pivot) {
                    *x = f.sub(*x, f.mul(g, *y));
                }
            }
        }
        piv.push(c);
        r += 1;
        if r == rows {
            break;
        }
    }
    if piv.len() < cols || piv.contains(&cols) {
        return Ok(None);
    }
    Ok(Some((0..cols).map(|c| m[c][cols]).collect()))
}

fn sorted(c: &[String]) -> Vec<String> {
    let mut v = c.to_vec();
    v.sort();
    v
}

/// (b): the entries `entries` of `store` fitted onto `basis` class by class (module documentation).
///
/// # Errors
///
/// [`INPUT`]: an entry the store lacks; the evaluator's errors.
pub fn store_coefficients(
    model: &Model,
    store: &OrderStore,
    entries: &[&str],
    basis: &Basis,
    fields: &[PrimeField; 2],
    dims: &[usize],
    seed: &str,
) -> Result<StoreReport, Refusal> {
    let bad = |d: String| refuse(INPUT, d);
    let mut rep = StoreReport::default();
    let mut fps = Vec::new();
    for f in fields {
        let pi = draw(seed, "pi", f.p());
        let sample_seed = u64::from_le_bytes(Sha256::digest(format!("{seed}|samples").as_bytes())[..8].try_into().expect("eight"));
        for d in dims {
            let mut pair = Vec::new();
            for sign in [ISign::Plus, ISign::Minus] {
                let fp = Fingerprinter::new(model, f.clone(), *d)
                    .and_then(|x| x.with_i_sign(sign))
                    .and_then(|x| x.with_seed(sample_seed))
                    .map_err(|e| bad(format!("the evaluator at GF({}), D = {d}: {e}", f.p())))?
                    .with_constant(symbolica::atom::Symbol::PI, pi);
                pair.push(fp);
            }
            fps.push((f.clone(), *d, pair));
        }
    }
    for name in entries {
        let e = store.entry(name).ok_or_else(|| bad(format!("the store has no entry {name}")))?;
        for (key, functional) in &e.laurent {
            let mut todo: Vec<Vec<String>> =
                functional.leg_classes(model.fields()).map_err(|x| bad(x.to_string()))?.iter().map(|c| sorted(c)).collect();
            todo.sort();
            todo.dedup();
            let mut done: BTreeSet<Vec<String>> = BTreeSet::new();
            for first in todo {
                if done.contains(&first) {
                    continue;
                }
                // the component: every class a column of one of its classes lives in (a Hermitian column X + X^dag
                // lives in a class and its conjugate: restricted to one of them the two pieces of a pair coincide up
                // to i, so the fit is joint over the classes the columns connect)
                let mut comp: BTreeSet<Vec<String>> = [first.clone()].into_iter().collect();
                let cols: Vec<&crate::matching::Element> = loop {
                    let cols: Vec<&crate::matching::Element> =
                        basis.elements.iter().filter(|el| el.classes.iter().any(|c| comp.contains(&sorted(c)))).collect();
                    let more: BTreeSet<Vec<String>> = cols.iter().flat_map(|el| el.classes.iter().map(|c| sorted(c))).collect();
                    if more.is_subset(&comp) {
                        break cols;
                    }
                    comp.extend(more);
                };
                done.extend(comp.iter().cloned());
                let at = format!(
                    "{name} key {key:?} classes {}",
                    comp.iter().map(|c| c.join(" ")).collect::<Vec<_>>().join(" + ")
                );
                if cols.is_empty() {
                    rep.undecided.push(format!("{at}: no column of the basis lives in the class"));
                    continue;
                }
                // per column, per (field, D): the images under +i and -i
                let mut per: Vec<Vec<(u64, usize, u64, u64)>> = vec![Vec::new(); cols.len()];
                let mut failed = None;
                'fits: for (f, d, pair) in &fps {
                    let mut sol = Vec::new();
                    for fp in pair {
                        let mut a: Vec<Vec<u64>> = vec![Vec::new(); cols.len()];
                        let mut b: Vec<u64> = Vec::new();
                        for class in &comp {
                            let s = fp.samples(class, cols.len() + 8, 0).map_err(|x| bad(format!("{at}: {x}")))?;
                            for (j, c) in cols.iter().enumerate() {
                                a[j].extend(fp.functional(&c.functional, &s).map_err(|x| bad(format!("{at}: {x}")))?);
                            }
                            b.extend(fp.functional(functional, &s).map_err(|x| bad(format!("{at}: {x}")))?);
                        }
                        match solve(f, &a, &b) {
                            Ok(Some(c)) => sol.push(c),
                            Ok(None) => {
                                failed = Some(format!("{at}: the {} columns are dependent on the samples (GF({}), D = {d})", cols.len(), f.p()));
                                break 'fits;
                            }
                            Err(()) => {
                                failed = Some(format!("{at}: the density is not in the span of its {} columns (GF({}), D = {d})", cols.len(), f.p()));
                                break 'fits;
                            }
                        }
                    }
                    for (j, slot) in per.iter_mut().enumerate() {
                        slot.push((f.p(), *d, sol[0][j], sol[1][j]));
                    }
                }
                if let Some(why) = failed {
                    rep.undecided.push(why);
                    continue;
                }
                *rep.classes.entry((*name).to_owned()).or_default() += comp.len();
                for (j, im) in per.iter().enumerate() {
                    rep.tested += 1;
                    if im.iter().all(|(_, _, a, b)| a == b) {
                        rep.real += 1;
                    } else {
                        let fs: BTreeMap<u64, &PrimeField> = fields.iter().map(|f| (f.p(), f)).collect();
                        rep.not_real.push(NotReal {
                            name: format!("{at} column {}", cols[j].name),
                            images: im.iter().map(|(p, d, a, b)| (*p, *d, *a, *b, imaginary_part(fs[p], *a, *b))).collect(),
                        });
                    }
                }
            }
        }
    }
    Ok(rep)
}

/// The JSON form of a list of values that are not real.
pub fn not_real_json(v: &[NotReal]) -> Value {
    Value::Array(
        v.iter()
            .map(|n| {
                json!({"name": n.name, "images": n.images.iter().map(|(p, d, a, b, im)| json!({"p": p, "D": d, "plus_i": a, "minus_i": b, "imaginary_part": im})).collect::<Vec<_>>()})
            })
            .collect(),
    )
}
