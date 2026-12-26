//! The re-expansion and the exact rank of a rule (the over-complete form).
//!
//! A rule's value is `sum_r sum_c N_r (x) L_c (x) coupling(r, c)`. Its
//! RE-EXPANSION ([`RuleExpansion`]) is that sum on the coordinates (canonical
//! product with its dimension factor; Lorentz column, by its structure's
//! text; parameter monomial: the row's parameters times the coupling's
//! monomial), each with its exact `Q(i)` coefficient. A coupling expression
//! is read as a polynomial of format-2 parameters over `Q(i)` (Symbolica's
//! print: numbers, `𝑖`, names, `+ - * / ^`, parentheses); one that is not
//! (a function, a division by a symbol, ...) is an opaque coordinate named by
//! the coupling. The EXACT RANK is the rank over `Q(i)` of that matrix
//! (canonical products x the other coordinates), never on numerical defaults
//! of parameters.

use std::collections::{BTreeMap, BTreeSet};

use super::canon::{self, Declarations};
use super::explicit::{DimFactor, ExplicitFactor, ExplicitNetwork, ExplicitTerm, OpenLabel};
use super::validate::{F2, ResolvedParticle, ValidatedModel};
use super::values::{self, ConcreteTables, Dense};
use super::{IndexModel, Monomial, Qi, Refusal, RefusalKind};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

/// A coordinate of the re-expansion.
pub type Coordinate = (Vec<ExplicitFactor>, DimFactor, String, Monomial);

/// The re-expansion of a rule: coordinate -> its exact coefficient (no zero).
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct RuleExpansion {
    /// The rule's legs (the open labels of the products refer to them).
    pub legs: Vec<String>,
    /// coordinate -> coefficient.
    pub entries: BTreeMap<Coordinate, Qi>,
}

/// A coupling expression as a polynomial of parameters over `Q(i)`.
pub type Poly = BTreeMap<Monomial, Qi>;

fn poly_mul(a: &Poly, b: &Poly) -> Poly {
    let mut out = Poly::new();
    for (ma, ca) in a {
        for (mb, cb) in b {
            let mut m = ma.clone();
            for (p, k) in mb {
                *m.entry(p.clone()).or_insert(0) += k;
            }
            let e = out.entry(m).or_insert_with(Qi::zero);
            *e = e.add(&ca.mul(cb));
        }
    }
    out.retain(|_, c| !c.is_zero());
    out
}

fn poly_add(a: &Poly, b: &Poly, sign: bool) -> Poly {
    let mut out = a.clone();
    for (m, c) in b {
        let e = out.entry(m.clone()).or_insert_with(Qi::zero);
        *e = if sign { e.sub(c) } else { e.add(c) };
    }
    out.retain(|_, c| !c.is_zero());
    out
}

fn constant(p: &Poly) -> Option<Qi> {
    match p.len() {
        0 => Some(Qi::zero()),
        1 => p.get(&Monomial::new()).cloned(),
        _ => None,
    }
}

struct CP<'a> {
    c: Vec<char>,
    i: usize,
    _t: &'a str,
}

impl CP<'_> {
    fn peek(&mut self) -> Option<char> {
        while self.c.get(self.i).is_some_and(|c| c.is_whitespace()) {
            self.i += 1;
        }
        self.c.get(self.i).copied()
    }
    fn expr(&mut self) -> Option<Poly> {
        let mut l = self.term()?;
        loop {
            match self.peek() {
                Some('+') => {
                    self.i += 1;
                    let r = self.term()?;
                    l = poly_add(&l, &r, false);
                }
                Some('-') => {
                    self.i += 1;
                    let r = self.term()?;
                    l = poly_add(&l, &r, true);
                }
                _ => return Some(l),
            }
        }
    }
    fn term(&mut self) -> Option<Poly> {
        let mut l = self.unary()?;
        loop {
            match self.peek() {
                Some('*') => {
                    self.i += 1;
                    let r = self.unary()?;
                    l = poly_mul(&l, &r);
                }
                Some('/') => {
                    self.i += 1;
                    let r = self.unary()?;
                    let inv = constant(&r)?.inv()?;
                    l = poly_mul(&l, &Poly::from([(Monomial::new(), inv)]));
                }
                _ => return Some(l),
            }
        }
    }
    fn unary(&mut self) -> Option<Poly> {
        match self.peek() {
            Some('-') => {
                self.i += 1;
                let x = self.unary()?;
                Some(poly_mul(&x, &Poly::from([(Monomial::new(), Qi::int(-1))])))
            }
            Some('+') => {
                self.i += 1;
                self.unary()
            }
            _ => {
                let base = self.atom()?;
                if self.peek() == Some('^') {
                    self.i += 1;
                    let paren = self.peek() == Some('(');
                    if paren {
                        self.i += 1;
                    }
                    let neg = if self.peek() == Some('-') {
                        self.i += 1;
                        true
                    } else {
                        false
                    };
                    let s = self.i;
                    while self.c.get(self.i).is_some_and(|c| c.is_ascii_digit()) {
                        self.i += 1;
                    }
                    let e: u32 = self.c[s..self.i].iter().collect::<String>().parse().ok()?;
                    if paren {
                        if self.peek() != Some(')') {
                            return None;
                        }
                        self.i += 1;
                    }
                    if neg {
                        if let Some(c) = constant(&base) {
                            return Some(Poly::from([(Monomial::new(), c.inv()?.pow(e))]));
                        }
                        // a Laurent monomial: one symbol to a negative power, kept as the symbol `name^-1`
                        let (m, c) = base.iter().next()?;
                        if base.len() != 1 || m.len() != 1 || !c.is_one() {
                            return None;
                        }
                        let (sym, k) = m.iter().next()?;
                        return Some(Poly::from([(
                            Monomial::from([(format!("{sym}^-1"), k * e)]),
                            Qi::one(),
                        )]));
                    }
                    let mut out = Poly::from([(Monomial::new(), Qi::one())]);
                    for _ in 0..e {
                        out = poly_mul(&out, &base);
                    }
                    return Some(out);
                }
                Some(base)
            }
        }
    }
    fn atom(&mut self) -> Option<Poly> {
        match self.peek()? {
            '(' => {
                self.i += 1;
                let e = self.expr()?;
                if self.peek() != Some(')') {
                    return None;
                }
                self.i += 1;
                Some(e)
            }
            '\u{1D456}' => {
                self.i += 1;
                Some(Poly::from([(Monomial::new(), Qi::i())]))
            }
            c if c.is_ascii_digit() => {
                let s = self.i;
                while self
                    .c
                    .get(self.i)
                    .is_some_and(|c| c.is_ascii_digit() || *c == '.')
                {
                    self.i += 1;
                }
                let text: String = self.c[s..self.i].iter().collect();
                let q = match text.split_once('.') {
                    None => Rational::from(text.parse::<Integer>().ok()?),
                    Some((a, b)) => {
                        let num: Integer = format!("{a}{b}").parse().ok()?;
                        let den: Integer = format!("1{}", "0".repeat(b.len())).parse().ok()?;
                        Rational::from(num) / &Rational::from(den)
                    }
                };
                let mut v = Qi::real(q);
                if self.c.get(self.i) == Some(&'\u{1D456}') {
                    self.i += 1;
                    v = v.mul(&Qi::i());
                }
                Some(Poly::from([(Monomial::new(), v)]))
            }
            c if c.is_ascii_alphabetic() || c == '_' => {
                let s = self.i;
                while self
                    .c
                    .get(self.i)
                    .is_some_and(|c| c.is_ascii_alphanumeric() || *c == '_')
                {
                    self.i += 1;
                }
                if self.peek() == Some('(') {
                    return None;
                }
                let name: String = self.c[s..self.i].iter().collect();
                Some(Poly::from([(Monomial::from([(name, 1)]), Qi::one())]))
            }
            _ => None,
        }
    }
}

/// A coupling expression as a polynomial; `None` when it is not one.
pub fn coupling_poly(expression: &str) -> Option<Poly> {
    let mut p = CP {
        c: expression.chars().collect(),
        i: 0,
        _t: expression,
    };
    let e = p.expr()?;
    if p.peek().is_some() {
        return None;
    }
    Some(e)
}

pub(crate) struct RankInput<'a> {
    pub(crate) decl: &'a Declarations,
    pub(crate) f2: &'a F2,
    pub(crate) block: &'a IndexModel,
    pub(crate) particles: &'a BTreeMap<String, ResolvedParticle>,
}

fn cell_poly(input: &RankInput<'_>, coupling: &str) -> Poly {
    input
        .f2
        .coupling_expressions
        .get(coupling)
        .and_then(|e| e.as_deref())
        .and_then(coupling_poly)
        .unwrap_or_else(|| {
            Poly::from([(
                Monomial::from([(format!("coupling:{coupling}"), 1)]),
                Qi::one(),
            )])
        })
}

fn lorentz_key(input: &RankInput<'_>, name: &str) -> String {
    input.f2.lorentz.get(name).map_or_else(
        || format!("name:{name}"),
        |s| s.chars().filter(|c| !c.is_whitespace()).collect(),
    )
}

/// The canonical rows of a rule entry (each row's canonical network).
pub(crate) fn canonical_rows(
    input: &RankInput<'_>,
    rule: &str,
) -> Result<Vec<canon::CanonicalNetwork>, Refusal> {
    let entry = &input.block.rules[rule];
    let legs = &input
        .f2
        .rules
        .iter()
        .find(|r| r.name == rule)
        .expect("rule")
        .particles;
    entry
        .rows
        .iter()
        .map(|row| {
            let x = explicit_of(input, legs, &row.network)?;
            canon::canonical(input.decl, &x)
        })
        .collect()
}

pub(crate) fn explicit_of(
    input: &RankInput<'_>,
    legs: &[String],
    net: &super::Network,
) -> Result<ExplicitNetwork, Refusal> {
    let mut out = ExplicitNetwork::default();
    for t in &net.terms {
        let mut factors = Vec::new();
        for f in &t.factors {
            let spaces: Vec<String> = match &f.head {
                super::Head::Tensor(n) => input
                    .decl
                    .tensors
                    .get(n)
                    .map(|x| x.0.clone())
                    .unwrap_or_default(),
                super::Head::Delta(s) => vec![
                    s.clone(),
                    input
                        .decl
                        .spaces
                        .get(s)
                        .map(|x| x.1.clone())
                        .unwrap_or_default(),
                ],
            };
            let mut args = Vec::new();
            for (a, space) in f.args.iter().zip(&spaces) {
                args.push(match *a {
                    super::Arg::Sum(n) => super::Label::Summed(n),
                    super::Arg::Leg { leg, nth } => {
                        let slots = &input.particles[&legs[leg as usize - 1]].slots;
                        let cands: Vec<usize> = slots
                            .iter()
                            .enumerate()
                            .filter(|(_, s)| *s == space)
                            .map(|(k, _)| k)
                            .collect();
                        let k = *cands
                            .get(nth.map_or(0, |n| n as usize - 1))
                            .ok_or_else(|| {
                                Refusal::new(
                                    RefusalKind::LegSlot,
                                    format!("leg({leg}) has no slot in {space}"),
                                )
                            })?;
                        super::Label::Open(OpenLabel {
                            leg,
                            slot: k as u32,
                        })
                    }
                });
            }
            factors.push(ExplicitFactor {
                head: f.head.clone(),
                args,
            });
        }
        out.terms.push(ExplicitTerm {
            coef: t.coef.clone(),
            params: t.params.clone(),
            dims: DimFactor::default(),
            factors,
        });
    }
    Ok(out)
}

pub(crate) fn expand(input: &RankInput<'_>, rule: &str) -> Result<RuleExpansion, Refusal> {
    let f2rule = input
        .f2
        .rules
        .iter()
        .find(|r| r.name == rule)
        .ok_or_else(|| Refusal::new(RefusalKind::UnknownRule, rule.to_owned()))?;
    let entry = input
        .block
        .rules
        .get(rule)
        .ok_or_else(|| Refusal::new(RefusalKind::UnknownRule, format!("rules.{rule}")))?;
    let rows = canonical_rows(input, rule)?;
    let mut entries: BTreeMap<Coordinate, Qi> = BTreeMap::new();
    for (i, crow) in f2rule.couplings.iter().enumerate() {
        let net = if entry.rank > 1 { &rows[i] } else { &rows[0] };
        for (j, c) in crow.iter().enumerate() {
            let Some(c) = c else { continue };
            let poly = cell_poly(input, c);
            let lk = lorentz_key(input, &f2rule.lorentz_structures[j]);
            for t in &net.terms {
                for (m, cc) in &poly {
                    let mut mono = t.params.clone();
                    for (p, k) in m {
                        *mono.entry(p.clone()).or_insert(0) += k;
                    }
                    let key = (t.factors.clone(), t.dims.clone(), lk.clone(), mono);
                    let e = entries.entry(key).or_insert_with(Qi::zero);
                    *e = e.add(&t.coef.mul(cc));
                }
            }
        }
    }
    entries.retain(|_, c| !c.is_zero());
    Ok(RuleExpansion {
        legs: f2rule.particles.clone(),
        entries,
    })
}

/// The rank over `Q(i)` of a matrix given by rows of sparse entries.
pub fn rank_qi(rows: Vec<BTreeMap<usize, Qi>>) -> usize {
    let mut rows: Vec<BTreeMap<usize, Qi>> = rows.into_iter().filter(|r| !r.is_empty()).collect();
    let mut rank = 0;
    while let Some(pivot_row) = rows.iter().position(|r| !r.is_empty()) {
        let pr = rows.swap_remove(pivot_row);
        let (&col, pv) = pr.iter().next().expect("non-empty");
        let pinv = pv.inv().expect("non-zero pivot");
        rank += 1;
        for r in rows.iter_mut() {
            if let Some(v) = r.get(&col).cloned() {
                let factor = v.mul(&pinv);
                for (k, x) in &pr {
                    let e = r.entry(*k).or_insert_with(Qi::zero);
                    *e = e.sub(&factor.mul(x));
                }
                r.retain(|_, x| !x.is_zero());
            }
        }
        rows.retain(|r| !r.is_empty());
    }
    rank
}

/// The rank over `GF(p)` of dense rows.
pub fn rank_mod(field: &crate::exact::PrimeField, mut rows: Vec<Vec<u64>>) -> usize {
    let ncol = rows.first().map_or(0, Vec::len);
    let mut rank = 0;
    for col in 0..ncol {
        let Some(p) = (rank..rows.len()).find(|&r| rows[r][col] != 0) else {
            continue;
        };
        rows.swap(rank, p);
        let inv = field.inv(rows[rank][col]).expect("non-zero");
        let pivot = rows[rank].clone();
        for (r, row) in rows.iter_mut().enumerate() {
            if r != rank && row[col] != 0 {
                let f = field.mul(row[col], inv);
                for (x, p) in row[col..].iter_mut().zip(&pivot[col..]) {
                    *x = field.sub(*x, field.mul(f, *p));
                }
            }
        }
        rank += 1;
    }
    rank
}

fn matrix_rank(exp: &RuleExpansion) -> usize {
    let mut row_index: BTreeMap<(&Vec<ExplicitFactor>, &DimFactor), usize> = BTreeMap::new();
    let mut col_index: BTreeMap<(&String, &Monomial), usize> = BTreeMap::new();
    let mut rows: Vec<BTreeMap<usize, Qi>> = Vec::new();
    for ((p, d, l, m), c) in &exp.entries {
        let nr = row_index.len();
        let r = *row_index.entry((p, d)).or_insert(nr);
        let nc = col_index.len();
        let k = *col_index.entry((l, m)).or_insert(nc);
        if r == rows.len() {
            rows.push(BTreeMap::new());
        }
        rows[r].insert(k, c.clone());
    }
    rank_qi(rows)
}

impl ValidatedModel {
    fn rank_input(&self) -> Result<RankInput<'_>, Refusal> {
        match (&self.block, &self.decl, &self.f2) {
            (Some(block), Some(decl), Some(f2)) => Ok(RankInput {
                decl,
                f2,
                block,
                particles: &self.particles,
            }),
            _ => Err(Refusal::new(
                RefusalKind::MissingKey,
                "the model has no index_model block",
            )),
        }
    }

    /// The re-expansion of rule `rule`.
    pub fn expand_rule(&self, rule: &str) -> Result<RuleExpansion, Refusal> {
        expand(&self.rank_input()?, rule)
    }

    /// The exact rank over `Q(i)` of rule `rule` on the coordinates.
    pub fn exact_rank(&self, rule: &str) -> Result<usize, Refusal> {
        Ok(matrix_rank(&self.expand_rule(rule)?))
    }
}

/// Whether rule `ra` of model `a` and rule `rb` of model `b` re-expand to the same value (same
/// legs, same coordinates, same coefficients): the comparison of a writer's two forms of one rule.
pub fn same_rule(
    a: &ValidatedModel,
    ra: &str,
    b: &ValidatedModel,
    rb: &str,
) -> Result<bool, Refusal> {
    let (x, y) = (a.expand_rule(ra)?, b.expand_rule(rb)?);
    Ok(x == y)
}

/// The over-complete check: a rule with more rows than its exact rank (on
/// canonical forms, or by value in a concrete model) has each row ONE tensor
/// direction times ONE Lorentz column, the (direction, column) pairs distinct,
/// the distinct directions linearly independent (canonically and by value), and
/// a non-zero expansion.
pub(crate) fn check_over_complete(
    input: &RankInput<'_>,
    tables: &[(String, ConcreteTables)],
    on: &dyn Fn(&str) -> bool,
) -> Result<(), Refusal> {
    for (rule, entry) in &input.block.rules {
        let ctx = format!("rules.{rule}");
        let exp = expand(input, rule)?;
        if exp.entries.is_empty() {
            return Err(Refusal::new(
                RefusalKind::ZeroExpansion,
                format!("{ctx}: the re-expansion of the rule is zero"),
            ));
        }
        if entry.rows.len() < 2 || !on("over_complete") {
            continue;
        }
        let f2rule = input
            .f2
            .rules
            .iter()
            .find(|r| &r.name == rule)
            .expect("rule");
        let rows = canonical_rows(input, rule)?;
        let rank_canon = matrix_rank(&exp);
        // directions by value per concrete model
        let mut value_rank = usize::MAX;
        let mut value_dirs: Vec<(String, Vec<Vec<u64>>, crate::exact::PrimeField)> = Vec::new();
        let open: Vec<(OpenLabel, String)> = f2rule
            .particles
            .iter()
            .enumerate()
            .flat_map(|(k, p)| {
                input.particles[p]
                    .slots
                    .iter()
                    .enumerate()
                    .map(move |(s, sp)| {
                        (
                            OpenLabel {
                                leg: k as u32 + 1,
                                slot: s as u32,
                            },
                            sp.clone(),
                        )
                    })
            })
            .collect();
        for (model, t) in tables {
            let vals: Option<Vec<Dense>> = rows
                .iter()
                .map(|row| {
                    let mut x = row.to_explicit();
                    for term in x.terms.iter_mut() {
                        term.params.clear();
                    }
                    values::evaluate(t, input.decl, &x, &open)
                })
                .collect();
            let Some(vals) = vals else { continue };
            let fl = &t.field;
            // the re-expansion by value: rows of the matrix = value components
            let mut cols: BTreeMap<(String, Monomial), usize> = BTreeMap::new();
            for (i, crow) in f2rule.couplings.iter().enumerate() {
                let r = if entry.rank > 1 { i } else { 0 };
                for (j, c) in crow.iter().enumerate() {
                    let Some(c) = c else { continue };
                    for term in &rows[r].terms {
                        for m in cell_poly(input, c).keys() {
                            let mut mono = term.params.clone();
                            for (p, k) in m {
                                *mono.entry(p.clone()).or_insert(0) += k;
                            }
                            let n = cols.len();
                            cols.entry((lorentz_key(input, &f2rule.lorentz_structures[j]), mono))
                                .or_insert(n);
                        }
                    }
                }
            }
            let ncomp = vals[0].data.len();
            let mut m = vec![vec![0u64; cols.len()]; ncomp];
            for (i, crow) in f2rule.couplings.iter().enumerate() {
                let r = if entry.rank > 1 { i } else { 0 };
                for (j, c) in crow.iter().enumerate() {
                    let Some(c) = c else { continue };
                    for term in &rows[r].terms {
                        let mut single = ExplicitNetwork {
                            terms: vec![term.clone()],
                        };
                        single.terms[0].params.clear();
                        let Some(v) = values::evaluate(t, input.decl, &single, &open) else {
                            continue;
                        };
                        for (mono, cc) in cell_poly(input, c) {
                            let mut full = term.params.clone();
                            for (p, k) in &mono {
                                *full.entry(p.clone()).or_insert(0) += k;
                            }
                            let k =
                                cols[&(lorentz_key(input, &f2rule.lorentz_structures[j]), full)];
                            let ci = values::qi_image(fl, &cc, false)?;
                            for (comp, x) in v.data.iter().enumerate() {
                                m[comp][k] = fl.add(m[comp][k], fl.mul(*x, ci));
                            }
                        }
                    }
                }
            }
            value_rank = value_rank.min(rank_mod(fl, m));
            value_dirs.push((
                model.clone(),
                vals.into_iter().map(|d| d.data).collect(),
                fl.clone(),
            ));
        }
        let exact = rank_canon.min(value_rank);
        if entry.rows.len() <= exact {
            continue;
        }
        // over-complete: one row per direction and column
        let bad = |kind, why: String| {
            Refusal::new(
                kind,
                format!(
                    "{ctx}: {} rows, exact rank {exact}: {why}",
                    entry.rows.len()
                ),
            )
        };
        let mut seen: BTreeSet<(usize, usize)> = BTreeSet::new();
        // directions: the rows' canonical networks up to a scalar
        let mut directions: Vec<usize> = Vec::new();
        let mut reps: Vec<usize> = Vec::new();
        for (k, row) in rows.iter().enumerate() {
            let d = reps
                .iter()
                .position(|&r| proportional(&rows[r], row))
                .unwrap_or_else(|| {
                    reps.push(k);
                    reps.len() - 1
                });
            directions.push(d);
        }
        // the distinct directions linearly independent, canonically ...
        let mut keys: BTreeMap<(Vec<ExplicitFactor>, DimFactor, Monomial), usize> = BTreeMap::new();
        let mut mat: Vec<BTreeMap<usize, Qi>> = Vec::new();
        for &r in &reps {
            let mut row = BTreeMap::new();
            for t in &rows[r].terms {
                let n = keys.len();
                let k = *keys
                    .entry((t.factors.clone(), t.dims.clone(), t.params.clone()))
                    .or_insert(n);
                row.insert(k, t.coef.clone());
            }
            mat.push(row);
        }
        if rank_qi(mat) < reps.len() {
            return Err(bad(
                RefusalKind::DependentDirections,
                format!(
                    "the {} distinct tensor directions are linearly dependent (canonical forms)",
                    reps.len()
                ),
            ));
        }
        // ... and by value
        for (model, dirs, fl) in &value_dirs {
            let sel: Vec<Vec<u64>> = reps.iter().map(|&r| dirs[r].clone()).collect();
            if rank_mod(fl, sel) < reps.len() {
                return Err(bad(
                    RefusalKind::DependentDirections,
                    format!(
                        "the {} distinct tensor directions are linearly dependent by value in concrete model {model} (e.g. the Jacobi identity)",
                        reps.len()
                    ),
                ));
            }
        }
        for (i, crow) in f2rule.couplings.iter().enumerate() {
            let cells: Vec<usize> = crow
                .iter()
                .enumerate()
                .filter(|(_, c)| c.is_some())
                .map(|(j, _)| j)
                .collect();
            if cells.len() != 1 {
                return Err(bad(
                    RefusalKind::OverCompleteShape,
                    format!(
                        "row {i} has {} Lorentz columns (an over-complete form has ONE tensor direction x ONE Lorentz column per row)",
                        cells.len()
                    ),
                ));
            }
            if !seen.insert((directions[i], cells[0])) {
                return Err(bad(
                    RefusalKind::OverCompleteShape,
                    format!("row {i} repeats a (direction, column) pair"),
                ));
            }
        }
    }
    Ok(())
}

fn proportional(a: &canon::CanonicalNetwork, b: &canon::CanonicalNetwork) -> bool {
    if a.terms.len() != b.terms.len() || a.terms.is_empty() {
        return false;
    }
    let ratio = b.terms[0].coef.div(&a.terms[0].coef);
    let Some(ratio) = ratio else { return false };
    a.terms.iter().zip(&b.terms).all(|(x, y)| {
        x.factors == y.factors
            && x.dims == y.dims
            && x.params == y.params
            && x.coef.mul(&ratio) == y.coef
    })
}
