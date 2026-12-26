//! The reader of the Lorentz structures of a format-2 model file (UFO-style
//! text) onto the reducer's input [`Term`]s.
//!
//! Vocabulary: `Gamma(mu, i, j)`, `ProjM(i, j)` = `PL`, `ProjP(i, j)` = `PR`,
//! `Gamma5(i, j)`, `Identity(i, j)` (spinor matrices, row `i`, column `j`),
//! `Metric(mu, nu)`, `P(mu, leg)`, `Epsilon(mu, nu, rho, sigma)` (barred; the file's
//! convention, `feynkit_model::levi_civita::file_sign` times the reducer's `eps`); a
//! Lorentz index wrapped in `Bar(..)` / `Hat(..)` is barred / hatted, a bare
//! one full; `idx(a, k)` is the slot `a` of leg `k`, `dummy(k)` a contracted
//! label. Coefficients: integers, `a/b`, `complex(re, im)` with rational
//! parts, products, sums, differences, integer powers and parentheses. Every
//! other head or symbol is refused by name (a reader that lacks an input
//! refuses, it never drops a factor).
//!
//! The spinor matrices of a summand are chained by their indices into open
//! lines (left to right from the row index that is no column); a closed chain
//! (a trace) and a row index used twice are refused.

use std::collections::{BTreeMap, BTreeSet};

use super::{Bosonic, C, Dirac, ReduceError, Slot, Space, Term};

fn input(msg: impl Into<String>) -> ReduceError {
    ReduceError::Input(msg.into())
}

/// A parsed argument or factor: a call `head(args)`, a symbol or an integer.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Node {
    Call(String, Vec<Node>),
    Sym(String),
    Int(i64),
}

/// A polynomial in the factors: monomials (coefficient, factors).
type Poly = Vec<(C, Vec<Node>)>;

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
    text: &'a str,
}

impl<'a> Parser<'a> {
    fn ws(&mut self) {
        while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
            self.i += 1;
        }
    }
    fn peek(&mut self) -> Option<u8> {
        self.ws();
        self.s.get(self.i).copied()
    }
    fn eat(&mut self, c: u8) -> bool {
        if self.peek() == Some(c) {
            self.i += 1;
            true
        } else {
            false
        }
    }
    fn fail(&self, what: &str) -> ReduceError {
        input(format!(
            "Lorentz structure {:?}: {what} at offset {}",
            self.text, self.i
        ))
    }
    fn expr(&mut self) -> Result<Poly, ReduceError> {
        let mut out = self.term()?;
        loop {
            if self.eat(b'+') {
                out.extend(self.term()?);
            } else if self.eat(b'-') {
                out.extend(neg(self.term()?));
            } else {
                return Ok(out);
            }
        }
    }
    fn term(&mut self) -> Result<Poly, ReduceError> {
        let mut out = self.unary()?;
        loop {
            if self.peek() == Some(b'*') && self.s.get(self.i + 1) != Some(&b'*') {
                self.i += 1;
                out = mul(&out, &self.unary()?);
            } else if self.eat(b'/') {
                let d = self.unary()?;
                let c = match d.as_slice() {
                    [(c, f)] if f.is_empty() && !c.is_zero() => c.clone(),
                    _ => return Err(self.fail("a division by something other than a number")),
                };
                out = scale(&out, &inverse(&c));
            } else {
                return Ok(out);
            }
        }
    }
    fn unary(&mut self) -> Result<Poly, ReduceError> {
        if self.eat(b'-') {
            return Ok(neg(self.unary()?));
        }
        if self.eat(b'+') {
            return self.unary();
        }
        let base = self.atom()?;
        let pow = if self.peek() == Some(b'*') && self.s.get(self.i + 1) == Some(&b'*') {
            self.i += 2;
            true
        } else {
            self.eat(b'^')
        };
        if !pow {
            return Ok(base);
        }
        let n = match self.atom_node()? {
            Node::Int(n) if (0..=16).contains(&n) => n,
            other => {
                return Err(self.fail(&format!("a power that is not a small integer ({other:?})")));
            }
        };
        let mut out = vec![(C::int(1), vec![])];
        for _ in 0..n {
            out = mul(&out, &base);
        }
        Ok(out)
    }
    fn atom(&mut self) -> Result<Poly, ReduceError> {
        if self.eat(b'(') {
            let e = self.expr()?;
            if !self.eat(b')') {
                return Err(self.fail("an unclosed parenthesis"));
            }
            return Ok(e);
        }
        match self.atom_node()? {
            Node::Int(n) => Ok(vec![(C::int(n), vec![])]),
            Node::Call(h, a) if h == "complex" => {
                let part = |x: &Node| match x {
                    Node::Int(n) => Ok(*n),
                    _ => Err(self.fail("complex() with a non-integer part")),
                };
                if a.len() != 2 {
                    return Err(self.fail("complex() without two parts"));
                }
                let (re, im) = (part(&a[0])?, part(&a[1])?);
                Ok(vec![(C::int(re).add(&C::i().scale(im)), vec![])])
            }
            n @ Node::Call(..) => Ok(vec![(C::int(1), vec![n])]),
            Node::Sym(s) => Err(self.fail(&format!("the symbol {s:?} (not read: refused)"))),
        }
    }
    fn atom_node(&mut self) -> Result<Node, ReduceError> {
        self.ws();
        let start = self.i;
        if self.peek().is_some_and(|c| c.is_ascii_digit()) {
            while self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
                self.i += 1;
            }
            if self.s.get(self.i) == Some(&b'.') {
                return Err(self.fail("a decimal number (refused: not exact)"));
            }
            return self.text[start..self.i]
                .parse()
                .map(Node::Int)
                .map_err(|_| self.fail("an integer out of range"));
        }
        while self.i < self.s.len()
            && (self.s[self.i].is_ascii_alphanumeric() || self.s[self.i] == b'_')
        {
            self.i += 1;
        }
        if start == self.i {
            return Err(self.fail("an unexpected character"));
        }
        let name = self.text[start..self.i].to_owned();
        if !self.eat(b'(') {
            return Ok(Node::Sym(name));
        }
        let mut args = Vec::new();
        if !self.eat(b')') {
            loop {
                let neg = self.eat(b'-');
                let a = self.atom_node()?;
                args.push(match (neg, a) {
                    (true, Node::Int(n)) => Node::Int(-n),
                    (false, a) => a,
                    _ => return Err(self.fail("a negated argument that is not a number")),
                });
                if self.eat(b',') {
                    continue;
                }
                if self.eat(b')') {
                    break;
                }
                return Err(self.fail("an argument list without ')'"));
            }
        }
        Ok(Node::Call(name, args))
    }
}

fn neg(p: Poly) -> Poly {
    p.into_iter().map(|(c, f)| (c.neg(), f)).collect()
}

fn scale(p: &Poly, k: &C) -> Poly {
    p.iter().map(|(c, f)| (c.mul(k), f.clone())).collect()
}

fn inverse(c: &C) -> C {
    // 1/(a + i b) = (a - i b)/(a^2 + b^2)
    let n = &(&c.re * &c.re) + &(&c.im * &c.im);
    C {
        re: &c.re / &n,
        im: -(&c.im / &n),
    }
}

fn mul(a: &Poly, b: &Poly) -> Poly {
    let mut out = Vec::with_capacity(a.len() * b.len());
    for (ca, fa) in a {
        for (cb, fb) in b {
            let mut f = fa.clone();
            f.extend(fb.iter().cloned());
            out.push((ca.mul(cb), f));
        }
    }
    out
}

/// The canonical text of a label node (`idx(1,3)` -> `i1_3`, `dummy(2)` -> `d2`).
fn label(n: &Node) -> Result<String, ReduceError> {
    match n {
        Node::Call(h, a) if h == "idx" && a.len() == 2 => match (&a[0], &a[1]) {
            (Node::Int(s), Node::Int(k)) => Ok(format!("i{s}_{k}")),
            _ => Err(input(format!("idx() with non-integer arguments: {n:?}"))),
        },
        Node::Call(h, a) if h == "dummy" && a.len() == 1 => match &a[0] {
            Node::Int(k) => Ok(format!("d{k}")),
            _ => Err(input(format!("dummy() with a non-integer argument: {n:?}"))),
        },
        Node::Int(k) => Ok(format!("n{k}")),
        _ => Err(input(format!("not an index: {n:?}"))),
    }
}

/// `(space, label)` of a Lorentz index (`Bar(..)`, `Hat(..)` or bare = full).
fn lorentz(n: &Node) -> Result<(Space, String), ReduceError> {
    match n {
        Node::Call(h, a) if (h == "Bar" || h == "Hat") && a.len() == 1 => {
            let (inner, l) = lorentz(&a[0])?;
            if inner != Space::Full {
                return Err(input(format!("a nested space wrapper: {n:?}")));
            }
            Ok((if h == "Bar" { Space::Bar } else { Space::Hat }, l))
        }
        _ => Ok((Space::Full, label(n)?)),
    }
}

/// The space of a metric or epsilon over indices of the given spaces: `None`
/// when the object is zero (a barred and a hatted index).
fn common_space(spaces: &[Space]) -> Option<Space> {
    let bar = spaces.contains(&Space::Bar);
    let hat = spaces.contains(&Space::Hat);
    match (bar, hat) {
        (true, true) => None,
        (true, false) => Some(Space::Bar),
        (false, true) => Some(Space::Hat),
        (false, false) => Some(Space::Full),
    }
}

/// One monomial as a [`Term`]; `None` when it vanishes by its spaces.
fn monomial(mut coef: C, factors: &[Node], text: &str) -> Result<Option<Term>, ReduceError> {
    let refuse = |w: String| input(format!("Lorentz structure {text:?}: {w}"));
    // row -> (column, matrix or None for the identity)
    let mut mats: BTreeMap<String, (String, Option<Dirac>)> = BTreeMap::new();
    let mut bosonic = Vec::new();
    for f in factors {
        let Node::Call(h, a) = f else {
            return Err(refuse(format!("a factor that is not a call: {f:?}")));
        };
        let arity = |n: usize| {
            if a.len() == n {
                Ok(())
            } else {
                Err(refuse(format!(
                    "{h} with {} arguments (expected {n})",
                    a.len()
                )))
            }
        };
        let (row, col, d) = match h.as_str() {
            "Gamma" => {
                arity(3)?;
                let (s, l) = lorentz(&a[0])?;
                (&a[1], &a[2], Some(Dirac::Gamma(s, Slot::Index(l))))
            }
            "ProjM" | "ProjP" | "Gamma5" | "Identity" => {
                arity(2)?;
                let d = match h.as_str() {
                    "ProjM" => Some(Dirac::PL),
                    "ProjP" => Some(Dirac::PR),
                    "Gamma5" => Some(Dirac::Gamma5),
                    _ => None,
                };
                (&a[0], &a[1], d)
            }
            "Metric" => {
                arity(2)?;
                let (s1, l1) = lorentz(&a[0])?;
                let (s2, l2) = lorentz(&a[1])?;
                let Some(s) = common_space(&[s1, s2]) else {
                    return Ok(None);
                };
                bosonic.push(Bosonic::Metric(s, l1, l2));
                continue;
            }
            "P" => {
                arity(2)?;
                let (s, l) = lorentz(&a[0])?;
                let leg = match &a[1] {
                    Node::Int(k) => *k,
                    other => return Err(refuse(format!("P() with leg {other:?}"))),
                };
                bosonic.push(Bosonic::Mom(s, format!("p{leg}"), l));
                continue;
            }
            "Epsilon" => {
                arity(4)?;
                let ix: Vec<(Space, String)> = a.iter().map(lorentz).collect::<Result<_, _>>()?;
                if ix.iter().any(|(s, _)| *s == Space::Hat) {
                    return Ok(None);
                }
                let mut labels = ix.into_iter().map(|(_, l)| l);
                let mut next = || labels.next().unwrap_or_default();
                bosonic.push(Bosonic::Eps([next(), next(), next(), next()]));
                // the file's Epsilon is file_sign * eps (eps^{0123} = +1, the reducer's): THE function
                coef = coef.scale(feynkit_model::levi_civita::file_sign());
                continue;
            }
            other => return Err(refuse(format!("the head {other:?} is not read (refused)"))),
        };
        let (row, col) = (label(row)?, label(col)?);
        if mats.insert(row.clone(), (col, d)).is_some() {
            return Err(refuse(format!("the spinor row index {row} is used twice")));
        }
    }
    let cols: BTreeSet<&String> = mats.values().map(|(c, _)| c).collect();
    let starts: Vec<String> = mats.keys().filter(|r| !cols.contains(r)).cloned().collect();
    let mut used = 0;
    let mut lines = Vec::new();
    for st in starts {
        let mut line = Vec::new();
        let mut at = st;
        while let Some((next, d)) = mats.get(&at) {
            used += 1;
            if let Some(d) = d {
                line.push(d.clone());
            }
            at = next.clone();
        }
        lines.push(line);
    }
    if used != mats.len() {
        return Err(refuse("a closed spinor chain (a trace) is not read".into()));
    }
    Ok(Some(Term {
        coef,
        lines,
        bosonic,
    }))
}

/// The terms of one Lorentz structure text (see the module documentation).
///
/// # Errors
///
/// [`ReduceError::Input`] naming what is not read.
pub fn lorentz_terms(structure: &str) -> Result<Vec<Term>, ReduceError> {
    let mut p = Parser {
        s: structure.as_bytes(),
        i: 0,
        text: structure,
    };
    let poly = p.expr()?;
    if p.peek().is_some() {
        return Err(p.fail("trailing text"));
    }
    let mut out = Vec::new();
    for (c, f) in poly {
        if c.is_zero() {
            continue;
        }
        if let Some(t) = monomial(c, &f, structure)? {
            out.push(t);
        }
    }
    Ok(out)
}

/// Whether a Lorentz structure has a hatted part BY VALUE: its exact reduction
/// has a coordinate with a hatted gamma rank `b > 0`, a hatted bosonic factor
/// or a `dh` (full bosonic objects not linked to a Dirac index are not split).
///
/// # Errors
///
/// As [`lorentz_terms`] and [`super::reduce`].
pub fn hatted_by_value(structure: &str) -> Result<bool, ReduceError> {
    super::c12_flagged(&lorentz_terms(structure)?)
}
