//! Laurent polynomials in the model's parameters with Gaussian-rational
//! coefficients: the couplings of a rule, read from and written to the model
//! file's expression text.

use std::collections::BTreeMap;

use symbolica::domains::{integer::Integer, rational::Rational};

use super::num::{Q, q_text};

/// A monomial: `(symbol, power)` sorted by symbol, no zero power.
pub type Mono = Vec<(String, i64)>;
/// A polynomial (powers may be negative).
pub type Poly = BTreeMap<Mono, Q>;

/// The constant polynomial.
pub fn constant(c: Q) -> Poly {
    let mut p = Poly::new();
    if !c.is_zero() {
        p.insert(Vec::new(), c);
    }
    p
}

/// `a + k b`.
pub fn add(a: &Poly, b: &Poly, k: &Q) -> Poly {
    let mut r = a.clone();
    for (m, c) in b {
        let e = r.entry(m.clone()).or_insert_with(Q::zero);
        *e = e.add(&c.mul(k));
    }
    r.retain(|_, c| !c.is_zero());
    r
}

fn mono_mul(a: &Mono, b: &Mono) -> Mono {
    let mut d: BTreeMap<String, i64> = BTreeMap::new();
    for (k, v) in a.iter().chain(b.iter()) {
        *d.entry(k.clone()).or_insert(0) += v;
    }
    d.into_iter().filter(|(_, v)| *v != 0).collect()
}

/// `a b`.
pub fn mul(a: &Poly, b: &Poly) -> Poly {
    let mut r = Poly::new();
    for (ma, ca) in a {
        for (mb, cb) in b {
            let m = mono_mul(ma, mb);
            let e = r.entry(m).or_insert_with(Q::zero);
            *e = e.add(&ca.mul(cb));
        }
    }
    r.retain(|_, c| !c.is_zero());
    r
}

/// `k p`.
pub fn scale(p: &Poly, k: &Q) -> Poly {
    add(&Poly::new(), p, k)
}

/// The text of a monomial (`g*(gp)^(2)`), empty for 1.
pub fn mono_text(m: &Mono) -> String {
    m.iter()
        .map(|(k, v)| {
            if *v == 1 {
                k.clone()
            } else {
                format!("({k})^({v})")
            }
        })
        .collect::<Vec<_>>()
        .join("*")
}

/// The text of a polynomial in the model file's notation (monomials sorted by text).
pub fn text(p: &Poly) -> String {
    if p.is_empty() {
        return "0".into();
    }
    let mut ms: Vec<(&Mono, &Q)> = p.iter().collect();
    ms.sort_by_key(|(m, _)| mono_text(m));
    let ts: Vec<String> = ms
        .iter()
        .map(|(m, c)| {
            let cs = q_text(c);
            let mt = mono_text(m);
            if mt.is_empty() {
                cs
            } else {
                format!("{cs}*{mt}")
            }
        })
        .collect();
    if ts.len() == 1 {
        ts[0].clone()
    } else {
        format!("({})", ts.join("+"))
    }
}

/// The polynomial divided by its coefficient on the first monomial (by text),
/// as text, and that coefficient: two polynomials are proportional exactly when
/// their keys agree.
pub fn normal(p: &Poly) -> (String, Q) {
    let (m0, _) = p
        .iter()
        .min_by_key(|(m, _)| mono_text(m))
        .expect("non-zero polynomial");
    let c0 = p[m0].clone();
    (text(&scale(p, &c0.inv())), c0)
}

#[derive(Clone, Debug, PartialEq)]
enum Tok {
    // integer literals of any size (exact): the numerators and denominators of a rule are not bounded by i64
    Num(Integer),
    Imag(Integer),
    Name(String),
    Op(char),
}

fn tokens(s: &str) -> Result<Vec<Tok>, String> {
    let cs: Vec<char> = s.chars().collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < cs.len() {
        let c = cs[i];
        if c.is_whitespace() {
            i += 1;
        } else if c.is_ascii_digit() {
            let mut j = i;
            while j < cs.len() && cs[j].is_ascii_digit() {
                j += 1;
            }
            let n: Integer = cs[i..j]
                .iter()
                .collect::<String>()
                .parse::<Integer>()
                .map_err(|e| format!("{e:?}"))?;
            if j < cs.len() && cs[j] == '\u{1d456}' {
                out.push(Tok::Imag(n));
                j += 1;
            } else {
                out.push(Tok::Num(n));
            }
            i = j;
        } else if c == '\u{1d456}' {
            out.push(Tok::Imag(Integer::from(1)));
            i += 1;
        } else if c.is_ascii_alphabetic() || c == '_' {
            let mut j = i;
            while j < cs.len() && (cs[j].is_ascii_alphanumeric() || cs[j] == '_') {
                j += 1;
            }
            out.push(Tok::Name(cs[i..j].iter().collect()));
            i = j;
        } else if "+-*/^()".contains(c) {
            out.push(Tok::Op(c));
            i += 1;
        } else {
            return Err(format!("unexpected character {c:?} in {s:?}"));
        }
    }
    Ok(out)
}

struct Parser {
    t: Vec<Tok>,
    pos: usize,
}

impl Parser {
    fn peek(&self) -> Option<&Tok> {
        self.t.get(self.pos)
    }
    fn op(&self, c: char) -> bool {
        self.peek() == Some(&Tok::Op(c))
    }
    fn expr(&mut self) -> Result<Poly, String> {
        let mut r = self.term()?;
        while self.op('+') || self.op('-') {
            let neg = self.op('-');
            self.pos += 1;
            let t = self.term()?;
            r = add(&r, &t, &Q::int(if neg { -1 } else { 1 }));
        }
        Ok(r)
    }
    fn term(&mut self) -> Result<Poly, String> {
        let mut r = self.unary()?;
        while self.op('*') || self.op('/') {
            let div = self.op('/');
            self.pos += 1;
            let u = self.unary()?;
            if div {
                if u.len() != 1 {
                    return Err("division by a sum".into());
                }
                let (m, c) = u.iter().next().unwrap();
                let inv: Mono = m.iter().map(|(k, v)| (k.clone(), -v)).collect();
                r = mul(&r, &Poly::from([(inv, c.inv())]));
            } else {
                r = mul(&r, &u);
            }
        }
        Ok(r)
    }
    fn unary(&mut self) -> Result<Poly, String> {
        if self.op('-') {
            self.pos += 1;
            return Ok(scale(&self.unary()?, &Q::int(-1)));
        }
        if self.op('+') {
            self.pos += 1;
            return self.unary();
        }
        self.power()
    }
    fn power(&mut self) -> Result<Poly, String> {
        let b = self.atom()?;
        if !self.op('^') {
            return Ok(b);
        }
        self.pos += 1;
        let e = self.unary()?;
        let n = match e.len() {
            0 => 0,
            1 => {
                let (m, c) = e.iter().next().unwrap();
                if !m.is_empty() || !c.is_real() || !c.re.is_integer() {
                    return Err("non-integer power".into());
                }
                c.re.numerator().to_i64().ok_or("power too large")?
            }
            _ => return Err("power by a sum".into()),
        };
        if b.len() == 1 {
            let (m, c) = b.iter().next().unwrap();
            let mut cc = Q::one();
            for _ in 0..n.abs() {
                cc = cc.mul(c);
            }
            if n < 0 {
                cc = cc.inv();
            }
            let m2: Mono = m
                .iter()
                .map(|(k, v)| (k.clone(), v * n))
                .filter(|(_, v)| *v != 0)
                .collect();
            return Ok(Poly::from([(m2, cc)]));
        }
        if n < 0 {
            return Err("negative power of a sum".into());
        }
        let mut r = constant(Q::one());
        for _ in 0..n {
            r = mul(&r, &b);
        }
        Ok(r)
    }
    fn atom(&mut self) -> Result<Poly, String> {
        let t = self.peek().cloned().ok_or("unexpected end")?;
        self.pos += 1;
        match t {
            Tok::Op('(') => {
                let r = self.expr()?;
                if !self.op(')') {
                    return Err("missing )".into());
                }
                self.pos += 1;
                Ok(r)
            }
            Tok::Num(n) => Ok(constant(Q::real(Rational::from(n)))),
            Tok::Imag(n) => Ok(constant(Q {
                re: Rational::zero(),
                im: Rational::from(n),
            })),
            Tok::Name(s) => Ok(Poly::from([(vec![(s, 1)], Q::one())])),
            other => Err(format!("unexpected {other:?}")),
        }
    }
}

/// Parses a coupling expression of the model file.
pub fn parse(s: &str) -> Result<Poly, String> {
    let mut p = Parser {
        t: tokens(s)?,
        pos: 0,
    };
    let r = p.expr()?;
    if p.pos != p.t.len() {
        return Err(format!("trailing input in {s:?}"));
    }
    Ok(r)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The minimal form of a rule can print exact rationals beyond `i64`; the reader takes them back exactly
    /// (numerator and denominator here are both beyond it, and made up).
    #[test]
    fn integer_literals_beyond_i64_are_read_exactly() {
        let text = "(123456789012345678901/98765432109876543211000)*1\u{1d456}*a*(eps)^(-1)";
        let p = parse(text).expect("parsed");
        assert_eq!(p.len(), 1);
        let (m, c) = p.iter().next().expect("one term");
        assert_eq!(m, &vec![("a".to_owned(), 1), ("eps".to_owned(), -1)]);
        assert_eq!(
            q_text(c),
            "(123456789012345678901/98765432109876543211000)*1\u{1d456}"
        );
        // a number that fits i64 is read as before
        let small = parse("(-7/1250)*g_s^2").expect("parsed");
        assert_eq!(
            q_text(small.values().next().expect("one term")),
            "(-7/1250)"
        );
    }
}
