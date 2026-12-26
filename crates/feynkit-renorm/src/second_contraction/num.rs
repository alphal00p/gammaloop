//! Exact numbers of the second contraction: the field `Q(i)(sqrt 3)`.
//!
//! An element is `(n0 + n1 i + n2 s + n3 i s) / d` with `s = sqrt 3`, `d > 0` and the five integers coprime. The
//! square root of 3 enters through the eighth Gell-Mann matrix (`lambda_8 / 2 = diag(1, 1, -2) / (2 sqrt 3)`); SU(2)
//! and every Lorentz coordinate stay in `Q(i)`. Every operation is checked: an overflow of `i128` is a refusal by
//! name, never a wrapped number.

use super::{Result, SecondError};

/// The numerator of an element: `n0 + n1 i + n2 s + n3 i s` (a Gaussian integer pair `P + Q s`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub struct Zs(pub [i128; 4]);

fn overflow(what: &str) -> SecondError {
    SecondError::Overflow(format!(
        "an exact number left i128 in {what} (refused, never wrapped)"
    ))
}

fn ck_mul(a: i128, b: i128) -> Result<i128> {
    a.checked_mul(b).ok_or_else(|| overflow("a product"))
}

fn ck_add(a: i128, b: i128) -> Result<i128> {
    a.checked_add(b).ok_or_else(|| overflow("a sum"))
}

fn ck_sub(a: i128, b: i128) -> Result<i128> {
    a.checked_sub(b).ok_or_else(|| overflow("a difference"))
}

/// Gaussian integer product `(x0 + x1 i)(y0 + y1 i)`.
fn gmul(x0: i128, x1: i128, y0: i128, y1: i128) -> Result<(i128, i128)> {
    Ok((
        ck_sub(ck_mul(x0, y0)?, ck_mul(x1, y1)?)?,
        ck_add(ck_mul(x0, y1)?, ck_mul(x1, y0)?)?,
    ))
}

pub(crate) fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.unsigned_abs(), b.unsigned_abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a as i128
}

impl Zs {
    pub const ZERO: Zs = Zs([0; 4]);

    pub fn int(n: i128) -> Zs {
        Zs([n, 0, 0, 0])
    }

    pub fn is_zero(&self) -> bool {
        self.0 == [0; 4]
    }

    pub fn add(&self, o: &Zs) -> Result<Zs> {
        Ok(Zs([
            ck_add(self.0[0], o.0[0])?,
            ck_add(self.0[1], o.0[1])?,
            ck_add(self.0[2], o.0[2])?,
            ck_add(self.0[3], o.0[3])?,
        ]))
    }

    pub fn neg(&self) -> Result<Zs> {
        let mut out = [0; 4];
        for (o, x) in out.iter_mut().zip(self.0) {
            *o = x.checked_neg().ok_or_else(|| overflow("a negation"))?;
        }
        Ok(Zs(out))
    }

    /// `(P + Q s)(R + T s) = (P R + 3 Q T) + (P T + Q R) s`.
    pub fn mul(&self, o: &Zs) -> Result<Zs> {
        let [a0, a1, a2, a3] = self.0;
        let [b0, b1, b2, b3] = o.0;
        let pr = gmul(a0, a1, b0, b1)?;
        let qt = gmul(a2, a3, b2, b3)?;
        let pt = gmul(a0, a1, b2, b3)?;
        let qr = gmul(a2, a3, b0, b1)?;
        Ok(Zs([
            ck_add(pr.0, ck_mul(3, qt.0)?)?,
            ck_add(pr.1, ck_mul(3, qt.1)?)?,
            ck_add(pt.0, qr.0)?,
            ck_add(pt.1, qr.1)?,
        ]))
    }

    pub fn scale(&self, k: i128) -> Result<Zs> {
        let mut out = [0; 4];
        for (o, x) in out.iter_mut().zip(self.0) {
            *o = ck_mul(x, k)?;
        }
        Ok(Zs(out))
    }

    fn content(&self) -> i128 {
        self.0.iter().fold(0, |g, x| gcd(g, *x))
    }
}

/// An element of `Q(i)(sqrt 3)`, normalised (`d > 0`, coprime).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct K {
    pub n: Zs,
    pub d: i128,
}

impl Default for K {
    fn default() -> Self {
        K::ZERO
    }
}

impl K {
    pub const ZERO: K = K {
        n: Zs([0; 4]),
        d: 1,
    };
    pub const ONE: K = K {
        n: Zs([1, 0, 0, 0]),
        d: 1,
    };

    /// `n / d`, normalised.
    pub fn new(n: Zs, d: i128) -> Result<K> {
        if d == 0 {
            return Err(SecondError::Input(
                "an exact number with denominator 0".into(),
            ));
        }
        let g = gcd(n.content(), d);
        let s = if d < 0 { -1 } else { 1 };
        let mut out = [0; 4];
        for (o, x) in out.iter_mut().zip(n.0) {
            *o = ck_mul(x / g, s)?;
        }
        Ok(K {
            n: Zs(out),
            d: ck_mul(d / g, s)?,
        })
    }

    pub fn int(n: i128) -> K {
        K {
            n: Zs::int(n),
            d: 1,
        }
    }

    /// `p / q`.
    pub fn frac(p: i128, q: i128) -> Result<K> {
        K::new(Zs::int(p), q)
    }

    /// `re + i im` from rationals `(re_n / re_d) + i (im_n / im_d)`.
    pub fn gauss(re_n: i128, re_d: i128, im_n: i128, im_d: i128) -> Result<K> {
        let a = K::frac(re_n, re_d)?;
        let b = K::frac(im_n, im_d)?;
        a.add(&b.mul(&K::i())?)
    }

    pub fn i() -> K {
        K {
            n: Zs([0, 1, 0, 0]),
            d: 1,
        }
    }

    pub fn sqrt3() -> K {
        K {
            n: Zs([0, 0, 1, 0]),
            d: 1,
        }
    }

    pub fn is_zero(&self) -> bool {
        self.n.is_zero()
    }

    pub fn add(&self, o: &K) -> Result<K> {
        if self.d == o.d {
            return K::new(self.n.add(&o.n)?, self.d);
        }
        let g = gcd(self.d, o.d);
        let (fa, fb) = (o.d / g, self.d / g);
        K::new(self.n.scale(fa)?.add(&o.n.scale(fb)?)?, ck_mul(self.d, fa)?)
    }

    pub fn neg(&self) -> Result<K> {
        Ok(K {
            n: self.n.neg()?,
            d: self.d,
        })
    }

    pub fn sub(&self, o: &K) -> Result<K> {
        self.add(&o.neg()?)
    }

    pub fn mul(&self, o: &K) -> Result<K> {
        if self.is_zero() || o.is_zero() {
            return Ok(K::ZERO);
        }
        // cross-cancel the denominators first to keep the numbers small
        let g1 = gcd(self.n.content(), o.d);
        let g2 = gcd(o.n.content(), self.d);
        let a = Zs(self.n.0.map(|x| x / g1));
        let b = Zs(o.n.0.map(|x| x / g2));
        K::new(a.mul(&b)?, ck_mul(self.d / g2, o.d / g1)?)
    }

    /// The complex conjugate (`i -> -i`, `sqrt 3` real).
    pub fn conj(&self) -> K {
        let [a, b, c, d] = self.n.0;
        K {
            n: Zs([a, -b, c, -d]),
            d: self.d,
        }
    }

    /// The inverse: `(P + Q s)^-1 = (P - Q s) / N`, `N = P^2 - 3 Q^2` a Gaussian integer, `1/N = conj(N) / |N|^2`.
    pub fn inv(&self) -> Result<K> {
        if self.is_zero() {
            return Err(SecondError::Input("the inverse of 0".into()));
        }
        let [p0, p1, q0, q1] = self.n.0;
        let pp = gmul(p0, p1, p0, p1)?;
        let qq = gmul(q0, q1, q0, q1)?;
        let nn = (
            ck_sub(pp.0, ck_mul(3, qq.0)?)?,
            ck_sub(pp.1, ck_mul(3, qq.1)?)?,
        );
        let abs2 = ck_add(ck_mul(nn.0, nn.0)?, ck_mul(nn.1, nn.1)?)?;
        if abs2 == 0 {
            return Err(SecondError::Input(
                "an element of Q(i)(sqrt3) with zero norm (not a field element?)".into(),
            ));
        }
        // (P - Q s) * conj(N) * d / |N|^2
        let conj_n = Zs([nn.0, -nn.1, 0, 0]);
        let num = Zs([p0, p1, -q0, -q1]).mul(&conj_n)?.scale(self.d)?;
        K::new(num, abs2)
    }

    pub fn div(&self, o: &K) -> Result<K> {
        self.mul(&o.inv()?)
    }

    /// Whether the number lies in `Q(i)` (no `sqrt 3` part).
    pub fn in_qi(&self) -> bool {
        self.n.0[2] == 0 && self.n.0[3] == 0
    }

    /// A readable text, also the form the outputs write: `a/b`, `(a+b*i)/d`, `(a+b*i+c*s+e*i*s)/d` with `s = sqrt3`.
    pub fn text(&self) -> String {
        let [a, b, c, e] = self.n.0;
        let mut parts = Vec::new();
        for (x, unit) in [(a, ""), (b, "*i"), (c, "*s"), (e, "*i*s")] {
            if x != 0 {
                parts.push(format!("{x}{unit}"));
            }
        }
        let num = if parts.is_empty() {
            "0".to_owned()
        } else {
            parts.join("+").replace("+-", "-")
        };
        match (self.d, parts.len()) {
            (1, _) => num,
            (_, 0) => "0".to_owned(),
            (d, 1) => format!("{num}/{d}"),
            (d, _) => format!("({num})/{d}"),
        }
    }

    /// Reads [`K::text`]'s form (and plain `a/b`, `a/b*i`, sums of such terms with `i` and `s`).
    pub fn parse(text: &str) -> Result<K> {
        let bad = || SecondError::Input(format!("cannot read the exact number {text:?}"));
        let t: String = text.chars().filter(|c| !c.is_whitespace()).collect();
        if t.is_empty() {
            return Err(bad());
        }
        // optional "(...)/d"
        let (body, den) = if let Some(rest) = t.strip_prefix('(') {
            let close = rest.rfind(')').ok_or_else(bad)?;
            let inner = &rest[..close];
            let tail = &rest[close + 1..];
            let d = match tail.strip_prefix('/') {
                Some(d) => d.parse::<i128>().map_err(|_| bad())?,
                None if tail.is_empty() => 1,
                None => return Err(bad()),
            };
            (inner.to_owned(), d)
        } else {
            (t.clone(), 1)
        };
        let mut total = K::ZERO;
        let mut term = String::new();
        let mut terms = Vec::new();
        for (k, ch) in body.chars().enumerate() {
            if (ch == '+' || ch == '-') && k > 0 {
                terms.push(std::mem::take(&mut term));
            }
            term.push(ch);
        }
        terms.push(term);
        for term in terms {
            let term = term.strip_prefix('+').unwrap_or(&term);
            if term.is_empty() {
                return Err(bad());
            }
            let mut factors = term.split('*');
            let first = factors.next().ok_or_else(bad)?;
            let mut v = match first {
                "i" => K::i(),
                "-i" => K::i().neg()?,
                "s" => K::sqrt3(),
                "-s" => K::sqrt3().neg()?,
                num => {
                    let (p, q) = match num.split_once('/') {
                        Some((p, q)) => (
                            p.parse::<i128>().map_err(|_| bad())?,
                            q.parse::<i128>().map_err(|_| bad())?,
                        ),
                        None => (num.parse::<i128>().map_err(|_| bad())?, 1),
                    };
                    K::frac(p, q)?
                }
            };
            for f in factors {
                let (unit, q) = match f.split_once('/') {
                    Some((u, q)) => (u, q.parse::<i128>().map_err(|_| bad())?),
                    None => (f, 1),
                };
                let u = match unit {
                    "i" => K::i(),
                    "s" => K::sqrt3(),
                    _ => return Err(bad()),
                };
                v = v.mul(&u)?.mul(&K::frac(1, q)?)?;
            }
            total = total.add(&v)?;
        }
        total.mul(&K::frac(1, den)?)
    }
}

impl std::fmt::Display for K {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.text())
    }
}

/// A dense square matrix over [`K`], row by row.
pub type Mat = Vec<Vec<K>>;

pub fn mat_mul(x: &Mat, y: &Mat) -> Result<Mat> {
    let n = x.len();
    let mut out = vec![vec![K::ZERO; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut acc = K::ZERO;
            for k in 0..n {
                if x[i][k].is_zero() || y[k][j].is_zero() {
                    continue;
                }
                acc = acc.add(&x[i][k].mul(&y[k][j])?)?;
            }
            out[i][j] = acc;
        }
    }
    Ok(out)
}

pub fn mat_trace(x: &Mat) -> Result<K> {
    let mut acc = K::ZERO;
    for (i, row) in x.iter().enumerate() {
        acc = acc.add(&row[i])?;
    }
    Ok(acc)
}

/// Solves `g M = v` for the row vector `g` (`M` square, invertible), by Gaussian elimination on the transpose.
pub fn solve_left(m: &Mat, v: &[K]) -> Result<Vec<K>> {
    let n = m.len();
    // M^T g^T = v^T
    let mut a: Vec<Vec<K>> = (0..n)
        .map(|i| {
            let mut row: Vec<K> = (0..n).map(|j| m[j][i]).collect();
            row.push(v[i]);
            row
        })
        .collect();
    for col in 0..n {
        let piv = (col..n)
            .find(|r| !a[*r][col].is_zero())
            .ok_or_else(|| SecondError::Input("a singular pivot matrix".into()))?;
        a.swap(col, piv);
        let inv = a[col][col].inv()?;
        for x in a[col].iter_mut() {
            *x = x.mul(&inv)?;
        }
        for r in 0..n {
            if r != col && !a[r][col].is_zero() {
                let f = a[r][col];
                for c in col..=n {
                    let t = a[col][c].mul(&f)?;
                    a[r][c] = a[r][c].sub(&t)?;
                }
            }
        }
    }
    Ok(a.into_iter().map(|row| row[n]).collect())
}

/// The indices of a maximal set of linearly independent COLUMNS of the `rows x cols` matrix `m` (row echelon, in
/// column order), and its rank.
pub fn independent_columns(m: &[Vec<K>]) -> Result<Vec<usize>> {
    let rows = m.len();
    if rows == 0 {
        return Ok(Vec::new());
    }
    let cols = m[0].len();
    let mut a: Vec<Vec<K>> = m.to_vec();
    let mut pivots = Vec::new();
    let mut r = 0;
    for c in 0..cols {
        if r == rows {
            break;
        }
        let Some(p) = (r..rows).find(|i| !a[*i][c].is_zero()) else {
            continue;
        };
        a.swap(r, p);
        let inv = a[r][c].inv()?;
        for x in a[r].iter_mut() {
            *x = x.mul(&inv)?;
        }
        for i in 0..rows {
            if i != r && !a[i][c].is_zero() {
                let f = a[i][c];
                for k in c..cols {
                    let t = a[r][k].mul(&f)?;
                    a[i][k] = a[i][k].sub(&t)?;
                }
            }
        }
        pivots.push(c);
        r += 1;
    }
    Ok(pivots)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn field_operations_are_exact() {
        let s = K::sqrt3();
        assert_eq!(s.mul(&s).unwrap(), K::int(3));
        let i = K::i();
        assert_eq!(i.mul(&i).unwrap(), K::int(-1));
        let x = K::gauss(1, 2, 3, 4)
            .unwrap()
            .add(&s.mul(&K::frac(5, 7).unwrap()).unwrap())
            .unwrap();
        let y = x.inv().unwrap();
        assert_eq!(x.mul(&y).unwrap(), K::ONE);
        assert_eq!(K::parse(&x.text()).unwrap(), x);
        assert_eq!(K::parse("-1/2*i").unwrap(), K::gauss(0, 1, -1, 2).unwrap());
        assert_eq!(K::parse("3/2").unwrap(), K::frac(3, 2).unwrap());
    }

    #[test]
    fn overflow_is_refused() {
        let big = K::int(i128::MAX / 2);
        assert!(big.mul(&big).is_err());
    }
}
