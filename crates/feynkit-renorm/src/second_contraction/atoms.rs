//! The coupling values of a vertex decomposition as exact coordinates.
//!
//! The value pieces of a rule relabelled by `rigid_su2::rule_on_positions` are texts `(sign)*(mult)*(coupling value)`
//! (the value with its Laurent block and its formal order factors `ord_X^k`, `mult` possibly holding `dim`). A set of
//! pieces is given a basis over `Q(i)`: every piece is evaluated at fixed random rational points (each symbol gets a
//! value from its own name and the point's number), a maximal independent subset is the basis (independence at the
//! points PROVES independence as functions), and every other piece's coordinates on it are solved at the points and
//! then VERIFIED exactly by Symbolica (the difference expands to zero). A relation that does not verify is refused by
//! name. After that, everything downstream is exact linear algebra over the coordinates: a vertex tensor found that
//! way is free of parameters, `eps`, `dim` and the order factors by construction.

use std::collections::HashMap;

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use super::num::K;
use super::{Result, SecondError};

const NAMESPACE: &str = "feynkit_renorm_second";

/// The number of random points (the largest basis a decomposition may need is far below it; a rank reaching it is
/// refused).
pub const POINTS: usize = 40;

/// A Gaussian rational with big parts (the evaluation step only).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigC {
    pub re: Rational,
    pub im: Rational,
}

impl BigC {
    fn zero() -> BigC {
        BigC {
            re: Rational::zero(),
            im: Rational::zero(),
        }
    }
    fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }
    fn sub(&self, o: &BigC) -> BigC {
        BigC {
            re: &self.re - &o.re,
            im: &self.im - &o.im,
        }
    }
    fn mul(&self, o: &BigC) -> BigC {
        BigC {
            re: &(&self.re * &o.re) - &(&self.im * &o.im),
            im: &(&self.re * &o.im) + &(&self.im * &o.re),
        }
    }
    fn inv(&self) -> BigC {
        let n = &(&self.re * &self.re) + &(&self.im * &self.im);
        let ni = n.inv();
        BigC {
            re: &self.re * &ni,
            im: -(&self.im * &ni),
        }
    }
}

fn int_i128(x: &Integer) -> Option<i128> {
    x.to_string().parse::<i128>().ok()
}

fn rat_parts(r: &Rational) -> Option<(i128, i128)> {
    Some((int_i128(&r.numerator())?, int_i128(&r.denominator())?))
}

impl BigC {
    /// The exact value in [`K`] (refused when a part leaves `i128`).
    fn to_k(&self) -> Result<K> {
        let bad = || SecondError::Overflow(format!("a coordinate {self:?} leaves i128"));
        let (a, b) = rat_parts(&self.re).ok_or_else(bad)?;
        let (c, d) = rat_parts(&self.im).ok_or_else(bad)?;
        K::gauss(a, b, c, d)
    }

    fn text(&self) -> String {
        format!("({})+({})*{}", self.re, self.im, Atom::I_STR)
    }
}

/// The formal unit of `model_equivalence::coupling_text` as Symbolica's own imaginary unit (the token only: the one
/// [`crate::closed_list::native_unit`], the unit's reserved spelling).
pub fn native_unit(text: &str) -> String {
    crate::closed_list::native_unit(text)
}

fn parse(text: &str) -> Result<Atom> {
    let t = native_unit(text);
    Atom::parse(&t, NAMESPACE, Default::default())
        .map(|a| a.expand())
        .map_err(|e| SecondError::Model(format!("cannot read the value {t:.300}: {e}")))
}

/// The value a symbol takes at point `p`: a non-zero rational from a hash of its name and `p` (independent of the
/// order in which symbols are met, so every run evaluates the same way).
fn point_value(name: &str, p: usize) -> (i64, i64) {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in name.bytes().chain((p as u64).to_le_bytes()) {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h ^= h >> 29;
    let num = 2 + (h % 61) as i64;
    let den = 1 + ((h >> 8) % 7) as i64;
    let sign = if (h >> 20) & 1 == 1 { -1 } else { 1 };
    (sign * num, den)
}

fn number(view: AtomView) -> Option<BigC> {
    use symbolica::coefficient::CoefficientView;
    let AtomView::Num(n) = view else {
        return None;
    };
    match n.get_coeff_view() {
        CoefficientView::Natural(a, b, c, d) => Some(BigC {
            re: Rational::from((a, b)),
            im: Rational::from((c, d)),
        }),
        CoefficientView::Large(re, im) => Some(BigC {
            re: re.to_rat(),
            im: im.to_rat(),
        }),
        _ => None,
    }
}

struct Entry {
    atom: Atom,
    values: Vec<BigC>,
}

/// The pool of evaluated pieces (cached by text) and of verified relations.
#[derive(Default)]
pub struct AtomPool {
    entries: Vec<Entry>,
    by_text: HashMap<String, usize>,
    /// (dependent piece, basis pieces) -> coordinates, verified.
    relations: HashMap<(usize, Vec<usize>), Vec<K>>,
    pub verified_relations: usize,
}

/// A set of pieces on a verified basis: `basis` (pool indices) and per input piece its coordinates on it.
pub struct OnBasis {
    pub basis: Vec<usize>,
    pub coords: Vec<Vec<K>>,
}

impl AtomPool {
    /// The pool index of a piece (parsed and evaluated once).
    ///
    /// # Errors
    ///
    /// An unreadable piece, or one that is not a number at a point (a function, an unbound symbol).
    pub fn intern(&mut self, text: &str) -> Result<usize> {
        if let Some(&k) = self.by_text.get(text) {
            return Ok(k);
        }
        let atom = parse(text)?;
        let symbols: Vec<_> = atom.get_all_symbols(true).into_iter().collect();
        let mut values = Vec::with_capacity(POINTS);
        for p in 0..POINTS {
            let mut a = atom.clone();
            for s in &symbols {
                let (n, d) = point_value(s.get_name(), p);
                a = a.replace(Atom::var(*s)).with(Atom::num(n) / Atom::num(d));
            }
            let a = a.expand();
            let v = if a.is_zero() {
                Some(BigC::zero())
            } else {
                number(a.as_view())
            };
            values.push(v.ok_or_else(|| {
                SecondError::Model(format!(
                    "the value {text:.300} is not a number at a random point (a function or an unknown head?): {a}"
                ))
            })?);
        }
        let k = self.entries.len();
        self.entries.push(Entry { atom, values });
        self.by_text.insert(text.to_owned(), k);
        Ok(k)
    }

    /// A verified basis of the pieces `ids` (pool indices) and every piece's coordinates on it.
    ///
    /// # Errors
    ///
    /// A rank reaching the number of points, a relation that does not verify exactly, a coordinate leaving `i128`.
    pub fn on_basis(&mut self, ids: &[usize]) -> Result<OnBasis> {
        // the matrix points x distinct pieces; a column echelon picks the basis in input order
        let mut distinct: Vec<usize> = Vec::new();
        for &i in ids {
            if !distinct.contains(&i) {
                distinct.push(i);
            }
        }
        let mut basis: Vec<usize> = Vec::new();
        // reduced rows of the basis columns: we keep, for the chosen basis, the evaluation vectors
        for &c in &distinct {
            if self.entries[c].values.iter().all(BigC::is_zero) {
                continue;
            }
            let mut cand = basis.clone();
            cand.push(c);
            if self.rank(&cand) == cand.len() {
                basis = cand;
            }
        }
        if basis.len() + 2 > POINTS {
            return Err(SecondError::Check(format!(
                "{} independent value pieces: too many for {POINTS} points",
                basis.len()
            )));
        }
        let mut coords_of: HashMap<usize, Vec<K>> = HashMap::new();
        for &c in &distinct {
            let co = if let Some(p) = basis.iter().position(|b| *b == c) {
                let mut v = vec![K::ZERO; basis.len()];
                v[p] = K::ONE;
                v
            } else {
                self.relation(c, &basis)?
            };
            coords_of.insert(c, co);
        }
        Ok(OnBasis {
            coords: ids.iter().map(|i| coords_of[i].clone()).collect(),
            basis,
        })
    }

    fn rank(&self, cols: &[usize]) -> usize {
        let mut m: Vec<Vec<BigC>> = (0..POINTS)
            .map(|p| {
                cols.iter()
                    .map(|c| self.entries[*c].values[p].clone())
                    .collect()
            })
            .collect();
        let n = cols.len();
        let mut r = 0;
        for c in 0..n {
            let Some(p) = (r..POINTS).find(|i| !m[*i][c].is_zero()) else {
                continue;
            };
            m.swap(r, p);
            let inv = m[r][c].inv();
            for i in 0..POINTS {
                if i != r && !m[i][c].is_zero() {
                    let f = m[i][c].mul(&inv);
                    for k in c..n {
                        let t = m[r][k].mul(&f);
                        m[i][k] = m[i][k].sub(&t);
                    }
                }
            }
            r += 1;
        }
        r
    }

    /// The coordinates of piece `c` on `basis`, solved at the points and verified exactly.
    fn relation(&mut self, c: usize, basis: &[usize]) -> Result<Vec<K>> {
        if let Some(v) = self.relations.get(&(c, basis.to_vec())) {
            return Ok(v.clone());
        }
        let n = basis.len();
        let x: Vec<BigC> = if self.entries[c].values.iter().all(BigC::is_zero) {
            vec![BigC::zero(); n]
        } else {
            // least squares not needed: solve on n independent points, then check all points
            let mut aug: Vec<Vec<BigC>> = (0..POINTS)
                .map(|p| {
                    let mut row: Vec<BigC> = basis
                        .iter()
                        .map(|b| self.entries[*b].values[p].clone())
                        .collect();
                    row.push(self.entries[c].values[p].clone());
                    row
                })
                .collect();
            let mut r = 0;
            let mut piv = Vec::new();
            for col in 0..n {
                let Some(p) = (r..POINTS).find(|i| !aug[*i][col].is_zero()) else {
                    continue;
                };
                aug.swap(r, p);
                let inv = aug[r][col].inv();
                for k in col..=n {
                    aug[r][k] = aug[r][k].mul(&inv);
                }
                for i in 0..POINTS {
                    if i != r && !aug[i][col].is_zero() {
                        let f = aug[i][col].clone();
                        for k in col..=n {
                            let t = aug[r][k].mul(&f);
                            aug[i][k] = aug[i][k].sub(&t);
                        }
                    }
                }
                piv.push(col);
                r += 1;
            }
            if piv.len() != n || (r..POINTS).any(|i| !aug[i][n].is_zero()) {
                return Err(SecondError::Check(format!(
                    "the value {} is not a Q(i)-combination of the basis at the random points",
                    self.entries[c].atom
                )));
            }
            (0..n).map(|i| aug[i][n].clone()).collect()
        };
        // exact verification by Symbolica
        let mut diff = self.entries[c].atom.clone();
        for (b, xb) in basis.iter().zip(&x) {
            if xb.is_zero() {
                continue;
            }
            let coef = parse(&xb.text())?;
            diff -= coef * self.entries[*b].atom.clone();
        }
        if !diff.expand().is_zero() {
            return Err(SecondError::Check(format!(
                "a relation between coupling values found at the random points does not hold exactly: {} (refused)",
                diff.expand()
            )));
        }
        self.verified_relations += 1;
        let out: Vec<K> = x.iter().map(BigC::to_k).collect::<Result<_>>()?;
        self.relations.insert((c, basis.to_vec()), out.clone());
        Ok(out)
    }
}
