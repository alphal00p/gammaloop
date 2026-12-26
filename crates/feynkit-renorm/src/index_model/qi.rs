//! Exact numbers of `Q(i)`: `re + im i` with rational `re`, `im`.
//!
//! The coefficients of the network grammar, the conjugation factors of
//! tensors and the entries of value tables are of this type. Its text form is
//! the grammar's (the token `i` for the imaginary unit, decimal integers,
//! `p/q`), printed canonically by [`Qi::to_text`] and read back by
//! [`Qi::parse`] (print -> parse is the identity).

use std::cmp::Ordering;
use std::fmt;

use symbolica::domains::rational::Rational;

/// An exact element `re + im i` of `Q(i)`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::index_model::Qi;
///
/// let a = Qi::parse("(1+i)/2").unwrap();
/// assert_eq!(a.to_text(), "(1/2+1/2*i)");
/// assert_eq!(Qi::parse(&a.to_text()).unwrap(), a);
/// assert_eq!(a.mul(&a.conj()), Qi::parse("1/2").unwrap());
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Qi {
    /// The real part.
    pub re: Rational,
    /// The imaginary part.
    pub im: Rational,
}

impl PartialOrd for Qi {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Qi {
    fn cmp(&self, other: &Self) -> Ordering {
        (&self.re, &self.im).cmp(&(&other.re, &other.im))
    }
}

impl Default for Qi {
    fn default() -> Self {
        Self::zero()
    }
}

impl Qi {
    /// `0`.
    pub fn zero() -> Self {
        Self {
            re: Rational::zero(),
            im: Rational::zero(),
        }
    }

    /// `1`.
    pub fn one() -> Self {
        Self::int(1)
    }

    /// The imaginary unit.
    pub fn i() -> Self {
        Self {
            re: Rational::zero(),
            im: Rational::from(1),
        }
    }

    /// An integer.
    pub fn int(n: i64) -> Self {
        Self {
            re: Rational::from(n),
            im: Rational::zero(),
        }
    }

    /// A real rational.
    pub fn real(q: Rational) -> Self {
        Self {
            re: q,
            im: Rational::zero(),
        }
    }

    /// `re + im i`.
    pub fn new(re: Rational, im: Rational) -> Self {
        Self { re, im }
    }

    /// Whether the number is zero.
    pub fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }

    /// Whether the number is one.
    pub fn is_one(&self) -> bool {
        self.re.is_one() && self.im.is_zero()
    }

    /// Whether the number is real.
    pub fn is_real(&self) -> bool {
        self.im.is_zero()
    }

    /// The sum.
    pub fn add(&self, other: &Self) -> Self {
        Self {
            re: &self.re + &other.re,
            im: &self.im + &other.im,
        }
    }

    /// The difference.
    pub fn sub(&self, other: &Self) -> Self {
        Self {
            re: &self.re - &other.re,
            im: &self.im - &other.im,
        }
    }

    /// The product.
    pub fn mul(&self, other: &Self) -> Self {
        Self {
            re: &(&self.re * &other.re) - &(&self.im * &other.im),
            im: &(&self.re * &other.im) + &(&self.im * &other.re),
        }
    }

    /// The negative.
    pub fn neg(&self) -> Self {
        Self {
            re: -self.re.clone(),
            im: -self.im.clone(),
        }
    }

    /// The complex conjugate.
    pub fn conj(&self) -> Self {
        Self {
            re: self.re.clone(),
            im: -self.im.clone(),
        }
    }

    /// `|z|^2`.
    pub fn norm2(&self) -> Rational {
        &(&self.re * &self.re) + &(&self.im * &self.im)
    }

    /// The inverse; `None` for zero.
    pub fn inv(&self) -> Option<Self> {
        if self.is_zero() {
            return None;
        }
        let n = self.norm2();
        Some(Self {
            re: &self.re / &n,
            im: &(-self.im.clone()) / &n,
        })
    }

    /// The quotient; `None` for a zero divisor.
    pub fn div(&self, other: &Self) -> Option<Self> {
        other.inv().map(|inv| self.mul(&inv))
    }

    /// A non-negative integer power.
    pub fn pow(&self, e: u32) -> Self {
        let mut r = Self::one();
        for _ in 0..e {
            r = r.mul(self);
        }
        r
    }

    /// The canonical text: `3`, `-1/2`, `i`, `-i`, `2*i`, `-1/2*i`,
    /// `(1/2+3*i)`, `(1/2-3*i)`.
    pub fn to_text(&self) -> String {
        fn im_text(im: &Rational) -> String {
            if im.is_one() {
                "i".into()
            } else if (-im.clone()).is_one() {
                "-i".into()
            } else {
                format!("{im}*i")
            }
        }
        if self.im.is_zero() {
            return format!("{}", self.re);
        }
        if self.re.is_zero() {
            return im_text(&self.im);
        }
        let im = if self.im.is_negative() {
            im_text(&self.im)
        } else {
            format!("+{}", im_text(&self.im))
        };
        format!("({}{im})", self.re)
    }

    /// Reads a constant of the network grammar (numbers, `i`, `+ - * / ^`,
    /// parentheses); refuses anything else by name.
    pub fn parse(text: &str) -> Result<Self, super::Refusal> {
        super::grammar::parse_constant(text)
    }
}

impl fmt::Display for Qi {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_text())
    }
}
