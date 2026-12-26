//! Gaussian rationals `re + i im` (exact) for the minimiser.

use symbolica::domains::rational::Rational;

/// A Gaussian rational.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Q {
    /// Real part.
    pub re: Rational,
    /// Imaginary part.
    pub im: Rational,
}

impl Q {
    /// Zero.
    pub fn zero() -> Q {
        Q {
            re: Rational::zero(),
            im: Rational::zero(),
        }
    }
    /// One.
    pub fn one() -> Q {
        Q::int(1)
    }
    /// An integer.
    pub fn int(n: i64) -> Q {
        Q {
            re: Rational::new(n, 1),
            im: Rational::zero(),
        }
    }
    /// `a / b`.
    pub fn frac(a: i64, b: i64) -> Q {
        Q {
            re: Rational::new(a, b),
            im: Rational::zero(),
        }
    }
    /// A rational.
    pub fn real(r: Rational) -> Q {
        Q {
            re: r,
            im: Rational::zero(),
        }
    }
    /// `n i`.
    pub fn imag(n: i64) -> Q {
        Q {
            re: Rational::zero(),
            im: Rational::new(n, 1),
        }
    }
    /// Whether zero.
    pub fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }
    /// Whether real.
    pub fn is_real(&self) -> bool {
        self.im.is_zero()
    }
    /// Sum.
    pub fn add(&self, o: &Q) -> Q {
        Q {
            re: &self.re + &o.re,
            im: &self.im + &o.im,
        }
    }
    /// Difference.
    pub fn sub(&self, o: &Q) -> Q {
        Q {
            re: &self.re - &o.re,
            im: &self.im - &o.im,
        }
    }
    /// Product.
    pub fn mul(&self, o: &Q) -> Q {
        Q {
            re: &(&self.re * &o.re) - &(&self.im * &o.im),
            im: &(&self.re * &o.im) + &(&self.im * &o.re),
        }
    }
    /// Negative.
    pub fn neg(&self) -> Q {
        Q {
            re: -self.re.clone(),
            im: -self.im.clone(),
        }
    }
    /// Inverse (panics on zero: callers never invert zero).
    pub fn inv(&self) -> Q {
        let n = &(&self.re * &self.re) + &(&self.im * &self.im);
        assert!(!n.is_zero(), "inverse of zero");
        Q {
            re: &self.re / &n,
            im: -(&self.im / &n),
        }
    }
    /// Quotient.
    pub fn div(&self, o: &Q) -> Q {
        self.mul(&o.inv())
    }
}

/// A rational as text: `n` or `n/d`.
pub fn rat_text(r: &Rational) -> String {
    if r.is_integer() {
        format!("{}", r.numerator())
    } else {
        format!("{}/{}", r.numerator(), r.denominator())
    }
}

/// The coefficient text used in couplings and structures: `(a)`, `(b)*1𝑖`, `(a+(b)*1𝑖)`.
pub fn q_text(c: &Q) -> String {
    if c.im.is_zero() {
        format!("({})", rat_text(&c.re))
    } else if c.re.is_zero() {
        format!("({})*1\u{1d456}", rat_text(&c.im))
    } else {
        format!("({}+({})*1\u{1d456})", rat_text(&c.re), rat_text(&c.im))
    }
}
