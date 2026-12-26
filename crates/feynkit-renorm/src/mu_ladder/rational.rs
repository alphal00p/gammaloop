//! A small exact rational over `i128` (sums of graph weights `+-1/|Aut|`); overflow is an error, never a wrap.

use std::fmt;

/// `n / d` in lowest terms, `d > 0`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Q {
    n: i128,
    d: i128,
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

impl Q {
    pub const ZERO: Q = Q { n: 0, d: 1 };

    /// `n / d`; refuses `d = 0`.
    pub fn new(n: i128, d: i128) -> Result<Self, String> {
        if d == 0 {
            return Err(format!("{n}/0"));
        }
        let g = gcd(n, d).max(1);
        let (mut n, mut d) = (n / g, d / g);
        if d < 0 {
            n = -n;
            d = -d;
        }
        Ok(Q { n, d })
    }

    pub fn int(n: i128) -> Self {
        Q { n, d: 1 }
    }

    pub fn is_zero(&self) -> bool {
        self.n == 0
    }

    /// `self + o`, exact; an overflow is an error.
    pub fn add(&self, o: &Q) -> Result<Q, String> {
        let g = gcd(self.d, o.d).max(1);
        let l = self
            .d
            .checked_div(g)
            .and_then(|x| x.checked_mul(o.d))
            .ok_or("overflow")?;
        let a = self.n.checked_mul(l / self.d).ok_or("overflow")?;
        let b = o.n.checked_mul(l / o.d).ok_or("overflow")?;
        Q::new(a.checked_add(b).ok_or("overflow")?, l)
    }

    /// `self * k`, exact.
    pub fn mul_int(&self, k: i128) -> Result<Q, String> {
        Q::new(self.n.checked_mul(k).ok_or("overflow")?, self.d)
    }
}

impl fmt::Display for Q {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.d == 1 {
            write!(f, "{}", self.n)
        } else {
            write!(f, "{}/{}", self.n, self.d)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Q;

    #[test]
    fn sums_are_exact() {
        let a = Q::new(1, 2).unwrap();
        let b = Q::new(-1, 6).unwrap();
        assert_eq!(a.add(&b).unwrap(), Q::new(1, 3).unwrap());
        assert_eq!(a.add(&Q::new(-1, 2).unwrap()).unwrap(), Q::ZERO);
        assert_eq!(Q::new(2, -4).unwrap().to_string(), "-1/2");
        assert!(Q::new(1, 0).is_err());
    }
}
