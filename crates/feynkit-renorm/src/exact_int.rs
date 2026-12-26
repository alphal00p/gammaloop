//! EXACT INTEGERS: the named refusal of a conversion that would change an exact value.
//!
//! An exponent, a coupling order, a Laurent index or a count read from an expression is an exact value. Where the
//! old code converted such a value with `as`, or replaced a value it could not read by a default (`unwrap_or(1)`,
//! `unwrap_or(0)`), the conversion now goes through this module: a value it represents exactly is returned
//! exactly, anything else is REFUSED by name ([`ExactIntError`], refusal name [`NOT_EXACT`]) with the site and the
//! operand. Fixed-width sums and products of such values are checked ([`add_i64`], [`mul_i64`], [`mul_usize`]): an
//! overflow is a refusal, never a wrap, in every build profile.
//!
//! A site refuses only what the default could have changed: a power of a base that contributes nothing to what the
//! site counts (a label-free base when labels are collected) keeps its old treatment.

//! The one reader of a record's key coordinate is not here: it is `crate::direct_admission::key_coordinate`.

use std::fmt::Display;

use symbolica::{atom::AtomView, coefficient::CoefficientView};
use thiserror::Error;

/// The refusal name of every conversion this module refuses.
pub const NOT_EXACT: &str = "NotExactInteger";

/// A conversion of an exact value that would truncate, wrap or default, refused by name.
///
/// ```
/// use feynkit_renorm::exact_int::{ExactIntError, NOT_EXACT};
///
/// let e = ExactIntError::new("writer::laurent", "an eps power that is not an integer", "eps^(1/2)");
/// let text = e.to_string();
/// assert!(text.contains(NOT_EXACT) && text.contains("writer::laurent") && text.contains("eps^(1/2)"));
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("REFUSED [NotExactInteger] at {site}: {reason}: {operand}")]
pub struct ExactIntError {
    /// The site that refused (`module::function`).
    pub site: &'static str,
    /// What is refused, in words.
    pub reason: String,
    /// The operand, as text.
    pub operand: String,
}

impl ExactIntError {
    /// A refusal at `site` of `operand` for `reason`.
    ///
    /// ```
    /// let e = feynkit_renorm::exact_int::ExactIntError::new("a::b", "why", 3);
    /// assert_eq!((e.site, e.reason.as_str(), e.operand.as_str()), ("a::b", "why", "3"));
    /// ```
    pub fn new(site: &'static str, reason: impl Into<String>, operand: impl Display) -> Self {
        ExactIntError {
            site,
            reason: reason.into(),
            operand: operand.to_string(),
        }
    }
}

/// The value of a number atom that is a real integer fitting an `i64`; `None` for anything else (a fraction, a
/// complex number, a float, a larger integer, a non-number).
///
/// ```
/// use feynkit_renorm::exact_int::integer_i64;
/// use symbolica::parse;
///
/// assert_eq!(integer_i64(parse!("-4").as_view()), Some(-4));
/// assert_eq!(integer_i64(parse!("1/2").as_view()), None);
/// assert_eq!(integer_i64(parse!("2+3*1𝑖").as_view()), None);
/// assert_eq!(integer_i64(parse!("100000000000000000000").as_view()), None);
/// assert_eq!(integer_i64(parse!("x").as_view()), None);
/// ```
pub fn integer_i64(view: AtomView) -> Option<i64> {
    let AtomView::Num(n) = view else {
        return None;
    };
    match n.get_coeff_view() {
        CoefficientView::Natural(a, 1, 0, _) => Some(a),
        CoefficientView::Large(re, im) => {
            let (re, im) = (re.to_rat(), im.to_rat());
            if im.is_zero() && re.is_integer() {
                re.numerator().to_i64()
            } else {
                None
            }
        }
        _ => None,
    }
}

/// The value of a number atom that is a positive integer fitting a `usize` (a multiplicity); `None` otherwise.
///
/// ```
/// use feynkit_renorm::exact_int::positive_usize;
/// use symbolica::parse;
///
/// assert_eq!(positive_usize(parse!("3").as_view()), Some(3));
/// assert_eq!(positive_usize(parse!("-1").as_view()), None);
/// assert_eq!(positive_usize(parse!("3/2").as_view()), None);
/// ```
pub fn positive_usize(view: AtomView) -> Option<usize> {
    // read at the destination's width (through i64, 2^63 was not read although it fits)
    let AtomView::Num(n) = view else {
        return None;
    };
    let n: usize = match n.get_coeff_view() {
        CoefficientView::Natural(a, 1, 0, _) => usize::try_from(a).ok()?,
        CoefficientView::Large(re, im) => {
            let (re, im) = (re.to_rat(), im.to_rat());
            if !im.is_zero() || !re.is_integer() {
                return None;
            }
            re.numerator().to_string().parse().ok()?
        }
        _ => return None,
    };
    (n >= 1).then_some(n)
}

/// The exponent `exp` of a power `power` as an exact `i64`, or the refusal at `site`.
///
/// # Errors
///
/// [`NOT_EXACT`] when `exp` is not a real integer number that fits an `i64`.
///
/// ```
/// use feynkit_renorm::exact_int::exponent_i64;
/// use symbolica::parse;
///
/// let p = parse!("x^-2");
/// assert_eq!(exponent_i64("t", parse!("-2").as_view(), p.as_view()), Ok(-2));
/// let q = parse!("x^(1/2)");
/// assert!(exponent_i64("t", parse!("1/2").as_view(), q.as_view()).is_err());
/// ```
pub fn exponent_i64(
    site: &'static str,
    exp: AtomView,
    power: AtomView,
) -> Result<i64, ExactIntError> {
    integer_i64(exp).ok_or_else(|| {
        ExactIntError::new(site, "an exponent that is not an integer of 64 bits", power)
    })
}

/// `a + b` in `i64`, or the refusal at `site` naming `what`.
///
/// # Errors
///
/// [`NOT_EXACT`] on overflow.
///
/// ```
/// use feynkit_renorm::exact_int::add_i64;
///
/// assert_eq!(add_i64("t", "an order", 2, -3), Ok(-1));
/// assert!(add_i64("t", "an order", i64::MAX, 1).is_err());
/// ```
pub fn add_i64(site: &'static str, what: &str, a: i64, b: i64) -> Result<i64, ExactIntError> {
    a.checked_add(b).ok_or_else(|| {
        ExactIntError::new(
            site,
            format!("{what} overflows 64 bits"),
            format!("{a} + {b}"),
        )
    })
}

/// `a * b` in `i64`, or the refusal at `site` naming `what`.
///
/// # Errors
///
/// [`NOT_EXACT`] on overflow.
///
/// ```
/// use feynkit_renorm::exact_int::mul_i64;
///
/// assert_eq!(mul_i64("t", "an order", -2, 3), Ok(-6));
/// assert!(mul_i64("t", "an order", i64::MAX, 2).is_err());
/// ```
pub fn mul_i64(site: &'static str, what: &str, a: i64, b: i64) -> Result<i64, ExactIntError> {
    a.checked_mul(b).ok_or_else(|| {
        ExactIntError::new(
            site,
            format!("{what} overflows 64 bits"),
            format!("{a} * {b}"),
        )
    })
}

/// `a * b` in `usize`, or the refusal at `site` naming `what`.
///
/// # Errors
///
/// [`NOT_EXACT`] on overflow.
///
/// ```
/// use feynkit_renorm::exact_int::mul_usize;
///
/// assert_eq!(mul_usize("t", "a multiplicity", 2, 3), Ok(6));
/// assert!(mul_usize("t", "a multiplicity", usize::MAX, 2).is_err());
/// ```
pub fn mul_usize(
    site: &'static str,
    what: &str,
    a: usize,
    b: usize,
) -> Result<usize, ExactIntError> {
    a.checked_mul(b).ok_or_else(|| {
        ExactIntError::new(
            site,
            format!("{what} overflows the word size"),
            format!("{a} * {b}"),
        )
    })
}

/// The result `r` of the checked fixed-width operation `a op b` (`r = a.checked_<op>(b)`), or the refusal at `site`
/// naming `what` when it overflowed (`r` is `None`). For the fixed-width types without a helper of their own.
///
/// # Errors
///
/// [`NOT_EXACT`] when `r` is `None`.
///
/// ```
/// use feynkit_renorm::exact_int::checked;
///
/// assert_eq!(checked("t", "a character sum", "*", 3i128, 4, 3i128.checked_mul(4)), Ok(12));
/// assert!(checked("t", "a character sum", "*", i128::MAX, 2, i128::MAX.checked_mul(2)).is_err());
/// ```
pub fn checked<T: Display + Copy>(
    site: &'static str,
    what: &str,
    op: &str,
    a: T,
    b: T,
    r: Option<T>,
) -> Result<T, ExactIntError> {
    r.ok_or_else(|| {
        ExactIntError::new(
            site,
            format!("{what} overflows {}", std::any::type_name::<T>()),
            format!("{a} {op} {b}"),
        )
    })
}

/// The Laurent exponent `-k` of the pole index `k` (the key of `eps^-k`), exactly in `i32`, or the refusal at
/// `site` (the old `-(k as i32)` turned an index above 2^31 into a positive exponent).
///
/// # Errors
///
/// [`NOT_EXACT`] when `-k` does not fit `i32`.
///
/// ```
/// use feynkit_renorm::exact_int::pole_exponent;
///
/// assert_eq!(pole_exponent("t", 2u32), Ok(-2));
/// assert_eq!(pole_exponent("t", 1u32 << 31), Ok(i32::MIN));
/// assert!(pole_exponent("t", (1u32 << 31) + 1).is_err());
/// ```
pub fn pole_exponent<S>(site: &'static str, k: S) -> Result<i32, ExactIntError>
where
    i64: TryFrom<S>,
    S: Display + Copy,
{
    let k: i64 = narrow(site, "a pole index", k)?;
    i32::try_from(-i128::from(k))
        .map_err(|_| ExactIntError::new(site, "a pole index whose exponent does not fit i32", k))
}

/// The number `k + 1` of the leg at the position `k`, exactly in `u32`, or the refusal at `site` (`u32::try_from(k +
/// 1).unwrap_or(u32::MAX)` saturated).
///
/// # Errors
///
/// [`NOT_EXACT`] when `k + 1` does not fit `u32`.
///
/// ```
/// use feynkit_renorm::exact_int::leg_number;
///
/// assert_eq!(leg_number("t", 0), Ok(1));
/// assert!(leg_number("t", usize::MAX).is_err());
/// ```
pub fn leg_number(site: &'static str, k: usize) -> Result<u32, ExactIntError> {
    let n = checked(site, "a leg number", "+", k, 1, k.checked_add(1))?;
    narrow(site, "a leg number", n)
}

/// `x` converted exactly to `T`, or the refusal at `site` naming `what`.
///
/// # Errors
///
/// [`NOT_EXACT`] when `T` cannot hold `x`.
///
/// ```
/// use feynkit_renorm::exact_int::narrow;
///
/// assert_eq!(narrow::<i32, i64>("t", "a Laurent index", -2), Ok(-2));
/// assert!(narrow::<i32, i64>("t", "a Laurent index", 1 << 40).is_err());
/// assert!(narrow::<u64, i128>("t", "a count", -1).is_err());
/// ```
pub fn narrow<T, S>(site: &'static str, what: &str, x: S) -> Result<T, ExactIntError>
where
    T: TryFrom<S>,
    S: Display + Copy,
{
    T::try_from(x).map_err(|_| {
        ExactIntError::new(
            site,
            format!("{what} does not fit {}", std::any::type_name::<T>()),
            x,
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use symbolica::atom::Atom;

    #[test]
    fn integers_are_read_exactly_and_nothing_else() {
        assert_eq!(integer_i64(Atom::num(-4).as_view()), Some(-4));
        assert_eq!(integer_i64(Atom::num(i64::MIN).as_view()), Some(i64::MIN));
        assert_eq!(integer_i64(Atom::num((1, 2)).as_view()), None);
        assert_eq!(
            integer_i64(symbolica::parse!("9223372036854775808").as_view()),
            None
        );
        assert_eq!(integer_i64(symbolica::parse!("2+3*1𝑖").as_view()), None);
        assert_eq!(
            integer_i64(Atom::var(symbolica::symbol!("exact_int_test::x")).as_view()),
            None
        );
        assert_eq!(positive_usize(Atom::num(0).as_view()), None);
        assert_eq!(positive_usize(Atom::num(7).as_view()), Some(7));
        // Read at the destination's width (2^63 fits a 64-bit usize, not an i64)
        assert_eq!(positive_usize(symbolica::parse!("9223372036854775808").as_view()), usize::try_from(1u64 << 63).ok());
        assert_eq!(positive_usize(symbolica::parse!("18446744073709551616").as_view()), None);
        assert_eq!(positive_usize(Atom::num((3, 2)).as_view()), None);
    }

    #[test]
    fn checked_arithmetic_refuses_by_name() {
        let e = add_i64("site::a", "an order", i64::MAX, 1).unwrap_err();
        assert_eq!(e.site, "site::a");
        assert!(
            e.to_string()
                .starts_with("REFUSED [NotExactInteger] at site::a"),
            "{e}"
        );
        assert!(mul_i64("s", "w", i64::MIN, -1).is_err());
        assert!(mul_usize("s", "w", 1 << 40, 1 << 40).is_err());
        assert!(narrow::<u64, i128>("s", "w", 1 << 70).is_err());
        assert_eq!(narrow::<u64, i128>("s", "w", 52), Ok(52));
        let e = checked("s::c", "w", "<<", 1u64, 64, 1u64.checked_shl(64)).unwrap_err();
        assert_eq!((e.site, e.operand.as_str()), ("s::c", "1 << 64"));
        assert_eq!(checked("s", "w", "-", 2i128, 5, 2i128.checked_sub(5)), Ok(-3));
        assert_eq!(leg_number("s::l", 2), Ok(3));
        assert!(leg_number("s::l", u32::MAX as usize).is_err());
        assert_eq!(pole_exponent("s::p", 0u32), Ok(0));
        assert_eq!(pole_exponent("s::p", 2u32), Ok(-2));
        assert_eq!(pole_exponent("s::p", (1u32 << 31) - 1), Ok(-((1i32 << 30) - 1) * 2 - 1));
        assert_eq!(pole_exponent("s::p", 1u32 << 31), Ok(i32::MIN));
        // the old `-(k as i32)` read 2^31 + 1 as -2^31 + 1 and negated it to the positive 2^31 - 1
        assert_eq!(pole_exponent("s::p", (1u32 << 31) + 1).unwrap_err().site, "s::p");
        assert!(pole_exponent("s::p", u64::MAX).is_err());
        assert!(NOT_EXACT == "NotExactInteger");
    }
}
