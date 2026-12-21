//! Arbitrary-precision multiple zeta values for `vakint::MZV(n_1, ..., n_k)`.
//!
//! `MZV(n_1,...,n_k) = Σ_(m_1 > ... > m_k >= 1) Π m_i^(-n_i)` (the datamine
//! convention) is the iterated integral
//! `I(0; 0^(n_1-1) 1 ... 0^(n_k-1) 1; 1)` with `ω_0 = dt/t`, `ω_1 = dt/(1-t)`.
//! Splitting the path at `1/2` (Hölder convolution, Borwein, Bradley,
//! Broadhurst and Lisoněk, math/9910045) gives
//!
//! ```text
//! I(0; a_1...a_n; 1) = Σ_j I(0; ā_j...ā_1; 1/2) · I(0; a_(j+1)...a_n; 1/2),
//! ```
//!
//! with `ā` exchanging the letters, and every factor is a multiple
//! polylogarithm `Li_(s_1..s_k)(1/2)` whose nested sum converges like `2^-m`.
//! Symbolica's GPL evaluator stops at weight six; the finite constants of
//! higher-loop masters need weight twelve.

use std::collections::BTreeMap;
use std::sync::{LazyLock, Mutex};

use symbolica::atom::{Atom, AtomView, EvaluationInfo, Symbol};
use symbolica::domains::float::{
    Complex, ComplexBall, ErrorQuality, Float, RealBall, RoundingDirection, TrackedComplex,
};
use symbolica::domains::rational::Rational;
use symbolica::symbol;

/// The inert tag `vakint::mzv_indices(n_1, ..., n_k)`.
fn indices_symbol() -> Symbol {
    static SYMBOL: LazyLock<Symbol> =
        LazyLock::new(|| symbol!(format!("{}::mzv_indices", crate::NAMESPACE);));
    *SYMBOL
}

/// The numerically evaluable `vakint::MZVvalue(mzv_indices(n_1, ..., n_k))`,
/// the definition of `MZV(n_1, ..., n_k)` for the numerical evaluator.
pub(crate) fn mzv_value_symbol() -> Symbol {
    static SYMBOL: LazyLock<Symbol> = LazyLock::new(|| {
        let _ = indices_symbol();
        symbol!(
            format!("{}::MZVvalue", crate::NAMESPACE),
            eval = EvaluationInfo::constant(|tags, bits| {
                mzv_float(&parse_tags(tags)?, bits)
                    .map(|value| Complex::new(value, Float::new(bits)))
            })
            .with_tags(1)
            .register_tracked(|tags, arguments, bits| {
                if !arguments.is_empty() {
                    return Err("MZVvalue expects exactly one symbolic tag".into());
                }
                tracked_mzv(&parse_tags(tags)?, bits)
            })
        )
    });
    *SYMBOL
}

/// `MZVvalue(mzv_indices(indices...))`.
pub(crate) fn mzv_value(indices: &[i64]) -> Atom {
    let tag = indices_symbol().call(&indices.iter().map(|&n| Atom::num(n)).collect::<Vec<_>>());
    symbolica::function!(mzv_value_symbol(), tag)
}

fn parse_tags(tags: &[AtomView]) -> Result<Vec<i64>, String> {
    let [AtomView::Fun(indices)] = tags else {
        return Err("MZVvalue expects mzv_indices(...) as its only argument".into());
    };
    if indices.get_symbol() != indices_symbol() {
        return Err("MZVvalue expects mzv_indices(...) as its only argument".into());
    }
    let indices = indices
        .iter()
        .map(|n| i64::try_from(n).ok())
        .collect::<Option<Vec<_>>>()
        .ok_or("MZV indices must be exact integers")?;
    if !evaluable_indices(&indices) {
        return Err(format!(
            "divergent, malformed or above weight {MAX_MZV_WEIGHT}: MZV{indices:?}"
        ));
    }
    Ok(indices)
}

/// Largest weight `n_1 + ... + n_k` of an evaluable MZV. The master tables
/// need weight twelve; the bound keeps a hostile index such as `i64::MAX` from
/// allocating its word, and keeps the depth within [`series_terms`]'s bound.
pub(crate) const MAX_MZV_WEIGHT: i64 = 64;

/// Whether `indices` are those of an MZV this evaluator accepts: at least one
/// index, every index at least 1, the first at least 2 (MZV(1, ..) diverges)
/// and a weight of at most [`MAX_MZV_WEIGHT`]. The data atom `vakint::MZV(..)`
/// of a marked record is accepted only with such indices.
pub(crate) fn evaluable_indices(indices: &[i64]) -> bool {
    let Some((&first, _)) = indices.split_first() else {
        return false;
    };
    if first < 2 || indices.iter().any(|&n| n < 1) {
        return false;
    }
    indices
        .iter()
        .try_fold(0_i64, |weight, &n| weight.checked_add(n))
        .is_some_and(|weight| weight <= MAX_MZV_WEIGHT)
}

/// Guard bits of the internal summation.
const GUARD_BITS: u32 = 64;

/// Bits by which the truncation error of the Hölder sum stays below one unit
/// of the requested precision (see [`series_terms`]).
const TRUNCATION_MARGIN_BITS: u32 = 4;

/// The number of terms `N` after which every truncated `Li_(s_1..s_k)(1/2)` of
/// depth `k <= depth` in the Hölder sum of a weight-`depth` MZV leaves a total
/// error below `2^-(bits + TRUNCATION_MARGIN_BITS)`.
///
/// With `j = k - 1`, the inner sum at `m_1 = m` is an elementary symmetric sum
/// of `1, 1/2, ..., 1/(m-1)`, at most `a_m = H_(m-1)^j / j!`. For `m >= 2j`,
/// `a_(m+1) / (2 a_m) <= e^(1/2) / 2`, so the tail beyond `N >= 2j` is at most
/// `3 · 2^-N (1 + ln N)^j / j!`. Every factor of the sum is at most
/// `Σ_m 2^-m m^j / j! <= 2^(j+1) <= 2^depth`, and there are at most
/// `depth + 1 <= 2^7` splits of two factors each, so a tail below
/// `2^-(bits + margin + depth + 9)` bounds the total. The logarithms are an
/// integer term-count estimate, computed in `f64` with one spare term.
///
/// # Errors
///
/// A depth above [`MAX_MZV_WEIGHT`] (outside the bound above) or a term count
/// that does not fit in `u32` is refused before anything is computed or
/// allocated for the sum.
fn series_terms(depth: u32, bits: u32) -> Result<u32, String> {
    const OUT_OF_RANGE: &str = "MZV series length out of range";
    if i64::from(depth) > MAX_MZV_WEIGHT {
        return Err(OUT_OF_RANGE.into());
    }
    let j = depth.saturating_sub(1);
    let margin = TRUNCATION_MARGIN_BITS
        .checked_add(depth)
        .and_then(|margin| margin.checked_add(9))
        .ok_or(OUT_OF_RANGE)?;
    let mut terms = j.checked_mul(2).ok_or(OUT_OF_RANGE)?.max(bits);
    let log2_factorial = (2..=j).map(|i| f64::from(i).log2()).sum::<f64>();
    let target = f64::from(bits) + f64::from(margin) + 3_f64.log2();
    loop {
        let growth = f64::from(j) * (1.0 + f64::from(terms).ln()).log2() - log2_factorial;
        let estimate = (target + growth.max(0.0)).ceil();
        // An explicit bound: `as` would saturate a larger (or NaN) estimate.
        if estimate.is_nan() || estimate >= f64::from(u32::MAX) {
            return Err(OUT_OF_RANGE.into());
        }
        let needed = (estimate as u32).checked_add(1).ok_or(OUT_OF_RANGE)?;
        if terms >= needed {
            return Ok(terms);
        }
        terms = needed;
    }
}

/// `Li_(s_1..s_k)(1/2) = Σ_(m_1 > ... > m_k >= 1) 2^(-m_1) Π m_i^(-s_i)`,
/// truncated at `m_1 <= terms`.
fn polylog_at_half(indices: &[usize], terms: usize, bits: u32) -> Float {
    let one = Float::with_val(bits, 1);
    if indices.is_empty() {
        return one;
    }
    let power = |m: usize, s: usize| {
        (0..s).fold(one.clone(), |value, _| {
            value / Float::with_val(bits, m as u64)
        })
    };
    // inner[m] = Σ over the deeper indices with the deepest sum below m+1.
    let mut inner = vec![one.clone(); terms + 1];
    for &s in indices[1..].iter().rev() {
        let mut cumulative = Float::new(bits);
        let mut next = vec![Float::new(bits); terms + 1];
        for m in 1..=terms {
            cumulative += power(m, s) * &inner[m - 1];
            next[m] = cumulative.clone();
        }
        inner = next;
    }
    let mut total = Float::new(bits);
    let mut half = one.clone();
    for m in 1..=terms {
        half = half / 2;
        total += half.clone() * &power(m, indices[0]) * &inner[m - 1];
    }
    total
}

/// The `{0,1}` letters of a word to its multiple polylogarithm indices
/// (`0^(s-1) 1` is the index `s`). The word must end in `1`.
fn word_indices(letters: &[u8]) -> Vec<usize> {
    let mut indices = Vec::new();
    let mut zeros = 0;
    for &letter in letters {
        if letter == 0 {
            zeros += 1;
        } else {
            indices.push(zeros + 1);
            zeros = 0;
        }
    }
    debug_assert_eq!(zeros, 0, "an MZV word ends in one");
    indices
}

/// The MZV at `bits` of precision, summed with [`GUARD_BITS`] guard bits and a
/// series truncation error below `2^-(bits + TRUNCATION_MARGIN_BITS)`
/// ([`series_terms`]).
fn mzv_float(indices: &[i64], bits: u32) -> Result<Float, String> {
    type Cache = BTreeMap<(Vec<i64>, u32), Float>;
    static CACHE: LazyLock<Mutex<Cache>> = LazyLock::new(Default::default);
    if !evaluable_indices(indices) {
        return Err(format!(
            "divergent, malformed or above weight {MAX_MZV_WEIGHT}: MZV{indices:?}"
        ));
    }
    let key = (indices.to_vec(), bits);
    if let Some(value) = CACHE.lock().map_err(|_| "MZV cache is poisoned")?.get(&key) {
        return Ok(value.clone());
    }
    let working = bits
        .checked_add(GUARD_BITS)
        .ok_or("MZV precision out of range")?;
    // `evaluable_indices` bounds every index by MAX_MZV_WEIGHT.
    let letters = indices
        .iter()
        .flat_map(|&n| std::iter::repeat_n(0_u8, n as usize - 1).chain([1]))
        .collect::<Vec<_>>();
    let weight = u32::try_from(letters.len()).map_err(|_| "MZV weight out of range")?;
    let terms = usize::try_from(series_terms(weight, bits)?)
        .map_err(|_| "MZV series length out of range")?;
    let mut total = Float::new(working);
    for split in 0..=letters.len() {
        crate::execution::checkpoint().map_err(|error| error.to_string())?;
        let first = letters[..split]
            .iter()
            .rev()
            .map(|letter| 1 - letter)
            .collect::<Vec<_>>();
        total += polylog_at_half(&word_indices(&first), terms, working)
            * &polylog_at_half(&word_indices(&letters[split..]), terms, working);
    }
    let mut value = total;
    value.set_prec(bits);
    let mut cache = CACHE.lock().map_err(|_| "MZV cache is poisoned")?;
    if cache.len() > 4096 {
        cache.clear();
    }
    cache.insert(key, value.clone());
    Ok(value)
}

fn tracked_mzv(indices: &[i64], bits: u32) -> Result<TrackedComplex, String> {
    let value = mzv_float(indices, bits)?;
    let radius = mzv_radius(&value, bits);
    let ball: ComplexBall = Complex::new(
        RealBall::new(value, radius),
        RealBall::exact(Float::new(bits)),
    );
    Ok(TrackedComplex::from_ball(ball, ErrorQuality::Bounded))
}

/// An upper bound of the error of [`mzv_float`]'s `value` at `bits`:
/// `|value| 2^(1-bits) + 2^-(bits + TRUNCATION_MARGIN_BITS)`. Every term of
/// the sum is positive, so the guarded summation's relative rounding error
/// stays below `2^-(bits+4)` for fewer than `2^60` chained operations; the final
/// rounding to `bits` adds `2^-bits` relative, and [`series_terms`] bounds the
/// truncation. The powers of two are exact and the bound is rounded upwards.
fn mzv_radius(value: &Float, bits: u32) -> Float {
    let power_of_two = |exponent: u32| {
        let exact = Rational::new(1_i64, 2).pow(u64::from(exponent));
        Float::from_rational_round(&exact, bits, RoundingDirection::Up)
    };
    let rounding = value.mul_round(
        &power_of_two(bits.saturating_sub(1)),
        bits,
        RoundingDirection::Up,
    );
    rounding.add_round(
        &power_of_two(bits + TRUNCATION_MARGIN_BITS),
        bits,
        RoundingDirection::Up,
    )
}

#[cfg(test)]
mod tests {
    use symbolica::domains::float::RealLike;

    use super::*;

    fn relative_difference(a: Float, b: &Float) -> f64 {
        ((a - b) / b.clone()).to_f64().abs()
    }

    /// `evaluable_indices` is exactly `parse_tags`'s rule, and both match the
    /// written-out rule (first index >= 2, every index >= 1, weight <= 64), on
    /// every index list of length 0 to 3 over
    /// {i64::MIN, -1, 0, 1, 2, 3, 64, i64::MAX}.
    #[test]
    fn evaluable_indices_is_the_rule_of_the_evaluator() {
        let values = [i64::MIN, -1, 0, 1, 2, 3, 64, i64::MAX];
        let mut lists: Vec<Vec<i64>> = vec![Vec::new()];
        for _ in 0..3 {
            let longer: Vec<Vec<i64>> = lists
                .iter()
                .filter(|l| l.len() == lists.last().unwrap().len())
                .flat_map(|l| {
                    values.iter().map(move |&v| {
                        let mut l = l.clone();
                        l.push(v);
                        l
                    })
                })
                .collect();
            lists.extend(longer);
        }
        assert_eq!(lists.len(), 1 + 8 + 64 + 512);
        for indices in lists {
            let tag =
                indices_symbol().call(&indices.iter().map(|&n| Atom::num(n)).collect::<Vec<_>>());
            let rule = indices.first().is_some_and(|&first| first >= 2)
                && indices.iter().all(|&n| n >= 1)
                && indices.iter().map(|&n| i128::from(n)).sum::<i128>() <= 64;
            assert_eq!(evaluable_indices(&indices), rule, "{indices:?}");
            assert_eq!(
                evaluable_indices(&indices),
                parse_tags(&[tag.as_view()]).is_ok(),
                "{indices:?}"
            );
        }
    }

    /// Oversized indices are refused before their word is built.
    #[test]
    fn oversized_indices_are_rejected_without_allocating() {
        for indices in [
            vec![i64::MAX],
            vec![i64::MAX, i64::MAX],
            vec![MAX_MZV_WEIGHT + 1],
            vec![MAX_MZV_WEIGHT - 1, 2],
        ] {
            assert!(!evaluable_indices(&indices), "{indices:?}");
            assert!(mzv_float(&indices, 64).is_err(), "{indices:?}");
            assert!(tracked_mzv(&indices, 64).is_err(), "{indices:?}");
        }
        assert!(evaluable_indices(&[MAX_MZV_WEIGHT]));
    }

    /// A term count beyond `u32` is an error, not a saturated or wrapped
    /// count.
    #[test]
    fn oversized_series_lengths_are_rejected() {
        let depth = u32::try_from(MAX_MZV_WEIGHT).unwrap();
        assert!(series_terms(depth, 64).is_ok_and(|terms| terms >= 64));
        for bits in [u32::MAX, u32::MAX - 16] {
            assert!(series_terms(depth, bits).is_err(), "{bits}");
            assert!(series_terms(1, bits).is_err(), "{bits}");
        }
        assert!(series_terms(depth + 1, 64).is_err());
        assert!(series_terms(u32::MAX, 64).is_err());
    }

    /// The bounded ball contains a far more precise evaluation, at weight
    /// twelve and at the maximal depth (duality: `ζ(2, {1}^62) = ζ(64)`).
    #[test]
    fn tracked_values_bound_the_error() {
        let mut deepest = vec![2];
        deepest.extend([1; 62]);
        for (indices, reference) in [
            (vec![6, 4, 1, 1], vec![6, 4, 1, 1]),
            (vec![2; 6], vec![2; 6]),
            (deepest, vec![64]),
        ] {
            for bits in [53, 200] {
                let value = mzv_float(&indices, bits).unwrap();
                let radius = mzv_radius(&value, bits);
                let exact = mzv_float(&reference, bits + 200).unwrap();
                let mut wide = value.clone();
                wide.set_prec(bits + 200);
                let difference = wide - &exact;
                assert!(
                    difference <= radius && -difference <= radius,
                    "{indices:?} at {bits} bits"
                );
                // Every MZV is below two: the radius stays within a few units
                // of the requested precision.
                assert!(radius <= mzv_radius(&Float::with_val(bits, 2), bits));
            }
        }
    }

    #[test]
    fn multiple_zeta_values_match_known_digits() {
        let value = |indices: &[i64]| mzv_float(indices, 200).unwrap();
        let known = |digits: &str| Float::parse(digits, Some(200)).unwrap();
        // ζ(2) = π²/6.
        assert!(
            relative_difference(
                value(&[2]),
                &known("1.64493406684822643647241516664602518921894990120679843773555823")
            ) < 1e-55
        );
        // ζ(5,3) (datamine convention, m_1 > m_2).
        assert!(
            relative_difference(
                value(&[5, 3]),
                &known("0.037707672984847544011304782293659")
            ) < 1e-30
        );
        // Stuffle: ζ(3)ζ(5) = ζ(5,3) + ζ(3,5) + ζ(8).
        let stuffle = value(&[5, 3]) + &value(&[3, 5]) + &value(&[8]);
        assert!(relative_difference(stuffle, &(value(&[3]) * &value(&[5]))) < 1e-55);
        // Duality: ζ(2,1) = ζ(3).
        assert!(relative_difference(value(&[2, 1]), &value(&[3])) < 1e-55);
    }

    #[test]
    fn stuffle_relations_hold_at_weights_eight_to_twelve() {
        let value = |indices: &[i64]| mzv_float(indices, 200).unwrap();
        for n in [5, 7, 9] {
            // ζ(n)ζ(3) = ζ(n,3) + ζ(3,n) + ζ(n+3).
            let stuffle = value(&[n, 3]) + &value(&[3, n]) + &value(&[n + 3]);
            assert!(relative_difference(stuffle, &(value(&[n]) * &value(&[3]))) < 1e-55);
        }
        // ζ(5,3)ζ(3) = ζ(3,5,3) + 2ζ(5,3,3) + ζ(8,3) + ζ(5,6).
        let stuffle = value(&[3, 5, 3])
            + &(value(&[5, 3, 3]) * &Float::with_val(200, 2))
            + &value(&[8, 3])
            + &value(&[5, 6]);
        assert!(relative_difference(stuffle, &(value(&[5, 3]) * &value(&[3]))) < 1e-55);
    }

    /// The independent value check of `ζ(6,4,1,1)` (duality cannot be one,
    /// see [`every_master_table_constant_satisfies_duality`]): the stuffle
    /// `ζ(6)ζ(4,1,1) = ζ(6,4,1,1) + ζ(4,6,1,1) + ζ(4,1,6,1) + ζ(4,1,1,6)
    /// + ζ(10,1,1) + ζ(4,7,1) + ζ(4,1,7)` with the literal `ζ(6) = π^6/945`.
    #[test]
    fn the_weight_twelve_depth_four_constant_satisfies_a_stuffle() {
        let value = |indices: &[i64]| mzv_float(indices, 200).unwrap();
        let pi = Float::parse(
            "3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798",
            Some(200),
        )
        .unwrap();
        let pi_squared = pi.clone() * &pi;
        let zeta6 = pi_squared.clone() * &pi_squared * &pi_squared / Float::with_val(200, 945);
        // ζ(6) itself, against the literal.
        assert!(relative_difference(value(&[6]), &zeta6) < 1e-55);
        let stuffle = [
            vec![6, 4, 1, 1],
            vec![4, 6, 1, 1],
            vec![4, 1, 6, 1],
            vec![4, 1, 1, 6],
            vec![10, 1, 1],
            vec![4, 7, 1],
            vec![4, 1, 7],
        ]
        .iter()
        .fold(Float::new(200), |sum, indices| sum + &value(indices));
        let difference = relative_difference(stuffle, &(zeta6 * &value(&[4, 1, 1])));
        assert!(difference < 1e-55, "{difference}");
    }
}
