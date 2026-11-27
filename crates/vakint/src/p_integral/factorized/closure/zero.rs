//! EXACT ZEROS of a closure record's loop-free patterns (lane-stages/cr,
//! fix-list F21). The staged entry refuses a zero input whose record states a
//! TRUNCATED certificate: in general the omitted tail of a truncated
//! coefficient may survive where the known part cancels. A record is
//! MULTIPLICATIVE when every factor that carries the ε symbol explicitly (a
//! vertex, edge or insertion factor — the only places a truncated series can
//! sit; D-dependence is exact) is one scalar `s(ε, markers)` times a
//! structure free of ε: written out as `Σ_t a_t τ_t` (τ_t the tensor
//! monomials), every `a_t / a_0` is free of ε and of line markers. Then the
//! record is `Π_i s_i × V` with every `s_i` multiplying every term and V exact,
//! so a pattern input that assembles to exactly zero is `Π s_i × 0`: an exact
//! zero, its tail is zero too. Example (qqQ L3 92/95 zero_leg, one-graph): the
//! skeleton hole `A(ε)·(q^μ q^ν − q² g^{μν})`, written as `A q q + (−A) q² g`,
//! contracted on the loop-free cut where it vanishes.

use std::collections::BTreeMap;

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use super::super::{FactorizedNumerator, names};

/// `Ok` when the record is multiplicative (module documentation), else the
/// first factor that is not one scalar times an ε-free structure.
pub(super) fn multiplicative(value: &FactorizedNumerator, epsilon: Symbol) -> Result<(), String> {
    let factors = value
        .vertices
        .iter()
        .map(|v| v.factor.clone())
        .chain(value.edges.iter().map(|e| e.factor.clone()))
        .chain(value.insertions.iter().map(|i| &i.coefficient * &i.factor));
    for factor in factors {
        if factor.contains_symbol(epsilon) && !factorises(&factor, epsilon) {
            return Err(factor.to_string());
        }
    }
    Ok(())
}

/// Whether `factor` is one scalar (numbers, symbols, line markers) times a
/// structure free of ε (module documentation).
fn factorises(factor: &Atom, epsilon: Symbol) -> bool {
    let marker = symbolica::symbol!(names::LINE_MARKER);
    // a factor of a term is scalar when its only functions are line markers
    let scalar = |part: AtomView<'_>| {
        let mut only_markers = true;
        part.visitor(&mut |inner| match inner {
            // a marker is a scalar: its momentum argument is not a structure
            AtomView::Fun(f) if f.get_symbol() == marker => false,
            AtomView::Fun(_) => {
                only_markers = false;
                false
            }
            _ => only_markers,
        });
        only_markers
    };
    let expanded = factor.expand();
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(add) => add.iter().collect(),
        term => vec![term],
    };
    let mut by_structure = BTreeMap::<Atom, Atom>::new();
    for term in terms {
        let parts: Vec<AtomView<'_>> = match term {
            AtomView::Mul(mul) => mul.iter().collect(),
            part => vec![part],
        };
        let (mut coefficient, mut structure) = (Atom::num(1), Atom::num(1));
        for part in parts {
            if scalar(part) {
                coefficient *= part.to_owned();
            } else {
                structure *= part.to_owned();
            }
        }
        if structure.contains_symbol(epsilon) {
            return false;
        }
        *by_structure.entry(structure).or_insert_with(Atom::new) += coefficient;
    }
    let mut coefficients = by_structure.into_values().filter(|c| !c.expand().is_zero());
    let Some(first) = coefficients.next() else {
        return true;
    };
    coefficients.all(|c| {
        let ratio = (c / &first).cancel();
        let mut marked = false;
        ratio.visitor(&mut |inner| {
            marked |= matches!(inner, AtomView::Fun(f) if f.get_symbol() == marker);
            !marked
        });
        !marked && !ratio.contains_symbol(epsilon)
    })
}

#[cfg(test)]
mod tests {
    use super::factorises;
    use symbolica::atom::Atom;

    /// One scalar times a structure (also written out, `A q q − A q² g`) is
    /// accepted; two structures with coefficients that are not proportional
    /// up to an ε-free factor are not.
    #[test]
    fn factors_with_one_scalar_series_are_recognised() {
        crate::Vakint::initialize_vakint_symbols();
        let eps = symbolica::symbol!("vakint::cr_zero_eps");
        let e = Atom::var(eps);
        let q = |i: i64| symbolica::function!(symbolica::symbol!("vakint::cr_zero_q"), Atom::num(i));
        let g = symbolica::function!(symbolica::symbol!("vakint::cr_zero_g"), Atom::num(1), Atom::num(2));
        let d = Atom::var(symbolica::symbol!("vakint::cr_zero_dim"));
        let a = Atom::num(3) / &e + Atom::num(5) + Atom::num(7) * &e;
        // a line marker rides in the scalar (its argument holds a momentum)
        let marker = symbolica::function!(
            symbolica::symbol!(super::names::LINE_MARKER),
            q(5),
            Atom::num(1)
        );
        let a = &a + Atom::num(2) * &e * &marker;
        let ok = [
            &a * q(1) * q(2) - &a * q(3) * &g,
            &a * q(1) * q(2) + &a * &d * q(3) * &g,
            &a * q(1),
        ];
        for factor in ok {
            assert!(factorises(&factor, eps), "{factor}");
        }
        let bad = [
            &a * q(1) * q(2) - (&a + &e * &e) * q(3) * &g,
            &a * q(1) + Atom::num(2) * q(2),
            &e * q(1) * &q(2),
        ];
        for factor in &bad[..2] {
            assert!(!factorises(factor, eps), "{factor}");
        }
        // ε inside the structure part: a factor `ε q(1) q(2)` is scalar ε
        // times q q (accepted); ε inside a function argument is not
        assert!(factorises(&bad[2], eps));
        let inside = symbolica::function!(symbolica::symbol!("vakint::cr_zero_f"), &e) * q(1);
        assert!(!factorises(&inside, eps), "{inside}");
    }
}
