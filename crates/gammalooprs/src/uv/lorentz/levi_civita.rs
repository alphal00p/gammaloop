//! Multilinearity of Idenso's Levi-Civita tensor in its vector arguments.
//!
//! The four-dimensional Dirac algebra of a closed chiral trace leaves
//! `epsilon(p, q, mu, nu)` with momentum vectors as arguments. The local UV
//! rescaling divides loop momenta by `t` inside those arguments, where the
//! Taylor series in `t` cannot reach them: the Levi-Civita head is
//! antisymmetric but not declared linear. Distributing it over the sums and
//! scalar factors of its vector arguments moves every power of `t` outside.

use idenso::epsilon::EPSILON_SYMBOL;
use spenso::structure::representation::{LibraryRep, Minkowski};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};

/// Distribute every Levi-Civita tensor of `expression` over the sums of its
/// vector arguments and move their scalar coefficients outside:
/// `epsilon(a p + b q, ...) = a epsilon(p, ...) + b epsilon(q, ...)`.
///
/// A term of an argument is a vector times a scalar coefficient when exactly
/// one of its factors carries a Minkowski representation; any other term stays
/// whole. An expression without a Levi-Civita tensor is returned unchanged.
pub(crate) fn distribute_levi_civita_vectors(expression: &Atom) -> Atom {
    if !expression.contains_symbol(*EPSILON_SYMBOL) {
        return expression.clone();
    }
    expression.replace_map(|node, _, out| {
        let AtomView::Fun(epsilon) = node else {
            return;
        };
        if epsilon.get_symbol() != *EPSILON_SYMBOL {
            return;
        }
        let mut terms = vec![(Atom::one(), Vec::<Atom>::new())];
        let mut distributed = false;
        for argument in epsilon.iter() {
            let parts = linear_parts(argument);
            distributed |= parts.len() > 1 || !parts[0].0.is_one();
            terms = terms
                .iter()
                .flat_map(|(coefficient, arguments)| {
                    parts.iter().map(move |(scalar, vector)| {
                        let mut arguments = arguments.clone();
                        arguments.push(vector.clone());
                        (coefficient * scalar, arguments)
                    })
                })
                .collect();
        }
        if distributed {
            let sum_terms = terms
                .into_iter()
                .map(|(coefficient, arguments)| {
                    coefficient
                        * arguments
                            .iter()
                            .fold(
                                FunctionBuilder::new(*EPSILON_SYMBOL),
                                |builder, argument| builder.add_arg(argument),
                            )
                            .finish()
                })
                .collect::<Vec<_>>();
            **out = Atom::sum(sum_terms);
        }
    })
}

/// The `(scalar, vector)` terms of one Levi-Civita argument.
fn linear_parts(argument: AtomView<'_>) -> Vec<(Atom, Atom)> {
    let expanded = argument.expand();
    match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().map(vector_term).collect(),
        term => vec![vector_term(term)],
    }
}

/// Split `term` into its scalar coefficient and its one Minkowski factor.
fn vector_term(term: AtomView<'_>) -> (Atom, Atom) {
    let minkowski = LibraryRep::from(Minkowski {}).symbol();
    let AtomView::Mul(product) = term else {
        return (Atom::one(), term.to_owned());
    };
    let (vectors, scalars): (Vec<_>, Vec<_>) = product
        .iter()
        .partition(|factor| factor.contains_symbol(minkowski));
    match vectors[..] {
        [vector] => (
            Atom::product(scalars.iter().map(|scalar| scalar.to_owned())),
            vector.to_owned(),
        ),
        _ => (Atom::one(), term.to_owned()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::initialisation::test_initialise;
    use idenso::epsilon;
    use spenso::structure::representation::RepName;
    use symbolica::symbol;

    #[test]
    fn levi_civita_vectors_distribute_their_sums_and_powers_of_t() {
        test_initialise().unwrap();
        let rep = || Minkowski {}.new_rep(symbol!("levi_civita_test::d"));
        let vector = |name: &str| {
            FunctionBuilder::new(symbol!(&format!("levi_civita_test::{name}")))
                .add_arg(rep().to_symbolic([]))
                .finish()
        };
        let slot = |name: &str| {
            rep().to_symbolic([Atom::var(symbol!(&format!("levi_civita_test::{name}")))])
        };
        let t = Atom::var(symbol!("levi_civita_test::t"));
        let levi_civita =
            |first: Atom| epsilon::epsilon([first, vector("q"), slot("mu"), slot("nu")]);
        let (p, k) = (vector("p"), vector("k"));
        let input = levi_civita(-&p + &k / &t) * &t;
        let expected = -levi_civita(p.clone()) * &t + levi_civita(k.clone());
        assert_eq!(
            (distribute_levi_civita_vectors(&input) - expected).expand(),
            Atom::Zero
        );
        // Plain vector arguments keep their form.
        let plain = levi_civita(p);
        assert_eq!(distribute_levi_civita_vectors(&plain), plain);
    }
}
