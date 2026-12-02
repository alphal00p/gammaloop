use crate::dirac::AGS;
use crate::dirac::simplify::{self, DiracFactor, DiracRuleDimension, DiracSimplifier, DiracWord};
use symbolica::atom::{Atom, AtomView};

/// `gamma5` and the chiral projectors, the letters moved to the right end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Chirality {
    Gamma5,
    Plus,
    Minus,
}

impl Chirality {
    /// An odd vector count kills both the ordinary and axial pieces of a
    /// chiral trace. Gamma fives and projectors do not change vector parity.
    pub(super) fn zero_from_axial_parity(factors: &[DiracFactor<'_>]) -> Option<Atom> {
        let mut odd = false;
        for factor in factors {
            if factor.chirality().is_none() {
                if !factor.is_anticommuting_vector() {
                    return None;
                }
                odd = !odd;
            }
        }
        odd.then_some(Atom::Zero)
    }

    /// Combine two chiral letters separated by anticommuting vectors.
    /// An open word also moves a lone chiral letter to the right; a cyclic
    /// word has no distinguished end, so a lone letter keeps its position.
    pub(super) fn normalize_word(word: DiracWord<'_>, factors: &[DiracFactor<'_>]) -> Option<Atom> {
        if !word.is_four_dimensional() {
            return None;
        }
        for (start, factor) in factors.iter().enumerate() {
            let Some(mut left) = factor.chirality() else {
                continue;
            };
            let mut end = start + 1;
            let mut sign = 1;
            while factors
                .get(end)
                .is_some_and(|right| right.is_anticommuting_vector())
            {
                let (exchange_sign, exchanged) = left.past_anticommuting_gamma();
                left = exchanged;
                sign *= exchange_sign;
                end += 1;
            }
            let (product, tail) =
                if let Some(right) = factors.get(end).and_then(|right| right.chirality()) {
                    let Some((pair_sign, product)) = left.times(right) else {
                        return Some(Atom::Zero);
                    };
                    sign *= pair_sign;
                    (product, end + 1)
                } else if matches!(word, DiracWord::Chain(..)) && end > start + 1 {
                    (Some(left), end)
                } else {
                    continue;
                };

            let mut remaining = Vec::with_capacity(factors.len());
            DiracSimplifier::extend_factors(&mut remaining, &factors[..start]);
            DiracSimplifier::extend_factors(&mut remaining, &factors[start + 1..end]);
            remaining.extend(product.map(Self::atom));
            DiracSimplifier::extend_factors(&mut remaining, &factors[tail..]);
            return Some(Atom::num(sign) * word.build(remaining));
        }
        None
    }

    /// The letter after moving it to the right of a gamma that anticommutes with gamma5.
    pub(super) fn past_anticommuting_gamma(self) -> (i64, Self) {
        match self {
            Self::Gamma5 => (-1, Self::Gamma5),
            Self::Plus => (1, Self::Minus),
            Self::Minus => (1, Self::Plus),
        }
    }

    /// `self * other`, or `None` for `P± P∓ = 0`.
    pub(super) fn times(self, other: Self) -> Option<(i64, Option<Self>)> {
        Some(match (self, other) {
            (Self::Gamma5, Self::Gamma5) => (1, None),
            (Self::Gamma5, Self::Plus) | (Self::Plus, Self::Gamma5) => (1, Some(Self::Plus)),
            (Self::Gamma5, Self::Minus) | (Self::Minus, Self::Gamma5) => (-1, Some(Self::Minus)),
            (Self::Plus, Self::Plus) => (1, Some(Self::Plus)),
            (Self::Minus, Self::Minus) => (1, Some(Self::Minus)),
            (Self::Plus, Self::Minus) | (Self::Minus, Self::Plus) => return None,
        })
    }

    pub(super) fn atom(self) -> Atom {
        simplify::endpoint_factor(match self {
            Self::Gamma5 => AGS.gamma5,
            Self::Plus => AGS.projp,
            Self::Minus => AGS.projm,
        })
    }
}

impl DiracFactor<'_> {
    /// A scalar-weighted linear combination of vector gammas has the same
    /// gamma-five exchange as a single slash.
    pub(super) fn is_anticommuting_vector(self) -> bool {
        match self {
            Self::Other(AtomView::Add(sum)) => sum
                .iter()
                .all(|term| Self::parse(term).is_anticommuting_vector()),
            Self::Other(AtomView::Mul(product)) => {
                let mut matrices = product
                    .iter()
                    .filter(|term| !DiracSimplifier::exact_scalar_expression(*term));
                matrices
                    .next()
                    .is_some_and(|term| Self::parse(term).is_anticommuting_vector())
                    && matrices.next().is_none()
            }
            _ => self.anticommutes_with_gamma5(DiracRuleDimension::AnyDimension),
        }
    }

    pub(super) fn chirality(self) -> Option<Chirality> {
        match self {
            Self::Gamma5(_) => Some(Chirality::Gamma5),
            Self::ProjectorPlus(_) => Some(Chirality::Plus),
            Self::ProjectorMinus(_) => Some(Chirality::Minus),
            _ => None,
        }
    }
}
