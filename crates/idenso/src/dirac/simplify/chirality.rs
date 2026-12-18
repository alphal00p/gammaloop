use crate::dirac::AGS;
use crate::dirac::simplify::{self, DiracFactor, DiracRuleDimension, DiracSimplifier, DiracWord};
use spenso::structure::dimension::Dimension;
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

    /// Under anticommuting gamma5, a trace with one gamma5 and fewer than four
    /// anticommuting vectors vanishes in every dimension except the 2-vector
    /// two-dimensional case (`Tr(γ5 γ^a γ^b)` in 2D).
    pub(super) fn zero_from_short_axial_word(factors: &[DiracFactor<'_>]) -> Option<Atom> {
        if factors.len() >= 4 {
            return None;
        }
        let all_non_two_dim_vectors = factors.iter().all(|factor| {
            factor.is_anticommuting_vector()
                && !(factors.len() == 2 && factor.contains_two_dim_gamma())
        });
        all_non_two_dim_vectors.then_some(Atom::Zero)
    }

    /// Combine two chiral letters separated by anticommuting vectors.
    /// An open word also moves a lone chiral letter to the right; cyclic traces
    /// scan across the stored boundary so results do not depend on rotation,
    /// while ordered traces never cross the reading cut at index 0.
    pub(super) fn normalize_word(word: DiracWord<'_>, factors: &[DiracFactor<'_>]) -> Option<Atom> {
        if !word.has_four_dim_spinor() {
            return None;
        }
        let n = factors.len();
        let cyclic = matches!(word, DiracWord::Trace(_));
        for (start, factor) in factors.iter().enumerate() {
            let Some(mut left) = factor.chirality() else {
                continue;
            };
            let mut steps = 0usize;
            let mut sign = 1;
            let max_steps = if cyclic { n - 1 } else { n - 1 - start };
            while steps < max_steps {
                let next_idx = (start + 1 + steps) % n;
                if factors[next_idx].is_anticommuting_vector() {
                    let (exchange_sign, exchanged) = left.past_anticommuting_gamma();
                    left = exchanged;
                    sign *= exchange_sign;
                    steps += 1;
                } else {
                    break;
                }
            }
            let target = (start + 1 + steps) % n;
            let hit_chiral = if cyclic {
                steps < max_steps
            } else {
                start + 1 + steps < n
            }
            .then(|| factors[target].chirality())
            .flatten();

            if let Some(right) = hit_chiral {
                let Some((pair_sign, product)) = left.times(right) else {
                    return Some(Atom::Zero);
                };
                sign *= pair_sign;
                let mut remaining = Vec::with_capacity(n);
                for (idx, factor) in factors.iter().enumerate() {
                    if idx == start {
                        continue;
                    }
                    if idx == target {
                        remaining.extend(product.map(Self::atom));
                    } else {
                        remaining.push(factor.as_view().to_owned());
                    }
                }
                return Some(Atom::num(sign) * word.build(remaining));
            } else if matches!(word, DiracWord::Chain(..)) && steps > 0 {
                let end = start + 1 + steps;
                let mut remaining = Vec::with_capacity(n);
                DiracSimplifier::extend_factors(&mut remaining, &factors[..start]);
                DiracSimplifier::extend_factors(&mut remaining, &factors[start + 1..end]);
                remaining.push(Self::atom(left));
                DiracSimplifier::extend_factors(&mut remaining, &factors[end..]);
                return Some(Atom::num(sign) * word.build(remaining));
            }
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

    /// Whether any gamma leaf inside a scalar-weighted linear combination of
    /// vectors lives in a two-dimensional space.
    fn contains_two_dim_gamma(self) -> bool {
        match self {
            Self::Other(AtomView::Add(sum)) => sum
                .iter()
                .any(|term| Self::parse(term).contains_two_dim_gamma()),
            Self::Other(AtomView::Mul(product)) => product
                .iter()
                .filter(|term| !DiracSimplifier::exact_scalar_expression(*term))
                .any(|term| Self::parse(term).contains_two_dim_gamma()),
            _ => self
                .gamma_dimension()
                .and_then(|dim| Dimension::try_from(dim).ok())
                .is_some_and(|dim| dim.size() == Dimension::Concrete(2)),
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
