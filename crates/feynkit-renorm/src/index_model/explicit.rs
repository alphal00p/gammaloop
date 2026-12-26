//! The explicit network: the form [`crate::networks`] builds per graph and
//! decoration, and the form the canonical form ([`super::canon`]) works on.
//!
//! Open labels are named by (leg, slot): for a graph, the class leg (one-based,
//! in the class leg order) and the position of the slot in that leg's particle
//! entry (zero-based); for a rule row, the rule's leg and the slot of its
//! (written or derived) entry. Summed labels are integers, each occurring
//! exactly twice in a product (a pair). A closed delta loop is a DIMENSION
//! FACTOR (number or symbol) kept apart from the `Q(i)` coefficient and from
//! the parameter monomial.

use std::collections::BTreeMap;
use std::fmt;

use super::{Head, Monomial, Qi};

/// An open label: slot `slot` (zero-based, in the particle entry's slot list)
/// of leg `leg` (one-based).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct OpenLabel {
    /// The leg, one-based.
    pub leg: u32,
    /// The slot of the leg's particle entry, zero-based.
    pub slot: u32,
}

/// A label of an explicit factor.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Label {
    /// An open slot of a leg (never renamed).
    Open(OpenLabel),
    /// A summed label (occurs exactly twice in its product).
    Summed(u32),
}

/// One factor of an explicit product: a declared tensor or the built-in
/// delta (`Head::Delta(space)`: first argument in `space`, second in its
/// dual).
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ExplicitFactor {
    /// The head.
    pub head: Head,
    /// The labels in slot order.
    pub args: Vec<Label>,
}

/// The dimension factor of closed delta loops: `number x prod symbol^power`.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct DimFactor {
    /// The product of the numerical dimensions of the closed loops.
    pub number: u64,
    /// symbol -> power, for the loops of spaces of symbolic dimension.
    pub symbols: BTreeMap<String, u32>,
}

impl Default for DimFactor {
    fn default() -> Self {
        Self {
            number: 1,
            symbols: BTreeMap::new(),
        }
    }
}

impl DimFactor {
    /// Whether the factor is `1`.
    pub fn is_one(&self) -> bool {
        self.number == 1 && self.symbols.is_empty()
    }

    /// The product of two factors; `None` on overflow of the number.
    pub fn mul(&self, other: &Self) -> Option<Self> {
        let mut symbols = self.symbols.clone();
        for (s, k) in &other.symbols {
            *symbols.entry(s.clone()).or_insert(0) += k;
        }
        Some(Self {
            number: self.number.checked_mul(other.number)?,
            symbols,
        })
    }
}

/// One term of an explicit network.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct ExplicitTerm {
    /// The exact coefficient.
    pub coef: Qi,
    /// The parameter monomial.
    pub params: Monomial,
    /// The dimension factor of closed delta loops.
    pub dims: DimFactor,
    /// The factors.
    pub factors: Vec<ExplicitFactor>,
}

/// An explicit network: a sum of terms.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct ExplicitNetwork {
    /// The terms.
    pub terms: Vec<ExplicitTerm>,
}

impl fmt::Display for Label {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Label::Open(o) => write!(f, "o({},{})", o.leg, o.slot),
            Label::Summed(n) => write!(f, "s({n})"),
        }
    }
}

impl fmt::Display for ExplicitFactor {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.head {
            Head::Tensor(name) => write!(f, "{name}(")?,
            Head::Delta(space) => write!(f, "delta[{space}](")?,
        }
        for (k, a) in self.args.iter().enumerate() {
            if k > 0 {
                f.write_str(",")?;
            }
            write!(f, "{a}")?;
        }
        f.write_str(")")
    }
}

impl fmt::Display for ExplicitNetwork {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.terms.is_empty() {
            return f.write_str("0");
        }
        for (k, t) in self.terms.iter().enumerate() {
            if k > 0 {
                f.write_str(" + ")?;
            }
            write!(f, "{}", t.coef)?;
            if !t.dims.is_one() {
                write!(f, "*dim({}", t.dims.number)?;
                for (s, p) in &t.dims.symbols {
                    write!(f, "*{s}^{p}")?;
                }
                f.write_str(")")?;
            }
            for (p, k) in &t.params {
                write!(f, "*{p}^{k}")?;
            }
            for x in &t.factors {
                write!(f, "*{x}")?;
            }
        }
        Ok(())
    }
}
