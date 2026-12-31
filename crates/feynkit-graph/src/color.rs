//! Color spaces of UFO particles and the identity on them.

use idenso::representations::{ColorAdjoint, ColorFundamental, ColorSextet};
use spenso::{
    network::library::symbolic::ETS,
    structure::representation::{LibraryRep, RepName, Representation},
};
use symbolica::atom::Atom;

/// Non-singlet UFO color spaces shared by generation, completeness and runtime indices.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ColorRepresentation {
    Fundamental,
    AntiFundamental,
    Sextet,
    AntiSextet,
    Adjoint,
}

impl ColorRepresentation {
    /// Resolve a supported signed UFO color code.
    /// Singlets and unsupported codes return `None`; `feynkit_amplitude::ColorSum::new`
    /// validates the distinction when constructing a completeness tensor.
    pub fn from_ufo(color: i64) -> Option<Self> {
        match color {
            3 => Some(ColorRepresentation::Fundamental),
            -3 => Some(ColorRepresentation::AntiFundamental),
            6 => Some(ColorRepresentation::Sextet),
            -6 => Some(ColorRepresentation::AntiSextet),
            8 => Some(ColorRepresentation::Adjoint),
            _ => None,
        }
    }

    /// Exchange a color space with its conjugate space.
    pub fn dual(self) -> Self {
        match self {
            Self::Fundamental => Self::AntiFundamental,
            Self::AntiFundamental => Self::Fundamental,
            Self::Sextet => Self::AntiSextet,
            Self::AntiSextet => Self::Sextet,
            Self::Adjoint => Self::Adjoint,
        }
    }

    /// Return the typed Spenso representation, with its UFO dimension.
    pub fn representation(self) -> Representation<LibraryRep> {
        match self {
            Self::Fundamental => ColorFundamental {}.new_rep(3).cast(),
            Self::AntiFundamental => ColorFundamental {}.dual().new_rep(3).cast(),
            Self::Sextet => ColorSextet {}.new_rep(6).cast(),
            Self::AntiSextet => ColorSextet {}.dual().new_rep(6).cast(),
            Self::Adjoint => ColorAdjoint {}.new_rep(8).cast(),
        }
    }

    /// The identity between an index of this space and one of the conjugate space. Generation
    /// multiplies it on the propagator of a colored line, from its source to its target.
    pub fn identity(self, index: Atom, conjugate: Atom) -> Atom {
        ETS.metric(
            self.representation().to_symbolic([index]),
            self.dual().representation().to_symbolic([conjugate]),
        )
    }
}
