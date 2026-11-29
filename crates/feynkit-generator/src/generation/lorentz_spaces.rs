//! Lowering of the Lorentz index spaces of version-2 vertex structures.
//!
//! A version-2 model marks the space of a vertex index with the wrappers
//! `Bar(i)` (four-dimensional) and `Hat(i)` (`d - 4`-dimensional); an
//! unwrapped index is full. [`LorentzSpaces`] chooses the Spenso
//! representations: in the default mode every slot is `mink(4)` (version-1
//! lowering) and a hatted slot is an error; in the split mode full slots are
//! `mink(d)`, barred slots `mink(4)` and hatted slots `mink(dh)`, with `d` and
//! `dh` the `dimension` and `hat_dimension` symbols of the model's
//! regularisation block.
//!
//! In the split mode a wrapped *leg* index is not lowered in place: the leg is
//! contracted with a propagator or an external state in the full space, so the
//! vertex keeps the full slot and an opaque embedding tensor carries it into
//! the subspace, `PiBar(mink(d, leg), mink(4, x))` or `PiHat(mink(d, leg),
//! mink(dh, y))`, with a fresh vertex dummy `x` or `y` at the wrapped position.
//! A wrapped vertex dummy is contracted within the vertex and is lowered
//! directly. A metric between two different spaces is rejected: it has no
//! admissible Spenso form (it vanishes between bar and hat, and projects
//! between full and a subspace, which the structure should say with a
//! wrapper on both indices).

use std::sync::LazyLock;

use feynkit_graph::symbols;
use feynkit_model::{IndexSpace, Model};
use spenso::structure::representation::{Minkowski, RepName};
use spenso::tensor_symbol;
use symbolica::atom::{Atom, AtomView, FunctionBuilder, Symbol};

use super::GenerationError;
use crate::LorentzSpaces;

/// The embedding tensors are Spenso tensors, so that their slots are ports.
static BAR_EMBEDDING: LazyLock<Symbol> =
    LazyLock::new(|| tensor_symbol!("feynkit_generator::PiBar"));
static HAT_EMBEDDING: LazyLock<Symbol> =
    LazyLock::new(|| tensor_symbol!("feynkit_generator::PiHat"));

/// The resolved Lorentz-space lowering of one generation run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(super) struct LorentzLowering {
    /// Whether `Bar` and `Hat` declare index spaces (version-2 models). In
    /// version-1 models they are opaque functions, as before version 2.
    wrappers: bool,
    /// The symbol of the full dimension in the split mode; `None` lowers full
    /// slots to four dimensions.
    full: Option<Symbol>,
    /// The symbol of the hatted dimension, if the model declares one.
    hat: Option<Symbol>,
}

impl Default for LorentzLowering {
    /// The version-1 lowering: every slot four-dimensional, wrappers opaque.
    fn default() -> Self {
        Self {
            wrappers: false,
            full: None,
            hat: None,
        }
    }
}

impl LorentzLowering {
    /// Resolve the requested spaces against the model's declarations.
    pub(super) fn new(spaces: LorentzSpaces, model: &Model) -> Result<Self, GenerationError> {
        let wrappers = model.schema_version().declares_semantics();
        match spaces {
            LorentzSpaces::FourDimensional => Ok(Self {
                wrappers,
                ..Self::default()
            }),
            LorentzSpaces::Split => {
                let regularization = model.regularization();
                let full = regularization
                    .and_then(|regularization| regularization.dimension)
                    .ok_or_else(|| GenerationError::SplitLorentzSpacesWithoutDimension {
                        model: model.name().to_owned(),
                    })?;
                Ok(Self {
                    wrappers,
                    full: Some(full),
                    hat: regularization.and_then(|regularization| regularization.hat_dimension),
                })
            }
        }
    }

    /// Whether full slots are `d`-dimensional (the split mode).
    pub(super) fn is_split(&self) -> bool {
        self.full.is_some()
    }

    /// The declared space of a Lorentz argument and its bare index. Wrappers
    /// are spaces only in version-2 models.
    pub(super) fn space_of<'a>(&self, argument: AtomView<'a>) -> (IndexSpace, AtomView<'a>) {
        if self.wrappers {
            IndexSpace::of_argument(argument)
        } else {
            (IndexSpace::Full, argument)
        }
    }

    /// A full-space slot of `index`.
    pub(super) fn full_slot(&self, index: Atom) -> Atom {
        match self.full {
            Some(dimension) => Minkowski {}.new_rep(dimension).to_symbolic([index]),
            None => Minkowski {}.new_rep(4).to_symbolic([index]),
        }
    }

    /// A slot of `index` in `space`, or the reason it cannot be lowered.
    pub(super) fn slot(&self, space: IndexSpace, index: Atom) -> Result<Atom, &'static str> {
        Ok(match space {
            IndexSpace::Full => self.full_slot(index),
            IndexSpace::Bar => Minkowski {}.new_rep(4).to_symbolic([index]),
            IndexSpace::Hat => match (self.full, self.hat) {
                (Some(_), Some(hat)) => Minkowski {}.new_rep(hat).to_symbolic([index]),
                (Some(_), None) => {
                    return Err("a hatted index needs the regularization's 'hat_dimension' symbol");
                }
                (None, _) => {
                    return Err(
                        "a hatted index has no four-dimensional representation; generate with split Lorentz spaces",
                    );
                }
            },
        })
    }

    /// Whether a wrapped index of `space` must be embedded from the full
    /// space through a projector: a leg index in the split mode.
    pub(super) fn embeds(&self, space: IndexSpace, index: AtomView<'_>) -> bool {
        self.is_split()
            && space != IndexSpace::Full
            && matches!(index, AtomView::Fun(function) if function.get_symbol() == symbols::hedge_index())
    }

    /// The embedding `Pi(full slot of leg, subspace slot)` of a wrapped leg
    /// index; see [`LorentzSpaces::embedding`].
    pub(super) fn embedding(
        &self,
        space: IndexSpace,
        leg: Atom,
        subspace: Atom,
    ) -> Result<Atom, &'static str> {
        let head = LorentzSpaces::embedding(space).ok_or("the full space has no embedding")?;
        Ok(FunctionBuilder::new(head)
            .add_arg(self.full_slot(leg))
            .add_arg(subspace)
            .finish())
    }
}

impl LorentzSpaces {
    /// The head of the opaque embedding tensor of a subspace in the split
    /// mode: `feynkit_generator::PiBar(mink(d, mu), mink(4, x))` for
    /// [`IndexSpace::Bar`] and `feynkit_generator::PiHat(mink(d, mu),
    /// mink(dh, y))` for [`IndexSpace::Hat`]; `None` for the full space. They
    /// are the identity maps of the subspaces seen from the full space
    /// (`PiBar PiBar = gbar`, `PiBar PiHat = 0` on a contracted full index);
    /// FeynKit only writes them, a BMHV-aware algebra evaluates them.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_generator::LorentzSpaces;
    /// use feynkit_model::IndexSpace;
    ///
    /// let head = LorentzSpaces::embedding(IndexSpace::Bar).unwrap();
    /// assert_eq!(head.get_name(), "feynkit_generator::PiBar");
    /// assert!(LorentzSpaces::embedding(IndexSpace::Full).is_none());
    /// ```
    pub fn embedding(space: IndexSpace) -> Option<Symbol> {
        match space {
            IndexSpace::Full => None,
            IndexSpace::Bar => Some(*BAR_EMBEDDING),
            IndexSpace::Hat => Some(*HAT_EMBEDDING),
        }
    }
}
