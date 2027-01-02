//! Tensor notation shared by every display of a tensor expression.
//!
//! One [`TensorDisplaySettings`] selects the notation, one [`IndexAliases`]
//! table labels every index shown together, and [`TensorNotation`] prints the
//! original expression with those labels. Spenso's Python bindings and the
//! half-edge labels of FeynKit diagrams both display through these types, so a
//! diagram and its numerator show the same index symbols:
//!
//! ```
//! use idenso::display::{IndexAliases, TensorDisplaySettings, TensorNotation};
//! use spenso::structure::representation::{Minkowski, RepName};
//! use symbolica::atom::Atom;
//!
//! let slot = Minkowski {}.new_rep(4).to_symbolic([Atom::num(3)]);
//! let aliases = IndexAliases::for_atom(&slot, "alphabet");
//! let settings = TensorDisplaySettings::default();
//! let label = aliases.slot_mathml(&slot, &settings)?;
//! let whole = TensorNotation::new(slot.as_view(), &aliases).export(&settings.mathml_options())?;
//! assert!(whole.contains(&label), "{label} in {whole}");
//! # Ok::<(), spenso::network::tags::mathml::ExportError>(())
//! ```
mod aliases;
mod labels;
mod notation;
mod settings;

pub use aliases::IndexAliases;
pub use notation::TensorNotation;
pub use settings::{DisplaySettingsError, TensorDisplayMode, TensorDisplaySettings};
