//! Forms in the numerator of a propagator that the program does not read. This is the only place that knows them.

use symbolica::atom::{AtomCore, AtomView, Symbol};

use super::{Model, Particle, export_expression};
use crate::ModelError;

/// A part of the numerator of a propagator that is not read, see [`Model::unread_in_numerator`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct UnreadNumerator {
    /// The part, for example `Mass(id)`.
    pub part: String,
    /// The numerator as a model file writes it.
    pub numerator: String,
    /// The name of the propagator.
    pub propagator: String,
}

impl Model {
    /// A part of the numerator of the line of `particle` that is not read, if there is one:
    ///
    /// - `Mass`, `Width` and `OverMass2` with any argument, such as `Mass(id)`: nothing puts in the mass or the width of
    ///   the particle, so they would stay as functions, with one name for all particles. Write the name of the
    ///   parameter. If the model file declares a function or a form factor with this name, such a call is admitted and
    ///   stays symbolic.
    /// - `P(mu,k)` and `PSlash(i,j,k)`: `k` is the leg of a vertex, and a propagator has none. Write `P(mu)` and
    ///   `PSlash(i,j)` for the momentum of the line.
    /// - `P` without an index, as in `P^2` or `Slash(P)`: it is not the momentum with an index that the program needs,
    ///   and a parameter cannot be meant by this name in a propagator. Write `P(mu)*P(mu)` and `PSlash(i,j)`.
    ///
    /// The line has the propagator of `particle` or the one of its antiparticle ([`Model::particle_propagator`]). A
    /// model with such a propagator can be loaded; the diagram generator refuses to write the numerator of the line.
    /// `particle` has to be one of this model, which is not checked.
    ///
    /// # Errors
    ///
    /// A [`ModelError`] if the model has no antiparticle or propagator that the particle names.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    ///
    /// let model = Model::qed();
    /// assert_eq!(model.unread_in_numerator(model.particle("e-")?)?, None);
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    pub fn unread_in_numerator(
        &self,
        particle: &Particle,
    ) -> Result<Option<UnreadNumerator>, ModelError> {
        let Some((id, _)) = self.particle_propagator(particle)? else {
            return Ok(None);
        };
        let propagator = self.propagator_by_id(id)?;
        let mut part = None;
        propagator.numerator.visitor(&mut |value| {
            let unread = match value {
                AtomView::Var(name) => is_model_symbol(name.get_symbol(), "P"),
                AtomView::Fun(function) => {
                    let is = |name| is_model_symbol(function.get_symbol(), name);
                    (is("P") && function.get_nargs() == 2)
                        || (is("PSlash") && function.get_nargs() == 3)
                        || (["Mass", "Width", "OverMass2"].into_iter())
                            .any(|name| is(name) && !self.declares_function(name))
                }
                _ => false,
            };
            if unread && part.is_none() {
                part = Some(export_expression(&value.to_owned()));
            }
            part.is_none()
        });
        Ok(part.map(|part| UnreadNumerator {
            part,
            numerator: export_expression(&propagator.numerator),
            propagator: propagator.name.clone(),
        }))
    }

    /// Whether the file declares a function or a form factor `name`, with or without `UFO::`.
    fn declares_function(&self, name: &str) -> bool {
        (self.functions.iter().map(|function| &function.name))
            .chain(self.form_factors.iter().map(|factor| &factor.name))
            .any(|declared| declared.strip_prefix("UFO::").unwrap_or(declared) == name)
    }
}

/// Whether `symbol` is the name `name` of a model file: in the namespace `UFO`, in which the files are read, in one below
/// it, or in `feynkit_generator_numerator`.
///
/// # Examples
///
/// ```
/// use feynkit_model::is_model_symbol;
/// use symbolica::symbol;
///
/// assert!(is_model_symbol(symbol!("UFO::PSlash"), "PSlash"));
/// assert!(!is_model_symbol(symbol!("spenso::PSlash"), "PSlash"));
/// ```
#[must_use]
pub fn is_model_symbol(symbol: Symbol, name: &str) -> bool {
    let space = symbol.get_namespace();
    symbol.get_stripped_name() == name
        && (space == "UFO" || space.starts_with("UFO::") || space == "feynkit_generator_numerator")
}
