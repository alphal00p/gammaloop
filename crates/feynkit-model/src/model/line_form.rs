//! Which denominator a model file gives the line of a particle, compared with the one that the mass of the particle
//! asks for. Every comparison of a denominator with `P^2 - m^2` is made here: [`Model::line_form`] takes the mass of the
//! particle, [`Propagator::has_squared_mass`] a squared mass of the caller.

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function,
    id::{Pattern, Replacement},
    symbol,
};

use super::{Model, Particle, Propagator, export_expression, standard_denominator};
use crate::ModelError;

/// The form of the denominator that a model file gives the line of a particle, see [`Model::line_form`].
///
/// Only the denominator of the file is read: a further factor `1/P^2` in the numerator of the propagator is not seen here.
///
/// The list is closed: a new form does not compile before every caller has decided about it.
///
/// # Examples
///
/// ```
/// use feynkit_model::{LineForm, Model};
///
/// let model = Model::phi4();
/// let refused = match model.line_form(model.particle("phi")?)? {
///     LineForm::Mass => None,
///     LineForm::MassAndWidth { propagator, .. } => Some(format!("a width in {propagator}")),
///     LineForm::Other { propagator, denominator } => Some(format!("{denominator} in {propagator}")),
///     LineForm::Missing => Some("no propagator".to_owned()),
/// };
/// assert_eq!(refused, None);
/// # Ok::<(), feynkit_model::ModelError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LineForm {
    /// `P^2 - M^2` with the mass of the particle, [`Particle::symbolic_mass`].
    Mass,
    /// `P^2 - M^2 + i*M*Gamma` with the mass and the width of the particle. A width that is exactly zero gives
    /// [`LineForm::Mass`]; one whose value is zero can change and counts here.
    MassAndWidth {
        /// The name of the propagator.
        propagator: String,
        /// The denominator as a model file writes it.
        denominator: String,
    },
    /// Another denominator.
    Other {
        /// The name of the propagator.
        propagator: String,
        /// The denominator as a model file writes it.
        denominator: String,
    },
    /// No propagator, neither one of the particle nor one of its antiparticle.
    Missing,
}

impl Model {
    /// The form of the denominator that the file gives the line of `particle`, by its own propagator or by the one of
    /// its antiparticle ([`Model::particle_propagator`]).
    ///
    /// The line of a particle is the line of its antiparticle running backwards. If the file gives the two different
    /// forms, both have the later one in the list of [`LineForm`], which then names the propagator that states it.
    ///
    /// The momentum may be written as [`Propagator::has_squared_mass`] says, and `Mass(id)` and `Width(id)` are the mass
    /// and the width of the particle, as UFO models write them, unless the file declares a function of this name. A mass
    /// is compared by the name of its parameter.
    ///
    /// `particle` has to be one of this model, which is not checked: its mass, its width and its propagator are looked up
    /// by their places here.
    ///
    /// # Errors
    ///
    /// A [`ModelError`] if a place does not exist.
    ///
    /// # Examples
    ///
    /// See [`LineForm`].
    pub fn line_form(&self, particle: &Particle) -> Result<LineForm, ModelError> {
        let entry = |particle| -> Result<Option<&Propagator>, ModelError> {
            let id = self.particle_propagator(particle)?.map(|(id, _)| id);
            id.map(|id| self.propagator_by_id(id)).transpose()
        };
        let antiparticle = self.antiparticle(particle)?;
        let (Some(own), Some(other)) = (entry(particle)?, entry(antiparticle)?) else {
            return Ok(LineForm::Missing);
        };
        let form = self.stated_form(particle, own)?;
        // The two masses are equal in every model.
        let is_same = own.denominator == other.denominator && particle.width == antiparticle.width;
        if is_same || matches!(form, LineForm::Other { .. }) {
            return Ok(form);
        }
        Ok(match (form, self.stated_form(antiparticle, other)?) {
            (LineForm::Mass, worse) | (_, worse @ LineForm::Other { .. }) => worse,
            (form, _) => form,
        })
    }

    /// The form of the denominator of `propagator` for the mass and the width of `particle`.
    fn stated_form(
        &self,
        particle: &Particle,
        propagator: &Propagator,
    ) -> Result<LineForm, ModelError> {
        let mut mass = particle.symbolic_mass(self);
        let width = particle.symbolic_width(self);
        let mut own = propagator.denominator.replace_map(|part, _, out| {
            if let AtomView::Fun(function) = part
                && function.get_nargs() == 1
                && is_own_line(function.get(0))
            {
                // By name: a symbol made here would keep a later parameter of this name from its label.
                match function.get_symbol().get_name() {
                    "UFO::Mass" if !self.declares_function("Mass") => **out = mass.clone(),
                    "UFO::Width" if !self.declares_function("Width") => **out = width.clone(),
                    _ => {}
                }
            }
        });
        let width_name = symbol!(&format!(
            "UFO::{}",
            self.parameter_by_id(particle.width)?.name
        ));
        if own.contains_symbol(width_name) && self.is_always_zero(width_name) {
            own = own.replace(width_name).with(Atom::Zero);
            // The mass can be the same parameter.
            mass = mass.replace(width_name).with(Atom::Zero);
        }
        let squared_mass = mass.pow(2);
        let has = |squared: &Atom| same_denominator(&own, &standard_denominator(squared));
        if has(&squared_mass) {
            return Ok(LineForm::Mass);
        }
        let with_width = has(&(squared_mass - Atom::i() * mass * width));
        let denominator = export_expression(&propagator.denominator);
        let propagator = propagator.name.clone();
        Ok(if with_width {
            LineForm::MassAndWidth {
                propagator,
                denominator,
            }
        } else {
            LineForm::Other {
                propagator,
                denominator,
            }
        })
    }

    /// Whether the definitions of the parameters make this one zero, whatever values the others have.
    fn is_always_zero(&self, parameter: Symbol) -> bool {
        // Cyclic definitions, which cannot be expanded, prove nothing.
        let value = self.expand_parameters(&Atom::var(parameter));
        value.is_ok_and(|value| {
            let value = value.replace(symbol!("UFO::ZERO")).with(Atom::Zero);
            value.is_zero()
        })
    }
}

impl Propagator {
    /// Whether the denominator is `P^2 - squared_mass`, with the parameter `ZERO` as zero.
    ///
    /// `P^2` is the square of the momentum `P`, or of `P` with one index: a whole number other than 0, `idx(1,1)` or
    /// `dummy(1)` with any positive numbers. As UFO models write it, the line may stand behind the index,
    /// `P(dummy(1),idx(1,1))` or `P('mu',id)`. Two factors with different indices are no square, but `P`, `P(1)` and
    /// `P(idx(1,1))` are the same.
    ///
    /// This compares with the given mass and not with that of a particle, for which see [`Model::line_form`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::Model;
    /// use symbolica::atom::{Atom, AtomCore};
    ///
    /// let model = Model::phi4();
    /// let mass = model.particle("phi")?.symbolic_mass(&model);
    /// let line = model.propagator("phi_prop")?;
    /// assert!(line.has_squared_mass(&mass.pow(2)));
    /// assert!(!line.has_squared_mass(&Atom::Zero));
    /// # Ok::<(), feynkit_model::ModelError>(())
    /// ```
    #[must_use]
    pub fn has_squared_mass(&self, squared_mass: &Atom) -> bool {
        same_denominator(&self.denominator, &standard_denominator(squared_mass))
    }
}

/// Whether two denominators are equal, with the square of the momentum the same in every way to write it, and with the
/// parameter `ZERO` as zero. Higher powers of the momentum are compared as they are written.
pub(super) fn same_denominator(left: &Atom, right: &Atom) -> bool {
    // The bare `P` stands for every way to write the momentum: no parameter can have this name.
    let name = symbol!("UFO::P");
    let momentum = Atom::var(name);
    let square = momentum.pow(2);
    let two = Atom::num(2);
    let literal = |from: Atom, to: &Atom| Replacement::new(Pattern::Literal(from), to.clone());
    let same = [
        literal(function!(name, 1), &momentum),
        literal(
            function!(name, function!(symbol!("UFO::idx"), 1, 1)),
            &momentum,
        ),
        literal(Atom::var(symbol!("UFO::ZERO")), &Atom::Zero),
    ];
    let expanded = |denominator: &Atom| {
        // expanded first, so that a product of two linear factors shows its squares too
        let denominator = denominator.replace_multiple(&same).expand();
        denominator.replace_map(|part, _, out| {
            if let AtomView::Pow(power) = part {
                let (base, exponent) = power.get_base_exp();
                if exponent == two.as_view() && is_momentum(base) {
                    **out = square.clone();
                }
            }
        })
    };
    (expanded(left) - expanded(right)).expand().is_zero()
}

/// The momentum of the line, see [`Propagator::has_squared_mass`].
fn is_momentum(part: AtomView<'_>) -> bool {
    let momentum = symbol!("UFO::P");
    match part {
        AtomView::Var(name) => name.get_symbol() == momentum,
        AtomView::Fun(function) if function.get_symbol() == momentum => {
            let arguments: Vec<_> = function.iter().collect();
            match arguments[..] {
                [index] => is_index(index),
                [index, line] => (is_index(index) || is_quoted(index)) && is_own_line(line),
                _ => false,
            }
        }
        _ => false,
    }
}

/// A whole number other than 0, or `idx(n,m)` or `dummy(n)` with positive numbers. `P(0)` can be the energy.
fn is_index(part: AtomView<'_>) -> bool {
    let AtomView::Fun(function) = part else {
        return i64::try_from(part).is_ok_and(|number| number != 0);
    };
    let head = function.get_symbol();
    let arguments = function.get_nargs();
    ((head == symbol!("UFO::idx") && arguments == 2)
        || (head == symbol!("UFO::dummy") && arguments == 1))
        && (function.iter()).all(|part| i64::try_from(part).is_ok_and(|number| number > 0))
}

/// A name in quotation marks, as `'mu'` in the propagators of a UFO model.
fn is_quoted(part: AtomView<'_>) -> bool {
    matches!(part, AtomView::Var(name)
        if name.get_symbol().get_stripped_name().starts_with('\''))
}

/// The line itself among the arguments of a UFO function: the name `id`, or the particle number 1.
fn is_own_line(part: AtomView<'_>) -> bool {
    match part {
        AtomView::Var(name) => name.get_symbol() == symbol!("UFO::id"),
        AtomView::Fun(function) => {
            function.get_symbol() == symbol!("UFO::idx")
                && function
                    .iter()
                    .all(|number| number == Atom::one().as_view())
                && function.get_nargs() == 2
        }
        _ => part == Atom::one().as_view(),
    }
}
