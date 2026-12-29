//! Which denominator a model file gives the line of a particle, compared with the one that the mass of the particle
//! asks for, and which part of its numerator is not calculated with. This is the only place for both questions.

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    symbol,
};

use super::{Model, Particle, Propagator, export_expression};
use crate::ModelError;

/// The form of the denominator that a model file gives the line of a particle, see [`Model::line_form`].
///
/// Only the denominator of the file is read: a further factor `1/P^2` in the numerator of the propagator is not seen here.
/// For the numerator see [`Model::unread_in_numerator`].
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
///     LineForm::MassAndWidth => Some("a width".to_owned()),
///     LineForm::Other { propagator, denominator } => Some(format!("{denominator} in {propagator}")),
///     LineForm::Missing => Some("no propagator".to_owned()),
/// };
/// assert_eq!(refused, None);
/// # Ok::<(), feynkit_model::ModelError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LineForm {
    /// `P^2 - M^2` with the squared mass of the particle, [`Particle::symbolic_mass_squared`].
    Mass,
    /// `P^2 - M^2 + i*M*Gamma` with the mass and the width of the particle.
    MassAndWidth,
    /// Another denominator.
    Other {
        /// The name of the propagator.
        propagator: String,
        /// The denominator as a model file writes it. If it holds a parameter with the name `P`, the reason of the
        /// refusal follows: this is the name of the momentum.
        denominator: String,
    },
    /// No propagator, neither one of the particle nor one of its antiparticle.
    Missing,
}

/// A part of the numerator of a line that is not calculated with, see [`Model::unread_in_numerator`].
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
    /// The form of the denominator that the file gives the line of `particle`, by its own propagator or by the one of
    /// its antiparticle ([`Model::particle_propagator`]).
    ///
    /// The momentum may be written as [`Propagator::has_squared_mass`] says, and `Mass(id)` and `Width(id)` are the mass
    /// and the width of the particle, as UFO models write them. A mass is compared by the name of its parameter. A
    /// parameter with the name `P` in the denominator is another form, also as the mass or the width of the particle.
    ///
    /// `particle` has to be one of this model, which is not checked.
    ///
    /// # Errors
    ///
    /// A [`ModelError`] if the model has no antiparticle, propagator or parameter that the particle names.
    ///
    /// # Examples
    ///
    /// See [`LineForm`].
    pub fn line_form(&self, particle: &Particle) -> Result<LineForm, ModelError> {
        let Some((id, _)) = self.particle_propagator(particle)? else {
            return Ok(LineForm::Missing);
        };
        let propagator = self.propagator_by_id(id)?;
        let mass = particle.symbolic_mass(self);
        let width = &self.parameter_by_id(particle.width)?.name;
        let width = Atom::var(symbol!(format!("UFO::{width}")));
        let own = propagator.denominator.replace_map(|part, _, out| {
            if let AtomView::Fun(function) = part
                && function.get_nargs() == 1
                && is_own_line(function.get(0))
            {
                if function.get_symbol() == symbol!("UFO::Mass") {
                    **out = mass.clone();
                } else if function.get_symbol() == symbol!("UFO::Width") {
                    **out = width.clone();
                }
            }
        });
        let line = Propagator {
            denominator: own,
            ..propagator.clone()
        };
        let squared_mass = particle.symbolic_mass_squared(self);
        // The comparison writes the momentum as the variable `P` too, and `2*P(1)^2-P^2` would count as `P^2`.
        let momentum = symbol!("UFO::P");
        let two_meanings = holds_variable(&line.denominator, momentum)
            && self
                .parameters()
                .iter()
                .any(|parameter| symbol!(format!("UFO::{}", parameter.name)) == momentum);
        Ok(if two_meanings {
            LineForm::Other {
                propagator: propagator.name.clone(),
                denominator: format!(
                    "{}, which holds a parameter with the name P of the momentum,",
                    export_expression(&propagator.denominator)
                ),
            }
        } else if line.has_squared_mass(&squared_mass) {
            LineForm::Mass
        } else if line.has_squared_mass(&(squared_mass - Atom::i() * mass * width)) {
            LineForm::MassAndWidth
        } else {
            LineForm::Other {
                propagator: propagator.name.clone(),
                denominator: export_expression(&propagator.denominator),
            }
        })
    }

    /// The first part of the numerator of the line of `particle` that is not calculated with:
    ///
    /// - `Mass(id)` and `Width(id)`: nothing puts in the mass or the width of the particle, so that they would stay as
    ///   unknown functions. Write the name of the parameter.
    /// - `P(mu,k)` and `PSlash(i,j,k)`: they are the momentum that comes in at the end `k` of the line, which for the
    ///   first end is minus the momentum of the line. The second end would be right and is named too, because UFO gives
    ///   a leg number in a propagator no meaning. Write `P(mu)` and `PSlash(i,j)`.
    ///
    /// The forms are found by these names in the namespace `UFO`, in which a model file is read. A file that writes
    /// another namespace before such a name is not covered.
    ///
    /// The loader of UFO models writes none of these forms for the lines that it makes itself. They come from the
    /// `propagators.py` of a model, or from a file written by hand. Such a file can be loaded; the calculations that ask
    /// for [`Model::line_form`] ask this too and refuse the line. Vertex rules are not looked at: there `P(mu,k)` is the
    /// momentum that comes in along the leg `k`.
    ///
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
        let heads = [
            (symbol!("UFO::Mass"), None),
            (symbol!("UFO::Width"), None),
            (symbol!("UFO::P"), Some(2)),
            (symbol!("UFO::PSlash"), Some(3)),
        ];
        let mut part = None;
        propagator.numerator.visitor(&mut |value| {
            if part.is_none()
                && let AtomView::Fun(function) = value
                && heads.iter().any(|(head, arguments)| {
                    function.get_symbol() == *head
                        && arguments.is_none_or(|count| function.get_nargs() == count)
                })
            {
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
}

impl Propagator {
    /// Whether the denominator is `P^2 - squared_mass`, with the parameter `ZERO` as zero.
    ///
    /// `P^2` is the square of the momentum `P`, or of `P` with one index: a whole number, `idx(1,1)` or `dummy(1)` with
    /// any whole numbers. As UFO models write it, the line may stand behind the index, `P(dummy(1),idx(1,1))` or
    /// `P('mu',id)`. Two factors with different indices are no square.
    ///
    /// This compares with the given mass and not with that of a particle, for which see [`Model::line_form`]. The answer
    /// is no if the given mass holds `P`, the name of the momentum, and for a denominator with
    /// `feynkit_model::line_momentum`, the name that this comparison uses itself.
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
        let (momentum, square_of) = (symbol!("UFO::P"), line_momentum());
        if squared_mass.contains_symbol(momentum)
            || squared_mass.contains_symbol(square_of)
            || self.denominator.contains_symbol(square_of)
        {
            return false;
        }
        same_denominator(
            &self.denominator,
            &(Atom::var(momentum).pow(2) - squared_mass),
        )
    }
}

/// The name that stands for the momentum of the line while two denominators are compared.
fn line_momentum() -> Symbol {
    symbol!("feynkit_model::line_momentum")
}

/// Whether the variable `name` stands in `value`. A function of this name is none.
fn holds_variable(value: &Atom, name: Symbol) -> bool {
    let mut found = false;
    value.visitor(&mut |part| {
        found |= matches!(part, AtomView::Var(variable) if variable.get_symbol() == name);
        !found
    });
    found
}

/// Whether two denominators are equal, with the square of the momentum the same in every way to write it, and with the
/// parameter `ZERO` as zero.
fn same_denominator(left: &Atom, right: &Atom) -> bool {
    let square = Atom::var(line_momentum()).pow(2);
    let two = Atom::num(2);
    let expanded = |denominator: &Atom| {
        // expanded first, so that a product of two linear factors shows its squares too
        let denominator = denominator
            .replace(symbol!("UFO::ZERO"))
            .with(Atom::Zero)
            .expand();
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

/// A whole number, or `idx(n,m)` or `dummy(n)` with whole numbers.
fn is_index(part: AtomView<'_>) -> bool {
    let whole = |part: AtomView<'_>| i64::try_from(part).is_ok();
    let AtomView::Fun(function) = part else {
        return whole(part);
    };
    let head = function.get_symbol();
    let arguments = function.get_nargs();
    ((head == symbol!("UFO::idx") && arguments == 2)
        || (head == symbol!("UFO::dummy") && arguments == 1))
        && function.iter().all(whole)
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
