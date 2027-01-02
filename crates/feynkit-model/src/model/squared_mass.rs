//! A particle that is given by its squared mass.
//!
//! `"mass": "ZERO", "mass_squared": "X"` states the denominator `P^2 - X`. A line of a model has
//! a mass and not a square, so the constructor defines the internal parameter
//! `sqrt_X = X^(1/2)` and makes it the ordinary mass. Nothing after the constructor knows the key.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::symbol;

use super::{
    ModelDefinition, ParameterDefinition, ParameterNature, ParameterType, ParticleDefinition,
    Propagator, standard_denominator,
};
use crate::{ComplexValue, EntityKind, ModelError, ModelValidationError};

fn refusal(particle: &str, squared: &str, reason: String) -> ModelError {
    ModelValidationError::SquaredMass {
        particle: particle.to_owned(),
        squared: squared.to_owned(),
        reason,
    }
    .into()
}

/// The name of the parameter `squared^(1/2)`.
pub(super) fn root(squared: &str) -> String {
    format!("sqrt_{squared}")
}

/// The key of a particle. `null` makes no statement.
fn stated(particle: &ParticleDefinition) -> Option<&String> {
    particle.mass_squared.as_ref()?.as_ref()
}

/// Turn the key of every particle into an ordinary mass, and return the squared mass by the name
/// of the particle. Particles with the same squared mass share one parameter.
///
/// The new expression is text. A symbol of `X` made here would exist before the labels of the
/// parameters are registered, and would stay without its label.
pub(super) fn define_masses(
    definition: &mut ModelDefinition,
) -> Result<BTreeMap<String, String>, ModelError> {
    let mut masses = BTreeMap::new();
    let stating = (definition.particles.iter())
        .filter_map(|particle| Some((particle, stated(particle)?)))
        .collect::<Vec<_>>();
    if stating.is_empty() {
        return Ok(masses);
    }
    let parameters = (definition.parameters.iter())
        .map(|parameter| (&parameter.name, parameter))
        .collect::<HashMap<_, _>>();
    let particles = (definition.particles.iter())
        .map(|particle| (&particle.name, particle))
        .collect::<HashMap<_, _>>();
    let mut squares = BTreeSet::new();
    let mut roots = Vec::new();
    for (particle, squared) in stating {
        let refuse = |reason| Err(refusal(&particle.name, squared, reason));
        let parameter = |field, name: &String| {
            (parameters.get(name)).ok_or_else(|| ModelValidationError::UnknownReference {
                kind: EntityKind::Particle,
                name: particle.name.clone(),
                field,
                target_kind: EntityKind::Parameter,
                target: name.clone(),
            })
        };
        parameter("mass", &particle.mass)?;
        if particle.mass != "ZERO" {
            return refuse(format!("needs `mass` ZERO, not '{}'", particle.mass));
        }
        if squares.insert(squared) {
            let square = parameter("mass_squared", squared)?;
            match define_root(definition, square) {
                Ok(root) => roots.push(root),
                Err(reason) => return refuse(reason),
            }
        }
        if particle.spin % 2 == 0 {
            return refuse("is a fermion, whose numerator contains the mass itself".to_owned());
        }
        let antiparticle = particles.get(&particle.antiname);
        if let Some(antiparticle) = antiparticle.filter(|other| stated(other) != Some(squared)) {
            return refuse(format!(
                "has the antiparticle '{}' with another statement about its mass",
                antiparticle.name
            ));
        }
        masses.insert(particle.name.clone(), squared.clone());
    }
    for particle in &definition.particles {
        let width = Some(&particle.width);
        let names = [
            Some(&particle.mass),
            width,
            particle.chemical_potential.as_ref(),
        ];
        let is_used = |squared: &&&String| names.contains(&Some(&root(squared)));
        if let Some(squared) = squares.iter().find(is_used) {
            return Err(undefined(EntityKind::Particle, &particle.name, squared));
        }
    }
    definition.parameters.append(&mut roots);
    for particle in &mut definition.particles {
        if let Some(squared) = masses.get(&particle.name) {
            particle.mass = root(squared);
        }
    }
    Ok(masses)
}

/// The parameter `square^(1/2)`, or the reason why `square` cannot be a squared mass.
fn define_root(
    definition: &ModelDefinition,
    square: &ParameterDefinition,
) -> Result<ParameterDefinition, String> {
    let squared = &square.name;
    if squared == "ZERO" {
        return Err("is massless: state `mass` ZERO alone".to_owned());
    }
    if square.parameter_type != ParameterType::Real {
        return Err("needs a parameter of the type real".to_owned());
    }
    if let Some(value) = square.value.filter(|value| value.im != 0.0) {
        return Err(format!("needs a real value, not {value}"));
    }
    let name = root(squared);
    if let Some(kind) = owner(definition, &name) {
        return Err(format!(
            "needs the name '{name}' for its mass, which is the name of a {kind}"
        ));
    }
    Ok(ParameterDefinition {
        name,
        texname: None,
        typstname: None,
        mathmlname: None,
        lhablock: None,
        lhacode: None,
        nature: ParameterNature::Internal,
        // The propagators contain only even powers of the root, which are real for every sign of
        // `square`. A complex type would leave its conjugate in every adjoint.
        parameter_type: ParameterType::Real,
        value: square.value.map(|square| principal_root(square.re)),
        expression: Some(format!("UFO::{squared}^(1/2)")),
    })
}

/// The refusal of the name of a mass from [`define_masses`], which the definition does not define.
pub(super) fn undefined(kind: EntityKind, name: &str, squared: &str) -> ModelError {
    ModelValidationError::UndefinedMass {
        kind,
        name: name.to_owned(),
        mass: root(squared),
        squared: squared.to_owned(),
    }
    .into()
}

/// The symbols of the masses from [`define_masses`], each with the name of its square. The labels
/// of the parameters must be registered before.
pub(super) fn symbols(masses: &BTreeMap<String, String>) -> BTreeMap<&str, Symbol> {
    (masses.values())
        .map(|squared| (squared.as_str(), mass_symbol(squared)))
        .collect()
}

fn mass_symbol(squared: &str) -> Symbol {
    symbol!(&format!("UFO::{}", root(squared)))
}

/// The kind of a named object that is a symbol in expressions and has this name.
fn owner(definition: &ModelDefinition, name: &str) -> Option<EntityKind> {
    let parameters = definition.parameters.iter().map(|entry| &entry.name);
    let couplings = definition.couplings.iter().map(|entry| &entry.name);
    let functions = definition.functions.iter().map(|entry| &entry.name);
    let form_factors = definition.form_factors.iter().map(|entry| &entry.name);
    (parameters.map(|other| (other, EntityKind::Parameter)))
        .chain(couplings.map(|other| (other, EntityKind::Coupling)))
        .chain(functions.map(|other| (other, EntityKind::ModelFunction)))
        .chain(form_factors.map(|other| (other, EntityKind::FormFactor)))
        .find(|(other, _)| other.strip_prefix("UFO::").unwrap_or(other) == name)
        .map(|(_, kind)| kind)
}

/// The principal root of a real value.
fn principal_root(square: f64) -> ComplexValue {
    let root = |part: f64| part.abs().sqrt();
    ComplexValue::new(root(square.max(0.0)), root(square.min(0.0)))
}

/// Write the squared mass of `particle` in its propagator as the square of its mass.
pub(super) fn write_with_mass(
    propagator: &mut Propagator,
    particle: &str,
    squared: &str,
) -> Result<(), ModelError> {
    let square = symbol!(&format!("UFO::{squared}"));
    if !propagator.has_squared_mass(&Atom::var(square)) {
        let expected = standard_denominator(&Atom::var(square));
        return Err(refusal(
            particle,
            squared,
            format!(
                "has the propagator '{}' with the denominator '{}' instead of '{expected}'",
                propagator.name, propagator.denominator
            ),
        ));
    }
    let mut is_polynomial = true;
    propagator.numerator.visitor(&mut |atom| {
        if let AtomView::Pow(power) = atom {
            let (base, exponent) = power.get_base_exp();
            is_polynomial &= !base.contains_symbol(square) || i64::try_from(exponent).is_ok();
        }
        is_polynomial
    });
    if !is_polynomial {
        return Err(refusal(
            particle,
            squared,
            format!(
                "has the propagator '{}' whose numerator '{}' contains '{squared}' in a power that is not an integer",
                propagator.name, propagator.numerator
            ),
        ));
    }
    let mass = Atom::var(mass_symbol(squared)).pow(2);
    for part in [&mut propagator.numerator, &mut propagator.denominator] {
        *part = part.replace(Atom::var(square)).with(mass.clone());
    }
    Ok(())
}
