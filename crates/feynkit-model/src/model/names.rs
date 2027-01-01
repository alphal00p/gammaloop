//! Names in a model file that other code reads as something else than the file means.

use symbolica::atom::{Atom, AtomCore};
use symbolica::id::Replacement;
use symbolica::{function, symbol};

use super::{Model, ModelDefinition, Parameter, ParameterNature, UFO_P};
use crate::{EntityKind, ModelError, ModelValidationError};

/// The function of UFO for the conjugate.
const CONJUGATE: &str = "complexconjugate";

/// Why an entry of this kind cannot have this name, whatever the model declares.
fn read_elsewhere(kind: EntityKind, name: &str) -> Option<&'static str> {
    match name {
        // A line with the mass `ZERO` has the mass 0, and GammaLoop replaces `ZERO(...)` by 0.
        "ZERO" if kind != EntityKind::Parameter => {
            Some("is that of the parameter that is zero: choose another one")
        }
        // The reader replaces its calls with one argument in parameters and couplings.
        CONJUGATE if kind == EntityKind::FormFactor => {
            Some("is that of the function for the conjugate: choose another one")
        }
        _ => None,
    }
}

/// Refuse the names of couplings, functions, their arguments and form factors that are read as
/// something else.
pub(super) fn validate(definition: &ModelDefinition) -> Result<(), ModelError> {
    use EntityKind::{Coupling, FormFactor, ModelFunction};
    let couplings = (definition.couplings.iter()).map(|it| (Coupling, &it.name, &it.name));
    let functions = definition.functions.iter().flat_map(|function| {
        let names = std::iter::once(&function.name).chain(&function.arguments);
        names.map(|name| (ModelFunction, &function.name, name))
    });
    let form_factors = (definition.form_factors.iter()).map(|it| (FormFactor, &it.name, &it.name));
    for (kind, entry, target) in couplings.chain(functions).chain(form_factors) {
        if let Some(reason) = read_elsewhere(kind, Model::bare_name(target)) {
            return Err(ModelValidationError::DeclaredName {
                kind,
                name: entry.clone(),
                target: target.clone(),
                reason,
            }
            .into());
        }
    }
    Ok(())
}

/// `ZERO` is read as 0, and its value is not used. A parameter with this name has to be zero, if the
/// other parameters that are zero are replaced by 0.
pub(super) fn validate_zero(
    parameter: &Parameter,
    replacements: &[Replacement],
) -> Result<(), ModelError> {
    let expression =
        (parameter.expression.as_ref()).filter(|_| parameter.nature == ParameterNature::Internal);
    let is_zero = match (expression, parameter.value) {
        (Some(expression), _) => expression.replace_multiple(replacements).is_zero(),
        (None, Some(value)) => value.re == 0.0 && value.im == 0.0,
        (None, None) => true,
    };
    if is_zero {
        return Ok(());
    }
    Err(ModelValidationError::DeclaredName {
        kind: EntityKind::Parameter,
        name: parameter.name.clone(),
        target: parameter.name.clone(),
        reason: "is read as 0: set its `value` to 0 and its `expression` to 0 or null, or choose \
                 another one",
    }
    .into())
}

/// A parameter `P` cannot stand where `P` is the momentum of a propagator: in a numerator in
/// `Slash(P)`, and in a denominator anywhere, because grouping puts this symbol in the place of
/// `P(...)`. With the mass `P`, the denominator `P^2-P^2` is already zero here.
pub(super) fn validate_momentum(
    propagator: &str,
    field: &'static str,
    expression: &Atom,
) -> Result<(), ModelError> {
    let momentum = Atom::var(*UFO_P);
    let is_momentum = match field {
        "numerator" => expression.contains(function!(symbol!("UFO::Slash"), momentum)),
        _ => expression.is_zero() || expression.contains(momentum),
    };
    if !is_momentum {
        return Ok(());
    }
    Err(ModelValidationError::MisplacedName {
        kind: EntityKind::Propagator,
        name: propagator.to_owned(),
        field,
        target: "P".to_owned(),
        reason: "a propagator has its momentum in this name: rename the parameter",
    }
    .into())
}
