//! Python keyword conversion for the shared tensor-algebra scheduler.
use crate::{metadata::SpensoRepresentationName, structure::SpensoRepresentation};
use idenso::{
    color::ColorSimplifySettings,
    dirac::{BmhvSpaces, GammaChainOrdering, GammaOutput, GammaScheme, GammaSimplifySettings},
    epsilon::EpsilonConvention,
    tensor::simplification::{AlgebraContraction, AlgebraSettings},
};
use pyo3::{exceptions::PyValueError, prelude::*};
use spenso::structure::representation::LibraryRep;
use symbolica::{
    api::python::PythonExpression,
    atom::{AtomView, Symbol},
};

pub(crate) fn single_symbol(value: &PythonExpression, keyword: &str) -> PyResult<Symbol> {
    match value.expr.as_view() {
        AtomView::Var(variable) => Ok(variable.get_symbol()),
        _ => Err(PyValueError::new_err(format!(
            "{keyword} must be a single symbol"
        ))),
    }
}

pub(crate) fn bmhv_spaces_from_args(
    dimension: &PythonExpression,
    hat_dimension: &PythonExpression,
    dimension_name: &str,
    hat_dimension_name: &str,
) -> PyResult<BmhvSpaces> {
    BmhvSpaces::new(
        single_symbol(dimension, dimension_name)?,
        single_symbol(hat_dimension, hat_dimension_name)?,
    )
    .map_err(|error| PyValueError::new_err(error.to_string()))
}

fn gamma_scheme_settings(
    gamma_scheme: Option<&str>,
    bmhv_dimension: Option<&PythonExpression>,
    bmhv_hat_dimension: Option<&PythonExpression>,
    bmhv_four_dimensional_present: bool,
) -> PyResult<Option<GammaScheme>> {
    let reject_bmhv_keywords = || -> PyResult<()> {
        if bmhv_dimension.is_some() || bmhv_hat_dimension.is_some() {
            return Err(PyValueError::new_err(
                "bmhv_dimension and bmhv_hat_dimension require gamma_scheme='bmhv'",
            ));
        }
        if bmhv_four_dimensional_present {
            return Err(PyValueError::new_err(
                "bmhv_four_dimensional requires gamma_scheme='bmhv'",
            ));
        }
        Ok(())
    };
    if gamma_scheme == Some("bmhv") {
        return match (bmhv_dimension, bmhv_hat_dimension) {
            (Some(full), Some(hat)) => {
                bmhv_spaces_from_args(full, hat, "bmhv_dimension", "bmhv_hat_dimension")
                    .map(|spaces| Some(GammaScheme::Bmhv(spaces)))
            }
            _ => Err(PyValueError::new_err(
                "gamma_scheme='bmhv' requires bmhv_dimension and bmhv_hat_dimension",
            )),
        };
    }
    reject_bmhv_keywords()?;
    match gamma_scheme {
        None => Ok(None),
        Some("four_dimensional") => Ok(Some(GammaScheme::FourDimensional)),
        Some("anticommuting_gamma5_pairs") => Ok(Some(GammaScheme::AnticommutingGamma5Pairs)),
        Some("ndr") => Ok(Some(GammaScheme::Ndr)),
        Some("larin") => Ok(Some(GammaScheme::Larin)),
        Some("kks") => Ok(Some(GammaScheme::Kks)),
        Some(_) => Err(PyValueError::new_err(
            "gamma_scheme must be 'four_dimensional', 'anticommuting_gamma5_pairs', 'bmhv', 'ndr', 'larin', or 'kks'",
        )),
    }
}

pub(crate) fn epsilon_convention_from_str(
    value: Option<&str>,
) -> PyResult<Option<EpsilonConvention>> {
    match value {
        None => Ok(None),
        Some("imaginary_minus") => Ok(Some(EpsilonConvention::ImaginaryMinus)),
        Some("imaginary_plus") => Ok(Some(EpsilonConvention::ImaginaryPlus)),
        Some("real_plus") => Ok(Some(EpsilonConvention::RealPlus)),
        Some("real_minus") => Ok(Some(EpsilonConvention::RealMinus)),
        Some(_) => Err(PyValueError::new_err(
            "epsilon_convention must be 'imaginary_minus', 'imaginary_plus', 'real_plus', or 'real_minus'",
        )),
    }
}

pub(crate) fn contraction_representations(
    values: Option<Vec<Bound<'_, PyAny>>>,
) -> PyResult<Option<Vec<LibraryRep>>> {
    values
        .map(|values| {
            values
                .into_iter()
                .map(|value| {
                    if let Ok(value) = value.extract::<PyRef<'_, SpensoRepresentation>>() {
                        Ok(value.representation.rep)
                    } else {
                        Ok(value.extract::<PyRef<'_, SpensoRepresentationName>>()?.rep)
                    }
                })
                .collect()
        })
        .transpose()
}

// Optional family keywords distinguish omission from an explicitly supplied default.
// Only this Python boundary translates names; native settings own all semantics.
#[allow(clippy::too_many_arguments)]
pub(crate) fn algebra_settings(
    gamma: bool,
    color: bool,
    epsilon: bool,
    contract: &str,
    representations: Option<Vec<Bound<'_, PyAny>>>,
    collect_coefficients: bool,
    collect_factors: bool,
    gamma_output: Option<&str>,
    gamma_ordering: Option<&str>,
    gamma_evaluate_traces: Option<bool>,
    gamma0: Option<bool>,
    gamma_conjugate: Option<bool>,
    gamma_expand_three_gamma_epsilon: Option<bool>,
    gamma_scheme: Option<&str>,
    bmhv_dimension: Option<&PythonExpression>,
    bmhv_hat_dimension: Option<&PythonExpression>,
    bmhv_four_dimensional_present: bool,
    color_evaluate_traces: Option<bool>,
    color_expand_fierz: Option<bool>,
    color_substitute_cof_dimension_invariants: Option<bool>,
    epsilon_convention: Option<&str>,
    max_steps_per_domain: Option<usize>,
) -> PyResult<AlgebraSettings> {
    let representations = contraction_representations(representations)?;
    let contract = match (contract, representations) {
        ("fully", None) => AlgebraContraction::Fully,
        ("minimal", None) => AlgebraContraction::Minimal,
        ("dots", None) => AlgebraContraction::Dots,
        ("none", None) => AlgebraContraction::None,
        ("selected", Some(representations)) => AlgebraContraction::Selected(representations),
        ("selected", None) => {
            return Err(PyValueError::new_err(
                "contract='selected' requires representations (an empty list permits no additional contractions)",
            ));
        }
        ("fully" | "minimal" | "dots" | "none", Some(_)) => {
            return Err(PyValueError::new_err(
                "representations requires contract='selected'",
            ));
        }
        _ => {
            return Err(PyValueError::new_err(
                "contract must be 'fully', 'minimal', 'dots', 'selected', or 'none'",
            ));
        }
    };
    for (enabled, options) in [
        (
            gamma,
            vec![
                ("gamma_output", gamma_output.is_some()),
                ("gamma_ordering", gamma_ordering.is_some()),
                ("gamma_evaluate_traces", gamma_evaluate_traces.is_some()),
                ("gamma0", gamma0.is_some()),
                ("gamma_conjugate", gamma_conjugate.is_some()),
                (
                    "gamma_expand_three_gamma_epsilon",
                    gamma_expand_three_gamma_epsilon.is_some(),
                ),
                ("gamma_scheme", gamma_scheme.is_some()),
                ("bmhv_dimension", bmhv_dimension.is_some()),
                ("bmhv_hat_dimension", bmhv_hat_dimension.is_some()),
                ("bmhv_four_dimensional", bmhv_four_dimensional_present),
            ],
        ),
        (
            color,
            vec![
                ("color_evaluate_traces", color_evaluate_traces.is_some()),
                ("color_expand_fierz", color_expand_fierz.is_some()),
                (
                    "color_substitute_cof_dimension_invariants",
                    color_substitute_cof_dimension_invariants.is_some(),
                ),
            ],
        ),
    ] {
        if !enabled {
            for (name, supplied) in options {
                if supplied {
                    let family = if name.starts_with("color_") {
                        "color"
                    } else {
                        "gamma"
                    };
                    return Err(PyValueError::new_err(format!(
                        "{name} requires {family}=True"
                    )));
                }
            }
        }
    }
    if epsilon_convention.is_some() && !gamma && !epsilon {
        return Err(PyValueError::new_err(
            "epsilon_convention requires gamma=True or epsilon=True",
        ));
    }
    let epsilon_convention = epsilon_convention_from_str(epsilon_convention)?.unwrap_or_default();
    let mut gamma_settings = GammaSimplifySettings::default();
    if let Some(output) = gamma_output {
        gamma_settings.output = match output {
            "reduced" => GammaOutput::Reduced,
            "chains" => GammaOutput::Chains,
            _ => {
                return Err(PyValueError::new_err(
                    "gamma_output must be 'reduced' or 'chains'",
                ));
            }
        };
    }
    if let Some(ordering) = gamma_ordering {
        gamma_settings.chain_ordering = match ordering {
            "repeated_pairs" => GammaChainOrdering::RepeatedPairs,
            "canonical" => GammaChainOrdering::Canonical,
            _ => {
                return Err(PyValueError::new_err(
                    "gamma_ordering must be 'repeated_pairs' or 'canonical'",
                ));
            }
        };
    }
    if let Some(value) = gamma_evaluate_traces {
        gamma_settings.evaluate_traces = value;
    }
    if let Some(value) = gamma0 {
        gamma_settings.gamma0 = value;
    }
    if let Some(value) = gamma_conjugate {
        gamma_settings.conjugate = value;
    }
    if let Some(value) = gamma_expand_three_gamma_epsilon {
        gamma_settings.expand_three_gamma_epsilon = value;
    }
    if let Some(scheme) = gamma_scheme_settings(
        gamma_scheme,
        bmhv_dimension,
        bmhv_hat_dimension,
        bmhv_four_dimensional_present,
    )? {
        gamma_settings.scheme = scheme;
    }
    let mut color_settings = ColorSimplifySettings::default();
    if let Some(value) = color_evaluate_traces {
        color_settings.evaluate_traces = value;
    }
    if let Some(value) = color_expand_fierz {
        color_settings.expand_cross_chain_fierz = value;
    }
    if let Some(value) = color_substitute_cof_dimension_invariants {
        color_settings.substitute_cof_dimension_invariants = value;
    }
    Ok(AlgebraSettings {
        gamma: gamma.then_some(gamma_settings),
        color: color.then_some(color_settings),
        epsilon,
        epsilon_convention,
        contract,
        collect_coefficients,
        collect_factors,
        expand_scalar_spectators: false,
        max_passes: max_steps_per_domain,
    })
}

/// Completion of a tensor reduction under its selected settings.
///
/// Complete means no eligible work remains. Deferred means exact eligible work
/// remains for another operation. Capped means an explicitly requested work limit
/// stopped processing. A partial result still represents the exact original tensor;
/// completion is relative to the requested operations, not every possible identity.
///
/// Examples
/// --------
/// >>> from symbolica.community.tensor import TensorExpression, ReductionStatus
/// >>> result = TensorExpression(3).contract()
/// >>> result.reduction_status == ReductionStatus.Complete
/// True
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass_enum)]
#[pyclass(
    frozen,
    from_py_object,
    eq,
    eq_int,
    name = "ReductionStatus",
    module = "symbolica.community.tensor"
)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PyReductionStatus {
    /// No eligible work remains under the requested settings.
    Complete,
    /// Exact eligible work remains for a subsequent operation.
    Deferred,
    /// An explicit work limit stopped processing; the remaining expression is exact.
    Capped,
}

impl From<idenso::tensor::simplification::ReductionStatus> for PyReductionStatus {
    fn from(status: idenso::tensor::simplification::ReductionStatus) -> Self {
        use idenso::tensor::simplification::ReductionStatus;
        match status {
            ReductionStatus::Complete => Self::Complete,
            ReductionStatus::Deferred => Self::Deferred,
            ReductionStatus::Capped => Self::Capped,
        }
    }
}
