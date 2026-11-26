//! THE LINEAR FORM of the closure entry (lane irlin; lane-nocontract DESIGN
//! "Revision 3"): after the record's contraction (stage a) and tensor
//! reduction (stage b) its value is `Σ_j T_j · S_j`, `T_j` the external
//! tensor structures (carried as placeholders) and `S_j` scalar blocks.
//! A caller that multiplies the value by something linear in the structures
//! (an IR correction: the soft side for the insertion `T_j`) supplies, per
//! structure, the scalar coefficient `C_j` (computed by the caller FIRST,
//! before anything of this record is lowered) and gets `Σ_j C_j · S_j`:
//!
//! - immediate: [`evaluate_validated_closure_linear`], the placeholders kept
//!   through the lowering, reduction, ε expansion and truncation of the
//!   ordinary entry, then `C_j` substituted in the caller's notation;
//! - staged: [`lower_factorized_closure_staged_linear`], `C_j` substituted
//!   into the pattern coefficients BEFORE the lowering, so every captured
//!   block carries its `C_j` (a scalar Laurent series; `D -> 4 - 2ε`).
//!
//! The structures handed to the caller are exactly the ones the ordinary
//! entry substitutes (`to_caller_notation` of each tensor), so with
//! `C_j = T_j` the immediate linear value is the ordinary value.

use symbolica::atom::{Atom, AtomCore, AtomView};

use super::super::{
    ClosureSpec, FactorizedError, FactorizedKind, FactorizedNumerator, Result, ValidatedRecord,
};
use super::{
    ClosureRecordValue, caller_view, closure_settings, evaluate_prepared, lower_staged, prepare,
    vacuum,
};
use crate::{Vakint, VakintSettings};

/// The coefficient of the staged linear entry: `(record index, T_j in the
/// caller's notation) -> C_j`, a scalar; an `Err` refuses the lowering.
pub type StagedCoefficient<'a> = dyn FnMut(usize, &Atom) -> std::result::Result<Atom, String> + 'a;

/// The immediate linear entry for ONE validated closure record times
/// `prefactor` (the checks of [`super::evaluate_validated_closure`]):
/// `coefficient(T_j)` is called once per external structure `T_j` of the
/// record (caller's notation, after stages a and b, before any lowering) and
/// the value returned is `Σ_j C_j S_j` (caller's notation; `vakint_value`
/// the same sum with the blocks in vakint's notation). The structures
/// `T_j` are distinct; a pure number is a structure too (`T_j = 1`). An
/// `Err` of the coefficient is returned as `FactorizedError::Evaluation`
/// naming the record (a caller that needs its own error type keeps it on
/// its side). The result backstop runs on the ordinary value `Σ_j T_j S_j`.
pub fn evaluate_validated_closure_linear(
    vakint: &Vakint,
    settings: &VakintSettings,
    record: &ValidatedRecord,
    prefactor: &Atom,
    coefficient: &mut dyn FnMut(&Atom) -> std::result::Result<Atom, String>,
) -> Result<ClosureRecordValue> {
    // unknown master coefficients: strict refusal once, on the value
    if let Some(_boundary) = crate::public_result_boundary() {
        let inner = crate::unknown_master_coefficients_carried(settings);
        let result = evaluate_validated_closure_linear(vakint, &inner, record, prefactor, coefficient)?;
        vakint
            .refuse_unknown_master_coefficients(settings, &result.vakint_value)
            .map_err(|error| FactorizedError::Evaluation {
                detail: error.to_string(),
            })?;
        return Ok(result);
    }
    let value: &FactorizedNumerator = std::borrow::Borrow::borrow(record);
    let FactorizedKind::Closure(spec) = &value.kind else {
        return Err(FactorizedError::Closure {
            detail: format!("{}: not a closure record (linear entry)", value.label),
        });
    };
    if super::super::is_marked(value) {
        super::super::check_master_modes(settings)?;
    }
    super::super::check_marked_entry(
        value,
        prefactor,
        crate::utils::vakint_macros::vk_symbol!(&settings.epsilon_symbol),
        None,
    )?;
    super::super::check_entry_names(value, prefactor, settings)?;
    super::super::check_data_atoms_catalogue(value, vakint)?;
    linear_record(vakint, settings, value, spec, prefactor, coefficient)
}

/// The body of [`evaluate_validated_closure_linear`] below the entry checks.
fn linear_record(
    vakint: &Vakint,
    settings: &VakintSettings,
    value: &FactorizedNumerator,
    spec: &ClosureSpec,
    prefactor: &Atom,
    coefficient: &mut dyn FnMut(&Atom) -> std::result::Result<Atom, String>,
) -> Result<ClosureRecordValue> {
    let (local, pole_order, returned_terms) = closure_settings(settings, value, spec)?;
    let _key_dump = crate::rustred_evaluation::p_integral::key_dump_context(|| {
        format!(
            "stage=reduce depth={returned_terms} raise={pole_order} terms={} label={} linear=1",
            local.number_of_terms_in_epsilon_expansion, value.label
        )
    });
    let epsilon_symbol = crate::p_integral::stages::settings_symbol(&settings.epsilon_symbol);
    let prepared = prepare(vakint, &local, value, spec, prefactor)?;
    // the coefficients FIRST (the caller's soft side), before any lowering
    let view = caller_view(value)?;
    let mut structures = Vec::with_capacity(prepared.tensors.len());
    let mut coefficients = Vec::with_capacity(prepared.tensors.len());
    for (placeholder, tensor) in &prepared.tensors {
        let caller = vacuum::to_caller_notation(&view, tensor).expand();
        let c = coefficient(&caller).map_err(|detail| FactorizedError::Evaluation {
            detail: format!("{}: the coefficient of a structure: {detail}", value.label),
        })?;
        coefficients.push((placeholder.clone(), c));
        structures.push((placeholder.clone(), caller, tensor.clone()));
    }
    // placeholders kept through the evaluation (identity substitution)
    let keep = prepared
        .tensors
        .iter()
        .map(|(placeholder, _)| (placeholder.clone(), placeholder.clone()))
        .collect::<Vec<_>>();
    let mut record = evaluate_prepared(
        vakint,
        settings,
        &local,
        value,
        prepared,
        pole_order,
        returned_terms,
        epsilon_symbol,
        Some(&keep),
    )?;
    let substitute = |atom: &Atom, pairs: &mut dyn Iterator<Item = (&Atom, &Atom)>| {
        let mut out = atom.clone();
        for (from, to) in pairs {
            out = out.replace(from.clone()).with(to.clone());
        }
        out.expand()
    };
    // the backstop on the ordinary value Σ T_j S_j, both notations
    let ordinary = substitute(
        &record.value,
        &mut structures.iter().map(|(p, caller, _)| (p, caller)),
    );
    super::super::backstop::check_result(value, prefactor, settings, &ordinary, false)?;
    let ordinary_vakint = substitute(
        &record.vakint_value,
        &mut structures.iter().map(|(p, _, tensor)| (p, tensor)),
    );
    super::super::backstop::check_result(value, prefactor, settings, &ordinary_vakint, true)?;
    record.value = substitute(&record.value, &mut coefficients.iter().map(|(p, c)| (p, c)));
    record.vakint_value = substitute(
        &record.vakint_value,
        &mut coefficients.iter().map(|(p, c)| (p, c)),
    );
    Ok(record)
}

/// The staged linear entry: [`super::lower_factorized_closure_staged`] with
/// every external tensor `T_j` of record `r` replaced, in the pattern
/// coefficients before the lowering, by the scalar `coefficient(r, T_j)`
/// (caller's notation; the record's dimension symbol is read as `4 - 2ε`).
/// The capture then holds `Σ_j C_j S_j` and no tensor table; capture → d) →
/// e) equals the immediate linear value (truncated as the immediate entry
/// truncates). A coefficient that is not a scalar (a function with a
/// non-numeric argument: a momentum, an index, a tensor) is refused.
pub fn lower_factorized_closure_staged_linear(
    vakint: &Vakint,
    settings: &VakintSettings,
    records: &[FactorizedNumerator],
    prefactors: &[Atom],
    options: &crate::p_integral::stages::LowerOptions,
    coefficient: &mut StagedCoefficient<'_>,
) -> std::result::Result<
    (
        crate::p_integral::stages::LoweredCapture,
        crate::p_integral::stages::LowerStats,
    ),
    crate::p_integral::stages::StageError,
> {
    lower_staged(vakint, settings, records, prefactors, options, Some(coefficient))
}

/// One coefficient of the staged linear entry, checked scalar and in
/// vakint's ε (`D -> 4 - 2ε`, as the prefactor rides in the coefficients).
pub(super) fn staged_coefficient(
    coefficient: &mut StagedCoefficient<'_>,
    record: usize,
    value: &FactorizedNumerator,
    local: &VakintSettings,
    caller: &Atom,
) -> Result<Atom> {
    let c = coefficient(record, caller).map_err(|detail| FactorizedError::Evaluation {
        detail: format!("{}: the coefficient of a structure: {detail}", value.label),
    })?;
    if let Some(offence) = non_scalar(c.as_view()) {
        return Err(FactorizedError::Closure {
            detail: format!(
                "{}: the coefficient of the structure {caller} is not a scalar ({offence})",
                value.label
            ),
        });
    }
    let epsilon = Atom::var(crate::utils::vakint_macros::vk_symbol!(&local.epsilon_symbol));
    Ok(c
        .replace(Atom::var(value.dimension))
        .with(Atom::num(4) - Atom::num(2) * epsilon))
}

/// A function call with a non-numeric argument (the coefficient is then not
/// a scalar), or `None`.
fn non_scalar(view: AtomView<'_>) -> Option<String> {
    let mut found = None;
    view.visitor(&mut |part| {
        if found.is_some() {
            return false;
        }
        if let AtomView::Fun(function) = part
            && function.iter().any(|argument| !matches!(argument, AtomView::Num(_)))
        {
            found = Some(part.to_owned().to_string());
            return false;
        }
        true
    });
    found
}
