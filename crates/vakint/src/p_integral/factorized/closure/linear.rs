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
/// caller's notation, analytic weight m_j) -> C_j`, a scalar; an `Err`
/// refuses the lowering. The weight is [`AnalyticWeight`]'s.
pub type StagedCoefficient<'a> = dyn FnMut(usize, &Atom, u32) -> std::result::Result<Atom, String> + 'a;

/// THE ANALYTIC WEIGHT of a structure (review 12 finding 6): the total
/// line-marker power `m` of the scalar blocks `S_j` its coefficient
/// multiplies. A structure is handed to the caller once per distinct
/// `(T_j, m)`: a block with `L` loop integrations and weight `m` scales as
/// `(M²)^(a-(L+m)ε)` in the closing (auxiliary) mass, so a coefficient that
/// depends on the block's mass dimension (an IR correction's mass
/// compensation) must read `L + m`, not `L`. Unmarked records: always 0.
pub type AnalyticWeight = u32;

/// The immediate linear entry for ONE validated closure record times
/// `prefactor` (the checks of [`super::evaluate_validated_closure`]):
/// `coefficient(T_j)` is called once per external structure `T_j` of the
/// record (caller's notation, after stages a and b, before any lowering) and
/// its [`AnalyticWeight`] `m_j`, and the value returned is `Σ_j C_j S_j`
/// (caller's notation; `vakint_value` the same sum with the blocks in
/// vakint's notation). The pairs `(T_j, m_j)` are distinct (one tensor may
/// come with several weights); a pure number is a structure too (`T_j = 1`). An
/// `Err` of the coefficient is returned as `FactorizedError::Evaluation`
/// naming the record (a caller that needs its own error type keeps it on
/// its side). The result backstop runs on the ordinary value `Σ_j T_j S_j`.
pub fn evaluate_validated_closure_linear(
    vakint: &Vakint,
    settings: &VakintSettings,
    record: &ValidatedRecord,
    prefactor: &Atom,
    coefficient: &mut dyn FnMut(&Atom, AnalyticWeight) -> std::result::Result<Atom, String>,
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
    coefficient: &mut dyn FnMut(&Atom, AnalyticWeight) -> std::result::Result<Atom, String>,
) -> Result<ClosureRecordValue> {
    let (local, pole_order, returned_terms) = closure_settings(settings, value, spec)?;
    let _key_dump = crate::rustred_evaluation::p_integral::key_dump_context(|| {
        format!(
            "stage=reduce depth={returned_terms} raise={pole_order} terms={} label={} linear=1",
            local.number_of_terms_in_epsilon_expansion, value.label
        )
    });
    let epsilon_symbol = crate::p_integral::stages::settings_symbol(&settings.epsilon_symbol);
    let prepared = prepare(vakint, &local, value, spec, prefactor, true)?;
    // the coefficients FIRST (the caller's soft side), before any lowering
    let view = caller_view(value)?;
    let mut structures = Vec::with_capacity(prepared.tensors.len());
    let mut coefficients = Vec::with_capacity(prepared.tensors.len());
    for ((placeholder, tensor), weight) in prepared.tensors.iter().zip(&prepared.weights) {
        let caller = vacuum::to_caller_notation_checked(&view, tensor)?.expand();
        let c = coefficient(&caller, *weight).map_err(|detail| FactorizedError::Evaluation {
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
/// The capture then holds `Σ_j C_j S_j`; capture → d) → e) equals the
/// immediate linear value (truncated as the immediate entry truncates). A
/// coefficient may carry kinematic invariants of the record's external
/// momenta (`dot(Q(a, mink(D)), Q(b, mink(D)))`, [`staged_coefficient`]): they
/// ride as table symbols, so the table holds them and nothing else. Refused
/// with the reason named: an open index, the momentum of a loop or internal
/// line, any other non-scalar function (a tensor). The record's certificate
/// is lowered by the smallest ε power of its `C_j` (they multiply every
/// coefficient; [`with_coefficient_valuation`]).
///
/// `soft_pole` (astra-impl-10 finding 1): an upper bound on the ε pole order
/// of every `C_j` the callback may return, known before the record is
/// prepared (R*: the forest bound of the correction). A record with a
/// truncated certificate is lowered by that bound (or by a deeper observed
/// pole, which is refused as a false bound), since a part pruned as zero
/// before the callback never shows its `C_j`; without a bound such a record
/// is refused. Exact records ignore it.
pub fn lower_factorized_closure_staged_linear(
    vakint: &Vakint,
    settings: &VakintSettings,
    records: &[FactorizedNumerator],
    prefactors: &[Atom],
    options: &crate::p_integral::stages::LowerOptions,
    soft_pole: Option<u32>,
    coefficient: &mut StagedCoefficient<'_>,
) -> std::result::Result<
    (
        crate::p_integral::stages::LoweredCapture,
        crate::p_integral::stages::LowerStats,
    ),
    crate::p_integral::stages::StageError,
> {
    lower_staged(vakint, settings, records, prefactors, options, Some(coefficient), &[], soft_pole)
}

/// [`lower_factorized_closure_staged_linear`] for an IR correction whose
/// soft-side coefficients carry invariants of the ROOT graph's external
/// momenta: `root_externals` lists the edge ids of the root's external legs
/// (the caller says which momenta are external; nothing is inferred). A C_j
/// may then carry `dot(Q(a, mink(D)), Q(b, mink(D)))` for `a`, `b` external
/// legs of the record OR listed root externals, also when the edge is not in
/// the record (the root's external leg is no edge of the hard part's record:
/// its momentum is still a constant of this record). Refused, reason named:
/// a listed edge that is a LINE of the record (a loop or internal-line
/// momentum), a momentum of an edge that is neither in the record nor
/// listed, and the refusals of the plain linear entry.
pub fn lower_factorized_closure_staged_linear_with_root_externals(
    vakint: &Vakint,
    settings: &VakintSettings,
    records: &[FactorizedNumerator],
    prefactors: &[Atom],
    options: &crate::p_integral::stages::LowerOptions,
    root_externals: &[usize],
    soft_pole: Option<u32>,
    coefficient: &mut StagedCoefficient<'_>,
) -> std::result::Result<
    (
        crate::p_integral::stages::LoweredCapture,
        crate::p_integral::stages::LowerStats,
    ),
    crate::p_integral::stages::StageError,
> {
    lower_staged(
        vakint,
        settings,
        records,
        prefactors,
        options,
        Some(coefficient),
        root_externals,
        soft_pole,
    )
}

/// One coefficient of the staged linear entry, checked scalar and in
/// vakint's ε (`D -> 4 - 2ε`, as the prefactor rides in the coefficients).
///
/// A scalar is a rational function of numbers, symbols and functions of
/// numbers, and of KINEMATIC INVARIANTS of the record's external momenta:
/// `spenso::dot(Q(a, mink(D)), Q(b, mink(D)))`, `a` and `b` external legs of
/// the record (an IR correction's soft side carries e.g. the root external's
/// square). Each distinct invariant is carried through c), d) and e) as a
/// content-addressed ε-free symbol `vakint::fc_tensor_<blake3>` whose value
/// (the invariant in the caller's notation) rides in the capture header's
/// table and is substituted after e), exactly like an external tensor of the
/// plain entry; `table` receives those entries. Refused, with the reason
/// named: an open index (an index slot anywhere in a function), the momentum
/// of a loop or internal line (or of an edge the record does not have), any
/// other function of non-numeric arguments (a tensor).
pub(super) fn staged_coefficient(
    coefficient: &mut StagedCoefficient<'_>,
    record: usize,
    value: &FactorizedNumerator,
    local: &VakintSettings,
    caller: &Atom,
    weight: AnalyticWeight,
    table: &mut std::collections::BTreeMap<String, Atom>,
    root_externals: &[usize],
) -> Result<Atom> {
    let c = coefficient(record, caller, weight).map_err(|detail| FactorizedError::Evaluation {
        detail: format!("{}: the coefficient of a structure: {detail}", value.label),
    })?;
    let invariants = invariants(value, root_externals, c.as_view()).map_err(|offence| FactorizedError::Closure {
        detail: format!(
            "{}: the coefficient of the structure {caller} is not a scalar ({offence})",
            value.label
        ),
    })?;
    let mut c = c;
    for invariant in invariants {
        let name = super::tensor_placeholder_name(&invariant);
        c = c
            .replace(invariant.clone())
            .with(Atom::var(crate::p_integral::stages::settings_symbol(&name)));
        table.insert(name, invariant);
    }
    let epsilon = Atom::var(crate::utils::vakint_macros::vk_symbol!(&local.epsilon_symbol));
    Ok(c
        .replace(Atom::var(value.dimension))
        .with(Atom::num(4) - Atom::num(2) * epsilon))
}

/// The distinct kinematic invariants of the record's external momenta in a
/// coefficient ([`staged_coefficient`]), or the offence that makes it not a
/// scalar.
fn invariants(
    value: &FactorizedNumerator,
    root_externals: &[usize],
    view: AtomView<'_>,
) -> std::result::Result<Vec<Atom>, String> {
    use super::super::names;
    let dot = symbolica::symbol!(names::DOT);
    let momentum = symbolica::symbol!(names::MOMENTUM);
    let mink = symbolica::symbol!(names::MINK);
    let externals = value
        .edges
        .iter()
        .filter(|e| e.is_external())
        .map(|e| e.id)
        .chain(root_externals.iter().copied())
        .collect::<std::collections::BTreeSet<_>>();
    let internal = value
        .edges
        .iter()
        .filter(|e| !e.is_external())
        .map(|e| e.id)
        .collect::<std::collections::BTreeSet<_>>();
    // a listed external of the root that is a line of this record: the list
    // is wrong for this record (its momentum would be a loop or line momentum)
    if let Some(edge) = root_externals.iter().find(|e| internal.contains(e)) {
        return Err(format!(
            "the edge {edge} is listed as an external of the root but is a line of the record"
        ));
    }
    // `Q(a, mink(D))` of an external leg `a` (the index-free slot of the
    // caller's scalar products, `D` the record's dimension)
    let external_momentum = |argument: AtomView<'_>| -> bool {
        let AtomView::Fun(q) = argument else {
            return false;
        };
        if q.get_symbol() != momentum || q.get_nargs() != 2 {
            return false;
        }
        let mut arguments = q.iter();
        let (edge, slot) = (arguments.next().unwrap(), arguments.next().unwrap());
        let edge = i64::try_from(edge).ok().and_then(|e| usize::try_from(e).ok());
        let index_free = matches!(slot, AtomView::Fun(r)
            if r.get_symbol() == mink
                && r.get_nargs() == 1
                && r.iter().next().unwrap() == Atom::var(value.dimension).as_view());
        index_free && edge.is_some_and(|e| externals.contains(&e))
    };
    let mut found = Vec::<Atom>::new();
    let mut offence = None;
    view.visitor(&mut |part| {
        if offence.is_some() {
            return false;
        }
        let AtomView::Fun(function) = part else {
            return true;
        };
        if function.iter().all(|argument| matches!(argument, AtomView::Num(_))) {
            return false;
        }
        if function.get_symbol() == dot
            && function.get_nargs() == 2
            && function.iter().all(external_momentum)
        {
            let invariant = part.to_owned();
            if !found.contains(&invariant) {
                found.push(invariant);
            }
            return false;
        }
        offence = Some(classify(part, momentum, &internal, &externals));
        false
    });
    match offence {
        Some(offence) => Err(offence),
        None => Ok(found),
    }
}

/// Why a function in a coefficient is not a scalar: an open index, the
/// momentum of a loop or internal line (or of an edge the record does not
/// have), else a tensor.
fn classify(
    part: AtomView<'_>,
    momentum: symbolica::atom::Symbol,
    internal: &std::collections::BTreeSet<usize>,
    externals: &std::collections::BTreeSet<usize>,
) -> String {
    use super::super::names;
    let representations = [
        symbolica::symbol!(names::MINK),
        symbolica::symbol!(names::BIS),
        symbolica::symbol!(names::COAD),
        symbolica::symbol!(names::COF),
        symbolica::symbol!(names::COS),
        symbolica::symbol!(names::DIND),
    ];
    let hedge = symbolica::symbol!(names::HEDGE);
    let mut index = None;
    let mut line = None;
    part.visitor(&mut |inner| {
        if let AtomView::Fun(f) = inner {
            let symbol = f.get_symbol();
            if symbol == hedge
                || (representations.contains(&symbol) && f.get_nargs() >= 2)
            {
                index.get_or_insert_with(|| inner.to_owned().to_string());
            }
            if symbol == momentum
                && let Some(edge) = f.iter().next()
            {
                let edge = i64::try_from(edge).ok().and_then(|e| usize::try_from(e).ok());
                match edge {
                    Some(e) if internal.contains(&e) => {
                        line.get_or_insert_with(|| format!("the momentum of the loop or internal line {e}"));
                    }
                    Some(e) if externals.contains(&e) => {}
                    _ => {
                        line.get_or_insert_with(|| {
                            format!(
                                "{} names no edge of the record and no listed external of the root",
                                inner.to_owned()
                            )
                        });
                    }
                }
            }
        }
        true
    });
    let shown = part.to_owned();
    match (index, line) {
        (Some(index), _) => format!("an open index {index} in {shown}"),
        (None, Some(line)) => format!("{line} in {shown}"),
        (None, None) => format!("a tensor {shown}"),
    }
}

/// The running smallest ε valuation over the coefficients of a record:
/// `running` (at most 0) lowered by `scalar`'s ε-valuation (an exact zero
/// leaves it), or `Err` naming the first coefficient that is not a rational
/// function of ε (ε inside a function argument).
///
/// The valuation of an exact `C_j` is the lowest power of its Laurent
/// expansion at ε = 0: for a rational function `N(ε)/D(ε)` (e.g. a factor
/// `1/(4 − 2ε)` from the dimension) it is `ord_ε N − ord_ε D`, the orders
/// read on the expanded polynomials. That is all the bound needs: a block
/// exact through `ε^k` times an exact `C_j` of valuation `v` is exact through
/// `ε^(k+v)` (the omitted tail `O(ε^(k+1))` times `C_j = O(ε^v)` is
/// `O(ε^(k+1+v))`).
pub(super) fn lowest_valuation(
    running: std::result::Result<i64, String>,
    scalar: &Atom,
    epsilon: symbolica::atom::Symbol,
) -> std::result::Result<i64, String> {
    let running = running?;
    match epsilon_valuation(scalar, epsilon) {
        Some(Some(valuation)) => Ok(running.min(valuation)),
        Some(None) => Ok(running),
        None => Err(scalar.to_string()),
    }
}

/// The ε-valuation of `scalar` (`Some(None)`: exactly zero), or `None` when
/// it is not a rational function of ε ([`lowest_valuation`]).
pub(super) fn epsilon_valuation(
    scalar: &Atom,
    epsilon: symbolica::atom::Symbol,
) -> Option<Option<i64>> {
    if scalar.expand().is_zero() {
        return Some(None);
    }
    let together = scalar.together();
    let factors: Vec<AtomView<'_>> = match together.as_view() {
        AtomView::Mul(mul) => mul.iter().collect(),
        factor => vec![factor],
    };
    let (mut numerator, mut denominator) = (Atom::num(1), Atom::num(1));
    for factor in factors {
        match factor {
            AtomView::Pow(pow) => {
                let (base, exponent) = pow.get_base_exp();
                match i64::try_from(exponent) {
                    Ok(e) if e < 0 => denominator *= base.to_owned().pow(Atom::num(-e)),
                    _ => numerator *= factor.to_owned(),
                }
            }
            _ => numerator *= factor.to_owned(),
        }
    }
    // the lowest ε power of an expanded polynomial in ε (ε-free coefficients)
    let order = |polynomial: &Atom| -> Option<i64> {
        let expanded = polynomial.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(add) => add.iter().collect(),
            term => vec![term],
        };
        terms
            .into_iter()
            .map(|term| super::laurent_power(term, epsilon))
            .try_fold(i64::MAX, |lowest, power| Some(lowest.min(power?)))
    };
    Some(Some(order(&numerator)?.checked_sub(order(&denominator)?)?))
}

/// The record's certificate with the coefficients `C_j` as one more EXACT
/// factor of valuation `valuation` (≤ 0; the staged linear entry multiplies
/// every coefficient of the record by some `C_j`): `ExactThrough(a)` becomes
/// `ExactThrough(a + valuation)`, a `Product` gains `FactorValidity::exact(
/// valuation)`, an exact certificate stays exact. A truncated certificate
/// with a `C_j` that is not a rational function of ε is refused (its
/// valuation is not known here); an exact one does not need it.
pub(super) fn with_coefficient_valuation(
    validity: crate::p_integral::stages::InputValidity,
    valuation: &std::result::Result<i64, String>,
    label: &str,
) -> std::result::Result<crate::p_integral::stages::InputValidity, crate::p_integral::stages::StageError>
{
    use crate::p_integral::stages::{FactorValidity, InputCertificate, InputValidity, StageError};
    let InputValidity::PerInput(certificates) = validity else {
        return Ok(validity);
    };
    let truncated = certificates
        .iter()
        .any(|certificate| !matches!(certificate, InputCertificate::Exact));
    let valuation = match valuation {
        Ok(valuation) => *valuation,
        Err(_) if !truncated => 0,
        Err(coefficient) => {
            return Err(StageError::Precondition(format!(
                "{label}: the coefficient {coefficient} is not a rational function of ε and the \
                 record's certificate is truncated: the capture's bound cannot be stated"
            )));
        }
    };
    if valuation == 0 {
        return Ok(InputValidity::PerInput(certificates));
    }
    Ok(InputValidity::PerInput(
        certificates
            .into_iter()
            .map(|certificate| match certificate {
                InputCertificate::Exact => InputCertificate::Exact,
                InputCertificate::ExactThrough(order) => {
                    InputCertificate::ExactThrough(order.saturating_add(valuation))
                }
                InputCertificate::Product(mut factors) => {
                    factors.push(FactorValidity::exact(valuation));
                    InputCertificate::Product(factors)
                }
            })
            .collect(),
    ))
}

#[cfg(test)]
mod tests {
    use super::epsilon_valuation;
    use symbolica::atom::Atom;

    /// The ε-valuation of exact coefficients rational in ε (the shapes the
    /// sink hands over: `1/(ε(4−2ε))` from the dimension), and the refusal of
    /// ε inside a function.
    #[test]
    fn valuations_of_rational_coefficients() {
        crate::Vakint::initialize_vakint_symbols();
        let eps = symbolica::symbol!("vakint::cr_eps");
        let e = Atom::var(eps);
        let x = Atom::var(symbolica::symbol!("vakint::cr_x"));
        let four = || Atom::num(4) - Atom::num(2) * &e;
        let cases: [(Atom, Option<Option<i64>>); 7] = [
            (Atom::num(3) / (&e * four()), Some(Some(-1))),
            (&x / (&e * four()) + Atom::num(2) / four(), Some(Some(-1))),
            ((&e * &e + &e) / (Atom::num(2) - &e), Some(Some(1))),
            (&e / (&e + &e * &e), Some(Some(0))),
            (Atom::num(1) / (&e * &e) - Atom::num(1) / (&e * &e), Some(None)),
            (&x * Atom::num(5), Some(Some(0))),
            (
                symbolica::function!(symbolica::symbol!("vakint::cr_gamma"), Atom::num(1) - &e),
                None,
            ),
        ];
        for (atom, expected) in cases {
            assert_eq!(epsilon_valuation(&atom, eps), expected, "{atom}");
        }
    }
}
