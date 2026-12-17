//! Collect exact terminal polynomials before materializing atoms.
//! Source scalar sums retain their boundaries in selected products and power bases.

use std::collections::HashMap;
use std::iter;
use std::mem;
#[cfg(test)]
use std::slice;
use std::sync::Arc;

use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::domains::float::Complex;
use symbolica::domains::rational::{Q, Rational, RationalField};
#[cfg(test)]
use symbolica::parse;
use symbolica::poly::PolyVariable;
use symbolica::poly::polynomial::MultivariatePolynomial;
use symbolica_utils::PolynomialExpressionExt;

use crate::color::simplify::ColorAlgebraSimplifier;
#[cfg(feature = "reference-cases")]
use crate::reference_cases::timing;
#[cfg(feature = "reference-cases")]
use crate::reference_cases::timing::Phase;
use crate::tensor::composition::{ExplicitIndexOccurrences, OccurrenceMerge};
use crate::tensor::inference::{InterfaceInference, TensorInferenceError};
use crate::tensor::simplification::observation::DomainObservations;
use crate::tensor::{SymbolicTensor, TensorProofs};

pub(crate) type CollectedPolynomial = MultivariatePolynomial<RationalField, u32>;

// Policy exception to treating dependencies' `#[doc(hidden)]` items as private:
// `PolyVariable::Temporary` is limited to this collector's opaque source sums,
// preserved color sums and imaginary unit. Public alternatives would register
// symbols (global symbol-table writes and permanently registered names) or repurpose
// `Function` or `Power` variables with a different meaning. These index-based variables
// all map back to their atoms before output is materialized; none escapes.
// An upstream public opaque-atom variable would remove this exception.
pub(crate) struct CollectedOutput<'a> {
    source: &'a DomainObservations,
    proofs: TensorProofs,
    metric_operands: HashMap<Atom, PartialStructure>,
    atoms: [HashMap<Atom, CollectedPolynomial>; 2],
    opaque: Vec<Atom>,
    imaginary_unit: Option<PolyVariable>,
    preserve_sum: Option<fn(AtomView<'_>) -> bool>,
    basis_variable: Option<fn(AtomView<'_>) -> bool>,
    scalar_sums: HashMap<Atom, CollectedPolynomial>,
    preserved_sums: HashMap<Atom, CollectedPolynomial>,
    variables: Arc<Vec<PolyVariable>>,
    tensors: HashMap<PolyVariable, Option<bool>>,
    refused: bool,
    emitted: HashMap<Atom, CollectedPolynomial>,
}

struct CollectedSector {
    /// The first state's tensor product, absent when its coefficient is a
    /// scalar and its selected factor represents the sector alone.
    product: Option<SymbolicTensor<PartialStructure>>,
    /// Every merged factor, in state order. Together they own the index history
    /// and regional proofs of the polynomial.
    operands: Vec<SymbolicTensor<PartialStructure>>,
    polynomial: CollectedPolynomial,
}

impl CollectedSector {
    fn representative(&self) -> &SymbolicTensor<PartialStructure> {
        self.product.as_ref().unwrap_or(&self.operands[0])
    }
}

impl<'a> CollectedOutput<'a> {
    pub(crate) fn new(source: &'a SymbolicTensor<PartialStructure>) -> Self {
        Self {
            source: source.reduction_observations(),
            proofs: source.proofs.clone(),
            metric_operands: HashMap::new(),
            atoms: Default::default(),
            opaque: Vec::new(),
            imaginary_unit: None,
            preserve_sum: None,
            basis_variable: None,
            scalar_sums: HashMap::new(),
            preserved_sums: HashMap::new(),
            variables: Arc::default(),
            tensors: HashMap::new(),
            refused: false,
            emitted: HashMap::new(),
        }
    }

    /// Keep domain sum factors as main variables, outside coefficient
    /// normalization. Domains use this to retain terminal decompositions whose
    /// product expansion would discard their fixed-point certificate.
    pub(crate) fn with_preserved_sums(mut self, preserve: fn(AtomView<'_>) -> bool) -> Self {
        self.preserve_sum = Some(preserve);
        self
    }

    /// Keep matching scalar variables as main polynomial variables alongside
    /// tensors, so coefficient collection agrees with domains that emit
    /// invariant polynomials expanded.
    pub(crate) fn with_basis_variables(mut self, basis: fn(AtomView<'_>) -> bool) -> Self {
        self.basis_variable = Some(basis);
        self
    }

    /// Attach the boundary supplied by a leaf constructor before polynomial
    /// conversion can hide that leaf among generated coefficients.
    pub(crate) fn polynomial_with_interface(
        &mut self,
        value: AtomView<'_>,
        interface: &PartialStructure,
    ) -> CollectedPolynomial {
        let polynomial = self.polynomial(value, false);
        for variable in polynomial.variables().iter() {
            if !matches!(variable, PolyVariable::Temporary(_))
                && variable.to_atom().as_view() == value
            {
                self.tensors.insert(
                    variable.clone(),
                    Some(!interface.logical_slots().is_empty()),
                );
            }
        }
        polynomial
    }

    pub(crate) fn metric_polynomial(
        &mut self,
        metric: AtomView<'_>,
        endpoints: [AtomView<'_>; 2],
    ) -> CollectedPolynomial {
        if let Some(polynomial) = self.atoms[0].get(metric.get_data()) {
            return polynomial.clone();
        }
        let interface = self
            .proofs
            .metric_interface_in::<true>(endpoints, |argument| {
                self.metric_operands
                    .get(argument.get_data())
                    .cloned()
                    .or_else(|| self.proofs.admitted_interface(argument))
            })
            .expect("admitted trace endpoints establish their generated metric boundary");
        self.polynomial_with_interface(metric, &interface)
    }

    /// Use the typed boundaries of temporary metric operands during a recurrence.
    pub(crate) fn with_metric_operands<'b, T>(
        &mut self,
        operands: impl Iterator<Item = &'b SymbolicTensor<PartialStructure>>,
        evaluate: impl FnOnce(&mut Self) -> T,
    ) -> T {
        let scoped = operands
            .map(|operand| (operand.expression.clone(), operand.structure.clone()))
            .collect();
        let previous = mem::replace(&mut self.metric_operands, scoped);
        let result = evaluate(self);
        self.metric_operands = previous;
        result
    }

    // Selected exterior coefficients can be collected across trace sectors.
    // Vector weights and power bases retain their original scalar-sum boundaries.
    pub(crate) fn polynomial(
        &mut self,
        value: AtomView<'_>,
        collect_sums: bool,
    ) -> CollectedPolynomial {
        self.polynomial_in(value, collect_sums, None)
    }

    fn polynomial_in(
        &mut self,
        value: AtomView<'_>,
        collect_sums: bool,
        row: Option<&DomainObservations>,
    ) -> CollectedPolynomial {
        if let Some(polynomial) = self.atoms[usize::from(collect_sums)].get(value.get_data()) {
            return polynomial.clone();
        }
        let mut polynomial = if !collect_sums
            && matches!(value, AtomView::Add(_))
            && self
                .source
                .region(value)
                .or_else(|| row.and_then(|observed| observed.region(value)))
                .is_some_and(|region| region.certifies_scalar_interface_syntax())
        {
            // The source or the materialized row observed this scalar sum
            // as a coefficient. Preserve its factorization.
            self.opaque_sum(value, false)
        } else {
            match value {
                AtomView::Add(sum) => sum
                    .iter()
                    .fold(CollectedPolynomial::new_zero(&Q), |sum, term| {
                        sum + self.polynomial_in(term, collect_sums, row)
                    }),
                AtomView::Mul(product) => {
                    product
                        .iter()
                        .fold(CollectedPolynomial::new_one(&Q), |product, factor| {
                            let factor = if matches!(factor, AtomView::Add(_))
                                && self.preserve_sum.is_some_and(|preserve| preserve(factor))
                            {
                                self.opaque_sum(factor, true)
                            } else {
                                self.polynomial_in(factor, collect_sums, row)
                            };
                            self.product(product, factor)
                        })
                }
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    if let Ok(exponent) = i64::try_from(exponent)
                        && let Ok(exponent) = u32::try_from(exponent)
                    {
                        // Contraction can combine two source powers. Reuse the
                        // opaque base even when the resulting power is new.
                        let base = self.polynomial_in(base, false, row);
                        if exponent <= i32::MAX as u32
                            && (0..base.nvars()).all(|variable| {
                                base.degree(variable)
                                    .checked_mul(exponent)
                                    .is_some_and(|degree| degree <= i32::MAX as u32)
                            })
                        {
                            base.pow(exponent as usize)
                        } else {
                            self.refused = true;
                            CollectedPolynomial::new_zero(&Q)
                        }
                    } else {
                        CollectedPolynomial::new(
                            &Q,
                            Some(1),
                            Arc::new(vec![PolyVariable::Power(value.to_owned())]),
                        )
                        .monomial(Rational::one(), vec![1])
                    }
                }
                _ => match value.try_to_polynomial(&Q, None) {
                    Ok(polynomial) => polynomial,
                    Err(_) => {
                        if let Ok(number) = Complex::<Rational>::try_from(value) {
                            // Keep Q as the coefficient ring. The imaginary unit
                            // is an opaque numerical atom, never a registered symbol.
                            // Materialization normalizes its integer powers as well.
                            let variable = self.imaginary_unit.get_or_insert_with(|| {
                                let variable = PolyVariable::Temporary(self.opaque.len());
                                self.opaque.push(Atom::i());
                                variable
                            });
                            CollectedPolynomial::new_one(&Q).mul_coeff(number.re)
                                + CollectedPolynomial::new(
                                    &Q,
                                    Some(1),
                                    Arc::new(vec![variable.clone()]),
                                )
                                .monomial(number.im, vec![1])
                        } else {
                            // Rounded or unsupported coefficient domains retain
                            // established atom arithmetic, including its grouping.
                            self.refused = true;
                            CollectedPolynomial::new_zero(&Q)
                        }
                    }
                },
            }
        };
        if !self.refused {
            // Every temporary coefficient uses a prefix of the same ordering.
            // Unification can then extend exponent rows without re-sorting a
            // large polynomial every time another pairing introduces a variable.
            for variable in polynomial.variables().iter() {
                if !self.variables.contains(variable) {
                    Arc::make_mut(&mut self.variables).push(variable.clone());
                }
            }
            CollectedPolynomial::new(&Q, None, self.variables.clone())
                .unify_variables(&mut polynomial);
            self.atoms[usize::from(collect_sums)].insert(value.to_owned(), polynomial.clone());
        }
        polynomial
    }

    // An opaque sum has one variable in every row of this collection, so
    // independently completed rows can cancel before materializing the atom.
    fn opaque_sum(&mut self, value: AtomView<'_>, tensor: bool) -> CollectedPolynomial {
        let sums = if tensor {
            &mut self.preserved_sums
        } else {
            &mut self.scalar_sums
        };
        if let Some(polynomial) = sums.get(value.get_data()) {
            return polynomial.clone();
        }
        let variable = PolyVariable::Temporary(self.opaque.len());
        self.opaque.push(value.to_owned());
        if tensor {
            self.tensors.insert(variable.clone(), Some(true));
        }
        let polynomial = CollectedPolynomial::new(&Q, Some(1), Arc::new(vec![variable]))
            .monomial(Rational::one(), vec![1]);
        sums.insert(value.to_owned(), polynomial.clone());
        polynomial
    }

    pub(crate) fn product(
        &mut self,
        mut left: CollectedPolynomial,
        mut right: CollectedPolynomial,
    ) -> CollectedPolynomial {
        if self.refused {
            return CollectedPolynomial::new_zero(&Q);
        }
        // Reuse the owned inputs when aligning variables. Multiplication would
        // otherwise clone both just to unify their coefficient contexts.
        left.unify_variables(&mut right);
        // Symbolica stores u32 exponents but its arithmetic uses signed bounds.
        // Ordinary trace degrees are small; only unusually large input powers
        // need the more expensive per-variable degree check.
        if !left
            .exponents
            .iter()
            .chain(&right.exponents)
            .all(|&exponent| exponent <= i32::MAX as u32 / 2)
            && (0..left.nvars()).any(|variable| {
                u64::from(left.degree(variable)) + u64::from(right.degree(variable))
                    > i32::MAX as u64
            })
        {
            self.refused = true;
            return CollectedPolynomial::new_zero(&Q);
        }
        &left * &right
    }

    fn format_coefficient(&self, polynomial: &CollectedPolynomial) -> Atom {
        let coefficient = polynomial
            .to_expression_with_variables(|variable| {
                Some(match variable {
                    PolyVariable::Temporary(index) => self.opaque[*index].clone(),
                    variable => variable.to_atom(),
                })
            })
            .expect("every temporary has its original scalar scope");
        // Distribute numerical coefficients using Symbolica's own normalizer.
        // This can cancel 2*(x+y)-2*x-2*y while leaving products and powers of
        // unrelated scalar sums factorized. Tensor factors are emitted outside.
        coefficient.expand_num()
    }

    fn emit_coefficient(&mut self, polynomial: &CollectedPolynomial) -> Atom {
        let coefficient = self.format_coefficient(polynomial);
        if !coefficient.is_zero() && self.cancels_with_source_sum(polynomial) {
            Atom::Zero
        } else {
            coefficient
        }
    }

    /// A colour or trace identity can emit both a preserved scalar sum and its
    /// individual terms. Test their exact polynomial relation without opening
    /// any other source factor or changing the grouping of a surviving result.
    fn cancels_with_source_sum(&mut self, value: &CollectedPolynomial) -> bool {
        if self.scalar_sums.is_empty() || value.nterms() < 2 {
            return false;
        }
        fn elementary(atom: AtomView<'_>) -> bool {
            match atom {
                AtomView::Num(_) | AtomView::Var(_) | AtomView::Fun(_) => true,
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    // Negative integer powers become opaque PolyVariable::Power
                    // leaves; positive powers stay bounded to keep sizes small.
                    !matches!(base, AtomView::Add(_) | AtomView::Mul(_))
                        && i64::try_from(exponent).is_ok_and(|exp| exp <= 64)
                }
                _ => false,
            }
        }
        let temporaries = value
            .variables()
            .iter()
            .enumerate()
            .filter_map(|(position, variable)| {
                let PolyVariable::Temporary(index) = variable else {
                    return None;
                };
                (value.degree(position) > 0 && self.tensors.get(variable) != Some(&Some(true)))
                    .then_some((variable.clone(), *index))
            })
            .collect::<Vec<_>>();
        if temporaries.is_empty() {
            return false;
        }
        let mut candidate = value.clone();
        let mut substituted = false;
        let term_limit = value.nterms().saturating_mul(64).max(256);
        for (variable, index) in temporaries {
            let Some(pre_position) = candidate.variables().iter().position(|v| *v == variable)
            else {
                continue;
            };
            let pre_degree = candidate.degree(pre_position);
            if pre_degree == 0 {
                continue;
            }
            let sum_atom = self.opaque[index].clone();
            let AtomView::Add(sum) = sum_atom.as_view() else {
                continue;
            };
            // Reject oversized sums before constructing or caching a polynomial.
            if sum
                .get_nargs()
                .checked_pow(pre_degree)
                .is_none_or(|terms| terms > term_limit)
            {
                continue;
            }
            if !sum.iter().all(|term| match term {
                AtomView::Mul(product) => product.iter().all(elementary),
                factor => elementary(factor),
            }) {
                continue;
            }
            let was_refused = mem::replace(&mut self.refused, false);
            let mut expanded = self.polynomial(sum_atom.as_view(), true);
            let refused = mem::replace(&mut self.refused, was_refused);
            if refused {
                continue;
            }
            candidate.unify_variables(&mut expanded);
            let Some(position) = candidate.variables().iter().position(|v| *v == variable) else {
                continue;
            };
            let degree = candidate.degree(position);
            if degree == 0 {
                continue;
            }
            let expanded_terms = expanded.nterms();
            let Some(projected_terms) = candidate.into_iter().try_fold(0usize, |total, term| {
                let exponent = term.exponents[position];
                let contribution = if exponent == 0 {
                    1
                } else {
                    expanded_terms.checked_pow(exponent)?
                };
                total.checked_add(contribution)
            }) else {
                continue;
            };
            if projected_terms > term_limit
                || !(0..candidate.nvars()).all(|i| {
                    u64::from(expanded.degree(i)) * u64::from(degree)
                        + u64::from(candidate.degree(i))
                        <= i32::MAX as u64
                })
            {
                continue;
            }
            candidate = candidate.replace_with_poly(position, &expanded);
            substituted = true;
            if candidate.is_zero() {
                return true;
            }
        }
        if !substituted {
            return false;
        }
        if let Some(unit) = &self.imaginary_unit
            && let Some(position) = candidate.variables().iter().position(|v| v == unit)
            && candidate.degree(position) >= 2
        {
            let mut real = CollectedPolynomial::new_zero(&Q);
            let mut imag = CollectedPolynomial::new_zero(&Q);
            for term in candidate.to_polynomial_in(&[position]).into_iter() {
                let power = term.exponents[0];
                if power.is_multiple_of(2) {
                    if (power / 2).is_multiple_of(2) {
                        real = real + term.coefficient.clone();
                    } else {
                        real = real - term.coefficient.clone();
                    }
                } else if (power / 2).is_multiple_of(2) {
                    imag = imag + term.coefficient.clone();
                } else {
                    imag = imag - term.coefficient.clone();
                }
            }
            return real.is_zero() && imag.is_zero();
        }
        candidate.is_zero()
    }

    pub(crate) fn finish(&mut self, value: CollectedPolynomial) -> Option<Atom> {
        #[cfg(feature = "reference-cases")]
        let _phase = timing::scope(Phase::OutputNormalization);
        if self.refused {
            return None;
        }
        let mut tensors = Vec::new();
        for (position, variable) in value.variables().iter().enumerate() {
            if value.degree(position) == 0 {
                continue;
            }
            if matches!(variable, PolyVariable::Temporary(_)) {
                if self.tensors.get(variable) == Some(&Some(true)) {
                    tensors.push(position);
                }
                continue;
            }
            if (*self.tensors.entry(variable.clone()).or_insert_with(|| {
                let atom = variable.to_atom();
                if self
                    .basis_variable
                    .is_some_and(|basis| basis(atom.as_view()))
                {
                    return Some(true);
                }
                self.proofs
                    .admitted_interface(atom.as_view())
                    .or_else(|| ColorAlgebraSimplifier::produced_interface(atom.as_view()))
                    .map(|interface| !interface.logical_slots().is_empty())
            }))? {
                tensors.push(position);
            }
        }
        let polynomial = value.to_polynomial_in(&tensors);
        // Both coefficients and main variables have custom atom boundaries.
        // Symbolica's coefficient mapper cannot emit temporary main variables.
        let variables = polynomial
            .variables()
            .iter()
            .map(|variable| match variable {
                PolyVariable::Temporary(index) => self.opaque[*index].clone(),
                variable => variable.to_atom(),
            })
            .collect::<Vec<_>>();
        let mut pruned = false;
        let mut emitted_terms = Vec::new();
        let mut surviving_sectors = Vec::new();
        for term in polynomial.into_iter() {
            let coefficient = self.emit_coefficient(term.coefficient);
            if coefficient.is_zero() {
                pruned |= !term.coefficient.is_zero();
                continue;
            }
            emitted_terms.push(Atom::mul_many(
                iter::once(coefficient).chain(
                    variables
                        .iter()
                        .zip(term.exponents)
                        .filter(|(_, exponent)| **exponent != 0)
                        .map(|(variable, exponent)| variable.pow(i64::from(*exponent))),
                ),
            ));
            surviving_sectors.push((term.coefficient.clone(), term.exponents.to_vec()));
        }
        let expression = Atom::add_many(emitted_terms);
        // Numerical distribution can prove a cancellation against an opened
        // copy of a preserved sum. Accept that zero without changing any
        // surviving decomposition's arithmetic contexts.
        let expression = if !self.preserved_sums.is_empty() && expression.expand_num().is_zero() {
            Atom::Zero
        } else {
            expression
        };
        let value = if expression.is_zero() {
            CollectedPolynomial::new_zero(&Q)
        } else if pruned {
            let basis_variables = Arc::new(value.variables().to_vec());
            let mut rebuilt = CollectedPolynomial::new_zero(&Q);
            for (mut sector, exponents) in surviving_sectors {
                let mut monomial = vec![0; value.nvars()];
                for (&position, &exponent) in tensors.iter().zip(&exponents) {
                    monomial[position] = exponent;
                }
                let mut basis = CollectedPolynomial::new(&Q, Some(1), Arc::clone(&basis_variables))
                    .monomial(Rational::one(), monomial);
                sector.unify_variables(&mut basis);
                rebuilt = rebuilt + &sector * &basis;
            }
            rebuilt
        } else {
            value
        };
        self.emitted.insert(expression.clone(), value);
        Some(expression)
    }

    pub(crate) fn begin(&mut self) {
        self.refused = false;
    }

    /// Complete a terminal atom result through the same arithmetic used by
    /// recurrence producers. Refusal leaves the caller's atom arithmetic intact.
    fn collect_atom(
        &mut self,
        expression: &Atom,
        row: Option<&DomainObservations>,
    ) -> Option<Atom> {
        self.begin();
        // A row can publish a newly scalar sum. Every enclosing power/product
        // can therefore have a different polynomial at the same expression bytes.
        let source_atoms = row.map(|_| mem::take(&mut self.atoms));
        let polynomial = self.polynomial_in(expression.as_view(), false, row);
        if let Some(cache) = source_atoms {
            self.atoms = cache;
        }
        self.finish(polynomial)
    }

    pub(crate) fn collect_tensor(
        &mut self,
        source: &SymbolicTensor<PartialStructure>,
    ) -> Option<Atom> {
        // This emission may have introduced leaves absent from the original
        // collector input. Use the actual producer's proof owner for the row.
        let previous = mem::replace(&mut self.proofs, source.proofs.clone());
        let observations = source.work.observations().map(AsRef::as_ref);
        let expression = self.collect_atom(&source.expression, observations);
        self.proofs = previous;
        expression
    }

    pub(crate) fn retain_product(&mut self, expression: &Atom) {
        if self.emitted.contains_key(expression) {
            return;
        }
        let polynomial = self.polynomial(expression.as_view(), false);
        if !self.refused {
            self.emitted.insert(expression.clone(), polynomial);
        }
    }

    /// Combine only certified generated sectors. The collector retains every
    /// unrelated spectator outside this frontier and does not open it here.
    pub(crate) fn collect(
        &mut self,
        states: &mut Vec<(
            SymbolicTensor<PartialStructure>,
            SymbolicTensor<PartialStructure>,
        )>,
    ) -> Result<(), TensorInferenceError> {
        #[cfg(feature = "reference-cases")]
        let _phase = timing::scope(Phase::CoefficientMerge);
        let mut generated: Vec<CollectedSector> = Vec::new();
        let mut retained = Vec::new();
        for (selected, coefficient) in mem::take(states) {
            let Some(polynomial) = self.emitted.get(&selected.expression) else {
                // Some terminal identities normalize to a metric before the
                // bound recurrence runs. Their selected coefficients still
                // receive the requested numerical-factor distribution.
                let expression = coefficient.expression.expand_num();
                let coefficient = if expression == coefficient.expression {
                    coefficient
                } else {
                    let observations = coefficient
                        .reduction_observations()
                        .updated(expression.as_view());
                    // Distribution can cancel a summand, `2*(x + s) - 2*x` to
                    // `2*s`, so a terminal row reports the pairs of `s`.
                    let exposed = observations
                        .is_terminal_polynomial()
                        .then(|| coefficient.exposing_collapsed_scope(&expression))
                        .transpose()?
                        .flatten();
                    exposed
                        .as_ref()
                        .unwrap_or(&coefficient)
                        .with_identity_result(expression, Some(observations))?
                };
                retained.push((selected, coefficient));
                continue;
            };
            let facts = coefficient.reduction_observations();
            if facts.identity_candidates() != 0
                || !(facts.excludes_internal_connections()
                    || (coefficient.is_scalar() && facts.can_certify_scalar()))
                || !selected.reduction_observations().is_terminal_polynomial()
            {
                retained.push((selected, coefficient));
                continue;
            }
            let polynomial = polynomial.clone();
            let interface = InterfaceInference::merge_explicit_interface_sequence(&[
                selected.structure.clone(),
                coefficient.structure.clone(),
            ])?;
            if interface.logical_slots().len()
                != selected.structure.logical_slots().len()
                    + coefficient.structure.logical_slots().len()
            {
                retained.push((selected, coefficient));
                continue;
            }
            self.refused = false;
            let coefficient_polynomial = self.polynomial(coefficient.expression.as_view(), true);
            for variable in coefficient_polynomial.variables().iter() {
                if !matches!(variable, PolyVariable::Temporary(_)) {
                    let atom = variable.to_atom();
                    if self
                        .basis_variable
                        .is_some_and(|basis| basis(atom.as_view()))
                    {
                        self.tensors.insert(variable.clone(), Some(true));
                    } else if let Some(interface) =
                        coefficient.proofs.admitted_interface(atom.as_view())
                    {
                        self.tensors.insert(
                            variable.clone(),
                            Some(!interface.logical_slots().is_empty()),
                        );
                    }
                }
            }
            if self.refused {
                retained.push((selected, coefficient));
                continue;
            }
            let polynomial = self.product(polynomial, coefficient_polynomial);
            if self.refused {
                retained.push((selected, coefficient));
                continue;
            }
            if let Some(position) = generated.iter().position(|previous| {
                InterfaceInference::additive_interfaces_match(
                    &previous.representative().structure,
                    &interface,
                )
            }) {
                let sector = &mut generated[position];
                let previous = &mut sector.polynomial;
                *previous = mem::replace(previous, CollectedPolynomial::new_zero(&Q)) + polynomial;
                sector.operands.extend([selected, coefficient]);
            } else {
                let operands = vec![selected, coefficient];
                let product = (!operands[1].is_scalar())
                    .then(|| SymbolicTensor::collection_product(&operands))
                    .transpose()?;
                generated.push(CollectedSector {
                    product,
                    operands,
                    polynomial,
                });
            }
        }
        self.refused = false;
        for CollectedSector {
            product,
            operands,
            polynomial,
        } in generated
        {
            let expression = self
                .finish(polynomial)
                .expect("certified polynomial variables retain their interfaces");
            // The factors of one state share no port, and a name which both
            // close belongs to two separate pairs. The maximum over all factors
            // therefore reports every index without inventing a third use.
            let mut history = ExplicitIndexOccurrences::merge_many(
                product
                    .iter()
                    .chain(&operands)
                    .map(|operand| operand.explicit_index_occurrences().cloned())
                    .collect::<Result<Vec<_>, _>>()?,
                OccurrenceMerge::Alternatives,
            );
            // Rows of different states can cancel, leaving one product whose
            // pairs then belong to the outermost product.
            if let Some(exposed) = history.exposed_by(
                expression.as_view(),
                operands.iter().map(|operand| operand.expression.as_view()),
            )? {
                history = exposed;
            }
            let (selected, inherited) = match &product {
                Some(product) => (product, operands.as_slice()),
                None => (&operands[0], &operands[1..]),
            };
            let selected = selected.with_merged_operands(history, inherited)?;
            let observations = DomainObservations::terminal_polynomial(&selected.structure, true);
            let selected = selected.with_identity_result(expression, Some(observations))?;
            let coefficient = SymbolicTensor::from_validated_parts(
                Atom::one(),
                PartialStructure::from_logical_slots([]),
                Arc::default(),
            );
            retained.push((selected, coefficient));
        }
        *states = retained;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use crate::tensor::composition::TensorCompositionError;
    use crate::test_support::test_initialize;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::structure::representation::LibraryRep;
    use spenso::structure::slot::{IsAbstractSlot, SlotMatcher};
    use spenso::{g, mink};
    use symbolica::atom::FunctionBuilder;
    use symbolica::symbol;

    use super::*;

    #[test]
    fn generated_sum_factors_use_the_current_rows_observations() {
        let source = SymbolicTensor::infer(Atom::one()).unwrap();
        let row = SymbolicTensor::infer(parse!("row_scope_weight * (row_scope_x + row_scope_y)"))
            .unwrap();
        let facts = row.reduction_observations().as_ref();
        for row_first in [true, false] {
            let mut output = CollectedOutput::new(&source);
            for use_row in [row_first, !row_first, row_first] {
                let result = output
                    .collect_atom(&row.expression, use_row.then_some(facts))
                    .unwrap();
                let expected = if use_row {
                    row.expression.clone()
                } else {
                    row.expression.expand()
                };
                assert_eq!(result, expected);
            }
            assert_eq!(output.opaque.len(), 1);
        }
    }

    #[test]
    fn exact_complex_products_collect_before_and_after_materialization() {
        let x = parse!("complex_collection_x");
        let y = parse!("complex_collection_y");
        for remainder in [0, 1] {
            let expression = (&x + Atom::i() * &y) * (&x - Atom::i() * &y) - x.pow(2) - y.pow(2)
                + Atom::num(remainder);
            let source = SymbolicTensor::infer(Atom::one()).unwrap();
            let mut output = CollectedOutput::new(&source);
            let result = output.collect_atom(&expression, None).unwrap();
            assert_eq!(result, Atom::num(remainder));
            assert_eq!(output.collect_atom(&result, None), Some(result));
        }
    }

    #[test]
    fn preserved_sum_factors_keep_scalar_weights_collectable() {
        let source = SymbolicTensor::infer(parse!(
            "(preserved_a+preserved_b)*(preserved_c+preserved_d)"
        ))
        .unwrap();
        let mut output = CollectedOutput::new(&source)
            .with_preserved_sums(|value| !matches!(value, AtomView::Num(_)));
        assert_eq!(
            output.collect_atom(&source.expression, None),
            Some(source.expression.clone())
        );
        let sum = parse!("preserved_a+preserved_b");
        let cancel = Atom::num(2) * &sum - parse!("2*preserved_a+2*preserved_b");
        assert_eq!(output.collect_atom(&cancel, None), Some(Atom::Zero));
    }

    #[test]
    fn unrepresentable_power_refuses_without_expanding_its_scalar_base() {
        let source = SymbolicTensor::infer(parse!("overflow_x + overflow_y")).unwrap();
        let mut output = CollectedOutput::new(&source);
        let expression = source.expression.pow(i64::from(i32::MAX) + 1);
        let polynomial = output.polynomial(expression.as_view(), false);
        assert!(output.refused);
        assert!(output.finish(polynomial).is_none());
        assert_eq!(output.opaque, slice::from_ref(&source.expression));
        assert!(output.emitted.is_empty());
    }

    #[test]
    fn product_checks_all_monomials_after_aligning_variables() {
        let source = SymbolicTensor::infer(Atom::one()).unwrap();
        let mut output = CollectedOutput::new(&source);
        let left = CollectedPolynomial::from_coefficient_list(
            vec![Rational::one(), Rational::one()],
            vec![0, i32::MAX as u32, 1, 0],
            vec![PolyVariable::Temporary(0), PolyVariable::Temporary(1)].into(),
            &Q,
        );
        let right = CollectedPolynomial::from_coefficient_list(
            vec![Rational::one()],
            vec![1, 0],
            vec![PolyVariable::Temporary(1), PolyVariable::Temporary(0)].into(),
            &Q,
        );
        let polynomial = output.product(left, right);
        assert!(output.refused);
        assert!(output.finish(polynomial).is_none());
    }

    #[test]
    fn refused_finalizer_product_retains_the_exact_selected_state() {
        let source = SymbolicTensor::infer(parse!("retained_x + retained_y")).unwrap();
        let mut output = CollectedOutput::new(&source);
        let selected = SymbolicTensor::from_validated_parts(
            source.expression.pow(i64::from(i32::MAX)),
            PartialStructure::from_logical_slots([]),
            Arc::clone(source.proofs.occurrences.get().unwrap()),
        );
        selected
            .work
            .get_or_init()
            .observations
            .set(Arc::new(DomainObservations::terminal_polynomial(
                &selected.structure,
                false,
            )))
            .unwrap();
        output.retain_product(&selected.expression);
        assert!(!output.refused);
        let coefficient = SymbolicTensor::infer(source.expression.pow(2)).unwrap();
        let original = (selected, coefficient);
        let mut states = vec![original.clone()];
        output.collect(&mut states).unwrap();
        assert_eq!(states, [original]);
    }

    /// Two vectors contracted through an explicit index pair.
    fn contracted_pair(heads: [&str; 2], index: &Atom) -> Atom {
        Atom::mul_many(heads.map(|head| {
            FunctionBuilder::new(
                SPENSO_TAG.rank_one_tensor_symbol(&format!("merged_history_{head}")),
            )
            .add_arg(index)
            .finish()
        }))
    }

    fn written_names(expression: &Atom) -> usize {
        ExplicitIndexOccurrences::written_slots(expression.as_view(), &mut SlotMatcher::default())
            .len()
    }

    #[test]
    fn merged_sectors_report_every_contracted_coefficient_index() {
        test_initialize();
        let (mu, nu) = (mink!(4, 9201), mink!(4, 9202));
        let slot = |index: &Atom| {
            SlotMatcher::default()
                .parse::<LibraryRep, AbstractIndex>(index.as_view())
                .unwrap()
        };
        let metric = SymbolicTensor::infer(g!(mink!(4, 9203), mink!(4, 9204))).unwrap();
        // Colour kernels certify rows whose Lorentz factors stay contracted.
        let certified = |expression: Atom| {
            let value = SymbolicTensor::infer(expression.clone()).unwrap();
            let facts = DomainObservations::terminal_polynomial(&value.structure, true);
            value.with_identity_result(expression, Some(facts)).unwrap()
        };
        let one = Atom::one();
        let at_mu = contracted_pair(["p", "q"], &mu);
        let at_nu = contracted_pair(["k", "l"], &nu);
        let x = parse!("merged_history_x");
        let cases = [
            (vec![(&one, at_mu.clone())], vec![&mu]),
            (
                vec![(&one, at_mu.clone()), (&one, at_nu.clone())],
                vec![&mu, &nu],
            ),
            // Only a later branch's pair survives, in the outermost product.
            (
                vec![(&one, x.clone()), (&one, at_nu.clone()), (&one, -&x)],
                vec![&nu],
            ),
            (
                vec![(&one, x.clone()), (&at_nu, one.clone()), (&one, -&x)],
                vec![&nu],
            ),
            (vec![(&one, &x + &at_nu), (&one, -&x)], vec![&nu]),
        ];
        for (rows, expected) in cases {
            let mut output = CollectedOutput::new(&metric);
            let mut states = rows
                .iter()
                .map(|(weight, coefficient)| {
                    let selected = certified(&metric.expression * *weight);
                    output.retain_product(&selected.expression);
                    (selected, certified(coefficient.clone()))
                })
                .collect::<Vec<_>>();
            output.collect(&mut states).unwrap();
            let [(collected, unit)] = states.as_slice() else {
                panic!("matching interfaces form one sector");
            };
            assert_eq!(unit.expression, Atom::one());
            assert_eq!(
                collected.expression.expand(),
                (&metric.expression
                    * Atom::add_many(
                        rows.iter()
                            .map(|(weight, coefficient)| *weight * coefficient)
                    ))
                .expand()
            );
            for index in expected {
                let history = collected.explicit_index_occurrences().unwrap();
                assert_eq!(history.count(slot(index)), 2);

                // A later factor reusing the name must not join this pair.
                let other = SymbolicTensor::infer(contracted_pair(["r", "s"], index)).unwrap();
                assert!(matches!(
                    SymbolicTensor::multiply_many([collected, &other]),
                    Err(TensorCompositionError::InvalidExplicitMultiplicity { index: found, occurrences: 3 })
                        if found == slot(index).aind()
                ));
                let owned = collected
                    .claim_private_indices(symbol!("merged_history_left"))
                    .unwrap();
                let other = other
                    .claim_private_indices(symbol!("merged_history_right"))
                    .unwrap();
                let product = SymbolicTensor::multiply_many([&owned, &other]).unwrap();
                assert_eq!(product.structure, metric.structure);
                assert_eq!(
                    written_names(&product.expression),
                    written_names(&collected.expression) + 1
                );
            }
        }
    }

    #[test]
    fn distributed_coefficient_reports_a_pair_exposed_by_cancellation() {
        test_initialize();
        let mu = mink!(4, 9211);
        let pair = contracted_pair(["p", "q"], &mu);
        let x = parse!("exposed_pair_x");
        let y = parse!("exposed_pair_y");
        let cancelling = Atom::num(2) * (&x + &pair) - Atom::num(2) * &x;
        let coefficient = SymbolicTensor::infer(&y * &cancelling).unwrap();
        assert_ne!(coefficient.expression, coefficient.expression.expand_num());
        let slot = SlotMatcher::default()
            .parse::<LibraryRep, AbstractIndex>(mu.as_view())
            .unwrap();
        assert_eq!(
            coefficient
                .explicit_index_occurrences()
                .unwrap()
                .count(slot),
            0
        );
        let one = SymbolicTensor::infer(Atom::one()).unwrap();
        let certified = DomainObservations::terminal_polynomial(&coefficient.structure, true);
        let coefficient = coefficient
            .with_identity_result(coefficient.expression.clone(), Some(certified))
            .unwrap();
        let mut states = vec![(one.clone(), coefficient)];
        CollectedOutput::new(&one).collect(&mut states).unwrap();
        assert_eq!(states[0].1.expression, Atom::num(2) * &y * &pair);
        let history = states[0].1.explicit_index_occurrences().unwrap();
        assert_eq!(history.count(slot), 2);
    }

    #[test]
    fn preserved_scalar_sums_with_powers_and_phases_cancel_per_tensor_sector() {
        test_initialize();
        let sum_a = parse!(
            "𝑖*cancel_g^4*cancel_dim*log(cancel_u)^2*cancel_pi^(-2) \
             - 2𝑖*cancel_g^4*log(cancel_u)^2*cancel_pi^(-2)"
        );
        let sum_b = parse!(
            "2𝑖*cancel_g^4*log(cancel_u)^2*cancel_pi^(-2) \
             - 𝑖*cancel_g^4*cancel_k*log(cancel_u)^2*cancel_pi^(-2)"
        );
        let m = parse!("cancel_m");
        let term_pos = parse!("𝑖*cancel_m*cancel_g^4*cancel_k*log(cancel_u)^2*cancel_pi^(-2)");
        let term_neg = parse!("-𝑖*cancel_m*cancel_g^4*cancel_dim*log(cancel_u)^2*cancel_pi^(-2)");
        let vanishing = &sum_a * &m + &sum_b * &m + &term_pos + &term_neg;
        assert!(!vanishing.is_zero());

        let t1 = g!(mink!(4, 9101), mink!(4, 9102)) * g!(mink!(4, 9103), mink!(4, 9104));
        let t2 = g!(mink!(4, 9101), mink!(4, 9103)) * g!(mink!(4, 9102), mink!(4, 9104));
        let kept_sum = parse!("cancel_x + cancel_y");
        let kept = &m * &kept_sum * &t2;
        let combined = SymbolicTensor::infer(
            &sum_a * &m * &t1 + &sum_b * &m * &t1 + &term_pos * &t1 + &term_neg * &t1 + &kept,
        )
        .unwrap();
        let mut output = CollectedOutput::new(&combined);
        assert_eq!(output.collect_tensor(&combined), Some(kept.clone()));
        assert_eq!(
            output.emitted.get(&kept).cloned(),
            Some(output.polynomial(kept.as_view(), false)),
        );
        let kept_tensor = combined
            .with_identity_result(
                kept.clone(),
                Some(DomainObservations::terminal_polynomial(
                    &combined.structure,
                    false,
                )),
            )
            .unwrap();
        let spectator_a = SymbolicTensor::infer(parse!("cancel_spec_a")).unwrap();
        let spectator_b = SymbolicTensor::infer(parse!("cancel_spec_b")).unwrap();
        let mut states = vec![
            (kept_tensor.clone(), spectator_a.clone()),
            (kept_tensor, spectator_b.clone()),
        ];
        output.collect(&mut states).unwrap();
        assert_eq!(states.len(), 1);
        assert!(!states[0].0.expression.contains(t1.as_view()));
        assert_eq!(
            states[0].0.expression.expand(),
            ((&spectator_a.expression + &spectator_b.expression) * &kept).expand(),
        );
        assert_eq!(states[0].1.expression, Atom::one());
        assert_eq!(output.collect_atom(&vanishing, None), Some(Atom::Zero));

        // Oversized preserved sums are skipped before polynomial materialization.
        let big_sum = Atom::add_many((0..300).map(|k| parse!(&format!("cancel_big_{k}"))));
        let non_cancelling =
            SymbolicTensor::infer(&m * &big_sum + parse!("cancel_offset")).unwrap();
        let mut bounded = CollectedOutput::new(&non_cancelling);
        assert!(bounded.collect_tensor(&non_cancelling).is_some());
        assert!(!bounded.atoms[1].contains_key(&big_sum));
    }
}
