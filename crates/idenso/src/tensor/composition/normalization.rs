//! Live private bindings of normalized products, powers and zeros.
//!
//! Normalization can change which private bindings a payload holds. Only
//! the live payload and its public interface are authoritative:
//!
//! - A zero binds nothing. Only its nominal public interface stays reserved,
//!   so a ranked zero keeps its ports while pairs erased by cancellation or a
//!   zero factor never obstruct later composition.
//! - Multiplying closed scalar powers can reopen one: `bracket(s)^2 *
//!   bracket(s)^-1` is `bracket(s)`, and `dot(Q_i, P)^2 * dot(Q_i, P)^-1` is
//!   the unbracketed `dot(Q_i, P)`, whose private bindings then belong to the
//!   enclosing flat product. They are freshened by exact slot key wherever
//!   they would meet a port, a flat binding or another reopened factor of
//!   that product, and validated as live. A reopened bare reservation, such
//!   as the `mink(4, i)` of `bracket(mink(4, i) P_j Q^j)`, cannot be renamed,
//!   so a flat private pair `R_i T_i` beside it moves instead. A factor
//!   absorbed into a power, as in `bracket(s) * bracket(s)^2`, is scoped
//!   again and its pairs bind nothing outside that power.
use super::ExplicitIndexCounts;
use crate::tensor::inference::{InterfaceInference, TensorInferenceError};
use crate::tensor::{SymbolicTensor, TensorProofs};
use ahash::AHashSet;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use spenso::structure::slot::{IsAbstractSlot, SlotMatcher};
use std::borrow::Cow;
#[cfg(test)]
use std::cell::Cell;
use std::cell::OnceCell;
use std::iter;
use std::sync::OnceLock;
use symbolica::atom::{Atom, AtomView, FunctionBuilder};

#[cfg(test)]
thread_local! {
    /// Product and power results which reopened a closed factor, so that
    /// their live uses were accounted again.
    pub(crate) static REOPENED_SCOPE_INSPECTIONS: Cell<usize> = const { Cell::new(0) };
}

impl SymbolicTensor<PartialStructure> {
    /// Drop the private owners of a zero payload.
    ///
    /// A zero has no live private binding, so the private owners of its
    /// sources are dropped, while the explicit ports of a ranked zero, such
    /// as `a` of `V_a - V_a`, stay in its public interface. Nonzero payloads
    /// are unchanged.
    pub(crate) fn retire_zero_owners(&mut self) {
        if self.expression.is_zero() {
            self.proofs.private_owners = None;
        }
    }

    /// Reconcile a normalized product or power of `operands` with the closed
    /// scalar factors which its normalization reopened.
    ///
    /// A factor is reopened when it is an outermost factor of the result but
    /// of no operand, and the base of a power factor of an operand, as
    /// `bracket(s)` of `bracket(s)^2 * bracket(s)^-1`, `dot(Q_i, P)` of
    /// `dot(Q_i, P)^2 * dot(Q_i, P)^-1` and `D` of `(D^-1)^-1`. Without a
    /// power factor in any operand nothing is inspected. Otherwise the
    /// reopened factors are freshened to a fixed point, see
    /// [`Self::with_reopened_factors_freshened`], and the live payload is
    /// then validated, so reopened pairs are checked; see
    /// [`Self::revalidate_live_indices`]. Remaining powers, such as
    /// `T^2` of `bracket(s) T^2 V_i`, and scalar metadata keep their scopes.
    ///
    /// A reopened factor, such as `bracket(s)`, is not a normalized product
    /// spelling although both operands were: finishing drops its bracket. The
    /// certificate of normalized operands is therefore withdrawn, and the
    /// result's spelling is checked again where a later sum or product needs
    /// it, so `s + bracket(s)` is finished before collision planning.
    ///
    /// # Errors
    /// Returns an admission error if the retained regional facts are invalid
    /// or a collision remains which no private renaming resolves.
    pub(crate) fn with_reopened_scopes_reconciled<'a>(
        self,
        operands: impl IntoIterator<Item = &'a Self> + Clone,
    ) -> Result<Self, TensorInferenceError> {
        let mut reopened = Self::reopened_factors(self.expression.as_view(), operands);
        if reopened.is_empty() {
            return Ok(self);
        }
        #[cfg(test)]
        REOPENED_SCOPE_INSPECTIONS.with(|count| count.set(count.get() + 1));
        let mut value = self;
        // A round renames bindings onto dummies which no factor writes, so a
        // renamed binding never collides again. A further round is needed
        // only when rebuilding a renamed factor exposed new bindings, as
        // merging the spellings `h(7)` and `h(7,0)` can.
        for _ in 0..Self::FRESHENING_ROUNDS {
            match value.with_reopened_factors_freshened(&mut reopened)? {
                Some(freshened) => value = freshened,
                None => break,
            }
        }
        value.revalidate_live_indices()?;
        value.proofs.normalized_product = OnceLock::new();
        Ok(value)
    }

    /// Finish the spelling of a product of `operands`, as
    /// [`Self::finish_parts`], after reconciling the closed scalar factors
    /// which its normalization reopened.
    ///
    /// Finishing drops brackets, so a reopened `bracket(s)` beside a
    /// positional operand would otherwise be flattened into the product
    /// before [`Self::with_reopened_scopes_reconciled`] finds it as an outer
    /// factor, and its pairs would meet the operand's pairs of the same name.
    /// The product must already carry the regional facts of `operands`.
    ///
    /// # Errors
    /// Returns an admission error if the retained regional facts are invalid
    /// or a collision remains which no private renaming resolves.
    pub(crate) fn finish_product_parts<'a>(
        self,
        operands: impl IntoIterator<Item = &'a Self> + Clone,
    ) -> Result<Self, TensorInferenceError> {
        self.with_reopened_scopes_reconciled(operands)?
            .finish_parts()
    }

    /// The outermost factors of `payload`: those of a product, or the
    /// payload itself.
    fn outer_factors(payload: AtomView<'_>) -> impl Iterator<Item = AtomView<'_>> {
        let (product, single) = match payload {
            AtomView::Mul(product) => (Some(product.iter()), None),
            payload => (None, Some(payload)),
        };
        product.into_iter().flatten().chain(single)
    }

    /// The outermost tensor-bearing factors of `payload` which are factors of
    /// no operand but the base of a power factor of one: those which
    /// normalizing the product or power of `operands` reopened.
    fn reopened_factors<'a>(
        payload: AtomView<'_>,
        operands: impl IntoIterator<Item = &'a Self> + Clone,
    ) -> Vec<Atom> {
        let mut bases = operands
            .clone()
            .into_iter()
            .flat_map(|operand| Self::outer_factors(operand.expression.as_view()))
            .filter_map(|factor| match factor {
                AtomView::Pow(power) => Some(power.get_base_exp().0),
                _ => None,
            })
            .peekable();
        if bases.peek().is_none() {
            return Vec::new();
        }
        let bases = bases.map(|base| base.get_data()).collect::<AHashSet<_>>();
        let factors = operands
            .into_iter()
            .flat_map(|operand| Self::outer_factors(operand.expression.as_view()))
            .map(|factor| factor.get_data())
            .collect::<AHashSet<_>>();
        Self::outer_factors(payload)
            .filter(|factor| {
                let bytes = factor.get_data();
                bases.contains(bytes)
                    && !factors.contains(bytes)
                    && (InterfaceInference::contains_tensor_symbol(*factor)
                        || (!matches!(factor, AtomView::Num(_) | AtomView::Var(_)) && {
                            let counts = ExplicitIndexCounts::from_atom(
                                *factor,
                                &mut SlotMatcher::default(),
                            );
                            !counts.is_empty() || counts.overflow().is_some()
                        }))
            })
            .map(|factor| factor.to_owned())
            .collect()
    }

    /// The payload `s` of a one-argument `bracket(s)`, or `None` for another
    /// value.
    fn bracket_payload(value: AtomView<'_>) -> Option<AtomView<'_>> {
        match value {
            AtomView::Fun(bracket)
                if bracket.get_symbol() == SPENSO_TAG.bracket && bracket.get_nargs() == 1 =>
            {
                bracket.iter().next()
            }
            _ => None,
        }
    }

    /// Freshen the colliding bindings of the reopened factors which
    /// `reopened` tracks, or `None` when none collides.
    ///
    /// Each reopened factor meets the uses of the other factors of the flat
    /// product and of the factors reopened before it, so of two reopened
    /// factors binding one name only the later moves, while both move beside
    /// a port of that name. Its colliding flat private bindings are renamed
    /// to fresh dummies inside it alone, to a fixed point, transporting its
    /// regional facts and private owners, and `reopened` tracks the renamed
    /// factor. A colliding use which the factor cannot rename, a bare
    /// reservation such as `mink(4, i)`, instead moves the flat private
    /// bindings of its key elsewhere in the product. That happens on the
    /// product rebuilt with the round's renamed reopened factors, so a
    /// reservation `i` and a renamed pair `j` of `bracket(mink(4, i) P_j Q^j)`
    /// beside `R_i T_i V_j` are resolved together. Ports and bare slots never
    /// move.
    fn with_reopened_factors_freshened(
        &self,
        reopened: &mut [Atom],
    ) -> Result<Option<Self>, TensorInferenceError> {
        let (proofs, _) = self.producer_context();
        let factors = Self::outer_factors(self.expression.as_view()).collect::<Vec<_>>();
        let mut slots = SlotMatcher::default();
        let mut live = ExplicitIndexCounts::default();
        let mut tracked = Vec::new();
        for (position, &factor) in factors.iter().enumerate() {
            match reopened.iter().position(|atom| atom.as_view() == factor) {
                Some(index) => tracked.push((position, index)),
                None => live.append(&InterfaceInference::produced_occurrences(
                    factor, &mut slots, &proofs,
                )?),
            }
        }
        let fresh = OnceCell::new();
        let mut owners = self.proofs.private_owners.clone();
        let mut replaced = vec![None; factors.len()];
        let mut renamed = Vec::new();
        let mut generated = Vec::new();
        let mut pinned = Vec::new();
        for (position, index) in tracked {
            let factor = factors[position];
            let Some(mut region) = Self::closed_factor_region(&proofs, factor)? else {
                let uses = ExplicitIndexCounts::from_atom(factor, &mut slots);
                pinned.extend(
                    uses.entries()
                        .map(|(slot, _)| slot.rep().base().slot(slot.aind()))
                        .filter(|&key| live.count(key) != 0),
                );
                live.append(&uses);
                continue;
            };
            region.proofs.private_owners = owners.clone();
            // Rebuilding a renamed region can merge spellings and expose a
            // binding which was scoped before, so the region is freshened to
            // its own fixed point before the product is rebuilt and checked.
            let mut freshened = false;
            for _ in 0..Self::FRESHENING_ROUNDS {
                let colliding = region
                    .index_bindings()?
                    .flat_private()
                    .iter()
                    .copied()
                    .filter(|&key| live.count(key) != 0)
                    .collect::<Vec<_>>();
                if colliding.is_empty() {
                    break;
                }
                let fresh = fresh.get_or_init(|| Self::reserved_dummies([self]));
                region = region
                    .freshened_private_bindings(|key| colliding.contains(&key), fresh)?
                    .into_owned();
                freshened = true;
            }
            if freshened {
                owners.clone_from(&region.proofs.private_owners);
                let atom = if Self::bracket_payload(factor).is_some() {
                    FunctionBuilder::new(SPENSO_TAG.bracket)
                        .add_arg(&region.expression)
                        .finish()
                } else {
                    region.expression.clone()
                };
                renamed.push((index, atom.clone()));
                replaced[position] = Some(atom);
                generated.push(region.proofs.clone());
            }
            let uses = region.outer_index_counts()?;
            let bindings = region.index_bindings()?;
            pinned.extend(
                uses.entries()
                    .map(|(slot, _)| slot.rep().base().slot(slot.aind()))
                    .filter(|&key| live.count(key) != 0 && !bindings.flat_private().contains(&key)),
            );
            live.append(&uses);
        }
        for (index, atom) in renamed {
            reopened[index] = atom;
        }
        let mut rebuilt = (!generated.is_empty()).then(|| {
            factors
                .iter()
                .zip(replaced)
                .map(|(factor, replaced)| replaced.unwrap_or_else(|| factor.to_owned()))
                .product::<Atom>()
        });
        if !pinned.is_empty() {
            // The other factors move apart from a pinned reservation on the
            // product rebuilt with this round's renamed reopened factors. That
            // product is checked only once they moved: each renaming alone
            // leaves the other's collision in place.
            let staged = match rebuilt.take() {
                None => Cow::Borrowed(self),
                Some(expression) => {
                    self.proofs.require_admitted()?;
                    let mut staged = Self::from_validated_parts(expression, self.structure.clone());
                    staged
                        .proofs
                        .inherit_interfaces(iter::once(&proofs).chain(&generated));
                    staged.proofs.private_owners.clone_from(&owners);
                    Cow::Owned(staged)
                }
            };
            let fresh = Self::reserved_dummies([staged.as_ref()]);
            if let Cow::Owned(freshened) =
                staged.freshened_private_bindings(|key| pinned.contains(&key), &fresh)?
            {
                return Ok(Some(freshened));
            }
            rebuilt = match staged {
                Cow::Owned(staged) => Some(staged.expression),
                Cow::Borrowed(_) => None,
            };
        }
        let Some(expression) = rebuilt else {
            return Ok(None);
        };
        let mut freshened = self
            .borrowed_with_proofs(&proofs)
            .with_generated_expression("freshen_reopened_scopes", expression, &generated)?;
        freshened.proofs.private_owners = owners;
        Ok(Some(freshened))
    }

    /// The admitted region of the payload `s` of a closed scalar
    /// `bracket(s)`, read from the carrier's `proofs`. Another value, a
    /// bracket of several factors and an open or tensor-free bracket are
    /// `None`.
    ///
    /// # Errors
    /// Returns an admission error if the carrier lacks the payload's facts.
    pub(super) fn closed_bracket_region(
        proofs: &TensorProofs,
        value: AtomView<'_>,
    ) -> Result<Option<Self>, TensorInferenceError> {
        match Self::bracket_payload(value) {
            Some(payload) => Self::closed_region(proofs, payload, value),
            None => Ok(None),
        }
    }

    /// The admitted region of a closed scalar factor: the payload `s` of
    /// `bracket(s)`, as [`Self::closed_bracket_region`], or the factor itself,
    /// such as the unbracketed `dot(Q_i, P)`. An open or tensor-free factor is
    /// `None`.
    ///
    /// # Errors
    /// Returns an admission error if the carrier lacks the factor's facts.
    fn closed_factor_region(
        proofs: &TensorProofs,
        factor: AtomView<'_>,
    ) -> Result<Option<Self>, TensorInferenceError> {
        let payload = Self::bracket_payload(factor).unwrap_or(factor);
        Self::closed_region(proofs, payload, factor)
    }

    /// The admitted scalar region of `payload`, written as `value`.
    fn closed_region(
        proofs: &TensorProofs,
        payload: AtomView<'_>,
        value: AtomView<'_>,
    ) -> Result<Option<Self>, TensorInferenceError> {
        if !InterfaceInference::contains_tensor_symbol(payload) {
            return Ok(None);
        }
        let interface = proofs
            .admitted_interface(payload)
            .or_else(|| proofs.admitted_interface(value))
            .ok_or_else(|| {
                TensorInferenceError::invalid(
                    "a closed scalar factor is missing its admitted interface",
                )
            })?;
        if !interface.logical_slots().is_empty() {
            return Ok(None);
        }
        let region = proofs
            .region_with_interface(payload, interface)
            .ok_or_else(|| {
                TensorInferenceError::invalid("a closed scalar carrier is unpublished")
            })?;
        Ok(Some(region))
    }

    /// Validate the live payload with its public interface, discarding
    /// cached bindings.
    ///
    /// Normalization can expose pairs which no operand bound at its outer
    /// scope, as a reopened closed power or a summand merged after its
    /// bracket was removed. The producer's account counts every live use of
    /// the payload, so an exposed pair is checked once; a pair absorbed into
    /// a power is scoped again. A payload which normalized to zero, as
    /// `s (t - bracket(t))` once the bracket is dropped, binds nothing and
    /// drops its private owners instead; see [`Self::retire_zero_owners`].
    ///
    /// # Errors
    /// Returns an admission error if the retained regional facts are invalid
    /// or a live key is used more than twice.
    pub(in crate::tensor) fn revalidate_live_indices(
        &mut self,
    ) -> Result<(), TensorInferenceError> {
        self.work = Default::default();
        if self.expression.is_zero() {
            self.retire_zero_owners();
            return Ok(());
        }
        Ok(self.live_index_counts()?.validate()?)
    }
}
