//! Factor collection of an admitted payload which keeps its binding scopes.
use super::{InferenceResult, InterfaceInference};
use crate::tensor::SymbolicTensor;
use crate::tensor::composition::{self, ExplicitIndexCounts, FreshDummies, SeparatedDummies};
use spenso::structure::partial::PartialStructure;
use spenso::structure::slot::SlotMatcher;
use std::cell::OnceCell;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};

impl SymbolicTensor<PartialStructure> {
    /// Pull common factors out of the sums of this payload, as
    /// [`AtomCore::collect_factors`] does, keeping every binding scope.
    ///
    /// Collection moves a factor common to every term of a sum into the
    /// enclosing product. A closed pair of a sum which a factor of an
    /// enclosing product also writes, as `i` of `V_i (x A_i B_i + y A_i B_i)`,
    /// is first renamed with fresh dummies, the same in every term, so the
    /// result `(x + y) V_i A_j B_j` writes each name at most twice; see
    /// [`composition::separate_collection_scopes`]. A tensor-bearing power is
    /// kept whole, since collection would raise each factor of its base
    /// separately: `(x A_i B_i + y A_i B_i)^2` contracts `A` with `B`, whereas
    /// `A_i^2 B_i^2` contracts each with itself. Equal tensor powers are still
    /// common factors: `x P_i^2 + y P_i^2` collects to `(x + y) P_i^2`.
    /// Functions are kept whole by collection itself.
    ///
    /// The result keeps the interface and is published as scalar expansion
    /// publishes its renamed scopes.
    ///
    /// # Errors
    /// Returns an admission error if the collected payload writes an index
    /// more than twice in a product or the retained metadata is invalid.
    pub(crate) fn with_collected_factors(&self) -> InferenceResult<Self> {
        let reserved = OnceCell::new();
        let mut record = SeparatedDummies::of(self);
        let separated = composition::separate_collection_scopes(
            self.expression.as_view(),
            &mut FreshDummies::new(
                || {
                    reserved
                        .get_or_init(|| Self::reserved_dummies([self]))
                        .fresh_index()
                },
                &mut record,
            ),
        );
        let source = separated.as_ref().unwrap_or(&self.expression);
        let collected = Self::collected_outside_tensor_powers(source.as_view())?;
        if collected == self.expression {
            return Ok(self.clone());
        }
        if !collected.is_zero() {
            ExplicitIndexCounts::from_atom(collected.as_view(), &mut SlotMatcher::default())
                .validate()?;
        }
        let mut result = self.expansion_result(self.borrowed_parts(), collected)?;
        record.transport(&mut result)?;
        Ok(result)
    }

    /// Collect the factors of `value` with each tensor-bearing power outside
    /// function arguments held by an opaque placeholder function, then restore
    /// the powers.
    ///
    /// Equal powers share a placeholder, so `x P_i^2 + y P_i^2` collects to
    /// `(x + y) P_i^2`: a power is a closed scalar, and equal closed scalars
    /// are one common factor. Collection never joins two equal indexed powers
    /// into `P_i^4`: before it, a sum's pair which an enclosing factor also
    /// writes takes a fresh dummy, so `P_i^2 (x P_i^2 + y P_i^2)` collects to
    /// `(x + y) P_i^2 P_j^2`.
    fn collected_outside_tensor_powers(value: AtomView<'_>) -> InferenceResult<Atom> {
        let mut powers = Vec::<Atom>::new();
        let mut placeholder = None::<Symbol>;
        let mut shield_error = None;
        let shielded = value.replace_map(|node, context, out| {
            // A function's arguments are opaque to collection, and rebuilding
            // one around a placeholder would rerun its normalization callback.
            if context.function_level != 0
                || !matches!(node, AtomView::Pow(_))
                || !InterfaceInference::contains_tensor_symbol(node)
            {
                return;
            }
            let head = match placeholder {
                Some(head) => head,
                None => match Self::expansion_carrier(value, node) {
                    Ok(head) => *placeholder.insert(head),
                    Err(error) => {
                        shield_error.get_or_insert(error);
                        return;
                    }
                },
            };
            let position = powers
                .iter()
                .position(|power| power.as_view() == node)
                .unwrap_or_else(|| {
                    powers.push(node.to_owned());
                    powers.len() - 1
                });
            **out = FunctionBuilder::new(head)
                .add_arg(Atom::num(position as i64))
                .finish();
        });
        if let Some(error) = shield_error {
            return Err(error);
        }
        let collected = shielded.collect_factors();
        let Some(head) = placeholder else {
            return Ok(collected);
        };
        Ok(collected.replace_map(|node, _, out| {
            if let AtomView::Fun(function) = node
                && function.get_symbol() == head
                && let Some(power) = i64::try_from(function.get(0))
                    .ok()
                    .and_then(|position| usize::try_from(position).ok())
                    .and_then(|position| powers.get(position))
            {
                **out = power.clone();
            }
        }))
    }
}
