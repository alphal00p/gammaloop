use spenso::network::library::DummyLibrary;
use spenso::network::parsing::ParseState;
use spenso::network::parsing::{
    LeafInterfaceCache, ParseSettings, SchoonschipExpansionMode, ShorthandParsing,
    StrictTensorFilter,
};
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::OrderedStructure;
use spenso::structure::abstract_index::{AbstractIndex, DUMMY_INDEX_TAG};
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::LibraryRep;
use spenso::structure::slot::{AbsInd, DummyAind, IsAbstractSlot, ParseableAind, SlotMatcher};
use std::collections::{HashMap, HashSet};
use std::sync::Arc;
use symbolica::atom::{Atom, AtomCore, AtomType, AtomView, FunctionBuilder, Symbol};

use crate::NetworkToolingError;
use crate::shorthands::schoonschip::DotNormalizer;
use crate::tensor::inference::{InterfaceInference, TensorInferenceError};
use crate::tensor::simplification::observation::DomainObservations;
use crate::tensor::{SymbolicNet, SymbolicNetExt, SymbolicNetParse, SymbolicTensor, TensorProofs};

#[cfg(test)]
use std::cell::Cell;

#[cfg(test)]
thread_local! {
    pub(crate) static DOT_NOTATION_PASSES: Cell<usize> = const { Cell::new(0) };
}

pub(crate) mod bracket;
pub mod chain;
pub mod metric;
pub mod schoonschip;

impl SymbolicTensor<PartialStructure> {
    /// Normalize index-free scalar-product notation without contracting indexed factors.
    pub fn to_dots(&self) -> Result<Self, TensorInferenceError> {
        let observed = self.work.observations();
        if observed
            .is_some_and(|facts| facts.is_terminal_polynomial() && !facts.needs_dot_normalization())
        {
            return Ok(self.clone());
        }
        // Notation does not change the open boundary or introduce an identity.
        // Retain the producer's terminal proof rather than observing the output.
        let facts = (self.is_certified_terminal_polynomial() || self.is_certified_closed_scalar())
            .then(|| DomainObservations::terminal_polynomial(&self.structure, false));
        #[cfg(test)]
        DOT_NOTATION_PASSES.with(|count| count.set(count.get() + 1));
        self.with_identity_result(
            DotNormalizer::notation(
                self.expression().as_view(),
                SlotMatcher::with_leaf_interfaces([self
                    .proofs
                    .leaf_interfaces
                    .read_cache()
                    .unwrap_or_default()]),
            ),
            facts,
        )
    }

    /// Open dots into symbolic indexed contractions, retaining other shorthands.
    /// This does not expand a numerator or evaluate finite tensor components.
    pub fn undo_dots(&self) -> Result<Self, TensorInferenceError> {
        let (mut proofs, leaves) = self.producer_context();
        let mut produced = Vec::new();
        let expression = DotNormalizer::unfold::<AbstractIndex>(
            self.expression.as_view(),
            Some((&proofs, leaves)),
            &mut produced,
            false,
        )?;
        proofs.publish_interfaces(
            expression.as_view(),
            self.structure.clone(),
            produced.iter(),
        );
        self.borrowed_with_proofs(&proofs)
            .with_materialized_expression("undo_dots", expression)
    }

    /// Open traces, chains, inner products (`dot`/`g`/`♭`), and Schoonschip
    /// compact-vector contractions into explicit indexed contractions while
    /// preserving tensor interfaces and outer factorization.
    pub fn undo_shorthands(&self) -> Result<Self, TensorInferenceError> {
        let opened = self.undo_trace()?.undo_chain()?;
        let (mut proofs, leaves) = opened.producer_context();
        let mut produced = Vec::new();
        let expression = DotNormalizer::unfold::<AbstractIndex>(
            opened.expression.as_view(),
            Some((&proofs, leaves)),
            &mut produced,
            true,
        )?;
        if expression.as_view() == opened.expression.as_view() {
            return Ok(opened);
        }
        proofs.publish_interfaces(
            expression.as_view(),
            opened.structure.clone(),
            produced.iter(),
        );
        opened
            .borrowed_with_proofs(&proofs)
            .with_materialized_expression("undo_shorthands", expression)
    }

    /// Expand one bracket payload with scope-preserving algebra and lift scalar
    /// factors (including a UV rescaling variable `scale`) outside `spenso::bracket`,
    /// preserving each indexed product's contraction scope and regional metadata.
    pub fn expose_scale_from_bracket_payload(
        &self,
        scale: Symbol,
    ) -> Result<Self, TensorInferenceError> {
        let expanded = self
            .expose_scale_from_brackets(scale)?
            .expanded(None, false)?;
        let (mut proofs, _) = expanded.producer_context();
        let term_interface = expanded.structure().clone();
        let mut rewrite_term = |term: AtomView<'_>| -> Atom {
            let mut scalar = Atom::one();
            let mut indexed = Atom::one();
            let mut classify = |factor: AtomView<'_>| {
                if contains_tensor_slot(factor) {
                    indexed *= factor;
                } else {
                    scalar *= factor;
                }
            };
            if let AtomView::Mul(factors) = term {
                for factor in factors {
                    classify(factor);
                }
            } else {
                classify(term);
            }
            if indexed.is_one() {
                scalar
            } else {
                let bracket = FunctionBuilder::new(SPENSO_TAG.bracket)
                    .add_arg(&indexed)
                    .finish();
                proofs.retain_interface(indexed.as_view(), term_interface.clone());
                proofs.retain_interface(bracket.as_view(), term_interface.clone());
                scalar * bracket
            }
        };
        let rewritten = if let AtomView::Add(terms) = expanded.expression().as_view() {
            Atom::sum(terms.iter().map(&mut rewrite_term))
        } else {
            rewrite_term(expanded.expression().as_view())
        };
        proofs.retain_interface(rewritten.as_view(), term_interface.clone());
        proofs.publish_interfaces(
            rewritten.as_view(),
            term_interface,
            std::iter::once(&expanded.proofs),
        );
        expanded
            .borrowed_with_proofs(&proofs)
            .with_materialized_expression("expose_scale_from_bracket_payload", rewritten)
    }

    /// Pull scalar factors (in particular a UV rescaling variable `scale`) out
    /// of `spenso::bracket(...)` wrappers while preserving each indexed
    /// product's contraction scope and all admitted regional metadata.
    pub fn expose_scale_from_brackets(&self, scale: Symbol) -> Result<Self, TensorInferenceError> {
        if !self.expression.contains_symbol(SPENSO_TAG.bracket) {
            return Ok(self.clone());
        }
        let (mut proofs, _) = self.producer_context();
        let mut produced = Vec::new();
        let mut error = None;
        let expression = self.expression.replace_map(|node, _, output| {
            if error.is_some() {
                return;
            }
            let AtomView::Fun(fun) = node else { return };
            let head = fun.get_symbol();
            if SPENSO_TAG.is_scalar_metadata(head) {
                **output = node.to_owned();
                return;
            }
            if head != SPENSO_TAG.bracket || fun.get_nargs() != 1 {
                return;
            }
            let payload = fun.iter().next().expect("bracket has one argument");
            if !payload.contains_symbol(scale) {
                **output = node.to_owned();
                return;
            }
            let Some(interface) = proofs
                .admitted_interface(payload)
                .or_else(|| proofs.admitted_interface(node))
            else {
                error = Some(TensorInferenceError::invalid(
                    "bracket payload is missing its admitted interface",
                ));
                return;
            };
            let Some(region) = proofs.region_with_interface(payload, interface) else {
                error = Some(TensorInferenceError::invalid(
                    "bracket payload is missing its index history",
                ));
                return;
            };
            let exposed = match region.expose_scale_from_bracket_payload(scale) {
                Ok(exposed) => exposed,
                Err(err) => {
                    error = Some(err);
                    return;
                }
            };
            **output = exposed.expression.clone();
            produced.push(exposed.proofs);
        });
        if let Some(error) = error {
            return Err(error);
        }
        if expression.as_view() == self.expression.as_view() {
            return Ok(self.clone());
        }
        proofs.publish_interfaces(
            expression.as_view(),
            self.structure.clone(),
            produced.iter(),
        );
        self.borrowed_with_proofs(&proofs)
            .with_materialized_expression("expose_scale_from_brackets", expression)
    }

    /// Expose chain factors with fresh compatible dummy indices and unchanged endpoints.
    pub fn undo_chain(&self) -> Result<Self, TensorInferenceError> {
        let (proofs, leaves) = self.producer_context();
        let state = ParseState::<AbstractIndex>::default().with_leaf_interfaces(leaves.clone());
        state.reserve_indices(self.expression().as_view());
        let mut error = None;
        let expression = self.expression().replace_map(|value, context, output| {
            let AtomView::Fun(chain) = value else { return };
            if SPENSO_TAG.is_scalar_metadata(chain.get_symbol()) {
                **output = value.to_owned();
                return;
            }
            if chain.get_symbol() != SPENSO_TAG.chain {
                return;
            }
            let unfolded = state.materialize_indexed_chain_with(chain, &mut |_, generated| {
                let written = leaves
                    .lock()
                    .expect("leaf interface cache is not poisoned")
                    .get(generated.get_data())
                    .cloned();
                let Some((true, written)) = written else {
                    return;
                };
                if let Err(reason) = proofs.retain_leaf_ports(generated, written) {
                    error = Some(reason);
                }
            });
            match unfolded {
                Ok(unfolded) => {
                    **output = if context.parent_type == Some(AtomType::Pow) {
                        let bracket = FunctionBuilder::new(SPENSO_TAG.bracket)
                            .add_arg(unfolded)
                            .finish();
                        if let Some(interface) = self.admitted_interface(value) {
                            proofs.retain_interface(bracket.as_view(), interface);
                        }
                        bracket
                    } else {
                        unfolded
                    };
                }
                Err(reason) => error = Some(TensorInferenceError::invalid(reason)),
            }
        });
        if let Some(error) = error {
            return Err(error);
        }
        self.borrowed_with_proofs(&proofs)
            .with_materialized_expression("undo_chain", expression)
    }

    /// Replace trace notation with a closed chain, without evaluating it.
    pub fn undo_trace(&self) -> Result<Self, TensorInferenceError> {
        let (proofs, _) = self.producer_context();
        let state = ParseState::<AbstractIndex>::default();
        state.reserve_indices(self.expression().as_view());
        let mut error = None;
        let expression = self.expression().replace_map(|value, _, output| {
            let AtomView::Fun(trace) = value else { return };
            if SPENSO_TAG.is_scalar_metadata(trace.get_symbol()) {
                **output = value.to_owned();
                return;
            }
            if trace.get_symbol() != SPENSO_TAG.trace {
                return;
            }
            match state.materialize_indexed_trace(trace) {
                Ok(chain) => {
                    if let Some(interface) = self.admitted_interface(value) {
                        proofs.retain_interface(chain.as_view(), interface);
                    }
                    **output = chain;
                }
                Err(reason) => error = Some(TensorInferenceError::invalid(reason)),
            }
        });
        if let Some(error) = error {
            return Err(error);
        }
        self.borrowed_with_proofs(&proofs)
            .with_materialized_expression("undo_trace", expression)
    }
}

pub trait UndoShorthands {
    #[cfg(test)]
    fn undo_schoonschip<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError>;

    fn undo_dots<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError>;
    fn undo_shorthands<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError>;
    fn undo_chain<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError>;
    fn undo_trace<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError>;
}

impl UndoShorthands for Atom {
    #[cfg(test)]
    fn undo_schoonschip<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError> {
        self.as_view().undo_schoonschip::<Aind>()
    }

    fn undo_dots<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError> {
        self.as_view().undo_dots::<Aind>()
    }

    fn undo_shorthands<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError> {
        self.as_view().undo_shorthands::<Aind>()
    }

    fn undo_chain<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError> {
        self.as_view().undo_chain::<Aind>()
    }

    fn undo_trace<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError> {
        self.as_view().undo_trace::<Aind>()
    }
}

impl<'a> UndoShorthands for AtomView<'a> {
    fn undo_chain<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError> {
        let state = ParseState::<Aind>::default();
        state.reserve_indices(*self);
        let mut error = None;
        let expression = self.replace_map(|value, context, output| {
            let AtomView::Fun(chain) = value else { return };
            if SPENSO_TAG.is_scalar_metadata(chain.get_symbol()) {
                **output = value.to_owned();
                return;
            }
            if chain.get_symbol() != SPENSO_TAG.chain {
                return;
            }
            match state.materialize_indexed_chain(chain) {
                Ok(expression) => {
                    **output = if context.parent_type == Some(symbolica::atom::AtomType::Pow) {
                        symbolica::atom::FunctionBuilder::new(SPENSO_TAG.bracket)
                            .add_arg(expression)
                            .finish()
                    } else {
                        expression
                    };
                }
                Err(reason) => error = Some(reason),
            }
        });
        error.map_or(Ok(expression), |reason| {
            Err(NetworkToolingError::Parse { reason })
        })
    }

    fn undo_dots<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError> {
        DotNormalizer::unfold::<Aind>(*self, None, &mut Vec::new(), false)
    }

    fn undo_shorthands<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError> {
        let opened = self.undo_trace::<Aind>()?.undo_chain::<Aind>()?;
        DotNormalizer::unfold::<Aind>(opened.as_view(), None, &mut Vec::new(), true)
    }

    #[cfg(test)]
    fn undo_schoonschip<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError> {
        let net = self
            .parse_to_symbolic_net::<Aind>(&ParseSettings {
                shorthand_parsing: ShorthandParsing::Expand {
                    schoonschip: SchoonschipExpansionMode {
                        inner_products: false,
                        expand_inside_chains: true,
                        expand_schoonship: true,
                    },
                    trace: false,
                    chain: false,
                },
                ..Default::default()
            })
            .map_err(|error| NetworkToolingError::Parse {
                reason: error.to_string(),
            })?;

        net.simple_execute::<()>()
    }

    fn undo_trace<Aind: AbsInd + DummyAind + ParseableAind>(
        &self,
    ) -> Result<Atom, NetworkToolingError> {
        let state = ParseState::<Aind>::default();
        state.reserve_indices(*self);
        let mut error = None;
        let expression = self.replace_map(|value, _, output| {
            let AtomView::Fun(trace) = value else { return };
            if SPENSO_TAG.is_scalar_metadata(trace.get_symbol()) {
                **output = value.to_owned();
                return;
            }
            if trace.get_symbol() != SPENSO_TAG.trace {
                return;
            }
            match state.materialize_indexed_trace(trace) {
                Ok(chain) => **output = chain,
                Err(reason) => error = Some(reason),
            }
        });
        error.map_or(Ok(expression), |reason| {
            Err(NetworkToolingError::Parse { reason })
        })
    }
}

/// Whether `expression` carries a non-opaque tensor slot or compact representation.
fn contains_tensor_slot(expression: AtomView<'_>) -> bool {
    let mut found = false;
    expression.visitor(&mut |node| {
        if let AtomView::Fun(function) = node {
            let head = function.get_symbol();
            if SPENSO_TAG.is_scalar_metadata(head) {
                return false;
            }
            if head.has_attributes_of(SPENSO_TAG.rep_)
                && (function.get_nargs() == 1 || function.get_nargs() == 2)
            {
                found = true;
                return false;
            }
        }
        !found
    });
    found
}

impl DotNormalizer {
    fn is_compact_contraction<Aind: AbsInd + ParseableAind>(
        value: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> bool {
        let AtomView::Fun(fun) = value else {
            return false;
        };
        let head = fun.get_symbol();
        if head == SPENSO_TAG.dot {
            return true;
        }
        if SPENSO_TAG.is_scalar_metadata(head) {
            return false;
        }
        fun.iter().any(|arg| {
            slots
                .compact_vector_sequence::<Aind>(std::iter::once((0, arg)), false)
                .is_some()
        })
    }

    fn contains_compact_contraction<Aind: AbsInd + ParseableAind>(
        value: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> bool {
        let mut found = false;
        value.visitor(&mut |node| {
            if let AtomView::Fun(fun) = node
                && SPENSO_TAG.is_scalar_metadata(fun.get_symbol())
            {
                return false;
            }
            if Self::is_compact_contraction::<Aind>(node, slots) {
                found = true;
                return false;
            }
            !found
        });
        found
    }

    fn unfold<Aind: AbsInd + DummyAind + ParseableAind>(
        value: AtomView<'_>,
        admission: Option<(&TensorProofs, LeafInterfaceCache)>,
        produced: &mut Vec<TensorProofs>,
        expand_all: bool,
    ) -> Result<Atom, NetworkToolingError> {
        let mut detector = SlotMatcher::default();
        let contains_dots = |value: AtomView<'_>| {
            let mut found = false;
            value.visitor(&mut |node| {
                if let AtomView::Fun(fun) = node {
                    let head = fun.get_symbol();
                    if SPENSO_TAG.is_scalar_metadata(head) {
                        return false;
                    }
                    if head == SPENSO_TAG.dot || InterfaceInference::is_pairing_head(head) {
                        found = true;
                        return false;
                    }
                }
                !found
            });
            found
        };
        let has_target = if expand_all {
            Self::contains_compact_contraction::<Aind>(value, &mut detector)
        } else {
            contains_dots(value)
        };
        if !has_target {
            return Ok(value.to_owned());
        }
        let state = ParseState::<Aind>::default();
        state.reserve_indices(value);
        let mut unfold = |scope: AtomView<'_>| -> Result<Atom, NetworkToolingError> {
            // Preserve the parser's established per-copy scopes when notation
            // occurs inside a power. Ordinary arithmetic outside this selected
            // scope never enters the parser.
            let settings = ParseSettings {
                shorthand_parsing: ShorthandParsing::Expand {
                    schoonschip: SchoonschipExpansionMode {
                        inner_products: true,
                        expand_inside_chains: expand_all,
                        expand_schoonship: expand_all,
                    },
                    trace: false,
                    chain: false,
                },
                ..Default::default()
            }
            .with_strict_tensor_filter(StrictTensorFilter::ContainsReps);
            let net = match &admission {
                Some((proofs, leaves)) => {
                    SymbolicNet::<Aind>::try_from_admitted_view_with_context::<
                        OrderedStructure<LibraryRep, Aind>,
                        _,
                    >(
                        scope,
                        &DummyLibrary::<SymbolicTensor<OrderedStructure<LibraryRep, Aind>>>::new(),
                        &settings,
                        Arc::clone(leaves),
                        Some(*proofs),
                    )
                }
                None => scope.parse_to_symbolic_net::<Aind>(&settings),
            }
            .map_err(|error| NetworkToolingError::Parse {
                reason: error.to_string(),
            })?;
            let mut slots = SlotMatcher::default();
            let mut written = HashSet::new();
            scope.visitor(&mut |value| {
                if let Ok(slot) = slots.parse::<LibraryRep, Aind>(value) {
                    written.insert(slot.aind);
                    return false;
                }
                true
            });
            let expression = net.simple_execute::<()>()?;
            let mut fresh = HashMap::new();
            if let Some((proofs, _)) = &admission {
                let invalid = |reason: TensorInferenceError| NetworkToolingError::Parse {
                    reason: reason.to_string(),
                };
                let interface = proofs.admitted_interface(scope).ok_or_else(|| {
                    invalid(TensorInferenceError::invalid(
                        "dot scope is missing its admitted interface",
                    ))
                })?;
                let source = proofs
                    .region_with_interface(scope, interface)
                    .ok_or_else(|| {
                        invalid(TensorInferenceError::invalid(
                            "dot scope is missing its index history",
                        ))
                    })?;
                let expanded = source
                    .borrowed_with_proofs(proofs)
                    .with_materialized_expression("dot materialization", expression)
                    .map_err(invalid)?;
                expanded.expression.visitor(&mut |value| {
                    if let Ok(slot) = slots.parse::<LibraryRep, Aind>(value) {
                        if (slot.aind.is_dummy()
                            || slot
                                .aind
                                .to_atom()
                                .as_view()
                                .get_symbol()
                                .is_some_and(|symbol| symbol.has_tag(DUMMY_INDEX_TAG)))
                            && !written.contains(&slot.aind)
                        {
                            fresh
                                .entry(slot.aind)
                                .or_insert_with(|| state.fresh_index());
                        }
                        return false;
                    }
                    true
                });
                let renaming = fresh
                    .into_iter()
                    .map(|(from, to)| {
                        Ok((
                            AbstractIndex::from_view(from.to_atom().as_view()).map_err(
                                |error| invalid(TensorInferenceError::invalid(error.to_string())),
                            )?,
                            AbstractIndex::from_view(to.to_atom().as_view()).map_err(|error| {
                                invalid(TensorInferenceError::invalid(error.to_string()))
                            })?,
                        ))
                    })
                    .collect::<Result<HashMap<_, _>, NetworkToolingError>>()?;
                let renamed = expanded.renamed_indices(&renaming).map_err(invalid)?;
                produced.push(renamed.proofs);
                return Ok(renamed.expression);
            }
            // Only names allocated while opening this notation are freshened.
            // Existing bindings and external port identities remain unchanged.
            Ok(expression.replace_map(|value, _, output| {
                if let Ok(slot) = slots.parse::<LibraryRep, Aind>(value)
                    && (slot.aind.is_dummy()
                        || slot
                            .aind
                            .to_atom()
                            .as_view()
                            .get_symbol()
                            .is_some_and(|symbol| symbol.has_tag(DUMMY_INDEX_TAG)))
                    && !written.contains(&slot.aind)
                {
                    let index = *fresh
                        .entry(slot.aind)
                        .or_insert_with(|| state.fresh_index());
                    **output = slot.reindex(index).to_atom();
                }
            }))
        };
        let mut error = None;
        let expression = value.replace_map(|value, _, output| {
            if let AtomView::Fun(fun) = value
                && SPENSO_TAG.is_scalar_metadata(fun.get_symbol())
            {
                **output = value.to_owned();
                return;
            }
            let selected = if expand_all {
                match value {
                    AtomView::Pow(_) => {
                        Self::contains_compact_contraction::<Aind>(value, &mut detector)
                    }
                    AtomView::Fun(_) => Self::is_compact_contraction::<Aind>(value, &mut detector),
                    _ => false,
                }
            } else {
                match value {
                    AtomView::Pow(_) => contains_dots(value),
                    AtomView::Fun(fun) => {
                        let head = fun.get_symbol();
                        head == SPENSO_TAG.dot || InterfaceInference::is_pairing_head(head)
                    }
                    _ => false,
                }
            };
            if selected {
                match unfold(value) {
                    Ok(expression) if expression.as_view() != value => **output = expression,
                    Ok(_) => {}
                    Err(reason) => error = Some(reason),
                }
            }
        });
        error.map_or(Ok(expression), Err)
    }
}

#[cfg(test)]
mod tests {
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::{chain, chain_factor, dot, mink, vector};
    use symbolica::atom::{Atom, AtomCore, FunctionBuilder};
    use symbolica::symbol;
    use symbolica_utils::AtomPrintExt;

    use crate::shorthands::bracket::BracketNormalizer;
    use crate::shorthands::schoonschip::Schoonschip;
    use crate::test_support::test_initialize;

    use super::*;

    #[test]
    fn undo_dots_positive_integer_powers_roundtrip() {
        let _ = test_initialize();
        let product = dot!(
            vector!(powered_dot_p, mink!(4)),
            vector!(powered_dot_q, mink!(4))
        );

        for exponent in [2, 3] {
            let expression = product.clone().pow(Atom::num(exponent));
            let expanded = expression.undo_dots::<AbstractIndex>().unwrap();

            assert_eq!(
                crate::shorthands::schoonschip::DotNormalizer::metric_shorthand_to_dot(
                    (crate::test_support::contracted_atom(
                        BracketNormalizer::normalize(expanded.as_view())
                            .normalize_dots()
                            .as_view()
                    )
                    .unwrap())
                    .as_view()
                ),
                expression,
                "independent contractions must survive power {exponent}"
            );
        }
    }

    #[test]
    fn undo_dots_powers_preserve_factorized_sums() {
        let _ = test_initialize();
        let product = dot!(vector!(sum_p, mink!(4)), vector!(sum_q, mink!(4)));
        let coefficient = (Atom::var(symbol!("dot_coefficient")) + Atom::num(1)).pow(5);
        let expression = coefficient * (product + Atom::num(1)).pow(2);
        let expanded = expression.undo_dots::<AbstractIndex>().unwrap();

        let AtomView::Mul(factors) = expanded.as_view() else {
            panic!("the product of sums must stay factorized: {expanded}");
        };
        assert_eq!(
            factors
                .iter()
                .filter(|factor| matches!(factor, AtomView::Add(_)))
                .count(),
            2,
        );
        assert_eq!(
            crate::shorthands::schoonschip::DotNormalizer::metric_shorthand_to_dot(
                (crate::test_support::contracted_atom(
                    BracketNormalizer::normalize(expanded.as_view())
                        .normalize_dots()
                        .as_view()
                )
                .unwrap())
                .as_view()
            ),
            expression,
        );
    }

    #[test]
    fn undo_dots_powers_reserve_existing_indices() {
        let _ = test_initialize();
        let spectator = vector!(
            reserved_dot_r,
            mink!(4, AbstractIndex::new_dummy_at(1_000_000).to_atom())
        );
        let product = dot!(
            vector!(reserved_dot_p, mink!(4)),
            vector!(reserved_dot_q, mink!(4))
        );
        let expression = spectator * product.pow(2);
        let expanded = expression.undo_dots::<AbstractIndex>().unwrap();

        assert_eq!(
            crate::shorthands::schoonschip::DotNormalizer::metric_shorthand_to_dot(
                (crate::test_support::contracted_atom(
                    BracketNormalizer::normalize(expanded.as_view())
                        .normalize_dots()
                        .as_view()
                )
                .unwrap())
                .as_view()
            ),
            expression,
        );
    }

    #[test]
    fn undo_dots_powers_preserve_self_dual_external_ports() {
        let _ = test_initialize();
        let product = dot!(vector!(open_dot_p, mink!(4)), vector!(open_dot_q, mink!(4)));
        let external = vector!(open_dot_r, mink!(4, mu));
        let norm = dot!(vector!(open_dot_r, mink!(4)), vector!(open_dot_r, mink!(4)));

        for exponent in [2, 3] {
            // Keep the external port and lowered dot in the same powered parser group.
            let expression = spenso::bracket!(&external, &product).pow(exponent);
            let expanded = expression.undo_dots::<AbstractIndex>().unwrap();
            let expected =
                product.pow(exponent) * norm.pow(exponent / 2) * external.pow(exponent % 2);
            assert_eq!(
                crate::shorthands::schoonschip::DotNormalizer::metric_shorthand_to_dot(
                    (crate::test_support::contracted_atom(
                        BracketNormalizer::normalize(expanded.as_view())
                            .normalize_dots()
                            .as_view()
                    )
                    .unwrap())
                    .as_view()
                ),
                expected,
            );
        }
    }

    #[test]
    fn undo_dots_negative_integer_powers_roundtrip() {
        let _ = test_initialize();
        let p = vector!(inverse_dot_p, mink!(4));
        let q = vector!(inverse_dot_q, mink!(4));

        for product in [dot!(p.clone(), q), dot!(p.clone(), p)] {
            for exponent in [-1, -2, -3] {
                let expression = product.clone().pow(Atom::num(exponent));
                let expanded = expression.undo_dots::<AbstractIndex>().unwrap();

                assert!(expanded.contains_symbol(SPENSO_TAG.bracket));
                assert_eq!(expanded.undo_dots::<AbstractIndex>().unwrap(), expanded);
                let normalized = BracketNormalizer::normalize(expanded.as_view()).normalize_dots();
                let planned = crate::shorthands::schoonschip::SlotContraction::new()
                    .contract_factorized(normalized.as_view(), None, true)
                    .map(|plan| {
                        (
                            plan.root,
                            plan.status == crate::tensor::ReductionStatus::Complete,
                        )
                    });
                assert_eq!(
                    crate::shorthands::schoonschip::DotNormalizer::metric_shorthand_to_dot(
                        (crate::test_support::contracted_atom(normalized.as_view()).unwrap())
                            .as_view()
                    ),
                    expression,
                    "the contracted denominator must survive power {exponent}; undone={expanded}; normalized={normalized}; plan={planned:?}"
                );
            }
        }
    }

    #[test]
    fn undo_shorthands_preserves_radial_powers() {
        use symbolica::atom::AtomCore;

        test_initialize();
        for representation in [mink!(4), mink!(dim)] {
            let momentum = vector!(Q, 9, representation);
            let radial = spenso::dot!(&momentum, &momentum);
            for power in [-9, -5, -3, -2, -1, 0, 1, 2, 3, 5, 9] {
                let original = radial.clone().pow(power);
                // Integrated UV conversion runs these three parsing/execution
                // passes in sequence. A cube must stay a cube at every boundary.
                let schoonschip = original.undo_schoonschip::<AbstractIndex>().unwrap();
                assert_eq!(schoonschip, original, "schoonschip, power {power}");
                let chain = schoonschip.undo_chain::<AbstractIndex>().unwrap();
                assert_eq!(chain, original, "chain, power {power}");
                let trace = chain.undo_trace::<AbstractIndex>().unwrap();
                assert_eq!(trace, original, "trace, power {power}");
            }
        }
    }

    #[test]
    fn undo_schoonschip_across_chain() {
        let _ = test_initialize();
        let expr = chain!(
            mink!(4, i),
            mink!(4, j),
            chain_factor!(
                schoonschip_only_factor,
                in,
                out,
                (vector!(compact_p, mink!(4)))
            )
        );

        insta::assert_snapshot!( expr.undo_schoonschip::<AbstractIndex>().unwrap().to_bare_ordered_string(), @"chain(mink(4,i),mink(4,j),schoonschip_only_factor(in,out,mink(4,d_1000000)))*compact_p(mink(4,d_1000000))");
    }

    #[test]
    fn network_tooling_malformed_shorthand_returns_a_parse_error() {
        let _ = test_initialize();
        let expression = FunctionBuilder::new(SPENSO_TAG.dot)
            .add_arg(Atom::var(symbol!("malformed_dot_operand")))
            .finish();

        assert!(matches!(
            expression
                .undo_dots::<AbstractIndex>()
                .expect_err("malformed dot notation should return an error"),
            NetworkToolingError::Parse { reason } if reason.contains("Invalid dot function")
        ));
    }
}

#[cfg(test)]
mod typed_dot_tests {
    use crate::tensor::composition::TensorCompositionError;
    use crate::tensor::inference::tests::{INFERENCE_CALLS, INFERENCE_VISITS};
    use crate::test_support;
    use crate::test_support::test_initialize;
    use spenso::structure::slot::{IsAbstractSlot, SlotMatcher};
    use spenso::tensor_symbol;
    use symbolica::atom::FunctionBuilder;

    use super::*;
    use crate::tensor::SymbolicTensor;
    use spenso::network::library::symbolic::ETS;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::partial::{PartialStructure, PartialStructureExt};
    use spenso::{chain, chain_factor, dot, g, mink, tensor, trace, vector};
    use std::sync::Arc;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use symbolica::atom::AtomCore;
    use symbolica::{function, symbol};

    #[test]
    fn typed_dot_formatting_does_not_contract_explicit_factors() {
        crate::test_support::test_initialize();
        let p = vector!(typed_dot_p, mink!(4));
        let q = vector!(typed_dot_q, mink!(4));
        let compact = SymbolicTensor::infer(g!(&p, &q)).unwrap();
        let expected = dot!(&p, &q);
        let formatted = compact.to_dots().unwrap();
        assert_eq!(formatted.expression(), &expected);
        assert_eq!(formatted.to_dots().unwrap(), formatted);

        let explicit =
            vector!(typed_dot_p, mink!(4, 97001)) * vector!(typed_dot_q, mink!(4, 97001));
        let indexed = SymbolicTensor::infer(explicit.clone()).unwrap();
        assert_eq!(indexed.to_dots().unwrap().expression(), &explicit);
        assert_eq!(indexed.expression(), &explicit);
        let contracted = indexed.contract(Default::default()).unwrap();
        assert_eq!(contracted.to_dots().unwrap().expression(), &expected);
    }

    #[test]
    fn typed_dot_opening_preserves_logical_order_zero_and_factorization() {
        crate::test_support::test_initialize();
        let product = dot!(
            vector!(typed_open_p, mink!(4)),
            vector!(typed_open_q, mink!(4))
        );
        let scalar = (Atom::var(symbol!("typed_dot_coefficient")) + Atom::one()).pow(5);
        let open = tensor!(typed_dot_open, mink!(4, 97011), mink!(4, 97012));
        let expression = &open * &scalar * (product + Atom::one()).pow(2);
        let inferred = SymbolicTensor::infer(expression.clone()).unwrap();
        let mut slots = inferred.structure().logical_slots();
        slots.reverse();
        let source = SymbolicTensor::from_produced_parts(
            expression.clone(),
            PartialStructure::from_logical_slots(slots),
        )
        .unwrap();
        let opened = source.undo_dots().unwrap();
        assert_eq!(opened.structure(), source.structure());
        assert!(!opened.expression().contains_symbol(SPENSO_TAG.dot));
        assert!(
            matches!(opened.expression().as_view(), symbolica::atom::AtomView::Mul(factors)
            if factors.iter().any(|factor| factor == scalar.as_view()))
        );
        assert_eq!(source.expression(), &expression);
        assert_eq!(opened.undo_dots().unwrap(), opened);
        let zero = source.with_rewritten_expression(Atom::Zero).unwrap();
        assert_eq!(zero.to_dots().unwrap(), zero);
        assert_eq!(zero.undo_dots().unwrap(), zero);
    }

    #[test]
    fn typed_dot_formatting_checks_callback_rank_loss_once() {
        crate::test_support::test_initialize();
        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        let dot_head = SPENSO_TAG.dot;
        let head = spenso::tensor_symbol!(
            "typed_dot_rank_loss",
            norm = move |value, out| {
                if value.contains_symbol(dot_head) {
                    seen.fetch_add(1, Ordering::Relaxed);
                    **out = Atom::one();
                }
            }
        );
        let metadata = symbol!("typed_dot_metadata"; Scalar);
        let expression = function!(
            head,
            function!(
                metadata,
                g!(
                    vector!(typed_callback_p, mink!(4)),
                    vector!(typed_callback_q, mink!(4))
                )
            ),
            mink!(4, 97021)
        );
        let source = SymbolicTensor::infer(expression).unwrap();
        calls.store(0, Ordering::Relaxed);
        assert!(source.to_dots().is_err());
        assert_eq!(calls.load(Ordering::Relaxed), 1);
    }

    #[test]
    fn trace_unfolding_preserves_order_and_does_not_evaluate() {
        crate::test_support::test_initialize();
        let trace = trace!(
            mink!(4),
            chain_factor!(notation_A, in, out),
            chain_factor!(notation_B, in, out)
        );
        let source = SymbolicTensor::infer(trace).unwrap();
        let opened = source.undo_trace().unwrap();
        assert_eq!(opened.structure(), source.structure());
        assert!(opened.expression().contains_symbol(SPENSO_TAG.chain));
        assert!(!opened.expression().contains_symbol(SPENSO_TAG.trace));
        let again = source.undo_trace().unwrap();
        assert_ne!(
            opened.expression(),
            again.expression(),
            "independent unfoldings use fresh dummies"
        );
        let explicit = opened.undo_chain().unwrap();
        assert!(!explicit.expression().contains_symbol(SPENSO_TAG.chain));
        SymbolicTensor::validate_atom(explicit.expression()).unwrap();
        let joined = opened.contract(Default::default()).unwrap();
        assert_eq!(joined.expression(), source.expression());
        let empty = SymbolicTensor::infer(trace!(mink!(4)))
            .unwrap()
            .undo_trace()
            .unwrap();
        assert!(empty.expression().contains_symbol(SPENSO_TAG.chain));
        assert_ne!(empty.expression(), &Atom::num(4));
    }

    #[test]
    fn chain_unfolding_materializes_each_projector_factor() {
        use spenso::shadowing::{FactorProjector, ProjectorExpander};

        crate::test_support::test_initialize();
        let a = chain_factor!(projector_unfold_A, in, out);
        let b = chain_factor!(projector_unfold_B, in, out);
        let c = chain_factor!(projector_unfold_C, in, out);
        for projector in [
            FactorProjector::Symmetric,
            FactorProjector::Antisymmetric,
            FactorProjector::Cyclic,
        ] {
            let group = projector.apply([a.clone(), b.clone(), c.clone()]);
            for expression in [
                chain!(mink!(4, 97101), mink!(4, 97102), &group),
                trace!(mink!(4), &group),
            ] {
                let source = SymbolicTensor::infer(expression.clone()).unwrap();
                let opened = source.undo_trace().unwrap().undo_chain().unwrap();
                assert_eq!(opened.structure(), source.structure());
                assert!(!opened.expression().contains_symbol(projector.symbol()));
                assert!(!opened.expression().contains_symbol(SPENSO_TAG.chain));
                SymbolicTensor::validate_atom(opened.expression()).unwrap();
                let expected = SymbolicTensor::infer(expression.expand_projectors())
                    .unwrap()
                    .contract(Default::default())
                    .unwrap();
                let joined = opened.contract(Default::default()).unwrap();
                assert_eq!(joined.expression(), expected.expression());
            }
        }
    }

    #[test]
    fn chain_unfolding_rejects_unexpandable_projectors() {
        use spenso::shadowing::FactorProjector;

        crate::test_support::test_initialize();
        // The existing normalized projector operation bounds its factorial
        // denominator to i64. Do not silently wire an unsupported group as one
        // matrix if that operation cannot expand it.
        let factor = chain_factor!(projector_unfold_large_A, in, out);
        let group = FactorProjector::Symmetric.apply(vec![factor; 21]);
        let expression = chain!(mink!(4, 97111), mink!(4, 97112), group);
        assert!(expression.undo_chain::<AbstractIndex>().is_err());
    }

    #[test]
    fn projector_chain_unfolding_preserves_powers_spectators_and_fresh_copies() {
        use spenso::shadowing::{FactorProjector, ProjectorExpander};

        crate::test_support::test_initialize();
        let trace = trace!(
            mink!(4),
            FactorProjector::Symmetric.apply([
                chain_factor!(projector_power_A, in, out),
                chain_factor!(projector_power_B, in, out),
                chain_factor!(projector_power_C, in, out),
            ])
        );
        let coefficient = (Atom::var(symbol!("projector_spectator")) + Atom::one()).pow(40);
        let source = SymbolicTensor::infer(&coefficient * trace.pow(2)).unwrap();
        let opened = source.undo_trace().unwrap().undo_chain().unwrap();
        assert!(
            matches!(opened.expression().as_view(), AtomView::Mul(product)
            if product.iter().any(|factor| factor == coefficient.as_view()))
        );
        let expected = SymbolicTensor::infer(trace.expand_projectors().pow(2))
            .unwrap()
            .contract(Default::default())
            .unwrap();
        assert_eq!(
            opened.contract(Default::default()).unwrap().expression(),
            &(&coefficient * expected.expression())
        );

        let single = SymbolicTensor::infer(trace).unwrap();
        let first = single.undo_trace().unwrap().undo_chain().unwrap();
        let second = single.undo_trace().unwrap().undo_chain().unwrap();
        assert_ne!(first.expression(), second.expression());
        let product = first.expression() * second.expression();
        SymbolicTensor::validate_atom(&product).unwrap();
        assert_eq!(
            SymbolicTensor::infer(product)
                .unwrap()
                .contract(Default::default())
                .unwrap()
                .expression(),
            expected.expression()
        );
    }

    #[test]
    fn chain_unfolding_keeps_factor_ports_and_spectator_factorization() {
        crate::test_support::test_initialize();
        let left = mink!(4, 97071);
        let right = mink!(4, 97072);
        let coefficient = (Atom::var(symbolica::symbol!("notation_weight")) + Atom::one()).pow(40);
        let expression = &coefficient
            * chain!(
                &left,
                &right,
                chain_factor!(notation_order_A, in, out),
                chain_factor!(notation_order_B, in, out)
            );
        let source = SymbolicTensor::infer(expression).unwrap();
        let opened = source.undo_chain().unwrap();
        assert_eq!(opened.structure(), source.structure());
        assert!(
            matches!(opened.expression().as_view(), AtomView::Mul(product)
            if product.iter().any(|factor| factor == coefficient.as_view()))
        );
        let first = spenso::tensor_symbol!(notation_order_A);
        let second = spenso::tensor_symbol!(notation_order_B);
        let mut ports = std::collections::HashMap::new();
        opened.expression().visitor(&mut |value| {
            if let AtomView::Fun(function) = value
                && (function.get_symbol() == first || function.get_symbol() == second)
            {
                ports.insert(
                    function.get_symbol(),
                    function.iter().map(|a| a.to_owned()).collect::<Vec<_>>(),
                );
            }
            true
        });
        assert_eq!(ports[&first][0], left);
        assert_eq!(ports[&first][1], ports[&second][0]);
        assert_eq!(ports[&second][1], right);
    }

    #[test]
    fn unfolded_generic_chain_retains_generated_leaf_interfaces() {
        test_initialize();
        let source = SymbolicTensor::infer(chain!(
            mink!(4, 97081),
            mink!(4, 97082),
            chain_factor!(retained_chain_A, in, out),
            chain_factor!(retained_chain_B, in, out)
        ))
        .unwrap();
        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        let opened = source.undo_chain().unwrap();
        assert_eq!(INFERENCE_CALLS.with(Cell::get), 0);
        let AtomView::Mul(product) = opened.expression().as_view() else {
            panic!("two matrix factors remain a product");
        };
        for factor in product.iter() {
            let interface = opened.admitted_interface(factor).unwrap();
            assert_eq!(interface.logical_slots().len(), 2);
            assert!(
                opened
                    .admitted_leaf_interfaces()
                    .lock()
                    .unwrap()
                    .contains_key(factor.get_data())
            );
        }
        let network = opened
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert_eq!(network.graph.dangling_indices().len(), 2);
        let executed = network.simple_execute::<()>().unwrap();
        assert_eq!(&executed, opened.expression());
        let contracted = opened.contract(Default::default()).unwrap();
        assert_eq!(contracted.structure(), source.structure());
        assert_eq!(contracted.expression(), source.expression());
        assert_eq!(INFERENCE_CALLS.with(Cell::get), 0);
        assert_eq!(INFERENCE_VISITS.with(Cell::get), 0);
    }

    #[test]
    fn materializers_keep_source_caches_and_generated_generic_vectors() {
        test_initialize();
        let first = tensor_symbol!("retained_generic_dot_A");
        let second = tensor_symbol!("retained_generic_dot_B");
        let compact = FunctionBuilder::new(first).add_arg(mink!(4)).finish();
        let other = FunctionBuilder::new(second).add_arg(mink!(4)).finish();
        let dot = dot!(compact, other);
        for expression in [
            dot.clone(),
            dot.pow(2),
            FunctionBuilder::new(SPENSO_TAG.chain)
                .add_arg(mink!(4, 97181))
                .add_arg(mink!(4, 97182))
                .finish(),
            chain!(
                mink!(4, 97181),
                mink!(4, 97182),
                chain_factor!(retained_source_chain_A, in, out),
                chain_factor!(retained_source_chain_B, in, out),
            ),
            trace!(mink!(4), chain_factor!(retained_source_trace_A, in, out)),
        ] {
            let source = SymbolicTensor::infer(expression).unwrap();
            let leaves = source.admitted_leaf_interfaces().lock().unwrap().clone();
            INFERENCE_CALLS.with(|count| count.set(0));
            INFERENCE_VISITS.with(|count| count.set(0));
            let opened = source
                .undo_trace()
                .unwrap()
                .undo_chain()
                .unwrap()
                .undo_dots()
                .unwrap();
            let network = opened
                .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
                .unwrap();
            assert_eq!(network.graph.dangling_indices().len(), source.rank());
            let executed = network.simple_execute::<()>().unwrap();
            assert!(!executed.is_zero());
            assert_eq!(opened.structure(), source.structure());
            assert_eq!(*source.admitted_leaf_interfaces().lock().unwrap(), leaves);
            assert_eq!(INFERENCE_CALLS.with(Cell::get), 0);
            assert_eq!(INFERENCE_VISITS.with(Cell::get), 0);
        }
    }

    #[test]
    fn independently_unfolded_dots_use_disjoint_dummy_names() {
        crate::test_support::test_initialize();
        let source = SymbolicTensor::infer(spenso::dot!(
            vector!(notation_copy_p, mink!(4)),
            vector!(notation_copy_q, mink!(4))
        ))
        .unwrap();
        let first = source.undo_dots().unwrap();
        let second = source.undo_dots().unwrap();
        assert_ne!(first.expression(), second.expression());
        let product = first.expression() * second.expression();
        SymbolicTensor::validate_atom(&product).unwrap();
        let contracted = SymbolicTensor::infer(product)
            .unwrap()
            .contract(Default::default())
            .unwrap()
            .to_dots()
            .unwrap();
        assert_eq!(contracted.expression(), &source.expression().pow(2));
    }

    #[test]
    fn dot_notation_normalizes_compact_scalars_without_index_contractions() {
        crate::test_support::test_initialize();
        let compact = spenso::g!(vector!(notation_p, mink!(4)), vector!(notation_q, mink!(4)));
        let source = SymbolicTensor::infer(compact.clone()).unwrap();
        assert_eq!(
            source.expression(),
            &compact,
            "construction does not canonicalize this spelling"
        );
        let dotted = source.to_dots().unwrap();
        assert_ne!(dotted.expression(), &compact);
        assert!(dotted.expression().contains_symbol(SPENSO_TAG.dot));
        let indexed = vector!(notation_explicit_p, mink!(4, 97081)).pow(2);
        let source = SymbolicTensor::infer(indexed.clone()).unwrap();
        assert_eq!(source.to_dots().unwrap().expression(), &indexed);
    }

    #[test]
    fn opening_dot_notation_records_its_allocated_dummy_pair() {
        test_support::test_initialize();
        let source = SymbolicTensor::infer(dot!(
            vector!(allocated_dot_p, mink!(4)),
            vector!(allocated_dot_q, mink!(4))
        ))
        .unwrap();
        let opened = source.undo_dots().unwrap();
        assert!(opened.is_scalar());
        let mut slots = SlotMatcher::default();
        let mut allocated = None;
        opened.expression().visitor(&mut |node| {
            if let Ok(slot) = slots.parse::<LibraryRep, AbstractIndex>(node) {
                allocated.get_or_insert(slot);
                return false;
            }
            true
        });
        let slot = allocated.expect("opening a dot allocates its contraction index");
        let extra = SymbolicTensor::infer(
            FunctionBuilder::new(tensor_symbol!("allocated_dot_third_use"))
                .add_arg(slot.to_atom())
                .finish(),
        )
        .unwrap();
        assert!(matches!(opened.multiply(&extra),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { index, occurrences: 3 })
                if index == slot.aind()
        ));
    }

    #[test]
    fn undo_shorthands_preserves_interfaces_and_outer_factorization() {
        use crate::dirac::AGS;
        use spenso::structure::representation::{Minkowski, RepName};

        test_support::test_initialize();
        let a = Atom::var(symbol!("undo_shorthands_a"));
        let b = Atom::var(symbol!("undo_shorthands_b"));
        let c0 = Atom::var(symbol!("undo_shorthands_c0"));
        let sum = &a + &b;
        let flat = ETS.flat.call((
            vector!(undo_shorthands_p, mink!(4)) / c0.pow(2),
            vector!(undo_shorthands_q, mink!(4)),
        ));
        let factored = SymbolicTensor::infer(&sum * &flat).unwrap();
        let opened = factored.undo_shorthands().unwrap();
        assert!(opened.is_scalar());
        assert_eq!(opened.structure(), factored.structure());
        // Outer `(a + b)` stays factorized while `♭` opens into explicit indices.
        assert!(
            matches!(opened.expression().as_view(), AtomView::Mul(mul) if mul.iter().any(|factor| factor == sum.as_view())),
            "outer sum factor must stay unexpanded: {}",
            opened.expression()
        );
        assert!(
            !opened.expression().contains_symbol(SPENSO_TAG.chain)
                && opened
                    .expression()
                    .as_view()
                    .to_canonical_string()
                    .contains("d_")
        );
        let expected_contracted =
            &sum * ETS.flat.call((
                vector!(undo_shorthands_p, mink!(4)),
                vector!(undo_shorthands_q, mink!(4)),
            )) / c0.pow(2);
        assert_eq!(
            opened.contract(Default::default()).unwrap().expression(),
            &expected_contracted
        );

        let bis4 = crate::representations::Bispinor {}.new_rep(4);
        let gamma_slashed = SymbolicTensor::infer(AGS.gamma.call((
            bis4.to_symbolic([Atom::var(symbol!("undo_shorthands_i"))]),
            bis4.to_symbolic([Atom::var(symbol!("undo_shorthands_j"))]),
            vector!(undo_shorthands_k, mink!(4)),
        )))
        .unwrap();
        let opened_gamma = gamma_slashed.undo_shorthands().unwrap();
        assert_eq!(opened_gamma.structure(), gamma_slashed.structure());
        assert_eq!(
            opened_gamma
                .contract(Default::default())
                .unwrap()
                .expression(),
            gamma_slashed
                .contract(Default::default())
                .unwrap()
                .expression()
        );

        let mink4 = Minkowski {}.new_rep(4);
        let flat_pow = SymbolicTensor::infer(
            Atom::one()
                / (ETS.flat.call((
                    vector!(undo_shorthands_r, mink4.to_symbolic([])),
                    vector!(undo_shorthands_r, mink4.to_symbolic([])),
                )) + &a),
        )
        .unwrap();
        let opened_pow = flat_pow.undo_shorthands().unwrap();
        assert!(opened_pow.is_scalar());
        assert_eq!(opened_pow.structure(), flat_pow.structure());

        // Opaque `Scalar` metadata heads carrying shorthand-like syntax must be pruned
        // during detection and rewriting across trace, chain, dot, and full passes.
        let meta = symbol!("undo_shorthands_opaque_meta"; Scalar);
        let x = Atom::var(symbol!("undo_shorthands_x"));
        let y = Atom::var(symbol!("undo_shorthands_y"));
        let opaque_payloads = [
            meta.call(SPENSO_TAG.dot.call((&x, &y))),
            meta.call(SPENSO_TAG.chain.call((&x, &y))),
            meta.call(SPENSO_TAG.trace.call(&x)),
            meta.call(ETS.flat.call((&x, &y))),
        ];
        for opaque in opaque_payloads {
            let admitted = SymbolicTensor::infer(opaque.clone()).unwrap();
            assert_eq!(admitted.undo_trace().unwrap().expression(), &opaque);
            assert_eq!(admitted.undo_chain().unwrap().expression(), &opaque);
            assert_eq!(admitted.undo_dots().unwrap().expression(), &opaque);
            assert_eq!(admitted.undo_shorthands().unwrap().expression(), &opaque);
            assert_eq!(opaque.undo_shorthands::<AbstractIndex>().unwrap(), opaque);
        }

        // `expose_scale_from_brackets` lifts a scale out of bracketed powers while
        // preserving admitted metadata and independent dummy contraction scopes.
        let scale = symbol!("undo_shorthands_scale");
        let slot = mink!(4, 97201);
        let qi = vector!(undo_shorthands_q_colliding, &slot) / scale;
        let ai = vector!(undo_shorthands_a_colliding, &slot);
        let bi = vector!(undo_shorthands_b_colliding, &slot);
        let ci = vector!(undo_shorthands_c_colliding, &slot);
        let bracketed = SymbolicTensor::infer(
            FunctionBuilder::new(SPENSO_TAG.bracket)
                .add_arg(
                    (Atom::one() + &qi * &bi) * &ai * &ci - (Atom::one() + &qi * &ci) * &ai * &bi,
                )
                .finish()
                .pow(-1),
        )
        .unwrap();
        let exposed = bracketed.expose_scale_from_brackets(scale).unwrap();
        assert!(exposed.is_scalar());
        assert_eq!(exposed.structure(), bracketed.structure());
        let series = exposed
            .expression()
            .series(scale, Atom::Zero, 1)
            .expect("exposed bracket must series-expand cleanly");
        assert_eq!(series.get_trailing_exponent(), 1);

        // Lifting a scale out of `bracket(s * T(i) * V(i))^-1` where `T` has a
        // no-op custom normalizer must compose the new unary bracket from
        // admitted operands with zero re-inference calls or visits.
        let custom_t = tensor_symbol!("undo_shorthands_custom_t", norm = |_, _| {});
        let slot_custom = mink!(4, 97202);
        let custom_bracket = SymbolicTensor::infer(
            FunctionBuilder::new(SPENSO_TAG.bracket)
                .add_arg(
                    Atom::var(scale)
                        * custom_t.call(&slot_custom)
                        * vector!(undo_shorthands_custom_v, &slot_custom),
                )
                .finish()
                .pow(-1),
        )
        .unwrap();
        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        let custom_exposed = custom_bracket.expose_scale_from_brackets(scale).unwrap();
        assert_eq!(INFERENCE_CALLS.with(Cell::get), 0);
        assert_eq!(INFERENCE_VISITS.with(Cell::get), 0);
        assert!(custom_exposed.is_scalar());
        assert_eq!(custom_exposed.structure(), custom_bracket.structure());
        let custom_series = custom_exposed
            .expression()
            .series(scale, Atom::Zero, 1)
            .expect("exposed custom-normalizer bracket must series-expand cleanly");
        assert_eq!(custom_series.get_trailing_exponent(), -1);
    }
}
