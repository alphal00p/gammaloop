//! Port planning and composition of admitted symbolic tensors.
//!
//! See the [materialization](SymbolicTensor::materialized) and
//! [matrix composition](SymbolicTensor::compose) examples.

use super::inference::InterfaceInference;
use super::inference::TensorInterface;
use super::{SymbolicTensor, TensorProofs};
use crate::tensor::inference::TensorInferenceError;
use crate::{CookSettings, CookingError};
use ahash::AHashMap;
use spenso::network::library::symbolic::ETS;
use spenso::network::parsing::{
    AtomStructureExt, ChainNestingError, ParseState, StrictTensorFilter,
};
use spenso::network::tags::{SPENSO_TAG, SpensoTags};
use spenso::shadowing;
use spenso::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex};
use spenso::structure::dimension::DIMENSION_SYMBOLS;
use spenso::structure::partial::{
    PartialIndex, PartialSlot, PartialStructure, PartialStructureExt,
};
use spenso::structure::representation::{LibraryRep, LibrarySlot, RepName, Representation};
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatch, SlotMatcher};
use spenso::structure::{Canonicalized, OrderedStructure, SlotIndex, TensorStructure};
#[cfg(test)]
use std::cell::Cell;
use std::cell::OnceCell;
use std::collections::{HashMap, HashSet};
use std::hash::{Hash, Hasher};
use std::{iter, mem};
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomOrView, AtomView, FunctionBuilder, Symbol};
use symbolica::coefficient::CoefficientView;
use symbolica::domains::rational::Rational;
use thiserror::Error;

#[cfg(test)]
mod binding_tests;
mod bindings;
mod chain;
mod counts;
mod expansion;
#[cfg(test)]
mod interface_tests;
mod normalization;
#[cfg(test)]
mod normalization_tests;
mod product;
mod written;

pub(super) use bindings::{IndexBindings, OuterBindings};
pub use counts::validate_explicit_index_occurrences;
pub(crate) use counts::{ExplicitIndexCounts, compare_slot_key};
pub(super) use expansion::{
    CollectionRenaming, FreshDummies, ScopeRenaming, WrapTarget, separate_collection_scopes,
    separate_expansion_scopes,
};
pub(crate) use expansion::{SeparatedDummies, distributed_factors, rewritten_power};
#[cfg(test)]
pub(crate) use written::WRITTEN_SLOT_VISITS;
#[cfg(test)]
pub(super) use written::written_slots;
pub(super) use written::{
    WrittenSlot, rename_index_arguments, visit_written_slot_uses, visit_written_slots,
};

#[cfg(test)]
thread_local! {
    pub(crate) static DUMMY_RESERVATION_WALKS: Cell<usize> = const { Cell::new(0) };
    /// Product spelling walks which [`SymbolicTensor::product_spelling_is_finished`] caches.
    pub(crate) static SPELLING_WALKS: Cell<usize> = const { Cell::new(0) };
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum TraceOrder {
    Cyclic,
    Ordered(usize),
}

impl SymbolicTensor<PartialStructure> {
    /// Admit declared parts before finishing product spelling. Only the live
    /// payload and its declared ports constrain later composition.
    /// See the [admission example](SymbolicTensor).
    ///
    /// # Errors
    /// Rejects invalid source notation or an incompatible declared interface.
    pub fn new(atom: Atom, interface: PartialStructure) -> Result<Self, TensorInferenceError> {
        Self::from_declared_parts(atom, interface)?.finish_parts()
    }

    pub fn rank(&self) -> usize {
        self.structure.canonical().order()
    }

    pub fn is_scalar(&self) -> bool {
        self.rank() == 0
    }

    pub(super) fn index_is_named(index: PartialIndex<AbstractIndex>) -> bool {
        let PartialIndex::Explicit(index) = index else {
            return false;
        };
        // Materialized graph ports still own positional occurrences.
        // Their explicit storage wrapper does not make them named axes.
        CookSettings::index_has_open_port(index).is_ok_and(|open| !open)
    }

    pub(super) fn interface_is_named(interface: &PartialStructure) -> bool {
        interface
            .canonical()
            .external_indices_iter()
            .all(Self::index_is_named)
    }

    /// Construct already selected algebraic survivors without inferring pairs.
    /// Named results come directly from Spenso's canonical structure owner;
    /// positional occurrences retain their current logical correspondence.
    pub(super) fn composite_interface(
        slots: impl IntoIterator<Item = PartialSlot>,
    ) -> PartialStructure {
        let slots = slots.into_iter().collect::<Vec<_>>();
        if slots.iter().all(|slot| Self::index_is_named(slot.aind)) {
            Canonicalized::identity(OrderedStructure::merge_slots(slots))
        } else {
            PartialStructure::from_logical_slots(slots)
        }
    }

    fn has_canonical_layout(&self) -> bool {
        (0..self.rank()).all(|position| {
            self.structure
                .layout()
                .canonical_to_logical_position(position)
                == position
        })
    }

    /// Exact normalized tensor-value equality, including public logical port order.
    /// Derived implementation flags, provenance, cached bindings and proofs
    /// are not mathematical data. Value equality cannot certify identical future
    /// collision checks or interchangeable cached facts.
    pub fn same_value(&self, other: &Self) -> bool {
        self.expression == other.expression
            && self.structure.logical_slots() == other.structure.logical_slots()
    }

    /// Hash the same mathematical data used by `same_value`.
    pub fn hash_value<H: Hasher>(&self, state: &mut H) {
        self.expression.hash(state);
        self.structure.logical_slots().hash(state);
    }

    /// Whether the normalized symbolic payload is exactly zero.
    /// This does not expand the expression or erase the interface of a typed zero.
    pub fn is_zero(&self) -> bool {
        self.expression.is_zero()
    }

    /// Brackets are associative ordered products, not index scopes. Splice only
    /// bracket children; sums and chain/trace binders remain intact.
    fn bracket_product(left: AtomView<'_>, right: AtomView<'_>) -> Atom {
        let product = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(left)
            .add_arg(right)
            .finish();
        Self::normalize_products(product.as_view()).into_owned()
    }

    /// Whether positional tensor syntax needs admission before network parsing.
    /// Parser-supported contractions and scalar metadata keep their own syntax.
    pub fn requires_network_admission(value: AtomView<'_>) -> bool {
        Self::scan_unresolved_ports(value, true)
    }

    /// Ordinary multiplication is safe once tensor slots have identities.
    /// An unresolved occurrence must survive separately and in positional order:
    /// in particular, `bracket(p(rep), p(rep))` must not become `p(rep)^2`.
    pub(super) fn has_unresolved_ports(value: AtomView<'_>) -> bool {
        Self::scan_unresolved_ports(value, false)
    }

    fn scan_unresolved_ports(value: AtomView<'_>, for_network: bool) -> bool {
        if let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(value) {
            return matches!(slot.aind(), AbstractIndex::Open { .. });
        }
        if Representation::<LibraryRep>::try_from(value).is_ok() {
            return true;
        }
        let unresolved = |child| Self::scan_unresolved_ports(child, for_network);
        match value {
            AtomView::Add(sum) => sum.iter().any(unresolved),
            AtomView::Mul(product) => product.iter().any(unresolved),
            AtomView::Pow(power) => unresolved(power.get_base_exp().0),
            // A dot consumes its operands' compact ports. A powered operand
            // can still need lowering before the parser recognizes the dot.
            AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.dot => {
                for_network
                    && fun.iter().any(unresolved)
                    && SlotMatcher::default()
                        .compact_inner_product_parts::<AbstractIndex>(fun)
                        .is_none()
            }
            AtomView::Fun(fun) if fun.get_symbol().is_scalar() => false,
            AtomView::Fun(fun)
                if for_network && InterfaceInference::is_pairing_head(fun.get_symbol()) =>
            {
                let mut matcher = SlotMatcher::default();
                fun.iter().any(|argument| {
                    unresolved(argument)
                        && matcher
                            .compact_vector_sequence::<AbstractIndex>(
                                iter::once((0, argument)),
                                true,
                            )
                            .is_none()
                })
            }
            AtomView::Fun(fun)
                if is_composite_head(fun.get_symbol(), &SPENSO_TAG)
                    || fun.get_symbol() == AIND_SYMBOLS.aind =>
            {
                fun.iter()
                    .skip(usize::from(fun.get_symbol() == SPENSO_TAG.trace))
                    .any(unresolved)
            }
            AtomView::Fun(fun) if value.is_tensorial(StrictTensorFilter::Tagged) => fun
                .iter()
                .filter(|&arg| {
                    direct_structural_port(arg)
                        || matches!(arg, AtomView::Fun(f) if f.get_symbol() == AIND_SYMBOLS.aind)
                })
                .any(unresolved),
            _ => false,
        }
    }

    fn unresolved_factors<'a>(value: AtomView<'a>, factors: &mut Vec<AtomView<'a>>) {
        if let AtomView::Mul(product) = value {
            for factor in product.iter() {
                Self::unresolved_factors(factor, factors);
            }
        } else if Self::has_unresolved_ports(value) {
            factors.push(value);
        }
    }

    /// Whether [`Self::normalize_products`] leaves this payload unchanged.
    ///
    /// A certified normalized product answers directly. Otherwise the walk's
    /// answer is cached with the payload's work, which a changed payload
    /// discards, so an operand whose readiness is not certified, such as one
    /// with unresolved ports or from [`Self::from_declared_parts`], is walked
    /// at most once across repeated products.
    pub(crate) fn product_spelling_is_finished(&self) -> bool {
        self.proofs.normalized_product.get() == Some(&true)
            || *self.work.finished_spelling.get_or_init(|| {
                #[cfg(test)]
                SPELLING_WALKS.with(|walks| walks.set(walks.get() + 1));
                matches!(
                    Self::normalize_products(self.expression.as_view()),
                    AtomOrView::View(_)
                )
            })
    }

    /// Borrow unchanged branches: only bracket removal requires renormalizing
    /// their arithmetic parents.
    pub(super) fn normalize_products(value: AtomView<'_>) -> AtomOrView<'_> {
        #[cfg(feature = "reference-cases")]
        let _phase = crate::reference_cases::timing::scope(
            crate::reference_cases::timing::Phase::OutputNormalization,
        );
        match value {
            AtomView::Add(sum) => {
                let terms: Vec<_> = sum.iter().map(Self::normalize_products).collect();
                if terms.iter().all(|term| matches!(term, AtomOrView::View(_))) {
                    return value.into();
                }
                // Bulk sum construction flattens nested sums, unlike the
                // existing S + S -> 2*S grouping. Retain that grouping and the
                // evaluation order of rounded coefficients and callbacks.
                if terms.iter().all(|term| {
                    !matches!(term.as_view(), AtomView::Add(_))
                        && PortRewriteState::exact_arithmetic(term.as_view())
                }) {
                    Atom::sum(terms).into()
                } else {
                    terms
                        .iter()
                        .fold(Atom::Zero, |sum, term| sum + term.as_view())
                        .into()
                }
            }
            AtomView::Mul(product) => {
                let factors: Vec<_> = product.iter().map(Self::normalize_products).collect();
                if factors
                    .iter()
                    .all(|factor| matches!(factor, AtomOrView::View(_)))
                {
                    return value.into();
                }
                if factors
                    .iter()
                    .all(|factor| PortRewriteState::exact_arithmetic(factor.as_view()))
                {
                    Atom::product(factors).into()
                } else {
                    factors
                        .iter()
                        .fold(Atom::one(), |product, factor| product * factor.as_view())
                        .into()
                }
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                // A tensor base owns its contraction scope as a whole.
                // Removing its bracket lets scalar normalization distribute the
                // power over indexed factors and merge inner and outer dummies.
                if matches!(base, AtomView::Fun(function)
                        if function.get_symbol() == SPENSO_TAG.bracket)
                    && base.is_tensorial(StrictTensorFilter::Tagged)
                {
                    return value.into();
                }
                match Self::normalize_products(base) {
                    AtomOrView::View(_) => value.into(),
                    base => base.as_view().pow(exponent).into(),
                }
            }
            AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.bracket => {
                let mut factors = Vec::new();
                for arg in fun.iter() {
                    let factor = Self::normalize_products(arg).into_owned();
                    if let AtomView::Fun(nested) = factor.as_view()
                        && nested.get_symbol() == SPENSO_TAG.bracket
                    {
                        factors.extend(nested.iter().map(|arg| arg.to_owned()));
                    } else {
                        factors.push(factor);
                    }
                }
                let ordinary = if factors
                    .iter()
                    .all(|factor| PortRewriteState::exact_arithmetic(factor.as_view()))
                {
                    Atom::product(&factors)
                } else {
                    factors
                        .iter()
                        .fold(Atom::one(), |product, factor| product * factor)
                };
                let mut before = Vec::new();
                for factor in &factors {
                    Self::unresolved_factors(factor.as_view(), &mut before);
                }
                let mut after = Vec::new();
                Self::unresolved_factors(ordinary.as_view(), &mut after);
                // Explicit indices survive sorting. Unresolved factors must
                // neither change positional order nor coalesce into powers.
                let normalized = if before != after {
                    FunctionBuilder::new(SPENSO_TAG.bracket)
                        .add_args(factors)
                        .finish()
                } else {
                    ordinary
                };
                if normalized.as_view() == value {
                    value.into()
                } else {
                    normalized.into()
                }
            }
            // Tensor arguments include scalar metadata; chain and trace arguments
            // also own placeholder scopes. Do not rewrite inside those containers.
            _ => value.into(),
        }
    }

    /// Present positional ports in their public logical order. Canonical named
    /// interfaces do not declare a leaf argument order; their payload is shown
    /// verbatim so a free-axis permutation cannot change the tensor's meaning.
    pub fn presentation_atom(&self) -> Atom {
        if Self::interface_is_named(&self.structure) && self.has_canonical_layout() {
            return self.expression.clone();
        }
        let slots = self.structure.logical_slots();
        let mut state = PortRewriteState::new(slots.len());
        state.bulk_arithmetic = PortRewriteState::exact_arithmetic(self.expression.as_view());
        if slots.is_empty() && state.bulk_arithmetic {
            return self.expression.clone();
        }
        reorder_presentation_ports(self.expression.as_view(), &slots, &mut state, false)
    }

    /// The argument order of every tensor leaf in this tensor's logical interface.
    ///
    /// This is the order of [`Self::presentation_atom`], without building an Atom,
    /// so a structured printer can keep addressing the arguments of the unchanged
    /// expression. See [`PresentationPortPlan`] for an example.
    pub fn presentation_port_plan(&self) -> PresentationPortPlan {
        let mut plan = PresentationPortPlan::default();
        if Self::interface_is_named(&self.structure) && self.has_canonical_layout() {
            return plan;
        }
        let slots = self.structure.logical_slots();
        if !slots.is_empty() {
            let root = self.expression.as_view();
            let mut state = PortRewriteState::new(slots.len());
            plan.collect(root, root, &slots, &mut state, false);
        }
        plan
    }
}

/// Where each displayed argument of a tensor leaf comes from, per occurrence.
///
/// Only interface ports move: labels, dummy indices and the terms of a sum, whose
/// order records each term's own port map, keep their positions. Factors claim
/// interface ports from left to right, so the order of a leaf depends on its
/// siblings, and equal leaves can have different orders. Leaves are therefore
/// identified by their position in the expression, not by their value.
///
/// # Examples
///
/// ```
/// use idenso::tensor::{SymbolicTensor, composition::port_atom};
/// use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
/// use spenso::structure::representation::{Minkowski, RepName};
/// use spenso::{structure::abstract_index::AbstractIndex, tensor_symbol};
/// use symbolica::prelude::*;
///
/// let rep = Minkowski {}.new_rep(4).to_lib();
/// let [mu, nu] = [1, 2]
///     .map(|index| rep.slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
/// let leaf = function!(tensor_symbol!("port_plan_doc::T"), 7, port_atom(mu), port_atom(nu));
/// let transposed = SymbolicTensor::new(leaf, PartialStructure::from_logical_slots([nu, mu]))?;
/// let plan = transposed.presentation_port_plan();
/// let root = transposed.expression().as_view();
/// // Display position `i` shows the original argument `order[i]`.
/// assert_eq!(plan.argument_order(root, root), Some(&[0, 2, 1][..]));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PresentationPortPlan {
    /// Orders that differ from the stored one, by the byte offset of their leaf
    /// in the encoded expression.
    orders: AHashMap<usize, Box<[usize]>>,
}

impl PresentationPortPlan {
    /// The display order of `leaf`, or `None` when its arguments stay in place.
    ///
    /// `root` is the planned expression or a clone of it, and `leaf` must be
    /// borrowed from `root`, as the views passed to a printer are. Any other leaf
    /// keeps its order. See [`Self`] for an example.
    pub fn argument_order(&self, root: AtomView<'_>, leaf: AtomView<'_>) -> Option<&[usize]> {
        let order = self.orders.get(&Self::offset(root, leaf)?)?;
        Some(order)
    }

    fn offset(root: AtomView<'_>, leaf: AtomView<'_>) -> Option<usize> {
        let (root, leaf) = (root.get_data().as_ptr_range(), leaf.get_data().as_ptr());
        root.contains(&leaf)
            .then(|| leaf as usize - root.start as usize)
    }

    /// Claim ports in the order of [`reorder_presentation_ports`].
    fn collect(
        &mut self,
        root: AtomView<'_>,
        value: AtomView<'_>,
        slots: &[PartialSlot],
        state: &mut PortRewriteState,
        preserve_additive_order: bool,
    ) {
        match value {
            AtomView::Add(add) => state.across_terms(add.iter(), |state, term| {
                self.collect(root, term, slots, state, true);
            }),
            AtomView::Mul(mul) => {
                for factor in mul.iter().filter(|factor| presents_ports(*factor)) {
                    self.collect(root, factor, slots, state, preserve_additive_order);
                }
            }
            AtomView::Pow(pow) => {
                let (base, _) = pow.get_base_exp();
                self.collect(root, base, slots, state, preserve_additive_order);
            }
            AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.dot => {}
            AtomView::Fun(fun) if is_tensor_leaf_head(fun.get_symbol()) => {
                let order =
                    leaf_argument_order(fun, slots, &mut state.claimed, preserve_additive_order);
                if !order.iter().copied().eq(0..order.len()) {
                    let offset = Self::offset(root, value)
                        .expect("a view of the expression borrows its encoded bytes");
                    self.orders.insert(offset, order.into_boxed_slice());
                }
            }
            AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.trace => {
                for argument in fun.iter().skip(1) {
                    self.collect(root, argument, slots, state, preserve_additive_order);
                }
            }
            AtomView::Fun(fun) => {
                let composite = is_composite_head(fun.get_symbol(), &SPENSO_TAG);
                for argument in fun.iter() {
                    if direct_structural_port(argument) {
                        state.claim(argument, slots);
                    } else if composite && presents_ports(argument) {
                        self.collect(root, argument, slots, state, preserve_additive_order);
                    }
                }
            }
            _ => {}
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PortPair {
    pub left: usize,
    pub right: usize,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct MatrixChannel {
    pub input: usize,
    pub output: usize,
}

impl MatrixChannel {
    fn endpoints_close(input: PartialSlot, output: PartialSlot) -> bool {
        matches!(
            (input.aind, output.aind),
            (PartialIndex::Explicit(left), PartialIndex::Explicit(right)) if left == right
        ) && representations_match(&input, &output)
            && (input.rep().rep.is_self_dual()
                || input.rep().rep.is_base() && output.rep().rep.is_dual())
    }

    /// Remap selected endpoint occurrences into an algebraic output interface.
    ///
    /// `self` addresses the selected survivor order before canonicalization.
    /// Named outputs match complete typed slots, claiming distinct occurrences.
    /// Positional outputs retain that survivor order; only anonymous OpenPortIds
    /// may have been rebased. This uses caller-owned roles, even for a zero.
    ///
    /// # Errors
    ///
    /// Rejects invalid or equal positions, missing endpoint occurrences, or
    /// changed positional correspondence. See [`SymbolicTensor::compose`].
    ///
    /// ```
    /// use idenso::tensor::composition::MatrixChannel;
    /// use spenso::structure::{Canonicalized, OrderedStructure};
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::partial::PartialIndex;
    /// use spenso::structure::representation::{Euclidean, RepName};
    /// let rep = Euclidean {}.new_rep(3).to_lib();
    /// let [input, output] = [9, 3]
    ///     .map(|index| rep.slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
    /// let interface = Canonicalized::identity(OrderedStructure::merge_slots([input, output]));
    /// let selected = MatrixChannel { input: 0, output: 1 };
    /// assert_eq!(selected.remap_output(input, output, &interface)?,
    ///     MatrixChannel { input: 1, output: 0 });
    /// # Ok::<(), idenso::tensor::composition::TensorCompositionError>(())
    /// ```
    pub fn remap_output(
        self,
        input: PartialSlot,
        output: PartialSlot,
        interface: &PartialStructure,
    ) -> Result<Self, TensorCompositionError> {
        if self.input == self.output {
            return Err(TensorCompositionError::DegenerateChannel {
                input: self.input,
                output: self.output,
            });
        }
        let slots = interface.logical_slots();
        validate_position(&slots, self.input)?;
        validate_position(&slots, self.output)?;
        if SymbolicTensor::interface_is_named(interface) {
            let input = slots.iter().position(|slot| *slot == input).ok_or(
                TensorCompositionError::MissingInterfacePort {
                    position: self.input,
                },
            )?;
            let output = slots
                .iter()
                .enumerate()
                .position(|(position, slot)| position != input && *slot == output)
                .ok_or(TensorCompositionError::MissingInterfacePort {
                    position: self.output,
                })?;
            return Ok(Self { input, output });
        }
        for (position, selected) in [(self.input, input), (self.output, output)] {
            let actual = slots[position];
            let same_index = match (selected.aind, actual.aind) {
                (PartialIndex::Open(_), PartialIndex::Open(_)) => true,
                (left, right) => left == right,
            };
            if selected.rep() != actual.rep() || !same_index {
                return Err(TensorCompositionError::MissingInterfacePort { position });
            }
        }
        Ok(self)
    }
}

/// Failures of port planning, explicit-index multiplicity, and tensor composition.
///
/// See the [composition example](SymbolicTensor::compose).
#[derive(Debug, Error)]
pub enum TensorCompositionError {
    #[error("axes {axes:?} are not a permutation of a rank-{rank} interface")]
    InvalidAxisPermutation { rank: usize, axes: Vec<usize> },
    #[error("{0}")]
    InvalidResultInterface(String),
    #[error("{0}")]
    Inference(#[source] Box<TensorInferenceError>),
    #[error(transparent)]
    Cooking(#[from] CookingError),
    #[error(
        "outer product cannot preserve equal explicit indices on compatible port pairs {0:?}; use distinct indices"
    )]
    ExplicitOuterContraction(Vec<PortPair>),
    #[error("port position {position} is outside an interface of rank {rank}")]
    InvalidPort { position: usize, rank: usize },
    #[error("ports {left} and {right} carry incompatible representations")]
    IncompatiblePorts { left: usize, right: usize },
    #[error("explicit ports {left} and {right} do not carry the same abstract index")]
    UnequalExplicitIndices { left: usize, right: usize },
    #[error("tensor multiplication is ambiguous; compatible port pairs are {0:?}")]
    Ambiguous(Vec<PortPair>),
    #[error("the selected tensor does not have an unambiguous two-ended channel")]
    NoMatrixChannel,
    #[error("a two-ended channel requires distinct ports, got ({input}, {output})")]
    DegenerateChannel { input: usize, output: usize },
    #[error("ports ({input}, {output}) do not form an input-to-output propagation channel")]
    InvalidChannelOrientation { input: usize, output: usize },
    #[error("interface port {position} could not be located consistently in the tensor atom")]
    MissingInterfacePort { position: usize },
    #[error(
        "explicit index `{index}` occurs on more than two compatible tensor ports ({occurrences} occurrences)"
    )]
    InvalidExplicitMultiplicity {
        index: AbstractIndex,
        occurrences: usize,
    },
    #[error(transparent)]
    InvalidChainNesting(#[from] ChainNestingError),
    #[error(
        "composition would nest an existing chain or trace; only the primary channel of a root chain can be extended"
    )]
    NestedChainLike,
}

impl From<TensorInferenceError> for TensorCompositionError {
    fn from(error: TensorInferenceError) -> Self {
        match error {
            TensorInferenceError::Composition(error) => error,
            error => Self::Inference(Box::new(error)),
        }
    }
}

fn representation(slot: &PartialSlot) -> Representation<LibraryRep> {
    slot.rep()
}

fn representations_match(left: &PartialSlot, right: &PartialSlot) -> bool {
    representation(left).matches(&representation(right))
}

fn automatically_contractible(left: &PartialSlot, right: &PartialSlot) -> bool {
    if !representations_match(left, right) {
        return false;
    }

    match (left.aind, right.aind) {
        (PartialIndex::Explicit(left), PartialIndex::Explicit(right)) => left == right,
        _ => true,
    }
}

pub fn compatible_pairs(left: &PartialStructure, right: &PartialStructure) -> Vec<PortPair> {
    let mut pairs = left
        .canonical()
        .external_structure_iter()
        .enumerate()
        .flat_map(|(left_position, left_slot)| {
            right
                .canonical()
                .external_structure_iter()
                .enumerate()
                .filter(move |(_, right_slot)| automatically_contractible(&left_slot, right_slot))
                .map(move |(right_position, _)| PortPair {
                    left: left.layout().canonical_to_logical_position(left_position),
                    right: right.layout().canonical_to_logical_position(right_position),
                })
        })
        .collect::<Vec<_>>();
    pairs.sort_unstable_by_key(|pair| (pair.left, pair.right));
    pairs
}

fn is_structured_scalar(value: AtomView<'_>, proofs: &TensorProofs) -> bool {
    if matches!(value, AtomView::Fun(function) if function.get_symbol() == SPENSO_TAG.dot) {
        return true;
    }

    proofs
        .admitted_interface(value)
        .is_some_and(|structure| structure.canonical().is_scalar())
}

fn port_matches(value: AtomView<'_>, expected: PartialSlot) -> bool {
    match expected.aind {
        PartialIndex::Explicit(index) => Slot::<LibraryRep, AbstractIndex>::try_from(value)
            .is_ok_and(|slot| slot.rep() == expected.rep() && slot.aind() == index),
        PartialIndex::Open(_) => {
            Representation::<LibraryRep>::try_from(value)
                .is_ok_and(|representation| representation == expected.rep())
                || Slot::<LibraryRep, AbstractIndex>::try_from(value).is_ok_and(|slot| {
                    slot.rep() == expected.rep()
                        && matches!(slot.aind(), AbstractIndex::Open { .. })
                })
        }
    }
}

fn chain_endpoints_match(value: AtomView<'_>, input: PartialSlot, output: PartialSlot) -> bool {
    let AtomView::Fun(function) = value else {
        return false;
    };
    if function.get_symbol() != SPENSO_TAG.chain {
        return false;
    }
    let mut arguments = function.iter();
    matches!(arguments.next(), Some(value) if port_matches(value, input))
        && matches!(arguments.next(), Some(value) if port_matches(value, output))
}

fn has_transparent_chain_channel(
    value: AtomView<'_>,
    input: PartialSlot,
    output: PartialSlot,
    proofs: &TensorProofs,
) -> bool {
    match value {
        AtomView::Fun(function) if function.get_symbol() == SPENSO_TAG.chain => {
            chain_endpoints_match(value, input, output)
        }
        AtomView::Fun(function) if function.get_symbol().has_tag(&SPENSO_TAG.broadcast) => {
            matches!(function.iter().collect::<Vec<_>>().as_slice(), [argument] if has_transparent_chain_channel(*argument, input, output, proofs))
        }
        AtomView::Fun(function) if shadowing::is_factor_container(function.get_symbol()) => {
            let tensor_arguments = function
                .iter()
                .filter(|argument| {
                    argument.is_tensorial(StrictTensorFilter::Tagged)
                        || has_transparent_chain_channel(*argument, input, output, proofs)
                })
                .collect::<Vec<_>>();
            matches!(tensor_arguments.as_slice(), [argument] if has_transparent_chain_channel(*argument, input, output, proofs))
        }
        AtomView::Mul(product) => {
            let tensor_factors = product
                .iter()
                .filter(|factor| {
                    (factor.is_tensorial(StrictTensorFilter::Tagged)
                        || matches!(
                            factor,
                            AtomView::Fun(function)
                                if shadowing::is_factor_container(function.get_symbol())
                        ))
                        && !is_structured_scalar(*factor, proofs)
                })
                .collect::<Vec<_>>();
            matches!(tensor_factors.as_slice(), [factor] if has_transparent_chain_channel(*factor, input, output, proofs))
        }
        AtomView::Add(sum) => {
            let terms = sum.iter().collect::<Vec<_>>();
            !terms.is_empty()
                && terms
                    .into_iter()
                    .all(|term| has_transparent_chain_channel(term, input, output, proofs))
        }
        _ => false,
    }
}

fn contains_chain_like(value: AtomView<'_>) -> bool {
    match value {
        AtomView::Add(sum) => sum.iter().any(contains_chain_like),
        AtomView::Mul(product) => product.iter().any(contains_chain_like),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            contains_chain_like(base) || contains_chain_like(exponent)
        }
        AtomView::Fun(function) => {
            function.get_symbol() == SPENSO_TAG.chain
                || function.get_symbol() == SPENSO_TAG.trace
                || function.iter().any(contains_chain_like)
        }
        _ => false,
    }
}

/// A scalar coefficient does not bind contextual ports. Preserve it while
/// extending or closing the one root chain; other wrappers retain their scope.
fn root_chain_parts<'a>(value: AtomView<'a>, proofs: &TensorProofs) -> Option<(Atom, FunView<'a>)> {
    match value {
        AtomView::Fun(function) if function.get_symbol() == SPENSO_TAG.chain => {
            Some((Atom::num(1), function))
        }
        AtomView::Mul(product) => {
            let mut chain = None;
            let mut coefficient = Atom::num(1);
            for factor in product.iter() {
                if let AtomView::Fun(function) = factor
                    && function.get_symbol() == SPENSO_TAG.chain
                    && chain.is_none()
                {
                    chain = Some(function);
                } else if !contains_chain_like(factor)
                    && (!factor.is_tensorial(StrictTensorFilter::Tagged)
                        || is_structured_scalar(factor, proofs))
                {
                    coefficient *= factor;
                } else {
                    return None;
                }
            }
            chain.map(|chain| (coefficient, chain))
        }
        _ => None,
    }
}

fn root_chain_channel_is_live(
    value: &SymbolicTensor<PartialStructure>,
    channel: MatrixChannel,
) -> bool {
    value.root_chain_channel() == Some(channel)
}

fn validate_position(
    slots: &[PartialSlot],
    position: usize,
) -> Result<PartialSlot, TensorCompositionError> {
    slots
        .get(position)
        .copied()
        .ok_or(TensorCompositionError::InvalidPort {
            position,
            rank: slots.len(),
        })
}

fn shared_index(
    left: PartialSlot,
    right: PartialSlot,
    positions: PortPair,
) -> Result<Option<AbstractIndex>, TensorCompositionError> {
    if !representations_match(&left, &right) {
        return Err(TensorCompositionError::IncompatiblePorts {
            left: positions.left,
            right: positions.right,
        });
    }

    match (left.aind, right.aind) {
        (PartialIndex::Explicit(left), PartialIndex::Explicit(right)) if left == right => {
            Ok(Some(left))
        }
        (PartialIndex::Explicit(_), PartialIndex::Explicit(_)) => {
            Err(TensorCompositionError::UnequalExplicitIndices {
                left: positions.left,
                right: positions.right,
            })
        }
        (PartialIndex::Explicit(index), PartialIndex::Open(_))
        | (PartialIndex::Open(_), PartialIndex::Explicit(index)) => Ok(Some(index)),
        (PartialIndex::Open(_), PartialIndex::Open(_)) => Ok(None),
    }
}

impl SymbolicTensor<PartialStructure> {
    /// Reserve all written and established interface indices once before a
    /// sequence of allocations. The parser owns serialized collision handling.
    pub fn reserved_dummies<'a>(
        values: impl IntoIterator<Item = &'a Self>,
    ) -> ParseState<AbstractIndex> {
        #[cfg(feature = "reference-cases")]
        let _phase = crate::reference_cases::timing::scope(
            crate::reference_cases::timing::Phase::DummyReservation,
        );
        let state = ParseState::default();
        for value in values {
            value.reserve_indices(
                value
                    .structure
                    .logical_slots()
                    .into_iter()
                    .filter_map(|slot| match slot.aind {
                        PartialIndex::Explicit(index) => Some(index),
                        PartialIndex::Open(_) => None,
                    }),
                &state,
            );
        }
        state
    }
}

impl<S> SymbolicTensor<S> {
    /// Reserve source names through the same borrowed observer for either interface.
    pub(super) fn reserve_indices(
        &self,
        explicit_indices: impl IntoIterator<Item = AbstractIndex>,
        state: &ParseState<AbstractIndex>,
    ) {
        let explicit_indices = explicit_indices.into_iter().collect::<Vec<_>>();
        let mut callback_indices = Vec::new();
        let mut has_written_callback = false;
        let mut expression_reserved = false;
        if let Some(observed) = self.work.observations() {
            for &index in &observed.reserved_indices {
                if index.has_normalization_callback() {
                    has_written_callback = true;
                } else {
                    state.reserve_index(index);
                }
            }
        } else {
            #[cfg(test)]
            DUMMY_RESERVATION_WALKS.with(|count| count.set(count.get() + 1));
            state.reserve_indices(self.expression.as_view());
            expression_reserved = true;
        }
        for index in explicit_indices {
            if index.has_normalization_callback() {
                callback_indices.push(index);
            } else {
                state.reserve_index(index);
            }
        }
        if has_written_callback || !callback_indices.is_empty() {
            if !expression_reserved {
                state.reserve_indices(self.expression.as_view());
            }
            if !callback_indices.is_empty() {
                let mut written_indices = HashSet::new();
                let mut matcher = SlotMatcher::default();
                self.expression.as_view().visitor(&mut |atom| {
                    if let Ok(slot) = matcher.parse::<LibraryRep, AbstractIndex>(atom) {
                        written_indices.insert(slot.aind());
                        return false;
                    }
                    true
                });
                let mut reserved_callbacks = HashSet::new();
                for index in callback_indices {
                    if !written_indices.contains(&index) && reserved_callbacks.insert(index) {
                        state.reserve_index(index);
                    }
                }
            }
        }
    }
}

pub(super) fn is_composite_head(symbol: Symbol, tags: &SpensoTags) -> bool {
    symbol == tags.bracket
        || symbol == tags.chain
        || symbol == tags.trace
        || symbol.has_tag(&tags.broadcast)
        || shadowing::is_factor_container(symbol)
}

pub(super) fn is_tensor_leaf_head(symbol: Symbol) -> bool {
    let tags = &*SPENSO_TAG;
    symbol.has_tag(&tags.tensor) && !is_composite_head(symbol, tags)
}

fn direct_structural_port(value: AtomView<'_>) -> bool {
    Slot::<LibraryRep, AbstractIndex>::try_from(value).is_ok()
        || Representation::<LibraryRep>::try_from(value).is_ok()
}

#[derive(Clone)]
struct PortRewriteState<'a> {
    claimed: Vec<bool>,
    applied: Vec<bool>,
    bulk_arithmetic: bool,
    /// Admitted explicit metadata can expose copies compressed into one power.
    explicit_copies: bool,
    indices: Option<ParseState<AbstractIndex>>,
    proofs: Option<&'a TensorProofs>,
    produced: Option<&'a TensorProofs>,
}

impl PortRewriteState<'_> {
    fn new(rank: usize) -> Self {
        Self {
            claimed: vec![false; rank],
            applied: vec![false; rank],
            bulk_arithmetic: false,
            explicit_copies: false,
            indices: None,
            proofs: None,
            produced: None,
        }
    }

    fn claim(&mut self, port: AtomView<'_>, slots: &[PartialSlot]) {
        if let Some(position) = matching_interface_position(port, slots, &self.claimed) {
            self.claimed[position] = true;
        }
    }

    /// Visit the alternatives of a sum independently. Only a port claimed by every
    /// term is claimed for the factors that follow the sum.
    fn across_terms<'b>(
        &mut self,
        terms: impl IntoIterator<Item = AtomView<'b>>,
        mut visit: impl FnMut(&mut Self, AtomView<'b>),
    ) {
        let initial = self.clone();
        let mut common = None::<Self>;
        for term in terms {
            let mut local = initial.clone();
            visit(&mut local, term);
            if let Some(common) = &mut common {
                for (common, local) in common.claimed.iter_mut().zip(&local.claimed) {
                    *common &= local;
                }
            } else {
                common = Some(local);
            }
        }
        *self = common.unwrap_or(initial);
    }

    fn consumed_vector_port(value: AtomView<'_>) -> Option<AtomView<'_>> {
        let AtomView::Fun(vector) = value else {
            return None;
        };
        if !vector.get_symbol().has_tag(&SPENSO_TAG.rank1) {
            return None;
        }
        let mut matcher = SlotMatcher::default();
        let port = matcher.vector_argument(vector)?;
        matcher.parse_representation::<LibraryRep>(port).ok()?;
        Some(port)
    }

    /// Regroup exact arithmetic only when rebuilding cannot invoke user code.
    /// Metric, projection and slice normalization is intrinsic; callbacks in their
    /// operands are checked too.
    pub(super) fn exact_arithmetic(value: AtomView<'_>) -> bool {
        let mut exact = true;
        let mut slots = SlotMatcher::default();
        value.visitor(&mut |node| {
            exact &= !node.needs_normalization()
                && match node {
                    AtomView::Num(number) => matches!(
                        number.get_coeff_view(),
                        CoefficientView::Natural(..) | CoefficientView::Large(..)
                    ),
                    AtomView::Fun(function) => {
                        let symbol = function.get_symbol();
                        symbol.get_evaluation_info().is_none()
                            && (InterfaceInference::is_pairing_head(symbol)
                                || symbol == DIMENSION_SYMBOLS.slice
                                || symbol.get_normalization_function().is_none())
                    }
                    _ => true,
                };
            if exact && let SlotMatch::Explicit(slot) = slots.classify(node) {
                // Relabelling replaces the complete admitted port. Its index
                // payload is an opaque identity and is never rebuilt here.
                exact = Self::exact_arithmetic(slot.dimension());
                return false;
            }
            exact
        });
        exact
    }
}

pub(crate) fn matching_interface_position(
    value: AtomView<'_>,
    slots: &[PartialSlot],
    claimed: &[bool],
) -> Option<usize> {
    if let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(value) {
        return slots.iter().enumerate().position(|(position, expected)| {
            if claimed[position] || expected.rep() != slot.rep() {
                return false;
            }
            match expected.aind {
                PartialIndex::Explicit(index) => index == slot.aind(),
                // Atom-level open markers are local to a tensor occurrence,
                // while partial-interface IDs are renumbered whenever
                // interfaces are combined or ports are removed.
                PartialIndex::Open(_) => matches!(slot.aind(), AbstractIndex::Open { .. }),
            }
        });
    }

    let representation = Representation::<LibraryRep>::try_from(value).ok()?;
    slots.iter().enumerate().position(|(position, expected)| {
        !claimed[position]
            && expected.rep() == representation
            && matches!(expected.aind, PartialIndex::Open(_))
    })
}

/// Order the arguments of one tensor leaf by the logical interface they expose.
///
/// Display position `i` shows original argument `order[i]`. Matched interface
/// ports are claimed in either case, but are only sorted outside sums. Within a
/// sum, each term's explicit argument order records its map to the shared
/// interface; normalizing it would turn A(i,j) + A(j,i) into A(i,j) + A(i,j).
fn leaf_argument_order(
    leaf: FunView<'_>,
    slots: &[PartialSlot],
    claimed: &mut [bool],
    preserve_additive_order: bool,
) -> Vec<usize> {
    let mut order = (0..leaf.get_nargs()).collect::<Vec<_>>();
    let matched = leaf
        .iter()
        .enumerate()
        .filter_map(|(argument, port)| {
            let interface = matching_interface_position(port, slots, claimed)?;
            claimed[interface] = true;
            Some((interface, argument))
        })
        .collect::<Vec<_>>();
    if !preserve_additive_order {
        let mut logical = matched.clone();
        logical.sort_unstable();
        for ((_, position), (_, argument)) in matched.into_iter().zip(logical) {
            order[position] = argument;
        }
    }
    order
}

/// Whether a factor can expose interface ports, including projector lists whose
/// own head is not a tensor.
fn presents_ports(value: AtomView<'_>) -> bool {
    value.is_tensorial(StrictTensorFilter::Tagged)
        || matches!(value, AtomView::Fun(list) if shadowing::is_factor_container(list.get_symbol()))
}

fn reorder_presentation_ports(
    value: AtomView<'_>,
    slots: &[PartialSlot],
    state: &mut PortRewriteState,
    preserve_additive_order: bool,
) -> Atom {
    match value {
        AtomView::Add(add) => {
            let mut terms = Vec::with_capacity(add.get_nargs());
            state.across_terms(add.iter(), |state, term| {
                terms.push(reorder_presentation_ports(term, slots, state, true));
            });
            if state.bulk_arithmetic && terms.iter().zip(add.iter()).all(|(a, b)| a.as_view() == b)
            {
                value.to_owned()
            } else if state.bulk_arithmetic
                && terms
                    .iter()
                    .all(|term| !matches!(term.as_view(), AtomView::Add(_)))
            {
                Atom::sum(terms)
            } else {
                terms.into_iter().fold(Atom::Zero, |sum, term| sum + term)
            }
        }
        AtomView::Mul(mul) => {
            let factors: Vec<_> = mul
                .iter()
                .map(|factor| {
                    if presents_ports(factor) {
                        reorder_presentation_ports(factor, slots, state, preserve_additive_order)
                    } else {
                        factor.to_owned()
                    }
                })
                .collect();
            if state.bulk_arithmetic
                && factors
                    .iter()
                    .zip(mul.iter())
                    .all(|(a, b)| a.as_view() == b)
            {
                value.to_owned()
            } else if state.bulk_arithmetic {
                Atom::product(factors)
            } else {
                factors
                    .into_iter()
                    .fold(Atom::one(), |product, factor| product * factor)
            }
        }
        AtomView::Pow(pow) => {
            let (base, exponent) = pow.get_base_exp();
            let rewritten = reorder_presentation_ports(base, slots, state, preserve_additive_order);
            if state.bulk_arithmetic && rewritten.as_view() == base {
                value.to_owned()
            } else {
                rewritten.pow(exponent.to_owned())
            }
        }
        // A compact dot has no public ports of its own.
        AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.dot => value.to_owned(),
        AtomView::Fun(fun) if is_tensor_leaf_head(fun.get_symbol()) => {
            let order =
                leaf_argument_order(fun, slots, &mut state.claimed, preserve_additive_order);
            let arguments = fun.iter().collect::<Vec<_>>();
            if state.bulk_arithmetic
                && order
                    .iter()
                    .zip(&arguments)
                    .all(|(&source, argument)| arguments[source] == *argument)
            {
                value.to_owned()
            } else {
                order
                    .into_iter()
                    .fold(FunctionBuilder::new(fun.get_symbol()), |rebuilt, source| {
                        rebuilt.add_arg(arguments[source])
                    })
                    .finish()
            }
        }
        AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.trace => {
            let mut arguments = fun.iter();
            let mut rebuilt = FunctionBuilder::new(fun.get_symbol());
            if let Some(representation) = arguments.next() {
                rebuilt = rebuilt.add_arg(representation);
            }
            for argument in arguments {
                rebuilt = rebuilt.add_arg(reorder_presentation_ports(
                    argument,
                    slots,
                    state,
                    preserve_additive_order,
                ));
            }
            rebuilt.finish()
        }
        AtomView::Fun(fun) => {
            let symbol = fun.get_symbol();
            let mut rebuilt = FunctionBuilder::new(symbol);
            for argument in fun.iter() {
                if direct_structural_port(argument) {
                    state.claim(argument, slots);
                    rebuilt = rebuilt.add_arg(argument);
                } else if is_composite_head(symbol, &SPENSO_TAG) && presents_ports(argument) {
                    rebuilt = rebuilt.add_arg(reorder_presentation_ports(
                        argument,
                        slots,
                        state,
                        preserve_additive_order,
                    ));
                } else {
                    rebuilt = rebuilt.add_arg(argument);
                }
            }
            rebuilt.finish()
        }
        _ => value.to_owned(),
    }
}

fn rewrite_ports<'a>(
    value: AtomView<'a>,
    slots: &[PartialSlot],
    replacements: &HashMap<usize, Atom>,
    state: &mut PortRewriteState,
) -> AtomOrView<'a> {
    let mut claimed = state.claimed.clone();
    let result = rewrite_ports_inner(value, slots, replacements, state);
    if result.as_view() != value
        && let Some(produced) = state.produced
        && let Some(interface) = state
            .proofs
            .and_then(|proofs| proofs.admitted_interface(value))
    {
        let mapped = interface
            .logical_slots()
            .into_iter()
            .map(|slot| {
                let position = slots.iter().enumerate().position(|(position, candidate)| {
                    !claimed[position]
                        && slot.rep() == candidate.rep()
                        && match (slot.aind, candidate.aind) {
                            (PartialIndex::Explicit(source), PartialIndex::Explicit(expected)) => {
                                source == expected
                            }
                            (
                                PartialIndex::Open(_)
                                | PartialIndex::Explicit(AbstractIndex::Open { .. }),
                                PartialIndex::Open(_),
                            ) => true,
                            _ => false,
                        }
                });
                let Some(position) = position else {
                    return Some(Some(slot));
                };
                claimed[position] = true;
                let Some(replacement) = replacements.get(&position) else {
                    return Some(Some(slot));
                };
                if let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(replacement.as_view())
                {
                    Some(Some(slot.rep().slot(PartialIndex::Explicit(slot.aind()))))
                } else if let Ok(rep) =
                    Representation::<LibraryRep>::try_from(replacement.as_view())
                {
                    Some(Some(rep.slot(PartialIndex::open(position))))
                } else if let Some(port) =
                    PortRewriteState::consumed_vector_port(replacement.as_view())
                {
                    produced
                        .retain_leaf_ports(replacement.as_view(), vec![port.to_owned()])
                        .ok()?;
                    Some(None)
                } else {
                    None
                }
            })
            .collect::<Option<Vec<_>>>();
        if let Some(mapped) = mapped
            && let Ok(interface) = InterfaceInference::merge_explicit_interface_sequence(&[
                PartialStructure::from_logical_slots(mapped.into_iter().flatten()),
            ])
        {
            produced.retain_interface(result.as_view(), interface);
        }
    }
    result
}

fn rewrite_ports_inner<'a>(
    value: AtomView<'a>,
    slots: &[PartialSlot],
    replacements: &HashMap<usize, Atom>,
    state: &mut PortRewriteState,
) -> AtomOrView<'a> {
    match value {
        AtomView::Add(add) => {
            let original = state.clone();
            let mut initial = original.clone();
            let scoped = if state.explicit_copies
                && !value.needs_normalization()
                && !replacements.is_empty()
            {
                state
                    .proofs
                    .and_then(|proofs| proofs.admitted_interface(value))
                    .map(|interface| {
                        let mut allowed = vec![false; slots.len()];
                        let mut claimed = original.claimed.clone();
                        for slot in interface.logical_slots() {
                            if let Some(position) =
                                slots.iter().enumerate().position(|(position, candidate)| {
                                    !claimed[position] && *candidate == slot
                                })
                            {
                                claimed[position] = true;
                                allowed[position] = true;
                            }
                        }
                        allowed
                    })
            } else {
                None
            };
            if let Some(allowed) = &scoped {
                if !allowed
                    .iter()
                    .enumerate()
                    .any(|(position, &allowed)| allowed && replacements.contains_key(&position))
                {
                    return value.into();
                }
                for (position, claimed) in initial.claimed.iter_mut().enumerate() {
                    *claimed |= !allowed[position];
                }
            }
            let mut common = None::<PortRewriteState>;
            let mut sum = value.needs_normalization().then_some(Atom::Zero);
            let mut terms = state.bulk_arithmetic.then(Vec::new);
            for (position, term) in add.iter().enumerate() {
                let mut local = initial.clone();
                let term = rewrite_ports(term, slots, replacements, &mut local);
                if let Some(common) = &mut common {
                    for (common, local) in common.claimed.iter_mut().zip(&local.claimed) {
                        *common &= local;
                    }
                    for (common, local) in common.applied.iter_mut().zip(&local.applied) {
                        *common &= local;
                    }
                } else {
                    common = Some(local);
                }
                if let Some(terms) = &mut terms {
                    terms.push(term);
                } else if sum.is_some() || !matches!(term, AtomOrView::View(_)) {
                    // Earlier borrowed terms are byte-identical and had no
                    // callbacks. Preserve the old fold order once anything changes.
                    let prefix = sum.unwrap_or_else(|| {
                        add.iter()
                            .take(position)
                            .fold(Atom::Zero, |sum, term| sum + term)
                    });
                    sum = Some(prefix + term.as_view());
                }
            }
            *state = common.unwrap_or(initial);
            if let Some(allowed) = scoped {
                for (position, allowed) in allowed.into_iter().enumerate() {
                    if !allowed {
                        state.claimed[position] = original.claimed[position];
                        state.applied[position] = original.applied[position];
                    }
                }
            }
            if let Some(terms) = terms {
                return if terms.iter().all(|term| matches!(term, AtomOrView::View(_))) {
                    value.into()
                } else if !terms.iter().all(|term| {
                    !matches!(term.as_view(), AtomView::Add(_))
                        && PortRewriteState::exact_arithmetic(term.as_view())
                }) {
                    terms
                        .iter()
                        .fold(Atom::Zero, |sum, term| sum + term.as_view())
                        .into()
                } else {
                    Atom::sum(terms).into()
                };
            }
            sum.map_or_else(|| value.into(), Into::into)
        }
        AtomView::Mul(mul) => {
            let mut product = value.needs_normalization().then(|| Atom::num(1));
            let mut factors = state.bulk_arithmetic.then(Vec::new);
            for (position, factor) in mul.iter().enumerate() {
                let tensorial = factor.is_tensorial(StrictTensorFilter::Tagged)
                    || matches!(
                        factor,
                        AtomView::Fun(fun) if shadowing::is_factor_container(fun.get_symbol())
                    );
                let factor = if tensorial {
                    rewrite_ports(factor, slots, replacements, state)
                } else {
                    factor.into()
                };
                if let Some(factors) = &mut factors {
                    factors.push(factor);
                } else if product.is_some() || !matches!(factor, AtomOrView::View(_)) {
                    let prefix = product.unwrap_or_else(|| {
                        mul.iter()
                            .take(position)
                            .fold(Atom::num(1), |product, factor| product * factor)
                    });
                    product = Some(prefix * factor.as_view());
                }
            }
            if let Some(factors) = factors {
                return if factors
                    .iter()
                    .all(|factor| matches!(factor, AtomOrView::View(_)))
                {
                    value.into()
                } else if !factors
                    .iter()
                    .all(|factor| PortRewriteState::exact_arithmetic(factor.as_view()))
                {
                    factors
                        .iter()
                        .fold(Atom::one(), |product, factor| product * factor.as_view())
                        .into()
                } else {
                    Atom::product(factors).into()
                };
            }
            product.map_or_else(|| value.into(), Into::into)
        }
        AtomView::Pow(pow) => {
            let (base, exponent) = pow.get_base_exp();
            let repetitions = Rational::try_from(exponent)
                .ok()
                .filter(|exponent| exponent.denominator() == 1)
                .and_then(|exponent| usize::try_from(exponent.numerator().clone()).ok())
                .filter(|&count| count > 1 && count <= slots.len());
            let observed = if state.explicit_copies
                && !value.needs_normalization()
                && !replacements.is_empty()
            {
                state
                    .proofs
                    .and_then(|proofs| proofs.admitted_interface(base))
            } else {
                None
            };
            if observed
                .as_ref()
                .is_some_and(|interface| interface.canonical().is_scalar())
            {
                // A closed base owns its internal identities; matching labels
                // outside this power do not make them public rewrite targets.
                return value.into();
            }
            if state.explicit_copies
                && !value.needs_normalization()
                && !replacements.is_empty()
                && let Some(repetitions) = repetitions
                && let Some(interface) = observed
            {
                let boundary = interface.logical_slots();
                if !boundary.is_empty()
                    && boundary.iter().all(|slot| match slot.aind {
                        PartialIndex::Explicit(index) => {
                            CookSettings::index_has_open_port(index).is_ok_and(|open| !open)
                        }
                        PartialIndex::Open(_) => false,
                    })
                    && boundary
                        .len()
                        .checked_mul(repetitions)
                        .is_some_and(|count| count <= slots.len())
                {
                    // A normalized power may compress several public copies.
                    // Plan complete base interfaces in copy order, reserving
                    // unmodified axes too, before invoking any port callback.
                    let mut claimed = state.claimed.clone();
                    let copies = (0..repetitions)
                        .map(|_| {
                            boundary
                                .iter()
                                .map(|slot| {
                                    let position = slots.iter().enumerate().position(
                                        |(position, candidate)| {
                                            !claimed[position] && candidate == slot
                                        },
                                    )?;
                                    claimed[position] = true;
                                    Some(position)
                                })
                                .collect::<Option<Vec<_>>>()
                        })
                        .collect::<Option<Vec<_>>>();
                    if let Some(copies) = copies
                        && copies
                            .iter()
                            .flatten()
                            .any(|position| replacements.contains_key(position))
                    {
                        let mut factors = Vec::with_capacity(repetitions);
                        for positions in copies {
                            let mut local = state.clone();
                            for (position, claimed) in local.claimed.iter_mut().enumerate() {
                                *claimed = !positions.contains(&position);
                            }
                            local.indices = state.indices.take();
                            factors.push(rewrite_ports(base, slots, replacements, &mut local));
                            for position in positions {
                                state.claimed[position] = local.claimed[position];
                                state.applied[position] |= local.applied[position];
                            }
                            state.indices = local.indices;
                        }
                        return if factors
                            .iter()
                            .all(|factor| matches!(factor, AtomOrView::View(_)))
                        {
                            value.into()
                        } else if state.bulk_arithmetic
                            && factors
                                .iter()
                                .all(|factor| PortRewriteState::exact_arithmetic(factor.as_view()))
                        {
                            Atom::product(factors).into()
                        } else {
                            factors
                                .iter()
                                .fold(Atom::one(), |product, factor| product * factor.as_view())
                                .into()
                        };
                    }
                }
            }
            let base = rewrite_ports(base, slots, replacements, state);
            if !value.needs_normalization() && matches!(base, AtomOrView::View(_)) {
                value.into()
            } else {
                base.as_view().pow(exponent).into()
            }
        }
        AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.trace => {
            let mut args = fun.iter();
            let mut rewritten = Vec::with_capacity(fun.get_nargs());
            if let Some(rep) = args.next() {
                rewritten.push(rep.into());
            }
            for arg in args {
                rewritten.push(rewrite_ports(arg, slots, replacements, state));
            }
            if !value.needs_normalization()
                && fun.get_symbol().get_normalization_function().is_none()
                && fun.get_symbol().get_evaluation_info().is_none()
                && rewritten
                    .iter()
                    .all(|arg| matches!(arg, AtomOrView::View(_)))
            {
                value.into()
            } else {
                FunctionBuilder::new(fun.get_symbol())
                    .add_args(rewritten)
                    .finish()
                    .into()
            }
        }
        // A dot's rank-one channel is internal and therefore does not consume
        // positions in the dot expression's external interface.
        AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.dot => value.into(),
        AtomView::Fun(fun) => {
            if fun.get_symbol() == SPENSO_TAG.chain
                && fun.iter().take(2).any(|endpoint| {
                    matching_interface_position(endpoint, slots, &state.claimed)
                        .and_then(|position| replacements.get(&position))
                        .is_some_and(|replacement| {
                            matches!(replacement.as_view(), AtomView::Fun(vector)
                            if vector.get_symbol().has_tag(&SPENSO_TAG.rank1))
                        })
                })
            {
                // Apply substitutions through the indexed matrix factors.
                // Structural contraction can recollect their supplied endpoints.
                let indices = state.indices.get_or_insert_with(ParseState::default);
                indices.reserve_indices(value);
                if let Ok(indexed) = indices.materialize_indexed_chain(fun) {
                    return rewrite_ports(indexed.as_view(), slots, replacements, state)
                        .into_owned()
                        .into();
                }
            }
            let tensor_leaf = is_tensor_leaf_head(fun.get_symbol());
            let mut rewritten = Vec::with_capacity(fun.get_nargs());
            for (position, arg) in fun.iter().enumerate() {
                let replacement = if direct_structural_port(arg) {
                    if let Some(position) = matching_interface_position(arg, slots, &state.claimed)
                    {
                        state.claimed[position] = true;
                        if let Some(replacement) = replacements.get(&position) {
                            // Even an identical replacement must be recorded in
                            // every branch of a sum before unchanged atoms are reused.
                            state.applied[position] = true;
                            if replacement.as_view() == arg {
                                arg.into()
                            } else {
                                replacement.clone().into()
                            }
                        } else {
                            arg.into()
                        }
                    } else {
                        // Contracted dummy slots and representation-valued metadata
                        // are not part of the surviving public interface.
                        arg.into()
                    }
                } else if tensor_leaf || (fun.get_symbol() == SPENSO_TAG.chain && position < 2) {
                    // Tensor metadata and supplied chain endpoints are opaque
                    // to public port rewriting. Their compact representations
                    // do not denote surviving external axes.
                    arg.into()
                } else if is_composite_head(fun.get_symbol(), &SPENSO_TAG)
                    && !arg.is_tensorial(StrictTensorFilter::Tagged)
                    && !matches!(
                        arg,
                        AtomView::Fun(nested)
                            if shadowing::is_factor_container(nested.get_symbol())
                    )
                {
                    arg.into()
                } else {
                    rewrite_ports(arg, slots, replacements, state)
                };
                rewritten.push(replacement);
            }
            if !value.needs_normalization()
                && rewritten
                    .iter()
                    .all(|arg| matches!(arg, AtomOrView::View(_)))
                && fun.get_symbol().get_evaluation_info().is_none()
                && (fun.get_symbol().get_normalization_function().is_none()
                    || (fun.get_symbol() == ETS.metric && fun.get_nargs() == 2 && {
                        // MetricNormalization can call an arbitrary vector normalizer
                        // only for a mixed explicit-slot / other-argument pair.
                        let mut matcher = SlotMatcher::default();
                        let mut args = fun.iter();
                        !matches!(
                            (
                                matcher.classify(args.next().unwrap()),
                                matcher.classify(args.next().unwrap())
                            ),
                            (SlotMatch::Explicit(_), SlotMatch::Other)
                                | (SlotMatch::Other, SlotMatch::Explicit(_))
                        )
                    }))
            {
                value.into()
            } else {
                // Rebuilding callback-bearing heads remains observable even
                // when their arguments, or the callback result, are unchanged.
                let result = FunctionBuilder::new(fun.get_symbol())
                    .add_args(rewritten.iter().map(AtomCore::as_atom_view))
                    .finish();
                if let Some(produced) = state.produced
                    && let Some(previous) = state.proofs
                {
                    let ports = previous.leaf_interfaces.fact(value);
                    if let Some((tensorial, ports)) = ports {
                        let arguments = fun.iter().collect::<Vec<_>>();
                        let mut claimed = vec![false; arguments.len()];
                        let ports = ports
                            .into_iter()
                            .map(|port| {
                                let position = arguments.iter().enumerate().position(
                                    |(position, argument)| {
                                        !claimed[position] && *argument == port.as_view()
                                    },
                                )?;
                                claimed[position] = true;
                                let replacement = rewritten[position].as_view();
                                if let Some(port) =
                                    PortRewriteState::consumed_vector_port(replacement)
                                {
                                    produced
                                        .retain_leaf_ports(replacement, vec![port.to_owned()])
                                        .ok()?;
                                    // Compact vector arguments consume the old
                                    // tensor port; the nested vector owns its
                                    // one constructor port separately.
                                    Some(None)
                                } else {
                                    Some(Some(replacement.to_owned()))
                                }
                            })
                            .collect::<Option<Vec<_>>>();
                        if let Some(ports) = ports
                            && let Some((target, ports)) =
                                TensorProofs::raw_ports_after_argument_permutation(
                                    &rewritten
                                        .iter()
                                        .map(AtomCore::as_atom_view)
                                        .collect::<Vec<_>>(),
                                    result.as_view(),
                                    &ports.into_iter().flatten().collect::<Vec<_>>(),
                                )
                            && target.get_symbol() == fun.get_symbol()
                        {
                            produced
                                .leaf_interfaces
                                .get_or_init(Default::default)
                                .lock()
                                .expect("leaf interface cache is not poisoned")
                                .insert(target.as_view().to_owned(), (tensorial, ports));
                        }
                    }
                }
                result.into()
            }
        }
        _ => value.into(),
    }
}

pub(crate) fn rewrite_interface_parts(
    value: &SymbolicTensor<PartialStructure>,
    replacements: &HashMap<usize, Atom>,
    indices: Option<&ParseState<AbstractIndex>>,
) -> Result<(Atom, TensorProofs), TensorCompositionError> {
    if value.expression.as_view().is_zero() {
        return Ok((Atom::Zero, value.proofs.clone()));
    }

    let slots = value.structure.logical_slots();
    for &position in replacements.keys() {
        validate_position(&slots, position)?;
    }
    if value.borrowed_parts().product_is_normalized()
        && replacements.iter().all(|(&position, replacement)| {
            matching_interface_position(
                replacement.as_view(),
                &slots[position..=position],
                &[false],
            )
            .is_some()
        })
    {
        return Ok((value.expression.clone(), value.proofs.clone()));
    }
    let produced = TensorProofs::default();
    let mut state = PortRewriteState::new(slots.len());
    state.proofs = Some(&value.proofs);
    state.produced = Some(&produced);
    state.explicit_copies = value.proofs.is_admitted() && !value.structure.has_unresolved_ports();
    if replacements.values().any(|replacement| {
        matches!(replacement.as_view(), AtomView::Fun(vector)
        if vector.get_symbol().has_tag(&SPENSO_TAG.rank1))
    }) {
        state.indices = Some(
            indices
                .cloned()
                .unwrap_or_else(|| SymbolicTensor::<PartialStructure>::reserved_dummies([value])),
        );
    }
    // Identity rewrites still walk every summand, but need no regrouping proof.
    state.bulk_arithmetic = replacements.iter().any(|(&position, replacement)| {
        matching_interface_position(replacement.as_view(), &slots[position..=position], &[false])
            .is_none()
    }) && PortRewriteState::exact_arithmetic(value.expression.as_view())
        && replacements
            .values()
            .all(|replacement| PortRewriteState::exact_arithmetic(replacement.as_view()));
    let atom =
        rewrite_ports(value.expression.as_view(), &slots, replacements, &mut state).into_owned();
    if !(value.proofs.is_admitted() && !value.structure.has_unresolved_ports())
        && let Some(position) = replacements
            .keys()
            .copied()
            .find(|position| !state.applied[*position])
    {
        return Err(TensorCompositionError::MissingInterfacePort { position });
    }
    Ok((atom, produced))
}

fn collect_interface_positions(
    value: AtomView<'_>,
    slots: &[PartialSlot],
    claimed: &mut [bool],
    positions: &mut Vec<usize>,
) {
    if direct_structural_port(value) {
        if let Some(position) = matching_interface_position(value, slots, claimed) {
            claimed[position] = true;
            positions.push(position);
        }
        return;
    }

    match value {
        // Every summand has the same public interface. Inspecting the first one
        // avoids collecting the same external ports repeatedly.
        AtomView::Add(add) => {
            if let Some(term) = add.iter().next() {
                collect_interface_positions(term, slots, claimed, positions);
            }
        }
        AtomView::Mul(mul) => {
            for factor in mul.iter() {
                let tensorial = factor.is_tensorial(StrictTensorFilter::Tagged)
                    || matches!(
                        factor,
                        AtomView::Fun(fun) if shadowing::is_factor_container(fun.get_symbol())
                    );
                if tensorial {
                    collect_interface_positions(factor, slots, claimed, positions);
                }
            }
        }
        AtomView::Pow(pow) => {
            let (base, _) = pow.get_base_exp();
            collect_interface_positions(base, slots, claimed, positions);
        }
        // A compact dot has no public ports of its own.
        AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.dot => {}
        AtomView::Fun(fun) => {
            let symbol = fun.get_symbol();
            let tensor_leaf = is_tensor_leaf_head(symbol);
            let skip = usize::from(symbol == SPENSO_TAG.trace);
            for argument in fun.iter().skip(skip) {
                let tensor_argument = !tensor_leaf
                    && is_composite_head(symbol, &SPENSO_TAG)
                    && (argument.is_tensorial(StrictTensorFilter::Tagged)
                        || matches!(
                            argument,
                            AtomView::Fun(nested)
                                if shadowing::is_factor_container(nested.get_symbol())
                        ));
                if direct_structural_port(argument) || tensor_argument {
                    collect_interface_positions(argument, slots, claimed, positions);
                }
            }
        }
        _ => {}
    }
}

/// Order an established interface by its port occurrences in the source atom.
///
/// The caller must establish the interface and its occurrence correspondence.
/// This only reorders those ports; it does not infer or validate the tensor.
/// Unresolved ports retain the existing positional matching convention. Zero
/// and scalar interfaces retain their declared layout without inspecting syntax.
///
/// Cyclic trace normalization may rotate factors, so retaining the earlier
/// interface order would make `as_tensor(to_expression())` observe a different
/// logical interface.
///
/// See the [materialization example](SymbolicTensor::materialized).
///
/// # Errors
///
/// Returns [`TensorCompositionError::MissingInterfacePort`] if an established
/// port cannot be matched to its occurrence in the source expression.
pub fn interface_in_atom_order(
    atom: &Atom,
    interface: &PartialStructure,
) -> Result<PartialStructure, TensorCompositionError> {
    if atom.as_view().is_zero() || interface.canonical().is_scalar() {
        return Ok(interface.clone());
    }
    let slots = interface.logical_slots();
    let mut claimed = vec![false; slots.len()];
    let mut positions = Vec::with_capacity(slots.len());
    collect_interface_positions(atom.as_view(), &slots, &mut claimed, &mut positions);
    if let Some(position) = claimed.iter().position(|claimed| !claimed) {
        return Err(TensorCompositionError::MissingInterfacePort { position });
    }
    Ok(PartialStructure::from_logical_slots(
        positions.into_iter().map(|position| slots[position]),
    ))
}

fn without_positions(interface: &PartialStructure, positions: &[usize]) -> PartialStructure {
    let keep = (0..interface.canonical().order()).filter(|position| {
        !positions.contains(&interface.layout().canonical_to_logical_position(*position))
    });
    if keep.clone().all(|position| {
        SymbolicTensor::index_is_named(
            interface
                .canonical()
                .get_aind(position)
                .expect("selected position is within the canonical interface"),
        )
    }) {
        return Canonicalized::identity(interface.canonical().select(keep.map(SlotIndex)));
    }
    PartialStructure::from_logical_slots(
        interface
            .logical_slots()
            .into_iter()
            .enumerate()
            .filter(|(position, _)| !positions.contains(position))
            .map(|(_, slot)| slot),
    )
}

pub fn port_atom(slot: PartialSlot) -> Atom {
    match slot.aind {
        PartialIndex::Explicit(index) => slot.rep().slot::<AbstractIndex, _>(index).to_atom(),
        PartialIndex::Open(_) => slot.rep().to_symbolic([]),
    }
}

/// The matrix factor of one channel, with its endpoints written as chain
/// placeholders, and the raw ports of the rewritten leaves.
fn channel_factor(
    value: &SymbolicTensor<PartialStructure>,
    channel: MatrixChannel,
) -> Result<(Atom, TensorProofs), TensorCompositionError> {
    let replacements = HashMap::from([
        (channel.input, Atom::var(SPENSO_TAG.chain_in)),
        (channel.output, Atom::var(SPENSO_TAG.chain_out)),
    ]);
    rewrite_interface_parts(value, &replacements, None)
}

/// One matrix channel as an ordered chain payload.
struct ChainParts {
    coefficient: Atom,
    factors: Vec<Atom>,
    /// Raw ports of the factors whose channel ports became chain placeholders.
    /// A placeholder is not a slot, so without them a later rewrite of the
    /// enclosing word cannot recover the boundary of an untouched factor.
    templates: TensorProofs,
}

#[derive(Clone, Debug)]
pub enum ProductPlan {
    Scalar,
    Outer,
    Contract(Vec<PortPair>),
    Compose(MatrixChannel, MatrixChannel),
}

impl ProductPlan {
    /// Canonicalize the free interface once every surviving port is named.
    /// Unresolved survivors retain the order of their admitted occurrences.
    /// Pair positions are valid logical positions of their operands.
    fn free_interface(
        left: &PartialStructure,
        right: &PartialStructure,
        pairs: &[PortPair],
    ) -> PartialStructure {
        // Contracted ports, marked at their canonical storage positions.
        let mut contracted =
            [left, right].map(|interface| vec![false; interface.canonical().order()]);
        for pair in pairs {
            contracted[0][left.layout().logical_to_canonical_position(pair.left)] = true;
            contracted[1][right.layout().logical_to_canonical_position(pair.right)] = true;
        }
        let operands = [(left, &contracted[0]), (right, &contracted[1])];
        if operands.iter().all(|(interface, contracted)| {
            interface
                .canonical()
                .external_indices_iter()
                .zip(contracted.iter())
                .all(|(index, contracted)| *contracted || SymbolicTensor::index_is_named(index))
        }) {
            return Self::merge_free_ports(left, right, &contracted);
        }
        PartialStructure::from_logical_slots(operands.into_iter().flat_map(
            |(interface, contracted)| {
                interface
                    .logical_slots()
                    .into_iter()
                    .enumerate()
                    .filter(move |(position, _)| {
                        !contracted[interface.layout().logical_to_canonical_position(*position)]
                    })
                    .map(|(_, slot)| slot)
            },
        ))
    }

    /// Allocate all graph-port assignments for this already-selected product.
    /// Semantic interfaces choose pairings; materialized views use the same
    /// original logical positions and never infer pairings from fresh labels.
    #[allow(clippy::type_complexity)]
    pub fn alignment_indices(
        &self,
        left: &SymbolicTensor<PartialStructure>,
        right: &SymbolicTensor<PartialStructure>,
    ) -> Result<
        (HashMap<usize, AbstractIndex>, HashMap<usize, AbstractIndex>),
        TensorCompositionError,
    > {
        match self {
            Self::Scalar | Self::Outer => left.aligned_indices(right, &[]),
            Self::Contract(pairs) => left.aligned_indices(right, pairs),
            Self::Compose(left_channel, right_channel) => left.aligned_indices(
                right,
                &[PortPair {
                    left: left_channel.output,
                    right: right_channel.input,
                }],
            ),
        }
    }

    /// Apply a chosen positional composition to semantic or materialized ports.
    /// Relabeling an operand does not require choosing its pairings again.
    /// Each operand owns its live private dummies, which are renamed apart as
    /// for [`SymbolicTensor::try_mul`]; the plan's public ports are never
    /// renamed. See the [example](SymbolicTensor::compose).
    ///
    /// # Errors
    ///
    /// Rejects operands that do not satisfy this plan, invalid ports, incompatible
    /// representations, ambiguous contractions, or index multiplicities which no
    /// private renaming resolves.
    pub fn apply(
        &self,
        left: &SymbolicTensor<PartialStructure>,
        right: &SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        left.hygienic_binary(right, |left, right| self.apply_prepared(left, right))
    }

    /// [`Self::apply`] to hygienically prepared operands.
    fn apply_prepared(
        &self,
        left: &SymbolicTensor<PartialStructure>,
        right: &SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        match self {
            Self::Scalar => {
                if !left.is_scalar() && !right.is_scalar() {
                    return Err(TensorCompositionError::InvalidResultInterface(
                        "scalar multiplication requires a scalar operand".into(),
                    ));
                }
                let interface = Self::free_interface(&left.structure, &right.structure, &[]);
                SymbolicTensor::validate_outer_product(&[left, right])?;
                let atom = left.expression.as_ref() * right.expression.as_ref();
                let mut value = SymbolicTensor::from_validated_parts(atom, interface);
                let value = if left.borrowed_parts().product_is_normalized()
                    && right.borrowed_parts().product_is_normalized()
                {
                    value
                } else {
                    value
                        .proofs
                        .inherit_interfaces([&left.proofs, &right.proofs]);
                    value.finish_product_parts([left, right])?
                };
                value.validate_rewrite("multiply", &[left, right])
            }
            Self::Outer => left.outer_prepared(right),
            Self::Contract(pairs) => left.contract_ports_prepared(right, pairs),
            Self::Compose(left_channel, right_channel) => {
                left.compose_prepared(right, *left_channel, *right_channel)
            }
        }
    }
}

impl SymbolicTensor<PartialStructure> {
    /// Assign graph identities to unresolved ports and apply all explicit
    /// assignments simultaneously in the original logical interface.
    pub fn graph_port_indices(
        &self,
        replacements: &HashMap<usize, AbstractIndex>,
    ) -> Result<HashMap<usize, AbstractIndex>, TensorCompositionError> {
        let slots = self.structure.logical_slots();
        let owner = AbstractIndex::fresh_open_owner();
        let mut indices = self
            .structure
            .open_positions()
            .into_iter()
            .enumerate()
            .map(|(axis, position)| (position, AbstractIndex::Open { owner, axis }))
            .collect::<HashMap<_, _>>();
        for (&position, &index) in replacements {
            validate_position(&slots, position)?;
            indices.insert(position, index);
        }
        Ok(indices)
    }

    /// Plan every index assignment before either operand is rewritten.
    /// Reserve both complete sources and all existing interface labels once,
    /// including names which occur only in a later pair or opaque metadata.
    #[allow(clippy::type_complexity)]
    pub fn aligned_indices(
        &self,
        right: &Self,
        pairs: &[PortPair],
    ) -> Result<
        (HashMap<usize, AbstractIndex>, HashMap<usize, AbstractIndex>),
        TensorCompositionError,
    > {
        let left_slots = self.structure.logical_slots();
        let right_slots = right.structure.logical_slots();
        let targets = pairs
            .iter()
            .map(|&pair| {
                let left = validate_position(&left_slots, pair.left)?;
                let right = validate_position(&right_slots, pair.right)?;
                shared_index(left, right, pair).map(|index| (pair, index))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut left = self.graph_port_indices(&HashMap::new())?;
        let mut right_indices = right.graph_port_indices(&HashMap::new())?;
        let dummies = std::cell::OnceCell::new();
        for (pair, target) in targets {
            let target = target.unwrap_or_else(|| {
                dummies
                    .get_or_init(|| Self::reserved_dummies([self, right]))
                    .fresh_index()
            });
            left.insert(pair.left, target);
            right_indices.insert(pair.right, target);
        }
        Ok((left, right_indices))
    }

    /// Restrict semantic and materialized interfaces to the same surviving
    /// graph ports, preserving their shared original logical positions.
    /// See the [example](Self::materialized).
    ///
    /// # Errors
    ///
    /// Rejects unequal semantic/materialized ranks, unresolved materialized ports,
    /// external graph ports missing from the materialized interface, or invalid chain closure.
    pub fn retain_materialized_ports(
        self,
        materialized: Self,
        external: &[LibrarySlot<AbstractIndex>],
    ) -> Result<(Self, Self), TensorCompositionError> {
        let semantic_slots = self.structure.logical_slots();
        let materialized_slots = materialized.structure.logical_slots();
        if semantic_slots.len() != materialized_slots.len() {
            return Err(TensorCompositionError::InvalidResultInterface(
                "semantic and materialized interfaces have different ranks".into(),
            ));
        }
        let mut dangling = external.to_vec();
        let mut retained = Vec::new();
        for (position, slot) in materialized_slots.iter().enumerate() {
            let PartialIndex::Explicit(index) = slot.aind else {
                return Err(TensorCompositionError::InvalidResultInterface(
                    "materialized interface contains an unresolved port".into(),
                ));
            };
            let slot = slot.rep().slot(index).to_lib();
            if let Some(found) = dangling.iter().position(|candidate| *candidate == slot) {
                dangling.swap_remove(found);
                retained.push(position);
            }
        }
        if !dangling.is_empty() {
            return Err(TensorCompositionError::InvalidResultInterface(format!(
                "graph ports are absent from the materialized interface: {dangling:?}"
            )));
        }
        self.proofs.require_admitted()?;
        materialized.proofs.require_admitted()?;
        let mut semantic = Self::from_validated_parts(
            self.expression,
            PartialStructure::from_logical_slots(
                retained.iter().map(|&position| semantic_slots[position]),
            ),
        );
        semantic.replace_admission(self.proofs.clone());
        semantic.proofs.publish_interfaces(
            semantic.expression.as_view(),
            semantic.structure.clone(),
            [],
        );
        let semantic = semantic.normalize_closed_root_chain()?;
        let mut retained_materialized = Self::from_validated_parts(
            materialized.expression,
            PartialStructure::from_logical_slots(
                retained
                    .iter()
                    .map(|&position| materialized_slots[position]),
            ),
        );
        retained_materialized.replace_admission(materialized.proofs.clone());
        retained_materialized.proofs.publish_interfaces(
            retained_materialized.expression.as_view(),
            retained_materialized.structure.clone(),
            [],
        );
        let retained_materialized = retained_materialized.normalize_closed_root_chain()?;
        Ok((semantic, retained_materialized))
    }

    pub fn trace_indices(
        &self,
        channel: MatrixChannel,
    ) -> Result<HashMap<usize, AbstractIndex>, TensorCompositionError> {
        let pair = PortPair {
            left: channel.input,
            right: channel.output,
        };
        let target = self.contraction_index(self, pair)?;
        self.graph_port_indices(&HashMap::from([(pair.left, target), (pair.right, target)]))
    }

    fn validate_rewrite(
        mut self,
        operation: &str,
        sources: &[&Self],
    ) -> Result<Self, TensorCompositionError> {
        self.proofs.require_admitted()?;
        SymbolicTensor::validate_outer_product(&[&self])?;
        self.proofs
            .inherit_interfaces(sources.iter().map(|source| &source.proofs));
        #[cfg(debug_assertions)]
        if !sources
            .iter()
            .all(|source| source.work.intrinsic.get() == Some(&true))
        {
            TensorProofs::assert_normalization_preserves_interface(
                operation,
                &sources
                    .iter()
                    .map(|source| &source.expression)
                    .collect::<Vec<_>>(),
                &self.expression,
                Ok(&self.structure),
                None,
            );
        }
        #[cfg(not(debug_assertions))]
        let _ = operation;
        if sources
            .iter()
            .all(|source| source.work.intrinsic.get() == Some(&true))
        {
            let _ = self.work.intrinsic.set(true);
        }
        if sources
            .iter()
            .all(|source| source.proofs.normalized_product.get() == Some(&true))
        {
            let _ = self.proofs.normalized_product.set(true);
        }
        // Inheriting the sources' facts reinstalls their private owners, yet
        // a zero, as a projector which vanishes on equal factors, binds
        // nothing and keeps only its nominal ports.
        self.retire_zero_owners();
        Ok(self)
    }

    /// See the [example](Self::materialized).
    ///
    /// # Errors
    ///
    /// Rejects axes that are not a rank-preserving permutation or invalid source metadata.
    pub fn permuted(&self, axes: &[usize]) -> Result<Self, TensorCompositionError> {
        let rank = self.rank();
        let mut seen = vec![false; rank];
        if axes.len() != rank
            || axes
                .iter()
                .any(|&axis| axis >= rank || mem::replace(&mut seen[axis], true))
        {
            return Err(TensorCompositionError::InvalidAxisPermutation {
                rank,
                axes: axes.to_vec(),
            });
        }
        self.proofs
            .require_admitted()
            .map_err(TensorCompositionError::from)?;
        if !self.structure.has_unresolved_ports() {
            if axes.iter().copied().eq(0..rank) {
                return Ok(self.clone());
            }
            let slots = self.structure.logical_slots();
            let mut value = self.clone();
            value.structure =
                PartialStructure::from_logical_slots(axes.iter().map(|&axis| slots[axis]));
            value.replace_admission(self.proofs.clone());
            value.proofs.publish_interfaces(
                value.expression.as_view(),
                value.structure.clone(),
                [],
            );
            return Ok(value);
        }
        // Give unresolved occurrences identities before changing positional order.
        let dummies = OnceCell::new();
        let replacements = self
            .structure
            .open_positions()
            .into_iter()
            .map(|position| {
                (
                    position,
                    dummies
                        .get_or_init(|| Self::reserved_dummies([self]))
                        .fresh_index(),
                )
            })
            .collect();
        let mut value = self.reindex_interface_ports(&replacements)?;
        let slots = value.structure.logical_slots();
        value.work = Default::default();
        value.structure =
            PartialStructure::from_logical_slots(axes.iter().map(|&axis| slots[axis]));
        value
            .proofs
            .publish_interfaces(value.expression.as_view(), value.structure.clone(), []);
        Ok(value)
    }

    /// Use canonical free-index order when every public port has a name.
    ///
    /// This changes only interface layout: leaf arguments and index identities
    /// retain their meanings. Unresolved interfaces
    /// retain their positional order. No admission or validation is performed.
    ///
    /// ```
    /// use idenso::tensor::SymbolicTensor;
    /// use spenso::structure::TensorStructure;
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::partial::PartialStructureExt;
    /// use spenso::structure::representation::{Euclidean, RepName};
    /// use spenso::structure::slot::IsAbstractSlot;
    /// use spenso::tensor_symbol;
    /// use symbolica::function;
    ///
    /// let rep = Euclidean {}.new_rep(3).to_lib();
    /// let ports = [9, 3].map(|index| {
    ///     rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(index)).to_atom()
    /// });
    /// let expression = function!(tensor_symbol!("docs::canonical_axes"), &ports[0], &ports[1]);
    /// let tensor = SymbolicTensor::infer(expression.clone())?;
    /// let canonical = tensor.canonicalize_named_interface();
    /// assert_eq!(canonical.expression(), &expression);
    /// assert_eq!(canonical.presentation_atom(), expression);
    /// assert_eq!(
    ///     canonical.structure().logical_slots(),
    ///     canonical.structure().canonical().external_structure(),
    /// );
    /// # Ok::<(), idenso::tensor::inference::TensorInferenceError>(())
    /// ```
    #[must_use]
    pub fn canonicalize_named_interface(mut self) -> Self {
        if Self::interface_is_named(&self.structure) && !self.has_canonical_layout() {
            self.structure = Canonicalized::identity(self.structure.into_canonical());
            self.work = Default::default();
            self.proofs
                .publish_interfaces(self.expression.as_view(), self.structure.clone(), []);
        }
        self
    }

    /// Give each unresolved public port a fresh explicit identity, preserving logical order.
    ///
    /// # Errors
    ///
    /// Returns an error if admission, placeholder scopes, or index multiplicities are invalid.
    ///
    /// # Example
    ///
    /// ```
    /// use std::collections::HashMap;
    /// use std::error::Error;
    /// use idenso::tensor::{SymbolicTensor, composition};
    /// use idenso::tensor::composition::PortPair;
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::representation::{Euclidean, RepName};
    /// use spenso::tensor_symbol;
    /// use symbolica::function;
    ///
    /// let rep = Euclidean {}.new_rep(3).to_lib();
    /// let open = SymbolicTensor::infer(function!(tensor_symbol!("docs::open"), rep.to_symbolic([])))?;
    /// assert_eq!(open.materialized()?.rank(), 1);
    /// let index = AbstractIndex::Normal(11);
    /// let assignments = HashMap::from([(0, index)]);
    /// let expression = open.materialize_interface_ports(&assignments)?;
    /// let stored = open.reindex_interface_ports(&assignments)?;
    /// assert_eq!(stored.expression(), &expression);
    /// assert!(stored.permuted(&[0])?.same_value(&stored));
    /// let layout = composition::interface_in_atom_order(stored.expression(), stored.structure())?;
    /// assert_eq!(&layout, stored.structure());
    /// assert_eq!(open.outer(&open)?.rank(), 2);
    /// assert!(open.contract_ports(&open, &[PortPair { left: 0, right: 0 }])?.is_scalar());
    /// let (semantic, stored) = open.retain_materialized_ports(stored, &[rep.slot(index)])?;
    /// assert_eq!(semantic.rank(), stored.rank());
    /// # Ok::<(), Box<dyn Error>>(())
    /// ```
    pub fn materialized(&self) -> Result<Self, TensorCompositionError> {
        if !self.structure.has_unresolved_ports() {
            self.proofs
                .require_admitted()
                .map_err(TensorCompositionError::from)?;
            return Ok(self.clone());
        }
        let dummies = OnceCell::new();
        let replacements = self
            .structure
            .open_positions()
            .into_iter()
            .map(|position| {
                (
                    position,
                    dummies
                        .get_or_init(|| Self::reserved_dummies([self]))
                        .fresh_index(),
                )
            })
            .collect::<HashMap<_, _>>();
        self.reindex_interface_ports(&replacements)
    }

    fn root_chain_channel(&self) -> Option<MatrixChannel> {
        let (_, function) = root_chain_parts(self.expression.as_view(), &self.proofs)?;
        let mut arguments = function.iter();
        let input = arguments.next()?;
        let output = arguments.next()?;
        let slots = self.structure.logical_slots();
        let input = slots.iter().position(|&slot| port_matches(input, slot))?;
        let output = slots
            .iter()
            .enumerate()
            .position(|(position, &slot)| position != input && port_matches(output, slot))?;
        Some(MatrixChannel { input, output })
    }

    /// Infer endpoints from live chain syntax first. Otherwise require one
    /// compatible pair, oriented base-to-dual or by current public-axis order
    /// for a self-dual pair. Multiple pairs return `None`. A detached zero has
    /// no historical direction; builders retain and remap their selected roles.
    /// See [`Self::compose`] and [`MatrixChannel::remap_output`].
    pub fn matrix_channel(&self) -> Option<MatrixChannel> {
        let slots = self.structure.logical_slots();
        for input in 0..slots.len() {
            for output in 0..slots.len() {
                if input != output
                    && has_transparent_chain_channel(
                        self.expression.as_view(),
                        slots[input],
                        slots[output],
                        &self.proofs,
                    )
                {
                    return Some(MatrixChannel { input, output });
                }
            }
        }

        let pairs = (0..slots.len())
            .flat_map(|left| ((left + 1)..slots.len()).map(move |right| (left, right)))
            .filter(|&(left, right)| representations_match(&slots[left], &slots[right]))
            .collect::<Vec<_>>();
        let [(first, second)] = pairs.as_slice() else {
            return None;
        };

        let first_rep = representation(&slots[*first]);
        let second_rep = representation(&slots[*second]);
        if first_rep.rep.is_self_dual() || (first_rep.rep.is_base() && second_rep.rep.is_dual()) {
            Some(MatrixChannel {
                input: *first,
                output: *second,
            })
        } else {
            Some(MatrixChannel {
                input: *second,
                output: *first,
            })
        }
    }

    /// Replace selected unresolved ports by explicit indices in every summand.
    ///
    /// Positions are interpreted in the public logical interface, never in the
    /// canonical storage order of `OrderedStructure`.
    /// See the [example](Self::materialized).
    ///
    /// # Errors
    ///
    /// Rejects invalid positions, changing an existing explicit index, missing source
    /// ports, or invalid resulting index multiplicities.
    pub fn materialize_interface_ports(
        &self,
        replacements: &HashMap<usize, AbstractIndex>,
    ) -> Result<Atom, TensorCompositionError> {
        self.materialize_interface_parts(replacements)
            .map(|(expression, _)| expression)
    }

    /// [`Self::materialize_interface_ports`] with the raw ports of the leaves
    /// it rewrote, which a tensor built from the result inherits.
    fn materialize_interface_parts(
        &self,
        replacements: &HashMap<usize, AbstractIndex>,
    ) -> Result<(Atom, TensorProofs), TensorCompositionError> {
        let slots = self.structure.logical_slots();
        if self.borrowed_parts().product_is_normalized()
            && replacements.iter().all(|(&position, &index)| {
                slots
                    .get(position)
                    .is_some_and(|slot| slot.aind == PartialIndex::Explicit(index))
            })
        {
            return Ok((self.expression.clone(), self.proofs.clone()));
        }
        let replacements = replacements
            .iter()
            .map(|(&position, &index)| {
                let slot = validate_position(&slots, position)?;
                let atom = match slot.aind {
                    PartialIndex::Explicit(current) if current == index => port_atom(slot),
                    PartialIndex::Explicit(_) => {
                        return Err(TensorCompositionError::UnequalExplicitIndices {
                            left: position,
                            right: position,
                        });
                    }
                    PartialIndex::Open(_) => slot.rep().slot::<AbstractIndex, _>(index).to_atom(),
                };
                Ok((position, atom))
            })
            .collect::<Result<HashMap<_, _>, TensorCompositionError>>()?;
        let (atom, rewritten) = rewrite_interface_parts(self, &replacements, None)?;
        validate_explicit_index_occurrences(&atom)?;
        Ok((atom, rewritten))
    }

    /// Replace selected public ports by explicit graph indices.
    ///
    /// Unlike `materialize_interface_ports`, this also permits changing an
    /// already-explicit index. It is used to keep a tensor network's execution
    /// graph collision-free while its semantic interface remains unchanged.
    /// See the [example](Self::materialized).
    ///
    /// # Errors
    ///
    /// Rejects invalid positions, missing source ports, or a relabeling that introduces
    /// more than two compatible uses of an index. Debug builds panic if a user
    /// normalizer violates its free-index preservation contract.
    pub fn reindex_interface_ports(
        &self,
        replacements: &HashMap<usize, AbstractIndex>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        let explicit = !self.structure.has_unresolved_ports();
        self.proofs.require_admitted()?;
        let mut logical = self.structure.logical_slots();
        let mut mapped = Vec::new();
        let replacements = replacements
            .iter()
            .map(|(&position, &index)| {
                let slot = validate_position(&logical, position)?;
                logical[position].set_aind(PartialIndex::Explicit(index));
                if let PartialIndex::Explicit(previous) = slot.aind
                    && (explicit
                        || !CookSettings::index_has_open_port(previous)
                            .map_err(TensorCompositionError::from)?)
                {
                    mapped.push((slot.rep().slot(previous), slot.rep().slot(index)));
                }
                // A storage marker of an anonymous port is materialized here;
                // it was never a named use.
                Ok((
                    position,
                    slot.rep().slot::<AbstractIndex, _>(index).to_atom(),
                ))
            })
            .collect::<Result<HashMap<_, _>, TensorCompositionError>>()?;
        if explicit
            && self.borrowed_parts().product_is_normalized()
            && mapped.iter().all(|(source, target)| source == target)
        {
            return Ok(self.clone());
        }
        let (atom, rewritten) = rewrite_interface_parts(self, &replacements, None)?;
        let interface = PartialStructure::from_logical_slots(logical);
        let mut value = Self::from_validated_parts(atom, interface);
        value.proofs.inherit_interfaces([&rewritten, &self.proofs]);
        // A relabelled port can meet a live private use of its new key. The
        // whole relabelling is checked at once, so swaps of repeated free
        // indices never see a transient third use.
        SymbolicTensor::validate_outer_product(&[&value])?;
        if !explicit {
            value = value.finish_parts()?;
        }
        if explicit {
            value.proofs.normalized_product = self.proofs.normalized_product.clone();
            if mapped
                .iter()
                .any(|(_, slot)| matches!(slot.aind(), AbstractIndex::Open { .. }))
            {
                value.proofs.normalized_product = Default::default();
            }
        }
        if explicit {
            TensorProofs::assert_normalization_preserves_interface(
                "reindex_interface_ports",
                &[&self.expression],
                &value.expression,
                Ok(&value.structure),
                None,
            );
            Ok(value)
        } else {
            value.validate_rewrite("reindex_interface_ports", &[self])
        }
    }

    /// Canonicalize a root chain whose two explicit endpoints have become one contraction.
    /// See the [example](Self::compose).
    ///
    /// # Errors
    ///
    /// Rejects an inconsistent chain interface, missing source ports, or invalid
    /// explicit-index multiplicities while closing the root channel.
    pub fn normalize_closed_root_chain(
        self,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        let Some((_, function)) = root_chain_parts(self.expression.as_view(), &self.proofs) else {
            return Ok(self);
        };
        let arguments = function.iter().collect::<Vec<_>>();
        let [start, end, ..] = arguments.as_slice() else {
            return Ok(self);
        };
        let (Ok(start), Ok(end)) = (
            Slot::<LibraryRep, AbstractIndex>::try_from(*start),
            Slot::<LibraryRep, AbstractIndex>::try_from(*end),
        ) else {
            return Ok(self);
        };
        if !MatrixChannel::endpoints_close(
            start.rep().slot(PartialIndex::Explicit(start.aind())),
            end.rep().slot(PartialIndex::Explicit(end.aind())),
        ) {
            return Ok(self);
        }
        let channel = self.root_chain_channel();
        let representation = start.rep();
        self.close_selected_chain(channel, representation)
    }

    /// Close a channel whose selected endpoints are known to coincide. Zero
    /// has no syntax from which those occurrences could be rediscovered.
    fn close_selected_chain(
        self,
        channel: Option<MatrixChannel>,
        representation: Representation<LibraryRep>,
    ) -> Result<Self, TensorCompositionError> {
        let interface = if let Some(channel) = channel {
            without_positions(&self.structure, &[channel.input, channel.output])
        } else {
            self.structure.clone().into_algebra_result()
        };
        let atom = if let Some((coefficient, function)) =
            root_chain_parts(self.expression.as_view(), &self.proofs)
        {
            coefficient
                * shadowing::trace(
                    representation.to_symbolic([]),
                    function.iter().skip(2).map(|factor| factor.to_owned()),
                )
        } else {
            self.expression.clone()
        };
        let interface = if !interface.has_unresolved_ports() {
            interface
        } else {
            interface_in_atom_order(&atom, &interface)?
        };
        self.proofs.require_admitted()?;
        let value = SymbolicTensor::from_validated_parts(atom, interface);
        value.validate_rewrite("normalize_closed_root_chain", &[&self])
    }

    /// Form an outer product without implicit contractions.
    ///
    /// Named free axes use canonical representation/index order; leaf argument
    /// order is unchanged. If any free port is unresolved or carries an internal
    /// open-axis marker, axes retain left-then-right logical order. A scalar
    /// operand also produces canonical named axes while preserving positional ports.
    /// Each operand owns its live private dummies, which are renamed apart as
    /// for [`Self::try_mul`]. See the [example](Self::materialized).
    ///
    /// # Errors
    ///
    /// Rejects equal explicit indices on compatible operand ports, invalid placeholder
    /// scopes, or index multiplicities which no private renaming resolves.
    pub fn outer(
        &self,
        right: &SymbolicTensor<PartialStructure>,
    ) -> Result<Self, TensorCompositionError> {
        self.hygienic_binary(right, Self::outer_prepared)
    }

    /// [`Self::outer`] of hygienically prepared operands.
    fn outer_prepared(&self, right: &Self) -> Result<Self, TensorCompositionError> {
        let collisions = compatible_pairs(&self.structure, &right.structure)
            .into_iter()
            .filter(|pair| {
                let left = self.structure.canonical().get_aind(
                    self.structure
                        .layout()
                        .logical_to_canonical_position(pair.left),
                );
                let right = right.structure.canonical().get_aind(
                    right
                        .structure
                        .layout()
                        .logical_to_canonical_position(pair.right),
                );
                matches!(
                    (left, right),
                    (
                        Some(PartialIndex::Explicit(_)),
                        Some(PartialIndex::Explicit(_))
                    )
                )
            })
            .collect::<Vec<_>>();
        if !collisions.is_empty() {
            return Err(TensorCompositionError::ExplicitOuterContraction(collisions));
        }
        let atom = if self.expression.as_view().is_zero() || right.expression.as_view().is_zero() {
            Atom::Zero
        } else {
            SymbolicTensor::bracket_product(self.expression.as_view(), right.expression.as_view())
        };
        SymbolicTensor::validate_outer_product(&[self, right])?;
        let mut value = SymbolicTensor::from_validated_parts(
            atom,
            ProductPlan::free_interface(&self.structure, &right.structure, &[]),
        );
        // Bracket flattening can join powers of one closed scope, as
        // `bracket(s)^2 V_i` and `bracket(s)^-1` do, and reopen its pairs.
        value
            .proofs
            .inherit_interfaces([&self.proofs, &right.proofs]);
        value
            .with_reopened_scopes_reconciled([self, right])?
            .validate_rewrite("outer", &[self, right])
    }

    /// Contract pairs selected in the operands' public logical axis order.
    ///
    /// When every surviving free port is named, the result exposes canonical
    /// representation/index order, even if the contraction consumes unresolved
    /// input ports. Surviving unresolved ports or internal open-axis markers keep
    /// left-then-right logical order. Empty `positions` uses [`Self::outer`],
    /// including its positional-port convention. Leaf argument order is unchanged.
    /// See the [example](Self::materialized).
    ///
    /// Each operand owns its live private dummies, which are renamed apart as
    /// for [`Self::try_mul`] before the selected ports contract. Public ports
    /// are never renamed or reordered, so `positions` and the strict pairing
    /// of equal explicit ports are unaffected.
    ///
    /// # Errors
    ///
    /// Rejects invalid or incompatible port pairs, unequal explicit indices, missing
    /// source ports, unsupported nested chains, or excessive index multiplicity
    /// which no private renaming resolves.
    pub fn contract_ports(
        &self,
        right: &SymbolicTensor<PartialStructure>,
        positions: &[PortPair],
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        self.hygienic_binary(right, |left, right| {
            left.contract_ports_prepared(right, positions)
        })
    }

    /// [`Self::contract_ports`] of hygienically prepared operands.
    fn contract_ports_prepared(
        &self,
        right: &Self,
        positions: &[PortPair],
    ) -> Result<Self, TensorCompositionError> {
        if positions.is_empty() {
            return self.outer_prepared(right);
        }
        let left_slots = self.structure.logical_slots();
        let right_slots = right.structure.logical_slots();
        let mut pairs = positions.to_vec();
        pairs.extend(
            left_slots
                .iter()
                .enumerate()
                .filter_map(|(left_position, left_slot)| {
                    (!positions.iter().any(|pair| pair.left == left_position))
                        .then_some((left_position, left_slot))
                })
                .flat_map(|(left_position, left_slot)| {
                    right_slots.iter().enumerate().filter_map(
                        move |(right_position, right_slot)| {
                            (!positions.iter().any(|pair| pair.right == right_position)
                            && matches!(
                                (left_slot.aind, right_slot.aind),
                                (PartialIndex::Explicit(left), PartialIndex::Explicit(right))
                                    if left == right && representations_match(left_slot, right_slot)
                            ))
                        .then_some(PortPair {
                            left: left_position,
                            right: right_position,
                        })
                        },
                    )
                }),
        );
        let mut contracted_left = HashSet::new();
        let mut contracted_right = HashSet::new();
        for pair in &pairs {
            if !contracted_left.insert(pair.left) || !contracted_right.insert(pair.right) {
                return Err(TensorCompositionError::Ambiguous(pairs));
            }
        }
        let indices = pairs
            .iter()
            .map(|&pair| {
                let left_slot = validate_position(&left_slots, pair.left)?;
                let right_slot = validate_position(&right_slots, pair.right)?;
                shared_index(left_slot, right_slot, pair).map(|index| (pair, index))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let interface = ProductPlan::free_interface(&self.structure, &right.structure, &pairs);
        let dummies = OnceCell::new();
        let mut left_indices = HashMap::new();
        let mut right_indices = HashMap::new();
        for (pair, shared) in indices {
            let index = shared.unwrap_or_else(|| {
                dummies
                    .get_or_init(|| Self::reserved_dummies([self, right]))
                    .fresh_index()
            });
            left_indices.insert(pair.left, index);
            right_indices.insert(pair.right, index);
        }
        let explicit =
            !self.structure.has_unresolved_ports() && !right.structure.has_unresolved_ports();
        let materialized;
        let (materialized_left, materialized_right) = if explicit {
            (self, right)
        } else {
            materialized = (
                self.reindex_interface_ports(&left_indices)?,
                right.reindex_interface_ports(&right_indices)?,
            );
            (&materialized.0, &materialized.1)
        };
        let generated = TensorProofs::default();
        let atom = if self.is_zero() || right.is_zero() {
            Atom::Zero
        } else if self.rank() == 1
            && right.rank() == 1
            && [self, right].into_iter().all(|operand| {
                matches!(operand.expression.as_view(), AtomView::Fun(vector)
                    if vector.get_symbol().has_tag(&SPENSO_TAG.rank1))
            })
        {
            // Only declared vector heads choose dot notation automatically.
            // A composite with one surviving axis retains its indexed factors;
            // the structural contractor can pack them into Schoonschip notation.
            self.compact_dot_expression(right, &generated)?
        } else {
            SymbolicTensor::bracket_product(
                materialized_left.expression.as_view(),
                materialized_right.expression.as_view(),
            )
        };
        SymbolicTensor::validate_outer_product(&[materialized_left, materialized_right])?;
        let mut result = SymbolicTensor::from_validated_parts(atom, interface);
        result.proofs.inherit_interfaces([&generated]);
        result.validate_rewrite("contract_ports", &[materialized_left, materialized_right])
    }

    fn compact_dot_expression(
        &self,
        right: &Self,
        generated: &TensorProofs,
    ) -> Result<Atom, TensorCompositionError> {
        Self::compact_dot_parts(
            &self.expression,
            self.structure.logical_slots()[0],
            Some(&self.proofs),
            right,
            generated,
        )
    }

    /// Spell an established rank-one contraction without constructing a prefix carrier.
    pub(super) fn compact_dot_parts(
        left: &Atom,
        left_slot: PartialSlot,
        left_proofs: Option<&TensorProofs>,
        right: &Self,
        generated: &TensorProofs,
    ) -> Result<Atom, TensorCompositionError> {
        let compact = |expression: &Atom, slot: PartialSlot, source: Option<&TensorProofs>| {
            if expression.is_zero() {
                return Ok(Atom::Zero);
            }
            let mut state = PortRewriteState::new(1);
            state.proofs = source;
            state.produced = Some(generated);
            state.explicit_copies = SymbolicTensor::index_is_named(slot.aind);
            let expression = rewrite_ports(
                expression.as_view(),
                &[slot],
                &HashMap::from([(0, slot.rep().to_symbolic([]))]),
                &mut state,
            )
            .into_owned();
            if !state.applied[0] {
                return Err(TensorCompositionError::MissingInterfacePort { position: 0 });
            }
            if source.is_none()
                && matches!(expression.as_view(), AtomView::Fun(vector)
                if vector.get_symbol().has_tag(&SPENSO_TAG.rank1))
            {
                generated
                    .retain_leaf_ports(expression.as_view(), vec![slot.rep().to_symbolic([])])?;
            }
            Ok(expression)
        };
        Ok(FunctionBuilder::new(SPENSO_TAG.dot)
            .add_arg(compact(left, left_slot, left_proofs)?)
            .add_arg(compact(
                &right.expression,
                right.structure.logical_slots()[0],
                Some(&right.proofs),
            )?)
            .finish())
    }

    pub fn chain_factors(
        &self,
        channel: MatrixChannel,
    ) -> Result<Vec<Atom>, TensorCompositionError> {
        let ChainParts {
            coefficient,
            mut factors,
            ..
        } = self.chain_parts(channel)?;
        if coefficient != Atom::num(1) {
            if let Some(first) = factors.first_mut() {
                *first *= coefficient;
            } else {
                factors.push(coefficient);
            }
        }
        Ok(factors)
    }

    fn chain_parts(&self, channel: MatrixChannel) -> Result<ChainParts, TensorCompositionError> {
        if !self.structure.has_unresolved_ports() {
            self.proofs
                .require_admitted()
                .map_err(TensorCompositionError::from)?;
        } else {
            // Raw positional interfaces can deliberately differ from a
            // builtin's registered argument order. The port rewrite below
            // owns their correspondence; only placeholder scopes are needed here.
            self.expression.validate_chain_like_nesting()?;
        }
        if root_chain_channel_is_live(self, channel) {
            let Some((coefficient, function)) =
                root_chain_parts(self.expression.as_view(), &self.proofs)
            else {
                unreachable!("a live root chain channel requires a chain function")
            };
            let factors = function
                .iter()
                .skip(2)
                .map(|factor| factor.to_owned())
                .collect::<Vec<_>>();
            // The existing factors keep the facts of this source.
            return Ok(ChainParts {
                coefficient,
                factors,
                templates: TensorProofs::default(),
            });
        }
        if contains_chain_like(self.expression.as_view()) {
            return Err(TensorCompositionError::NestedChainLike);
        }
        let (factor, templates) = channel_factor(self, channel)?;
        Ok(ChainParts {
            coefficient: Atom::num(1),
            factors: vec![factor],
            templates,
        })
    }

    /// Join the selected output and input channels, retaining uncontracted spectator ports.
    ///
    /// Each operand owns its live private dummies, which are renamed apart as
    /// for [`Self::try_mul`]; channels and spectator ports are public and
    /// never renamed.
    ///
    /// # Errors
    ///
    /// Rejects invalid or incompatible channels, ambiguous spectator contractions,
    /// index multiplicities which no private renaming resolves, and unsupported
    /// nested chain scopes.
    ///
    /// # Example
    ///
    /// ```
    /// use std::error::Error;
    /// use idenso::tensor::SymbolicTensor;
    /// use idenso::tensor::composition::{MatrixChannel, ProductPlan};
    /// use spenso::structure::representation::{Euclidean, RepName};
    /// use spenso::tensor_symbol;
    /// use symbolica::function;
    ///
    /// let rep = Euclidean {}.new_rep(3).to_lib();
    /// let matrix = SymbolicTensor::infer(function!(
    ///     tensor_symbol!("docs::matrix"), rep.to_symbolic([]), rep.to_symbolic([])
    /// ))?;
    /// let channel = MatrixChannel { input: 0, output: 1 };
    /// let product = matrix.compose(&matrix, channel, channel)?;
    /// assert_eq!(product.rank(), 2);
    /// assert!(product.trace_ports(channel)?.is_scalar());
    /// assert!(product.trace_unique()?.is_scalar());
    /// assert_eq!(product.clone().normalize_closed_root_chain()?.rank(), 2);
    /// let planned = ProductPlan::Compose(channel, channel).apply(&matrix, &matrix)?;
    /// assert!(planned.same_value(&product));
    /// # Ok::<(), Box<dyn Error>>(())
    /// ```
    pub fn compose(
        &self,
        right: &SymbolicTensor<PartialStructure>,
        left_channel: MatrixChannel,
        right_channel: MatrixChannel,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        self.hygienic_binary(right, |left, right| {
            left.compose_prepared(right, left_channel, right_channel)
        })
    }

    /// [`Self::compose`] of hygienically prepared operands.
    fn compose_prepared(
        &self,
        right: &Self,
        left_channel: MatrixChannel,
        right_channel: MatrixChannel,
    ) -> Result<Self, TensorCompositionError> {
        if left_channel.input == left_channel.output {
            return Err(TensorCompositionError::DegenerateChannel {
                input: left_channel.input,
                output: left_channel.output,
            });
        }
        if right_channel.input == right_channel.output {
            return Err(TensorCompositionError::DegenerateChannel {
                input: right_channel.input,
                output: right_channel.output,
            });
        }
        let left_slots = self.structure.logical_slots();
        let right_slots = right.structure.logical_slots();
        let left_input = validate_position(&left_slots, left_channel.input)?;
        let left_output = validate_position(&left_slots, left_channel.output)?;
        let right_input = validate_position(&right_slots, right_channel.input)?;
        let right_output = validate_position(&right_slots, right_channel.output)?;
        if !representations_match(&left_input, &left_output) {
            return Err(TensorCompositionError::IncompatiblePorts {
                left: left_channel.input,
                right: left_channel.output,
            });
        }
        let left_input_rep = representation(&left_input);
        let left_output_rep = representation(&left_output);
        if !(left_input_rep.rep.is_self_dual()
            || left_input_rep.rep.is_base() && left_output_rep.rep.is_dual())
        {
            return Err(TensorCompositionError::InvalidChannelOrientation {
                input: left_channel.input,
                output: left_channel.output,
            });
        }
        if !representations_match(&right_input, &right_output) {
            return Err(TensorCompositionError::IncompatiblePorts {
                left: right_channel.input,
                right: right_channel.output,
            });
        }
        let right_input_rep = representation(&right_input);
        let right_output_rep = representation(&right_output);
        if !(right_input_rep.rep.is_self_dual()
            || right_input_rep.rep.is_base() && right_output_rep.rep.is_dual())
        {
            return Err(TensorCompositionError::InvalidChannelOrientation {
                input: right_channel.input,
                output: right_channel.output,
            });
        }
        shared_index(
            left_output,
            right_input,
            PortPair {
                left: left_channel.output,
                right: right_channel.input,
            },
        )?;
        let spectator_pairs = left_slots
            .iter()
            .enumerate()
            .filter(|(position, _)| {
                *position != left_channel.input && *position != left_channel.output
            })
            .flat_map(|(left_position, left_slot)| {
                right_slots
                    .iter()
                    .enumerate()
                    .filter(move |(position, _)| {
                        *position != right_channel.input && *position != right_channel.output
                    })
                    .filter_map(move |(right_position, right_slot)| {
                        matches!(
                            (left_slot.aind, right_slot.aind),
                            (PartialIndex::Explicit(left), PartialIndex::Explicit(right))
                                if left == right && representations_match(left_slot, right_slot)
                        )
                        .then_some(PortPair {
                            left: left_position,
                            right: right_position,
                        })
                    })
            })
            .collect::<Vec<_>>();
        if spectator_pairs.iter().enumerate().any(|(position, pair)| {
            spectator_pairs[position + 1..]
                .iter()
                .any(|candidate| pair.left == candidate.left || pair.right == candidate.right)
        }) {
            return Err(TensorCompositionError::Ambiguous(spectator_pairs));
        }
        // A materialized shared endpoint is live in the chain result only;
        // publishing that result validates it.
        SymbolicTensor::validate_outer_product(&[self, right])?;
        let contracted_left = spectator_pairs
            .iter()
            .map(|pair| pair.left)
            .collect::<HashSet<_>>();
        let contracted_right = spectator_pairs
            .iter()
            .map(|pair| pair.right)
            .collect::<HashSet<_>>();

        let interface = Self::composite_interface(
            [left_input, right_output]
                .into_iter()
                .chain(
                    left_slots
                        .into_iter()
                        .enumerate()
                        .filter(|(position, _)| {
                            *position != left_channel.input
                                && *position != left_channel.output
                                && !contracted_left.contains(position)
                        })
                        .map(|(_, slot)| slot),
                )
                .chain(
                    right_slots
                        .into_iter()
                        .enumerate()
                        .filter(|(position, _)| {
                            *position != right_channel.input
                                && *position != right_channel.output
                                && !contracted_right.contains(position)
                        })
                        .map(|(_, slot)| slot),
                ),
        );
        let closed_channel = if MatrixChannel::endpoints_close(left_input, right_output) {
            Some(
                MatrixChannel {
                    input: 0,
                    output: 1,
                }
                .remap_output(left_input, right_output, &interface)?,
            )
        } else {
            None
        };
        if self.expression.as_view().is_zero() || right.expression.as_view().is_zero() {
            let value = SymbolicTensor::from_validated_parts(Atom::Zero, interface);
            let value = if let Some(channel) = closed_channel {
                value.close_selected_chain(Some(channel), left_input.rep())?
            } else {
                value
            };
            return value.validate_rewrite("compose", &[self, right]);
        }

        let left_parts = self.chain_parts(left_channel)?;
        let right_parts = right.chain_parts(right_channel)?;
        let atom = left_parts.coefficient
            * right_parts.coefficient
            * SPENSO_TAG.chain(
                port_atom(left_input),
                port_atom(right_output),
                left_parts.factors.into_iter().chain(right_parts.factors),
            );
        let mut value = SymbolicTensor::from_validated_parts(atom, interface);
        // A source that is already a chain keeps the raw ports of its leaves in
        // its own proofs, which finishing and closing the result consult.
        value.proofs.inherit_interfaces([
            &left_parts.templates,
            &right_parts.templates,
            &self.proofs,
            &right.proofs,
        ]);
        let value =
            if !self.structure.has_unresolved_ports() && !right.structure.has_unresolved_ports() {
                value
            } else {
                value.finish_product_parts([self, right])?
            };
        let value = if let Some(channel) = closed_channel {
            value.close_selected_chain(Some(channel), left_input.rep())?
        } else {
            value.normalize_closed_root_chain()?
        };
        value.validate_rewrite("compose", &[self, right])
    }

    /// Choose explicit contractions first, then established matrix composition.
    /// Other pairings maximize the number of contractions and use the number of
    /// unresolved-unresolved pairs to break ties. Equally preferred plans are ambiguous.
    pub fn product_plan(
        &self,
        right: &SymbolicTensor<PartialStructure>,
    ) -> Result<ProductPlan, TensorCompositionError> {
        if self.is_scalar() || right.is_scalar() {
            return Ok(ProductPlan::Scalar);
        }
        if Self::interface_is_named(&self.structure) && Self::interface_is_named(&right.structure) {
            return ProductPlan::named(&self.structure, &right.structure).map(|(plan, _)| plan);
        }
        let candidates = compatible_pairs(&self.structure, &right.structure);
        let left_slots = self.structure.logical_slots();
        let right_slots = right.structure.logical_slots();
        // Repeated explicit labels fix their partners before unresolved ports are considered.
        let mut pairs = candidates
            .iter()
            .copied()
            .filter(|pair| {
                matches!(
                    (left_slots[pair.left].aind, right_slots[pair.right].aind),
                    (PartialIndex::Explicit(_), PartialIndex::Explicit(_))
                )
            })
            .collect::<Vec<_>>();
        let mut named_left = HashSet::new();
        let mut named_right = HashSet::new();
        for pair in &pairs {
            if !named_left.insert(pair.left) || !named_right.insert(pair.right) {
                return Err(TensorCompositionError::Ambiguous(pairs));
            }
        }
        let remaining = candidates
            .iter()
            .copied()
            .filter(|pair| !named_left.contains(&pair.left) && !named_right.contains(&pair.right))
            .collect::<Vec<_>>();
        // Fully determined Einstein contractions need no matrix-channel inference.
        // A rank-two composite may expose its ports on separate vector factors,
        // which cannot each supply both placeholders required by a chain factor.
        if !remaining.is_empty()
            && let (Some(left_channel), Some(right_channel)) =
                (self.matrix_channel(), right.matrix_channel())
        {
            let channel_pair = PortPair {
                left: left_channel.output,
                right: right_channel.input,
            };
            // Matrix composition keeps its channel convention, but cannot override named contractions.
            if candidates.contains(&channel_pair)
                && pairs.iter().all(|pair| {
                    *pair == channel_pair
                        || (pair.left == left_channel.input && pair.right == right_channel.output)
                        || (pair.left != left_channel.input
                            && pair.left != left_channel.output
                            && pair.right != right_channel.input
                            && pair.right != right_channel.output)
                })
            {
                return Ok(ProductPlan::Compose(left_channel, right_channel));
            }
        }
        // Minimum-cost augmenting paths maximize simultaneous contractions first,
        // then prefer unresolved-unresolved pairs. Matched edges run backwards so
        // a later augmentation can revise an earlier choice without losing that priority.
        let pair_cost = |pair: PortPair| {
            isize::from(!matches!(
                (left_slots[pair.left].aind, right_slots[pair.right].aind),
                (PartialIndex::Open(_), PartialIndex::Open(_))
            ))
        };
        let best_matching = |excluded: Option<PortPair>| {
            let mut left_matches: Vec<Option<usize>> = vec![None; left_slots.len()];
            let mut right_matches: Vec<Option<usize>> = vec![None; right_slots.len()];
            let right_offset = left_slots.len();
            loop {
                let mut predecessors = vec![None; right_slots.len()];
                let mut distances = vec![None; left_slots.len() + right_slots.len()];
                for (position, matched) in left_matches.iter().enumerate() {
                    if matched.is_none() {
                        distances[position] = Some(0isize);
                    }
                }
                // Reverse edges can have negative costs, so use Bellman-Ford rather
                // than a breadth-first search. Optimal residual matchings have no negative cycles.
                for _ in 0..distances.len() {
                    let mut changed = false;
                    for &pair in remaining.iter().filter(|&&pair| Some(pair) != excluded) {
                        let (from, to, cost) = if left_matches[pair.left] == Some(pair.right) {
                            (right_offset + pair.right, pair.left, -pair_cost(pair))
                        } else {
                            (pair.left, right_offset + pair.right, pair_cost(pair))
                        };
                        let Some(distance) = distances[from] else {
                            continue;
                        };
                        let distance = distance + cost;
                        if distances[to].is_none_or(|current| distance < current) {
                            distances[to] = Some(distance);
                            if to >= right_offset {
                                predecessors[pair.right] = Some(pair.left);
                            }
                            changed = true;
                        }
                    }
                    if !changed {
                        break;
                    }
                }
                let target = right_matches
                    .iter()
                    .enumerate()
                    .filter(|(_, matched)| matched.is_none())
                    .filter_map(|(position, _)| {
                        distances[right_offset + position].map(|cost| (position, cost))
                    })
                    .min_by_key(|&(_, cost)| cost);
                let Some((mut target, _)) = target else {
                    break;
                };
                loop {
                    let source = predecessors[target].unwrap();
                    let previous = left_matches[source].replace(target);
                    right_matches[target] = Some(source);
                    match previous {
                        Some(previous) => target = previous,
                        None => break,
                    }
                }
            }
            right_matches
                .into_iter()
                .enumerate()
                .filter_map(|(right, left)| left.map(|left| PortPair { left, right }))
                .collect::<Vec<_>>()
        };
        let score = |pairs: &[PortPair]| {
            (
                pairs.len(),
                pairs.iter().filter(|&&pair| pair_cost(pair) == 0).count(),
            )
        };
        let unmatched_pairs = best_matching(None);
        // A competing plan must tie on both contraction count and open-pair preference.
        if unmatched_pairs
            .iter()
            .any(|&pair| score(&best_matching(Some(pair))) == score(&unmatched_pairs))
        {
            return Err(TensorCompositionError::Ambiguous(remaining));
        }
        pairs.extend(unmatched_pairs);
        if pairs.is_empty() {
            Ok(ProductPlan::Outer)
        } else {
            Ok(ProductPlan::Contract(pairs))
        }
    }

    /// Select scalar, outer, contraction, or matrix composition from the stored ports.
    /// Ambiguous pairings return an error. The fallible `*` operator delegates here:
    /// `let product = (&left * &right)?;`.
    /// Named outer/contraction results expose canonical free-axis order without
    /// reordering leaf arguments. Surviving unresolved ports or internal open-axis
    /// markers retain left-then-right logical order. Scalar products use the
    /// same result contract. Matrix input/output roles follow the actual chain
    /// endpoints even when canonical axes move their positions.
    /// See the [example](SymbolicTensor).
    ///
    /// # Scoping
    ///
    /// Each operand is one scope and owns its live private dummies: only its
    /// public ports meet the other operand. A private dummy which would meet a
    /// name of the other operand is renamed to a fresh dummy before planning,
    /// by exact representation, dimension and index, never renaming a public
    /// port, bare scalar slot or scalar metadata. When the name is a port of
    /// the other operand, the private dummy moves and the port stays free;
    /// when both operands bind it privately, the right operand's dummy moves.
    /// For `X_{ab} = A_{aij} B^{ij}_b` and `Y_{bc} = C_{bij} D^{ij}_c`, each
    /// admitted on its own, `X * Y` is `(XY)_{ac}` and contracts only `b`.
    /// A dummy bound with a single written use, such as `i` in `dot(Q_i, P)`
    /// with a compact partner `P`, is private in the same way. The explicit
    /// compositions [`Self::outer`], [`Self::contract_ports`],
    /// [`Self::compose`], [`Self::dot`] and [`ProductPlan::apply`] scope their
    /// operands identically while keeping their selected wiring strict.
    ///
    /// Parenthesization therefore sets the scopes of a reused name: in
    /// `(A_i * B_i) * C_i` the first pair is closed and `C_i` stays free, while
    /// `A_i * (B_i * C_i)` keeps `A_i` free. Raw admission of `A_i B_i C_i`
    /// and products with ambiguous public ports, such as `T_{ii} * V^i`, are
    /// still rejected. Producer-claimed private indices take their producer
    /// scope first; see [`Self::try_mul_many`] for batched products.
    ///
    /// # Errors
    ///
    /// Rejects invalid source metadata, ambiguous compatible pairings, unsupported
    /// channel composition, or explicit-index multiplicity which no private
    /// renaming resolves, such as a third public port of one name.
    pub fn try_mul(
        &self,
        right: &SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        Ok(self.multiply_composition(right)?)
    }

    pub(super) fn multiply_composition(
        &self,
        right: &SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        for source in [self, right] {
            if !source.structure.has_unresolved_ports() {
                source
                    .proofs
                    .require_admitted()
                    .map_err(TensorCompositionError::from)?;
            } else {
                SymbolicTensor::validate_outer_product(&[source])?;
            }
        }
        let operands = [self, right];
        let prepared = Self::hygienic_product_factors(&operands)?;
        let [left, right] = [0, 1].map(|position| prepared.factor(position));
        // Named operands plan and derive their free interface in one port merge.
        let (plan, named_interface) = if Self::interface_is_named(&left.structure)
            && Self::interface_is_named(&right.structure)
        {
            let (plan, interface) = ProductPlan::named(&left.structure, &right.structure)?;
            (plan, Some(interface))
        } else {
            (left.product_plan(right)?, None)
        };
        let compact_dot = matches!(&plan, ProductPlan::Contract(_))
            && left.rank() == 1
            && right.rank() == 1
            && [left, right].into_iter().all(|operand| {
                matches!(operand.expression.as_view(), AtomView::Fun(vector)
                    if vector.get_symbol().has_tag(&SPENSO_TAG.rank1))
            });
        if !matches!(&plan, ProductPlan::Compose(..))
            && left.borrowed_parts().product_is_normalized()
            && right.borrowed_parts().product_is_normalized()
        {
            // The plan already checked pairing and ambiguity. Named free
            // interfaces use canonical order, including ports carried only by
            // zero and scalar operations.
            let interface = match (named_interface, &plan) {
                (Some(interface), _) => interface,
                (None, ProductPlan::Scalar | ProductPlan::Outer) => {
                    ProductPlan::free_interface(&left.structure, &right.structure, &[])
                }
                (None, ProductPlan::Contract(pairs)) => {
                    ProductPlan::free_interface(&left.structure, &right.structure, pairs)
                }
                (None, ProductPlan::Compose(..)) => unreachable!(),
            };
            // The literal scalar unit binds nothing, so it leaves its
            // partner's live uses unchanged.
            let unit_product = [(left, right), (right, left)]
                .into_iter()
                .find_map(|(unit, source)| unit.is_neutral_unit().then_some(source));
            if unit_product.is_none() {
                SymbolicTensor::validate_outer_product(&[left, right])?;
            }
            let generated = TensorProofs::default();
            let expression = if compact_dot {
                left.compact_dot_expression(right, &generated)?
            } else {
                &left.expression * &right.expression
            };
            if let Some(source) = unit_product
                && expression == source.expression
                && interface == source.structure
                && source
                    .proofs
                    .owns_published_interface(expression.as_view(), &interface)
            {
                let value = Self {
                    is_metric: matches!(expression.as_view(), AtomView::Fun(fun) if fun.get_symbol() == ETS.metric),
                    is_composite: !matches!(expression.as_view(), AtomView::Fun(_)),
                    expression,
                    structure: interface,
                    proofs: source.proofs.clone(),
                    work: Default::default(),
                };
                return Ok(prepared.finish(value)?);
            }
            let mut value = Self::from_validated_parts(expression, interface);
            value
                .proofs
                .inherit_product_interfaces([&generated, &left.proofs, &right.proofs]);
            let _ = value.proofs.normalized_product.set(true);
            if let Some(bindings) =
                Self::product_outer_bindings(&[left, right], &value, compact_dot)?
            {
                value.seed_outer_bindings(bindings);
            }
            #[cfg(debug_assertions)]
            if compact_dot {
                TensorProofs::assert_normalization_preserves_interface(
                    "multiply",
                    &[&left.expression, &right.expression],
                    &value.expression,
                    Ok(&value.structure),
                    None,
                );
            }
            return Ok(prepared.finish(value)?);
        }
        let value = plan.apply_prepared(left, right)?;
        Ok(prepared.finish(value)?)
    }

    /// See the [example](Self::compose).
    ///
    /// # Errors
    ///
    /// Rejects invalid, degenerate, or incompatible channels, unsupported nested
    /// chain scopes, or excessive explicit-index multiplicity.
    pub fn trace_ports(
        &self,
        channel: MatrixChannel,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        self.trace_ports_with_order(channel, TraceOrder::Cyclic)
    }

    /// Close one matrix channel into a non-cyclic ordered trace starting at
    /// `reading_point`, emitting `spenso::trace(rep, spenso::ordered(...))`.
    ///
    /// # Errors
    ///
    /// Rejects invalid or incompatible channels, spectator channels on an
    /// already-rooted chain/trace, nested chain scopes, and out-of-range
    /// reading points.
    pub fn trace_ports_ordered(
        &self,
        channel: MatrixChannel,
        reading_point: usize,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        self.trace_ports_with_order(channel, TraceOrder::Ordered(reading_point))
    }

    fn trace_ports_with_order(
        &self,
        channel: MatrixChannel,
        order: TraceOrder,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        if !self.structure.has_unresolved_ports() {
            self.proofs
                .require_admitted()
                .map_err(TensorCompositionError::from)?;
        } else {
            self.expression.validate_chain_like_nesting()?;
        }
        if channel.input == channel.output {
            return Err(TensorCompositionError::DegenerateChannel {
                input: channel.input,
                output: channel.output,
            });
        }
        let slots = self.structure.logical_slots();
        let input = validate_position(&slots, channel.input)?;
        let output = validate_position(&slots, channel.output)?;
        if !representations_match(&input, &output) {
            return Err(TensorCompositionError::IncompatiblePorts {
                left: channel.input,
                right: channel.output,
            });
        }
        let input_rep = representation(&input);
        let output_rep = representation(&output);
        if !(input_rep.rep.is_self_dual() || input_rep.rep.is_base() && output_rep.rep.is_dual()) {
            return Err(TensorCompositionError::InvalidChannelOrientation {
                input: channel.input,
                output: channel.output,
            });
        }
        let shared = shared_index(
            input,
            output,
            PortPair {
                left: channel.input,
                right: channel.output,
            },
        )?;
        // A materialized traced endpoint is live in the trace only; publishing
        // that result validates it.
        SymbolicTensor::validate_outer_product(&[self])?;
        let interface = without_positions(&self.structure, &[channel.input, channel.output]);
        if self.expression.as_view().is_zero() {
            if let TraceOrder::Ordered(reading_point) = order
                && reading_point > 0
            {
                return Err(TensorCompositionError::InvalidResultInterface(format!(
                    "reading point {reading_point} is outside a zero trace"
                )));
            }
            let mut value = SymbolicTensor::from_validated_parts(Atom::Zero, interface)
                .validate_rewrite("trace_ports", &[self])?;
            // The traced endpoints of a zero form a dead pair; only the
            // remaining ports stay reserved.
            value.retire_zero_owners();
            return Ok(value);
        }

        if !root_chain_channel_is_live(self, channel)
            && matches!(self.expression.as_view(), AtomView::Fun(function)
            if function.get_symbol() == SPENSO_TAG.chain
                || function.get_symbol() == SPENSO_TAG.trace)
        {
            if matches!(order, TraceOrder::Ordered(_)) {
                return Err(TensorCompositionError::InvalidResultInterface(
                    "non-cyclic trace requires closing the chain's own matrix channel".to_owned(),
                ));
            }
            // The root shorthand already owns the global `in`/`out` placeholders.
            // Close a spectator pair in place instead of adding a second consumer.
            let index = shared.unwrap_or_else(|| Self::reserved_dummies([self]).fresh_index());
            let (atom, rewritten) = self.materialize_interface_parts(&HashMap::from([
                (channel.input, index),
                (channel.output, index),
            ]))?;
            let interface = if !interface.has_unresolved_ports() {
                interface
            } else {
                interface_in_atom_order(&atom, &interface)?
            };
            let mut value = SymbolicTensor::from_validated_parts(atom, interface);
            value.proofs.inherit_interfaces([&rewritten, &self.proofs]);
            return value
                .finish_parts()?
                .validate_rewrite("trace_ports", &[self]);
        }
        if contains_chain_like(self.expression.as_view())
            && !root_chain_channel_is_live(self, channel)
        {
            return Err(TensorCompositionError::NestedChainLike);
        }

        let mut parts = self.chain_parts(channel)?;
        let atom = match order {
            TraceOrder::Ordered(reading_point) => {
                if reading_point >= parts.factors.len().max(1) {
                    return Err(TensorCompositionError::InvalidResultInterface(format!(
                        "reading point {reading_point} is outside a trace of length {}",
                        parts.factors.len()
                    )));
                }
                parts.factors.rotate_left(reading_point);
                parts.coefficient
                    * shadowing::trace_ordered(input.rep().to_symbolic([]), parts.factors)
            }
            TraceOrder::Cyclic => {
                parts.coefficient * shadowing::trace(input.rep().to_symbolic([]), parts.factors)
            }
        };
        let interface = if !interface.has_unresolved_ports() {
            interface
        } else {
            interface_in_atom_order(&atom, &interface)?
        };
        let mut value = SymbolicTensor::from_validated_parts(atom, interface);
        value.proofs.inherit_interfaces([&parts.templates]);
        value.validate_rewrite("trace_ports", &[self])
    }

    /// See the [example](Self::compose).
    ///
    /// # Errors
    ///
    /// Rejects tensors without a unique matrix channel or a channel that fails tracing.
    pub fn trace_unique(&self) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        let channel = self
            .matrix_channel()
            .ok_or(TensorCompositionError::NoMatrixChannel)?;
        self.trace_ports(channel)
    }

    /// Close the unique matrix channel into a non-cyclic ordered trace starting
    /// at `reading_point`.
    ///
    /// # Errors
    ///
    /// Rejects tensors without a unique matrix channel or an invalid reading point.
    pub fn trace_unique_ordered(
        &self,
        reading_point: usize,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        let channel = self
            .matrix_channel()
            .ok_or(TensorCompositionError::NoMatrixChannel)?;
        self.trace_ports_ordered(channel, reading_point)
    }
}

use std::ops::{Add, Div, Mul, Sub};

macro_rules! impl_symbolic_tensor_binary_op {
    ($structure:ty, $trait:ident, $fn_name:ident, $method:ident) => {
        impl $trait<SymbolicTensor<$structure>> for SymbolicTensor<$structure> {
            type Output = Result<SymbolicTensor<$structure>, TensorInferenceError>;

            #[inline]
            fn $fn_name(self, rhs: SymbolicTensor<$structure>) -> Self::Output {
                self.$method(&rhs)
            }
        }

        impl $trait<&SymbolicTensor<$structure>> for SymbolicTensor<$structure> {
            type Output = Result<SymbolicTensor<$structure>, TensorInferenceError>;

            #[inline]
            fn $fn_name(self, rhs: &SymbolicTensor<$structure>) -> Self::Output {
                self.$method(rhs)
            }
        }

        impl $trait<SymbolicTensor<$structure>> for &SymbolicTensor<$structure> {
            type Output = Result<SymbolicTensor<$structure>, TensorInferenceError>;

            #[inline]
            fn $fn_name(self, rhs: SymbolicTensor<$structure>) -> Self::Output {
                self.$method(&rhs)
            }
        }

        impl $trait<&SymbolicTensor<$structure>> for &SymbolicTensor<$structure> {
            type Output = Result<SymbolicTensor<$structure>, TensorInferenceError>;

            #[inline]
            fn $fn_name(self, rhs: &SymbolicTensor<$structure>) -> Self::Output {
                self.$method(rhs)
            }
        }
    };
}

impl_symbolic_tensor_binary_op!(PartialStructure, Add, add, try_add);
impl_symbolic_tensor_binary_op!(PartialStructure, Sub, sub, try_sub);
impl_symbolic_tensor_binary_op!(PartialStructure, Mul, mul, try_mul);
impl_symbolic_tensor_binary_op!(PartialStructure, Div, div, try_div);

impl_symbolic_tensor_binary_op!(spenso::structure::IndexedStructure, Add, add, try_add);
impl_symbolic_tensor_binary_op!(spenso::structure::IndexedStructure, Sub, sub, try_sub);
impl_symbolic_tensor_binary_op!(spenso::structure::IndexedStructure, Mul, mul, try_mul);
impl_symbolic_tensor_binary_op!(spenso::structure::IndexedStructure, Div, div, try_div);

#[cfg(test)]
mod tests {
    use super::super::inference::tests::{
        INFERENCE_CALLS, OCCURRENCE_FUNCTION_VISITS, SCOPE_VALIDATIONS,
    };
    use super::*;
    use crate::color::CS;
    use crate::dirac::{AGS, Larin};
    use crate::representations::{Bispinor, ColorAdjoint, ColorFundamental};
    use crate::test_support;
    #[cfg(feature = "bincode")]
    use bincode::config;
    use spenso::algebra::ScalarMul;
    use spenso::network::graph::{NetworkNode, NetworkOp};
    use spenso::network::library::FunctionLibrary;
    use spenso::network::library::function_lib::Wrap;
    use spenso::network::parsing::{NetworkParse, ParseSettings};
    use spenso::network::tags::structured;
    use spenso::network::tags::structured::StructuredPrintContext;
    use spenso::structure::dimension::Dimension;
    use spenso::structure::partial::PartialIndex;
    use spenso::structure::representation::{ExtendibleReps, Minkowski, RepName};
    use spenso::structure::slot::{DummyAind, ParseableAind};
    use spenso::{broadcast_symbol, tensor_symbol, vector_symbol};
    use std::convert::Infallible;
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    use std::sync::{Arc, Mutex};
    use symbolica::atom::Symbol;
    use symbolica::domains::float::Float;
    use symbolica::printer::mathml::{MathMlLimits, MathMlPageOptions};
    use symbolica::printer::{Render, RenderOptions};
    #[cfg(feature = "bincode")]
    use symbolica::state::StateMap;
    use symbolica::{function, symbol};

    fn rep() -> Representation<LibraryRep> {
        ExtendibleReps::EUCLIDEAN.new_rep(Dimension::Concrete(4))
    }

    fn tensor(name: &str, reps: &[Representation<LibraryRep>]) -> SymbolicTensor<PartialStructure> {
        let symbol: Symbol = SPENSO_TAG.tensor_symbol(name);
        let ports = reps
            .iter()
            .enumerate()
            .map(|(position, rep)| rep.slot(PartialIndex::open(position)))
            .collect::<Vec<_>>();
        partial_tensor(symbol, &ports, &ports)
    }

    fn partial_tensor(
        symbol: Symbol,
        atom_ports: &[PartialSlot],
        logical_ports: &[PartialSlot],
    ) -> SymbolicTensor<PartialStructure> {
        let atom = atom_ports
            .iter()
            .fold(FunctionBuilder::new(symbol), |builder, &slot| {
                builder.add_arg(port_atom(slot))
            })
            .finish();
        SymbolicTensor::from_produced_parts(
            atom,
            PartialStructure::from_logical_slots(logical_ports.iter().copied()),
        )
        .unwrap()
    }

    #[test]
    fn network_admission_covers_compact_syntax_the_parser_cannot_lower() {
        let rep = rep();
        let compact = || rep.to_symbolic([]);
        let explicit = |index| {
            rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(index))
                .to_atom()
        };
        let matrix = SPENSO_TAG.tensor_symbol("unresolved_port_matrix");
        let vector = SPENSO_TAG.tensor_symbol("unresolved_port_vector");
        let opaque = symbol!("unresolved_port_opaque");
        let open = function!(matrix, compact(), compact());
        let half_open = function!(matrix, compact(), explicit(1));
        let indexed = function!(matrix, explicit(1), explicit(2));
        let open_vector = function!(vector, compact());

        for (atom, unresolved) in [
            (open.clone(), true),
            (half_open.clone(), true),
            (open.pow(Atom::num(3)), true),
            (half_open.pow(Atom::num(-2)), true),
            (function!(SPENSO_TAG.bracket, &open).pow(Atom::num(3)), true),
            (&indexed + &half_open, true),
            (&indexed * &open_vector, true),
            (indexed.clone(), false),
            (indexed.pow(Atom::num(3)), false),
            (
                function!(SPENSO_TAG.bracket, &indexed).pow(Atom::num(3)),
                false,
            ),
            // The network parser expands compact `dot` and metric operands itself,
            // but not a powered operand, which needs lowering first.
            (function!(SPENSO_TAG.dot, &open_vector, &open_vector), false),
            (
                function!(SPENSO_TAG.dot, open_vector.pow(Atom::num(3)), &open_vector),
                true,
            ),
            (function!(ETS.metric, &open_vector, explicit(1)), false),
            (
                function!(ETS.metric, open_vector.pow(Atom::num(3)), explicit(1)),
                true,
            ),
            // Untagged functions keep their arguments opaque on both routes.
            (function!(opaque, &open), false),
        ] {
            assert_eq!(
                SymbolicTensor::<PartialStructure>::requires_network_admission(atom.as_view()),
                unresolved,
                "{atom}"
            );
        }
    }

    fn assert_many_matches_fold(
        factors: &[&SymbolicTensor<PartialStructure>],
    ) -> SymbolicTensor<PartialStructure> {
        let expected = factors
            .iter()
            .try_fold(
                SymbolicTensor::infer(Atom::one()).unwrap(),
                |left, right| left.try_mul(right),
            )
            .unwrap();
        let actual = SymbolicTensor::try_mul_many(factors.iter().copied()).unwrap();
        assert_eq!(actual.expression, expected.expression);
        assert_eq!(
            actual.structure.logical_slots(),
            expected.structure.logical_slots()
        );
        let actual_history = actual.live_index_counts().unwrap();
        let expected_history = expected.live_index_counts().unwrap();
        assert_eq!(
            actual_history.oriented_entries().collect::<Vec<_>>(),
            expected_history.oriented_entries().collect::<Vec<_>>()
        );
        assert_eq!(actual_history.selected_pair, expected_history.selected_pair);
        actual
    }

    #[test]
    fn scalar_unit_products_reuse_exact_admission_and_isolate_following_producers() {
        test_support::test_initialize();
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let head = tensor_symbol!(
            "unit_product_callback",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let [free, dummy, renamed] = [90211, 90212, 90213]
            .map(|label| rep().slot::<AbstractIndex, _>(AbstractIndex::Normal(label)));
        let source = SymbolicTensor::infer(function!(
            head,
            free.to_atom(),
            dummy.to_atom(),
            dummy.to_atom()
        ))
        .unwrap();
        let one = SymbolicTensor::infer(Atom::one()).unwrap();
        assert!(source.borrowed_parts().product_is_normalized());
        let declarations = source.admitted_leaf_interfaces().lock().unwrap().clone();
        for (left, right) in [(&source, &one), (&one, &source)] {
            calls.store(0, Ordering::Relaxed);
            let expected = &left.expression * &right.expression;
            let expected_calls = calls.swap(0, Ordering::Relaxed);
            let result = left.try_mul(right).unwrap();
            assert_eq!(calls.load(Ordering::Relaxed), expected_calls);
            assert_eq!(result.expression, expected);
            assert_eq!(result.structure, source.structure);
            assert_eq!(result.proofs.normalized_product.get(), Some(&true));
            assert!(Arc::ptr_eq(
                result.proofs.admitted_interfaces.get().unwrap(),
                source.proofs.admitted_interfaces.get().unwrap()
            ));
            assert_eq!(result.live_index_counts().unwrap().count(dummy), 2);
            let mapped = result
                .renamed_indices(&HashMap::from([(free.aind(), renamed.aind())]))
                .unwrap();
            assert_ne!(mapped.expression, result.expression);
            assert_eq!(
                *source.admitted_leaf_interfaces().lock().unwrap(),
                declarations
            );
        }
    }

    #[test]
    fn scalar_unit_products_canonicalize_named_ports() {
        test_support::test_initialize();
        let [a, b] = [90221, 90222]
            .map(|label| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(label))));
        let head = tensor_symbol!("unit_product_ordered_ports");
        let source = partial_tensor(head, &[b, a], &[b, a]);
        let one = SymbolicTensor::infer(Atom::one()).unwrap();
        assert_ne!(source.structure.logical_slots(), vec![a, b]);
        for result in [source.try_mul(&one).unwrap(), one.try_mul(&source).unwrap()] {
            assert_eq!(result.expression, source.expression);
            assert_eq!(result.structure.logical_slots(), vec![a, b]);
            assert_eq!(result.proofs.normalized_product.get(), Some(&true));
        }
    }

    #[cfg(feature = "bincode")]
    #[test]
    fn partial_scalar_products_keep_storage_open_history_through_archives() {
        test_support::test_initialize();
        let marker = AbstractIndex::Open { owner: 7, axis: 0 };
        let structure = PartialStructure::from_logical_slots([
            rep().slot(PartialIndex::Explicit(marker)),
            rep().slot(PartialIndex::open(0)),
        ]);
        let source = SymbolicTensor::from_declared_parts(Atom::Zero, structure).unwrap();
        let one = SymbolicTensor::infer(Atom::one()).unwrap();
        for product in [
            source.try_mul(&one).unwrap(),
            one.try_mul(&source).unwrap(),
            SymbolicTensor::try_mul_many([&source, &one]).unwrap(),
        ] {
            assert_eq!(product.structure, source.structure);
            assert_eq!(
                product
                    .live_index_counts()
                    .unwrap()
                    .count(rep().slot(marker)),
                1
            );
            let bytes = bincode::encode_to_vec(&product, config::standard()).unwrap();
            let (restored, consumed): (SymbolicTensor<PartialStructure>, _) =
                bincode::decode_from_slice_with_context(
                    &bytes,
                    config::standard(),
                    StateMap::default(),
                )
                .unwrap();
            assert_eq!(consumed, bytes.len());
            assert!(restored.same_value(&product));
            assert_eq!(
                restored
                    .live_index_counts()
                    .unwrap()
                    .count(rep().slot(marker)),
                1
            );
        }
    }

    #[test]
    fn multiply_many_empty_and_singleton_keep_seeded_scalar_semantics() {
        test_support::test_initialize();
        let one = assert_many_matches_fold(&[]);
        assert_eq!(one.expression, Atom::one());
        assert!(one.is_scalar());
        let ports = [99709, 99701]
            .map(|index| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let leaf = partial_tensor(SPENSO_TAG.tensor_symbol("many_singleton"), &ports, &ports);
        let canonical = assert_many_matches_fold(&[&leaf]);
        assert_ne!(
            leaf.structure.logical_slots(),
            canonical.structure.logical_slots()
        );
        assert_eq!(canonical.expression, leaf.expression);
        for interface in [
            leaf.structure.clone(),
            PartialStructure::from_logical_slots([ports[0], ports[0]]),
            PartialStructure::from_logical_slots([rep().slot(PartialIndex::open(0)), ports[1]]),
        ] {
            let zero = SymbolicTensor::from_declared_parts(Atom::Zero, interface).unwrap();
            let product = assert_many_matches_fold(&[&zero]);
            assert!(product.is_zero());
            assert_eq!(product.rank(), 2);
        }
    }

    #[test]
    fn multiply_many_stops_at_the_first_none_from_non_fused_input() {
        test_support::test_initialize();
        let two = SymbolicTensor::infer(Atom::num(2)).unwrap();
        let three = SymbolicTensor::infer(Atom::num(3)).unwrap();
        let factors = || {
            let mut steps = [Some(&two), None, Some(&three)].into_iter();
            iter::from_fn(move || steps.next().flatten())
        };
        let expected = factors()
            .try_fold(
                SymbolicTensor::infer(Atom::one()).unwrap(),
                |left, right| left.try_mul(right),
            )
            .unwrap();
        let actual = SymbolicTensor::try_mul_many(factors()).unwrap();
        assert_eq!(expected.expression, Atom::num(2));
        assert!(actual.same_value(&expected));
    }

    #[test]
    fn multiply_many_named_runs_preserve_factors_ports_and_future_collisions() {
        test_support::test_initialize();
        let ports = (99710..99719)
            .map(|index| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(index))))
            .collect::<Vec<_>>();
        let factors = ports
            .windows(2)
            .enumerate()
            .map(|(position, pair)| {
                let slots = [pair[1], pair[0]];
                partial_tensor(
                    SPENSO_TAG.tensor_symbol(&format!("many_named_{position}")),
                    &slots,
                    &slots,
                )
            })
            .collect::<Vec<_>>();
        let product = assert_many_matches_fold(&factors.iter().collect::<Vec<_>>());
        assert_eq!(product.structure.logical_slots(), [ports[0], ports[8]]);
        assert_eq!(
            product.expression,
            Atom::product(factors.iter().map(|factor| &factor.expression))
        );
        let probe = partial_tensor(
            SPENSO_TAG.tensor_symbol("many_probe"),
            &ports[3..4],
            &ports[3..4],
        );
        // An interior pair of the batch is renamed apart from a later free use.
        let reused = rep().slot(AbstractIndex::Normal(99713));
        test_support::assert_port_kept_beside_renamed_pair(
            &product.try_mul(&probe).unwrap(),
            reused,
        );
        test_support::assert_port_kept_beside_renamed_pair(
            &SymbolicTensor::try_mul_many([&product, &probe]).unwrap(),
            reused,
        );
        let x = Atom::var(symbol!("many_factor_x"));
        let y = Atom::var(symbol!("many_factor_y"));
        let scalar = SymbolicTensor::infer((&x + &y).pow(7)).unwrap();
        let scaled = assert_many_matches_fold(&[&scalar, &product, &scalar]);
        assert_eq!(scaled.expression, (&x + &y).pow(14) * product.expression);
    }

    #[test]
    fn multiply_many_retires_zero_history_and_keeps_closed_scopes() {
        test_support::test_initialize();
        let slot = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(99721)));
        let a = partial_tensor(SPENSO_TAG.tensor_symbol("many_cancel_a"), &[slot], &[slot]);
        let b = partial_tensor(SPENSO_TAG.tensor_symbol("many_cancel_b"), &[slot], &[slot]);
        let pair = assert_many_matches_fold(&[&a, &b]);
        let retained = rep().slot(AbstractIndex::Normal(99721));
        // Subtraction binds each summand's internal pairs. A closed scalar
        // exports no identities, even when its payload cancels to zero.
        let closed_zero = pair.try_sub(&pair).unwrap();
        assert_eq!(closed_zero.expression, Atom::Zero);
        assert!(closed_zero.is_scalar());
        assert_eq!(closed_zero.live_index_counts().unwrap().count(retained), 0);
        let scalar = SymbolicTensor::infer(Atom::num(2)).unwrap();
        let scoped_zero = assert_many_matches_fold(&[&closed_zero, &scalar]);
        let accepted = assert_many_matches_fold(&[&scoped_zero, &a]);
        assert_eq!(accepted.expression, Atom::Zero);
        assert_eq!(
            accepted.structure.logical_slots(),
            a.structure.logical_slots()
        );
        assert_eq!(accepted.live_index_counts().unwrap().count(retained), 1);

        // Multiplicative zero erases the payload and with it the pair it
        // contracted, so a later use of that index is a fresh port.
        let scalar_zero = SymbolicTensor::infer(Atom::Zero).unwrap();
        let erased = assert_many_matches_fold(&[&pair, &scalar_zero, &scalar]);
        assert_eq!(erased.expression, Atom::Zero);
        assert!(erased.is_scalar());
        assert_eq!(erased.live_index_counts().unwrap().count(retained), 0);
        for result in [
            erased.try_mul(&a),
            SymbolicTensor::try_mul_many([&erased, &a]),
        ] {
            let ranked = result.unwrap();
            assert_eq!(ranked.expression, Atom::Zero);
            assert_eq!(
                ranked.structure.logical_slots(),
                a.structure.logical_slots()
            );
        }
        let nominal = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([slot]),
        )
        .unwrap();
        assert!(matches!(
            SymbolicTensor::try_mul_many([&nominal, &a, &b]),
            Err(TensorInferenceError::Composition(TensorCompositionError::Ambiguous(pairs)))
                if pairs == [PortPair { left: 0, right: 1 }, PortPair { left: 0, right: 2 }]
        ));
        let scoped = SymbolicTensor::from_declared_parts(
            Atom::one() + a.expression.pow(2),
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        let product = assert_many_matches_fold(&[&scoped, &a, &scalar]);
        assert_eq!(
            product
                .live_index_counts()
                .unwrap()
                .count(rep().slot(AbstractIndex::Normal(99721))),
            1
        );
    }

    #[test]
    fn collapsed_sums_keep_the_pairs_their_payload_contracts() {
        test_support::test_initialize();
        let slot = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(99725)));
        let retained = rep().slot(AbstractIndex::Normal(99725));
        let a = partial_tensor(
            SPENSO_TAG.tensor_symbol("collapsed_sum_a"),
            &[slot],
            &[slot],
        );
        let b = partial_tensor(
            SPENSO_TAG.tensor_symbol("collapsed_sum_b"),
            &[slot],
            &[slot],
        );
        let pair = a.try_mul(&b).unwrap();
        assert!(pair.is_scalar());
        // The outer pair is renamed apart from a third, free use of its name.
        let third_use = |value: &SymbolicTensor<PartialStructure>| {
            test_support::assert_port_kept_beside_renamed_pair(
                &value.try_mul(&a).unwrap(),
                retained,
            );
        };
        third_use(&pair);
        let x = SymbolicTensor::infer(Atom::var(symbol!("collapsed_sum_x"))).unwrap();
        let zero = SymbolicTensor::infer(Atom::Zero).unwrap();
        let two = SymbolicTensor::infer(Atom::num(2)).unwrap();
        // Normalization can collapse a sum to one product. Its payload then
        // contracts the summand's pair in the outer multiplicative scope.
        for collapsed in [
            pair.try_add(&pair).unwrap(),
            zero.try_add(&pair).unwrap(),
            pair.try_add(&x).unwrap().try_sub(&x).unwrap(),
        ] {
            assert!(!matches!(collapsed.expression.as_view(), AtomView::Add(_)));
            assert_eq!(collapsed.live_index_counts().unwrap().count(retained), 2);
            third_use(&collapsed);
            third_use(&SymbolicTensor::try_mul_many([&collapsed, &x]).unwrap());
            // A power repeats the contracted scalar, not its separate factors.
            assert_eq!(
                collapsed.try_pow(&two).unwrap().expression,
                SymbolicTensor::<PartialStructure>::scalar_power_expression(
                    collapsed.expression.clone(),
                    Some(true)
                )
                .pow(Atom::num(2))
            );
        }
        // A sum which remains additive still closes each summand.
        let closed = pair.try_add(&x).unwrap();
        assert!(matches!(closed.expression.as_view(), AtomView::Add(_)));
        assert_eq!(closed.live_index_counts().unwrap().count(retained), 0);
        assert_eq!(closed.try_mul(&a).unwrap().rank(), 1);
    }

    #[test]
    fn multiply_many_rejects_malformed_intake_and_uses_global_collision_keys() {
        test_support::test_initialize();
        let slot = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(99731)));
        assert!(
            SymbolicTensor::new(Atom::one(), PartialStructure::from_logical_slots([slot])).is_err()
        );
        let ports = [99739, 99733]
            .map(|index| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("many_overflow_left"),
            &ports,
            &ports,
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("many_overflow_right"),
            &ports,
            &ports,
        );
        for factors in [[&left, &right, &left], [&right, &left, &right]] {
            let Err(TensorInferenceError::Composition(TensorCompositionError::Ambiguous(pairs))) =
                SymbolicTensor::try_mul_many(factors)
            else {
                panic!("three public partners require an ambiguity witness");
            };
            assert_eq!(
                pairs,
                [
                    PortPair { left: 1, right: 3 },
                    PortPair { left: 1, right: 5 }
                ]
            );
            let source_ports = factors
                .iter()
                .flat_map(|factor| factor.structure.logical_slots())
                .collect::<Vec<_>>();
            assert_eq!(
                source_ports[pairs[0].left].aind,
                PartialIndex::Explicit(AbstractIndex::Normal(99733))
            );
        }
        let contracted = left.try_mul(&right).unwrap();
        assert!(contracted.is_scalar());
        // Live pairs are renamed apart from the probe's free ports. A zero
        // keeps no dead pair, so the probe's ports survive as nominal ports.
        let annihilated = contracted
            .try_mul(&SymbolicTensor::infer(Atom::Zero).unwrap())
            .unwrap();
        assert!(annihilated.is_zero());
        for probe in [&left, &right] {
            let product = SymbolicTensor::try_mul_many([&contracted, probe]).unwrap();
            for index in [99733, 99739] {
                test_support::assert_port_kept_beside_renamed_pair(
                    &product,
                    rep().slot(AbstractIndex::Normal(index)),
                );
            }
            let ranked = SymbolicTensor::try_mul_many([&annihilated, probe]).unwrap();
            assert!(ranked.is_zero());
            assert_eq!(
                ranked.structure.logical_slots(),
                probe.structure.canonical().external_structure()
            );
        }
    }

    #[test]
    fn multiply_many_squares_an_oriented_port() {
        test_support::test_initialize();
        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let index = AbstractIndex::Normal(99741);
        let port = base.slot(PartialIndex::Explicit(index));
        let v = partial_tensor(SPENSO_TAG.tensor_symbol("many_oriented"), &[port], &[port]);
        let square = assert_many_matches_fold(&[&v, &v]);
        assert_eq!(square.rank(), 2);
        assert_eq!(square.expression, v.expression.pow(2));
    }

    #[test]
    fn multiply_many_preserves_exact_dimension_keys_and_canonical_survivors() {
        test_support::test_initialize();
        let dimensions = [
            Dimension::Symbolic(symbol!("many_dimension_n").into()),
            Dimension::Concrete(4),
            Dimension::Symbolic(symbol!("many_dimension_m").into()),
            Dimension::Concrete(2),
        ];
        let scope = symbol!("many_dimension_scope");
        let factors = (0..48)
            .map(|position| {
                let dimension = dimensions[position % dimensions.len()];
                let index = AbstractIndex::Normal(99750 + position / dimensions.len());
                let index = if position % 3 == 0 {
                    index.scoped(scope)
                } else {
                    index
                };
                let port = Representation {
                    rep: rep().rep,
                    dim: dimension,
                }
                .slot(PartialIndex::Explicit(index));
                partial_tensor(
                    SPENSO_TAG.tensor_symbol(&format!("many_dimension_{position}")),
                    &[port],
                    &[port],
                )
            })
            .collect::<Vec<_>>();
        let result = assert_many_matches_fold(&factors.iter().collect::<Vec<_>>());
        assert_eq!(result.rank(), factors.len());
        let history = result.live_index_counts().unwrap();
        assert_eq!(history.entries().count(), factors.len());
        assert!(history.entries().all(|(_, count)| count == 1));
        let paired = assert_many_matches_fold(&[&result, &factors[22]]);
        assert_eq!(paired.rank(), factors.len() - 1);
        // The exact-dimension pair is renamed apart from a third use.
        let port = factors[22].structure.logical_slots()[0];
        let PartialIndex::Explicit(index) = port.aind else {
            panic!("the probe has a named port");
        };
        test_support::assert_port_kept_beside_renamed_pair(
            &paired.try_mul(&factors[22]).unwrap(),
            port.rep().slot(index),
        );
    }

    #[test]
    fn multiply_many_sorted_chain_matches_binary_structure_and_history() {
        test_support::test_initialize();
        let ports = (0..49)
            .map(|position| {
                rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(
                    99820 + position,
                )))
            })
            .collect::<Vec<_>>();
        let factors = ports
            .windows(2)
            .enumerate()
            .map(|(position, ports)| {
                let ports = [ports[1], ports[0]];
                SymbolicTensor::from_declared_parts(
                    FunctionBuilder::new(
                        SPENSO_TAG.tensor_symbol(&format!("prepared_chain_{position}")),
                    )
                    .add_args(ports.map(port_atom))
                    .finish(),
                    PartialStructure::from_logical_slots(ports),
                )
                .unwrap()
            })
            .collect::<Vec<_>>();
        let expected = factors
            .iter()
            .try_fold(
                SymbolicTensor::infer(Atom::one()).unwrap(),
                |product, factor| product.try_mul(factor),
            )
            .unwrap();
        let actual = SymbolicTensor::try_mul_many(&factors).unwrap();
        assert!(actual.same_value(&expected));
        assert_eq!(actual.structure.logical_slots(), [ports[0], ports[48]]);
        assert_eq!(
            actual
                .live_index_counts()
                .unwrap()
                .oriented_entries()
                .collect::<Vec<_>>(),
            expected
                .live_index_counts()
                .unwrap()
                .oriented_entries()
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn multiply_many_reports_duplicate_witnesses_in_global_source_port_order() {
        test_support::test_initialize();
        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let index = AbstractIndex::Normal(99871);
        let matched = base.slot(PartialIndex::Explicit(index));
        let dual = base.dual().slot(PartialIndex::Explicit(index));
        let left = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([
                rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(9))),
                matched,
                rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(1))),
            ]),
        )
        .unwrap();
        let right = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([
                dual,
                rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(7))),
                dual,
            ]),
        )
        .unwrap();
        let Err(TensorInferenceError::Composition(TensorCompositionError::Ambiguous(pairs))) =
            SymbolicTensor::try_mul_many([&left, &right])
        else {
            panic!("all duplicate partners must appear in the ambiguity witness");
        };
        assert_eq!(
            pairs,
            [
                PortPair { left: 1, right: 3 },
                PortPair { left: 1, right: 5 }
            ]
        );
        let repeated = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([matched, matched]),
        )
        .unwrap();
        let partner = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([dual]),
        )
        .unwrap();
        let Err(TensorInferenceError::Composition(TensorCompositionError::Ambiguous(pairs))) =
            SymbolicTensor::try_mul_many([&repeated, &partner])
        else {
            panic!("both earlier duplicate ports must remain visible");
        };
        assert_eq!(
            pairs,
            [
                PortPair { left: 2, right: 0 },
                PortPair { left: 2, right: 1 }
            ]
        );
    }

    #[test]
    fn multiply_many_preparation_never_contracts_ports_within_a_factor() {
        test_support::test_initialize();
        let slot = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(99873)));
        let nominal_pair = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([slot, slot]),
        )
        .unwrap();
        let scalar = SymbolicTensor::infer(Atom::num(3)).unwrap();
        let result = assert_many_matches_fold(&[&scalar, &nominal_pair, &scalar]);
        assert_eq!(result.expression, Atom::Zero);
        assert_eq!(result.structure.logical_slots(), [slot, slot]);
        assert_eq!(
            result
                .live_index_counts()
                .unwrap()
                .count(rep().slot(AbstractIndex::Normal(99873))),
            2
        );
        let probe = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([slot]),
        )
        .unwrap();
        assert!(matches!(
            result.try_mul(&probe),
            Err(TensorInferenceError::Composition(
                TensorCompositionError::Ambiguous(_)
            ))
        ));
    }

    #[test]
    fn multiply_many_distinguishes_symbolic_dimensions_and_orientations() {
        test_support::test_initialize();
        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let n = Dimension::Symbolic(symbol!("prepared_dimension_n").into());
        let m = Dimension::Symbolic(symbol!("prepared_dimension_m").into());
        let specifications = [
            (base.rep, Dimension::Concrete(3)),
            (base.dual().rep, Dimension::Concrete(5)),
            (base.rep, n),
            (base.dual().rep, m),
            (base.rep, Dimension::Concrete(3)),
            (base.rep, m),
        ];
        let factors = specifications
            .into_iter()
            .enumerate()
            .map(|(position, (representation, dimension))| {
                let index = AbstractIndex::Normal(99880 + position)
                    .scoped(symbol!("prepared_dimension_scope"));
                let slot = Representation {
                    rep: representation,
                    dim: dimension,
                }
                .slot(PartialIndex::Explicit(index));
                SymbolicTensor::from_declared_parts(
                    Atom::Zero,
                    PartialStructure::from_logical_slots([slot]),
                )
                .unwrap()
            })
            .collect::<Vec<_>>();
        let expected = assert_many_matches_fold(&factors.iter().collect::<Vec<_>>());
        let actual = SymbolicTensor::try_mul_many(&factors).unwrap();
        assert!(actual.same_value(&expected));
        assert_eq!(actual.rank(), specifications.len());
    }

    #[test]
    fn multiply_many_preserves_repeated_ports_among_twenty_one_exact_dimension_keys() {
        test_support::test_initialize();
        // Distinct symbolic dimensions are separate exact keys. Repeated ports
        // in one factor retain their nominal rank.
        let symbolic = (0..17)
            .map(|position| {
                Dimension::Symbolic(symbol!(format!("prepared_legacy_dimension_{position}")).into())
            })
            .collect::<Vec<_>>();
        let dimensions = [
            Dimension::Concrete(2),
            symbolic[0],
            symbolic[1],
            Dimension::Concrete(2),
            Dimension::Concrete(1),
            symbolic[2],
            symbolic[3],
            Dimension::Concrete(1),
        ]
        .into_iter()
        .chain(symbolic[4..].iter().copied());
        let ports = dimensions
            .map(|dimension| {
                Representation {
                    rep: rep().rep,
                    dim: dimension,
                }
                .slot(PartialIndex::Explicit(AbstractIndex::Normal(0)))
            })
            .collect::<Vec<_>>();
        assert_eq!(ports.len(), 21);
        let zero = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots(ports),
        )
        .unwrap();
        let scalar = SymbolicTensor::infer(Atom::num(2)).unwrap();
        let result = assert_many_matches_fold(&[&zero, &scalar, &scalar]);
        assert_eq!(result.expression, Atom::Zero);
        assert_eq!(result.rank(), 21);
        assert_eq!(result.live_index_counts().unwrap().entries().count(), 19);
    }

    #[test]
    fn multiply_many_sorts_symbolic_and_concrete_dimension_survivors_once() {
        test_support::test_initialize();
        let symbolic = (0..21).map(|position| {
            Dimension::Symbolic(symbol!(format!("prepared_transition_dimension_{position}")).into())
        });
        let dimensions = symbolic.chain([Dimension::Concrete(2), Dimension::Concrete(1)]);
        let factors = dimensions
            .map(|dimension| {
                let slot = Representation {
                    rep: rep().rep,
                    dim: dimension,
                }
                .slot(PartialIndex::Explicit(AbstractIndex::Normal(0)));
                SymbolicTensor::from_declared_parts(
                    Atom::Zero,
                    PartialStructure::from_logical_slots([slot]),
                )
                .unwrap()
            })
            .collect::<Vec<_>>();
        let expected = assert_many_matches_fold(&factors.iter().collect::<Vec<_>>());
        let actual = SymbolicTensor::try_mul_many(&factors).unwrap();
        assert!(actual.same_value(&expected));
        assert_eq!(actual.rank(), 23);
    }

    #[test]
    fn multiply_many_retires_dot_and_scalar_zero_history_in_one_named_run() {
        test_support::test_initialize();
        let [i, j, k, l] = [99921, 99923, 99925, 99927].map(AbstractIndex::Normal);
        let slot = |index| rep().slot(PartialIndex::Explicit(index));
        let a = vector("storage_restart_a", slot(i));
        let b = vector("storage_restart_b", slot(i));
        let zero = SymbolicTensor::infer(Atom::Zero).unwrap();
        let dot = a.try_mul(&b).unwrap();
        assert!(matches!(dot.expression.as_view(), AtomView::Fun(function)
            if function.get_symbol() == SPENSO_TAG.dot));
        assert!(!PortRewriteState::exact_arithmetic(
            dot.expression.as_view()
        ));
        let t = partial_tensor(
            SPENSO_TAG.tensor_symbol("storage_restart_t"),
            &[slot(j), slot(k)],
            &[slot(j), slot(k)],
        );
        let u = partial_tensor(
            SPENSO_TAG.tensor_symbol("storage_restart_u"),
            &[slot(j)],
            &[slot(j)],
        );
        let v = partial_tensor(
            SPENSO_TAG.tensor_symbol("storage_restart_v"),
            &[slot(l)],
            &[slot(l)],
        );
        let factors = [&a, &b, &zero, &t, &u, &v];
        let expected = assert_many_matches_fold(&factors);
        let actual = SymbolicTensor::try_mul_many(factors).unwrap();
        assert!(actual.same_value(&expected));
        assert_eq!(actual.expression, Atom::Zero);
        assert_eq!(actual.structure.logical_slots(), [slot(k), slot(l)]);
        // The zero keeps only its nominal ports: the dot and the hidden pair
        // died with the payload and no longer reserve their indices.
        let history = actual.live_index_counts().unwrap();
        assert_eq!(history.entries().count(), 2);
        for (index, count) in [(i, 0), (j, 0), (k, 1), (l, 1)] {
            assert_eq!(history.count(rep().slot(index)), count);
        }
        for (index, probe) in [(i, &a), (j, &u)] {
            for result in [
                actual.try_mul(probe),
                SymbolicTensor::try_mul_many([&actual, probe]),
            ] {
                let ranked = result.unwrap();
                assert!(ranked.is_zero());
                assert_eq!(
                    ranked.structure.logical_slots(),
                    PartialStructure::from_logical_slots([slot(k), slot(l), slot(index)])
                        .canonical()
                        .external_structure()
                );
            }
        }
    }

    #[test]
    fn multiply_many_flushes_before_compact_dot_exposed_by_scalar_cancellation() {
        test_support::test_initialize();
        let x = Atom::var(symbol!("many_dot_coefficient"));
        let scalar = SymbolicTensor::infer(x.clone()).unwrap();
        let inverse = SymbolicTensor::infer(x.pow(-1)).unwrap();
        let port = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(99771)));
        let a = vector("many_dot_a", port);
        let b = vector("many_dot_b", port);
        let product = assert_many_matches_fold(&[&scalar, &a, &inverse, &b]);
        assert!(matches!(product.expression.as_view(), AtomView::Fun(fun)
            if fun.get_symbol() == SPENSO_TAG.dot));
        // The compact dot writes no index, so its contraction does not
        // reserve the name of a later port.
        let reused = product.try_mul(&a).unwrap();
        assert_eq!(reused.structure, a.structure);
    }

    #[test]
    fn multiply_many_dispatches_positional_contracts_open_wrappers_and_chains() {
        test_support::test_initialize();
        let scalar = SymbolicTensor::infer(Atom::num(2)).unwrap();
        let a = tensor("many_positional_matrix", &[rep(), rep()]);
        let b = tensor("many_positional_matrix_b", &[rep(), rep()]);
        let c = tensor("many_positional_matrix_c", &[rep(), rep()]);
        let chain = assert_many_matches_fold(&[&scalar, &a, &b, &c]);
        assert_eq!(chain.rank(), 2);
        let v = vector("many_positional_vector", rep().slot(PartialIndex::open(0)));
        let w = vector(
            "many_positional_vector_w",
            rep().slot(PartialIndex::open(0)),
        );
        // Independent positional contractions allocate fresh hidden names in
        // the same existing contractor. Payload and public ports remain exact.
        let expected = [&v, &w, &scalar]
            .into_iter()
            .try_fold(
                SymbolicTensor::infer(Atom::one()).unwrap(),
                |left, right| left.try_mul(right),
            )
            .unwrap();
        let actual = SymbolicTensor::try_mul_many([&v, &w, &scalar]).unwrap();
        assert!(actual.is_scalar());
        assert_eq!(actual.expression, expected.expression);
        assert_eq!(
            actual.structure.logical_slots(),
            expected.structure.logical_slots()
        );

        // Include fixed source identities, including a name bearing the dummy
        // tag, which the contraction never renames.
        let written =
            AbstractIndex::try_from(AbstractIndex::new_dummy().to_atom().as_view()).unwrap();
        let ports = [AbstractIndex::Normal(99781), written]
            .map(|index| rep().slot(PartialIndex::Explicit(index)));
        let spectator = partial_tensor(
            SPENSO_TAG.tensor_symbol("many_positional_named_spectator"),
            &ports,
            &ports,
        );
        let mut source_history = ExplicitIndexCounts::default();
        for factor in [&v, &w, &scalar, &spectator] {
            source_history.append(&factor.live_index_counts().unwrap());
        }
        let source_indices = source_history
            .entries()
            .map(|(slot, _)| slot.aind())
            .collect::<HashSet<_>>();
        let expected = expected.try_mul(&spectator).unwrap();
        let actual = SymbolicTensor::try_mul_many([&actual, &spectator]).unwrap();
        assert_eq!(actual.expression, expected.expression);
        assert_eq!(
            actual.structure.logical_slots(),
            expected.structure.logical_slots()
        );
        // A compact contraction writes no internal name, so both spellings
        // keep exactly the source identities as their live uses.
        for value in [&expected, &actual] {
            assert_eq!(
                test_support::live_counts(value)
                    .into_iter()
                    .filter(|(slot, _, _, _)| source_indices.contains(&slot.aind()))
                    .collect::<Vec<_>>(),
                source_history.oriented_entries().collect::<Vec<_>>()
            );
        }
        assert_eq!(
            test_support::live_counts(&actual),
            test_support::live_counts(&expected)
        );
        let scope = symbol!("many_open_scope");
        let marker = AbstractIndex::Open {
            owner: 997,
            axis: 0,
        }
        .scoped(scope);
        let encoded = CookSettings::reversible()
            .cook_function(marker.to_atom().as_fun_view().unwrap())
            .unwrap();
        let encoded = AbstractIndex::try_from(encoded.as_view()).unwrap();
        for marker in [marker, encoded, encoded.scoped(scope)] {
            let interface = PartialStructure::from_logical_slots([
                rep().slot(PartialIndex::Explicit(marker)),
                rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(3))),
            ]);
            let zero = SymbolicTensor::from_declared_parts(Atom::Zero, interface.clone()).unwrap();
            let result = assert_many_matches_fold(&[&scalar, &zero, &scalar]);
            assert_eq!(result.structure.logical_slots(), interface.logical_slots());
        }
    }

    #[test]
    fn multiply_many_assembles_rounded_coefficients_with_symbolica_arithmetic() {
        test_support::test_initialize();
        let rounded = ["1.001", "0.4999", "1.003", "0.1", "0.7"].map(|value| {
            SymbolicTensor::infer(Atom::num(Float::parse(value, Some(11)).unwrap())).unwrap()
        });
        let result = SymbolicTensor::try_mul_many(&rounded).unwrap();
        assert!(result.is_scalar());
        assert_eq!(
            result.expression,
            Atom::product(rounded.iter().map(|value| &value.expression))
        );
        assert!(result.live_index_counts().unwrap().is_empty());
        let callback = symbol!("many_custom_callback", norm = |_, _| {});
        let value =
            SymbolicTensor::infer(FunctionBuilder::new(callback).add_arg(3).finish()).unwrap();
        let scalar = SymbolicTensor::infer(Atom::num(7)).unwrap();
        let result = SymbolicTensor::try_mul_many([&scalar, &value, &rounded[0]]).unwrap();
        assert!(result.is_scalar());
        assert!(result.live_index_counts().unwrap().is_empty());
    }

    /// `order` applied to the arguments of `leaf`.
    fn reordered(leaf: FunView<'_>, order: &[usize]) -> Atom {
        let arguments = leaf.iter().collect::<Vec<_>>();
        order
            .iter()
            .fold(
                FunctionBuilder::new(leaf.get_symbol()),
                |builder, &argument| builder.add_arg(arguments[argument]),
            )
            .finish()
    }

    /// Rebuild the expression below `value` with the order planned for each leaf.
    fn apply_plan(plan: &PresentationPortPlan, root: AtomView<'_>, value: AtomView<'_>) -> Atom {
        let apply = |child| apply_plan(plan, root, child);
        match value {
            AtomView::Add(sum) => sum.iter().fold(Atom::Zero, |sum, term| sum + apply(term)),
            AtomView::Mul(product) => product
                .iter()
                .fold(Atom::one(), |product, factor| product * apply(factor)),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                apply(base).pow(exponent)
            }
            AtomView::Fun(function) if is_composite_head(function.get_symbol(), &SPENSO_TAG) => {
                function
                    .iter()
                    .fold(
                        FunctionBuilder::new(function.get_symbol()),
                        |builder, child| builder.add_arg(apply(child)),
                    )
                    .finish()
            }
            AtomView::Fun(function) => match plan.argument_order(root, value) {
                Some(order) => reordered(function, order),
                None => value.to_owned(),
            },
            _ => value.to_owned(),
        }
    }

    /// Check the orders planned for the leaves at these child paths, and that the
    /// whole plan agrees with the rebuilt presentation.
    #[track_caller]
    fn assert_plan(
        value: &SymbolicTensor<PartialStructure>,
        expected: &[(&[usize], Option<&[usize]>)],
    ) {
        // A printer may render a clone of the planned expression.
        let expression = value.expression().clone();
        let root = expression.as_view();
        let plan = value.presentation_port_plan();
        for (path, order) in expected {
            let mut leaf = root;
            for &child in *path {
                leaf = match leaf {
                    AtomView::Add(sum) => sum.iter().nth(child),
                    AtomView::Mul(product) => product.iter().nth(child),
                    AtomView::Fun(function) => function.iter().nth(child),
                    _ => None,
                }
                .expect("a child at this path");
            }
            assert_eq!(plan.argument_order(root, leaf), *order, "{path:?}");
        }
        assert_eq!(apply_plan(&plan, root, root), value.presentation_atom());
    }

    /// The path and representation of each open port, in display order.
    fn displayed_ports(value: &SymbolicTensor<PartialStructure>) -> Vec<(String, &'static str)> {
        let root = value.expression().as_view();
        let plan = value.presentation_port_plan();
        let html = Render::new(RenderOptions::mathml())
            .with_print(|leaf, print| {
                let context = StructuredPrintContext {
                    argument_order: plan.argument_order(root, leaf),
                    ..StructuredPrintContext::default()
                };
                structured::structured_print(leaf, print.options(), &context)
            })
            .mathml_page(&root, &MathMlPageOptions::new())
            .unwrap()
            .html();
        html.split("data-symbolica-path=\"")
            .skip(1)
            .filter_map(|node| {
                // The description of a port follows the path of its argument.
                let (path, markup) = node.split_once('"')?;
                let representation = ["euc", "mink"]
                    .into_iter()
                    .find(|name| markup.contains(&format!("spenso::{name}(")))?;
                Some((path.to_owned(), representation))
            })
            .collect()
    }

    fn open(representation: Representation<LibraryRep>, id: usize) -> PartialSlot {
        representation.slot(PartialIndex::open(id))
    }

    fn ported(head: &str, ports: &[PartialSlot]) -> Atom {
        ports
            .iter()
            .fold(
                FunctionBuilder::new(SPENSO_TAG.tensor_symbol(head)),
                |builder, &port| builder.add_arg(port_atom(port)),
            )
            .finish()
    }

    fn bracket<const N: usize>(factors: [Atom; N]) -> Atom {
        FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_args(factors)
            .finish()
    }

    fn produced(atom: Atom, slots: &[PartialSlot]) -> SymbolicTensor<PartialStructure> {
        SymbolicTensor::from_produced_parts(
            atom,
            PartialStructure::from_logical_slots(slots.iter().copied()),
        )
        .unwrap()
    }

    #[test]
    fn port_plan_follows_logical_ports_of_mixed_representations() {
        let euclidean = rep();
        let minkowski = Minkowski {}.new_rep(4).to_lib();
        let explicit = |rep: Representation<LibraryRep>, index| {
            rep.slot(PartialIndex::Explicit(AbstractIndex::Normal(index)))
        };
        let [a, b] = [41, 42].map(|index| explicit(euclidean, index));
        let [mu, nu] = [43, 44].map(|index| explicit(minkowski, index));
        let head = SPENSO_TAG.tensor_symbol("port_plan::mixed");
        let label = Atom::var(symbol!("port_plan::label"));
        // The contracted pair and the label are not ports: only free slots move.
        let dummy = port_atom(explicit(euclidean, 45));
        let leaf = function!(
            head,
            &label,
            port_atom(nu),
            port_atom(a),
            &dummy,
            port_atom(mu),
            &dummy,
            port_atom(b)
        );
        let value = SymbolicTensor::new(
            leaf.clone(),
            PartialStructure::from_logical_slots([b, mu, a, nu]),
        )
        .unwrap();
        // Displayed: label, b, mu, dummy, a, dummy, nu.
        assert_plan(&value, &[(&[], Some(&[0, 6, 4, 3, 2, 5, 1]))]);
        // A leaf outside the planned expression keeps its order.
        let plan = value.presentation_port_plan();
        assert_eq!(
            plan.argument_order(value.expression().as_view(), leaf.as_view()),
            None
        );
        // Canonical named interfaces are shown as they are written.
        let canonical = SymbolicTensor::infer(leaf).unwrap();
        assert_eq!(
            canonical.presentation_port_plan(),
            PresentationPortPlan::default()
        );
    }

    #[test]
    fn port_plan_claims_ports_across_factors() {
        let euclidean = rep();
        let minkowski = Minkowski {}.new_rep(4).to_lib();
        let logical = [open(euclidean, 0), open(minkowski, 1), open(euclidean, 2)];
        let first = ported("port_plan::A", &[open(euclidean, 0)]);
        let stored = ported("port_plan::B", &[open(minkowski, 0), open(euclidean, 1)]);
        let swapped = ported("port_plan::B", &[open(euclidean, 0), open(minkowski, 1)]);
        for (second, order, ports) in [
            // On its own, this factor would claim the first port and move.
            (&stored, None, [("1/0", "mink"), ("1/1", "euc")]),
            (
                &swapped,
                Some(&[1, 0][..]),
                [("1/1", "mink"), ("1/0", "euc")],
            ),
        ] {
            for product in [&first * second, bracket([first.clone(), second.clone()])] {
                let value = produced(product, &logical);
                assert_plan(&value, &[(&[0], None), (&[1], order)]);
                let displayed = displayed_ports(&value);
                let displayed = displayed
                    .iter()
                    .map(|(path, representation)| (path.as_str(), *representation))
                    .collect::<Vec<_>>();
                assert_eq!(displayed[0], ("0/0", "euc"));
                assert_eq!(displayed[1..], ports);
            }
        }
    }

    #[test]
    fn port_plan_distinguishes_equal_leaves_inside_and_outside_sums() {
        let euclidean = rep();
        let minkowski = Minkowski {}.new_rep(4).to_lib();
        let leaf = ported(
            "port_plan::repeated",
            &[open(euclidean, 0), open(minkowski, 1)],
        );
        let other = ported(
            "port_plan::other",
            &[open(euclidean, 0), open(minkowski, 1)],
        );
        let sum = &leaf + &other;
        let logical = [0, 2].map(|id| [open(minkowski, id), open(euclidean, id + 1)]);
        let logical = logical.as_flattened();
        // Each term of a sum records its own port map.
        let after = produced(bracket([leaf.clone(), sum.clone()]), logical);
        assert_plan(
            &after,
            &[(&[0], Some(&[1, 0])), (&[1, 0], None), (&[1, 1], None)],
        );
        let before = produced(bracket([sum.clone(), leaf.clone()]), logical);
        assert_plan(
            &before,
            &[(&[0, 0], None), (&[0, 1], None), (&[1], Some(&[1, 0]))],
        );
        // Both equal factors move, each with the ports left by the other.
        let twice = produced(bracket([leaf.clone(), leaf.clone()]), logical);
        assert_plan(&twice, &[(&[0], Some(&[1, 0])), (&[1], Some(&[1, 0]))]);
        let paths = displayed_ports(&after)
            .into_iter()
            .map(|(path, _)| path)
            .collect::<Vec<_>>();
        assert_eq!(paths, ["0/1", "0/0", "1/0/0", "1/0/1", "1/1/0", "1/1/1"]);
    }

    #[test]
    fn port_plan_preserves_the_port_map_of_each_additive_term() {
        let representation = rep();
        let [a, b] = [51, 52]
            .map(|index| representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let [direct, transposed] =
            [[a, b], [b, a]].map(|ports| ported("port_plan::transposed", &ports));
        assert_plan(&produced(direct.clone(), &[b, a]), &[(&[], Some(&[1, 0]))]);
        assert_plan(&produced(transposed.clone(), &[b, a]), &[(&[], None)]);
        let sum = direct + transposed;
        assert_plan(
            &produced(sum.clone(), &[b, a]),
            &[(&[0], None), (&[1], None)],
        );
        // A sum nested inside a product keeps the same maps.
        let coefficient = Atom::var(symbol!("port_plan::y"));
        let product = produced(&coefficient * &sum, &[b, a]);
        let nested = product
            .expression()
            .as_view()
            .children()
            .position(|factor| matches!(factor, AtomView::Add(_)))
            .unwrap();
        assert_plan(&product, &[(&[nested, 0], None), (&[nested, 1], None)]);
    }

    #[test]
    fn port_plan_renders_logical_scripts_with_original_paths() {
        let representation = rep();
        let [a, b] = [61, 62]
            .map(|index| representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let head = SPENSO_TAG.tensor_symbol("port_plan::rendered");
        let value = partial_tensor(head, &[a, b], &[b, a]);
        let plan = value.presentation_port_plan();
        let root = value.expression().as_view();
        let html = Render::new(RenderOptions::mathml())
            .strict(true)
            .with_print(|leaf, print| {
                let context = StructuredPrintContext {
                    argument_order: plan.argument_order(root, leaf),
                    ..StructuredPrintContext::default()
                };
                structured::structured_print(leaf, print.options(), &context)
            })
            .mathml(&root, &MathMlLimits::new())
            .unwrap();
        let position = |text: &str| {
            html.find(text)
                .unwrap_or_else(|| panic!("missing {text}: {html}"))
        };
        // The palette names index 62 `n₇` and index 61 `m₇`.
        assert!(position("<mi>n</mi>") < position("<mi>m</mi>"), "{html}");
    }

    fn vector(name: &str, port: PartialSlot) -> SymbolicTensor<PartialStructure> {
        partial_tensor(SPENSO_TAG.rank_one_tensor_symbol(name), &[port], &[port])
    }

    fn factor_slots(atom: &Atom, symbol: Symbol) -> Vec<Slot<LibraryRep, AbstractIndex>> {
        let factors = match atom.as_view() {
            AtomView::Fun(product) if product.get_symbol() == SPENSO_TAG.bracket => {
                product.iter().collect::<Vec<_>>()
            }
            AtomView::Mul(product) => product.iter().collect(),
            _ => panic!("expected a tensor product"),
        };
        factors
            .into_iter()
            .find_map(|factor| {
                let AtomView::Fun(fun) = factor else {
                    return None;
                };
                (fun.get_symbol() == symbol).then(|| {
                    fun.iter()
                        .filter_map(|argument| {
                            Slot::<LibraryRep, AbstractIndex>::try_from(argument).ok()
                        })
                        .collect()
                })
            })
            .unwrap()
    }

    #[test]
    fn bracket_products_flatten_both_sides_without_crossing_other_heads() {
        let a = tensor("flat_a", &[rep()]);
        let b = tensor("flat_b", &[rep()]);
        let c = tensor("flat_c", &[rep()]);
        let d = tensor("flat_d", &[rep()]);
        let left = a.outer(&b).unwrap();
        let right = c.outer(&d).unwrap();
        let result = left.outer(&right).unwrap();
        let expected = &a.expression * &b.expression * &c.expression * &d.expression;
        assert_eq!(result.expression, expected);
        assert_eq!(result.rank(), 4);
        assert_eq!(
            left.outer(&c).unwrap().outer(&d).unwrap().expression,
            expected
        );

        // Even imported, deeply nested brackets flatten, but a sum or a binder
        // remains a single factor (no distribution or placeholder capture).
        let sum = &a.expression + &b.expression;
        let chain = SPENSO_TAG.chain(
            port_atom(a.structure.logical_slots()[0]),
            port_atom(b.structure.logical_slots()[0]),
            [&a.expression, &b.expression],
        );
        let trace = shadowing::trace(rep().to_symbolic([]), [&c.expression, &d.expression]);
        let nested = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(
                FunctionBuilder::new(SPENSO_TAG.bracket)
                    .add_arg(&sum)
                    .add_arg(&chain)
                    .finish(),
            )
            .add_arg(&trace)
            .finish();
        let flattened = SymbolicTensor::bracket_product(nested.as_view(), d.expression.as_view());
        let expected = sum * chain * trace * &d.expression;
        assert_eq!(flattened, expected);
        assert_eq!(
            SymbolicTensor::normalize_products(flattened.as_view()).into_owned(),
            flattened
        );
    }

    #[test]
    fn bracket_removal_preserves_equal_sum_grouping_and_scalar_spectators() {
        let x = Atom::var(symbolica::symbol!("sum_grouping::x"));
        let y = Atom::var(symbolica::symbol!("sum_grouping::y"));
        let s = Atom::var(symbolica::symbol!("sum_grouping::s"));
        let t = Atom::var(symbolica::symbol!("sum_grouping::t"));
        let sum = &x + &y;
        let bracket = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(&sum)
            .finish();
        let spectator = (s + t).pow(8);
        let input = &spectator * (&sum + bracket);
        let expected = Atom::num(2) * &spectator * sum;
        let output = SymbolicTensor::new(input, PartialStructure::from_logical_slots([])).unwrap();
        assert_eq!(output.expression, expected);
        let retained = SymbolicTensor::from_declared_parts(
            output.expression.clone(),
            output.structure.clone(),
        )
        .unwrap();
        assert_eq!(retained, output);
        assert_eq!(
            SymbolicTensor::new(output.expression.clone(), output.structure)
                .unwrap()
                .expression,
            expected
        );
    }

    #[test]
    fn product_normalization_preserves_opaque_metadata_and_callbacks() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };

        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let head = symbolica::symbol!(
            "product_normalization_metadata",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let x = Atom::var(symbolica::symbol!("product_normalization::x"));
        let y = Atom::var(symbolica::symbol!("product_normalization::y"));
        let metadata = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(&x)
            .add_arg(&y)
            .finish();
        let container = FunctionBuilder::new(head).add_arg(metadata).finish();
        let input = (&x + &y).pow(5) * &container + x * y * container;
        calls.store(0, Ordering::Relaxed);

        let normalized = SymbolicTensor::normalize_products(input.as_view());
        assert!(matches!(normalized, AtomOrView::View(_)));
        assert_eq!(normalized.as_view(), input.as_view());
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn product_normalization_flattens_brackets_under_powers_without_merging_open_ports() {
        let vector = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("normalization_open_vector"))
            .add_arg(rep().to_symbolic([]))
            .finish();
        let single = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(&vector)
            .finish();
        let nested = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(single)
            .add_arg(&vector)
            .finish();
        let flat = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(&vector)
            .add_arg(&vector)
            .finish();
        let scalar = Atom::var(symbolica::symbol!("product_normalization::spectator"));
        let input = &scalar * (nested + &scalar).pow(3);
        let expected = &scalar * (flat + &scalar).pow(3);
        let normalized = SymbolicTensor::normalize_products(input.as_view()).into_owned();
        assert_eq!(normalized, expected);
        assert_eq!(
            SymbolicTensor::normalize_products(normalized.as_view()).into_owned(),
            expected
        );
    }

    #[test]
    fn product_normalization_keeps_contracted_power_scope() {
        crate::test_support::test_initialize();
        let slot = rep().slot::<AbstractIndex, _>(73123).to_atom();
        let left = FunctionBuilder::new(spenso::vector_symbol!("inverse_scope_left"))
            .add_arg(&slot)
            .finish();
        let right = FunctionBuilder::new(spenso::vector_symbol!("inverse_scope_right"))
            .add_arg(&slot)
            .finish();
        let product = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(left)
            .add_arg(right)
            .finish();
        for exponent in [-1, -2, -3, 2, 3, 7] {
            let expression = product.pow(exponent);
            let value = SymbolicTensor::from_produced_parts(
                expression.clone(),
                PartialStructure::from_logical_slots([]),
            )
            .unwrap();
            assert_eq!(value.expression, expression);
            assert!(matches!(
                SymbolicTensor::normalize_products(value.expression.as_view()),
                AtomOrView::View(_)
            ));
        }
        // Ordinary scalar brackets retain their existing normalization.
        let x = Atom::var(symbolica::symbol!("inverse_scope_x"));
        let y = Atom::var(symbolica::symbol!("inverse_scope_y"));
        let expression = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_arg(&x)
            .add_arg(&y)
            .finish()
            .pow(-1);
        assert_eq!(
            SymbolicTensor::normalize_products(expression.as_view()).into_owned(),
            (&x * &y).pow(-1)
        );
    }

    #[test]
    fn shared_products_rename_hidden_pairs_and_reject_explicit_outer_contractions() {
        let port = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(439)));
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("shared_product_left"),
            &[port],
            &[port],
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("shared_product_right"),
            &[port],
            &[port],
        );
        assert!(matches!(
            left.outer(&right),
            Err(TensorCompositionError::ExplicitOuterContraction(_))
        ));
        let scalar = SymbolicTensor::new(
            &left.expression * &right.expression,
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        let extra = partial_tensor(
            SPENSO_TAG.tensor_symbol("shared_product_extra"),
            &[port],
            &[port],
        );
        // The hidden pair of the scalar is renamed apart from the free port.
        let reused = rep().slot(AbstractIndex::Normal(439));
        for result in [
            &scalar * &extra,
            scalar.outer(&extra).map_err(TensorInferenceError::from),
        ] {
            test_support::assert_port_kept_beside_renamed_pair(&result.unwrap(), reused);
        }
        // A zero retires the pair, so the free port meets no hidden use.
        let annihilated = scalar
            .try_mul(&SymbolicTensor::infer(Atom::Zero).unwrap())
            .unwrap();
        for result in [
            &annihilated * &extra,
            annihilated
                .outer(&extra)
                .map_err(TensorInferenceError::from),
        ] {
            let ranked = result.unwrap();
            assert!(ranked.is_zero());
            assert_eq!(
                ranked.structure.logical_slots(),
                extra.structure.logical_slots()
            );
        }
    }

    #[test]
    fn bulk_relabeling_treats_admitted_index_payloads_as_opaque() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        let label = symbolica::symbol!(
            "bulk_relabel_index_payload",
            tag = &SPENSO_TAG.index,
            norm = move |_, _| {
                seen.fetch_add(1, Ordering::Relaxed);
            }
        );
        let port = rep().slot(PartialIndex::Explicit(AbstractIndex::Named(
            label.into(),
            7,
            1,
        )));
        let target = rep().slot(PartialIndex::Explicit(AbstractIndex::Named(
            label.into(),
            7,
            2,
        )));
        let head = SPENSO_TAG.tensor_symbol("bulk_relabel_opaque_index_tensor");
        let term = |n, slot| {
            FunctionBuilder::new(head)
                .add_arg(n)
                .add_arg(port_atom(slot))
                .finish()
        };
        let value = SymbolicTensor::infer(Atom::sum((0..3).map(|n| term(n, port)))).unwrap();
        let expected = Atom::sum((0..3).map(|n| term(n, target)));
        let replacements = HashMap::from([(0, port_atom(target))]);
        calls.store(0, Ordering::Relaxed);
        assert!(PortRewriteState::exact_arithmetic(
            value.expression.as_view()
        ));
        assert_eq!(
            rewrite_interface_parts(&value, &replacements, None)
                .unwrap()
                .0,
            expected
        );
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn exact_bulk_relabeling_matches_ordered_folds_and_checks_every_branch() {
        let port = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(401)));
        let spectator = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(403)));
        let target = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(409)));
        let f = SPENSO_TAG.tensor_symbol("bulk_relabel_f");
        let h = SPENSO_TAG.tensor_symbol("bulk_relabel_h");
        let term = |n| {
            FunctionBuilder::new(f)
                .add_arg(n)
                .add_arg(port_atom(port))
                .finish()
                * FunctionBuilder::new(h)
                    .add_arg(n)
                    .add_arg(port_atom(spectator))
                    .finish()
        };
        let atom = Atom::sum((1..33).map(term));
        let slots = [port, spectator];
        let replacements = HashMap::from([(0, port_atom(target))]);
        assert!(PortRewriteState::exact_arithmetic(atom.as_view()));
        let mut old = PortRewriteState::new(2);
        let expected = rewrite_ports(atom.as_view(), &slots, &replacements, &mut old).into_owned();
        let value =
            SymbolicTensor::new(atom.clone(), PartialStructure::from_logical_slots(slots)).unwrap();
        assert_eq!(
            rewrite_interface_parts(&value, &replacements, None)
                .unwrap()
                .0,
            expected
        );
        assert_ne!(expected, atom);
        assert!(SymbolicTensor::new(atom + Atom::num(1), value.structure).is_err());

        let rounded = Atom::num(symbolica::domains::float::Float::parse("0.1", Some(11)).unwrap());
        for (atom, slots) in [
            (rounded.clone() * term(1), vec![port, spectator]),
            (
                FunctionBuilder::new(f)
                    .add_arg(rounded)
                    .add_arg(port_atom(port))
                    .finish(),
                vec![port],
            ),
        ] {
            assert!(!PortRewriteState::exact_arithmetic(atom.as_view()));
            let mut old = PortRewriteState::new(slots.len());
            let expected =
                rewrite_ports(atom.as_view(), &slots, &replacements, &mut old).into_owned();
            let value =
                SymbolicTensor::new(atom, PartialStructure::from_logical_slots(slots)).unwrap();
            assert_eq!(
                rewrite_interface_parts(&value, &replacements, None)
                    .unwrap()
                    .0,
                expected
            );
        }
    }

    #[test]
    fn relabeling_preserves_callback_interface_and_ranked_zero() {
        let zero = Arc::new(AtomicBool::new(false));
        let emit_zero = Arc::clone(&zero);
        let target = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(419)));
        let target_atom = port_atom(target);
        let head = tensor_symbol!(
            "relabel_result_rank",
            norm = move |function, output| {
                if let AtomView::Fun(function) = function
                    && function.iter().any(|arg| arg == target_atom.as_view())
                {
                    **output = if emit_zero.load(Ordering::Relaxed) {
                        Atom::Zero
                    } else {
                        Atom::num(7)
                            * FunctionBuilder::new(tensor_symbol!("relabel_compliant_result"))
                                .add_args(function.iter())
                                .finish()
                    };
                }
            }
        );
        let port = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(421)));
        let value = partial_tensor(head, &[port], &[port]);
        assert!(!PortRewriteState::exact_arithmetic(
            value.expression.as_view()
        ));
        let replacements = HashMap::from([(0, AbstractIndex::Normal(419))]);
        let rewritten = value.reindex_interface_ports(&replacements).unwrap();
        assert_eq!(
            SymbolicTensor::infer(rewritten.expression.clone())
                .unwrap()
                .structure,
            rewritten.structure
        );
        assert_eq!(rewritten.structure.logical_slots(), [target]);
        assert_eq!(
            rewritten
                .live_index_counts()
                .unwrap()
                .count(rep().slot(AbstractIndex::Normal(419))),
            1
        );
        let renamed = rewritten
            .reindex_interface_ports(&HashMap::from([(0, AbstractIndex::Normal(425))]))
            .unwrap();
        assert_eq!(
            SymbolicTensor::infer(renamed.expression.clone())
                .unwrap()
                .structure,
            renamed.structure
        );
        assert_eq!(
            renamed.structure.logical_slots(),
            [rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(425)))]
        );
        assert_eq!(
            renamed
                .live_index_counts()
                .unwrap()
                .count(rep().slot(AbstractIndex::Normal(425))),
            1
        );
        zero.store(true, Ordering::Relaxed);
        let rewritten = value.reindex_interface_ports(&replacements).unwrap();
        assert!(rewritten.expression.as_view().is_zero());
        assert_eq!(rewritten.structure.logical_slots(), [target]);

        let unchanged = tensor_symbol!("relabel_open_pair", norm = |_, _| {});
        let ports = [
            rep().slot(PartialIndex::open(0)),
            rep().slot(PartialIndex::open(1)),
        ];
        let pair = partial_tensor(unchanged, &ports, &ports);
        let paired = pair
            .reindex_interface_ports(&HashMap::from([
                (0, AbstractIndex::Normal(423)),
                (1, AbstractIndex::Normal(423)),
            ]))
            .unwrap();
        assert_eq!(paired.rank(), 2);
        let contracted = paired.indexed(&HashMap::new()).unwrap();
        assert!(contracted.is_scalar());
        assert_eq!(contracted.expression, paired.expression);
        assert_eq!(
            contracted
                .live_index_counts()
                .unwrap()
                .count(rep().slot(AbstractIndex::Normal(423))),
            2
        );
    }

    #[test]
    fn composition_validation_does_not_replay_materialization_callbacks() {
        let calls = Arc::new(Mutex::new(Vec::new()));
        let observed = Arc::clone(&calls);
        let head = tensor_symbol!(
            "composition_observation_callback",
            norm = move |value, _| {
                if let AtomView::Fun(function) = value {
                    observed
                        .lock()
                        .unwrap()
                        .push(function.iter().next().unwrap().to_owned());
                }
            }
        );
        let explicit = PartialIndex::Explicit(AbstractIndex::Normal(431));
        let right_port = rep().slot(explicit);
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("composition_observation_plain"),
            &[right_port],
            &[right_port],
        );
        for left_index in [explicit, PartialIndex::open(0)] {
            let left_port = rep().slot(left_index);
            let left = partial_tensor(head, &[left_port], &[left_port]);
            calls.lock().unwrap().clear();
            let result = if left_index == explicit {
                left.try_mul(&right)
            } else {
                left.contract_ports(&right, &[PortPair { left: 0, right: 0 }])
                    .map_err(TensorInferenceError::from)
            }
            .unwrap();
            assert!(result.is_scalar());
            let expected = if left_index == explicit {
                Vec::new()
            } else {
                vec![port_atom(right_port)]
            };
            assert_eq!(
                *calls.lock().unwrap(),
                expected,
                "only the actual AUTO port substitution rebuilds the tensor's callback"
            );
        }
    }

    #[test]
    fn scalar_composition_observes_compact_callback_leaves_without_materializing() {
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let head = tensor_symbol!(
            "scalar_composition_observation_callback",
            norm = move |value, output| {
                observed.fetch_add(1, Ordering::Relaxed);
                if let AtomView::Fun(function) = value
                    && function.iter().any(|argument| {
                        Slot::<LibraryRep, AbstractIndex>::try_from(argument).is_ok()
                    })
                {
                    **output = Atom::Zero;
                }
            }
        );
        let port = rep().slot(PartialIndex::open(0));
        let tensor = partial_tensor(head, &[port], &[port]);
        let scalar = SymbolicTensor::new(
            Atom::var(symbol!("composition_observation_x")) + Atom::num(1),
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        calls.store(0, Ordering::Relaxed);
        let result = (&scalar * &tensor).unwrap();
        assert_eq!(result.structure, tensor.structure);
        assert!(!result.expression.as_view().is_zero());
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn materialization_and_permutation_keep_occurrence_local_ports() {
        let value = tensor("shared_permutation", &[rep(), rep()]);
        let materialized = value.materialized().unwrap();
        let slots = materialized.structure.logical_slots();
        assert_ne!(slots[0].aind, slots[1].aind);
        assert!(
            slots
                .iter()
                .all(|slot| matches!(slot.aind, PartialIndex::Explicit(_)))
        );
        let reversed = materialized.permuted(&[1, 0]).unwrap();
        assert_eq!(reversed.structure.logical_slots(), [slots[1], slots[0]]);
        assert_eq!(reversed.expression, materialized.expression);
        assert!(matches!(
            value.permuted(&[0, 0]),
            Err(TensorCompositionError::InvalidAxisPermutation { .. })
        ));
        let zero = SymbolicTensor::new(Atom::Zero, value.structure).unwrap();
        let zero = zero.materialized().unwrap().permuted(&[1, 0]).unwrap();
        assert!(zero.expression.as_view().is_zero());
        assert_eq!(zero.rank(), 2);
    }

    #[test]
    fn identity_port_rewrites_still_validate_every_additive_branch() {
        let port = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(131)));
        let other = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(137)));
        let a = partial_tensor(
            SPENSO_TAG.tensor_symbol("identity_rewrite_a"),
            &[port],
            &[port],
        );
        let b = partial_tensor(
            SPENSO_TAG.tensor_symbol("identity_rewrite_b"),
            &[port],
            &[port],
        );
        let replacements = HashMap::from([(0, port_atom(port))]);
        let atom = &a.expression + &b.expression;
        let mut state = PortRewriteState::new(1);
        let rewritten = rewrite_ports(atom.as_view(), &[port], &replacements, &mut state);
        assert!(matches!(rewritten, AtomOrView::View(_)));
        assert_eq!(rewritten.as_view(), atom.as_view());
        assert_eq!(state.claimed, [true]);
        assert_eq!(state.applied, [true]);

        let missing = partial_tensor(
            SPENSO_TAG.tensor_symbol("identity_rewrite_missing"),
            &[other],
            &[other],
        );
        assert!(SymbolicTensor::new(&a.expression + missing.expression, a.structure).is_err());
    }

    #[test]
    fn port_rewrites_preserve_unchanged_custom_normalizer_calls() {
        let calls = Arc::new(AtomicUsize::new(0));
        let zero = Arc::new(AtomicBool::new(false));
        let observed = Arc::clone(&calls);
        let enabled = Arc::clone(&zero);
        let head = tensor_symbol!(
            "port_rewrite_callback",
            norm = move |_, output| {
                observed.fetch_add(1, Ordering::Relaxed);
                if enabled.load(Ordering::Relaxed) {
                    **output = Atom::Zero;
                }
            }
        );
        let port = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(139)));
        let atom = FunctionBuilder::new(head).add_arg(port_atom(port)).finish();
        for replacements in [HashMap::new(), HashMap::from([(0, port_atom(port))])] {
            calls.store(0, Ordering::Relaxed);
            let mut state = PortRewriteState::new(1);
            let rewritten = rewrite_ports(atom.as_view(), &[port], &replacements, &mut state);
            assert!(matches!(rewritten, AtomOrView::Atom(_)));
            assert_eq!(rewritten.as_view(), atom.as_view());
            assert_eq!(calls.load(Ordering::Relaxed), 1);
            assert_eq!(state.claimed, [true]);
            assert_eq!(state.applied, [replacements.contains_key(&0)]);
        }

        let admitted = SymbolicTensor::from_declared_parts(
            atom.clone(),
            PartialStructure::from_logical_slots([port]),
        )
        .unwrap();
        calls.store(0, Ordering::Relaxed);
        assert_eq!(
            admitted
                .materialize_interface_ports(&HashMap::from([(0, AbstractIndex::Normal(139))]))
                .unwrap(),
            atom
        );
        // Proven identity materialization reuses the admitted payload without
        // rebuilding callback-bearing heads. Raw rewrite scheduling above is
        // still exercised independently.
        assert_eq!(calls.load(Ordering::Relaxed), 0);

        let x = Atom::var(symbol!("port_rewrite_callback_x"));
        let input = &atom * &x + atom.pow(2);
        calls.store(0, Ordering::Relaxed);
        zero.store(true, Ordering::Relaxed);
        let rewritten = rewrite_ports(
            input.as_view(),
            &[],
            &HashMap::new(),
            &mut PortRewriteState::new(0),
        );
        assert!(rewritten.as_view().is_zero());
        assert_eq!(calls.load(Ordering::Relaxed), 2);
    }

    #[test]
    fn port_rewrites_preserve_intrinsic_metric_and_vector_normalization() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };
        let [a, b] = [149, 151]
            .map(|index| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let metric = FunctionBuilder::new(ETS.metric)
            .add_arg(port_atom(a))
            .add_arg(port_atom(b))
            .finish();
        let x = Atom::var(symbolica::symbol!("port_rewrite_metric_x"));
        let input = (&x + Atom::one()) * &metric;
        let mut state = PortRewriteState::new(2);
        let identity = HashMap::from([(0, port_atom(a)), (1, port_atom(b))]);
        assert!(matches!(
            rewrite_ports(input.as_view(), &[a, b], &identity, &mut state,),
            AtomOrView::View(_)
        ));
        assert_eq!(state.applied, [true, true]);
        let trace = rewrite_ports(
            metric.as_view(),
            &[a, b],
            &HashMap::from([(1, port_atom(a))]),
            &mut PortRewriteState::new(2),
        )
        .into_owned();
        assert_eq!(trace, Atom::num(4));

        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let vector = spenso::vector_symbol!(
            "port_rewrite_vector_callback",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let mink = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let compact = FunctionBuilder::new(vector)
            .add_arg(mink.to_symbolic([]))
            .finish();
        let dot = FunctionBuilder::new(ETS.metric)
            .add_arg(&compact)
            .add_arg(&compact)
            .finish();
        calls.store(0, Ordering::Relaxed);
        assert!(matches!(
            rewrite_ports(
                dot.as_view(),
                &[],
                &HashMap::new(),
                &mut PortRewriteState::new(0),
            ),
            AtomOrView::View(_)
        ));
        assert_eq!(calls.load(Ordering::Relaxed), 0);

        let replacement = mink.slot(PartialIndex::Explicit(AbstractIndex::Normal(149)));
        let expected = FunctionBuilder::new(vector)
            .add_arg(port_atom(replacement))
            .finish();
        // Reversing source arguments must preserve the mixed metric behavior;
        // symmetry may canonicalize both orders identically. The initially
        // incompatible representations leave the metric intact.
        for arguments in [
            [port_atom(a), compact.clone()],
            [compact.clone(), port_atom(a)],
        ] {
            let mixed = FunctionBuilder::new(ETS.metric)
                .add_args(arguments)
                .finish();
            assert!(
                matches!(mixed.as_view(), AtomView::Fun(fun) if fun.get_symbol() == ETS.metric)
            );
            let unchanged = rewrite_ports(
                mixed.as_view(),
                &[a],
                &HashMap::new(),
                &mut PortRewriteState::new(1),
            );
            assert!(matches!(unchanged, AtomOrView::Atom(_)));
            calls.store(0, Ordering::Relaxed);
            let changed = rewrite_ports(
                mixed.as_view(),
                &[a],
                &HashMap::from([(0, port_atom(replacement))]),
                &mut PortRewriteState::new(1),
            )
            .into_owned();
            assert_eq!(changed, expected);
            assert_eq!(calls.load(Ordering::Relaxed), 1);
        }
    }

    #[test]
    fn port_rewrites_still_normalize_raw_arithmetic_and_functions() {
        let mut sum = Atom::new();
        sum.to_add();
        let mut product = Atom::new();
        product.to_mul();
        let x = Atom::var(symbolica::symbol!("port_rewrite_raw_x"));
        let mut power = Atom::new();
        power.to_pow(x.as_view(), Atom::one().as_view());
        let head = symbolica::symbol!(
            "port_rewrite_raw_function",
            norm = |_, output| {
                **output = Atom::num(7);
            }
        );
        let mut function = Atom::new();
        function.to_fun(head);
        for (input, expected) in [
            (sum, Atom::Zero),
            (product, Atom::one()),
            (power, x),
            (function, Atom::num(7)),
        ] {
            assert!(input.as_view().needs_normalization());
            let rewritten = rewrite_ports(
                input.as_view(),
                &[],
                &HashMap::new(),
                &mut PortRewriteState::new(0),
            )
            .into_owned();
            assert_eq!(rewritten, expected);
            assert!(!rewritten.as_view().needs_normalization());
        }
    }

    #[test]
    fn repeated_explicit_contractions_build_one_nary_product() {
        let slots = (0..6)
            .map(|i| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(i))))
            .collect::<Vec<_>>();
        let factors = (0..5)
            .map(|i| {
                let ports = &slots[i..i + 2];
                partial_tensor(
                    SPENSO_TAG.tensor_symbol(&format!("nary_factor_{i}")),
                    ports,
                    ports,
                )
            })
            .collect::<Vec<_>>();
        let result = factors[1..].iter().fold(factors[0].clone(), |left, right| {
            left.try_mul(right).unwrap()
        });
        let expected = factors
            .iter()
            .fold(Atom::num(1), |product, factor| product * &factor.expression);
        assert_eq!(result.expression, expected);
        assert_eq!(result.structure.logical_slots(), vec![slots[0], slots[5]]);
        let network = result
            .expression
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert_eq!(
            network
                .graph
                .graph
                .iter_nodes()
                .filter(|(_, _, node)| matches!(node, NetworkNode::Op(NetworkOp::Product)))
                .count(),
            1
        );
        assert_eq!(network.graph.dangling_indices().len(), 2);
    }

    #[test]
    fn admitted_products_reuse_scoped_counts_and_keep_logical_order() {
        test_support::test_initialize();
        let slots = (99100..99106)
            .map(|index| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(index))))
            .collect::<Vec<_>>();
        let coupling = Atom::var(symbol!("admitted_product_coupling"));
        let factors = (0..5)
            .map(|i| {
                let ports = [slots[i + 1], slots[i]];
                let expression = &coupling
                    * FunctionBuilder::new(
                        SPENSO_TAG.tensor_symbol(&format!("admitted_product_factor_{i}")),
                    )
                    .add_args(ports.map(port_atom))
                    .finish();
                SymbolicTensor::from_declared_parts(
                    expression,
                    PartialStructure::from_logical_slots(ports),
                )
                .unwrap()
            })
            .collect::<Vec<_>>();
        // Each declared factor classifies its bindings once; products then
        // propagate them without observing a payload again.
        for factor in &factors {
            factor.outer_bindings().unwrap();
        }
        SCOPE_VALIDATIONS.with(|count| count.set(0));
        OCCURRENCE_FUNCTION_VISITS.with(|count| count.set(0));
        assert_eq!(
            factors[0]
                .materialize_interface_ports(&HashMap::from([(0, AbstractIndex::Normal(99101))]))
                .unwrap(),
            factors[0].expression
        );
        let result = factors[1..].iter().fold(factors[0].clone(), |left, right| {
            left.try_mul(right).unwrap()
        });
        assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 0);
        assert_eq!(OCCURRENCE_FUNCTION_VISITS.with(|count| count.get()), 0);
        assert_eq!(
            result.expression,
            factors
                .iter()
                .fold(Atom::one(), |product, factor| product * &factor.expression)
        );
        assert_eq!(result.structure.logical_slots(), [slots[0], slots[5]]);

        // A live internal pair stays private after its ports have disappeared
        // from the external interface, so it is renamed apart from a later
        // free use of its name, also after republishing the bare parts.
        let extra = SymbolicTensor::infer(
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol("admitted_product_extra"))
                .add_arg(port_atom(slots[2]))
                .finish(),
        )
        .unwrap();
        let reused = rep().slot(AbstractIndex::Normal(99102));
        test_support::assert_port_kept_beside_renamed_pair(
            &result.try_mul(&extra).unwrap(),
            reused,
        );
        let produced = SymbolicTensor::from_validated_parts(result.expression, result.structure);
        test_support::assert_port_kept_beside_renamed_pair(
            &produced.try_mul(&extra).unwrap(),
            reused,
        );
    }

    #[test]
    fn admitted_product_cancellation_renames_live_pairs_and_keeps_local_power_scopes() {
        test_support::test_initialize();
        let scalar = PartialStructure::from_logical_slots([]);
        let leaf = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("admitted_cancelled_power"))
            .add_arg(port_atom(
                rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(99111))),
            ))
            .finish();
        let square = SymbolicTensor::from_declared_parts(leaf.pow(2), scalar.clone()).unwrap();
        let inverse = SymbolicTensor::from_declared_parts(leaf.pow(-2), scalar).unwrap();
        // Both admitted powers write two live uses of this identity, so the
        // product renames the right pair apart instead of cancelling it by
        // spelling.
        let renamed = square.try_mul(&inverse).unwrap();
        assert!(renamed.is_scalar());
        assert_ne!(renamed.expression, Atom::one());
        let paired = rep().slot(AbstractIndex::Normal(99111));
        assert_eq!(renamed.live_index_counts().unwrap().count(paired), 2);
        assert_eq!(test_support::written_uses(&renamed, paired), 1);

        let scalar = SymbolicTensor::from_declared_parts(
            Atom::one() + leaf.pow(2),
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        let free = SymbolicTensor::infer(leaf).unwrap();
        let scoped = scalar.try_mul(&free).unwrap();
        assert_eq!(scoped.structure, free.structure);
        assert_eq!(
            scoped
                .live_index_counts()
                .unwrap()
                .count(rep().slot(AbstractIndex::Normal(99111))),
            1
        );

        // Typed multiplication retains two free oriented ports even if Atom
        // normalization spells their product as a power.
        let fundamental: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let oriented = SymbolicTensor::infer(
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol("admitted_oriented_power"))
                .add_arg(port_atom(
                    fundamental.slot(PartialIndex::Explicit(AbstractIndex::Normal(99113))),
                ))
                .finish(),
        )
        .unwrap();
        let product = oriented.try_mul(&oriented).unwrap();
        assert_eq!(product.rank(), 2);
        assert_eq!(
            product.structure.logical_slots(),
            oriented.outer(&oriented).unwrap().structure.logical_slots()
        );
        assert_eq!(product.expression, oriented.expression.pow(2));
    }

    #[test]
    fn repeated_oriented_free_ports_relabel_one_occurrence_and_keep_both_keys() {
        test_support::test_initialize();
        let representation: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let old = AbstractIndex::Normal(99114);
        let new = AbstractIndex::Normal(99115);
        let leaf = |name| {
            SymbolicTensor::infer(
                FunctionBuilder::new(SPENSO_TAG.tensor_symbol(name))
                    .add_arg(representation.slot::<AbstractIndex, _>(old).to_atom())
                    .finish(),
            )
            .unwrap()
        };
        let left = leaf("oriented_free_relabel_v");
        let right = leaf("oriented_free_relabel_w");
        let product = left.try_mul(&right).unwrap();
        assert!(product.same_value(&left.outer(&right).unwrap()));
        let relabelled = product
            .reindex_interface_ports(&HashMap::from([(0, new)]))
            .unwrap();
        assert_eq!(
            relabelled.structure.logical_slots(),
            [
                representation.slot(PartialIndex::Explicit(new)),
                representation.slot(PartialIndex::Explicit(old)),
            ]
        );
        let occurrences = relabelled.live_index_counts().unwrap();
        assert_eq!(occurrences.count(representation.slot(old)), 1);
        assert_eq!(occurrences.count(representation.slot(new)), 1);
        assert_eq!(occurrences.entries().count(), 2);
        assert_eq!(
            occurrences
                .entries()
                .find(|(slot, _)| slot.aind() == old)
                .unwrap()
                .0
                .rep(),
            representation
        );
    }

    #[test]
    fn coalesced_explicit_powers_relabel_independent_complete_copies() {
        test_support::test_initialize();
        let representation: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let [i, k, j, l] = [99161, 99163, 99165, 99167].map(AbstractIndex::Normal);
        let vector = SPENSO_TAG.tensor_symbol("coalesced_copy_vector");
        let atom = |head, indices: &[AbstractIndex]| {
            FunctionBuilder::new(head)
                .add_args(
                    indices
                        .iter()
                        .map(|&index| representation.slot::<AbstractIndex, _>(index).to_atom()),
                )
                .finish()
        };
        let v = SymbolicTensor::infer(atom(vector, &[i])).unwrap();
        let square = v.try_mul(&v).unwrap();
        assert!(matches!(square.expression.as_view(), AtomView::Pow(_)));
        for position in [0, 1] {
            let relabelled = square
                .reindex_interface_ports(&HashMap::from([(position, j)]))
                .unwrap();
            assert_eq!(
                relabelled.expression,
                atom(vector, &[j]) * atom(vector, &[i])
            );
            assert_eq!(
                relabelled.structure.logical_slots()[position].aind,
                PartialIndex::Explicit(j)
            );
            assert_eq!(
                relabelled.structure.logical_slots()[1 - position].aind,
                PartialIndex::Explicit(i)
            );
        }
        let matrix = SPENSO_TAG.tensor_symbol("coalesced_copy_multiport");
        let v = SymbolicTensor::infer(atom(matrix, &[i, k])).unwrap();
        let square = v.try_mul(&v).unwrap();
        let canonical_ports =
            [i, i, k, k].map(|index| representation.slot(PartialIndex::Explicit(index)));
        assert_eq!(square.structure.logical_slots(), canonical_ports);
        assert_eq!(square.expression, atom(matrix, &[i, k]).pow(2));
        let relabelled = square
            .reindex_interface_ports(&HashMap::from([(0, j), (3, l)]))
            .unwrap();
        assert_eq!(
            relabelled.expression,
            atom(matrix, &[j, k]) * atom(matrix, &[i, l])
        );
        // The second complete copy's i axis is at canonical position one.
        let second = square
            .reindex_interface_ports(&HashMap::from([(1, j)]))
            .unwrap();
        assert_eq!(
            second.expression,
            atom(matrix, &[i, k]) * atom(matrix, &[j, k])
        );
        let permuted = v.permuted(&[1, 0]).unwrap();
        let square = permuted.try_mul(&permuted).unwrap();
        assert_eq!(square.structure.logical_slots(), canonical_ports);
        assert_eq!(square.expression, atom(matrix, &[i, k]).pow(2));
        // Select k from the first copy and i from the second by canonical axes.
        let relabelled = square
            .reindex_interface_ports(&HashMap::from([(2, l), (1, j)]))
            .unwrap();
        assert_eq!(
            relabelled.expression,
            atom(matrix, &[i, l]) * atom(matrix, &[j, k])
        );
    }

    #[test]
    fn explicit_relabel_keeps_closed_power_and_additive_indices_local() {
        test_support::test_initialize();
        let i = AbstractIndex::Normal(99171);
        let j = AbstractIndex::Normal(99173);
        let atom = |name, index| {
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol(name))
                .add_arg(rep().slot::<AbstractIndex, _>(index).to_atom())
                .finish()
        };
        let a = SymbolicTensor::infer(atom("relabel_closed_a", i)).unwrap();
        let b = SymbolicTensor::infer(atom("relabel_closed_b", i)).unwrap();
        let two = SymbolicTensor::infer(Atom::num(2)).unwrap();
        let power = a.try_mul(&b).unwrap().try_pow(&two).unwrap();
        let sum = SymbolicTensor::infer(Atom::one() + &a.expression * &b.expression).unwrap();
        let v = SymbolicTensor::infer(atom("relabel_closed_v", i)).unwrap();
        for closed in [power, sum] {
            let value = closed.try_mul(&v).unwrap();
            let relabelled = value
                .reindex_interface_ports(&HashMap::from([(0, j)]))
                .unwrap();
            assert_eq!(
                relabelled.expression,
                &closed.expression * atom("relabel_closed_v", j)
            );
        }
    }

    #[test]
    fn oriented_branch_bounds_preserve_total_and_hidden_base_after_relabel() {
        test_support::test_initialize();
        let representation: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let i = AbstractIndex::Normal(99181);
        let j = AbstractIndex::Normal(99183);
        let v = SymbolicTensor::infer(
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol("oriented_bounds_v"))
                .add_arg(representation.dual().slot::<AbstractIndex, _>(i).to_atom())
                .finish(),
        )
        .unwrap();
        // Declared intake records the hidden use; tensor-free inference is opaque.
        let base = SymbolicTensor::from_declared_parts(
            representation.slot::<AbstractIndex, _>(i).to_atom(),
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        assert!(base.is_scalar());
        let pair = v.try_mul(&base).unwrap();
        assert_eq!(pair.rank(), 1);
        let relabelled = pair
            .reindex_interface_ports(&HashMap::from([(0, j)]))
            .unwrap();
        let (hidden, total, base_max, dual_max) = relabelled
            .live_index_counts()
            .unwrap()
            .oriented_entries()
            .find(|(slot, _, _, _)| slot.aind() == i)
            .unwrap();
        assert_eq!((total, base_max, dual_max), (1, 1, 0));
        assert_eq!(hidden.rep(), representation);
        // Exercise independent branch maxima directly at their metadata owner,
        // without inferring a tensor interface from bare slot metadata.
        let mut occurrences = ExplicitIndexCounts::default();
        occurrences.add(representation.slot(i), 2);
        let mut mixed = ExplicitIndexCounts::default();
        mixed.add(representation.slot(i), 1);
        mixed.add(representation.dual().slot(i), 1);
        occurrences.branch_max(&mixed);
        let (_, total, base_max, dual_max) = occurrences.oriented_entries().next().unwrap();
        assert_eq!((total, base_max, dual_max), (2, 2, 1));
        let unchanged = occurrences.mapped::<Infallible>(Ok).unwrap();
        assert_eq!(
            unchanged.oriented_entries().collect::<Vec<_>>(),
            occurrences.oriented_entries().collect::<Vec<_>>()
        );
        let mapped = occurrences
            .mapped::<Infallible>(|slot| {
                Ok(Representation {
                    rep: slot.rep().rep,
                    dim: Dimension::Concrete(if !slot.rep().rep.is_base() { 5 } else { 4 }),
                }
                .slot(slot.aind()))
            })
            .unwrap();
        assert_eq!(mapped.count(representation.rep.new_rep(4).slot(i)), 2);
        assert_eq!(mapped.count(representation.rep.new_rep(5).slot(i)), 1);
    }

    #[test]
    fn admitted_cancellation_and_zero_forget_erased_pairs_without_observation() {
        test_support::test_initialize();
        let index = AbstractIndex::Normal(99121);
        let slot = rep().slot(PartialIndex::Explicit(index));
        let leaf = |name| {
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol(name))
                .add_arg(port_atom(slot))
                .finish()
        };
        let a = SymbolicTensor::infer(leaf("history_cancel_a")).unwrap();
        let b = SymbolicTensor::infer(leaf("history_cancel_b")).unwrap();
        // The inverse closes the already-contracted product in its own scope.
        let minus_one = SymbolicTensor::infer(Atom::num(-1)).unwrap();
        let inverse = a.try_mul(&b).unwrap().try_pow(&minus_one).unwrap();
        let zero = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([slot]),
        )
        .unwrap();
        // Outer bindings are derived once per admitted tensor, at its first
        // product; that derivation belongs to the operand's admission.
        inverse.outer_bindings().unwrap();
        SCOPE_VALIDATIONS.with(|count| count.set(0));
        OCCURRENCE_FUNCTION_VISITS.with(|count| count.set(0));
        INFERENCE_CALLS.with(|count| count.set(0));

        let pair = a.try_mul(&b).unwrap();
        let cancelled = pair.try_mul(&inverse).unwrap();
        // A scalar bracket with one argument is an identity. Remove that
        // scope spelling explicitly so ordinary Atom normalization can cancel
        // the ratio. The published unit keeps no record of the cancelled pair.
        let expression = cancelled.expression.replace_map(|node, _, output| {
            if let AtomView::Fun(function) = node
                && function.get_symbol() == SPENSO_TAG.bracket
                && function.get_nargs() == 1
            {
                **output = function.iter().next().unwrap().to_owned();
            }
        });
        let cancelled = cancelled.with_identity_result(expression, None).unwrap();
        assert_eq!(cancelled.expression, Atom::one());
        assert_eq!(
            cancelled
                .live_index_counts()
                .unwrap()
                .count(rep().slot(index)),
            0
        );
        let reused = cancelled.try_mul(&a).unwrap();
        assert_eq!(reused.expression, a.expression);
        assert_eq!(reused.structure, a.structure);

        // A zero binds nothing: the pair contracted against its nominal port
        // is dead, so a later port of that name stays free.
        let zero_pair = zero.try_mul(&a).unwrap();
        assert!(zero_pair.is_zero());
        assert!(zero_pair.is_scalar());
        assert_eq!(
            zero_pair
                .live_index_counts()
                .unwrap()
                .count(rep().slot(index)),
            0
        );
        let ranked = zero_pair.try_mul(&b).unwrap();
        assert!(ranked.is_zero());
        assert_eq!(
            ranked.structure.logical_slots(),
            b.structure.logical_slots()
        );
        assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 0);
        assert_eq!(OCCURRENCE_FUNCTION_VISITS.with(|count| count.get()), 0);
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
    }

    #[test]
    fn admitted_compact_dot_releases_its_contracted_name() {
        test_support::test_initialize();
        let index = AbstractIndex::Normal(99123);
        let slot = rep().slot(index);
        let vector = |name| {
            SymbolicTensor::infer(
                FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol(name))
                    .add_arg(slot.to_atom())
                    .finish(),
            )
            .unwrap()
        };
        let left = vector("history_dot_p");
        let right = vector("history_dot_q");
        let dot = left.try_mul(&right).unwrap();
        assert!(
            matches!(dot.expression.as_view(), AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.dot)
        );
        // The compact spelling writes no index, so nothing reserves `i`.
        assert_eq!(dot.live_index_counts().unwrap().count(slot), 0);
        let reused = dot.try_mul(&left).unwrap();
        assert_eq!(reused.structure, left.structure);
    }

    #[test]
    fn auto_materialization_keeps_the_nominal_zero_port_without_dead_history() {
        test_support::test_initialize();
        let index = AbstractIndex::Normal(99131);
        let leaf = |name| {
            SymbolicTensor::infer(
                FunctionBuilder::new(SPENSO_TAG.tensor_symbol(name))
                    .add_arg(rep().slot::<AbstractIndex, _>(index).to_atom())
                    .finish(),
            )
            .unwrap()
        };
        let left = leaf("auto_history_left");
        let right = leaf("auto_history_right");
        let zero = SymbolicTensor::infer(Atom::Zero).unwrap();
        let erased = left.try_mul(&right).unwrap().try_mul(&zero).unwrap();
        let open = SymbolicTensor::infer(
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol("auto_history_open"))
                .add_arg(rep().to_symbolic([]))
                .finish(),
        )
        .unwrap();
        let materialized = erased.outer(&open).unwrap().materialized().unwrap();
        assert!(materialized.is_zero());
        let ports = materialized.structure.logical_slots();
        let [port] = ports.as_slice() else {
            panic!("the nominal zero port survives");
        };
        let PartialIndex::Explicit(materialized_index) = port.aind else {
            panic!("the AUTO port is materialized");
        };
        // The erased pair is dead; only the materialized nominal port stays.
        let occurrences = materialized.live_index_counts().unwrap();
        assert_eq!(occurrences.count(rep().slot(index)), 0);
        assert_eq!(occurrences.count(rep().slot(materialized_index)), 1);
        let continued = materialized.try_mul(&left).unwrap();
        assert!(continued.is_zero());
        assert_eq!(continued.rank(), 2);
    }

    #[test]
    fn occurrence_keys_totally_order_symbolic_dimensions_and_scoped_identities() {
        test_support::test_initialize();
        let index = AbstractIndex::Normal(99125);
        let n = Dimension::Symbolic(symbol!("history_dimension_n").into());
        let m = Dimension::Symbolic(symbol!("history_dimension_m").into());
        let slots = [
            Representation {
                rep: rep().rep,
                dim: n,
            }
            .slot(index),
            rep().slot(index),
            Representation {
                rep: rep().rep,
                dim: m,
            }
            .slot(index),
            Representation {
                rep: rep().rep,
                dim: n,
            }
            .slot(index.scoped(symbol!("history_dimension_scope"))),
        ];
        let mut forward = ExplicitIndexCounts::default();
        let mut reverse = ExplicitIndexCounts::default();
        for slot in slots {
            forward.add(slot, 1);
        }
        for slot in slots.into_iter().rev() {
            reverse.add(slot, 1);
        }
        assert_eq!(
            forward.entries().collect::<Vec<_>>(),
            reverse.entries().collect::<Vec<_>>()
        );
        assert_eq!(forward.entries().count(), slots.len());
        assert!(
            forward
                .entries()
                .map(|(slot, _)| slot)
                .collect::<Vec<_>>()
                .windows(2)
                .all(|pair| compare_slot_key(&pair[0], &pair[1]).is_lt())
        );
        for slot in slots {
            assert_eq!(forward.count(slot), 1);
        }
        forward.add(slots[2], 1);
        forward.retain(|slot| *slot != slots[0]);
        assert_eq!(forward.count(slots[0]), 0);
        assert_eq!(forward.count(slots[2]), 2);
        assert_eq!(forward.count(slots[3]), 1);
        let mapped = forward
            .mapped::<Infallible>(|slot| {
                Ok(slot
                    .rep()
                    .slot(slot.aind().scoped(symbol!("history_mapped_scope"))))
            })
            .unwrap();
        assert_eq!(
            mapped.count(
                slots[2]
                    .rep()
                    .slot(slots[2].aind().scoped(symbol!("history_mapped_scope")))
            ),
            2
        );
        mapped.validate().unwrap();
    }

    #[test]
    fn declared_products_still_finish_brackets_and_keep_zero_ports() {
        test_support::test_initialize();
        let x = Atom::var(symbol!("admitted_unfinished_x"));
        let y = Atom::var(symbol!("admitted_unfinished_y"));
        let bracket = FunctionBuilder::new(SPENSO_TAG.bracket)
            .add_args([&x, &y])
            .finish();
        let value = SymbolicTensor::from_declared_parts(
            bracket.clone(),
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        assert_eq!(value.expression, bracket);
        let one = SymbolicTensor::infer(Atom::one()).unwrap();
        assert_eq!(value.try_mul(&one).unwrap().expression, x * y);

        let slot = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(99117)));
        // A declared zero may carry repeated nominal axes. Multiplication by
        // one must not infer a contraction from its absent symbolic payload.
        let zero = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([slot, slot]),
        )
        .unwrap();
        let result = zero.try_mul(&one).unwrap();
        assert!(result.is_zero());
        assert_eq!(result.structure.logical_slots(), [slot, slot]);
    }

    #[test]
    fn multiplication_contracts_permuted_explicit_indices_and_preserves_free_ports() {
        let slots = (0..5)
            .map(|index| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(index))))
            .collect::<Vec<_>>();
        let left_ports = &slots[..4];
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("unique_named_left"),
            left_ports,
            left_ports,
        );
        for last in [0, 4] {
            let right_ports = [slots[2], slots[last], slots[3], slots[1]];
            let right = partial_tensor(
                SPENSO_TAG.tensor_symbol("unique_named_right"),
                &right_ports,
                &right_ports,
            );
            let result = left.try_mul(&right).unwrap();
            let expected = if last == 0 {
                Vec::new()
            } else {
                vec![slots[0], slots[4]]
            };
            assert_eq!(result.structure.logical_slots(), expected);
            let network = result
                .expression
                .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
                .unwrap();
            assert_eq!(network.graph.dangling_indices().len(), expected.len());
            let zero = SymbolicTensor::new(Atom::Zero, left.structure.clone()).unwrap();
            let zero_result = zero.try_mul(&right).unwrap();
            assert!(zero_result.expression.as_view().is_zero());
            assert_eq!(zero_result.structure.logical_slots(), expected);
        }
    }

    #[test]
    fn named_products_canonicalize_free_interfaces_and_preserve_leaf_meaning_and_history() {
        test_support::test_initialize();
        let minkowski = Minkowski {}.new_rep(4).cast::<LibraryRep>();
        let color = ColorFundamental {}.new_rep(3).cast::<LibraryRep>();
        let port = |representation: Representation<LibraryRep>, index| {
            representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(index)))
        };
        let left_ports = [
            port(minkowski, 9),
            port(rep(), 7),
            port(color, 8),
            port(rep(), 3),
        ];
        let right_ports = [
            port(color.dual(), 8),
            port(color.dual(), 2),
            port(minkowski, 20),
        ];
        let admitted = |name, ports: &[PartialSlot]| {
            SymbolicTensor::from_declared_parts(
                FunctionBuilder::new(SPENSO_TAG.tensor_symbol(name))
                    .add_args(ports.iter().copied().map(port_atom))
                    .finish(),
                PartialStructure::from_logical_slots(ports.iter().copied()),
            )
            .unwrap()
        };
        let left = admitted("canonical_named_left", &left_ports);
        let right = admitted("canonical_named_right", &right_ports);
        let layout = left.structure.layout();
        assert!((0..left.rank()).any(|position| {
            layout.logical_to_canonical_position(layout.logical_to_canonical_position(position))
                != position
        }));
        let plan = left.product_plan(&right).unwrap();
        assert!(matches!(
            &plan,
            ProductPlan::Contract(pairs) if pairs == &[PortPair { left: 2, right: 0 }]
        ));
        let expected = PartialStructure::from_logical_slots([
            left_ports[0],
            left_ports[1],
            left_ports[3],
            right_ports[1],
            right_ports[2],
        ])
        .canonical()
        .external_structure();
        for result in [
            left.try_mul(&right).unwrap(),
            plan.apply(&left, &right).unwrap(),
        ] {
            assert_eq!(result.expression, &left.expression * &right.expression);
            assert_eq!(result.presentation_atom(), result.expression);
            assert_eq!(result.structure.logical_slots(), expected);
            assert!(result.structure.logical_slots().contains(&right_ports[1]));
            assert!(!result.structure.logical_slots().contains(&left_ports[2]));
            let occurrences = result.live_index_counts().unwrap();
            assert_eq!(occurrences.count(color.slot(AbstractIndex::Normal(8))), 2);
            SymbolicTensor::validate_interface(result.expression(), result.structure()).unwrap();
        }
        // Scalar results own canonical axes; the source declaration stays intact.
        let scalar = SymbolicTensor::infer(Atom::num(2)).unwrap();
        let canonical_left = left.structure.canonical().external_structure();
        assert_eq!(
            left.try_mul(&scalar).unwrap().structure.logical_slots(),
            canonical_left
        );
        assert_eq!(
            scalar.try_mul(&left).unwrap().structure.logical_slots(),
            canonical_left
        );
        assert_eq!(left.structure.logical_slots(), left_ports);
        let probe = admitted("canonical_named_probe", &[left_ports[2]]);
        let cancelled = left.try_sub(&left).unwrap().canonicalize_named_interface();
        for zero in [cancelled, left.with_checked_expression(Atom::Zero).unwrap()] {
            let result = zero.try_mul(&right).unwrap();
            assert!(result.is_zero());
            assert_eq!(result.structure.logical_slots(), expected);
            // The nominal pair contracted into a zero is dead, so the probe
            // reintroduces its index as a fresh nominal port.
            let reopened = result.try_mul(&probe).unwrap();
            assert!(reopened.is_zero());
            assert_eq!(reopened.rank(), expected.len() + 1);
            assert!(reopened.structure.logical_slots().contains(&left_ports[2]));
        }
    }

    #[test]
    fn named_algebra_results_own_canonical_axes_without_reordering_leaf_arguments() {
        test_support::test_initialize();
        let ports =
            [98, 11].map(|index| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let atom = FunctionBuilder::new(tensor_symbol!("composite_axes::A"))
            .add_args(ports.map(port_atom))
            .finish();
        let leaf = SymbolicTensor::from_declared_parts(
            atom.clone(),
            PartialStructure::from_logical_slots(ports),
        )
        .unwrap();
        let inferred_leaf = SymbolicTensor::infer(atom.clone()).unwrap();
        assert_eq!(inferred_leaf.structure.logical_slots(), ports);
        let one = SymbolicTensor::infer(Atom::one()).unwrap();
        let two = SymbolicTensor::infer(Atom::num(2)).unwrap();
        let broadcast = broadcast_symbol!("composite_axes::wrap");
        let wrapped_atom = FunctionBuilder::new(broadcast).add_arg(&atom).finish();
        let wrapped = Wrap.apply(&broadcast, leaf.clone()).unwrap();
        let reversed_atom = FunctionBuilder::new(tensor_symbol!("composite_axes::B"))
            .add_args(ports.into_iter().rev().map(port_atom))
            .finish();
        let reversed = SymbolicTensor::infer(reversed_atom.clone()).unwrap();
        let indexed_negation = (-leaf.clone().try_into_indexed().unwrap()).into_partial_engine();
        for (result, expected) in [
            (leaf.try_mul(&two).unwrap(), Atom::num(2) * &atom),
            (
                ProductPlan::Scalar.apply(&leaf, &two).unwrap(),
                Atom::num(2) * &atom,
            ),
            (leaf.outer(&one).unwrap(), atom.clone()),
            (leaf.try_div(&two).unwrap(), &atom / Atom::num(2)),
            (-leaf.clone(), -&atom),
            (indexed_negation, -&atom),
            (leaf.try_add(&leaf).unwrap(), Atom::num(2) * &atom),
            (leaf.try_add(&reversed).unwrap(), &atom + &reversed_atom),
            (leaf.try_sub(&reversed).unwrap(), &atom - &reversed_atom),
            (wrapped, wrapped_atom.clone()),
            (
                SymbolicTensor::infer(wrapped_atom).unwrap(),
                FunctionBuilder::new(broadcast).add_arg(&atom).finish(),
            ),
            (
                SymbolicTensor::infer(Atom::num(2) * &atom).unwrap(),
                Atom::num(2) * &atom,
            ),
        ] {
            assert_eq!(result.structure.logical_slots(), [ports[1], ports[0]]);
            assert_eq!(result.expression, expected);
            assert_eq!(result.presentation_atom(), expected);
            SymbolicTensor::validate_interface(&result.expression, &result.structure).unwrap();
        }
        assert!(leaf.try_pow(&one).unwrap().same_value(&leaf));
        assert_eq!(leaf.structure.logical_slots(), ports);
        assert_eq!(leaf.expression, atom);
        let zero = leaf.try_sub(&leaf).unwrap();
        assert!(zero.is_zero());
        assert_eq!(zero.structure.logical_slots(), [ports[1], ports[0]]);
        let square = zero.try_pow(&two).unwrap();
        assert!(square.is_zero());
        assert!(square.is_scalar());
        let probe = SymbolicTensor::infer(
            FunctionBuilder::new(tensor_symbol!("composite_axes::probe"))
                .add_arg(port_atom(ports[1]))
                .finish(),
        )
        .unwrap();
        // The copies of a zero contract only dead pairs, so the probe's port
        // stays free.
        let product = square.try_mul(&probe).unwrap();
        assert!(product.is_zero());
        assert_eq!(product.structure.logical_slots(), [ports[1]]);
    }

    #[test]
    fn consuming_all_open_ports_aligns_named_survivors_before_later_positional_contraction() {
        test_support::test_initialize();
        let minkowski = Minkowski {}.new_rep(4).cast::<LibraryRep>();
        let named = |index| minkowski.slot(PartialIndex::Explicit(AbstractIndex::Normal(index)));
        let left_ports = [named(9), rep().slot(PartialIndex::open(0)), named(3)];
        let right_ports = [rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(42)))];
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("consumed_open_left"),
            &left_ports,
            &left_ports,
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("consumed_open_right"),
            &right_ports,
            &right_ports,
        );
        let plan = ProductPlan::Contract(vec![PortPair { left: 1, right: 0 }]);
        let semantic = plan.apply(&left, &right).unwrap();
        let (left_indices, right_indices) = plan.alignment_indices(&left, &right).unwrap();
        let materialized = plan
            .apply(
                &left.reindex_interface_ports(&left_indices).unwrap(),
                &right.reindex_interface_ports(&right_indices).unwrap(),
            )
            .unwrap();
        assert!(semantic.same_value(&materialized));
        let probe = partial_tensor(
            SPENSO_TAG.tensor_symbol("consumed_open_probe"),
            &[named(3)],
            &[named(3)],
        );
        let next = ProductPlan::Contract(vec![PortPair { left: 0, right: 0 }]);
        let expected_expression = &semantic.expression * &probe.expression;
        for result in [semantic, materialized] {
            assert_eq!(result.structure.logical_slots(), [named(3), named(9)]);
            let contracted = next.apply(&result, &probe).unwrap();
            assert_eq!(contracted.structure.logical_slots(), [named(9)]);
            assert_eq!(contracted.expression, expected_expression);
        }
    }

    #[test]
    fn canonical_named_routing_keeps_open_materialized_positions_and_encoded_markers() {
        test_support::test_initialize();
        let minkowski = Minkowski {}.new_rep(4).cast::<LibraryRep>();
        let color = ColorFundamental {}.new_rep(3).cast::<LibraryRep>();
        let left = tensor("canonical_positional_left", &[minkowski, color, rep()]);
        let right = tensor("canonical_positional_right", &[color.dual()]);
        // Network storage materializes admitted descriptors. Raw carriers do
        // not certify that their explicit Open markers are storage identities.
        let left = SymbolicTensor::from_declared_parts(left.expression, left.structure).unwrap();
        let right = SymbolicTensor::from_declared_parts(right.expression, right.structure).unwrap();
        let plan = ProductPlan::Contract(vec![PortPair { left: 1, right: 0 }]);
        let semantic = plan.apply(&left, &right).unwrap();
        let (left_indices, right_indices) = plan.alignment_indices(&left, &right).unwrap();
        let materialized_left = left.reindex_interface_ports(&left_indices).unwrap();
        let materialized_right = right.reindex_interface_ports(&right_indices).unwrap();
        let materialized = plan.apply(&materialized_left, &materialized_right).unwrap();
        for result in [semantic, materialized] {
            assert_eq!(
                result
                    .structure
                    .logical_slots()
                    .into_iter()
                    .map(|slot| slot.rep())
                    .collect::<Vec<_>>(),
                [minkowski, rep()],
            );
            let original = result.structure.clone();
            assert_eq!(result.canonicalize_named_interface().structure, original);
        }

        let scope = symbol!("canonical_open_scope");
        let marker = AbstractIndex::Open { owner: 71, axis: 0 };
        let scoped = marker.scoped(scope);
        let encoded = CookSettings::reversible()
            .cook_function(scoped.to_atom().as_fun_view().unwrap())
            .unwrap();
        let encoded = AbstractIndex::try_from(encoded.as_view()).unwrap();
        for marker in [marker, scoped, encoded, encoded.scoped(scope)] {
            let interface = PartialStructure::from_logical_slots([
                minkowski.slot(PartialIndex::Explicit(marker)),
                rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(17))),
            ]);
            let zero = SymbolicTensor::new(Atom::Zero, interface.clone()).unwrap();
            let one = SymbolicTensor::infer(Atom::one()).unwrap();
            assert_eq!((-zero.clone()).structure, interface);
            assert_eq!(zero.try_mul(&one).unwrap().structure, interface);
            assert_eq!(zero.try_add(&zero).unwrap().structure, interface);
            assert_eq!(zero.canonicalize_named_interface().structure, interface);
        }
    }

    #[test]
    fn staged_reindex_retains_untouched_storage_markers_before_the_next_rename() {
        test_support::test_initialize();
        let scope = symbol!("staged_reindex_open_scope");
        let marker = AbstractIndex::Open { owner: 73, axis: 0 };
        let scoped = marker.scoped(scope);
        let encoded = CookSettings::reversible()
            .cook_function(scoped.to_atom().as_fun_view().unwrap())
            .unwrap();
        let encoded = AbstractIndex::try_from(encoded.as_view()).unwrap();
        for marker in [marker, scoped, encoded, encoded.scoped(scope)] {
            for open_count in [1, 2] {
                let interface = PartialStructure::from_logical_slots(
                    (0..open_count)
                        .map(|position| rep().slot(PartialIndex::open(position)))
                        .chain([
                            rep().slot(PartialIndex::Explicit(marker)),
                            rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(11))),
                        ]),
                );
                let mut value = SymbolicTensor::from_declared_parts(Atom::Zero, interface).unwrap();
                for position in 0..open_count {
                    value = value
                        .reindex_interface_ports(&HashMap::from([(
                            position,
                            AbstractIndex::Normal(21 + position),
                        )]))
                        .unwrap();
                    assert_eq!(
                        value.live_index_counts().unwrap().count(rep().slot(marker)),
                        1
                    );
                    assert_eq!(
                        value
                            .live_index_counts()
                            .unwrap()
                            .count(rep().slot(AbstractIndex::Normal(11))),
                        1
                    );
                }
                assert!(!value.structure.has_unresolved_ports());
                let renamed = value
                    .reindex_interface_ports(&HashMap::from([(
                        open_count,
                        AbstractIndex::Normal(7),
                    )]))
                    .unwrap();
                assert!(renamed.is_zero());
                let occurrences = renamed.live_index_counts().unwrap();
                assert_eq!(occurrences.count(rep().slot(marker)), 0);
                assert_eq!(occurrences.count(rep().slot(AbstractIndex::Normal(7))), 1);
                assert_eq!(occurrences.count(rep().slot(AbstractIndex::Normal(11))), 1);
                for position in 0..open_count {
                    assert_eq!(
                        occurrences.count(rep().slot(AbstractIndex::Normal(21 + position))),
                        1
                    );
                }
            }
        }
    }

    #[test]
    fn mixed_positional_reindex_materializes_open_markers_without_losing_named_history() {
        test_support::test_initialize();
        let scope = symbol!("mixed_reindex_open_scope");
        let marker = AbstractIndex::Open { owner: 73, axis: 0 };
        let scoped = marker.scoped(scope);
        let encoded = CookSettings::reversible()
            .cook_function(scoped.to_atom().as_fun_view().unwrap())
            .unwrap();
        let encoded = AbstractIndex::try_from(encoded.as_view()).unwrap();
        for marker in [marker, scoped, encoded, encoded.scoped(scope)] {
            for fill_endpoints in [false, true] {
                let slots = [
                    rep().slot(PartialIndex::open(0)),
                    rep().slot(PartialIndex::open(1)),
                    rep().slot(PartialIndex::open(2)),
                    rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(11))),
                ];
                let source = partial_tensor(
                    SPENSO_TAG.tensor_symbol("mixed_reindex_open_leaf"),
                    &slots,
                    &slots,
                );
                let source =
                    SymbolicTensor::from_declared_parts(source.expression, source.structure)
                        .unwrap();
                let mut assignments = HashMap::from([(2, marker)]);
                if fill_endpoints {
                    assignments.extend([
                        (0, AbstractIndex::Normal(21)),
                        (1, AbstractIndex::Normal(23)),
                    ]);
                }
                let marked = source.reindex_interface_ports(&assignments).unwrap();
                let relabeled = marked
                    .reindex_interface_ports(&HashMap::from([(2, AbstractIndex::Normal(7))]))
                    .unwrap();
                let occurrences = relabeled.live_index_counts().unwrap();
                assert_eq!(occurrences.count(rep().slot(marker)), 0);
                assert_eq!(occurrences.count(rep().slot(AbstractIndex::Normal(7))), 1);
                assert_eq!(occurrences.count(rep().slot(AbstractIndex::Normal(11))), 1);
                assert_eq!(
                    relabeled.structure.logical_slots()[2].aind,
                    PartialIndex::Explicit(AbstractIndex::Normal(7))
                );
                let probe = SymbolicTensor::infer(
                    FunctionBuilder::new(tensor_symbol!("mixed_reindex_named_probe"))
                        .add_arg(
                            rep()
                                .slot::<AbstractIndex, _>(AbstractIndex::Normal(11))
                                .to_atom(),
                        )
                        .finish(),
                )
                .unwrap();
                let paired = relabeled.try_mul(&probe).unwrap();
                assert_eq!(
                    paired
                        .live_index_counts()
                        .unwrap()
                        .count(rep().slot(AbstractIndex::Normal(11))),
                    2
                );
                // The named pair is renamed apart beside the positional ports.
                let outer = paired.outer(&probe).unwrap();
                assert_eq!(outer.rank(), paired.rank() + 1);
                test_support::assert_port_kept_beside_renamed_pair(
                    &outer,
                    rep().slot(AbstractIndex::Normal(11)),
                );
            }
        }
    }

    #[test]
    fn canonical_named_pairing_checks_representation_dimension_and_uniqueness() {
        test_support::test_initialize();
        let color = ColorFundamental {}.new_rep(3).cast::<LibraryRep>();
        let slot = color.slot(PartialIndex::Explicit(AbstractIndex::Normal(51)));
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("canonical_matching_left"),
            &[slot],
            &[slot],
        );
        for (other, expected_dimension) in [(color.dual(), 4), (color, 3)] {
            let other = Representation {
                dim: Dimension::Concrete(expected_dimension),
                ..other
            }
            .slot(slot.aind);
            let right = partial_tensor(
                SPENSO_TAG.tensor_symbol("canonical_matching_right"),
                &[other],
                &[other],
            );
            assert!(matches!(left.product_plan(&right), Ok(ProductPlan::Outer)));
            assert_eq!(left.try_mul(&right).unwrap().rank(), 2);
            assert!(matches!(
                left.contract_ports(&right, &[PortPair { left: 0, right: 0 }]),
                Err(TensorCompositionError::IncompatiblePorts { .. })
            ));
        }
        let partner = color.dual().slot(slot.aind);
        let repeated = SymbolicTensor::new(
            Atom::Zero,
            PartialStructure::from_logical_slots([slot, slot]),
        )
        .unwrap();
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("canonical_matching_partner"),
            &[partner],
            &[partner],
        );
        assert!(matches!(
            repeated.product_plan(&right),
            Err(TensorCompositionError::Ambiguous(_))
        ));
    }

    #[test]
    fn named_pairs_take_precedence_over_open_ports_and_matrix_channels() {
        let a = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(101)));
        let b = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(102)));
        let c = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(103)));
        let open = rep().slot(PartialIndex::open(0));
        for (left_ports, right_ports) in [
            (vec![a, open], vec![a, b]),
            (vec![a, open, c], vec![a, b, c]),
        ] {
            let left = partial_tensor(
                SPENSO_TAG.tensor_symbol("named_priority_left"),
                &left_ports,
                &left_ports,
            );
            let right = partial_tensor(
                SPENSO_TAG.tensor_symbol("named_priority_right"),
                &right_ports,
                &right_ports,
            );
            let result = left.try_mul(&right).unwrap();
            assert!(result.is_scalar());
            assert!(
                result
                    .expression
                    .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
                    .unwrap()
                    .graph
                    .dangling_indices()
                    .is_empty()
            );
        }
    }

    #[test]
    fn overlapping_candidates_with_a_unique_maximum_matching_are_not_ambiguous() {
        let a = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(111)));
        let b = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(112)));
        let c = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(113)));
        let open = rep().slot(PartialIndex::open(0));
        let left_ports = [a, open, c];
        let right_ports = [b, open, c];
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("unique_maximum_left"),
            &left_ports,
            &left_ports,
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("unique_maximum_right"),
            &right_ports,
            &right_ports,
        );
        let result = left.try_mul(&right).unwrap();
        assert!(result.is_scalar());
        assert!(
            result
                .expression
                .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
                .unwrap()
                .graph
                .dangling_indices()
                .is_empty()
        );
    }

    #[test]
    fn unresolved_pairs_take_precedence_over_unmatched_named_ports() {
        let named = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(114)));
        let open = rep().slot(PartialIndex::open(0));
        let vector = partial_tensor(
            SPENSO_TAG.tensor_symbol("preferred_unresolved_vector"),
            &[open],
            &[open],
        );
        for ports in [[named, open], [open, named]] {
            let matrix = partial_tensor(
                SPENSO_TAG.tensor_symbol("preferred_unresolved_matrix"),
                &ports,
                &ports,
            );
            let open_position = ports.iter().position(|port| *port == open).unwrap();
            for (left, right, expected) in [
                (
                    &vector,
                    &matrix,
                    PortPair {
                        left: 0,
                        right: open_position,
                    },
                ),
                (
                    &matrix,
                    &vector,
                    PortPair {
                        left: open_position,
                        right: 0,
                    },
                ),
            ] {
                assert!(matches!(
                    left.product_plan(right),
                    Ok(ProductPlan::Contract(pairs)) if pairs == [expected]
                ));
                let result = left.try_mul(right).unwrap();
                assert_eq!(result.structure.logical_slots(), vec![named]);
                assert_eq!(
                    result
                        .expression
                        .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
                        .unwrap()
                        .graph
                        .dangling_indices()
                        .len(),
                    1
                );
            }
        }
    }

    #[test]
    fn unresolved_preference_preserves_ambiguity_between_open_partners() {
        let named = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(115)));
        let open = rep().slot(PartialIndex::open(0));
        let vector = partial_tensor(
            SPENSO_TAG.tensor_symbol("equally_preferred_vector"),
            &[open],
            &[open],
        );
        let ports = [named, open, rep().slot(PartialIndex::open(1))];
        let tensor = partial_tensor(
            SPENSO_TAG.tensor_symbol("equally_preferred_tensor"),
            &ports,
            &ports,
        );
        for (left, right) in [(&vector, &tensor), (&tensor, &vector)] {
            assert!(matches!(
                left.try_mul(right),
                Err(TensorInferenceError::Composition(
                    TensorCompositionError::Ambiguous(_)
                ))
            ));
        }
    }

    #[test]
    fn unresolved_pairing_matches_exhaustive_rank_three_plans() {
        fn enumerate(
            position: usize,
            candidates: &[PortPair],
            pairs: &mut Vec<PortPair>,
            plans: &mut Vec<Vec<PortPair>>,
        ) {
            if position == 3 {
                plans.push(pairs.clone());
                return;
            }
            enumerate(position + 1, candidates, pairs, plans);
            for &pair in candidates.iter().filter(|pair| pair.left == position) {
                if pairs.iter().any(|existing| existing.right == pair.right) {
                    continue;
                }
                pairs.push(pair);
                enumerate(position + 1, candidates, pairs, plans);
                pairs.pop();
            }
        }

        let ports = |mask, offset| {
            (0..3)
                .map(|position| {
                    let index = if mask & (1 << position) != 0 {
                        PartialIndex::open(position)
                    } else {
                        PartialIndex::Explicit(AbstractIndex::Normal(position + offset))
                    };
                    rep().slot(index)
                })
                .collect::<Vec<_>>()
        };
        for left_mask in 0..8 {
            for right_mask in 0..8 {
                for offset in [0, 3] {
                    let left_ports = ports(left_mask, 0);
                    let right_ports = ports(right_mask, offset);
                    let left = partial_tensor(
                        SPENSO_TAG.tensor_symbol("exhaustive_preference_left"),
                        &left_ports,
                        &left_ports,
                    );
                    let right = partial_tensor(
                        SPENSO_TAG.tensor_symbol("exhaustive_preference_right"),
                        &right_ports,
                        &right_ports,
                    );
                    let candidates = compatible_pairs(&left.structure, &right.structure);
                    let named = candidates
                        .iter()
                        .filter(|pair| {
                            matches!(
                                (left_ports[pair.left].aind, right_ports[pair.right].aind),
                                (PartialIndex::Explicit(_), PartialIndex::Explicit(_))
                            )
                        })
                        .collect::<Vec<_>>();
                    let mut plans = Vec::new();
                    enumerate(0, &candidates, &mut Vec::new(), &mut plans);
                    plans.retain(|plan| named.iter().all(|pair| plan.contains(pair)));
                    let score = |pairs: &[PortPair]| {
                        (
                            pairs.len(),
                            pairs
                                .iter()
                                .filter(|pair| {
                                    matches!(
                                        (left_ports[pair.left].aind, right_ports[pair.right].aind),
                                        (PartialIndex::Open(_), PartialIndex::Open(_))
                                    )
                                })
                                .count(),
                        )
                    };
                    let best = plans.iter().map(|plan| score(plan)).max().unwrap();
                    let preferred = plans
                        .iter()
                        .filter(|plan| score(plan) == best)
                        .collect::<Vec<_>>();
                    match left.product_plan(&right) {
                        Err(TensorCompositionError::Ambiguous(_)) => assert!(preferred.len() > 1),
                        Ok(ProductPlan::Outer) => assert_eq!(best, (0, 0)),
                        Ok(ProductPlan::Contract(actual)) => {
                            assert_eq!(preferred.len(), 1);
                            assert_eq!(actual.len(), preferred[0].len());
                            assert!(actual.iter().all(|pair| preferred[0].contains(pair)));
                        }
                        plan => panic!("unexpected plan {plan:?}"),
                    }
                }
            }
        }
    }

    #[test]
    fn distinct_representations_determine_multiple_open_contractions() {
        let reps = [
            rep(),
            Minkowski {}.new_rep(4).cast(),
            ColorAdjoint {}.new_rep(8).cast(),
        ];
        let left = tensor("unique_open_left", &reps);
        let right = tensor("unique_open_right", &[reps[2], reps[0], reps[1]]);
        let result = (left * &right).unwrap();
        assert!(result.is_scalar());
        assert!(
            result
                .expression
                .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
                .unwrap()
                .graph
                .dangling_indices()
                .is_empty()
        );
    }

    #[test]
    fn equally_large_open_matchings_remain_ambiguous_after_named_contraction() {
        let ports = [
            rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(121))),
            rep().slot(PartialIndex::open(0)),
            rep().slot(PartialIndex::open(1)),
        ];
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("ambiguous_open_left"),
            &ports,
            &ports,
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("ambiguous_open_right"),
            &ports,
            &ports,
        );
        assert!(matches!(
            &left * right,
            Err(TensorInferenceError::Composition(TensorCompositionError::Ambiguous(pairs)))
                if pairs.len() == 4
        ));
    }

    #[test]
    fn matrix_multiplication_keeps_open_spectators() {
        let reps = [rep(), rep(), Minkowski {}.new_rep(4).cast()];
        let left = tensor("open_spectator_matrix_left", &reps);
        let right = tensor("open_spectator_matrix_right", &reps);
        let result = (left * right).unwrap();
        assert_eq!(result.rank(), 4);
        assert!(
            matches!(result.expression.as_view(), AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.chain)
        );
    }

    #[test]
    fn automatic_dot_requires_tagged_vector_heads() {
        let port = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(68101)));
        let tagged = vector("automatic_dot_tagged", port);
        let other_tagged = vector("automatic_dot_other_tagged", port);
        let untagged = partial_tensor(
            SPENSO_TAG.tensor_symbol("automatic_dot_untagged"),
            &[port],
            &[port],
        );
        let other_untagged = partial_tensor(
            SPENSO_TAG.tensor_symbol("automatic_dot_other_untagged"),
            &[port],
            &[port],
        );
        for (left, right, uses_dot) in [
            (&tagged, &other_tagged, true),
            (&tagged, &untagged, false),
            (&untagged, &tagged, false),
            (&untagged, &other_untagged, false),
        ] {
            let result = left.try_mul(right).unwrap();
            assert!(result.is_scalar());
            assert_eq!(result.expression.contains_symbol(SPENSO_TAG.dot), uses_dot);
            let network = result
                .expression
                .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
                .unwrap();
            assert!(network.state.is_scalar());
            assert!(network.graph.dangling_indices().is_empty());
            let explicit = left.dot(right).unwrap();
            assert!(explicit.expression.contains_symbol(SPENSO_TAG.dot));
            let network = explicit
                .expression
                .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
                .unwrap();
            assert!(network.state.is_scalar());
        }
    }

    #[test]
    fn metric_vector_multiplication_orders_keep_schoonschip_operands() {
        let rep: Representation<LibraryRep> = crate::test_support::test_initialize().mink4.cast();
        let mu = rep.slot(PartialIndex::Explicit(AbstractIndex::Normal(68102)));
        let nu = rep.slot(PartialIndex::Explicit(AbstractIndex::Normal(68103)));
        let p = vector("metric_order_tagged_p", mu);
        let q = vector("metric_order_tagged_q", nu);
        let metric = SymbolicTensor::infer(spenso::g!(port_atom(mu), port_atom(nu))).unwrap();
        let compact_vector = |value: &SymbolicTensor<PartialStructure>| {
            rewrite_interface_parts(value, &HashMap::from([(0, rep.to_symbolic([]))]), None)
                .unwrap()
                .0
        };
        let expected = spenso::g!(compact_vector(&p), compact_vector(&q));
        let factors = [&metric, &p, &q];
        let mut common = None;
        for [a, b, c] in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            let product = factors[a]
                .try_mul(factors[b])
                .unwrap()
                .try_mul(factors[c])
                .unwrap();
            assert!(product.is_scalar());
            assert!(!product.expression.contains_symbol(SPENSO_TAG.dot));
            if let Some(common) = &common {
                assert_eq!(&product, common);
            } else {
                common = Some(product.clone());
            }
            for metrics in [false, true] {
                let settings = crate::tensor::ContractSettings {
                    metrics,
                    ..Default::default()
                };
                let result = product.contract(settings).unwrap();
                assert_eq!(result.expression, expected);
                assert!(result.is_scalar());
                assert_eq!(result.contract(settings).unwrap(), result);
            }
        }
    }

    #[test]
    fn rank_one_product_uses_dot() {
        let left = vector("rank_one_product_left", rep().slot(PartialIndex::open(0)));
        let right = vector("rank_one_product_right", rep().slot(PartialIndex::open(0)));
        let result = left.try_mul(&right).unwrap();

        assert!(result.is_scalar());
        assert!(
            matches!(result.expression.as_view(), AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.dot)
        );
    }

    #[test]
    fn explicit_rank_one_contraction_keeps_compact_dot_syntax() {
        let index = AbstractIndex::Normal(7);
        let port = rep().slot(PartialIndex::Explicit(index));
        let left_symbol = SPENSO_TAG.rank_one_tensor_symbol("explicit_dot_left");
        let right_symbol = SPENSO_TAG.rank_one_tensor_symbol("explicit_dot_right");
        let left = partial_tensor(left_symbol, &[port], &[port]);
        let right = partial_tensor(right_symbol, &[port], &[port]);
        let result =
            SymbolicTensor::contract_ports(&left, &right, &[PortPair { left: 0, right: 0 }])
                .unwrap();

        let AtomView::Fun(dot) = result.expression.as_view() else {
            panic!("expected a dot")
        };
        assert_eq!(dot.get_symbol(), SPENSO_TAG.dot);
        for operand in dot.iter() {
            let AtomView::Fun(vector) = operand else {
                panic!("expected a compact vector")
            };
            let argument = vector.iter().next().unwrap();
            assert!(Representation::<LibraryRep>::try_from(argument).is_ok());
            assert!(Slot::<LibraryRep, AbstractIndex>::try_from(argument).is_err());
        }

        let network = result
            .expression
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert!(network.state.is_scalar());
        assert!(network.graph.dangling_indices().is_empty());
    }

    #[test]
    fn dual_rank_one_dot_materializes_with_opposite_orientations() {
        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let dual = base.dual();
        let left = vector("dual_dot_left", base.slot(PartialIndex::open(0)));
        let right = vector("dual_dot_right", dual.slot(PartialIndex::open(0)));
        let result = left.try_mul(&right).unwrap();

        assert!(
            matches!(result.expression.as_view(), AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.dot)
        );
        let network = result
            .expression
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert!(
            network.state.is_scalar(),
            "state {:?}, dangling {:?}",
            network.state,
            network.graph.dangling_indices()
        );
        assert!(network.graph.dangling_indices().is_empty());
    }

    #[test]
    fn matrix_products_flatten_chains() {
        let first = tensor("first", &[rep(), rep()]);
        let second = tensor("second", &[rep(), rep()]);
        let third = tensor("third", &[rep(), rep()]);
        let chain = first.try_mul(&second).unwrap();
        let chain = chain.try_mul(&third).unwrap();

        let AtomView::Fun(fun) = chain.expression.as_view() else {
            panic!("expected a chain")
        };
        assert_eq!(fun.get_symbol(), SPENSO_TAG.chain);
        assert_eq!(fun.get_nargs(), 5);
        assert_eq!(chain.rank(), 2);
    }

    #[test]
    fn selected_channel_roles_continue_through_zero_scaling_and_cancellation() {
        test_support::test_initialize();
        let representation = Minkowski {}.new_rep(4).cast::<LibraryRep>();
        let endpoint =
            |index| representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(index)));
        let spectator = |index| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(index)));
        let leaf = |name, input, output, index| {
            let ports = [endpoint(input), endpoint(output), spectator(index)];
            SymbolicTensor::from_declared_parts(
                FunctionBuilder::new(SPENSO_TAG.tensor_symbol(name))
                    .add_args(ports.map(port_atom))
                    .finish(),
                PartialStructure::from_logical_slots(ports),
            )
            .unwrap()
        };
        let source = leaf("selected_zero_first", 90, 30, 7)
            .chain_form(MatrixChannel {
                input: 0,
                output: 1,
            })
            .unwrap();
        let selected = MatrixChannel {
            input: 0,
            output: 1,
        }
        .remap_output(endpoint(90), endpoint(30), &source.structure)
        .unwrap();
        assert_eq!(
            selected,
            MatrixChannel {
                input: 2,
                output: 1
            }
        );
        let scalar_zero = SymbolicTensor::infer(Atom::Zero).unwrap();
        let next = leaf("selected_zero_next", 30, 10, 11);
        for zero in [
            source.try_mul(&scalar_zero).unwrap(),
            source.try_sub(&source).unwrap(),
        ] {
            assert!(zero.is_zero());
            assert_eq!(
                zero.matrix_channel(),
                Some(MatrixChannel {
                    input: 1,
                    output: 2
                })
            );
            assert!(matches!(
                zero.compose(
                    &next,
                    zero.matrix_channel().unwrap(),
                    MatrixChannel {
                        input: 0,
                        output: 1
                    }
                ),
                Err(TensorCompositionError::UnequalExplicitIndices { .. })
            ));
            let selected = selected
                .remap_output(endpoint(90), endpoint(30), &zero.structure)
                .unwrap();
            let restored = zero.try_add(&source).unwrap();
            assert_eq!(restored.expression, source.expression);
            assert_eq!(restored.matrix_channel(), Some(selected));
            let result = zero
                .compose(
                    &next,
                    selected,
                    MatrixChannel {
                        input: 0,
                        output: 1,
                    },
                )
                .unwrap();
            assert!(result.is_zero());
            assert_eq!(
                result.structure.logical_slots(),
                [spectator(7), spectator(11), endpoint(10), endpoint(90)]
            );
            assert_eq!(
                MatrixChannel {
                    input: 0,
                    output: 1
                }
                .remap_output(endpoint(90), endpoint(10), &result.structure)
                .unwrap(),
                MatrixChannel {
                    input: 3,
                    output: 2
                },
            );
            // The composed endpoint died with the zero payload.
            assert_eq!(
                result
                    .live_index_counts()
                    .unwrap()
                    .count(representation.slot(AbstractIndex::Normal(30))),
                0
            );
        }
    }

    #[test]
    fn selected_zero_closure_removes_only_endpoints_and_retires_their_history() {
        test_support::test_initialize();
        let representation = Minkowski {}.new_rep(4).cast::<LibraryRep>();
        let endpoint =
            |index| representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(index)));
        let spectator = |index| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(index)));
        let left_ports = [endpoint(90), endpoint(50), spectator(7)];
        let right_ports = [endpoint(50), endpoint(90), spectator(11)];
        let leaf = |head, ports: [PartialSlot; 3]| {
            SymbolicTensor::from_declared_parts(
                FunctionBuilder::new(head)
                    .add_args(ports.map(port_atom))
                    .finish(),
                PartialStructure::from_logical_slots(ports),
            )
            .unwrap()
        };
        let left = leaf(tensor_symbol!("selected_closure_left"), left_ports);
        let right = leaf(tensor_symbol!("selected_closure_right"), right_ports);
        let normalizing = leaf(
            tensor_symbol!(
                "selected_closure_normalizer",
                norm = |node, out| {
                    if let AtomView::Fun(function) = node
                && function.iter().any(|argument| matches!(argument, AtomView::Var(variable) if variable.get_symbol() == SPENSO_TAG.chain_in))
            {
                **out = Atom::Zero;
            }
                }
            ),
            left_ports,
        );
        assert!(!normalizing.is_zero());
        let selected = MatrixChannel {
            input: 0,
            output: 1,
        };
        let zero_left = left.try_sub(&left).unwrap();
        let zero_right = right.try_sub(&right).unwrap();
        for (first, second) in [
            (&zero_left, &right),
            (&left, &zero_right),
            (&normalizing, &right),
        ] {
            let left_channel = selected
                .remap_output(endpoint(90), endpoint(50), &first.structure)
                .unwrap();
            let right_channel = selected
                .remap_output(endpoint(50), endpoint(90), &second.structure)
                .unwrap();
            let result = first.compose(second, left_channel, right_channel).unwrap();
            assert!(result.is_zero());
            assert_eq!(
                result.structure.logical_slots(),
                [spectator(7), spectator(11)]
            );
            // Closed endpoints die with the zero payload, so a later use of
            // either index is a fresh nominal port.
            for index in [50, 90] {
                assert_eq!(
                    result
                        .live_index_counts()
                        .unwrap()
                        .count(representation.slot(AbstractIndex::Normal(index))),
                    0
                );
                let probe = SymbolicTensor::infer(
                    FunctionBuilder::new(tensor_symbol!("selected_closure_probe"))
                        .add_arg(port_atom(endpoint(index)))
                        .finish(),
                )
                .unwrap();
                let ranked = result.try_mul(&probe).unwrap();
                assert!(ranked.is_zero());
                assert_eq!(ranked.rank(), 3);
                assert!(ranked.structure.logical_slots().contains(&endpoint(index)));
            }
        }
        let repeated = SymbolicTensor::composite_interface([endpoint(90), endpoint(90)]);
        assert_eq!(
            selected
                .remap_output(endpoint(90), endpoint(90), &repeated)
                .unwrap(),
            selected
        );
        let positional = PartialStructure::from_logical_slots([
            representation.slot(PartialIndex::open(7)),
            representation.slot(PartialIndex::open(9)),
        ]);
        assert_eq!(
            selected
                .remap_output(
                    representation.slot(PartialIndex::open(7)),
                    representation.slot(PartialIndex::open(9)),
                    &positional
                )
                .unwrap(),
            selected,
        );
    }

    #[test]
    fn named_chain_roles_survive_spectators_and_reversed_canonical_endpoint_positions() {
        test_support::test_initialize();
        let minkowski = Minkowski {}.new_rep(4).cast::<LibraryRep>();
        let endpoint = |index| minkowski.slot(PartialIndex::Explicit(AbstractIndex::Normal(index)));
        let spectator = |index| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(index)));
        let leaf = |name, input, output, index| {
            let ports = [endpoint(input), endpoint(output), spectator(index)];
            SymbolicTensor::from_declared_parts(
                FunctionBuilder::new(SPENSO_TAG.tensor_symbol(name))
                    .add_args(ports.map(port_atom))
                    .finish(),
                PartialStructure::from_logical_slots(ports),
            )
            .unwrap()
        };
        let first = leaf("canonical_chain_roles_first", 90, 50, 7);
        let second = leaf("canonical_chain_roles_second", 50, 30, 11);
        let third = leaf("canonical_chain_roles_third", 30, 10, 13);
        let source_channel = MatrixChannel {
            input: 0,
            output: 1,
        };
        let chain = first
            .compose(&second, source_channel, source_channel)
            .unwrap();
        assert_eq!(
            chain.structure.logical_slots(),
            [spectator(7), spectator(11), endpoint(30), endpoint(90)],
        );
        let current = MatrixChannel {
            input: 3,
            output: 2,
        };
        assert_eq!(chain.matrix_channel(), Some(current));
        assert!(root_chain_channel_is_live(&chain, current));
        assert_eq!(
            chain.expression,
            SPENSO_TAG.chain(
                port_atom(endpoint(90)),
                port_atom(endpoint(30)),
                [
                    channel_factor(&first, source_channel).unwrap().0,
                    channel_factor(&second, source_channel).unwrap().0
                ],
            ),
        );
        let extended = chain.compose(&third, current, source_channel).unwrap();
        let current = MatrixChannel {
            input: 4,
            output: 3,
        };
        assert_eq!(extended.matrix_channel(), Some(current));
        assert_eq!(extended.chain_factors(current).unwrap().len(), 3);
        assert_eq!(
            extended.structure.logical_slots(),
            [
                spectator(7),
                spectator(11),
                spectator(13),
                endpoint(10),
                endpoint(90)
            ],
        );
        let closed = extended
            .reindex_interface_ports(&HashMap::from([(
                current.output,
                AbstractIndex::Normal(90),
            )]))
            .unwrap();
        let closed_channel = closed.matrix_channel().unwrap();
        assert_ne!(closed_channel.input, closed_channel.output);
        assert!(root_chain_channel_is_live(&closed, closed_channel));
        let traced = closed.trace_ports(closed_channel).unwrap();
        let normalized = closed.normalize_closed_root_chain().unwrap();
        assert!(traced.same_value(&normalized));
        assert_eq!(
            traced.structure.logical_slots(),
            [spectator(7), spectator(11), spectator(13)],
        );
        // The traced chain writes no endpoint, so `90` is free for a probe.
        assert_eq!(
            traced
                .live_index_counts()
                .unwrap()
                .count(minkowski.slot(AbstractIndex::Normal(90))),
            0,
        );
        let probe = SymbolicTensor::infer(
            FunctionBuilder::new(tensor_symbol!("canonical_chain_roles_probe"))
                .add_arg(port_atom(endpoint(90)))
                .finish(),
        )
        .unwrap();
        assert_eq!(traced.try_mul(&probe).unwrap().rank(), traced.rank() + 1);
    }

    #[test]
    fn scalar_chain_wrappers_compose_and_trace_but_broadcasts_remain_scoped() {
        let first = tensor("wrapped_chain_first", &[rep(), rep()]);
        let second = tensor("wrapped_chain_second", &[rep(), rep()]);
        let third = tensor("wrapped_chain_third", &[rep(), rep()]);
        let chain = first.try_mul(&second).unwrap();
        let scalar = Atom::var(symbolica::symbol!("wrapped_chain_scalar"));
        let broadcast = FunctionBuilder::new(spenso::broadcast_symbol!("wrapped_chain_broadcast"))
            .add_arg(&chain.expression)
            .finish();

        for (atom, can_extend) in [
            (scalar.clone() * chain.expression.as_ref(), true),
            (broadcast, false),
        ] {
            let wrapped = SymbolicTensor::new(atom, chain.structure.clone()).unwrap();
            assert_eq!(
                SymbolicTensor::matrix_channel(&wrapped),
                Some(MatrixChannel {
                    input: 0,
                    output: 1,
                })
            );

            let product = wrapped.try_mul(&third);
            let traced = SymbolicTensor::trace_unique(&wrapped);
            if can_extend {
                let expected = chain.try_mul(&third).unwrap();
                assert_eq!(
                    product.unwrap().expression,
                    scalar.clone() * expected.expression
                );
                let expected = SymbolicTensor::trace_unique(&chain).unwrap();
                assert_eq!(
                    traced.unwrap().expression,
                    scalar.clone() * expected.expression
                );
            } else {
                assert!(matches!(
                    product,
                    Err(TensorInferenceError::Composition(
                        TensorCompositionError::NestedChainLike
                    ))
                ));
                assert!(matches!(
                    traced,
                    Err(TensorCompositionError::NestedChainLike)
                ));
            }
        }
    }

    #[test]
    fn contracted_chain_endpoints_are_not_treated_as_the_public_channel() {
        let channel = rep();
        let endpoint = channel
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(61))
            .to_atom();
        let spectators = [
            ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4)),
            ColorAdjoint {}.new_rep(8).cast(),
            Bispinor {}.new_rep(4).cast(),
        ];
        let factor = spectators.iter().fold(
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol("closed_chain_spectators"))
                .add_arg(Atom::var(SPENSO_TAG.chain_in))
                .add_arg(Atom::var(SPENSO_TAG.chain_out)),
            |builder, representation| builder.add_arg(representation.to_symbolic([])),
        );
        let value = SymbolicTensor::new(
            SPENSO_TAG.chain(&endpoint, &endpoint, [factor.finish()]),
            PartialStructure::from_logical_slots(spectators.into_iter().enumerate().map(
                |(position, representation)| representation.slot(PartialIndex::open(position)),
            )),
        )
        .unwrap();

        assert_eq!(SymbolicTensor::matrix_channel(&value), None);
    }

    #[test]
    fn matrix_composition_contracts_equal_explicit_spectators() {
        let channel = rep();
        let spectator = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let index = AbstractIndex::Normal(47);
        let left_ports = [
            channel.slot(PartialIndex::open(0)),
            channel.slot(PartialIndex::open(1)),
            spectator.slot(PartialIndex::Explicit(index)),
        ];
        let right_ports = [
            channel.slot(PartialIndex::open(0)),
            channel.slot(PartialIndex::open(1)),
            spectator.slot(PartialIndex::Explicit(index)),
        ];
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("explicit_spectator_left"),
            &left_ports,
            &left_ports,
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("explicit_spectator_right"),
            &right_ports,
            &right_ports,
        );

        let result = left.try_mul(&right).unwrap();

        assert_eq!(result.rank(), 2);
        assert!(
            matches!(result.expression.as_view(), AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.chain)
        );
        let materialized = SymbolicTensor::materialize_interface_ports(
            &result,
            &HashMap::from([
                (0, AbstractIndex::Normal(61)),
                (1, AbstractIndex::Normal(67)),
            ]),
        )
        .unwrap();
        let network = materialized
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert_eq!(network.graph.dangling_indices().len(), 2);
    }

    #[test]
    fn explicit_contraction_contracts_equal_explicit_spectators() {
        let channel = rep();
        let spectator = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let index = AbstractIndex::Normal(51);
        let left_ports = [
            channel.slot(PartialIndex::open(0)),
            spectator.slot(PartialIndex::Explicit(index)),
        ];
        let right_ports = [
            channel.slot(PartialIndex::open(0)),
            spectator.slot(PartialIndex::Explicit(index)),
        ];
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("explicit_contract_spectator_left"),
            &left_ports,
            &left_ports,
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("explicit_contract_spectator_right"),
            &right_ports,
            &right_ports,
        );

        let result =
            SymbolicTensor::contract_ports(&left, &right, &[PortPair { left: 0, right: 0 }])
                .unwrap();

        assert!(result.is_scalar());
        let network = result
            .expression
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert!(network.graph.dangling_indices().is_empty());
    }

    #[test]
    fn matrix_composition_rejects_ambiguous_explicit_spectators() {
        let channel = rep();
        let spectator = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let index = AbstractIndex::Normal(53);
        let left_ports = [
            channel.slot(PartialIndex::open(0)),
            channel.slot(PartialIndex::open(1)),
            spectator.slot(PartialIndex::Explicit(index)),
            spectator.slot(PartialIndex::Explicit(index)),
        ];
        let right_ports = [
            channel.slot(PartialIndex::open(0)),
            channel.slot(PartialIndex::open(1)),
            spectator.slot(PartialIndex::Explicit(index)),
        ];
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("ambiguous_spectator_left"),
            &left_ports,
            &left_ports,
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("ambiguous_spectator_right"),
            &right_ports,
            &right_ports,
        );

        assert!(matches!(
            SymbolicTensor::compose(
                &left,
                &right,
                MatrixChannel {
                    input: 0,
                    output: 1,
                },
                MatrixChannel {
                    input: 0,
                    output: 1,
                },
            ),
            Err(TensorCompositionError::Ambiguous(candidates)) if candidates.len() == 2
        ));
    }

    #[test]
    fn multiple_compatible_spectators_are_ambiguous() {
        let left = tensor("ambiguous_spectator_left", &[rep(), rep(), rep()]);
        let right = tensor("ambiguous_spectator_right", &[rep()]);
        let error = left.try_mul(&right).unwrap_err();

        assert!(matches!(
            error,
            TensorInferenceError::Composition(TensorCompositionError::Ambiguous(candidates))
                if candidates.len() == 3
        ));
    }

    #[test]
    fn outer_materialization_uses_logical_operand_order() {
        let q = tensor("z_outer_q", &[rep()]);
        let p = tensor("a_outer_p", &[rep()]);
        let product = q.outer(&p).unwrap();
        let indexed = SymbolicTensor::materialize_interface_ports(
            &product,
            &HashMap::from([(0, AbstractIndex::Normal(17))]),
        )
        .unwrap();
        let q_symbol = SPENSO_TAG.tensor_symbol("z_outer_q");
        let p_symbol = SPENSO_TAG.tensor_symbol("a_outer_p");
        let factors = match indexed.as_view() {
            AtomView::Fun(product) if product.get_symbol() == SPENSO_TAG.bracket => {
                product.iter().collect::<Vec<_>>()
            }
            AtomView::Mul(product) => product.iter().collect(),
            _ => panic!("expected a tensor product"),
        };
        let mut q_is_indexed = false;
        let mut p_is_open = false;
        for factor in factors {
            let AtomView::Fun(fun) = factor else {
                continue;
            };
            let argument = fun.iter().next().unwrap();
            if fun.get_symbol() == q_symbol {
                q_is_indexed = Slot::<LibraryRep, AbstractIndex>::try_from(argument).is_ok();
            } else if fun.get_symbol() == p_symbol {
                p_is_open = Representation::<LibraryRep>::try_from(argument).is_ok()
                    && Slot::<LibraryRep, AbstractIndex>::try_from(argument).is_err();
            }
        }
        assert!(q_is_indexed && p_is_open);
    }

    #[test]
    fn materialization_matches_logical_ports_in_canonical_atom_order() {
        let euc = rep();
        let mink = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let euc_port = euc.slot(PartialIndex::open(0));
        let mink_port = mink.slot(PartialIndex::open(1));
        let value = partial_tensor(
            SPENSO_TAG.tensor_symbol("canonical_port_order"),
            &[euc_port, mink_port],
            &[mink_port, euc_port],
        );
        let indexed = SymbolicTensor::materialize_interface_ports(
            &value,
            &HashMap::from([(0, AbstractIndex::Normal(19))]),
        )
        .unwrap();

        let AtomView::Fun(tensor) = indexed.as_view() else {
            panic!("expected a tensor")
        };
        let args = tensor.iter().collect::<Vec<_>>();
        assert_eq!(
            Representation::<LibraryRep>::try_from(args[0]).unwrap(),
            euc
        );
        assert_eq!(
            Slot::<LibraryRep, AbstractIndex>::try_from(args[1]).unwrap(),
            mink.slot(AbstractIndex::Normal(19))
        );
    }

    #[test]
    fn materialization_does_not_rewrite_tensor_scalar_metadata() {
        let representation = rep();
        let port = representation.slot(PartialIndex::open(0));
        let metadata =
            FunctionBuilder::new(symbolica::symbol!("composition_scalar_metadata"; Scalar))
                .add_arg(representation.to_symbolic([]))
                .finish();
        let atom = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("tensor_with_scalar_metadata"))
            .add_arg(metadata)
            .add_arg(representation.to_symbolic([]))
            .finish();
        let value =
            SymbolicTensor::new(atom, PartialStructure::from_logical_slots([port])).unwrap();

        let indexed = SymbolicTensor::materialize_interface_ports(
            &value,
            &HashMap::from([(0, AbstractIndex::Normal(21))]),
        )
        .unwrap();
        let AtomView::Fun(tensor) = indexed.as_view() else {
            panic!("expected a tensor")
        };
        let arguments = tensor.iter().collect::<Vec<_>>();
        let AtomView::Fun(metadata) = arguments[0] else {
            panic!("expected scalar metadata")
        };

        assert!(Representation::<LibraryRep>::try_from(metadata.iter().next().unwrap()).is_ok());
        assert_eq!(
            Slot::<LibraryRep, AbstractIndex>::try_from(arguments[1]).unwrap(),
            representation.slot(AbstractIndex::Normal(21))
        );
    }

    #[test]
    fn registered_and_imported_projectors_relabel_nested_ports() {
        let a = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(191)));
        let b = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(192)));
        let head = SPENSO_TAG.tensor_symbol("classifier_projector_operand");
        let leaf = partial_tensor(head, &[a], &[a]);
        let renamed = partial_tensor(head, &[b], &[b]);
        for projector in [*shadowing::SYM, *shadowing::ANTISYM, *shadowing::CYCLIC] {
            let expression = projector.call(&leaf.expression);
            let mut bytes = Vec::new();
            expression.export(&mut bytes).unwrap();
            let imported = Atom::import(&mut bytes.as_slice(), None).unwrap();
            assert_eq!(imported, expression);
            for expression in [expression, imported] {
                let value = SymbolicTensor::<PartialStructure>::infer(expression).unwrap();
                let result = value
                    .reindex_interface_ports(&HashMap::from([(0, AbstractIndex::Normal(192))]))
                    .unwrap();
                assert_eq!(result.expression, projector.call(&renamed.expression));
                assert_eq!(result.structure.logical_slots(), vec![b]);
            }
        }
    }

    #[test]
    fn attributed_tensor_leaves_relabel_only_declared_ports() {
        let a = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(193)));
        let b = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(194)));
        let metadata = Atom::var(symbolica::symbol!("classifier_metadata"));
        let heads = [
            SPENSO_TAG.tensor_symbol("classifier_plain_tensor"),
            symbolica::symbol!("classifier_symmetric_tensor"; Symmetric; tags = [&SPENSO_TAG.tensor]),
            symbolica::symbol!("classifier_antisymmetric_tensor"; Antisymmetric; tags = [&SPENSO_TAG.tensor]),
            symbolica::symbol!("classifier_cyclic_tensor"; Cyclesymmetric; tags = [&SPENSO_TAG.tensor]),
        ];
        for head in heads {
            // Matching a projector's attribute does not make this a projector.
            assert!(is_tensor_leaf_head(head));
            let expression = head.call((&metadata, port_atom(a)));
            let value = SymbolicTensor::<PartialStructure>::infer(expression).unwrap();
            let result = value
                .reindex_interface_ports(&HashMap::from([(0, AbstractIndex::Normal(194))]))
                .unwrap();
            assert_eq!(result.expression, head.call((&metadata, port_atom(b))));
            assert_eq!(result.structure.logical_slots(), vec![b]);
        }
    }

    #[test]
    fn materialization_does_not_rewrite_scalar_factor_metadata() {
        let representation = rep();
        let port = representation.slot(PartialIndex::open(0));
        let metadata_symbol = symbolica::symbol!("composition_external_scalar_metadata"; Scalar);
        let tensor_symbol = SPENSO_TAG.tensor_symbol("tensor_beside_scalar_metadata");
        let metadata = FunctionBuilder::new(metadata_symbol)
            .add_arg(representation.to_symbolic([]))
            .finish();
        let tensor = FunctionBuilder::new(tensor_symbol)
            .add_arg(representation.to_symbolic([]))
            .finish();
        let value = SymbolicTensor::new(
            metadata * tensor,
            PartialStructure::from_logical_slots([port]),
        )
        .unwrap();

        let indexed = SymbolicTensor::materialize_interface_ports(
            &value,
            &HashMap::from([(0, AbstractIndex::Normal(22))]),
        )
        .unwrap();
        let AtomView::Mul(product) = indexed.as_view() else {
            panic!("expected a product")
        };
        let arguments = product
            .iter()
            .filter_map(|factor| {
                let AtomView::Fun(function) = factor else {
                    return None;
                };
                Some((function.get_symbol(), function.iter().next().unwrap()))
            })
            .collect::<HashMap<_, _>>();

        assert!(Representation::<LibraryRep>::try_from(arguments[&metadata_symbol]).is_ok());
        assert_eq!(
            Slot::<LibraryRep, AbstractIndex>::try_from(arguments[&tensor_symbol]).unwrap(),
            representation.slot(AbstractIndex::Normal(22))
        );
    }

    #[test]
    fn structured_zero_preserves_interface_metadata_through_tensor_operations() {
        let representation = rep();
        let vector_port = representation.slot(PartialIndex::open(0));
        let zero_vector = SymbolicTensor::new(
            Atom::Zero,
            PartialStructure::from_logical_slots([vector_port]),
        )
        .unwrap();
        let vector = tensor("structured_zero_vector_partner", &[representation]);

        assert!(
            SymbolicTensor::materialize_interface_ports(
                &zero_vector,
                &HashMap::from([(0, AbstractIndex::Normal(24))]),
            )
            .unwrap()
            .as_view()
            .is_zero()
        );
        let dotted = SymbolicTensor::contract_ports(
            &zero_vector,
            &vector,
            &[PortPair { left: 0, right: 0 }],
        )
        .unwrap();
        assert!(dotted.is_scalar());
        assert!(dotted.expression.as_view().is_zero());

        let outer_product = zero_vector.outer(&vector).unwrap();
        assert_eq!(outer_product.rank(), 2);
        assert!(outer_product.expression.as_view().is_zero());

        let matrix_ports = [
            representation.slot(PartialIndex::open(0)),
            representation.slot(PartialIndex::open(1)),
        ];
        let zero_matrix = SymbolicTensor::new(
            Atom::Zero,
            PartialStructure::from_logical_slots(matrix_ports),
        )
        .unwrap();
        let matrix = tensor("structured_zero_matrix_partner", &[representation; 2]);
        let composed = SymbolicTensor::compose(
            &zero_matrix,
            &matrix,
            MatrixChannel {
                input: 0,
                output: 1,
            },
            MatrixChannel {
                input: 0,
                output: 1,
            },
        )
        .unwrap();
        assert_eq!(composed.rank(), 2);
        assert!(composed.expression.as_view().is_zero());

        let traced = SymbolicTensor::trace_ports(
            &zero_matrix,
            MatrixChannel {
                input: 0,
                output: 1,
            },
        )
        .unwrap();
        assert!(traced.is_scalar());
        assert!(traced.expression.as_view().is_zero());
    }

    #[test]
    fn surviving_ports_skip_internal_contraction_dummies() {
        let left_symbol = SPENSO_TAG.tensor_symbol("dummy_skip_left");
        let right_symbol = SPENSO_TAG.tensor_symbol("dummy_skip_right");
        let ports = [
            rep().slot(PartialIndex::open(0)),
            rep().slot(PartialIndex::open(1)),
        ];
        let left = partial_tensor(left_symbol, &ports, &ports);
        let right = partial_tensor(right_symbol, &ports, &ports);
        let contracted =
            SymbolicTensor::contract_ports(&left, &right, &[PortPair { left: 0, right: 0 }])
                .unwrap();
        let indexed = SymbolicTensor::materialize_interface_ports(
            &contracted,
            &HashMap::from([(0, AbstractIndex::Normal(23))]),
        )
        .unwrap();

        let left_slots = factor_slots(&indexed, left_symbol);
        let right_slots = factor_slots(&indexed, right_symbol);
        assert_eq!(left_slots.len(), 2);
        assert_eq!(right_slots.len(), 1);
        assert_eq!(left_slots[0].aind(), right_slots[0].aind());
        assert_ne!(left_slots[0].aind(), AbstractIndex::Normal(23));
        assert_eq!(left_slots[1].aind(), AbstractIndex::Normal(23));
    }

    #[test]
    fn open_contractions_allocate_fresh_dummies() {
        let ports = [
            rep().slot(PartialIndex::open(0)),
            rep().slot(PartialIndex::open(1)),
        ];
        let left_symbol = SPENSO_TAG.tensor_symbol("fresh_dummy_left");
        let right_symbol = SPENSO_TAG.tensor_symbol("fresh_dummy_right");
        let left = partial_tensor(left_symbol, &ports, &ports);
        let right = partial_tensor(right_symbol, &ports, &ports);
        let first =
            SymbolicTensor::contract_ports(&left, &right, &[PortPair { left: 0, right: 0 }])
                .unwrap();
        let second =
            SymbolicTensor::contract_ports(&left, &right, &[PortPair { left: 0, right: 0 }])
                .unwrap();

        let first_dummy = factor_slots(&first.expression, left_symbol)[0].aind();
        let first_partner = factor_slots(&first.expression, right_symbol)[0].aind();
        let second_dummy = factor_slots(&second.expression, left_symbol)[0].aind();
        let second_partner = factor_slots(&second.expression, right_symbol)[0].aind();
        assert_eq!(first_dummy, first_partner);
        assert_eq!(second_dummy, second_partner);
        assert_ne!(first_dummy, second_dummy);
    }

    #[test]
    fn open_contraction_dummy_does_not_alias_an_explicit_dummy_symbol() {
        let next_dummy = match AbstractIndex::new_dummy() {
            AbstractIndex::Dummy(index) => AbstractIndex::Dummy(index + 1),
            _ => unreachable!(),
        };
        let explicit = AbstractIndex::try_from(next_dummy.to_atom().as_view()).unwrap();
        let open = rep().slot(PartialIndex::open(0));
        let spectator = rep().slot(PartialIndex::Explicit(explicit));
        let left_symbol = SPENSO_TAG.tensor_symbol("dummy_collision_left");
        let right_symbol = SPENSO_TAG.tensor_symbol("dummy_collision_right");
        let left = partial_tensor(left_symbol, &[open, spectator], &[open, spectator]);
        let right = partial_tensor(right_symbol, &[open], &[open]);

        let contracted =
            SymbolicTensor::contract_ports(&left, &right, &[PortPair { left: 0, right: 0 }])
                .unwrap();
        let left_slots = factor_slots(&contracted.expression, left_symbol);
        let right_slots = factor_slots(&contracted.expression, right_symbol);

        assert_eq!(left_slots[0].aind(), right_slots[0].aind());
        assert_ne!(left_slots[0].aind(), explicit);
        assert_eq!(left_slots[1].aind(), explicit);
    }

    #[test]
    fn explicit_indices_must_agree_before_contraction() {
        let left_port = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(3)));
        let right_port = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(4)));
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("unequal_explicit_left"),
            &[left_port],
            &[left_port],
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("unequal_explicit_right"),
            &[right_port],
            &[right_port],
        );

        assert!(matches!(
            SymbolicTensor::contract_ports(&left, &right, &[PortPair { left: 0, right: 0 }]),
            Err(TensorCompositionError::UnequalExplicitIndices { left: 0, right: 0 })
        ));
    }

    #[test]
    fn index_materialization_rejects_a_third_explicit_occurrence() {
        let representation = rep();
        let index = AbstractIndex::Normal(27);
        let open = representation.slot(PartialIndex::open(0));
        let explicit = representation.slot(PartialIndex::Explicit(index));
        let value = partial_tensor(
            SPENSO_TAG.tensor_symbol("third_index_occurrence"),
            &[open, explicit, explicit],
            &[open],
        );

        assert!(matches!(
            SymbolicTensor::materialize_interface_ports(&value, &HashMap::from([(0, index)])),
            Err(TensorCompositionError::InvalidExplicitMultiplicity {
                index: actual,
                occurrences: 3
            }) if actual == index
        ));
    }

    #[test]
    fn explicit_contract_rejects_a_third_explicit_occurrence() {
        let representation = rep();
        let index = AbstractIndex::Normal(31);
        let open = representation.slot(PartialIndex::open(0));
        let explicit = representation.slot(PartialIndex::Explicit(index));
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("third_contract_occurrence_left"),
            &[open, explicit],
            &[open, explicit],
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("third_contract_occurrence_right"),
            &[explicit],
            &[explicit],
        );

        assert!(matches!(
            SymbolicTensor::contract_ports(&left, &right, &[PortPair { left: 0, right: 0 }]),
            Err(TensorCompositionError::InvalidExplicitMultiplicity {
                index: actual,
                occurrences: 3
            }) if actual == index
        ));
    }

    #[test]
    fn explicit_compose_consumes_a_named_channel_input_beside_its_port() {
        let representation = rep();
        let index = AbstractIndex::Normal(33);
        let explicit = representation.slot(PartialIndex::Explicit(index));
        let left_ports = [
            representation.slot(PartialIndex::open(0)),
            representation.slot(PartialIndex::open(1)),
            explicit,
        ];
        let right_ports = [explicit, representation.slot(PartialIndex::open(0))];
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("third_compose_occurrence_left"),
            &left_ports,
            &left_ports,
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("third_compose_occurrence_right"),
            &right_ports,
            &right_ports,
        );

        let composed = SymbolicTensor::compose(
            &left,
            &right,
            MatrixChannel {
                input: 0,
                output: 1,
            },
            MatrixChannel {
                input: 0,
                output: 1,
            },
        );
        // The right input `33` is consumed as the chain link, so the chain
        // spelling writes only the left port `33`, which stays free.
        let composed = composed.unwrap();
        assert_eq!(composed.rank(), 3);
        assert!(composed.structure.logical_slots().contains(&explicit));
        assert_eq!(
            composed
                .live_index_counts()
                .unwrap()
                .count(representation.slot(index)),
            1
        );
    }

    #[test]
    fn explicit_occurrences_are_counted_per_additive_branch() {
        let representation = rep();
        let index = AbstractIndex::Normal(35);
        let explicit = representation.slot(PartialIndex::Explicit(index));
        let terms = ["first", "second", "third"].map(|name| {
            partial_tensor(SPENSO_TAG.tensor_symbol(name), &[explicit], &[explicit]).expression
        });
        let sum = terms.into_iter().fold(Atom::Zero, |sum, term| sum + term);

        validate_explicit_index_occurrences(&sum).unwrap();
    }

    #[test]
    fn occurrence_summaries_reuse_callback_leaves_without_replaying_them() {
        use std::sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        };

        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let head = tensor_symbol!(
            "occurrence_summary_callback",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let slot = rep().slot::<AbstractIndex, _>(AbstractIndex::Normal(73));
        let leaf = FunctionBuilder::new(head).add_arg(slot.to_atom()).finish();
        let [a, b, c, d] = ["summary_a", "summary_b", "summary_c", "summary_d"].map(|name| {
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol(name))
                .add_arg(&leaf)
                .finish()
        });
        let valid = (a + b) * c;
        let invalid = &valid * d;
        calls.store(0, Ordering::Relaxed);

        let mut slots = SlotMatcher::default();
        let mut cache = AHashMap::new();
        let mut occurrences = ExplicitIndexCounts::default();
        OCCURRENCE_FUNCTION_VISITS.set(0);
        occurrences.append(&InterfaceInference::index_occurrences(
            leaf.as_view(),
            &mut slots,
            &mut cache,
        ));
        let visits = OCCURRENCE_FUNCTION_VISITS.get();
        assert!(visits > 0);
        for expected in [2, 3] {
            occurrences.append(&InterfaceInference::index_occurrences(
                leaf.as_view(),
                &mut slots,
                &mut cache,
            ));
            assert_eq!(occurrences.count(slot), expected);
            assert_eq!(OCCURRENCE_FUNCTION_VISITS.get(), visits);
        }
        validate_explicit_index_occurrences(&valid).unwrap();
        assert!(matches!(
            validate_explicit_index_occurrences(&invalid),
            Err(TensorCompositionError::InvalidExplicitMultiplicity {
                index: AbstractIndex::Normal(73),
                occurrences: 3
            })
        ));
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn occurrence_summaries_cache_scalar_dots_and_keep_encoded_index_identity() {
        let compact = rep().to_symbolic([]);
        let p = FunctionBuilder::new(vector_symbol!(occurrence_summary_p))
            .add_arg(&compact)
            .finish();
        let q = FunctionBuilder::new(vector_symbol!(occurrence_summary_q))
            .add_arg(&compact)
            .finish();
        let dot = FunctionBuilder::new(ETS.metric).add_args([p, q]).finish();
        let mut slots = SlotMatcher::default();
        let mut cache = AHashMap::new();
        let mut occurrences = ExplicitIndexCounts::default();
        OCCURRENCE_FUNCTION_VISITS.set(0);
        occurrences.append(&InterfaceInference::index_occurrences(
            dot.as_view(),
            &mut slots,
            &mut cache,
        ));
        let visits = OCCURRENCE_FUNCTION_VISITS.get();
        assert!(visits > 0);
        assert!(occurrences.is_empty());
        occurrences.append(&InterfaceInference::index_occurrences(
            dot.as_view(),
            &mut slots,
            &mut cache,
        ));
        assert_eq!(OCCURRENCE_FUNCTION_VISITS.get(), visits);
        assert!(occurrences.is_empty());

        let head = SPENSO_TAG.tensor_symbol("occurrence_summary_open_owner");
        let first = rep().slot::<AbstractIndex, _>(AbstractIndex::Open {
            owner: 101,
            axis: 0,
        });
        let second = rep().slot::<AbstractIndex, _>(AbstractIndex::Open {
            owner: 102,
            axis: 0,
        });
        for slot in [first, second, first] {
            let leaf = FunctionBuilder::new(head).add_arg(slot.to_atom()).finish();
            occurrences.append(&InterfaceInference::index_occurrences(
                leaf.as_view(),
                &mut slots,
                &mut cache,
            ));
        }
        assert_eq!(occurrences.count(first), 2);
        assert_eq!(occurrences.count(second), 1);
    }

    #[test]
    fn explicit_multiplicity_preserves_duality_dimensions_and_metadata() {
        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let index = AbstractIndex::Normal(39);
        let base_slot = base.slot::<AbstractIndex, _>(index).to_atom();
        let dual_slot = base.dual().slot::<AbstractIndex, _>(index).to_atom();
        let metadata = FunctionBuilder::new(symbolica::symbol!("multiplicity_metadata"))
            .add_args([&base_slot, &dual_slot, &base_slot])
            .finish();
        let pair = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("multiplicity_pair"))
            .add_arg(&metadata)
            .add_arg(&base_slot)
            .add_arg(&dual_slot)
            .finish();
        let other_dimension: Representation<LibraryRep> = ColorFundamental {}.new_rep(4).cast();
        let unrelated = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("multiplicity_other_dim"))
            .add_arg(other_dimension.slot::<AbstractIndex, _>(index).to_atom())
            .finish();
        let valid = pair * metadata * unrelated;
        validate_explicit_index_occurrences(&valid).unwrap();

        let third = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("multiplicity_third"))
            .add_arg(base_slot)
            .finish();
        assert!(matches!(
            validate_explicit_index_occurrences(&(valid * third)),
            Err(TensorCompositionError::InvalidExplicitMultiplicity {
                index: actual,
                occurrences: 3
            }) if actual == index
        ));
    }

    #[test]
    fn explicit_multiplicity_keeps_nested_sum_and_power_scopes() {
        let index = AbstractIndex::Normal(41);
        let slot = rep().slot(PartialIndex::Explicit(index));
        let [a, b, c, d] = ["scope_a", "scope_b", "scope_c", "scope_d"].map(|name| {
            partial_tensor(SPENSO_TAG.tensor_symbol(name), &[slot], &[slot]).expression
        });
        let alternatives = (&a + &b) * &c;
        validate_explicit_index_occurrences(&alternatives).unwrap();
        assert!(matches!(
            validate_explicit_index_occurrences(&(alternatives * d)),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));

        // Count literal open ports without materializing repeated factors.
        assert!(matches!(
            validate_explicit_index_occurrences(&(a.pow(3) * &b)),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { .. })
        ));
        validate_explicit_index_occurrences(&(a.pow(&b) * &c)).unwrap();
        let exponent = a * b * c;
        let power = Atom::var(symbolica::symbol!("multiplicity_scalar_base")).pow(exponent);
        assert!(matches!(
            validate_explicit_index_occurrences(&power),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));
    }

    #[test]
    fn explicit_multiplicity_keeps_different_branch_indices_separate() {
        let ports =
            [43, 47].map(|index| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let [a, b, c, d] = [
            ("branch_a", ports[0]),
            ("branch_b", ports[1]),
            ("branch_c", ports[0]),
            ("branch_d", ports[1]),
        ]
        .map(|(name, port)| {
            partial_tensor(SPENSO_TAG.tensor_symbol(name), &[port], &[port]).expression
        });
        let alternatives = (&a + b) * (c + d);
        validate_explicit_index_occurrences(&alternatives).unwrap();

        // A third occurrence in only one possible branch still invalidates it.
        let extra = partial_tensor(
            SPENSO_TAG.tensor_symbol("branch_extra"),
            &ports[..1],
            &ports[..1],
        );
        assert!(matches!(
            validate_explicit_index_occurrences(&(alternatives * extra.expression)),
            Err(TensorCompositionError::InvalidExplicitMultiplicity {
                index: AbstractIndex::Normal(43),
                occurrences: 3
            })
        ));
    }

    #[test]
    fn materialization_reuses_the_selected_index_in_every_summand() {
        let port = rep().slot(PartialIndex::open(0));
        let first = partial_tensor(
            SPENSO_TAG.tensor_symbol("sum_materialization_first"),
            &[port],
            &[port],
        );
        let second = partial_tensor(
            SPENSO_TAG.tensor_symbol("sum_materialization_second"),
            &[port],
            &[port],
        );
        let sum = SymbolicTensor::new(
            first.expression + second.expression,
            PartialStructure::from_logical_slots([port]),
        )
        .unwrap();
        let materialized = SymbolicTensor::materialize_interface_ports(
            &sum,
            &HashMap::from([(0, AbstractIndex::Normal(29))]),
        )
        .unwrap();

        let AtomView::Add(sum) = materialized.as_view() else {
            panic!("expected a sum")
        };
        assert_eq!(sum.get_nargs(), 2);
        for term in sum.iter() {
            let AtomView::Fun(tensor) = term else {
                panic!("expected a tensor summand")
            };
            let slot =
                Slot::<LibraryRep, AbstractIndex>::try_from(tensor.iter().next().unwrap()).unwrap();
            assert_eq!(slot.aind(), AbstractIndex::Normal(29));
        }
    }

    #[test]
    fn matrix_roles_follow_self_dual_order_and_dual_orientation() {
        let self_dual = rep();
        let spectator = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let self_dual_ports = [
            spectator.slot(PartialIndex::open(0)),
            self_dual.slot(PartialIndex::open(1)),
            self_dual.slot(PartialIndex::open(2)),
        ];
        let self_dual_tensor = partial_tensor(
            SPENSO_TAG.tensor_symbol("self_dual_channel"),
            &self_dual_ports,
            &self_dual_ports,
        );
        assert_eq!(
            SymbolicTensor::matrix_channel(&self_dual_tensor),
            Some(MatrixChannel {
                input: 1,
                output: 2
            })
        );

        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let dual = base.dual();
        let dual_ports = [
            dual.slot(PartialIndex::open(0)),
            spectator.slot(PartialIndex::open(1)),
            base.slot(PartialIndex::open(2)),
        ];
        let dual_tensor = partial_tensor(
            SPENSO_TAG.tensor_symbol("dual_channel"),
            &dual_ports,
            &dual_ports,
        );
        assert_eq!(
            SymbolicTensor::matrix_channel(&dual_tensor),
            Some(MatrixChannel {
                input: 2,
                output: 0
            })
        );
    }

    #[test]
    fn gamma_and_color_chain_factors_keep_registered_argument_order() {
        let mink: Representation<LibraryRep> = Minkowski {}.new_rep(4).cast();
        let bis: Representation<LibraryRep> = Bispinor {}.new_rep(4).cast();
        let gamma_logical = [
            mink.slot(PartialIndex::open(0)),
            bis.slot(PartialIndex::open(1)),
            bis.slot(PartialIndex::open(2)),
        ];
        let gamma = partial_tensor(
            AGS.gamma,
            &[gamma_logical[1], gamma_logical[2], gamma_logical[0]],
            &gamma_logical,
        );
        let gamma_factor =
            SymbolicTensor::chain_factors(&gamma, SymbolicTensor::matrix_channel(&gamma).unwrap())
                .unwrap()
                .pop()
                .unwrap();
        let AtomView::Fun(gamma_factor) = gamma_factor.as_view() else {
            panic!("expected a gamma factor")
        };
        let gamma_args = gamma_factor.iter().collect::<Vec<_>>();
        assert!(matches!(gamma_args[0], AtomView::Var(v) if v.get_symbol() == SPENSO_TAG.chain_in));
        assert!(
            matches!(gamma_args[1], AtomView::Var(v) if v.get_symbol() == SPENSO_TAG.chain_out)
        );
        assert_eq!(
            Representation::<LibraryRep>::try_from(gamma_args[2]).unwrap(),
            mink
        );

        let adjoint: Representation<LibraryRep> = ColorAdjoint {}.new_rep(8).cast();
        let fundamental: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let antifundamental = fundamental.dual();
        let color_ports = [
            adjoint.slot(PartialIndex::open(0)),
            fundamental.slot(PartialIndex::open(1)),
            antifundamental.slot(PartialIndex::open(2)),
        ];
        let color = partial_tensor(CS.t, &color_ports, &color_ports);
        let color_factor =
            SymbolicTensor::chain_factors(&color, SymbolicTensor::matrix_channel(&color).unwrap())
                .unwrap()
                .pop()
                .unwrap();
        let AtomView::Fun(color_factor) = color_factor.as_view() else {
            panic!("expected a color-generator factor")
        };
        let color_args = color_factor.iter().collect::<Vec<_>>();
        assert_eq!(
            Representation::<LibraryRep>::try_from(color_args[0]).unwrap(),
            adjoint
        );
        assert!(matches!(color_args[1], AtomView::Var(v) if v.get_symbol() == SPENSO_TAG.chain_in));
        assert!(
            matches!(color_args[2], AtomView::Var(v) if v.get_symbol() == SPENSO_TAG.chain_out)
        );
    }

    #[test]
    fn tracing_a_chain_spectator_keeps_its_original_endpoints() {
        let channel_rep = rep();
        let spectator = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let ports = [
            channel_rep.slot(PartialIndex::open(0)),
            channel_rep.slot(PartialIndex::open(1)),
            spectator.slot(PartialIndex::open(2)),
        ];
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("spectator_trace_left"),
            &ports,
            &ports,
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("spectator_trace_right"),
            &ports,
            &ports,
        );
        let chain = SymbolicTensor::compose(
            &left,
            &right,
            MatrixChannel {
                input: 0,
                output: 1,
            },
            MatrixChannel {
                input: 0,
                output: 1,
            },
        )
        .unwrap();
        let traced = SymbolicTensor::trace_ports(
            &chain,
            MatrixChannel {
                input: 2,
                output: 3,
            },
        )
        .unwrap();

        assert_eq!(traced.rank(), 2);
        assert!(
            matches!(traced.expression.as_view(), AtomView::Fun(function) if function.get_symbol() == SPENSO_TAG.chain)
        );
        traced.expression.validate_chain_like_nesting().unwrap();
        let materialized = SymbolicTensor::materialize_interface_ports(
            &traced,
            &HashMap::from([
                (0, AbstractIndex::Normal(31)),
                (1, AbstractIndex::Normal(37)),
            ]),
        )
        .unwrap();
        let network = materialized
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();

        assert_eq!(network.graph.dangling_indices().len(), 2);
    }

    #[test]
    fn tracing_chain_endpoints_then_spectators_keeps_one_root_trace() {
        let channel_rep = rep();
        let spectator = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let ports = [
            channel_rep.slot(PartialIndex::open(0)),
            channel_rep.slot(PartialIndex::open(1)),
            spectator.slot(PartialIndex::open(2)),
        ];
        let left = partial_tensor(
            SPENSO_TAG.tensor_symbol("double_trace_left"),
            &ports,
            &ports,
        );
        let right = partial_tensor(
            SPENSO_TAG.tensor_symbol("double_trace_right"),
            &ports,
            &ports,
        );
        let chain = SymbolicTensor::compose(
            &left,
            &right,
            MatrixChannel {
                input: 0,
                output: 1,
            },
            MatrixChannel {
                input: 0,
                output: 1,
            },
        )
        .unwrap();

        let primary = SymbolicTensor::trace_ports(
            &chain,
            MatrixChannel {
                input: 0,
                output: 1,
            },
        )
        .unwrap();
        let traced = SymbolicTensor::trace_unique(&primary).unwrap();

        assert!(traced.is_scalar());
        assert!(
            matches!(traced.expression.as_view(), AtomView::Fun(function) if function.get_symbol() == SPENSO_TAG.trace)
        );
        traced.expression.validate_chain_like_nesting().unwrap();
        let network = traced
            .expression
            .parse_to_atom_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert!(network.state.is_scalar());
        assert!(network.graph.dangling_indices().is_empty());
    }

    #[test]
    fn trace_interface_follows_canonical_cyclic_factor_rotation() {
        let channel_rep: Representation<LibraryRep> = Bispinor {}.new_rep(4).cast();
        let spectator: Representation<LibraryRep> = Minkowski {}.new_rep(4).cast();
        let left_index = AbstractIndex::Normal(43);
        let right_index = AbstractIndex::Normal(41);
        let left_ports = [
            spectator.slot(PartialIndex::Explicit(left_index)),
            channel_rep.slot(PartialIndex::open(0)),
            channel_rep.slot(PartialIndex::open(1)),
        ];
        let right_ports = [
            spectator.slot(PartialIndex::Explicit(right_index)),
            channel_rep.slot(PartialIndex::open(0)),
            channel_rep.slot(PartialIndex::open(1)),
        ];
        let left = partial_tensor(
            AGS.gamma,
            &[left_ports[1], left_ports[2], left_ports[0]],
            &left_ports,
        );
        let right = partial_tensor(
            AGS.gamma,
            &[right_ports[1], right_ports[2], right_ports[0]],
            &right_ports,
        );

        let traced = SymbolicTensor::trace_unique(
            &SymbolicTensor::compose(
                &left,
                &right,
                MatrixChannel {
                    input: 1,
                    output: 2,
                },
                MatrixChannel {
                    input: 1,
                    output: 2,
                },
            )
            .unwrap(),
        )
        .unwrap();

        assert_eq!(
            traced
                .structure
                .logical_slots()
                .into_iter()
                .map(|slot| slot.aind)
                .collect::<Vec<_>>(),
            vec![
                PartialIndex::Explicit(right_index),
                PartialIndex::Explicit(left_index),
            ]
        );
    }

    #[test]
    fn trace_closes_chain_in_canonical_form() {
        let first = tensor("first", &[rep(), rep()]);
        let second = tensor("second", &[rep(), rep()]);
        let chain = first.try_mul(&second).unwrap();
        let traced = SymbolicTensor::trace_unique(&chain).unwrap();

        assert!(traced.is_scalar());
        assert!(
            matches!(traced.expression.as_view(), AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.trace)
        );
        assert!(
            shadowing::trace_parts(match traced.expression.as_view() {
                AtomView::Fun(fun) => fun,
                _ => unreachable!(),
            })
            .is_some()
        );
    }

    #[test]
    fn explicit_channels_require_distinct_endpoints() {
        let matrix = tensor("degenerate_channel", &[rep(), rep()]);
        let channel = MatrixChannel {
            input: 0,
            output: 0,
        };

        assert!(matches!(
            SymbolicTensor::trace_ports(&matrix, channel),
            Err(TensorCompositionError::DegenerateChannel { .. })
        ));
        assert!(matches!(
            SymbolicTensor::compose(
                &matrix,
                &matrix,
                channel,
                MatrixChannel {
                    input: 0,
                    output: 1,
                },
            ),
            Err(TensorCompositionError::DegenerateChannel { .. })
        ));
    }

    #[test]
    fn explicit_channels_validate_representation_and_dual_orientation() {
        let minkowski = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let incompatible_left = tensor("incompatible_channel_left", &[rep(), minkowski]);
        let incompatible_right = tensor("incompatible_channel_right", &[minkowski, rep()]);
        let channel = MatrixChannel {
            input: 0,
            output: 1,
        };
        assert!(matches!(
            SymbolicTensor::compose(&incompatible_left, &incompatible_right, channel, channel),
            Err(TensorCompositionError::IncompatiblePorts { .. })
        ));

        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let reversed = tensor("reversed_dual_channel", &[base.dual(), base]);
        assert!(matches!(
            SymbolicTensor::trace_ports(&reversed, channel),
            Err(TensorCompositionError::InvalidChannelOrientation {
                input: 0,
                output: 1
            })
        ));
    }
    #[cfg(debug_assertions)]
    #[test]
    #[should_panic(
        expected = "normalization callback contract violated in reindex_interface_ports"
    )]
    fn relabeling_checks_callback_contract() {
        let zero = Arc::new(AtomicBool::new(false));
        let emit_zero = Arc::clone(&zero);
        let target = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(419)));
        let target_atom = port_atom(target);
        let head = tensor_symbol!(
            "relabel_result_rank_violation",
            norm = move |function, output| {
                if let AtomView::Fun(function) = function
                    && function.iter().any(|arg| arg == target_atom.as_view())
                {
                    **output = if emit_zero.load(Ordering::Relaxed) {
                        Atom::Zero
                    } else {
                        Atom::num(7)
                    };
                }
            }
        );
        let port = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(421)));
        let value = partial_tensor(head, &[port], &[port]);
        assert!(!PortRewriteState::exact_arithmetic(
            value.expression.as_view()
        ));
        let replacements = HashMap::from([(0, AbstractIndex::Normal(419))]);
        // The relabelling operation determines the target interface. Normalizer
        // output does not replace admitted tensor metadata, even when scalar.
        value.reindex_interface_ports(&replacements).unwrap();
    }

    #[test]
    fn positional_ranked_zero_seeds_declared_index_history() {
        let i = AbstractIndex::Normal(99801);
        let j = AbstractIndex::Normal(99803);
        let ports = [
            rep().slot(PartialIndex::Explicit(i)),
            rep().slot(PartialIndex::open(1)),
        ];
        let vector = vector("positional_zero_vector", ports[0]);
        for admitted in [false, true] {
            let zero = SymbolicTensor::new(Atom::Zero, PartialStructure::from_logical_slots(ports))
                .unwrap();
            if admitted {
                zero.live_index_counts().unwrap();
            }
            let contracted = zero
                .contract_ports(&vector, &[PortPair { left: 0, right: 0 }])
                .unwrap();
            assert!(contracted.is_zero());
            assert_eq!(contracted.rank(), 1);
            let reindexed = zero
                .reindex_interface_ports(&HashMap::from([(0, j)]))
                .unwrap();
            assert!(reindexed.is_zero());
            assert_eq!(reindexed.rank(), 2);
            assert_eq!(
                reindexed.live_index_counts().unwrap().count(rep().slot(j)),
                1
            );
        }
    }

    #[test]
    fn multiply_accepts_raw_positional_logical_order() {
        let mink = ExtendibleReps::MINKOWSKI.new_rep(Dimension::Concrete(4));
        let physical = [
            rep().slot(PartialIndex::open(0)),
            mink.slot(PartialIndex::open(1)),
        ];
        let logical = [
            mink.slot(PartialIndex::open(0)),
            rep().slot(PartialIndex::open(1)),
        ];
        let source = partial_tensor(
            tensor_symbol!("raw_positional_product"),
            &physical,
            &logical,
        );
        let vector = tensor("raw_positional_vector", &[mink]);
        let direct = source
            .contract_ports(&vector, &[PortPair { left: 0, right: 0 }])
            .unwrap();
        let automatic = source.try_mul(&vector).unwrap();
        assert_eq!(automatic.structure, direct.structure);
        assert_eq!(automatic.rank(), 1);
        assert!((&source * &vector).is_ok());
        assert_eq!(
            source.try_scale(&Atom::num(3)).unwrap().structure,
            source.structure
        );
    }

    #[test]
    fn scalar_multiplication_keeps_closed_dummy_scope_independent() {
        let index = AbstractIndex::Normal(99811);
        let port = rep().slot(PartialIndex::Explicit(index));
        let source = partial_tensor(tensor_symbol!("scalar_scope_vector"), &[port], &[port]);
        let scalar = function!(tensor_symbol!("scalar_scope_p"), port_atom(port))
            * function!(tensor_symbol!("scalar_scope_q"), port_atom(port));
        let result = source
            .scalar_mul(&scalar)
            .expect("a closed scalar must multiply a tensor");
        assert_eq!(result.structure, source.structure);
        SymbolicTensor::validate_interface(&result.expression, &result.structure).unwrap();
        let indexed = source.clone().try_into_indexed().unwrap();
        let scaled = indexed
            .scalar_mul(&scalar)
            .expect("indexed scalar multiplication must succeed");
        assert_eq!(scaled.structure(), indexed.structure());

        let q = SPENSO_TAG.rank_one_tensor_symbol("scalar_scope_dot_q");
        let scalar_weight = symbol!("scalar_scope_dot_weight"; Scalar);
        let slot_atom = port_atom(port);
        let outside = SymbolicTensor::infer(function!(q, 2i64, &slot_atom)).unwrap();
        let opaque = function!(scalar_weight, &slot_atom);
        let dot_scalar = &opaque
            * function!(
                SPENSO_TAG.dot,
                function!(q, 0i64, &slot_atom),
                function!(q, 1i64, &slot_atom)
            );
        let dot_product = outside.try_scale(&dot_scalar).unwrap();
        assert_eq!(dot_product.structure, outside.structure);
        SymbolicTensor::validate_interface(&dot_product.expression, &dot_product.structure)
            .unwrap();
        let readmitted = SymbolicTensor::infer(dot_product.expression.clone()).unwrap();
        assert_eq!(readmitted.structure, outside.structure);

        let mut dot_slots = Vec::new();
        dot_product.expression.as_view().visitor(&mut |node| {
            if let AtomView::Fun(fun) = node
                && fun.get_symbol() == SPENSO_TAG.dot
            {
                for operand in fun.iter() {
                    let AtomView::Fun(vec) = operand else {
                        panic!("expected vector operand in dot: {operand}");
                    };
                    let arg = vec.iter().nth(1).expect("momentum vector slot");
                    dot_slots.push(Slot::<LibraryRep, AbstractIndex>::try_from(arg).unwrap());
                }
                return false;
            }
            true
        });
        assert_eq!(dot_slots.len(), 2);
        assert_eq!(dot_slots[0], dot_slots[1]);
        assert_ne!(dot_slots[0].aind(), index);
        assert!(
            dot_product
                .expression
                .contains(&function!(q, 2i64, &slot_atom))
        );
        assert!(dot_product.expression.contains(&opaque));
        assert_eq!(
            dot_product
                .live_index_counts()
                .unwrap()
                .count(rep().slot(index)),
            1
        );
        assert_eq!(
            dot_product.live_index_counts().unwrap().count(dot_slots[0]),
            2
        );
    }

    /// Closing unresolved spectators of a composed chain rewrites its leaves
    /// in place. Each rewritten leaf keeps the raw ports that composition
    /// recorded for its chain placeholders.
    #[test]
    fn closed_spectators_keep_rewritten_leaf_ports() {
        test_support::test_initialize();
        let current = Larin::axial_current(symbol!("closed_spectator_ports::d").into()).unwrap();
        let channel = current.matrix_channel().unwrap();
        let chain = current.compose(&current, channel, channel).unwrap();
        let spinor = chain.matrix_channel().unwrap();
        let spectators = (0..chain.rank())
            .filter(|&position| position != spinor.input && position != spinor.output)
            .collect::<Vec<_>>();
        let [input, output] = spectators[..] else {
            panic!("two Lorentz spectators: {spectators:?}");
        };
        let closed = chain.trace_ports(MatrixChannel { input, output }).unwrap();
        let AtomView::Fun(root) = closed.expression.as_view() else {
            panic!("a chain: {}", closed.expression);
        };
        assert_eq!(root.get_symbol(), SPENSO_TAG.chain);
        for leaf in root.iter().skip(2) {
            // The source records the leaf before its spectator was closed.
            assert!(
                chain.proofs.leaf_interfaces.fact(leaf).is_none(),
                "unchanged: {leaf}"
            );
            assert!(closed.proofs.leaf_interfaces.fact(leaf).is_some(), "{leaf}");
        }
    }
}
