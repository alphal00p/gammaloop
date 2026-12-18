//! Port planning and composition of admitted symbolic tensors.
//!
//! See the [materialization](SymbolicTensor::materialized) and
//! [matrix composition](SymbolicTensor::compose) examples.

use super::inference::InterfaceInference;
use super::inference::TensorInterface;
use super::{SymbolicTensor, TensorProofs};
use crate::tensor::inference::TensorInferenceError;
use crate::{CookSettings, CookingError};
use ahash::{AHashMap, AHashSet};
use linnet::half_edge::subgraph::ModifySubSet;
use linnet::half_edge::subgraph::subset::SubSet;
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
use std::borrow::Cow;
#[cfg(test)]
use std::cell::Cell;
use std::cell::OnceCell;
use std::cmp::{Ordering as CmpOrdering, Reverse};
use std::collections::{BTreeSet, BinaryHeap, HashMap, HashSet};
use std::convert::Infallible;
use std::hash::{BuildHasher, Hash, Hasher};
use std::ops::Mul;
use std::sync::Arc;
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
mod expansion;
#[cfg(test)]
mod interface_tests;
mod normalization;
#[cfg(test)]
mod normalization_tests;
mod product;

pub(super) use bindings::IndexBindings;
#[cfg(test)]
pub(crate) use expansion::WRITTEN_SLOT_VISITS;
pub(super) use expansion::{
    CollectionRenaming, FreshDummies, ScopeRenaming, WrapTarget, WrittenSlot,
};

#[cfg(test)]
thread_local! {
    pub(crate) static DUMMY_RESERVATION_WALKS: Cell<usize> = const { Cell::new(0) };
    pub(crate) static SCOPED_DUMMIES_LEAF_MAPS: Cell<usize> = const { Cell::new(0) };
    pub(crate) static SCOPED_DUMMIES_WORK_NODES: Cell<usize> = const { Cell::new(0) };
    pub(crate) static SCOPED_DUMMIES_GRAPH_PROBES: Cell<usize> = const { Cell::new(0) };
    pub(crate) static BOUNDS_PROD_MERGES: Cell<usize> = const { Cell::new(0) };
    /// Leaves filtered by `ExplicitIndexOccurrences::project_exactly`.
    pub(crate) static SCOPED_PROJECTION_LEAVES: Cell<usize> = const { Cell::new(0) };
    /// Product spelling walks which [`SymbolicTensor::product_spelling_is_finished`] caches.
    pub(crate) static SPELLING_WALKS: Cell<usize> = const { Cell::new(0) };
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum TraceOrder {
    Cyclic,
    Ordered(usize),
}

impl SymbolicTensor<PartialStructure> {
    /// Admit declared parts before finishing product spelling. Construction
    /// retains index history even when normalization erases visible factors.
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
    /// Derived implementation flags, provenance, carried index history and proofs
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

/// Failures of port planning, admitted index history, and tensor composition.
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
        let public_indices = explicit_indices.iter().copied().collect::<HashSet<_>>();
        let mut callback_indices = Vec::new();
        let mut has_written_callback = false;
        let mut expression_reserved = false;
        if let Some(occurrences) = self.proofs.occurrences.get() {
            for (slot, _) in occurrences.entries() {
                if !public_indices.contains(&slot.aind()) {
                    if slot.aind().has_normalization_callback() {
                        callback_indices.push(slot.aind());
                    } else {
                        state.reserve_index(slot.aind());
                    }
                }
            }
        }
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

/// Explicit identities visible in one multiplicative scope, in total key order.
///
/// The aligned mask owns collision history: an unset bit means one occurrence,
/// a set bit means two uses, which may be two free ports. Cancellation and compact
/// notation do not erase it. Opposite orientations share a base key, while an
/// entry retains its original slot orientation (exact for a singleton). The free
/// structure separately owns port roles, orientation and logical layout.
/// Additive and closed power scopes hide their
/// internal identities before exporting their boundary observations.
#[derive(Clone, Debug)]
pub(crate) struct ExplicitIndexOccurrences {
    indices: Vec<Slot<LibraryRep, AbstractIndex>>,
    dummies: SubSet<SlotIndex>,
    /// Per-branch base/dual maxima, packed into two bits per orientation.
    /// Alternatives can have both maxima present without adding their totals.
    orientations: Vec<u8>,
    /// Admission defers its first third-occurrence error until scope validation
    /// finishes. Invalid local branches must not disappear during scoping.
    overflow: Option<Slot<LibraryRep, AbstractIndex>>,
    /// A queried pair may live in a closed power scope rather than the outer scope.
    pub(super) selected_pair: bool,
    /// Factored series-parallel history (`Product` / `Alternatives` DAG of flat
    /// leaves) when incomparable additive branches exist. `None` when `self`
    /// itself is the unique maximal branch, avoiding Cartesian expansion.
    pub(super) expr: Option<Arc<OccurrenceExpr>>,
}

#[derive(Clone, Debug)]
pub(super) enum OccurrenceExpr {
    Leaf(ExplicitIndexOccurrences),
    Product(Vec<Arc<Self>>),
    Alternatives(Vec<Arc<Self>>),
}

impl Drop for OccurrenceExpr {
    fn drop(&mut self) {
        let mut stack = match self {
            Self::Leaf(_) => return,
            Self::Product(children) | Self::Alternatives(children) => mem::take(children),
        };
        while let Some(arc) = stack.pop() {
            if let Ok(mut unique) = Arc::try_unwrap(arc) {
                match &mut unique {
                    Self::Leaf(_) => {}
                    Self::Product(children) | Self::Alternatives(children) => {
                        stack.append(children);
                    }
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct OrientedKey(Slot<LibraryRep, AbstractIndex>);

impl PartialEq for OrientedKey {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for OrientedKey {}

impl PartialOrd for OrientedKey {
    fn partial_cmp(&self, other: &Self) -> Option<CmpOrdering> {
        Some(self.cmp(other))
    }
}

impl Ord for OrientedKey {
    fn cmp(&self, other: &Self) -> CmpOrdering {
        ExplicitIndexOccurrences::compare(&self.0, &other.0)
            .then_with(|| self.0.rep().rep.is_base().cmp(&other.0.rep().rep.is_base()))
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) enum OccurrenceMerge {
    Product,
    Alternatives,
}

/// Intermediate occurrence DAG node that avoids materializing aggregate flat
/// summaries at internal `Product` / `Alternatives` nodes during multi-step
/// DAG construction, decoding, or transformation.
#[derive(Clone, Debug)]
pub(super) enum BuiltOccurrenceExpr {
    Flat(ExplicitIndexOccurrences),
    Complex {
        expr: Arc<OccurrenceExpr>,
        selected_pair: bool,
        has_alternatives: bool,
    },
}

impl BuiltOccurrenceExpr {
    pub(super) fn from_flat(mut occurrences: ExplicitIndexOccurrences) -> Self {
        occurrences.expr = None;
        Self::Flat(occurrences)
    }

    fn from_occurrences(occurrences: ExplicitIndexOccurrences) -> Self {
        let selected_pair = occurrences.selected_pair;
        if let Some(expr) = occurrences.expr {
            let has_alternatives = !matches!(expr.as_ref(), OccurrenceExpr::Leaf(_));
            Self::Complex {
                expr,
                selected_pair,
                has_alternatives,
            }
        } else {
            Self::Flat(occurrences)
        }
    }

    fn from_arc(node: &Arc<OccurrenceExpr>) -> Self {
        let (selected_pair, has_alternatives) = match node.as_ref() {
            OccurrenceExpr::Leaf(leaf) => (leaf.selected_pair, false),
            OccurrenceExpr::Product(_) | OccurrenceExpr::Alternatives(_) => (false, true),
        };
        Self::Complex {
            expr: Arc::clone(node),
            selected_pair,
            has_alternatives,
        }
    }

    pub(super) fn share_if_needed(self, shared: bool) -> Self {
        if !shared {
            return self;
        }
        match self {
            Self::Flat(leaf) if !leaf.is_empty() || leaf.overflow.is_some() => {
                let selected_pair = leaf.selected_pair;
                Self::Complex {
                    expr: Arc::new(OccurrenceExpr::Leaf(leaf)),
                    selected_pair,
                    has_alternatives: false,
                }
            }
            other => other,
        }
    }

    pub(super) fn combine(mut parts: Vec<Self>, mode: OccurrenceMerge) -> Self {
        match parts.len() {
            0 => return Self::Flat(ExplicitIndexOccurrences::default()),
            1 => return parts.pop().expect("singleton"),
            _ => {}
        }
        match mode {
            OccurrenceMerge::Product => {
                let mut selected_pair = false;
                let mut has_alternatives = false;
                let mut flat_parts = Vec::new();
                let mut complex_nodes = Vec::new();
                for part in parts {
                    match part {
                        Self::Flat(leaf) => {
                            selected_pair |= leaf.selected_pair;
                            if !leaf.is_empty() || leaf.overflow.is_some() {
                                flat_parts.push(leaf);
                            }
                        }
                        Self::Complex {
                            expr,
                            selected_pair: sp,
                            has_alternatives: ha,
                        } => {
                            selected_pair |= sp;
                            has_alternatives |= ha;
                            if Arc::strong_count(&expr) == 1
                                && matches!(
                                    expr.as_ref(),
                                    OccurrenceExpr::Product(inner) if inner.len() <= 8
                                )
                            {
                                let mut unwrapped =
                                    Arc::try_unwrap(expr).expect("unique strong_count");
                                let OccurrenceExpr::Product(inner) = &mut unwrapped else {
                                    unreachable!("checked Product");
                                };
                                complex_nodes.extend(mem::take(inner));
                            } else {
                                complex_nodes.push(expr);
                            }
                        }
                    }
                }
                if complex_nodes.is_empty() {
                    let mut merged = ExplicitIndexOccurrences::merge_many_flat(
                        flat_parts.iter(),
                        OccurrenceMerge::Product,
                    );
                    merged.selected_pair |= selected_pair;
                    return Self::Flat(merged);
                }
                if !flat_parts.is_empty() {
                    let flat = ExplicitIndexOccurrences::merge_many_flat(
                        flat_parts.iter(),
                        OccurrenceMerge::Product,
                    );
                    complex_nodes.push(Arc::new(OccurrenceExpr::Leaf(flat)));
                }
                let expr = if complex_nodes.len() == 1 {
                    complex_nodes.pop().expect("singleton")
                } else {
                    Arc::new(OccurrenceExpr::Product(complex_nodes))
                };
                Self::Complex {
                    expr,
                    selected_pair,
                    has_alternatives,
                }
            }
            OccurrenceMerge::Alternatives => {
                let mut selected_pair = false;
                let mut flat_leaves = Vec::<ExplicitIndexOccurrences>::new();
                let mut complex_nodes = Vec::<Arc<OccurrenceExpr>>::new();
                let mut seen_complex = AHashSet::<usize>::with_capacity(parts.len());
                for part in parts {
                    match part {
                        Self::Flat(leaf) => {
                            selected_pair |= leaf.selected_pair;
                            flat_leaves.push(leaf);
                        }
                        Self::Complex {
                            expr,
                            selected_pair: sp,
                            ..
                        } => {
                            selected_pair |= sp;
                            if Arc::strong_count(&expr) == 1
                                && matches!(
                                    expr.as_ref(),
                                    OccurrenceExpr::Alternatives(inner) if inner.len() <= 8
                                )
                            {
                                let mut unwrapped =
                                    Arc::try_unwrap(expr).expect("unique strong_count");
                                let OccurrenceExpr::Alternatives(inner) = &mut unwrapped else {
                                    unreachable!("checked Alternatives");
                                };
                                for child in mem::take(inner) {
                                    match Arc::try_unwrap(child) {
                                        Ok(mut unwrapped_child) => {
                                            if let OccurrenceExpr::Leaf(leaf) = &mut unwrapped_child
                                                && leaf.indices.len() <= 8
                                            {
                                                selected_pair |= leaf.selected_pair;
                                                let mut taken = mem::take(leaf);
                                                taken.expr = None;
                                                flat_leaves.push(taken);
                                            } else {
                                                let arc = Arc::new(unwrapped_child);
                                                if let OccurrenceExpr::Leaf(leaf) = arc.as_ref() {
                                                    selected_pair |= leaf.selected_pair;
                                                }
                                                if seen_complex.insert(Arc::as_ptr(&arc) as usize) {
                                                    complex_nodes.push(arc);
                                                }
                                            }
                                        }
                                        Err(shared_child) => {
                                            if let OccurrenceExpr::Leaf(leaf) =
                                                shared_child.as_ref()
                                            {
                                                selected_pair |= leaf.selected_pair;
                                            }
                                            if seen_complex
                                                .insert(Arc::as_ptr(&shared_child) as usize)
                                            {
                                                complex_nodes.push(shared_child);
                                            }
                                        }
                                    }
                                }
                            } else if seen_complex.insert(Arc::as_ptr(&expr) as usize) {
                                complex_nodes.push(expr);
                            }
                        }
                    }
                }
                flat_leaves = ExplicitIndexOccurrences::prune_flat_alternatives(flat_leaves);
                if complex_nodes.is_empty() && flat_leaves.len() <= 1 {
                    let mut only = flat_leaves.pop().unwrap_or_default();
                    only.selected_pair |= selected_pair;
                    return Self::Flat(only);
                }
                let mut children = Vec::with_capacity(flat_leaves.len() + complex_nodes.len());
                children.extend(
                    flat_leaves
                        .into_iter()
                        .map(|leaf| Arc::new(OccurrenceExpr::Leaf(leaf))),
                );
                children.extend(complex_nodes);
                let expr = if children.len() == 1 {
                    children.pop().expect("singleton")
                } else {
                    Arc::new(OccurrenceExpr::Alternatives(children))
                };
                Self::Complex {
                    expr,
                    selected_pair,
                    has_alternatives: true,
                }
            }
        }
    }

    pub(super) fn into_occurrences(self) -> ExplicitIndexOccurrences {
        match self {
            Self::Flat(occurrences) => occurrences,
            Self::Complex {
                expr,
                selected_pair,
                has_alternatives,
            } => {
                let mut occurrences = ExplicitIndexOccurrences::summarize_expr(expr, selected_pair);
                if !has_alternatives {
                    occurrences.expr = None;
                }
                occurrences
            }
        }
    }
}

impl Default for ExplicitIndexOccurrences {
    fn default() -> Self {
        Self {
            indices: Vec::new(),
            dummies: iter::empty().collect(),
            orientations: Vec::new(),
            overflow: None,
            selected_pair: false,
            expr: None,
        }
    }
}

impl ExplicitIndexOccurrences {
    pub(super) fn from_atom(value: AtomView<'_>, slots: &mut SlotMatcher) -> Self {
        InterfaceInference::index_occurrences(value, slots, &mut AHashMap::new())
    }

    pub(super) fn without_expr(&self) -> Self {
        Self {
            indices: self.indices.clone(),
            dummies: self.dummies.clone(),
            orientations: self.orientations.clone(),
            overflow: self.overflow,
            selected_pair: self.selected_pair,
            expr: None,
        }
    }

    fn as_expr_arc(&self) -> Arc<OccurrenceExpr> {
        self.expr.as_ref().map_or_else(
            || Arc::new(OccurrenceExpr::Leaf(self.without_expr())),
            Arc::clone,
        )
    }

    pub(super) fn has_branch_expr(&self) -> bool {
        self.expr.is_some()
    }

    pub(super) fn same_summary(&self, other: &Self) -> bool {
        self.indices.len() == other.indices.len()
            && match (self.overflow, other.overflow) {
                (None, None) => true,
                (Some(left), Some(right)) => Self::compare(&left, &right).is_eq(),
                _ => false,
            }
            && self.oriented_entries().zip(other.oriented_entries()).all(
                |((ls, lt, lb, ld), (rs, rt, rb, rd))| {
                    Self::compare(&ls, &rs).is_eq() && lt == rt && lb == rb && ld == rd
                },
            )
    }

    /// Exact equality of the flat data, including representative orientations.
    fn same_flat(&self, other: &Self) -> bool {
        self.indices == other.indices
            && self.overflow == other.overflow
            && self.selected_pair == other.selected_pair
            && self.same_collision_history(other)
    }

    pub(crate) fn has_same_expr(&self, other: &Self) -> bool {
        match (&self.expr, &other.expr) {
            (None, None) => true,
            (Some(left), Some(right)) => Self::expr_eq(left, right),
            _ => false,
        }
    }

    fn raw_in_degree(root: &Arc<OccurrenceExpr>) -> AHashMap<usize, usize> {
        let mut in_degree = AHashMap::<usize, usize>::new();
        let mut expanded_raw = AHashSet::<usize>::new();
        let mut raw_stack = vec![root];
        *in_degree.entry(Arc::as_ptr(root) as usize).or_default() += 1;
        while let Some(node) = raw_stack.pop() {
            let ptr = Arc::as_ptr(node) as usize;
            if !expanded_raw.insert(ptr) {
                continue;
            }
            match node.as_ref() {
                OccurrenceExpr::Leaf(_) => {}
                OccurrenceExpr::Product(children) | OccurrenceExpr::Alternatives(children) => {
                    for child in children.iter().rev() {
                        *in_degree.entry(Arc::as_ptr(child) as usize).or_default() += 1;
                        raw_stack.push(child);
                    }
                }
            }
        }
        in_degree
    }

    fn expr_eq(left: &Arc<OccurrenceExpr>, right: &Arc<OccurrenceExpr>) -> bool {
        if Arc::ptr_eq(left, right) {
            return true;
        }
        let left_in = Self::raw_in_degree(left);
        let right_in = Self::raw_in_degree(right);
        let mut left_kids = AHashMap::<usize, Vec<&Arc<OccurrenceExpr>>>::new();
        let mut right_kids = AHashMap::<usize, Vec<&Arc<OccurrenceExpr>>>::new();
        let mut seen = AHashSet::<(usize, usize)>::new();
        let mut stack = vec![(left, right)];
        while let Some((left, right)) = stack.pop() {
            if Arc::ptr_eq(left, right) {
                continue;
            }
            let lptr = Arc::as_ptr(left) as usize;
            let rptr = Arc::as_ptr(right) as usize;
            if !seen.insert((lptr, rptr)) {
                continue;
            }
            match (left.as_ref(), right.as_ref()) {
                (OccurrenceExpr::Leaf(a), OccurrenceExpr::Leaf(b)) => {
                    if !a.same_summary(b) {
                        return false;
                    }
                }
                (OccurrenceExpr::Product(_), OccurrenceExpr::Product(_))
                | (OccurrenceExpr::Alternatives(_), OccurrenceExpr::Alternatives(_)) => {
                    let lchildren = left_kids
                        .entry(lptr)
                        .or_insert_with(|| Self::flattened_children(left, &left_in));
                    let rchildren = right_kids
                        .entry(rptr)
                        .or_insert_with(|| Self::flattened_children(right, &right_in));
                    if lchildren.len() != rchildren.len() {
                        return false;
                    }
                    stack.extend(
                        lchildren
                            .iter()
                            .copied()
                            .zip(rchildren.iter().copied())
                            .rev(),
                    );
                }
                _ => return false,
            }
        }
        true
    }

    /// Compute internal in-degrees within `root` and an iterative post-order
    /// topological schedule that bypasses single-parent nested operators
    /// (`Product`-in-`Product`, `Alternatives`-in-`Alternatives`), even when
    /// external variables retain extra `Arc` clones along a spine.
    pub(super) fn collect_flat_dag(
        root: &Arc<OccurrenceExpr>,
    ) -> (AHashMap<usize, usize>, Vec<&Arc<OccurrenceExpr>>) {
        let in_degree = Self::raw_in_degree(root);
        let mut topo = Vec::with_capacity(in_degree.len());
        let mut visited = AHashSet::<usize>::with_capacity(in_degree.len());
        let mut post_stack = vec![(root, false)];
        while let Some((node, finished)) = post_stack.pop() {
            let ptr = Arc::as_ptr(node) as usize;
            if finished {
                topo.push(node);
            } else if visited.insert(ptr) {
                post_stack.push((node, true));
                for child in Self::flattened_children(node, &in_degree).into_iter().rev() {
                    post_stack.push((child, false));
                }
            }
        }
        (in_degree, topo)
    }

    pub(super) fn flattened_children<'a>(
        node: &'a Arc<OccurrenceExpr>,
        in_degree: &AHashMap<usize, usize>,
    ) -> Vec<&'a Arc<OccurrenceExpr>> {
        match node.as_ref() {
            OccurrenceExpr::Leaf(_) => Vec::new(),
            OccurrenceExpr::Product(children) => {
                let mut stack = children.iter().rev().collect::<Vec<_>>();
                let mut out = Vec::with_capacity(children.len());
                while let Some(child) = stack.pop() {
                    let cptr = Arc::as_ptr(child) as usize;
                    if in_degree.get(&cptr).copied().unwrap_or(0) <= 1
                        && let OccurrenceExpr::Product(inner) = child.as_ref()
                    {
                        stack.extend(inner.iter().rev());
                    } else {
                        out.push(child);
                    }
                }
                out
            }
            OccurrenceExpr::Alternatives(children) => {
                let mut stack = children.iter().rev().collect::<Vec<_>>();
                let mut out = Vec::with_capacity(children.len());
                while let Some(child) = stack.pop() {
                    let cptr = Arc::as_ptr(child) as usize;
                    if in_degree.get(&cptr).copied().unwrap_or(0) <= 1
                        && let OccurrenceExpr::Alternatives(inner) = child.as_ref()
                    {
                        stack.extend(inner.iter().rev());
                    } else {
                        out.push(child);
                    }
                }
                out
            }
        }
    }

    /// Compute the root aggregate bounds of `root` using an arena-backed
    /// persistent binary trie over dense collision keys, so shared DAG prefixes
    /// copy only a `u32` handle rather than cloning growing `BTreeMap`s.
    fn summarize_expr(root: Arc<OccurrenceExpr>, mut selected_pair: bool) -> Self {
        type LeafSlotEntry = (u32, Slot<LibraryRep, AbstractIndex>, u8, u8, u8);

        #[derive(Clone, Copy)]
        enum SegNode {
            Leaf {
                rank: usize,
                slot: Slot<LibraryRep, AbstractIndex>,
                count: u8,
                base: u8,
                dual: u8,
            },
            Branch {
                left: u32,
                right: u32,
                first_overflow: Option<Slot<LibraryRep, AbstractIndex>>,
            },
        }

        #[derive(Clone, Copy)]
        struct NodeSummary {
            tree: u32,
            overflow: Option<(usize, Slot<LibraryRep, AbstractIndex>)>,
        }

        struct SummaryArena {
            nodes: Vec<SegNode>,
            product_memo: AHashMap<(u32, u32), u32>,
            alt_memo: AHashMap<(u32, u32), u32>,
        }

        impl SummaryArena {
            fn new() -> Self {
                Self {
                    nodes: vec![SegNode::Branch {
                        left: 0,
                        right: 0,
                        first_overflow: None,
                    }],
                    product_memo: AHashMap::new(),
                    alt_memo: AHashMap::new(),
                }
            }

            fn alloc(&mut self, node: SegNode) -> u32 {
                let id = self.nodes.len() as u32;
                self.nodes.push(node);
                id
            }

            fn first_overflow(&self, id: u32) -> Option<Slot<LibraryRep, AbstractIndex>> {
                if id == 0 {
                    return None;
                }
                match self.nodes[id as usize] {
                    SegNode::Leaf { slot, count, .. } => (count > 2).then_some(slot),
                    SegNode::Branch { first_overflow, .. } => first_overflow,
                }
            }

            fn build_leaf(
                &mut self,
                rank: usize,
                entries: &[LeafSlotEntry],
                depth: u32,
                prefix: u32,
            ) -> u32 {
                if entries.is_empty() {
                    return 0;
                }
                if depth == 0 {
                    let (_, slot, count, base, dual) = entries[0];
                    return self.alloc(SegNode::Leaf {
                        rank,
                        slot,
                        count,
                        base,
                        dual,
                    });
                }
                let mid = prefix | (1u32 << (depth - 1));
                let split = entries.partition_point(|&(id, _, _, _, _)| id < mid);
                let left = self.build_leaf(rank, &entries[..split], depth - 1, prefix);
                let right = self.build_leaf(rank, &entries[split..], depth - 1, mid);
                let first_overflow = self
                    .first_overflow(left)
                    .or_else(|| self.first_overflow(right));
                self.alloc(SegNode::Branch {
                    left,
                    right,
                    first_overflow,
                })
            }

            fn merge_pair(&mut self, a: u32, b: u32, depth: u32, mode: OccurrenceMerge) -> u32 {
                if a == 0 {
                    return b;
                }
                if b == 0 {
                    return a;
                }
                if matches!(mode, OccurrenceMerge::Alternatives) && a == b {
                    return a;
                }
                let cached = match mode {
                    OccurrenceMerge::Product => self.product_memo.get(&(a, b)).copied(),
                    OccurrenceMerge::Alternatives => self.alt_memo.get(&(a, b)).copied(),
                };
                if let Some(id) = cached {
                    return id;
                }
                let merged = if depth == 0 {
                    let (
                        SegNode::Leaf {
                            rank: r1,
                            slot: s1,
                            count: c1,
                            base: b1,
                            dual: d1,
                        },
                        SegNode::Leaf {
                            rank: r2,
                            slot: s2,
                            count: c2,
                            base: b2,
                            dual: d2,
                        },
                    ) = (self.nodes[a as usize], self.nodes[b as usize])
                    else {
                        unreachable!("zero depth holds leaves");
                    };
                    let (rank, slot) = if r2 < r1 { (r2, s2) } else { (r1, s1) };
                    let (count, base, dual) = if matches!(mode, OccurrenceMerge::Alternatives) {
                        (c1.max(c2), b1.max(b2), d1.max(d2))
                    } else {
                        (
                            c1.saturating_add(c2).min(3),
                            b1.saturating_add(b2).min(3),
                            d1.saturating_add(d2).min(3),
                        )
                    };
                    if matches!(mode, OccurrenceMerge::Alternatives) {
                        if rank == r1 && slot == s1 && count == c1 && base == b1 && dual == d1 {
                            self.alt_memo.insert((a, b), a);
                            return a;
                        }
                        if rank == r2 && slot == s2 && count == c2 && base == b2 && dual == d2 {
                            self.alt_memo.insert((a, b), b);
                            return b;
                        }
                    }
                    self.alloc(SegNode::Leaf {
                        rank,
                        slot,
                        count,
                        base,
                        dual,
                    })
                } else {
                    let (
                        SegNode::Branch {
                            left: al,
                            right: ar,
                            ..
                        },
                        SegNode::Branch {
                            left: bl,
                            right: br,
                            ..
                        },
                    ) = (self.nodes[a as usize], self.nodes[b as usize])
                    else {
                        unreachable!("non-zero depth holds branches");
                    };
                    let left = self.merge_pair(al, bl, depth - 1, mode);
                    let right = self.merge_pair(ar, br, depth - 1, mode);
                    if matches!(mode, OccurrenceMerge::Alternatives) {
                        if left == al && right == ar {
                            self.alt_memo.insert((a, b), a);
                            return a;
                        }
                        if left == bl && right == br {
                            self.alt_memo.insert((a, b), b);
                            return b;
                        }
                    }
                    let first_overflow = self
                        .first_overflow(left)
                        .or_else(|| self.first_overflow(right));
                    self.alloc(SegNode::Branch {
                        left,
                        right,
                        first_overflow,
                    })
                };
                match mode {
                    OccurrenceMerge::Product => {
                        self.product_memo.insert((a, b), merged);
                    }
                    OccurrenceMerge::Alternatives => {
                        self.alt_memo.insert((a, b), merged);
                    }
                }
                merged
            }
        }

        let (in_degree, topo) = Self::collect_flat_dag(&root);
        let mut key_slots = Vec::<Slot<LibraryRep, AbstractIndex>>::new();
        let mut flat_kids = AHashMap::<usize, Vec<&Arc<OccurrenceExpr>>>::new();
        let mut remaining_uses = AHashMap::<usize, usize>::with_capacity(topo.len());
        remaining_uses.insert(Arc::as_ptr(&root) as usize, 1);
        for &node in &topo {
            match node.as_ref() {
                OccurrenceExpr::Leaf(leaf) => {
                    selected_pair |= leaf.selected_pair;
                    key_slots.extend(leaf.indices.iter().copied());
                }
                OccurrenceExpr::Product(_) | OccurrenceExpr::Alternatives(_) => {
                    let kids = Self::flattened_children(node, &in_degree);
                    for &child in &kids {
                        *remaining_uses
                            .entry(Arc::as_ptr(child) as usize)
                            .or_default() += 1;
                    }
                    flat_kids.insert(Arc::as_ptr(node) as usize, kids);
                }
            }
        }
        key_slots.sort_unstable_by(Self::compare);
        key_slots.dedup_by(|left, right| Self::compare(left, right).is_eq());
        if key_slots.is_empty() {
            let overflow = topo.iter().find_map(|node| match node.as_ref() {
                OccurrenceExpr::Leaf(leaf) => leaf.overflow,
                _ => None,
            });
            return Self {
                overflow,
                selected_pair,
                expr: Some(root),
                ..Self::default()
            };
        }
        let bit_depth = if key_slots.len() <= 1 {
            0
        } else {
            usize::BITS - (key_slots.len() - 1).leading_zeros()
        };

        let mut arena = SummaryArena::new();
        let mut next_rank = 0usize;
        let mut summaries = AHashMap::<usize, NodeSummary>::with_capacity(topo.len());
        for &node in &topo {
            let ptr = Arc::as_ptr(node) as usize;
            let summary = match node.as_ref() {
                OccurrenceExpr::Leaf(leaf) => {
                    let rank = next_rank;
                    next_rank += 1;
                    let entries = leaf
                        .oriented_entries()
                        .map(|(slot, total, base, dual)| {
                            let key_id = key_slots
                                .binary_search_by(|probe| Self::compare(probe, &slot))
                                .expect("registered leaf key")
                                as u32;
                            (
                                key_id,
                                slot,
                                total.min(3) as u8,
                                base.min(3) as u8,
                                dual.min(3) as u8,
                            )
                        })
                        .collect::<Vec<_>>();
                    let tree = arena.build_leaf(rank, &entries, bit_depth, 0);
                    NodeSummary {
                        tree,
                        overflow: leaf.overflow.map(|slot| (rank, slot)),
                    }
                }
                OccurrenceExpr::Product(_) | OccurrenceExpr::Alternatives(_) => {
                    let mode = if matches!(node.as_ref(), OccurrenceExpr::Product(_)) {
                        OccurrenceMerge::Product
                    } else {
                        OccurrenceMerge::Alternatives
                    };
                    let mut overflow: Option<(usize, Slot<LibraryRep, AbstractIndex>)> = None;
                    let mut current_level = flat_kids[&ptr]
                        .iter()
                        .map(|child| {
                            let cptr = Arc::as_ptr(child) as usize;
                            let rem = remaining_uses.get_mut(&cptr).expect("counted child");
                            *rem -= 1;
                            let part = if *rem == 0 {
                                summaries.remove(&cptr).expect("evaluated child")
                            } else {
                                summaries[&cptr]
                            };
                            if let Some((rank, slot)) = part.overflow
                                && overflow.is_none_or(|(best_rank, _)| rank < best_rank)
                            {
                                overflow = Some((rank, slot));
                            }
                            part.tree
                        })
                        .collect::<Vec<_>>();
                    while current_level.len() > 1 {
                        let mut next_level = Vec::with_capacity(current_level.len().div_ceil(2));
                        let mut iter = current_level.into_iter();
                        while let Some(left) = iter.next() {
                            if let Some(right) = iter.next() {
                                next_level.push(arena.merge_pair(left, right, bit_depth, mode));
                            } else {
                                next_level.push(left);
                            }
                        }
                        current_level = next_level;
                    }
                    let tree = current_level.pop().unwrap_or(0);
                    let node_rank = next_rank;
                    next_rank += 1;
                    if overflow.is_none()
                        && let Some(slot) = arena.first_overflow(tree)
                    {
                        overflow = Some((node_rank, slot));
                    }
                    NodeSummary { tree, overflow }
                }
            };
            summaries.insert(ptr, summary);
        }

        let root_summary = summaries
            .remove(&(Arc::as_ptr(&root) as usize))
            .expect("evaluated root");
        let mut indices = Vec::with_capacity(key_slots.len());
        let mut dummies: SubSet<SlotIndex> = iter::empty().collect();
        let mut orientations = Vec::with_capacity(key_slots.len());
        let mut overflow = root_summary.overflow.map(|(_, slot)| slot);
        if root_summary.tree != 0 {
            let mut stack = vec![root_summary.tree];
            while let Some(id) = stack.pop() {
                if id == 0 {
                    continue;
                }
                match arena.nodes[id as usize] {
                    SegNode::Leaf {
                        slot,
                        count,
                        base,
                        dual,
                        ..
                    } => {
                        indices.push(slot);
                        dummies.push(count >= 2);
                        orientations.push((base.min(3)) | ((dual.min(3)) << 2));
                        if count > 2 {
                            overflow.get_or_insert(slot);
                        }
                    }
                    SegNode::Branch { left, right, .. } => {
                        stack.push(right);
                        stack.push(left);
                    }
                }
            }
        }
        Self {
            indices,
            dummies,
            orientations,
            overflow,
            selected_pair,
            expr: Some(root),
        }
    }

    pub(super) fn from_raw_entries(
        mut entries: Vec<(Slot<LibraryRep, AbstractIndex>, usize, usize, usize)>,
        mode: OccurrenceMerge,
        mut overflow: Option<Slot<LibraryRep, AbstractIndex>>,
        selected_pair: bool,
    ) -> Self {
        entries.retain(|&(_, count, base, dual)| count != 0 || base != 0 || dual != 0);
        if entries.is_empty() {
            return Self {
                overflow,
                selected_pair,
                ..Self::default()
            };
        }
        if !entries
            .windows(2)
            .all(|pair| Self::compare(&pair[0].0, &pair[1].0).is_lt())
        {
            entries.sort_by(|left, right| Self::compare(&left.0, &right.0));
        }
        let mut indices = Vec::with_capacity(entries.len());
        let mut dummies: SubSet<SlotIndex> = iter::empty().collect();
        let mut orientations = Vec::with_capacity(entries.len());
        let mut iter = entries.into_iter().peekable();
        while let Some((slot, mut count, mut base, mut dual)) = iter.next() {
            while let Some(&(_, next_count, next_base, next_dual)) = iter
                .peek()
                .filter(|&&(next_slot, _, _, _)| Self::compare(&slot, &next_slot).is_eq())
            {
                let _ = iter.next();
                if matches!(mode, OccurrenceMerge::Alternatives) {
                    count = count.max(next_count);
                    base = base.max(next_base);
                    dual = dual.max(next_dual);
                } else {
                    count = count.saturating_add(next_count);
                    base = base.saturating_add(next_base);
                    dual = dual.saturating_add(next_dual);
                }
            }
            indices.push(slot);
            dummies.push(count >= 2);
            orientations.push((base.min(3) as u8) | ((dual.min(3) as u8) << 2));
            if count > 2 {
                overflow.get_or_insert(slot);
            }
        }
        Self {
            indices,
            dummies,
            orientations,
            overflow,
            selected_pair,
            expr: None,
        }
    }

    fn build_product_expr<'a>(
        factors: impl IntoIterator<Item = &'a Self>,
    ) -> Option<Arc<OccurrenceExpr>> {
        let factors = factors.into_iter().collect::<Vec<_>>();
        if factors.iter().all(|factor| factor.expr.is_none()) {
            return None;
        }
        let mut flat_factors = Vec::new();
        let mut children = Vec::new();
        for factor in factors {
            if let Some(expr) = &factor.expr {
                if Arc::strong_count(expr) == 1
                    && let OccurrenceExpr::Product(inner) = expr.as_ref()
                    && inner.len() <= 8
                {
                    children.extend(inner.iter().cloned());
                } else {
                    children.push(Arc::clone(expr));
                }
            } else if !factor.is_empty() || factor.overflow.is_some() {
                flat_factors.push(factor);
            }
        }
        if !flat_factors.is_empty() {
            let flat = Self::merge_many_flat(flat_factors, OccurrenceMerge::Product);
            children.push(Arc::new(OccurrenceExpr::Leaf(flat)));
        }
        match children.len() {
            0 => None,
            1 => {
                let only = children.pop().expect("singleton");
                if matches!(only.as_ref(), OccurrenceExpr::Leaf(_)) {
                    None
                } else {
                    Some(only)
                }
            }
            _ => Some(Arc::new(OccurrenceExpr::Product(children))),
        }
    }

    fn build_alternatives_expr<'a>(
        branches: impl IntoIterator<Item = &'a Self>,
    ) -> Option<Arc<OccurrenceExpr>> {
        let branches = branches.into_iter().collect::<Vec<_>>();
        let mut flat_leaves = Vec::<Self>::new();
        let mut complex_nodes = Vec::<Arc<OccurrenceExpr>>::new();
        let mut seen_complex = AHashSet::<usize>::with_capacity(branches.len());
        for branch in branches {
            match branch.expr.as_ref() {
                None => flat_leaves.push(branch.without_expr()),
                Some(expr) => {
                    if Arc::strong_count(expr) == 1
                        && let OccurrenceExpr::Alternatives(inner) = expr.as_ref()
                        && inner.len() <= 8
                    {
                        for child in inner {
                            if Arc::strong_count(child) == 1
                                && let OccurrenceExpr::Leaf(leaf) = child.as_ref()
                                && leaf.indices.len() <= 8
                            {
                                flat_leaves.push(leaf.without_expr());
                            } else if seen_complex.insert(Arc::as_ptr(child) as usize) {
                                complex_nodes.push(Arc::clone(child));
                            }
                        }
                    } else if seen_complex.insert(Arc::as_ptr(expr) as usize) {
                        complex_nodes.push(Arc::clone(expr));
                    }
                }
            }
        }
        flat_leaves = Self::prune_flat_alternatives(flat_leaves);
        if complex_nodes.is_empty() && flat_leaves.len() <= 1 {
            return None;
        }
        let mut children = Vec::with_capacity(flat_leaves.len() + complex_nodes.len());
        children.extend(
            flat_leaves
                .into_iter()
                .map(|leaf| Arc::new(OccurrenceExpr::Leaf(leaf))),
        );
        children.extend(complex_nodes);
        if children.len() == 1 {
            let only = children.pop().expect("singleton");
            if matches!(only.as_ref(), OccurrenceExpr::Leaf(_)) {
                None
            } else {
                Some(only)
            }
        } else {
            Some(Arc::new(OccurrenceExpr::Alternatives(children)))
        }
    }

    /// Drop flat alternatives which another flat alternative bounds.
    ///
    /// Pairwise dominance is quadratic and only runs on at most 16 leaves,
    /// keeping the first of identical leaves. Above that, identical leaves
    /// first coalesce with a stable sort, keeping the first in order and with
    /// it the representative orientations of its keys. Projections and
    /// relabellings make distinct branches identical, so this keeps successive
    /// operations from accumulating copies.
    fn prune_flat_alternatives(mut leaves: Vec<Self>) -> Vec<Self> {
        if leaves.len() > 16 {
            let mut order = (0..leaves.len()).collect::<Vec<_>>();
            order.sort_by(|&left, &right| leaves[left].cmp_branch(&leaves[right]));
            let mut keep = vec![true; leaves.len()];
            for pair in order.windows(2) {
                if leaves[pair[0]].cmp_branch(&leaves[pair[1]]).is_eq() {
                    keep[pair[1]] = false;
                }
            }
            let mut keep = keep.into_iter();
            leaves.retain(|_| keep.next().expect("one flag per leaf"));
        }
        if leaves.len() > 16 {
            return leaves;
        }
        let mut pruned = Vec::<Self>::with_capacity(leaves.len());
        for candidate in leaves {
            if pruned
                .iter()
                .any(|existing| candidate.is_bounded_by(existing))
            {
                continue;
            }
            pruned.retain(|existing| !existing.is_bounded_by(&candidate));
            pruned.push(candidate);
        }
        pruned
    }

    /// Total order on the flags and collision bounds of a flat branch. Equal
    /// branches differ at most in the orientation of their representatives.
    fn cmp_branch(&self, other: &Self) -> CmpOrdering {
        self.selected_pair
            .cmp(&other.selected_pair)
            .then_with(|| match (self.overflow, other.overflow) {
                (Some(left), Some(right)) => Self::compare(&left, &right),
                (left, right) => left.is_some().cmp(&right.is_some()),
            })
            .then_with(|| self.indices.len().cmp(&other.indices.len()))
            .then_with(|| {
                self.oriented_entries()
                    .zip(other.oriented_entries())
                    .map(
                        |(
                            (left, total, base, dual),
                            (right, other_total, other_base, other_dual),
                        )| {
                            Self::compare(&left, &right).then((total, base, dual).cmp(&(
                                other_total,
                                other_base,
                                other_dual,
                            )))
                        },
                    )
                    .find(|ordering| ordering.is_ne())
                    .unwrap_or(CmpOrdering::Equal)
            })
    }

    pub(super) fn set_product_expr<'a>(&mut self, factors: impl IntoIterator<Item = &'a Self>) {
        self.expr = Self::build_product_expr(factors);
    }

    fn merge_many_flat<'a>(
        items: impl IntoIterator<Item = &'a Self>,
        mode: OccurrenceMerge,
    ) -> Self {
        let mut entries = Vec::new();
        let mut overflow = None;
        let mut selected_pair = false;
        for item in items {
            overflow = overflow.or(item.overflow);
            selected_pair |= item.selected_pair;
            entries.extend(item.oriented_entries());
        }
        Self::from_raw_entries(entries, mode, overflow, selected_pair)
    }

    pub(super) fn merge_many(items: impl IntoIterator<Item = Self>, mode: OccurrenceMerge) -> Self {
        let mut items = items.into_iter().collect::<Vec<_>>();
        match items.len() {
            0 => return Self::default(),
            1 => return items.pop().expect("singleton"),
            2 => {
                let right = items.pop().expect("right");
                let left = items.pop().expect("left");
                return left.merge(&right, mode);
            }
            _ => {}
        }
        let mut result = Self::merge_many_flat(items.iter(), mode);
        result.expr = match mode {
            OccurrenceMerge::Product => Self::build_product_expr(items.iter()),
            OccurrenceMerge::Alternatives => Self::build_alternatives_expr(items.iter()),
        };
        result
    }

    fn transform_expr<E>(
        &self,
        leaf_fn: &mut impl FnMut(&Self) -> Result<Self, E>,
    ) -> Result<Self, E> {
        let Some(root) = &self.expr else {
            return leaf_fn(self);
        };
        let (in_degree, topo) = Self::collect_flat_dag(root);
        let mut flat_kids = AHashMap::<usize, Vec<&Arc<OccurrenceExpr>>>::new();
        let mut remaining_uses = AHashMap::<usize, usize>::with_capacity(topo.len());
        remaining_uses.insert(Arc::as_ptr(root) as usize, 1);
        for &node in &topo {
            if matches!(
                node.as_ref(),
                OccurrenceExpr::Product(_) | OccurrenceExpr::Alternatives(_)
            ) {
                let kids = Self::flattened_children(node, &in_degree);
                for &child in &kids {
                    *remaining_uses
                        .entry(Arc::as_ptr(child) as usize)
                        .or_default() += 1;
                }
                flat_kids.insert(Arc::as_ptr(node) as usize, kids);
            }
        }
        let mut values = AHashMap::<usize, BuiltOccurrenceExpr>::with_capacity(topo.len());
        // Nodes whose leaves all map to themselves keep their identity, so
        // pointer deduplication still recognises them beside their source.
        let mut unchanged = AHashSet::<usize>::new();
        for &node in &topo {
            let ptr = Arc::as_ptr(node) as usize;
            let (evaluated, same) = match node.as_ref() {
                OccurrenceExpr::Leaf(leaf) => {
                    let mapped = leaf_fn(leaf)?;
                    let same = mapped.expr.is_none() && mapped.same_flat(leaf);
                    (BuiltOccurrenceExpr::from_occurrences(mapped), same)
                }
                OccurrenceExpr::Product(_) | OccurrenceExpr::Alternatives(_) => {
                    let mode = if matches!(node.as_ref(), OccurrenceExpr::Product(_)) {
                        OccurrenceMerge::Product
                    } else {
                        OccurrenceMerge::Alternatives
                    };
                    let kids = &flat_kids[&ptr];
                    let same = kids
                        .iter()
                        .all(|child| unchanged.contains(&(Arc::as_ptr(child) as usize)));
                    let parts = kids
                        .iter()
                        .map(|child| {
                            let cptr = Arc::as_ptr(child) as usize;
                            let rem = remaining_uses.get_mut(&cptr).expect("counted child");
                            *rem -= 1;
                            if *rem == 0 {
                                values.remove(&cptr).expect("evaluated child")
                            } else {
                                values[&cptr].clone()
                            }
                        })
                        .collect::<Vec<_>>();
                    if same {
                        let mut selected_pair = false;
                        let mut has_alternatives = matches!(mode, OccurrenceMerge::Alternatives);
                        for part in &parts {
                            match part {
                                BuiltOccurrenceExpr::Flat(leaf) => {
                                    selected_pair |= leaf.selected_pair;
                                }
                                BuiltOccurrenceExpr::Complex {
                                    selected_pair: sp,
                                    has_alternatives: ha,
                                    ..
                                } => {
                                    selected_pair |= sp;
                                    has_alternatives |= ha;
                                }
                            }
                        }
                        let reused = BuiltOccurrenceExpr::Complex {
                            expr: Arc::clone(node),
                            selected_pair,
                            has_alternatives,
                        };
                        (reused, true)
                    } else {
                        (BuiltOccurrenceExpr::combine(parts, mode), false)
                    }
                }
            };
            if same {
                unchanged.insert(ptr);
            }
            let shared = remaining_uses.get(&ptr).copied().unwrap_or(0) > 1;
            let evaluated = match evaluated {
                BuiltOccurrenceExpr::Flat(leaf)
                    if same && shared && (!leaf.is_empty() || leaf.overflow.is_some()) =>
                {
                    BuiltOccurrenceExpr::from_arc(node)
                }
                other => other.share_if_needed(shared),
            };
            values.insert(ptr, evaluated);
        }
        let mut result = values
            .remove(&(Arc::as_ptr(root) as usize))
            .expect("evaluated root")
            .into_occurrences();
        result.selected_pair |= self.selected_pair;
        Ok(result)
    }

    fn without_open_ports(&self) -> Result<Self, TensorCompositionError> {
        self.transform_expr(&mut |leaf| {
            let mut entries = Vec::with_capacity(leaf.indices.len());
            for (slot, count, base, dual) in leaf.oriented_entries() {
                if !CookSettings::index_has_open_port(slot.aind())
                    .map_err(TensorCompositionError::from)?
                {
                    entries.push((slot, count, base, dual));
                }
            }
            Ok(Self::from_raw_entries(
                entries,
                OccurrenceMerge::Product,
                None,
                leaf.selected_pair,
            ))
        })
    }

    /// Combine admitted construction metadata without inspecting result syntax.
    pub(crate) fn product(
        sources: &[&SymbolicTensor<PartialStructure>],
    ) -> Result<Self, TensorCompositionError> {
        if let [left, right] = sources
            && !left.structure.has_unresolved_ports()
            && !right.structure.has_unresolved_ports()
        {
            let left = left
                .explicit_index_occurrences()
                .map_err(TensorCompositionError::from)?;
            let right = right
                .explicit_index_occurrences()
                .map_err(TensorCompositionError::from)?;
            let result = left.merge(right, OccurrenceMerge::Product);
            result.validate()?;
            return Ok(result);
        }
        let mut factors = Vec::with_capacity(sources.len());
        let mut owned = Vec::new();
        for source in sources {
            if source.structure.has_unresolved_ports() {
                owned.push(source.explicit_index_occurrences()?.without_open_ports()?);
            }
        }
        let mut owned_iter = owned.into_iter();
        for source in sources {
            if source.structure.has_unresolved_ports() {
                factors.push(owned_iter.next().expect("filtered positional factor"));
            } else {
                factors.push(source.explicit_index_occurrences()?.clone());
            }
        }
        let result = Self::merge_many(factors, OccurrenceMerge::Product);
        result.validate()?;
        Ok(result)
    }

    /// Seed explicitly declared public ports, including the nominal ports of zero.
    pub(crate) fn from_interface(interface: &PartialStructure) -> Self {
        let mut entries = Vec::with_capacity(interface.logical_slots().len());
        for slot in interface.logical_slots() {
            if let PartialIndex::Explicit(index) = slot.aind {
                let explicit = slot.rep().slot(index);
                let (base, dual) = if !explicit.rep().rep.is_base() {
                    (0, 1)
                } else {
                    (1, 0)
                };
                entries.push((explicit, 1, base, dual));
            }
        }
        Self::from_raw_entries(entries, OccurrenceMerge::Product, None, false)
    }

    /// History of a product whose graph edges contract `left` with `right`.
    ///
    /// With both retained `interfaces`, the product of the two projections
    /// records collisions between the exported ports. The result is always the
    /// branch maximum with both source histories, so later collisions and
    /// relabelling still observe every identity that either side bound,
    /// including an overflow which only the root of a source records.
    pub(crate) fn contracted(
        left: &Self,
        right: &Self,
        interfaces: Option<(&PartialStructure, &PartialStructure)>,
    ) -> Self {
        let mut history = interfaces.map_or_else(Self::default, |(left_scope, right_scope)| {
            let mut active = left.scoped(left_scope);
            active.append(&right.scoped(right_scope));
            active
        });
        history.branch_max(left);
        history.branch_max(right);
        history
    }

    /// Export only identities which can meet the surrounding multiplicative scope.
    ///
    /// The projection is the branch maximum of the declared boundary and of
    /// every additive branch of this history, each filtered to the boundary's
    /// collision keys. An overflow which only the root records, as for
    /// `Alternatives(x², y²) * x`, is lost when its key is filtered out.
    pub(crate) fn scoped(&self, interface: &PartialStructure) -> Self {
        self.projected(&Self::from_interface(interface))
    }

    /// The branch maximum of `boundary` and of every additive branch of this
    /// history filtered to the collision keys of `boundary`, as
    /// [`Self::scoped`] projects onto a declared interface.
    pub(crate) fn projected(&self, boundary: &Self) -> Self {
        // Alternatives take maxima and products saturating sums per key and
        // orientation, so the root summary bounds every branch, and filtering
        // per key preserves that bound. When the boundary also bounds the
        // filtered root, it dominates every filtered branch and no branch
        // correlation remains observable. The filtered root keeps its flags
        // and representatives, and a retained overflow is never bounded.
        let mut summary = self.without_expr();
        summary.retain_flat(&mut |slot| boundary.count(*slot) != 0);
        if self.expr.is_none() || summary.is_bounded_by(boundary) {
            summary.branch_max(boundary);
            summary
        } else {
            self.project_exactly(boundary)
        }
    }

    /// Filter every leaf of the history to the keys of `boundary`, keeping the
    /// additive structure, and take its branch maximum with `boundary`.
    fn project_exactly(&self, boundary: &Self) -> Self {
        let mut result = self
            .transform_expr(&mut |leaf| {
                #[cfg(test)]
                SCOPED_PROJECTION_LEAVES.with(|count| count.set(count.get() + 1));
                let mut filtered = leaf.without_expr();
                filtered.retain_flat(&mut |slot| boundary.count(*slot) != 0);
                Ok::<_, Infallible>(filtered)
            })
            .expect("infallible");
        result.branch_max(boundary);
        result
    }

    /// Identities which a normalized payload contracts in its outermost product.
    ///
    /// A root sum closes each of its terms, so its history needs only the
    /// boundary ports. Normalization can instead collapse a sum to one product
    /// (`s + s` to `2*s`, `(s + x) - x` to `s`), and expansion can cancel every
    /// other term. Pairs which a summand closed then meet surrounding factors.
    pub(crate) fn root_product(payload: AtomView<'_>) -> Option<Self> {
        (!matches!(payload, AtomView::Add(_)) && !payload.is_zero())
            .then(|| Self::from_atom(payload, &mut SlotMatcher::default()))
    }

    /// Transport every retained identity with the same mapping as the free ports.
    pub(crate) fn mapped<E>(
        &self,
        mut map: impl FnMut(
            Slot<LibraryRep, AbstractIndex>,
        ) -> Result<Slot<LibraryRep, AbstractIndex>, E>,
    ) -> Result<Self, E> {
        self.transform_expr(&mut |leaf| leaf.mapped_flat(&mut map))
    }

    fn mapped_flat<E>(
        &self,
        map: &mut impl FnMut(
            Slot<LibraryRep, AbstractIndex>,
        ) -> Result<Slot<LibraryRep, AbstractIndex>, E>,
    ) -> Result<Self, E> {
        let mut fixed_entries = Vec::with_capacity(self.indices.len() * 2);
        let mut slot_factors = Vec::<Self>::new();
        for (slot, total, base, dual) in self.oriented_entries() {
            let representation = slot.rep().base();
            let mapped_base = if base != 0 {
                Some(map(representation.slot(slot.aind()))?)
            } else {
                None
            };
            let mapped_dual = if dual != 0 {
                Some(map(representation.dual().slot(slot.aind()))?)
            } else {
                None
            };
            match (mapped_base, mapped_dual) {
                (Some(left), Some(right)) if Self::compare(&left, &right).is_eq() => {
                    let mut bounds = [0usize; 2];
                    for (mapped_slot, count) in [(left, base), (right, dual)] {
                        let orientation = usize::from(!mapped_slot.rep().rep.is_base());
                        bounds[orientation] = bounds[orientation].saturating_add(count).min(total);
                    }
                    let mapped_rep = left.rep().base();
                    let representative = if bounds[0] != 0 {
                        mapped_rep.slot(left.aind())
                    } else {
                        mapped_rep.dual().slot(left.aind())
                    };
                    fixed_entries.push((representative, total, bounds[0], bounds[1]));
                }
                (Some(left), Some(right)) if base.saturating_add(dual) > total => {
                    let target_sum = total.min(base.saturating_add(dual));
                    let min_b = target_sum.saturating_sub(dual);
                    let max_b = base.min(target_sum);
                    let mut choices = Vec::with_capacity(max_b - min_b + 1);
                    for u_b in min_b..=max_b {
                        let u_d = target_sum - u_b;
                        let mut branch_entries = Vec::with_capacity(2);
                        for (mapped_slot, count) in [(left, u_b), (right, u_d)] {
                            if count > 0 {
                                let (b, d) = if !mapped_slot.rep().rep.is_base() {
                                    (0, count)
                                } else {
                                    (count, 0)
                                };
                                branch_entries.push((mapped_slot, count, b, d));
                            }
                        }
                        choices.push(Self::from_raw_entries(
                            branch_entries,
                            OccurrenceMerge::Product,
                            None,
                            false,
                        ));
                    }
                    slot_factors.push(Self::merge_many(choices, OccurrenceMerge::Alternatives));
                }
                (left, right) => {
                    for (mapped_slot, count) in [(left, base), (right, dual)] {
                        if let Some(mapped_slot) = mapped_slot
                            && count > 0
                        {
                            let (b, d) = if !mapped_slot.rep().rep.is_base() {
                                (0, count)
                            } else {
                                (count, 0)
                            };
                            fixed_entries.push((mapped_slot, count, b, d));
                        }
                    }
                }
            }
        }
        let fixed = Self::from_raw_entries(
            fixed_entries,
            OccurrenceMerge::Product,
            None,
            self.selected_pair,
        );
        if slot_factors.is_empty() {
            Ok(fixed)
        } else {
            if !fixed.is_empty() || fixed.selected_pair || fixed.overflow.is_some() {
                slot_factors.push(fixed);
            }
            Ok(Self::merge_many(slot_factors, OccurrenceMerge::Product))
        }
    }

    fn oriented_counts(&self, slot: Slot<LibraryRep, AbstractIndex>) -> (usize, usize, usize) {
        self.indices
            .binary_search_by(|candidate| Self::compare(candidate, &slot))
            .ok()
            .map_or((0, 0, 0), |position| {
                let count = if self
                    .overflow
                    .is_some_and(|overflow| Self::compare(&overflow, &slot).is_eq())
                {
                    3
                } else {
                    1 + usize::from(self.dummies[SlotIndex(position)])
                };
                let bounds = self.orientations[position];
                (
                    count,
                    usize::from(bounds & 3),
                    usize::from((bounds >> 2) & 3),
                )
            })
    }

    /// Partition unwritten entries of a single branch over its surviving `written`
    /// counterpart into multiplicative counts (`s_total > w_total`) and alternative
    /// orientation bounds (`s_total == w_total`), moving every unwritten selected
    /// dummy to `target`.
    pub(crate) fn excess_over(
        &self,
        written: &Self,
        target: WrapTarget<'_>,
        select: impl Fn(Slot<LibraryRep, AbstractIndex>) -> bool,
    ) -> (Self, Self) {
        let mut product_entries = Vec::new();
        let mut alt_entries = Vec::new();
        for (slot, s_total, s_base, s_dual) in self.oriented_entries() {
            let representation = slot.rep().base();
            if matches!(slot.aind(), AbstractIndex::Open { .. })
                || !select(representation.slot(slot.aind()))
            {
                // Unselected identities do not move; merging their full retained
                // bound via `branch_max` preserves history without double-counting
                // pairs newly exposed by a scope collapse.
                alt_entries.push((slot, s_total, s_base, s_dual));
                continue;
            }
            let (w_total, w_base, w_dual) = written.oriented_counts(slot);
            let extra_total = s_total.saturating_sub(w_total);
            let mut extra_base = s_base.saturating_sub(w_base);
            let extra_dual = s_dual.saturating_sub(w_dual);
            if extra_total > 0 && extra_base == 0 && extra_dual == 0 {
                extra_base = extra_total;
            }
            if extra_total == 0 && extra_base == 0 && extra_dual == 0 {
                continue;
            }
            let scoped_aind = target.index(slot);
            let representative = if extra_base != 0 {
                representation.slot(scoped_aind)
            } else {
                representation.dual().slot(scoped_aind)
            };
            if extra_total > 0 {
                product_entries.push((
                    representative,
                    extra_total,
                    extra_base.min(extra_total),
                    extra_dual.min(extra_total),
                ));
                if extra_base > extra_total || extra_dual > extra_total {
                    let alt_total = extra_total.max(extra_base).max(extra_dual);
                    alt_entries.push((representative, alt_total, extra_base, extra_dual));
                }
            } else {
                alt_entries.push((
                    representative,
                    extra_base.max(extra_dual),
                    extra_base,
                    extra_dual,
                ));
            }
        }
        (
            Self::from_raw_entries(product_entries, OccurrenceMerge::Product, None, false),
            Self::from_raw_entries(
                alt_entries,
                OccurrenceMerge::Product,
                None,
                self.selected_pair,
            ),
        )
    }

    /// Scope every non-external dummy use while preserving factored additive
    /// choices across fibres (`Alternatives` / `Product` DAG structure), so
    /// subsequent renamings or outer scope wrappings never conflate mutually
    /// exclusive branch occurrences into simultaneous product occurrences.
    #[cfg(all(test, feature = "bincode"))]
    pub(crate) fn scoped_dummies<S: BuildHasher>(
        &self,
        external_counts: &HashMap<Slot<LibraryRep, AbstractIndex>, usize, S>,
        scope: Symbol,
    ) -> Self {
        self.scoped_dummies_matching(external_counts, WrapTarget::Scope(scope), |_| true)
    }

    /// Move every use of an identity which `select` accepts to `target`,
    /// beyond the uses which `external_counts` keeps, so that mutually
    /// exclusive branch occurrences stay alternatives.
    pub(crate) fn scoped_dummies_matching<S: BuildHasher>(
        &self,
        external_counts: &HashMap<Slot<LibraryRep, AbstractIndex>, usize, S>,
        target: WrapTarget<'_>,
        select: impl Fn(Slot<LibraryRep, AbstractIndex>) -> bool,
    ) -> Self {
        let Some(root) = &self.expr else {
            return self.scoped_dummies_with(
                |slot| external_counts.get(&slot).copied().unwrap_or(0),
                target,
                &select,
            );
        };
        if external_counts.is_empty() {
            return self
                .mapped(|slot| {
                    Ok::<_, Infallible>(
                        if matches!(slot.aind(), AbstractIndex::Open { .. })
                            || !select(slot.rep().base().slot(slot.aind()))
                        {
                            slot
                        } else {
                            slot.rep().slot(target.index(slot))
                        },
                    )
                })
                .expect("infallible");
        }

        let mut split_external = BTreeSet::<OrientedKey>::new();
        for (&slot, &ext) in external_counts {
            if ext == 0 || !select(slot.rep().base().slot(slot.aind())) {
                continue;
            }
            let (_, agg_base, agg_dual) = self.oriented_counts(slot);
            let agg = if !slot.rep().rep.is_base() {
                agg_dual
            } else {
                agg_base
            };
            if agg > ext {
                split_external.insert(OrientedKey(slot));
            }
        }
        if split_external.is_empty() {
            return self
                .transform_expr(&mut |leaf| {
                    Ok::<_, Infallible>(leaf.scoped_dummies_with(
                        |slot| external_counts.get(&slot).copied().unwrap_or(0),
                        target,
                        &select,
                    ))
                })
                .expect("infallible");
        }

        let split_slots = split_external.into_iter().collect::<Vec<_>>();
        let bit_depth = if split_slots.len() <= 1 {
            0
        } else {
            usize::BITS - (split_slots.len() - 1).leading_zeros()
        };

        #[derive(Clone, Copy, Eq, Hash, Ord, PartialEq, PartialOrd)]
        struct BoundsRef {
            id: u32,
            zero_min: bool,
        }

        impl BoundsRef {
            const EMPTY: Self = Self {
                id: 0,
                zero_min: false,
            };

            fn with_zero_min(self) -> Self {
                if self.id == 0 {
                    Self::EMPTY
                } else {
                    Self {
                        id: self.id,
                        zero_min: true,
                    }
                }
            }
        }

        #[derive(Clone, Copy, Eq, Hash, PartialEq)]
        enum BoundsKey {
            Leaf { min_u: u8, max_u: u8 },
            Branch { left: BoundsRef, right: BoundsRef },
        }

        #[derive(Clone, Copy)]
        enum BoundsNode {
            Leaf {
                min_u: u8,
                max_u: u8,
            },
            Branch {
                left: BoundsRef,
                right: BoundsRef,
                var_count: u32,
                any_count: u32,
            },
        }

        type BoundsPair = (BoundsRef, BoundsRef);

        struct BoundsArena {
            nodes: Vec<BoundsNode>,
            interned: AHashMap<BoundsKey, u32>,
            alt_memo: AHashMap<BoundsPair, BoundsRef>,
            prod_memo: AHashMap<BoundsPair, BoundsRef>,
            var_union_memo: AHashMap<BoundsPair, BoundsRef>,
            mask_memo: AHashMap<BoundsPair, BoundsRef>,
            overlap_memo: AHashMap<BoundsPair, bool>,
        }

        impl BoundsArena {
            fn new() -> Self {
                Self {
                    nodes: vec![BoundsNode::Branch {
                        left: BoundsRef::EMPTY,
                        right: BoundsRef::EMPTY,
                        var_count: 0,
                        any_count: 0,
                    }],
                    interned: AHashMap::new(),
                    alt_memo: AHashMap::new(),
                    prod_memo: AHashMap::new(),
                    var_union_memo: AHashMap::new(),
                    mask_memo: AHashMap::new(),
                    overlap_memo: AHashMap::new(),
                }
            }

            fn var_count(&self, bref: BoundsRef) -> u32 {
                if bref.id == 0 {
                    return 0;
                }
                match self.nodes[bref.id as usize] {
                    BoundsNode::Leaf { min_u, max_u } => {
                        u32::from((if bref.zero_min { 0 } else { min_u }) < max_u)
                    }
                    BoundsNode::Branch {
                        var_count,
                        any_count,
                        ..
                    } => {
                        if bref.zero_min {
                            any_count
                        } else {
                            var_count
                        }
                    }
                }
            }

            fn any_count(&self, bref: BoundsRef) -> u32 {
                if bref.id == 0 {
                    return 0;
                }
                match self.nodes[bref.id as usize] {
                    BoundsNode::Leaf { .. } => 1,
                    BoundsNode::Branch { any_count, .. } => any_count,
                }
            }

            fn alloc_leaf(&mut self, min_u: u8, max_u: u8) -> BoundsRef {
                if max_u == 0 {
                    return BoundsRef::EMPTY;
                }
                let key = BoundsKey::Leaf { min_u, max_u };
                if let Some(&id) = self.interned.get(&key) {
                    return BoundsRef {
                        id,
                        zero_min: false,
                    };
                }
                let id = self.nodes.len() as u32;
                self.nodes.push(BoundsNode::Leaf { min_u, max_u });
                self.interned.insert(key, id);
                BoundsRef {
                    id,
                    zero_min: false,
                }
            }

            fn alloc_branch(&mut self, left: BoundsRef, right: BoundsRef) -> BoundsRef {
                if left.id == 0 && right.id == 0 {
                    return BoundsRef::EMPTY;
                }
                let key = BoundsKey::Branch { left, right };
                if let Some(&id) = self.interned.get(&key) {
                    return BoundsRef {
                        id,
                        zero_min: false,
                    };
                }
                let var_count = self.var_count(left) + self.var_count(right);
                let any_count = self.any_count(left) + self.any_count(right);
                let id = self.nodes.len() as u32;
                self.nodes.push(BoundsNode::Branch {
                    left,
                    right,
                    var_count,
                    any_count,
                });
                self.interned.insert(key, id);
                BoundsRef {
                    id,
                    zero_min: false,
                }
            }

            fn leaf_bounds(&self, bref: BoundsRef) -> (u8, u8) {
                let BoundsNode::Leaf { min_u, max_u } = self.nodes[bref.id as usize] else {
                    unreachable!("zero depth holds leaves");
                };
                (if bref.zero_min { 0 } else { min_u }, max_u)
            }

            fn branch_children(&self, bref: BoundsRef) -> (BoundsRef, BoundsRef) {
                let BoundsNode::Branch { left, right, .. } = self.nodes[bref.id as usize] else {
                    unreachable!("non-zero depth holds branches");
                };
                if bref.zero_min {
                    (left.with_zero_min(), right.with_zero_min())
                } else {
                    (left, right)
                }
            }

            fn build_leaf(
                &mut self,
                entries: &[(u32, u8, u8)],
                depth: u32,
                prefix: u32,
            ) -> BoundsRef {
                if entries.is_empty() {
                    return BoundsRef::EMPTY;
                }
                if depth == 0 {
                    let (_, min_u, max_u) = entries[0];
                    return self.alloc_leaf(min_u, max_u);
                }
                let mid = prefix | (1u32 << (depth - 1));
                let split = entries.partition_point(|&(sid, _, _)| sid < mid);
                let left = self.build_leaf(&entries[..split], depth - 1, prefix);
                let right = self.build_leaf(&entries[split..], depth - 1, mid);
                self.alloc_branch(left, right)
            }

            fn get_min_max(&self, mut bref: BoundsRef, sid: u32, mut depth: u32) -> (u8, u8) {
                if bref.id == 0 {
                    return (0, 0);
                }
                while depth > 0 {
                    if bref.id == 0 {
                        return (0, 0);
                    }
                    let (left, right) = self.branch_children(bref);
                    depth -= 1;
                    bref = if (sid >> depth) & 1 == 0 { left } else { right };
                }
                if bref.id == 0 {
                    (0, 0)
                } else {
                    self.leaf_bounds(bref)
                }
            }

            fn has_common_var(&mut self, a: BoundsRef, b: BoundsRef, depth: u32) -> bool {
                if self.var_count(a) == 0 || self.var_count(b) == 0 {
                    return false;
                }
                if a == b {
                    return true;
                }
                let pair = if a <= b { (a, b) } else { (b, a) };
                if let Some(&cached) = self.overlap_memo.get(&pair) {
                    return cached;
                }
                let overlaps = if depth == 0 {
                    true
                } else {
                    let (al, ar) = self.branch_children(a);
                    let (bl, br) = self.branch_children(b);
                    self.has_common_var(al, bl, depth - 1) || self.has_common_var(ar, br, depth - 1)
                };
                self.overlap_memo.insert(pair, overlaps);
                overlaps
            }

            fn merge_var(&mut self, a: BoundsRef, b: BoundsRef, depth: u32) -> BoundsRef {
                if self.var_count(a) == 0 {
                    return if self.var_count(b) == 0 {
                        BoundsRef::EMPTY
                    } else {
                        b
                    };
                }
                if self.var_count(b) == 0 || a == b {
                    return a;
                }
                let pair = if a <= b { (a, b) } else { (b, a) };
                if let Some(&cached) = self.var_union_memo.get(&pair) {
                    return cached;
                }
                let merged = if depth == 0 {
                    self.alloc_leaf(0, 1)
                } else {
                    let (al, ar) = self.branch_children(a);
                    let (bl, br) = self.branch_children(b);
                    let left = self.merge_var(al, bl, depth - 1);
                    let right = self.merge_var(ar, br, depth - 1);
                    self.alloc_branch(left, right)
                };
                self.var_union_memo.insert(pair, merged);
                merged
            }

            fn merge_var_many(&mut self, refs: &[BoundsRef], depth: u32) -> BoundsRef {
                let mut current = refs.to_vec();
                while current.len() > 1 {
                    let mut next = Vec::with_capacity(current.len().div_ceil(2));
                    let mut iter = current.into_iter();
                    while let Some(left) = iter.next() {
                        if let Some(right) = iter.next() {
                            next.push(self.merge_var(left, right, depth));
                        } else {
                            next.push(left);
                        }
                    }
                    current = next;
                }
                current
                    .pop()
                    .filter(|&bref| self.var_count(bref) > 0)
                    .unwrap_or(BoundsRef::EMPTY)
            }

            fn mask_to(&mut self, a: BoundsRef, mask: BoundsRef, depth: u32) -> BoundsRef {
                if a.id == 0 || mask.id == 0 {
                    return BoundsRef::EMPTY;
                }
                let mask = BoundsRef {
                    id: mask.id,
                    zero_min: false,
                };
                if a.id == mask.id {
                    return a;
                }
                if let Some(&cached) = self.mask_memo.get(&(a, mask)) {
                    return cached;
                }
                let masked = if depth == 0 {
                    a
                } else {
                    let (al, ar) = self.branch_children(a);
                    let (ml, mr) = self.branch_children(mask);
                    let left = self.mask_to(al, ml, depth - 1);
                    let right = self.mask_to(ar, mr, depth - 1);
                    if left == al && right == ar {
                        self.mask_memo.insert((a, mask), a);
                        return a;
                    }
                    self.alloc_branch(left, right)
                };
                self.mask_memo.insert((a, mask), masked);
                masked
            }

            fn merge_alt(&mut self, a: BoundsRef, b: BoundsRef, depth: u32) -> BoundsRef {
                if a.id == 0 {
                    return b.with_zero_min();
                }
                if b.id == 0 {
                    return a.with_zero_min();
                }
                if a == b {
                    return a;
                }
                if let Some(&cached) = self.alt_memo.get(&(a, b)) {
                    return cached;
                }
                let merged = if depth == 0 {
                    let (lo1, hi1) = self.leaf_bounds(a);
                    let (lo2, hi2) = self.leaf_bounds(b);
                    let (lo, hi) = (lo1.min(lo2), hi1.max(hi2));
                    if (lo, hi) == (lo1, hi1) {
                        self.alt_memo.insert((a, b), a);
                        return a;
                    }
                    if (lo, hi) == (lo2, hi2) {
                        self.alt_memo.insert((a, b), b);
                        return b;
                    }
                    self.alloc_leaf(lo, hi)
                } else {
                    let (al, ar) = self.branch_children(a);
                    let (bl, br) = self.branch_children(b);
                    let left = self.merge_alt(al, bl, depth - 1);
                    let right = self.merge_alt(ar, br, depth - 1);
                    if left == al && right == ar {
                        self.alt_memo.insert((a, b), a);
                        return a;
                    }
                    if left == bl && right == br {
                        self.alt_memo.insert((a, b), b);
                        return b;
                    }
                    self.alloc_branch(left, right)
                };
                self.alt_memo.insert((a, b), merged);
                merged
            }

            fn merge_alt_many(&mut self, refs: &[BoundsRef], depth: u32) -> BoundsRef {
                let mut current = refs.to_vec();
                while current.len() > 1 {
                    let mut next = Vec::with_capacity(current.len().div_ceil(2));
                    let mut iter = current.into_iter();
                    while let Some(left) = iter.next() {
                        if let Some(right) = iter.next() {
                            next.push(self.merge_alt(left, right, depth));
                        } else {
                            next.push(left);
                        }
                    }
                    current = next;
                }
                current.pop().unwrap_or(BoundsRef::EMPTY)
            }

            fn merge_prod(&mut self, a: BoundsRef, b: BoundsRef, depth: u32) -> BoundsRef {
                if a.id == 0 {
                    return b;
                }
                if b.id == 0 {
                    return a;
                }
                if let Some(&cached) = self.prod_memo.get(&(a, b)) {
                    return cached;
                }
                #[cfg(test)]
                BOUNDS_PROD_MERGES.with(|count| count.set(count.get() + 1));
                let merged = if depth == 0 {
                    let (lo1, hi1) = self.leaf_bounds(a);
                    let (lo2, hi2) = self.leaf_bounds(b);
                    self.alloc_leaf(
                        lo1.saturating_add(lo2).min(3),
                        hi1.saturating_add(hi2).min(3),
                    )
                } else {
                    let (al, ar) = self.branch_children(a);
                    let (bl, br) = self.branch_children(b);
                    let left = self.merge_prod(al, bl, depth - 1);
                    let right = self.merge_prod(ar, br, depth - 1);
                    self.alloc_branch(left, right)
                };
                self.prod_memo.insert((a, b), merged);
                merged
            }
        }

        #[derive(Clone, Copy, Eq, Hash, PartialEq)]
        enum ExtNode {
            Leaf(u8),
            Branch(u32, u32),
        }

        type SplitMemoKey = (u32, BoundsRef, BoundsRef);

        struct ExtArena {
            nodes: Vec<ExtNode>,
            interned: AHashMap<ExtNode, u32>,
            restrict_memo: AHashMap<(u32, u32), u32>,
            split_memo: AHashMap<SplitMemoKey, (u32, u32)>,
            ambig_memo: AHashMap<SplitMemoKey, Option<u32>>,
        }

        impl ExtArena {
            fn new() -> Self {
                Self {
                    nodes: vec![ExtNode::Leaf(0)],
                    interned: AHashMap::new(),
                    restrict_memo: AHashMap::new(),
                    split_memo: AHashMap::new(),
                    ambig_memo: AHashMap::new(),
                }
            }

            fn intern(&mut self, node: ExtNode) -> u32 {
                if matches!(node, ExtNode::Leaf(0) | ExtNode::Branch(0, 0)) {
                    return 0;
                }
                if let Some(&id) = self.interned.get(&node) {
                    return id;
                }
                let id = self.nodes.len() as u32;
                self.nodes.push(node);
                self.interned.insert(node, id);
                id
            }

            fn build(&mut self, entries: &[(u32, u8)], depth: u32, prefix: u32) -> u32 {
                if entries.is_empty() {
                    return 0;
                }
                if depth == 0 {
                    return self.intern(ExtNode::Leaf(entries[0].1));
                }
                let mid = prefix | (1u32 << (depth - 1));
                let split = entries.partition_point(|&(sid, _)| sid < mid);
                let left = self.build(&entries[..split], depth - 1, prefix);
                let right = self.build(&entries[split..], depth - 1, mid);
                self.intern(ExtNode::Branch(left, right))
            }

            fn get(&self, mut id: u32, sid: u32, mut depth: u32) -> u8 {
                while depth > 0 {
                    if id == 0 {
                        return 0;
                    }
                    let ExtNode::Branch(left, right) = self.nodes[id as usize] else {
                        unreachable!("non-zero depth holds branches");
                    };
                    depth -= 1;
                    id = if (sid >> depth) & 1 == 0 { left } else { right };
                }
                if id == 0 {
                    0
                } else if let ExtNode::Leaf(val) = self.nodes[id as usize] {
                    val
                } else {
                    unreachable!("zero depth holds leaves")
                }
            }

            /// Restrict `ext_id` to split keys actually present in `bounds_id`
            /// (clamped by `max_u`), so shared DAG subtrees ignore unobservable
            /// external-count differences on absent keys.
            fn restrict(
                &mut self,
                ext_id: u32,
                bounds_id: u32,
                depth: u32,
                bounds_nodes: &[BoundsNode],
            ) -> u32 {
                if ext_id == 0 || bounds_id == 0 {
                    return 0;
                }
                if let Some(&cached) = self.restrict_memo.get(&(ext_id, bounds_id)) {
                    return cached;
                }
                let restricted = if depth == 0 {
                    let ExtNode::Leaf(ext_val) = self.nodes[ext_id as usize] else {
                        unreachable!("zero depth holds leaves");
                    };
                    let BoundsNode::Leaf { max_u, .. } = bounds_nodes[bounds_id as usize] else {
                        unreachable!("zero depth holds leaves");
                    };
                    self.intern(ExtNode::Leaf(ext_val.min(max_u)))
                } else {
                    let ExtNode::Branch(el, er) = self.nodes[ext_id as usize] else {
                        unreachable!("non-zero depth holds branches");
                    };
                    let BoundsNode::Branch {
                        left: bl,
                        right: br,
                        ..
                    } = bounds_nodes[bounds_id as usize]
                    else {
                        unreachable!("non-zero depth holds branches");
                    };
                    let left = self.restrict(el, bl.id, depth - 1, bounds_nodes);
                    let right = self.restrict(er, br.id, depth - 1, bounds_nodes);
                    if left == el && right == er {
                        self.restrict_memo.insert((ext_id, bounds_id), ext_id);
                        return ext_id;
                    }
                    self.intern(ExtNode::Branch(left, right))
                };
                self.restrict_memo.insert((ext_id, bounds_id), restricted);
                restricted
            }

            /// Return the subtree-relative offset of the first split key whose
            /// external allowance `ext_id` cannot be assigned statically between
            /// `left_bref` and `right_bref` because both factors vary across
            /// branches (`lo < hi`) and `lo_l + lo_r < ext_val < hi_l + hi_r`.
            fn find_first_ambig(
                &mut self,
                ext_id: u32,
                left_bref: BoundsRef,
                right_bref: BoundsRef,
                depth: u32,
                bounds_arena: &BoundsArena,
            ) -> Option<u32> {
                if ext_id == 0
                    || bounds_arena.var_count(left_bref) == 0
                    || bounds_arena.var_count(right_bref) == 0
                {
                    return None;
                }
                let key = (ext_id, left_bref, right_bref);
                if let Some(&cached) = self.ambig_memo.get(&key) {
                    return cached;
                }
                let found = if depth == 0 {
                    let ExtNode::Leaf(ext_val) = self.nodes[ext_id as usize] else {
                        unreachable!("zero depth holds leaves");
                    };
                    let (lo_l, hi_l) = bounds_arena.leaf_bounds(left_bref);
                    let (lo_r, hi_r) = bounds_arena.leaf_bounds(right_bref);
                    (lo_l < hi_l
                        && lo_r < hi_r
                        && lo_l.saturating_add(lo_r) < ext_val
                        && ext_val < hi_l.saturating_add(hi_r))
                    .then_some(0)
                } else {
                    let ExtNode::Branch(el, er) = self.nodes[ext_id as usize] else {
                        unreachable!("non-zero depth holds branches");
                    };
                    let (ll, lr) = bounds_arena.branch_children(left_bref);
                    let (rl, rr) = bounds_arena.branch_children(right_bref);
                    self.find_first_ambig(el, ll, rl, depth - 1, bounds_arena)
                        .or_else(|| {
                            self.find_first_ambig(er, lr, rr, depth - 1, bounds_arena)
                                .map(|rel| (1u32 << (depth - 1)) | rel)
                        })
                };
                self.ambig_memo.insert(key, found);
                found
            }

            fn split_pair(
                &mut self,
                ext_id: u32,
                left_bref: BoundsRef,
                right_bref: BoundsRef,
                depth: u32,
                bounds_arena: &BoundsArena,
            ) -> (u32, u32) {
                if ext_id == 0 {
                    return (0, 0);
                }
                if left_bref.id == 0 {
                    return (
                        0,
                        self.restrict(ext_id, right_bref.id, depth, &bounds_arena.nodes),
                    );
                }
                if right_bref.id == 0 {
                    return (
                        self.restrict(ext_id, left_bref.id, depth, &bounds_arena.nodes),
                        0,
                    );
                }
                let key = (ext_id, left_bref, right_bref);
                if let Some(&cached) = self.split_memo.get(&key) {
                    return cached;
                }
                let pair = if depth == 0 {
                    let ExtNode::Leaf(ext_val) = self.nodes[ext_id as usize] else {
                        unreachable!("zero depth holds leaves");
                    };
                    let (lo_l, hi_l) = bounds_arena.leaf_bounds(left_bref);
                    let (lo_r, hi_r) = bounds_arena.leaf_bounds(right_bref);
                    let min_l = ext_val.min(lo_l);
                    let mut rem = ext_val - min_l;
                    let min_r = rem.min(lo_r);
                    rem -= min_r;
                    let extra_l = rem.min(hi_l.saturating_sub(min_l));
                    rem -= extra_l;
                    let extra_r = rem.min(hi_r.saturating_sub(min_r));
                    (
                        self.intern(ExtNode::Leaf(min_l + extra_l)),
                        self.intern(ExtNode::Leaf(min_r + extra_r)),
                    )
                } else {
                    let ExtNode::Branch(el, er) = self.nodes[ext_id as usize] else {
                        unreachable!("non-zero depth holds branches");
                    };
                    let (ll, lr) = bounds_arena.branch_children(left_bref);
                    let (rl, rr) = bounds_arena.branch_children(right_bref);
                    let (out_ll, out_rl) = self.split_pair(el, ll, rl, depth - 1, bounds_arena);
                    let (out_lr, out_rr) = self.split_pair(er, lr, rr, depth - 1, bounds_arena);
                    (
                        self.intern(ExtNode::Branch(out_ll, out_lr)),
                        self.intern(ExtNode::Branch(out_rl, out_rr)),
                    )
                };
                self.split_memo.insert(key, pair);
                pair
            }
        }

        enum WorkNode<'a> {
            Leaf(Cow<'a, ExplicitIndexOccurrences>),
            Alternatives(Vec<u32>),
            BinaryProduct(u32, u32),
        }

        type VarGraphItem = (usize, BoundsRef);

        struct WorkArena<'a> {
            nodes: Vec<WorkNode<'a>>,
            brefs: Vec<BoundsRef>,
            shared: Vec<bool>,
            prod_intern: AHashMap<(u32, u32), u32>,
            grouped_prod_memo: AHashMap<(u32, u32), u32>,
        }

        impl<'a> WorkArena<'a> {
            fn with_capacity(capacity: usize) -> Self {
                Self {
                    nodes: Vec::with_capacity(capacity),
                    brefs: Vec::with_capacity(capacity),
                    shared: Vec::with_capacity(capacity),
                    prod_intern: AHashMap::new(),
                    grouped_prod_memo: AHashMap::new(),
                }
            }

            fn push(&mut self, node: WorkNode<'a>, bref: BoundsRef, is_shared: bool) -> u32 {
                #[cfg(test)]
                SCOPED_DUMMIES_WORK_NODES.with(|count| count.set(count.get() + 1));
                let wid = self.nodes.len() as u32;
                self.nodes.push(node);
                self.brefs.push(bref);
                self.shared.push(is_shared);
                wid
            }

            fn mark_shared(&mut self, root_wid: u32) {
                if self.shared[root_wid as usize] {
                    return;
                }
                let mut stack = vec![root_wid];
                while let Some(wid) = stack.pop() {
                    if self.shared[wid as usize] {
                        continue;
                    }
                    self.shared[wid as usize] = true;
                    self.push_unshared_children(wid, &mut stack);
                }
            }

            fn mark_children_shared(&mut self, wid: u32) {
                let mut stack = Vec::new();
                self.push_unshared_children(wid, &mut stack);
                while let Some(cur) = stack.pop() {
                    if self.shared[cur as usize] {
                        continue;
                    }
                    self.shared[cur as usize] = true;
                    self.push_unshared_children(cur, &mut stack);
                }
            }

            fn push_unshared_children(&self, wid: u32, stack: &mut Vec<u32>) {
                match &self.nodes[wid as usize] {
                    WorkNode::Leaf(_) => {}
                    WorkNode::Alternatives(kids) => {
                        for &kid in kids {
                            if !self.shared[kid as usize] {
                                stack.push(kid);
                            }
                        }
                    }
                    &WorkNode::BinaryProduct(left, right) => {
                        if !self.shared[left as usize] {
                            stack.push(left);
                        }
                        if !self.shared[right as usize] {
                            stack.push(right);
                        }
                    }
                }
            }

            fn intern_product(
                &mut self,
                left: u32,
                right: u32,
                depth: u32,
                bounds_arena: &mut BoundsArena,
            ) -> u32 {
                if let Some(&wid) = self.prod_intern.get(&(left, right)) {
                    self.shared[wid as usize] = true;
                    return wid;
                }
                let bref = bounds_arena.merge_prod(
                    self.brefs[left as usize],
                    self.brefs[right as usize],
                    depth,
                );
                let wid = self.push(WorkNode::BinaryProduct(left, right), bref, false);
                self.prod_intern.insert((left, right), wid);
                wid
            }

            fn build_binary_product(
                &mut self,
                left: u32,
                right: u32,
                depth: u32,
                max_unpack: usize,
                bounds_arena: &mut BoundsArena,
            ) -> u32 {
                if let Some(&wid) = self.grouped_prod_memo.get(&(left, right)) {
                    self.shared[wid as usize] = true;
                    return wid;
                }
                let has_nested_prod =
                    matches!(self.nodes[left as usize], WorkNode::BinaryProduct(..))
                        || matches!(self.nodes[right as usize], WorkNode::BinaryProduct(..));
                let wid = if has_nested_prod
                    && bounds_arena.has_common_var(
                        self.brefs[left as usize],
                        self.brefs[right as usize],
                        depth,
                    ) {
                    self.build_product(vec![left, right], false, depth, max_unpack, bounds_arena)
                } else {
                    self.intern_product(left, right, depth, bounds_arena)
                };
                self.grouped_prod_memo.insert((left, right), wid);
                wid
            }

            fn balanced_product(
                &mut self,
                mut current: Vec<u32>,
                depth: u32,
                bounds_arena: &mut BoundsArena,
            ) -> Option<u32> {
                if current.is_empty() {
                    return None;
                }
                while current.len() > 1 {
                    let mut next = Vec::with_capacity(current.len().div_ceil(2));
                    let mut iter = current.into_iter();
                    while let Some(left) = iter.next() {
                        if let Some(right) = iter.next() {
                            next.push(self.intern_product(left, right, depth, bounds_arena));
                        } else {
                            next.push(left);
                        }
                    }
                    current = next;
                }
                current.pop()
            }

            fn build_alternatives(
                &mut self,
                kids: Vec<u32>,
                is_shared: bool,
                depth: u32,
                bounds_arena: &mut BoundsArena,
            ) -> u32 {
                if kids.len() == 1 {
                    let only = kids[0];
                    self.shared[only as usize] |= is_shared;
                    return only;
                }
                let mut active_kids = Vec::with_capacity(kids.len());
                let mut zero_kids = Vec::new();
                for wid in kids {
                    if self.brefs[wid as usize].id == 0 {
                        zero_kids.push(wid);
                    } else {
                        active_kids.push(wid);
                    }
                }
                if active_kids.is_empty() {
                    return self.push(
                        WorkNode::Alternatives(zero_kids),
                        BoundsRef::EMPTY,
                        is_shared,
                    );
                }
                if zero_kids.len() == 1 {
                    active_kids.push(zero_kids[0]);
                } else if zero_kids.len() > 1 {
                    let zero_wid = self.push(
                        WorkNode::Alternatives(zero_kids),
                        BoundsRef::EMPTY,
                        is_shared,
                    );
                    active_kids.push(zero_wid);
                }
                let kid_refs = active_kids
                    .iter()
                    .map(|&wid| self.brefs[wid as usize])
                    .collect::<Vec<_>>();
                let bref = bounds_arena.merge_alt_many(&kid_refs, depth);
                self.push(WorkNode::Alternatives(active_kids), bref, is_shared)
            }

            fn collect_var_graph(
                &self,
                var_factors: &[u32],
                depth: u32,
                bounds_arena: &mut BoundsArena,
            ) -> (Vec<usize>, Vec<Vec<usize>>) {
                fn uf_find(parent: &mut [usize], mut x: usize) -> usize {
                    while parent[x] != x {
                        parent[x] = parent[parent[x]];
                        x = parent[x];
                    }
                    x
                }

                let n = var_factors.len();
                let mut parent = (0..n).collect::<Vec<_>>();
                let mut adj = vec![Vec::<usize>::new(); n];
                let mut seen_edges = AHashSet::<(usize, usize)>::with_capacity(n * 2);
                let add_edge =
                    |u: usize,
                     v: usize,
                     parent: &mut [usize],
                     adj: &mut [Vec<usize>],
                     seen_edges: &mut AHashSet<(usize, usize)>| {
                        #[cfg(test)]
                        SCOPED_DUMMIES_GRAPH_PROBES.with(|count| count.set(count.get() + 1));
                        if u == v {
                            return;
                        }
                        let edge = if u < v { (u, v) } else { (v, u) };
                        if seen_edges.insert(edge) {
                            adj[u].push(v);
                            adj[v].push(u);
                        }
                        let ru = uf_find(parent, u);
                        let rv = uf_find(parent, v);
                        if ru != rv {
                            parent[rv] = ru;
                        }
                    };

                let root_items = var_factors
                    .iter()
                    .enumerate()
                    .map(|(idx, &wid)| (idx, self.brefs[wid as usize]))
                    .collect::<Vec<_>>();
                let mut stack = vec![(depth, root_items)];
                while let Some((cur_depth, items)) = stack.pop() {
                    #[cfg(test)]
                    SCOPED_DUMMIES_GRAPH_PROBES.with(|count| count.set(count.get() + 1));
                    if items.len() <= 1 {
                        continue;
                    }
                    if items.len() == 2 {
                        let (i0, b0) = items[0];
                        let (i1, b1) = items[1];
                        if bounds_arena.has_common_var(b0, b1, cur_depth) {
                            add_edge(i0, i1, &mut parent, &mut adj, &mut seen_edges);
                        }
                        continue;
                    }
                    if cur_depth == 0 {
                        if items.len() <= 8 {
                            for (pos, &(u, _)) in items.iter().enumerate() {
                                for &(v, _) in &items[pos + 1..] {
                                    add_edge(u, v, &mut parent, &mut adj, &mut seen_edges);
                                }
                            }
                        } else {
                            let head = items[0].0;
                            for &(other, _) in &items[1..] {
                                add_edge(head, other, &mut parent, &mut adj, &mut seen_edges);
                            }
                        }
                        continue;
                    }
                    let mut left_items = Vec::<VarGraphItem>::new();
                    let mut right_items = Vec::<VarGraphItem>::new();
                    for (idx, bref) in items {
                        #[cfg(test)]
                        SCOPED_DUMMIES_GRAPH_PROBES.with(|count| count.set(count.get() + 1));
                        let (bl, br) = bounds_arena.branch_children(bref);
                        if bounds_arena.var_count(bl) > 0 {
                            left_items.push((idx, bl));
                        }
                        if bounds_arena.var_count(br) > 0 {
                            right_items.push((idx, br));
                        }
                    }
                    if right_items.len() >= 2 {
                        stack.push((cur_depth - 1, right_items));
                    }
                    if left_items.len() >= 2 {
                        stack.push((cur_depth - 1, left_items));
                    }
                }
                let roots = (0..n)
                    .map(|idx| uf_find(&mut parent, idx))
                    .collect::<Vec<_>>();
                (roots, adj)
            }

            /// Lower a multi-factor `Product` by separating passive and fixed-bound
            /// factors from variable-bound factors, unpacking overlapping product
            /// sub-factors, and grouping connected components over shared variable
            /// split keys so independent ambiguous pairs never cross-multiply.
            fn build_product(
                &mut self,
                raw_factors: Vec<u32>,
                is_shared: bool,
                depth: u32,
                max_unpack: usize,
                bounds_arena: &mut BoundsArena,
            ) -> u32 {
                let mut passive = Vec::new();
                let mut fixed_split = Vec::new();
                let mut var_factors = Vec::new();
                for wid in raw_factors {
                    let bref = self.brefs[wid as usize];
                    if bref.id == 0 {
                        passive.push(wid);
                    } else if bounds_arena.var_count(bref) == 0 {
                        fixed_split.push(wid);
                    } else {
                        var_factors.push(wid);
                    }
                }

                let var_wid = match var_factors.len() {
                    0 => None,
                    1 => Some(var_factors[0]),
                    2 if !matches!(
                        self.nodes[var_factors[0] as usize],
                        WorkNode::BinaryProduct(..)
                    ) && !matches!(
                        self.nodes[var_factors[1] as usize],
                        WorkNode::BinaryProduct(..)
                    ) =>
                    {
                        Some(self.intern_product(
                            var_factors[0],
                            var_factors[1],
                            depth,
                            bounds_arena,
                        ))
                    }
                    _ => {
                        let (mut comp_root, mut adj) =
                            self.collect_var_graph(&var_factors, depth, bounds_arena);
                        let mut unpacked = 0usize;
                        if var_factors.len() <= max_unpack
                            && var_factors.iter().enumerate().any(|(idx, &wid)| {
                                !adj[idx].is_empty()
                                    && matches!(
                                        self.nodes[wid as usize],
                                        WorkNode::BinaryProduct(..)
                                    )
                            })
                        {
                            let mut expanded_vars = Vec::with_capacity(var_factors.len() * 2);
                            for (idx, &wid) in var_factors.iter().enumerate() {
                                if !adj[idx].is_empty()
                                    && matches!(
                                        self.nodes[wid as usize],
                                        WorkNode::BinaryProduct(..)
                                    )
                                {
                                    let nbr_refs = adj[idx]
                                        .iter()
                                        .map(|&nbr| self.brefs[var_factors[nbr] as usize])
                                        .collect::<Vec<_>>();
                                    let nbr_union = bounds_arena.merge_var_many(&nbr_refs, depth);
                                    let mut stack = vec![wid];
                                    while let Some(cur) = stack.pop() {
                                        if unpacked < max_unpack
                                            && let WorkNode::BinaryProduct(left, right) =
                                                self.nodes[cur as usize]
                                            && bounds_arena.has_common_var(
                                                self.brefs[cur as usize],
                                                nbr_union,
                                                depth,
                                            )
                                        {
                                            unpacked += 1;
                                            stack.push(right);
                                            stack.push(left);
                                        } else {
                                            let cbref = self.brefs[cur as usize];
                                            if cbref.id == 0 {
                                                passive.push(cur);
                                            } else if bounds_arena.var_count(cbref) == 0 {
                                                fixed_split.push(cur);
                                            } else {
                                                expanded_vars.push(cur);
                                            }
                                        }
                                    }
                                } else {
                                    expanded_vars.push(wid);
                                }
                            }
                            var_factors = expanded_vars;
                            if var_factors.len() >= 2 {
                                (comp_root, adj) =
                                    self.collect_var_graph(&var_factors, depth, bounds_arena);
                            }
                        }

                        if var_factors.len() <= 1 {
                            var_factors.pop()
                        } else {
                            let mut comp_map = AHashMap::<usize, usize>::new();
                            let mut components = Vec::<Vec<usize>>::new();
                            for (idx, &root_id) in comp_root.iter().enumerate() {
                                let slot_idx = *comp_map.entry(root_id).or_insert_with(|| {
                                    let next = components.len();
                                    components.push(Vec::new());
                                    next
                                });
                                components[slot_idx].push(idx);
                            }

                            let mut comp_wids = Vec::with_capacity(components.len());
                            let mut active_in_comp = vec![true; var_factors.len()];
                            let mut visited = vec![false; var_factors.len()];
                            let mut rem_deg = adj.iter().map(Vec::len).collect::<Vec<_>>();

                            for comp in components {
                                match comp.len() {
                                    0 => {}
                                    1 => comp_wids.push(var_factors[comp[0]]),
                                    2 => comp_wids.push(self.intern_product(
                                        var_factors[comp[0]],
                                        var_factors[comp[1]],
                                        depth,
                                        bounds_arena,
                                    )),
                                    _ => {
                                        // Contract pendant leaf twins sharing a single hub so
                                        // star-like components form `balanced(leaves) * hub`.
                                        let mut hub_pendants = AHashMap::<usize, Vec<usize>>::new();
                                        for &u in &comp {
                                            if adj[u].len() == 1 {
                                                hub_pendants.entry(adj[u][0]).or_default().push(u);
                                            }
                                        }
                                        let mut star_done = None;
                                        for (hub, pendants) in hub_pendants {
                                            if pendants.len() < 2 {
                                                continue;
                                            }
                                            let leaf_wids = pendants
                                                .iter()
                                                .map(|&u| var_factors[u])
                                                .collect::<Vec<_>>();
                                            let leaves_prod = self
                                                .balanced_product(leaf_wids, depth, bounds_arena)
                                                .expect("non-empty pendants");
                                            let combined_hub = self.intern_product(
                                                leaves_prod,
                                                var_factors[hub],
                                                depth,
                                                bounds_arena,
                                            );
                                            if pendants.len() + 1 == comp.len() {
                                                star_done = Some(combined_hub);
                                                break;
                                            }
                                            var_factors[hub] = combined_hub;
                                            for u in pendants {
                                                active_in_comp[u] = false;
                                                rem_deg[hub] = rem_deg[hub].saturating_sub(1);
                                            }
                                        }
                                        if let Some(done_wid) = star_done {
                                            comp_wids.push(done_wid);
                                            continue;
                                        }

                                        let Some(&start) = comp
                                            .iter()
                                            .filter(|&&u| active_in_comp[u])
                                            .min_by_key(|&&u| {
                                                (
                                                    rem_deg[u],
                                                    bounds_arena.var_count(
                                                        self.brefs[var_factors[u] as usize],
                                                    ),
                                                    u,
                                                )
                                            })
                                        else {
                                            continue;
                                        };

                                        let mut ordered = Vec::with_capacity(comp.len());
                                        let mut heap =
                                            BinaryHeap::<Reverse<(usize, u32, usize)>>::new();
                                        heap.push(Reverse((
                                            rem_deg[start],
                                            bounds_arena
                                                .var_count(self.brefs[var_factors[start] as usize]),
                                            start,
                                        )));
                                        while let Some(Reverse((_, _, u))) = heap.pop() {
                                            if visited[u] || !active_in_comp[u] {
                                                continue;
                                            }
                                            visited[u] = true;
                                            ordered.push(var_factors[u]);
                                            for &nbr in &adj[u] {
                                                if active_in_comp[nbr] && !visited[nbr] {
                                                    rem_deg[nbr] = rem_deg[nbr].saturating_sub(1);
                                                    heap.push(Reverse((
                                                        rem_deg[nbr],
                                                        bounds_arena.var_count(
                                                            self.brefs[var_factors[nbr] as usize],
                                                        ),
                                                        nbr,
                                                    )));
                                                }
                                            }
                                        }
                                        for &u in &comp {
                                            if active_in_comp[u] && !visited[u] {
                                                visited[u] = true;
                                                ordered.push(var_factors[u]);
                                            }
                                        }
                                        let mut iter = ordered.into_iter();
                                        let mut acc = iter.next().expect("non-empty component");
                                        for next_wid in iter {
                                            acc = self.intern_product(
                                                acc,
                                                next_wid,
                                                depth,
                                                bounds_arena,
                                            );
                                        }
                                        comp_wids.push(acc);
                                    }
                                }
                            }
                            self.balanced_product(comp_wids, depth, bounds_arena)
                        }
                    }
                };

                let fixed_wid = self.balanced_product(fixed_split, depth, bounds_arena);
                let passive_wid = self.balanced_product(passive, depth, bounds_arena);
                let active_wid = match (fixed_wid, var_wid) {
                    (Some(f), Some(v)) => Some(self.intern_product(f, v, depth, bounds_arena)),
                    (left, right) => left.or(right),
                };
                let top = match (active_wid, passive_wid) {
                    (Some(a), Some(p)) => self.intern_product(a, p, depth, bounds_arena),
                    (Some(a), None) => a,
                    (None, Some(p)) => p,
                    (None, None) => self.push(
                        WorkNode::Leaf(Cow::Owned(ExplicitIndexOccurrences::default())),
                        BoundsRef::EMPTY,
                        false,
                    ),
                };
                self.shared[top as usize] |= is_shared;
                top
            }
        }

        let leaf_bounds_for = |leaf: &Self, bounds_arena: &mut BoundsArena| {
            let mut entries = Vec::new();
            for (slot, total, base, dual) in leaf.oriented_entries() {
                let representation = slot.rep().base();
                let base_key = OrientedKey(representation.slot(slot.aind()));
                if base > 0
                    && let Ok(pos) = split_slots.binary_search(&base_key)
                {
                    let min_b = if dual == 0 || base + dual <= total {
                        base
                    } else {
                        0
                    };
                    entries.push((pos as u32, min_b.min(3) as u8, base.min(3) as u8));
                }
                if !representation.rep.is_self_dual() && dual > 0 {
                    let dual_key = OrientedKey(representation.dual().slot(slot.aind()));
                    if let Ok(pos) = split_slots.binary_search(&dual_key) {
                        let min_d = if base == 0 || base + dual <= total {
                            dual
                        } else {
                            0
                        };
                        entries.push((pos as u32, min_d.min(3) as u8, dual.min(3) as u8));
                    }
                }
            }
            entries.sort_unstable_by_key(|&(sid, _, _)| sid);
            bounds_arena.build_leaf(&entries, bit_depth, 0)
        };

        let leaf_has_var_split_slot =
            |slot: Slot<LibraryRep, AbstractIndex>, total: usize, base: usize, dual: usize| {
                if slot.rep().rep.is_self_dual() || base.saturating_add(dual) <= total {
                    return false;
                }
                let representation = slot.rep().base();
                split_slots
                    .binary_search(&OrientedKey(representation.slot(slot.aind())))
                    .is_ok()
                    || split_slots
                        .binary_search(&OrientedKey(representation.dual().slot(slot.aind())))
                        .is_ok()
            };

        let max_unpack = if self.overflow.is_none() {
            usize::MAX
        } else {
            split_slots.len().saturating_mul(4).saturating_add(16)
        };
        let (in_degree, topo) = Self::collect_flat_dag(root);
        let mut bounds_arena = BoundsArena::new();
        let mut work_arena = WorkArena::with_capacity(topo.len());
        let mut ptr_to_wid = AHashMap::<usize, u32>::with_capacity(topo.len());
        for &node in &topo {
            let ptr = Arc::as_ptr(node) as usize;
            let node_shared = in_degree.get(&ptr).copied().unwrap_or(0) > 1;
            let wid = match node.as_ref() {
                OccurrenceExpr::Leaf(leaf) => {
                    if leaf.oriented_entries().any(|(slot, total, base, dual)| {
                        leaf_has_var_split_slot(slot, total, base, dual)
                    }) {
                        let mut fixed_entries = Vec::with_capacity(leaf.indices.len());
                        let mut factor_wids = Vec::new();
                        for (slot, total, base, dual) in leaf.oriented_entries() {
                            if leaf_has_var_split_slot(slot, total, base, dual) {
                                let representation = slot.rep().base();
                                let base_slot = representation.slot(slot.aind());
                                let dual_slot = representation.dual().slot(slot.aind());
                                let target_sum = total.min(base.saturating_add(dual));
                                let min_b = target_sum.saturating_sub(dual);
                                let max_b = base.min(target_sum);
                                let mut choice_wids = Vec::with_capacity(max_b - min_b + 1);
                                for u_b in min_b..=max_b {
                                    let u_d = target_sum - u_b;
                                    let rep_slot = if u_b != 0 { base_slot } else { dual_slot };
                                    let pure = Self::from_raw_entries(
                                        vec![(rep_slot, target_sum, u_b, u_d)],
                                        OccurrenceMerge::Product,
                                        None,
                                        false,
                                    );
                                    let bref = leaf_bounds_for(&pure, &mut bounds_arena);
                                    choice_wids.push(work_arena.push(
                                        WorkNode::Leaf(Cow::Owned(pure)),
                                        bref,
                                        false,
                                    ));
                                }
                                factor_wids.push(work_arena.build_alternatives(
                                    choice_wids,
                                    false,
                                    bit_depth,
                                    &mut bounds_arena,
                                ));
                            } else {
                                fixed_entries.push((slot, total, base, dual));
                            }
                        }
                        if !fixed_entries.is_empty()
                            || leaf.overflow.is_some()
                            || leaf.selected_pair
                        {
                            let fixed_leaf = Self::from_raw_entries(
                                fixed_entries,
                                OccurrenceMerge::Product,
                                leaf.overflow,
                                leaf.selected_pair,
                            );
                            let fixed_bref = leaf_bounds_for(&fixed_leaf, &mut bounds_arena);
                            factor_wids.push(work_arena.push(
                                WorkNode::Leaf(Cow::Owned(fixed_leaf)),
                                fixed_bref,
                                false,
                            ));
                        }
                        work_arena.build_product(
                            factor_wids,
                            node_shared,
                            bit_depth,
                            max_unpack,
                            &mut bounds_arena,
                        )
                    } else {
                        let bref = leaf_bounds_for(leaf, &mut bounds_arena);
                        work_arena.push(WorkNode::Leaf(Cow::Borrowed(leaf)), bref, node_shared)
                    }
                }
                OccurrenceExpr::Alternatives(_) => {
                    let kids = Self::flattened_children(node, &in_degree)
                        .into_iter()
                        .map(|child| ptr_to_wid[&(Arc::as_ptr(child) as usize)])
                        .collect::<Vec<_>>();
                    work_arena.build_alternatives(kids, node_shared, bit_depth, &mut bounds_arena)
                }
                OccurrenceExpr::Product(_) => {
                    let kids = Self::flattened_children(node, &in_degree)
                        .into_iter()
                        .map(|child| ptr_to_wid[&(Arc::as_ptr(child) as usize)])
                        .collect::<Vec<_>>();
                    work_arena.build_product(
                        kids,
                        node_shared,
                        bit_depth,
                        max_unpack,
                        &mut bounds_arena,
                    )
                }
            };
            ptr_to_wid.insert(ptr, wid);
        }

        enum SliceStep {
            Enter(u32),
            Finish(u32),
        }

        type SliceMemo = AHashMap<(u32, u32), [Option<u32>; 4]>;

        let mut slice_memo = SliceMemo::new();
        let slice_wid = |target_wid: u32,
                         sid: u32,
                         work_arena: &mut WorkArena<'_>,
                         bounds_arena: &mut BoundsArena,
                         slice_memo: &mut SliceMemo|
         -> [Option<u32>; 4] {
            if let Some(&cached) = slice_memo.get(&(target_wid, sid)) {
                return cached;
            }
            let mut stack = vec![SliceStep::Enter(target_wid)];
            while let Some(step) = stack.pop() {
                match step {
                    SliceStep::Enter(wid) => {
                        if slice_memo.contains_key(&(wid, sid)) {
                            continue;
                        }
                        let (lo, hi) = bounds_arena.get_min_max(
                            work_arena.brefs[wid as usize],
                            sid,
                            bit_depth,
                        );
                        if lo == hi {
                            let mut out = [None; 4];
                            out[usize::from(lo.min(3))] = Some(wid);
                            slice_memo.insert((wid, sid), out);
                            continue;
                        }
                        stack.push(SliceStep::Finish(wid));
                        match &work_arena.nodes[wid as usize] {
                            WorkNode::Leaf(_) => {}
                            WorkNode::Alternatives(kids) => {
                                for &kid in kids.iter().rev() {
                                    if !slice_memo.contains_key(&(kid, sid)) {
                                        stack.push(SliceStep::Enter(kid));
                                    }
                                }
                            }
                            &WorkNode::BinaryProduct(lwid, rwid) => {
                                if !slice_memo.contains_key(&(rwid, sid)) {
                                    stack.push(SliceStep::Enter(rwid));
                                }
                                if !slice_memo.contains_key(&(lwid, sid)) {
                                    stack.push(SliceStep::Enter(lwid));
                                }
                            }
                        }
                    }
                    SliceStep::Finish(wid) => {
                        if slice_memo.contains_key(&(wid, sid)) {
                            continue;
                        }
                        let (lo, hi) = bounds_arena.get_min_max(
                            work_arena.brefs[wid as usize],
                            sid,
                            bit_depth,
                        );
                        let is_shared = work_arena.shared[wid as usize];
                        let out = match &work_arena.nodes[wid as usize] {
                            WorkNode::Leaf(leaf) => {
                                let leaf_clone = leaf.as_ref().without_expr();
                                let target_slot = split_slots[sid as usize].0;
                                let target_is_base = target_slot.rep().rep.is_base();
                                let mut built = [None; 4];
                                for uses in lo..=hi.min(3) {
                                    let u_usize = usize::from(uses);
                                    let mut raw = Vec::with_capacity(leaf_clone.indices.len());
                                    for (slot, total, base, dual) in leaf_clone.oriented_entries() {
                                        if Self::compare(&slot, &target_slot).is_eq() {
                                            let representation = slot.rep().base();
                                            let (fixed_b, fixed_d) = if target_is_base {
                                                (u_usize, total.saturating_sub(u_usize).min(dual))
                                            } else {
                                                (total.saturating_sub(u_usize).min(base), u_usize)
                                            };
                                            let new_total = fixed_b + fixed_d;
                                            if new_total > 0 {
                                                let rep_slot = if fixed_b != 0 {
                                                    representation.slot(slot.aind())
                                                } else {
                                                    representation.dual().slot(slot.aind())
                                                };
                                                raw.push((rep_slot, new_total, fixed_b, fixed_d));
                                            }
                                        } else {
                                            raw.push((slot, total, base, dual));
                                        }
                                    }
                                    let sliced = Self::from_raw_entries(
                                        raw,
                                        OccurrenceMerge::Product,
                                        leaf_clone.overflow,
                                        leaf_clone.selected_pair,
                                    );
                                    let bref = leaf_bounds_for(&sliced, bounds_arena);
                                    built[u_usize] = Some(work_arena.push(
                                        WorkNode::Leaf(Cow::Owned(sliced)),
                                        bref,
                                        is_shared,
                                    ));
                                }
                                built
                            }
                            WorkNode::Alternatives(kids) => {
                                let kids = kids.clone();
                                let mut buckets: [Vec<u32>; 4] = Default::default();
                                for kid in kids {
                                    let ks = slice_memo[&(kid, sid)];
                                    for (u_idx, item) in ks.into_iter().enumerate() {
                                        if let Some(kw) = item {
                                            buckets[u_idx].push(kw);
                                        }
                                    }
                                }
                                let mut built = [None; 4];
                                for (u_idx, bucket) in buckets.into_iter().enumerate() {
                                    if !bucket.is_empty() {
                                        built[u_idx] = Some(work_arena.build_alternatives(
                                            bucket,
                                            is_shared,
                                            bit_depth,
                                            bounds_arena,
                                        ));
                                    }
                                }
                                built
                            }
                            &WorkNode::BinaryProduct(lwid, rwid) => {
                                let ls = slice_memo[&(lwid, sid)];
                                let rs = slice_memo[&(rwid, sid)];
                                let l_count = ls.iter().flatten().count();
                                let r_count = rs.iter().flatten().count();
                                if r_count > 1 {
                                    for lw in ls.into_iter().flatten() {
                                        work_arena.mark_shared(lw);
                                    }
                                }
                                if l_count > 1 {
                                    for rw in rs.into_iter().flatten() {
                                        work_arena.mark_shared(rw);
                                    }
                                }
                                let mut buckets: [Vec<u32>; 4] = Default::default();
                                for (a_idx, lw_opt) in ls.into_iter().enumerate() {
                                    let Some(lw) = lw_opt else { continue };
                                    for (b_idx, rw_opt) in rs.into_iter().enumerate() {
                                        let Some(rw) = rw_opt else { continue };
                                        let prod_w = work_arena.build_binary_product(
                                            lw,
                                            rw,
                                            bit_depth,
                                            max_unpack,
                                            bounds_arena,
                                        );
                                        buckets[(a_idx + b_idx).min(3)].push(prod_w);
                                    }
                                }
                                let mut built = [None; 4];
                                for (u_idx, bucket) in buckets.into_iter().enumerate() {
                                    if !bucket.is_empty() {
                                        built[u_idx] = Some(work_arena.build_alternatives(
                                            bucket,
                                            is_shared,
                                            bit_depth,
                                            bounds_arena,
                                        ));
                                    }
                                }
                                built
                            }
                        };
                        slice_memo.insert((wid, sid), out);
                    }
                }
            }
            slice_memo[&(target_wid, sid)]
        };

        let try_distribute_alternatives = |alt_wid: u32,
                                           other_wid: u32,
                                           alt_on_left: bool,
                                           work_arena: &mut WorkArena<'_>,
                                           bounds_arena: &mut BoundsArena|
         -> Option<Vec<u32>> {
            let WorkNode::Alternatives(kids) = &work_arena.nodes[alt_wid as usize] else {
                return None;
            };
            if kids.len() < 2 {
                return None;
            }
            let kids = kids.clone();
            let other_bref = work_arena.brefs[other_wid as usize];
            let mut group_index = AHashMap::<BoundsRef, usize>::new();
            let mut groups = Vec::<Vec<u32>>::new();
            for kid in kids {
                let masked =
                    bounds_arena.mask_to(work_arena.brefs[kid as usize], other_bref, bit_depth);
                if bounds_arena.var_count(masked) > 0 {
                    groups.push(vec![kid]);
                } else {
                    let idx = *group_index.entry(masked).or_insert_with(|| {
                        let next = groups.len();
                        groups.push(Vec::new());
                        next
                    });
                    groups[idx].push(kid);
                }
            }
            if groups.len() < 2 {
                return None;
            }
            work_arena.mark_shared(other_wid);
            let mut out = Vec::with_capacity(groups.len());
            for bucket in groups {
                let sub_alt = work_arena.build_alternatives(bucket, false, bit_depth, bounds_arena);
                let prod = if alt_on_left {
                    work_arena.build_binary_product(
                        sub_alt,
                        other_wid,
                        bit_depth,
                        max_unpack,
                        bounds_arena,
                    )
                } else {
                    work_arena.build_binary_product(
                        other_wid,
                        sub_alt,
                        bit_depth,
                        max_unpack,
                        bounds_arena,
                    )
                };
                out.push(prod);
            }
            Some(out)
        };

        type MemoKey = (u32, u32);
        enum ScopedFrame {
            Enter(u32, u32),
            Combine(Option<MemoKey>, usize, OccurrenceMerge),
        }

        let root_wid = ptr_to_wid[&(Arc::as_ptr(root) as usize)];
        let root_bref = work_arena.brefs[root_wid as usize];
        let mut ext_arena = ExtArena::new();
        let root_ext_entries = split_slots
            .iter()
            .enumerate()
            .filter_map(|(pos, okey)| {
                let sid = pos as u32;
                let (_, max_u) = bounds_arena.get_min_max(root_bref, sid, bit_depth);
                let ext = external_counts
                    .get(&okey.0)
                    .copied()
                    .unwrap_or(0)
                    .min(usize::from(max_u));
                (ext > 0).then_some((sid, ext.min(3) as u8))
            })
            .collect::<Vec<_>>();
        let root_ext = ext_arena.build(&root_ext_entries, bit_depth, 0);

        let mut entered_once = vec![false; work_arena.nodes.len()];
        let mut memo = AHashMap::<MemoKey, BuiltOccurrenceExpr>::new();
        let mut results = Vec::<BuiltOccurrenceExpr>::new();
        let mut frames = vec![ScopedFrame::Enter(root_wid, root_ext)];
        while let Some(frame) = frames.pop() {
            match frame {
                ScopedFrame::Enter(wid, node_ext) => {
                    if wid as usize >= entered_once.len() {
                        entered_once.resize(work_arena.nodes.len(), false);
                    }
                    let shared = work_arena.shared[wid as usize];
                    let node_ext = if shared {
                        ext_arena.restrict(
                            node_ext,
                            work_arena.brefs[wid as usize].id,
                            bit_depth,
                            &bounds_arena.nodes,
                        )
                    } else {
                        node_ext
                    };
                    let memo_key = shared.then_some((wid, node_ext));
                    if let Some(key) = &memo_key
                        && let Some(cached) = memo.get(key)
                    {
                        results.push(cached.clone());
                        continue;
                    }
                    if entered_once[wid as usize] {
                        work_arena.mark_children_shared(wid);
                    } else {
                        entered_once[wid as usize] = true;
                    }
                    match &work_arena.nodes[wid as usize] {
                        WorkNode::Leaf(leaf) => {
                            let mapped =
                                BuiltOccurrenceExpr::from_occurrences(leaf.scoped_dummies_with(
                                    |slot| {
                                        if let Ok(pos) =
                                            split_slots.binary_search(&OrientedKey(slot))
                                        {
                                            usize::from(
                                                ext_arena.get(node_ext, pos as u32, bit_depth),
                                            )
                                        } else {
                                            external_counts.get(&slot).copied().unwrap_or(0)
                                        }
                                    },
                                    target,
                                    &select,
                                ))
                                .share_if_needed(shared);
                            if let Some(key) = memo_key {
                                memo.insert(key, mapped.clone());
                            }
                            results.push(mapped);
                        }
                        WorkNode::Alternatives(kids) => {
                            let kids = kids.clone();
                            frames.push(ScopedFrame::Combine(
                                memo_key,
                                kids.len(),
                                OccurrenceMerge::Alternatives,
                            ));
                            for kid in kids.into_iter().rev() {
                                frames.push(ScopedFrame::Enter(kid, node_ext));
                            }
                        }
                        &WorkNode::BinaryProduct(lwid, rwid) => {
                            let lbref = work_arena.brefs[lwid as usize];
                            let rbref = work_arena.brefs[rwid as usize];
                            if let Some(ambig_sid) = ext_arena.find_first_ambig(
                                node_ext,
                                lbref,
                                rbref,
                                bit_depth,
                                &bounds_arena,
                            ) {
                                let (left_is_leaf, left_alt_len) =
                                    match &work_arena.nodes[lwid as usize] {
                                        WorkNode::Leaf(_) => (true, None),
                                        WorkNode::Alternatives(kids) => (false, Some(kids.len())),
                                        WorkNode::BinaryProduct(..) => (false, None),
                                    };
                                let (right_is_leaf, right_alt_len) =
                                    match &work_arena.nodes[rwid as usize] {
                                        WorkNode::Leaf(_) => (true, None),
                                        WorkNode::Alternatives(kids) => (false, Some(kids.len())),
                                        WorkNode::BinaryProduct(..) => (false, None),
                                    };

                                let distributed =
                                    if left_is_leaf || right_is_leaf {
                                        None
                                    } else {
                                        match (left_alt_len, right_alt_len) {
                                            (Some(_), None) => try_distribute_alternatives(
                                                lwid,
                                                rwid,
                                                true,
                                                &mut work_arena,
                                                &mut bounds_arena,
                                            ),
                                            (None, Some(_)) => try_distribute_alternatives(
                                                rwid,
                                                lwid,
                                                false,
                                                &mut work_arena,
                                                &mut bounds_arena,
                                            ),
                                            (Some(llen), Some(rlen)) => {
                                                let first_left = llen <= rlen;
                                                let (a1, o1, on_left_1, a2, o2, on_left_2) =
                                                    if first_left {
                                                        (lwid, rwid, true, rwid, lwid, false)
                                                    } else {
                                                        (rwid, lwid, false, lwid, rwid, true)
                                                    };
                                                try_distribute_alternatives(
                                                    a1,
                                                    o1,
                                                    on_left_1,
                                                    &mut work_arena,
                                                    &mut bounds_arena,
                                                )
                                                .or_else(|| {
                                                    try_distribute_alternatives(
                                                        a2,
                                                        o2,
                                                        on_left_2,
                                                        &mut work_arena,
                                                        &mut bounds_arena,
                                                    )
                                                })
                                            }
                                            (None, None) => None,
                                        }
                                    };

                                let branch_wids = if let Some(branches) = distributed {
                                    branches
                                } else {
                                    let slice_left = if left_is_leaf != right_is_leaf {
                                        left_is_leaf
                                    } else {
                                        bounds_arena.var_count(lbref)
                                            <= bounds_arena.var_count(rbref)
                                    };
                                    if slice_left {
                                        let ls = slice_wid(
                                            lwid,
                                            ambig_sid,
                                            &mut work_arena,
                                            &mut bounds_arena,
                                            &mut slice_memo,
                                        );
                                        work_arena.mark_shared(rwid);
                                        ls.into_iter()
                                            .flatten()
                                            .map(|lw| {
                                                work_arena.build_binary_product(
                                                    lw,
                                                    rwid,
                                                    bit_depth,
                                                    max_unpack,
                                                    &mut bounds_arena,
                                                )
                                            })
                                            .collect::<Vec<_>>()
                                    } else {
                                        let rs = slice_wid(
                                            rwid,
                                            ambig_sid,
                                            &mut work_arena,
                                            &mut bounds_arena,
                                            &mut slice_memo,
                                        );
                                        work_arena.mark_shared(lwid);
                                        rs.into_iter()
                                            .flatten()
                                            .map(|rw| {
                                                work_arena.build_binary_product(
                                                    lwid,
                                                    rw,
                                                    bit_depth,
                                                    max_unpack,
                                                    &mut bounds_arena,
                                                )
                                            })
                                            .collect::<Vec<_>>()
                                    }
                                };

                                frames.push(ScopedFrame::Combine(
                                    memo_key,
                                    branch_wids.len(),
                                    OccurrenceMerge::Alternatives,
                                ));
                                for bwid in branch_wids.into_iter().rev() {
                                    frames.push(ScopedFrame::Enter(bwid, node_ext));
                                }
                            } else {
                                let (lext, rext) = ext_arena.split_pair(
                                    node_ext,
                                    lbref,
                                    rbref,
                                    bit_depth,
                                    &bounds_arena,
                                );
                                frames.push(ScopedFrame::Combine(
                                    memo_key,
                                    2,
                                    OccurrenceMerge::Product,
                                ));
                                frames.push(ScopedFrame::Enter(rwid, rext));
                                frames.push(ScopedFrame::Enter(lwid, lext));
                            }
                        }
                    }
                }
                ScopedFrame::Combine(memo_key, count, mode) => {
                    let parts = results.split_off(results.len() - count);
                    let combined = BuiltOccurrenceExpr::combine(parts, mode)
                        .share_if_needed(memo_key.is_some());
                    if let Some(key) = memo_key {
                        memo.insert(key, combined.clone());
                    }
                    results.push(combined);
                }
            }
        }
        let mut result = results.pop().expect("evaluated root").into_occurrences();
        if result.overflow.is_none() && self.overflow.is_some() {
            result.overflow = self.overflow;
        }
        result.selected_pair |= self.selected_pair;
        result
    }

    fn scoped_dummies_with(
        &self,
        external_count: impl Fn(Slot<LibraryRep, AbstractIndex>) -> usize,
        target: WrapTarget<'_>,
        select: impl Fn(Slot<LibraryRep, AbstractIndex>) -> bool,
    ) -> Self {
        #[cfg(test)]
        SCOPED_DUMMIES_LEAF_MAPS.with(|count| count.set(count.get() + 1));
        let mut fixed_entries = Vec::with_capacity(self.indices.len() * 2);
        let mut slot_factors = Vec::<Self>::new();
        for (slot, s_total, s_base, s_dual) in self.oriented_entries() {
            let representation = slot.rep().base();
            let base_slot = representation.slot(slot.aind());
            let dual_slot = representation.dual().slot(slot.aind());
            let scoped_aind =
                if matches!(slot.aind(), AbstractIndex::Open { .. }) || !select(base_slot) {
                    slot.aind()
                } else {
                    target.index(slot)
                };
            if scoped_aind == slot.aind() {
                fixed_entries.push((slot, s_total, s_base, s_dual));
                continue;
            }
            let scoped_base = representation.slot(scoped_aind);
            let scoped_dual = representation.dual().slot(scoped_aind);
            if representation.rep.is_self_dual() {
                let ext_base = external_count(base_slot);
                let prot_b = s_total.min(ext_base);
                let int_b = s_total.saturating_sub(prot_b);
                if prot_b > 0 {
                    fixed_entries.push((base_slot, prot_b, prot_b, 0));
                }
                if int_b > 0 {
                    fixed_entries.push((scoped_base, int_b, int_b, 0));
                }
                continue;
            }

            let ext_base = external_count(base_slot);
            let ext_dual = external_count(dual_slot);
            if ext_base == 0 && ext_dual == 0 {
                let rep = if s_base != 0 {
                    scoped_base
                } else {
                    scoped_dual
                };
                fixed_entries.push((rep, s_total, s_base, s_dual));
                continue;
            }
            if ext_base >= s_base && ext_dual >= s_dual {
                let rep = if s_base != 0 { base_slot } else { dual_slot };
                fixed_entries.push((rep, s_total, s_base, s_dual));
                continue;
            }

            let target_sum = s_total.min(s_base.saturating_add(s_dual));
            let min_b = target_sum.saturating_sub(s_dual);
            let max_b = s_base.min(target_sum);
            if min_b >= max_b {
                let u_b = min_b;
                let u_d = target_sum.saturating_sub(u_b);
                let p_b = u_b.min(ext_base);
                let p_d = u_d.min(ext_dual);
                let p_tot = p_b + p_d;
                if p_tot > 0 {
                    let rep = if p_b != 0 { base_slot } else { dual_slot };
                    fixed_entries.push((rep, p_tot, p_b, p_d));
                }
                let i_b = u_b - p_b;
                let i_d = u_d - p_d;
                let i_tot = i_b + i_d;
                if i_tot > 0 {
                    let rep = if i_b != 0 { scoped_base } else { scoped_dual };
                    fixed_entries.push((rep, i_tot, i_b, i_d));
                }
            } else {
                let mut choices = Vec::with_capacity(max_b - min_b + 1);
                for u_b in min_b..=max_b {
                    let u_d = target_sum - u_b;
                    let p_b = u_b.min(ext_base);
                    let p_d = u_d.min(ext_dual);
                    let p_tot = p_b + p_d;
                    let i_b = u_b - p_b;
                    let i_d = u_d - p_d;
                    let i_tot = i_b + i_d;
                    let mut branch_entries = Vec::with_capacity(2);
                    if p_tot > 0 {
                        let rep = if p_b != 0 { base_slot } else { dual_slot };
                        branch_entries.push((rep, p_tot, p_b, p_d));
                    }
                    if i_tot > 0 {
                        let rep = if i_b != 0 { scoped_base } else { scoped_dual };
                        branch_entries.push((rep, i_tot, i_b, i_d));
                    }
                    choices.push(Self::from_raw_entries(
                        branch_entries,
                        OccurrenceMerge::Product,
                        None,
                        false,
                    ));
                }
                slot_factors.push(Self::merge_many(choices, OccurrenceMerge::Alternatives));
            }
        }
        let fixed = Self::from_raw_entries(
            fixed_entries,
            OccurrenceMerge::Product,
            None,
            self.selected_pair,
        );
        let mut result = if slot_factors.is_empty() {
            fixed
        } else {
            if !fixed.is_empty() || fixed.selected_pair || fixed.overflow.is_some() {
                slot_factors.insert(0, fixed);
            }
            Self::merge_many(slot_factors, OccurrenceMerge::Product)
        };
        if result.overflow.is_none() && self.overflow.is_some() {
            result.overflow = self.overflow;
        }
        result
    }

    /// Exact base-representation, dimension and index ordering for collision keys.
    /// Opposite orientations share a key while retaining independent use bounds.
    pub(super) fn compare(
        left: &Slot<LibraryRep, AbstractIndex>,
        right: &Slot<LibraryRep, AbstractIndex>,
    ) -> CmpOrdering {
        left.rep()
            .base()
            .rep
            .cmp(&right.rep().base().rep)
            .then_with(|| left.rep().dim.cmp(&right.rep().dim))
            .then_with(|| left.aind().cmp(&right.aind()))
    }

    pub(super) fn is_empty(&self) -> bool {
        self.indices.is_empty()
    }

    /// Whether multiplying by a tensor with this history leaves its partner's
    /// history unchanged: no index, no deferred overflow and no selected pair.
    pub(super) fn is_neutral(&self) -> bool {
        self.is_empty() && self.overflow.is_none() && !self.selected_pair
    }

    pub(super) fn entries(
        &self,
    ) -> impl Iterator<Item = (Slot<LibraryRep, AbstractIndex>, usize)> + '_ {
        self.indices
            .iter()
            .copied()
            .zip(self.dummies.iter())
            .map(|(slot, dummy)| {
                let count = if self
                    .overflow
                    .is_some_and(|overflow| Self::compare(&overflow, &slot).is_eq())
                {
                    3
                } else {
                    1 + usize::from(dummy)
                };
                (slot, count)
            })
    }

    /// Total multiplicity and independent per-variance branch bounds.
    pub(super) fn oriented_entries(
        &self,
    ) -> impl Iterator<Item = (Slot<LibraryRep, AbstractIndex>, usize, usize, usize)> + '_ {
        self.entries()
            .zip(&self.orientations)
            .map(|((slot, total), &orientations)| {
                (
                    slot,
                    total,
                    usize::from(orientations & 3),
                    usize::from((orientations >> 2) & 3),
                )
            })
    }

    /// Compare exact collision keys and independent bounds. The representative
    /// slot retains the first observed orientation, which is not itself a bound.
    pub(super) fn same_collision_history(&self, other: &Self) -> bool {
        self.indices.len() == other.indices.len()
            && self.oriented_entries().zip(other.oriented_entries()).all(
                |((left, total, base, dual), (right, other_total, other_base, other_dual))| {
                    Self::compare(&left, &right).is_eq()
                        && (total, base, dual) == (other_total, other_base, other_dual)
                },
            )
    }

    /// A replacement may remove internal pairs, but cannot introduce a new
    /// encoded index or increase its maximum count in an additive branch.
    pub(super) fn is_bounded_by(&self, source: &Self) -> bool {
        (self.overflow.is_none() || source.overflow.is_some())
            && self.oriented_entries().all(|(slot, count, base, dual)| {
                let Ok(position) = source
                    .indices
                    .binary_search_by(|candidate| Self::compare(candidate, &slot))
                else {
                    return false;
                };
                count <= source.count(slot)
                    && base <= usize::from(source.orientations[position] & 3)
                    && dual <= usize::from((source.orientations[position] >> 2) & 3)
            })
    }

    pub(super) fn count(&self, target: Slot<LibraryRep, AbstractIndex>) -> usize {
        let target = target.rep().base().slot(target.aind());
        match self
            .indices
            .binary_search_by(|slot| Self::compare(slot, &target))
        {
            Ok(_)
                if self
                    .overflow
                    .is_some_and(|overflow| Self::compare(&overflow, &target).is_eq()) =>
            {
                3
            }
            Ok(position) => 1 + usize::from(self.dummies[SlotIndex(position)]),
            Err(_) => 0,
        }
    }

    pub(super) fn add(&mut self, slot: Slot<LibraryRep, AbstractIndex>, count: usize) {
        let (base, dual) = if !slot.rep().rep.is_base() {
            (0, count)
        } else {
            (count, 0)
        };
        self.add_oriented(slot, count, base, dual);
    }

    pub(super) fn add_oriented(
        &mut self,
        slot: Slot<LibraryRep, AbstractIndex>,
        count: usize,
        base: usize,
        dual: usize,
    ) {
        if count == 0 {
            return;
        }
        if self.expr.is_none() {
            self.add_oriented_flat(slot, count, base, dual);
        } else {
            let mut extra = Self::default();
            extra.add_oriented_flat(slot, count, base, dual);
            *self = self.merge(&extra, OccurrenceMerge::Product);
        }
    }

    pub(super) fn add_oriented_flat(
        &mut self,
        slot: Slot<LibraryRep, AbstractIndex>,
        count: usize,
        base: usize,
        dual: usize,
    ) {
        if count == 0 {
            return;
        }
        match self
            .indices
            .binary_search_by(|candidate| Self::compare(candidate, &slot))
        {
            Ok(position) => {
                let previous = 1 + usize::from(self.dummies[SlotIndex(position)]);
                if previous.saturating_add(count) > 2 {
                    self.overflow.get_or_insert(slot);
                }
                self.dummies.add(SlotIndex(position));
                let orientations = self.orientations[position];
                self.orientations[position] =
                    (usize::from(orientations & 3).saturating_add(base).min(3) as u8)
                        | ((usize::from((orientations >> 2) & 3)
                            .saturating_add(dual)
                            .min(3) as u8)
                            << 2);
            }
            Err(position) => {
                let append = position == self.indices.len();
                self.indices.insert(position, slot);
                self.orientations
                    .insert(position, (base.min(3) as u8) | ((dual.min(3) as u8) << 2));
                if append {
                    self.dummies.push(count >= 2);
                } else {
                    self.dummies = self
                        .dummies
                        .iter()
                        .take(position)
                        .chain(iter::once(count >= 2))
                        .chain(self.dummies.iter().skip(position))
                        .collect();
                }
                if count > 2 {
                    self.overflow.get_or_insert(slot);
                }
            }
        }
    }

    pub(crate) fn append(&mut self, other: &Self) {
        *self = self.merge(other, OccurrenceMerge::Product);
    }

    fn has_orientation_flat(&self, slot: Slot<LibraryRep, AbstractIndex>) -> bool {
        let orientation = u32::from(!slot.rep().rep.is_base()) * 2;
        let target = slot.rep().base().slot(slot.aind());
        self.indices
            .binary_search_by(|candidate| Self::compare(candidate, &target))
            .ok()
            .is_some_and(|position| ((self.orientations[position] >> orientation) & 3) != 0)
    }

    /// Remove one selected public occurrence before simultaneous relabelling.
    fn remove(
        &mut self,
        slot: Slot<LibraryRep, AbstractIndex>,
    ) -> Result<(), TensorCompositionError> {
        let Some(root) = self.expr.clone() else {
            return self.remove_flat(slot);
        };
        self.without_expr().remove_flat(slot)?;
        let (in_degree, topo) = Self::collect_flat_dag(&root);
        let mut flat_kids = AHashMap::<usize, Vec<&Arc<OccurrenceExpr>>>::new();
        let mut coverage = AHashMap::<usize, (bool, bool)>::with_capacity(topo.len());
        for &node in &topo {
            let ptr = Arc::as_ptr(node) as usize;
            let entry = match node.as_ref() {
                OccurrenceExpr::Leaf(leaf) => {
                    let has = leaf.has_orientation_flat(slot);
                    (has, has)
                }
                OccurrenceExpr::Product(_) => {
                    let kids = Self::flattened_children(node, &in_degree);
                    let all_have = kids
                        .iter()
                        .any(|child| coverage[&(Arc::as_ptr(child) as usize)].0);
                    let any_have = kids
                        .iter()
                        .any(|child| coverage[&(Arc::as_ptr(child) as usize)].1);
                    flat_kids.insert(ptr, kids);
                    (all_have, any_have)
                }
                OccurrenceExpr::Alternatives(_) => {
                    let kids = Self::flattened_children(node, &in_degree);
                    let all_have = kids
                        .iter()
                        .all(|child| coverage[&(Arc::as_ptr(child) as usize)].0);
                    let any_have = kids
                        .iter()
                        .any(|child| coverage[&(Arc::as_ptr(child) as usize)].1);
                    flat_kids.insert(ptr, kids);
                    (all_have, any_have)
                }
            };
            coverage.insert(ptr, entry);
        }

        enum RemoveFrame<'a> {
            Enter(&'a Arc<OccurrenceExpr>),
            PushUntouched(&'a Arc<OccurrenceExpr>),
            Combine(usize, usize, OccurrenceMerge),
        }

        let mut removed_memo = AHashMap::<usize, BuiltOccurrenceExpr>::new();
        let mut results = Vec::<BuiltOccurrenceExpr>::new();
        let mut frames = vec![RemoveFrame::Enter(&root)];
        while let Some(frame) = frames.pop() {
            match frame {
                RemoveFrame::PushUntouched(node) => {
                    results.push(BuiltOccurrenceExpr::from_arc(node));
                }
                RemoveFrame::Enter(node) => {
                    let ptr = Arc::as_ptr(node) as usize;
                    if in_degree.get(&ptr).copied().unwrap_or(0) > 1
                        && let Some(cached) = removed_memo.get(&ptr)
                    {
                        results.push(cached.clone());
                        continue;
                    }
                    match node.as_ref() {
                        OccurrenceExpr::Leaf(leaf) => {
                            let mut updated = leaf.without_expr();
                            if updated.has_orientation_flat(slot) {
                                updated.remove_flat(slot)?;
                            }
                            let shared = in_degree.get(&ptr).copied().unwrap_or(0) > 1;
                            let built =
                                BuiltOccurrenceExpr::from_flat(updated).share_if_needed(shared);
                            if shared {
                                removed_memo.insert(ptr, built.clone());
                            }
                            results.push(built);
                        }
                        OccurrenceExpr::Product(_) => {
                            let kids = &flat_kids[&ptr];
                            let target = kids
                                .iter()
                                .position(|child| coverage[&(Arc::as_ptr(child) as usize)].0)
                                .or_else(|| {
                                    kids.iter().position(|child| {
                                        coverage[&(Arc::as_ptr(child) as usize)].1
                                    })
                                });
                            frames.push(RemoveFrame::Combine(
                                ptr,
                                kids.len(),
                                OccurrenceMerge::Product,
                            ));
                            for (index, &child) in kids.iter().enumerate().rev() {
                                if Some(index) == target {
                                    frames.push(RemoveFrame::Enter(child));
                                } else {
                                    frames.push(RemoveFrame::PushUntouched(child));
                                }
                            }
                        }
                        OccurrenceExpr::Alternatives(_) => {
                            let kids = &flat_kids[&ptr];
                            frames.push(RemoveFrame::Combine(
                                ptr,
                                kids.len(),
                                OccurrenceMerge::Alternatives,
                            ));
                            for &child in kids.iter().rev() {
                                if coverage[&(Arc::as_ptr(child) as usize)].1 {
                                    frames.push(RemoveFrame::Enter(child));
                                } else {
                                    frames.push(RemoveFrame::PushUntouched(child));
                                }
                            }
                        }
                    }
                }
                RemoveFrame::Combine(ptr, count, mode) => {
                    let parts = results.split_off(results.len() - count);
                    let shared = in_degree.get(&ptr).copied().unwrap_or(0) > 1;
                    let combined =
                        BuiltOccurrenceExpr::combine(parts, mode).share_if_needed(shared);
                    if shared {
                        removed_memo.insert(ptr, combined.clone());
                    }
                    results.push(combined);
                }
            }
        }
        let selected_pair = self.selected_pair;
        *self = results.pop().expect("removed root").into_occurrences();
        self.selected_pair |= selected_pair;
        Ok(())
    }

    fn remove_flat(
        &mut self,
        slot: Slot<LibraryRep, AbstractIndex>,
    ) -> Result<(), TensorCompositionError> {
        self.validate()?;
        let target = slot.rep().base().slot(slot.aind());
        let position = self
            .indices
            .binary_search_by(|candidate| Self::compare(candidate, &target))
            .map_err(|_| {
                TensorCompositionError::InvalidResultInterface(
                    "selected explicit port is absent from admitted index metadata".into(),
                )
            })?;
        if self.dummies[SlotIndex(position)] {
            let orientation = u32::from(!slot.rep().rep.is_base()) * 2;
            let mut bounds = self.orientations[position];
            let count = (bounds >> orientation) & 3;
            if count == 0 {
                return Err(TensorCompositionError::InvalidResultInterface(
                    "selected explicit port orientation is absent from admitted index metadata"
                        .into(),
                ));
            }
            bounds = (bounds & !(3 << orientation)) | ((count - 1) << orientation);
            self.orientations[position] = (bounds & 3).min(1) | ((((bounds >> 2) & 3).min(1)) << 2);
            let stored_orientation = u32::from(!self.indices[position].rep().rep.is_base()) * 2;
            if (self.orientations[position] >> stored_orientation) & 3 == 0 {
                let old = self.indices[position];
                let representation = old.rep().base();
                self.indices[position] = if self.orientations[position] & 3 != 0 {
                    representation.slot(old.aind())
                } else {
                    representation.dual().slot(old.aind())
                };
            }
            self.dummies.sub(SlotIndex(position));
        } else {
            self.indices.remove(position);
            self.orientations.remove(position);
            self.dummies = self
                .dummies
                .iter()
                .enumerate()
                .filter_map(|(index, dummy)| (index != position).then_some(dummy))
                .collect();
        }
        Ok(())
    }

    pub(crate) fn branch_max(&mut self, other: &Self) {
        *self = self.merge(other, OccurrenceMerge::Alternatives);
    }

    fn merge(&self, other: &Self, mode: OccurrenceMerge) -> Self {
        let mut result = self.merge_flat(other, mode);
        result.expr = match mode {
            OccurrenceMerge::Product => {
                if self.expr.is_none() && other.expr.is_none() {
                    None
                } else {
                    Self::build_product_expr([self, other])
                }
            }
            OccurrenceMerge::Alternatives => {
                if self.expr.is_none() && other.expr.is_none() {
                    if self.is_bounded_by(other) || other.is_bounded_by(self) {
                        None
                    } else {
                        Some(Arc::new(OccurrenceExpr::Alternatives(vec![
                            self.as_expr_arc(),
                            other.as_expr_arc(),
                        ])))
                    }
                } else {
                    Self::build_alternatives_expr([self, other])
                }
            }
        };
        result
    }

    fn merge_flat(&self, other: &Self, mode: OccurrenceMerge) -> Self {
        let mut indices = Vec::with_capacity(self.indices.len() + other.indices.len());
        let mut dummies: SubSet<SlotIndex> = iter::empty().collect();
        let mut orientations = Vec::with_capacity(self.indices.len() + other.indices.len());
        let mut overflow = self.overflow.or(other.overflow);
        let mut left = self.oriented_entries().peekable();
        let mut right = other.oriented_entries().peekable();
        loop {
            let (slot, count, base, dual) = match (left.peek(), right.peek()) {
                (Some(&(left_slot, _, _, _)), Some(&(right_slot, _, _, _))) => {
                    match Self::compare(&left_slot, &right_slot) {
                        CmpOrdering::Less => left
                            .next()
                            .expect("peek established a remaining left index"),
                        CmpOrdering::Greater => right
                            .next()
                            .expect("peek established a remaining right index"),
                        CmpOrdering::Equal => {
                            let (slot, left_count, left_base, left_dual) = left
                                .next()
                                .expect("peek established a remaining left index");
                            let (_, right_count, right_base, right_dual) = right
                                .next()
                                .expect("peek established a remaining right index");
                            (
                                slot,
                                if matches!(mode, OccurrenceMerge::Alternatives) {
                                    left_count.max(right_count)
                                } else {
                                    left_count.saturating_add(right_count)
                                },
                                if matches!(mode, OccurrenceMerge::Alternatives) {
                                    left_base.max(right_base)
                                } else {
                                    left_base.saturating_add(right_base)
                                },
                                if matches!(mode, OccurrenceMerge::Alternatives) {
                                    left_dual.max(right_dual)
                                } else {
                                    left_dual.saturating_add(right_dual)
                                },
                            )
                        }
                    }
                }
                (Some(_), None) => left
                    .next()
                    .expect("peek established a remaining left index"),
                (None, Some(_)) => right
                    .next()
                    .expect("peek established a remaining right index"),
                (None, None) => break,
            };
            indices.push(slot);
            dummies.push(count >= 2);
            orientations.push((base.min(3) as u8) | ((dual.min(3) as u8) << 2));
            if count > 2 {
                overflow.get_or_insert(slot);
            }
        }
        Self {
            indices,
            dummies,
            orientations,
            overflow,
            selected_pair: self.selected_pair || other.selected_pair,
            expr: None,
        }
    }

    pub(super) fn retain(
        &mut self,
        mut keep: impl FnMut(&Slot<LibraryRep, AbstractIndex>) -> bool,
    ) {
        if self.expr.is_none() {
            self.retain_flat(&mut keep);
        } else {
            *self = self
                .transform_expr(&mut |leaf| {
                    let mut filtered = leaf.without_expr();
                    filtered.retain_flat(&mut keep);
                    Ok::<_, Infallible>(filtered)
                })
                .expect("infallible");
        }
    }

    fn retain_flat(&mut self, keep: &mut impl FnMut(&Slot<LibraryRep, AbstractIndex>) -> bool) {
        let mut position = 0;
        let mut dummies: SubSet<SlotIndex> = iter::empty().collect();
        let mut orientations = Vec::new();
        self.indices.retain(|slot| {
            let retain = keep(slot);
            if retain {
                dummies.push(self.dummies[SlotIndex(position)]);
                orientations.push(self.orientations[position]);
            }
            position += 1;
            retain
        });
        self.dummies = dummies;
        self.orientations = orientations;
    }

    pub(super) fn repeat(&mut self, repetitions: usize) {
        if repetitions == 0 {
            self.indices.clear();
            self.dummies = iter::empty().collect();
            self.orientations.clear();
            self.expr = None;
        } else if repetitions > 1 {
            if self.expr.is_none() {
                self.repeat_flat(repetitions);
            } else {
                *self = self
                    .transform_expr(&mut |leaf| {
                        let mut repeated = leaf.without_expr();
                        repeated.repeat_flat(repetitions);
                        Ok::<_, Infallible>(repeated)
                    })
                    .expect("infallible");
            }
        }
    }

    fn repeat_flat(&mut self, repetitions: usize) {
        if repetitions == 0 {
            self.indices.clear();
            self.dummies = iter::empty().collect();
            self.orientations.clear();
        } else if repetitions > 1 {
            self.overflow = self.overflow.or_else(|| {
                self.entries()
                    .find(|(_, count)| count.saturating_mul(repetitions) > 2)
                    .map(|(slot, _)| slot)
            });
            self.dummies = SubSet::full(self.indices.len());
            for bounds in &mut self.orientations {
                *bounds = (usize::from(*bounds & 3).saturating_mul(repetitions).min(3) as u8)
                    | ((usize::from((*bounds >> 2) & 3)
                        .saturating_mul(repetitions)
                        .min(3) as u8)
                        << 2);
            }
        }
    }

    pub(crate) fn validate(&self) -> Result<(), TensorCompositionError> {
        if let Some(slot) = self.overflow {
            return Err(TensorCompositionError::InvalidExplicitMultiplicity {
                index: slot.aind(),
                occurrences: 3,
            });
        }
        Ok(())
    }
}

/// Reject Einstein indices that occur more than twice in any additive branch.
///
/// The walk follows tensor-bearing arguments only, so representation-valued
/// scalar metadata is not mistaken for a structural port. Additive branches
/// are checked independently because each summand owns the same public
/// interface rather than contributing another occurrence of it.
pub fn validate_explicit_index_occurrences(atom: &Atom) -> Result<(), TensorCompositionError> {
    let occurrences =
        ExplicitIndexOccurrences::from_atom(atom.as_view(), &mut SlotMatcher::default());
    occurrences.validate()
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
    /// for [`SymbolicTensor::multiply`]; the plan's public ports are never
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
                let mut occurrences = ExplicitIndexOccurrences::product(&[left, right])?;
                if interface.has_unresolved_ports() {
                    // Partial-source histories omit storage Open markers. The
                    // surviving declared boundary still owns those identities.
                    occurrences.branch_max(&ExplicitIndexOccurrences::from_interface(&interface));
                    occurrences.validate()?;
                }
                let atom = left.expression.as_ref() * right.expression.as_ref();
                let mut value =
                    SymbolicTensor::from_validated_parts(atom, interface, Arc::new(occurrences));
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
        self.explicit_index_occurrences()?;
        materialized.explicit_index_occurrences()?;
        let mut semantic = Self::from_validated_parts(
            self.expression,
            PartialStructure::from_logical_slots(
                retained.iter().map(|&position| semantic_slots[position]),
            ),
            Arc::clone(
                self.proofs
                    .occurrences
                    .get()
                    .expect("published index history"),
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
            Arc::clone(
                materialized
                    .proofs
                    .occurrences
                    .get()
                    .expect("published index history"),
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
        self.explicit_index_occurrences()?.validate()?;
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
        self.retire_zero_history();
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
        self.explicit_index_occurrences()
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
    /// This changes only interface layout: leaf arguments, index identities and
    /// carried collision history retain their meanings. Unresolved interfaces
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
            self.explicit_index_occurrences()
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
        let mut occurrences = ExplicitIndexOccurrences::product(&[self])?;
        let mut logical = self.structure.logical_slots();
        let mut mapped = Vec::new();
        let mut materialized = Vec::new();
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
                } else {
                    // Product metadata filters storage markers while anonymous
                    // ports survive. Such a marker is materialized here, not
                    // removed as a retained named occurrence.
                    materialized.push(slot.rep().slot(index));
                }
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
        // Decrement every old use first, so swaps and partial relabellings of
        // repeated free indices do not create transient third occurrences.
        for &(source, _) in &mapped {
            occurrences.remove(source)?;
        }
        for &(_, target) in &mapped {
            occurrences.add(target, 1);
        }
        for slot in materialized {
            occurrences.add(slot, 1);
        }
        // If relabelling splits a repeated key, the surviving public singleton
        // supplies its exact orientation rather than the old pair's representative.
        for slot in &logical {
            if let PartialIndex::Explicit(index) = slot.aind {
                let slot = slot.rep().slot(index);
                if occurrences.count(slot) == 1 {
                    occurrences.remove(slot)?;
                    occurrences.add(slot, 1);
                }
            }
        }
        let interface = PartialStructure::from_logical_slots(logical);
        if !explicit {
            // Partial-source product history omits storage markers. Publish
            // every surviving boundary occurrence before filling the proof
            // cell, including untouched markers when the last Open is filled.
            occurrences.branch_max(&ExplicitIndexOccurrences::from_interface(&interface));
        }
        occurrences.validate()?;
        let mut value = Self::from_validated_parts(atom, interface, Arc::new(occurrences));
        value.proofs.inherit_interfaces([&rewritten, &self.proofs]);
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
        self.explicit_index_occurrences()?;
        let value = SymbolicTensor::from_validated_parts(
            atom,
            interface,
            Arc::clone(
                self.proofs
                    .occurrences
                    .get()
                    .expect("published index history"),
            ),
        );
        value.validate_rewrite("normalize_closed_root_chain", &[&self])
    }

    /// Form an outer product without implicit contractions.
    ///
    /// Named free axes use canonical representation/index order; leaf argument
    /// order is unchanged. If any free port is unresolved or carries an internal
    /// open-axis marker, axes retain left-then-right logical order. A scalar
    /// operand also produces canonical named axes while preserving positional ports.
    /// Each operand owns its live private dummies, which are renamed apart as
    /// for [`Self::multiply`]. See the [example](Self::materialized).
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
        let occurrences = ExplicitIndexOccurrences::product(&[self, right])?;
        SymbolicTensor::from_validated_parts(
            atom,
            ProductPlan::free_interface(&self.structure, &right.structure, &[]),
            Arc::new(occurrences),
        )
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
    /// for [`Self::multiply`] before the selected ports contract. Public ports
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
        let occurrences =
            ExplicitIndexOccurrences::product(&[materialized_left, materialized_right])?;
        let mut result =
            SymbolicTensor::from_validated_parts(atom, interface, Arc::new(occurrences));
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
            self.explicit_index_occurrences()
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
    /// for [`Self::multiply`]; channels and spectator ports are public and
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
        let shared = shared_index(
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
        let mut occurrences = ExplicitIndexOccurrences::product(&[self, right])?;
        if let Some(index) = shared {
            occurrences.add(
                left_output.rep().slot(index),
                usize::from(matches!(left_output.aind, PartialIndex::Open(_)))
                    + usize::from(matches!(right_input.aind, PartialIndex::Open(_))),
            );
            occurrences.validate()?;
        }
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
            let value =
                SymbolicTensor::from_validated_parts(Atom::Zero, interface, Arc::new(occurrences));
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
        let mut value =
            SymbolicTensor::from_validated_parts(atom, interface, Arc::new(occurrences));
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
    /// scope first; see [`Self::multiply_many`] for batched products.
    ///
    /// # Errors
    ///
    /// Rejects invalid source metadata, ambiguous compatible pairings, unsupported
    /// channel composition, or explicit-index multiplicity which no private
    /// renaming resolves, such as a port meeting a pair retained by cancelled
    /// history.
    pub fn multiply(
        &self,
        right: &SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorCompositionError> {
        for source in [self, right] {
            if !source.structure.has_unresolved_ports() {
                source
                    .explicit_index_occurrences()
                    .map_err(TensorCompositionError::from)?;
            } else {
                ExplicitIndexOccurrences::product(&[source])?;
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
            // A scalar that normalized to one can still own hidden dummy indices.
            // Only the literal unit with neutral history leaves its partner's
            // occurrence counts and pair selection unchanged.
            let unit_product =
                [(left, right), (right, left)]
                    .into_iter()
                    .find_map(|(unit, source)| {
                        if !unit.is_scalar() || unit.expression != Atom::one() {
                            return None;
                        }
                        let history = unit.proofs.occurrences.get()?;
                        history.is_neutral().then_some(source)
                    });
            let occurrences = if let Some(history) =
                unit_product.and_then(|source| source.proofs.occurrences.get())
            {
                history.validate()?;
                Arc::clone(history)
            } else {
                Arc::new(ExplicitIndexOccurrences::product(&[left, right])?)
            };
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
            let mut value = Self::from_validated_parts(expression, interface, occurrences);
            value
                .proofs
                .inherit_product_interfaces([&generated, &left.proofs, &right.proofs]);
            let _ = value.proofs.normalized_product.set(true);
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
            self.explicit_index_occurrences()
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
        let mut occurrences = ExplicitIndexOccurrences::product(&[self])?;
        if let Some(index) = shared {
            occurrences.add(
                input.rep().slot(index),
                usize::from(matches!(input.aind, PartialIndex::Open(_)))
                    + usize::from(matches!(output.aind, PartialIndex::Open(_))),
            );
            occurrences.validate()?;
        }
        let interface = without_positions(&self.structure, &[channel.input, channel.output]);
        if self.expression.as_view().is_zero() {
            if let TraceOrder::Ordered(reading_point) = order
                && reading_point > 0
            {
                return Err(TensorCompositionError::InvalidResultInterface(format!(
                    "reading point {reading_point} is outside a zero trace"
                )));
            }
            let mut value =
                SymbolicTensor::from_validated_parts(Atom::Zero, interface, Arc::new(occurrences))
                    .validate_rewrite("trace_ports", &[self])?;
            // The traced endpoints of a zero form a dead pair; only the
            // remaining ports stay reserved.
            value.retire_zero_history();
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
            let mut value =
                SymbolicTensor::from_validated_parts(atom, interface, Arc::new(occurrences));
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
        let mut value =
            SymbolicTensor::from_validated_parts(atom, interface, Arc::new(occurrences));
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

impl Mul<SymbolicTensor<PartialStructure>> for SymbolicTensor<PartialStructure> {
    type Output = Result<SymbolicTensor<PartialStructure>, TensorCompositionError>;

    #[inline]
    fn mul(self, rhs: SymbolicTensor<PartialStructure>) -> Self::Output {
        self.multiply(&rhs)
    }
}

impl Mul<&SymbolicTensor<PartialStructure>> for SymbolicTensor<PartialStructure> {
    type Output = Result<SymbolicTensor<PartialStructure>, TensorCompositionError>;

    #[inline]
    fn mul(self, rhs: &SymbolicTensor<PartialStructure>) -> Self::Output {
        self.multiply(rhs)
    }
}

impl Mul<SymbolicTensor<PartialStructure>> for &SymbolicTensor<PartialStructure> {
    type Output = Result<SymbolicTensor<PartialStructure>, TensorCompositionError>;

    #[inline]
    fn mul(self, rhs: SymbolicTensor<PartialStructure>) -> Self::Output {
        self.multiply(&rhs)
    }
}

impl Mul<&SymbolicTensor<PartialStructure>> for &SymbolicTensor<PartialStructure> {
    type Output = Result<SymbolicTensor<PartialStructure>, TensorCompositionError>;

    #[inline]
    fn mul(self, rhs: &SymbolicTensor<PartialStructure>) -> Self::Output {
        self.multiply(rhs)
    }
}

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
    use spenso::structure::abstract_index::DUMMY_INDEX_TAG;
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
                |left, right| left.multiply(right),
            )
            .unwrap();
        let actual = SymbolicTensor::multiply_many(factors.iter().copied()).unwrap();
        assert_eq!(actual.expression, expected.expression);
        assert_eq!(
            actual.structure.logical_slots(),
            expected.structure.logical_slots()
        );
        let actual_history = actual.explicit_index_occurrences().unwrap();
        let expected_history = expected.explicit_index_occurrences().unwrap();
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
            let result = left.multiply(right).unwrap();
            assert_eq!(calls.load(Ordering::Relaxed), expected_calls);
            assert_eq!(result.expression, expected);
            assert_eq!(result.structure, source.structure);
            assert_eq!(result.proofs.normalized_product.get(), Some(&true));
            assert!(Arc::ptr_eq(
                result.proofs.occurrences.get().unwrap(),
                source.proofs.occurrences.get().unwrap()
            ));
            assert!(Arc::ptr_eq(
                result.proofs.admitted_interfaces.get().unwrap(),
                source.proofs.admitted_interfaces.get().unwrap()
            ));
            assert_eq!(result.explicit_index_occurrences().unwrap().count(dummy), 2);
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
    fn scalar_unit_products_keep_hidden_unit_history_and_canonicalize_named_ports() {
        test_support::test_initialize();
        let [a, b, dummy] = [90221, 90222, 90223]
            .map(|label| rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(label))));
        let head = tensor_symbol!("unit_product_ordered_ports");
        let source = partial_tensor(head, &[b, a], &[b, a]);
        let one = SymbolicTensor::infer(Atom::one()).unwrap();
        assert_ne!(source.structure.logical_slots(), vec![a, b]);
        for result in [
            source.multiply(&one).unwrap(),
            one.multiply(&source).unwrap(),
        ] {
            assert_eq!(result.expression, source.expression);
            assert_eq!(result.structure.logical_slots(), vec![a, b]);
            assert_eq!(result.proofs.normalized_product.get(), Some(&true));
        }

        let dummy_slot = rep().slot::<AbstractIndex, _>(AbstractIndex::Normal(90223));
        let mut history = ExplicitIndexOccurrences::default();
        history.add(dummy_slot, 2);
        history.selected_pair = true;
        let hidden = SymbolicTensor::from_validated_parts(
            Atom::one(),
            PartialStructure::from_logical_slots([]),
            Arc::new(history),
        );
        let probe = partial_tensor(head, &[dummy], &[dummy]);
        for product in [hidden.multiply(&probe), probe.multiply(&hidden)] {
            assert!(matches!(
                product,
                Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
            ));
        }
        for result in [
            source.multiply(&hidden).unwrap(),
            hidden.multiply(&source).unwrap(),
        ] {
            let history = result.explicit_index_occurrences().unwrap();
            assert_eq!(history.count(dummy_slot), 2);
            assert!(history.selected_pair);
            assert_eq!(result.structure.logical_slots(), vec![a, b]);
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
            source.multiply(&one).unwrap(),
            one.multiply(&source).unwrap(),
            SymbolicTensor::multiply_many([&source, &one]).unwrap(),
        ] {
            assert_eq!(product.structure, source.structure);
            assert_eq!(
                product
                    .explicit_index_occurrences()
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
                    .explicit_index_occurrences()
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
                |left, right| left.multiply(right),
            )
            .unwrap();
        let actual = SymbolicTensor::multiply_many(factors()).unwrap();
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
            &product.multiply(&probe).unwrap(),
            reused,
        );
        test_support::assert_port_kept_beside_renamed_pair(
            &SymbolicTensor::multiply_many([&product, &probe]).unwrap(),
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
        assert_eq!(
            closed_zero
                .explicit_index_occurrences()
                .unwrap()
                .count(retained),
            0
        );
        let scalar = SymbolicTensor::infer(Atom::num(2)).unwrap();
        let scoped_zero = assert_many_matches_fold(&[&closed_zero, &scalar]);
        let accepted = assert_many_matches_fold(&[&scoped_zero, &a]);
        assert_eq!(accepted.expression, Atom::Zero);
        assert_eq!(
            accepted.structure.logical_slots(),
            a.structure.logical_slots()
        );
        assert_eq!(
            accepted
                .explicit_index_occurrences()
                .unwrap()
                .count(retained),
            1
        );

        // Multiplicative zero erases the payload and with it the pair it
        // contracted, so a later use of that index is a fresh port.
        let scalar_zero = SymbolicTensor::infer(Atom::Zero).unwrap();
        let erased = assert_many_matches_fold(&[&pair, &scalar_zero, &scalar]);
        assert_eq!(erased.expression, Atom::Zero);
        assert!(erased.is_scalar());
        assert_eq!(
            erased.explicit_index_occurrences().unwrap().count(retained),
            0
        );
        for result in [
            erased.multiply(&a),
            SymbolicTensor::multiply_many([&erased, &a]),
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
            SymbolicTensor::multiply_many([&nominal, &a, &b]),
            Err(TensorCompositionError::Ambiguous(pairs))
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
                .explicit_index_occurrences()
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
        let pair = a.multiply(&b).unwrap();
        assert!(pair.is_scalar());
        // The outer pair is renamed apart from a third, free use of its name.
        let third_use = |value: &SymbolicTensor<PartialStructure>| {
            test_support::assert_port_kept_beside_renamed_pair(
                &value.multiply(&a).unwrap(),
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
            assert_eq!(
                collapsed
                    .explicit_index_occurrences()
                    .unwrap()
                    .count(retained),
                2
            );
            third_use(&collapsed);
            third_use(&SymbolicTensor::multiply_many([&collapsed, &x]).unwrap());
            // A power repeats the contracted scalar, not its separate factors.
            assert_eq!(
                collapsed.pow(&two).unwrap().expression,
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
        assert_eq!(
            closed.explicit_index_occurrences().unwrap().count(retained),
            0
        );
        assert_eq!(closed.multiply(&a).unwrap().rank(), 1);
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
            let Err(TensorCompositionError::Ambiguous(pairs)) =
                SymbolicTensor::multiply_many(factors)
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
        let contracted = left.multiply(&right).unwrap();
        assert!(contracted.is_scalar());
        // Live pairs are renamed apart from the probe's free ports. A zero
        // keeps no dead pair, so the probe's ports survive as nominal ports.
        let annihilated = contracted
            .multiply(&SymbolicTensor::infer(Atom::Zero).unwrap())
            .unwrap();
        assert!(annihilated.is_zero());
        for probe in [&left, &right] {
            let product = SymbolicTensor::multiply_many([&contracted, probe]).unwrap();
            for index in [99733, 99739] {
                test_support::assert_port_kept_beside_renamed_pair(
                    &product,
                    rep().slot(AbstractIndex::Normal(index)),
                );
            }
            let ranked = SymbolicTensor::multiply_many([&annihilated, probe]).unwrap();
            assert!(ranked.is_zero());
            assert_eq!(
                ranked.structure.logical_slots(),
                probe.structure.canonical().external_structure()
            );
        }
    }

    #[test]
    fn collision_history_comparison_preserves_keys_totals_and_variance_bounds() {
        test_support::test_initialize();
        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let index = AbstractIndex::Normal(1003971);
        let history = |slot, total, base, dual| {
            let mut occurrences = ExplicitIndexOccurrences::default();
            occurrences.add_oriented(slot, total, base, dual);
            occurrences
        };
        let original = history(base.slot(index), 2, 1, 1);
        let reversed = history(base.dual().slot(index), 2, 1, 1);
        assert!(original.same_collision_history(&reversed));
        assert!(reversed.same_collision_history(&original));
        for changed in [
            history(base.slot(index), 1, 1, 1),
            history(base.slot(index), 2, 2, 1),
            history(base.slot(index), 2, 1, 2),
            history(base.slot(AbstractIndex::Normal(1003972)), 2, 1, 1),
            history(ColorFundamental {}.new_rep(4).cast().slot(index), 2, 1, 1),
            history(
                ExtendibleReps::EUCLIDEAN.new_rep(3).cast().slot(index),
                2,
                1,
                1,
            ),
            ExplicitIndexOccurrences::default(),
        ] {
            assert!(!original.same_collision_history(&changed));
            assert!(!changed.same_collision_history(&original));
        }
    }

    #[test]
    fn multiply_many_history_preserves_orientation_branch_bounds_and_selected_pair() {
        test_support::test_initialize();
        let base: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let index = AbstractIndex::Normal(99741);
        let port = base.slot(PartialIndex::Explicit(index));
        let v = partial_tensor(SPENSO_TAG.tensor_symbol("many_oriented"), &[port], &[port]);
        let square = assert_many_matches_fold(&[&v, &v]);
        assert_eq!(square.rank(), 2);
        assert_eq!(square.expression, v.expression.pow(2));
        let mut mixed = ExplicitIndexOccurrences::default();
        mixed.add(base.dual().slot(index), 1);
        mixed.add(base.slot(index), 1);
        let mut bases = ExplicitIndexOccurrences::default();
        bases.add(base.slot(index), 2);
        mixed.branch_max(&bases);
        mixed.selected_pair = true;
        // Exercise the inherited branch bounds at their owner: both maxima
        // can be present without their sum being the total multiplicity.
        let carrier = SymbolicTensor::from_validated_parts(
            Atom::one(),
            PartialStructure::from_logical_slots([]),
            Arc::new(mixed),
        );
        let scalar = SymbolicTensor::infer(Atom::num(3)).unwrap();
        let product = assert_many_matches_fold(&[&carrier, &scalar]);
        let history = product.explicit_index_occurrences().unwrap();
        assert_eq!(
            history.oriented_entries().collect::<Vec<_>>(),
            [(base.dual().slot(index), 2, 2, 1)]
        );
        assert!(history.selected_pair);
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
        let history = result.explicit_index_occurrences().unwrap();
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
            &paired.multiply(&factors[22]).unwrap(),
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
                |product, factor| product.multiply(factor),
            )
            .unwrap();
        let actual = SymbolicTensor::multiply_many(&factors).unwrap();
        assert!(actual.same_value(&expected));
        assert_eq!(actual.structure.logical_slots(), [ports[0], ports[48]]);
        assert_eq!(
            actual
                .explicit_index_occurrences()
                .unwrap()
                .oriented_entries()
                .collect::<Vec<_>>(),
            expected
                .explicit_index_occurrences()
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
        let Err(TensorCompositionError::Ambiguous(pairs)) =
            SymbolicTensor::multiply_many([&left, &right])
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
        let Err(TensorCompositionError::Ambiguous(pairs)) =
            SymbolicTensor::multiply_many([&repeated, &partner])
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
                .explicit_index_occurrences()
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
            result.multiply(&probe),
            Err(TensorCompositionError::Ambiguous(_))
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
        let actual = SymbolicTensor::multiply_many(&factors).unwrap();
        assert!(actual.same_value(&expected));
        assert_eq!(actual.rank(), specifications.len());
    }

    #[test]
    fn multiply_many_preserves_repeated_ports_among_twenty_one_exact_dimension_keys() {
        test_support::test_initialize();
        // Distinct symbolic dimensions are separate exact keys. Repeated ports
        // in one factor retain their nominal rank and bounded history.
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
        assert_eq!(
            result
                .explicit_index_occurrences()
                .unwrap()
                .entries()
                .count(),
            19
        );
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
        let actual = SymbolicTensor::multiply_many(&factors).unwrap();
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
        let dot = a.multiply(&b).unwrap();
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
        let actual = SymbolicTensor::multiply_many(factors).unwrap();
        assert!(actual.same_value(&expected));
        assert_eq!(actual.expression, Atom::Zero);
        assert_eq!(actual.structure.logical_slots(), [slot(k), slot(l)]);
        // The zero keeps only its nominal ports: the dot and the hidden pair
        // died with the payload and no longer reserve their indices.
        let history = actual.explicit_index_occurrences().unwrap();
        assert_eq!(history.entries().count(), 2);
        for (index, count) in [(i, 0), (j, 0), (k, 1), (l, 1)] {
            assert_eq!(history.count(rep().slot(index)), count);
        }
        for (index, probe) in [(i, &a), (j, &u)] {
            for result in [
                actual.multiply(probe),
                SymbolicTensor::multiply_many([&actual, probe]),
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
        assert!(matches!(
            product.multiply(&a),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));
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
                |left, right| left.multiply(right),
            )
            .unwrap();
        let actual = SymbolicTensor::multiply_many([&v, &w, &scalar]).unwrap();
        assert!(actual.is_scalar());
        assert_eq!(actual.expression, expected.expression);
        assert_eq!(
            actual.structure.logical_slots(),
            expected.structure.logical_slots()
        );

        // Include fixed source identities, including a name bearing the dummy
        // tag. Only the contractor's newly allocated internal name may change.
        let written =
            AbstractIndex::try_from(AbstractIndex::new_dummy().to_atom().as_view()).unwrap();
        let ports = [AbstractIndex::Normal(99781), written]
            .map(|index| rep().slot(PartialIndex::Explicit(index)));
        let spectator = partial_tensor(
            SPENSO_TAG.tensor_symbol("many_positional_named_spectator"),
            &ports,
            &ports,
        );
        let source_history =
            ExplicitIndexOccurrences::product(&[&v, &w, &scalar, &spectator]).unwrap();
        let source_indices = source_history
            .entries()
            .map(|(slot, _)| slot.aind())
            .collect::<HashSet<_>>();
        let expected = expected.multiply(&spectator).unwrap();
        let actual = SymbolicTensor::multiply_many([&actual, &spectator]).unwrap();
        assert_eq!(actual.expression, expected.expression);
        assert_eq!(
            actual.structure.logical_slots(),
            expected.structure.logical_slots()
        );
        let fresh_slot = |value: &SymbolicTensor<PartialStructure>| {
            let history = value.explicit_index_occurrences().unwrap();
            assert_eq!(
                history
                    .oriented_entries()
                    .filter(|(slot, _, _, _)| source_indices.contains(&slot.aind()))
                    .collect::<Vec<_>>(),
                source_history.oriented_entries().collect::<Vec<_>>()
            );
            let fresh = history
                .oriented_entries()
                .filter(|(slot, _, _, _)| !source_indices.contains(&slot.aind()))
                .collect::<Vec<_>>();
            let [(slot, 2, 2, 0)] = fresh.as_slice() else {
                panic!("one newly allocated internal pair must remain: {fresh:?}");
            };
            assert_eq!(slot.rep(), rep());
            assert!(
                slot.aind()
                    .to_atom()
                    .get_symbol()
                    .unwrap()
                    .has_tag(DUMMY_INDEX_TAG)
            );
            assert!(
                !value
                    .structure
                    .logical_slots()
                    .iter()
                    .any(|port| port.aind == PartialIndex::Explicit(slot.aind()))
            );
            *slot
        };
        let expected_dummy = fresh_slot(&expected);
        let actual_dummy = fresh_slot(&actual);
        let renamed = actual
            .explicit_index_occurrences()
            .unwrap()
            .mapped::<Infallible>(|slot| {
                Ok(if slot.aind() == actual_dummy.aind() {
                    slot.rep().slot(expected_dummy.aind())
                } else {
                    slot
                })
            })
            .unwrap();
        assert_eq!(
            renamed.oriented_entries().collect::<Vec<_>>(),
            expected
                .explicit_index_occurrences()
                .unwrap()
                .oriented_entries()
                .collect::<Vec<_>>()
        );
        assert_eq!(
            renamed.selected_pair,
            expected.explicit_index_occurrences().unwrap().selected_pair
        );
        for (value, dummy) in [(&expected, expected_dummy), (&actual, actual_dummy)] {
            let port = dummy.rep().slot(PartialIndex::Explicit(dummy.aind()));
            let probe = partial_tensor(
                SPENSO_TAG.tensor_symbol("many_positional_capture_probe"),
                &[port],
                &[port],
            );
            let position = value
                .structure
                .logical_slots()
                .iter()
                .position(|port| port.aind == PartialIndex::Explicit(AbstractIndex::Normal(99781)))
                .unwrap();
            for result in [
                value.multiply(&probe),
                value.reindex_interface_ports(&HashMap::from([(position, dummy.aind())])),
            ] {
                assert!(matches!(result,
                    Err(TensorCompositionError::InvalidExplicitMultiplicity { index, occurrences: 3 })
                        if index == dummy.aind()
                ));
            }
        }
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
        let result = SymbolicTensor::multiply_many(&rounded).unwrap();
        assert!(result.is_scalar());
        assert_eq!(
            result.expression,
            Atom::product(rounded.iter().map(|value| &value.expression))
        );
        assert!(result.explicit_index_occurrences().unwrap().is_empty());
        let callback = symbol!("many_custom_callback", norm = |_, _| {});
        let value =
            SymbolicTensor::infer(FunctionBuilder::new(callback).add_arg(3).finish()).unwrap();
        let scalar = SymbolicTensor::infer(Atom::num(7)).unwrap();
        let result = SymbolicTensor::multiply_many([&scalar, &value, &rounded[0]]).unwrap();
        assert!(result.is_scalar());
        assert!(result.explicit_index_occurrences().unwrap().is_empty());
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
        // The palette names index 62 `j` and index 61 `i`.
        assert!(position("<mi>j</mi>") < position("<mi>i</mi>"), "{html}");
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
        for result in [&scalar * &extra, scalar.outer(&extra)] {
            test_support::assert_port_kept_beside_renamed_pair(&result.unwrap(), reused);
        }
        // A zero retires the pair, so the free port meets no hidden use.
        let annihilated = scalar
            .multiply(&SymbolicTensor::infer(Atom::Zero).unwrap())
            .unwrap();
        for result in [&annihilated * &extra, annihilated.outer(&extra)] {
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
                .explicit_index_occurrences()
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
                .explicit_index_occurrences()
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
                .explicit_index_occurrences()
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
                left.multiply(&right)
            } else {
                left.contract_ports(&right, &[PortPair { left: 0, right: 0 }])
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
            left.multiply(right).unwrap()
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
        SCOPE_VALIDATIONS.with(|count| count.set(0));
        OCCURRENCE_FUNCTION_VISITS.with(|count| count.set(0));
        assert_eq!(
            factors[0]
                .materialize_interface_ports(&HashMap::from([(0, AbstractIndex::Normal(99101))]))
                .unwrap(),
            factors[0].expression
        );
        let result = factors[1..].iter().fold(factors[0].clone(), |left, right| {
            left.multiply(right).unwrap()
        });
        result.explicit_index_occurrences().unwrap();
        assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 0);
        assert_eq!(OCCURRENCE_FUNCTION_VISITS.with(|count| count.get()), 0);
        assert_eq!(
            result.expression,
            factors
                .iter()
                .fold(Atom::one(), |product, factor| product * &factor.expression)
        );
        assert_eq!(result.structure.logical_slots(), [slots[0], slots[5]]);

        // An internal pair remains visible to later products even after its
        // ports have disappeared from the established external interface, so
        // it is renamed apart from a later free use of its name.
        let extra = SymbolicTensor::infer(
            FunctionBuilder::new(SPENSO_TAG.tensor_symbol("admitted_product_extra"))
                .add_arg(port_atom(slots[2]))
                .finish(),
        )
        .unwrap();
        let reused = rep().slot(AbstractIndex::Normal(99102));
        test_support::assert_port_kept_beside_renamed_pair(
            &result.multiply(&extra).unwrap(),
            reused,
        );
        let history = Arc::clone(result.proofs.occurrences.get().unwrap());
        let produced =
            SymbolicTensor::from_validated_parts(result.expression, result.structure, history);
        test_support::assert_port_kept_beside_renamed_pair(
            &produced.multiply(&extra).unwrap(),
            reused,
        );
    }

    #[test]
    fn admitted_product_cancellation_keeps_collision_history_and_local_power_scopes() {
        test_support::test_initialize();
        let scalar = PartialStructure::from_logical_slots([]);
        let leaf = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("admitted_cancelled_power"))
            .add_arg(port_atom(
                rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(99111))),
            ))
            .finish();
        let square = SymbolicTensor::from_declared_parts(leaf.pow(2), scalar.clone()).unwrap();
        let inverse = SymbolicTensor::from_declared_parts(leaf.pow(-2), scalar).unwrap();
        // Construction metadata is authoritative even when ordinary algebra
        // would cancel these factors. Both admitted powers expose two uses of
        // this identity, so the product renames the right pair apart instead
        // of cancelling it by spelling.
        let renamed = square.multiply(&inverse).unwrap();
        assert!(renamed.is_scalar());
        assert_ne!(renamed.expression, Atom::one());
        let paired = rep().slot(AbstractIndex::Normal(99111));
        assert_eq!(
            renamed.explicit_index_occurrences().unwrap().count(paired),
            2
        );
        assert_eq!(test_support::written_uses(&renamed, paired), 1);

        let scalar = SymbolicTensor::from_declared_parts(
            Atom::one() + leaf.pow(2),
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        let free = SymbolicTensor::infer(leaf).unwrap();
        let scoped = scalar.multiply(&free).unwrap();
        assert_eq!(scoped.structure, free.structure);
        assert_eq!(
            scoped
                .proofs
                .occurrences
                .get()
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
        let product = oriented.multiply(&oriented).unwrap();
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
        let product = left.multiply(&right).unwrap();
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
        let occurrences = relabelled.explicit_index_occurrences().unwrap();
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
        let square = v.multiply(&v).unwrap();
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
        let square = v.multiply(&v).unwrap();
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
        let square = permuted.multiply(&permuted).unwrap();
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
        let power = a.multiply(&b).unwrap().pow(&two).unwrap();
        let sum = SymbolicTensor::infer(Atom::one() + &a.expression * &b.expression).unwrap();
        let v = SymbolicTensor::infer(atom("relabel_closed_v", i)).unwrap();
        for closed in [power, sum] {
            let value = closed.multiply(&v).unwrap();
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
        let pair = v.multiply(&base).unwrap();
        assert_eq!(pair.rank(), 1);
        let relabelled = pair
            .reindex_interface_ports(&HashMap::from([(0, j)]))
            .unwrap();
        let (hidden, total, base_max, dual_max) = relabelled
            .explicit_index_occurrences()
            .unwrap()
            .oriented_entries()
            .find(|(slot, _, _, _)| slot.aind() == i)
            .unwrap();
        assert_eq!((total, base_max, dual_max), (1, 1, 0));
        assert_eq!(hidden.rep(), representation);
        // Exercise independent branch maxima directly at their metadata owner,
        // without inferring a tensor interface from bare slot metadata.
        let mut occurrences = ExplicitIndexOccurrences::default();
        occurrences.add(representation.slot(i), 2);
        let mut mixed = ExplicitIndexOccurrences::default();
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
    fn admitted_cancellation_keeps_hidden_collisions_and_zero_retires_them_without_observation() {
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
        let inverse = a.multiply(&b).unwrap().pow(&minus_one).unwrap();
        let zero = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([slot]),
        )
        .unwrap();
        SCOPE_VALIDATIONS.with(|count| count.set(0));
        OCCURRENCE_FUNCTION_VISITS.with(|count| count.set(0));
        INFERENCE_CALLS.with(|count| count.set(0));

        let pair = a.multiply(&b).unwrap();
        let cancelled = pair.multiply(&inverse).unwrap();
        // A scalar bracket with one argument is an identity. Remove that
        // scope spelling explicitly so ordinary Atom normalization can cancel
        // the ratio, then carry the admitted construction history through it.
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
                .explicit_index_occurrences()
                .unwrap()
                .count(rep().slot(index)),
            2
        );
        assert!(matches!(
            cancelled.multiply(&a),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));

        // A zero binds nothing: the pair contracted against its nominal port
        // is dead, so a later port of that name stays free.
        let zero_pair = zero.multiply(&a).unwrap();
        assert!(zero_pair.is_zero());
        assert!(zero_pair.is_scalar());
        assert_eq!(
            zero_pair
                .explicit_index_occurrences()
                .unwrap()
                .count(rep().slot(index)),
            0
        );
        let ranked = zero_pair.multiply(&b).unwrap();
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
    fn admitted_compact_dot_retains_explicit_contraction_history() {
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
        let dot = left.multiply(&right).unwrap();
        assert!(
            matches!(dot.expression.as_view(), AtomView::Fun(fun) if fun.get_symbol() == SPENSO_TAG.dot)
        );
        assert_eq!(dot.explicit_index_occurrences().unwrap().count(slot), 2);
        assert!(matches!(
            dot.multiply(&left),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));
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
        let erased = left.multiply(&right).unwrap().multiply(&zero).unwrap();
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
        let occurrences = materialized.explicit_index_occurrences().unwrap();
        assert_eq!(occurrences.count(rep().slot(index)), 0);
        assert_eq!(occurrences.count(rep().slot(materialized_index)), 1);
        let continued = materialized.multiply(&left).unwrap();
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
        let mut forward = ExplicitIndexOccurrences::default();
        let mut reverse = ExplicitIndexOccurrences::default();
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
                .indices
                .windows(2)
                .all(|pair| ExplicitIndexOccurrences::compare(&pair[0], &pair[1]).is_lt())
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
        assert_eq!(value.multiply(&one).unwrap().expression, x * y);

        let slot = rep().slot(PartialIndex::Explicit(AbstractIndex::Normal(99117)));
        // A declared zero may carry repeated nominal axes. Multiplication by
        // one must not infer a contraction from its absent symbolic payload.
        let zero = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([slot, slot]),
        )
        .unwrap();
        let result = zero.multiply(&one).unwrap();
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
            let result = left.multiply(&right).unwrap();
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
            let zero_result = zero.multiply(&right).unwrap();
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
            left.multiply(&right).unwrap(),
            plan.apply(&left, &right).unwrap(),
        ] {
            assert_eq!(result.expression, &left.expression * &right.expression);
            assert_eq!(result.presentation_atom(), result.expression);
            assert_eq!(result.structure.logical_slots(), expected);
            assert!(result.structure.logical_slots().contains(&right_ports[1]));
            assert!(!result.structure.logical_slots().contains(&left_ports[2]));
            let occurrences = result.explicit_index_occurrences().unwrap();
            assert_eq!(occurrences.count(color.slot(AbstractIndex::Normal(8))), 2);
            SymbolicTensor::validate_interface(result.expression(), result.structure()).unwrap();
        }
        // Scalar results own canonical axes; the source declaration stays intact.
        let scalar = SymbolicTensor::infer(Atom::num(2)).unwrap();
        let canonical_left = left.structure.canonical().external_structure();
        assert_eq!(
            left.multiply(&scalar).unwrap().structure.logical_slots(),
            canonical_left
        );
        assert_eq!(
            scalar.multiply(&left).unwrap().structure.logical_slots(),
            canonical_left
        );
        assert_eq!(left.structure.logical_slots(), left_ports);
        let probe = admitted("canonical_named_probe", &[left_ports[2]]);
        let cancelled = left.try_sub(&left).unwrap().canonicalize_named_interface();
        for zero in [cancelled, left.with_checked_expression(Atom::Zero).unwrap()] {
            let result = zero.multiply(&right).unwrap();
            assert!(result.is_zero());
            assert_eq!(result.structure.logical_slots(), expected);
            // The nominal pair contracted into a zero is dead, so the probe
            // reintroduces its index as a fresh nominal port.
            let reopened = result.multiply(&probe).unwrap();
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
            (leaf.multiply(&two).unwrap(), Atom::num(2) * &atom),
            (
                ProductPlan::Scalar.apply(&leaf, &two).unwrap(),
                Atom::num(2) * &atom,
            ),
            (leaf.outer(&one).unwrap(), atom.clone()),
            (leaf.divide(&two).unwrap(), &atom / Atom::num(2)),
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
        assert!(leaf.pow(&one).unwrap().same_value(&leaf));
        assert_eq!(leaf.structure.logical_slots(), ports);
        assert_eq!(leaf.expression, atom);
        let zero = leaf.try_sub(&leaf).unwrap();
        assert!(zero.is_zero());
        assert_eq!(zero.structure.logical_slots(), [ports[1], ports[0]]);
        let square = zero.pow(&two).unwrap();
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
        let product = square.multiply(&probe).unwrap();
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
            assert_eq!(zero.multiply(&one).unwrap().structure, interface);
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
                        value
                            .explicit_index_occurrences()
                            .unwrap()
                            .count(rep().slot(marker)),
                        1
                    );
                    assert_eq!(
                        value
                            .explicit_index_occurrences()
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
                let occurrences = renamed.explicit_index_occurrences().unwrap();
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
                let occurrences = relabeled.explicit_index_occurrences().unwrap();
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
                let paired = relabeled.multiply(&probe).unwrap();
                assert_eq!(
                    paired
                        .explicit_index_occurrences()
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
            assert_eq!(left.multiply(&right).unwrap().rank(), 2);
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
            let result = left.multiply(&right).unwrap();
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
        let result = left.multiply(&right).unwrap();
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
                let result = left.multiply(right).unwrap();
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
                left.multiply(right),
                Err(TensorCompositionError::Ambiguous(_))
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
        assert!(
            matches!(&left * right, Err(TensorCompositionError::Ambiguous(pairs)) if pairs.len() == 4)
        );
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
            let result = left.multiply(right).unwrap();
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
                .multiply(factors[b])
                .unwrap()
                .multiply(factors[c])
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
        let result = left.multiply(&right).unwrap();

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
        let result = left.multiply(&right).unwrap();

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
        let chain = first.multiply(&second).unwrap();
        let chain = chain.multiply(&third).unwrap();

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
            source.multiply(&scalar_zero).unwrap(),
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
                    .explicit_index_occurrences()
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
                        .explicit_index_occurrences()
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
                let ranked = result.multiply(&probe).unwrap();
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
        assert_eq!(
            traced
                .explicit_index_occurrences()
                .unwrap()
                .count(minkowski.slot(AbstractIndex::Normal(90))),
            2,
        );
        let probe = SymbolicTensor::infer(
            FunctionBuilder::new(tensor_symbol!("canonical_chain_roles_probe"))
                .add_arg(port_atom(endpoint(90)))
                .finish(),
        )
        .unwrap();
        assert!(matches!(
            traced.multiply(&probe),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));
    }

    #[test]
    fn scalar_chain_wrappers_compose_and_trace_but_broadcasts_remain_scoped() {
        let first = tensor("wrapped_chain_first", &[rep(), rep()]);
        let second = tensor("wrapped_chain_second", &[rep(), rep()]);
        let third = tensor("wrapped_chain_third", &[rep(), rep()]);
        let chain = first.multiply(&second).unwrap();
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

            let product = wrapped.multiply(&third);
            let traced = SymbolicTensor::trace_unique(&wrapped);
            if can_extend {
                let expected = chain.multiply(&third).unwrap();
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
                    Err(TensorCompositionError::NestedChainLike)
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

        let result = left.multiply(&right).unwrap();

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
        let error = left.multiply(&right).unwrap_err();

        assert!(
            matches!(error, TensorCompositionError::Ambiguous(candidates) if candidates.len() == 3)
        );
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
    fn explicit_compose_rejects_a_third_explicit_occurrence() {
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
            Err(TensorCompositionError::InvalidExplicitMultiplicity {
                index: actual,
                occurrences: 3
            }) if actual == index
        ));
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
        let mut occurrences = ExplicitIndexOccurrences::default();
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
        let mut occurrences = ExplicitIndexOccurrences::default();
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
        let chain = first.multiply(&second).unwrap();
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
                zero.explicit_index_occurrences().unwrap();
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
                reindexed
                    .explicit_index_occurrences()
                    .unwrap()
                    .count(rep().slot(j)),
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
        let automatic = source.multiply(&vector).unwrap();
        assert_eq!(automatic.structure, direct.structure);
        assert_eq!(automatic.rank(), 1);
        assert!((&source * &vector).is_ok());
        assert_eq!(
            source.try_scalar_mul(&Atom::num(3)).unwrap().structure,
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
        let dot_product = outside.try_scalar_mul(&dot_scalar).unwrap();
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
                .explicit_index_occurrences()
                .unwrap()
                .count(rep().slot(index)),
            1
        );
        assert_eq!(
            dot_product
                .explicit_index_occurrences()
                .unwrap()
                .count(dot_slots[0]),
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

    /// The history which `SymbolicTensor::merge` publishes for one edge, with
    /// the number of leaves its projections filtered.
    fn contracted_history(
        left: &ExplicitIndexOccurrences,
        left_interface: &PartialStructure,
        right: &ExplicitIndexOccurrences,
        right_interface: &PartialStructure,
    ) -> (ExplicitIndexOccurrences, usize) {
        let before = SCOPED_PROJECTION_LEAVES.with(Cell::get);
        let history = ExplicitIndexOccurrences::contracted(
            left,
            right,
            Some((left_interface, right_interface)),
        );
        let work = SCOPED_PROJECTION_LEAVES.with(Cell::get) - before;
        history.validate().unwrap();
        (history, work)
    }

    fn history_nodes(history: &ExplicitIndexOccurrences) -> usize {
        history.expr.as_ref().map_or(0, |root| {
            ExplicitIndexOccurrences::collect_flat_dag(root).1.len()
        })
    }

    fn closed_pair(
        rep: Representation<LibraryRep>,
        index: AbstractIndex,
    ) -> ExplicitIndexOccurrences {
        let mut pair = ExplicitIndexOccurrences::default();
        pair.add(rep.slot(index), 1);
        pair.add(rep.dual().slot(index), 1);
        pair
    }

    fn summary(history: &ExplicitIndexOccurrences) -> Vec<(AbstractIndex, usize, usize, usize)> {
        history
            .oriented_entries()
            .map(|(slot, count, base, dual)| (slot.aind(), count, base, dual))
            .collect()
    }

    // More independent contractions than the flat pruning limit of 16. Before
    // these fixes, each projection of this chain kept a doubling number of
    // equivalent empty alternatives (1,151 at 24 pairs).
    const SUCCESSIVE_PAIRS: usize = 24;

    #[test]
    fn successive_closed_contractions_do_not_retain_equivalent_projections() {
        test_support::test_initialize();
        let rep: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let closed = PartialStructure::from_logical_slots([]);
        let indices = (0..SUCCESSIVE_PAIRS)
            .map(|offset| AbstractIndex::Normal(99_600 + offset))
            .collect::<Vec<_>>();
        let mut history = ExplicitIndexOccurrences::default();
        for &index in &indices {
            let work;
            (history, work) =
                contracted_history(&history, &closed, &closed_pair(rep, index), &closed);
            // Empty boundaries contribute no filtered branch.
            assert_eq!(work, 0);
            let projected = history.scoped(&closed);
            assert!(projected.is_empty() && !projected.has_branch_expr());
            assert!(
                projected
                    .same_summary(&history.project_exactly(&ExplicitIndexOccurrences::default()))
            );
        }
        let nodes = history_nodes(&history);
        assert!(nodes <= 2 * SUCCESSIVE_PAIRS + 2, "{nodes} history nodes");
        // Every closed pair remains an alternative with both orientations.
        assert_eq!(
            summary(&history),
            indices
                .iter()
                .map(|&index| (index, 2, 1, 1))
                .collect::<Vec<_>>()
        );
        assert!(history.has_branch_expr());
        assert!(history.overflow.is_none() && !history.selected_pair);
    }

    #[test]
    fn successive_contractions_behind_an_open_port_keep_its_later_history() {
        test_support::test_initialize();
        let rep: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let port = AbstractIndex::Normal(99_590);
        let open = PartialStructure::from_logical_slots([rep.slot(PartialIndex::Explicit(port))]);
        let boundary = ExplicitIndexOccurrences::from_interface(&open);
        let closed = PartialStructure::from_logical_slots([]);
        // A second occurrence, as of an external index also consumed inside a
        // compound metric, leaves the one-port boundary short of the history,
        // so every projection of it takes the exact path.
        for initial in [1, 2] {
            let mut history = ExplicitIndexOccurrences::default();
            history.add(rep.slot(port), initial);
            for offset in 0..SUCCESSIVE_PAIRS {
                let pair = closed_pair(rep, AbstractIndex::Normal(99_600 + offset));
                let (next, work) = contracted_history(&history, &open, &pair, &closed);
                let (swapped, swapped_work) = contracted_history(&pair, &closed, &history, &open);
                // Each order filters every leaf of the history at most once.
                let leaves = history_nodes(&history).max(1);
                assert!(
                    work <= leaves && swapped_work <= leaves,
                    "{work}, {swapped_work}"
                );
                assert!(swapped.same_summary(&next));
                history = next;
                let projected = history.scoped(&open);
                assert!(!projected.has_branch_expr());
                assert!(projected.same_summary(&history.project_exactly(&boundary)));
                assert_eq!(summary(&projected), [(port, initial, initial, 0)]);
            }
            let nodes = history_nodes(&history);
            assert!(nodes <= 2 * SUCCESSIVE_PAIRS + 2, "{nodes} history nodes");
            assert_eq!(
                history.oriented_counts(rep.slot(port)),
                (initial, initial, 0)
            );
            assert_eq!(summary(&history).len(), SUCCESSIVE_PAIRS + 1);

            // A later product closes a single port occurrence with its dual.
            if initial == 1 {
                let mut closing = ExplicitIndexOccurrences::default();
                closing.add(rep.dual().slot(port), 1);
                let dual = PartialStructure::from_logical_slots([rep
                    .dual()
                    .slot(PartialIndex::Explicit(port))]);
                let (closed_port, _) = contracted_history(&history, &open, &closing, &dual);
                assert_eq!(closed_port.oriented_counts(rep.slot(port)), (2, 1, 1));
                assert!(closed_port.scoped(&closed).is_empty());
            }

            // Relabelling transports the port through every retained branch.
            // Another use of the original label remains a fresh identity, and
            // a key already closed in another branch does not collide.
            let relabel = |target: AbstractIndex| {
                history
                    .mapped(|slot| {
                        Ok::<_, Infallible>(if slot.aind() == port {
                            slot.rep().slot(target)
                        } else {
                            slot
                        })
                    })
                    .unwrap()
            };
            let relabelled_port = AbstractIndex::Normal(99_591);
            let relabelled = relabel(relabelled_port);
            assert_eq!(
                relabelled.oriented_counts(rep.slot(relabelled_port)),
                (initial, initial, 0)
            );
            assert_eq!(relabelled.count(rep.slot(port)), 0);
            assert_eq!(summary(&relabelled).len(), SUCCESSIVE_PAIRS + 1);
            let used = AbstractIndex::Normal(99_600);
            let reused = relabel(used);
            assert!(reused.overflow.is_none());
            assert_eq!(reused.oriented_counts(rep.slot(used)), (2, initial, 1));
            assert_eq!(summary(&reused).len(), SUCCESSIVE_PAIRS);
        }
    }

    #[test]
    fn uncovered_or_flagged_projections_keep_their_exact_history() {
        test_support::test_initialize();
        let rep: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let port = AbstractIndex::Normal(99_580);
        let first = AbstractIndex::Normal(99_581);
        let second = AbstractIndex::Normal(99_582);
        let open = PartialStructure::from_logical_slots([rep.slot(PartialIndex::Explicit(port))]);
        let boundary = ExplicitIndexOccurrences::from_interface(&open);
        let closed = PartialStructure::from_logical_slots([]);
        let mut second_pair = ExplicitIndexOccurrences::default();
        second_pair.add(rep.slot(second), 2);

        // One branch uses the port with the opposite orientation.
        let mut oriented = ExplicitIndexOccurrences::default();
        oriented.add(rep.slot(port), 1);
        oriented.add(rep.slot(first), 2);
        let mut dual_branch = ExplicitIndexOccurrences::default();
        dual_branch.add(rep.dual().slot(port), 1);
        oriented.branch_max(&dual_branch);
        assert!(oriented.has_branch_expr());
        // One branch already uses the port's key twice, the other its dual.
        let mut repeated = ExplicitIndexOccurrences::default();
        repeated.add(rep.slot(port), 2);
        repeated.add(rep.slot(second), 2);
        repeated.branch_max(&dual_branch);
        assert!(repeated.has_branch_expr());
        for (history, expected) in [(&oriented, (1, 1, 1)), (&repeated, (2, 2, 1))] {
            let before = SCOPED_PROJECTION_LEAVES.with(Cell::get);
            let projected = history.scoped(&open);
            assert!(SCOPED_PROJECTION_LEAVES.with(Cell::get) > before);
            let exact = history.project_exactly(&boundary);
            assert!(projected.has_branch_expr());
            assert!(projected.has_same_expr(&exact) && projected.same_summary(&exact));
            assert_eq!(projected.oriented_counts(rep.slot(port)), expected);
            assert_eq!(projected.count(rep.slot(first)), 0);
            assert_eq!(projected.count(rep.slot(second)), 0);
        }

        // A selected pair survives a projection which the boundary covers.
        let mut selected = closed_pair(rep, first);
        selected.branch_max(&second_pair);
        assert!(selected.has_branch_expr());
        selected.selected_pair = true;
        let projected = selected.scoped(&closed);
        assert!(projected.selected_pair && projected.is_empty());

        // A pending overflow survives even though its key is closed.
        let mut overflowing = ExplicitIndexOccurrences::default();
        overflowing.add(rep.slot(first), 3);
        overflowing.branch_max(&second_pair);
        assert!(overflowing.has_branch_expr());
        let projected = overflowing.scoped(&closed);
        assert_eq!(projected.overflow.map(|slot| slot.aind()), Some(first));
        assert!(projected.validate().is_err());

        // A root-only overflow, as of `Alternatives(x², y²) * x`, reaches the
        // contracted history from its source in either input order.
        let mut squares = ExplicitIndexOccurrences::default();
        squares.add(rep.slot(first), 2);
        squares.branch_max(&second_pair);
        squares.add(rep.slot(first), 1);
        assert_eq!(squares.overflow.map(|slot| slot.aind()), Some(first));
        for (left, right) in [(&squares, &second_pair), (&second_pair, &squares)] {
            let history =
                ExplicitIndexOccurrences::contracted(left, right, Some((&closed, &closed)));
            assert_eq!(history.overflow.map(|slot| slot.aind()), Some(first));
            assert!(history.validate().is_err());
        }
    }

    #[test]
    fn projections_keep_the_first_representative_orientation() {
        test_support::test_initialize();
        let rep: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let port = AbstractIndex::Normal(99_560);
        let other = AbstractIndex::Normal(99_561);
        let representative_is_base = |history: &ExplicitIndexOccurrences| {
            history
                .indices
                .iter()
                .find(|slot| slot.aind() == port)
                .map(|slot| slot.rep().rep.is_base())
        };
        let base_port = rep.slot(PartialIndex::Explicit(port));
        let closed = PartialStructure::from_logical_slots([]);
        let single = PartialStructure::from_logical_slots([base_port]);
        let both = PartialStructure::from_logical_slots([
            base_port,
            rep.dual().slot(PartialIndex::Explicit(port)),
        ]);
        // A mixed pair first observed with its dual orientation.
        let mut pair = ExplicitIndexOccurrences::default();
        pair.add(rep.dual().slot(port), 1);
        pair.add(rep.slot(port), 1);
        let mut branched = pair.clone();
        let mut alternative = ExplicitIndexOccurrences::default();
        alternative.add(rep.slot(other), 2);
        branched.branch_max(&alternative);
        assert!(branched.has_branch_expr());
        for history in [&pair, &branched] {
            assert_eq!(representative_is_base(history), Some(false));
            // A single declared base port leaves the pair uncovered.
            assert_eq!(
                representative_is_base(&history.scoped(&single)),
                Some(false)
            );
            for (left, left_scope, right, right_scope) in [
                (history, &single, &alternative, &closed),
                (&alternative, &closed, history, &single),
            ] {
                let (contracted, _) = contracted_history(left, left_scope, right, right_scope);
                assert_eq!(representative_is_base(&contracted), Some(false));
            }
            // Both declared orientations cover the pair.
            let covered = history.scoped(&both);
            assert!(!covered.has_branch_expr());
            assert_eq!(covered.oriented_counts(rep.slot(port)), (2, 1, 1));
            assert_eq!(representative_is_base(&covered), Some(false));
        }
    }

    #[test]
    fn matrix_chain_behind_a_repeated_spectator_does_not_retain_projected_copies() {
        test_support::test_initialize();
        let rep: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let spectator = rep.slot(AbstractIndex::Normal(99_570));
        let link = |step: usize| AbstractIndex::Normal(99_700 + step);
        let ports = |slots: [Slot<LibraryRep, AbstractIndex>; 2]| {
            PartialStructure::from_logical_slots(
                slots.map(|slot| slot.rep().slot(PartialIndex::Explicit(slot.aind()))),
            )
        };
        // `x² a₀` exposes `x` once, so its boundary never covers the history.
        let mut history = ExplicitIndexOccurrences::default();
        history.add(spectator, 2);
        history.add(rep.slot(link(0)), 1);
        for step in 0..SUCCESSIVE_PAIRS {
            let incoming = rep.dual().slot(link(step));
            let outgoing = rep.slot(link(step + 1));
            let mut matrix = ExplicitIndexOccurrences::default();
            matrix.add(incoming, 1);
            matrix.add(outgoing, 1);
            (history, _) = contracted_history(
                &history,
                &ports([spectator, rep.slot(link(step))]),
                &matrix,
                &ports([incoming, outgoing]),
            );
            let nodes = history_nodes(&history);
            // One alternative per link, beside the boundary and spectator leaves.
            assert!(nodes <= step + 8, "step {step}: {nodes} history nodes");
        }
        assert_eq!(history.oriented_counts(spectator), (2, 2, 0));
        assert_eq!(
            history.oriented_counts(rep.slot(link(SUCCESSIVE_PAIRS))),
            (1, 1, 0)
        );
        for step in 0..SUCCESSIVE_PAIRS {
            assert_eq!(history.oriented_counts(rep.slot(link(step))), (2, 1, 1));
        }
        assert!(history.overflow.is_none() && !history.selected_pair);
    }

    #[test]
    fn projections_of_equal_complex_histories_share_their_copies() {
        test_support::test_initialize();
        let rep: Representation<LibraryRep> = ColorFundamental {}.new_rep(3).cast();
        let [x, y, z] = [99_550, 99_551, 99_552].map(AbstractIndex::Normal);
        let link = |step: usize| AbstractIndex::Normal(99_600 + step);
        let ports = |slots: &[Slot<LibraryRep, AbstractIndex>]| {
            PartialStructure::from_logical_slots(
                slots
                    .iter()
                    .map(|slot| slot.rep().slot(PartialIndex::Explicit(slot.aind()))),
            )
        };
        let open = |slots: &[Slot<LibraryRep, AbstractIndex>]| {
            let mut history = ExplicitIndexOccurrences::default();
            for &slot in slots {
                history.add(slot, 1);
            }
            history
        };
        let closed = PartialStructure::from_logical_slots([]);
        let [x, y, z, first] = [x, y, z, link(0)].map(|index| rep.slot(index));
        // Fresh closed pairs, or a matrix chain moving the open link.
        for chained in [false, true] {
            // `Alternatives(x y, x x̄)` repeats `x`, so no later boundary covers
            // it, and each projection rebuilds the branches beside `x y z`.
            let (history, _) = contracted_history(
                &closed_pair(rep, x.aind()),
                &closed,
                &open(&[x, y]),
                &ports(&[x, y]),
            );
            let (mut history, _) = contracted_history(
                &history,
                &ports(&[x, y]),
                &open(&[z, first]),
                &ports(&[z, first]),
            );
            let mut port = first;
            for step in 0..SUCCESSIVE_PAIRS {
                let boundary = ports(&[x, y, z, port]);
                let next = rep.slot(link(step + 1));
                (history, _) = if chained {
                    let incoming = rep.dual().slot(port.aind());
                    port = next;
                    let matrix = [incoming, next];
                    contracted_history(&history, &boundary, &open(&matrix), &ports(&matrix))
                } else {
                    contracted_history(&history, &boundary, &closed_pair(rep, next.aind()), &closed)
                };
                // Rebuilding unchanged subgraphs doubled both chains at each
                // step (about 164,000 nodes at step 14). Projections dropping
                // each earlier link still rebuild one copy of every node
                // holding it, so the matrix chain only stays quadratic.
                let nodes = history_nodes(&history);
                let bound = if chained {
                    (step + 6) * (step + 6)
                } else {
                    2 * step + 16
                };
                assert!(nodes <= bound, "step {step}: {nodes} history nodes");
            }
            assert_eq!(history.oriented_counts(x), (2, 1, 1));
            assert_eq!(history.oriented_counts(z), (1, 1, 0));
            assert_eq!(history.oriented_counts(port), (1, 1, 0));
            assert_eq!(summary(&history).len(), SUCCESSIVE_PAIRS + 4);
        }
    }
}
