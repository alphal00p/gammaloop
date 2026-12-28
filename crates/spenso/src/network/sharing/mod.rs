//! Common-subexpression sharing for symbolic components during sequential
//! network execution.
//!
//! Eager contraction copies every intermediate component into each later
//! component that uses it, so repeated multi-step contractions grow
//! exponentially. [`Network::execute_with_sharing`] instead stores each large
//! intermediate subexpression once as a definition and refers to it through a
//! handle. During execution, definitions live in the interner of that
//! execution and their handles are internal `spenso::shared_definition(run,
//! index)` atoms, which no payload can mention. Once execution is complete,
//! the definitions that the result uses repeatedly become scalar-store
//! entries with `spenso::scalar(index)` handles at indices no payload
//! mentions. The result is a DAG: the surviving components together with the
//! [`ScalarAliases`] definitions they reach.

#[cfg(test)]
use std::cell::Cell;
use std::fmt::{Debug, Display};
use std::mem;
use std::ops::AddAssign;
use std::sync::atomic::{AtomicU64, Ordering};

use ahash::{AHashMap, AHashSet, RandomState};
use eyre::{Report, eyre};
use symbolica::atom::{AddView, Atom, AtomCore, AtomView, MulView, Symbol};
use symbolica::coefficient::CoefficientView;
use symbolica::domains::rational::Rational;

use crate::algebra::ScalarMul;
use crate::structure::slot::AbsInd;
use crate::tensors::data::DataTensor;
use crate::tensors::parametric::{ParamOrConcrete, ParamTensor};

use super::graph::{NetworkGraph, ScalarRef, ScaledTensorRef};
use super::store::{NetworkStore, NetworkStoreAccess, SharedComponentCounts, SharingCostProfile};
use super::tags;
use super::{
    AliasOrigin, ContractionStrategy, ExecuteOp, FastTensorSum, Network, Ref, ScalarAliases,
    Sequential, TensorNetworkError,
};

#[cfg(test)]
mod tests;

/// Source of the identifiers that keep the internal handles of different
/// executions apart.
static RUNS: AtomicU64 = AtomicU64::new(0);

/// Smallest run identifier. Runs lie in `[FIRST_RUN, 2 * FIRST_RUN)`, whose
/// integers all have the same bit length, so the encoded size of an internal
/// handle never depends on the randomly chosen run of its execution.
const FIRST_RUN: u64 = 1 << 61;

#[cfg(test)]
thread_local! {
    /// Offset into the run range that tests force on the interners created
    /// on this thread instead of a random one.
    static FORCED_RUN_OFFSET: Cell<Option<u64>> = const { Cell::new(None) };
}

/// The run identifier `offset` steps into the run range, wrapping around.
fn run_at(offset: u64) -> u64 {
    FIRST_RUN | (offset & (FIRST_RUN - 1))
}

/// Tensors whose stored components are symbolic expressions.
///
/// [`Network::execute_with_sharing`] rewrites these components in terms of
/// shared definitions; see its documentation for an example.
pub trait SymbolicComponents {
    /// Visits every explicitly stored symbolic component in place.
    ///
    /// Sparse defaults and concrete payloads are never visited, so rewriting
    /// a visited component never changes an implicit entry. Shared
    /// definitions are numbered in visiting order, so implementations should
    /// visit components in an order that does not depend on hashing; the
    /// sparse tensors of this crate are visited by ascending flat index.
    fn for_each_symbolic_component_mut(&mut self, f: impl FnMut(&mut Atom));

    /// Visits every explicitly stored symbolic component and, when it is
    /// nonzero, the default of a sparse symbolic tensor in place.
    ///
    /// Concrete payloads are never visited.
    fn for_each_symbolic_atom_mut(&mut self, f: impl FnMut(&mut Atom));

    /// Visits every explicitly stored symbolic component without changing
    /// it, in an unspecified order, and reports whether it did.
    ///
    /// Sparse defaults and concrete payloads are never visited, so a tensor
    /// without symbolic components visits nothing and returns `true`.
    ///
    /// Pair scoring of [`MinDagWork`] reads components through this method
    /// only to classify and measure them. The default visits nothing and
    /// returns `false`, reporting the components as unknown. The executor of
    /// [`Network::execute_with_sharing`] then conservatively reports no
    /// shareable components for the tensor
    /// ([`SharedComponentCounts::default`]), so DAG-aware scoring estimates
    /// no definitions for pairs with it and ranks them by their product
    /// count alone. Implement this method to let that scoring see the
    /// definitions such pairs introduce.
    ///
    /// [`MinDagWork`]: super::MinDagWork
    fn try_for_each_symbolic_component(&self, _f: impl FnMut(AtomView<'_>)) -> bool {
        false
    }
}

impl<S> SymbolicComponents for DataTensor<Atom, S> {
    fn for_each_symbolic_component_mut(&mut self, mut f: impl FnMut(&mut Atom)) {
        match self {
            DataTensor::Dense(dense) => dense.data.iter_mut().for_each(f),
            DataTensor::Sparse(sparse) => {
                let mut entries = sparse.elements.iter_mut().collect::<Vec<_>>();
                entries.sort_unstable_by_key(|(index, _)| **index);
                entries.into_iter().for_each(|(_, atom)| f(atom));
            }
        }
    }

    fn try_for_each_symbolic_component(&self, mut f: impl FnMut(AtomView<'_>)) -> bool {
        match self {
            DataTensor::Dense(dense) => dense.data.iter().for_each(|atom| f(atom.as_view())),
            DataTensor::Sparse(sparse) => {
                sparse.elements.values().for_each(|atom| f(atom.as_view()))
            }
        }
        true
    }

    fn for_each_symbolic_atom_mut(&mut self, mut f: impl FnMut(&mut Atom)) {
        match self {
            DataTensor::Dense(dense) => dense.data.iter_mut().for_each(f),
            DataTensor::Sparse(sparse) => {
                sparse.elements.values_mut().for_each(&mut f);
                if sparse.zero != Atom::Zero {
                    f(&mut sparse.zero);
                }
            }
        }
    }
}

impl<S> SymbolicComponents for ParamTensor<S> {
    fn for_each_symbolic_component_mut(&mut self, f: impl FnMut(&mut Atom)) {
        self.tensor.for_each_symbolic_component_mut(f);
    }

    fn for_each_symbolic_atom_mut(&mut self, f: impl FnMut(&mut Atom)) {
        self.tensor.for_each_symbolic_atom_mut(f);
    }

    fn try_for_each_symbolic_component(&self, f: impl FnMut(AtomView<'_>)) -> bool {
        self.tensor.try_for_each_symbolic_component(f)
    }
}

impl<C, S> SymbolicComponents for ParamOrConcrete<C, S> {
    fn for_each_symbolic_component_mut(&mut self, f: impl FnMut(&mut Atom)) {
        match self {
            ParamOrConcrete::Param(tensor) => tensor.for_each_symbolic_component_mut(f),
            ParamOrConcrete::Concrete(_) => {}
        }
    }

    fn for_each_symbolic_atom_mut(&mut self, f: impl FnMut(&mut Atom)) {
        match self {
            ParamOrConcrete::Param(tensor) => tensor.for_each_symbolic_atom_mut(f),
            ParamOrConcrete::Concrete(_) => {}
        }
    }

    fn try_for_each_symbolic_component(&self, f: impl FnMut(AtomView<'_>)) -> bool {
        match self {
            ParamOrConcrete::Param(tensor) => tensor.try_for_each_symbolic_component(f),
            ParamOrConcrete::Concrete(_) => true,
        }
    }
}

/// Which intermediate subexpressions [`Network::execute_with_sharing`] may
/// replace by shared definitions.
///
/// A subexpression is shared when its encoded size is at least `min_bytes`
/// and it mentions none of the `protected` symbols, either as a variable or
/// as a function head, directly or through the definition of a handle it
/// contains. A subexpression that mentions a protected symbol stays visible in
/// its parent, although its own protected-free subexpressions may still be
/// shared. Numbers, variables and handles are never shared, and function calls
/// are shared only as a whole. See [`Network::execute_with_sharing`] for an
/// example.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ComponentSharingPolicy {
    /// Minimum encoded size, in bytes, of a shared subexpression.
    pub min_bytes: usize,
    /// Symbols whose enclosing subexpressions must stay visible.
    pub protected: AHashSet<Symbol>,
}

impl ComponentSharingPolicy {
    /// Size threshold of [`Self::default`].
    pub const DEFAULT_MIN_BYTES: usize = 256;

    /// Shares unprotected subexpressions of at least `min_bytes` bytes.
    pub fn new(min_bytes: usize) -> Self {
        Self {
            min_bytes,
            protected: AHashSet::new(),
        }
    }

    /// Keeps subexpressions that mention any of `symbols` visible.
    pub fn with_protected(mut self, symbols: impl IntoIterator<Item = Symbol>) -> Self {
        self.protected.extend(symbols);
        self
    }
}

impl Default for ComponentSharingPolicy {
    fn default() -> Self {
        Self::new(Self::DEFAULT_MIN_BYTES)
    }
}

/// Bookkeeping of one [`Network::execute_with_sharing`] call, which returns
/// it; see that method for an example.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub struct ComponentSharingStats {
    /// Distinct definitions introduced during execution.
    pub definitions: usize,
    /// Subexpressions that reused an existing definition, including one kept
    /// by an earlier execution.
    pub reused: usize,
    /// Introduced definitions used once and inlined at that use.
    pub inlined: usize,
    /// Introduced definitions unreachable from the result and discarded.
    pub pruned: usize,
    /// Introduced definitions used at least twice and registered as scalar
    /// aliases.
    pub retained: usize,
}

/// How a shared definition stands for the occurrences of its handle.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(super) enum DefinitionKind {
    /// The handle stands for its body as written.
    Verbatim,
    /// The body is a top-level sum whose rational content was split off at
    /// the occurrence. Resolving a product of a rational coefficient and the
    /// handle distributes the coefficient over the terms of the body again.
    SplitSum,
}

/// A definition that a handle stands for during one execution.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum DefinitionRef {
    /// A definition kept by an earlier execution at this scalar-store index.
    Earlier(usize),
    /// The definition with this index introduced by the current execution.
    Current(usize),
}

/// The owner of a registered `spenso::scalar(index)` handle.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StoreAlias {
    /// A caller alias, which callbacks receive unresolved.
    Caller,
    /// A shared definition kept by an earlier execution, preserved unchanged.
    Earlier(DefinitionKind),
}

/// A definition introduced by the current execution.
struct Definition {
    body: Atom,
    kind: DefinitionKind,
}

/// A rewritten subexpression and whether it mentions a protected symbol.
struct SharedAtom {
    atom: Atom,
    protected: bool,
}

/// A sum split into a rational content and a body whose terms are the terms
/// of the sum divided by that content.
struct SumContent {
    factor: Rational,
    body: Atom,
}

/// Deduplicating table of the shared definitions of one execution.
///
/// Introduced definitions stay here, addressed by internal handles, until
/// [`SharingStore::finish`] moves the retained ones into the scalar store.
/// Definitions kept by earlier executions stay in the scalar store and keep
/// their `spenso::scalar(index)` handles.
struct ComponentInterner<'a> {
    policy: &'a ComponentSharingPolicy,
    /// Identifies the internal handles of this execution.
    run: u64,
    /// Encoded size of the first handle of any execution, at which pair
    /// scoring counts every internal handle.
    handle_bytes: usize,
    hasher: RandomState,
    /// Hashes of kinds and bodies mapped to the definitions with that hash.
    buckets: AHashMap<u64, Vec<DefinitionRef>>,
    /// The registered alias at each scalar-store index.
    store_aliases: Vec<Option<StoreAlias>>,
    /// Whether the definition of a caller alias or earlier definition
    /// mentions a protected symbol.
    protected_aliases: AHashMap<usize, bool>,
    /// Definitions introduced by this execution, indexed by their handles.
    definitions: Vec<Definition>,
    /// Whether introducing new shared definitions is enabled. Disabled once
    /// the network holds a finite-field coefficient, because collecting equal
    /// handles into rational multiples (such as `4 * h`) would produce
    /// `Indeterminate` when multiplied by that finite-field coefficient.
    interning_enabled: bool,
    /// Whether top-level sums split off their rational content. Splitting
    /// stops once the network holds a coefficient outside the rationals.
    split_sums: bool,
    stats: ComponentSharingStats,
}

impl<'a> ComponentInterner<'a> {
    /// Registers the caller aliases and earlier shared definitions in
    /// `aliases`, whose bodies are in `scalars`.
    ///
    /// `aliases` must describe `scalars`, as [`validate_aliases`] checks.
    fn new(
        policy: &'a ComponentSharingPolicy,
        aliases: &ScalarAliases,
        scalars: &[Atom],
        used_runs: &AHashSet<u64>,
    ) -> Self {
        let hasher = RandomState::new();
        let counter = RUNS.fetch_add(1, Ordering::Relaxed);
        let offset = hasher.hash_one(counter);
        #[cfg(test)]
        let offset = FORCED_RUN_OFFSET.with(Cell::get).unwrap_or(offset);
        let mut run = run_at(offset);
        while used_runs.contains(&run) {
            run = run_at(run + 1);
        }
        let mut interner = Self {
            policy,
            run,
            handle_bytes: tags::shared_definition(FIRST_RUN, 0)
                .as_view()
                .get_byte_size(),
            hasher,
            buckets: AHashMap::new(),
            store_aliases: Vec::new(),
            protected_aliases: AHashMap::new(),
            definitions: Vec::new(),
            interning_enabled: true,
            split_sums: true,
            stats: ComponentSharingStats::default(),
        };
        for (index, origin) in aliases.origins() {
            let alias = match origin {
                AliasOrigin::Caller => StoreAlias::Caller,
                AliasOrigin::Shared(kind) => {
                    let body = scalars
                        .get(index)
                        .expect("validated scalar aliases reference existing scalars");
                    let hash = interner.hasher.hash_one((kind, body));
                    interner
                        .buckets
                        .entry(hash)
                        .or_default()
                        .push(DefinitionRef::Earlier(index));
                    StoreAlias::Earlier(kind)
                }
            };
            if interner.store_aliases.len() <= index {
                interner.store_aliases.resize(index + 1, None);
            }
            interner.store_aliases[index] = Some(alias);
        }
        interner
    }

    fn store_alias(&self, index: usize) -> Option<StoreAlias> {
        self.store_aliases.get(index).copied().flatten()
    }

    /// The handle that stands for `definition`.
    fn handle(&self, definition: DefinitionRef) -> Atom {
        match definition {
            DefinitionRef::Earlier(index) => tags::scalar_store_alias(index),
            DefinitionRef::Current(index) => tags::shared_definition(self.run, index),
        }
    }

    /// The definition `view` stands for, if it is the handle of one.
    fn definition(&self, view: AtomView<'_>) -> Option<(DefinitionRef, DefinitionKind)> {
        if let Some(index) = tags::scalar_store_alias_index(view) {
            return match self.store_alias(index) {
                Some(StoreAlias::Earlier(kind)) => Some((DefinitionRef::Earlier(index), kind)),
                Some(StoreAlias::Caller) | None => None,
            };
        }
        let (run, index) = tags::shared_definition_index(view)?;
        let definition = self.definitions.get(index).filter(|_| run == self.run)?;
        Some((DefinitionRef::Current(index), definition.kind))
    }

    fn body<'b>(&'b self, scalars: &'b [Atom], definition: DefinitionRef) -> &'b Atom {
        match definition {
            DefinitionRef::Earlier(index) => &scalars[index],
            DefinitionRef::Current(index) => &self.definitions[index].body,
        }
    }

    fn is_candidate(&self, view: AtomView<'_>) -> bool {
        view.get_byte_size() >= self.policy.min_bytes
            && !matches!(view, AtomView::Num(_) | AtomView::Var(_))
            && tags::scalar_store_alias_index(view).is_none()
            && tags::shared_definition_index(view).is_none()
    }

    /// Whether `view` mentions a protected symbol, directly or through the
    /// definition of a caller alias or earlier shared definition.
    fn mentions_protected(&mut self, scalars: &[Atom], view: AtomView<'_>) -> bool {
        ProtectionScan {
            protected: &self.policy.protected,
            store_aliases: &self.store_aliases,
            scalars,
            memo: &mut self.protected_aliases,
        }
        .mentions(view)
    }

    /// Like [`Self::mentions_protected`], but memoizes the verdicts on alias
    /// definitions in `memo` instead of this interner, so read-only queries
    /// leave the interner unchanged.
    fn mentions_protected_with(
        &self,
        scalars: &[Atom],
        view: AtomView<'_>,
        memo: &mut AHashMap<usize, bool>,
    ) -> bool {
        ProtectionScan {
            protected: &self.policy.protected,
            store_aliases: &self.store_aliases,
            scalars,
            memo,
        }
        .mentions(view)
    }

    /// Classifies `view` as a single symbolic component for pair scoring,
    /// memoizing the verdicts on alias definitions in `memo` so the interner
    /// stays unchanged.
    fn classify_component(
        &self,
        scalars: &[Atom],
        view: AtomView<'_>,
        memo: &mut AHashMap<usize, bool>,
    ) -> SharedComponentCounts {
        let bytes = self.scoring_bytes(view);
        SharedComponentCounts {
            symbolic: 1,
            protected: usize::from(self.mentions_protected_with(scalars, view, memo)),
            numeric: usize::from(matches!(view, AtomView::Num(_))),
            zero: usize::from(view.is_zero()),
            bytes,
            max_bytes: bytes,
        }
    }

    /// Normalized byte size of `view` with every internal handle of this
    /// execution counted at [`Self::handle_bytes`] and enclosing composite
    /// headers counted at fixed deterministic overheads.
    ///
    /// Expressions free of current-run handles keep their exact
    /// [`AtomView::get_byte_size`]. Expressions containing current-run handles
    /// walk the AST iteratively in O(nodes) time so neither the randomized run
    /// identifier, nor definition index width, nor Symbolica's variable-width
    /// enclosing payload-length headers can change the score.
    fn scoring_bytes(&self, view: AtomView<'_>) -> usize {
        if current_index(self.run, view).is_some() {
            return self.handle_bytes;
        }
        if !mentions_current(self.run, view) {
            return view.get_byte_size();
        }
        let mut total = 0usize;
        let mut stack = vec![view];
        while let Some(node) = stack.pop() {
            if current_index(self.run, node).is_some() {
                total = total.saturating_add(self.handle_bytes);
                continue;
            }
            match node {
                AtomView::Num(_) | AtomView::Var(_) => {
                    total = total.saturating_add(node.get_byte_size());
                }
                AtomView::Pow(pow) => {
                    total = total.saturating_add(1);
                    let (base, exp) = pow.get_base_exp();
                    stack.push(base);
                    stack.push(exp);
                }
                AtomView::Mul(mul) => {
                    total = total.saturating_add(4);
                    stack.extend(mul.iter());
                }
                AtomView::Add(add) => {
                    total = total.saturating_add(4);
                    stack.extend(add.iter());
                }
                AtomView::Fun(fun) => {
                    total = total.saturating_add(4);
                    stack.extend(fun.iter());
                }
            }
        }
        total
    }

    /// Shares the explicit components of `tensor`. Sparse defaults stay
    /// unchanged.
    fn share_tensor<T: SymbolicComponents>(&mut self, scalars: &[Atom], tensor: &mut T) {
        if !self.interning_enabled {
            return;
        }
        tensor.for_each_symbolic_component_mut(|component| {
            if self.is_candidate(component.as_view()) {
                *component = self.share(scalars, mem::take(component));
            }
        });
    }

    /// Rewrites every large unprotected subexpression of a component or
    /// scalar in terms of shared definitions.
    ///
    /// A top-level sum is the only subexpression whose rational content is
    /// split off before its body is defined, so sums that differ by a sign or
    /// a rational factor share one definition while sums nested in products,
    /// powers and function calls keep their exact structure.
    fn share(&mut self, scalars: &[Atom], atom: Atom) -> Atom {
        if !self.interning_enabled || !self.is_candidate(atom.as_view()) {
            return atom;
        }
        let AtomView::Add(add) = atom.as_view() else {
            return self.share_view(scalars, atom.as_view()).atom;
        };
        let sum = self.share_terms(scalars, add);
        if sum.protected || !self.is_candidate(sum.atom.as_view()) {
            return sum.atom;
        }
        let content = match sum.atom.as_view() {
            AtomView::Add(add) if self.split_sums => sum_content(add),
            _ => None,
        };
        match content {
            Some(content) if self.is_candidate(content.body.as_view()) => {
                let handle = self.define(scalars, content.body, DefinitionKind::SplitSum);
                if content.factor.is_one() {
                    handle
                } else {
                    Atom::num(content.factor) * handle
                }
            }
            _ => self.define(scalars, sum.atom, DefinitionKind::Verbatim),
        }
    }

    /// Rewrites every large unprotected subexpression of `view` in terms of
    /// verbatim shared definitions.
    fn share_view(&mut self, scalars: &[Atom], view: AtomView<'_>) -> SharedAtom {
        if !self.is_candidate(view) {
            return SharedAtom {
                atom: view.to_owned(),
                protected: self.mentions_protected(scalars, view),
            };
        }
        match view {
            AtomView::Mul(mul) => self.share_product(scalars, mul),
            AtomView::Add(add) => {
                let mut sum = self.share_terms(scalars, add);
                if !sum.protected && self.is_candidate(sum.atom.as_view()) {
                    sum.atom = self.define(scalars, sum.atom, DefinitionKind::Verbatim);
                }
                sum
            }
            AtomView::Pow(pow) => {
                let (base, exponent) = pow.get_base_exp();
                let base = self.share_view(scalars, base);
                let exponent = self.share_view(scalars, exponent);
                let protected = base.protected || exponent.protected;
                let mut power = base.atom.pow(&exponent.atom);
                if !protected && self.is_candidate(power.as_view()) {
                    power = self.define(scalars, power, DefinitionKind::Verbatim);
                }
                SharedAtom {
                    atom: power,
                    protected,
                }
            }
            // A function call is an opaque boundary: rebuilding it with
            // handles as arguments would run its symbol's normalization on
            // values it was never meant to see. It is shared only whole.
            AtomView::Fun(_) => {
                let protected = self.mentions_protected(scalars, view);
                let atom = if protected {
                    view.to_owned()
                } else {
                    self.define(scalars, view.to_owned(), DefinitionKind::Verbatim)
                };
                SharedAtom { atom, protected }
            }
            AtomView::Num(_) | AtomView::Var(_) => SharedAtom {
                atom: view.to_owned(),
                protected: self.mentions_protected(scalars, view),
            },
        }
    }

    /// Shares the factors of a product and then the product without its
    /// numerical coefficient.
    fn share_product(&mut self, scalars: &[Atom], mul: MulView<'_>) -> SharedAtom {
        let mut coefficient = None;
        let mut protected = false;
        let mut factors = Vec::with_capacity(mul.get_nargs());
        for factor in mul.iter() {
            if let AtomView::Num(_) = factor {
                coefficient = Some(factor.to_owned());
                continue;
            }
            let shared = self.share_view(scalars, factor);
            protected |= shared.protected;
            factors.push(shared.atom);
        }
        let mut rest = Atom::product(&factors);
        if !protected && self.is_candidate(rest.as_view()) {
            rest = self.define(scalars, rest, DefinitionKind::Verbatim);
        }
        let atom = match coefficient {
            Some(coefficient) => coefficient * rest,
            None => rest,
        };
        SharedAtom { atom, protected }
    }

    /// Shares the terms of a sum without defining the sum itself.
    fn share_terms(&mut self, scalars: &[Atom], add: AddView<'_>) -> SharedAtom {
        let mut protected = false;
        let mut changed = false;
        let mut terms = Vec::with_capacity(add.get_nargs());
        for term in add.iter() {
            let shared = self.share_view(scalars, term);
            protected |= shared.protected;
            changed |= shared.atom.as_view() != term;
            terms.push(shared.atom);
        }
        let atom = if changed {
            Atom::sum(&terms)
        } else {
            add.as_view().to_owned()
        };
        SharedAtom { atom, protected }
    }

    /// Returns the handle of `body`, introducing a definition unless an
    /// identical body of the same kind is already defined.
    fn define(&mut self, scalars: &[Atom], body: Atom, kind: DefinitionKind) -> Atom {
        let hash = self.hasher.hash_one((kind, &body));
        let store_aliases = &self.store_aliases;
        let definitions = &self.definitions;
        let bucket = self.buckets.entry(hash).or_default();
        let existing = bucket.iter().copied().find(|&definition| match definition {
            DefinitionRef::Earlier(index) => {
                store_aliases[index] == Some(StoreAlias::Earlier(kind)) && scalars[index] == body
            }
            DefinitionRef::Current(index) => {
                definitions[index].kind == kind && definitions[index].body == body
            }
        });
        if let Some(definition) = existing {
            self.stats.reused += 1;
            return self.handle(definition);
        }
        let index = self.definitions.len();
        bucket.push(DefinitionRef::Current(index));
        self.definitions.push(Definition { body, kind });
        self.stats.definitions += 1;
        tags::shared_definition(self.run, index)
    }

    fn mentions_definition(&self, view: AtomView<'_>) -> bool {
        let mut found = false;
        view.visitor(&mut |node| {
            found |= self.definition(node).is_some();
            !found
        });
        found
    }
}

/// Looks for protected symbols in an atom and in the definitions of the
/// caller aliases and earlier shared definitions it mentions, memoizing the
/// verdict on each alias definition in `memo`.
///
/// Alias definitions are followed with an explicit stack, so arbitrarily
/// long alias chains never exhaust the call stack.
struct ProtectionScan<'s> {
    protected: &'s AHashSet<Symbol>,
    store_aliases: &'s [Option<StoreAlias>],
    scalars: &'s [Atom],
    memo: &'s mut AHashMap<usize, bool>,
}

/// The symbols an atom mentions, as far as protection is concerned.
enum Mentions {
    /// The atom mentions a protected symbol directly.
    Protected,
    /// The atom mentions no protected symbol directly, only possibly through
    /// the definitions of the registered store aliases at these indices.
    Aliases(Vec<usize>),
}

/// An alias definition on the path of a [`ProtectionScan`] whose verdict
/// waits on the aliases it mentions.
struct PendingAlias {
    index: usize,
    aliases: Vec<usize>,
    next: usize,
}

impl ProtectionScan<'_> {
    /// Whether `view` mentions a protected symbol, directly or through the
    /// definition of a caller alias or earlier shared definition.
    fn mentions(&mut self, view: AtomView<'_>) -> bool {
        if self.protected.is_empty() {
            return false;
        }
        match self.direct(view) {
            Mentions::Protected => true,
            Mentions::Aliases(aliases) => aliases.into_iter().any(|index| self.alias(index)),
        }
    }

    /// What `view` itself mentions, without following alias definitions.
    fn direct(&self, view: AtomView<'_>) -> Mentions {
        let mut protected = false;
        let mut aliases = Vec::new();
        view.visitor(&mut |node| {
            if protected {
                return false;
            }
            match node {
                AtomView::Var(var) => protected = self.protected.contains(&var.get_symbol()),
                AtomView::Fun(fun) => {
                    protected = self.protected.contains(&fun.get_symbol());
                    aliases.extend(
                        tags::scalar_store_alias_index(node)
                            .filter(|&index| self.registered(index)),
                    );
                }
                _ => {}
            }
            !protected
        });
        if protected {
            Mentions::Protected
        } else {
            Mentions::Aliases(aliases)
        }
    }

    /// Whether a caller alias or earlier shared definition is registered at
    /// `index`. Introduced definitions are protected-free by construction.
    fn registered(&self, index: usize) -> bool {
        self.store_aliases.get(index).copied().flatten().is_some()
    }

    /// Whether the definition of the registered store alias at `index`
    /// mentions a protected symbol, directly or through further aliases.
    ///
    /// The scan walks the alias definitions depth first. Once it finds a
    /// protected symbol, every alias on the current path mentions it.
    fn alias(&mut self, index: usize) -> bool {
        let mut path = Vec::new();
        match self.enter(index) {
            Some(pending) => path.push(pending),
            None => return self.memo[&index],
        }
        while let Some(pending) = path.last_mut() {
            let Some(&next) = pending.aliases.get(pending.next) else {
                self.memo.insert(pending.index, false);
                path.pop();
                continue;
            };
            pending.next += 1;
            let protected = match self.memo.get(&next) {
                Some(&protected) => protected,
                None => match self.enter(next) {
                    Some(pending) => {
                        path.push(pending);
                        continue;
                    }
                    None => self.memo[&next],
                },
            };
            if protected {
                for pending in path {
                    self.memo.insert(pending.index, true);
                }
                return true;
            }
        }
        false
    }

    /// Starts the scan of the definition of the store alias at `index`, or
    /// returns `None` once its verdict is in `memo`.
    fn enter(&mut self, index: usize) -> Option<PendingAlias> {
        if self.memo.contains_key(&index) {
            return None;
        }
        // Validated aliases are acyclic; this entry only guarantees
        // termination.
        self.memo.insert(index, false);
        match self.direct(self.scalars[index].as_view()) {
            Mentions::Protected => {
                self.memo.insert(index, true);
                None
            }
            Mentions::Aliases(aliases) => Some(PendingAlias {
                index,
                aliases,
                next: 0,
            }),
        }
    }
}

/// Splits a sum into its rational content and the remaining body.
///
/// The content is the greatest common divisor of the rational coefficients of
/// all terms, signed like the leading term; a content of one leaves the body
/// equal to the sum. Returns `None` when a term has a coefficient that is not
/// a real rational, such as a floating-point or finite-field number, whose
/// division would not be exact.
fn sum_content(add: AddView<'_>) -> Option<SumContent> {
    let mut content: Option<Rational> = None;
    let mut negative = None;
    for term in add.iter() {
        let coefficient = term_coefficient(term)?;
        negative.get_or_insert(coefficient.is_negative());
        content = Some(match content {
            Some(content) => content.gcd(&coefficient),
            None => coefficient.abs(),
        });
    }
    let content = content?.abs();
    let factor = if negative? { content.neg() } else { content };
    if factor.is_one() {
        return Some(SumContent {
            factor,
            body: add.as_view().to_owned(),
        });
    }
    if factor.is_zero() {
        return None;
    }
    let inverse = Atom::num(factor.inv());
    let terms = add
        .iter()
        .map(|term| term.to_owned() * &inverse)
        .collect::<Vec<_>>();
    Some(SumContent {
        factor,
        body: Atom::sum(&terms),
    })
}

/// Returns the real rational coefficient of a term, which is one for a term
/// without a numerical factor.
fn term_coefficient(term: AtomView<'_>) -> Option<Rational> {
    let coefficient = match term {
        AtomView::Num(_) => term,
        AtomView::Mul(mul) => match mul.get_coefficient() {
            Some(coefficient) => coefficient,
            None => return Some(Rational::one()),
        },
        _ => return Some(Rational::one()),
    };
    Rational::try_from(coefficient).ok()
}

/// Whether `view` contains a finite-field coefficient. Multiplying a
/// finite-field element by an ordinary rational factor — including a
/// multiplicity like `4 * h` collected when identical handles are summed —
/// yields `Indeterminate` in Symbolica.
fn has_finite_field_number(view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |node| {
        if let AtomView::Num(number) = node {
            found |= matches!(number.get_coeff_view(), CoefficientView::FiniteField(..));
        }
        !found
    });
    found
}

/// Whether `view` contains a number outside the exact (complex) rationals,
/// such as a finite-field element, a floating-point number or a rational
/// polynomial. A rational factor that sharing splits off a sum does not
/// multiply such a number as it multiplies the sum in unshared execution:
/// finite-field elements yield an indeterminate result and floating-point
/// numbers round differently.
fn has_non_rational_number(view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |node| {
        if let AtomView::Num(number) = node {
            found |= !matches!(
                number.get_coeff_view(),
                CoefficientView::Natural(..) | CoefficientView::Large(..)
            );
        }
        !found
    });
    found
}

/// Definitions that [`substitute`] replaces by their bodies.
trait Expansions {
    /// The definition behind `view` and its kind, if `view` is the handle of
    /// a replaced definition.
    fn replaced(&self, view: AtomView<'_>) -> Option<(DefinitionRef, DefinitionKind)>;

    /// Whether a rational coefficient multiplying a replaced handle of `kind`
    /// should be distributed across the terms of its expanded sum body.
    fn distributes_rational(&self, kind: DefinitionKind) -> bool {
        kind == DefinitionKind::SplitSum
    }

    /// Whether a rational coefficient multiplying an integer power of a sum
    /// handle (such as `4 * h^2`) should also absorb that coefficient into the
    /// expanded sum base. Enabled during finite-field bailout so no exposed
    /// rational factor remains to collide with a finite-field multiplier.
    fn distributes_powers(&self) -> bool {
        false
    }

    /// The body of a replaced definition with every replaced handle
    /// substituted.
    fn expansion(&mut self, definition: DefinitionRef) -> Atom;
}

/// Multiplies every term of `add` by `coefficient` and re-sums them.
fn scale_sum(add: AddView<'_>, coefficient: &Atom) -> Atom {
    let terms = add
        .iter()
        .map(|term| term.to_owned() * coefficient)
        .collect::<Vec<_>>();
    Atom::sum(&terms)
}

/// Returns the non-negative exact rational square root of `value`, if one
/// exists within 64-bit numerator and denominator bounds.
fn exact_rational_sqrt(value: &Rational) -> Option<Rational> {
    if value.is_negative() {
        return None;
    }
    let num = u128::try_from(value.numerator_ref().to_i64()?).ok()?;
    let den = u128::try_from(value.denominator_ref().to_i64()?).ok()?;
    let r_num = num.isqrt();
    let r_den = den.isqrt();
    if r_num * r_num == num && r_den * r_den == den {
        Some(Rational::from((
            i64::try_from(r_num).ok()?,
            i64::try_from(r_den).ok()?,
        )))
    } else {
        None
    }
}

/// Extracts a non-zero integer literal exponent from `exp`, if it is one.
fn nonzero_integer_exponent(exp: AtomView<'_>) -> Option<i64> {
    let AtomView::Num(exp_num) = exp else {
        return None;
    };
    let CoefficientView::Natural(exponent, 1, 0, 1) = exp_num.get_coeff_view() else {
        return None;
    };
    (exponent != 0).then_some(exponent)
}

/// Returns `coefficient * body^exponent` with `coefficient` absorbed into the
/// additive base `body`, leaving no top-level rational coefficient.
fn distribute_into_power(body: Atom, exponent: i64, coeff_rat: &Rational, coeff: &Atom) -> Atom {
    let AtomView::Add(add) = body.as_view() else {
        return coeff * &body.pow(Atom::num(exponent));
    };
    if exponent == 1 {
        scale_sum(add, coeff)
    } else if exponent == 2
        && let Some(root) = exact_rational_sqrt(coeff_rat)
    {
        scale_sum(add, &Atom::num(root)).pow(Atom::num(2))
    } else if exponent > 1 {
        scale_sum(add, coeff) * body.pow(Atom::num(exponent - 1))
    } else if exponent == -1 {
        scale_sum(add, &Atom::num(coeff_rat.inv())).pow(Atom::num(-1))
    } else if exponent == -2
        && let Some(root) = exact_rational_sqrt(&coeff_rat.inv())
    {
        scale_sum(add, &Atom::num(root)).pow(Atom::num(-2))
    } else {
        scale_sum(add, &Atom::num(coeff_rat.inv())).pow(Atom::num(-1))
            * body.pow(Atom::num(exponent + 1))
    }
}

/// Substitutes the definitions of `expansions` into `view`.
///
/// A product of a rational coefficient and exactly one replaced handle whose
/// kind distributes rationals distributes the coefficient over the terms of
/// its body, so a sum whose content was split off (or collected into a
/// rational multiple before a finite-field bailout) is reassembled as a sum.
fn substitute(expansions: &mut impl Expansions, view: AtomView<'_>) -> Atom {
    view.replace_map(|node, _, out| {
        if let Some((definition, _)) = expansions.replaced(node) {
            **out = expansions.expansion(definition);
        } else if let AtomView::Mul(mul) = node
            && let Some(product) = distribute(expansions, mul)
        {
            **out = product;
        }
    })
}

/// Flattens nested products from expanded handles into `factors`, folding any
/// exact rational numeric coefficients into `total_rat`. Returns `false` if a
/// non-rational numeric factor is encountered.
fn flatten_mul_factors(atom: Atom, total_rat: &mut Rational, factors: &mut Vec<Atom>) -> bool {
    match atom.as_view() {
        AtomView::Mul(mul) => {
            for factor in mul.iter() {
                if matches!(factor, AtomView::Num(_)) {
                    let Ok(rat) = Rational::try_from(factor) else {
                        return false;
                    };
                    *total_rat = &*total_rat * &rat;
                } else if !flatten_mul_factors(factor.to_owned(), total_rat, factors) {
                    return false;
                }
            }
            true
        }
        _ => {
            factors.push(atom);
            true
        }
    }
}

/// Expands every factor of `mul` during finite-field bailout and absorbs the
/// combined rational coefficient into the first additive (or integer-power of
/// additive) factor, handling distinct split sums (`6 * h1 * h2`), wrapped
/// product handles (`6 * h_prod`), and powered sums (`4 * h^2`, `6 * h^2`).
fn distribute_bailout_product(expansions: &mut impl Expansions, mul: MulView<'_>) -> Option<Atom> {
    let touches_replaced = mul.iter().any(|factor| {
        expansions.replaced(factor).is_some()
            || matches!(factor, AtomView::Pow(pow) if expansions.replaced(pow.get_base_exp().0).is_some())
    });
    if !touches_replaced {
        return None;
    }
    let mut total_rat = Rational::one();
    let mut factors = Vec::with_capacity(mul.get_nargs());
    for factor in mul.iter() {
        if matches!(factor, AtomView::Num(_)) {
            let rat = Rational::try_from(factor).ok()?;
            total_rat = &total_rat * &rat;
        } else {
            let expanded = substitute(expansions, factor);
            if !flatten_mul_factors(expanded, &mut total_rat, &mut factors) {
                return None;
            }
        }
    }
    if total_rat.is_one() {
        return Some(Atom::product(&factors));
    }
    let coeff = Atom::num(total_rat.clone());
    for factor in &mut factors {
        match factor.as_view() {
            AtomView::Add(add) => {
                *factor = scale_sum(add, &coeff);
                return Some(Atom::product(&factors));
            }
            AtomView::Pow(pow) => {
                let (base, exp) = pow.get_base_exp();
                if matches!(base, AtomView::Add(_))
                    && let Some(exponent) = nonzero_integer_exponent(exp)
                {
                    *factor = distribute_into_power(base.to_owned(), exponent, &total_rat, &coeff);
                    return Some(Atom::product(&factors));
                }
            }
            _ => {}
        }
    }
    None
}

fn distribute(expansions: &mut impl Expansions, mul: MulView<'_>) -> Option<Atom> {
    if expansions.distributes_powers() {
        return distribute_bailout_product(expansions, mul);
    }
    let coefficient = mul.get_coefficient()?;
    Rational::try_from(coefficient).ok()?;
    let coefficient = coefficient.to_owned();
    let mut split = None;
    for (position, factor) in mul.iter().enumerate() {
        if let Some((definition, kind)) = expansions.replaced(factor)
            && expansions.distributes_rational(kind)
        {
            if split.is_some() {
                return None;
            }
            split = Some((position, definition));
        }
    }
    let (split_position, split_definition) = split?;
    let mut factors = Vec::with_capacity(mul.get_nargs());
    for (position, factor) in mul.iter().enumerate() {
        if position == split_position {
            let body = expansions.expansion(split_definition);
            factors.push(match body.as_view() {
                AtomView::Add(add) => scale_sum(add, &coefficient),
                _ => body * &coefficient,
            });
        } else if !matches!(factor, AtomView::Num(_)) {
            factors.push(substitute(expansions, factor));
        }
    }
    Some(Atom::product(&factors))
}

/// Resolves every shared definition, current or earlier, for a callback or
/// finite-field bailout.
struct Resolver<'s, 'a> {
    interner: &'s ComponentInterner<'a>,
    scalars: &'s [Atom],
    resolved: AHashMap<DefinitionRef, Atom>,
    distribute_all: bool,
}

impl<'s, 'a> Resolver<'s, 'a> {
    fn new(interner: &'s ComponentInterner<'a>, scalars: &'s [Atom]) -> Self {
        Self {
            interner,
            scalars,
            resolved: AHashMap::new(),
            distribute_all: false,
        }
    }

    fn distributing_all_sums(interner: &'s ComponentInterner<'a>, scalars: &'s [Atom]) -> Self {
        Self {
            interner,
            scalars,
            resolved: AHashMap::new(),
            distribute_all: true,
        }
    }
}

impl Expansions for Resolver<'_, '_> {
    fn replaced(&self, view: AtomView<'_>) -> Option<(DefinitionRef, DefinitionKind)> {
        self.interner.definition(view)
    }

    fn distributes_rational(&self, kind: DefinitionKind) -> bool {
        self.distribute_all || kind == DefinitionKind::SplitSum
    }

    fn distributes_powers(&self) -> bool {
        self.distribute_all
    }

    fn expansion(&mut self, definition: DefinitionRef) -> Atom {
        if let Some(resolved) = self.resolved.get(&definition) {
            return resolved.clone();
        }
        let (interner, scalars) = (self.interner, self.scalars);
        let resolved = substitute(self, interner.body(scalars, definition).as_view());
        self.resolved.insert(definition, resolved.clone());
        resolved
    }
}

/// Moves every rational factor beside a handle into a new definition, so no
/// later product with a number outside the rationals multiplies a rational
/// factor that sharing split off a sum.
struct Unsplitter<'s, 'a> {
    interner: &'s mut ComponentInterner<'a>,
    scalars: &'s [Atom],
    /// Handles or atoms that stand for a definition times a scale.
    rewritten: AHashMap<(DefinitionRef, Rational), Atom>,
}

impl<'s, 'a> Unsplitter<'s, 'a> {
    fn new(interner: &'s mut ComponentInterner<'a>, scalars: &'s [Atom]) -> Self {
        Self {
            interner,
            scalars,
            rewritten: AHashMap::new(),
        }
    }

    fn rewrite(&mut self, atom: &mut Atom) {
        if self.interner.mentions_definition(atom.as_view()) {
            *atom = self.atom(atom.as_view());
        }
    }

    /// `view` with every rational factor beside a handle moved into the
    /// definition it multiplies.
    fn atom(&mut self, view: AtomView<'_>) -> Atom {
        view.replace_map(|node, _, out| {
            if let Some((definition, _)) = self.interner.definition(node) {
                **out = self.definition(definition, &Rational::one());
            } else if let AtomView::Mul(mul) = node
                && mul
                    .iter()
                    .any(|factor| self.interner.definition(factor).is_some())
            {
                **out = self.product(mul, &Rational::one());
            }
        })
    }

    /// `scale` times `view`, with the factor moved into a handle or a sum.
    fn scaled(&mut self, view: AtomView<'_>, scale: &Rational) -> Atom {
        if let Some((definition, _)) = self.interner.definition(view) {
            return self.definition(definition, scale);
        }
        match view {
            AtomView::Mul(mul) => self.product(mul, scale),
            _ if scale.is_one() => self.atom(view),
            AtomView::Add(add) => {
                let terms = add
                    .iter()
                    .map(|term| self.scaled(term, scale))
                    .collect::<Vec<_>>();
                Atom::sum(&terms)
            }
            _ => Atom::num(scale.clone()) * self.atom(view),
        }
    }

    /// `scale` times a product, with the scale and the rational coefficient
    /// of the product moved into its first handle, or else its first sum.
    fn product(&mut self, mul: MulView<'_>, scale: &Rational) -> Atom {
        let coefficient = mul
            .get_coefficient()
            .and_then(|coefficient| Rational::try_from(coefficient).ok());
        let scale = match &coefficient {
            Some(coefficient) => scale * coefficient,
            None => scale.clone(),
        };
        let target = mul
            .iter()
            .position(|factor| self.interner.definition(factor).is_some())
            .or_else(|| {
                mul.iter()
                    .position(|factor| matches!(factor, AtomView::Add(_)))
            });
        let mut factors = Vec::with_capacity(mul.get_nargs());
        for (position, factor) in mul.iter().enumerate() {
            if coefficient.is_some() && matches!(factor, AtomView::Num(_)) {
                continue;
            }
            factors.push(if target == Some(position) {
                self.scaled(factor, &scale)
            } else {
                self.atom(factor)
            });
        }
        let product = Atom::product(&factors);
        if target.is_some() || scale.is_one() {
            product
        } else {
            Atom::num(scale) * product
        }
    }

    /// `scale` times the value of `definition`, as a handle when it is large
    /// enough to share.
    fn definition(&mut self, definition: DefinitionRef, scale: &Rational) -> Atom {
        let key = (definition, scale.clone());
        if let Some(atom) = self.rewritten.get(&key) {
            return atom.clone();
        }
        let body = self.interner.body(self.scalars, definition).clone();
        let rewritten = self.scaled(body.as_view(), scale);
        let atom = if scale.is_one() && rewritten == body {
            self.interner.handle(definition)
        } else if self.interner.is_candidate(rewritten.as_view())
            && !self
                .interner
                .mentions_protected(self.scalars, rewritten.as_view())
        {
            self.interner
                .define(self.scalars, rewritten, DefinitionKind::Verbatim)
        } else {
            rewritten
        };
        self.rewritten.insert(key, atom.clone());
        atom
    }
}

/// Whether `view` mentions an internal handle of execution `run`.
fn mentions_current(run: u64, view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |node| {
        found |=
            tags::shared_definition_index(node).is_some_and(|(handle_run, _)| handle_run == run);
        !found
    });
    found
}

/// The index of the introduced definition behind `view`, if `view` is an
/// internal handle of execution `run`.
fn current_index(run: u64, view: AtomView<'_>) -> Option<usize> {
    tags::shared_definition_index(view)
        .and_then(|(handle_run, index)| (handle_run == run).then_some(index))
}

/// Substitutes single-use introduced definitions at their only occurrence.
struct Inliner<'s> {
    run: u64,
    inline: &'s [bool],
    kinds: &'s [DefinitionKind],
    /// Bodies of the introduced definitions; `None` once pruned or inlined.
    bodies: &'s mut [Option<Atom>],
}

impl Inliner<'_> {
    fn apply(&mut self, atom: &mut Atom) {
        let mut found = false;
        atom.visitor(&mut |node| {
            found |= self.replaced(node).is_some();
            !found
        });
        if found {
            *atom = substitute(self, atom.as_view());
        }
    }
}

impl Expansions for Inliner<'_> {
    fn replaced(&self, view: AtomView<'_>) -> Option<(DefinitionRef, DefinitionKind)> {
        let index = current_index(self.run, view)?;
        if self.inline.get(index) != Some(&true) {
            return None;
        }
        Some((DefinitionRef::Current(index), self.kinds[index]))
    }

    fn expansion(&mut self, definition: DefinitionRef) -> Atom {
        let DefinitionRef::Current(index) = definition else {
            unreachable!("only introduced definitions are inlined")
        };
        let body = self.bodies[index]
            .take()
            .unwrap_or_else(|| panic!("single-use definition {index} is inlined exactly once"));
        substitute(self, body.as_view())
    }
}

/// Syntactic use counts of the live introduced definitions reachable from the
/// result.
struct UseCounts<'s> {
    run: u64,
    live: &'s [bool],
    counts: Vec<usize>,
    /// Definitions reached for the first time whose bodies are not yet counted.
    reached: Vec<usize>,
}

impl<'s> UseCounts<'s> {
    fn new(run: u64, live: &'s [bool]) -> Self {
        Self {
            run,
            live,
            counts: vec![0; live.len()],
            reached: Vec::new(),
        }
    }

    fn count(&mut self, atom: &Atom) {
        atom.visitor(&mut |node| {
            let Some(index) =
                current_index(self.run, node).filter(|&index| self.live.get(index) == Some(&true))
            else {
                return true;
            };
            if self.counts[index] == 0 {
                self.reached.push(index);
            }
            self.counts[index] += 1;
            false
        });
    }
}

/// Network store that shares large symbolic subexpressions of every payload
/// it receives.
///
/// This is the executor of [`Network::execute_with_sharing`]. Function-library
/// callbacks receive arguments with every shared handle resolved, so they
/// observe the values of unshared execution.
#[doc(hidden)]
pub struct SharingStore<'a, T> {
    store: &'a mut NetworkStore<T, Atom>,
    interner: ComponentInterner<'a>,
    initial_scalars: usize,
    used_runs: AHashSet<u64>,
    initial_finite_field: bool,
    initial_non_rational: bool,
    malformed_alias_seen: bool,
}

impl<'a, T: SymbolicComponents> SharingStore<'a, T> {
    /// Creates an executor without rewriting stored tensors yet, so library
    /// tensors referenced by the graph can be inspected before sharing begins.
    ///
    /// `aliases` must describe `store`, as [`validate_aliases`] checks.
    fn new_unshared(
        store: &'a mut NetworkStore<T, Atom>,
        policy: &'a ComponentSharingPolicy,
        aliases: &ScalarAliases,
    ) -> Self {
        let initial_scalars = store.scalar.len();
        let mut used_runs = AHashSet::new();
        let mut initial_finite_field = false;
        let mut initial_non_rational = false;
        let mut inspect = |view: AtomView<'_>| {
            initial_finite_field |= has_finite_field_number(view);
            initial_non_rational |= has_non_rational_number(view);
            view.visitor(&mut |node| {
                if let Some((run, _)) = tags::shared_definition_index(node) {
                    used_runs.insert(run);
                }
                true
            });
        };
        for scalar in &store.scalar {
            inspect(scalar.as_view());
        }
        for tensor in &mut store.tensors {
            tensor.for_each_symbolic_atom_mut(|atom| inspect(atom.as_view()));
        }
        let interner = ComponentInterner::new(policy, aliases, &store.scalar, &used_runs);
        Self {
            store,
            interner,
            initial_scalars,
            used_runs,
            initial_finite_field,
            initial_non_rational,
            malformed_alias_seen: false,
        }
    }

    #[cfg(test)]
    fn new(
        store: &'a mut NetworkStore<T, Atom>,
        policy: &'a ComponentSharingPolicy,
        aliases: &ScalarAliases,
    ) -> Self {
        let mut sharing = Self::new_unshared(store, policy, aliases);
        sharing.prepare_initial_tensors();
        sharing
    }

    /// Finalizes upfront domain and run-id setup after library inspection, then
    /// shares the stored tensors before any operation reads them.
    fn prepare_initial_tensors(&mut self) {
        while self.used_runs.contains(&self.interner.run) {
            self.interner.run = run_at(self.interner.run + 1);
        }
        if self.initial_finite_field {
            self.disable_interning();
        } else if self.initial_non_rational {
            self.stop_splitting_sums();
        }
        let store = &mut *self.store;
        for tensor in &mut store.tensors {
            self.interner.share_tensor(&store.scalar, tensor);
        }
    }

    /// Disables sharing for the rest of this execution and resolves every
    /// active shared handle in stored payloads back to its unshared form,
    /// distributing rational multiples across sum bodies so finite-field
    /// arithmetic never multiplies an introduced rational factor.
    ///
    /// Registered alias definitions stay unchanged.
    fn disable_interning(&mut self) {
        self.interner.interning_enabled = false;
        self.interner.split_sums = false;
        let store = &mut *self.store;
        {
            let mut resolver = Resolver::distributing_all_sums(&self.interner, &store.scalar);
            for tensor in &mut store.tensors {
                tensor.for_each_symbolic_atom_mut(|atom| {
                    if self.interner.mentions_definition(atom.as_view()) {
                        *atom = substitute(&mut resolver, atom.as_view());
                    }
                });
            }
            let mut scalars = Vec::new();
            for (index, scalar) in store.scalar.iter().enumerate() {
                if self.interner.store_alias(index).is_none()
                    && self.interner.mentions_definition(scalar.as_view())
                {
                    scalars.push((index, substitute(&mut resolver, scalar.as_view())));
                }
            }
            for (index, scalar) in scalars {
                store.scalar[index] = scalar;
            }
        }
        self.interner.stats.pruned += self.interner.definitions.len();
        self.interner.definitions.clear();
        self.interner.buckets.clear();
    }

    /// Stops splitting the rational content off sums, because the network
    /// now holds a number outside the rationals, and moves every rational
    /// factor beside a handle in the stored payloads into a definition.
    ///
    /// Alias definitions stay unchanged.
    fn stop_splitting_sums(&mut self) {
        self.interner.split_sums = false;
        let store = &mut *self.store;
        let mut unsplitter = Unsplitter::new(&mut self.interner, &store.scalar);
        for tensor in &mut store.tensors {
            tensor.for_each_symbolic_atom_mut(|atom| unsplitter.rewrite(atom));
        }
        let mut scalars = Vec::new();
        for (index, scalar) in store.scalar.iter().enumerate() {
            if unsplitter.interner.store_alias(index).is_none()
                && unsplitter.interner.mentions_definition(scalar.as_view())
            {
                scalars.push((index, unsplitter.atom(scalar.as_view())));
            }
        }
        for (index, scalar) in scalars {
            store.scalar[index] = scalar;
        }
    }

    /// Adapts sharing when `atoms` introduce a finite-field or other
    /// non-rational number, rewriting them like the stored payloads.
    fn observe_numbers(&mut self, mut atoms: impl FnMut(&mut dyn FnMut(&mut Atom))) {
        if !self.interner.interning_enabled {
            return;
        }
        let mut finite_field = false;
        let mut non_rational = false;
        atoms(&mut |atom| {
            let view = atom.as_view();
            finite_field |= has_finite_field_number(view);
            non_rational |= has_non_rational_number(view);
        });
        if finite_field {
            let mut resolver = Resolver::distributing_all_sums(&self.interner, &self.store.scalar);
            atoms(&mut |atom| {
                if self.interner.mentions_definition(atom.as_view()) {
                    *atom = substitute(&mut resolver, atom.as_view());
                }
            });
            self.disable_interning();
            return;
        }
        if !non_rational || !self.interner.split_sums {
            return;
        }
        self.stop_splitting_sums();
        let mut unsplitter = Unsplitter::new(&mut self.interner, &self.store.scalar);
        atoms(&mut |atom| unsplitter.rewrite(atom));
    }

    /// Inlines definitions used once by the result, drops unreachable ones and
    /// moves the rest into the scalar store, registered in `aliases`.
    ///
    /// The result is every stored tensor (the graph references all of them
    /// after execution), including nonzero sparse defaults, and every scalar a
    /// graph leaf reads by value. Uses are syntactic occurrences across the
    /// result and the definitions it reaches. Inlining can cancel other
    /// occurrences, so counting, pruning and inlining repeat until no
    /// definition is used once. Every retained definition then takes a fresh
    /// scalar-store index that no surviving payload, scalar or definition
    /// mentions literally, and its internal handle becomes the
    /// `spenso::scalar(index)` handle of that entry. Definitions kept by
    /// earlier executions are preserved unchanged.
    fn finish<K: Debug, FK: Debug, Aind: AbsInd>(
        self,
        graph: &mut NetworkGraph<K, FK, Aind>,
        aliases: &mut ScalarAliases,
    ) -> ComponentSharingStats {
        let Self {
            store,
            interner,
            initial_scalars,
            ..
        } = self;
        let ComponentInterner {
            run,
            definitions,
            mut stats,
            ..
        } = interner;
        if definitions.is_empty() {
            return stats;
        }
        let (mut bodies, kinds): (Vec<_>, Vec<_>) = definitions
            .into_iter()
            .map(|definition| (Some(definition.body), definition.kind))
            .unzip();

        let mut root_scalars = Vec::new();
        graph.map_scalar_refs(|scalar| {
            let by_value = match scalar {
                ScalarRef::Store(_) => true,
                ScalarRef::Alias(index) => {
                    store.scalar_aliases.get(index).is_none_or(Option::is_none)
                }
            };
            if by_value {
                root_scalars.push(scalar.index());
            }
            scalar
        });
        root_scalars.sort_unstable();
        root_scalars.dedup();

        let mut live = vec![true; bodies.len()];
        loop {
            let mut uses = UseCounts::new(run, &live);
            for tensor in &mut store.tensors {
                tensor.for_each_symbolic_atom_mut(|atom| uses.count(atom));
            }
            for &index in &root_scalars {
                uses.count(&store.scalar[index]);
            }
            while let Some(index) = uses.reached.pop() {
                uses.count(
                    bodies[index]
                        .as_ref()
                        .expect("a live definition keeps its body"),
                );
            }
            let counts = uses.counts;

            let mut inline = vec![false; live.len()];
            let mut inlined = false;
            for (index, &count) in counts.iter().enumerate() {
                if !live[index] {
                    continue;
                }
                match count {
                    0 => {
                        stats.pruned += 1;
                        live[index] = false;
                        bodies[index] = None;
                    }
                    1 => {
                        stats.inlined += 1;
                        live[index] = false;
                        inline[index] = true;
                        inlined = true;
                    }
                    _ => {}
                }
            }
            if !inlined {
                break;
            }

            let mut inliner = Inliner {
                run,
                inline: &inline,
                kinds: &kinds,
                bodies: &mut bodies,
            };
            for tensor in &mut store.tensors {
                tensor.for_each_symbolic_atom_mut(|atom| inliner.apply(atom));
            }
            for &index in &root_scalars {
                inliner.apply(&mut store.scalar[index]);
            }
            for index in (0..live.len()).filter(|&index| live[index]) {
                let mut body = inliner.bodies[index]
                    .take()
                    .expect("a live definition keeps its body");
                inliner.apply(&mut body);
                inliner.bodies[index] = Some(body);
            }
        }

        // Discard unreferenced intermediate scalars pushed during this
        // execution so no obsolete entry retains an inlined or pruned handle.
        let pre_registration_scalars = store.scalar.len();
        for index in initial_scalars..pre_registration_scalars {
            if root_scalars.binary_search(&index).is_err() {
                store.scalar[index] = Atom::Zero;
            }
        }

        // Every callback and library tensor has returned, so the literal
        // handles that surviving atoms mention are final.
        let mut reserved = AHashSet::new();
        let mut reserve = |atom: &Atom| {
            atom.visitor(&mut |node| match tags::scalar_store_alias_index(node) {
                Some(index) => {
                    reserved.insert(index);
                    false
                }
                None => true,
            });
        };
        for tensor in &mut store.tensors {
            tensor.for_each_symbolic_atom_mut(|atom| reserve(atom));
        }
        store.scalar.iter().for_each(&mut reserve);
        bodies.iter().flatten().for_each(&mut reserve);

        store
            .scalar_aliases
            .resize_with(store.scalar.len(), || None);
        let mut indices = vec![None; live.len()];
        for (index, body) in bodies.iter_mut().enumerate() {
            let Some(body) = body.take().filter(|_| live[index]) else {
                continue;
            };
            // Tombstones keep reserved indices free. Only indices that literal
            // handles mention are skipped, never a range up to them.
            while reserved.contains(&store.scalar.len()) {
                store.push_scalar(Atom::Zero);
            }
            let slot = store.push_scalar(body);
            store.scalar_aliases[slot] = Some(tags::scalar_store_alias(slot));
            aliases.observe_shared_alias(slot, kinds[index]);
            indices[index] = Some(slot);
            stats.retained += 1;
        }

        let rename = |atom: &mut Atom| {
            if !mentions_current(run, atom.as_view()) {
                return;
            }
            *atom = atom.replace_map(|node, _, out| {
                if let Some(slot) =
                    current_index(run, node).and_then(|index| indices.get(index).copied().flatten())
                {
                    **out = tags::scalar_store_alias(slot);
                }
            });
        };
        for tensor in &mut store.tensors {
            tensor.for_each_symbolic_atom_mut(rename);
        }
        store.scalar.iter_mut().for_each(rename);
        debug_assert!({
            let has_owned_handle = |view: AtomView<'_>| {
                let mut found = false;
                view.visitor(&mut |node| {
                    found |= current_index(run, node).is_some_and(|index| index < live.len());
                    !found
                });
                found
            };
            let mut leaked = store
                .scalar
                .iter()
                .any(|scalar| has_owned_handle(scalar.as_view()));
            for tensor in &mut store.tensors {
                tensor.for_each_symbolic_atom_mut(|atom| {
                    leaked |= has_owned_handle(atom.as_view());
                });
            }
            !leaked
        });
        stats
    }
}

impl<T: SymbolicComponents> NetworkStoreAccess for SharingStore<'_, T> {
    type Tensor = T;
    type Scalar = Atom;

    fn tensor(&self, index: usize) -> &T {
        self.store.tensor(index)
    }

    fn scalar(&self, index: usize) -> &Atom {
        self.store.scalar(index)
    }

    fn scalar_ref(&self, scalar: ScalarRef) -> &Atom {
        self.store.scalar_ref(scalar)
    }

    fn push_tensor(&mut self, mut tensor: T) -> usize {
        let mut malformed = false;
        tensor.for_each_symbolic_atom_mut(|atom| {
            malformed |= has_malformed_scalar_alias(atom.as_view());
        });
        if malformed {
            self.malformed_alias_seen = true;
            return self.store.push_tensor(tensor);
        }
        self.observe_numbers(|f| tensor.for_each_symbolic_atom_mut(f));
        self.interner.share_tensor(&self.store.scalar, &mut tensor);
        self.store.push_tensor(tensor)
    }

    fn push_scalar(&mut self, mut scalar: Atom) -> usize {
        if has_malformed_scalar_alias(scalar.as_view()) {
            self.malformed_alias_seen = true;
            return self.store.push_scalar(scalar);
        }
        self.observe_numbers(|f| f(&mut scalar));
        let scalar = self.interner.share(&self.store.scalar, scalar);
        self.store.push_scalar(scalar)
    }

    fn needs_library_tensor_inspection(&self) -> bool {
        true
    }

    fn inspect_library_tensor(&mut self, mut tensor: T) {
        tensor.for_each_symbolic_atom_mut(|atom| {
            let view = atom.as_view();
            self.malformed_alias_seen |= has_malformed_scalar_alias(view);
            self.initial_finite_field |= has_finite_field_number(view);
            self.initial_non_rational |= has_non_rational_number(view);
            view.visitor(&mut |node| {
                if let Some((run, _)) = tags::shared_definition_index(node) {
                    self.used_runs.insert(run);
                }
                true
            });
        });
    }

    /// Reports the policy threshold and the fixed reference handle size
    /// while this execution still introduces definitions, and `None` once a
    /// finite-field coefficient has disabled interning.
    fn sharing_cost_profile(&self) -> Option<SharingCostProfile> {
        self.interner
            .interning_enabled
            .then_some(SharingCostProfile {
                min_bytes: self.interner.policy.min_bytes,
                handle_bytes: self.interner.handle_bytes,
            })
    }

    /// Classifies the components of `term`, multiplied by its scale.
    ///
    /// A tensor whose components [`SymbolicComponents::try_for_each_symbolic_component`]
    /// cannot visit reports zero counts, as if it had no shareable component.
    fn shared_component_counts(&self, term: &ScaledTensorRef) -> SharedComponentCounts {
        if !self.interner.interning_enabled {
            return SharedComponentCounts::default();
        }
        let scalars = &self.store.scalar;
        let mut memo = AHashMap::new();
        let mut counts = SharedComponentCounts::default();
        let visited = self
            .store
            .tensor(term.tensor)
            .try_for_each_symbolic_component(|view| {
                counts += self.interner.classify_component(scalars, view, &mut memo);
            });
        if !visited {
            return SharedComponentCounts::default();
        }
        match term.scale {
            Some(scale) => {
                let scale = self.store.scalar_ref(scale).as_view();
                counts.scaled_by(self.interner.classify_component(scalars, scale, &mut memo))
            }
            None => counts,
        }
    }

    fn function_argument(&self, mut tensor: T) -> T {
        let mut resolver = Resolver::new(&self.interner, &self.store.scalar);
        tensor.for_each_symbolic_atom_mut(|atom| {
            if self.interner.mentions_definition(atom.as_view()) {
                *atom = substitute(&mut resolver, atom.as_view());
            }
        });
        tensor
    }

    fn function_scalar_argument(&self, scalar: Atom) -> Atom {
        if !self.interner.mentions_definition(scalar.as_view()) {
            return scalar;
        }
        substitute(
            &mut Resolver::new(&self.interner, &self.store.scalar),
            scalar.as_view(),
        )
    }

    fn retain_graph_tensors<K: Debug, FK: Debug, A: AbsInd>(
        &mut self,
        graph: &mut NetworkGraph<K, FK, A>,
    ) {
        self.store.retain_graph_tensors(graph);
    }
}

/// Visit state of a scalar alias during cycle detection.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Visit {
    New,
    Active,
    Done,
}

/// Reports whether `view` contains a `spenso::scalar(...)` call whose argument
/// is not a non-negative integer literal (for example, nested
/// `spenso::scalar(spenso::scalar(0))`), which could expose hidden cycles or
/// unreserved handle indices during resolution.
fn has_malformed_scalar_alias(view: AtomView<'_>) -> bool {
    let mut malformed = false;
    view.visitor(&mut |node| {
        if let AtomView::Fun(fun) = node
            && fun.get_symbol() == tags::SPENSO_TAG.scalar
            && tags::scalar_store_alias_index(node).is_none()
        {
            malformed = true;
            return false;
        }
        !malformed
    });
    malformed
}

/// Checks that `aliases` describes `store` before execution changes anything.
///
/// Every registered alias must have its own handle in the store's alias
/// table, every handle in that table must be registered at its own index, no
/// stored atom may contain a non-literal `spenso::scalar(...)` call, and no
/// alias definition may reach itself through registered handles. Composing
/// networks, for example, shifts scalar-store indices without rebasing the
/// aliases of either operand, which these checks reject.
fn validate_aliases<T: SymbolicComponents>(
    store: &mut NetworkStore<T, Atom>,
    aliases: &ScalarAliases,
) -> Result<(), Report> {
    for (index, scalar) in store.scalar.iter().enumerate() {
        if has_malformed_scalar_alias(scalar.as_view()) {
            return Err(eyre!(
                "scalar-store entry {index} contains an unsupported non-literal scalar alias handle"
            ));
        }
    }
    let mut malformed_tensor = false;
    for tensor in &mut store.tensors {
        tensor.for_each_symbolic_atom_mut(|atom| {
            malformed_tensor |= has_malformed_scalar_alias(atom.as_view());
        });
    }
    if malformed_tensor {
        return Err(eyre!(
            "a stored tensor contains an unsupported non-literal scalar alias handle"
        ));
    }

    for (index, _) in aliases.origins() {
        if index >= store.scalar.len()
            || store.scalar_aliases.get(index) != Some(&Some(tags::scalar_store_alias(index)))
        {
            return Err(eyre!(
                "scalar alias {index} is not the alias of scalar-store entry {index}; the \
                 aliases do not describe this network's scalar store"
            ));
        }
    }
    for (index, handle) in store.scalar_aliases.iter().enumerate() {
        let Some(handle) = handle else {
            continue;
        };
        if tags::scalar_store_alias_index(handle.as_view()) != Some(index)
            || !aliases.is_aliased(index)
        {
            return Err(eyre!(
                "scalar-store entry {index} has alias {handle}, which the aliases do not \
                 register at that index"
            ));
        }
    }

    aliases_in_dependency_order(store, aliases).map(drop)
}

/// Orders the aliases registered in `aliases`, each of which must index an
/// entry of `store`, so that every definition follows the definitions its
/// body refers to.
///
/// Fails at the first alias found whose definition reaches itself.
fn aliases_in_dependency_order<T>(
    store: &NetworkStore<T, Atom>,
    aliases: &ScalarAliases,
) -> Result<Vec<usize>, Report> {
    let successors = |index: usize| {
        let mut successors = Vec::new();
        store.scalar[index].visitor(&mut |node| match tags::scalar_store_alias_index(node) {
            Some(successor) => {
                if aliases.is_aliased(successor) {
                    successors.push(successor);
                }
                false
            }
            None => true,
        });
        successors
    };
    let mut visits = vec![Visit::New; store.scalar.len()];
    let mut order = Vec::new();
    for (root, _) in aliases.origins() {
        if visits[root] != Visit::New {
            continue;
        }
        visits[root] = Visit::Active;
        let mut stack = vec![(root, successors(root))];
        while let Some((index, pending)) = stack.last_mut() {
            let index = *index;
            let Some(successor) = pending.pop() else {
                visits[index] = Visit::Done;
                order.push(index);
                stack.pop();
                continue;
            };
            match visits[successor] {
                Visit::Active => {
                    return Err(eyre!(
                        "the definition of scalar alias {successor} refers to itself"
                    ));
                }
                Visit::New => {
                    visits[successor] = Visit::Active;
                    stack.push((successor, successors(successor)));
                }
                Visit::Done => {}
            }
        }
    }
    Ok(order)
}

impl<T, K, FK, Aind> Network<NetworkStore<T, Atom>, K, FK, Aind>
where
    T: SymbolicComponents,
    Aind: AbsInd,
{
    /// Executes this network sequentially while sharing large symbolic
    /// subexpressions of its components and scalars as a DAG.
    ///
    /// Every tensor and scalar that execution stores is rewritten by
    /// `policy`: each large unprotected subexpression becomes a handle whose
    /// body is defined once. The sign and rational content of a top-level sum
    /// with rational coefficients are split off before its body is defined,
    /// so `x + y`, `-x - y` and `3 x + 3 y` reuse one definition and opposite
    /// contributions cancel exactly. If the network holds or introduces a
    /// finite-field coefficient, sharing disables interning and resolves
    /// active handles back to unshared form so collected rational multiples
    /// (such as `4 * h`) never produce `Indeterminate` when multiplied by a
    /// finite-field element; for other non-rational numbers such as floats,
    /// sum splitting stops and previously split factors move back into
    /// definitions. Numbers, variables, sparse defaults, subexpressions below
    /// `policy.min_bytes` and the arguments of function calls stay unchanged,
    /// and handles that the store or a payload already mentions keep their
    /// meaning.
    ///
    /// Function-library callbacks receive their arguments with every shared
    /// handle resolved, including handles kept by earlier calls that passed
    /// the same `aliases`, so they see the values of [`Self::execute`].
    /// Caller aliases stay unresolved, as in [`Self::execute`]. A sum whose
    /// content was split off reaches a callback as that sum again unless it
    /// was rescaled in between; sharing can otherwise change how Symbolica
    /// arranges an equal value, for example by cancelling opposite terms or
    /// collecting equal ones.
    ///
    /// After execution, introduced definitions used once across all surviving
    /// components and the definitions they reach are inlined, unreachable ones
    /// are dropped, and the rest move into the scalar store at indices that
    /// no surviving atom mentions and are registered in `aliases`. Caller
    /// aliases already in `aliases`, created by [`Self::alias_scalar_refs`],
    /// and shared definitions registered by earlier calls are preserved
    /// unchanged. [`Self::resolve_scalar_aliases`] therefore recovers every
    /// component, and [`Self::aliased_atom`] with any root, including
    /// `Atom::Zero`, registers every live definition. Pass
    /// `ScalarAliases::default()` when the network has no caller aliases.
    ///
    /// Sharing is sequential only: parallel workers rebase store indices
    /// without rewriting handles embedded in atoms. [`Self::execute`] and
    /// [`Self::execute_parallel`] are unaffected by this method.
    ///
    /// ```rust
    /// use spenso::{
    ///     network::{
    ///         ComponentSharingPolicy, Network, ScalarAliases, Sequential, SmallestDegree,
    ///         library::{DummyKey, DummyLibrary, panicing::ErroringLibrary},
    ///         store::NetworkStore,
    ///     },
    ///     structure::{
    ///         OrderedStructure, TensorStructure,
    ///         representation::{Euclidean, RepName},
    ///     },
    ///     tensors::{
    ///         data::{DataTensor, DenseTensor},
    ///         parametric::ParamTensor,
    ///     },
    /// };
    /// use symbolica::{atom::{Atom, AtomCore}, parse};
    ///
    /// type Tensor = ParamTensor<OrderedStructure<Euclidean>>;
    /// type Net = Network<NetworkStore<Tensor, Atom>, DummyKey, DummyKey>;
    ///
    /// // A tensor over 2-dimensional slots with components `name_i + x name_{i+1}`.
    /// let tensor = |name: &str, slots: &[usize]| {
    ///     let rep = Euclidean {};
    ///     let slots = slots.iter().map(|&slot| rep.new_slot(2, slot)).collect();
    ///     let structure = OrderedStructure::new(slots).into_canonical();
    ///     let data = (0..structure.size().unwrap())
    ///         .map(|i| parse!(format!("{name}{i} + x * {name}{}", i + 1)))
    ///         .collect();
    ///     Net::from_tensor(ParamTensor::composite(DataTensor::Dense(DenseTensor {
    ///         data,
    ///         structure,
    ///     })))
    /// };
    ///
    /// let build =
    ///     || tensor("u", &[0]) * tensor("a", &[0, 1]) * tensor("b", &[1, 2]) * tensor("w", &[2]);
    /// let tensors = DummyLibrary::<Tensor, DummyKey>::new();
    /// let functions = ErroringLibrary::<DummyKey>::new();
    ///
    /// let mut network = build();
    /// let mut aliases = ScalarAliases::default();
    /// let stats = network
    ///     .execute_with_sharing::<SmallestDegree, _, _>(
    ///         &tensors,
    ///         &functions,
    ///         &ComponentSharingPolicy::new(32),
    ///         &mut aliases,
    ///     )
    ///     .unwrap();
    /// assert_eq!(aliases.shared_aliases(), stats.retained);
    ///
    /// // The result refers to the retained definitions through handles, which
    /// // resolve to the value of ordinary execution.
    /// let shared: Atom = network.result_scalar().unwrap().into();
    /// let value = network.resolve_scalar_aliases(&aliases, shared);
    /// let mut eager = build();
    /// eager
    ///     .execute::<Sequential, SmallestDegree, _, _, _>(&tensors, &functions)
    ///     .unwrap();
    /// let expected: Atom = eager.result_scalar().unwrap().into();
    /// assert_eq!((value - expected).expand(), Atom::Zero);
    /// ```
    ///
    /// # Errors
    ///
    /// Before changing anything, rejects a network with bound tensor ports
    /// and `aliases` that do not describe this network's scalar store, such
    /// as aliases of a network that was composed with another one afterwards,
    /// or whose definitions refer to themselves. Otherwise has the same
    /// non-transactional failure behavior as [`Self::execute`]; definitions
    /// introduced before a failure are still registered in `aliases`, so the
    /// stored components stay resolvable.
    pub fn execute_with_sharing<C, L, FL>(
        &mut self,
        lib: &L,
        fn_lib: &FL,
        policy: &ComponentSharingPolicy,
        aliases: &mut ScalarAliases,
    ) -> Result<ComponentSharingStats, TensorNetworkError<K, FK>>
    where
        K: Display + Clone + Debug,
        FK: Display + Clone + Debug,
        T: Clone
            + Ref
            + FastTensorSum
            + ScalarMul<Atom, Output = T>
            + for<'b> AddAssign<<T as Ref>::Ref<'b>>,
        for<'b> SharingStore<'b, T>: ExecuteOp<FL, L, K, FK, Aind, Tensor = T, Scalar = Atom>,
        for<'b> C: ContractionStrategy<SharingStore<'b, T>, L, K, FK, Aind>,
    {
        super::ensure_unbound_ports(&self.graph)?;
        validate_aliases(&mut self.store, aliases)?;
        let mut executor = SharingStore::new_unshared(&mut self.store, policy, aliases);
        executor
            .inspect_graph_library_tensors(&self.graph, lib)
            .map_err(|error| *error)?;
        if executor.malformed_alias_seen {
            return Err(eyre!(
                "a library tensor contains an unsupported non-literal scalar alias handle"
            )
            .into());
        }
        executor.prepare_initial_tensors();
        let executed = super::execute_graph::<Sequential, C, _, L, FL, K, FK, Aind>(
            &mut self.graph,
            &mut executor,
            lib,
            fn_lib,
        );
        let malformed_alias_seen = executor.malformed_alias_seen;
        let stats = executor.finish(&mut self.graph, aliases);
        executed?;
        if malformed_alias_seen {
            return Err(eyre!(
                "a callback payload contained an unsupported non-literal scalar alias handle"
            )
            .into());
        }
        self.state = self.graph.state();
        Ok(stats)
    }

    /// Returns the handle and stored body of every alias in `aliases`,
    /// ordered so that each body refers only to handles listed before it.
    ///
    /// Bodies keep the handles of other aliases. Substituting the bodies in
    /// reverse order, or calling [`Self::resolve_scalar_aliases`], recovers
    /// the values without shared definitions:
    ///
    /// ```rust
    /// use spenso::{
    ///     network::{
    ///         ComponentSharingPolicy, Network, ScalarAliases, SmallestDegree,
    ///         library::{DummyKey, DummyLibrary, panicing::ErroringLibrary},
    ///         store::NetworkStore,
    ///     },
    ///     structure::{
    ///         OrderedStructure, TensorStructure,
    ///         representation::{Euclidean, RepName},
    ///     },
    ///     tensors::{
    ///         data::{DataTensor, DenseTensor},
    ///         parametric::ParamTensor,
    ///     },
    /// };
    /// use symbolica::{atom::{Atom, AtomCore}, parse};
    ///
    /// type Tensor = ParamTensor<OrderedStructure<Euclidean>>;
    /// type Net = Network<NetworkStore<Tensor, Atom>, DummyKey, DummyKey>;
    ///
    /// // A tensor over 2-dimensional slots with components `name_i + x name_{i+1}`.
    /// let tensor = |name: &str, slots: &[usize]| {
    ///     let rep = Euclidean {};
    ///     let slots = slots.iter().map(|&slot| rep.new_slot(2, slot)).collect();
    ///     let structure = OrderedStructure::new(slots).into_canonical();
    ///     let data = (0..structure.size().unwrap())
    ///         .map(|i| parse!(format!("{name}{i} + x * {name}{}", i + 1)))
    ///         .collect();
    ///     Net::from_tensor(ParamTensor::composite(DataTensor::Dense(DenseTensor {
    ///         data,
    ///         structure,
    ///     })))
    /// };
    ///
    /// let mut network =
    ///     tensor("u", &[0]) * tensor("a", &[0, 1]) * tensor("b", &[1, 2]) * tensor("w", &[2]);
    /// let mut aliases = ScalarAliases::default();
    /// let stats = network
    ///     .execute_with_sharing::<SmallestDegree, _, _>(
    ///         &DummyLibrary::<Tensor, DummyKey>::new(),
    ///         &ErroringLibrary::<DummyKey>::new(),
    ///         &ComponentSharingPolicy::new(32),
    ///         &mut aliases,
    ///     )
    ///     .unwrap();
    /// let definitions = network.alias_definitions(&aliases).unwrap();
    /// assert_eq!(definitions.len(), stats.retained);
    ///
    /// let shared: Atom = network.result_scalar().unwrap().into();
    /// let substituted = definitions
    ///     .iter()
    ///     .rev()
    ///     .fold(shared.clone(), |value, (handle, body)| {
    ///         value.replace(handle.clone()).with(body.clone())
    ///     });
    /// let resolved = network.resolve_scalar_aliases(&aliases, shared);
    /// assert_eq!((substituted - resolved).expand(), Atom::Zero);
    /// ```
    ///
    /// # Errors
    ///
    /// Reports an alias outside this network's scalar store and a definition
    /// that refers to itself.
    pub fn alias_definitions(
        &self,
        aliases: &ScalarAliases,
    ) -> Result<Vec<(Atom, Atom)>, TensorNetworkError<K, FK>>
    where
        K: Display,
        FK: Display,
    {
        if let Some(alias) = aliases
            .aliased_indices()
            .find(|&alias| alias >= self.store.scalar.len())
        {
            return Err(eyre!("scalar alias {alias} is outside the scalar store").into());
        }
        Ok(aliases_in_dependency_order(&self.store, aliases)?
            .into_iter()
            .map(|alias| {
                (
                    tags::scalar_store_alias(alias),
                    self.store.scalar[alias].clone(),
                )
            })
            .collect())
    }
}
