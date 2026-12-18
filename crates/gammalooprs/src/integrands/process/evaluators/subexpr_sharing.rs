//! Shared caller-scope subexpressions of contracted numerator components.

use std::collections::HashMap;
use std::collections::HashSet;

use symbolica::prelude::*;

use crate::cff::expression::OrientationID;
use crate::utils::GS;

/// Smallest repeated subtree retained as a shared numerator-component alias.
pub(super) const SHARED_COMPONENT_SUBEXPRESSION_MIN_BYTES: usize = 256;

/// Numerator components rewritten over shared caller-scope definitions.
pub(super) struct SharedComponentSubexpressions {
    /// Rewritten component bodies, in input order.
    pub(super) bodies: Vec<Atom>,
    /// Temporary handles and their bodies, which may reference other handles.
    pub(super) definitions: Vec<(Atom, Atom)>,
}

impl SharedComponentSubexpressions {
    /// Share repeated scalar subtrees of contracted numerator components.
    ///
    /// Tensor contraction copies intermediate component expressions into each
    /// result component that uses them. Nested factorized sums therefore become
    /// trees whose size grows with every contraction level although they contain
    /// few distinct subtrees. Each repeated guard-free sum, product or power of
    /// at least `SHARED_COMPONENT_SUBEXPRESSION_MIN_BYTES` becomes one handle
    /// `handle(n)`, so the result is the same expression stored as a DAG.
    ///
    /// Function arguments and parameter keys in `boundaries` stay intact, as
    /// they define evaluator inputs and tags. Subtrees containing orientation
    /// selectors, thetas or `if` guards stay visible to guarded collection.
    pub(super) fn new(
        bodies: &[AtomView<'_>],
        boundaries: &HashSet<AtomView<'_>>,
        handle: Symbol,
    ) -> Self {
        let max_boundary_bytes = boundaries
            .iter()
            .map(|key| key.get_data().len())
            .max()
            .unwrap_or(0);
        let is_boundary = |view: AtomView<'_>| {
            view.get_data().len() <= max_boundary_bytes && boundaries.contains(&view)
        };
        let mut interner = ComponentSubexpressionInterner {
            is_boundary: &is_boundary,
            handle,
            ids: HashMap::new(),
            definitions: Vec::new(),
        };
        let reduced = bodies
            .iter()
            .map(|body| interner.reduce(*body))
            .collect::<Vec<_>>();
        let definitions = interner.definitions;
        let handle_index = |view: AtomView<'_>| match view {
            AtomView::Fun(call) if call.get_symbol() == handle && call.get_nargs() == 1 => {
                usize::try_from(call.iter().next()?).ok()
            }
            _ => None,
        };
        // Every distinct candidate was interned. Keep only those referenced
        // more than once by the rewritten DAG; inline all other definitions.
        let mut references = vec![0usize; definitions.len()];
        for body in reduced.iter().chain(&definitions) {
            body.visitor(&mut |view| match handle_index(view) {
                Some(index) => {
                    references[index] += 1;
                    false
                }
                None => true,
            });
        }
        let mut retained = vec![None; definitions.len()];
        let mut next = 0;
        for (index, count) in references.iter().enumerate() {
            if *count > 1 {
                retained[index] = Some(function!(handle, next));
                next += 1;
            }
        }
        // Children are interned before their parents, so each substituted body
        // is already final. Retained handles are numbered in that stable order.
        let mut resolved: Vec<Atom> = Vec::with_capacity(definitions.len());
        let resolve = |body: &Atom, resolved: &[Atom]| {
            body.replace_map(|view, _, out| {
                if let Some(index) = handle_index(view) {
                    match &retained[index] {
                        Some(renamed) => out.set_from_view(&renamed.as_view()),
                        None => out.set_from_view(&resolved[index].as_view()),
                    }
                }
            })
        };
        for definition in &definitions {
            let body = resolve(definition, &resolved);
            resolved.push(body);
        }
        Self {
            bodies: reduced
                .iter()
                .map(|body| resolve(body, &resolved))
                .collect(),
            definitions: retained
                .iter()
                .zip(resolved)
                .filter_map(|(handle, body)| Some((handle.clone()?, body)))
                .collect(),
        }
    }
}

/// Bottom-up hash-consing state of [`SharedComponentSubexpressions::new`].
///
/// Each candidate is keyed by its rewritten form, whose children are already
/// handles. Hashing therefore never revisits a repeated subtree, keeping the
/// pass linear in the size of the contracted component tree.
struct ComponentSubexpressionInterner<'a> {
    is_boundary: &'a dyn Fn(AtomView<'_>) -> bool,
    handle: Symbol,
    ids: HashMap<Atom, usize>,
    definitions: Vec<Atom>,
}

impl ComponentSubexpressionInterner<'_> {
    fn reduce(&mut self, view: AtomView<'_>) -> Atom {
        // Smaller subtrees contain no candidate, and keys and functions are opaque.
        if !matches!(view, AtomView::Add(_) | AtomView::Mul(_) | AtomView::Pow(_))
            || view.get_byte_size() < SHARED_COMPONENT_SUBEXPRESSION_MIN_BYTES
            || (self.is_boundary)(view)
        {
            return view.to_owned();
        }
        let reduced = match view {
            AtomView::Add(sum) => {
                let mut terms = Vec::with_capacity(sum.get_nargs());
                for term in sum.iter() {
                    terms.push(self.reduce(term));
                }
                Atom::sum(terms)
            }
            AtomView::Mul(product) => {
                let mut factors = Vec::with_capacity(product.get_nargs());
                for factor in product.iter() {
                    factors.push(self.reduce(factor));
                }
                Atom::product(factors)
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let base = self.reduce(base);
                base.pow(self.reduce(exponent))
            }
            _ => unreachable!("only sums, products and powers are reduced"),
        };
        // Guards are never hidden in handles, so the rewritten form shows them.
        if [
            OrientationID::symbol(),
            GS.theta,
            GS.orientation_delta,
            Symbol::IF,
        ]
        .into_iter()
        .any(|guard| reduced.contains_symbol(guard))
        {
            return reduced;
        }
        let index = match self.ids.get(&reduced) {
            Some(index) => *index,
            None => {
                let index = self.definitions.len();
                self.definitions.push(reduced.clone());
                self.ids.insert(reduced, index);
                index
            }
        };
        function!(self.handle, index)
    }
}
