//! Closed numerator families shared across the evaluator stacks of one graph.
//!
//! A cut, threshold counterterm or representation of one graph lowers the same
//! closed numerator family once per evaluator stack, often with independently
//! scoped formal symbols. The cache keeps the result of that lowering, the
//! component call that replaces a family call and the generated scalar
//! functions it reaches. A later stack binds its own call arguments to the
//! stored formals and registers the stored functions instead of contracting
//! the body again.

use std::collections::hash_map::Entry;
use std::collections::{HashMap, HashSet};
use std::sync::atomic::Ordering;

use color_eyre::Result;
use eyre::eyre;
use symbolica::evaluate::InliningPolicy;
use symbolica::get_symbol;
use symbolica::prelude::*;

use crate::integrands::process::param_builder::FnMapEntry;
use crate::processes::{
    ContractionMode, EvaluatorSettings, ExecutionMode, TensorNetworkContractionOrder,
};

use super::NETWORK_SCALAR_ALIAS_SCOPE;

/// Exact formal arguments of one family definition.
#[derive(Clone, Debug)]
pub(super) struct FormalBinding {
    positions: HashMap<Atom, usize>,
    /// Largest formal encoding; longer views cannot be formals.
    max_bytes: usize,
}

impl FormalBinding {
    pub(super) fn new(formals: &[Atom]) -> Self {
        Self {
            positions: formals
                .iter()
                .cloned()
                .enumerate()
                .map(|(position, formal)| (formal, position))
                .collect(),
            max_bytes: formals
                .iter()
                .map(|formal| formal.as_view().get_data().len())
                .max()
                .unwrap_or(0),
        }
    }

    /// Position of `view` among the formals, if it is one.
    pub(super) fn position(&self, view: AtomView<'_>) -> Option<usize> {
        let data = view.get_data();
        (data.len() <= self.max_bytes)
            .then(|| self.positions.get(data).copied())
            .flatten()
    }

    /// Replace each formal of `atom` by the argument at its position. The
    /// substitution is simultaneous: inserted arguments are not revisited.
    pub(super) fn bind(&self, atom: &Atom, arguments: &[AtomView<'_>]) -> Atom {
        atom.replace_map(|part, _, out| {
            if let Some(position) = self.position(part) {
                out.set_from_view(&arguments[position]);
            }
        })
    }
}

/// Identity of a closed family body up to the names of its formals.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(super) struct FamilyKey {
    arity: usize,
    /// Body whose formals are replaced by positional calls of a head private
    /// to the cache. Only the key is normalized; lowering uses the body as is.
    normalized_rhs: Atom,
}

/// A lowered closed family: the scalar component call (or constant) replacing
/// a family call, the formals it is written in and the generated functions it
/// may reach.
#[derive(Clone, Debug)]
pub(super) struct PreparedFamily {
    pub(super) shadow: Atom,
    pub(super) formals: FormalBinding,
    pub(super) generated: Vec<FnMapEntry>,
}

/// Evaluator settings that determine the lowering of a family.
#[derive(Clone, Copy, Debug, PartialEq)]
struct LoweringSettings {
    do_algebra: bool,
    contraction_order: TensorNetworkContractionOrder,
    execution_mode: (ExecutionMode, ContractionMode),
    inlining: InliningPolicy,
}

/// Generated function heads of one cache, distinct from every evaluator
/// stack's own heads.
#[derive(Clone, Copy, Debug)]
pub(super) struct CacheSymbols {
    pub(super) component: Symbol,
    pub(super) coefficient: Symbol,
    formal: Symbol,
}

/// Graph-scoped cache of lowered closed numerator families.
///
/// It holds only families with a scalar interface whose formals no parameter
/// alias captures, so a lowered family depends on nothing but its body, its
/// formals and the lowering settings. Those settings must stay fixed for the
/// lifetime of the cache. Generated functions use the cache's own heads and
/// tags, so stacks that share a family can register the same definitions.
#[derive(Debug)]
pub(crate) struct PreparedNumeratorFamilyCache {
    symbols: CacheSymbols,
    /// Prefix of the private index names of joint family bodies.
    joint_index_prefix: String,
    settings: Option<LoweringSettings>,
    families: Vec<PreparedFamily>,
    index: HashMap<FamilyKey, usize>,
    hits: usize,
}

impl Default for PreparedNumeratorFamilyCache {
    fn default() -> Self {
        let (symbols, joint_index_prefix) = loop {
            let scope = NETWORK_SCALAR_ALIAS_SCOPE.fetch_add(1, Ordering::Relaxed);
            let names = [
                format!("gammalooprs::numerator_cached_component_{scope}"),
                format!("gammalooprs::numerator_cached_coefficient_{scope}"),
                format!("gammalooprs::numerator_cached_formal_{scope}"),
                format!("gammalooprs::numerator_cached_joint_index_{scope}"),
            ];
            if names
                .iter()
                .all(|name| get_symbol!(name.as_str()).is_none())
            {
                break (
                    CacheSymbols {
                        component: symbol!(&names[0]),
                        coefficient: symbol!(&names[1]),
                        formal: symbol!(&names[2]; Scalar),
                    },
                    names[3].clone(),
                );
            }
        };
        Self {
            symbols,
            joint_index_prefix,
            settings: None,
            families: Vec::new(),
            index: HashMap::new(),
            hits: 0,
        }
    }
}

impl PreparedNumeratorFamilyCache {
    /// Number of family lowerings served by an already lowered family.
    pub(crate) fn hits(&self) -> usize {
        self.hits
    }

    /// Number of families lowered and stored.
    pub(crate) fn misses(&self) -> usize {
        self.families.len()
    }

    pub(super) fn symbols(&self) -> CacheSymbols {
        self.symbols
    }

    /// Prefix of the private index names of joint family bodies. Stacks
    /// sharing this cache name equal bodies equally, skipping names their
    /// inputs already use.
    pub(super) fn joint_index_prefix(&self) -> &str {
        &self.joint_index_prefix
    }

    /// Fix the lowering settings on first use and reject a later change.
    pub(super) fn check_settings(
        &mut self,
        settings: &EvaluatorSettings,
        inlining: InliningPolicy,
    ) -> Result<()> {
        let current = LoweringSettings {
            do_algebra: settings.do_algebra,
            contraction_order: settings.tensor_network_contraction_order,
            execution_mode: settings.spenso_execution_mode,
            inlining,
        };
        match self.settings {
            None => self.settings = Some(current),
            Some(fixed) if fixed == current => {}
            Some(fixed) => {
                return Err(eyre!(
                    "internal error: a numerator family cache built with {fixed:?} \
                     was reused with {current:?}"
                ));
            }
        }
        Ok(())
    }

    /// Key of the closed family `rhs` with `arity` formals bound by `formals`.
    pub(super) fn key(&self, rhs: &Atom, arity: usize, formals: &FormalBinding) -> FamilyKey {
        let normalized_rhs = rhs.replace_map(|part, _, out| {
            if let Some(position) = formals.position(part) {
                **out = function!(self.symbols.formal, position);
            }
        });
        FamilyKey {
            arity,
            normalized_rhs,
        }
    }

    /// Identifier of the family stored under `key`, counting a hit.
    pub(super) fn lookup(&mut self, key: &FamilyKey) -> Option<usize> {
        let id = self.index.get(key).copied();
        self.hits += usize::from(id.is_some());
        id
    }

    /// Identifier the next stored family receives, which tags its generated
    /// functions.
    pub(super) fn next_id(&self) -> usize {
        self.families.len()
    }

    /// Store a newly lowered family under `key` and return its identifier.
    pub(super) fn insert(&mut self, key: FamilyKey, family: PreparedFamily) -> Result<usize> {
        let id = self.families.len();
        match self.index.entry(key) {
            Entry::Occupied(_) => {
                return Err(eyre!(
                    "internal error: a cached numerator family was lowered twice"
                ));
            }
            Entry::Vacant(entry) => {
                entry.insert(id);
            }
        }
        self.families.push(family);
        Ok(id)
    }

    pub(super) fn family(&self, id: usize) -> &PreparedFamily {
        &self.families[id]
    }
}

/// Cached families already registered in one evaluator stack.
#[derive(Default)]
pub(super) struct RegisteredFamilies(HashSet<usize>);

impl RegisteredFamilies {
    /// Append the generated functions of family `id` to `generated` unless
    /// this stack already holds them.
    pub(super) fn register(
        &mut self,
        cache: &PreparedNumeratorFamilyCache,
        id: usize,
        generated: &mut Vec<FnMapEntry>,
    ) {
        if self.0.insert(id) {
            generated.extend(cache.family(id).generated.iter().cloned());
        }
    }

    /// Record that this stack lowered family `id` itself, and so already holds
    /// its generated functions.
    pub(super) fn mark_lowered(&mut self, id: usize) {
        self.0.insert(id);
    }
}
