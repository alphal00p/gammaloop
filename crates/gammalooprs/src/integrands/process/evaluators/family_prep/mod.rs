//! Preparation of shared numerator families for one evaluator stack.
//!
//! The phases run in this order: catalog validation, cooking, color factoring,
//! family splitting, combination, reference survey, family lowering, outer
//! lowering and reachability pruning of the generated functions.

mod catalog;
mod color_factoring;
mod combination;
mod family_cache;
mod family_splitting;
mod lowering;
mod monomial_basis;

use std::collections::HashMap;
use std::collections::HashSet;
use std::sync::Arc;
use std::sync::atomic::Ordering;
use std::time::Instant;

use color_eyre::Result;
use eyre::eyre;
use idenso::CookMode;
use idenso::CookSettings;
use spenso::network::parsing::{AtomStructureExt, StrictTensorFilter};
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing::{ANTISYM, CYCLIC, SYM};
use symbolica::evaluate::InliningPolicy;
use symbolica::get_symbol;
use symbolica::prelude::*;

use crate::debug_tags;
use crate::integrands::process::ParamBuilder;
use crate::integrands::process::param_builder::NumeratorDefinition;
use crate::processes::EvaluatorSettings;

use super::compact_factors;
use super::{EvaluatorStack, NETWORK_SCALAR_ALIAS_SCOPE};

pub(super) use catalog::FamilyCatalog;
use catalog::FamilyKey;

#[cfg(test)]
pub(super) use catalog::{FamilyShadowInfo, shared_factor_families};
#[cfg(test)]
pub(super) use combination::{CombinedFamilies, combine_numerator_families};
#[cfg(test)]
pub(super) use family_cache::COMPONENT_COLLECTION_TEST_STATE;
pub(crate) use family_cache::PreparedNumeratorFamilyCache;
#[cfg(test)]
pub(super) use family_splitting::{FormalSupportFactors, factor_disconnected_tensor_families};
#[cfg(test)]
pub(super) use monomial_basis::MONOMIAL_BASIS_MAX_COMPONENT_BYTES;

/// Maximum dense open-slot component count (e.g. `coad(8)^2 * mink(4)^2 = 1024`,
/// `cof(3)^2 * coad(8) * bis(4)^2 * mink(4) = 4608`) for keeping distinct
/// non-trivial open-index numerator families unfused before componentization.
const MAX_OPEN_FAMILY_INTERFACE_COMPONENTS: usize = 4608;
/// Minimum body size in bytes for keeping distinct multi-family contractions
/// separate instead of eagerly fusing them into a single joint body.
pub(super) const OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES: usize = 512;

/// Fresh head symbols and private-index prefixes of one family preparation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FamilySymbols {
    /// Head of open-index family shadows, a Spenso tensor symbol.
    pub(super) shadow: Symbol,
    /// Head of generated scalar component functions.
    pub(super) component: Symbol,
    /// Head of generated scalar alias functions.
    pub(super) coefficient: Symbol,
    /// Head of combined joint families.
    pub(super) joint: Symbol,
    /// Head of the formal arguments of joint families.
    pub(super) joint_argument: Symbol,
    /// Head of shared component subexpression handles.
    pub(super) shared: Symbol,
    /// Head of the color-free remainders of color-factored families.
    pub(super) color_factored: Symbol,
    /// Head of disconnected or Lorentz-bridged split families.
    pub(super) split_factored: Symbol,
    /// Head of formal-support split classes, which are always inlined.
    pub(super) formal_support: Symbol,
    /// Prefix of private indices freshened by color factoring.
    pub(super) color_private_prefix: String,
    /// Prefix of private indices freshened by raw-inlined families.
    pub(super) inline_private_prefix: String,
}

impl FamilySymbols {
    /// Allocate symbols under the first unused scope.
    pub(super) fn fresh() -> Self {
        loop {
            let scope = NETWORK_SCALAR_ALIAS_SCOPE.fetch_add(1, Ordering::Relaxed);
            let names = [
                format!("gammalooprs::numerator_tensor_{scope}"),
                format!("gammalooprs::numerator_component_{scope}"),
                format!("gammalooprs::numerator_coefficient_{scope}"),
                format!("gammalooprs::numerator_joint_{scope}"),
                format!("gammalooprs::numerator_joint_argument_{scope}"),
                format!("gammalooprs::numerator_shared_{scope}"),
                format!("gammalooprs::numerator_color_factored_{scope}"),
                format!("gammalooprs::numerator_split_factored_{scope}"),
                format!("gammalooprs::numerator_formal_support_{scope}"),
            ];
            if names
                .iter()
                .all(|name| get_symbol!(name.as_str()).is_none())
            {
                return Self {
                    shadow: SPENSO_TAG.tensor_symbol(&names[0]),
                    component: symbol!(&names[1]),
                    coefficient: symbol!(&names[2]),
                    joint: symbol!(&names[3]),
                    joint_argument: symbol!(&names[4]; Scalar),
                    shared: symbol!(&names[5]),
                    color_factored: symbol!(&names[6]),
                    split_factored: symbol!(&names[7]),
                    formal_support: symbol!(&names[8]),
                    color_private_prefix: format!("gammalooprs::numerator_color_private_{scope}"),
                    inline_private_prefix: format!("gammalooprs::numerator_inline_private_{scope}"),
                };
            }
        }
    }
}

/// Positional formal variables of canonical family bodies.
///
/// Symbolica interns symbols by name, so every pool names the same symbol at a
/// position. Cache keys built by different evaluator stacks therefore agree.
#[derive(Clone, Debug, Default)]
pub(crate) struct CacheFormals {
    vars: Vec<Symbol>,
    positions: HashMap<Symbol, usize>,
}

impl CacheFormals {
    /// Pool covering every formal position of `definitions`.
    pub(super) fn for_definitions(definitions: &[Arc<NumeratorDefinition>]) -> Self {
        let mut formals = Self::default();
        formals.reserve(
            definitions
                .iter()
                .map(|definition| definition.args.len())
                .max()
                .unwrap_or(0),
        );
        formals
    }

    /// Grow the pool to at least `count` positions.
    pub(super) fn reserve(&mut self, count: usize) {
        while self.vars.len() < count {
            let position = self.vars.len();
            let name = format!("gammalooprs::numerator_cache_formal_{position}");
            let var = symbol!(&name; Scalar);
            self.positions.insert(var, position);
            self.vars.push(var);
        }
    }

    /// The first `count` variables; the pool must cover them.
    pub(super) fn vars(&self, count: usize) -> &[Symbol] {
        &self.vars[..count]
    }

    /// The variable at `position`; the pool must cover it.
    pub(super) fn var(&self, position: usize) -> Symbol {
        self.vars[position]
    }

    /// Position of `symbol` among the first `count` variables.
    pub(super) fn position(&self, symbol: Symbol, count: usize) -> Option<usize> {
        self.positions
            .get(&symbol)
            .copied()
            .filter(|&position| position < count)
    }
}

/// Read-only inputs shared by the lowering phases of one preparation.
pub(super) struct FamilyPrepContext<'a> {
    param_builder: &'a ParamBuilder,
    settings: &'a EvaluatorSettings,
    /// Scalar alias head of the outer atom preprocessing.
    alias_symbol: Symbol,
    /// Inlining policy of generated functions of ordinary families.
    inlining: InliningPolicy,
    symbols: FamilySymbols,
    /// Evaluator input keys, which shared component subexpressions never replace.
    parameter_keys: HashSet<AtomView<'a>>,
    /// Whether identical raw component bodies share one collection.
    collection_cache_enabled: bool,
    /// Largest body whose compact factors are collected.
    compact_budget: usize,
}

impl<'a> FamilyPrepContext<'a> {
    fn new(
        param_builder: &'a ParamBuilder,
        settings: &'a EvaluatorSettings,
        alias_symbol: Symbol,
        inlining: InliningPolicy,
    ) -> Self {
        let symbols = FamilySymbols::fresh();
        // Shared component subexpressions never replace an evaluator input key.
        let parameter_keys = (&param_builder.pairs)
            .into_iter()
            .flat_map(|pair| &pair.params)
            .map(|key| key.as_view())
            .collect::<HashSet<_>>();
        Self {
            param_builder,
            settings,
            alias_symbol,
            inlining,
            symbols,
            parameter_keys,
            collection_cache_enabled: family_cache::collection_cache_enabled(),
            compact_budget: compact_factors::compact_factor_collection_max_bytes(),
        }
    }
}

/// Whether a function keeps its tensor arguments visible to the tensor network,
/// unlike a scalar function such as a conditional.
fn is_structural_function(view: AtomView<'_>) -> bool {
    view.is_tensorial(StrictTensorFilter::Tagged)
        || matches!(view, AtomView::Fun(fun)
            if [*SYM, *ANTISYM, *CYCLIC].contains(&fun.get_symbol()))
}

impl EvaluatorStack {
    /// Contract each shared numerator body once, then expose only its scalar
    /// components to the evaluator. Formal branch coefficients remain arguments
    /// of both component functions and the scalar aliases they retain.
    #[cfg(test)]
    pub(super) fn preprocess_numerator_families<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        definitions: &[Arc<NumeratorDefinition>],
        settings: &EvaluatorSettings,
        alias_symbol: Symbol,
        inlining: InliningPolicy,
    ) -> Result<(Vec<AliasedAtom>, ParamBuilder)> {
        Self::preprocess_numerator_families_with_cache(
            atoms,
            param_builder,
            definitions,
            settings,
            alias_symbol,
            inlining,
            None,
        )
    }

    /// Lower the shared numerator family calls of `atoms` to scalar component
    /// functions, reusing contracted bodies of `family_cache` when supplied.
    pub(super) fn preprocess_numerator_families_with_cache<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        definitions: &[Arc<NumeratorDefinition>],
        settings: &EvaluatorSettings,
        alias_symbol: Symbol,
        inlining: InliningPolicy,
        family_cache: Option<&mut PreparedNumeratorFamilyCache>,
    ) -> Result<(Vec<AliasedAtom>, ParamBuilder)> {
        let mut builder = param_builder.clone();
        if definitions.is_empty() {
            let atoms = atoms
                .iter()
                .enumerate()
                .map(|(index, atom)| {
                    Self::preprocess_atom(atom, index, settings, alias_symbol, None)
                })
                .collect::<Result<_>>()?;
            return Ok((atoms, builder));
        }
        let family_preparation_started = Instant::now();
        let ctx = FamilyPrepContext::new(param_builder, settings, alias_symbol, inlining);
        let symbols = &ctx.symbols;
        let mut catalog = FamilyCatalog::new(definitions)?;
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let atoms = atoms
            .iter()
            .map(|atom| cooking.try_cook(atom.as_atom_view()))
            .collect::<Result<Vec<_>, _>>()?;
        // Algebraic preprocessing simplifies color inside `preprocess_tensor`
        // for lowered family bodies and across raw-inlined outer atoms, so
        // factoring color out of families first duplicates that work.
        let atoms = if settings.do_algebra {
            atoms
        } else {
            color_factoring::factor_color_from_numerator_families(
                atoms,
                &mut catalog,
                param_builder,
                symbols,
            )?
        };
        let atoms = family_splitting::factor_disconnected_tensor_families(
            atoms,
            &mut catalog,
            param_builder,
            settings.numerator_family_split,
            symbols,
        )?;
        let combination_started = Instant::now();
        let combined =
            combination::combine_numerator_families(&atoms, &catalog, param_builder, symbols)?;
        debug_tags!(#generation, #profile, #summary;
            stage = "evaluator_stack_numerator_families_combined",
            elapsed_ms = combination_started.elapsed().as_secs_f64() * 1000.0,
            supplied_families = catalog.definitions().len(),
            combined_families = combined.joints.len(),
            "Combined closed numerator tensor families"
        );
        let atoms = combined.atoms;
        for entry in combined.joints {
            let key = FamilyKey {
                head: symbols.joint,
                tags: entry.tags.clone(),
            };
            catalog.register(key, entry);
        }
        let survey = catalog.survey(&atoms, param_builder)?;
        let mut local_family_cache = PreparedNumeratorFamilyCache::default();
        let family_cache = family_cache.unwrap_or(&mut local_family_cache);
        let lowered = lowering::lower_families(
            &ctx,
            &catalog,
            &survey,
            family_cache,
            family_preparation_started,
        )?;
        let atoms = lowering::lower_outer_atoms(&ctx, &catalog, &lowered, &atoms)?;
        let generated_definitions = lowered.generated.len();
        let retained = lowering::retain_reachable_generated(symbols, lowered.generated, &atoms)?;
        debug_tags!(#generation, #profile, #summary;
            stage = "evaluator_stack_numerator_components_reachable",
            supplied_families = catalog.definitions().len(),
            referenced_families = survey.referenced.len(),
            generated_definitions,
            retained_generated_definitions = retained.len(),
            "Retained numerator functions after outer tensor contraction"
        );
        for entry in retained {
            builder
                .add_function_entry(entry)
                .map_err(|error| eyre!(error))?;
        }
        Ok((atoms, builder))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cache_formal_pools_share_interned_symbols() {
        let mut small = CacheFormals::default();
        small.reserve(3);
        let mut large = CacheFormals::default();
        large.reserve(5);
        assert_eq!(small.var(2), large.var(2));
        assert_eq!(large.position(large.var(4), 5), Some(4));
        assert_eq!(large.position(large.var(4), 3), None);
    }
}
