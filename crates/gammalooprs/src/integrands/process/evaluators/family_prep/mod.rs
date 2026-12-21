//! Preparation of shared numerator families for one evaluator stack.
//!
//! The phases run in this order: catalog validation, cooking, combination,
//! reference survey, family lowering, outer lowering and reachability pruning of
//! the generated functions. Families whose open interface survives combination
//! are first color factored and split, then combined again.

mod catalog;
mod color_factoring;
mod combination;
mod family_cache;
mod family_splitting;
mod lowering;
mod monomial_basis;

use std::borrow::Cow;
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
use crate::processes::NumeratorFamilySplit;

use super::compact_factors;
use super::{EvaluatorStack, NETWORK_SCALAR_ALIAS_SCOPE};

pub(super) use catalog::FamilyCatalog;
use catalog::FamilyKey;

#[cfg(test)]
pub(super) use catalog::{FamilyShadowInfo, shared_factor_families};
#[cfg(test)]
pub(super) use combination::combine_numerator_families;
pub(super) use combination::{CombinedFamilies, OversizedOpenSums};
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

/// Combine the family products of `atoms`, factoring color out of and splitting
/// only the families whose open interface survives combination.
///
/// Both rewrites shrink the open interfaces that are contracted in the outer
/// network. A family that combination closes in a joint body has none there:
/// rewriting it first only multiplies the calls and joint bodies to prepare, and
/// can leave its parts open in the outer network. A combination of the supplied
/// families therefore selects the families to rewrite, and is kept when nothing
/// is rewritten.
///
/// This selection keeps a long product of open sums factored even if its families
/// have oversized interfaces. Expanding it would close them, at the cost of one
/// joint call per pair of calls, and hide them from the rewrite whose smaller
/// parts can stay factored. Sums that remain oversized are expanded by the final
/// combination.
///
/// Formal-support splitting is requested to keep classes of closed
/// families apart, so it applies to every family before combination.
fn combine_after_rewriting_open_families(
    atoms: &[Atom],
    catalog: &mut FamilyCatalog,
    ctx: &FamilyPrepContext<'_>,
) -> Result<CombinedFamilies> {
    let FamilyPrepContext {
        param_builder,
        settings,
        symbols,
        ..
    } = ctx;
    let started = Instant::now();
    let supplied_families = catalog.definitions().len();
    let (supplied, mut candidates) = match settings.numerator_family_split {
        NumeratorFamilySplit::InterfaceSize => {
            let combined = combination::combine_numerator_families(
                atoms,
                catalog,
                param_builder,
                symbols,
                OversizedOpenSums::KeepFactored,
            )?;
            let open_families = catalog.called_open_families(&combined.atoms);
            (Some(combined), open_families)
        }
        NumeratorFamilySplit::FormalSupport => (None, (0..supplied_families).collect()),
    };
    let candidate_families = candidates.len();
    // Algebraic preprocessing simplifies color inside `preprocess_tensor` for
    // lowered family bodies and across raw-inlined outer atoms, so factoring
    // color out of families first duplicates that work.
    let factored = if settings.do_algebra {
        Cow::Borrowed(atoms)
    } else {
        color_factoring::factor_color_from_numerator_families(
            atoms,
            catalog,
            &candidates,
            param_builder,
            symbols,
        )?
    };
    candidates.extend(supplied_families..catalog.definitions().len());
    let split = family_splitting::factor_disconnected_tensor_families(
        &factored,
        catalog,
        &candidates,
        param_builder,
        settings.numerator_family_split,
        symbols,
    )?;
    let kept_oversized_sums = supplied
        .as_ref()
        .is_some_and(|combined| combined.kept_oversized_sums);
    let unchanged = matches!((&factored, &split), (Cow::Borrowed(_), Cow::Borrowed(_)));
    let combined = match supplied {
        Some(combined) if unchanged && !kept_oversized_sums => combined,
        _ => combination::combine_numerator_families(
            &split,
            catalog,
            param_builder,
            symbols,
            OversizedOpenSums::Expand,
        )?,
    };
    debug_tags!(#generation, #profile, #summary;
        stage = "evaluator_stack_numerator_families_combined",
        elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
        supplied_families,
        candidate_families,
        kept_oversized_sums,
        total_families = catalog.definitions().len(),
        combined_families = combined.joints.len(),
        "Combined closed numerator tensor families"
    );
    Ok(combined)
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
        let combined = combine_after_rewriting_open_families(&atoms, &mut catalog, &ctx)?;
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
    use std::ops::Range;
    use std::slice;

    use idenso::representations::Bispinor;
    use spenso::algebra::complex::Complex;
    use spenso::network::library::symbolic::ETS;
    use spenso::structure::representation::RepName;
    use spenso::structure::slot::IsAbstractSlot;

    use crate::initialisation;
    use crate::integrands::process::param_builder::FnMapEntry;
    use crate::numerator::aind::Aind;
    use crate::utils::F;
    use crate::utils::hyperdual_utils::DualOrNot;

    use super::super::{GenericEvaluator, GenericEvaluatorFloat};
    use super::*;

    /// Family `tag` with body `delta(a, b) g(mu, nu) (s + padding)`, whose open
    /// interface has 1024 components.
    fn open_family(head: Symbol, tag: usize, padding: &Atom) -> Arc<NumeratorDefinition> {
        let formal = Atom::var(symbol!("family_prep_test::s"));
        let color = function!(
            ETS.metric,
            parse_lit!(spenso::coad(8, 1)),
            parse_lit!(spenso::coad(8, 2))
        );
        let lorentz = function!(
            ETS.metric,
            parse_lit!(spenso::mink(4, 1)),
            parse_lit!(spenso::mink(4, 2))
        );
        Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(head, tag, &formal),
                rhs: color * lorentz * (&formal + padding),
                tags: vec![Atom::num(tag)],
                args: vec![Indeterminate::try_from(formal).unwrap()],
            })
            .unwrap(),
        )
    }

    #[test]
    fn only_families_left_open_by_combination_are_factored_and_split() {
        initialisation::test_initialise().unwrap();
        let head = symbol!("family_prep_test::open_family");
        let x = Atom::var(symbol!("family_prep_test::x"));
        let padding = Atom::sum((1i64..=80).map(|power| x.pow(power)).collect::<Vec<_>>());
        assert!(padding.as_view().get_byte_size() >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES);
        let definitions = [
            open_family(head, 0, &padding),
            open_family(head, 1, &(&padding + 1)),
        ];
        let sum = |tag: usize| function!(head, tag, 1) + function!(head, tag, 2);
        // One product closes in a joint body; a product of open sums stays factored.
        let closed = function!(head, 0, 1) * function!(head, 1, 2);
        let open = sum(0) * sum(1);
        let builder = ParamBuilder::new_empty();
        for do_algebra in [false, true] {
            let settings = EvaluatorSettings {
                do_algebra,
                ..EvaluatorSettings::default()
            };
            let ctx = FamilyPrepContext::new(
                &builder,
                &settings,
                symbol!("family_prep_test::alias"),
                InliningPolicy::Always,
            );
            let combine = |root: &Atom| {
                let mut catalog = FamilyCatalog::new(&definitions).unwrap();
                let combined = combine_after_rewriting_open_families(
                    slice::from_ref(root),
                    &mut catalog,
                    &ctx,
                )
                .unwrap();
                (combined, catalog.definitions().len())
            };

            let (combined, families) = combine(&closed);
            assert_eq!(families, definitions.len());
            assert_eq!(combined.joints.len(), 1);
            assert!(!combined.atoms[0].contains_symbol(head));

            let (combined, families) = combine(&open);
            assert!(families > definitions.len());
            assert!(!combined.atoms[0].contains_symbol(head));
        }
    }

    /// Families whose bodies pair the bispinor ports 1 to 8 in two terms of
    /// each block. Every block of ports is one factor of the body.
    fn paired_bispinor_families(
        head: Symbol,
        blocks: &[Range<i64>],
    ) -> [Arc<NumeratorDefinition>; 2] {
        let x = Atom::var(symbol!("family_prep_test::pair_x"));
        let formals = (0..blocks.len())
            .map(|block| Atom::var(symbol!(&format!("family_prep_test::pair_s{block}"))))
            .collect::<Vec<_>>();
        let bis = Bispinor {}.new_rep(4);
        let metric = |a: i64, b: i64| {
            let [a, b] = [a, b].map(|index| bis.slot::<Aind, _>(index as usize).to_atom());
            function!(ETS.metric, a, b)
        };
        [0, 1].map(|tag| {
            let rhs = Atom::product(blocks.iter().zip(&formals).map(|(ports, formal)| {
                let padding = Atom::sum((1i64..=80).map(|power| x.pow(power) * (power + tag)));
                let neighbours = Atom::product(ports.clone().step_by(2).map(|a| metric(a, a + 1)));
                let crossed = Atom::product(
                    ports
                        .clone()
                        .step_by(4)
                        .flat_map(|a| [metric(a, a + 2), metric(a + 1, a + 3)]),
                );
                neighbours * (formal + padding) + crossed * formal
            }));
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: FunctionBuilder::new(head)
                        .add_arg(tag)
                        .add_args(&formals)
                        .finish(),
                    rhs,
                    tags: vec![Atom::num(tag)],
                    args: formals
                        .iter()
                        .cloned()
                        .map(|formal| Indeterminate::try_from(formal).unwrap())
                        .collect(),
                })
                .unwrap(),
            )
        })
    }

    /// Rewrite and combine the families called by `root`.
    fn combine_root(
        definitions: &[Arc<NumeratorDefinition>],
        root: Atom,
        do_algebra: bool,
    ) -> (CombinedFamilies, FamilyCatalog) {
        let builder = ParamBuilder::new_empty();
        let settings = EvaluatorSettings {
            do_algebra,
            ..EvaluatorSettings::default()
        };
        let ctx = FamilyPrepContext::new(
            &builder,
            &settings,
            symbol!("family_prep_test::alias"),
            InliningPolicy::Always,
        );
        let mut catalog = FamilyCatalog::new(definitions).unwrap();
        let combined = combine_after_rewriting_open_families(&[root], &mut catalog, &ctx).unwrap();
        (combined, catalog)
    }

    #[test]
    fn contracted_sums_of_oversized_families_are_split_before_they_expand() {
        initialisation::test_initialise().unwrap();
        // Two disconnected blocks of 4^4 = 256 components each: contracted sums
        // of 128 calls would expand into 128^2 joint calls.
        const CALLS: i64 = 128;
        let head = symbol!("family_prep_test::split_oversized_family");
        let definitions = paired_bispinor_families(head, &[1..5, 5..9]);
        for definition in &definitions {
            assert_eq!(
                catalog::open_interface_component_count(&definition.rhs),
                Some(1 << 16)
            );
        }
        let sum =
            |tag: i64| Atom::sum((0..CALLS).map(|call| function!(head, tag, call, call + tag + 1)));
        for do_algebra in [false, true] {
            let (combined, catalog) = combine_root(&definitions, sum(0) * sum(1), do_algebra);
            assert!(combined.joints.is_empty());
            assert!(!combined.atoms[0].contains_symbol(head));
            let AtomView::Mul(product) = combined.atoms[0].as_view() else {
                panic!("the contracted sums stay factored")
            };
            assert_eq!(product.get_nargs(), 2);
            for factor in product {
                let AtomView::Add(sum) = factor else {
                    panic!("each factor is a sum over the calls of one family")
                };
                assert_eq!(sum.get_nargs(), CALLS as usize);
            }
            let survey = catalog
                .survey(&combined.atoms, &ParamBuilder::new_empty())
                .unwrap();
            // Every original call becomes one call per block.
            assert_eq!(survey.call_sites.len(), 4);
            assert!(
                survey
                    .call_sites
                    .values()
                    .all(|&sites| sites == CALLS as usize)
            );
        }

        // Short sums close in joint bodies without a large expansion.
        let sum = |tag: i64| function!(head, tag, 1, 2) + function!(head, tag, 3, 4);
        let (combined, catalog) = combine_root(&definitions, sum(0) * sum(1), true);
        assert_eq!(catalog.definitions().len(), definitions.len());
        assert_eq!(combined.joints.len(), 1);
        assert!(!combined.atoms[0].contains_symbol(head));

        // Families that cannot be split are expanded in the end, instead of
        // reaching the outer network with their oversized interfaces.
        let head = symbol!("family_prep_test::connected_oversized_family");
        let definitions = paired_bispinor_families(head, slice::from_ref(&(1..9)));
        let sum = |tag: i64| Atom::sum((0..17i64).map(|call| function!(head, tag, call)));
        let (combined, catalog) = combine_root(&definitions, sum(0) * sum(1), true);
        assert_eq!(catalog.definitions().len(), definitions.len());
        assert_eq!(combined.joints.len(), 1);
        assert!(!combined.atoms[0].contains_symbol(head));
    }

    #[test]
    fn nested_sums_of_oversized_families_are_split_before_they_expand() {
        initialisation::test_initialise().unwrap();
        // Each factor `F0 + x (F1 + ... + F127)` has two immediate summands, but
        // expanding the product would give 128^2 joint calls.
        const CALLS: i64 = 128;
        let head = symbol!("family_prep_test::nested_oversized_family");
        let definitions = paired_bispinor_families(head, &[1..5, 5..9]);
        let weights =
            ["x", "y"].map(|name| Atom::var(symbol!(&format!("family_prep_test::nested_{name}"))));
        let call = |tag: i64, call: i64| function!(head, tag, call, call + tag + 1);
        let sum = |tag: i64| {
            call(tag, 0) + &weights[tag as usize] * Atom::sum((1..CALLS).map(|i| call(tag, i)))
        };
        for do_algebra in [false, true] {
            let (combined, catalog) = combine_root(&definitions, sum(0) * sum(1), do_algebra);
            assert!(combined.joints.is_empty());
            assert!(!combined.atoms[0].contains_symbol(head));
            let AtomView::Mul(product) = combined.atoms[0].as_view() else {
                panic!("the contracted sums stay factored")
            };
            assert_eq!(product.get_nargs(), 2);
            for factor in product {
                let AtomView::Add(sum) = factor else {
                    panic!("each factor is a sum over the calls of one family")
                };
                assert_eq!(sum.get_nargs(), 2);
            }
            let survey = catalog
                .survey(&combined.atoms, &ParamBuilder::new_empty())
                .unwrap();
            assert_eq!(survey.call_sites.len(), 4);
            assert!(
                survey
                    .call_sites
                    .values()
                    .all(|&sites| sites == CALLS as usize)
            );
        }

        // Sums that the collector keeps opaque do not count as expanded terms:
        // neither a scalar weight nor a closed sum over family calls.
        let scalar = Atom::sum((1..=CALLS * 4).map(|power| weights[0].pow(power)));
        let closed = Atom::sum((0..CALLS * 4).map(|i| call(0, i) * call(1, i)));
        for opaque in [scalar, closed] {
            let short = |tag: i64| call(tag, 0) + &opaque * call(tag, 1);
            let (combined, catalog) = combine_root(&definitions, short(0) * short(1), true);
            assert_eq!(catalog.definitions().len(), definitions.len());
            assert!(!combined.kept_oversized_sums);
            assert_eq!(combined.joints.len(), 1);
            assert!(!combined.atoms[0].contains_symbol(head));
        }
    }

    #[test]
    fn contracted_sums_of_oversized_families_preserve_values() {
        initialisation::test_initialise().unwrap();
        let head = symbol!("family_prep_test::oversized_value_family");
        let definitions = paired_bispinor_families(head, &[1..5, 5..9]);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [Atom::var(symbol!("family_prep_test::pair_x"))]
            .into_iter()
            .collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let x = 0.5f64;
        let padding = [0, 1].map(|tag| {
            (1..=80)
                .map(|power| x.powi(power) * f64::from(power + tag))
                .sum::<f64>()
        });
        // The neighbouring and crossed pairings of four ports contract to
        // 4^2 with themselves and to 4 with each other.
        let block = |s: f64, t: f64| {
            let (u, v) = (s + padding[0], t + padding[1]);
            16.0 * (u * v + s * t) + 4.0 * (u * t + s * v)
        };
        // Two calls per sum are expanded; 17 calls keep the sums factored, also
        // if all but the first are nested in a weighted sum.
        for (calls, nested) in [(2, false), (17, false), (17, true)] {
            let sum = |tag: i32| {
                let call = |call: i32| function!(head, tag, call, call + tag + 1);
                let rest = Atom::sum((1..calls).map(call));
                call(0)
                    + if nested {
                        rest * symbol!("family_prep_test::pair_x")
                    } else {
                        rest
                    }
            };
            let weight = |call: i32| if nested && call > 0 { x } else { 1.0 };
            let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
                &[sum(0) * sum(1)],
                &builder,
                &definitions,
                &settings,
                symbol!("family_prep_test::oversized_value_alias"),
                InliningPolicy::Always,
            )
            .unwrap();
            let mut evaluator = GenericEvaluator::new_from_builder(
                atoms,
                &prepared,
                None,
                settings.optimization_settings(),
                &settings,
            )
            .unwrap();
            let values =
                <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[Complex::new_re(
                    F(x),
                )]);
            let [DualOrNot::NonDual(actual)] = values.as_slice() else {
                panic!("expected one scalar result")
            };
            let expected = (0..calls)
                .flat_map(|a| (0..calls).map(move |b| (a, b)))
                .map(|(a, b)| {
                    let weight = weight(a) * weight(b);
                    let (a, b) = (f64::from(a), f64::from(b));
                    weight * block(a, b) * block(a + 1.0, b + 2.0)
                })
                .sum::<f64>();
            assert!(
                (actual.re.0 - expected).abs() <= 1e-12 * expected,
                "calls={calls}, nested={nested}, actual={}, expected={expected}",
                actual.re.0
            );
        }
    }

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
