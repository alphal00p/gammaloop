//! Combination of shared tensor family products into closed joint families.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use color_eyre::Result;
use eyre::eyre;
use idenso::IndexTooling;
use idenso::tensor::SymbolicTensor;
use spenso::network::parsing::{AtomStructureExt, StrictTensorFilter};
use spenso::shadowing::Collectable;
use spenso::structure::representation::LibraryRep;
use spenso::structure::slot::{IsAbstractSlot, Slot};
use spenso::structure::{IndexedStructure, OrderedStructure, ScalarStructure};
use symbolica::evaluate::InliningPolicy;
use symbolica::prelude::*;

use crate::cff::expression::OrientationID;
use crate::integrands::process::ParamBuilder;
use crate::integrands::process::param_builder::{FnMapEntry, NumeratorDefinition};
use crate::numerator::aind::Aind;
use crate::utils::GS;

use super::catalog::{FamilyCatalog, PrivateIndexAllocator};
use super::{
    FamilySymbols, MAX_OPEN_FAMILY_INTERFACE_COMPONENTS, OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES,
    is_structural_function,
};

/// Largest number of joint calls into which a product of open sums over families
/// with oversized interfaces is expanded without first trying to split them.
///
/// Expansion closes such families in joint bodies, which avoids contracting
/// their components in the outer network, but the evaluator grows with the
/// product of the expanded sum lengths. For two families of two disconnected
/// 256-component blocks each, expanding sums of 16 calls takes less time than
/// contracting their split parts, sums of 64 calls take three to five times as
/// long, and sums of 128 calls fifteen times as long.
const MAX_EXPANDED_OVERSIZED_SUM_CALLS: usize = 256;

/// Outer atoms over joint family calls, and the joint families they call.
pub(crate) struct CombinedFamilies {
    pub(crate) atoms: Vec<Atom>,
    /// New joint families, numbered by their single tag in emission order.
    pub(crate) joints: Vec<Arc<NumeratorDefinition>>,
    /// Whether [`OversizedOpenSums::KeepFactored`] left a product of sums
    /// factored that [`OversizedOpenSums::Expand`] would have expanded.
    pub(crate) kept_oversized_sums: bool,
}

/// Treatment of products of open family sums that call a family whose interface
/// exceeds [`MAX_OPEN_FAMILY_INTERFACE_COMPONENTS`].
///
/// Only sums that call a family with a body of at least
/// [`OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES`] can stay factored; sums over smaller
/// bodies are always expanded. Products of sums that qualify stay factored
/// whenever all their families have smaller interfaces.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum OversizedOpenSums {
    /// Expand them into the Cartesian set of closed joint calls.
    Expand,
    /// Keep them factored if they would expand into more than
    /// [`MAX_EXPANDED_OVERSIZED_SUM_CALLS`] joint calls, so that their families
    /// can first be split into parts small enough to stay factored.
    KeepFactored,
}

/// One family call inside a product joined into a joint family.
struct FamilyCallOccurrence {
    family: usize,
    /// Physical arguments of the call, passed on to the joint call.
    arguments: Vec<Atom>,
    /// Position of the call in the literal traversal of the product.
    literal_position: usize,
}

/// Number of terms into which collecting family calls expands `view`, before
/// equal terms merge. Only sums selected by `expands` are distributed.
///
/// Counts never shrink towards the root, so counting stops at the first count
/// above `limit`. The result is then a lower bound that also exceeds `limit`.
fn expanded_term_count(
    view: AtomView<'_>,
    limit: usize,
    expands: &impl Fn(AtomView<'_>) -> bool,
) -> usize {
    match view {
        AtomView::Mul(product) => {
            let mut count = 1usize;
            for factor in product {
                count = count.saturating_mul(expanded_term_count(factor, limit, expands));
                if count > limit {
                    break;
                }
            }
            count
        }
        AtomView::Add(sum) if expands(view) => {
            let mut count = 0usize;
            for term in sum {
                count = count.saturating_add(expanded_term_count(term, limit, expands));
                if count > limit {
                    break;
                }
            }
            count
        }
        _ => 1,
    }
}

/// Close products of shared tensor bodies before enumerating their components.
/// Each joint body keeps fresh formals per call occurrence and is reused across
/// physical argument rows. Only residue sums over opaque calls are collected;
/// scalar weights and factorized numerator sums retain their boundaries.
pub(crate) fn combine_numerator_families(
    atoms: &[Atom],
    catalog: &FamilyCatalog,
    param_builder: &ParamBuilder,
    symbols: &FamilySymbols,
    oversized_sums: OversizedOpenSums,
) -> Result<CombinedFamilies> {
    let joint_symbol = symbols.joint;
    let argument_symbol = symbols.joint_argument;
    let shadow_symbol = symbols.shadow;
    let definitions = catalog.definitions();
    // Renaming a formal hidden inside a parameter alias would lose its
    // lexical binding. Leave those families at the existing open interface.
    let interfaces = definitions
        .iter()
        .map(|definition| {
            let captured = definition.args.iter().any(|formal| {
                let formal = Atom::from(formal.clone());
                param_builder
                    .reps
                    .iter()
                    .any(|entry| entry.rhs.contains(&formal))
            });
            // Strict admission gives every retained external axis an index,
            // including a zero body. Keep the declared logical order here.
            let slots = definition
                .rhs
                .structure()
                .logical_slots()
                .into_iter()
                .map(|slot| slot.to_atom())
                .collect::<Vec<_>>();
            let mut parameterized_slot = slots.iter().any(|slot| {
                definition
                    .args
                    .iter()
                    .any(|formal| slot.contains(Atom::from(formal.clone())))
            });
            definition.rhs.expression().visitor(&mut |part| {
                if Slot::<LibraryRep, Aind>::try_from(part).is_ok() {
                    parameterized_slot |= definition
                        .args
                        .iter()
                        .any(|formal| part.contains(Atom::from(formal.clone())));
                }
                !parameterized_slot
            });
            // Row-dependent ports must be bound before contracting families.
            // Joint formals describe scalar energies, not tensor interfaces.
            if captured || parameterized_slot {
                return None;
            }
            Some(slots)
        })
        .collect::<Vec<_>>();
    let open_interface_components = definitions
        .iter()
        .map(|definition| {
            definition
                .rhs
                .structure()
                .logical_slots()
                .into_iter()
                .try_fold(1usize, |product, slot| {
                    usize::try_from(slot.dim())
                        .ok()
                        .and_then(|dim| product.checked_mul(dim))
                })
        })
        .collect::<Vec<_>>();
    let family_call = |view: AtomView<'_>| {
        let AtomView::Fun(call) = view else {
            return None;
        };
        let family = catalog.lookup(call)?;
        let tag_count = catalog.tag_count(call.get_symbol())?;
        (interfaces[family].is_some()
            && call.get_nargs() == tag_count + definitions[family].args.len())
        .then(|| (family, catalog.call_args(call)))
    };
    let has_family = |view: AtomView<'_>| catalog.heads().any(|head| view.contains_symbol(head));
    // Infer closure from small interface shadows, never by copying a body
    // into every physical residue row. Functions keep their argument scope.
    let dangling = |view: AtomView<'_>| {
        let mut valid = true;
        let shadow = view.replace_map(|part, _, out| {
            if let Some((family, _)) = family_call(part) {
                **out = FunctionBuilder::new(shadow_symbol)
                    .add_arg(family)
                    .add_args(interfaces[family].as_ref().unwrap())
                    .finish();
            } else if matches!(part, AtomView::Fun(_) | AtomView::Pow(_))
                && !is_structural_function(part)
            {
                valid &= !has_family(part);
                out.set_from_view(&part);
            }
        });
        valid.then(|| shadow.list_dangling::<Aind>().ok()).flatten()
    };
    let mut private_indices = PrivateIndexAllocator::new(argument_symbol.get_name());
    let mut combined = Vec::<Arc<NumeratorDefinition>>::new();
    let mut cached = HashMap::<Atom, Option<usize>>::new();
    let mut combination_error = None;
    let mut join = |core: AtomView<'_>| -> Atom {
        let mut calls = Vec::new();
        core.visitor(&mut |part| {
            if let Some((family, arguments)) = family_call(part) {
                calls.push(FamilyCallOccurrence {
                    family,
                    arguments,
                    literal_position: calls.len(),
                });
                false
            } else {
                !matches!(part, AtomView::Fun(_) | AtomView::Pow(_)) || is_structural_function(part)
            }
        });
        if calls.is_empty() {
            return core.to_owned();
        }
        // Physical arguments can reorder a commutative product. Bind in
        // family order, while retaining each occurrence's literal context.
        calls.sort_by_key(|call| call.family);
        let mut positions = vec![0; calls.len()];
        for (position, call) in calls.iter().enumerate() {
            positions[call.literal_position] = position;
        }
        let mut occurrence = 0;
        let skeleton = core.replace_map(|part, _, out| {
            if let Some((family, _)) = family_call(part) {
                **out = function!(joint_symbol, family, positions[occurrence]);
                occurrence += 1;
            } else if matches!(part, AtomView::Fun(_) | AtomView::Pow(_))
                && !is_structural_function(part)
            {
                out.set_from_view(&part);
            }
        });
        let index = *cached.entry(skeleton.clone()).or_insert_with(|| {
            // Do not materialize disconnected open outer products: a joint
            // body must remove the entire finite component interface.
            if !dangling(core).is_some_and(|slots| slots.is_empty()) {
                return None;
            }
            // Keep exactly one oversized tensor network (e.g. a disjoint wood
            // cograph `resnum`) separate from distinct non-trivial bounded
            // families, so it can be raw-inlined into the outer Spenso
            // contraction alongside them instead of being expanded into joint
            // bodies. Also keep deliberately split `FormalSupport` classes
            // separate so combination does not undo the split and drop their
            // projected-call savings or forced inlining. Other products of
            // bounded families alone are fused: leaving them separate moves
            // every contraction of their open components into the outer atoms,
            // which grows by the number of products.
            let distinct_families = calls
                .windows(2)
                .any(|pair| pair[0].family != pair[1].family);
            let has_nontrivial_body = calls.iter().any(|call| {
                definitions[call.family]
                    .rhs
                    .expression()
                    .as_view()
                    .get_byte_size()
                    >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES
            });
            let has_formal_support_class = calls.iter().any(|call| {
                definitions[call.family]
                    .lhs
                    .as_fun_view()
                    .is_some_and(|head| head.get_symbol() == symbols.formal_support)
            });
            let mut bounded_count = 0usize;
            let mut oversized_inlinable_count = 0usize;
            let mut oversized_non_inlinable = false;
            for &FamilyCallOccurrence { family, .. } in &calls {
                if open_interface_components[family]
                    .is_some_and(|components| components <= MAX_OPEN_FAMILY_INTERFACE_COMPONENTS)
                {
                    bounded_count += 1;
                } else if interfaces[family].is_some()
                    && definitions[family]
                        .rhs
                        .expression()
                        .validate_chain_like_nesting()
                        .is_ok()
                {
                    oversized_inlinable_count += 1;
                } else {
                    oversized_non_inlinable = true;
                }
            }
            let interfaces_allow_separate = !oversized_non_inlinable
                && bounded_count > 0
                && (oversized_inlinable_count == 1
                    || (oversized_inlinable_count == 0 && has_formal_support_class));
            if distinct_families && has_nontrivial_body && interfaces_allow_separate {
                return None;
            }
            let index = combined.len();
            let mut formals = Vec::new();
            let mut bodies = Vec::new();
            for (occurrence, &FamilyCallOccurrence { family, .. }) in calls.iter().enumerate() {
                let definition = &definitions[family];
                let arguments = (0..definition.args.len())
                    .map(|position| function!(argument_symbol, index, occurrence, position))
                    .collect::<Vec<_>>();
                // Each occurrence owns private contractions; only its free
                // ports can connect it to other factors in this template.
                let interface = interfaces[family].as_ref().unwrap();
                let body = private_indices.freshen(definition.rhs.expression(), interface);
                bodies.push(
                    body.replace_multiple(
                        definition
                            .args
                            .iter()
                            .cloned()
                            .map(Atom::from)
                            .zip(&arguments)
                            .map(|(formal, argument)| {
                                Replacement::new(formal.to_pattern(), argument.clone())
                            }),
                    ),
                );
                formals.extend(arguments);
            }
            let rhs = skeleton.replace_map(|part, _, out| {
                if let AtomView::Fun(call) = part
                    && call.get_symbol() == joint_symbol
                {
                    let position = usize::try_from(call.iter().nth(1).unwrap()).unwrap();
                    **out = bodies[position].clone();
                }
            });
            // A body may already own a chain/trace binder. Inserting that
            // body inside another binder would change the shared in/out scope;
            // leave such calls at their existing tensor interface instead.
            if rhs.validate_chain_like_nesting().is_err() {
                return None;
            }
            // The endpoint plan above established a closed joint body;
            // its private index allocation cannot create a free port.
            let rhs = match SymbolicTensor::from_produced_indexed_parts(
                rhs,
                IndexedStructure::identity(OrderedStructure::scalar_structure()),
            ) {
                Ok(tensor) => tensor,
                Err(error) => {
                    combination_error = Some(error);
                    return None;
                }
            };
            combined.push(Arc::new(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: FunctionBuilder::new(joint_symbol)
                    .add_arg(index)
                    .add_args(&formals)
                    .finish(),
                rhs,
                args: formals
                    .into_iter()
                    .map(|arg| Indeterminate::try_from(arg).unwrap())
                    .collect(),
                tags: vec![Atom::num(index)],
            }));
            Some(index)
        });
        match index {
            Some(index) => FunctionBuilder::new(joint_symbol)
                .add_arg(index)
                .add_args(calls.into_iter().flat_map(|call| call.arguments))
                .finish(),
            None => core.to_owned(),
        }
    };
    let has_open_slots = |part: AtomView<'_>| dangling(part).is_some_and(|slots| !slots.is_empty());
    let is_oversized = |family: usize| {
        open_interface_components[family]
            .is_none_or(|components| components > MAX_OPEN_FAMILY_INTERFACE_COMPONENTS)
    };
    let calls_oversized_family = |part: AtomView<'_>| {
        let mut oversized = false;
        part.visitor(&mut |view| {
            oversized |= family_call(view).is_some_and(|(family, _)| is_oversized(family));
            !oversized
        });
        oversized
    };
    let is_nontrivial_sum = |part: AtomView<'_>| -> bool {
        let mut has_nontrivial = false;
        let mut all_combinable = true;
        part.visitor(&mut |view| {
            if !all_combinable {
                return false;
            }
            if let Some((family, _)) = family_call(view) {
                has_nontrivial |= definitions[family]
                    .rhs
                    .expression()
                    .as_view()
                    .get_byte_size()
                    >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES;
                return false;
            }
            if let AtomView::Fun(fun) = view
                && catalog.is_family_head(fun.get_symbol())
            {
                all_combinable = false;
                return false;
            }
            !matches!(view, AtomView::Fun(_) | AtomView::Pow(_)) || is_structural_function(view)
        });
        all_combinable && has_nontrivial
    };
    let mut kept_oversized_sums = false;
    // Expanding a product of several bounded open family sums multiplies their
    // terms into a Cartesian set of joint calls. Keeping such factored sums
    // opaque contracts each family once instead. A single sum in a product
    // expands linearly, so it is collected into closed joint bodies, which
    // avoids contracting its open components in the outer network.
    let mut collect_factored_open_sums = |root: AtomView<'_>| {
        let mut sums = HashSet::new();
        root.visitor(&mut |part| {
            if matches!(part, AtomView::Fun(_) | AtomView::Pow(_)) {
                return false;
            }
            if let AtomView::Mul(product) = part {
                // Most products of a CFF root have at most one family sum. Each
                // check walks the whole sum and inferring its open slots also
                // shadows its calls, so order them by cost and stop early.
                let mut open_sums = product
                    .iter()
                    .filter(|&factor| matches!(factor, AtomView::Add(_)) && has_family(factor))
                    .collect::<Vec<_>>();
                let checks: [&dyn Fn(AtomView<'_>) -> bool; 2] =
                    [&is_nontrivial_sum, &has_open_slots];
                for check in checks {
                    if open_sums.len() > 1 {
                        open_sums.retain(|&factor| check(factor));
                    }
                }
                if open_sums.len() > 1
                    && open_sums
                        .iter()
                        .any(|&factor| calls_oversized_family(factor))
                {
                    // The collector distributes nested open sums as well, but
                    // not closed or family-free ones. Nested products that stay
                    // factored are still counted in full, since expanding the
                    // sum around them would repeat all their calls.
                    if oversized_sums == OversizedOpenSums::KeepFactored
                        && expanded_term_count(part, MAX_EXPANDED_OVERSIZED_SUM_CALLS, &|sum| {
                            has_family(sum) && has_open_slots(sum)
                        }) > MAX_EXPANDED_OVERSIZED_SUM_CALLS
                    {
                        kept_oversized_sums = true;
                    } else {
                        open_sums.retain(|&factor| !calls_oversized_family(factor));
                    }
                }
                if open_sums.len() > 1 {
                    sums.extend(open_sums.into_iter().map(|factor| factor.to_owned()));
                }
            }
            true
        });
        sums
    };
    let mut prepare_scope = |root: AtomView<'_>| {
        // Collect only the explicit sum over family calls. Complete tensor
        // numerator sums and factored bounded non-trivial open-index family
        // sums stay opaque (preserving factored disjoint-wood products), as do
        // independent scalar sums and all function/power scopes.
        let factored_open_sums = collect_factored_open_sums(root);
        let collected = root.collect_with_map(|part| match part {
            AtomView::Fun(_) | AtomView::Pow(_) => true,
            AtomView::Add(_) => {
                !has_family(part)
                    || (part != root
                        && (!has_open_slots(part)
                            || (!factored_open_sums.is_empty()
                                && factored_open_sums.contains(&part.to_owned()))))
            }
            _ => false,
        });
        collected
            .into_inner()
            .map_collects(|wrapped, _, out| {
                let core = wrapped.as_fun_view().unwrap().iter().next().unwrap();
                let factors = match core {
                    AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                    _ => vec![core],
                };
                let mut open = Vec::new();
                let mut remaining = Vec::new();
                for factor in factors {
                    let mut eligible = !matches!(factor, AtomView::Pow(_))
                        && (family_call(factor).is_some()
                            || factor.is_tensorial(StrictTensorFilter::Tagged));
                    factor.visitor(&mut |part| {
                        eligible &= match part {
                            AtomView::Pow(power) => {
                                i64::try_from(power.get_base_exp().1)
                                    .is_ok_and(|exponent| exponent >= 0)
                                    && !has_family(part)
                            }
                            AtomView::Fun(fun) => {
                                ![
                                    OrientationID::symbol(),
                                    GS.theta,
                                    GS.orientation_delta,
                                    Symbol::IF,
                                ]
                                .contains(&fun.get_symbol())
                                    && (!catalog.is_family_head(fun.get_symbol())
                                        || family_call(part).is_some())
                            }
                            _ => true,
                        };
                        eligible && family_call(part).is_none()
                    });
                    // Keep an already closed family sum separate from
                    // the surrounding tensor contractions.
                    eligible &= !matches!(factor, AtomView::Add(_)) || !has_family(factor);
                    if !eligible {
                        remaining.push(factor.to_owned());
                    } else if dangling(factor).is_some_and(|slots| slots.is_empty()) {
                        remaining.push(if family_call(factor).is_some() {
                            factor.to_owned()
                        } else {
                            join(factor)
                        });
                    } else {
                        open.push(factor);
                    }
                }
                if !open.is_empty() {
                    remaining.push(join(Atom::product(open).as_view()));
                }
                **out = Atom::product(remaining);
            })
            .unwrap_collect()
    };
    let atoms = atoms
        .iter()
        .map(|atom| {
            let root = atom.as_view();
            let mut scopes = vec![root.to_owned()];
            root.visitor(&mut |part| {
                if matches!(part, AtomView::Fun(_) | AtomView::Pow(_)) {
                    return false;
                }
                if part != root
                    && matches!(part, AtomView::Add(_))
                    && has_family(part)
                    && dangling(part).is_some_and(|slots| slots.is_empty())
                {
                    scopes.push(part.to_owned());
                }
                true
            });
            // Prepare closed sums independently, from the inside out. They stay
            // opaque in their parent product, but their own residue rows still
            // reuse closed bodies. A scoped worklist preserves function/power
            // barriers that an unrestricted bottom-up traversal would cross.
            let mut prepared = HashMap::<Atom, Atom>::new();
            for scope in scopes.into_iter().rev() {
                if prepared.contains_key(&scope) {
                    continue;
                }
                let inner = scope.replace_map(|part, _, out| {
                    if matches!(part, AtomView::Fun(_) | AtomView::Pow(_)) {
                        out.set_from_view(&part);
                    } else if let Some(replacement) = prepared.get(part.get_data()) {
                        **out = replacement.clone();
                    }
                });
                prepared.insert(scope, prepare_scope(inner.as_view()));
            }
            prepared.remove(root.get_data()).unwrap()
        })
        .collect();
    if let Some(error) = combination_error {
        return Err(eyre!(error).wrap_err("while composing shared numerator tensors"));
    }
    Ok(CombinedFamilies {
        atoms,
        joints: combined,
        kept_oversized_sums,
    })
}
