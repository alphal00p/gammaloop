//! Factoring of open color basis tensors out of numerator families.

use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::Arc;

use color_eyre::Result;
use idenso::color::ColorSimplifySettings;
use idenso::representations::{ColorAdjoint, ColorFundamental, ColorSextet};
use idenso::tensor::{AlgebraContraction, AlgebraSettings, ContractSettings, SymbolicTensor};
use spenso::network::parsing::AtomStructureExt;
use spenso::shadowing::TensorCollectFilter;
use spenso::structure::representation::{LibraryRep, Representation};
use spenso::structure::slot::{IsAbstractSlot, Slot};
use symbolica::prelude::*;

use crate::cff::expression::OrientationID;
use crate::debug_tags;
use crate::integrands::process::ParamBuilder;
use crate::integrands::process::param_builder::FnMapEntry;
use crate::numerator::aind::Aind;
use crate::utils::GS;

use super::FamilySymbols;
use super::catalog::{FamilyCatalog, FamilyKey, PrivateIndexAllocator, is_color_rep};

/// Maximum number of distinct color basis structures pulled out of a single
/// open-index numerator family before keeping color inside the family.
const MAX_COLOR_FACTOR_TERMS: usize = 8;

/// Color-factored replacement of one original numerator family: a sum of open
/// color basis tensors times color-free remainders.
struct ColorFactoredFamily {
    /// Formal arguments of the original family, bound at each call.
    formal_args: Vec<Atom>,
    terms: Vec<ColorFactoredTerm>,
}

/// One color basis structure of a factored family and its remainder.
struct ColorFactoredTerm {
    color: Atom,
    /// Open color slots connecting `color` to the rest of the outer atom.
    color_interface: Vec<Atom>,
    remainder: ColorRemainder,
}

/// Color-free remainder multiplying one color basis structure.
enum ColorRemainder {
    /// A formal-free scalar, inlined into the outer atom.
    Constant(Atom),
    /// Call of a registered color-factored family over the original formals.
    Family { lhs: Atom },
}

fn color_collect_filter() -> TensorCollectFilter<3> {
    TensorCollectFilter::Reps([
        ColorFundamental {}.into(),
        ColorAdjoint {}.into(),
        ColorSextet {}.into(),
    ])
}

/// Pull open color basis tensors out of the `candidates` so each of these
/// families retains only its Lorentz/spinor/scalar ports, then simplify pure
/// color tensor products symbolically across the outer atoms before Spenso.
/// Returns the borrowed `atoms` when no family is factored.
pub(super) fn factor_color_from_numerator_families<'a>(
    atoms: &'a [Atom],
    catalog: &mut FamilyCatalog,
    candidates: &HashSet<usize>,
    param_builder: &ParamBuilder,
    symbols: &FamilySymbols,
) -> Result<Cow<'a, [Atom]>> {
    let filter = color_collect_filter();
    let supplied_families = catalog.definitions().len();
    // Original families absent from this map stay unchanged.
    let mut replacements = HashMap::<usize, ColorFactoredFamily>::new();
    let mut factored_families = 0usize;

    for family_index in 0..supplied_families {
        if !candidates.contains(&family_index) {
            continue;
        }
        let definition = Arc::clone(&catalog.definitions()[family_index]);
        let slots = definition.rhs.structure().logical_slots();
        if !slots.iter().any(|slot| is_color_rep(slot.rep_name())) {
            continue;
        }
        let formal_args = catalog.formal_args(family_index);
        if !catalog.is_rewritable(family_index, param_builder) {
            continue;
        }
        let simplified = definition.rhs.simplify_algebra(&AlgebraSettings {
            color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
            contract: AlgebraContraction::None,
            ..Default::default()
        })?;
        let rows = simplified.coefficient_list(filter)?;
        if rows.len() > MAX_COLOR_FACTOR_TERMS {
            continue;
        }
        let valid = rows.iter().all(|(color_part, rem_part)| {
            let color_slots_ok = color_part
                .structure()
                .logical_slots()
                .iter()
                .all(|slot| is_color_rep(slot.rep_name()));
            let rem_slots_ok = rem_part
                .structure()
                .logical_slots()
                .iter()
                .all(|slot| !is_color_rep(slot.rep_name()));
            let color_formal_free = formal_args
                .iter()
                .all(|formal| !color_part.expression().contains(formal));
            let chain_ok = color_part
                .expression()
                .validate_chain_like_nesting()
                .is_ok();
            color_slots_ok && rem_slots_ok && color_formal_free && chain_ok
        });
        if !valid {
            continue;
        }

        let mut terms = Vec::with_capacity(rows.len());
        for (term_idx, (color_part, rem_part)) in rows.into_iter().enumerate() {
            if color_part.is_zero() || rem_part.is_zero() {
                continue;
            }
            let color_interface = color_part
                .structure()
                .logical_slots()
                .into_iter()
                .map(|slot| slot.to_atom())
                .collect::<Vec<_>>();
            let color = color_part.into_expression();
            let rem_is_const_scalar = rem_part.is_scalar()
                && formal_args
                    .iter()
                    .all(|formal| !rem_part.expression().contains(formal));
            let remainder = if rem_is_const_scalar {
                ColorRemainder::Constant(rem_part.into_expression())
            } else {
                let tags = vec![Atom::num(family_index), Atom::num(term_idx)];
                let lhs = FunctionBuilder::new(symbols.color_factored)
                    .add_args(&tags)
                    .add_args(&formal_args)
                    .finish();
                let key = FamilyKey {
                    head: symbols.color_factored,
                    tags: tags.clone(),
                };
                catalog.register(
                    key,
                    Arc::new(FnMapEntry {
                        inlining: definition.inlining,
                        is_alias: definition.is_alias,
                        lhs: lhs.clone(),
                        rhs: rem_part,
                        tags,
                        args: definition.args.clone(),
                    }),
                );
                ColorRemainder::Family { lhs }
            };
            terms.push(ColorFactoredTerm {
                color,
                color_interface,
                remainder,
            });
        }
        replacements.insert(family_index, ColorFactoredFamily { formal_args, terms });
        factored_families += 1;
    }

    if replacements.is_empty() {
        return Ok(Cow::Borrowed(atoms));
    }

    let mut private_indices = PrivateIndexAllocator::new(&symbols.color_private_prefix);
    let rewritten_atoms = atoms
        .iter()
        .map(|atom| {
            atom.replace_map(|view, _, out| {
                let AtomView::Fun(call) = view else {
                    return;
                };
                let Some(family_index) = catalog.resolve(call) else {
                    return;
                };
                let Some(family) = replacements.get(&family_index) else {
                    return;
                };
                if family.terms.is_empty() {
                    **out = Atom::Zero;
                    return;
                }
                let call_args = catalog.call_args(call);
                let mut sum_terms = Vec::with_capacity(family.terms.len());
                for term in &family.terms {
                    // Each call occurrence owns its private color contractions.
                    let color = private_indices.freshen(&term.color, &term.color_interface);
                    let remainder = match &term.remainder {
                        ColorRemainder::Family { lhs } if family.formal_args.is_empty() => {
                            lhs.clone()
                        }
                        // Bind all formals simultaneously, so an argument that
                        // mentions another formal is never rewritten again.
                        ColorRemainder::Family { lhs } => {
                            lhs.replace_multiple(family.formal_args.iter().zip(&call_args).map(
                                |(formal, arg)| Replacement::new(formal.to_pattern(), arg.clone()),
                            ))
                        }
                        // Scalar remainders may contract private indices too;
                        // keep them distinct across terms and call occurrences.
                        ColorRemainder::Constant(scalar) => private_indices.freshen(scalar, &[]),
                    };
                    sum_terms.push(color * remainder);
                }
                **out = Atom::sum(sum_terms);
            })
        })
        .collect::<Vec<_>>();

    let simplified_atoms = simplify_pure_color_products(rewritten_atoms, catalog);

    debug_tags!(#generation, #profile, #summary;
        stage = "evaluator_stack_color_factored",
        supplied_families,
        factored_families,
        total_definitions = catalog.definitions().len(),
        "Factored color tensors out of open numerator families"
    );

    Ok(Cow::Owned(simplified_atoms))
}

/// Factor common pure-color tensors out of additive sums and simplify
/// pure-color tensor products symbolically (collapsing closed color loops
/// to rational invariants before Spenso ever sees the outer expression).
fn simplify_pure_color_products(atoms: Vec<Atom>, catalog: &FamilyCatalog) -> Vec<Atom> {
    let color_filter = color_collect_filter();
    let is_pure_color_factor = |view: AtomView<'_>| -> bool {
        if !color_filter.matches(view) {
            return false;
        }
        let mut has_color = false;
        let mut valid = true;
        view.visitor(&mut |part| {
            if !valid {
                return false;
            }
            if let Ok(slot) = Slot::<LibraryRep, Aind>::try_from(part) {
                if is_color_rep(slot.rep_name()) {
                    has_color = true;
                    return false;
                } else {
                    valid = false;
                    return false;
                }
            }
            if let Ok(rep) = Representation::<LibraryRep>::try_from(part) {
                if is_color_rep(rep.rep) {
                    has_color = true;
                    return false;
                } else {
                    valid = false;
                    return false;
                }
            }
            if let AtomView::Fun(fun) = part {
                let sym = fun.get_symbol();
                if catalog.is_family_head(sym)
                    || [
                        OrientationID::symbol(),
                        GS.theta,
                        GS.orientation_delta,
                        Symbol::IF,
                    ]
                    .contains(&sym)
                {
                    valid = false;
                    return false;
                }
            }
            true
        });
        valid && has_color
    };

    let mut color_cache = HashMap::<Atom, Atom>::new();
    let mut simplify_color_atom = |color_prod: Atom| -> Atom {
        if let Some(cached) = color_cache.get(&color_prod) {
            return cached.clone();
        }
        let simplified = SymbolicTensor::infer_indexed(color_prod.clone())
            .and_then(|tensor| {
                tensor
                    .simplify_algebra(&AlgebraSettings {
                        color: Some(
                            ColorSimplifySettings::default().with_cof_dimension_invariants(),
                        ),
                        contract: AlgebraContraction::None,
                        ..Default::default()
                    })?
                    .contract(ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })
            })
            .map(|tensor| tensor.into_expression())
            .unwrap_or_else(|_| color_prod.clone());
        color_cache.insert(color_prod, simplified.clone());
        simplified
    };

    fn split_mul_color(
        view: AtomView<'_>,
        is_pure_color: &dyn Fn(AtomView<'_>) -> bool,
    ) -> (Vec<Atom>, Vec<Atom>) {
        let mut color = Vec::new();
        let mut rest = Vec::new();
        let mut stack = vec![view];
        while let Some(node) = stack.pop() {
            if let AtomView::Mul(prod) = node {
                for factor in prod {
                    stack.push(factor);
                }
            } else if is_pure_color(node) {
                color.push(node.to_owned());
            } else {
                rest.push(node.to_owned());
            }
        }
        color.sort();
        (color, rest)
    }

    fn walk(
        view: AtomView<'_>,
        color_filter: &TensorCollectFilter<3>,
        is_pure_color: &dyn Fn(AtomView<'_>) -> bool,
        simplify_color: &mut dyn FnMut(Atom) -> Atom,
    ) -> Atom {
        if !color_filter.matches(view) {
            return view.to_owned();
        }
        match view {
            AtomView::Add(sum) => {
                let terms = sum
                    .iter()
                    .map(|t| walk(t, color_filter, is_pure_color, simplify_color))
                    .collect::<Vec<_>>();
                let mut groups = BTreeMap::<Vec<Atom>, Vec<Atom>>::new();
                let mut passthrough = Vec::new();
                for term in terms {
                    let (color, rest) = split_mul_color(term.as_view(), is_pure_color);
                    if color.is_empty() {
                        passthrough.push(term);
                    } else {
                        let rest_atom = if rest.is_empty() {
                            Atom::one()
                        } else {
                            Atom::product(rest)
                        };
                        groups.entry(color).or_default().push(rest_atom);
                    }
                }
                for (color, rest_terms) in groups {
                    let rest_sum = Atom::sum(rest_terms);
                    if !rest_sum.is_zero() {
                        let color_atom = simplify_color(Atom::product(color));
                        if !color_atom.is_zero() {
                            passthrough.push(color_atom * rest_sum);
                        }
                    }
                }
                Atom::sum(passthrough)
            }
            AtomView::Mul(prod) => {
                let lowered = prod
                    .iter()
                    .map(|f| walk(f, color_filter, is_pure_color, simplify_color))
                    .collect::<Vec<_>>();
                let mut color = Vec::new();
                let mut rest = Vec::new();
                for factor in lowered {
                    let (c, r) = split_mul_color(factor.as_view(), is_pure_color);
                    color.extend(c);
                    rest.extend(r);
                }
                if color.is_empty() {
                    return Atom::product(rest);
                }
                // If a small additive color-basis sum (from m >= 2 basis
                // structures) sits alongside a pure color factor, distribute
                // ONLY the pure color factor across that sum so each color
                // contraction collapses symbolically.
                if let Some(add_pos) = rest.iter().position(|f| {
                    let AtomView::Add(sum) = f.as_view() else {
                        return false;
                    };
                    sum.get_nargs() <= MAX_COLOR_FACTOR_TERMS
                        && sum
                            .iter()
                            .all(|term| !split_mul_color(term, is_pure_color).0.is_empty())
                }) {
                    let add_factor = rest.remove(add_pos);
                    let color_atom = Atom::product(color);
                    let AtomView::Add(sum) = add_factor.as_view() else {
                        unreachable!()
                    };
                    let distributed = sum
                        .iter()
                        .map(|term| {
                            let product = &color_atom * term.to_owned();
                            walk(
                                product.as_view(),
                                color_filter,
                                is_pure_color,
                                simplify_color,
                            )
                        })
                        .collect::<Vec<_>>();
                    let collapsed = Atom::sum(distributed);
                    if collapsed.is_zero() {
                        return Atom::Zero;
                    }
                    rest.push(collapsed);
                    return Atom::product(rest);
                }
                color.sort();
                let simplified_color = simplify_color(Atom::product(color));
                if simplified_color.is_zero() {
                    return Atom::Zero;
                }
                if simplified_color != Atom::one() {
                    rest.push(simplified_color);
                }
                if rest.is_empty() {
                    Atom::one()
                } else {
                    Atom::product(rest)
                }
            }
            AtomView::Fun(call) if call.get_symbol() == Symbol::IF => {
                let args = call
                    .iter()
                    .map(|a| walk(a, color_filter, is_pure_color, simplify_color))
                    .collect::<Vec<_>>();
                Symbol::IF.call_args(args)
            }
            _ => view.to_owned(),
        }
    }

    atoms
        .into_iter()
        .map(|atom| {
            walk(
                atom.as_view(),
                &color_filter,
                &is_pure_color_factor,
                &mut simplify_color_atom,
            )
        })
        .collect()
}
