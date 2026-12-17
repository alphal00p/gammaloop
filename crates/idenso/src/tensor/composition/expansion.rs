//! Preserve tensor binding scopes while scalar expansion distributes terms.
use super::{ExplicitIndexOccurrences, PortRewriteState};
use crate::shorthands::bracket::BracketNormalizer;
use crate::tensor::inference::{InterfaceInference, TensorInferenceError};
use crate::tensor::network::RenamedLeafPorts;
use crate::tensor::{SymbolicTensor, TensorProofs};
use ahash::{AHashMap, AHashSet};
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use spenso::structure::representation::{LibraryRep, RepName};
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatcher};
use std::borrow::Cow;
#[cfg(test)]
use std::cell::Cell;
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};
use symbolica::atom::{Atom, AtomCore, AtomOrView, AtomView, FunctionBuilder};
use symbolica::coefficient::CoefficientView;

#[cfg(test)]
thread_local! {
    pub(crate) static WRITTEN_SLOT_VISITS: Cell<usize> = const { Cell::new(0) };
}

/// One dummy renaming, keyed by the base orientation of the renamed slots.
pub(in crate::tensor) type ScopeRenaming = HashMap<Slot<LibraryRep, AbstractIndex>, AbstractIndex>;

type ScopeBoundary<'a> =
    dyn FnMut(AtomView<'_>, &mut SlotMatcher) -> Option<ExplicitIndexOccurrences> + 'a;

/// Collection keeps unopened scopes private and defers if an exposed rename
/// would replay a user normalizer.
pub(in crate::tensor) struct CollectionRenaming<'a> {
    pub(in crate::tensor) boundary: &'a mut ScopeBoundary<'a>,
    pub(in crate::tensor) origins: Option<&'a mut HashMap<Atom, Atom>>,
    pub(in crate::tensor) refused: bool,
}

impl CollectionRenaming<'_> {
    fn record_origin(&mut self, original: AtomView<'_>, rebuilt: AtomView<'_>) {
        if let Some(origins) = &mut self.origins
            && !matches!(rebuilt, AtomView::Num(_) | AtomView::Var(_))
            && rebuilt != original
        {
            origins
                .entry(rebuilt.to_owned())
                .or_insert_with(|| original.to_owned());
        }
    }
}

/// Fresh dummy names for scope separation. Each renamed leaf occurrence
/// carries the raw ports which its syntax cannot reproduce, so a producer can
/// publish them for exactly the leaves that the renamings rebuilt.
pub(in crate::tensor) struct FreshDummies<'a, F> {
    next: F,
    leaves: RenamedLeafPorts<'a>,
    origins: AHashMap<Slot<LibraryRep, AbstractIndex>, Slot<LibraryRep, AbstractIndex>>,
    candidates: AHashMap<Slot<LibraryRep, AbstractIndex>, Vec<AbstractIndex>>,
}

impl<'a, F: FnMut() -> AbstractIndex> FreshDummies<'a, F> {
    pub(in crate::tensor) fn new(next: F, leaves: RenamedLeafPorts<'a>) -> Self {
        Self {
            next,
            leaves,
            origins: AHashMap::new(),
            candidates: AHashMap::new(),
        }
    }

    fn allocate(&mut self, slot: Slot<LibraryRep, AbstractIndex>) -> AbstractIndex {
        let fresh = (self.next)();
        let root = self.origins.get(&slot).copied().unwrap_or(slot);
        let temp_slot = root.rep().slot(fresh);
        self.origins.insert(temp_slot, root);
        let pool = self
            .candidates
            .entry(root)
            .or_insert_with(|| vec![root.aind()]);
        if !pool.contains(&fresh) {
            pool.push(fresh);
        }
        fresh
    }

    /// Reassign temporary expansion dummies in each expanded summand back to
    /// the earliest non-colliding candidate from `[origin, temp_1, ...]`,
    /// ordered by `temp`-erased factor skeletons so cross terms cancel or merge.
    pub(in crate::tensor) fn compact_expanded(&mut self, expression: Atom) -> Atom {
        if self.origins.is_empty() {
            return expression;
        }
        let mut slots = SlotMatcher::default();
        if let AtomView::Add(sum) = expression.as_view() {
            let mut changed = false;
            let mut terms = Vec::with_capacity(sum.get_nargs());
            for term in sum.iter() {
                if let Some(rebuilt) = self.compact_term(term, &mut slots) {
                    changed = true;
                    terms.push(AtomOrView::Atom(rebuilt));
                } else {
                    terms.push(AtomOrView::View(term));
                }
            }
            if !changed {
                return expression;
            }
            if terms.iter().all(|term| {
                !matches!(term.as_view(), AtomView::Add(_))
                    && PortRewriteState::exact_arithmetic(term.as_view())
            }) {
                Atom::add_many(terms)
            } else {
                terms
                    .iter()
                    .fold(Atom::Zero, |acc, term| acc + term.as_view())
            }
        } else {
            self.compact_term(expression.as_view(), &mut slots)
                .unwrap_or(expression)
        }
    }

    fn compact_term(&mut self, term: AtomView<'_>, slots: &mut SlotMatcher) -> Option<Atom> {
        let mut used_slots = AHashSet::new();
        let mut present_temps = Vec::new();
        let mut seen_temps = AHashSet::new();
        ExplicitIndexOccurrences::visit_written_slots(term, slots, &mut |slot| {
            if self.origins.contains_key(&slot) {
                if seen_temps.insert(slot) {
                    present_temps.push(slot);
                }
            } else {
                used_slots.insert(slot);
            }
        });
        if present_temps.is_empty() || !InterfaceInference::normalization_is_intrinsic(term) {
            return None;
        }
        if present_temps.len() > 1 {
            self.order_temps_by_skeleton(term, &mut present_temps, slots);
        }
        let mut renaming = ScopeRenaming::with_capacity(present_temps.len());
        let mut any_changed = false;
        for temp in present_temps {
            let root = self.origins[&temp];
            let target = self.candidates[&root]
                .iter()
                .copied()
                .find(|&cand| !used_slots.contains(&root.rep().slot(cand)))
                .unwrap_or_else(|| temp.aind());
            used_slots.insert(root.rep().slot(target));
            any_changed |= target != temp.aind();
            renaming.insert(temp, target);
        }
        if !any_changed {
            return None;
        }
        ExplicitIndexOccurrences::rename_index_arguments(
            term,
            &renaming,
            slots,
            &mut self.leaves,
            None,
        )
    }

    fn order_temps_by_skeleton(
        &self,
        term: AtomView<'_>,
        present_temps: &mut [Slot<LibraryRep, AbstractIndex>],
        slots: &mut SlotMatcher,
    ) {
        let factors: Vec<AtomView<'_>> = match term {
            AtomView::Mul(product) => product.iter().collect(),
            other => vec![other],
        };
        let mut sorted_indices: Vec<usize> = (0..factors.len()).collect();
        sorted_indices.sort_by(|&i, &j| {
            Self::cmp_temp_erased(factors[i], true, factors[j], true, &self.origins, slots)
        });
        let mut skeleton_rank = vec![0usize; factors.len()];
        let mut current_rank = 0usize;
        for window in 0..sorted_indices.len() {
            if window > 0 {
                let prev = factors[sorted_indices[window - 1]];
                let curr = factors[sorted_indices[window]];
                if Self::cmp_temp_erased(prev, true, curr, true, &self.origins, slots)
                    != Ordering::Equal
                {
                    current_rank += 1;
                }
            }
            skeleton_rank[sorted_indices[window]] = current_rank;
        }
        let mut incidences: AHashMap<Slot<LibraryRep, AbstractIndex>, Vec<(usize, usize)>> =
            AHashMap::with_capacity(present_temps.len());
        for (factor_idx, &factor) in factors.iter().enumerate() {
            let rank = skeleton_rank[factor_idx];
            let mut local_pos = 0usize;
            ExplicitIndexOccurrences::visit_written_slots(factor, slots, &mut |slot| {
                if self.origins.contains_key(&slot) {
                    incidences.entry(slot).or_default().push((rank, local_pos));
                }
                local_pos += 1;
            });
        }
        for list in incidences.values_mut() {
            list.sort_unstable();
        }
        present_temps.sort_by(|left, right| {
            ExplicitIndexOccurrences::compare(&self.origins[left], &self.origins[right])
                .then_with(|| incidences.get(left).cmp(&incidences.get(right)))
                .then_with(|| ExplicitIndexOccurrences::compare(left, right))
        });
    }

    fn cmp_temp_erased(
        left: AtomView<'_>,
        left_in_idx: bool,
        right: AtomView<'_>,
        right_in_idx: bool,
        origins: &AHashMap<Slot<LibraryRep, AbstractIndex>, Slot<LibraryRep, AbstractIndex>>,
        slots: &mut SlotMatcher,
    ) -> Ordering {
        let left_slot = left_in_idx
            .then(|| slots.parse::<LibraryRep, AbstractIndex>(left).ok())
            .flatten();
        let right_slot = right_in_idx
            .then(|| slots.parse::<LibraryRep, AbstractIndex>(right).ok())
            .flatten();
        match (left_slot, right_slot) {
            (Some(sa), Some(sb)) => {
                let base_a = sa.rep().base().slot(sa.aind());
                let base_b = sb.rep().base().slot(sb.aind());
                let norm_a = origins.get(&base_a).copied().unwrap_or(base_a);
                let norm_b = origins.get(&base_b).copied().unwrap_or(base_b);
                ExplicitIndexOccurrences::compare(&norm_a, &norm_b)
                    .then_with(|| sa.rep().rep.is_base().cmp(&sb.rep().rep.is_base()))
            }
            (Some(_), None) => Ordering::Less,
            (None, Some(_)) => Ordering::Greater,
            (None, None) => {
                let variant_rank = |view: AtomView<'_>| -> u8 {
                    match view {
                        AtomView::Num(_) => 0,
                        AtomView::Var(_) => 1,
                        AtomView::Fun(_) => 2,
                        AtomView::Pow(_) => 3,
                        AtomView::Mul(_) => 4,
                        AtomView::Add(_) => 5,
                    }
                };
                let rank_ord = variant_rank(left).cmp(&variant_rank(right));
                if rank_ord != Ordering::Equal {
                    return rank_ord;
                }
                match (left, right) {
                    (AtomView::Num(_), AtomView::Num(_)) | (AtomView::Var(_), AtomView::Var(_)) => {
                        left.get_data().cmp(right.get_data())
                    }
                    (AtomView::Fun(fa), AtomView::Fun(fb)) => {
                        let sym = fa.get_symbol();
                        sym.cmp(&fb.get_symbol())
                            .then_with(|| fa.get_nargs().cmp(&fb.get_nargs()))
                            .then_with(|| {
                                if SPENSO_TAG.is_scalar_metadata(sym) {
                                    return left.get_data().cmp(right.get_data());
                                }
                                for (ca, cb) in fa.iter().zip(fb.iter()) {
                                    let ca_idx =
                                        InterfaceInference::explicit_index_argument(sym, ca, slots);
                                    let cb_idx =
                                        InterfaceInference::explicit_index_argument(sym, cb, slots);
                                    let ord = Self::cmp_temp_erased(
                                        ca, ca_idx, cb, cb_idx, origins, slots,
                                    );
                                    if ord != Ordering::Equal {
                                        return ord;
                                    }
                                }
                                Ordering::Equal
                            })
                    }
                    (AtomView::Pow(pa), AtomView::Pow(pb)) => {
                        let (ba, ea) = pa.get_base_exp();
                        let (bb, eb) = pb.get_base_exp();
                        Self::cmp_temp_erased(ba, false, bb, false, origins, slots).then_with(
                            || Self::cmp_temp_erased(ea, false, eb, false, origins, slots),
                        )
                    }
                    (AtomView::Mul(ma), AtomView::Mul(mb)) => {
                        ma.get_nargs().cmp(&mb.get_nargs()).then_with(|| {
                            for (ca, cb) in ma.iter().zip(mb.iter()) {
                                let ord = Self::cmp_temp_erased(ca, true, cb, true, origins, slots);
                                if ord != Ordering::Equal {
                                    return ord;
                                }
                            }
                            Ordering::Equal
                        })
                    }
                    (AtomView::Add(sa), AtomView::Add(sb)) => {
                        sa.get_nargs().cmp(&sb.get_nargs()).then_with(|| {
                            for (ca, cb) in sa.iter().zip(sb.iter()) {
                                let ord = Self::cmp_temp_erased(ca, true, cb, true, origins, slots);
                                if ord != Ordering::Equal {
                                    return ord;
                                }
                            }
                            Ordering::Equal
                        })
                    }
                    _ => unreachable!("matched equal variant ranks"),
                }
            }
        }
    }

    /// The facts carried by the renamed leaves so far.
    pub(in crate::tensor) fn into_leaf_ports(self) -> RenamedLeafPorts<'a> {
        self.leaves
    }
}

impl ExplicitIndexOccurrences {
    /// Raise a rewritten tensor base without sharing its internal sums between
    /// copies. Ports exported by the base retain their names and contract across
    /// the power. The original scalar boundary keeps closed powers compact.
    ///
    /// `facts` are the producer's retained facts for its admitted source. They
    /// supply the base boundary and the declared ports of leaves whose copies
    /// are renamed, and receive the renamed leaves' facts. Raw syntax without an
    /// admitted source reads both from the written arguments.
    pub(crate) fn rewritten_power(
        original: AtomView<'_>,
        rewritten: Atom,
        exponent: AtomView<'_>,
        facts: Option<&TensorProofs>,
        fresh: &mut impl FnMut() -> AbstractIndex,
    ) -> Result<Atom, TensorInferenceError> {
        let mut slots = SlotMatcher::default();
        let boundary = match facts {
            Some(facts) => facts.inspect_interface(original).ok_or_else(|| {
                TensorInferenceError::invalid(format!(
                    "power base `{original}` has no retained tensor interface"
                ))
            })?,
            None => InterfaceInference::replacement_interface(original)?,
        };
        if boundary.logical_slots().is_empty() {
            return Ok(Self::scalar_scope(rewritten, &boundary, facts).pow(exponent));
        }
        let Ok(multiplicity @ (-2 | 2)) = i64::try_from(exponent) else {
            // Admission lowers automatic tensor powers before a rewrite. A
            // raw higher power of explicitly indexed data inside an opaque
            // argument has no established pairing.
            return Err(TensorInferenceError::invalid(format!(
                "cannot contract the open tensor `{original}` at exponent `{exponent}` without an established pairing"
            )));
        };
        let base = rewritten.as_view();
        let exported = Self::from_atom(base, &mut slots);
        let mut bound = Self::written_slots(base, &mut slots);
        bound.retain(|slot| exported.count(*slot) != 1);
        let square = if bound.is_empty() {
            rewritten.pow(2)
        } else {
            let leaves = facts.map_or_else(RenamedLeafPorts::default, RenamedLeafPorts::new);
            let mut dummies = FreshDummies::new(fresh, leaves);
            let square = Atom::mul_many(
                (0..2)
                    .map(|_| Self::renamed(base, &bound, &mut slots, &mut dummies))
                    .collect::<Vec<_>>(),
            );
            if let Some(facts) = facts {
                dummies.into_leaf_ports().retain(square.as_view(), facts)?;
            }
            square
        };
        if multiplicity == -2 {
            // Take the reciprocal of the contracted scalar. A raw negative
            // power of its product would invert its individual tensor factors.
            let scalar = PartialStructure::from_logical_slots([]);
            Ok(Self::scalar_scope(square, &scalar, facts).pow(-1))
        } else {
            Ok(square)
        }
    }

    /// Scope a closed scalar for a power. A producer publishes the boundary of
    /// the new scope and its payload, which later observation reads as a region.
    fn scalar_scope(
        value: Atom,
        boundary: &PartialStructure,
        facts: Option<&TensorProofs>,
    ) -> Atom {
        // Later contractions keep only normalized scopes, which can move a
        // coefficient out of the bracket. Publish the scopes in that form.
        let scoped = BracketNormalizer::normalize(
            SymbolicTensor::<PartialStructure>::scalar_power_expression(value, None).as_view(),
        );
        if let Some(facts) = facts {
            facts.retain_boundary(scoped.as_view(), boundary);
            scoped.visitor(&mut |node| {
                let AtomView::Fun(bracket) = node else {
                    return true;
                };
                if bracket.get_symbol() == SPENSO_TAG.bracket && bracket.get_nargs() == 1 {
                    facts.retain_boundary(node, boundary);
                    facts.retain_boundary(bracket.get(0), boundary);
                }
                false
            });
        }
        scoped
    }

    /// Keep each closed scope which an expansion distributes in its own factors.
    ///
    /// A sum binds its internal pairs, so the same name may also occur in a
    /// neighbouring factor or in another term of that sum. Expansion moves
    /// those scopes into one product, where equal names would contract across
    /// the former boundary. Only scopes which the selected expansion actually
    /// distributes are rewritten, following the backend's rules: with `var`,
    /// subexpressions without it stay untouched, and only integer powers whose
    /// magnitude fits in `u32` are expanded. A colliding closed pair of a
    /// distributed sum is renamed with fresh `dummies`, which carry the raw
    /// ports of each renamed leaf. A distributed power of a closed scalar sum
    /// keeps the terms' names disjoint and brackets each closed term, so the
    /// multinomial expansion keeps every pair inside its own power scope.
    /// Returns `None` when nothing can collide.
    pub(in crate::tensor) fn separate_expansion_scopes(
        value: AtomView<'_>,
        var: Option<AtomView<'_>>,
        via_poly: bool,
        dummies: &mut FreshDummies<'_, impl FnMut() -> AbstractIndex>,
    ) -> Option<Atom> {
        let mut slots = SlotMatcher::default();
        if via_poly {
            Self::separate_polynomial_scopes(value, var, &mut slots, dummies)
        } else {
            Self::separate_scopes(value, var, var, &mut slots, dummies)
        }
    }

    /// Polynomial expansion keeps expanded terms and terms without `var`, and
    /// converts every other term of the outer sum as a whole.
    fn separate_polynomial_scopes(
        value: AtomView<'_>,
        var: Option<AtomView<'_>>,
        slots: &mut SlotMatcher,
        dummies: &mut FreshDummies<'_, impl FnMut() -> AbstractIndex>,
    ) -> Option<Atom> {
        if let AtomView::Add(sum) = value {
            return Self::separate_terms(sum.iter(), |term| {
                Self::separate_polynomial_scopes(term, var, slots, dummies)
            });
        }
        if AtomCore::is_expanded(&value, var) || !Self::expands_in(value, var) {
            return None;
        }
        // Coefficients of a selected variable may still be multiplied out.
        Self::separate_scopes(value, None, var, slots, dummies)
    }

    fn separate_terms<'a>(
        terms: impl Iterator<Item = AtomView<'a>> + Clone,
        separate: impl FnMut(AtomView<'a>) -> Option<Atom>,
    ) -> Option<Atom> {
        Self::renamed_children(terms, separate).map(Atom::add_many)
    }

    /// Whether expansion in `var` visits `value`, as the backend decides.
    fn expands_in(value: AtomView<'_>, var: Option<AtomView<'_>>) -> bool {
        match var {
            None => true,
            Some(AtomView::Var(variable)) => {
                AtomCore::contains_symbol(&value, variable.get_symbol())
            }
            Some(var) => AtomCore::contains(&value, var),
        }
    }

    /// The integer power which the backend expands, with its sign.
    fn expanded_power(exponent: AtomView<'_>) -> Option<(bool, u32)> {
        if let AtomView::Num(number) = exponent
            && let CoefficientView::Natural(power, 1, 0, 1) = number.get_coeff_view()
        {
            return u32::try_from(power.unsigned_abs())
                .ok()
                .map(|magnitude| (power < 0, magnitude));
        }
        None
    }

    /// Whether a product factor is distributed over the other factors.
    fn distributes(factor: AtomView<'_>, var: Option<AtomView<'_>>) -> bool {
        match factor {
            AtomView::Add(_) => Self::expands_in(factor, var),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                matches!(base, AtomView::Add(_))
                    && Self::expands_in(base, var)
                    && Self::expanded_power(exponent)
                        .is_some_and(|(negative, power)| !negative && power > 1)
            }
            _ => false,
        }
    }

    fn separate_scopes(
        value: AtomView<'_>,
        var: Option<AtomView<'_>>,
        preserve: Option<AtomView<'_>>,
        slots: &mut SlotMatcher,
        dummies: &mut FreshDummies<'_, impl FnMut() -> AbstractIndex>,
    ) -> Option<Atom> {
        if !Self::expands_in(value, var) {
            return None;
        }
        match value {
            AtomView::Add(sum) => Self::separate_terms(sum.iter(), |term| {
                Self::separate_scopes(term, var, preserve, slots, dummies)
            }),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let separated_base = Self::separate_scopes(base, var, preserve, slots, dummies);
                let separated_exponent =
                    Self::separate_scopes(exponent, var, preserve, slots, dummies);
                let base_view = separated_base.as_ref().map_or(base, Atom::as_view);
                let exponent_view = separated_exponent.as_ref().map_or(exponent, Atom::as_view);
                // An admitted square has exactly two copies. Freshen only
                // its closed internal pairs in those two copies;
                // closed scalar powers keep the compact multinomial path below.
                if matches!(base_view, AtomView::Add(_))
                    && Self::expanded_power(exponent_view) == Some((false, 2))
                {
                    let closed = Self::closed_slots(base_view, slots);
                    if !closed.is_empty() && closed != Self::written_slots(base_view, slots) {
                        let left = Self::renamed(base_view, &closed, slots, dummies);
                        let right = Self::renamed(base_view, &closed, slots, dummies);
                        return Some(Atom::mul_many([left, right]));
                    }
                }
                let raised = match (base_view, Self::expanded_power(exponent_view)) {
                    (AtomView::Add(sum), Some((_, power))) if power > 1 => {
                        Self::separate_raised_terms(
                            base_view,
                            sum.iter(),
                            var,
                            preserve,
                            slots,
                            dummies,
                        )
                    }
                    _ => None,
                };
                if raised.is_none() && separated_base.is_none() && separated_exponent.is_none() {
                    return None;
                }
                Some(
                    raised
                        .as_ref()
                        .map_or(base_view, Atom::as_view)
                        .pow(exponent_view),
                )
            }
            AtomView::Mul(product) => {
                let mut rewritten = Self::renamed_children(product.iter(), |factor| {
                    Self::separate_scopes(factor, var, preserve, slots, dummies)
                });
                let any_distributes = match &rewritten {
                    Some(factors) => factors
                        .iter()
                        .any(|factor| Self::distributes(factor.as_view(), var)),
                    None => product.iter().any(|factor| Self::distributes(factor, var)),
                };
                if !any_distributes {
                    return rewritten.map(Atom::mul_many);
                }
                let views: Vec<AtomView<'_>> = match &rewritten {
                    Some(factors) => factors.iter().map(Atom::as_view).collect(),
                    None => product.iter().collect(),
                };
                let distributing: Vec<bool> = views
                    .iter()
                    .map(|&factor| Self::distributes(factor, var))
                    .collect();
                if distributing.iter().filter(|&&flag| flag).count() == 1 {
                    let sole = distributing
                        .iter()
                        .position(|&flag| flag)
                        .expect("counted one distributing factor");
                    let mut sibling_slots = HashSet::new();
                    for (index, &factor) in views.iter().enumerate() {
                        if index != sole {
                            Self::visit_written_slots(factor, slots, &mut |slot| {
                                sibling_slots.insert(slot);
                            });
                        }
                    }
                    if sibling_slots.is_empty() {
                        return rewritten.map(Atom::mul_many);
                    }
                    let sole_view = views[sole];
                    let mut shared = HashSet::new();
                    Self::visit_written_slots(sole_view, slots, &mut |slot| {
                        if sibling_slots.contains(&slot) {
                            shared.insert(slot);
                        }
                    });
                    if shared.is_empty() {
                        return rewritten.map(Atom::mul_many);
                    }
                    let closed = Self::closed_slots(sole_view, slots);
                    shared.retain(|slot| closed.contains(slot));
                    if shared.is_empty() {
                        return rewritten.map(Atom::mul_many);
                    }
                    let renamed_sole = Self::renamed(sole_view, &shared, slots, dummies);
                    let mut factors = rewritten.unwrap_or_else(|| {
                        product.iter().map(|factor| factor.to_owned()).collect()
                    });
                    factors[sole] = renamed_sole;
                    return Some(Atom::mul_many(factors));
                }
                let mut written: Vec<HashSet<Slot<LibraryRep, AbstractIndex>>> = views
                    .iter()
                    .map(|&factor| Self::written_slots(factor, slots))
                    .collect();
                let factor_count = views.len();
                for position in 0..factor_count {
                    if !distributing[position] {
                        continue;
                    }
                    let mut shared = written[position]
                        .iter()
                        .filter(|slot| {
                            written
                                .iter()
                                .enumerate()
                                .any(|(other, names)| other != position && names.contains(slot))
                        })
                        .copied()
                        .collect::<HashSet<_>>();
                    if shared.is_empty() {
                        continue;
                    }
                    let current = match &rewritten {
                        Some(factors) => factors[position].as_view(),
                        None => product
                            .iter()
                            .nth(position)
                            .expect("position within product length"),
                    };
                    let closed = Self::closed_slots(current, slots);
                    shared.retain(|slot| closed.contains(slot));
                    if shared.is_empty() {
                        continue;
                    }
                    let renamed_factor = Self::renamed(current, &shared, slots, dummies);
                    written[position] = Self::written_slots(renamed_factor.as_view(), slots);
                    let factors = rewritten.get_or_insert_with(|| {
                        product.iter().map(|factor| factor.to_owned()).collect()
                    });
                    factors[position] = renamed_factor;
                }
                rewritten.map(Atom::mul_many)
            }
            _ => None,
        }
    }

    /// Prepare a closed scalar sum for a multinomial power. The backend raises
    /// each term containing `var` separately, together with a sole remaining
    /// term; several remaining terms stay one closed sum. Raised terms receive
    /// disjoint dummy names, and each indexed product is bracketed so that its
    /// powers remain closed scalars instead of distributing over its factors.
    fn separate_raised_terms<'a>(
        base: AtomView<'a>,
        terms: impl Iterator<Item = AtomView<'a>>,
        var: Option<AtomView<'_>>,
        preserve: Option<AtomView<'_>>,
        slots: &mut SlotMatcher,
        dummies: &mut FreshDummies<'_, impl FnMut() -> AbstractIndex>,
    ) -> Option<Atom> {
        let closed = Self::closed_slots(base, slots);
        if closed.is_empty() || closed != Self::written_slots(base, slots) {
            return None;
        }
        let (mut raised, rest): (Vec<_>, Vec<_>) =
            terms.partition(|term| Self::expands_in(*term, var));
        let kept = if let [term] = rest.as_slice() {
            raised.push(*term);
            Vec::new()
        } else {
            rest
        };
        let mut changed = false;
        let mut used = HashSet::new();
        let mut terms = kept.iter().map(|term| term.to_owned()).collect::<Vec<_>>();
        for term in raised {
            let written = Self::written_slots(term, slots);
            if written.is_empty() {
                terms.push(term.to_owned());
                continue;
            }
            let shared = written.intersection(&used).copied().collect::<HashSet<_>>();
            let renamed =
                (!shared.is_empty()).then(|| Self::renamed(term, &shared, slots, dummies));
            let term = renamed.as_ref().map_or(term, Atom::as_view);
            used.extend(Self::written_slots(term, slots));
            let scalar = Self::raised_scalar_expression(term, preserve, slots, dummies);
            changed |= renamed.is_some() || scalar.as_view() != term;
            terms.push(scalar);
        }
        changed.then(|| Atom::add_many(&terms))
    }

    /// Bracket indexed factors together while keeping the selected scalar
    /// coefficient visible to polynomial conversion. Already closed selected
    /// sums remain outside; each of their indexed terms is bracketed, since
    /// the backend raises such a sum with its term rather than as a power base.
    fn raised_scalar_expression(
        term: AtomView<'_>,
        preserve: Option<AtomView<'_>>,
        slots: &mut SlotMatcher,
        dummies: &mut FreshDummies<'_, impl FnMut() -> AbstractIndex>,
    ) -> Atom {
        if let (AtomView::Mul(product), Some(selected)) = (term, preserve) {
            let mut coefficients = Vec::new();
            let mut indexed = Vec::new();
            for factor in product.iter() {
                let written = Self::written_slots(factor, slots);
                if Self::expands_in(factor, Some(selected))
                    && (written.is_empty()
                        || Self::closed_slots(factor, slots) == written
                        || (matches!(factor, AtomView::Fun(_))
                            && dummies.leaves.is_closed_leaf(factor)))
                {
                    // This closed sum is raised with its term, not as the base
                    // of a power, so the backend does not keep its terms
                    // without the selector together: bracket each indexed term.
                    let prepared = if let AtomView::Add(sum) = factor {
                        Self::separate_raised_terms(
                            factor,
                            sum.iter(),
                            None,
                            preserve,
                            slots,
                            dummies,
                        )
                    } else if written.is_empty() {
                        None
                    } else {
                        Some(SymbolicTensor::<PartialStructure>::scalar_power_expression(
                            factor.to_owned(),
                            Some(true),
                        ))
                    };
                    coefficients.push(prepared.unwrap_or_else(|| factor.to_owned()));
                } else {
                    indexed.push(factor.to_owned());
                }
            }
            if !coefficients.is_empty() {
                if !indexed.is_empty() {
                    coefficients.push(SymbolicTensor::<PartialStructure>::scalar_power_expression(
                        Atom::mul_many(indexed),
                        Some(true),
                    ));
                }
                return Atom::mul_many(coefficients);
            }
        }
        SymbolicTensor::<PartialStructure>::scalar_power_expression(term.to_owned(), Some(true))
    }

    /// Explicit identities written anywhere in `value`, keyed by base orientation.
    /// Only arguments which inference reads as indices count: those of tagged
    /// tensors and composite heads. Any other function, including an
    /// unregistered one with index-shaped arguments, is an opaque scalar.
    pub(in crate::tensor) fn written_slots(
        value: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> HashSet<Slot<LibraryRep, AbstractIndex>> {
        let mut written = HashSet::new();
        Self::visit_written_slots(value, slots, &mut |slot| {
            written.insert(slot);
        });
        written
    }

    /// Visit written slots, including those bound in a nested scope. Scalar
    /// metadata is opaque, but the operands of `spenso::dot` are written tensors.
    pub(in crate::tensor) fn visit_written_slots(
        value: AtomView<'_>,
        slots: &mut SlotMatcher,
        visit: &mut impl FnMut(Slot<LibraryRep, AbstractIndex>),
    ) {
        #[cfg(test)]
        WRITTEN_SLOT_VISITS.with(|count| count.set(count.get() + 1));
        if value
            .get_symbol()
            .is_some_and(|symbol| SPENSO_TAG.is_scalar_metadata(symbol))
        {
            return;
        }
        if let Ok(slot) = slots.parse::<LibraryRep, AbstractIndex>(value) {
            visit(slot.rep().base().slot(slot.aind()));
            return;
        }
        if slots.parse_representation::<LibraryRep>(value).is_ok() {
            // A compact representation owns its dimension metadata, not indices.
            return;
        }
        match value {
            AtomView::Fun(function) => {
                let symbol = function.get_symbol();
                for argument in function.iter() {
                    if InterfaceInference::explicit_index_argument(symbol, argument, slots) {
                        Self::visit_written_slots(argument, slots, visit);
                    }
                }
            }
            AtomView::Add(sum) => {
                for term in sum.iter() {
                    Self::visit_written_slots(term, slots, visit);
                }
            }
            AtomView::Mul(product) => {
                for factor in product.iter() {
                    Self::visit_written_slots(factor, slots, visit);
                }
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                Self::visit_written_slots(base, slots, visit);
                Self::visit_written_slots(exponent, slots, visit);
            }
            _ => {}
        }
    }

    /// Written identities which `value` binds internally: none of them is
    /// visible to a surrounding product.
    fn closed_slots(
        value: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> HashSet<Slot<LibraryRep, AbstractIndex>> {
        let mut closed = Self::written_slots(value, slots);
        if !closed.is_empty() {
            let exported = Self::from_atom(value, slots);
            closed.retain(|slot| exported.count(*slot) == 0);
        }
        closed
    }

    fn renamed(
        value: AtomView<'_>,
        closed: &HashSet<Slot<LibraryRep, AbstractIndex>>,
        slots: &mut SlotMatcher,
        dummies: &mut FreshDummies<'_, impl FnMut() -> AbstractIndex>,
    ) -> Atom {
        let mut ordered = closed.iter().copied().collect::<Vec<_>>();
        ordered.sort_by(Self::compare);
        let renaming = ordered
            .into_iter()
            .map(|slot| (slot, dummies.allocate(slot)))
            .collect::<ScopeRenaming>();
        Self::rename_index_arguments(value, &renaming, slots, &mut dummies.leaves, None)
            .unwrap_or_else(|| value.to_owned())
    }

    /// Rename explicit indices and carry proofs when rebuilding a leaf.
    /// Only arguments which inference reads as indices are renamed, including
    /// the tensor operands of `spenso::dot`; scalar metadata stays opaque.
    /// Collection additionally restricts the rewrite at unopened boundaries.
    pub(in crate::tensor) fn rename_index_arguments(
        value: AtomView<'_>,
        renaming: &ScopeRenaming,
        slots: &mut SlotMatcher,
        leaves: &mut RenamedLeafPorts<'_>,
        mut collection: Option<&mut CollectionRenaming<'_>>,
    ) -> Option<Atom> {
        if renaming.is_empty()
            || collection
                .as_ref()
                .is_some_and(|collection| collection.refused)
            || value
                .get_symbol()
                .is_some_and(|symbol| SPENSO_TAG.is_scalar_metadata(symbol))
        {
            return None;
        }
        if let Ok(mut slot) = slots.parse::<LibraryRep, AbstractIndex>(value) {
            slot.aind = *renaming.get(&slot.rep().base().slot(slot.aind()))?;
            return Some(slot.to_atom());
        }
        if slots.parse_representation::<LibraryRep>(value).is_ok() {
            // A compact representation owns its dimension metadata, not indices.
            return None;
        }
        let mut renaming = Cow::Borrowed(renaming);
        if let Some(collection) = &mut collection
            && let Some(boundary) = (collection.boundary)(value, slots)
            && renaming.keys().any(|&slot| boundary.count(slot) != 1)
        {
            renaming
                .to_mut()
                .retain(|&slot, _| boundary.count(slot) == 1);
            if renaming.is_empty() {
                return None;
            }
        }
        let rename = |child| {
            Self::rename_index_arguments(child, &renaming, slots, leaves, collection.as_deref_mut())
        };
        let rebuilt = match value {
            AtomView::Fun(function) => {
                let symbol = function.get_symbol();
                let arguments = Self::renamed_children(function.iter(), |argument| {
                    if InterfaceInference::explicit_index_argument(symbol, argument, slots) {
                        Self::rename_index_arguments(
                            argument,
                            &renaming,
                            slots,
                            leaves,
                            collection.as_deref_mut(),
                        )
                    } else {
                        None
                    }
                })?;
                if let Some(collection) = &mut collection {
                    collection.refused |= !InterfaceInference::intrinsic_normalization_head(symbol);
                    if collection.refused {
                        return None;
                    }
                }
                let rebuilt = FunctionBuilder::new(symbol).add_args(&arguments).finish();
                leaves.observe(function, &arguments, rebuilt.as_view(), |port| {
                    let mut slot = slots.parse::<LibraryRep, AbstractIndex>(port).ok()?;
                    slot.aind = *renaming.get(&slot.rep().base().slot(slot.aind()))?;
                    Some(slot.to_atom())
                });
                // Symmetry normalization can factor a sign out of a constructor.
                if let Some(collection) = &mut collection
                    && let AtomView::Mul(product) = rebuilt.as_view()
                    && product.has_coefficient()
                    && product.get_nargs() == 2
                    && let Some(leaf) = product
                        .iter()
                        .find(|part| part.get_symbol() == Some(symbol))
                {
                    collection.record_origin(value, leaf);
                }
                Some(rebuilt)
            }
            AtomView::Add(sum) => Self::renamed_children(sum.iter(), rename).map(Atom::add_many),
            AtomView::Mul(product) => {
                Self::renamed_children(product.iter(), rename).map(Atom::mul_many)
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                Self::renamed_children([base, exponent].into_iter(), rename)
                    .map(|parts| parts[0].pow(&parts[1]))
            }
            _ => None,
        };
        if let Some(collection) = collection
            && let Some(rebuilt) = &rebuilt
        {
            collection.record_origin(value, rebuilt.as_view());
        }
        rebuilt
    }

    /// Only allocate a rebuilt argument list after the first change.
    fn renamed_children<'a>(
        children: impl Iterator<Item = AtomView<'a>> + Clone,
        mut rename: impl FnMut(AtomView<'a>) -> Option<Atom>,
    ) -> Option<Vec<Atom>> {
        let mut output = None;
        for (position, child) in children.clone().enumerate() {
            match rename(child) {
                Some(renamed) => output
                    .get_or_insert_with(|| {
                        children
                            .clone()
                            .take(position)
                            .map(|node| node.to_owned())
                            .collect::<Vec<_>>()
                    })
                    .push(renamed),
                None if let Some(output) = &mut output => output.push(child.to_owned()),
                None => {}
            }
        }
        output
    }
}
