//! Opt-in collection of summands which agree up to renaming their dummies.
//!
//! [`SymbolicTensor::collect_dummies`] works on a sum which Symbolica has
//! already normalized, so literally equal summands have been merged. The
//! collector tries to rule out further matches before comparing wiring.
//!
//! 1. Group summands by a hash that ignores the labels of structural ports,
//!    numerical coefficients and argument orders that renaming may change. A
//!    shared hash identifies candidates for comparison. It never suffices to
//!    merge terms.
//! 2. Groups containing antisymmetric constructors require signed
//!    canonicalization. Other summands without a partner stay as written.
//! 3. Try to match each group member to the first by an injective renaming
//!    of dummy slots. Compare the factors in written order and try cyclic
//!    rotations. Only a structural port of a tensor constructor binds a
//!    label; see [`InterfaceInference::structural_port_position`]. Scalar
//!    data, bare slots such as `mink(4, i)` or the slot operand of a
//!    broadcast, and declared ports stay fixed. A closed `dot` or `bracket`
//!    region binds its own labels, so its private binding may be renamed
//!    even where it shadows a port outside, as `Q_i` of `S_i dot(Q_i, P)`.
//!
//! Send the whole group to the signed canonizer if any comparison fails.
//!
//! The collected payload is published from the source's authoritative
//! metadata and is never admitted again from its syntax, so a typed product
//! which only its producer accepts, as the `F_k^2` of a typed square, keeps
//! its interface. A sum binds the pairs of each summand privately and keeps
//! the source's history. Where collection collapses the sum into a single
//! product, or canonicalization relabels summands, the live bindings join
//! that history; a payload which cancels to zero retires its private
//! history and owners, keeping only its nominal ports. Only the per-slot
//! owners of keys which kept or merged summands still write as written
//! survive. A canonical dummy which reuses such a key, or a port of a
//! factored power, takes a fresh name instead.
use super::SymbolicTensor;
use super::composition::{ExplicitIndexOccurrences, WrittenSlot};
use super::inference::InterfaceInference;
use crate::CanonicalizationError;
use ahash::{AHashMap, AHashSet, AHasher};
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use spenso::structure::representation::LibraryRep;
use spenso::structure::slot::{IsAbstractSlot, Slot, SlotMatcher};
use std::borrow::Cow;
#[cfg(test)]
use std::cell::Cell;
use std::hash::{Hash, Hasher};
use std::iter;
use std::mem;
use std::sync::Arc;
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomOrView, AtomView, Symbol};
use symbolica::coefficient::CoefficientView;

type SlotKey = Slot<LibraryRep, AbstractIndex>;

/// How many summands each stage of the last collection on this thread handled.
#[cfg(test)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct CollectionStats {
    /// Kept as written without a signature partner or signed-zero risk.
    deferred: usize,
    /// Merged by the renaming witness.
    witnessed: usize,
    /// Sent to canonicalization.
    canonized: usize,
}

#[cfg(test)]
thread_local! {
    static LAST_STATS: Cell<CollectionStats> = const {
        Cell::new(CollectionStats { deferred: 0, witnessed: 0, canonized: 0 })
    };
}

impl SymbolicTensor<PartialStructure> {
    /// Merge the summands of this normalized sum which are equal up to
    /// renaming their private dummy indices.
    ///
    /// Deferred terms keep their written labels. When a direct comparison
    /// proves a renaming, the group keeps the labels of its first summand
    /// in Symbolica's term order. Fallback canonicalization may relabel any
    /// term it processes. Use [`Self::canonize`] for keys which must agree
    /// across independently constructed inputs.
    ///
    /// Summands are merged without relabelling or rebuilding a network when a
    /// renaming witness proves them equal. Other groups that may contain
    /// alpha-equivalent summands, and all groups with potentially vanishing
    /// antisymmetric contractions, are canonicalized as a whole. A power
    /// which writes only public ports, as the `F_k^2` of a typed square,
    /// binds no dummy, so only its cofactor is canonicalized.
    /// A sum involving a user normalizer is canonicalized entirely, as
    /// such a callback may rewrite renamed summands arbitrarily. Untagged
    /// scalar calls and bare slots, such as `mink(4, i)`, are opaque data,
    /// as in [`Self::canonize`].
    ///
    /// The result keeps the logical interface, including the rank of a
    /// cancelled sum, the retained index history and the producer owners of
    /// every binding it keeps; none of them is inferred from the collected
    /// syntax again. A sum which collapses into a single product, as
    /// `P_i Q^i + P_j Q^j` into `2 P_i Q^i`, records its now flat pair, so a
    /// later product with `V_i` renames that pair apart. A cancelled sum
    /// retires its private history and owners and keeps only its nominal
    /// ports.
    ///
    /// Values with unresolved positional ports stay unchanged because their
    /// port identities depend on factor order.
    ///
    /// # Errors
    ///
    /// Returns the canonicalization errors of the fallback groups, for
    /// instance for a nested scope whose private label shadows a port or an
    /// explicit-index `dot` which the network canonizer does not parse, or an
    /// admission error if the retained metadata is invalid.
    ///
    /// # Example
    ///
    /// ```
    /// use idenso::tensor::SymbolicTensor;
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use spenso::structure::slot::IsAbstractSlot;
    /// use spenso::tensor_symbol;
    /// use symbolica::function;
    ///
    /// let mink = Minkowski {}.new_rep(4).to_lib();
    /// let slot = |index| mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(index)).to_atom();
    /// let (t, v) = (tensor_symbol!("docs_collect::t"), tensor_symbol!("docs_collect::v"));
    /// let term = |dummy| function!(t, slot(0), slot(dummy)) * function!(v, slot(dummy));
    /// let sum = SymbolicTensor::infer(term(1) + term(2))?;
    /// let collected = sum.collect_dummies()?;
    /// // One of the written summands, doubled, with its free port retained.
    /// assert!([term(1) * 2, term(2) * 2].contains(collected.expression()));
    /// assert_eq!(collected.rank(), 1);
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn collect_dummies(&self) -> Result<Self, CanonicalizationError> {
        self.explicit_index_occurrences()?;
        let summands = match self.expression.as_view() {
            _ if self.expression.is_zero() || self.structure.has_unresolved_ports() => {
                return Ok(self.clone());
            }
            AtomView::Add(sum) => sum.iter().map(Summand::new).collect::<Vec<_>>(),
            term => vec![Summand::new(term)],
        };
        let mut plan = Plan::default();
        if !InterfaceInference::normalization_is_intrinsic(self.expression.as_view()) {
            plan.fallback = (0..summands.len()).collect();
            return plan.finish(self, &summands);
        }
        let mut witness = Witness::new(self);
        if summands.len() == 1 {
            plan.resolve(&summands, &[0], &mut witness);
            return plan.finish(self, &summands);
        }
        let mut groups = AHashMap::<u64, Vec<usize>>::new();
        for (index, summand) in summands.iter().enumerate() {
            let signature = Signature {
                slots: &mut witness.slots,
            }
            .unordered(&summand.factors);
            groups.entry(signature).or_default().push(index);
        }
        for members in groups.into_values() {
            plan.resolve(&summands, &members, &mut witness);
        }
        plan.finish(self, &summands)
    }

    /// Keep only the per-slot owners of the `surviving` keys, which kept and
    /// merged summands still bind as written. The others belong to summands
    /// merged into a renamed copy, cancelled or canonicalized, so that no
    /// later binding of such a key, including a canonical dummy which reuses
    /// it, is attributed to their producer.
    fn retain_owners(&mut self, surviving: &AHashSet<SlotKey>) {
        let Some(owners) = self
            .proofs
            .private_owners
            .as_deref()
            .filter(|owners| !owners.slots.keys().all(|key| surviving.contains(key)))
        else {
            return;
        };
        let retained = owners
            .restricted_to(|key| surviving.contains(&key))
            .map(Arc::new);
        self.proofs.private_owners = retained;
    }
}

/// Partition summands into untouched terms, merged groups and terms for Linnet.
#[derive(Default)]
struct Plan {
    kept: Vec<usize>,
    merged: Vec<Atom>,
    fallback: Vec<usize>,
    #[cfg(test)]
    stats: CollectionStats,
}

impl Plan {
    fn resolve(&mut self, summands: &[Summand<'_>], members: &[usize], witness: &mut Witness<'_>) {
        let [first, rest @ ..] = members else {
            unreachable!("signature groups are never empty")
        };
        // A successful renaming can still leave a multiple of a signed
        // zero. Check for it even when the group has several members.
        if members
            .iter()
            .any(|&index| summands[index].may_be_signed_zero())
        {
            self.fallback.extend_from_slice(members);
            return;
        }
        if rest.is_empty() {
            #[cfg(test)]
            {
                self.stats.deferred += 1;
            }
            self.kept.push(*first);
            return;
        }
        let template = summands[*first].split(&mut witness.slots);
        if rest.iter().all(|&member| {
            let candidate = summands[member].split(&mut witness.slots);
            witness.renames(&template, &candidate)
        }) {
            #[cfg(test)]
            {
                self.stats.witnessed += members.len();
            }
            self.merged.push(Summand::merge(summands, members));
        } else {
            self.fallback.extend_from_slice(members);
        }
    }

    /// Publish the kept, merged and canonicalized summands as a region of
    /// `source`, with its interface, history and owners.
    fn finish(
        self,
        source: &SymbolicTensor<PartialStructure>,
        summands: &[Summand<'_>],
    ) -> Result<SymbolicTensor<PartialStructure>, CanonicalizationError> {
        #[cfg(test)]
        LAST_STATS.with(|stats| {
            stats.set(CollectionStats {
                canonized: self.fallback.len(),
                ..self.stats
            })
        });
        if self.merged.is_empty() && self.fallback.is_empty() {
            return Ok(source.clone());
        }
        let classes = FallbackClass::partition(source, summands, &self.fallback);
        if self.fallback.len() == summands.len()
            && classes.iter().all(|class| class.powers.is_empty())
        {
            return source.canonize();
        }
        let owned = self.surviving_owned_keys(source, summands);
        let canonical = classes
            .into_iter()
            .map(|class| class.canonize(source, &owned))
            .collect::<Result<Vec<_>, _>>()?;
        let expression = Atom::sum(
            self.kept
                .iter()
                .map(|&index| AtomOrView::View(summands[index].term))
                .chain(self.merged.into_iter().map(AtomOrView::Atom))
                .chain(canonical.iter().flat_map(CanonicalClass::terms)),
        );
        let mut collected = source
            .proofs
            .region_of_payload(expression, source.structure.clone())
            .expect("an admitted tensor carries its index history");
        collected
            .proofs
            .inherit_interfaces(canonical.iter().map(|class| &class.value.proofs));
        // A sum of written or merged summands binds their pairs privately,
        // as the source did. A single product exposes its pairs, and
        // canonicalized summands bind dummies which the source never wrote.
        if !canonical.is_empty() || !matches!(collected.expression.as_view(), AtomView::Add(_)) {
            collected.record_live_history()?;
        }
        collected.retain_owners(&owned);
        Ok(collected)
    }

    /// The keys with a per-slot producer in `source` which the kept and the
    /// non-vanishing merged summands still write. Merged summands keep the
    /// labels of their representative, so these keys keep their bindings.
    /// Canonicalization renames the others, and a canonical dummy reusing
    /// such a key is unrelated to its producer.
    fn surviving_owned_keys(
        &self,
        source: &SymbolicTensor<PartialStructure>,
        summands: &[Summand<'_>],
    ) -> AHashSet<SlotKey> {
        let mut owned = AHashSet::new();
        let Some(owners) = source
            .proofs
            .private_owners
            .as_deref()
            .filter(|owners| !owners.slots.is_empty())
        else {
            return owned;
        };
        let mut slots = SlotMatcher::default();
        let survivors = self.kept.iter().map(|&index| summands[index].term).chain(
            self.merged
                .iter()
                .filter(|merged| !merged.is_zero())
                .map(Atom::as_view),
        );
        for term in survivors {
            ExplicitIndexOccurrences::visit_written_slot_uses(
                term,
                &mut slots,
                &mut |slot, written| {
                    if written == WrittenSlot::Port && owners.slots.contains_key(&slot) {
                        owned.insert(slot);
                    }
                },
            );
        }
        owned
    }
}

/// Fallback summands which share their port-only tensor powers, with the
/// cofactors which canonicalization relabels.
///
/// The network canonizer rejects a power of a non-self-dual tensor, as the
/// `F_k^2` of a typed square `F_k F_k`, which only its producer admits. A
/// power which writes only public ports binds no dummy, so the summands
/// canonicalize their cofactors under the remaining ports instead.
struct FallbackClass<'a> {
    powers: Vec<AtomView<'a>>,
    interface: PartialStructure,
    cofactors: Vec<AtomOrView<'a>>,
}

/// The canonicalized cofactors of a [`FallbackClass`] and its powers.
struct CanonicalClass {
    powers: Option<Atom>,
    value: SymbolicTensor<PartialStructure>,
}

impl<'a> FallbackClass<'a> {
    /// Group the `fallback` summands by their port-only powers. A summand
    /// whose powers have no retained interface within the ports of `source`
    /// is canonicalized whole.
    fn partition(
        source: &SymbolicTensor<PartialStructure>,
        summands: &[Summand<'a>],
        fallback: &[usize],
    ) -> Vec<Self> {
        let mut classes = Vec::<Self>::new();
        if fallback.is_empty() {
            return classes;
        }
        let mut slots = SlotMatcher::default();
        for &index in fallback {
            let summand = &summands[index];
            let (powers, interfaces) = summand
                .factors
                .iter()
                .filter_map(|&factor| {
                    let interface = Self::port_only_interface(source, factor, &mut slots)?;
                    Some((factor, interface))
                })
                .unzip::<_, _, Vec<_>, Vec<_>>();
            let interface = if powers.is_empty() {
                None
            } else {
                Self::cofactor_interface(source, &interfaces)
            };
            let (powers, interface, cofactor) = match interface {
                Some(interface) => {
                    let cofactor = Atom::product(
                        summand.coefficient.into_iter().chain(
                            summand
                                .factors
                                .iter()
                                .copied()
                                .filter(|factor| !powers.contains(factor)),
                        ),
                    );
                    (powers, interface, AtomOrView::Atom(cofactor))
                }
                None => (
                    Vec::new(),
                    source.structure.clone(),
                    AtomOrView::View(summand.term),
                ),
            };
            match classes.iter_mut().find(|class| class.powers == powers) {
                Some(class) => class.cofactors.push(cofactor),
                None => classes.push(Self {
                    powers,
                    interface,
                    cofactors: vec![cofactor],
                }),
            }
        }
        classes
    }

    /// The retained interface of `factor` if it is a power which binds no
    /// dummy, as the `F_k^2` or `(F_k + G_k)^2` of a typed square: a positive
    /// integer power whose base writes only structural ports, each additive
    /// alternative matching the admitted interface once per repetition. A
    /// closed power, such as `bracket(A_ij p^i p^j)^2`, has no ports, and a
    /// power whose base binds a label privately writes it more often than its
    /// interface lists it, even where the label shadows a port outside. Both
    /// are canonicalized with their cofactor.
    fn port_only_interface(
        source: &SymbolicTensor<PartialStructure>,
        factor: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> Option<PartialStructure> {
        let (base, count) = repeated(factor)?;
        let interface = source.admitted_interface(factor)?;
        let expected = interface.logical_slots().len();
        if expected == 0 {
            return None;
        }
        let ports = ExplicitIndexOccurrences::from_interface(&interface);
        let uses = Self::base_port_uses(base, slots)?;
        let written = uses.values().try_fold(0usize, |total, &slot_uses| {
            slot_uses
                .checked_mul(count)
                .and_then(|repeated_uses| total.checked_add(repeated_uses))
        })?;
        (written == expected
            && uses
                .iter()
                .all(|(&slot, &slot_uses)| slot_uses.checked_mul(count) == Some(ports.count(slot))))
        .then_some(interface)
    }

    /// The per-slot structural port counts of `node`, requiring every additive
    /// alternative to agree and rejecting any bare slot literal.
    fn base_port_uses(
        node: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> Option<AHashMap<SlotKey, usize>> {
        match node {
            AtomView::Add(sum) => {
                let mut iter = sum.iter();
                let first = Self::base_port_uses(iter.next()?, slots)?;
                for term in iter {
                    if Self::base_port_uses(term, slots)? != first {
                        return None;
                    }
                }
                Some(first)
            }
            AtomView::Mul(product) => {
                let mut total = AHashMap::<SlotKey, usize>::new();
                for factor in product.iter() {
                    for (slot, count) in Self::base_port_uses(factor, slots)? {
                        *total.entry(slot).or_default() += count;
                    }
                }
                Some(total)
            }
            leaf => {
                let mut uses = AHashMap::<SlotKey, usize>::new();
                let mut ports_only = true;
                ExplicitIndexOccurrences::visit_written_slot_uses(
                    leaf,
                    slots,
                    &mut |slot, written| {
                        ports_only &= written == WrittenSlot::Port;
                        *uses.entry(slot).or_default() += 1;
                    },
                );
                ports_only.then_some(uses)
            }
        }
    }

    /// The ports of `source` which the retained `interfaces` of the powers
    /// leave to their cofactor.
    fn cofactor_interface(
        source: &SymbolicTensor<PartialStructure>,
        interfaces: &[PartialStructure],
    ) -> Option<PartialStructure> {
        let mut remaining = source.structure.logical_slots();
        for interface in interfaces {
            for slot in interface.logical_slots() {
                let position = remaining.iter().position(|port| *port == slot)?;
                remaining.remove(position);
            }
        }
        Some(PartialStructure::from_logical_slots(remaining))
    }

    /// Canonicalize the cofactors as a region of `source` with their
    /// interface, history and owners.
    ///
    /// The canonizer reserves only the ports of the cofactors, so a canonical
    /// dummy which reuses a port of the powers, or an `owned` key of a
    /// surviving summand, takes a fresh name. The powers then keep their
    /// ports, and no canonical dummy inherits the producer of that key.
    fn canonize(
        self,
        source: &SymbolicTensor<PartialStructure>,
        owned: &AHashSet<SlotKey>,
    ) -> Result<CanonicalClass, CanonicalizationError> {
        let value = source
            .proofs
            .region_of_payload(Atom::sum(self.cofactors), self.interface)
            .expect("an admitted tensor carries its index history")
            .canonize()?;
        let value = if self.powers.is_empty() && owned.is_empty() {
            value
        } else {
            let ports = ExplicitIndexOccurrences::from_interface(&source.structure);
            let fresh = SymbolicTensor::<PartialStructure>::reserved_dummies([source, &value]);
            let collides =
                |key| (!self.powers.is_empty() && ports.count(key) > 0) || owned.contains(&key);
            let freshened = match value.freshened_private_bindings(collides, &fresh)? {
                Cow::Owned(freshened) => Some(freshened),
                Cow::Borrowed(_) => None,
            };
            freshened.unwrap_or(value)
        };
        let powers = (!self.powers.is_empty()).then(|| Atom::product(self.powers));
        Ok(CanonicalClass { powers, value })
    }
}

impl CanonicalClass {
    /// The canonical summands, each multiplied by the class's powers.
    fn terms(&self) -> impl Iterator<Item = AtomOrView<'_>> {
        let terms = match self.value.expression.as_view() {
            _ if self.value.expression.is_zero() => Vec::new(),
            AtomView::Add(sum) => sum.iter().collect(),
            term => vec![term],
        };
        terms.into_iter().map(|term| match &self.powers {
            None => AtomOrView::View(term),
            Some(powers) => AtomOrView::Atom(Atom::product([powers.as_view(), term])),
        })
    }
}

/// One summand with its numerical coefficient split off.
struct Summand<'a> {
    term: AtomView<'a>,
    coefficient: Option<AtomView<'a>>,
    factors: Vec<AtomView<'a>>,
}

/// The factors of a summand which write no structural port, in written
/// order, and those which do.
struct Split<'a> {
    literals: Vec<AtomView<'a>>,
    tensors: Vec<AtomView<'a>>,
}

impl<'a> Summand<'a> {
    fn new(term: AtomView<'a>) -> Self {
        let (coefficient, factors) = match term {
            AtomView::Mul(product) => (
                product.get_coefficient(),
                product
                    .iter()
                    .filter(|factor| !matches!(factor, AtomView::Num(_)))
                    .collect(),
            ),
            AtomView::Num(_) => (Some(term), Vec::new()),
            _ => (None, vec![term]),
        };
        Self {
            term,
            coefficient,
            factors,
        }
    }

    /// Whether canonicalization may find this summand to vanish or change
    /// sign by relabelling. The canonizer detects negative automorphisms only
    /// at antisymmetric heads, such as `spenso::f`, `spenso::epsilon`,
    /// `spenso::antisym` and the charge conjugation matrix. Symmetric and
    /// cyclic heads, the metric and `dot` cannot negate a summand.
    fn may_be_signed_zero(&self) -> bool {
        let mut antisymmetric = false;
        self.term.visitor(&mut |node| {
            antisymmetric |= node
                .get_symbol()
                .is_some_and(|symbol| symbol.is_antisymmetric());
            !antisymmetric
        });
        antisymmetric
    }

    /// Factors writing a structural port are compared by renaming; a factor
    /// writing only bare slots, as `x^mink(4, i)`, is literal data.
    fn split(&self, slots: &mut SlotMatcher) -> Split<'a> {
        let (tensors, literals) = self.factors.iter().copied().partition(|&factor| {
            let mut binds = false;
            ExplicitIndexOccurrences::visit_written_slot_uses(factor, slots, &mut |_, written| {
                binds |= written == WrittenSlot::Port;
            });
            binds
        });
        Split { literals, tensors }
    }

    /// The first summand of `class`, as written, with the class's summed coefficient.
    fn merge(summands: &[Self], class: &[usize]) -> Atom {
        let representative = &summands[class[0]];
        let rest = if representative.coefficient.is_some() {
            Atom::product(representative.factors.iter().copied())
        } else {
            representative.term.to_owned()
        };
        let coefficient = Atom::sum(class.iter().map(|&index| {
            summands[index]
                .coefficient
                .map_or_else(|| AtomOrView::Atom(Atom::num(1)), AtomOrView::View)
        }));
        rest * coefficient
    }
}

/// A grouping hash which ignores everything a dummy renaming can change.
struct Signature<'s> {
    slots: &'s mut SlotMatcher,
}

impl Signature<'_> {
    /// A structural port contributes only its representation, since a nested
    /// private label may coincide with a port. A bare slot, which no renaming
    /// moves, contributes its label. Products ignore numerical coefficients,
    /// which antisymmetric normalization may negate, and arguments which
    /// normalization may reorder combine without order.
    fn hash(&mut self, value: AtomView<'_>) -> u64 {
        if value
            .get_symbol()
            .is_some_and(|symbol| SPENSO_TAG.is_scalar_metadata(symbol))
        {
            return mix(value);
        }
        if self.slots.parse_representation::<LibraryRep>(value).is_ok() {
            return mix(value);
        }
        match value {
            AtomView::Fun(function) => {
                let symbol = function.get_symbol();
                let mut arguments = Vec::with_capacity(function.get_nargs());
                for (position, argument) in function.iter().enumerate() {
                    // A representation-shaped scalar outside a tensor argument
                    // is literal data, even when it parses as a slot.
                    let hash = if !InterfaceInference::explicit_index_argument(
                        symbol, argument, self.slots,
                    ) {
                        mix(argument)
                    } else if let Ok(slot) = self.slots.parse::<LibraryRep, AbstractIndex>(argument)
                    {
                        if InterfaceInference::structural_port_position(symbol, position) {
                            mix(slot.rep())
                        } else {
                            mix(argument)
                        }
                    } else {
                        self.hash(argument)
                    };
                    arguments.push(hash);
                }
                if Self::reorders(symbol) {
                    mix((symbol, arguments.len(), commutative(arguments)))
                } else {
                    mix((symbol, arguments))
                }
            }
            AtomView::Add(sum) => {
                let terms = sum.iter().map(|term| self.hash(term)).collect::<Vec<_>>();
                mix(("add", commutative(terms)))
            }
            AtomView::Mul(product) => {
                let factors = product
                    .iter()
                    .filter(|factor| !matches!(factor, AtomView::Num(_)))
                    .collect::<Vec<_>>();
                // A product reduced to one factor by its coefficient hashes as
                // that factor, for instance a negated base of a power.
                match factors[..] {
                    [factor] => self.hash(factor),
                    _ => self.unordered(&factors),
                }
            }
            AtomView::Pow(_) if repeated(value).is_some() => self.unordered(&[value]),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                mix(("pow", self.hash(base), self.hash(exponent)))
            }
            AtomView::Num(_) | AtomView::Var(_) => mix(value),
        }
    }

    /// A positive integer power counts as that many copies of its base, so
    /// `p_j^2` meets `p_{h(7)} p_{h(7,0)}`, whose spellings Spenso reads as
    /// one index while Symbolica keeps them apart. Like [`commutative`], the
    /// copies add the mixed hash of their base.
    fn unordered(&mut self, factors: &[AtomView<'_>]) -> u64 {
        let total = factors.iter().fold(0u64, |total, &factor| {
            let (base, count) = repeated(factor).unwrap_or((factor, 1));
            total.wrapping_add(mix(self.hash(base)).wrapping_mul(count as u64))
        });
        mix(("mul", total))
    }

    /// Normalization may order these arguments by their labels, as for the
    /// metric and `dot`, which are symmetric. Their arguments hash without
    /// order, but the witness compares them in written order, so a renaming
    /// which reorders them sends the group to canonicalization instead.
    fn reorders(symbol: Symbol) -> bool {
        symbol.is_symmetric()
            || symbol.is_antisymmetric()
            || symbol.is_cyclesymmetric()
            || symbol.get_normalization_function().is_some()
    }
}

fn mix(value: impl Hash) -> u64 {
    let mut hasher = AHasher::default();
    value.hash(&mut hasher);
    hasher.finish()
}

/// The base of a power with a positive integer exponent and that exponent,
/// as `p_j` and `2` for `p_j^2`.
fn repeated(factor: AtomView<'_>) -> Option<(AtomView<'_>, usize)> {
    let AtomView::Pow(power) = factor else {
        return None;
    };
    let (base, exponent) = power.get_base_exp();
    let AtomView::Num(number) = exponent else {
        return None;
    };
    let CoefficientView::Natural(count, 1, 0, 1) = number.get_coeff_view() else {
        return None;
    };
    usize::try_from(count)
        .ok()
        .filter(|&count| count > 0)
        .map(|count| (base, count))
}

/// An order-independent combination of a multiset of hashes.
fn commutative(hashes: impl IntoIterator<Item = u64>) -> u64 {
    hashes
        .into_iter()
        .fold(0u64, |total, hash| total.wrapping_add(mix(hash)))
}

/// An injective renaming of non-port slots under which one summand is written
/// exactly as another. A bijection of labels which never touches a port cannot
/// capture a name, so it proves alpha-equivalence even across nested scopes.
/// If one scope reuses a label that another summand splits, comparison fails.
///
/// Slots are compared by their parsed keys, so equivalent spellings of one
/// index, as `h(7)` and `h(7, 0)`, are one label, and a merged group keeps
/// the spelling of its first summand.
struct Witness<'s> {
    source: &'s SymbolicTensor<PartialStructure>,
    ports: ExplicitIndexOccurrences,
    slots: SlotMatcher,
    forward: AHashMap<SlotKey, SlotKey>,
    backward: AHashMap<SlotKey, SlotKey>,
    /// Within a closed region every written label is bound there, even one
    /// which also names a port outside it.
    closed: bool,
}

impl<'s> Witness<'s> {
    fn new(source: &'s SymbolicTensor<PartialStructure>) -> Self {
        Self {
            source,
            ports: ExplicitIndexOccurrences::from_interface(&source.structure),
            slots: SlotMatcher::default(),
            forward: AHashMap::new(),
            backward: AHashMap::new(),
            closed: false,
        }
    }

    /// Slot-free factors must agree as written. Slot-writing factors are
    /// compared in written order, rotated, which covers cyclic words whose
    /// labels Symbolica sorted from a different starting factor.
    ///
    /// When ordinary alignment fails and either side writes a positive integer
    /// power, powers whose `(base signature, exponent)` pair is not shared by
    /// both sides are expanded into copies of their base, as `p_j^2` against
    /// `p_{h(7)} p_{h(7,0)}`, whose spellings Spenso reads as one index while
    /// Symbolica keeps them apart. Shared powers stay compressed so a common
    /// high-exponent power never exhausts the expansion bound.
    fn renames(&mut self, template: &Split<'_>, candidate: &Split<'_>) -> bool {
        if template.literals != candidate.literals {
            return false;
        }
        if template.tensors.len() == candidate.tensors.len()
            && self.aligned(&template.tensors, &candidate.tensors)
        {
            return true;
        }
        let has_power =
            |factors: &[AtomView<'_>]| factors.iter().any(|&factor| repeated(factor).is_some());
        if !has_power(&template.tensors) && !has_power(&candidate.tensors) {
            return false;
        }
        let template_powers = self.power_counts(&template.tensors);
        let candidate_powers = self.power_counts(&candidate.tensors);
        let mut shared = AHashMap::<(u64, usize), usize>::new();
        for (&key, &left_count) in &template_powers {
            if let Some(&right_count) = candidate_powers.get(&key) {
                shared.insert(key, left_count.min(right_count));
            }
        }
        let bound = template.tensors.len() + candidate.tensors.len();
        let expanded_template = self.expanded(&template.tensors, &shared, bound);
        let expanded_candidate = self.expanded(&candidate.tensors, &shared, bound);
        match (expanded_template, expanded_candidate) {
            (Some(template), Some(candidate)) if template.len() == candidate.len() => {
                self.aligned(&template, &candidate)
            }
            _ => false,
        }
    }

    /// Whether a rotation of `candidate` renames `template` factor by factor.
    fn aligned(&mut self, template: &[AtomView<'_>], candidate: &[AtomView<'_>]) -> bool {
        let count = template.len();
        (0..count.max(1)).any(|offset| {
            self.forward.clear();
            self.backward.clear();
            template.iter().enumerate().all(|(position, &factor)| {
                self.atoms(factor, candidate[(position + offset) % count])
            })
        })
    }

    /// Multiset of `(base signature, exponent)` pairs for positive integer
    /// powers in `factors`.
    fn power_counts(&mut self, factors: &[AtomView<'_>]) -> AHashMap<(u64, usize), usize> {
        let mut counts = AHashMap::new();
        let mut signature = Signature {
            slots: &mut self.slots,
        };
        for &factor in factors {
            if let Some((base, count)) = repeated(factor) {
                *counts.entry((signature.hash(base), count)).or_default() += 1;
            }
        }
        counts
    }

    /// `factors` with unmatched positive integer powers written as copies of
    /// their base while `shared` powers stay compressed, or `None` beyond
    /// `bound` factors.
    fn expanded<'a>(
        &mut self,
        factors: &[AtomView<'a>],
        shared: &AHashMap<(u64, usize), usize>,
        bound: usize,
    ) -> Option<Vec<AtomView<'a>>> {
        let mut keep = shared.clone();
        let mut expanded = Vec::with_capacity(bound);
        let mut signature = Signature {
            slots: &mut self.slots,
        };
        for &factor in factors {
            if let Some((base, count)) = repeated(factor) {
                let key = (signature.hash(base), count);
                if let Some(remaining) = keep.get_mut(&key)
                    && *remaining > 0
                {
                    *remaining -= 1;
                    if expanded.len() + 1 > bound {
                        return None;
                    }
                    expanded.push(factor);
                    continue;
                }
                if expanded.len() + count > bound {
                    return None;
                }
                expanded.extend(iter::repeat_n(base, count));
            } else {
                if expanded.len() + 1 > bound {
                    return None;
                }
                expanded.push(factor);
            }
        }
        Some(expanded)
    }

    fn atoms(&mut self, template: AtomView<'_>, candidate: AtomView<'_>) -> bool {
        if template
            .get_symbol()
            .is_some_and(|symbol| SPENSO_TAG.is_scalar_metadata(symbol))
        {
            return template == candidate;
        }
        if self
            .slots
            .parse_representation::<LibraryRep>(template)
            .is_ok()
        {
            return template == candidate;
        }
        match (template, candidate) {
            (AtomView::Fun(template_function), AtomView::Fun(candidate_function)) => {
                if template_function.get_symbol() != candidate_function.get_symbol()
                    || template_function.get_nargs() != candidate_function.get_nargs()
                {
                    return false;
                }
                if self.rebinds(template, candidate) {
                    self.within_closed_region(|witness| {
                        witness.calls(template_function, candidate_function)
                    })
                } else {
                    self.calls(template_function, candidate_function)
                }
            }
            (AtomView::Add(template), AtomView::Add(candidate)) => {
                template.get_nargs() == candidate.get_nargs()
                    && template
                        .iter()
                        .zip(candidate.iter())
                        .all(|(left, right)| self.atoms(left, right))
            }
            (AtomView::Mul(template), AtomView::Mul(candidate)) => {
                template.get_nargs() == candidate.get_nargs()
                    && template
                        .iter()
                        .zip(candidate.iter())
                        .all(|(left, right)| self.atoms(left, right))
            }
            (AtomView::Pow(template), AtomView::Pow(candidate)) => {
                let (base, exponent) = template.get_base_exp();
                let (other_base, other_exponent) = candidate.get_base_exp();
                self.atoms(base, other_base) && self.atoms(exponent, other_exponent)
            }
            _ => template == candidate,
        }
    }

    /// Compare the arguments of two calls of one head in written order.
    fn calls(&mut self, template: FunView<'_>, candidate: FunView<'_>) -> bool {
        let symbol = template.get_symbol();
        template
            .iter()
            .zip(candidate.iter())
            .enumerate()
            .all(|(position, (left, right))| self.arguments(symbol, position, left, right))
    }

    /// Whether two `dot` or `bracket` calls, of which one writes a port
    /// label, are closed regions per their retained interfaces. Such a
    /// region binds the label privately, shadowing the port, as `Q_i` of
    /// `S_i dot(Q_i, P)`, so it is compared with a renaming of its own.
    fn rebinds(&mut self, template: AtomView<'_>, candidate: AtomView<'_>) -> bool {
        if self.closed
            || !template
                .get_symbol()
                .is_some_and(|symbol| symbol == SPENSO_TAG.dot || symbol == SPENSO_TAG.bracket)
        {
            return false;
        }
        let ports = &self.ports;
        let mut shadows = false;
        for region in [template, candidate] {
            ExplicitIndexOccurrences::visit_written_slot_uses(
                region,
                &mut self.slots,
                &mut |slot, _| shadows |= ports.count(slot) > 0,
            );
        }
        shadows
            && [template, candidate].into_iter().all(|region| {
                self.source
                    .admitted_interface(region)
                    .is_some_and(|interface| interface.logical_slots().is_empty())
            })
    }

    /// Run `compare` with a renaming local to a closed region, which ignores
    /// the ports and the renaming outside.
    fn within_closed_region(&mut self, compare: impl FnOnce(&mut Self) -> bool) -> bool {
        let forward = mem::take(&mut self.forward);
        let backward = mem::take(&mut self.backward);
        self.closed = true;
        let renames = compare(self);
        self.forward = forward;
        self.backward = backward;
        self.closed = false;
        renames
    }

    /// Only a constructor's structural ports introduce slots. Arithmetic
    /// factors, scalar metadata and bare slots, such as the slot operand of
    /// a broadcast, have no authority to bind a label.
    fn arguments(
        &mut self,
        symbol: Symbol,
        position: usize,
        left: AtomView<'_>,
        right: AtomView<'_>,
    ) -> bool {
        if !InterfaceInference::explicit_index_argument(symbol, left, &mut self.slots) {
            return left == right;
        }
        match (
            self.slots.parse::<LibraryRep, AbstractIndex>(left),
            self.slots.parse::<LibraryRep, AbstractIndex>(right),
        ) {
            (Ok(template), Ok(candidate))
                if InterfaceInference::structural_port_position(symbol, position) =>
            {
                self.slot(template, candidate)
            }
            (Ok(_), Ok(_)) => left == right,
            (Err(_), Err(_)) => self.atoms(left, right),
            _ => false,
        }
    }

    /// Preserve space, variance and port labels outside closed regions.
    /// Other labels must match one to one in both directions.
    fn slot(&mut self, template: SlotKey, candidate: SlotKey) -> bool {
        if template.rep() != candidate.rep() {
            return false;
        }
        let template = template.rep().base().slot(template.aind());
        let candidate = candidate.rep().base().slot(candidate.aind());
        if !self.closed && (self.ports.count(template) > 0 || self.ports.count(candidate) > 0) {
            return template == candidate;
        }
        *self.forward.entry(template).or_insert(candidate) == candidate
            && *self.backward.entry(candidate).or_insert(template) == template
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dirac::AGS;
    use crate::test_support;
    use spenso::tensor_symbol;
    use std::sync::OnceLock;
    use symbolica::parser::ParseSettings;
    use symbolica::{function, symbol};

    type Value = SymbolicTensor<PartialStructure>;

    /// Register every head with its attributes before a source names it.
    fn initialize() {
        test_support::test_initialize();
        for head in ["F", "T", "U", "V", "W", "X"] {
            let _ = SPENSO_TAG.tensor_symbol(&format!("dummycoll::{head}"));
        }
        for vector in ["p", "q", "r", "Q"] {
            let _ = SPENSO_TAG.rank_one_tensor_symbol(&format!("dummycoll::{vector}"));
        }
        let _ = (
            AGS.gamma,
            tensor_symbol!("dummycoll::A"; Antisymmetric),
            symbol!("dummycoll::s"; Scalar),
            normalized_head(),
            broadcast_head(),
        );
    }

    /// A head with a user normalizer, registered once.
    fn normalized_head() -> Symbol {
        static HEAD: OnceLock<Symbol> = OnceLock::new();
        *HEAD.get_or_init(|| tensor_symbol!("dummycoll::N", norm = |_, _| {}))
    }

    fn admit(source: &str) -> Value {
        initialize();
        let atom = Atom::parse(source, "spenso", ParseSettings::symbolica())
            .unwrap_or_else(|error| panic!("{error}: {source}"));
        SymbolicTensor::infer(atom).unwrap()
    }

    fn summands(expression: &Atom) -> usize {
        match expression.as_view() {
            _ if expression.is_zero() => 0,
            AtomView::Add(sum) => sum.get_nargs(),
            _ => 1,
        }
    }

    /// Compare the canonical value, summand count and interface with the oracle.
    fn collect(source: &str) -> (Value, Value, CollectionStats) {
        let input = admit(source);
        let collected = input.collect_dummies().unwrap();
        let stats = LAST_STATS.with(Cell::get);
        let oracle = input.canonize().unwrap();
        assert_eq!(
            collected.canonize().unwrap().expression,
            oracle.expression,
            "collected {}",
            collected.expression
        );
        assert_eq!(
            summands(&collected.expression),
            summands(&oracle.expression),
            "collected {}; canonical {}",
            collected.expression,
            oracle.expression
        );
        assert_eq!(collected.structure, input.structure);
        (input, collected, stats)
    }

    fn stats(deferred: usize, witnessed: usize, canonized: usize) -> CollectionStats {
        CollectionStats {
            deferred,
            witnessed,
            canonized,
        }
    }

    #[test]
    fn collect_dummies_merges_renamed_summands_into_a_written_one() {
        let (input, collected, counts) = collect(
            "dummycoll::T(mink(4,mu),mink(4,a))*dummycoll::U(mink(4,a),mink(4,b))\
             *dummycoll::p(mink(4,b))
            + 3*dummycoll::T(mink(4,mu),mink(4,c))*dummycoll::U(mink(4,c),mink(4,a))\
             *dummycoll::p(mink(4,a))",
        );
        assert_eq!(counts, stats(0, 2, 0));
        let AtomView::Add(sum) = input.expression.as_view() else {
            panic!("two written summands")
        };
        let written = sum
            .iter()
            .map(|term| Atom::product(Summand::new(term).factors))
            .collect::<Vec<_>>();
        assert!(
            written
                .iter()
                .any(|term| collected.expression == term.clone() * Atom::num(4)),
            "{}",
            collected.expression
        );
        assert_eq!(collected.rank(), 1);
    }

    #[test]
    fn collect_dummies_cancels_to_a_ranked_zero() {
        let (input, collected, counts) = collect(
            "dummycoll::T(mink(4,mu),mink(4,a))*dummycoll::p(mink(4,a))
            - dummycoll::T(mink(4,mu),mink(4,b))*dummycoll::p(mink(4,b))",
        );
        assert_eq!(counts, stats(0, 2, 0));
        assert!(collected.is_zero());
        assert_eq!(collected.rank(), 1);
        assert!(collected.same_collision_history(&input).unwrap());
    }

    #[test]
    fn collect_dummies_merges_repeated_heads_told_apart_by_scalar_parameters() {
        // Dirac matrices along one line, slashed by distinct loop momenta, as
        // in the stored gammaloop numerators. The second summand relabels the
        // whole line, so its matrices are written in another order.
        let line = |[i, j, k, e, f]: [&str; 5]| {
            format!(
                "dummycoll::Q(5,mink(D,{e}))*dummycoll::Q(6,mink(D,{f}))\
                 *spenso::gamma(bis(4,{i}),bis(4,{j}),mink(D,{e}))\
                 *spenso::gamma(bis(4,{j}),bis(4,{k}),mink(D,{f}))\
                 *spenso::gamma(bis(4,{k}),bis(4,{i}),mink(D,nu))"
            )
        };
        let (_, collected, counts) = collect(&format!(
            "{} - {}",
            line(["h1", "h2", "h3", "e1", "e2"]),
            line(["h9", "h7", "h8", "e4", "e3"]),
        ));
        assert_eq!(counts, stats(0, 2, 0));
        assert!(collected.is_zero());
        assert_eq!(collected.rank(), 1);
    }

    #[test]
    fn collect_dummies_keeps_summands_without_partners_untouched() {
        let (input, collected, counts) = collect(
            "dummycoll::Q(5,mink(D,e))*dummycoll::p(mink(D,e))
            + dummycoll::Q(6,mink(D,e))*dummycoll::p(mink(D,e))",
        );
        assert_eq!(counts, stats(2, 0, 0));
        assert_eq!(collected.expression, input.expression);
    }

    #[test]
    fn collect_dummies_canonizes_groups_whose_wiring_differs() {
        // These terms have the same factors with different wiring. They
        // share a signature, but the explicit comparison must fail.
        let (input, collected, counts) = collect(
            "dummycoll::U(mink(4,a),mink(4,b))*dummycoll::p(mink(4,a))*dummycoll::q(mink(4,b))
            + dummycoll::U(mink(4,b),mink(4,a))*dummycoll::p(mink(4,a))*dummycoll::q(mink(4,b))",
        );
        assert_eq!(counts, stats(0, 0, 2));
        assert_eq!(summands(&collected.expression), 2);
        assert_eq!(collected.canonize().unwrap(), input.canonize().unwrap());
    }

    #[test]
    fn collect_dummies_aligns_rotated_cyclic_words() {
        // Labels change the starting matrix of the second trace. Distinct
        // slashed momenta forbid the unrotated match.
        let trace = |[a, b, c]: [&str; 3]| {
            format!(
                "spenso::gamma(bis(4,{a}),bis(4,{b}),dummycoll::p(mink(4)))\
                 *spenso::gamma(bis(4,{b}),bis(4,{c}),dummycoll::q(mink(4)))\
                 *spenso::gamma(bis(4,{c}),bis(4,{a}),dummycoll::r(mink(4)))"
            )
        };
        let (_, collected, counts) = collect(&format!(
            "{} + {}",
            trace(["cyc_a", "cyc_b", "cyc_c"]),
            trace(["cyc_b", "cyc_c", "cyc_a"]),
        ));
        assert_eq!(counts, stats(0, 2, 0));
        assert_eq!(summands(&collected.expression), 1);
    }

    #[test]
    fn collect_dummies_keeps_ports_and_variance_exact() {
        // The port label `a` also names a Lorentz dummy, which alone is
        // renamed. The last summand raises the other ends of its colour
        // edges, so preserving variance keeps it separate.
        let (_, collected, counts) = collect(
            "dummycoll::T(bis(4,a),mink(4,a))*dummycoll::p(mink(4,a))\
             *dummycoll::U(cof(3,i),dind(cof(3,j)))*dummycoll::V(cof(3,j),dind(cof(3,i)))
            - dummycoll::T(bis(4,a),mink(4,b))*dummycoll::p(mink(4,b))\
             *dummycoll::U(cof(3,k),dind(cof(3,l)))*dummycoll::V(cof(3,l),dind(cof(3,k)))
            + dummycoll::T(bis(4,a),mink(4,c))*dummycoll::p(mink(4,c))\
             *dummycoll::U(dind(cof(3,m)),cof(3,n))*dummycoll::V(dind(cof(3,n)),cof(3,m))",
        );
        assert_eq!(counts, stats(1, 2, 0));
        assert_eq!(summands(&collected.expression), 1);
        assert_eq!(collected.rank(), 1);
    }

    #[test]
    fn collect_dummies_checks_signed_zeros_even_with_matching_summands() {
        let (_, collected, counts) = collect(
            "dummycoll::A(mink(4,1),mink(4,2))*dummycoll::p(mink(4,1))*dummycoll::p(mink(4,2))
            + dummycoll::A(mink(4,3),mink(4,4))*dummycoll::p(mink(4,3))*dummycoll::p(mink(4,4))",
        );
        assert_eq!(counts, stats(0, 0, 2));
        assert!(collected.is_zero());
    }

    #[test]
    fn collect_dummies_canonizes_isolated_antisymmetric_summands() {
        let (_, collected, counts) = collect(
            "dummycoll::A(mink(4,a),mink(4,b),mink(4,c))*dummycoll::p(mink(4,a))\
             *dummycoll::p(mink(4,b))*dummycoll::q(mink(4,c))",
        );
        assert_eq!(counts, stats(0, 0, 1));
        assert!(collected.is_zero());
        // An antisymmetric contraction which cancels only up to its sign.
        let (_, collected, counts) = collect(
            "dummycoll::A(mink(4,a),mink(4,b),mink(4,c))*dummycoll::p(mink(4,a))\
             *dummycoll::q(mink(4,b))*dummycoll::r(mink(4,c))
            + dummycoll::A(mink(4,a),mink(4,b),mink(4,c))*dummycoll::p(mink(4,b))\
             *dummycoll::q(mink(4,a))*dummycoll::r(mink(4,c))",
        );
        assert_eq!(counts, stats(0, 0, 2));
        assert!(collected.is_zero());
    }

    #[test]
    fn collect_dummies_preserves_bare_representation_literals() {
        for source in [
            "mink(4,1) - mink(4,2)",
            "dummycoll::p(mink(4,mu))*mink(4,1) - dummycoll::p(mink(4,mu))*mink(4,2)",
            "dummycoll::p(mink(4,mu))*(x+mink(4,1)) - dummycoll::p(mink(4,mu))*(x+mink(4,2))",
        ] {
            let input = admit(source);
            assert!(!input.is_zero());
            assert!(
                input.collect_dummies().unwrap().same_value(&input),
                "{source}"
            );

            // A hash collision must never turn the two literals into a
            // renaming, even if both summands reach the exact comparison.
            let AtomView::Add(sum) = input.expression.as_view() else {
                panic!("expected two summands in {source}")
            };
            let terms = sum.iter().map(Summand::new).collect::<Vec<_>>();
            let mut plan = Plan::default();
            plan.resolve(&terms, &[0, 1], &mut Witness::new(&input));
            assert!(plan.merged.is_empty());
        }
    }

    #[test]
    fn collect_dummies_keeps_scalar_metadata_opaque() {
        // Renaming a tensor dummy leaves index-shaped scalar data untouched.
        let (input, collected, counts) = collect(
            "dummycoll::T(mink(4,a))*dummycoll::p(mink(4,a))*dummycoll::s(mink(4,a))
            + dummycoll::T(mink(4,b))*dummycoll::p(mink(4,b))*dummycoll::s(mink(4,b))",
        );
        assert_eq!(counts, stats(2, 0, 0));
        assert_eq!(collected.expression, input.expression);
        let (_, collected, counts) = collect(
            "dummycoll::T(mink(4,a))*dummycoll::p(mink(4,a))*dummycoll::s(mink(4,z))
            + dummycoll::T(mink(4,b))*dummycoll::p(mink(4,b))*dummycoll::s(mink(4,z))",
        );
        assert_eq!(counts, stats(0, 2, 0));
        assert_eq!(summands(&collected.expression), 1);
    }

    #[test]
    fn collect_dummies_canonizes_sums_with_user_normalizers() {
        let (_, collected, counts) = collect(
            "dummycoll::N(mink(4,a))*dummycoll::p(mink(4,a))
            + dummycoll::N(mink(4,b))*dummycoll::p(mink(4,b))
            + dummycoll::T(mink(4,c))*dummycoll::p(mink(4,c))",
        );
        assert_eq!(counts, stats(0, 0, 3));
        assert_eq!(summands(&collected.expression), 2);
    }

    #[test]
    fn collect_dummies_leaves_positional_ports_unchanged() {
        // Exchanging the contracted vectors exchanges the positional axes,
        // so these summands cannot cancel.
        let input = admit(
            "dummycoll::T(mink(4,i),mink(4))*dummycoll::T(mink(4,j),mink(4))\
             *dummycoll::p(mink(4,i))*dummycoll::q(mink(4,j))
            - dummycoll::T(mink(4,i),mink(4))*dummycoll::T(mink(4,j),mink(4))\
             *dummycoll::p(mink(4,j))*dummycoll::q(mink(4,i))",
        );
        assert!(input.structure.has_unresolved_ports());
        assert_eq!(input.collect_dummies().unwrap(), input);
    }

    /// A broadcast head, whose direct slot operand is a bare scalar literal.
    fn broadcast_head() -> Symbol {
        symbol!("dummycoll::B", tags = [SPENSO_TAG.broadcast.clone()])
    }

    fn parse(source: &str) -> Atom {
        initialize();
        Atom::parse(source, "spenso", ParseSettings::symbolica())
            .unwrap_or_else(|error| panic!("{error}: {source}"))
    }

    /// The Lorentz slot `mink(4, label)`.
    fn lorentz(label: &str) -> String {
        format!("mink(4,{label})")
    }

    /// The base key of the Lorentz slot `label`.
    fn key(label: &str) -> SlotKey {
        let slot = SlotMatcher::default()
            .parse::<LibraryRep, AbstractIndex>(parse(&lorentz(label)).as_view())
            .unwrap();
        slot.rep().base().slot(slot.aind())
    }

    /// The retained uses of the Lorentz slot `label` in the history of `value`.
    fn history(value: &Value, label: &str) -> usize {
        value
            .explicit_index_occurrences()
            .unwrap()
            .count(key(label))
    }

    /// Which of `labels` the collapsed `value` binds, by its recorded pair.
    fn recorded<'l>(value: &Value, labels: [&'l str; 2]) -> &'l str {
        let [first, second] = labels;
        if history(value, first) == 2 {
            first
        } else {
            assert_eq!(history(value, second), 2, "{}", value.expression);
            second
        }
    }

    /// The written uses of the Lorentz slot `label` scoped under `owner`.
    fn scoped_uses(value: &Value, label: &str, owner: Symbol) -> usize {
        let key = key(label);
        test_support::written_uses(value, key.rep().slot(key.aind().scoped(owner)))
    }

    /// The producer which the private owners of `value` record for `label`.
    fn owner(value: &Value, label: &str) -> Option<Symbol> {
        value
            .proofs
            .private_owners
            .as_ref()
            .and_then(|owners| owners.owner_of(key(label)))
    }

    /// The producer owners `a`, `b` and `c` of the owner tests.
    fn owners() -> [Symbol; 3] {
        ["a", "b", "c"].map(|name| symbol!(&format!("dummycoll::owner_{name}")))
    }

    /// `source` admitted and claimed by `owner`.
    fn claimed(source: &str, owner: Symbol) -> Value {
        admit(source).claim_private_indices(owner).unwrap()
    }

    /// The closed Lorentz pair `p_i q^i` written with `label`.
    fn pair(label: &str) -> String {
        let slot = lorentz(label);
        format!("dummycoll::p({slot})*dummycoll::q({slot})")
    }

    /// The vector `V_i` with the Lorentz port `label`.
    fn vector(label: &str) -> Value {
        admit(&format!("dummycoll::V({})", lorentz(label)))
    }

    /// The sum of the separately admitted `sources`, whose private pairs are
    /// scoped in their summands and absent from the history of the sum.
    fn typed_sum(sources: &[&str]) -> Value {
        sources
            .iter()
            .map(|source| admit(source))
            .reduce(|sum, summand| sum.try_add(&summand).unwrap())
            .unwrap()
    }

    /// Assert that `product` keeps the Lorentz port `label` beside a pair
    /// of that name which was renamed apart.
    fn assert_port_kept(product: &Value, label: &str) {
        let key = key(label);
        test_support::assert_port_kept_beside_renamed_pair(product, key.rep().slot(key.aind()));
    }

    /// Assert that `value` certifies a normalized product spelling only when
    /// normalizing it changes nothing.
    fn assert_honest_normalization_certificate(value: &Value) {
        if value.proofs.normalized_product.get() == Some(&true) {
            assert_eq!(
                Value::normalize_products(value.expression.as_view()).into_owned(),
                value.expression,
                "falsely certified"
            );
        }
    }

    /// The typed square `F_k F_k` of a non-self-dual colour port, which
    /// normalizes to the rank-two `F_k^2` that raw admission rejects.
    fn typed_square() -> Value {
        let f_k = admit("dummycoll::F(cof(3,k))");
        let square = f_k.multiply(&f_k).unwrap();
        assert!(
            matches!(square.expression.as_view(), AtomView::Pow(_)),
            "{}",
            square.expression
        );
        assert!(Value::infer(square.expression.clone()).is_err());
        square
    }

    #[test]
    fn collect_dummies_witnesses_typed_squares_from_their_admitted_interface() {
        let square = typed_square();
        let times_square = |label| square.multiply(&admit(&pair(label))).unwrap();
        let sum = times_square("i").try_add(&times_square("j")).unwrap();
        let collected = sum.collect_dummies().unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(0, 2, 0));
        assert_eq!(
            summands(&collected.expression),
            1,
            "{}",
            collected.expression
        );
        assert_eq!(collected.structure, square.structure);
        // The collapsed product exposes its pair, which a later port meets.
        let label = recorded(&collected, ["i", "j"]);
        let product = collected.multiply(&vector(label)).unwrap();
        assert_port_kept(&product, label);
        assert_eq!(product.structure.logical_slots().len(), 3);
    }

    #[test]
    fn collect_dummies_canonizes_the_cofactors_of_typed_squares() {
        let square = typed_square();
        let times_square = |source: &str| square.multiply(&admit(source)).unwrap();
        let wiring = |first: &str, second: &str| {
            format!(
                "dummycoll::U({},{})*dummycoll::p(mink(4,a))*dummycoll::q(mink(4,b))",
                lorentz(first),
                lorentz(second)
            )
        };
        let kept = times_square(&pair("c"));
        let sum = times_square(&wiring("a", "b"))
            .try_add(&times_square(&wiring("b", "a")))
            .unwrap()
            .try_add(&kept)
            .unwrap();
        // The network canonizer rejects the typed square itself.
        assert!(sum.canonize().is_err());
        let collected = sum.collect_dummies().unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(1, 0, 2));
        assert_eq!(collected.structure, square.structure);
        let cofactors = admit(&format!("{} + {}", wiring("a", "b"), wiring("b", "a")))
            .canonize()
            .unwrap();
        let AtomView::Add(canonical) = cofactors.expression.as_view() else {
            panic!("distinct wirings stay apart: {}", cofactors.expression)
        };
        let expected = Atom::sum(
            canonical
                .iter()
                .map(|term| Atom::product([square.expression.as_view(), term]))
                .chain([kept.expression.clone()]),
        );
        assert_eq!(collected.expression, expected);

        // A cofactor which cancels by antisymmetry leaves a ranked zero with
        // the ports of the square and no private history.
        let vanishing = times_square(
            "dummycoll::A(mink(4,a),mink(4,b),mink(4,c))\
             *dummycoll::p(mink(4,a))*dummycoll::p(mink(4,b))*dummycoll::q(mink(4,c))",
        );
        let collected = vanishing.collect_dummies().unwrap();
        assert!(collected.is_zero(), "{}", collected.expression);
        assert_eq!(collected.structure, square.structure);
        assert_eq!(history(&collected, "a"), 0);
        assert!(
            collected
                .explicit_index_occurrences()
                .unwrap()
                .same_collision_history(&ExplicitIndexOccurrences::from_interface(
                    &square.structure
                ))
        );
        // Beside a surviving summand the square stays a single product.
        let survivor = vanishing.try_add(&kept).unwrap().collect_dummies().unwrap();
        assert_eq!(survivor.expression, kept.expression);
        assert_eq!(history(&survivor, "c"), 2);
    }

    #[test]
    fn collapsed_sums_record_their_flat_pair() {
        for sum in [
            typed_sum(&[&pair("i"), &pair("j")]),
            admit(&format!("{} + {}", pair("i"), pair("j"))),
        ] {
            let collected = sum.collect_dummies().unwrap();
            let label = recorded(&collected, ["i", "j"]);
            assert_eq!(collected.expression, parse(&pair(label)) * Atom::num(2));
            assert_honest_normalization_certificate(&collected);
            let vector = vector(label);
            for product in [
                collected.multiply(&vector).unwrap(),
                vector.multiply(&collected).unwrap(),
                Value::multiply_many([&collected, &vector]).unwrap(),
            ] {
                assert_port_kept(&product, label);
            }
        }
    }

    #[test]
    fn cancelled_sums_retire_private_history_and_owners() {
        let [a, ..] = owners();
        // `A_{ijl} p^x q^y r^l` with the vectors' labels `x` and `y`.
        let antisymmetric = |[x, y]: [&str; 2]| {
            format!(
                "dummycoll::A(mink(4,i),mink(4,j),mink(4,l))\
                 *dummycoll::p({})*dummycoll::q({})*dummycoll::r(mink(4,l))",
                lorentz(x),
                lorentz(y)
            )
        };
        let ranked = |label: &str| {
            let slot = lorentz(label);
            format!("dummycoll::T(mink(4,mu),{slot})*dummycoll::p({slot})")
        };
        let cases = [
            // Witnessed scalar and ranked cancellations.
            (admit(&pair("i")).try_sub(&admit(&pair("j"))).unwrap(), 0),
            (
                admit(&ranked("i")).try_sub(&admit(&ranked("j"))).unwrap(),
                1,
            ),
            // A signed cancellation which only the canonizer finds.
            (
                admit(&format!(
                    "{} + {}",
                    antisymmetric(["i", "j"]),
                    antisymmetric(["j", "i"])
                )),
                0,
            ),
        ];
        for (source, rank) in cases {
            assert!(!source.is_zero());
            for input in [source.clone(), source.claim_private_indices(a).unwrap()] {
                let collected = input.collect_dummies().unwrap();
                assert!(collected.is_zero(), "{}", collected.expression);
                assert_eq!(collected.rank(), rank);
                assert!(collected.proofs.private_owners.is_none());
                for dummy in ["i", "j"] {
                    assert_eq!(history(&collected, dummy), 0, "{}", input.expression);
                }
                // A former dummy is free to become a port of the zero.
                let product = collected.multiply(&vector("i")).unwrap();
                assert!(product.is_zero());
                assert_eq!(product.rank(), rank + 1);
                assert_eq!(history(&product, "i"), 1);
            }
        }
    }

    #[test]
    fn collect_dummies_combines_kept_witnessed_and_canonized_summands() {
        let (_, collected, counts) = collect(
            "dummycoll::X(mink(4,mu))
            + dummycoll::T(mink(4,mu),mink(4,a))*dummycoll::p(mink(4,a))
            + 3*dummycoll::T(mink(4,mu),mink(4,c))*dummycoll::p(mink(4,c))
            + dummycoll::U(mink(4,a),mink(4,b))*dummycoll::p(mink(4,a))*dummycoll::q(mink(4,b))\
             *dummycoll::W(mink(4,mu))
            + dummycoll::U(mink(4,b),mink(4,a))*dummycoll::p(mink(4,a))*dummycoll::q(mink(4,b))\
             *dummycoll::W(mink(4,mu))",
        );
        assert_eq!(counts, stats(1, 2, 2));
        assert_eq!(summands(&collected.expression), 4);
        assert_eq!(collected.rank(), 1);

        // Canonicalization cancels the antisymmetric summand, leaving the
        // kept or merged pair as a single product whose pair is recorded.
        let vanishing = "dummycoll::A(mink(4,a),mink(4,b),mink(4,c))\
             *dummycoll::p(mink(4,a))*dummycoll::p(mink(4,b))*dummycoll::q(mink(4,c))";
        let (k, l) = (pair("k"), pair("l"));
        for (sources, counts, coefficient) in [
            (vec![k.as_str(), vanishing], stats(1, 0, 1), 1),
            (vec![k.as_str(), l.as_str(), vanishing], stats(0, 2, 1), 2),
        ] {
            let collected = typed_sum(&sources).collect_dummies().unwrap();
            assert_eq!(LAST_STATS.with(Cell::get), counts);
            let label = recorded(&collected, ["k", "l"]);
            assert_eq!(
                collected.expression,
                parse(&pair(label)) * Atom::num(coefficient)
            );
            assert_port_kept(&collected.multiply(&vector(label)).unwrap(), label);
        }
    }

    #[test]
    fn witnessed_merges_keep_the_owners_of_their_written_bindings() {
        let [a, b, c] = owners();
        // Equal producers share their default owner across the merge.
        let sum = claimed(&pair("i"), a)
            .try_add(&claimed(&pair("j"), a))
            .unwrap();
        let collected = sum.collect_dummies().unwrap();
        assert_eq!(
            collected
                .proofs
                .private_owners
                .as_ref()
                .unwrap()
                .default_owner,
            Some(a)
        );
        let label = recorded(&collected, ["i", "j"]);
        let product = collected.multiply(&claimed(&pair(label), b)).unwrap();
        assert_eq!(scoped_uses(&product, label, a), 2, "{}", product.expression);
        assert_eq!(scoped_uses(&product, label, b), 2, "{}", product.expression);

        // A product of two producers records per-slot owners. The merged
        // summand keeps those of its written pairs and drops the others.
        let term = |first: &str, second: &str| {
            let slot = lorentz(second);
            claimed(&pair(first), a)
                .multiply(&claimed(
                    &format!("dummycoll::r({slot})*dummycoll::Q({slot})"),
                    b,
                ))
                .unwrap()
        };
        let collected = term("i", "j")
            .try_add(&term("k", "l"))
            .unwrap()
            .collect_dummies()
            .unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(0, 2, 0));
        let (kept, dropped) = if recorded(&collected, ["i", "k"]) == "i" {
            (["i", "j"], ["k", "l"])
        } else {
            (["k", "l"], ["i", "j"])
        };
        assert_eq!(owner(&collected, kept[0]), Some(a));
        assert_eq!(owner(&collected, kept[1]), Some(b));
        for label in dropped {
            assert_eq!(owner(&collected, label), None, "{label}");
        }
        // A later pair of a dropped key is never attributed to its producer.
        let product = collected.multiply(&claimed(&pair(dropped[0]), c)).unwrap();
        assert_ne!(owner(&product, dropped[0]), Some(a));
    }

    #[test]
    fn canonized_summands_take_only_the_default_owner() {
        let [a, b, _] = owners();
        let wiring = |first: &str, second: &str| {
            format!(
                "dummycoll::U({},{})*dummycoll::p(mink(4,a))*dummycoll::q(mink(4,b))\
                 *dummycoll::W(mink(4,mu))",
                lorentz(first),
                lorentz(second)
            )
        };
        let group = admit(&format!("{} + {}", wiring("a", "b"), wiring("b", "a")));
        let kept = admit(&format!("dummycoll::X(mink(4,mu))*{}", pair("c")));
        // Distinct producers record per-slot owners and no default.
        let collected = group
            .claim_private_indices(a)
            .unwrap()
            .try_add(&kept.claim_private_indices(b).unwrap())
            .unwrap()
            .collect_dummies()
            .unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(1, 0, 2));
        assert_eq!(owner(&collected, "c"), Some(b));
        let owners = collected.proofs.private_owners.as_ref().unwrap();
        assert_eq!(owners.default_owner, None);
        let bindings = collected.index_bindings().unwrap();
        for &slot in owners.slots.keys() {
            assert!(bindings.private().any(|bound| bound == slot), "{slot}");
        }
        // The canonical dummies, which replaced `a` and `b`, have no producer.
        for dummy in bindings.private().filter(|&slot| slot != key("c")) {
            assert_eq!(owners.owner_of(dummy), None, "{dummy}");
        }
        // A common default owner covers the canonical dummies.
        let collected = group
            .try_add(&kept)
            .unwrap()
            .claim_private_indices(a)
            .unwrap()
            .collect_dummies()
            .unwrap();
        let owners = collected.proofs.private_owners.as_ref().unwrap();
        assert_eq!(owners.default_owner, Some(a));
        for dummy in collected.index_bindings().unwrap().private() {
            assert_eq!(owners.owner_of(dummy), Some(a), "{dummy}");
        }
    }

    #[test]
    fn bare_slots_and_opaque_arguments_never_bind() {
        // Each literal writes the Lorentz slot of its label as scalar data.
        let literals: [fn(&str) -> String; 3] = [
            |label| format!("dummycoll::x^{}", lorentz(label)),
            |label| format!("dummycoll::f(dummycoll::x+{})", lorentz(label)),
            |label| format!("dummycoll::B({})", lorentz(label)),
        ];
        let ranked = |label: &str| {
            let slot = lorentz(label);
            format!("dummycoll::T(mink(4,mu),{slot})*dummycoll::p({slot})")
        };
        for (position, literal) in literals.into_iter().enumerate() {
            // Admission rejects a broadcast literal beside a pair of its
            // key, so that literal labels other dummies.
            let (body, dummies): (fn(&str) -> String, _) = if position < 2 {
                (pair, ["i", "j"])
            } else {
                (ranked, ["a", "b"])
            };
            // Literals of distinct labels keep their summands apart.
            let source = format!(
                "{}*{} + {}*{}",
                literal("i"),
                body(dummies[0]),
                literal("j"),
                body(dummies[1])
            );
            let input = admit(&source);
            let collected = input.collect_dummies().unwrap();
            assert_eq!(LAST_STATS.with(Cell::get), stats(2, 0, 0), "{source}");
            assert_eq!(collected.expression, input.expression);
            // A common literal merges, keeping its label opaque.
            let source = format!(
                "{}*{} + {}*{}",
                literal("i"),
                body(dummies[0]),
                literal("i"),
                body(dummies[1])
            );
            let collected = admit(&source).collect_dummies().unwrap();
            assert_eq!(LAST_STATS.with(Cell::get), stats(0, 2, 0), "{source}");
            let literal = parse(&literal("i"));
            assert!(
                dummies
                    .iter()
                    .any(|&dummy| collected.expression
                        == &parse(&body(dummy)) * &literal * Atom::num(2)),
                "{source}: {}",
                collected.expression
            );
        }
    }

    #[test]
    fn closed_regions_rename_bindings_which_shadow_a_port() {
        let shadowed = |label: &str| {
            format!(
                "dummycoll::T(mink(4,i))*spenso::dot(dummycoll::Q({}),dummycoll::p(mink(4)))",
                lorentz(label)
            )
        };
        let (i, j) = (shadowed("i"), shadowed("j"));
        let sum = typed_sum(&[&i, &j]);
        assert_eq!(summands(&sum.expression), 2);
        let collected = sum.collect_dummies().unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(0, 2, 0));
        assert!(
            [&i, &j]
                .iter()
                .any(|term| collected.expression == parse(term) * Atom::num(2)),
            "{}",
            collected.expression
        );
        // The port keeps its name and still meets a later partner.
        assert_eq!(collected.structure, sum.structure);
        let product = collected.multiply(&vector("i")).unwrap();
        assert!(product.is_scalar(), "{}", product.expression);
        assert_eq!(test_support::written_uses(&product, key("i")), 2);
    }

    #[test]
    fn closed_powers_and_dots_merge_by_their_bindings() {
        let bracket = |label: &str| function!(SPENSO_TAG.bracket, parse(&pair(label)));
        let explicit_dot = |label: &str| {
            let slot = lorentz(label);
            parse(&format!(
                "spenso::dot(dummycoll::Q({slot}),dummycoll::p({slot}))"
            ))
        };
        let admitted_sum = |left: &Atom, right: &Atom| {
            Value::infer(left.clone())
                .unwrap()
                .try_add(&Value::infer(right.clone()).unwrap())
                .unwrap()
        };
        let declared_sum = |left: &Atom, right: &Atom| {
            Value::from_declared_parts(left + right, PartialStructure::from_logical_slots([]))
                .unwrap()
        };
        let squares = (
            bracket("i").pow(Atom::num(2)),
            bracket("j").pow(Atom::num(2)),
        );
        let dots = (explicit_dot("i"), explicit_dot("j"));
        let brackets = (bracket("i"), bracket("j"));
        let vector = vector("i");
        // A closed power keeps its pair scoped beside a port of that name;
        // a bracket, finished away, and a dot expose theirs.
        for ((left, right), sum, exposed) in [
            (&squares, admitted_sum(&squares.0, &squares.1), false),
            (&dots, admitted_sum(&dots.0, &dots.1), true),
            // Admission would drop the brackets of an unfinished spelling.
            (&brackets, declared_sum(&brackets.0, &brackets.1), true),
        ] {
            let collected = sum.collect_dummies().unwrap();
            assert_eq!(
                LAST_STATS.with(Cell::get),
                stats(0, 2, 0),
                "{}",
                sum.expression
            );
            assert!(
                collected.expression == left * Atom::num(2)
                    || collected.expression == right * Atom::num(2),
                "{}",
                collected.expression
            );
            assert_honest_normalization_certificate(&collected);
            for product in [
                collected.multiply(&vector).unwrap(),
                vector.multiply(&collected).unwrap(),
            ] {
                assert_eq!(product.structure, vector.structure);
                let admitted = Value::infer(product.expression.clone()).unwrap();
                assert_eq!(admitted.structure, vector.structure);
                if exposed {
                    assert_port_kept(&product, "i");
                }
            }
        }
        // An unfinished spelling has no partner and stays unchanged.
        let unfinished = declared_sum(&parse(&pair("i")), &bracket("i"));
        let collected = unfinished.collect_dummies().unwrap();
        assert_eq!(collected, unfinished);
        assert_honest_normalization_certificate(&collected);
        assert_port_kept(&collected.multiply(&vector).unwrap(), "i");
    }

    /// The generated dummy `Dummy(index)` in the representation of the slot
    /// `example`, with its base key.
    fn dummy_slot(example: &str, index: usize) -> (Atom, SlotKey) {
        let slot = SlotMatcher::default()
            .parse::<LibraryRep, AbstractIndex>(parse(example).as_view())
            .unwrap();
        let dummy = slot
            .rep()
            .slot::<AbstractIndex, _>(AbstractIndex::Dummy(index));
        (dummy.to_atom(), dummy.rep().base().slot(dummy.aind()))
    }

    #[test]
    fn closed_powers_shadowing_ports_cancel_as_a_whole() {
        // The bracket binds `i` and `j` privately, shadowing the ports of
        // `T_i U_j`, and vanishes by antisymmetry.
        let vanishing = function!(
            SPENSO_TAG.bracket,
            parse(
                "dummycoll::A(mink(4,i),mink(4,j))*dummycoll::p(mink(4,i))\
                 *dummycoll::p(mink(4,j))"
            )
        );
        let source =
            parse("dummycoll::T(mink(4,i))*dummycoll::U(mink(4,j))") * vanishing.pow(Atom::num(2));
        let input = Value::infer(source).unwrap();
        assert!(!input.is_zero());
        assert_eq!(input.rank(), 2, "{}", input.expression);
        let collected = input.collect_dummies().unwrap();
        assert!(collected.is_zero(), "{}", collected.expression);
        assert_eq!(collected.structure, input.structure);
    }

    #[test]
    fn canonical_cofactors_never_reuse_the_ports_of_their_powers() {
        initialize();
        // A typed square on the generated dummy `Dummy(0)`, which the
        // canonizer also assigns to the pair of the cofactor.
        let (d, d_key) = dummy_slot("cof(3,x)", 0);
        let f_d = Value::infer(function!(symbol!("dummycoll::F"), d)).unwrap();
        let square = f_d.multiply(&f_d).unwrap();
        assert!(matches!(square.expression.as_view(), AtomView::Pow(_)));
        // The user normalizer of `N` sends the summand to canonicalization.
        let contraction = admit("dummycoll::N(cof(3,a))*dummycoll::V(dind(cof(3,a)))");
        let product = square.multiply(&contraction).unwrap();
        let collected = product.collect_dummies().unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(0, 0, 1));
        assert_eq!(collected.structure, square.structure);
        assert_eq!(
            test_support::written_uses(&collected, d_key),
            test_support::written_uses(&square, d_key),
            "{}",
            collected.expression
        );
    }

    #[test]
    fn canonical_dummies_never_inherit_unrelated_owners() {
        let [a, ..] = owners();
        let wiring = |first: &str, second: &str| {
            format!(
                "dummycoll::U({},{})*dummycoll::p(mink(4,a))*dummycoll::q(mink(4,b))\
                 *dummycoll::W(mink(4,mu))",
                lorentz(first),
                lorentz(second)
            )
        };
        let group = admit(&format!("{} + {}", wiring("a", "b"), wiring("b", "a")));
        // `X_mu r_d Q^d` on the generated dummy `Dummy(0)`, which the
        // canonizer also assigns to the group.
        let (d, d_key) = dummy_slot("mink(4,x)", 0);
        let owned_pair = |slot: &Atom| {
            parse("dummycoll::X(mink(4,mu))")
                * function!(symbol!("dummycoll::r"), slot)
                * function!(symbol!("dummycoll::Q"), slot)
        };
        let claimed = |atom: Atom| {
            Value::infer(atom)
                .unwrap()
                .claim_private_indices(a)
                .unwrap()
        };
        let owner_of = |value: &Value, dummy: SlotKey| {
            value
                .proofs
                .private_owners
                .as_ref()
                .and_then(|owners| owners.owner_of(dummy))
        };

        // The owned summands cancel, so no canonical dummy has a producer.
        let cancelling = claimed(owned_pair(&d) - owned_pair(&parse(&lorentz("j"))));
        assert_eq!(owner_of(&cancelling, d_key), Some(a));
        let collected = group
            .try_add(&cancelling)
            .unwrap()
            .collect_dummies()
            .unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(0, 2, 2));
        assert_eq!(summands(&collected.expression), 2);
        for dummy in collected.index_bindings().unwrap().private() {
            assert_eq!(owner_of(&collected, dummy), None, "{dummy}");
        }

        // A surviving owned `Dummy(0)` keeps its producer and its spelling,
        // while the canonical dummies beside it take other names.
        let collected = group
            .try_add(&claimed(owned_pair(&d)))
            .unwrap()
            .collect_dummies()
            .unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(1, 0, 2));
        assert_eq!(owner_of(&collected, d_key), Some(a));
        assert_eq!(
            test_support::written_uses(&collected, d_key),
            2,
            "{}",
            collected.expression
        );
        for dummy in collected.index_bindings().unwrap().private() {
            if dummy != d_key {
                assert_eq!(owner_of(&collected, dummy), None, "{dummy}");
            }
        }
    }

    #[test]
    fn repeated_factors_share_a_signature_across_index_spellings() {
        initialize();
        let head = symbol!("dummycoll::h", tags = [SPENSO_TAG.index.clone()]);
        let lorentz = key("x").rep();
        let p = |index: Atom| function!(symbol!("dummycoll::p"), lorentz.to_symbolic([index]));
        // Spenso reads `h(7)` and `h(7,0)` as one index, while Symbolica keeps
        // their product apart from the power `p_j^2`. The network canonizer
        // rejects the two spellings, so the witness must prove the renaming.
        let source =
            p(function!(head, 7)) * p(function!(head, 7, 0)) - p(parse("j")).pow(Atom::num(2));
        let input = Value::infer(source).unwrap();
        assert_eq!(summands(&input.expression), 2, "{}", input.expression);
        let collected = input.collect_dummies().unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(0, 2, 0));
        assert!(collected.is_zero(), "{}", collected.expression);
        assert_eq!(collected.structure, input.structure);
    }

    #[test]
    fn cancelled_owners_do_not_survive_through_bare_slots() {
        let [a, ..] = owners();
        let cancelling = admit(&format!("{} - {}", pair("1"), pair("2")))
            .claim_private_indices(a)
            .unwrap();
        let bare_survivor = admit("mink(4,1)*dummycoll::q(mink(4,3))^2");
        let collected = cancelling
            .try_add(&bare_survivor)
            .unwrap()
            .collect_dummies()
            .unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(1, 2, 0));
        assert_eq!(
            summands(&collected.expression),
            1,
            "{}",
            collected.expression
        );
        let owner = collected
            .proofs
            .private_owners
            .as_ref()
            .and_then(|owners| owners.owner_of(key("1")));
        assert_eq!(owner, None);

        // Adding a fresh unowned pair on `1` and multiplying by `p_1` must not
        // scope that pair under the cancelled producer `a`.
        let added = collected.try_add(&admit(&pair("1"))).unwrap();
        let product = added.multiply(&vector("1")).unwrap();
        let expected = bare_survivor
            .try_add(&admit(&pair("1")))
            .unwrap()
            .multiply(&vector("1"))
            .unwrap();
        assert_eq!(
            test_support::written_uses(&product, key("1").rep().slot(key("1").aind().scoped(a))),
            0,
            "{}",
            product.expression
        );
        assert!(product.same_value(&expected), "{}", product.expression);
    }

    #[test]
    fn multiplicity_aware_witness_handles_equal_factor_counts_and_common_powers() {
        initialize();
        let head = symbol!("dummycoll::h", tags = [SPENSO_TAG.index.clone()]);
        let lorentz = key("x").rep();
        let p = |index: Atom| function!(symbol!("dummycoll::p"), lorentz.to_symbolic([index]));
        let q = |index: Atom| function!(symbol!("dummycoll::q"), lorentz.to_symbolic([index]));

        // Both sides have 3 written factors, so ordinary alignment fails before
        // expanding powers.
        let equal_counts = Value::infer(
            p(function!(head, 7)) * p(function!(head, 7, 0)) * q(parse("2")).pow(Atom::num(2))
                - p(parse("1")).pow(Atom::num(2))
                    * q(function!(head, 8))
                    * q(function!(head, 8, 0)),
        )
        .unwrap();
        let collected = equal_counts.collect_dummies().unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(0, 2, 0));
        assert!(collected.is_zero(), "{}", collected.expression);

        // A high-exponent common closed power stays compressed so expanding it
        // cannot exhaust the witness factor bound.
        let closed = Value::infer(parse(&pair("3")))
            .unwrap()
            .pow(&Value::infer(Atom::num(4)).unwrap())
            .unwrap();
        let left = closed
            .multiply(&Value::infer(p(function!(head, 7)) * p(function!(head, 7, 0))).unwrap())
            .unwrap();
        let right = closed
            .multiply(&Value::infer(p(parse("1")).pow(Atom::num(2))).unwrap())
            .unwrap();
        let collected = left.try_sub(&right).unwrap().collect_dummies().unwrap();
        assert_eq!(LAST_STATS.with(Cell::get), stats(0, 2, 0));
        assert!(collected.is_zero(), "{}", collected.expression);
    }

    #[test]
    fn typed_square_of_a_sum_cancels_signed_zero_cofactor() {
        initialize();
        let _ = SPENSO_TAG.tensor_symbol("dummycoll::G");
        let sum = admit("dummycoll::F(cof(3,k)) + dummycoll::G(cof(3,k))");
        let square = sum.multiply(&sum).unwrap();
        assert!(
            matches!(square.expression.as_view(), AtomView::Pow(_)),
            "{}",
            square.expression
        );
        let vanishing = admit(
            "dummycoll::A(mink(4,i),mink(4,j))*dummycoll::p(mink(4,i))*dummycoll::p(mink(4,j))",
        );
        let product = square.multiply(&vanishing).unwrap();
        let collected = product.collect_dummies().unwrap();
        assert!(collected.is_zero(), "{}", collected.expression);
        assert_eq!(collected.structure, square.structure);
    }
}
