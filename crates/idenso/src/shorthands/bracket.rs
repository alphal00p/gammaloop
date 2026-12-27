use crate::tensor::SymbolicTensor;
use crate::tensor::composition::{RenamedLeaf, WrittenIndexUses};
use spenso::bracket;
use spenso::network::parsing::{ParseState, StructureFromAtom};
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::OrderedStructure;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::{LibraryRep, Representation};
use spenso::structure::slot::{Slot, SlotMatcher};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, MulView};

/// Expose a bracket's factors to ordinary product identities without erasing
/// the scope of an unresolved indexed product (in particular under a power).
///
/// A bracket is no dummy scope inside a flat product. A factor that leaves its
/// bracket or its unit power beside a sibling which uses one of its closed
/// dummies, as `T(y, y)` beside `k(y)`, has that dummy freshened instead: the
/// result `T(d, d) k(y)` is an ordinary flat product.
pub(crate) struct BracketNormalizer;

/// A freshened dummy: one written slot of its source identity, whose base
/// representation and dimension the fresh name keeps, and that fresh name.
/// Another representation or dimension writing the same name is untouched.
pub(crate) type FreshenedDummy = (Slot<LibraryRep, AbstractIndex>, AbstractIndex);

/// A tensor leaf that freshening renamed: its exact source leaf as written,
/// its renamed form, and each dummy freshened in it. Callers look up facts of
/// the source leaf by these bytes, never by rebuilding it from its slots,
/// which would replay index callbacks and respell `label(7, 0)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FreshenedLeaf {
    pub(crate) source: Atom,
    pub(crate) renamed: Atom,
    pub(crate) dummies: Vec<FreshenedDummy>,
}

impl FreshenedLeaf {
    /// The renamed tensor leaf as it is written in the result. A symmetry
    /// normalizer may have permuted its arguments and an antisymmetric one
    /// factored out a sign, as `A(d, a)` becomes `-A(a, d)`; the leaf is the
    /// function beside that sign.
    pub(crate) fn renamed_leaf(&self) -> Option<AtomView<'_>> {
        match self.renamed.as_view() {
            leaf @ AtomView::Fun(_) => Some(leaf),
            AtomView::Mul(product) if product.has_coefficient() && product.get_nargs() == 2 => {
                product
                    .iter()
                    .find(|factor| matches!(factor, AtomView::Fun(_)))
            }
            _ => None,
        }
    }

    /// Record `leaf`, renamed for `dummy`, continuing the latest record in
    /// `current` or else in `earlier` whose renamed form it rewrote again.
    fn record(current: &mut Vec<Self>, earlier: &[Self], leaf: RenamedLeaf, dummy: FreshenedDummy) {
        let previous = current
            .iter()
            .rev()
            .chain(earlier.iter().rev())
            .find(|record| record.renamed_leaf() == Some(leaf.source.as_view()));
        let (source, mut dummies) = match previous {
            Some(record) => (record.source.clone(), record.dummies.clone()),
            None => (leaf.source, Vec::new()),
        };
        dummies.push(dummy);
        current.push(Self {
            source,
            renamed: leaf.renamed,
            dummies,
        });
    }
}

/// The slot matcher and the dummy allocator of one normalization.
struct Scope<'a, 'd> {
    matcher: SlotMatcher,
    /// The normalized expression, whose written names fresh dummies avoid.
    root: AtomView<'a>,
    /// A domain allocator, whose reserved names fresh dummies avoid as well.
    shared: Option<&'d ParseState<AbstractIndex>>,
    /// The allocator created on the first collision without a domain one.
    local: Option<ParseState<AbstractIndex>>,
    root_reserved: bool,
    /// Each leaf that freshening renamed.
    freshened: Vec<FreshenedLeaf>,
}

impl Scope<'_, '_> {
    /// A dummy that the normalized expression does not write and no domain
    /// allocator reserves. The expression's names are reserved only once a
    /// collision needs a fresh dummy.
    fn fresh_index(&mut self) -> AbstractIndex {
        let dummies = match self.shared {
            Some(shared) => shared,
            None => self.local.get_or_insert_with(ParseState::default),
        };
        if !self.root_reserved {
            dummies.reserve_indices(self.root);
            self.root_reserved = true;
        }
        dummies.fresh_index()
    }
}

impl BracketNormalizer {
    pub(crate) fn normalize(expression: AtomView<'_>) -> Atom {
        Self::with_matcher(expression, SlotMatcher::default())
    }

    pub(crate) fn with_matcher(expression: AtomView<'_>, matcher: SlotMatcher) -> Atom {
        Self::run(expression, matcher, None).0
    }

    /// Normalize `expression` with fresh dummies drawn from `dummies`, so that
    /// they also avoid the names which that domain allocator reserves. Also
    /// returns each leaf that freshening renamed.
    pub(crate) fn with_matcher_and_dummies(
        expression: AtomView<'_>,
        matcher: SlotMatcher,
        dummies: &ParseState<AbstractIndex>,
    ) -> (Atom, Vec<FreshenedLeaf>) {
        Self::run(expression, matcher, Some(dummies))
    }

    /// Multiply independently contracted `factors`. One whose own scope
    /// dissolved, as a sum collapsing to `2 T(y, y)`, may close a dummy that
    /// another factor uses, as `k(y)` does. That dummy is freshened from
    /// `dummies` in the closing factor alone, see [`Self::freshen`]. Also
    /// returns each leaf that freshening renamed.
    pub(crate) fn join_with_dummies(
        mut factors: Vec<Atom>,
        mut matcher: SlotMatcher,
        dummies: &ParseState<AbstractIndex>,
    ) -> (Atom, Vec<FreshenedLeaf>) {
        if factors.len() < 2 {
            return (Atom::product(factors), Vec::new());
        }
        let mut uses = factors
            .iter()
            .map(|factor| WrittenIndexUses::term(factor.as_view(), &mut matcher))
            .collect::<Vec<_>>();
        let collides = |uses: &[WrittenIndexUses], position: usize| {
            uses[position].repeated().any(|slot| {
                uses.iter()
                    .enumerate()
                    .any(|(sibling, other)| sibling != position && other.count(slot) > 0)
            })
        };
        if !(0..factors.len()).any(|position| collides(&uses, position)) {
            return (Atom::product(factors), Vec::new());
        }
        // Fresh dummies avoid every name that the joined factors write.
        let joined = Atom::product(factors.iter());
        let mut scope = Scope {
            matcher,
            root: joined.as_view(),
            shared: Some(dummies),
            local: None,
            root_reserved: false,
            freshened: Vec::new(),
        };
        for (position, factor) in factors.iter_mut().enumerate() {
            if collides(&uses, position) {
                *factor = Self::freshen(factor.as_view(), position, &mut uses, &mut scope)
                    .unwrap_or_else(|| Self::enclose(factor.as_view()));
            }
        }
        (Atom::product(factors), scope.freshened)
    }

    /// Freshen from `dummies` each index of `colliding` that the term `value`
    /// closes, for an independently reduced factor whose closed dummy a
    /// sibling writes again. Also returns each leaf that freshening renamed,
    /// or `None` if a bare reservation writes a colliding index.
    pub(crate) fn freshen_closed_with_dummies(
        value: AtomView<'_>,
        colliding: &[Slot<LibraryRep, AbstractIndex>],
        mut matcher: SlotMatcher,
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<(Atom, Vec<FreshenedLeaf>)> {
        let uses = WrittenIndexUses::term(value, &mut matcher);
        let closed = colliding
            .iter()
            .copied()
            .filter(|&slot| uses.count(slot) > 1)
            .collect::<Vec<_>>();
        if closed.is_empty() {
            return Some((value.to_owned(), Vec::new()));
        }
        let mut scope = Scope {
            matcher,
            root: value,
            shared: Some(dummies),
            local: None,
            root_reserved: false,
            freshened: Vec::new(),
        };
        let renamed = Self::rename_fresh(value, closed, &mut scope)?;
        Some((renamed, scope.freshened))
    }

    fn run(
        expression: AtomView<'_>,
        matcher: SlotMatcher,
        dummies: Option<&ParseState<AbstractIndex>>,
    ) -> (Atom, Vec<FreshenedLeaf>) {
        // Every transformation below opens a bracket at this node or in one
        // of its factors. Ordinary tensor expressions need no rebuilding.
        if !expression.contains_symbol(SPENSO_TAG.bracket) {
            return (expression.to_owned(), Vec::new());
        }
        let mut scope = Scope {
            matcher,
            root: expression,
            shared: dummies,
            local: None,
            root_reserved: false,
            freshened: Vec::new(),
        };
        let normalized =
            Self::rewrite(expression, &mut scope).unwrap_or_else(|| expression.to_owned());
        (normalized, scope.freshened)
    }

    /// Open the brackets of `node` bottom-up, or return `None` if none opens.
    ///
    /// Symbolica normalizes a rebuilt power before a bottom-up replacement
    /// callback sees it, which distributes an integer power over the factors
    /// of its base. A power is therefore rebuilt here from its rewritten base
    /// and exponent, so that even an exponent-only change keeps the scope of
    /// its indexed base, such as the self-loop of `bracket(T(i, i))^2` or the
    /// sum in `bracket(p(i) q(i))^2`.
    fn rewrite(node: AtomView<'_>, scope: &mut Scope<'_, '_>) -> Option<Atom> {
        let rebuilt = match node {
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let rewritten_base = Self::rewrite(base, scope);
                let rewritten_exponent = Self::rewrite(exponent, scope);
                (rewritten_base.is_some() || rewritten_exponent.is_some()).then(|| {
                    let base = rewritten_base.unwrap_or_else(|| base.to_owned());
                    let exponent = rewritten_exponent.as_ref().map_or(exponent, Atom::as_view);
                    // Without a power, the base joins the enclosing product,
                    // which freshens a dummy that it closes and a sibling
                    // uses.
                    if exponent.is_one() {
                        base
                    } else {
                        Self::scoped_power(base, exponent)
                    }
                })
            }
            AtomView::Fun(function) => Self::rewrite_all(function.iter(), scope).map(|arguments| {
                FunctionBuilder::new(function.get_symbol())
                    .add_args(arguments)
                    .finish()
            }),
            AtomView::Mul(product) => Self::rewrite_all(product.iter(), scope)
                .map(|factors| Atom::product(Self::freshen_exposed(product, factors, scope))),
            AtomView::Add(sum) => Self::rewrite_all(sum.iter(), scope).map(Atom::sum),
            AtomView::Num(_) | AtomView::Var(_) => None,
        };
        let current = rebuilt.as_ref().map_or(node, Atom::as_view);
        Self::open_scope(current, scope).or(rebuilt)
    }

    /// Rewrite every child, or return `None` if none changes.
    fn rewrite_all<'a>(
        children: impl Iterator<Item = AtomView<'a>>,
        scope: &mut Scope<'_, '_>,
    ) -> Option<Vec<Atom>> {
        let mut changed = false;
        let children = children
            .map(|child| {
                Self::rewrite(child, scope).map_or_else(
                    || child.to_owned(),
                    |rewritten| {
                        changed = true;
                        rewritten
                    },
                )
            })
            .collect();
        changed.then_some(children)
    }

    /// Raise a rewritten base to `exponent`, keeping the scope that the
    /// indexed factors of the base need under the power. A unit exponent
    /// leaves no power, but the base keeps that scope: rebuilding joins its
    /// factors to the siblings of the power, one of which may reuse a dummy
    /// that the base closes, as `k(y)` does beside `T(y, y)`. Bracket
    /// normalization opens the scope again and freshens such a dummy.
    pub(crate) fn scoped_power(base: Atom, exponent: AtomView<'_>) -> Atom {
        let base = Self::power_base(base);
        if exponent.is_one() {
            base
        } else {
            base.pow(exponent)
        }
    }

    /// Freshen the colliding dummies of each rewritten factor of `product`
    /// which left its unit power or its bracket, see [`Self::freshen`]. The
    /// self-loop `T(y, y)` beside `k(y)` would otherwise join that sibling to
    /// its sum. Written slots decide.
    fn freshen_exposed(
        product: MulView<'_>,
        mut factors: Vec<Atom>,
        scope: &mut Scope<'_, '_>,
    ) -> Vec<Atom> {
        let exposed = product
            .iter()
            .zip(&factors)
            .map(|(original, rewritten)| {
                original != rewritten.as_view() && !Self::is_bracket(rewritten.as_view())
            })
            .collect::<Vec<_>>();
        if !exposed.contains(&true) {
            return factors;
        }
        let mut uses = factors
            .iter()
            .map(|factor| WrittenIndexUses::term(factor.as_view(), &mut scope.matcher))
            .collect::<Vec<_>>();
        for (position, factor) in factors.iter_mut().enumerate() {
            if exposed[position] {
                *factor = Self::freshen(factor.as_view(), position, &mut uses, scope)
                    .unwrap_or_else(|| Self::enclose(factor.as_view()));
            }
        }
        factors
    }

    /// Rename every index which the factor `value` at `position` of a product
    /// closes and another factor uses to a fresh dummy, in that factor alone,
    /// and record its new uses. Factors are freshened in order, so a later
    /// factor collides only with the names that earlier ones keep.
    ///
    /// Returns `value` itself if it closes no sibling's index, and `None` if a
    /// bare reservation writes a colliding index, which cannot be renamed.
    fn freshen(
        value: AtomView<'_>,
        position: usize,
        uses: &mut [WrittenIndexUses],
        scope: &mut Scope<'_, '_>,
    ) -> Option<Atom> {
        let colliding = uses[position]
            .repeated()
            .filter(|&slot| {
                uses.iter()
                    .enumerate()
                    .any(|(sibling, other)| sibling != position && other.count(slot) > 0)
            })
            .collect::<Vec<_>>();
        if colliding.is_empty() {
            return Some(value.to_owned());
        }
        let renamed = Self::rename_fresh(value, colliding, scope)?;
        uses[position] = WrittenIndexUses::term(renamed.as_view(), &mut scope.matcher);
        Some(renamed)
    }

    /// Rename each index of `colliding` in the term `value` to a fresh dummy
    /// and record the renamed leaves, or return `None` if a bare reservation
    /// writes one of them.
    fn rename_fresh(
        value: AtomView<'_>,
        colliding: Vec<Slot<LibraryRep, AbstractIndex>>,
        scope: &mut Scope<'_, '_>,
    ) -> Option<Atom> {
        let mut renamed = value.to_owned();
        let mut freshened = Vec::new();
        for slot in colliding {
            let fresh = scope.fresh_index();
            let mut leaves = Vec::new();
            renamed = WrittenIndexUses::renamed_in_term(
                renamed.as_view(),
                slot,
                fresh,
                &mut scope.matcher,
                &mut leaves,
            )?;
            for leaf in leaves {
                FreshenedLeaf::record(&mut freshened, &scope.freshened, leaf, (slot, fresh));
            }
        }
        scope.freshened.extend(freshened);
        Some(renamed)
    }

    /// Put the indexed factors of `value` in one bracket scope, leaving its
    /// scalar coefficients outside.
    fn enclose(value: AtomView<'_>) -> Atom {
        let (coefficient, indexed) = Self::split_coefficient(value);
        if Self::is_bracket(indexed.as_view()) {
            coefficient * indexed
        } else {
            coefficient * bracket!(indexed)
        }
    }

    /// Split `value` into its scalar coefficient and its indexed factors.
    fn split_coefficient(value: AtomView<'_>) -> (Atom, Atom) {
        let mut coefficient = Atom::one();
        let mut indexed = Atom::one();
        let mut split = |factor: AtomView<'_>| {
            if Self::contains_indices(factor) {
                indexed *= factor;
            } else {
                coefficient *= factor;
            }
        };
        match value {
            AtomView::Mul(factors) => factors.iter().for_each(&mut split),
            factor => split(factor),
        }
        (coefficient, indexed)
    }

    fn is_bracket(value: AtomView<'_>) -> bool {
        matches!(value, AtomView::Fun(function) if function.get_symbol() == SPENSO_TAG.bracket)
    }

    /// Open the brackets of `node`, or of its factors, into the scopes that
    /// their unresolved indexed products need.
    fn open_scope(node: AtomView<'_>, scope: &mut Scope<'_, '_>) -> Option<Atom> {
        if let AtomView::Mul(factors) = node {
            let payloads = factors
                .iter()
                .map(|factor| Self::open_payload(factor, &mut scope.matcher))
                .collect::<Vec<_>>();
            if payloads.iter().all(Option::is_none) {
                return None;
            }
            // A payload that closes an index of a sibling has that dummy
            // freshened: bracket(T(y, y)) k(y) is the trace times k(y), not
            // T(k, y).
            let mut uses = factors
                .iter()
                .zip(&payloads)
                .map(|(factor, payload)| {
                    WrittenIndexUses::term(payload.unwrap_or(factor), &mut scope.matcher)
                })
                .collect::<Vec<_>>();
            let mut opened = false;
            let mut product = Atom::one();
            for (position, (factor, payload)) in factors.iter().zip(payloads).enumerate() {
                match payload.and_then(|payload| Self::freshen(payload, position, &mut uses, scope))
                {
                    Some(payload) => {
                        opened = true;
                        product *= payload;
                    }
                    None => product *= factor,
                }
            }
            return opened.then(|| Self::scoped_product(product));
        }
        let AtomView::Fun(function) = node else {
            return None;
        };
        if function.get_symbol() != SPENSO_TAG.bracket || function.get_nargs() == 0 {
            return None;
        }
        if function.iter().any(|factor| factor.is_zero()) {
            return Some(Atom::Zero);
        }
        // Unnamed ports still depend on operand order. Only explicitly
        // wired operands have an equivalent commutative Einstein product.
        if function.iter().any(Self::has_implicit_ports) {
            return None;
        }
        let product = function.iter().fold(Atom::one(), |product, factor| {
            product * Self::open_payload(factor, &mut scope.matcher).unwrap_or(factor)
        });
        Some(Self::scoped_product(product))
    }

    fn open_payload<'a>(
        expression: AtomView<'a>,
        matcher: &mut SlotMatcher,
    ) -> Option<AtomView<'a>> {
        let AtomView::Fun(function) = expression else {
            return None;
        };
        if function.get_symbol() != SPENSO_TAG.bracket || function.get_nargs() != 1 {
            return None;
        }
        let payload = function.iter().next()?;
        if Self::has_implicit_ports(payload) {
            return None;
        }
        // Fast inference returns EmptyStructure for a scalar. Its contracted
        // indices belong to a closed scope and must not join the outer product.
        OrderedStructure::<LibraryRep, AbstractIndex>::structure_from_atom(payload, matcher)
            .ok()?;
        Some(payload)
    }

    /// Prepare a contracted base to carry a power. A power distributes over a
    /// product's factors and repeats a lone factor, which is exact for scalar
    /// coefficients but repeats an index that the indexed factors sum: the
    /// self-loop `T(i, i)`, the product `T(p, i) T(i, q)` or the power
    /// `T(i, j)^2`. Such indexed factors take one bracket scope, written by the
    /// scalar power owner, while scalar coefficients stay outside it. Sums own
    /// their dummies and open vectors pair locally, so both stay unchanged.
    /// The written slots decide this without inferring an interface: the base
    /// keeps its admitted metadata.
    pub(crate) fn power_base(base: Atom) -> Atom {
        let (coefficient, indexed) = Self::split_coefficient(base.as_view());
        // A lone sum keeps its scope, without observing its branches.
        if matches!(indexed.as_view(), AtomView::Add(_)) {
            return base;
        }
        if WrittenIndexUses::term(indexed.as_view(), &mut SlotMatcher::default()).most() < 2 {
            return base;
        }
        coefficient
            * SymbolicTensor::<PartialStructure>::scalar_power_expression(indexed, Some(true))
    }

    fn scoped_product(product: Atom) -> Atom {
        // A single tensor function is already atomic. Scalar coefficients can
        // leave the bracket, but two unresolved indexed factors must stay in
        // one scope: (sum_i A_i B_i)^n is not sum_i A_i^n B_i^n.
        let mut coefficient = Atom::one();
        let mut tensors = Vec::new();
        let mut classify = |factor: AtomView<'_>| {
            if Self::contains_indices(factor) {
                tensors.push(factor.to_owned());
            } else {
                coefficient *= factor;
            }
        };
        if let AtomView::Mul(factors) = product.as_view() {
            for factor in factors {
                classify(factor);
            }
        } else {
            classify(product.as_view());
        }
        let payload = tensors
            .iter()
            .fold(Atom::one(), |product, factor| product * factor);
        if tensors.len() > 1 || matches!(payload.as_view(), AtomView::Add(_) | AtomView::Pow(_)) {
            coefficient * bracket!(payload)
        } else {
            coefficient * payload
        }
    }

    fn has_implicit_ports(expression: AtomView<'_>) -> bool {
        match expression {
            AtomView::Fun(function) => {
                let symbol = function.get_symbol();
                if symbol.is_scalar() {
                    return false;
                }
                if symbol == SPENSO_TAG.bracket {
                    return function.iter().any(Self::has_implicit_ports);
                }
                function
                    .iter()
                    .skip(usize::from(symbol == SPENSO_TAG.trace))
                    .any(
                        |argument| match Slot::<LibraryRep, AbstractIndex>::try_from(argument) {
                            Ok(slot) => matches!(slot.aind, AbstractIndex::Open { .. }),
                            Err(_) => Representation::<LibraryRep>::try_from(argument).is_ok(),
                        },
                    )
            }
            AtomView::Mul(product) => product.iter().any(Self::has_implicit_ports),
            AtomView::Add(sum) => sum.iter().any(Self::has_implicit_ports),
            AtomView::Pow(power) => Self::has_implicit_ports(power.get_base_exp().0),
            _ => false,
        }
    }

    fn contains_indices(expression: AtomView<'_>) -> bool {
        let mut found = false;
        expression.visitor(&mut |node| {
            if let AtomView::Fun(function) = node {
                if function.get_symbol().is_scalar() {
                    return false;
                }
                found |= function.get_symbol().has_attributes_of(SPENSO_TAG.rep_)
                    && function.get_nargs() == 2;
            }
            !found
        });
        found
    }
}

#[cfg(test)]
mod tests {
    use super::BracketNormalizer;
    use spenso::{bracket, g, mink, slot, tensor, vector};
    use symbolica::{
        atom::{Atom, AtomCore},
        parse_lit,
    };

    use crate::{
        color::ColorSimplifySettings,
        color_f, epsilon,
        epsilon::EpsilonSimplifier,
        gamma, gamma0,
        shorthands::schoonschip::{Schoonschip, SchoonschipSettings},
        test_support::test_initialize,
    };

    #[test]
    fn encoded_open_slots_are_unresolved_but_normal_slots_are_explicit() {
        use spenso::structure::{
            abstract_index::AbstractIndex,
            representation::{LibraryRep, RepName},
            slot::IsAbstractSlot,
        };
        use symbolica::atom::FunctionBuilder;

        test_initialize();
        let rep = LibraryRep::from(spenso::structure::representation::Minkowski {}).new_rep(4);
        let head = spenso::tensor_symbol!("bracket_open_slot_predicate");
        let owner = AbstractIndex::fresh_open_owner();
        for (index, expected) in [
            (AbstractIndex::Open { owner, axis: 0 }, true),
            (AbstractIndex::Normal(931), false),
        ] {
            let value = FunctionBuilder::new(head)
                .add_arg(rep.slot::<AbstractIndex, _>(index).to_atom())
                .finish();
            assert_eq!(
                BracketNormalizer::has_implicit_ports(value.as_view()),
                expected
            );
        }
    }

    #[test]
    fn bracket_color_projector_contracts_across_arguments() {
        let r = test_initialize();
        let a = slot!(r.coad_da, a);
        let b = slot!(r.coad_da, b);
        let c = slot!(r.coad_da, c);
        let d = slot!(r.coad_da, d);
        let metric = g!(a, b);
        for color in [metric.clone(), color_f!(a, c, d) * color_f!(b, c, d)] {
            let expected =
                crate::tensor::SymbolicTensor::infer((&metric * &color).as_atom_view().to_owned())
                    .unwrap()
                    .simplify_algebra(&crate::tensor::AlgebraSettings {
                        color: Some(crate::color::ColorSimplifySettings::default()),
                        ..Default::default()
                    })
                    .unwrap()
                    .contract(crate::tensor::ContractSettings {
                        collect_chains: false,
                        collect_traces: false,
                        ..Default::default()
                    })
                    .unwrap()
                    .into_expression();
            assert_eq!(
                crate::tensor::SymbolicTensor::infer(
                    (bracket!(&metric, &color)).as_atom_view().to_owned()
                )
                .unwrap()
                .simplify_algebra(&crate::tensor::AlgebraSettings {
                    color: Some(crate::color::ColorSimplifySettings::default()),
                    ..Default::default()
                })
                .unwrap()
                .contract(crate::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .into_expression(),
                expected
            );
            let settings = ColorSimplifySettings {
                ..Default::default()
            };
            assert_eq!(
                crate::tensor::SymbolicTensor::infer(
                    (bracket!(&metric, &color)).as_atom_view().to_owned()
                )
                .unwrap()
                .simplify_algebra(&crate::tensor::AlgebraSettings {
                    color: Some(settings),
                    ..Default::default()
                })
                .unwrap()
                .contract(crate::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .into_expression(),
                expected
            );
        }
    }

    #[test]
    fn bracket_color_zero_annihilates_the_whole_product() {
        let r = test_initialize();
        let a = slot!(r.coad_da, a);
        let b = slot!(r.coad_da, b);
        let c = slot!(r.coad_da, c);
        let d = slot!(r.coad_da, d);
        let e = slot!(r.coad_da, e);
        let color = color_f!(a, b, c) * color_f!(c, d, e) * g!(d, e);
        assert!(
            crate::tensor::SymbolicTensor::infer(
                (bracket!(g!(a, b), color)).as_atom_view().to_owned()
            )
            .unwrap()
            .simplify_algebra(&crate::tensor::AlgebraSettings {
                color: Some(crate::color::ColorSimplifySettings::default()),
                ..Default::default()
            })
            .unwrap()
            .contract(crate::tensor::ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })
            .unwrap()
            .into_expression()
            .is_zero()
        );
    }

    #[test]
    fn bracket_gamma_trace_contracts_across_arguments() {
        let r = test_initialize();
        let left = gamma!(a, b, slot!(r.mink_d, mu));
        let right = gamma!(b, a, slot!(r.mink_d, nu));
        let expected = Atom::num(4) * g!(slot!(r.mink_d, mu), slot!(r.mink_d, nu));
        assert_eq!(
            crate::tensor::SymbolicTensor::infer((bracket!(left, right)).as_atom_view().to_owned())
                .unwrap()
                .simplify_algebra(&crate::tensor::AlgebraSettings {
                    gamma: Some(crate::dirac::GammaSimplifySettings::default()),
                    epsilon: true,
                    ..Default::default()
                })
                .unwrap()
                .contract(crate::tensor::ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .into_expression(),
            expected
        );
    }

    #[test]
    fn bracket_gamma0_pair_contracts_across_arguments() {
        let r = test_initialize();
        let left = gamma0!(a, b);
        let right = gamma0!(b, c);
        assert_eq!(
            crate::dirac::DiracSimplifier::factor_gamma_zero(bracket!(left, right).as_view()),
            g!(slot!(r.bis4, a), slot!(r.bis4, c))
        );
    }

    #[test]
    fn bracket_epsilon_pair_contracts_across_arguments() {
        test_initialize();
        let eps = epsilon!(mink!(4, a), mink!(4, b), mink!(4, c), mink!(4, d));
        assert_eq!(bracket!(&eps, &eps).simplify_epsilon(), Atom::num(24));
    }

    #[test]
    fn bracket_nested_metrics_preserve_the_free_indices() {
        test_initialize();
        let expression = bracket!(
            bracket!(g!(mink!(4, a), mink!(4, b)), g!(mink!(4, b), mink!(4, c))),
            g!(mink!(4, c), mink!(4, d))
        );
        let expected = g!(mink!(4, a), mink!(4, d));
        assert_eq!(
            expression
                .schoonschip_with_settings(&SchoonschipSettings::default().without_rank1_tensors()),
            expected
        );
    }

    #[test]
    fn bracket_open_product_contracts_with_an_external_metric() {
        test_initialize();
        let left = tensor!(bracket_A, mink!(4, a), mink!(4, b));
        let right = tensor!(bracket_B, mink!(4, b), mink!(4, c));
        let expression = bracket!(&left, right) * g!(mink!(4, c), mink!(4, d));
        let expected = bracket!(left * tensor!(bracket_B, mink!(4, b), mink!(4, d)));
        assert_eq!(
            expression
                .schoonschip_with_settings(&SchoonschipSettings::default().without_rank1_tensors()),
            expected
        );
    }

    #[test]
    fn bracket_simplification_preserves_scalar_factorization() {
        test_initialize();
        let coefficient = parse_lit!((x + y) ^ 12 * (z + w) ^ 12);
        let metric = g!(mink!(4, a), mink!(4, b));
        let expression = bracket!(&coefficient * &metric, &metric);
        assert_eq!(
            expression
                .schoonschip_with_settings(&SchoonschipSettings::default().without_rank1_tensors()),
            Atom::num(4) * coefficient
        );
    }

    #[test]
    fn bracket_unnamed_ports_keep_their_order() {
        use spenso::structure::{
            abstract_index::AbstractIndex, representation::RepName, slot::IsAbstractSlot,
        };
        use std::collections::HashMap;
        use symbolica::atom::{AtomView, FunctionBuilder};

        test_initialize();
        let left = vector!(bracket_z, mink!(4));
        let right = vector!(bracket_a, mink!(4));
        let expression = bracket!(&left, &right);
        assert_eq!(
            expression
                .schoonschip_with_settings(&SchoonschipSettings::default().without_rank1_tensors()),
            expression
        );
        let source = crate::tensor::SymbolicTensor::infer(expression).unwrap();
        let result = source
            .simplify_algebra(&crate::tensor::AlgebraSettings {
                color: Some(crate::color::ColorSimplifySettings::default()),
                ..Default::default()
            })
            .unwrap()
            .contract(crate::tensor::ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })
            .unwrap();
        // The shared constructor can remove the bracket when normal product
        // order already preserves these two anonymous ports.
        assert!(matches!(source.expression().as_view(), AtomView::Mul(_)));
        assert_eq!(result.structure(), source.structure());
        let AtomView::Fun(left) = left.as_view() else {
            unreachable!()
        };
        let AtomView::Fun(right) = right.as_view() else {
            unreachable!()
        };
        let indices = [74881, 74882].map(AbstractIndex::Normal);
        let indexed = |head, index| {
            FunctionBuilder::new(head)
                .add_arg(
                    spenso::structure::representation::Minkowski {}
                        .new_rep(4)
                        .slot::<AbstractIndex, _>(index)
                        .to_atom(),
                )
                .finish()
        };
        let components = [
            (indexed(left.get_symbol(), indices[0]), 2),
            (indexed(left.get_symbol(), indices[1]), 3),
            (indexed(right.get_symbol(), indices[0]), 5),
            (indexed(right.get_symbol(), indices[1]), 7),
        ];
        for (positions, expected_component) in [(indices, 14), ([indices[1], indices[0]], 15)] {
            let bindings = HashMap::from([(0, positions[0]), (1, positions[1])]);
            let expected = indexed(left.get_symbol(), positions[0])
                * indexed(right.get_symbol(), positions[1]);
            for value in [&source, &result] {
                let materialized = value.materialize_interface_ports(&bindings).unwrap();
                assert_eq!(materialized, expected);
                let component = materialized.replace_map_bottom_up(|node, _, out| {
                    if let Some((_, number)) =
                        components.iter().find(|(atom, _)| atom.as_view() == node)
                    {
                        **out = Atom::num(*number);
                    }
                });
                assert_eq!(component, Atom::num(expected_component));
            }
        }
        assert!(
            bracket!(vector!(bracket_z, mink!(4)), Atom::Zero)
                .schoonschip_with_settings(&SchoonschipSettings::default().without_rank1_tensors())
                .is_zero()
        );
    }

    #[test]
    fn bracket_independent_scalar_contractions_keep_their_scopes() {
        test_initialize();
        let left = bracket!(vector!(bracket_p, mink!(4, a)) * vector!(bracket_q, mink!(4, a)));
        let right = bracket!(vector!(bracket_r, mink!(4, a)) * vector!(bracket_s, mink!(4, a)));
        let expression = &left * &right;
        assert_eq!(
            expression
                .schoonschip_with_settings(&SchoonschipSettings::default().without_rank1_tensors()),
            expression
        );
        assert_eq!(
            expression.schoonschip(),
            left.schoonschip() * right.schoonschip()
        );
    }

    #[test]
    fn power_bases_keep_joined_indexed_factors_in_one_scope() {
        test_initialize();
        let left = tensor!(
            bracket_power_t,
            vector!(bracket_power_p, mink!(4)),
            mink!(4, a)
        );
        let right = tensor!(
            bracket_power_t,
            mink!(4, a),
            vector!(bracket_power_q, mink!(4))
        );
        let looped = tensor!(bracket_power_t, mink!(4, a), mink!(4, a));
        let scalar = parse_lit!(x + y);
        let coefficient = Atom::num(2) * &scalar;
        // Indexed factors which sum an index of their own (two factors
        // joined by a, a self-loop, or an indexed power) take one scope that
        // carries the power. Only the scalar coefficients leave it.
        for indexed in [&left * &right, looped.clone(), left.clone().pow(2)] {
            assert_eq!(
                BracketNormalizer::power_base(&coefficient * &indexed),
                &coefficient * bracket!(&indexed),
                "{indexed}"
            );
        }
        // An open factor pairs locally, a sum owns its dummies, and a bracket
        // or its power already is one scope: these take the power unchanged.
        for base in [
            &coefficient * &left,
            &scalar + &left * &right,
            bracket!(&left * &right),
            &coefficient * bracket!(&looped).pow(2),
        ] {
            assert_eq!(BracketNormalizer::power_base(base.clone()), base);
        }
    }

    #[test]
    fn bracket_inverse_power_keeps_the_contracted_sum_atomic() {
        test_initialize();
        let product = vector!(bracket_p, mink!(4, a)) * vector!(bracket_q, mink!(4, a));
        let denominator = bracket!(&product);
        for exponent in [-1, -2, 2] {
            let expression = denominator.clone().pow(exponent);
            assert_eq!(
                expression.schoonschip_with_settings(
                    &SchoonschipSettings::default().without_rank1_tensors()
                ),
                expression
            );
            assert_eq!(
                expression.schoonschip(),
                product.schoonschip().pow(exponent)
            );
        }
    }
}
