//! Direct lowering of a massive closure onto the RustRed p library.
//!
//! The ordinary path ([`crate::p_integral::MassiveClosure::evaluate_batch`])
//! receives `numerator · topo(...)` as one expression: the vacuum numerator
//! with the cut routing substituted and fully expanded. It then splits that
//! expression by topology, normalizes and matches the topology, rewrites the
//! numerator into the canonical momenta of the matched family (another
//! substitution and expansion), splits it into homogeneous loop-dot parts
//! ([`crate::p_integral::parts::split_parts`]), lowers every part onto the
//! slots of the family's presentation and folds the lowered channels by
//! spectator monomial. Every one of those steps builds and re-parses Symbolica
//! expressions term by term.
//!
//! Everything structural is a property of the topology alone: the routing,
//! the match and the slot forms are linear maps of the loop momenta. Here they
//! are computed once per closure and applied to the vacuum numerator by exact
//! polynomial arithmetic:
//!
//! 1. the cut graph is normalized and matched once (numerator 1); the cut
//!    routing composed with the matched momentum images gives every vacuum
//!    loop momentum as a vector over the canonical `k(1..L)` and the head;
//! 2. the numerator is read once, without expanding it: every loop-dependent
//!    `dot` becomes a linear form in the canonical scalar products `k(i)·k(j)`,
//!    `k(i)·Q` plus a multiple of `dot(head, head)`, sums of them are added
//!    and products multiplied as sparse polynomials with exact rational
//!    coefficients, and the loop-free factors are kept as interned spectator
//!    monomials;
//! 3. the canonical terms are classified exactly as the ordinary split
//!    classifies them (the spectator images of the ordinary numerator
//!    rewrites, [`super::p_integral::spectator_terms`]) and merged as the
//!    ordinary canonical numerator merges them;
//! 4. every distinct canonical loop monomial is lowered once onto the slots
//!    and accumulated into the folded channels of
//!    [`super::p_integral::reduce_requests_folded`].
//!
//! The folded channels, keys and rational inputs are those of the ordinary
//! path, so the reductions and values are the same. Whenever an input falls
//! outside what this reproduces exactly (a complex number with real and
//! imaginary parts, an inexact or large number, a loop momentum outside a
//! scalar product, a merged canonical coefficient that the ordinary path
//! would not read as a rational number, ...) the caller falls back to the
//! ordinary path (`None`).

use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet};

use ahash::AHashMap as HashMap;
use std::rc::Rc;

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::coefficient::CoefficientView;
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;
use symbolica::function;

use super::p_data::{PLibraryHandle, PTop};
use super::p_integral::{Channel, FoldedInputs, spectator_terms, split_head_square};
use super::p_zero::{ZeroPrune, ZeroSectors, zero_prune};
use crate::p_integral::reciprocal::Bound;
use crate::p_integral::{P_FAMILIES, PropagatorRequest, external_head, parts};
use crate::symbols::S;
use crate::utils::vakint_macros::vk_symbol;
use crate::{
    EvaluationMethod, ReplacementRules, Topology, Vakint, VakintError, VakintSettings, VakintTerm,
};

/// Bits per canonical scalar product exponent in a packed monomial.
const BITS: u32 = 6;
/// The power of `dot(head, head)` sits in the top byte.
const J_SHIFT: u32 = 120;
/// The phase bit of a spectator id: the term carries the imaginary unit.
const IMAGINARY: u32 = 1 << 31;

/// Statistics of one direct lowering (census).
#[derive(Clone, Debug, Default)]
pub(crate) struct DirectStats {
    pub numerator_terms: usize,
    pub canonical_terms: usize,
    pub merged_terms: usize,
    pub distinct_monomials: usize,
    pub spectators: usize,
    pub lowered: usize,
    pub folded: usize,
    pub read_seconds: f64,
    pub classify_seconds: f64,
    pub monomial_seconds: f64,
    pub scatter_seconds: f64,
    pub finish_seconds: f64,
    pub match_seconds: f64,
    pub reduce_seconds: f64,
    pub finalize_seconds: f64,
    /// lane prune ([`super::p_zero`]): partial products of the slot
    /// substitution dropped because they already lie in a zero sector
    /// (early pruning), and lowered key entries dropped at emission.
    pub pruned_early: usize,
    pub pruned_end: usize,
    /// lane prune: products formed by the slot substitution (a term times a
    /// slot form's constant or slot term), a measure of its work.
    pub slot_products: usize,
    /// lane prune: lowerings with pruning on that pruned (a zero-sector table
    /// was known), that had no table (unknown oracle: nothing pruned), and
    /// that did not prune because two of their buckets share a channel and
    /// ε-basis (the decline of the unpruned lowering is kept).
    pub prune_known: usize,
    pub prune_unknown: usize,
    pub prune_shared_channel: usize,
    /// lane prune, `check` mode: buckets compared with their unpruned
    /// substitution.
    pub prune_checked: usize,
}

/// Why the direct lowering declined a closure (the ordinary path runs).
#[derive(Clone, Debug)]
pub(crate) struct Declined(pub &'static str);

type Key = (u32, u128);
type Poly = HashMap<Key, Rational>;

/// The interned loop-free spectator monomials and their products.
#[derive(Default)]
struct Spectators {
    atoms: Vec<Atom>,
    ids: HashMap<Atom, u32>,
    products: HashMap<(u32, u32), u32>,
}

impl Spectators {
    fn new() -> Self {
        let mut spectators = Self::default();
        spectators.intern(Atom::num(1));
        spectators
    }

    fn intern(&mut self, atom: Atom) -> u32 {
        if let Some(id) = self.ids.get(&atom) {
            return *id;
        }
        let id = self.atoms.len() as u32;
        self.atoms.push(atom.clone());
        self.ids.insert(atom, id);
        id
    }

    /// The product of two keyed spectators with their phases, and the sign
    /// `i·i = -1`.
    fn multiply(&mut self, left: u32, right: u32) -> (u32, bool) {
        let phase = (left & IMAGINARY) ^ (right & IMAGINARY);
        let negate = left & IMAGINARY != 0 && right & IMAGINARY != 0;
        let (a, b) = (left & !IMAGINARY, right & !IMAGINARY);
        let id = if a == 0 {
            b
        } else if b == 0 {
            a
        } else {
            let pair = (a.min(b), a.max(b));
            if let Some(id) = self.products.get(&pair) {
                *id
            } else {
                let product = &self.atoms[a as usize] * &self.atoms[b as usize];
                let id = self.intern(product);
                self.products.insert(pair, id);
                id
            }
        };
        (id | phase, negate)
    }
}

/// A rational, real or purely imaginary, number factor of any size, read
/// exactly: a rational beyond a machine word (`CoefficientView::Large`) too
/// (lane-rows2's refusal A: four-loop two-point row terms at depth 7 carry
/// such coefficients, at depth 4 they fit). RustRed's coefficients cross the
/// bridge at any size since R15-2 (`rustred_evaluation::p_integral::
/// coefficient`), so the reader has no size limit of its own (it declined
/// beyond 128 bits before).
fn number(view: AtomView) -> Result<(Rational, bool), Declined> {
    let AtomView::Num(number) = view else {
        return Err(Declined("not a number"));
    };
    match number.get_coeff_view() {
        CoefficientView::Natural(nr, dr, 0, _) => Ok((Rational::from((nr, dr)), false)),
        CoefficientView::Natural(0, _, ni, di) => Ok((Rational::from((ni, di)), true)),
        CoefficientView::Large(re, im) if im.is_zero() || re.is_zero() => {
            Ok(if im.is_zero() { (re.to_rat(), false) } else { (im.to_rat(), true) })
        }
        _ => Err(Declined("a complex or inexact number")),
    }
}

/// lane vsr-a: a machine-size Gaussian rational `a + b𝑖` as `(a, b)`.
fn gaussian(view: AtomView) -> Option<(Rational, Rational)> {
    match view {
        AtomView::Num(number) => match number.get_coeff_view() {
            CoefficientView::Natural(nr, dr, ni, di) => {
                Some((Rational::from((nr, dr)), Rational::from((ni, di))))
            }
            _ => None,
        },
        _ => None,
    }
}

/// vk5l-physrun: polynomials over a coefficient ring.
type PolyC<C> = HashMap<Key, C>;

thread_local! {
    /// Set when an [`i128`] coefficient operation overflowed: the read is
    /// repeated with exact rationals.
    static OVERFLOW: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// vk5l-physrun: the coefficients of the numerator reader: exact rationals,
/// or machine integers (`i128`, checked: an overflow or a non-integer input
/// makes the reader decline and the exact rational reader runs instead).
trait Coef: Clone + std::fmt::Debug {
    fn zero() -> Self;
    fn one() -> Self;
    fn from_i64(value: i64) -> Self;
    fn from_rational(value: &Rational) -> Result<Self, Declined>;
    fn to_rational(&self) -> Rational;
    fn is_zero(&self) -> bool;
    fn add(&mut self, other: &Self);
    fn mul(&self, other: &Self) -> Self;
    fn neg(self) -> Self;
}

impl Coef for Rational {
    fn zero() -> Self {
        Rational::zero()
    }
    fn one() -> Self {
        Rational::one()
    }
    fn from_i64(value: i64) -> Self {
        Rational::from(value)
    }
    fn from_rational(value: &Rational) -> Result<Self, Declined> {
        Ok(value.clone())
    }
    fn to_rational(&self) -> Rational {
        self.clone()
    }
    fn is_zero(&self) -> bool {
        Rational::is_zero(self)
    }
    fn add(&mut self, other: &Self) {
        *self += other;
    }
    fn mul(&self, other: &Self) -> Self {
        self * other
    }
    fn neg(self) -> Self {
        -self
    }
}

impl Coef for i128 {
    fn zero() -> Self {
        0
    }
    fn one() -> Self {
        1
    }
    fn from_i64(value: i64) -> Self {
        value as i128
    }
    fn from_rational(value: &Rational) -> Result<Self, Declined> {
        match (value.numerator_ref(), value.denominator_ref()) {
            (Integer::Single(n), Integer::Single(1)) => Ok(*n as i128),
            _ => Err(Declined(
                "a non-integer coefficient for the machine-integer reader",
            )),
        }
    }
    fn to_rational(&self) -> Rational {
        Rational::from(Integer::from(*self))
    }
    fn is_zero(&self) -> bool {
        *self == 0
    }
    fn add(&mut self, other: &Self) {
        match self.checked_add(*other) {
            Some(sum) => *self = sum,
            None => OVERFLOW.with(|flag| flag.set(true)),
        }
    }
    fn mul(&self, other: &Self) -> Self {
        self.checked_mul(*other).unwrap_or_else(|| {
            OVERFLOW.with(|flag| flag.set(true));
            0
        })
    }
    fn neg(self) -> Self {
        self.checked_neg().unwrap_or_else(|| {
            OVERFLOW.with(|flag| flag.set(true));
            0
        })
    }
}

fn add_into<C: Coef>(target: &mut HashMap<Key, C>, key: Key, value: C) {
    use std::collections::hash_map::Entry;
    match target.entry(key) {
        Entry::Occupied(mut entry) => {
            entry.get_mut().add(&value);
            if entry.get().is_zero() {
                entry.remove();
            }
        }
        Entry::Vacant(entry) => {
            if !value.is_zero() {
                entry.insert(value);
            }
        }
    }
}

/// The degree of a packed monomial in canonical scalar products.
fn degree(packed: u128, count: usize) -> u32 {
    (0..count)
        .map(|index| ((packed >> (BITS * index as u32)) & ((1 << BITS) - 1)) as u32)
        .sum()
}

/// The packed monomial `left · right` (the sum of the slot powers), or
/// [`Declined`] when its degree exceeds 60 or its `dot(head, head)` power 250.
/// The bounds are checked on the operands BEFORE the addition: a slot sum of
/// 64 or more would carry into the next slot (or `J` past 255 out of the
/// word) and the sum would read as another, valid monomial (o1-verify C1:
/// 32 + 32 in one slot read as degree 1). Operands are within the bounds by
/// induction (every product passed this check), so each slot sum is at most
/// the total degree, <= 60 < 64, whenever the check passes.
fn packed_product(left: u128, right: u128, count: usize) -> Result<u128, Declined> {
    if degree(left, count) + degree(right, count) > 60
        || (left >> J_SHIFT) + (right >> J_SHIFT) > 250
    {
        return Err(Declined("a numerator degree beyond the packed range"));
    }
    Ok(left + right)
}

/// vk5l-physrun: `VAKINT_DIRECT_READER=prefix` multiplies prefix products
/// into each group's coefficient (top-down) instead of the Horner evaluation.
fn horner_reader() -> bool {
    static ON: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
        !matches!(
            std::env::var("VAKINT_DIRECT_READER").as_deref(),
            Ok("prefix")
        )
    });
    *ON
}

/// vk5l-physrun: `VAKINT_DIRECT_PREFIX_TRIE=off` restores one product per
/// group in [`Reader::read`] (comparison runs).
fn prefix_trie_enabled() -> bool {
    static ON: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
        !matches!(
            std::env::var("VAKINT_DIRECT_PREFIX_TRIE").as_deref(),
            Ok("off" | "0")
        )
    });
    *ON
}

/// The numerator reader of one closure.
struct Reader<'a, C: Coef> {
    /// Vacuum (or cut) loop momentum `k(i)` -> its vector over the canonical
    /// `k(1..L)` and the head.
    momenta: &'a HashMap<Atom, Vec<C>>,
    loops: usize,
    sigma: i64,
    /// The number of canonical scalar products `k(i)·k(j)` (i <= j), `k(i)·Q`.
    count: usize,
    spectators: &'a mut Spectators,
    cache: HashMap<Atom, Rc<PolyC<C>>>,
    terms: usize,
}

impl<C: Coef> Reader<'_, C> {
    fn pair_index(&self, i: usize, j: usize) -> usize {
        let (i, j) = (i.min(j), i.max(j));
        // Upper triangle by rows: (0,0..L-1), (1,1..L-1), ...
        i * self.loops - i * i.saturating_sub(1) / 2 + (j - i)
    }

    fn unit() -> PolyC<C> {
        PolyC::<C>::from([((0, 0), C::one())])
    }

    fn multiply(&mut self, left: &PolyC<C>, right: &PolyC<C>) -> Result<PolyC<C>, Declined> {
        let mut product = PolyC::<C>::with_capacity(left.len().max(right.len()));
        self.multiply_into(&mut product, left, right)?;
        Ok(product)
    }

    /// vk5l-physrun: `target += left · right`, without a product map of its own.
    fn multiply_into(
        &mut self,
        product: &mut PolyC<C>,
        left: &PolyC<C>,
        right: &PolyC<C>,
    ) -> Result<(), Declined> {
        for ((ls, lp), lv) in left {
            for ((rs, rp), rv) in right {
                let packed = packed_product(*lp, *rp, self.count)?;
                let (spectator, negate) = self.spectators.multiply(*ls, *rs);
                let mut value = lv.mul(rv);
                if negate {
                    value = value.neg();
                }
                add_into(product, (spectator, packed), value);
            }
        }
        Ok(())
    }

    fn power(&mut self, base: &PolyC<C>, exponent: i64) -> Result<PolyC<C>, Declined> {
        let mut result = Self::unit();
        for _ in 0..exponent {
            result = self.multiply(&result, base)?;
        }
        Ok(result)
    }

    /// A linear momentum (a loop momentum `k(i)` or a sum of them) as its
    /// vector.
    fn vector(&self, momentum: AtomView) -> Result<Vec<C>, Declined> {
        if let Some(vector) = self.momenta.get(&momentum.to_owned()) {
            return Ok(vector.clone());
        }
        let mut total = vec![C::zero(); self.loops + 1];
        let mut add_term = |term: AtomView| -> Result<(), Declined> {
            let (scale, head) = match term {
                AtomView::Mul(product) => {
                    let factors = product.iter().collect::<Vec<_>>();
                    match factors.as_slice() {
                        [n @ AtomView::Num(_), head] | [head, n @ AtomView::Num(_)] => {
                            let (value, imaginary) = number(*n)?;
                            if imaginary {
                                return Err(Declined("an imaginary momentum coefficient"));
                            }
                            (C::from_rational(&value)?, *head)
                        }
                        _ => return Err(Declined("a nonlinear momentum")),
                    }
                }
                other => (C::one(), other),
            };
            let vector = self
                .momenta
                .get(&head.to_owned())
                .ok_or(Declined("an unknown momentum in a scalar product"))?;
            for (slot, value) in total.iter_mut().zip(vector) {
                slot.add(&scale.mul(value));
            }
            Ok(())
        };
        match momentum {
            AtomView::Add(sum) => sum.iter().try_for_each(&mut add_term)?,
            other => add_term(other)?,
        }
        Ok(total)
    }

    /// A loop-dependent `dot(a, b)` as a linear polynomial.
    fn dot(&mut self, a: AtomView, b: AtomView) -> Result<PolyC<C>, Declined> {
        let (va, vb) = (self.vector(a)?, self.vector(b)?);
        let l = self.loops;
        let mut poly = PolyC::<C>::new();
        for i in 0..l {
            for j in 0..l {
                let value = va[i].mul(&vb[j]);
                if !value.is_zero() {
                    let index = self.pair_index(i, j);
                    add_into(&mut poly, (0, 1u128 << (BITS * index as u32)), value);
                }
            }
        }
        let external = l * (l + 1) / 2;
        let sigma = C::from_i64(self.sigma);
        for i in 0..l {
            let mut value = va[i].mul(&vb[l]);
            value.add(&va[l].mul(&vb[i]));
            let value = value.mul(&sigma);
            if !value.is_zero() {
                add_into(
                    &mut poly,
                    (0, 1u128 << (BITS * (external + i) as u32)),
                    value,
                );
            }
        }
        let value = va[l].mul(&vb[l]);
        if !value.is_zero() {
            add_into(&mut poly, (0, 1u128 << J_SHIFT), value);
        }
        Ok(poly)
    }

    /// Whether a factor depends on a loop momentum.
    fn has_loop(view: AtomView) -> bool {
        view.contains_symbol(S.k)
    }

    fn cached(&mut self, view: AtomView) -> Result<Rc<PolyC<C>>, Declined> {
        let cacheable = !matches!(view, AtomView::Add(_)) || view.get_byte_size() <= 4096;
        if cacheable && let Some(poly) = self.cache.get(&view.to_owned()) {
            return Ok(Rc::clone(poly));
        }
        let poly = Rc::new(self.read(view)?);
        if cacheable {
            self.cache.insert(view.to_owned(), Rc::clone(&poly));
        }
        Ok(poly)
    }

    /// The polynomial of an expression.
    fn read(&mut self, view: AtomView) -> Result<PolyC<C>, Declined> {
        match view {
            AtomView::Add(sum) => {
                // Summands grouped by their loop-dependent factors: the
                // loop-free coefficients of a group are added first and the
                // group's loop product is multiplied once.
                let mut order = Vec::<Atom>::new();
                let mut groups = HashMap::<Atom, PolyC<C>>::new();
                for term in sum.iter() {
                    self.terms += 1;
                    let factors = match term {
                        AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                        other => vec![other],
                    };
                    let (loops, rest): (Vec<_>, Vec<_>) = factors
                        .into_iter()
                        .partition(|factor| Self::has_loop(*factor));
                    let key = match loops.as_slice() {
                        [] => Atom::num(1),
                        [single] => single.to_owned(),
                        many => Atom::mul_many(many.iter().copied()),
                    };
                    let coefficient = self.term_factors(rest)?;
                    match groups.get_mut(&key) {
                        Some(group) => {
                            for (k, value) in coefficient {
                                add_into(group, k, value);
                            }
                        }
                        None => {
                            order.push(key.clone());
                            groups.insert(key, coefficient);
                        }
                    }
                }
                if !prefix_trie_enabled() {
                    let mut total = PolyC::<C>::new();
                    for key in order {
                        let coefficient = groups.remove(&key).unwrap_or_default();
                        if coefficient.is_empty() {
                            continue;
                        }
                        let product = if key == Atom::num(1) {
                            coefficient
                        } else {
                            let loops = self.term(key.as_view())?;
                            self.multiply(&coefficient, &loops)?
                        };
                        for (k, value) in product {
                            add_into(&mut total, k, value);
                        }
                    }
                    return Ok(total);
                }
                // vk5l-physrun: the loop products of the groups share factors.
                // Each group's loop key is cut into its factors, the factors
                // are numbered by how many groups use them (most used first),
                // every group lists its factor numbers in increasing order, and
                // the groups are visited in the order of those lists: a stack
                // keeps the product of the current prefix, so a prefix shared
                // by consecutive groups is multiplied once. Exact sums: the
                // total is the same polynomial.
                let mut factor_ids = HashMap::<Atom, u32>::new();
                let mut factor_atoms = Vec::<Atom>::new();
                let mut uses = Vec::<usize>::new();
                let mut lists = Vec::<(Vec<u32>, PolyC<C>)>::with_capacity(order.len());
                let mut total = PolyC::<C>::new();
                for key in order {
                    let coefficient = groups.remove(&key).unwrap_or_default();
                    if coefficient.is_empty() {
                        continue;
                    }
                    if key == Atom::num(1) {
                        for (k, value) in coefficient {
                            add_into(&mut total, k, value);
                        }
                        continue;
                    }
                    let factors = match key.as_view() {
                        AtomView::Mul(product) => {
                            product.iter().map(|f| f.to_owned()).collect::<Vec<_>>()
                        }
                        other => vec![other.to_owned()],
                    };
                    let mut list = Vec::with_capacity(factors.len());
                    for factor in factors {
                        let next = factor_atoms.len() as u32;
                        let id = *factor_ids.entry(factor.clone()).or_insert_with(|| {
                            factor_atoms.push(factor);
                            uses.push(0);
                            next
                        });
                        uses[id as usize] += 1;
                        list.push(id);
                    }
                    lists.push((list, coefficient));
                }
                // Rank by use (most used first), ties by first appearance.
                let mut ranked = (0..factor_atoms.len() as u32).collect::<Vec<_>>();
                ranked.sort_by_key(|id| (std::cmp::Reverse(uses[*id as usize]), *id));
                let mut rank = vec![0u32; factor_atoms.len()];
                for (position, id) in ranked.iter().enumerate() {
                    rank[*id as usize] = position as u32;
                }
                for (list, _) in &mut lists {
                    for id in list.iter_mut() {
                        *id = rank[*id as usize];
                    }
                    list.sort_unstable();
                }
                lists.sort_by(|left, right| left.0.cmp(&right.0));
                if horner_reader() {
                    // vk5l-physrun: Horner over the trie of sorted factor lists,
                    // bottom-up: value(node) = Σ coefficients of the groups ending
                    // at the node + Σ_children factor · value(child); every factor
                    // multiplies a merged subtree sum once. Exact: the same total.
                    let factors = ranked
                        .iter()
                        .map(|id| self.cached(factor_atoms[*id as usize].as_view()))
                        .collect::<Result<Vec<_>, Declined>>()?;
                    let value = self.horner(&lists, 0, &factors)?;
                    for (k, v) in value {
                        add_into(&mut total, k, v);
                    }
                    return Ok(total);
                }
                let mut stack: Vec<(u32, Rc<PolyC<C>>)> = Vec::new();
                let unit = Rc::new(Self::unit());
                for (list, coefficient) in lists {
                    let common = stack
                        .iter()
                        .zip(&list)
                        .take_while(|((id, _), other)| id == *other)
                        .count();
                    stack.truncate(common);
                    for &id in &list[common..] {
                        let factor =
                            self.cached(factor_atoms[ranked[id as usize] as usize].as_view())?;
                        let previous = stack
                            .last()
                            .map(|(_, poly)| Rc::clone(poly))
                            .unwrap_or_else(|| Rc::clone(&unit));
                        let product = self.multiply(&previous, &factor)?;
                        stack.push((id, Rc::new(product)));
                    }
                    let loops = stack
                        .last()
                        .map(|(_, poly)| Rc::clone(poly))
                        .unwrap_or_else(|| Rc::clone(&unit));
                    self.multiply_into(&mut total, &coefficient, &loops)?;
                }
                Ok(total)
            }
            AtomView::Mul(_) => self.term(view),
            _ if !Self::has_loop(view) => self.term(view),
            AtomView::Fun(function) if function.get_symbol() == S.dot => self.dot_factor(view),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let exponent = crate::get_integer_from_atom(exponent)
                    .filter(|exponent| *exponent > 0)
                    .ok_or(Declined("a non-polynomial loop factor"))?;
                let base = self.cached(base)?;
                self.power(&base, exponent)
            }
            _ => Err(Declined("a loop momentum outside a scalar product")),
        }
    }

    /// vk5l-physrun: the Horner value of the sorted factor lists `lists`
    /// (all sharing their first `depth` factors): Σ of the coefficients of the
    /// lists that end at `depth`, plus Σ over the next factor `f` of
    /// `factors[f] · horner(lists continuing with f, depth + 1)`.
    #[allow(clippy::type_complexity)]
    fn horner(
        &mut self,
        lists: &[(Vec<u32>, PolyC<C>)],
        depth: usize,
        factors: &[Rc<PolyC<C>>],
    ) -> Result<PolyC<C>, Declined> {
        let mut value = PolyC::<C>::new();
        let mut start = 0;
        while start < lists.len() && lists[start].0.len() == depth {
            for (k, v) in &lists[start].1 {
                add_into(&mut value, *k, v.clone());
            }
            start += 1;
        }
        while start < lists.len() {
            let factor = lists[start].0[depth];
            let mut end = start + 1;
            while end < lists.len() && lists[end].0[depth] == factor {
                end += 1;
            }
            let below = self.horner(&lists[start..end], depth + 1, factors)?;
            self.multiply_into(&mut value, &factors[factor as usize], &below)?;
            start = end;
        }
        Ok(value)
    }

    /// One summand: numbers, spectators and loop-dependent factors.
    fn term(&mut self, term: AtomView) -> Result<PolyC<C>, Declined> {
        let factors = match term {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            other => vec![other],
        };
        self.term_factors(factors)
    }

    /// The product of `factors` (one summand, or part of it).
    fn term_factors(&mut self, factors: Vec<AtomView<'_>>) -> Result<PolyC<C>, Declined> {
        let mut value = C::one();
        let mut imaginary = false;
        // lane vsr-a: the term is `𝑖^imaginary · (value + 𝑖·other)`; `other`
        // is set once a machine-size `a + b𝑖` with both parts is read
        // (Symbolica collects `x·d + 𝑖x·d` into `(1+𝑖)·x·d`).
        let mut other: Option<C> = None;
        let mut spectators = Vec::new();
        let mut loops = Vec::new();
        for factor in factors {
            match factor {
                AtomView::Num(_) => {
                    if let Some((a, b)) =
                        gaussian(factor).filter(|(a, b)| !a.is_zero() && !b.is_zero())
                    {
                        let (a, b) = (C::from_rational(&a)?, C::from_rational(&b)?);
                        let o = other.take().unwrap_or_else(C::zero);
                        let mut real = value.mul(&a);
                        real.add(&o.mul(&b).neg());
                        let mut unit = value.mul(&b);
                        unit.add(&o.mul(&a));
                        value = real;
                        other = Some(unit);
                        continue;
                    }
                    let (number, phase) = number(factor)?;
                    let number = C::from_rational(&number)?;
                    value = value.mul(&number);
                    other = other.map(|o| o.mul(&number));
                    if phase {
                        if imaginary {
                            value = value.neg();
                            other = other.map(C::neg);
                        }
                        imaginary = !imaginary;
                    }
                }
                _ if !Self::has_loop(factor) => spectators.push(factor),
                _ => loops.push(self.cached(factor)?),
            }
        }
        let spectator = match spectators.as_slice() {
            [] => 0,
            [single] => self.spectators.intern(single.to_owned()),
            many => self.spectators.intern(Atom::mul_many(many.iter().copied())),
        };
        let spectator = if imaginary {
            spectator | IMAGINARY
        } else {
            spectator
        };
        // Smallest factors first.
        loops.sort_by_key(|poly| poly.len());
        let mut product = PolyC::<C>::from([((spectator, 0), value)]);
        if let Some(other) = other {
            // `𝑖^imaginary · 𝑖 · other`, with `𝑖·𝑖 = -1`.
            let other = if imaginary { other.neg() } else { other };
            product.retain(|_, value| !value.is_zero());
            add_into(&mut product, (spectator ^ IMAGINARY, 0), other);
        }
        for poly in loops {
            product = self.multiply(&product, &poly)?;
        }
        Ok(product)
    }

    fn dot_factor(&mut self, view: AtomView) -> Result<PolyC<C>, Declined> {
        let AtomView::Fun(function) = view else {
            unreachable!()
        };
        let arguments = function.iter().collect::<Vec<_>>();
        let [a, b] = arguments.as_slice() else {
            return Err(Declined("a dot with other than two arguments"));
        };
        self.dot(*a, *b)
    }
}

/// vk5l-physrun: the canonical polynomial of a closure numerator (times the
/// cut graph's factor) read with coefficients `C`, as exact rationals.
#[allow(clippy::too_many_arguments)]
fn read_numerator<C: Coef>(
    vacuum_momenta: &HashMap<Atom, Vec<Rational>>,
    cut_momenta: &HashMap<Atom, Vec<Rational>>,
    loops: usize,
    sigma: i64,
    count: usize,
    spectators: &mut Spectators,
    numerator: AtomView,
    factor: &Atom,
    stats: &mut DirectStats,
) -> Result<Poly, Declined> {
    let convert =
        |momenta: &HashMap<Atom, Vec<Rational>>| -> Result<HashMap<Atom, Vec<C>>, Declined> {
            momenta
                .iter()
                .map(|(momentum, vector)| {
                    Ok((
                        momentum.clone(),
                        vector
                            .iter()
                            .map(C::from_rational)
                            .collect::<Result<Vec<_>, _>>()?,
                    ))
                })
                .collect()
        };
    let vacuum = convert(vacuum_momenta)?;
    let cut = convert(cut_momenta)?;
    let mut reader = Reader::<C> {
        momenta: &vacuum,
        loops,
        sigma,
        count,
        spectators,
        cache: HashMap::new(),
        terms: 0,
    };
    let numerator_poly = reader.read(numerator)?;
    stats.numerator_terms += reader.terms;
    let polynomial = if *factor == Atom::num(1) {
        numerator_poly
    } else {
        let mut factor_reader = Reader::<C> {
            momenta: &cut,
            loops,
            sigma,
            count,
            spectators: reader.spectators,
            cache: HashMap::new(),
            terms: 0,
        };
        let factor_poly = factor_reader.read(factor.as_view())?;
        factor_reader.multiply(&numerator_poly, &factor_poly)?
    };
    Ok(polynomial
        .into_iter()
        .map(|(key, value)| (key, value.to_rational()))
        .collect())
}

/// The integer (rational) coefficients of a linear momentum over the
/// canonical `k(1..L)` and the user head.
fn canonical_vector(momentum: &Atom, loops: usize, head: &Atom) -> Result<Vec<Rational>, Declined> {
    let expanded = momentum.expand();
    let mut vector = vec![Rational::zero(); loops + 1];
    let mut add = |term: AtomView| -> Result<(), Declined> {
        let (scale, vector_atom) = match term {
            AtomView::Mul(product) => {
                let factors = product.iter().collect::<Vec<_>>();
                match factors.as_slice() {
                    [n @ AtomView::Num(_), v] | [v, n @ AtomView::Num(_)] => {
                        let (value, imaginary) = number(*n)?;
                        if imaginary {
                            return Err(Declined("an imaginary routing coefficient"));
                        }
                        (value, *v)
                    }
                    _ => return Err(Declined("a nonlinear routing")),
                }
            }
            other => (Rational::one(), other),
        };
        let slot = if vector_atom == head.as_view() {
            loops
        } else {
            let AtomView::Fun(function) = vector_atom else {
                return Err(Declined("a routing term is not a momentum"));
            };
            if function.get_symbol() != S.k || function.get_nargs() != 1 {
                return Err(Declined("a routing term is not a canonical loop momentum"));
            }
            let index = crate::get_integer_from_atom(function.iter().next().unwrap())
                .ok_or(Declined("a symbolic loop momentum index"))?;
            if index < 1 || index as usize > loops {
                return Err(Declined("a loop momentum outside the canonical range"));
            }
            index as usize - 1
        };
        vector[slot] += &scale;
        Ok(())
    };
    match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().try_for_each(&mut add)?,
        v if v.is_zero() => {}
        other => add(other)?,
    }
    Ok(vector)
}

/// A matched cut graph: everything the lowering needs that does not depend
/// on the numerator.
pub(crate) struct MatchedCut {
    pub request_family: &'static crate::p_integral::PFamilyData,
    pub powers: Vec<i64>,
    pub external: Atom,
    pub head: Atom,
    pub sigma: i64,
    /// The normalization factor of the cut graph (tree factors, negative
    /// powers), in the cut momenta.
    pub factor: Atom,
    pub rules: ReplacementRules,
    pub scaleless: bool,
    /// The loop momenta the cut graph binds (the labels of its lines' `k(j)`),
    /// against which a scaleless cut certifies its numerator.
    pub bound: crate::p_integral::reciprocal::Bound,
}

/// Normalize and match the cut graph `topology` once, as the ordinary path
/// does for every closure term. `Ok(None)` when the graph is scaleless by its
/// line powers: whether the closure vanishes depends on its numerator, which
/// [`scaleless_cut`] decides (no backend selection is involved).
pub(crate) fn match_cut(
    vakint: &Vakint,
    settings: &VakintSettings,
    topology: &Atom,
    closure_head: &Atom,
) -> Result<Result<Option<MatchedCut>, Declined>, VakintError> {
    let _timing = crate::timing::lower();
    let mut term = VakintTerm {
        integral: topology.clone(),
        numerator: Atom::num(1),
        vectors: Vec::new(),
    };
    if !term.normalize_propagator()? {
        return Ok(Ok(None));
    }
    vakint.validate_settings(settings)?;
    let external = term.propagator_external()?.ok_or_else(|| {
        crate::p_integral::invalid("a massive closure requires a massless p-integral")
    })?;
    if &external != closure_head {
        return Err(crate::p_integral::invalid(format!(
            "the cut graph uses {external}, but the closing line uses {closure_head}"
        )));
    }
    let bound = crate::p_integral::reciprocal::bound_loop_momenta(topology.as_view())?;
    let factor = term.numerator.clone();
    term.numerator = Atom::num(1);
    let matched = term.prepare_integral_specs(vakint, settings, None)?;
    if !matches!(matched.canonical_topology, Topology::Propagator(_)) {
        return Ok(Err(Declined("not a p-integral topology")));
    }
    match vakint.evaluation_method(settings, &matched.canonical_topology) {
        Some(EvaluationMethod::RustRed(_))
            if crate::p_integral::massive::rustred_max_rank().is_none() => {}
        _ => return Ok(Err(Declined("not reduced by RustRed alone"))),
    }
    let one = Atom::num(1);
    let request = matched
        .propagator_request(one.as_view())
        .ok_or_else(|| crate::p_integral::invalid("a p-integral match has a propagator request"))?;
    let (head, sigma) = external_head(&request.external)?;
    let scaleless = parts::split(
        request.family,
        request.powers,
        Atom::num(1).as_view(),
        &request.external,
    )?
    .is_none();
    Ok(Ok(Some(MatchedCut {
        request_family: request.family,
        powers: request.powers.to_vec(),
        external: request.external.clone(),
        head,
        sigma,
        factor,
        rules: matched,
        scaleless,
        bound,
    })))
}

/// vk5l-physrun (shared path, rule 17): a plain p-integral request (any loop
/// count) through the direct reader and the Horner slot substitution: its
/// canonical numerator is already in the canonical momenta and the user head,
/// so the cut is the request itself (no replacement rules, identity routing).
/// `Err(Declined)`: the ordinary split and lowering run.
pub(crate) fn lower_request(
    settings: &VakintSettings,
    handle: &PLibraryHandle,
    request: &PropagatorRequest,
    stats: &mut DirectStats,
) -> Result<Result<BTreeMap<Channel, FoldedInputs>, Declined>, VakintError> {
    let _timing = crate::timing::lower();
    let (head, sigma) = external_head(&request.external)?;
    let scaleless = parts::split(
        request.family,
        request.powers,
        Atom::num(1).as_view(),
        &request.external,
    )?
    .is_none();
    let cut = MatchedCut {
        request_family: request.family,
        powers: request.powers.to_vec(),
        external: request.external.clone(),
        head: head.clone(),
        sigma,
        factor: Atom::num(1),
        rules: ReplacementRules::default(),
        scaleless,
        bound: (1..=request.family.loops as i64).collect(),
    };
    let mut routing = (1..=request.family.loops as i64)
        .map(|index| (function!(S.k, index), function!(S.k, index)))
        .collect::<Vec<_>>();
    routing.push((head.clone(), head));
    lower_closure(
        settings,
        handle,
        &cut,
        &routing,
        request.canonical_numerator,
        stats,
    )
}

/// The folded channels of one closure, lowered directly; `Err(Declined)` for
/// the ordinary path.
#[allow(clippy::too_many_arguments)]
pub(crate) fn lower_closure(
    settings: &VakintSettings,
    handle: &PLibraryHandle,
    cut: &MatchedCut,
    routing: &[(Atom, Atom)],
    numerator: AtomView,
    stats: &mut DirectStats,
) -> Result<Result<BTreeMap<Channel, FoldedInputs>, Declined>, VakintError> {
    let _timing = crate::timing::lower();
    lower_closure_source(
        settings,
        handle,
        cut,
        routing,
        NumeratorSource::Single(numerator),
        stats,
    )
}

/// Reads of shared numerator blocks, reused by every pattern whose cut maps
/// the vacuum loop momenta the same way (vk4l-beta-slow; the remainder
/// boundary). Keyed by the canonical images of the vacuum momenta, the head
/// sign and the loop count; each key owns one spectator table, so that the
/// polynomials of its blocks share spectator ids.
#[derive(Default)]
pub(crate) struct BlockReadCache {
    entries: HashMap<String, (Spectators, HashMap<usize, Rc<Poly>>)>,
    /// Block reads served from the cache / performed.
    pub hits: usize,
    pub reads: usize,
    /// Per block index: whether the block can change the scaleless sector of
    /// a cut (external review 3, finding 2), decided once per boundary.
    sector: HashMap<usize, bool>,
    /// Per block and set of admissible loop labels, whether it certifies a
    /// zero decided from the topology (asked on scaleless cuts only; each
    /// block is scanned once per set).
    certified: HashMap<(usize, Vec<i64>), bool>,
}

impl BlockReadCache {
    /// `decide(block)` for block `index`, computed once.
    pub(crate) fn block_changes_sector(&mut self, index: usize, decide: impl FnOnce() -> bool) -> bool {
        *self.sector.entry(index).or_insert_with(decide)
    }
}

/// The loop labels `j` of the source momenta `k(j)` that a scaleless cut may
/// certify: those `routing` maps onto momenta made of the cut's bound loop
/// momenta `cut` alone, and those it does not map that `cut` binds itself.
/// `None` when the routing could turn a loop-free source factor into a
/// loop-dependent one (an external head routed onto a loop momentum) or holds
/// an invalid momentum: then only the routed numerator decides.
fn source_bound(routing: &[(Atom, Atom)], cut: &Bound) -> Option<Bound> {
    use crate::p_integral::reciprocal::{domain_valid, loop_labels};
    let mut bound = Bound::new();
    let mut routed = Bound::new();
    for (head, image) in routing {
        if !domain_valid(image.as_view()) {
            return None;
        }
        let labels = loop_labels(image.as_view())?;
        match loop_labels(head.as_view())?
            .into_iter()
            .collect::<Vec<_>>()
            .as_slice()
        {
            [] => {
                if !labels.is_empty() {
                    return None;
                }
            }
            [label] if head.contains_symbol(S.k) => {
                routed.insert(*label);
                if labels.is_subset(cut) {
                    bound.insert(*label);
                }
            }
            _ => return None,
        }
    }
    bound.extend(cut.difference(&routed));
    Some(bound)
}

/// Whether every part of `source` certifies a zero decided from the topology
/// ([`reciprocal::certified`]: domain-valid, a polynomial in the loop momenta
/// that the routing maps onto the cut's bound ones, loop-free spectators).
///
/// [`reciprocal::certified`]: crate::p_integral::reciprocal::certified
fn certified_source(
    source: &mut NumeratorSource<'_>,
    routing: &[(Atom, Atom)],
    cut: &Bound,
) -> bool {
    use crate::p_integral::reciprocal::certified;
    let Some(bound) = source_bound(routing, cut) else {
        return false;
    };
    match source {
        NumeratorSource::Single(numerator) => certified(*numerator, &bound),
        NumeratorSource::Blocks {
            blocks,
            terms,
            cache,
        } => {
            let key = bound.iter().copied().collect::<Vec<_>>();
            terms.iter().all(|(block, coefficient)| {
                *cache
                    .certified
                    .entry((*block, key.clone()))
                    .or_insert_with(|| certified(blocks[*block].as_view(), &bound))
                    && certified(coefficient.as_view(), &bound)
            })
        }
    }
}

/// Whether `topology` or a part of `source` carries vakint's analytic line
/// marker (`ep(q,m)` or its explicit power `(-dot(q,q)/μ²)^(-m·ε)`): such a
/// closure belongs to the raised-cut evaluator, never to the polynomial
/// certificate of a scaleless cut.
fn analytic_marker(
    topology: &Atom,
    source: &NumeratorSource<'_>,
    settings: &VakintSettings,
) -> bool {
    use crate::p_integral::MassiveClosure;
    let epsilon = vk_symbol!(&settings.epsilon_symbol);
    let marked = |view: AtomView| MassiveClosure::has_analytic_momentum(view, epsilon);
    crate::p_integral::epsilon_raising::has_marker(topology.as_view())
        || match source {
            NumeratorSource::Single(numerator) => marked(*numerator),
            NumeratorSource::Blocks { blocks, terms, .. } => {
                terms.iter().any(|(block, coefficient)| {
                    marked(blocks[*block].as_view()) || marked(coefficient.as_view())
                })
            }
        }
}

/// The decline of a closure with an analytic line marker on a scaleless cut.
const ANALYTIC_MARKER: Declined =
    Declined("an analytic line marker on a scaleless cut (the raised-cut evaluator decides)");

/// The closure of a numerator on a cut graph that is scaleless by its line
/// powers ([`match_cut`] returned `Ok(None)`). An analytic line marker is
/// recognised first and declined to its designated evaluator (the ordinary
/// path's raised cut, the strict boundary's `evaluate_raised_direct`).
/// `Ok(Ok(()))`: an exact zero, either because every part of the numerator
/// certifies it ([`certified_source`]; no backend is selected, so no setting
/// such as the rank limit is involved), or because the ordinary normalization
/// certifies the routed numerator. Otherwise the routed numerator takes
/// exactly the ordinary path's normalization
/// ([`VakintTerm::normalize_propagator`]): its refusal (an unmatched,
/// non-polynomial, unbound or singular factor) is returned as the error, as
/// on the ordinary path, and a reciprocal line square that lifts the graph is
/// declined to the ordinary path, which absorbs it.
pub(crate) fn scaleless_cut(
    settings: &VakintSettings,
    topology: &Atom,
    routing: &[(Atom, Atom)],
    mut source: NumeratorSource<'_>,
) -> Result<Result<(), Declined>, VakintError> {
    if analytic_marker(topology, &source, settings) {
        return Ok(Err(ANALYTIC_MARKER));
    }
    let cut = crate::p_integral::reciprocal::bound_loop_momenta(topology.as_view())?;
    if certified_source(&mut source, routing, &cut) {
        return Ok(Ok(()));
    }
    let numerator = match source {
        NumeratorSource::Single(numerator) => numerator.to_owned(),
        NumeratorSource::Blocks { blocks, terms, .. } => {
            let products = terms
                .iter()
                .map(|(block, coefficient)| &blocks[*block] * coefficient)
                .collect::<Vec<_>>();
            Atom::add_many(products.iter())
        }
    };
    // The ordinary closure input `numerator(routing).expand() * topology`.
    let replacements = routing
        .iter()
        .map(|(head, image)| symbolica::id::Replacement::new(head.to_pattern(), image.clone()))
        .collect::<Vec<_>>();
    let mut term = VakintTerm {
        integral: topology.clone(),
        numerator: numerator.replace_multiple(&replacements).expand(),
        vectors: Vec::new(),
    };
    Ok(if term.normalize_propagator()? {
        Err(Declined(
            "a reciprocal line square lifts a scaleless cut graph (the ordinary path absorbs it)",
        ))
    } else {
        Ok(())
    })

}

/// The numerator of one lowering: one expression, or `Σ blocks[t] · R_t`
/// with the block reads cached.
pub(crate) enum NumeratorSource<'a> {
    Single(AtomView<'a>),
    Blocks {
        blocks: &'a [Atom],
        terms: &'a [(usize, Atom)],
        cache: &'a mut BlockReadCache,
    },
}

/// [`lower_closure`] of a [`NumeratorSource`]. For `Blocks`, the canonical
/// polynomial is `Σ_t read(blocks[t]) · read(R_t)` (exact rational sparse
/// polynomials, as the reader multiplies the factors of one product), then
/// times the cut factor; the classification, slot substitution and key
/// emission are those of a single numerator, so the folded input equals
/// that of the assembled numerator.
#[allow(clippy::too_many_arguments)]
pub(crate) fn lower_closure_source(
    settings: &VakintSettings,
    handle: &PLibraryHandle,
    cut: &MatchedCut,
    routing: &[(Atom, Atom)],
    mut source: NumeratorSource<'_>,
    stats: &mut DirectStats,
) -> Result<Result<BTreeMap<Channel, FoldedInputs>, Declined>, VakintError> {
    let _timing = crate::timing::lower();
    if cut.scaleless {
        // A zero from the sector alone needs a certified numerator; an analytic
        // line marker goes to its evaluator, anything else (a reciprocal line
        // square that can lift the sector, an opaque loop-dependent factor) is
        // decided by the ordinary path.
        if analytic_marker(&Atom::num(1), &source, settings) {
            return Ok(Err(ANALYTIC_MARKER));
        }
        if certified_source(&mut source, routing, &cut.bound) {
            return Ok(Ok(BTreeMap::new()));
        }
        return Ok(Err(Declined(
            "a scaleless cut with a numerator that is not a certified polynomial",
        )));
    }
    // vk5l-physrun: a negative line power is a numerator factor of the
    // ordinary split (`negative_powers` in parts::split_with), which this
    // lowering does not form: the ordinary path takes the request.
    if cut.powers.iter().any(|power| *power < 0) {
        return Ok(Err(Declined("a negative line power")));
    }
    let exact = match &source {
        NumeratorSource::Single(numerator) => crate::utils::has_only_exact_numbers(*numerator),
        NumeratorSource::Blocks { blocks, terms, .. } => {
            terms.iter().all(|(block, coefficient)| {
                crate::utils::has_only_exact_numbers(blocks[*block].as_view())
                    && crate::utils::has_only_exact_numbers(coefficient.as_view())
            })
        }
    };
    if !exact {
        return Ok(Err(Declined("inexact numbers")));
    }
    let family = P_FAMILIES
        .iter()
        .position(|family| family.name == cut.request_family.name)
        .ok_or_else(|| {
            crate::p_integral::invalid(format!("unknown family {}", cut.request_family.name))
        })?;
    let top: PTop = handle.top(family)?;
    let presentation = handle.library.presentation(top.presentation);
    let loops = cut.request_family.loops;
    if usize::from(presentation.loops) != loops
        || top.arity as u32 * BITS > 128
        || (loops * (loops + 1) / 2 + loops) as u32 * BITS > J_SHIFT
    {
        return Ok(Err(Declined("a presentation beyond the packed range")));
    }
    // The cut momenta in canonical coordinates: each cut loop momentum through
    // the matched images.
    let canonical = |momentum: &Atom| -> Result<Result<Vec<Rational>, Declined>, VakintError> {
        let mut probe = VakintTerm {
            integral: Atom::num(1),
            numerator: momentum.clone(),
            vectors: Vec::new(),
        };
        probe.apply_numerator_replacement_rules(&cut.rules, settings)?;
        Ok(canonical_vector(&probe.numerator, loops, &cut.head))
    };
    let mut cut_momenta = HashMap::new();
    for index in 1..=loops as i64 {
        let momentum = function!(S.k, index);
        match canonical(&momentum)? {
            Ok(vector) => {
                cut_momenta.insert(momentum, vector);
            }
            Err(declined) => return Ok(Err(declined)),
        }
    }
    let mut head_vector = vec![Rational::zero(); loops + 1];
    head_vector[loops] = Rational::one();
    cut_momenta.insert(cut.head.clone(), head_vector);
    let integral = super::p_integral::integral_name(&PropagatorRequest {
        family: cut.request_family,
        powers: &cut.powers,
        canonical_numerator: Atom::num(1).as_view(),
        external: cut.external.clone(),
    });
    let frame = CutFrame {
        top,
        loops,
        cut_momenta,
        powers: cut.powers.clone(),
        head: cut.head.clone(),
        sigma: cut.sigma,
        factor: cut.factor.clone(),
        rules: Some(&cut.rules),
        integral,
        absorbed_power: 0,
    };
    lower_frame(settings, handle, &frame, routing, source, stats)
}

/// What the generic body of the direct lowering ([`lower_frame`]) reads of a
/// cut: the presentation (`top`: id, line slots, arity) and its loop count,
/// the cut momenta (`k(i)` and the head) over the presentation's
/// `(k_1, .., k_L, head)` with `q = sigma · head`, the line powers in slot
/// order, the normalisation factor, the matcher's rules (spectator images;
/// `None`: none apply) and the integral's diagnostic name. Built from a
/// vakint family match ([`lower_closure_source`]) or from an ε-shifted
/// RustRed family ([`crate::p_integral::eps_family`]).
pub(crate) struct CutFrame<'a> {
    pub top: PTop,
    pub loops: usize,
    pub cut_momenta: HashMap<Atom, Vec<Rational>>,
    pub powers: Vec<i64>,
    pub head: Atom,
    pub sigma: i64,
    pub factor: Atom,
    pub rules: Option<&'a ReplacementRules>,
    pub integral: String,
    /// The powers of lines that carried the head alone and are factors
    /// `(−q²)^(−n)` of the result (an ε-family frame): they count in the
    /// scale power like the slot powers.
    pub absorbed_power: i64,
}

/// The body of the direct lowering on a [`CutFrame`]: the numerator read in
/// the frame's coordinates, classified, and lowered onto the presentation's
/// slots (as [`lower_closure_source`] lowers a matched cut).
pub(crate) fn lower_frame(
    settings: &VakintSettings,
    handle: &PLibraryHandle,
    frame: &CutFrame<'_>,
    routing: &[(Atom, Atom)],
    source: NumeratorSource<'_>,
    stats: &mut DirectStats,
) -> Result<Result<BTreeMap<Channel, FoldedInputs>, Declined>, VakintError> {
    let top = frame.top;
    let presentation = handle.library.presentation(top.presentation);
    let loops = frame.loops;
    let cut_momenta = &frame.cut_momenta;
    let mut vacuum_momenta = HashMap::new();
    for (vacuum, image) in routing {
        let reader_momenta = cut_momenta;
        let expanded = image.expand();
        let mut total = vec![Rational::zero(); loops + 1];
        let mut add = |term: AtomView| -> Result<(), Declined> {
            let (scale, head) = match term {
                AtomView::Mul(product) => {
                    let factors = product.iter().collect::<Vec<_>>();
                    match factors.as_slice() {
                        [n @ AtomView::Num(_), v] | [v, n @ AtomView::Num(_)] => {
                            let (value, imaginary) = number(*n)?;
                            if imaginary {
                                return Err(Declined("an imaginary routing coefficient"));
                            }
                            (value, *v)
                        }
                        _ => return Err(Declined("a nonlinear routing")),
                    }
                }
                other => (Rational::one(), other),
            };
            let vector = reader_momenta
                .get(&head.to_owned())
                .ok_or(Declined("a routing image outside the cut momenta"))?;
            for (slot, value) in total.iter_mut().zip(vector) {
                *slot += &(&scale * value);
            }
            Ok(())
        };
        let outcome = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().try_for_each(&mut add),
            other => add(other),
        };
        if let Err(declined) = outcome {
            return Ok(Err(declined));
        }
        vacuum_momenta.insert(vacuum.clone(), total);
    }
    let count = loops * (loops + 1) / 2 + loops;
    let phase = std::time::Instant::now();
    let mut local_spectators = Spectators::new();
    let (polynomial, spectators): (Poly, &Spectators) = match source {
        NumeratorSource::Single(numerator) => {
            // vk5l-physrun: machine-integer coefficients first (no gcd per operation,
            // small entries); exact rationals when an input is not an integer or an
            // operation overflows. Same polynomial either way.
            let polynomial = match read_numerator::<i128>(
                &vacuum_momenta,
                &cut_momenta,
                loops,
                frame.sigma,
                count,
                &mut local_spectators,
                numerator,
                &frame.factor,
                stats,
            ) {
                Ok(polynomial) if !OVERFLOW.with(|flag| flag.replace(false)) => polynomial,
                _ => {
                    OVERFLOW.with(|flag| flag.set(false));
                    match read_numerator::<Rational>(
                        &vacuum_momenta,
                        &cut_momenta,
                        loops,
                        frame.sigma,
                        count,
                        &mut local_spectators,
                        numerator,
                        &frame.factor,
                        stats,
                    ) {
                        Ok(polynomial) => {
                            // The same numerator read over exact rationals.
                            crate::p_integral::route_census::widen(
                                crate::p_integral::route_census::Site::ReadI128ToRational,
                            );
                            polynomial
                        }
                        Err(declined) => return Ok(Err(declined)),
                    }
                }
            };
            (polynomial, &local_spectators)
        }
        NumeratorSource::Blocks {
            blocks,
            terms,
            cache,
        } => {
            let mut prefix = format!("{loops}|{}|", frame.sigma);
            let mut images = vacuum_momenta.iter().collect::<Vec<_>>();
            images.sort_by_key(|(momentum, _)| momentum.to_canonical_string());
            for (momentum, vector) in images {
                prefix.push_str(&momentum.to_canonical_string());
                prefix.push_str(&format!("{vector:?};"));
            }
            let BlockReadCache {
                entries,
                hits,
                reads: read_count,
                ..
            } = cache;
            let (table, reads) = entries
                .entry(prefix)
                .or_insert_with(|| (Spectators::new(), HashMap::new()));
            let mut total = Poly::default();
            for (block, coefficient) in terms.iter() {
                let block_poly = match reads.get(block) {
                    Some(poly) => {
                        *hits += 1;
                        Rc::clone(poly)
                    }
                    None => {
                        *read_count += 1;
                        let mut reader = Reader::<Rational> {
                            momenta: &vacuum_momenta,
                            loops,
                            sigma: frame.sigma,
                            count,
                            spectators: table,
                            cache: HashMap::new(),
                            terms: 0,
                        };
                        let poly = match reader.read(blocks[*block].as_view()) {
                            Ok(poly) => Rc::new(poly),
                            Err(declined) => return Ok(Err(declined)),
                        };
                        stats.numerator_terms += reader.terms;
                        reads.insert(*block, Rc::clone(&poly));
                        poly
                    }
                };
                let mut reader = Reader::<Rational> {
                    momenta: &vacuum_momenta,
                    loops,
                    sigma: frame.sigma,
                    count,
                    spectators: table,
                    cache: HashMap::new(),
                    terms: 0,
                };
                let coefficient_poly = match reader.read(coefficient.as_view()) {
                    Ok(poly) => poly,
                    Err(declined) => return Ok(Err(declined)),
                };
                if let Err(declined) =
                    reader.multiply_into(&mut total, &*block_poly, &coefficient_poly)
                {
                    return Ok(Err(declined));
                }
            }
            total.retain(|_, value| !value.is_zero());
            let polynomial = if frame.factor == Atom::num(1) {
                total
            } else {
                let mut reader = Reader::<Rational> {
                    momenta: &cut_momenta,
                    loops,
                    sigma: frame.sigma,
                    count,
                    spectators: table,
                    cache: HashMap::new(),
                    terms: 0,
                };
                let factor_poly = match reader.read(frame.factor.as_view()) {
                    Ok(poly) => poly,
                    Err(declined) => return Ok(Err(declined)),
                };
                match reader.multiply(&total, &factor_poly) {
                    Ok(poly) => poly,
                    Err(declined) => return Ok(Err(declined)),
                }
            };
            (polynomial, &*table)
        }
    };
    stats.canonical_terms += polynomial.len();
    stats.read_seconds += phase.elapsed().as_secs_f64();
    let phase = std::time::Instant::now();

    // Classify the canonical terms as the ordinary split does: the spectator
    // image of the ordinary numerator rewrites, split into
    // (monomial, ε-basis, value) terms, times `dot(head, head)^j`, merged per
    // canonical loop monomial and symbolic part. THE CANONICAL CHANNEL
    // ([`Channel::canonical`], ANSWERS-18 C3): every power `n` of `Q² =
    // dot(head, head)` — the packed `j` and any in the spectator image — is
    // scale power with the sign `(−1)^n`, never spectator, so that a key the
    // two spellings cancel meets in one bucket and is not emitted.
    let epsilon = vk_symbol!(&settings.epsilon_symbol);
    let mut images = HashMap::<u32, Rc<Vec<(Atom, Atom, Rational, bool)>>>::new();
    let mut monomials = Spectators::new();
    let mut bases = Spectators::new();
    // (monomial id, j) -> (id of the monomial without Q², power n of Q²).
    let mut powered = HashMap::<(u32, u32), (u32, i64)>::new();
    // (loop monomial, monomial id, Q² power, basis id) -> (real, imaginary) value.
    let mut merged = HashMap::<(u128, u32, i64, u32), (Rational, Rational)>::new();
    let loop_mask = (1u128 << J_SHIFT) - 1;
    for ((spectator, packed), value) in polynomial {
        let id = spectator & !IMAGINARY;
        let imaginary = spectator & IMAGINARY != 0;
        let image = match images.get(&id) {
            Some(image) => Rc::clone(image),
            None => {
                let atom = &spectators.atoms[id as usize];
                let transformed = match spectator_image(settings, frame.rules, &frame.head, atom)? {
                    Ok(transformed) => transformed,
                    Err(declined) => return Ok(Err(declined)),
                };
                let terms = Rc::new(unit_phases(spectator_terms(&transformed, epsilon)));
                images.insert(id, Rc::clone(&terms));
                terms
            }
        };
        let j = (packed >> J_SHIFT) as u32;
        let loop_monomial = packed & loop_mask;
        for (monomial, basis, coefficient, unit) in image.iter() {
            let monomial_id = monomials.intern(monomial.clone());
            let (monomial_id, n) = *powered.entry((monomial_id, j)).or_insert_with(|| {
                let atom = monomials.atoms[monomial_id as usize].clone();
                let (n, rest) = split_head_square(&atom, &frame.head);
                (monomials.intern(rest), n + j as i64)
            });
            let basis_id = bases.intern(basis.clone());
            let entry = merged
                .entry((loop_monomial, monomial_id, n, basis_id))
                .or_insert_with(|| (Rational::zero(), Rational::zero()));
            let contribution = &value * coefficient;
            let contribution = if n % 2 != 0 { -contribution } else { contribution };
            // The phase `𝑖^imaginary · 𝑖^unit` ([`unit_phases`]): `𝑖·𝑖 = -1`.
            match (imaginary, *unit) {
                (false, false) => entry.0 += &contribution,
                (true, true) => entry.0 -= &contribution,
                _ => entry.1 += &contribution,
            }
        }
    }
    stats.spectators += images.len();
    stats.merged_terms += merged.len();
    stats.classify_seconds += phase.elapsed().as_secs_f64();
    let phase = std::time::Instant::now();

    // Lower every distinct loop monomial once and accumulate the folded
    // channels.
    let total_power: i64 =
        frame.powers.iter().filter(|power| **power > 0).sum::<i64>() + frame.absorbed_power;
    let base = (0..top.arity)
        .map(|slot| {
            if slot < top.line_count {
                frame.powers[slot].max(0)
            } else {
                0
            }
        })
        .collect::<Vec<_>>();
    let mut forms = Vec::with_capacity(count);
    for index in 0..count {
        let (a, b) = canonical_rows(index, loops);
        match presentation.express_scalar_product(&a, &b) {
            Ok(form) => forms.push(form),
            Err(_) => {
                return Ok(Err(Declined(
                    "a scalar product the presentation cannot express",
                )));
            }
        }
    }
    // Gather the canonical loop polynomial of every bucket
    // (monomial, phase, scale power, basis), then substitute the slot forms
    // into each bucket polynomial at once (multivariate Horner): sums are
    // merged after every multiplication, so the product of forms of each
    // monomial is never formed on its own. The lowered keys and exact values
    // are those of lowering every monomial and summing.
    let mut keys = Vec::<Vec<i64>>::new();
    let imaginary_unit = Atom::i();
    let mut bucket_ids = HashMap::<(u32, bool, i64, u32), usize>::new();
    let mut bucket_terms = Vec::<Vec<(u128, Rational)>>::new();
    let mut distinct = ahash::AHashSet::<u128>::new();
    for ((loop_monomial, monomial_id, n, basis_id), (real, imaginary)) in merged {
        // lane vsr-a: a coefficient with real and imaginary parts `a + b𝑖`
        // goes to the buckets of `monomial` (a) and `𝑖·monomial` (b).
        for (value, phase) in [(real, false), (imaginary, true)] {
            if value.is_zero() {
                continue;
            }
            // a coefficient beyond a machine rational is exact too: its
            // bucket takes the exact rational substitution (substitute_integer
            // returns None for large numbers; lane-rows2 refusal A), and
            // RustRed takes it at any size (R15-2)
            let r = degree(loop_monomial, count) as i64;
            let scale_power = 2 * loops as i64 - total_power + r + n;
            distinct.insert(loop_monomial);
            let next = bucket_terms.len();
            let bucket = *bucket_ids
                .entry((monomial_id, phase, scale_power, basis_id))
                .or_insert_with(|| {
                    bucket_terms.push(Vec::new());
                    next
                });
            bucket_terms[bucket].push((loop_monomial, value));
        }
    }
    stats.distinct_monomials += distinct.len();
    // lane prune: with zero-sector pruning on, the census table of the top
    // (unknown: nothing is pruned). A lowering whose buckets share a channel
    // and ε-basis (summed below; lane vsr-a: no longer declined) does not
    // prune.
    let prune_mode = zero_prune();
    let zero_table = match prune_mode {
        ZeroPrune::Off => None,
        ZeroPrune::End | ZeroPrune::Early | ZeroPrune::Check => match handle.zero_sectors(top) {
            Ok(table) => Some(table),
            Err(_) => {
                stats.prune_unknown += 1;
                None
            }
        },
    };
    let zero_table = zero_table.filter(|_| {
        let mut targets = ahash::AHashSet::new();
        let separate = bucket_ids
            .keys()
            .all(|(monomial_id, phase, scale_power, basis_id)| {
                let monomial = &monomials.atoms[*monomial_id as usize];
                let coefficient = if *phase {
                    monomial * &imaginary_unit
                } else {
                    monomial.clone()
                };
                targets.insert((*scale_power, coefficient, *basis_id))
            });
        if !separate {
            stats.prune_shared_channel += 1;
        }
        separate
    });
    let slot_prune = zero_table.as_deref().map(|zero| SlotPrune {
        zero,
        lines: base[..top.line_count]
            .iter()
            .map(|power| *power as u32)
            .collect(),
    });
    if slot_prune.is_some() {
        stats.prune_known += 1;
    }
    let work = SlotWork {
        early: slot_prune.as_ref().filter(|_| prune_mode.early()),
        products: Cell::new(0),
        dropped: Cell::new(0),
    };
    // vk5l-physrun: a lowered key is a function of its packed slot monomial
    // (the line powers are fixed per closure): key ids by monomial, each key
    // vector built once; a bucket holds its (key id, value) pairs (the
    // substitution gives each monomial once per bucket).
    let mut buckets = Vec::<Vec<(usize, Rational)>>::with_capacity(bucket_terms.len());
    let integer_forms = IntegerForms::new(&forms);
    let mut monomial_ids = HashMap::<u128, usize>::new();
    for mut terms in bucket_terms {
        let unpruned =
            (prune_mode == ZeroPrune::Check && work.early.is_some()).then(|| terms.clone());
        let substituted = match integer_forms
            .as_ref()
            .and_then(|integer| substitute_integer(&terms, count, integer, &work))
        {
            Some(substituted) => substituted,
            None => {
                crate::p_integral::route_census::widen(
                    crate::p_integral::route_census::Site::SlotsIntegerToRational,
                );
                substitute(&mut terms, count, &forms, &work)
            }
        };
        // lane prune, `VAKINT_P_ZERO_PRUNE=check`: the bucket substituted
        // without pruning has the same keys outside zero sectors, with the
        // same values.
        if let (Some(mut terms), Some(prune)) = (unpruned, &slot_prune) {
            let plain = SlotWork {
                early: None,
                products: Cell::new(0),
                dropped: Cell::new(0),
            };
            let full = match integer_forms
                .as_ref()
                .and_then(|integer| substitute_integer(&terms, count, integer, &plain))
            {
                Some(full) => full,
                None => substitute(&mut terms, count, &forms, &plain),
            };
            let live = |polynomial: &HashMap<u128, Rational>| {
                polynomial
                    .iter()
                    .filter(|(monomial, value)| !value.is_zero() && !prune.is_zero(**monomial))
                    .map(|(monomial, value)| (*monomial, value.clone()))
                    .collect::<BTreeMap<_, _>>()
            };
            let (expected, actual) = (live(&full), live(&substituted));
            if expected != actual {
                return Err(crate::p_integral::invalid(format!(
                    "VAKINT_P_ZERO_PRUNE=check: early pruning changed the lowered keys outside \
                     the zero sectors of presentation {} ({} keys unpruned, {} pruned)",
                    top.presentation.0,
                    expected.len(),
                    actual.len()
                )));
            }
            stats.prune_checked += 1;
        }
        let mut bucket = Vec::with_capacity(substituted.len());
        for (monomial, value) in substituted {
            if value.is_zero() {
                continue;
            }
            if let Some(prune) = &slot_prune
                && prune.is_zero(monomial)
            {
                stats.pruned_end += 1;
                continue;
            }
            let next = keys.len();
            let id = *monomial_ids.entry(monomial).or_insert_with(|| {
                let key = (0..top.arity)
                    .map(|slot| {
                        base[slot] - ((monomial >> (BITS * slot as u32)) & ((1 << BITS) - 1)) as i64
                    })
                    .collect::<Vec<_>>();
                keys.push(key);
                next
            });
            bucket.push((id, value));
            stats.lowered += 1;
        }
        buckets.push(bucket);
    }
    stats.pruned_early += work.dropped.get();
    stats.slot_products += work.products.get() - work.dropped.get();
    stats.scatter_seconds += phase.elapsed().as_secs_f64();
    let phase = std::time::Instant::now();
    let integral = frame.integral.clone();
    let mut folded = BTreeMap::<Channel, FoldedInputs>::new();
    for ((monomial_id, phase, scale_power, basis_id), bucket) in bucket_ids {
        let inputs = std::mem::take(&mut buckets[bucket])
            .into_iter()
            .filter(|(_, value)| !value.is_zero())
            .map(|(id, value)| ((top.presentation, keys[id].clone()), value))
            .collect::<BTreeMap<_, _>>();
        if inputs.is_empty() {
            continue;
        }
        let monomial = &monomials.atoms[monomial_id as usize];
        let coefficient = if phase {
            monomial * &imaginary_unit
        } else {
            monomial.clone()
        };
        let target = folded
            .entry(Channel {
                loops,
                head: frame.head.clone(),
                scale_power,
                coefficient,
            })
            .or_default();
        target.integrals = BTreeSet::from([integral.clone()]);
        let basis = bases.atoms[basis_id as usize].clone();
        // lane vsr-a: buckets of one channel and basis (after [`unit_phases`]
        // only a monomial with a number factor beyond a machine rational can
        // give them) are summed key by key, as the batch fold sums requests
        // (`fold_requests`): R(A) + R(B) = R(A + B), exactly.
        match target.by_basis.entry(basis) {
            std::collections::btree_map::Entry::Vacant(vacant) => {
                vacant.insert(inputs);
            }
            std::collections::btree_map::Entry::Occupied(mut occupied) => {
                let sum = occupied.get_mut();
                for (key, value) in inputs {
                    *sum.entry(key).or_insert_with(Rational::zero) += &value;
                }
                sum.retain(|_, value| !value.is_zero());
            }
        }
    }
    folded.retain(|_, target| {
        target.by_basis.retain(|_, inputs| !inputs.is_empty());
        !target.by_basis.is_empty()
    });
    stats.folded += folded.len();
    stats.finish_seconds += phase.elapsed().as_secs_f64();
    Ok(Ok(folded))
}

/// The momentum rows `(a, b)` over `(k_1..k_L, q)` of canonical scalar
/// product `index` (the packing order of [`Reader`]).
fn canonical_rows(index: usize, loops: usize) -> (Vec<i64>, Vec<i64>) {
    let unit = |position: usize| {
        let mut row = vec![0; loops + 1];
        row[position] = 1;
        row
    };
    let mut position = 0;
    for i in 0..loops {
        for j in i..loops {
            if position == index {
                return (unit(i), unit(j));
            }
            position += 1;
        }
    }
    (unit(index - position), unit(loops))
}

/// lane prune: the zero-sector test of one closure's lowered slot monomials
/// ([`super::p_zero`]).
struct SlotPrune<'a> {
    zero: &'a ZeroSectors,
    /// The request's power of every line slot (the key of a slot monomial is
    /// this power minus the slot's exponent on a line, minus the exponent on
    /// an ISP).
    lines: Vec<u32>,
}

impl SlotPrune<'_> {
    /// The sector of a packed slot monomial's key: the lines whose power stays
    /// positive.
    fn support(&self, monomial: u128) -> u64 {
        self.lines
            .iter()
            .enumerate()
            .filter(|(slot, power)| {
                (((monomial >> (BITS * *slot as u32)) & ((1 << BITS) - 1)) as u32) < **power
            })
            .fold(0, |support, (slot, _)| support | 1 << slot)
    }

    /// Whether the key of a packed slot monomial lies in a zero sector.
    fn is_zero(&self, monomial: u128) -> bool {
        self.zero.is_zero(self.support(monomial))
    }
}

/// lane prune: the work counters of one closure's slot substitution and, for
/// early pruning, its zero-sector test.
struct SlotWork<'a> {
    early: Option<&'a SlotPrune<'a>>,
    /// Products formed or dropped (a term times a form's constant or slot term).
    products: Cell<usize>,
    /// Products dropped by early pruning.
    dropped: Cell<usize>,
}

impl SlotWork<'_> {
    fn count(&self, terms: usize, form_terms: usize) {
        self.products.set(self.products.get() + terms * form_terms);
    }

    /// Early pruning: `shifted`, a product with the slot term of `slot`, is
    /// dropped (and counted) iff that slot is a line whose power it has just
    /// cancelled (its exponent reached the request's power: every slot term
    /// raises one exponent by one) and the remaining support is a zero
    /// sector. Every later factor only raises exponents, so every descendant
    /// of `shifted` lies in a sub-support, a zero sector too (the table is
    /// closed under cancelling lines).
    #[inline]
    fn drops(&self, shifted: u128, slot: u16) -> bool {
        let Some(prune) = self.early else {
            return false;
        };
        let slot = usize::from(slot);
        let dropped = slot < prune.lines.len()
            && ((shifted >> (BITS * slot as u32)) & ((1 << BITS) - 1)) as u32 == prune.lines[slot]
            && prune.is_zero(shifted);
        if dropped {
            self.dropped.set(self.dropped.get() + 1);
        }
        dropped
    }
}

/// vk5l-physrun: the slot forms over the integers: every coefficient times the
/// common denominator `scale` of all forms.
struct IntegerForms {
    scale: i128,
    forms: Vec<(i128, Vec<(u16, i128)>)>,
}

/// An exact rational's numerator and denominator as machine integers.
fn small_parts(value: &Rational) -> Option<(i128, i128)> {
    match (value.numerator_ref(), value.denominator_ref()) {
        (Integer::Single(n), Integer::Single(d)) => Some((*n as i128, *d as i128)),
        _ => None,
    }
}

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.abs()
}

fn lcm_i128(a: i128, b: i128) -> Option<i128> {
    (a / gcd_i128(a, b)).checked_mul(b)
}

impl IntegerForms {
    fn new(forms: &[rustred::propagator::presentation::AffineSlotForm]) -> Option<Self> {
        let mut scale = 1i128;
        for form in forms {
            scale = lcm_i128(scale, small_parts(&form.constant)?.1)?;
            for (_, coefficient) in &form.terms {
                scale = lcm_i128(scale, small_parts(coefficient)?.1)?;
            }
        }
        let integer = |value: &Rational| -> Option<i128> {
            let (n, d) = small_parts(value)?;
            n.checked_mul(scale / d)
        };
        let forms = forms
            .iter()
            .map(|form| {
                Some((
                    integer(&form.constant)?,
                    form.terms
                        .iter()
                        .map(|(slot, coefficient)| Some((*slot, integer(coefficient)?)))
                        .collect::<Option<Vec<_>>>()?,
                ))
            })
            .collect::<Option<Vec<_>>>()?;
        Some(Self { scale, forms })
    }
}

/// vk5l-physrun: [`substitute`] over machine integers: with the forms scaled
/// to integers by `D` and the values by their common denominator `L`, a term
/// of canonical degree `d` substitutes to integers over `L·D^d`; a bucket's
/// terms (of degrees `d ≤ r`, mixed since the canonical Q² channel puts
/// `Q²·(degree r−1)` beside `degree r`) are lifted by `D^(r−d)`, so the
/// substituted values are exact integers over `L·D^r`. `None` (exact
/// rational path) for large numbers or an overflow.
fn substitute_integer(
    terms: &[(u128, Rational)],
    vars: usize,
    forms: &IntegerForms,
    work: &SlotWork,
) -> Option<HashMap<u128, Rational>> {
    let r = terms.iter().map(|(monomial, _)| degree(*monomial, vars)).max()?;
    let mut common = 1i128;
    for (_, value) in terms {
        common = lcm_i128(common, small_parts(value)?.1)?;
    }
    let mut integer_terms = terms
        .iter()
        .map(|(monomial, value)| {
            let (n, d) = small_parts(value)?;
            let lift = forms.scale.checked_pow(r - degree(*monomial, vars))?;
            Some((*monomial, n.checked_mul(common / d)?.checked_mul(lift)?))
        })
        .collect::<Option<Vec<_>>>()?;
    OVERFLOW.with(|flag| flag.set(false));
    let products = work.products.get();
    let dropped = work.dropped.get();
    let substituted = substitute_c(&mut integer_terms, vars, &forms.forms, work);
    if OVERFLOW.with(|flag| flag.replace(false)) {
        // The exact rational path redoes (and counts) this bucket.
        work.products.set(products);
        work.dropped.set(dropped);
        return None;
    }
    let denominator = Integer::from(common) * Integer::from(forms.scale).pow(r as u64);
    Some(
        substituted
            .into_iter()
            .map(|(monomial, value)| {
                (
                    monomial,
                    Rational::from((Integer::from(value), denominator.clone())),
                )
            })
            .collect(),
    )
}

/// [`substitute`] over a [`Coef`] ring with forms `(constant, [(slot, coefficient)])`.
fn substitute_c<C: Coef>(
    terms: &mut [(u128, C)],
    vars: usize,
    forms: &[(C, Vec<(u16, C)>)],
    work: &SlotWork,
) -> HashMap<u128, C> {
    let mut result = HashMap::<u128, C>::new();
    if terms.is_empty() {
        return result;
    }
    let exponent =
        |packed: u128, var: usize| ((packed >> (BITS * var as u32)) & ((1 << BITS) - 1)) as u32;
    let Some(var) = (0..vars)
        .rev()
        .find(|var| terms.iter().any(|(m, _)| exponent(*m, *var) > 0))
    else {
        let mut total = C::zero();
        for (_, value) in terms.iter() {
            total.add(value);
        }
        if !total.is_zero() {
            result.insert(0, total);
        }
        return result;
    };
    terms.sort_unstable_by_key(|(m, _)| std::cmp::Reverse(exponent(*m, var)));
    let top = exponent(terms[0].0, var);
    let mask = !(((1u128 << BITS) - 1) << (BITS * var as u32));
    let mut start = 0;
    for power in (0..=top).rev() {
        if !result.is_empty() {
            let (constant, slots) = &forms[var];
            work.count(result.len(), slots.len() + usize::from(!constant.is_zero()));
            let mut next = HashMap::<u128, C>::with_capacity(result.len() * 2);
            for (monomial, value) in &result {
                if !constant.is_zero() {
                    next.entry(*monomial)
                        .or_insert_with(C::zero)
                        .add(&value.mul(constant));
                }
                for (slot, coefficient) in slots {
                    let shifted = monomial + (1u128 << (BITS * u32::from(*slot)));
                    if work.drops(shifted, *slot) {
                        continue;
                    }
                    next.entry(shifted)
                        .or_insert_with(C::zero)
                        .add(&value.mul(coefficient));
                }
            }
            result = next;
        }
        let mut end = start;
        while end < terms.len() && exponent(terms[end].0, var) == power {
            end += 1;
        }
        let slice = &mut terms[start..end];
        for (monomial, _) in slice.iter_mut() {
            *monomial &= mask;
        }
        let inner = substitute_c(slice, var, forms, work);
        for (monomial, value) in inner {
            result.entry(monomial).or_insert_with(C::zero).add(&value);
        }
        start = end;
    }
    result.retain(|_, value| !value.is_zero());
    result
}

/// `Σ c·Π form_d^n_d` of a polynomial in the canonical scalar products
/// `0..vars` (packed monomials), as a polynomial in the slots (packed slot
/// exponents): Horner in the highest variable, recursively.
fn substitute(
    terms: &mut [(u128, Rational)],
    vars: usize,
    forms: &[rustred::propagator::presentation::AffineSlotForm],
    work: &SlotWork,
) -> HashMap<u128, Rational> {
    let mut result = HashMap::<u128, Rational>::new();
    if terms.is_empty() {
        return result;
    }
    // The highest variable present.
    let exponent =
        |packed: u128, var: usize| ((packed >> (BITS * var as u32)) & ((1 << BITS) - 1)) as u32;
    let Some(var) = (0..vars)
        .rev()
        .find(|var| terms.iter().any(|(m, _)| exponent(*m, *var) > 0))
    else {
        let mut total = Rational::zero();
        for (_, value) in terms.iter() {
            total += value;
        }
        if !total.is_zero() {
            result.insert(0, total);
        }
        return result;
    };
    terms.sort_unstable_by_key(|(m, _)| std::cmp::Reverse(exponent(*m, var)));
    let top = exponent(terms[0].0, var);
    let mask = !(((1u128 << BITS) - 1) << (BITS * var as u32));
    let mut start = 0;
    for power in (0..=top).rev() {
        if !result.is_empty() {
            result = multiply_form(&result, &forms[var], work);
        }
        let mut end = start;
        while end < terms.len() && exponent(terms[end].0, var) == power {
            end += 1;
        }
        let slice = &mut terms[start..end];
        for (monomial, _) in slice.iter_mut() {
            *monomial &= mask;
        }
        let inner = substitute(slice, var, forms, work);
        for (monomial, value) in inner {
            match result.get_mut(&monomial) {
                Some(sum) => *sum += &value,
                None => {
                    result.insert(monomial, value);
                }
            }
        }
        start = end;
    }
    result.retain(|_, value| !value.is_zero());
    result
}

/// `polynomial · form` on packed slot exponents (without the products that
/// [`SlotWork::drops`]).
fn multiply_form(
    polynomial: &HashMap<u128, Rational>,
    form: &rustred::propagator::presentation::AffineSlotForm,
    work: &SlotWork,
) -> HashMap<u128, Rational> {
    work.count(
        polynomial.len(),
        form.terms.len() + usize::from(!form.constant.is_zero()),
    );
    let mut next = HashMap::<u128, Rational>::with_capacity(polynomial.len() * 2);
    for (monomial, value) in polynomial {
        if !form.constant.is_zero() {
            *next.entry(*monomial).or_insert_with(Rational::zero) += &(value * &form.constant);
        }
        for (slot, coefficient) in &form.terms {
            let shifted = monomial + (1u128 << (BITS * u32::from(*slot)));
            if work.drops(shifted, *slot) {
                continue;
            }
            *next.entry(shifted).or_insert_with(Rational::zero) += &(value * coefficient);
        }
    }
    next
}

/// lane vsr-a: the terms `(monomial, basis, value)` of [`spectator_terms`]
/// with the number factor of each monomial taken out, as a phase:
/// `(monomial, basis, value, imaginary)`. `spectator_terms` keeps the unit of
/// a purely imaginary number in the monomial, so an `𝑖` inside a loop-free
/// spectator sum gave the bucket `(𝑖·m, real)` while the same `𝑖` read as a
/// top-level number ([`Reader::term_factors`]) gives `(m, imaginary)`: two
/// buckets with the one channel coefficient `𝑖·m`. Here a Gaussian rational
/// factor `a + b𝑖` (machine size) of the monomial leaves it as the terms
/// `(m, basis, value·a, false)` and `(m, basis, value·b, true)`, exactly
/// (`value·(a + b𝑖)·m`), so that `m · 𝑖^phase` is one-to-one in
/// `(m, phase)`. Any other number factor stays in the monomial.
fn unit_phases(terms: Vec<(Atom, Atom, Rational)>) -> Vec<(Atom, Atom, Rational, bool)> {
    let mut phased = Vec::with_capacity(terms.len());
    for (monomial, basis, value) in terms {
        let split = match monomial.as_view() {
            view @ AtomView::Num(_) => gaussian(view).map(|parts| (parts, Atom::num(1))),
            AtomView::Mul(product) => product.iter().find_map(gaussian).map(|parts| {
                let rest = Atom::mul_many(
                    product
                        .iter()
                        .filter(|factor| !matches!(factor, AtomView::Num(_))),
                );
                (parts, rest)
            }),
            _ => None,
        };
        let Some(((real, imaginary), rest)) = split else {
            phased.push((monomial, basis, value, false));
            continue;
        };
        if !real.is_zero() {
            phased.push((rest.clone(), basis.clone(), &value * &real, false));
        }
        if !imaginary.is_zero() {
            phased.push((rest, basis, &value * &imaginary, true));
        }
    }
    phased
}

/// A loop-free spectator monomial after the numerator rewrites of the
/// ordinary path (scalar admission, the matched substitutions, dot notation
/// and expansion).
fn spectator_image(
    settings: &VakintSettings,
    rules: Option<&ReplacementRules>,
    head: &Atom,
    spectator: &Atom,
) -> Result<Result<Atom, Declined>, VakintError> {
    // The matched substitutions only rewrite input loop momenta `k(j)`, which a
    // spectator does not contain, so the image depends on the spectator and
    // the head alone and is shared by every closure of the thread.
    thread_local! {
        static IMAGES: std::cell::RefCell<HashMap<(Atom, Atom), Atom>> =
            std::cell::RefCell::new(HashMap::new());
    }
    if spectator.contains_symbol(S.k) {
        return Ok(Err(Declined("a spectator with a loop momentum")));
    }
    let key = (spectator.clone(), head.clone());
    if let Some(image) = IMAGES.with(|images| images.borrow().get(&key).cloned()) {
        return Ok(Ok(image));
    }
    let mut term = VakintTerm {
        integral: Atom::num(1),
        numerator: crate::p_integral::scalar_numerator(spectator.as_view(), head)?,
        vectors: Vec::new(),
    };
    if let Some(rules) = rules {
        term.apply_numerator_replacement_rules(rules, settings)?;
    }
    let image = Vakint::convert_to_dot_notation(term.numerator.as_view()).expand();
    if image.contains_symbol(S.k) {
        return Ok(Err(Declined("a spectator acquired a loop momentum")));
    }
    IMAGES.with(|images| {
        let mut images = images.borrow_mut();
        if images.len() > 1 << 16 {
            images.clear();
        }
        images.insert(key, image.clone());
    });
    Ok(Ok(image))
}

#[cfg(test)]
mod packed_tests {
    use super::{BITS, J_SHIFT, degree, packed_product};

    /// o1-verify C1: a slot sum of 64 used to wrap into the next slot and
    /// pass the degree check as a degree-1 monomial; it is now declined, as
    /// is a `dot(head, head)` power beyond 250, and the bound itself holds.
    #[test]
    fn packed_products_beyond_the_range_are_declined_not_wrapped() {
        let count = 20;
        let slot = |index: u32, power: u128| power << (BITS * index);
        let wrapped = slot(0, 32) + slot(0, 32);
        assert_eq!(degree(wrapped, count), 1, "the wrap the check used to see");
        assert!(packed_product(slot(0, 32), slot(0, 32), count).is_err());
        assert!(packed_product(slot(19, 32), slot(19, 32), count).is_err());
        assert!(packed_product(slot(0, 31), slot(3, 30), count).is_err());
        assert!(packed_product(128 << J_SHIFT, 128 << J_SHIFT, count).is_err());
        let product = packed_product(slot(0, 30), slot(0, 30) + slot(5, 0), count).unwrap();
        assert_eq!((product, degree(product, count)), (slot(0, 60), 60));
        let product = packed_product(125 << J_SHIFT, (125 << J_SHIFT) + slot(2, 7), count).unwrap();
        assert_eq!(product >> J_SHIFT, 250);
        assert_eq!(degree(product, count), 7);
    }
}

/// The canonical Q² channel mixes canonical degrees in one bucket: the
/// machine-integer substitution lifts each term to the bucket's top degree
/// and equals the exact rational substitution, key by key.
#[cfg(test)]
mod mixed_degree_tests {
    use std::cell::Cell;

    use rustred::propagator::presentation::AffineSlotForm;
    use symbolica::domains::rational::Rational;

    use super::{BITS, IntegerForms, SlotWork, substitute, substitute_integer};

    #[test]
    fn integer_substitution_of_a_mixed_degree_bucket_equals_the_rational_one() {
        let r = |n: i64, d: i64| Rational::from((n, d));
        // three canonical scalar products as affine slot forms with
        // fractional coefficients and a constant (q·q = −1 style)
        let forms = vec![
            AffineSlotForm { constant: r(-1, 2), terms: vec![(0, r(1, 2)), (1, r(-1, 2))] },
            AffineSlotForm { constant: r(0, 1), terms: vec![(1, r(1, 1))] },
            AffineSlotForm { constant: r(1, 3), terms: vec![(0, r(2, 3)), (2, r(-1, 1))] },
        ];
        let slot = |index: u32, power: u128| power << (BITS * index);
        // degrees 3, 2, 1 and 0 in one bucket
        let terms = vec![
            (slot(0, 2) + slot(2, 1), r(5, 7)),
            (slot(1, 1) + slot(2, 1), r(-3, 4)),
            (slot(0, 1), r(2, 1)),
            (0, r(-1, 6)),
        ];
        let work = || SlotWork { early: None, products: Cell::new(0), dropped: Cell::new(0) };
        let integer = IntegerForms::new(&forms).expect("small forms");
        let fast = substitute_integer(&terms, 3, &integer, &work()).expect("the integer path takes mixed degrees");
        let exact = substitute(&mut terms.clone(), 3, &forms, &work());
        let clean = |map: Vec<(u128, Rational)>| {
            map.into_iter().filter(|(_, v)| !v.is_zero()).collect::<std::collections::BTreeMap<_, _>>()
        };
        assert_eq!(clean(fast.into_iter().collect()), clean(exact.into_iter().collect()));
    }
}

/// lane-rows2 refusal A, R15-2: `number` reads rationals of any size exactly
/// (beyond 128 bits too), real or purely imaginary, and still declines a
/// complex or floating number.
#[cfg(test)]
mod number_tests {
    use symbolica::atom::Atom;
    use symbolica::domains::rational::Rational;

    use super::number;

    #[test]
    fn number_reads_rationals_beyond_a_machine_word() {
        let parse = |s: &str| crate::utils::vakint_macros::vk_parse!(s).unwrap();
        let big = parse("123456789012345678901234567890/7");
        let (value, imaginary) = number(big.as_view()).expect("a large real rational");
        assert!(!imaginary);
        assert_eq!(Atom::num(value), big);
        let big_i = &big * Atom::i();
        let (value, imaginary) = number(big_i.as_view()).expect("a large imaginary rational");
        assert!(imaginary);
        assert_eq!(Atom::num(value), big);
        let (small, _) = number(parse("-3/4").as_view()).unwrap();
        assert_eq!(small, Rational::from((-3, 4)));
        let complex = &big + Atom::i();
        assert!(number(complex.as_view()).is_err(), "a complex number");
        // beyond 128 bits too (R15-2: the bridge is lossless)
        let huge = parse("1234567890123456789012345678901234567890123/7");
        let (value, imaginary) = number(huge.as_view()).expect("a rational beyond 128 bits");
        assert!(!imaginary);
        assert_eq!(Atom::num(value), huge);
    }
}
