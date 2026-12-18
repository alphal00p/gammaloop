//! Exact monomial bases of numerator families whose bodies share scalar aliases.
//!
//! A family called with many argument tuples can be written as a sum of
//! monomials in its formals whose coefficients do not depend on them. Each
//! call then weights shared, argument-free coefficients instead of evaluating
//! another copy of the body. Contracted bodies reference scalar aliases, some
//! of which depend on formals. Substituting those aliases would unfold the DAG
//! back into a tree, so the decomposition propagates polynomials through the
//! aliases bottom-up instead, and stores large coefficients once as
//! formal-free coefficient aliases.

use std::collections::{BTreeMap, HashMap, HashSet};

use rayon::prelude::*;
use smallvec::{SmallVec, smallvec};
use spenso::network::store::{is_aliasable_compound, split_numeric_prefix};
use symbolica::prelude::*;

use crate::numerator::symbolica_ext::NumeratorAtomExt;

use super::{
    CachedMonomialDecomp, CachedMonomialEntry, CachedMonomialSlice, FamilyUse, FormalArgDomain,
    cache_alias_symbol, cache_formal_var, contains_branch_guard,
};

/// Largest input of a decomposition: the distinct component bodies and the
/// bodies of the formal-dependent aliases they reach.
const MAX_INPUT_BYTES: usize = 64 * 1024 * 1024;
/// Upper bound on the size of any intermediate polynomial and on the total
/// size of the coefficient aliases.
const MAX_DAG_BYTES: usize = 128 * 1024 * 1024;
/// Smallest compound coefficient stored as a coefficient alias.
const COEFFICIENT_ALIAS_MIN_BYTES: usize = 128;
/// Smallest compound coefficient of an alias with several users stored as a
/// coefficient alias.
const SHARED_COEFFICIENT_ALIAS_MIN_BYTES: usize = 64;
/// Largest total degree of a monomial. Exponents therefore fit in a byte.
const MAX_TOTAL_DEGREE: u32 = 64;

/// Exponents of the active formals of one monomial.
type Exponents = SmallVec<[u8; 16]>;
/// Coefficients of the monomials of a polynomial in the active formals.
type Polynomial = BTreeMap<Exponents, Atom>;

#[derive(Debug)]
enum CollectError {
    NotPolynomial,
    TooManyTerms(usize),
    OverBudget,
}

impl CollectError {
    fn into_entry(self, budget: usize) -> CachedMonomialEntry {
        match self {
            Self::NotPolynomial => CachedMonomialEntry::NotPolynomial,
            Self::TooManyTerms(terms) => CachedMonomialEntry::TooManyMonomials(terms),
            Self::OverBudget => CachedMonomialEntry::OverBudget(budget),
        }
    }
}

/// The exponent of a formal in `domain` which has the same value as `exp`.
fn reduce_domain_exponent(exp: u32, domain: &FormalArgDomain) -> u32 {
    if exp == 0 {
        return 0;
    }
    match domain {
        FormalArgDomain::UnitSign => exp % 2,
        FormalArgDomain::TernarySign => {
            if exp % 2 == 1 {
                1
            } else {
                2
            }
        }
        FormalArgDomain::Const(_) => 0,
        FormalArgDomain::General => exp,
    }
}

/// The index of a cache alias call.
fn alias_index(view: AtomView<'_>, symbol: Symbol) -> Option<usize> {
    let AtomView::Fun(call) = view else {
        return None;
    };
    if call.get_symbol() != symbol || call.get_nargs() != 1 {
        return None;
    }
    usize::try_from(call.get(0)).ok()
}

/// The formal-dependent aliases reached by the distinct component bodies.
struct ReachedAliases {
    /// Reached aliases, each after every alias it references.
    topological: Vec<usize>,
    /// Distinct formal-dependent aliases referenced by each reached alias,
    /// with their number of occurrences.
    children: HashMap<usize, Vec<(usize, usize)>>,
    /// Number of reached aliases and bodies referencing each reached alias.
    users: HashMap<usize, usize>,
    /// Bytes of the distinct bodies and of the reached alias bodies.
    input_bytes: usize,
    /// Bytes of the distinct bodies with every formal-dependent alias
    /// substituted, which each call of a family without a basis evaluates.
    unfolded_bytes: usize,
}

impl ReachedAliases {
    /// Returns `None` if a reached alias has no accessible body or the
    /// references are cyclic: such a body has no polynomial form.
    fn new(entries: &[(Atom, Atom)], aliases: &[(Atom, Vec<usize>, bool)]) -> Option<Self> {
        let symbol = cache_alias_symbol();
        let references = |body: AtomView<'_>| {
            let mut found = Vec::<(usize, usize)>::new();
            body.visitor(&mut |view| match alias_index(view, symbol) {
                Some(index) => {
                    if aliases.get(index).is_some_and(|alias| !alias.1.is_empty()) {
                        match found.iter_mut().find(|(child, _)| *child == index) {
                            Some((_, occurrences)) => *occurrences += 1,
                            None => found.push((index, 1)),
                        }
                    }
                    false
                }
                None => true,
            });
            found
        };
        // Bytes of `body` with the unfolded bodies of `children` substituted.
        let unfold =
            |body: AtomView<'_>, children: &[(usize, usize)], unfolded: &HashMap<usize, usize>| {
                children
                    .iter()
                    .fold(body.get_byte_size(), |bytes, (child, occurrences)| {
                        let call = function!(symbol, *child).as_view().get_byte_size();
                        bytes.saturating_add(
                            unfolded[child]
                                .saturating_sub(call)
                                .saturating_mul(*occurrences),
                        )
                    })
            };
        let mut reached = Self {
            topological: Vec::new(),
            children: HashMap::new(),
            users: HashMap::new(),
            input_bytes: 0,
            unfolded_bytes: 0,
        };
        // Aliases on the depth-first stack are `false`, finished ones `true`.
        let mut finished = HashMap::<usize, bool>::new();
        let mut unfolded = HashMap::<usize, usize>::new();
        let mut bodies = HashSet::new();
        for (_, body) in entries {
            if !bodies.insert(body.as_view()) {
                continue;
            }
            reached.input_bytes = reached
                .input_bytes
                .saturating_add(body.as_view().get_byte_size());
            let roots = references(body.as_view());
            for &(root, _) in &roots {
                *reached.users.entry(root).or_default() += 1;
                if finished.contains_key(&root) {
                    continue;
                }
                let mut stack = vec![(root, 0usize)];
                while let Some(top) = stack.last_mut() {
                    let (alias, cursor) = *top;
                    if cursor == 0 && !reached.children.contains_key(&alias) {
                        let body = aliases[alias].0.as_view();
                        if alias_index(body, symbol) == Some(alias) {
                            return None;
                        }
                        finished.insert(alias, false);
                        reached.input_bytes =
                            reached.input_bytes.saturating_add(body.get_byte_size());
                        let children = references(body);
                        for (child, _) in &children {
                            *reached.users.entry(*child).or_default() += 1;
                        }
                        reached.children.insert(alias, children);
                    }
                    let next = reached.children[&alias]
                        .get(cursor)
                        .map(|(child, _)| *child);
                    top.1 += 1;
                    match next {
                        None => {
                            finished.insert(alias, true);
                            let bytes = unfold(
                                aliases[alias].0.as_view(),
                                &reached.children[&alias],
                                &unfolded,
                            );
                            unfolded.insert(alias, bytes);
                            reached.topological.push(alias);
                            stack.pop();
                        }
                        Some(child) => match finished.get(&child) {
                            Some(false) => return None,
                            Some(true) => {}
                            None => stack.push((child, 0)),
                        },
                    }
                }
            }
            reached.unfolded_bytes =
                reached
                    .unfolded_bytes
                    .saturating_add(unfold(body.as_view(), &roots, &unfolded));
        }
        Some(reached)
    }

    /// The size bound of the decomposition for `usage`: the calls it replaces
    /// would evaluate the input once each. Zero if the input is too large.
    fn budget(&self, usage: &FamilyUse) -> usize {
        if self.input_bytes > MAX_INPUT_BYTES {
            return 0;
        }
        self.input_bytes
            .saturating_mul(usage.unique_calls)
            .min(MAX_DAG_BYTES)
    }
}

/// The size bound of [`compute_dag_monomial_decomp`] for `usage`, zero if the
/// body has no polynomial form or is too large.
pub(super) fn dag_monomial_budget(
    entries: &[(Atom, Atom)],
    aliases: &[(Atom, Vec<usize>, bool)],
    usage: &FamilyUse,
) -> usize {
    ReachedAliases::new(entries, aliases).map_or(0, |reached| reached.budget(usage))
}

/// Bottom-up polynomial propagation through the aliases of one family body.
struct DagCollector<'a> {
    aliases: &'a [(Atom, Vec<usize>, bool)],
    alias_symbol: Symbol,
    /// Cache variables of the active formals, which vary between calls.
    active_symbols: Vec<Symbol>,
    /// Position of each active formal among the active formals.
    active_positions: HashMap<Symbol, usize>,
    active_domains: Vec<FormalArgDomain>,
    /// Values of the formals that are constant in every call.
    constants: HashMap<Symbol, Atom>,
    /// Whether each formal position is constant in every call.
    constant_positions: Vec<bool>,
    max_terms: usize,
    budget: usize,
    /// Polynomials of the reached aliases still referenced by a later body.
    polynomials: HashMap<usize, Polynomial>,
    /// Whether large compound coefficients become coefficient aliases.
    share_coefficients: bool,
    /// Definitions of the coefficient aliases, which follow the family aliases.
    coefficient_aliases: Vec<Atom>,
    coefficient_alias_ids: HashMap<Atom, usize>,
    coefficient_alias_bytes: usize,
}

impl<'a> DagCollector<'a> {
    fn new(
        aliases: &'a [(Atom, Vec<usize>, bool)],
        usage: &FamilyUse,
        budget: usize,
        share_coefficients: bool,
    ) -> Self {
        let mut active_symbols = Vec::new();
        let mut active_positions = HashMap::new();
        let mut active_domains = Vec::new();
        let mut constants = HashMap::new();
        for (position, domain) in usage.arg_domains.iter().enumerate() {
            let symbol = cache_formal_var(position);
            match domain {
                FormalArgDomain::Const(value) => {
                    constants.insert(symbol, value.clone());
                }
                _ => {
                    active_positions.insert(symbol, active_symbols.len());
                    active_symbols.push(symbol);
                    active_domains.push(domain.clone());
                }
            }
        }
        Self {
            aliases,
            alias_symbol: cache_alias_symbol(),
            active_symbols,
            active_positions,
            active_domains,
            constants,
            constant_positions: usage
                .arg_domains
                .iter()
                .map(|domain| matches!(domain, FormalArgDomain::Const(_)))
                .collect(),
            max_terms: usage.max_monomials().max(256),
            budget,
            polynomials: HashMap::new(),
            share_coefficients,
            coefficient_aliases: Vec::new(),
            coefficient_alias_ids: HashMap::new(),
            coefficient_alias_bytes: 0,
        }
    }

    fn constant_exponents(&self) -> Exponents {
        smallvec![0; self.active_domains.len()]
    }

    /// The formal-dependent alias called by `view`.
    fn formal_dependent_alias(&self, view: AtomView<'_>) -> Option<usize> {
        alias_index(view, self.alias_symbol).filter(|index| {
            self.aliases
                .get(*index)
                .is_some_and(|alias| !alias.1.is_empty())
        })
    }

    /// Whether `view` depends on an active formal, and whether it contains a
    /// constant formal or the call of an alias depending only on those.
    fn classify(&self, view: AtomView<'_>) -> (bool, bool) {
        let (mut active, mut constant) = (false, false);
        view.visitor(&mut |part| {
            if active {
                return false;
            }
            if let AtomView::Var(var) = part {
                let symbol = var.get_symbol();
                active |= self.active_positions.contains_key(&symbol);
                constant |= self.constants.contains_key(&symbol);
                return false;
            }
            match self.formal_dependent_alias(part) {
                Some(index) => {
                    let depends_on_active = self.aliases[index].1.iter().any(|position| {
                        !self
                            .constant_positions
                            .get(*position)
                            .copied()
                            .unwrap_or(false)
                    });
                    active |= depends_on_active;
                    constant |= !depends_on_active;
                    false
                }
                None => true,
            }
        });
        (active, constant)
    }

    /// The value of the alias `index`, which depends only on constant formals.
    fn constant_alias_value(&self, index: usize) -> Option<&Atom> {
        self.polynomials
            .get(&index)
            .expect("aliases are decomposed before their users")
            .get(&self.constant_exponents())
    }

    /// The value of a body free of active formals.
    fn constant(&self, view: AtomView<'_>, substitute: bool) -> Result<Polynomial, CollectError> {
        let value = if substitute {
            // Bound the substituted value before building it: aliases of
            // constant formals which call each other several times would
            // otherwise unfold exponentially.
            let mut bytes = view.get_byte_size();
            view.visitor(&mut |part| {
                let substituted = match part {
                    AtomView::Var(var) => self.constants.get(&var.get_symbol()),
                    _ => self
                        .formal_dependent_alias(part)
                        .and_then(|index| self.constant_alias_value(index)),
                };
                if let Some(value) = substituted {
                    bytes = bytes.saturating_add(value.as_view().get_byte_size());
                    return false;
                }
                bytes <= self.budget
            });
            if bytes > self.budget {
                return Err(CollectError::OverBudget);
            }
            view.replace_map(|part, _, out| {
                if let AtomView::Var(var) = part
                    && let Some(value) = self.constants.get(&var.get_symbol())
                {
                    out.set_from_view(&value.as_view());
                } else if let Some(index) = self.formal_dependent_alias(part) {
                    match self.constant_alias_value(index) {
                        Some(value) => out.set_from_view(&value.as_view()),
                        None => out.set_from_view(&Atom::Zero.as_view()),
                    }
                }
            })
        } else {
            view.to_owned()
        };
        if value.as_view().get_byte_size() > self.budget {
            return Err(CollectError::OverBudget);
        }
        let mut polynomial = Polynomial::new();
        if !value.is_zero() {
            polynomial.insert(self.constant_exponents(), value);
        }
        Ok(polynomial)
    }

    fn monomial(&self, position: usize, exp: u32) -> Polynomial {
        let mut exponents = self.constant_exponents();
        exponents[position] = reduce_domain_exponent(exp, &self.active_domains[position]) as u8;
        BTreeMap::from([(exponents, Atom::num(1))])
    }

    fn collapse(&self, terms: BTreeMap<Exponents, Vec<Atom>>) -> Result<Polynomial, CollectError> {
        let mut polynomial = Polynomial::new();
        let mut bytes = 0usize;
        for (exponents, coefficients) in terms {
            let sum = Atom::add_many(&coefficients);
            if !sum.is_zero() {
                bytes = bytes.saturating_add(sum.as_view().get_byte_size());
                polynomial.insert(exponents, sum);
            }
        }
        if bytes > self.budget {
            return Err(CollectError::OverBudget);
        }
        Ok(polynomial)
    }

    fn multiply(&self, left: &Polynomial, right: &Polynomial) -> Result<Polynomial, CollectError> {
        let mut terms = BTreeMap::<Exponents, Vec<Atom>>::new();
        for (left_exponents, left_coefficient) in left {
            for (right_exponents, right_coefficient) in right {
                let mut exponents = Exponents::with_capacity(left_exponents.len());
                let mut degree = 0;
                for ((left, right), domain) in left_exponents
                    .iter()
                    .zip(right_exponents)
                    .zip(&self.active_domains)
                {
                    let exponent =
                        reduce_domain_exponent(u32::from(*left) + u32::from(*right), domain);
                    degree += exponent;
                    if degree > MAX_TOTAL_DEGREE {
                        return Err(CollectError::NotPolynomial);
                    }
                    exponents.push(exponent as u8);
                }
                terms
                    .entry(exponents)
                    .or_default()
                    .push(left_coefficient * right_coefficient);
                if terms.len() > self.max_terms {
                    return Err(CollectError::TooManyTerms(terms.len()));
                }
            }
        }
        self.collapse(terms)
    }

    /// Store each compound coefficient of at least `min_bytes` once as a
    /// coefficient alias, sharing it with its negation. Coefficients with a
    /// branch guard stay inline.
    fn share_coefficients(
        &mut self,
        polynomial: &mut Polynomial,
        min_bytes: usize,
    ) -> Result<(), CollectError> {
        if !self.share_coefficients {
            return Ok(());
        }
        for coefficient in polynomial.values_mut() {
            let view = coefficient.as_view();
            if !is_aliasable_compound(view, min_bytes) || contains_branch_guard(view) {
                continue;
            }
            let (scale, definition) = split_numeric_prefix(view);
            // A large rational factor of a small expression or of an alias
            // call would leave a trivial wrapper as the definition.
            if !is_aliasable_compound(definition.as_view(), min_bytes) {
                continue;
            }
            let id = match self.coefficient_alias_ids.get(&definition) {
                Some(id) => *id,
                None => {
                    let id = self.coefficient_aliases.len();
                    self.coefficient_alias_bytes = self
                        .coefficient_alias_bytes
                        .saturating_add(definition.as_view().get_byte_size());
                    if self.coefficient_alias_bytes > self.budget {
                        return Err(CollectError::OverBudget);
                    }
                    self.coefficient_aliases.push(definition.clone());
                    self.coefficient_alias_ids.insert(definition, id);
                    id
                }
            };
            *coefficient = scale * function!(self.alias_symbol, self.aliases.len() + id);
        }
        Ok(())
    }

    /// The polynomial of `view` in the active formals. Formal-free aliases and
    /// subexpressions free of active formals are coefficients.
    fn collect(&mut self, view: AtomView<'_>) -> Result<Polynomial, CollectError> {
        if let Some(index) = self.formal_dependent_alias(view) {
            return Ok(self
                .polynomials
                .get(&index)
                .expect("aliases are decomposed before their users")
                .clone());
        }
        if let AtomView::Var(var) = view
            && let Some(&position) = self.active_positions.get(&var.get_symbol())
        {
            return Ok(self.monomial(position, 1));
        }
        let (active, substitute) = self.classify(view);
        if !active {
            return self.constant(view, substitute);
        }
        match view {
            AtomView::Add(sum) => {
                let mut terms = BTreeMap::<Exponents, Vec<Atom>>::new();
                for term in sum.iter() {
                    for (exponents, coefficient) in self.collect(term)? {
                        terms.entry(exponents).or_default().push(coefficient);
                        if terms.len() > self.max_terms {
                            return Err(CollectError::TooManyTerms(terms.len()));
                        }
                    }
                }
                self.collapse(terms)
            }
            AtomView::Mul(product) => {
                let constant_exponents = self.constant_exponents();
                let mut constants = Vec::new();
                let mut factors = Vec::new();
                // A vanishing factor does not make the other factors
                // polynomials, whatever their canonical order.
                let mut vanishes = false;
                for factor in product.iter() {
                    let polynomial = self.collect(factor)?;
                    vanishes |= polynomial.is_empty();
                    if vanishes {
                        continue;
                    }
                    match polynomial.get(&constant_exponents) {
                        Some(constant) if polynomial.len() == 1 => constants.push(constant.clone()),
                        _ => factors.push(polynomial),
                    }
                }
                if vanishes {
                    return Ok(Polynomial::new());
                }
                let constant = product_of(&constants);
                if factors.is_empty() {
                    if constant.as_view().get_byte_size() > self.budget {
                        return Err(CollectError::OverBudget);
                    }
                    return Ok(BTreeMap::from([(constant_exponents, constant)]));
                }
                if factors.len() >= 2 {
                    // Products of large coefficients would copy each of
                    // them into many terms.
                    for factor in &mut factors {
                        self.share_coefficients(factor, COEFFICIENT_ALIAS_MIN_BYTES)?;
                    }
                }
                let mut polynomial = BTreeMap::from([(constant_exponents, constant)]);
                if factors.iter().any(|factor| factor.len() >= 2) {
                    // So would a large constant factor of several monomials.
                    self.share_coefficients(&mut polynomial, COEFFICIENT_ALIAS_MIN_BYTES)?;
                }
                for factor in &factors {
                    polynomial = self.multiply(&polynomial, factor)?;
                }
                Ok(polynomial)
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let exponent = i64::try_from(exponent).map_err(|_| CollectError::NotPolynomial)?;
                if exponent < 0 {
                    return Err(CollectError::NotPolynomial);
                }
                if exponent == 0 {
                    return Ok(BTreeMap::from([(self.constant_exponents(), Atom::num(1))]));
                }
                if let AtomView::Var(var) = base
                    && let Some(&position) = self.active_positions.get(&var.get_symbol())
                {
                    if exponent > i64::from(MAX_TOTAL_DEGREE) {
                        return Err(CollectError::NotPolynomial);
                    }
                    return Ok(self.monomial(position, exponent as u32));
                }
                if exponent > 8 {
                    return Err(CollectError::NotPolynomial);
                }
                let mut base = self.collect(base)?;
                self.share_coefficients(&mut base, COEFFICIENT_ALIAS_MIN_BYTES)?;
                let mut polynomial = base.clone();
                for _ in 1..exponent {
                    polynomial = self.multiply(&polynomial, &base)?;
                }
                Ok(polynomial)
            }
            _ => Err(CollectError::NotPolynomial),
        }
    }

    /// The monomial of `exponents` over the active formals.
    fn monomial_atom(&self, exponents: &[u8]) -> Atom {
        let factors = self
            .active_symbols
            .iter()
            .zip(exponents)
            .filter(|(_, exponent)| **exponent > 0)
            .map(|(symbol, exponent)| match exponent {
                1 => Atom::var(*symbol),
                _ => Atom::var(*symbol).pow(Atom::num(i64::from(*exponent))),
            })
            .collect::<Vec<_>>();
        product_of(&factors)
    }
}

/// The product of `factors`, one if there are none.
fn product_of(factors: &[Atom]) -> Atom {
    if factors.is_empty() {
        Atom::num(1)
    } else {
        Atom::mul_many(factors)
    }
}

/// Decompose the components `entries` of a family, which call the family
/// `aliases` by their cache alias index, into monomials of the active formals
/// of `usage`.
///
/// Formal-dependent aliases are decomposed in topological order, each once,
/// and their users combine those polynomials; formal-free aliases stay
/// coefficients. If the basis exceeds its budget or costs more than the calls
/// it replaces, and [`FamilyUse::allow_shared_aliases`] holds, large compound
/// coefficients become formal-free coefficient aliases with the indices
/// following `aliases`, so that the decomposition stays a DAG. Only then:
/// separate definitions evaluate a small basis more slowly than its collected
/// coefficients, so a basis within the budget keeps them unless the
/// coefficient aliases make it smaller. Coefficients with a branch guard are
/// never aliased. The result references no formal-dependent alias. Sharing a
/// definition with its negation can cancel a body exactly; its basis is then
/// empty, and the family vanishes for every call.
pub(super) fn compute_dag_monomial_decomp(
    entries: &[(Atom, Atom)],
    aliases: &[(Atom, Vec<usize>, bool)],
    usage: &FamilyUse,
) -> CachedMonomialEntry {
    let Some(reached) = ReachedAliases::new(entries, aliases) else {
        return CachedMonomialEntry::OverBudget(usize::MAX);
    };
    if reached.input_bytes > MAX_INPUT_BYTES {
        return CachedMonomialEntry::OverBudget(usize::MAX);
    }
    let plain = decompose(entries, aliases, usage, &reached, false);
    let needs_coefficient_aliases = match &plain {
        CachedMonomialEntry::OverBudget(_) => true,
        CachedMonomialEntry::Ready(decomp) => !decomp.footprint().suits(usage),
        _ => false,
    };
    if !usage.allow_shared_aliases || !needs_coefficient_aliases {
        return plain;
    }
    plain.or_smaller(decompose(entries, aliases, usage, &reached, true))
}

impl CachedMonomialEntry {
    /// This plain decomposition or its retry with coefficient aliases,
    /// `aliased`. Coefficient aliases need not shrink a basis, so a ready
    /// basis is kept unless `aliased` is a smaller one.
    fn or_smaller(self, aliased: Self) -> Self {
        match (self, aliased) {
            (Self::Ready(plain), Self::Ready(aliased))
                if aliased.total_coeff_bytes < plain.total_coeff_bytes =>
            {
                Self::Ready(aliased)
            }
            (plain @ Self::Ready(_), _) => plain,
            (_, aliased) => aliased,
        }
    }
}

/// The decomposition of [`compute_dag_monomial_decomp`], with coefficient
/// aliases if `share_coefficients`.
fn decompose(
    entries: &[(Atom, Atom)],
    aliases: &[(Atom, Vec<usize>, bool)],
    usage: &FamilyUse,
    reached: &ReachedAliases,
    share_coefficients: bool,
) -> CachedMonomialEntry {
    let budget = reached.budget(usage);
    let mut collector = DagCollector::new(aliases, usage, budget, share_coefficients);
    let mut remaining_users = reached.users.clone();
    for &alias in &reached.topological {
        let collected = collector
            .collect(aliases[alias].0.as_view())
            .and_then(|mut polynomial| {
                let min_bytes = if reached.users.get(&alias).copied().unwrap_or(0) >= 2 {
                    SHARED_COEFFICIENT_ALIAS_MIN_BYTES
                } else {
                    COEFFICIENT_ALIAS_MIN_BYTES
                };
                collector.share_coefficients(&mut polynomial, min_bytes)?;
                Ok(polynomial)
            });
        match collected {
            Ok(polynomial) => {
                collector.polynomials.insert(alias, polynomial);
            }
            Err(error) => return error.into_entry(budget),
        }
        // Release polynomials once their last alias user is decomposed.
        for (child, _) in &reached.children[&alias] {
            let users = remaining_users
                .get_mut(child)
                .expect("a referenced alias has users");
            *users -= 1;
            if *users == 0 {
                collector.polynomials.remove(child);
            }
        }
    }

    let mut unique = HashMap::<AtomView<'_>, usize>::new();
    let mut decomposed = Vec::new();
    let mut entry_ids = Vec::with_capacity(entries.len());
    for (_, body) in entries {
        let id = match unique.get(&body.as_view()) {
            Some(id) => *id,
            None => {
                let polynomial = match collector.collect(body.as_view()) {
                    Ok(polynomial) => polynomial,
                    Err(error) => return error.into_entry(budget),
                };
                unique.insert(body.as_view(), decomposed.len());
                decomposed.push(polynomial);
                decomposed.len() - 1
            }
        };
        entry_ids.push(id);
    }
    collector.polynomials.clear();

    let mut monomial_map = BTreeMap::<Atom, Vec<(Atom, Atom)>>::new();
    for ((index, _), id) in entries.iter().zip(entry_ids) {
        for (exponents, coefficient) in &decomposed[id] {
            monomial_map
                .entry(collector.monomial_atom(exponents))
                .or_default()
                .push((index.clone(), coefficient.clone()));
        }
    }
    drop(decomposed);
    if monomial_map.len() > usage.max_monomials() {
        return CachedMonomialEntry::TooManyMonomials(monomial_map.len());
    }

    let coefficient_aliases = live_coefficient_aliases(
        &mut monomial_map,
        collector.coefficient_aliases,
        aliases.len(),
    );

    // Collect the factors of each distinct coefficient and of each
    // coefficient alias once.
    let mut coefficient_ids = HashMap::<&Atom, usize>::new();
    let mut unique_coefficients = coefficient_aliases.iter().collect::<Vec<_>>();
    for comp_coeffs in monomial_map.values() {
        for (_, coefficient) in comp_coeffs {
            coefficient_ids.entry(coefficient).or_insert_with(|| {
                unique_coefficients.push(coefficient);
                unique_coefficients.len() - 1
            });
        }
    }
    let collect_within = |coefficient: &&Atom| {
        if coefficient.as_view().get_byte_size() > usage.compact_budget {
            (*coefficient).clone()
        } else {
            coefficient.collect_compact_factors()
        }
    };
    let mut collected = if unique_coefficients.len() > 1 {
        unique_coefficients
            .par_iter()
            .map(collect_within)
            .collect::<Vec<_>>()
    } else {
        unique_coefficients
            .iter()
            .map(collect_within)
            .collect::<Vec<_>>()
    };
    let extra_aliases = collected
        .drain(..coefficient_aliases.len())
        .collect::<Vec<_>>();
    let offset = extra_aliases.len();
    // Each slice defines its distinct coefficients once.
    let mut total_coeff_bytes = extra_aliases
        .iter()
        .map(|definition| definition.as_view().get_byte_size())
        .fold(0usize, usize::saturating_add);
    let mut slices = Vec::with_capacity(monomial_map.len());
    for (monomial, comp_coeffs) in &monomial_map {
        let mut defined = HashSet::new();
        let comp_coeffs = comp_coeffs
            .iter()
            .map(|(index, coefficient)| {
                let id = coefficient_ids[coefficient] - offset;
                if defined.insert(id) {
                    total_coeff_bytes =
                        total_coeff_bytes.saturating_add(collected[id].as_view().get_byte_size());
                }
                (index.clone(), collected[id].clone())
            })
            .collect();
        slices.push(CachedMonomialSlice {
            monomial: monomial.clone(),
            comp_coeffs,
        });
    }

    CachedMonomialEntry::Ready(CachedMonomialDecomp {
        raw_unique_bytes: reached.unfolded_bytes,
        total_coeff_bytes,
        slices,
        extra_aliases,
    })
}

/// The coefficient aliases still referenced by a monomial coefficient,
/// directly or through other coefficient aliases. Coefficients that cancel
/// leave unused definitions behind. The live definitions are renumbered
/// consecutively after the `base` family aliases, in their original order,
/// and the references in `monomial_map` and in the definitions follow.
fn live_coefficient_aliases(
    monomial_map: &mut BTreeMap<Atom, Vec<(Atom, Atom)>>,
    definitions: Vec<Atom>,
    base: usize,
) -> Vec<Atom> {
    if definitions.is_empty() {
        return definitions;
    }
    let symbol = cache_alias_symbol();
    let references = |body: &Atom, found: &mut Vec<usize>| {
        body.visitor(&mut |view| match alias_index(view, symbol) {
            Some(index) => {
                if index >= base {
                    found.push(index - base);
                }
                false
            }
            None => true,
        });
    };
    let mut live = vec![false; definitions.len()];
    let mut pending = Vec::new();
    for (_, coefficient) in monomial_map.values().flatten() {
        references(coefficient, &mut pending);
    }
    while let Some(id) = pending.pop() {
        if !live[id] {
            live[id] = true;
            references(&definitions[id], &mut pending);
        }
    }
    let mut renumbered = vec![None; definitions.len()];
    let mut next = 0;
    for (id, is_live) in live.iter().enumerate() {
        if *is_live {
            renumbered[id] = Some(base + next);
            next += 1;
        }
    }
    let renumber = |body: &Atom| {
        body.replace_map(|view, _, out| {
            if let Some(index) = alias_index(view, symbol)
                && index >= base
            {
                let index = renumbered[index - base].expect("a referenced alias is live");
                out.set_from_view(&function!(symbol, index).as_view());
            }
        })
    };
    for (_, coefficient) in monomial_map.values_mut().flatten() {
        *coefficient = renumber(coefficient);
    }
    definitions
        .iter()
        .zip(live)
        .filter(|(_, is_live)| *is_live)
        .map(|(definition, _)| renumber(definition))
        .collect()
}

#[cfg(test)]
mod tests {
    use spenso::network::library::panicing::ErroringLibrary;
    use spenso::network::library::{DummyKey, DummyLibrary, DummyLibraryTensor};
    use spenso::network::store::NetworkStore;
    use spenso::network::tags::scalar_store_alias;
    use spenso::network::{ExecutionResult, Network, Sequential, SmallestDegree};
    use spenso::structure::OrderedStructure;
    use spenso::structure::concrete_index::FlatIndex;
    use spenso::structure::representation::{Euclidean, RepName};
    use spenso::tensors::data::{DataTensor, SparseTensor};
    use spenso::tensors::parametric::ParamTensor;

    use super::*;
    use crate::cff::expression::OrientationID;
    use crate::initialisation::test_initialise;
    use crate::integrands::process::evaluators::CachedFamilyBody;
    use crate::utils::GS;

    /// A family of `formals` sign formals called with `unique_calls` tuples.
    fn sign_usage(formals: usize, unique_calls: usize) -> FamilyUse {
        FamilyUse {
            family_index: 0,
            formal_count: formals,
            arg_domains: vec![FormalArgDomain::UnitSign; formals],
            unique_calls,
            captures_formals: false,
            compact_budget: 1 << 20,
            collection_cache_enabled: true,
            allow_shared_aliases: true,
        }
    }

    fn alias(index: usize) -> Atom {
        function!(cache_alias_symbol(), index)
    }

    fn formal(position: usize) -> Atom {
        Atom::var(cache_formal_var(position))
    }

    fn rational(numerator: i64, denominator: i64) -> Atom {
        Atom::num(numerator) / Atom::num(denominator)
    }

    /// `atom` with the cache aliases replaced by their `resolved` values and
    /// the variables of `values` substituted.
    fn substitute(atom: &Atom, resolved: &[Atom], values: &[(Atom, Atom)]) -> Atom {
        let symbol = cache_alias_symbol();
        atom.replace_map(|view, _, out| {
            if let Some(index) = alias_index(view, symbol) {
                out.set_from_view(&resolved[index].as_view());
            } else if let Some((_, value)) = values
                .iter()
                .find(|(variable, _)| variable.as_view() == view)
            {
                out.set_from_view(&value.as_view());
            }
        })
        .expand()
    }

    /// Values of `definitions`, each of which references only earlier ones.
    fn resolve_definitions(definitions: &[Atom], values: &[(Atom, Atom)]) -> Vec<Atom> {
        let mut resolved = Vec::with_capacity(definitions.len());
        for definition in definitions {
            let value = substitute(definition, &resolved, values);
            resolved.push(value);
        }
        resolved
    }

    /// Distinct sign tuples of `formals` formals, `count` of them.
    fn sign_tuples(formals: usize, count: usize) -> Vec<Vec<i64>> {
        (0..1usize << formals)
            .map(|bits| bits.wrapping_mul(37) % (1 << formals))
            .take(count)
            .map(|bits| {
                (0..formals)
                    .map(|k| if bits >> k & 1 == 1 { -1 } else { 1 })
                    .collect()
            })
            .collect()
    }

    /// Assert that `decomposition` reproduces each expected component value,
    /// given by `expected(values)`, at every sign tuple of `tuples`.
    fn assert_reproduces(
        decomposition: &CachedMonomialDecomp,
        aliases: &[(Atom, Vec<usize>, bool)],
        parameters: &[(Atom, Atom)],
        tuples: &[Vec<i64>],
        expected: impl Fn(&[(Atom, Atom)]) -> Vec<(Atom, Atom)>,
    ) {
        let definitions = aliases
            .iter()
            .map(|(body, _, _)| body.clone())
            .chain(decomposition.extra_aliases.iter().cloned())
            .collect::<Vec<_>>();
        for signs in tuples {
            let values = parameters
                .iter()
                .cloned()
                .chain(
                    signs
                        .iter()
                        .enumerate()
                        .map(|(position, sign)| (formal(position), Atom::num(*sign))),
                )
                .collect::<Vec<_>>();
            let resolved = resolve_definitions(&definitions, &values);
            for (index, value) in expected(&values) {
                let actual = decomposition
                    .slices
                    .iter()
                    .flat_map(|slice| {
                        slice
                            .comp_coeffs
                            .iter()
                            .filter(|(entry, _)| *entry == index)
                            .map(|(_, coefficient)| {
                                substitute(&slice.monomial, &resolved, &values)
                                    * substitute(coefficient, &resolved, &values)
                            })
                    })
                    .fold(Atom::Zero, |sum, term| sum + term);
                assert!(
                    (&actual - &value).expand().is_zero(),
                    "component {index} at {signs:?}: {actual} != {value}"
                );
            }
        }
    }

    /// Assert that no coefficient references a formal or a formal-dependent
    /// alias of `aliases`.
    fn assert_formal_free(
        decomposition: &CachedMonomialDecomp,
        aliases: &[(Atom, Vec<usize>, bool)],
    ) {
        let symbol = cache_alias_symbol();
        let formal_dependent = |atom: &Atom| {
            let mut found = false;
            atom.visitor(&mut |view| {
                if let Some(index) = alias_index(view, symbol) {
                    found |= aliases.get(index).is_some_and(|alias| !alias.1.is_empty());
                    return false;
                }
                if let AtomView::Var(var) = view {
                    found |= (0..64).any(|position| var.get_symbol() == cache_formal_var(position));
                }
                !found
            });
            found
        };
        for slice in &decomposition.slices {
            for (_, coefficient) in &slice.comp_coeffs {
                assert!(!formal_dependent(coefficient), "{coefficient}");
            }
        }
        for definition in &decomposition.extra_aliases {
            assert!(!formal_dependent(definition), "{definition}");
        }
    }

    #[test]
    fn deep_alias_chain_decomposes_exactly_without_unfolding() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("monomial_basis_test::chain_x"));
        // Alias 0 is free of formals and alias k depends on the first k of
        // the seven formals. Each alias references the two before it, so
        // substituting them would unfold the chain into a tree.
        let mut aliases = vec![
            (x.pow(2) + 3, vec![], true),
            (formal(0) * alias(0) + &x, vec![0], true),
        ];
        for k in 2..=7 {
            let body = (formal(k - 1) * &x + Atom::num(k as i64)) * alias(k - 1)
                + (&x + Atom::num(k as i64)) * alias(k - 2);
            aliases.push((body, (0..k).collect(), true));
        }
        let entries = vec![
            (Atom::num(0), alias(7) + formal(0) * formal(6)),
            (Atom::num(1), alias(5) * &x - alias(7)),
        ];
        let usage = sign_usage(7, 24);
        let CachedMonomialEntry::Ready(decomposition) =
            compute_dag_monomial_decomp(&entries, &aliases, &usage)
        else {
            panic!("a polynomial chain within the budget decomposes")
        };
        assert_eq!(decomposition.slices.len(), 128);
        assert!(!decomposition.extra_aliases.is_empty());
        assert_formal_free(&decomposition, &aliases);
        let parameters = [(x.clone(), rational(3, 7))];
        let definitions = aliases
            .iter()
            .map(|(body, _, _)| body.clone())
            .collect::<Vec<_>>();
        assert_reproduces(
            &decomposition,
            &aliases,
            &parameters,
            &sign_tuples(7, 128),
            |values| {
                let resolved = resolve_definitions(&definitions, values);
                entries
                    .iter()
                    .map(|(index, body)| (index.clone(), substitute(body, &resolved, values)))
                    .collect()
            },
        );
    }

    #[test]
    fn over_budget_decomposition_is_retried_by_a_usage_with_more_calls() {
        test_initialise().unwrap();
        let variable = |name: &str, k: usize| {
            Atom::var(symbol!(
                format!("monomial_basis_test::budget_{name}{k}").as_str()
            ))
        };
        // Sixteen monomials whose coefficients are products of four
        // variables: several times larger than the body itself.
        let body = (0..4).fold(Atom::num(1), |product, k| {
            product * (formal(k) * variable("y", k) + variable("z", k))
        });
        let entries = vec![(Atom::num(0), body)];
        // Evaluators which do not share aliases retry with more calls too.
        for allow_shared_aliases in [true, false] {
            let mut family = CachedFamilyBody::Tensor {
                dimensions: Vec::new(),
                logical_slots: Vec::new(),
                aliases: Vec::new(),
                raw_entries: entries.clone(),
                collected_entries: None,
                monomial_decomps: HashMap::new(),
            };
            let usage = |unique_calls| FamilyUse {
                allow_shared_aliases,
                ..sign_usage(4, unique_calls)
            };
            let few_calls = usage(3);
            let many_calls = usage(24);
            let few_budget = dag_monomial_budget(&entries, &[], &few_calls);
            assert!(dag_monomial_budget(&entries, &[], &many_calls) > few_budget);

            family.reduce(&few_calls);
            let CachedFamilyBody::Tensor {
                monomial_decomps,
                collected_entries,
                ..
            } = &family
            else {
                unreachable!()
            };
            assert!(matches!(
                monomial_decomps.get(&few_calls.arg_domains),
                Some(CachedMonomialEntry::OverBudget(budget)) if *budget == few_budget
            ));
            assert!(collected_entries.is_some());
            assert!(family.accepted_monomial_basis(&few_calls).is_none());

            family.reduce(&many_calls);
            let decomposition = family
                .accepted_monomial_basis(&many_calls)
                .expect("a usage with more calls affords the decomposition");
            assert_eq!(decomposition.slices.len(), 16);
        }
    }

    #[test]
    fn opaque_cyclic_and_non_polynomial_bodies_fall_back_to_collected_components() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("monomial_basis_test::fallback_x"));
        let usage = sign_usage(1, 24);
        let cases = [
            // An alias whose body is its own call has no accessible body.
            (
                vec![(alias(0), vec![0], true)],
                alias(0) * formal(0),
                CachedMonomialEntry::OverBudget(usize::MAX),
            ),
            (
                vec![
                    (alias(1) + formal(0), vec![0], true),
                    (alias(0) * &x, vec![0], true),
                ],
                alias(0) + &x,
                CachedMonomialEntry::OverBudget(usize::MAX),
            ),
            (
                vec![(Atom::num(1) / (formal(0) + &x), vec![0], true)],
                alias(0) + formal(0),
                CachedMonomialEntry::NotPolynomial,
            ),
            (
                vec![(x.pow(2) + 1, vec![], true)],
                alias(0) * formal(0).pow(-1),
                CachedMonomialEntry::NotPolynomial,
            ),
        ];
        for (aliases, body, expected) in cases {
            let entries = vec![(Atom::num(0), body)];
            let mut family = CachedFamilyBody::Tensor {
                dimensions: Vec::new(),
                logical_slots: Vec::new(),
                aliases: aliases.clone(),
                raw_entries: entries.clone(),
                collected_entries: None,
                monomial_decomps: HashMap::new(),
            };
            // A failure within any budget is not retried.
            for _ in 0..2 {
                family.reduce(&usage);
            }
            assert!(family.accepted_monomial_basis(&usage).is_none());
            let CachedFamilyBody::Tensor {
                monomial_decomps,
                collected_entries: Some((collected, _, _)),
                ..
            } = &family
            else {
                panic!("a body without a monomial basis has collected components")
            };
            let outcome = monomial_decomps.get(&usage.arg_domains);
            assert!(
                match (outcome, &expected) {
                    (
                        Some(CachedMonomialEntry::OverBudget(actual)),
                        CachedMonomialEntry::OverBudget(expected),
                    ) => actual == expected,
                    (
                        Some(CachedMonomialEntry::NotPolynomial),
                        CachedMonomialEntry::NotPolynomial,
                    ) => true,
                    _ => false,
                },
                "{}",
                entries[0].1
            );
            // The collected components keep the value of the raw body.
            for ((_, raw), (_, collected)) in entries.iter().zip(collected) {
                assert!((raw - collected).expand().is_zero(), "{raw} != {collected}");
            }
        }
    }

    #[test]
    fn affordable_basis_keeps_collected_coefficients() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("monomial_basis_test::affordable_x"));
        // Factors large enough for coefficient aliases, in a basis of four
        // monomials which 24 calls afford without them.
        let polynomial =
            |c: i64| (1..=12).fold(Atom::num(c), |sum, k| sum + Atom::num(c + k) * x.pow(k));
        let body = (formal(0) * polynomial(1) + polynomial(2))
            * (formal(1) * polynomial(3) + polynomial(4));
        assert!(polynomial(1).as_view().get_byte_size() >= COEFFICIENT_ALIAS_MIN_BYTES);
        let entries = vec![(Atom::num(0), body)];
        let usage = sign_usage(2, 24);
        let CachedMonomialEntry::Ready(decomposition) =
            compute_dag_monomial_decomp(&entries, &[], &usage)
        else {
            panic!("a small polynomial family decomposes")
        };
        assert_eq!(decomposition.slices.len(), 4);
        assert!(decomposition.footprint().suits(&usage));
        assert!(decomposition.extra_aliases.is_empty());
    }

    #[test]
    fn exactly_cancelling_body_has_an_empty_basis() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("monomial_basis_test::cancelling_x"));
        // The two aliases differ as expressions but agree for sign formals,
        // so only the decomposition sees that the component vanishes.
        let aliases = vec![
            (formal(0).pow(2) * &x + formal(1), vec![0, 1], true),
            (&x + formal(1), vec![1], true),
        ];
        let entries = vec![(Atom::num(0), alias(0) - alias(1))];
        let mut family = CachedFamilyBody::Tensor {
            dimensions: Vec::new(),
            logical_slots: Vec::new(),
            aliases,
            raw_entries: entries,
            collected_entries: None,
            monomial_decomps: HashMap::new(),
        };
        let usage = sign_usage(2, 4);
        family.reduce(&usage);
        let decomposition = family
            .accepted_monomial_basis(&usage)
            .expect("a vanishing family takes its empty basis");
        assert!(decomposition.slices.is_empty());
        assert!(decomposition.extra_aliases.is_empty());
        assert_eq!(decomposition.total_coeff_bytes, 0);
    }

    #[test]
    fn aliased_contraction_of_seven_sign_matrices_decomposes_exactly() {
        test_initialise().unwrap();
        type Tensor = ParamTensor<OrderedStructure<Euclidean>>;
        type Net = Network<NetworkStore<Tensor, Atom>, DummyKey, DummyKey>;
        type LibTensor = DummyLibraryTensor<Tensor>;
        type Lib = DummyLibrary<Tensor, DummyKey>;
        type FnLib = ErroringLibrary<DummyKey>;
        const FORMALS: usize = 7;
        let lib = Lib::new();
        let fn_lib = FnLib::new();
        let x = Atom::var(symbol!("monomial_basis_test::matrix_x"));
        let y = Atom::var(symbol!("monomial_basis_test::matrix_y"));
        // A 3x3 matrix between slots `k + 1` and `k + 2`, linear in formal `k`.
        let matrix = |k: usize| {
            let structure = OrderedStructure::new(
                [k + 1, k + 2]
                    .iter()
                    .map(|id| Euclidean {}.new_slot(3, *id))
                    .collect(),
            )
            .into_canonical();
            let elements = (0..9)
                .map(|entry| {
                    let shift = Atom::num((entry + k) as i64 + 1);
                    let value = formal(k) * (&x + &shift) + (&y - &shift);
                    (FlatIndex::from(entry), value)
                })
                .collect::<HashMap<_, _>>();
            Net::from_tensor(ParamTensor::composite(DataTensor::Sparse(SparseTensor {
                elements,
                zero: Atom::Zero,
                structure,
            })))
        };
        let network = (1..FORMALS).fold(matrix(0), |chain, k| chain * matrix(k));
        let components = |net: &Net| -> Vec<Atom> {
            match net.result_tensor::<LibTensor, Lib>(&lib).unwrap() {
                ExecutionResult::Val(tensor) => tensor.into_owned().tensor.to_bare_dense().data,
                _ => panic!("a contracted chain is a nonzero tensor"),
            }
        };
        let mut plain = network.clone();
        plain
            .execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
            .unwrap();
        let expected = components(&plain);

        let mut aliased = network;
        let mut scalar_aliases = aliased.alias_scalar_refs(|_, _| false);
        aliased
            .execute_with_component_aliasing::<Sequential, SmallestDegree, LibTensor, Lib, FnLib, _>(
                &lib,
                &fn_lib,
                &mut scalar_aliases,
                256,
                64,
                |_: &Atom| true,
            )
            .unwrap();
        assert!(scalar_aliases.component_aliases() > 0);

        // Number the store aliases as family cache aliases, in store order.
        let handles = scalar_aliases
            .aliased_indices()
            .map(scalar_store_alias)
            .collect::<Vec<_>>();
        let cache_indices = handles
            .iter()
            .enumerate()
            .map(|(index, handle)| (handle.as_view(), index))
            .collect::<HashMap<_, _>>();
        let to_cache = |atom: &Atom| {
            atom.replace_map(|view, _, out| {
                if let Some(index) = cache_indices.get(&view) {
                    out.set_from_view(&alias(*index).as_view());
                }
            })
        };
        let aliases = scalar_aliases
            .aliased_indices()
            .map(|index| {
                let resolved =
                    scalar_aliases.resolve_atom(&aliased.store, scalar_store_alias(index));
                let positions = (0..FORMALS)
                    .filter(|position| resolved.contains_symbol(cache_formal_var(*position)))
                    .collect();
                (to_cache(&aliased.store.scalar[index]), positions, true)
            })
            .collect::<Vec<_>>();
        let entries = components(&aliased)
            .iter()
            .enumerate()
            .map(|(index, component)| (Atom::num(index as i64), to_cache(component)))
            .collect::<Vec<_>>();

        let usage = sign_usage(FORMALS, 24);
        let CachedMonomialEntry::Ready(decomposition) =
            compute_dag_monomial_decomp(&entries, &aliases, &usage)
        else {
            panic!("the aliased chain decomposes within the budget of 24 calls")
        };
        assert_eq!(decomposition.slices.len(), 1 << FORMALS);
        assert_formal_free(&decomposition, &aliases);
        let parameters = [(x, rational(3, 7)), (y, rational(-5, 11))];
        assert_reproduces(
            &decomposition,
            &aliases,
            &parameters,
            &sign_tuples(FORMALS, 24),
            |values| {
                expected
                    .iter()
                    .enumerate()
                    .map(|(index, component)| {
                        (Atom::num(index as i64), substitute(component, &[], values))
                    })
                    .collect()
            },
        );
    }

    /// Exponents of a monomial in the active formals.
    fn exponents(values: &[u8]) -> Exponents {
        values.iter().copied().collect()
    }

    /// The value of `polynomial` with the coefficient `aliases` resolved.
    fn polynomial_value(collector: &DagCollector<'_>, polynomial: &Polynomial) -> Atom {
        let value = polynomial
            .iter()
            .fold(Atom::Zero, |sum, (exponents, coefficient)| {
                sum + collector.monomial_atom(exponents) * coefficient
            });
        let resolved = collector
            .aliases
            .iter()
            .map(|(body, _, _)| body.clone())
            .chain(collector.coefficient_aliases.iter().cloned())
            .collect::<Vec<_>>();
        substitute(&value, &resolve_definitions(&resolved, &[]), &[])
    }

    #[test]
    fn coefficients_with_branch_guards_are_never_aliased() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("monomial_basis_test::guard_x"));
        let y = Atom::var(symbol!("monomial_basis_test::guard_y"));
        let polynomial =
            |c: i64| (1..=12).fold(Atom::num(c), |sum, k| sum + Atom::num(c + k) * x.pow(k));
        let guards = [
            function!(OrientationID::symbol(), 3),
            function!(GS.theta, &x - &y),
            function!(GS.orientation_delta, &y),
            function!(Symbol::IF, &x - &y, 1, 0),
        ];
        // Three calls cannot afford the products of the large factors, so
        // they become coefficient aliases, except the guarded one.
        let usage = sign_usage(3, 3);
        for guard in guards {
            let body = (formal(0) * polynomial(1) + &guard * polynomial(2))
                * (formal(1) * polynomial(3) + polynomial(4))
                * (formal(2) * polynomial(5) + polynomial(6));
            let entries = vec![(Atom::num(0), body)];
            let CachedMonomialEntry::Ready(decomposition) =
                compute_dag_monomial_decomp(&entries, &[], &usage)
            else {
                panic!("coefficient aliases fit the budget of three calls")
            };
            assert!(!decomposition.extra_aliases.is_empty());
            for definition in &decomposition.extra_aliases {
                assert!(!contains_branch_guard(definition.as_view()), "{definition}");
            }
            assert!(
                decomposition
                    .slices
                    .iter()
                    .flat_map(|slice| &slice.comp_coeffs)
                    .any(|(_, coefficient)| contains_branch_guard(coefficient.as_view())),
                "the guarded factor stays in the coefficients"
            );
            assert_reproduces(
                &decomposition,
                &[],
                &[(x.clone(), rational(3, 7)), (y.clone(), rational(-5, 11))],
                &sign_tuples(3, 8),
                |values| {
                    entries
                        .iter()
                        .map(|(index, body)| (index.clone(), substitute(body, &[], values)))
                        .collect()
                },
            );
        }
    }

    #[test]
    fn aliases_of_constant_formals_stay_within_the_budget() {
        test_initialise().unwrap();
        const DEPTH: usize = 48;
        let x = Atom::var(symbol!("monomial_basis_test::constant_x"));
        let y = Atom::var(symbol!("monomial_basis_test::constant_y"));
        // Alias k calls alias k - 1 twice and depends only on the constant
        // formal 0, so substituting the values would unfold 2^48 copies.
        let mut aliases = vec![(formal(0) * &x + 1, vec![0], true)];
        for k in 1..=DEPTH {
            let shift = Atom::num(k as i64);
            let body = alias(k - 1) * (&x + &shift) + alias(k - 1) * (&y - &shift);
            aliases.push((body, vec![0], true));
        }
        let entries = vec![(Atom::num(0), alias(DEPTH) * formal(1) + formal(1) * &x)];
        let mut usage = sign_usage(2, 24);
        usage.arg_domains[0] = FormalArgDomain::Const(rational(3, 7));
        usage.allow_shared_aliases = false;
        assert!(matches!(
            compute_dag_monomial_decomp(&entries, &aliases, &usage),
            CachedMonomialEntry::OverBudget(budget) if budget < usize::MAX
        ));

        // Coefficient aliases keep the values of the aliases shared.
        usage.allow_shared_aliases = true;
        let CachedMonomialEntry::Ready(decomposition) =
            compute_dag_monomial_decomp(&entries, &aliases, &usage)
        else {
            panic!("coefficient aliases keep the constant aliases within the budget")
        };
        assert!(!decomposition.extra_aliases.is_empty());
        assert_formal_free(&decomposition, &aliases);
        let definitions = aliases
            .iter()
            .map(|(body, _, _)| body.clone())
            .collect::<Vec<_>>();
        // The constant formal takes its value before the sign tuples.
        assert_reproduces(
            &decomposition,
            &aliases,
            &[
                (formal(0), rational(3, 7)),
                (x, rational(2, 5)),
                (y, rational(-5, 11)),
            ],
            &sign_tuples(2, 4),
            |values| {
                let resolved = resolve_definitions(&definitions, values);
                entries
                    .iter()
                    .map(|(index, body)| (index.clone(), substitute(body, &resolved, values)))
                    .collect()
            },
        );
    }

    #[test]
    fn constant_products_stay_within_the_budget() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("monomial_basis_test::product_x"));
        let y = Atom::var(symbol!("monomial_basis_test::product_y"));
        let left = (1..=8).fold(Atom::num(1), |sum, k| sum + Atom::num(k) * x.pow(k));
        let right = (1..=8).fold(Atom::num(1), |sum, k| sum + Atom::num(k) * y.pow(k));
        // The square of a sign formal is one, so every factor is constant.
        let body = formal(0).pow(2) * &left * &right;
        let product = &left * &right;
        let budget = left
            .as_view()
            .get_byte_size()
            .max(right.as_view().get_byte_size());
        assert!(product.as_view().get_byte_size() > budget);
        let usage = sign_usage(1, 24);
        let no_aliases = Vec::new();
        let mut collector = DagCollector::new(&no_aliases, &usage, budget, false);
        assert!(matches!(
            collector.collect(body.as_view()),
            Err(CollectError::OverBudget)
        ));
        let budget = product.as_view().get_byte_size();
        let mut collector = DagCollector::new(&no_aliases, &usage, budget, false);
        assert_eq!(
            collector.collect(body.as_view()).unwrap(),
            Polynomial::from([(exponents(&[0]), product)])
        );
    }

    #[test]
    fn vanishing_factor_does_not_hide_a_non_polynomial_factor() {
        test_initialise().unwrap();
        // The square of a sign formal is one, so these factors vanish.
        let aliases = vec![(formal(0).pow(2) - 1, vec![0], true)];
        let vanishing = [formal(0).pow(2) - 1, formal(1).pow(2) - 1, alias(0)];
        let inverses = [
            formal(0) - 1,
            formal(1) - 1,
            formal(0) - Atom::var(symbol!("monomial_basis_test::vanishing_a")),
            formal(1) - Atom::var(symbol!("monomial_basis_test::vanishing_z")),
        ]
        .map(|denominator| denominator.pow(-1));
        let usage = sign_usage(2, 24);
        let mut vanishing_first = HashSet::new();
        for zero in &vanishing {
            for inverse in &inverses {
                let body = zero * inverse;
                let AtomView::Mul(product) = body.as_view() else {
                    panic!("{body} is a product")
                };
                vanishing_first.insert(product.iter().next() == Some(zero.as_view()));
                let entries = vec![(Atom::num(0), body.clone())];
                assert!(
                    matches!(
                        compute_dag_monomial_decomp(&entries, &aliases, &usage),
                        CachedMonomialEntry::NotPolynomial
                    ),
                    "{body}"
                );
            }
        }
        // The result does not depend on the canonical order of the factors.
        assert_eq!(vanishing_first.len(), 2);
    }

    #[test]
    fn coefficient_aliases_replace_a_ready_basis_only_if_smaller() {
        let ready = |total_coeff_bytes| {
            CachedMonomialEntry::Ready(CachedMonomialDecomp {
                raw_unique_bytes: 1,
                total_coeff_bytes,
                slices: Vec::new(),
                extra_aliases: Vec::new(),
            })
        };
        let ready_bytes = |entry: CachedMonomialEntry| match entry {
            CachedMonomialEntry::Ready(decomposition) => Some(decomposition.total_coeff_bytes),
            _ => None,
        };
        let over_budget = CachedMonomialEntry::OverBudget;
        assert_eq!(ready_bytes(ready(10).or_smaller(over_budget(10))), Some(10));
        assert_eq!(
            ready_bytes(ready(10).or_smaller(CachedMonomialEntry::NotPolynomial)),
            Some(10)
        );
        assert_eq!(ready_bytes(ready(10).or_smaller(ready(12))), Some(10));
        assert_eq!(ready_bytes(ready(10).or_smaller(ready(10))), Some(10));
        assert_eq!(ready_bytes(ready(10).or_smaller(ready(8))), Some(8));
        assert_eq!(ready_bytes(over_budget(10).or_smaller(ready(12))), Some(12));
        assert!(matches!(
            over_budget(10).or_smaller(over_budget(20)),
            CachedMonomialEntry::OverBudget(20)
        ));
    }

    #[test]
    fn large_constant_factor_of_several_monomials_is_aliased_once() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("monomial_basis_test::prefactor_x"));
        let y = Atom::var(symbol!("monomial_basis_test::prefactor_y"));
        let constant = (1..=12).fold(Atom::num(1), |sum, k| sum + Atom::num(k + 1) * x.pow(k));
        assert!(constant.as_view().get_byte_size() >= COEFFICIENT_ALIAS_MIN_BYTES);
        let body = &constant * (formal(0) * &y + formal(1) * &x + 1);
        let usage = sign_usage(2, 24);
        let no_aliases = Vec::new();
        let mut collector = DagCollector::new(&no_aliases, &usage, MAX_DAG_BYTES, true);
        let polynomial = collector.collect(body.as_view()).unwrap();
        assert_eq!(polynomial.len(), 3);
        assert_eq!(collector.coefficient_aliases.len(), 1);
        for coefficient in polynomial.values() {
            assert!(
                coefficient.as_view().get_byte_size() < constant.as_view().get_byte_size(),
                "{coefficient}"
            );
        }
        let value = polynomial_value(&collector, &polynomial);
        assert!((value - body).expand().is_zero());
    }

    #[test]
    fn large_rational_factors_of_small_coefficients_are_not_aliased() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("monomial_basis_test::rational_x"));
        let large = Atom::num(10).pow(400) / Atom::num(3).pow(400);
        assert!(matches!(large.as_view(), AtomView::Num(_)));
        let compound = (1..=12).fold(Atom::num(1), |sum, k| sum + Atom::num(k + 1) * x.pow(k));
        // Alias 0 is free of formals: its call is a coefficient.
        let aliases = vec![(x.pow(2) + 1, vec![], true)];
        let small = &large * (&x + 1);
        let call = &large * alias(0);
        for wrapper in [&small, &call] {
            assert!(is_aliasable_compound(
                wrapper.as_view(),
                COEFFICIENT_ALIAS_MIN_BYTES
            ));
        }
        let usage = sign_usage(2, 24);
        let mut collector = DagCollector::new(&aliases, &usage, MAX_DAG_BYTES, true);
        let mut polynomial = Polynomial::from([
            (exponents(&[0, 0]), small.clone()),
            (exponents(&[1, 0]), call.clone()),
            (exponents(&[0, 1]), &large * &compound),
        ]);
        collector
            .share_coefficients(&mut polynomial, COEFFICIENT_ALIAS_MIN_BYTES)
            .unwrap();
        assert_eq!(collector.coefficient_aliases, [compound]);
        assert_eq!(polynomial[&exponents(&[0, 0])], small);
        assert_eq!(polynomial[&exponents(&[1, 0])], call);
        assert_eq!(polynomial[&exponents(&[0, 1])], &large * alias(1));
    }
}
