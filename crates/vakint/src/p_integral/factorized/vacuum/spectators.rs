//! Objects of a vacuum value that are not Lorentz tensors in the value's
//! dimension `D` ([`super::VacuumOptions`], [`super::SpectatorPolicy`]).
//!
//! Loop momenta of another Minkowski space. The vacuum integration knows loop
//! momenta in `D` only (such a momentum used to be integrated silently as the
//! full one):
//! - with an algebra WITHOUT the BMHV scheme (the default and any other), a
//!   loop momentum (an edge momentum with a loop component) in a Minkowski
//!   slot of another dimension is refused by name under every spectator
//!   policy ([`check_foreign_loop_momenta`]); embedding it into `D` is the
//!   caller's (Idenso's `embed_in_full_space`);
//! - with an algebra WITH the BMHV scheme, whose contraction absorbs the
//!   embeddings into the vectors they meet, the entry writes every loop
//!   momentum through its full components after the contraction
//!   ([`embed_loop_momenta`]): a bare hatted or barred loop momentum
//!   (`mink(dh)`, `mink(4)`) is integrated as the scheme says
//!   (`khat^2 -> dh/D k^2`, `kbar^2 -> 4/D k^2`), not refused. The policy must
//!   then be `Opaque` (the embedding tensors are spectators).
//!
//! Under [`super::SpectatorPolicy::Opaque`] the other objects ride along:
//! - ports of any slot (`mink` of any dimension, `bis`, colour) keep the
//!   raw-index treatment of the Lorentz ports and come back from the port
//!   atoms;
//! - a loop momentum contracted into a spectator through a dummy index of `D`
//!   (a slashed momentum in an open Dirac word, an embedding tensor) becomes
//!   vakint's `k(l, index)` ([`map_spectator_momenta`], [`unslash_loop_momenta`]);
//!   the spectator keeps its slot;
//! - every rank-one vector, metric or scalar product with a Minkowski slot of
//!   another dimension is replaced by an opaque `vakint::vacuum_spectator(n)`
//!   before the integration and restored after it ([`Shield`]): the
//!   integration never meets a metric of another dimension;
//! - colour objects pass as they are (slow: see the speed note of
//!   [`super::SpectatorPolicy::Opaque`]);
//! - after the integration, vakint's metrics and external vectors with dummy
//!   indices become spenso objects again and the caller's Idenso algebra
//!   closes the open words once ([`finish_open_words`]).
//!
//! The dummy index of a loop momentum taken out of a spectator is
//! `mink(D, vakint::vacuum_index(n))`. A pair of them that the final Idenso
//! pass cannot contract (e.g. between chiral projectors in the
//! four-dimensional scheme) stays, SUMMED, in the returned open word: it is
//! part of the returned value and the caller must treat it as a dummy (rename
//! it before multiplying two such values or inserting the value next to an
//! object carrying the same label).

use std::collections::HashMap;

use spenso::network::{library::symbolic::ETS, tags::SPENSO_TAG};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::function;

use super::super::{FactorizedNumerator, Result, names};
use super::error;
use crate::symbols::S;

/// The first argument (the dimension) of a Minkowski representation
/// `mink(dim)` or slot `mink(dim, index)`.
pub(super) fn mink_dimension(view: AtomView<'_>) -> Option<AtomView<'_>> {
    match view {
        AtomView::Fun(f) if f.get_symbol().get_name() == names::MINK && f.get_nargs() >= 1 => {
            f.iter().next()
        }
        _ => None,
    }
}

/// Whether `view` is a Minkowski representation or slot of a dimension other
/// than `dimension`.
pub(super) fn is_foreign_mink(view: AtomView<'_>, dimension: Symbol) -> bool {
    mink_dimension(view).is_some_and(|d| d != Atom::var(dimension).as_view())
}

/// Whether the edge `id` of `value` carries a loop momentum.
pub(super) fn is_loop_edge(value: &FactorizedNumerator, id: i64) -> bool {
    let loops = value.loops();
    value
        .edges
        .iter()
        .find(|e| e.id as i64 == id)
        .is_some_and(|e| !e.is_external() && e.momentum[..loops].iter().any(|c| *c != 0))
}

/// Under every policy (after [`embed_loop_momenta`], so never under the BMHV
/// scheme): the first loop momentum `Q(e, mink(d', ..))` (in a slot or a
/// compact scalar product) with `d'` not the value's dimension, as a refusal
/// naming it.
pub(super) fn check_foreign_loop_momenta(
    value: &FactorizedNumerator,
    contracted: &Atom,
) -> Result<()> {
    let mut found = None;
    contracted.as_view().visitor(&mut |part| {
        if found.is_some() {
            return false;
        }
        if let Some((edge, rep)) = super::momentum_parts(part)
            && is_foreign_mink(rep, value.dimension)
            && is_loop_edge(value, edge)
        {
            found = Some(part.to_owned());
            return false;
        }
        true
    });
    match found {
        Some(part) => Err(error(format!(
            "a loop momentum in a Minkowski space other than {}: {part} (embed it into the full space first; the vacuum integration knows loop momenta in {} only)",
            Atom::var(value.dimension),
            Atom::var(value.dimension)
        ))),
        None => Ok(()),
    }
}

/// The BMHV scheme absorbs an embedding into the vector it meets
/// (`PiHat(mink(D, a), mink(dh, y)) k_a = khat_y`), so the contraction with an
/// algebra of that scheme turns a caller's embedded loop momentum, and the
/// loop momenta of the traces it evaluates, into components of a subspace.
/// Under that algebra every loop momentum of `contracted` is written through
/// its full components again (Idenso's `embed_in_full_space`, the inverse of
/// the absorption): the integration reduces them in `D`, the embedding
/// tensors ride along as spectators and close in the final Idenso pass. Any
/// other algebra: `contracted` unchanged.
pub(super) fn embed_loop_momenta(
    value: &FactorizedNumerator,
    contracted: &Atom,
    algebra: Option<&idenso::tensor::AlgebraSettings>,
) -> Result<Atom> {
    let Some(idenso::dirac::GammaScheme::Bmhv(spaces)) =
        algebra.and_then(|a| a.gamma).map(|g| g.scheme)
    else {
        return Ok(contracted.clone());
    };
    if spaces.full() != value.dimension {
        return Err(error(format!(
            "the BMHV scheme's full dimension {} is not the value's dimension {}",
            Atom::var(spaces.full()),
            Atom::var(value.dimension)
        )));
    }
    let q = symbolica::symbol!(names::MOMENTUM);
    let compact = function!(symbolica::symbol!(names::MINK), Atom::var(value.dimension));
    let loop_vectors = value
        .edges
        .iter()
        .filter(|e| is_loop_edge(value, e.id as i64))
        .map(|e| function!(q, Atom::num(e.id as i64), compact.clone()))
        .collect::<Vec<_>>();
    let cooking = idenso::CookSettings::indices()
        .with_mode(idenso::CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let cooked = cooking
        .try_cook(contracted.as_view())
        .map_err(|e| error(format!("BMHV embedding: cooking: {e}")))?;
    let tensor = idenso::tensor::SymbolicTensor::infer(cooked)
        .map_err(|e| error(format!("BMHV embedding: {e}")))?;
    let embedded = spaces
        .embed_in_full_space(&tensor, loop_vectors)
        .map_err(|e| error(format!("BMHV embedding: {e}")))?;
    Ok(cooking.uncook(embedded.expression().as_view()).expand())
}

/// Every edge momentum `Q(e, mink(D, x))` whose index `x` is not an open
/// slot (a dummy shared with a spectator) becomes the vakint momentum of `e`
/// with the index atom `x` (`k(l, x)`, `p(j, x)`).
pub(super) fn map_spectator_momenta(
    value: &FactorizedNumerator,
    contracted: &Atom,
    open: &[Atom],
) -> Result<Atom> {
    let failure = std::cell::Cell::new(None::<String>);
    let d = Atom::var(value.dimension);
    let mapped = contracted.replace_map(|part, _, out| {
        let Some((edge, slot)) = super::momentum_parts(part) else {
            return;
        };
        let AtomView::Fun(f) = slot else { return };
        if f.get_nargs() != 2 || mink_dimension(slot) != Some(d.as_view()) {
            return;
        }
        if open.iter().any(|port| port.as_view() == slot) {
            return;
        }
        let index = f.iter().nth(1).unwrap().to_owned();
        match super::momentum_with_index(value, edge, &index) {
            Some(vector) => **out = vector,
            None => failure.set(Some(format!("unknown edge {edge}"))),
        }
    });
    if let Some(detail) = failure.take() {
        return Err(error(detail));
    }
    Ok(mapped)
}

/// Explicit words: Idenso returns open Dirac words in its chain and
/// trace shorthands (`chain(bis i, bis j, gamma(in, out, ..), ..)`), which the
/// integration does not read; they are written out as explicit products of
/// gamma matrices with spinor dummies (Idenso's `undo_trace`, `undo_chain`).
pub(super) fn explicit_words(expression: &Atom) -> Result<Atom> {
    let mut shorthand = false;
    expression.as_view().visitor(&mut |part| {
        if let AtomView::Fun(f) = part {
            let symbol = f.get_symbol();
            let name = symbol.get_name();
            shorthand |= name.ends_with("::chain") || name.ends_with("::trace");
        }
        !shorthand
    });
    if !shorthand {
        return Ok(expression.clone());
    }
    let cooking = idenso::CookSettings::indices()
        .with_mode(idenso::CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let cooked = cooking
        .try_cook(expression.as_view())
        .map_err(|e| error(format!("open words: cooking: {e}")))?;
    let explicit = idenso::tensor::SymbolicTensor::infer_indexed(cooked)
        .and_then(|t| t.undo_trace())
        .and_then(|t| t.undo_chain())
        .map_err(|e| error(format!("open words: {e}")))?;
    Ok(cooking.uncook(explicit.expression().as_view()).expand())
}

/// Compact slashes: Idenso writes a loop momentum contracted into a
/// spectator compactly, `gamma(i, j, Q(e, mink(D)))` (also inside a chain or a
/// trace). Every top-level factor of a term other than a scalar product gets
/// each such compact LOOP momentum replaced by a fresh slot `mink(D, x_n)` and
/// is multiplied by the vakint vector of the momentum with the index `x_n`.
pub(super) fn unslash_loop_momenta(value: &FactorizedNumerator, expression: &Atom) -> Result<Atom> {
    let index_head = symbolica::symbol!("vakint::vacuum_index");
    let mink = symbolica::symbol!(names::MINK);
    let d = Atom::var(value.dimension);
    let counter = std::cell::Cell::new(0i64);
    let failure = std::cell::RefCell::new(None::<String>);
    let terms: Vec<AtomView<'_>> = match expression.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        other => vec![other],
    };
    let is_dot = |f: AtomView<'_>| match f {
        AtomView::Fun(g) => {
            g.get_symbol().get_name() == names::DOT || g.get_symbol() == SPENSO_TAG.dot
        }
        AtomView::Pow(p) => {
            matches!(p.get_base_exp().0, AtomView::Fun(g) if g.get_symbol().get_name() == names::DOT || g.get_symbol() == SPENSO_TAG.dot)
        }
        _ => false,
    };
    let mut rebuilt = Vec::with_capacity(terms.len());
    for term in terms {
        let factors: Vec<AtomView<'_>> = match term {
            AtomView::Mul(m) => m.iter().collect(),
            other => vec![other],
        };
        let mut new_term = Atom::num(1);
        for factor in factors {
            if is_dot(factor) || !matches!(factor, AtomView::Fun(_)) {
                new_term *= factor.to_owned();
                continue;
            }
            let vectors = std::cell::RefCell::new(Vec::<Atom>::new());
            let replaced = factor.to_owned().replace_map(|part, _, out| {
                let Some((edge, rep)) = super::momentum_parts(part) else {
                    return;
                };
                if !(rep == function!(mink, d.clone()).as_view() && is_loop_edge(value, edge)) {
                    return;
                }
                counter.set(counter.get() + 1);
                let index = function!(index_head, Atom::num(counter.get()));
                match super::momentum_with_index(value, edge, &index) {
                    Some(vector) => {
                        vectors.borrow_mut().push(vector);
                        **out = function!(mink, d.clone(), index);
                    }
                    None => *failure.borrow_mut() = Some(format!("unknown edge {edge}")),
                }
            });
            new_term *= replaced;
            for vector in vectors.into_inner() {
                new_term *= vector;
            }
        }
        rebuilt.push(new_term);
    }
    if let Some(detail) = failure.into_inner() {
        return Err(error(detail));
    }
    Ok(Atom::add_many(rebuilt.iter()))
}

/// Under [`super::SpectatorPolicy::Opaque`], after the mapping: no loop
/// momentum may be left that the integration cannot see (anywhere but in a
/// vakint vector), refused by name.
pub(super) fn check_hidden_loop_momenta(value: &FactorizedNumerator, mapped: &Atom) -> Result<()> {
    let mut found = None;
    mapped.as_view().visitor(&mut |part| {
        if found.is_some() {
            return false;
        }
        if let Some((edge, _)) = super::momentum_parts(part)
            && is_loop_edge(value, edge)
        {
            found = Some(part.to_owned());
            return false;
        }
        true
    });
    match found {
        Some(part) => Err(error(format!(
            "a loop momentum the vacuum integration cannot see: {part}"
        ))),
        None => Ok(()),
    }
}

/// The opaque replacements of the objects of another dimension, and their
/// restoration.
#[derive(Default)]
pub(super) struct Shield {
    table: Vec<Atom>,
}

fn alias_symbol() -> Symbol {
    symbolica::symbol!("vakint::vacuum_spectator")
}

impl Shield {
    /// Replace every rank-one vector, metric or scalar product (spenso's or
    /// vakint's) that has a Minkowski slot of another dimension than `D` by
    /// `vacuum_spectator(n)`.
    pub(super) fn apply(&mut self, value: &FactorizedNumerator, expression: &Atom) -> Atom {
        let head = alias_symbol();
        let mut index: HashMap<Atom, usize> = self
            .table
            .iter()
            .enumerate()
            .map(|(i, a)| (a.clone(), i))
            .collect();
        let table = std::cell::RefCell::new(std::mem::take(&mut self.table));
        let index_cell = std::cell::RefCell::new(std::mem::take(&mut index));
        let dimension = value.dimension;
        let shielded = expression.replace_map(|part, _, out| {
            let AtomView::Fun(f) = part else { return };
            let symbol = f.get_symbol();
            let name = symbol.get_name();
            let shieldable = name == names::MOMENTUM
                || name == names::METRIC
                || name == names::DOT
                || symbol == S.g
                || symbol == S.p
                || symbol == S.dot
                || symbol == ETS.metric
                || symbol == SPENSO_TAG.dot;
            if !shieldable {
                return;
            }
            let mut foreign = false;
            part.visitor(&mut |inner| {
                foreign |= is_foreign_mink(inner, dimension);
                !foreign
            });
            if !foreign {
                return;
            }
            let key = part.to_owned();
            let existing = index_cell.borrow().get(&key).copied();
            let n = match existing {
                Some(n) => n,
                None => {
                    let mut t = table.borrow_mut();
                    t.push(key.clone());
                    index_cell.borrow_mut().insert(key, t.len() - 1);
                    t.len() - 1
                }
            };
            **out = function!(head, Atom::num(n as i64));
        });
        self.table = table.into_inner();
        shielded
    }

    pub(super) fn is_empty(&self) -> bool {
        self.table.is_empty()
    }

    /// The objects back in place of their replacements.
    pub(super) fn restore(&self, expression: &Atom) -> Atom {
        if self.table.is_empty() {
            return expression.clone();
        }
        let head = alias_symbol();
        expression.replace_map(|part, _, out| {
            if let AtomView::Fun(f) = part
                && f.get_symbol() == head
                && let Some(n) = f.iter().next().and_then(|a| i64::try_from(a).ok())
                && let Some(original) = self.table.get(n as usize)
            {
                **out = original.clone();
            }
        })
    }
}

/// Whether anything of an open word is left in `value` (a spinor slot, a
/// spenso metric, an embedding tensor of the BMHV scheme, or one of vakint's
/// indexed objects).
pub(super) fn has_open_words(value: &Atom) -> bool {
    let mut found = false;
    value.as_view().visitor(&mut |part| {
        if let AtomView::Fun(f) = part {
            let symbol = f.get_symbol();
            let name = symbol.get_name();
            found |= name == names::BIS
                || name == names::GAMMA
                || symbol == idenso::dirac::BMHV.hat
                || symbol == idenso::dirac::BMHV.bar
                || symbol == S.g
                || (symbol == S.p && f.get_nargs() == 2)
                || (name == names::METRIC && f.get_nargs() == 2);
        }
        !found
    });
    found
}

/// The final pass: vakint's metrics `g(x, y)` and external vectors `p(j, x)` with an
/// index that no port owns become spenso's metric of `mink(D, ..)` slots and
/// `Q(x_j, mink(D, x))`; slots `mink(4 - 2 eps, x)` (the integration's cast)
/// become `mink(D, x)`; then ONE Idenso pass with `algebra` contracts the
/// open words.
pub(super) fn finish_open_words(
    value: &FactorizedNumerator,
    caller: &Atom,
    epsilon: Symbol,
    algebra: &idenso::tensor::AlgebraSettings,
) -> Result<Atom> {
    let d = Atom::var(value.dimension);
    let cast = Atom::num(4) - Atom::num(2) * Atom::var(epsilon);
    let mink = symbolica::symbol!(names::MINK);
    // a raw port index PORT + i (vakint contracts its metrics into the
    // spectators' slots) is the port's own slot
    let open = value.open_slots()?;
    let port = |index: AtomView<'_>| -> Option<Atom> {
        let i = i64::try_from(index).ok()?.checked_sub(super::PORT)?;
        open.get(usize::try_from(i).ok()?).cloned()
    };
    let slot = |index: AtomView<'_>| -> Atom {
        match index {
            AtomView::Fun(f) if f.get_symbol().get_name() == names::MINK && f.get_nargs() == 2 => {
                let inner = f.iter().nth(1).unwrap();
                port(inner).unwrap_or_else(|| function!(mink, d.clone(), inner.to_owned()))
            }
            other => port(other).unwrap_or_else(|| function!(mink, d.clone(), other.to_owned())),
        }
    };
    let constant = value.constant_vectors();
    let q = symbolica::symbol!(names::MOMENTUM);
    let leg = |j: AtomView<'_>| -> Option<usize> {
        let j = usize::try_from(i64::try_from(j).ok()? - 1).ok()?;
        match value.external_edges.get(j) {
            Some(leg) => *leg,
            None => constant.get(j - value.externals()).copied(),
        }
    };
    // the integration's cast back to D, inside slots only; a raw port index
    // inside a slot is the port's slot
    let is_cast = |dim: Option<AtomView<'_>>| {
        dim.is_some_and(|dim| (dim.to_owned() - &cast).expand().is_zero())
    };
    let restored = caller.replace_map(|part, _, out| {
        let AtomView::Fun(f) = part else { return };
        if f.get_symbol().get_name() != names::MINK {
            return;
        }
        if f.get_nargs() == 2 {
            let inner = f.iter().nth(1).unwrap();
            if let Some(port_slot) = port(inner) {
                **out = port_slot;
            } else if is_cast(f.iter().next()) {
                **out = function!(mink, d.clone(), inner.to_owned());
            }
        } else if f.get_nargs() == 1 && is_cast(f.iter().next()) {
            // a compact representation (a slashed external vector in a word)
            **out = function!(mink, d.clone());
        }
    });
    let failure = std::cell::Cell::new(None::<String>);
    let spenso = restored.replace_map(|part, _, out| {
        let AtomView::Fun(f) = part else { return };
        let args = f.iter().collect::<Vec<_>>();
        if f.get_symbol() == S.g && args.len() == 2 {
            **out = function!(ETS.metric, slot(args[0]), slot(args[1]));
        } else if f.get_symbol() == S.p && args.len() == 2 {
            match leg(args[0]) {
                Some(x) => **out = function!(q, Atom::num(x as i64), slot(args[1])),
                None => failure.set(Some(format!("an external vector without its edge: {part}"))),
            }
        }
    });
    if let Some(detail) = failure.take() {
        return Err(error(detail));
    }
    let closed =
        super::super::oracle::contract_with_idenso_settings(&spenso, algebra).map_err(|e| {
            error(format!(
                "the open words after the integration: {e}: {}",
                spenso
                    .to_canonical_string()
                    .chars()
                    .take(4000)
                    .collect::<String>()
            ))
        })?;
    if !closed.contains_symbol(value.dimension) {
        return Ok(closed);
    }
    // a closed cycle of the open words gives the integration's dimension
    // (`gamma^u gamma^a gamma_u = (2 - D) gamma^a`): cast as the integrand was,
    // and kept to the highest order of `eps` of the integrated value (its
    // coefficients times a polynomial in `eps` are complete up to that order)
    let expanded_caller = caller.expand();
    let top = terms(expanded_caller.as_view())
        .into_iter()
        .map(|term| epsilon_power(term, epsilon))
        .max();
    // the scalar D only: slots mink(D, x) stay
    let cast_value = closed
        .replace_map(|part, _, out| match part {
            AtomView::Fun(f) if f.get_symbol() == mink => **out = part.to_owned(),
            AtomView::Var(v) if v.get_symbol() == value.dimension => **out = cast.clone(),
            _ => {}
        })
        .expand();
    Ok(match top {
        None => cast_value,
        Some(top) => {
            let kept = terms(cast_value.as_view())
                .into_iter()
                .filter(|term| epsilon_power(*term, epsilon) <= top)
                .map(|term| term.to_owned())
                .collect::<Vec<_>>();
            Atom::add_many(kept.iter())
        }
    })
}

fn terms(view: AtomView<'_>) -> Vec<AtomView<'_>> {
    match view {
        AtomView::Add(sum) => sum.iter().collect(),
        other => vec![other],
    }
}

/// The power of `epsilon` in one term of an expanded sum (0 without it).
fn epsilon_power(term: AtomView<'_>, epsilon: Symbol) -> i64 {
    let factor_power = |factor: AtomView<'_>| -> i64 {
        match factor {
            AtomView::Var(v) if v.get_symbol() == epsilon => 1,
            AtomView::Pow(p) => match p.get_base_exp() {
                (AtomView::Var(v), exponent) if v.get_symbol() == epsilon => {
                    i64::try_from(exponent).unwrap_or(0)
                }
                _ => 0,
            },
            _ => 0,
        }
    };
    match term {
        AtomView::Mul(m) => m.iter().map(factor_power).sum(),
        other => factor_power(other),
    }
}

/// External invariants in index notation: vakint's external vectors `p(a, x)` contracted with
/// each other through an index `x` no port owns (vakint's index notation of
/// an external invariant, `p(1, x)^2`) become the caller's scalar product
/// `dot(Q(x_a, rep), Q(x_b, rep))`; anything else stays.
pub(super) fn close_external_pairs(
    value: &Atom,
    is_port: &dyn Fn(AtomView<'_>) -> bool,
    vector: &dyn Fn(AtomView<'_>) -> Option<Atom>,
) -> Atom {
    fn external(
        view: AtomView<'_>,
        is_port: &dyn Fn(AtomView<'_>) -> bool,
    ) -> Option<(Atom, Atom)> {
        match view {
            AtomView::Fun(f) if f.get_symbol() == S.p && f.get_nargs() == 2 => {
                let mut args = f.iter();
                let j = args.next()?.to_owned();
                let index = args.next()?;
                (!is_port(index)).then(|| (j, index.to_owned()))
            }
            _ => None,
        }
    }
    fn close(
        view: AtomView<'_>,
        is_port: &dyn Fn(AtomView<'_>) -> bool,
        vector: &dyn Fn(AtomView<'_>) -> Option<Atom>,
    ) -> Atom {
        let dot = |a: &Atom, b: &Atom| -> Option<Atom> {
            Some(function!(
                SPENSO_TAG.dot,
                vector(a.as_view())?,
                vector(b.as_view())?
            ))
        };
        match view {
            AtomView::Add(sum) => {
                let terms = sum
                    .iter()
                    .map(|t| close(t, is_port, vector))
                    .collect::<Vec<_>>();
                Atom::add_many(terms.iter())
            }
            AtomView::Pow(p) => {
                let (base, exponent) = p.get_base_exp();
                if let Some((j, _)) = external(base, is_port)
                    && i64::try_from(exponent) == Ok(2)
                    && let Some(d) = dot(&j, &j)
                {
                    return d;
                }
                view.to_owned()
            }
            AtomView::Mul(product) => {
                let mut rest = Vec::new();
                let mut open: Vec<(Atom, Atom)> = Vec::new();
                let mut closed = Vec::new();
                for factor in product.iter() {
                    let factor = close(factor, is_port, vector);
                    match external(factor.as_view(), is_port) {
                        Some((j, index)) => {
                            if let Some(i) = open.iter().position(|(_, x)| *x == index) {
                                let (other, _) = open.remove(i);
                                match dot(&other, &j) {
                                    Some(d) => closed.push(d),
                                    None => {
                                        rest.push(function!(S.p, other, index.clone()));
                                        rest.push(factor);
                                    }
                                }
                            } else {
                                open.push((j, index));
                            }
                        }
                        None => rest.push(factor),
                    }
                }
                for (j, index) in open {
                    rest.push(function!(S.p, j, index));
                }
                Atom::mul_many(rest.iter().chain(closed.iter()))
            }
            other => other.to_owned(),
        }
    }
    close(value.as_view(), is_port, vector)
}
