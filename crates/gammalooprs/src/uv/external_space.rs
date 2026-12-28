//! The space of the TRUE external objects of a BMHV forest ([`ExternalSpace`], the setting
//! [`crate::uv::BmhvSchemeSettings::external_space`]; the spellings are FeynKit's,
//! [`feynkit_renorm::direct::ExternalSpace`]).
//!
//! With [`ExternalSpace::FourDimensional`] the keys of a graph are `P_ext` of its full keys: every term that holds a
//! hatted external object (the hatted part of a true external momentum, of an open Lorentz index of an external leg)
//! is zero. It is meant for an order whose hatted external dependence nothing reads: the ghost-number-one classes of
//! the last order of a calculation (their reader reads the projected constants `(0,0)`); a ghost-zero class keeps the
//! full space (`PhysicalOnlyOnGhostZero` in the reader, [`refuse_on_ghost_zero`] in the engine). The
//! records name the space (`external_space`, written only when it is `four_dimensional`), so a reader that needs the
//! hatted dependence refuses them.
//!
//! How:
//!
//! 1. from the Feynman rules on, every HATTED occurrence of a true external momentum or of an open external index is
//!    zero ([`ExternalProjector::apply`]: in the Feynman rules and at the start of every forest node's integration,
//!    after the node's routing and Taylor step); the full occurrences stay full;
//! 2. on the keys, `P_ext` drops the terms in which the hatted part of a full external object survives
//!    ([`ExternalProjector::project_keys`]): `phat(i, ..)`, `qhat(e, ..)` of a true external edge `e` (element values
//!    write a subgraph's external momenta as edge momenta), `ghat`/`PiHat`/a hatted slot on an open external index.
//!
//! Both steps are exact: the result is a polynomial in the external momenta and linear in the external slots, which
//! are parameters of every loop integration and every forest subtraction; with `p = pbar + phat` the value is
//! `f(p, phat_explicit)` and `P_ext f = f(pbar, 0)` whether the explicit hatted part is set to zero early or late.
//!
//! What is external is decided on the WHOLE graph, never on a forest node:
//!
//! - a true external momentum is `P(i, ..)` (`GS.external_mom`), or `Q(e, ..)` (`GS.emr_mom`) with `e` an unpaired
//!   edge of the graph;
//! - an open external index is a Minkowski slot whose label is `hedge(h, ..)` (`GS.hedgeaind`) with `h` the half-edge
//!   of an unpaired edge.
//!
//! A momentum of a parent's loop that flows into a forest node is the momentum of a PAIRED edge (a chord or a line of
//! the node's crown) or a loop momentum `K`; neither is in these sets, so the projection cannot reach it (the tests
//! below plant both). An element's own open slots on internal half-edges are likewise never touched.

use std::collections::BTreeSet;

use idenso::dirac::BMHV;
use linnet::half_edge::involution::HedgePair;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{BaseRepName, Minkowski},
};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use crate::{graph::Graph, utils::GS};

/// The space of the true external momenta and of the open Lorentz indices of the external legs (the setting; the
/// record's spelling is [`Self::space`]'s).
#[derive(
    Debug,
    Clone,
    Copy,
    Default,
    PartialEq,
    Eq,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
    JsonSchema,
)]
#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object, eq, eq_int))]
#[serde(rename_all = "snake_case")]
pub enum ExternalSpace {
    /// Full `d`-dimensional external momenta and indices (the default).
    #[default]
    DDimensional,
    /// Four-dimensional external momenta and indices: `P_ext` of the full result. Only for the ghost-number-one
    /// classes of an order whose hatted external dependence nothing reads.
    FourDimensional,
}

impl ExternalSpace {
    /// FeynKit's space (the one spelling table of the two names).
    #[must_use]
    pub fn space(self) -> feynkit_renorm::direct::ExternalSpace {
        match self {
            Self::DDimensional => feynkit_renorm::direct::ExternalSpace::DDimensional,
            Self::FourDimensional => feynkit_renorm::direct::ExternalSpace::FourDimensional,
        }
    }

    /// The name written in records and traces (FeynKit's spelling).
    #[must_use]
    pub fn name(self) -> &'static str {
        self.space().as_str()
    }

    /// True for the default (not written in settings or records).
    #[must_use]
    pub fn is_default(&self) -> bool {
        *self == Self::DDimensional
    }
}

/// Under the direct method the four-dimensional space is for ghost-number-one graphs only (a ghost-zero class's poles
/// make `deltaS`, which needs the full space: the reader's `PhysicalOnlyOnGhostZero`, refused here at the source).
///
/// # Errors
///
/// `four_dimensional` on a graph of ghost number zero under the direct method.
pub fn refuse_on_ghost_zero(space: ExternalSpace, direct: bool, ghost_number: u8) -> eyre::Result<()> {
    if direct && space == ExternalSpace::FourDimensional && ghost_number == 0 {
        return Err(eyre::eyre!(
            "PhysicalOnlyOnGhostZero: external_space four_dimensional on a graph of ghost number zero under the \
             direct method (its poles make deltaS and need the full space; refused)"
        ));
    }
    Ok(())
}

/// What a Minkowski dimension is.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Dim {
    Full,
    Bar,
    Hat,
    Other,
}

/// How a term of a key in building blocks relates to `P_ext`.
#[derive(Debug, Clone, PartialEq, Eq)]
enum TermKind {
    /// No hatted external object: kept by `P_ext`.
    Kept,
    /// A hatted external momentum (`phat`, `qhat(e_ext)`, `P(i, mink(dh, ..))`, `Q(e_ext, mink(dh, ..))`): dropped.
    HattedMomentum,
    /// A hatted open external index (`ghat`, `PiHat` or a hatted slot on it): dropped.
    HattedIndex,
    /// A full external object that is not a building block: `P_ext` is not defined on it (refused).
    Uncovered(String),
}

/// Test build only: the name of the condition under which a term with a hatted external object may be dropped.
pub(crate) const HATTED: &str = "condition 2, a hatted external object only as a factor or in a linear argument that is zero with it";

/// Test build only: how often a hatted external object that holds another one was seen (each look counts).
pub(crate) const INSIDE: &str = "condition 2, a hatted external object inside another one";

/// Keys `(r, k)` of a BMHV forest.
pub type Keys = std::collections::BTreeMap<(u32, u32), Atom>;

/// The projector of one RECORD's true external objects, its legs' edge and half-edge ids (a record's `legs`: every
/// external edge of the graph, the basis's `ext_edges`), under the BMHV scheme of `settings` against `model`: `P_ext`
/// of a full run's keys outside the engine (`gammaloop-compare-records external-space`).
///
/// # Errors
///
/// The scheme does not resolve against the model, or it is not BMHV.
pub fn projector_of_legs(
    settings: &crate::uv::UVgenerationSettings,
    model: &crate::model::Model,
    edges: BTreeSet<i64>,
    hedges: BTreeSet<i64>,
) -> eyre::Result<ExternalProjector> {
    let ctx = crate::uv::lorentz::LorentzCtx::new(settings, model).map_err(|e| eyre::eyre!("{e}"))?;
    ctx.projector_of(edges, hedges)
        .ok_or_else(|| eyre::eyre!("P_ext is a projection of the BMHV scheme; the settings select the conventional one"))
}

/// The hatted occurrences of one graph's true external objects set to zero, and `P_ext` on its keys (see the module).
#[derive(Debug, Clone)]
pub struct ExternalProjector {
    edges: BTreeSet<i64>,
    hedges: BTreeSet<i64>,
    full: Vec<Atom>,
    hat: Atom,
}

impl ExternalProjector {
    /// The projector of `graph`'s unpaired edges and half-edges; `full` are the symbols of the full dimension (the
    /// model's and GammaLoop's), `hat` the hatted dimension.
    #[must_use]
    pub fn of_graph(graph: &Graph, full: &[Symbol], hat: Symbol) -> Self {
        let mut edges = BTreeSet::new();
        let mut hedges = BTreeSet::new();
        for (pair, edge, _) in graph.underlying.iter_edges() {
            if let HedgePair::Unpaired { hedge, .. } = pair {
                edges.insert(usize::from(edge) as i64);
                hedges.insert(hedge.0 as i64);
            }
        }
        Self::new(edges, hedges, full, hat)
    }

    /// A projector of the given external edge ids and half-edge ids.
    #[must_use]
    pub fn new(edges: BTreeSet<i64>, hedges: BTreeSet<i64>, full: &[Symbol], hat: Symbol) -> Self {
        Self {
            edges,
            hedges,
            full: full.iter().map(|s| Atom::var(*s)).collect(),
            hat: Atom::var(hat),
        }
    }

    fn dim(&self, d: AtomView<'_>) -> Dim {
        if d == self.hat.as_view() {
            Dim::Hat
        } else if self.full.iter().any(|f| f.as_view() == d) {
            Dim::Full
        } else if d == Atom::num(4).as_view() {
            Dim::Bar
        } else {
            Dim::Other
        }
    }

    /// `(dimension, label)` of a Minkowski slot `mink(D, L)` / `mink(D)`.
    fn slot<'a>(&self, v: AtomView<'a>) -> Option<(Dim, Option<AtomView<'a>>)> {
        if let AtomView::Fun(s) = v
            && s.get_symbol() == Minkowski::selfless_symbol()
            && (s.get_nargs() == 1 || s.get_nargs() == 2)
        {
            let label = (s.get_nargs() == 2).then(|| s.get(1));
            return Some((self.dim(s.get(0)), label));
        }
        None
    }

    fn is_external_label(&self, label: AtomView<'_>) -> bool {
        if let AtomView::Fun(f) = label
            && f.get_symbol() == GS.hedgeaind
            && f.get_nargs() >= 1
            && let Ok(h) = f.get(0).to_canonical_string().parse::<i64>()
        {
            return self.hedges.contains(&h);
        }
        false
    }

    fn is_external_edge(&self, e: AtomView<'_>) -> bool {
        e.to_canonical_string().parse::<i64>().is_ok_and(|e| self.edges.contains(&e))
    }

    /// `Q(e, .., slot)` with `e` an external edge, or `P(i, .., slot)`: the dimension of its slot (`None` without a
    /// Minkowski slot).
    fn external_momentum(&self, v: AtomView<'_>) -> Option<Option<Dim>> {
        if let AtomView::Fun(f) = v
            && f.get_nargs() >= 1
            && ((f.get_symbol() == GS.emr_mom && self.is_external_edge(f.get(0))) || f.get_symbol() == GS.external_mom)
        {
            return Some(f.iter().last().and_then(|last| self.slot(last)).map(|(d, _)| d));
        }
        None
    }

    /// A product of Dirac matrices (chain, trace and the projectors over their factors): zero when one factor is zero.
    fn is_chain_like(head: Symbol) -> bool {
        head == SPENSO_TAG.chain
            || head == SPENSO_TAG.trace
            || matches!(head.get_name(), "spenso::cyclic" | "spenso::sym" | "spenso::antisym")
    }

    /// `value` with every hatted occurrence of a true external momentum (compact or with an index: a component, a
    /// slashed vector, an argument of a scalar product) and of an open external index (a factor with the slot
    /// `mink(dh, hedge(h_ext, ..))`, an embedding `PiHat` on it) zero, as is `PiHat` of a true external momentum; the
    /// zeros are carried through linear heads (a scalar product, a gamma matrix) and through products of Dirac
    /// matrices. Full and barred occurrences, every loop momentum and every momentum of a paired edge are left as they
    /// are, and `den(..)` is not entered (its momenta reach a numerator only through the Taylor step, after which the
    /// node's hook sees them).
    ///
    /// # Errors
    ///
    /// An external object of a dimension that is neither full, barred nor hatted.
    pub fn apply(&self, value: &Atom) -> eyre::Result<Atom> {
        idenso::watch::hold(HATTED, self.holds_hatted(value.as_view(), false).map(|_| ()));
        let minkowski = Minkowski::selfless_symbol();
        let mut refusal: Option<String> = None;
        let out = value.replace_map(|view, _, out| {
            let AtomView::Fun(f) = view else {
                return;
            };
            let head = f.get_symbol();
            if head == GS.den {
                **out = view.to_owned();
                return;
            }
            if head == minkowski || head == GS.hedgeaind {
                return;
            }
            match self.external_momentum(view) {
                Some(Some(Dim::Hat)) => {
                    **out = Atom::Zero;
                    return;
                }
                Some(Some(Dim::Other)) => {
                    refusal.get_or_insert_with(|| format!("an external momentum of unknown dimension: {view}"));
                    return;
                }
                Some(_) => {
                    **out = view.to_owned();
                    return;
                }
                None => {}
            }
            // PiHat of a true external momentum or on an open external index
            if head == BMHV.hat
                && f.iter().any(|a| {
                    self.external_momentum(a).is_some()
                        || self.slot(a).is_some_and(|(_, l)| l.is_some_and(|l| self.is_external_label(l)))
                })
            {
                **out = Atom::Zero;
                return;
            }
            // a hatted slot on an open external index
            for a in f.iter() {
                if let Some((dim, Some(label))) = self.slot(a)
                    && self.is_external_label(label)
                {
                    match dim {
                        Dim::Hat => {
                            **out = Atom::Zero;
                            return;
                        }
                        Dim::Other => {
                            refusal.get_or_insert_with(|| format!("an external index of unknown dimension: {view}"));
                        }
                        _ => {}
                    }
                }
            }
        });
        // a zero argument of a linear head or a zero factor of a product of Dirac matrices makes it zero (to the
        // fixed point)
        let mut out = out;
        loop {
            let next = out.replace_map(|view, _, o| {
                if let AtomView::Fun(f) = view
                    && f.get_symbol() != GS.den
                    && Self::carries_a_zero(f.get_symbol())
                    && f.iter().any(|a| a.is_zero())
                {
                    **o = Atom::Zero;
                }
            });
            if next == out {
                break;
            }
            out = next;
        }
        match refusal {
            Some(reason) => Err(eyre::eyre!("four-dimensional external space: refused {reason}")),
            None => Ok(out),
        }
    }

    /// Whether `view` itself is an object that is zero when the hatted external objects are zero.
    fn is_hatted_object(&self, view: AtomView<'_>) -> bool {
        let AtomView::Fun(f) = view else {
            return false;
        };
        let head = f.get_symbol();
        if head == Minkowski::selfless_symbol() || head == GS.hedgeaind {
            return false;
        }
        // (by name: to ask for the symbol would register it, and the order in which symbols are registered decides the
        // form in which a result is written)
        let block = |name: &str| head.get_name() == name;
        if block("gammalooprs::phat") {
            return true;
        }
        let slots: Vec<(Dim, Option<AtomView<'_>>)> = f.iter().filter_map(|a| self.slot(a)).collect();
        if self.external_momentum(view).is_some() {
            return slots.iter().any(|(d, _)| *d == Dim::Hat);
        }
        let hatted_head = head == BMHV.hat || block("gammalooprs::ghat");
        let hatted_edge = block("gammalooprs::qhat");
        (hatted_edge && f.get_nargs() >= 1 && self.is_external_edge(f.get(0)))
            || (head == BMHV.hat && f.iter().any(|a| self.external_momentum(a).is_some()))
            || slots.iter().any(|(d, l)| {
                l.is_some_and(|l| self.is_external_label(l)) && (hatted_head || hatted_edge || *d == Dim::Hat)
            })
    }

    /// Whether [`Self::apply`] makes an object with this head zero when one of its arguments is.
    fn carries_a_zero(head: Symbol) -> bool {
        head.is_linear() || Self::is_chain_like(head)
    }

    /// Whether a tensor head takes its arguments linearly.
    fn takes_linearly(head: Symbol) -> bool {
        Self::carries_a_zero(head) || head.has_tag(&SPENSO_TAG.tensor) || head == SPENSO_TAG.dot
    }

    /// Condition 2: whether `view` holds a hatted external object, also inside another one; refused when one stands in
    /// a denominator, below an exponent that is no positive integer or in a function that is not linear, unless this
    /// function is itself a hatted external object (it is zero whatever its other arguments are). Unless the whole term
    /// is `dropped`, an argument that is zero with the hatted objects is refused too in a head through which
    /// [`Self::apply`] does not carry a zero.
    fn holds_hatted(&self, view: AtomView<'_>, dropped: bool) -> Result<bool, String> {
        match view {
            AtomView::Num(_) | AtomView::Var(_) => Ok(false),
            AtomView::Add(sum) => sum.iter().try_fold(false, |held, t| Ok(self.holds_hatted(t, dropped)? | held)),
            AtomView::Mul(product) => product.iter().try_fold(false, |held, t| Ok(self.holds_hatted(t, dropped)? | held)),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let held = self.holds_hatted(base, dropped)?;
                if self.holds_hatted(exponent, dropped)? || (held && !i64::try_from(exponent).is_ok_and(|n| n > 0)) {
                    return Err(view.to_canonical_string());
                }
                Ok(held)
            }
            AtomView::Fun(f) => {
                let held =
                    f.iter().try_fold(false, |held, t| Ok::<_, String>(self.holds_hatted(t, dropped)? | held))?;
                if self.is_hatted_object(view) {
                    if held {
                        idenso::watch::counter(INSIDE).fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    }
                    return Ok(true);
                }
                let head = f.get_symbol();
                let whole = || f.iter().any(|t| self.is_zero_with_hatted(t));
                if held && !Self::carries_a_zero(head) && (!Self::takes_linearly(head) || (!dropped && whole())) {
                    return Err(view.to_canonical_string());
                }
                Ok(held)
            }
        }
    }

    /// Condition 2 where the keys are projected: the whole term is zero when the hatted external objects are zero (a
    /// sum inside an argument only when each of its summands is).
    fn vanishes_with_hatted(&self, term: AtomView<'_>) -> Result<(), String> {
        self.holds_hatted(term, true)?;
        if self.is_zero_with_hatted(term) { Ok(()) } else { Err(term.to_canonical_string()) }
    }

    fn is_zero_with_hatted(&self, view: AtomView<'_>) -> bool {
        match view {
            AtomView::Num(_) | AtomView::Var(_) => false,
            AtomView::Add(sum) => sum.iter().all(|t| self.is_zero_with_hatted(t)),
            AtomView::Mul(product) => product.iter().any(|t| self.is_zero_with_hatted(t)),
            AtomView::Pow(power) => self.is_zero_with_hatted(power.get_base_exp().0),
            AtomView::Fun(f) => self.is_hatted_object(view) || f.iter().any(|t| self.is_zero_with_hatted(t)),
        }
    }

    fn term_kind(&self, term: AtomView<'_>) -> TermKind {
        let minkowski = Minkowski::selfless_symbol();
        // The heads whose FULL slot on an open external index is its barred slot: the barred blocks, and the
        // Levi-Civita tensor, which under BMHV has no hatted components (`epsilon^{mu_hat ..} = 0`), so that `P_ext`
        // of a full external slot of it is the identity.
        let written = [
            crate::uv::blocks::pbar_symbol(),
            crate::uv::blocks::qbar_symbol(),
            crate::uv::blocks::gbar_symbol(),
            BMHV.bar,
            crate::uv::blocks::levi_civita_symbol(),
        ];
        let mut kind = TermKind::Kept;
        term.visitor(&mut |part| {
            if kind != TermKind::Kept {
                return false;
            }
            let AtomView::Fun(f) = part else {
                return true;
            };
            let head = f.get_symbol();
            if head == crate::uv::blocks::phat_symbol()
                || (head == crate::uv::blocks::qhat_symbol() && f.get_nargs() >= 1 && self.is_external_edge(f.get(0)))
            {
                kind = TermKind::HattedMomentum;
                return false;
            }
            if head == minkowski {
                return false;
            }
            let slots: Vec<(Dim, Option<AtomView<'_>>)> = f.iter().filter_map(|a| self.slot(a)).collect();
            // a true external momentum: hatted in any slot dropped, full not written as a block refused
            if self.external_momentum(part).is_some() {
                if slots.iter().any(|(d, _)| *d == Dim::Hat) {
                    kind = TermKind::HattedMomentum;
                } else if slots.iter().any(|(d, _)| *d == Dim::Full) {
                    kind = TermKind::Uncovered(format!("{part}"));
                }
                return false;
            }
            let open: Vec<&(Dim, Option<AtomView<'_>>)> = slots
                .iter()
                .filter(|(_, l)| l.is_some_and(|l| self.is_external_label(l)))
                .collect();
            if open.is_empty() {
                return true;
            }
            // `qhat(e, mu_ext)` of an internal edge holds `PiHat` on the open external index: zero as well
            if head == crate::uv::blocks::ghat_symbol()
                || head == crate::uv::blocks::qhat_symbol()
                || head == BMHV.hat
                || open.iter().any(|(d, _)| *d == Dim::Hat)
            {
                kind = TermKind::HattedIndex;
                return false;
            }
            if !written.contains(&head) && open.iter().any(|(d, _)| *d == Dim::Full) {
                kind = TermKind::Uncovered(format!("{part}"));
                return false;
            }
            true
        });
        kind
    }

    /// `P_ext` of one key value in building blocks: every term that holds a hatted external object dropped (see the
    /// module); returns `(value, terms with a hatted external momentum, terms with a hatted open external index
    /// only)`.
    ///
    /// # Errors
    ///
    /// A term with a full external object that is not a building block (a full open external slot outside
    /// `pbar`/`qbar`/`gbar`/`PiBar`/`levi_civita`, a full external momentum): `P_ext` is not defined on it.
    pub fn project_value_parts(&self, value: &Atom) -> eyre::Result<(Atom, usize, usize)> {
        let expanded = value.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            v if v.is_zero() => vec![],
            v => vec![v],
        };
        let mut kept = Vec::with_capacity(terms.len());
        let (mut momentum, mut index) = (0, 0);
        for term in terms {
            match self.term_kind(term) {
                TermKind::Kept => kept.push(term.to_owned()),
                kind @ (TermKind::HattedMomentum | TermKind::HattedIndex) => {
                    idenso::watch::hold(HATTED, self.vanishes_with_hatted(term));
                    if kind == TermKind::HattedMomentum {
                        momentum += 1;
                    } else {
                        index += 1;
                    }
                }
                TermKind::Uncovered(what) => {
                    return Err(eyre::eyre!(
                        "P_ext is not defined on a full external object that is not a building block: {what}"
                    ));
                }
            }
        }
        Ok((Atom::add_many(kept), momentum, index))
    }

    /// `P_ext` of keys (per key; keys that become zero removed). Returns the keys and the number of dropped terms.
    ///
    /// # Errors
    ///
    /// As [`Self::project_value_parts`], naming the key.
    pub fn project_keys(&self, keys: &Keys) -> eyre::Result<(Keys, usize)> {
        let mut out = Keys::new();
        let mut dropped = 0;
        for (key, value) in keys {
            let (projected, momentum, index) = self
                .project_value_parts(value)
                .map_err(|e| eyre::eyre!("key (r {}, k {}): {e}", key.0, key.1))?;
            dropped += momentum + index;
            if !projected.is_zero() {
                out.insert(*key, projected);
            }
        }
        Ok((out, dropped))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use spenso::structure::representation::RepName;
    use symbolica::function;

    fn hat() -> Symbol {
        symbolica::symbol!("UFO::dh")
    }
    fn full() -> Symbol {
        symbolica::symbol!("UFO::d")
    }
    fn projector() -> ExternalProjector {
        // external edges 0, 1; external half-edges 0, 1
        ExternalProjector::new(BTreeSet::from([0, 1]), BTreeSet::from([0, 1]), &[full(), GS.dim], hat())
    }
    fn mink(d: Atom, label: Atom) -> Atom {
        Minkowski {}.to_symbolic([d, label])
    }
    fn compact(d: Atom) -> Atom {
        Minkowski {}.to_symbolic([d])
    }
    fn hedge(h: i64) -> Atom {
        function!(GS.hedgeaind, h, 1)
    }
    fn label(n: i64) -> Atom {
        function!(GS.uvaind, 3, n)
    }
    fn h() -> Atom {
        Atom::var(hat())
    }
    fn d() -> Atom {
        Atom::var(GS.dim)
    }

    /// The setting's names are FeynKit's (one spelling table), and the default is not written.
    #[test]
    fn the_names_are_feynkits() {
        use feynkit_renorm::direct::{D_DIMENSIONAL, FOUR_DIMENSIONAL};
        assert_eq!(ExternalSpace::DDimensional.name(), D_DIMENSIONAL);
        assert_eq!(ExternalSpace::FourDimensional.name(), FOUR_DIMENSIONAL);
        for space in [ExternalSpace::DDimensional, ExternalSpace::FourDimensional] {
            assert_eq!(serde_json::to_value(space).unwrap(), serde_json::json!(space.name()));
        }
        assert!(ExternalSpace::default().is_default());
        assert!(refuse_on_ghost_zero(ExternalSpace::FourDimensional, true, 0).is_err());
        assert!(refuse_on_ghost_zero(ExternalSpace::FourDimensional, true, 1).is_ok());
        assert!(refuse_on_ghost_zero(ExternalSpace::FourDimensional, false, 0).is_ok());
        assert!(refuse_on_ghost_zero(ExternalSpace::DDimensional, true, 0).is_ok());
    }

    #[test]
    fn hatted_external_momentum_is_zero_full_and_barred_stay() {
        let p = projector();
        let hatted = function!(GS.emr_mom, 0, mink(h(), label(1))) * function!(GS.emr_mom, 5, mink(h(), label(1)));
        assert!(p.apply(&hatted).unwrap().is_zero());
        let full_q = function!(GS.emr_mom, 1, mink(Atom::var(full()), label(2)));
        assert_eq!(p.apply(&full_q).unwrap(), full_q);
        let bar_q = function!(GS.emr_mom, 1, mink(Atom::num(4), label(2)));
        assert_eq!(p.apply(&bar_q).unwrap(), bar_q);
        // compact squares and scalar products
        let square = function!(GS.emr_mom, 1, compact(h())).pow(Atom::num(2));
        assert!(p.apply(&square).unwrap().is_zero());
        let dot = function!(SPENSO_TAG.dot, function!(GS.emr_mom, 0, compact(h())), function!(GS.loop_mom, 1, compact(h())));
        assert!(p.apply(&dot).unwrap().is_zero());
        let full_dot = function!(SPENSO_TAG.dot, function!(GS.emr_mom, 0, compact(d())), function!(GS.loop_mom, 1, compact(d())));
        assert_eq!(p.apply(&full_dot).unwrap(), full_dot);
        // P(i) is a true external momentum whatever its index
        let p_hat = function!(GS.external_mom, 3, compact(h()));
        assert!(p.apply(&p_hat).unwrap().is_zero());
    }

    /// Condition 2 (test build): a hatted external object in a denominator, below a negative exponent, in a function that
    /// is not linear or beside a surviving vector in one argument is refused by name; as a factor it is not.
    #[test]
    fn condition_two_names_a_hatted_object_out_of_place() {
        let p = projector();
        let phat = function!(GS.external_mom, 1, compact(h()));
        let pbar = function!(GS.external_mom, 1, compact(Atom::num(4)));
        let pihat = |v: &Atom| function!(BMHV.hat, v, mink(d(), label(3)));
        let norm = function!(SPENSO_TAG.dot, &phat, &phat);
        let by_apply = |a: &Atom| p.holds_hatted(a.as_view(), false);
        for good in [&norm * 3, norm.clone().pow(Atom::num(2)), pihat(&phat)] {
            assert_eq!(by_apply(&good), Ok(true), "{good}");
            assert!(p.apply(&good).unwrap().is_zero(), "{good}");
            assert_eq!(p.vanishes_with_hatted(good.as_view()), Ok(()), "{good}");
        }
        assert_eq!(by_apply(&function!(GS.den, 1, &pbar)), Ok(false));
        // a sum of hatted vectors in PiHat: zero, and dropped with its term; `apply` would leave PiHat(0, ..)
        let sum = pihat(&(&phat + function!(GS.external_mom, 2, compact(h()))));
        assert!(by_apply(&sum).is_err());
        assert_eq!(p.vanishes_with_hatted(sum.as_view()), Ok(()));
        // inside a hatted object: seen and counted; refused in a denominator there too
        let seen = || idenso::watch::counter(INSIDE).load(std::sync::atomic::Ordering::Relaxed);
        let before = seen();
        assert_eq!(by_apply(&pihat(&phat)), Ok(true));
        assert!(seen() > before);
        let on_leg = |v: &Atom| function!(BMHV.hat, v, mink(h(), hedge(1)));
        assert_eq!(by_apply(&on_leg(&pbar)), Ok(true));
        let below = on_leg(&(&pbar * norm.clone().pow(Atom::num(-1))));
        assert!(by_apply(&below).is_err());
        assert!(p.vanishes_with_hatted(below.as_view()).is_err());
        for bad in [
            norm.clone().pow(Atom::num(-1)),
            function!(GS.den, 1, &norm),
            function!(symbolica::symbol!("watch_not_linear"), &norm),
        ] {
            assert!(by_apply(&bad).is_err(), "{bad}");
            assert!(p.vanishes_with_hatted(bad.as_view()).is_err(), "{bad}");
        }
        let mixed = function!(BMHV.bar, &phat + &pbar, mink(d(), label(3)));
        assert_eq!(by_apply(&mixed), Ok(true));
        assert_eq!(p.apply(&mixed).unwrap(), function!(BMHV.bar, &pbar, mink(d(), label(3))));
        assert_eq!(p.holds_hatted(mixed.as_view(), true), Ok(true));
        assert!(p.vanishes_with_hatted(mixed.as_view()).is_err());
        assert!(p.vanishes_with_hatted(pbar.as_view()).is_err());
    }

    /// A parent's loop momentum entering a node is a paired edge's momentum or `K`: never touched.
    #[test]
    fn loop_momenta_and_paired_edges_are_never_touched() {
        let p = projector();
        let value = function!(GS.emr_mom, 5, mink(Atom::var(full()), label(1)))
            * function!(GS.emr_mom, 5, mink(h(), label(2)))
            * function!(GS.loop_mom, 0, mink(h(), label(2)))
            * function!(SPENSO_TAG.dot, function!(GS.emr_mom, 7, compact(h())), function!(GS.loop_mom, 1, compact(h())))
            * function!(GS.emr_mom, 7, compact(h())).pow(Atom::num(2));
        assert_eq!(p.apply(&value).unwrap(), value);
    }

    /// A child's result in its parent, routed: a chord plus a true external momentum. The external hatted part is
    /// zero, the chord's hatted part stays, in every head.
    #[test]
    fn routed_child_momentum_keeps_its_loop_part() {
        let p = projector();
        let routed = |dim: Atom| function!(GS.emr_mom, 7, compact(dim.clone())) - function!(GS.emr_mom, 0, compact(dim));
        let dot = function!(SPENSO_TAG.dot, routed(h()), function!(GS.loop_mom, 1, compact(h())));
        let expected = function!(SPENSO_TAG.dot, function!(GS.emr_mom, 7, compact(h())), function!(GS.loop_mom, 1, compact(h())));
        assert_eq!((p.apply(&dot).unwrap() - expected).expand(), Atom::Zero);
        let x = label(9);
        let slotted = (function!(GS.emr_mom, 7, mink(h(), x.clone())) - function!(GS.emr_mom, 0, mink(h(), x.clone())))
            * function!(GS.loop_mom, 1, mink(h(), x.clone()));
        let kept = function!(GS.emr_mom, 7, mink(h(), x.clone())) * function!(GS.loop_mom, 1, mink(h(), x.clone()));
        assert_eq!((p.apply(&slotted).unwrap() - kept).expand(), Atom::Zero);
        let gamma = idenso::dirac::AGS.gamma;
        let (i, o) = (Atom::var(symbolica::symbol!("spenso::in")), Atom::var(symbolica::symbol!("spenso::out")));
        let slash = function!(gamma, &i, &o, routed(h()));
        assert_eq!(
            (p.apply(&slash).unwrap() - function!(gamma, &i, &o, function!(GS.emr_mom, 7, compact(h())))).expand(),
            Atom::Zero
        );
        let chord = function!(GS.emr_mom, 7, mink(Atom::num(4), label(1))) * function!(GS.emr_mom, 7, mink(d(), label(2)));
        assert_eq!(p.apply(&chord).unwrap(), chord);
    }

    /// A hatted slashed external momentum makes a trace zero; a full one stays.
    #[test]
    fn slashed_external_momentum_in_a_trace() {
        let p = projector();
        let gamma = idenso::dirac::AGS.gamma;
        let (i, o) = (Atom::var(symbolica::symbol!("spenso::in")), Atom::var(symbolica::symbol!("spenso::out")));
        let slash = |e: i64, dim: Atom| function!(gamma, &i, &o, function!(GS.emr_mom, e, compact(dim)));
        let cyclic = |a: Atom, b: Atom| function!(symbolica::symbol!("spenso::cyclic"), a, b);
        let full = cyclic(slash(0, d()), slash(7, d()));
        assert_eq!(p.apply(&full).unwrap(), full);
        let rep = Atom::var(symbolica::symbol!("rep"));
        let hatted = function!(SPENSO_TAG.trace, &rep, cyclic(slash(1, h()), slash(7, h())));
        assert!(p.apply(&hatted).unwrap().is_zero());
        let chord = cyclic(slash(7, h()), slash(5, d()));
        assert_eq!(p.apply(&chord).unwrap(), chord);
    }

    #[test]
    fn open_external_index_full_stays_hatted_vanishes() {
        let p = projector();
        let v = function!(GS.emr_mom, 5, mink(Atom::var(full()), hedge(0)));
        assert_eq!(p.apply(&v).unwrap(), v);
        let hv = function!(GS.emr_mom, 5, mink(h(), hedge(0)));
        assert!(p.apply(&hv).unwrap().is_zero());
        // an internal half-edge's label (hedge 3) is untouched
        let internal = function!(GS.emr_mom, 5, mink(h(), hedge(3)));
        assert_eq!(p.apply(&internal).unwrap(), internal);
        let gamma = idenso::dirac::AGS.gamma;
        let bis = |n: i64| function!(symbolica::symbol!("spenso::bis"), 4, label(n));
        assert!(p.apply(&function!(gamma, bis(1), bis(2), mink(h(), hedge(1)))).unwrap().is_zero());
        let pihat = function!(BMHV.hat, mink(Atom::var(full()), hedge(1)), mink(h(), label(3)));
        assert!(p.apply(&pihat).unwrap().is_zero());
        let pibar = function!(BMHV.bar, mink(Atom::var(full()), hedge(1)), mink(Atom::num(4), label(3)));
        assert_eq!(p.apply(&pibar).unwrap(), pibar);
        let q1 = function!(GS.emr_mom, 1, compact(d()));
        let q3 = function!(GS.emr_mom, 3, compact(d()));
        assert!(p.apply(&function!(BMHV.hat, &q3, &q1)).unwrap().is_zero());
        let bar = function!(BMHV.bar, &q3, &q1);
        assert_eq!(p.apply(&bar).unwrap(), bar);
    }

    #[test]
    fn p_ext_on_keys_drops_hatted_external_objects_only() {
        let p = projector();
        let mu = mink(Atom::var(GS.dim), hedge(0));
        let pbar = function!(crate::uv::blocks::pbar_symbol(), 0, &mu);
        let phat = function!(crate::uv::blocks::phat_symbol(), 0, &mu);
        let dot = |dim: Atom| {
            function!(
                SPENSO_TAG.dot,
                function!(GS.external_mom, 0, compact(dim.clone())),
                function!(GS.external_mom, 0, compact(dim))
            )
        };
        let a = symbolica::parse!("a");
        let value = &pbar * dot(h()) + &pbar * dot(Atom::num(4)) * &a + &phat * dot(Atom::num(4));
        let (projected, momentum, index) = p.project_value_parts(&value).unwrap();
        assert_eq!((momentum, index), (2, 0));
        assert_eq!((projected - &pbar * dot(Atom::num(4)) * &a).expand(), Atom::Zero);
        let ghat = function!(crate::uv::blocks::ghat_symbol(), &mu, mink(Atom::var(GS.dim), hedge(1)));
        let (_, momentum, index) = p.project_value_parts(&(&phat * dot(Atom::num(4)) + &ghat * dot(Atom::num(4)))).unwrap();
        assert_eq!((momentum, index), (1, 1));
        let gamma_full = function!(symbolica::symbol!("spenso::gamma"), &mu);
        assert!(p.project_value_parts(&gamma_full).is_err());
    }

    /// The key (0, 0) of a forest element of the form a record writes (the coefficients are made up): its Levi-Civita
    /// term cancels only in the graph's sum, so `P_ext` meets it on the element.
    const ELEMENT_KEY_0_0: &str = concat!(
        "(𝑖/1750)*UFO::{}::g_s^2*UFO::{}::gp^2*gammalooprs::{antisymmetric,spenso::tensor}::levi_civi",
        "ta(gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::ten",
        "sor-label:q}::Q(0,spenso::{spenso::representation,spenso::self_dual}::mink(4)),spenso::{spen",
        "so::representation,spenso::self_dual}::mink(gammalooprs::{}::dim,gammalooprs::{spenso::index",
        "}::hedge(0,1)),spenso::{spenso::representation,spenso::self_dual}::mink(gammalooprs::{}::dim",
        ",gammalooprs::{spenso::index}::hedge(8,1)),spenso::{spenso::representation,spenso::self_dual",
        "}::mink(gammalooprs::{}::dim,gammalooprs::{spenso::index}::hedge(9,1)))*𝜋^(-2)+-1/1750*UFO::",
        "{}::g_s^2*UFO::{}::gp^2*gammalooprs::{spenso::tensor}::gbar(spenso::{spenso::representation,",
        "spenso::self_dual}::mink(gammalooprs::{}::dim,gammalooprs::{spenso::index}::hedge(0,1)),spen",
        "so::{spenso::representation,spenso::self_dual}::mink(gammalooprs::{}::dim,gammalooprs::{spen",
        "so::index}::hedge(8,1)))*gammalooprs::{spenso::tensor}::qbar(0,spenso::{spenso::representati",
        "on,spenso::self_dual}::mink(gammalooprs::{}::dim,gammalooprs::{spenso::index}::hedge(9,1)))*",
        "𝜋^(-2)+-1/1750*UFO::{}::g_s^2*UFO::{}::gp^2*gammalooprs::{spenso::tensor}::gbar(spenso::{spe",
        "nso::representation,spenso::self_dual}::mink(gammalooprs::{}::dim,gammalooprs::{spenso::inde",
        "x}::hedge(8,1)),spenso::{spenso::representation,spenso::self_dual}::mink(gammalooprs::{}::di",
        "m,gammalooprs::{spenso::index}::hedge(9,1)))*gammalooprs::{spenso::tensor}::qbar(0,spenso::{",
        "spenso::representation,spenso::self_dual}::mink(gammalooprs::{}::dim,gammalooprs::{spenso::i",
        "ndex}::hedge(0,1)))*𝜋^(-2)+1/1750*UFO::{}::g_s^2*UFO::{}::gp^2*gammalooprs::{spenso::tensor}",
        "::gbar(spenso::{spenso::representation,spenso::self_dual}::mink(gammalooprs::{}::dim,gammalo",
        "oprs::{spenso::index}::hedge(0,1)),spenso::{spenso::representation,spenso::self_dual}::mink(",
        "gammalooprs::{}::dim,gammalooprs::{spenso::index}::hedge(9,1)))*gammalooprs::{spenso::tensor",
        "}::qbar(0,spenso::{spenso::representation,spenso::self_dual}::mink(gammalooprs::{}::dim,gamm",
        "alooprs::{spenso::index}::hedge(8,1)))*𝜋^(-2)",
    );

    /// The Levi-Civita tensor is purely four-dimensional under BMHV (`epsilon^{mu_hat ..} = 0`; its contraction with a
    /// hatted vector or metric vanishes): `P_ext` keeps it unchanged on FULL open external slots and gives zero as
    /// soon as one open external slot is hatted. The head is matched by symbol identity: a namesake and any other head
    /// with a full open external slot stay refused.
    #[test]
    fn p_ext_on_levi_civita_keeps_full_external_slots_drops_hatted_ones() {
        let p = projector();
        let eps = crate::uv::blocks::levi_civita_symbol();
        let lc = |s0: Atom, s1: Atom, s2: Atom, m: Atom| function!(eps, s0, s1, s2, m);
        let p0 = function!(GS.external_mom, 0, compact(Atom::num(4)));
        let x = symbolica::parse!("x");
        let full_slot = lc(mink(d(), hedge(1)), mink(d(), label(1)), mink(d(), label(2)), p0.clone()) * &x;
        let hatted_slot = lc(mink(h(), hedge(1)), mink(d(), label(1)), mink(d(), label(2)), p0.clone()) * &x;
        let mixed = lc(mink(d(), hedge(0)), mink(h(), hedge(1)), mink(d(), label(1)), p0.clone()) * &x;
        // an element's key and its one Levi-Civita term, before the cancellation in the graph's sum
        let element = symbolica::try_parse!(ELEMENT_KEY_0_0).unwrap();
        let with_eps: Vec<Atom> = match element.expand().as_view() {
            AtomView::Add(sum) => sum.iter().filter(|t| t.contains_symbol(eps)).map(|t| t.to_owned()).collect(),
            v => vec![v.to_owned()],
        };
        assert_eq!(with_eps.len(), 1, "the element's key holds one Levi-Civita term");
        let element_term = with_eps[0].clone();
        let namesake = function!(
            symbolica::symbol!("gammaloop_test::levi_civita"),
            mink(d(), hedge(0)),
            mink(d(), label(1)),
            mink(d(), label(2)),
            p0
        ) * &x;
        let gamma_full = function!(symbolica::symbol!("spenso::gamma"), mink(d(), hedge(0))) * &x;
        // (case, value, Some((P_ext of it, terms with a hatted external momentum, with a hatted external index)) or
        // None for a refusal)
        let table: Vec<(&str, Atom, Option<(Atom, usize, usize)>)> = vec![
            ("(a) a full open external slot: kept unchanged", full_slot.clone(), Some((full_slot.clone(), 0, 0))),
            ("(b) a hatted open external slot: zero", hatted_slot.clone(), Some((Atom::Zero, 0, 1))),
            ("(b') one full and one hatted open external slot: zero", mixed, Some((Atom::Zero, 0, 1))),
            ("(c) an element's term, before the sum: kept as is", element_term.clone(), Some((element_term.clone(), 0, 0))),
            ("(c') an element's whole key (0, 0): kept as is", element.clone(), Some((element, 0, 0))),
            (
                "(a) + (b) + (c): only (b) dropped",
                full_slot.clone() + hatted_slot + element_term.clone(),
                Some((full_slot.clone() + element_term, 0, 1)),
            ),
            ("a namesake head in another namespace: refused", namesake, None),
            ("another head with a full open external slot: refused", gamma_full + full_slot, None),
        ];
        for (case, value, expected) in table {
            match (p.project_value_parts(&value), expected) {
                (Ok((kept, momentum, index)), Some((want, m, i))) => {
                    assert_eq!((momentum, index), (m, i), "{case}");
                    assert_eq!((kept - want).expand(), Atom::Zero, "{case}");
                }
                (Err(_), None) => {}
                (Ok(got), None) => panic!("{case}: expected a refusal, got {}", got.0),
                (Err(e), Some(_)) => panic!("{case}: refused: {e}"),
            }
        }
    }

    /// Element values write a subgraph's external momenta as edge momenta: `qhat(e)` is dropped for a TRUE external
    /// edge only, and an element's own open slots on internal half-edges are kept.
    #[test]
    fn p_ext_on_element_values_drops_only_true_external_edges() {
        let p = projector();
        let nu = mink(Atom::var(GS.dim), hedge(7));
        let qhat = |e: i64| function!(crate::uv::blocks::qhat_symbol(), e, &nu);
        let qbar = |e: i64| function!(crate::uv::blocks::qbar_symbol(), e, &nu);
        let (projected, momentum, index) = p.project_value_parts(&(qhat(1) + qhat(5) + qbar(1))).unwrap();
        assert_eq!((momentum, index), (1, 0));
        assert_eq!((projected - qhat(5) - qbar(1)).expand(), Atom::Zero);
        let ghat_internal = function!(crate::uv::blocks::ghat_symbol(), &nu, mink(Atom::var(GS.dim), hedge(8)));
        let (kept, _, _) = p.project_value_parts(&ghat_internal).unwrap();
        assert_eq!(kept, ghat_internal);
        // a full slot on an internal half-edge is not an external object
        let gamma_internal = function!(symbolica::symbol!("spenso::gamma"), &nu);
        assert_eq!(p.project_value_parts(&gamma_internal).unwrap().0, gamma_internal);
        // the hatted part of an internal edge's momentum on an open EXTERNAL index holds PiHat on it: dropped
        let mu = mink(Atom::var(GS.dim), hedge(0));
        let (_, momentum, index) =
            p.project_value_parts(&function!(crate::uv::blocks::qhat_symbol(), 5, &mu)).unwrap();
        assert_eq!((momentum, index), (0, 1));
    }
}
