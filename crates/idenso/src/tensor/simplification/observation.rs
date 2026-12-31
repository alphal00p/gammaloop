//! Candidate facts retained by an immutable domain. The initial
//! inventory and regional observations come from the same syntactic traversal.

use super::super::SymbolicTensor;
use super::super::regions::RegionKey;
use crate::color::simplify;
use crate::dirac::{AGS, Larin};
use crate::representations::{Bispinor, COLOR_REPRESENTATIONS, ColorFundamental};
use crate::shorthands::chain;
#[cfg(debug_assertions)]
use crate::shorthands::schoonschip::DotNormalizer;
use crate::shorthands::schoonschip::SimplificationCandidates;
use crate::tensor::inference::InterfaceInference;
use ahash::{AHashMap, AHashSet, RandomState};
use spenso::shadowing;
use spenso::structure::partial::{
    PartialIndex, PartialSlot, PartialStructure, PartialStructureExt,
};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::{
        abstract_index::AbstractIndex,
        representation::{LibraryRep, RepName},
        slot::{IsAbstractSlot, SlotMatch, SlotMatcher},
    },
};
#[cfg(all(test, debug_assertions))]
use std::cell::Cell;
use std::hash::Hash;
use std::ops::Range;
use std::{
    collections::HashSet,
    sync::{Arc, LazyLock, OnceLock},
};
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

#[cfg(all(test, debug_assertions))]
thread_local! {
    static DEBUG_OBSERVATION_ACTIVE: Cell<bool> = const { Cell::new(false) };
    pub(crate) static DEBUG_CERTIFICATE_CHECKS: Cell<usize> = const { Cell::new(0) };
    pub(crate) static DEBUG_CANDIDATE_SCANS: Cell<usize> = const { Cell::new(0) };
    pub(crate) static DEBUG_CANDIDATE_VISITS: Cell<usize> = const { Cell::new(0) };
    pub(crate) static DEBUG_OBSERVED_NODES: Cell<usize> = const { Cell::new(0) };
}

/// Keep debug certificate verification distinct from production scan budgets,
/// including when a failed assertion unwinds through a test.
#[cfg(all(test, debug_assertions))]
#[derive(Debug)]
pub(crate) struct DebugObservation {
    previous: bool,
}

#[cfg(all(test, debug_assertions))]
impl DebugObservation {
    fn enter() -> Self {
        Self {
            previous: DEBUG_OBSERVATION_ACTIVE.with(|active| active.replace(true)),
        }
    }

    pub(crate) fn is_active() -> bool {
        DEBUG_OBSERVATION_ACTIVE.with(Cell::get)
    }
}

#[cfg(all(test, debug_assertions))]
impl Drop for DebugObservation {
    fn drop(&mut self) {
        DEBUG_OBSERVATION_ACTIVE.with(|active| active.set(self.previous));
    }
}

pub(crate) const HEAD_COUNT: usize = 27;
pub(crate) static DOMAIN_HEADS: LazyLock<[Symbol; HEAD_COUNT]> = LazyLock::new(|| {
    let [axial_current, pseudoscalar] = Larin::matrix_heads();
    [
        LibraryRep::from(Bispinor {}).symbol(),
        COLOR_REPRESENTATIONS[0].symbol(),
        COLOR_REPRESENTATIONS[1].symbol(),
        COLOR_REPRESENTATIONS[2].symbol(),
        *crate::epsilon::EPSILON_SYMBOL,
        SPENSO_TAG.chain,
        SPENSO_TAG.trace,
        SPENSO_TAG.bracket,
        AGS.gamma,
        AGS.gamma0,
        AGS.gamma5,
        AGS.projm,
        AGS.projp,
        AGS.sigma,
        AGS.charge_conjugation,
        AGS.gammaconj,
        AGS.gammaadj,
        ETS.metric,
        crate::color::CS.t,
        crate::color::CS.f,
        crate::color::CS.d,
        crate::color::CS.gram,
        crate::color::CS.cas,
        crate::color::CS.idx,
        axial_current,
        pseudoscalar,
        ETS.proj,
    ]
});

#[cfg(test)]
thread_local! {
    pub(crate) static INITIAL_SCANS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static INITIAL_DOMAINS: std::cell::RefCell<Vec<Atom>> = const { std::cell::RefCell::new(Vec::new()) };
    pub(crate) static REPLACEMENT_SCANS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static REUSED_KERNEL_REGIONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    pub(crate) static REUSED_REGIONS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static OBSERVED_NODES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    static REUSED_SCOPES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// An already observed child's position in its parent's bytes. The same facts
/// can be used under any byte-identical parent without keeping its old payload.
#[derive(Clone, Debug, PartialEq, Eq)]
struct ObservedChild {
    range: Range<usize>,
    observation: Arc<RegionObservation>,
}

/// Traces and lines with rules of their own, beside the matrix,
/// structure-constant and invariant heads. The representation of a trace or
/// line names its algebra: a Dirac trace is no colour work, even beside
/// colour slots or scalar colour invariants, and a colour or Lorentz trace is
/// no gamma work beside bispinor slots.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
struct LineWords {
    /// Traces over a colour representation.
    colour_traces: usize,
    /// Colour chains whose word is empty or holds an identity line, which the
    /// colour kernel closes to their endpoint metric or shortens.
    reducible_colour_chains: usize,
    /// The other fundamental colour chains. The colour kernel's line
    /// collection joins one with another line or matrix of its term, or
    /// closes it to a trace.
    fundamental_lines: usize,
    /// The explicit endpoints of the remaining colour chains, in the adjoint
    /// or sextet representation. No colour rule joins them, and none reaches
    /// their matrices without a generator or structure constant. A power of a
    /// sum [unsettles](Self::unsettle_powered_lines) the lines of its base.
    settled_line_ends: usize,
    /// Explicit colour slots. A scalar invariant names a representation only.
    colour_ports: usize,
    /// Traces over a bispinor representation.
    spinor_traces: usize,
    /// Bispinor chains whose word is empty or holds an identity line, and which
    /// the gamma kernel's collector [reads](Self::collected_spinor_line).
    reducible_spinor_chains: usize,
}

impl LineWords {
    /// Colour work under every policy.
    fn colour_work(self) -> bool {
        self.colour_traces > 0 || self.reducible_colour_chains > 0 || self.fundamental_lines > 0
    }

    /// Whether `other` has the same colour work. Ports alone are no work, so
    /// distributing a colour tensor into more terms keeps a fixed point.
    fn same_colour_work(self, other: Self) -> bool {
        (
            self.colour_traces,
            self.reducible_colour_chains,
            self.fundamental_lines,
        ) == (
            other.colour_traces,
            other.reducible_colour_chains,
            other.fundamental_lines,
        )
    }

    /// Whether every colour slot ends a settled adjoint or sextet line.
    fn colour_ports_settled(self) -> bool {
        self.colour_ports == self.settled_line_ends
    }

    fn spinor_work(self) -> bool {
        self.spinor_traces > 0 || self.reducible_spinor_chains > 0
    }

    /// The colour kernel's power rule distributes an integer power of a sum
    /// whose base exports colour ports into products of its terms, so the
    /// adjoint and sextet lines of such a base are not settled: their ports
    /// keep colour scheduled beside invariants. A closed base costs one
    /// unchanged colour round at most; its distributed products, which hold
    /// no power, settle again.
    fn unsettle_powered_lines(&mut self) {
        self.settled_line_ends = 0;
    }

    /// Whether `power` is one that the colour kernel's power rule can
    /// distribute: an integer power of a sum, at least two.
    fn distributes_power(power: AtomView<'_>) -> bool {
        let AtomView::Pow(power) = power else {
            return false;
        };
        let (base, exponent) = power.get_base_exp();
        matches!(base, AtomView::Add(_))
            && i64::try_from(exponent).is_ok_and(|exponent| exponent >= 2)
    }

    /// Whether the gamma kernel's collector, a `TensorCollectFilter::Reps`
    /// over the bispinor representation, reads the bispinor `chain`: through
    /// an endpoint written as a bispinor slot or compact representation, or
    /// through a word factor which carries one. A supplied rank-one endpoint
    /// keeps its representation inside its vector, so a line between two such
    /// endpoints reaches no gamma rule unless a word factor carries a
    /// bispinor; slots of other representations do not count. The colour
    /// kernel rewrites every line of its rows, compact endpoints included, so
    /// colour lines need no such test.
    fn collected_spinor_line(chain: FunView<'_>) -> bool {
        shadowing::TensorCollectFilter::Reps([Bispinor {}.into()]).matches(AtomView::Fun(chain))
    }

    fn trace(&mut self, trace: FunView<'_>, slots: &mut SlotMatcher) {
        // Its representation argument names the algebra of a trace.
        let Some(representation) = trace
            .iter()
            .next()
            .and_then(|representation| slots.compact_representation(representation))
        else {
            return;
        };
        let head = representation.head();
        self.colour_traces += usize::from(DOMAIN_HEADS[1..4].contains(&head));
        self.spinor_traces += usize::from(head == DOMAIN_HEADS[0]);
    }

    fn chain(&mut self, chain: FunView<'_>, slots: &mut SlotMatcher) {
        let Some((representation, _)) = chain
            .iter()
            .next()
            .and_then(|start| slots.port_representation(start))
        else {
            return;
        };
        let representation = representation.base();
        let reducible = chain::has_reducible_word(chain);
        if representation == LibraryRep::from(Bispinor {}).base() {
            self.reducible_spinor_chains +=
                usize::from(reducible && Self::collected_spinor_line(chain));
        } else if !COLOR_REPRESENTATIONS.contains(&representation) {
        } else if reducible {
            self.reducible_colour_chains += 1;
        } else if representation == LibraryRep::from(ColorFundamental {}).base() {
            self.fundamental_lines += 1;
        } else {
            self.settled_line_ends += chain
                .iter()
                .take(2)
                .filter(|end| matches!(slots.classify(*end), SlotMatch::Explicit(_)))
                .count();
        }
    }

    fn merge(&mut self, other: Self) {
        self.colour_traces += other.colour_traces;
        self.reducible_colour_chains += other.reducible_colour_chains;
        self.fundamental_lines += other.fundamental_lines;
        self.settled_line_ends += other.settled_line_ends;
        self.colour_ports += other.colour_ports;
        self.spinor_traces += other.spinor_traces;
        self.reducible_spinor_chains += other.reducible_spinor_chains;
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct RegionObservation {
    pub(crate) counts: [usize; HEAD_COUNT],
    words: LineWords,
    pub(crate) representations: AHashSet<LibraryRep>,
    // Possible matrix channels, including existing chain endpoints. Merely
    // mentioning a representation in a vector or scalar dot is insufficient.
    chain_channels: AHashSet<LibraryRep>,
    // Only functions observed directly in this scope. Descendant inventories
    // stay in their shared regional observations rather than being cloned and
    // rehashed into every arithmetic ancestor.
    leaves: AHashSet<Atom>,
    children: Vec<ObservedChild>,
    scope: bool,
    summands: usize,
    leaf_inventory_complete: bool,
    reserved_indices: AHashSet<AbstractIndex>,
    indices: usize,
    max_indices: usize,
    metric_sources: AHashSet<LibraryRep>,
    literal_colour_metric: bool,
    vector_sources: AHashSet<LibraryRep>,
    indexed_power: bool,
    scalar_interface: bool,
    epsilon_degree: u8,
    intrinsic: bool,
    opaque: bool,
    dots: bool,
}

/// One fixed hasher for every regional inventory set. `AHashSet::new()` and
/// `collect()` call `RandomState::new()`, which takes a `fetch_add` on one
/// process-wide counter shared by all threads, six times per retained scan
/// node. These sets are only queried for membership, `any`, `len` or
/// `is_empty`, or unioned into other sets; no result depends on their
/// iteration order, so a fixed seed leaves every observation unchanged.
const REGION_HASHER: RandomState = RandomState::with_seeds(
    0x243f_6a88_85a3_08d3,
    0x1319_8a2e_0370_7344,
    0xa409_3822_299f_31d0,
    0x082e_fa98_ec4e_6c89,
);

impl Default for RegionObservation {
    fn default() -> Self {
        Self {
            counts: [0; HEAD_COUNT],
            words: LineWords::default(),
            representations: AHashSet::with_hasher(REGION_HASHER),
            chain_channels: AHashSet::with_hasher(REGION_HASHER),
            leaves: AHashSet::with_hasher(REGION_HASHER),
            children: Vec::new(),
            scope: false,
            summands: 0,
            leaf_inventory_complete: true,
            reserved_indices: AHashSet::with_hasher(REGION_HASHER),
            indices: 0,
            max_indices: 0,
            metric_sources: AHashSet::with_hasher(REGION_HASHER),
            literal_colour_metric: false,
            vector_sources: AHashSet::with_hasher(REGION_HASHER),
            indexed_power: false,
            scalar_interface: true,
            epsilon_degree: 0,
            intrinsic: true,
            opaque: false,
            dots: false,
        }
    }
}

impl RegionObservation {
    fn set_from<T: Eq + Hash>(values: impl IntoIterator<Item = T>) -> AHashSet<T> {
        let mut set = AHashSet::with_hasher(REGION_HASHER);
        set.extend(values);
        set
    }

    pub(crate) fn any_leaf(&self, mut selected: impl FnMut(AtomView<'_>) -> bool) -> Option<bool> {
        if !self.leaf_inventory_complete {
            return None;
        }
        let mut pending = vec![self];
        let mut regions = HashSet::new();
        let mut leaves = HashSet::new();
        while let Some(region) = pending.pop() {
            if !regions.insert(std::ptr::from_ref(region)) {
                continue;
            }
            for leaf in &region.leaves {
                // Arbitrary predicates retain the previous set semantics even
                // when an unchanged child occurs at several call sites.
                if leaves.insert(leaf.as_view()) && selected(leaf.as_view()) {
                    return Some(true);
                }
            }
            pending.extend(
                region
                    .children
                    .iter()
                    .map(|child| child.observation.as_ref()),
            );
        }
        Some(false)
    }

    pub(crate) fn has_chain_channel(&self, representation: LibraryRep) -> bool {
        self.chain_channels.contains(&representation.base())
    }

    pub(crate) fn contraction_sources(
        &self,
        settings: crate::tensor::ContractSettings<'_>,
    ) -> bool {
        (settings.metrics && self.metric_sources.iter().any(|rep| settings.permits(*rep)))
            || (settings.rank_one && self.vector_sources.iter().any(|rep| settings.permits(*rep)))
    }

    /// A complete regional inventory can rule out metric/vector work without
    /// opening its arithmetic. Brackets can expose additional endpoints when
    /// unfolded, so their existing contraction path remains authoritative.
    pub(crate) fn excludes_contraction_sources(
        &self,
        settings: crate::tensor::ContractSettings<'_>,
    ) -> bool {
        // A terminal producer can certify sources without enumerating leaves.
        // Its surviving ports conservatively populate both source inventories.
        !self.opaque && self.counts[7] == 0 && !self.contraction_sources(settings)
    }

    fn head(&mut self, head: Symbol) {
        for (count, candidate) in self.counts.iter_mut().zip(DOMAIN_HEADS.iter()) {
            *count += usize::from(head == *candidate);
        }
    }

    fn observe(&mut self, node: AtomView<'_>, slot: &SlotMatch<'_>, slots: &mut SlotMatcher) {
        #[cfg(test)]
        {
            #[cfg(debug_assertions)]
            let debug = DebugObservation::is_active();
            #[cfg(not(debug_assertions))]
            let debug = false;
            if !debug {
                OBSERVED_NODES.with(|count| count.set(count.get() + 1));
            }
            #[cfg(debug_assertions)]
            if debug {
                DEBUG_OBSERVED_NODES.with(|count| count.set(count.get() + 1));
            }
        }
        match node {
            AtomView::Var(variable) => {
                let head = variable.get_symbol();
                self.head(head);
                self.scalar_interface &=
                    !head.has_tag(&SPENSO_TAG.tensor) && !head.has_tag(&SPENSO_TAG.representation);
            }
            AtomView::Fun(function) => {
                let head = function.get_symbol();
                self.head(head);
                if head == SPENSO_TAG.trace {
                    self.words.trace(function, slots);
                } else if head == SPENSO_TAG.chain {
                    self.words.chain(function, slots);
                }
                self.scalar_interface &= head.is_scalar()
                    || !(head.has_tag(&SPENSO_TAG.tensor)
                        || head.has_tag(&SPENSO_TAG.rank1)
                        || head.has_tag(&SPENSO_TAG.representation)
                        || [
                            SPENSO_TAG.chain,
                            SPENSO_TAG.trace,
                            SPENSO_TAG.bracket,
                            SPENSO_TAG.dot,
                            ETS.metric,
                            ETS.proj,
                        ]
                        .contains(&head));
                self.epsilon_degree = (self.epsilon_degree
                    + u8::from(head == *crate::epsilon::EPSILON_SYMBOL))
                .min(2);
                // Reuse these observed function boundaries for arbitrary
                // collector predicates as well as built-in identity heads.
                // Opaque slot metadata remains outside this traversal.
                self.leaves.insert(node.to_owned());
                self.intrinsic &= InterfaceInference::intrinsic_normalization_head(head);
                let rank_one = head.has_tag(&SPENSO_TAG.rank1);
                self.dots |= rank_one;
                let vector_argument = rank_one.then(|| slots.vector_argument(function)).flatten();
                let pairing = InterfaceInference::is_pairing_head(head);
                if !pairing
                    && vector_argument.is_none()
                    && function.get_nargs() >= 2
                    && matches!(slot, SlotMatch::Other)
                {
                    // Observe direct ports while this function is already being
                    // visited. Index payloads remain opaque; only representation,
                    // variance and dimension constrain a possible matrix channel.
                    // Compact ports can become explicit when the shared notation
                    // owner opens a composite dot, so retain those candidates.
                    let mut ports = Vec::new();
                    for argument in function.iter() {
                        // Supplied rank-one tensors still occupy matrix endpoints.
                        let endpoint = slots.port_representation(argument);
                        let Some((representation, dimension)) = endpoint else {
                            continue;
                        };
                        for &(previous, previous_dimension) in &ports {
                            if dimension == previous_dimension && representation.matches(&previous)
                            {
                                self.chain_channels.insert(representation.base());
                            }
                        }
                        ports.push((representation, dimension));
                    }
                }
                // Compact vectors have no explicit endpoint to substitute.
                // Retain actual source ports during the existing observation,
                // rather than treating every rank-one head as remaining work.
                // A projection composes with another one, or restricts a vector,
                // through the same ports.
                if pairing {
                    for argument in function.iter() {
                        if let SlotMatch::Explicit(port) = slots.classify(argument)
                            && let Ok(rep) = slots.representation(port)
                        {
                            self.metric_sources.insert(rep);
                        }
                    }
                    if head == ETS.metric && !self.literal_colour_metric {
                        self.literal_colour_metric = self
                            .metric_sources
                            .iter()
                            .any(|rep| COLOR_REPRESENTATIONS.contains(&rep.base()))
                            && simplify::literal_colour_metric(function, slots).is_some();
                    }
                } else if let Some(argument) = vector_argument
                    && let SlotMatch::Explicit(port) = slots.classify(argument)
                    && let Ok(rep) = slots.representation(port)
                {
                    self.vector_sources.insert(rep);
                }

                if let SlotMatch::Explicit(slot) = slot {
                    self.indices += 1;
                    self.max_indices += 1;
                    if let Ok(index) = AbstractIndex::try_from(slot.index()) {
                        self.reserved_indices.insert(index);
                    }
                    // The complete index is reserved above. Its internal spelling
                    // is neither another index nor a tensor candidate.
                    if !InterfaceInference::is_plain_dimension(slot.dimension()) {
                        self.opaque = true;
                        self.reserve_metadata(slot.dimension(), slots);
                    }
                    if let Ok(rep) = slots.representation(*slot) {
                        self.words.colour_ports +=
                            usize::from(COLOR_REPRESENTATIONS.contains(&rep.base()));
                        self.representations.insert(rep);
                    }
                    if slot.representation().wrapper().is_some() {
                        let head = slot.representation().head();
                        self.head(head);
                        self.intrinsic &= InterfaceInference::intrinsic_normalization_head(head);
                    }
                } else if let Ok(rep) = slots.parse_representation::<LibraryRep>(node) {
                    self.representations.insert(rep.rep);
                } else if matches!(slot, SlotMatch::Opaque) {
                    self.reserve_metadata(node, slots);
                    self.opaque |= function
                        .iter()
                        .any(|arg| !matches!(arg, AtomView::Var(_) | AtomView::Num(_)));
                }
            }
            AtomView::Pow(power) => {
                self.dots |= matches!(power.get_base(), AtomView::Fun(base)
                    if InterfaceInference::is_pairing_head(base.get_symbol()));
            }
            _ => {}
        }
    }

    fn reserve_metadata(&mut self, value: AtomView<'_>, slots: &mut SlotMatcher) {
        value.visitor(&mut |node| {
            if let Ok(slot) = slots.parse::<LibraryRep, AbstractIndex>(node) {
                self.reserved_indices.insert(slot.aind);
            }
            true
        });
    }

    pub(crate) fn identity_candidates(&self) -> u8 {
        self.identity_seed_candidates() | (u8::from(self.literal_colour_metric) * super::COLOR)
    }

    pub(crate) fn identity_seed_candidates(&self) -> u8 {
        Self::identity_heads(&self.counts, self.words)
    }

    fn identity_heads(counts: &[usize; HEAD_COUNT], words: LineWords) -> u8 {
        let gamma = counts[8..17]
            .iter()
            .chain(&counts[24..26])
            .any(|&count| count > 0)
            || words.spinor_work();
        let color = counts[18..24].iter().any(|&count| count > 0) || words.colour_work();
        (u8::from(gamma) * super::GAMMA)
            | (u8::from(color) * super::COLOR)
            | (u8::from(counts[4] > 0) * super::EPSILON)
    }

    fn merge(&mut self, other: &Self) {
        for (count, additional) in self.counts.iter_mut().zip(other.counts) {
            *count += additional;
        }
        self.words.merge(other.words);
        self.representations
            .extend(other.representations.iter().copied());
        self.chain_channels
            .extend(other.chain_channels.iter().copied());
        self.leaf_inventory_complete &= other.leaf_inventory_complete;
        self.reserved_indices
            .extend(other.reserved_indices.iter().copied());
        self.indices += other.indices;
        self.max_indices += other.max_indices;
        self.metric_sources
            .extend(other.metric_sources.iter().copied());
        self.vector_sources
            .extend(other.vector_sources.iter().copied());
        self.indexed_power |= other.indexed_power;
        self.scalar_interface &= other.scalar_interface;
        self.epsilon_degree = (self.epsilon_degree + other.epsilon_degree).min(2);
        self.intrinsic &= other.intrinsic;
        self.opaque |= other.opaque;
        self.dots |= other.dots;
    }

    pub(crate) fn has_indices(&self) -> bool {
        self.indices > 0
    }

    pub(crate) fn has_indexed_powers(&self) -> bool {
        self.indexed_power
    }

    pub(crate) fn structural_work(&self) -> bool {
        self.indices > 0 || self.dots || self.counts[7] > 0 || self.counts[17] > 0
    }

    pub(crate) fn certifies_scalar_interface_syntax(&self) -> bool {
        self.intrinsic
            && !self.opaque
            && self.scalar_interface
            && self.counts[5..8].iter().all(|&count| count == 0)
            && !self.has_indices()
            && self.reserved_indices.is_empty()
    }

    fn certifies_scalar_syntax(&self) -> bool {
        self.certifies_scalar_interface_syntax() && self.identity_candidates() == 0
    }
}

/// An open scope of a scan: the facts of its node that its completion needs.
struct ScanFrame {
    begin: usize,
    end: usize,
    key: RegionKey,
    summands: usize,
    power: bool,
    /// An integer power of a sum, which the colour kernel can distribute.
    distributes_power: bool,
    scope: bool,
    scalar_owner: bool,
    opaque_colour_parent: bool,
    // The current opaque function can lack a retained scope of its own.
    // Keep its end so a retained descendant cannot expose literal work here.
    opaque_child_end: usize,
    observed: Arc<RegionObservation>,
}

impl ScanFrame {
    fn new(source: &Arc<Atom>, node: AtomView<'_>, observed: Arc<RegionObservation>) -> Self {
        let begin = node.get_data().as_ptr() as usize;
        Self {
            begin,
            end: begin + node.get_data().len(),
            key: RegionKey::within(source, node),
            summands: match node {
                AtomView::Add(sum) => sum.get_nargs(),
                _ => 0,
            },
            power: matches!(node, AtomView::Pow(_)),
            distributes_power: LineWords::distributes_power(node),
            scope: DomainObservations::is_scope(node),
            scalar_owner: DomainObservations::is_scalar_owner(node),
            opaque_colour_parent: matches!(node, AtomView::Fun(function)
                if !simplify::is_colour_word(function.get_symbol())),
            opaque_child_end: 0,
            observed,
        }
    }
}

type RegionIndex = AHashMap<RegionKey, Arc<RegionObservation>>;

#[derive(Clone, Debug)]
pub(crate) struct DomainObservations {
    pub(crate) candidates: SimplificationCandidates<HEAD_COUNT>,
    regions: RegionIndex,
    // A changed payload shares observations, but owns the byte keys indexing
    // them. Index its nested facts only when a caller asks for one.
    scopes: Arc<OnceLock<RegionIndex>>,
    // A producer can establish terminal polynomial form without collecting syntactic
    // regions. Missing regions remain unknown to arbitrary collector predicates.
    polynomial_form: Option<TerminalPolynomialForm>,
    // Candidate eligibility can be complete even when a kernel certified a
    // terminal region without enumerating its syntactic leaves.
    identity_inventory_complete: bool,
    // The admitted interface accounts for every explicit incidence. Unlike
    // terminal polynomial form, this says nothing about remaining identities.
    excludes_internal_connections: bool,
    pub(crate) representations: HashSet<LibraryRep>,
    pub(crate) epsilon_degree: u8,
    literal_colour_metric: bool,
    words: LineWords,
    max_indices: usize,
    pub(crate) reserved_indices: HashSet<AbstractIndex>,
}

#[derive(Clone, Copy, Debug)]
enum TerminalPolynomialForm {
    Metrics,
    Dots,
}

impl DomainObservations {
    /// The regional inventory was collected with the initial candidate walk or
    /// replacement observation. Unknown producer facts must remain conservative.
    pub(crate) fn has_chain_channel(&self, representation: LibraryRep) -> bool {
        !self.is_terminal_polynomial()
            && (!self.candidates.traversal_complete
                || self
                    .regions
                    .values()
                    .any(|region| region.has_chain_channel(representation)))
    }

    /// Certify intrinsic scalar syntax with no local identity or contraction work.
    /// The producer owns this proof, including its compact vector metadata.
    pub(crate) fn closed_scalar(needs_dots: bool) -> Self {
        Self::terminal_polynomial(&PartialStructure::from_logical_slots([]), needs_dots)
    }

    /// A kernel has removed all internal connections and identity candidates.
    /// The remaining free ports are still needed for subsequent composition and
    /// dummy reservation. This proof cannot be propagated through a composition
    /// that connects those ports, or through an uncontrolled rewrite.
    ///
    /// Unlike an initial observation, this does not claim a complete syntactic
    /// inventory. Arbitrary collector predicates must inspect unknown regions.
    pub(crate) fn terminal_polynomial(structure: &PartialStructure, needs_dots: bool) -> Self {
        let slots = structure.logical_slots();
        let reserved_indices = slots
            .iter()
            .filter_map(|slot| match slot.aind {
                PartialIndex::Explicit(index) => Some(index),
                _ => None,
            })
            .collect::<HashSet<_>>();
        let max_indices = slots
            .iter()
            .filter(|slot| matches!(slot.aind, PartialIndex::Explicit(_)))
            .count();
        Self {
            candidates: SimplificationCandidates {
                repeated_indices: false,
                brackets: false,
                dots: needs_dots,
                symbols: [false; HEAD_COUNT],
                counts: [0; HEAD_COUNT],
                complete: false,
                traversal_complete: false,
                intrinsic: true,
            },
            regions: AHashMap::new(),
            scopes: Arc::default(),
            polynomial_form: Some(if needs_dots {
                TerminalPolynomialForm::Metrics
            } else {
                TerminalPolynomialForm::Dots
            }),
            identity_inventory_complete: true,
            excludes_internal_connections: true,
            representations: slots.iter().map(IsAbstractSlot::rep_name).collect(),
            epsilon_degree: 0,
            literal_colour_metric: false,
            words: LineWords::default(),
            max_indices,
            reserved_indices,
        }
    }

    pub(crate) fn is_terminal_polynomial(&self) -> bool {
        self.polynomial_form.is_some()
    }

    /// Strengthening facts for unchanged syntax must retain its admitted region
    /// inventory and scope memo, which collectors can still need later.
    pub(crate) fn retain_regions(mut self, previous: &Self) -> Self {
        self.regions = previous.regions.clone();
        self.scopes = Arc::clone(&previous.scopes);
        self
    }

    /// Verify producer claims independently without using the scan to construct
    /// output metadata. A zero has no visible ports; its nominal interface
    /// remains owned by the tensor.
    #[cfg(debug_assertions)]
    pub(crate) fn assert_terminal_result(
        &self,
        expression: &Atom,
        structure: &PartialStructure,
        slots: SlotMatcher,
    ) {
        if !self.is_terminal_polynomial() {
            return;
        }
        #[cfg(test)]
        let _debug_observation = DebugObservation::enter();
        #[cfg(test)]
        DEBUG_CERTIFICATE_CHECKS.with(|count| count.set(count.get() + 1));
        if expression.is_zero() {
            return;
        }
        let observed = {
            let payload = Arc::new(expression.clone());
            Self::scan_in(&payload)
        };
        assert_eq!(
            observed.identity_candidates(),
            0,
            "terminal producer retained an identity candidate: {expression}"
        );
        let expected = Self::terminal_polynomial(structure, self.needs_dot_normalization());
        assert!(
            observed.max_indices <= expected.max_indices
                && observed
                    .reserved_indices
                    .is_subset(&expected.reserved_indices),
            "terminal producer retained internal indices: {expression}"
        );
        if !self.needs_dot_normalization() {
            assert_eq!(
                DotNormalizer::notation(expression.as_view(), slots),
                *expression,
                "terminal producer incorrectly certified completed dot notation"
            );
        }
    }

    fn terminal_region(&self) -> Arc<RegionObservation> {
        debug_assert!(self.is_terminal_polynomial());
        Arc::new(RegionObservation {
            representations: RegionObservation::set_from(self.representations.iter().copied()),
            reserved_indices: RegionObservation::set_from(self.reserved_indices.iter().copied()),
            indices: self.max_indices,
            max_indices: self.max_indices,
            // Free polynomial ports can acquire partners during composition.
            // The producer excludes internal connections, not those new paths.
            metric_sources: RegionObservation::set_from(self.representations.iter().copied()),
            vector_sources: RegionObservation::set_from(self.representations.iter().copied()),
            scalar_interface: self.is_closed_scalar(),
            dots: self.needs_dot_normalization(),
            leaf_inventory_complete: false,
            ..Default::default()
        })
    }

    /// Retain a produced terminal region beside exactly observed spectators.
    /// Normalization must preserve its opaque boundary; newly merged factors
    /// decline this shortcut. Arbitrary predicates still inspect the terminal
    /// region because its leaf inventory has deliberately not been collected.
    pub(crate) fn compose_terminal_product(
        expression: AtomView<'_>,
        structure: &PartialStructure,
        terminal_expression: AtomView<'_>,
        terminal: &Self,
        spectators: &[SymbolicTensor<PartialStructure>],
    ) -> Option<Self> {
        if !terminal.is_terminal_polynomial()
            || spectators
                .iter()
                .any(|value| !value.normalization_is_intrinsic())
        {
            return None;
        }
        let observed = spectators
            .iter()
            .map(|value| (value.expression.as_view(), value.reduction_observations()))
            .collect::<Vec<_>>();
        let factors = match expression {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            _ => vec![expression],
        };
        let mut regions = AHashMap::new();
        let mut retained = false;
        for factor in factors {
            let region = if factor == terminal_expression {
                retained = true;
                terminal.terminal_region()
            } else {
                observed.iter().find_map(|(body, facts)| {
                    facts.region(factor).or_else(|| {
                        (factor == *body && facts.is_terminal_polynomial())
                            .then(|| facts.terminal_region())
                    })
                })?
            };
            regions.insert(RegionKey::owned(factor), region);
        }
        if !retained {
            return None;
        }
        let counts = std::array::from_fn(|i| regions.values().map(|region| region.counts[i]).sum());
        let candidates = SimplificationCandidates {
            repeated_indices: regions.values().map(|region| region.indices).sum::<usize>() > 1,
            brackets: counts[7] > 0,
            dots: regions.values().any(|region| region.dots),
            symbols: counts.map(|count| count > 0),
            counts,
            complete: false,
            traversal_complete: false,
            intrinsic: true,
        };
        let mut result = Self::from_regions(candidates, regions, Arc::default(), false);
        result.identity_inventory_complete = terminal.identity_inventory_complete
            && observed
                .iter()
                .all(|(_, facts)| facts.identity_inventory_complete);
        // The collector has established the combined logical interface. A rank
        // drop signals new cross-boundary connections and invalidates closure.
        let ports = terminal.max_indices
            + spectators
                .iter()
                .map(|value| value.structure.logical_slots().len())
                .sum::<usize>();
        result.excludes_internal_connections = ports == structure.logical_slots().len()
            && observed
                .iter()
                .all(|(_, facts)| facts.excludes_internal_connections());
        if result.excludes_internal_connections {
            result.candidates.repeated_indices = false;
        }
        Some(result)
    }

    pub(crate) fn excludes_internal_connections(&self) -> bool {
        self.excludes_internal_connections
    }

    pub(crate) fn is_closed_scalar(&self) -> bool {
        self.is_terminal_polynomial() && self.representations.is_empty()
    }

    pub(crate) fn needs_dot_normalization(&self) -> bool {
        match self.polynomial_form {
            Some(TerminalPolynomialForm::Metrics) => true,
            Some(TerminalPolynomialForm::Dots) => false,
            None => self.candidates.dots || self.candidates.symbols[17],
        }
    }

    /// Establish local scalar closure from observations and a caller-proven scalar
    /// interface.
    pub(crate) fn can_certify_scalar(&self) -> bool {
        self.is_closed_scalar()
            || (self.candidates.complete
                && self.candidates.traversal_complete
                && self.candidates.intrinsic
                && self
                    .regions
                    .values()
                    .all(|region| region.certifies_scalar_syntax()))
    }

    /// Reuse an observed subtree when composition has separately established its
    /// scalar interface. Unobserved or unrelated regions are never certified.
    pub(crate) fn certify_scalar_region(&self, expression: AtomView<'_>) -> Option<Self> {
        let region = self.region(expression)?;
        region
            .certifies_scalar_syntax()
            .then(|| Self::closed_scalar(region.dots || region.counts[17] > 0))
    }

    /// Certify an unchanged region whose admitted interface accounts for every
    /// incidence. The retained inventory supplies identity and notation facts;
    /// unknown regions and ambiguous scopes remain uncertified.
    pub(crate) fn certify_terminal_region(
        &self,
        expression: AtomView<'_>,
        structure: &PartialStructure,
    ) -> Option<Self> {
        let region = self.region(expression)?;
        let slots = structure.logical_slots();
        if !region.intrinsic
            || region.opaque
            || region.identity_candidates() != 0
            || region.counts[5..8].iter().any(|&count| count != 0)
            || region.indexed_power
            || slots
                .iter()
                .any(|slot| !matches!(slot.aind, PartialIndex::Explicit(_)))
            || region.max_indices != slots.len()
            || region.reserved_indices.iter().any(|index| {
                !slots
                    .iter()
                    .any(|slot| slot.aind == PartialIndex::Explicit(*index))
            })
        {
            return None;
        }
        Some(Self::terminal_polynomial(
            structure,
            region.dots || region.counts[17] > 0,
        ))
    }

    fn regions(expression: AtomView<'_>) -> Vec<AtomView<'_>> {
        match expression {
            AtomView::Mul(product) => product.iter().collect(),
            AtomView::Add(sum) => sum.iter().collect(),
            _ => vec![expression],
        }
    }

    #[cfg(test)]
    fn initial(expression: AtomView<'_>) -> Self {
        Self::initial_in(&Arc::new(expression.to_owned()))
    }

    fn initial_in(payload: &Arc<Atom>) -> Self {
        #[cfg(test)]
        INITIAL_SCANS.with(|count| count.set(count.get() + 1));
        #[cfg(test)]
        INITIAL_DOMAINS.with(|domains| domains.borrow_mut().push(payload.as_ref().clone()));
        Self::scan_in(payload)
    }

    fn is_scope(value: AtomView<'_>) -> bool {
        matches!(
            value,
            AtomView::Add(_) | AtomView::Mul(_) | AtomView::Pow(_)
        ) || matches!(value, AtomView::Fun(function)
            if function.get_symbol().is_scalar()
                || function.get_symbol().has_tag(&SPENSO_TAG.tensor)
                || function.get_symbol().has_tag(&SPENSO_TAG.rank1)
                || [
                    SPENSO_TAG.chain,
                    SPENSO_TAG.trace,
                    SPENSO_TAG.bracket,
                    SPENSO_TAG.scalar,
                    SPENSO_TAG.pure_scalar,
                    SPENSO_TAG.dot,
                    ETS.metric,
                ]
                .contains(&function.get_symbol())
                || shadowing::is_factor_container(function.get_symbol()))
    }

    fn scan_in(source: &Arc<Atom>) -> Self {
        let expression = source.as_view();
        let mut scopes = RegionIndex::new();
        let (candidates, regions) = Self::scan_regions(source, expression, None, &mut scopes);
        Self::from_regions(
            candidates,
            regions,
            Arc::new(OnceLock::from(scopes)),
            matches!(expression, AtomView::Add(_)),
        )
    }

    fn scan_regions(
        source: &Arc<Atom>,
        expression: AtomView<'_>,
        cached: Option<&RegionIndex>,
        scopes: &mut RegionIndex,
    ) -> (SimplificationCandidates<HEAD_COUNT>, RegionIndex) {
        // Every region and scope key refers to this one copy of the scanned
        // expression, instead of owning a copy of its subtree: nested scopes
        // would repeat the bytes of their descendants at every level.
        let wanted = Self::regions(expression)
            .into_iter()
            .map(|region| region.get_data().as_ptr() as usize)
            .collect::<AHashSet<_>>();
        let mut regions = AHashMap::new();
        let mut slots = SlotMatcher::default();
        let mut stack = Vec::<ScanFrame>::new();
        let candidates = SimplificationCandidates::scan_observing(
            expression,
            *DOMAIN_HEADS,
            || true,
            |node, slot| {
                // Contiguous subtree bytes provide exit events during the same
                // traversal. Only retained scopes need aggregate frames; ordinary
                // function arguments and slot metadata update their owner directly.
                let begin = node.get_data().as_ptr() as usize;
                let end = begin + node.get_data().len();
                while stack
                    .last()
                    .is_some_and(|frame| begin < frame.begin || end > frame.end)
                {
                    Self::finish_observation(&mut stack, &wanted, &mut regions, scopes);
                }
                // Each additive branch needs a separate maximum for incidence
                // and epsilon degree, including branches that are simple leaves.
                let retain = stack.is_empty()
                    || wanted.contains(&begin)
                    || Self::is_scope(node)
                    || stack.last().is_some_and(|frame| frame.summands != 0);
                if retain {
                    if let Some(observation) = cached.and_then(|cache| {
                        cache
                            .get(node.get_data())
                            .or_else(|| scopes.get(node.get_data()))
                    }) {
                        #[cfg(test)]
                        REUSED_SCOPES.with(|count| count.set(count.get() + 1));
                        stack.push(ScanFrame::new(source, node, Arc::clone(observation)));
                        // Stop the shared candidate/index traversal itself, not
                        // just regional bookkeeping. Replacement candidates are
                        // reconstructed from these complete regional summaries.
                        return false;
                    }
                    stack.push(ScanFrame::new(source, node, Arc::default()));
                }
                let frame = stack.last_mut().unwrap();
                if !retain && matches!(node, AtomView::Fun(_)) && begin >= frame.opaque_child_end {
                    frame.opaque_child_end = end;
                }
                Arc::make_mut(&mut frame.observed).observe(node, slot, &mut slots);
                true
            },
        );
        while !stack.is_empty() {
            Self::finish_observation(&mut stack, &wanted, &mut regions, scopes);
        }
        (candidates, regions)
    }

    fn finish_observation(
        stack: &mut Vec<ScanFrame>,
        wanted: &AHashSet<usize>,
        regions: &mut RegionIndex,
        scopes: &mut RegionIndex,
    ) {
        let ScanFrame {
            begin,
            end,
            summands,
            key,
            scalar_owner,
            power,
            distributes_power,
            scope,
            mut observed,
            ..
        } = stack.pop().unwrap();
        if scalar_owner && !observed.scalar_interface {
            Arc::make_mut(&mut observed).scalar_interface = true;
        }
        if power {
            // Scalar coefficient powers stay opaque to contraction. Anything
            // without that certificate retains the existing per-copy scope,
            // including indices hidden in metadata and tensor shorthands.
            let indexed_power = !observed.certifies_scalar_interface_syntax();
            if (indexed_power && !observed.indexed_power) || observed.epsilon_degree == 1 {
                let observed = Arc::make_mut(&mut observed);
                observed.indexed_power |= indexed_power;
                // A power can contribute multiple epsilon copies. Retaining a candidate
                // for unsupported exponents is conservative; the kernel decides legality.
                if observed.epsilon_degree == 1 {
                    observed.epsilon_degree = 2;
                }
            }
            if distributes_power && observed.words.settled_line_ends != 0 {
                Arc::make_mut(&mut observed).words.unsettle_powered_lines();
            }
        }
        // The initial walk can encounter the same immutable subtree in many
        // branches. Keep its observation once, just as replacement walks do.
        // Every occurrence was still scanned and contributes its own counts to
        // its parent; only the completed, context-free inventory is shared.
        if observed.scope != scope || observed.summands != summands {
            let observation = Arc::make_mut(&mut observed);
            observation.scope = scope;
            observation.summands = summands;
        }
        if let Some(previous) = scopes.get(key.bytes()) {
            observed = Arc::clone(previous);
        }
        if let Some(parent) = stack.last_mut() {
            let additive = parent.summands != 0;
            let aggregate = Arc::make_mut(&mut parent.observed);
            let degree = if additive {
                aggregate.epsilon_degree.max(observed.epsilon_degree)
            } else {
                (aggregate.epsilon_degree + observed.epsilon_degree).min(2)
            };
            let max_indices = if additive {
                aggregate.max_indices.max(observed.max_indices)
            } else {
                aggregate.max_indices + observed.max_indices
            };
            aggregate.merge(&observed);
            if scope || !observed.leaves.is_empty() || !observed.children.is_empty() {
                aggregate.children.push(ObservedChild {
                    range: begin - parent.begin..end - parent.begin,
                    observation: Arc::clone(&observed),
                });
            }
            // Literal colour evaluation descends through words and arithmetic,
            // leaving other function arguments opaque.
            aggregate.literal_colour_metric |= observed.literal_colour_metric
                && begin >= parent.opaque_child_end
                && !parent.opaque_colour_parent;
            aggregate.epsilon_degree = degree;
            aggregate.max_indices = max_indices;
        }
        if wanted.contains(&begin) {
            regions.insert(key.clone(), Arc::clone(&observed));
        }
        if scope {
            scopes.insert(key, observed);
        }
    }

    /// Scalar owners hide representation metadata from their interface.
    /// A metric consumes the sole compact port of each vector in a dot.
    /// Generic compact tensor leaves keep their unresolved interfaces.
    fn is_scalar_owner(value: AtomView<'_>) -> bool {
        let AtomView::Fun(function) = value else {
            return false;
        };
        let head = function.get_symbol();
        head.is_scalar()
            || head == SPENSO_TAG.scalar
            || head == SPENSO_TAG.pure_scalar
            || ([ETS.metric, ETS.proj, SPENSO_TAG.dot].contains(&head)
                && function.get_nargs() == 2
                && {
                    let mut slots = SlotMatcher::default();
                    function.iter().all(|argument| {
                        matches!(argument, AtomView::Fun(vector)
                        if vector.get_symbol().has_tag(&SPENSO_TAG.rank1)
                            && slots.vector_argument(vector)
                                .and_then(|port| slots.compact_representation(port))
                                .is_some())
                    })
                })
    }

    fn from_regions(
        candidates: SimplificationCandidates<HEAD_COUNT>,
        regions: RegionIndex,
        scopes: Arc<OnceLock<RegionIndex>>,
        additive: bool,
    ) -> Self {
        let epsilon_degree = if additive {
            regions
                .values()
                .map(|region| region.epsilon_degree)
                .max()
                .unwrap_or(0)
        } else {
            regions.values().fold(0u8, |degree, region| {
                (degree + region.epsilon_degree).min(2)
            })
        };
        let max_indices = if additive {
            regions
                .values()
                .map(|region| region.max_indices)
                .max()
                .unwrap_or(0)
        } else {
            regions.values().map(|region| region.max_indices).sum()
        };
        let reserved_indices = regions
            .values()
            .flat_map(|region| region.reserved_indices.iter().copied())
            .collect();
        let representations = regions
            .values()
            .flat_map(|region| region.representations.iter().copied())
            .collect();
        let literal_colour_metric = regions.values().any(|region| region.literal_colour_metric);
        let words = regions
            .values()
            .fold(LineWords::default(), |mut words, region| {
                words.merge(region.words);
                words
            });
        Self {
            identity_inventory_complete: candidates.traversal_complete,
            candidates,
            regions,
            scopes,
            polynomial_form: None,
            excludes_internal_connections: false,
            representations,
            epsilon_degree,
            literal_colour_metric,
            words,
            max_indices,
            reserved_indices,
        }
    }

    /// A kernel supplies the changed replacement. Reuse each surviving region;
    /// only newly written regions lose their syntactic and interface facts.
    pub(crate) fn updated(&self, expression: AtomView<'_>) -> Self {
        self.updated_in(&Arc::new(expression.to_owned()))
    }

    fn updated_in(&self, payload: &Arc<Atom>) -> Self {
        let expression = payload.as_view();
        let mut regions = AHashMap::new();
        let mut new_scopes = RegionIndex::new();
        for view in Self::regions(expression) {
            let region = if let Some(region) = self
                .region(view)
                .or_else(|| new_scopes.get(view.get_data()).cloned())
            {
                #[cfg(test)]
                REUSED_REGIONS.with(|count| count.set(count.get() + 1));
                region
            } else {
                #[cfg(test)]
                REPLACEMENT_SCANS.with(|count| count.set(count.get() + 1));
                let (_, observed) =
                    Self::scan_regions(payload, view, Some(self.scopes()), &mut new_scopes);
                new_scopes
                    .get(view.get_data())
                    .or_else(|| observed.get(view.get_data()))
                    .cloned()
                    .expect("the replacement root is observed")
            };
            regions.insert(RegionKey::within(payload, view), region);
        }
        let mut candidates = self.candidates.clone();
        candidates.counts =
            std::array::from_fn(|i| regions.values().map(|region| region.counts[i]).sum());
        candidates.symbols = candidates.counts.map(|count| count > 0);
        candidates.complete = regions
            .values()
            .all(|region| !region.opaque && region.leaf_inventory_complete);
        candidates.intrinsic = regions
            .values()
            .all(|region| region.intrinsic && !region.opaque);
        candidates.traversal_complete = regions
            .values()
            .all(|region| region.leaf_inventory_complete);
        // Index incidence is a graph fact. Conservatively invalidate it after a
        // replacement; the contraction graph decides compatibility and scope.
        candidates.repeated_indices =
            regions.values().map(|region| region.indices).sum::<usize>() > 1;
        candidates.brackets = candidates.symbols[7];
        candidates.dots = regions.values().any(|region| region.dots);
        let mut result = Self::from_regions(
            candidates,
            regions,
            Arc::default(),
            matches!(expression, AtomView::Add(_)),
        );
        // Each replacement root is either observed now or reuses this domain's
        // exact regional inventory, including certified identity-free regions.
        result.identity_inventory_complete = self.identity_inventory_complete;
        result
    }

    /// No permitted metric/vector endpoint remains in this observed domain.
    pub(crate) fn excludes_contraction_sources(
        &self,
        settings: crate::tensor::ContractSettings<'_>,
    ) -> bool {
        if self.is_terminal_polynomial() {
            return true;
        }
        // Composed terminal outputs retain conservative source inventories even
        // when arbitrary leaf enumeration is unavailable. Require complete
        // regional coverage, rather than inventing a syntactic traversal proof.
        self.identity_inventory_complete
            && !self.regions.is_empty()
            && self
                .regions
                .values()
                .all(|region| region.excludes_contraction_sources(settings))
    }

    pub(crate) fn has_literal_colour_metric(&self) -> bool {
        self.literal_colour_metric
    }

    pub(crate) fn identity_candidates(&self) -> u8 {
        if self.is_terminal_polynomial() {
            0
        } else {
            RegionObservation::identity_heads(&self.candidates.counts, self.words)
                | (u8::from(self.literal_colour_metric) * super::COLOR)
        }
    }

    /// Whether the scalar invariants `gram`, `cas` and `idx` are the only
    /// colour candidates. No colour identity rewrites these finished results;
    /// only a policy that evaluates them for a known dimension has work left.
    /// A colour trace, a reducible colour chain, a fundamental line or a
    /// literal colour metric still reduces under every policy, so any of them
    /// keeps colour. So does a colour slot outside a settled adjoint or sextet
    /// line, whose tensor the kernel's sum and power rules can still reach,
    /// and a line in the base of a power of a sum, which the power rule
    /// distributes.
    pub(crate) fn has_only_colour_invariants(&self) -> bool {
        // t, f and d, then gram, cas and idx in DOMAIN_HEADS.
        let counts = &self.candidates.counts;
        !self.is_terminal_polynomial()
            && !self.literal_colour_metric
            && !self.words.colour_work()
            && self.words.colour_ports_settled()
            && counts[18..21].iter().all(|&count| count == 0)
            && counts[21..24].iter().any(|&count| count > 0)
    }

    /// Estimate local distribution from already observed factor boundaries.
    /// Reducing an independent family first can avoid carrying a large selected
    /// sum through its kernels. This estimate affects scheduling, never scope.
    pub(crate) fn identity_branch_cost(&self, family: u8) -> usize {
        self.regions.values().fold(1usize, |cost, region| {
            if region.identity_candidates() & family != 0 && region.summands > 0 {
                cost.saturating_add(region.summands - 1)
            } else {
                cost
            }
        })
    }

    /// Invalidate only families whose observed bodies or incident representations
    /// changed. The caller separately checks the arithmetic boundary and callback
    /// proofs. Opaque index labels do not invalidate a completed candidate walk.
    pub(crate) fn changed_identity_families(&self, previous: &Self) -> Option<u8> {
        if !self.identity_inventory_complete
            || !previous.identity_inventory_complete
            || self.regions.is_empty()
            || previous.regions.is_empty()
        {
            return None;
        }
        let changed = self
            .regions
            .iter()
            .filter(|(body, _)| !previous.regions.contains_key(*body))
            .chain(
                previous
                    .regions
                    .iter()
                    .filter(|(body, _)| !self.regions.contains_key(*body)),
            )
            .map(|(_, region)| region)
            .collect::<Vec<_>>();
        let mut dirty = changed.iter().fold(0, |families, region| {
            families | region.identity_candidates()
        });
        let representations = changed
            .iter()
            .flat_map(|region| region.representations.iter().map(|rep| rep.base()))
            .collect::<HashSet<_>>();
        // A changed metric/vector path can expose an identity in an otherwise
        // unchanged body. Representation intersection is conservative: no new
        // graph is needed merely to decide whether to revisit that family.
        for region in self.regions.values().chain(previous.regions.values()) {
            if region
                .representations
                .iter()
                .any(|rep| representations.contains(&rep.base()))
            {
                dirty |= region.identity_candidates();
            }
        }
        Some(dirty)
    }

    /// Whether another family's replacement keeps a colour fixed point fixed.
    /// Colour rules match colour traces, reducible colour chains, fundamental
    /// lines, generators, structure constants and symmetric tensors. Closing
    /// a colour line changes the colour work counts, and distributing a
    /// colour factor into new products copies its heads. Dirac traces are not
    /// counted, so evaluating one keeps a settled colour result. With every
    /// count unchanged, the edit can only relabel dummies, collect adjoint
    /// matrices into chains or act on factors without colour rules.
    pub(crate) fn adds_no_colour_work(&self, previous: &Self) -> bool {
        // t, f and d in DOMAIN_HEADS.
        const COLOUR_WORK: [usize; 3] = [18, 19, 20];
        self.identity_inventory_complete
            && previous.identity_inventory_complete
            && !self.literal_colour_metric
            && self.words.same_colour_work(previous.words)
            && COLOUR_WORK
                .iter()
                .all(|&head| self.candidates.counts[head] == previous.candidates.counts[head])
    }

    /// Whether a notation-only structural change keeps a colour fixed point
    /// fixed. Collecting adjoint matrices into chains keeps every structure
    /// constant, and canonical notation can merge or cancel equal terms,
    /// which leaves fewer candidates. A new colour trace can come from a
    /// closed cycle, and a new reducible colour chain or fundamental line
    /// from a collected metric or matrix; each stays colour work.
    pub(crate) fn notation_adds_no_colour_work(&self, previous: &Self) -> bool {
        // t, f and d in DOMAIN_HEADS.
        const COLOUR_WORK: [usize; 3] = [18, 19, 20];
        self.identity_inventory_complete
            && previous.identity_inventory_complete
            && !self.literal_colour_metric
            && self.words.same_colour_work(previous.words)
            && COLOUR_WORK
                .iter()
                .all(|&head| self.candidates.counts[head] <= previous.candidates.counts[head])
    }

    /// Index the retained facts, using their recorded offsets to bind them to
    /// this expression. No syntax walk is needed, even for a reopened subtree.
    fn scopes(&self) -> &RegionIndex {
        self.scopes.get_or_init(|| {
            let mut index = RegionIndex::new();
            let mut pending: Vec<_> = self
                .regions
                .iter()
                .map(|(key, facts)| (key.clone(), facts))
                .collect();
            while let Some((key, facts)) = pending.pop() {
                if facts.scope && index.contains_key(key.bytes()) {
                    continue;
                }
                pending.extend(
                    facts
                        .children
                        .iter()
                        .map(|child| (key.child(&child.range), &child.observation)),
                );
                if facts.scope {
                    index.insert(key, Arc::clone(facts));
                }
            }
            index
        })
    }

    pub(crate) fn region(&self, expression: AtomView<'_>) -> Option<Arc<RegionObservation>> {
        self.regions
            .get(expression.get_data())
            .or_else(|| self.scopes().get(expression.get_data()))
            .cloned()
    }
}

impl SymbolicTensor<PartialStructure> {
    pub(crate) fn reduction_observations(&self) -> &Arc<DomainObservations> {
        self.work.get_or_init().observations.get_or_init(|| {
            let mut observed = DomainObservations::initial_in(
                &self.proofs.observation_payload(self.expression.as_view()),
            );
            self.exclude_external_connections(&mut observed);
            Arc::new(observed)
        })
    }

    fn exclude_external_connections(&self, observed: &mut DomainObservations) {
        // Admission/checked rewriting proves the same external boundary for
        // every sum branch. If even the branch with most explicit occurrences
        // has only those external ports, none contains a dummy connection.
        // Compound slot labels are opaque metadata, not hidden incidences;
        // their conservative candidate flags do not invalidate this proof.
        // Indexed powers can encode extra copies, while scalar powers cannot.
        if !observed.candidates.traversal_complete
            || !self.proofs.is_admitted()
            || observed
                .regions
                .values()
                .any(|region| region.counts[7] > 0 || region.has_indexed_powers())
        {
            return;
        }
        let slots = self.structure.logical_slots();
        if observed.max_indices != slots.len()
            || slots
                .iter()
                .any(|slot| !matches!(slot.aind, PartialIndex::Explicit(_)))
            || observed.reserved_indices.iter().any(|&index| {
                let mut index = index;
                while let AbstractIndex::Scoped(scope) = index {
                    index = scope.index();
                }
                matches!(index, AbstractIndex::Open { .. })
            })
            || !self.normalization_is_intrinsic()
        {
            return;
        }
        observed.excludes_internal_connections = true;
        observed.candidates.repeated_indices = false;
    }

    pub(crate) fn observe_replacement(&self, previous: &Self) {
        // Exact unchanged opaque boundaries retain their logical interfaces.
        // Callback-generated syntax has a different key; rebuilding a sibling
        // cannot invalidate an unchanged leaf's admitted interface.
        if self.proofs.is_admitted() {
            self.proofs.leaf_interfaces.inherit_replacement(
                self.expression.as_view(),
                previous.expression.as_view(),
                &previous.proofs.leaf_interfaces,
            );
        }
        self.observe_replacement_work(previous);
    }

    pub(in crate::tensor) fn observe_replacement_work(&self, previous: &Self) {
        if self.work.observations().is_some() {
            return;
        }
        let previous_observations = previous.reduction_observations();
        let observed = if self.expression == previous.expression {
            Arc::clone(previous_observations)
        } else {
            let mut observed = previous_observations
                .updated_in(&self.proofs.observation_payload(self.expression.as_view()));
            self.exclude_external_connections(&mut observed);
            Arc::new(observed)
        };
        let _ = self.work.get_or_init().observations.set(observed);
    }
}

/// Completed, unchanged intrinsic kernel inputs within one domain and family.
/// Rewritten outputs are never cached: their fresh bindings belong to one use.
#[derive(Default)]
pub(crate) struct SettledRegions {
    inputs: HashSet<(Atom, Vec<PartialSlot>)>,
    bytes: usize,
}

impl SettledRegions {
    pub(crate) fn run(
        &mut self,
        source: SymbolicTensor<PartialStructure>,
        complete: bool,
        operation: impl FnOnce(
            SymbolicTensor<PartialStructure>,
        )
            -> Result<SymbolicTensor<PartialStructure>, super::TensorInferenceError>,
    ) -> Result<SymbolicTensor<PartialStructure>, super::TensorInferenceError> {
        let key = (source.expression.clone(), source.structure.logical_slots());
        if complete && self.inputs.contains(&key) {
            #[cfg(test)]
            REUSED_KERNEL_REGIONS.with(|count| count.set(count.get() + 1));
            return Ok(source);
        }
        let intrinsic = complete && source.normalization_is_intrinsic();
        let result = operation(source)?;
        if intrinsic
            && result.work.frontier() == super::ReductionStatus::Complete
            && result.expression == key.0
            && result.structure.logical_slots() == key.1
        {
            let bytes = key.0.as_view().get_byte_size().saturating_add(
                key.1
                    .len()
                    .saturating_mul(std::mem::size_of::<PartialSlot>()),
            );
            // This bounds only memoization. Larger unchanged inputs still run
            // normally; omitting a cache entry never stops reduction.
            const MAX_CACHED_BYTES: usize = 64 * 1024 * 1024;
            if self.bytes.saturating_add(bytes) <= MAX_CACHED_BYTES && self.inputs.insert(key) {
                self.bytes += bytes;
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::super::COLOR;
    use super::*;
    use crate::representations::ColorFundamental;
    use crate::test_support;
    use spenso::{dind, g, index_symbol, mink};
    use symbolica::parser::ParseSettings;
    use symbolica::symbol;

    #[test]
    fn closed_colour_metric_replacement_invalidates_colour_proofs() {
        let reps = test_support::test_initialize();
        let label = Atom::var(symbol!("observed_colour_metric::a_"));
        let other = Atom::var(symbol!("observed_colour_metric::b_"));
        let first = reps.coad_da.to_symbolic([label.clone()]);
        let second = reps.coad_da.to_symbolic([other]);
        let open = ETS.metric(&first, &second);
        let closed = ETS.metric(&first, &first);
        let spectator = g!(mink!(4, 17), mink!(4, 18));
        let before = &open * &spectator;
        let observed = DomainObservations::initial(before.as_view());
        assert_eq!(observed.identity_candidates(), 0);
        let after = &closed * &spectator;
        let updated = observed.updated(after.as_view());
        assert_eq!(updated.identity_candidates(), COLOR);
        let region = updated.region(closed.as_view()).unwrap();
        assert_eq!(region.identity_candidates(), COLOR);
        assert_eq!(region.identity_seed_candidates(), 0);
        assert_eq!(updated.changed_identity_families(&observed), Some(COLOR));
        assert!(!updated.adds_no_colour_work(&observed));
        assert!(!updated.notation_adds_no_colour_work(&observed));

        let opaque = symbol!("observed_colour_metric::metadata").call((&closed,));
        let powered = opaque.pow(2);
        for expression in [opaque, powered] {
            let hidden = updated.updated(expression.as_view());
            assert_eq!(hidden.identity_candidates(), 0);
            let reopened = hidden.updated(after.as_view());
            assert_eq!(reopened.identity_candidates(), COLOR);
        }

        let fundamental = reps.cof_nc.to_symbolic([label.clone()]);
        let same_variance = ETS.metric(&fundamental, &fundamental);
        let mismatch = ETS.metric(
            &fundamental,
            dind!(ColorFundamental {}.new_rep(4).to_symbolic([label])),
        );
        for metric in [same_variance, mismatch] {
            let observed = DomainObservations::initial(metric.as_view());
            assert_eq!(observed.identity_candidates(), 0);
        }
    }

    #[test]
    fn leaf_inventories_share_descendants_instead_of_copying_each_ancestor() {
        crate::test_support::test_initialize();
        let leaf = symbolica::symbol!("local_inventory::leaf");
        let left = symbolica::symbol!("local_inventory::left");
        let right = symbolica::symbol!("local_inventory::right");
        for depth in [4, 16, 48] {
            let mut nested = symbolica::function!(leaf, 0);
            for number in 1..=depth {
                nested = (nested + symbolica::function!(leaf, number)).pow(2);
            }
            let source = symbolica::function!(left, &nested) + symbolica::function!(right, &nested);
            let observed = DomainObservations::initial(source.as_view());
            let root = observed.region(source.as_view()).unwrap();
            let mut pending = vec![root.as_ref()];
            let mut visited = HashSet::new();
            let mut retained_leaves = 0;
            while let Some(region) = pending.pop() {
                if !visited.insert(std::ptr::from_ref(region)) {
                    continue;
                }
                retained_leaves += region.leaves.len();
                pending.extend(
                    region
                        .children
                        .iter()
                        .map(|child| child.observation.as_ref()),
                );
            }
            // The two branches share the complete repeated subtree. Retain
            // each distinct function once while counting both occurrences in
            // the parent; neither nesting nor repetition duplicates inventories.
            assert_eq!(retained_leaves, depth + 3);

            let mut selected = HashSet::new();
            assert_eq!(
                root.any_leaf(|value| {
                    assert!(
                        selected.insert(value.to_owned()),
                        "predicate repeated for {value}"
                    );
                    false
                }),
                Some(false)
            );
            assert_eq!(selected.len(), depth + 3);
            assert_eq!(
                root.any_leaf(|value| value == symbolica::function!(leaf, depth).as_view()),
                Some(true)
            );
        }
    }

    /// Compare the two stored key sets with the owned Atom representation on
    /// a real simplifier input. Byte counts exclude observations and map buckets.
    #[test]
    fn observation_span_storage_matches_owned_workflow_keys() {
        test_support::test_initialize();
        SPENSO_TAG.rank_one_tensor_symbol("scope_storage::Q");
        let _ = (
            index_symbol!("scope_storage::hedge"),
            index_symbol!("scope_storage::edge"),
        );
        let text = include_str!(
            "../../../tests/fixtures/aa_aa_2l_gl16_integrated_uv_start_after_simplify_metrics.sym"
        )
        .replace("gammalooprs::", "scope_storage::");
        let input = Atom::parse(&text, "spenso", ParseSettings::symbolica()).unwrap();
        let source = input.as_view();
        let owned_regions: AHashSet<_> = DomainObservations::regions(source)
            .into_iter()
            .map(|region| region.to_owned())
            .collect();
        let mut owned_scopes = AHashSet::new();
        SimplificationCandidates::scan_observing(
            source,
            *DOMAIN_HEADS,
            || true,
            |node, _| {
                if DomainObservations::is_scope(node) {
                    owned_scopes.insert(node.to_owned());
                }
                true
            },
        );
        let observed = DomainObservations::initial(source);
        for (owned, spans) in [
            (&owned_regions, &observed.regions),
            (&owned_scopes, observed.scopes()),
        ] {
            assert_eq!(spans.len(), owned.len());
            assert!(
                owned
                    .iter()
                    .all(|key| spans.contains_key(key.as_view().get_data()))
            );
        }
        let old_bytes: usize = owned_scopes
            .iter()
            .chain(&owned_regions)
            .map(|atom| atom.as_view().get_data().len())
            .sum();
        let mut payloads = HashSet::new();
        let stored_bytes: usize = observed
            .scopes()
            .keys()
            .chain(observed.regions.keys())
            .map(RegionKey::owner)
            .filter(|owner| payloads.insert(Arc::as_ptr(owner)))
            .map(|owner| owner.as_view().get_data().len())
            .sum();
        assert_eq!(stored_bytes, source.get_data().len());
        assert!(stored_bytes < old_bytes);
        eprintln!(
            "GL16 observation keys: {} regions + {} scopes, {old_bytes} owned bytes, {stored_bytes} span-backed bytes",
            owned_regions.len(),
            owned_scopes.len()
        );
    }

    #[test]
    fn observing_nested_scopes_shares_one_payload_and_releases_it_on_extraction() {
        crate::test_support::test_initialize();
        let inner = symbolica::parse_lit!(shared_scope_x + shared_scope_y);
        let child = inner.clone().pow(3);
        let mut large = child.clone();
        for i in 1..32 {
            large = (large + i).pow(2);
        }
        let parent = DomainObservations::initial(large.as_view());
        let key = parent
            .scopes()
            .get_key_value(large.as_view().get_data())
            .unwrap()
            .0;
        let owner = Arc::downgrade(key.owner());
        assert!(
            parent
                .scopes()
                .keys()
                .chain(parent.regions.keys())
                .all(|other| Arc::ptr_eq(key.owner(), other.owner()))
        );
        let owned_bytes: usize = parent
            .scopes()
            .keys()
            .chain(parent.regions.keys())
            .map(|key| key.bytes().len())
            .sum();
        let payload_bytes = key.owner().as_view().get_data().len();
        assert!(
            owned_bytes > payload_bytes * 10,
            "the fixture must have deep overlapping keys"
        );
        eprintln!(
            "32-level observation fixture: {owned_bytes} owned key bytes, {payload_bytes} span-backed bytes"
        );
        let shared_facts = parent.region(inner.as_view()).unwrap();
        let surviving = parent.updated(child.as_view());
        drop(parent);
        assert!(
            owner.upgrade().is_none(),
            "a surviving scope kept its old scan buffer alive"
        );
        let nested = surviving.region(inner.as_view()).unwrap();
        assert!(Arc::ptr_eq(&shared_facts, &nested));
        assert!(surviving.region(large.as_view()).is_none());
    }

    #[test]
    fn replacement_reuses_tensor_and_symmetric_trace_boundaries() {
        use crate::shorthands::schoonschip::CANDIDATE_NODE_VISITS;
        let reps = crate::test_support::test_initialize();
        let label = spenso::index_symbol!("terminal_inventory::hedge");
        let ports = [0, 1, 2].map(|axis| {
            reps.coad_da
                .to_symbolic([symbolica::function!(label, 81, axis)])
        });
        let structure = crate::color_f!(&ports[0], &ports[1], &ports[2]);
        let trace = spenso::trace_sym!(
            reps.cof_nc.to_symbolic([] as [Atom; 0]);
            ports.iter().map(|port| crate::color_t!(port))
        );
        let source = SymbolicTensor::infer(&structure * &trace).unwrap();
        let initial = source.reduction_observations();
        assert!(
            initial
                .scopes()
                .contains_key(structure.as_view().get_data())
        );
        assert!(initial.scopes().contains_key(trace.as_view().get_data()));
        let AtomView::Fun(trace_view) = trace.as_view() else {
            panic!("expected trace")
        };
        let symmetric = trace_view.iter().nth(1).unwrap();
        assert!(initial.scopes().contains_key(symmetric.get_data()));

        let changed = Atom::one()
            + Atom::var(symbolica::symbol!("terminal_inventory::weight")) * &source.expression;
        CANDIDATE_NODE_VISITS.with(|count| count.set(0));
        let updated = initial.updated(changed.as_view());
        // One scalar summand, then Mul, coefficient, f and trace. Their tensor
        // arguments, projector words and compound slot payloads remain unopened.
        assert_eq!(CANDIDATE_NODE_VISITS.with(|count| count.get()), 5);
        let fresh = DomainObservations::initial(changed.as_view());
        assert_eq!(updated.regions, fresh.regions);
        assert_eq!(updated.candidates.counts, fresh.candidates.counts);
        assert_eq!(updated.reserved_indices, fresh.reserved_indices);
    }

    #[test]
    fn replacement_reuses_nested_scope_facts_without_losing_occurrences() {
        use crate::shorthands::schoonschip::CANDIDATE_NODE_VISITS;
        crate::test_support::test_initialize();
        let epsilon = *crate::epsilon::EPSILON_SYMBOL;
        let x = Atom::var(symbolica::symbol!("nested_observation::x"));
        let y = Atom::var(symbolica::symbol!("nested_observation::y"));
        let a = symbolica::symbol!("nested_observation::a");
        let b = symbolica::symbol!("nested_observation::b");
        let nested = symbolica::function!(epsilon, &x) + symbolica::function!(epsilon, &y);
        let source = &nested * &x;
        let observed = DomainObservations::initial(source.as_view());
        let changed = symbolica::function!(a, &nested) + symbolica::function!(b, &nested);
        REUSED_SCOPES.with(|count| count.set(0));
        OBSERVED_NODES.with(|count| count.set(0));
        CANDIDATE_NODE_VISITS.with(|count| count.set(0));
        let updated = observed.updated(changed.as_view());
        let visited = OBSERVED_NODES.with(|count| count.get());
        let scanned = CANDIDATE_NODE_VISITS.with(|count| count.get());
        // Two changed wrapper nodes and two reused sum roots. The candidate
        // scanner itself must not revisit either sum's children.
        assert_eq!(scanned, 4);
        assert_eq!(REUSED_SCOPES.with(|count| count.get()), 2);
        assert!(Arc::ptr_eq(
            &observed.region(nested.as_view()).unwrap(),
            &updated.region(nested.as_view()).unwrap()
        ));
        OBSERVED_NODES.with(|count| count.set(0));
        CANDIDATE_NODE_VISITS.with(|count| count.set(0));
        let fresh = DomainObservations::initial(changed.as_view());
        assert!(visited < OBSERVED_NODES.with(|count| count.get()));
        assert!(scanned < CANDIDATE_NODE_VISITS.with(|count| count.get()));
        assert_eq!(updated.regions, fresh.regions);
        assert_eq!(updated.candidates.counts, fresh.candidates.counts);
        assert_eq!(updated.candidates.counts[4], 4);
        assert_eq!(updated.epsilon_degree, 1);

        let surviving = updated.updated(symbolica::function!(b, &nested).as_view());
        assert_eq!(surviving.candidates.counts[4], 2);
        assert_ne!(surviving.identity_candidates() & super::super::EPSILON, 0);
        let removed = surviving.updated(x.as_view());
        assert_eq!(removed.candidates.counts[4], 0);
        assert_eq!(removed.identity_candidates(), 0);
    }

    #[test]
    fn replacement_skip_retains_compound_indices_callbacks_and_opaque_metadata() {
        use crate::shorthands::schoonschip::CANDIDATE_NODE_VISITS;
        use spenso::structure::slot::ParseableAind;
        crate::test_support::test_initialize();
        let label = spenso::index_symbol!("cached_observation::hedge");
        let scope = symbolica::symbol!("cached_observation::scope_");
        let indices = std::array::from_fn::<_, 4, _>(|axis| {
            AbstractIndex::Named(label.into(), 37, axis).scoped(scope)
        });
        let ports = indices.map(|index| spenso::mink!(4, index.to_atom()));
        let epsilon = symbolica::function!(
            *crate::epsilon::EPSILON_SYMBOL,
            &ports[0],
            &ports[1],
            &ports[2],
            &ports[3]
        );
        let callback = spenso::tensor_symbol!("cached_observation::callback", norm = |_, _| {});
        let tensor = spenso::tensor_symbol!("cached_observation::T");
        let dimension =
            symbolica::function!(symbolica::symbol!("cached_observation::dimension"), 7);
        let opaque_port = spenso::structure::representation::Minkowski {}
            .to_symbolic([dimension, indices[0].to_atom()]);
        let unchanged = epsilon + symbolica::function!(callback, &ports[0]);
        let first = symbolica::symbol!("cached_observation::first");
        let second = symbolica::symbol!("cached_observation::second");
        let original = symbolica::function!(first, &unchanged);
        let initial = DomainObservations::initial(original.as_view());
        let changed = symbolica::function!(first, &unchanged)
            + symbolica::function!(
                second,
                &unchanged,
                symbolica::function!(tensor, opaque_port)
            );
        CANDIDATE_NODE_VISITS.with(|count| count.set(0));
        let updated = initial.updated(changed.as_view());
        let visits = CANDIDATE_NODE_VISITS.with(|count| count.get());
        CANDIDATE_NODE_VISITS.with(|count| count.set(0));
        let fresh = DomainObservations::initial(changed.as_view());
        assert!(visits < CANDIDATE_NODE_VISITS.with(|count| count.get()));
        assert_eq!(updated.regions, fresh.regions);
        assert_eq!(updated.candidates.counts, fresh.candidates.counts);
        assert_eq!(updated.reserved_indices, fresh.reserved_indices);
        assert_eq!(updated.reserved_indices, HashSet::from(indices));
        assert!(!updated.candidates.complete && !updated.candidates.intrinsic);
        assert_eq!(updated.candidates.counts[4], 2);
        assert!(updated.candidates.repeated_indices);

        let survivor = updated.updated(symbolica::function!(second, &unchanged).as_view());
        assert_eq!(survivor.candidates.counts[4], 1);
        assert!(!survivor.candidates.intrinsic);
        assert!(!survivor.region(unchanged.as_view()).unwrap().intrinsic);
    }

    #[test]
    fn chain_admission_observes_dimensions_variance_and_surviving_regions() {
        crate::test_support::test_initialize();
        let rep = LibraryRep::new_dual("chain_observation::R").unwrap();
        let r = rep.new_rep(3);
        let r4 = rep.new_rep(4);
        let a = SPENSO_TAG.tensor_symbol("chain_observation::A");
        let b = SPENSO_TAG.tensor_symbol("chain_observation::B");
        let first = r.to_symbolic([Atom::num(1)]);
        let compatible = r.dual().to_symbolic([Atom::num(2)]);
        let same_variance = r.to_symbolic([Atom::num(2)]);
        let other_dimension = r4.dual().to_symbolic([Atom::num(2)]);
        let matrix = |head, right: &Atom| symbolica::function!(head, &first, right);
        for right in [&same_variance, &other_dimension] {
            let expression = matrix(a, right);
            assert!(!DomainObservations::initial(expression.as_view()).has_chain_channel(rep));
        }
        let metric = symbolica::function!(ETS.metric, &first, &compatible);
        let first = matrix(a, &compatible);
        let second = matrix(b, &compatible);
        let expression = &first + &second;
        let observed = DomainObservations::initial(expression.as_view());
        let initial = INITIAL_SCANS.with(|count| count.get());
        assert!(observed.has_chain_channel(rep));
        let surviving = observed.updated((&metric + second).as_view());
        assert!(surviving.has_chain_channel(rep));
        let finished = surviving.updated((&metric * Atom::num(2)).as_view());
        assert!(!finished.has_chain_channel(rep));
        assert_eq!(INITIAL_SCANS.with(|count| count.get()), initial);
    }

    #[test]
    fn terminal_polynomial_preserves_open_ports_without_fabricating_scalar_closure() {
        crate::test_support::test_initialize();
        let expression = spenso::g!(spenso::mink!(4, 98928), spenso::mink!(4, 98929));
        let tensor = SymbolicTensor::infer(expression).unwrap();
        let observed = DomainObservations::terminal_polynomial(&tensor.structure, true);
        assert!(observed.is_terminal_polynomial());
        assert!(observed.excludes_internal_connections());
        assert!(!observed.is_closed_scalar());
        assert!(!observed.can_certify_scalar());
        assert_eq!(observed.max_indices, 2);
        assert_eq!(observed.reserved_indices.len(), 2);
        assert_eq!(observed.representations.len(), 1);
        assert_eq!(observed.identity_candidates(), 0);
        assert!(observed.needs_dot_normalization());
        assert!(observed.excludes_contraction_sources(Default::default()));
        assert!(!observed.candidates.complete);
        assert!(!observed.candidates.traversal_complete);
        assert!(observed.region(tensor.expression.as_view()).is_none());

        let epsilon = symbolica::function!(*crate::epsilon::EPSILON_SYMBOL, Atom::num(1));
        let changed = observed.updated(epsilon.as_view());
        assert!(!changed.is_terminal_polynomial());
        assert!(!changed.excludes_internal_connections());
        assert_ne!(changed.identity_candidates() & super::super::EPSILON, 0);
    }

    #[test]
    fn terminal_product_reuses_spectators_without_inventing_leaf_inventory() {
        crate::test_support::test_initialize();
        let ports = [98941, 98942, 98943, 98944].map(|index| spenso::mink!(4, Atom::num(index)));
        assert_eq!(ports.iter().collect::<HashSet<_>>().len(), 4);
        let [a, b, c, d] = ports;
        let polynomial =
            spenso::g!(&a, &b) * spenso::g!(&c, &d) + spenso::g!(&a, &c) * spenso::g!(&b, &d);
        let selected = SymbolicTensor::infer(polynomial).unwrap();
        let terminal = DomainObservations::terminal_polynomial(&selected.structure, false);
        let first =
            SymbolicTensor::infer(crate::color_t!([8, 98945], [3, 98946], [3, 98947])).unwrap();
        let second =
            SymbolicTensor::infer(crate::color_t!([8, 98948], [3, 98949], [3, 98950])).unwrap();
        let spectators = [first, second];
        let first_region = spectators[0]
            .reduction_observations()
            .region(spectators[0].expression.as_view())
            .unwrap();
        spectators[1].reduction_observations();
        let expression =
            &selected.expression * &spectators[0].expression * &spectators[1].expression;
        let combined = SymbolicTensor::infer(expression).unwrap();
        let scans = (
            INITIAL_SCANS.with(|count| count.get()),
            REPLACEMENT_SCANS.with(|count| count.get()),
        );
        let observed = DomainObservations::compose_terminal_product(
            combined.expression.as_view(),
            &combined.structure,
            selected.expression.as_view(),
            &terminal,
            &spectators,
        )
        .unwrap();
        assert_eq!(
            scans,
            (
                INITIAL_SCANS.with(|count| count.get()),
                REPLACEMENT_SCANS.with(|count| count.get())
            )
        );
        assert_eq!(observed.candidates.counts[18], 2);
        assert_eq!(observed.identity_candidates(), super::super::COLOR);
        assert!(observed.excludes_internal_connections());
        assert!(Arc::ptr_eq(
            &first_region,
            &observed.region(spectators[0].expression.as_view()).unwrap()
        ));
        assert!(
            observed
                .region(selected.expression.as_view())
                .unwrap()
                .any_leaf(|_| false)
                .is_none()
        );
        assert!(
            observed
                .region(spectators[0].expression.as_view())
                .unwrap()
                .any_leaf(|_| false)
                .is_some()
        );

        let survivor = &selected.expression * &spectators[1].expression;
        let updated = observed.updated(survivor.as_view());
        assert_eq!(updated.candidates.counts[18], 1);
        assert_eq!(updated.identity_candidates(), super::super::COLOR);
        assert_eq!(
            updated.changed_identity_families(&observed),
            Some(super::super::COLOR)
        );
        assert!(!updated.excludes_internal_connections());
        assert_eq!(
            scans,
            (
                INITIAL_SCANS.with(|count| count.get()),
                REPLACEMENT_SCANS.with(|count| count.get())
            )
        );
    }

    #[test]
    fn terminal_scalar_product_keeps_structural_completion_beside_color_invariants() {
        use crate::tensor::{AlgebraContraction, AlgebraSettings, ReductionStatus};
        let reps = crate::test_support::test_initialize();
        let selected = SymbolicTensor::infer(
            spenso::dot!(spenso::p!(spenso::mink!(4)), spenso::q!(spenso::mink!(4)))
                + spenso::dot!(spenso::p!(spenso::mink!(4)), spenso::p!(spenso::mink!(4))),
        )
        .unwrap();
        let ports = [98961, 98962, 98963].map(|index| reps.coad_da.to_symbolic([Atom::num(index)]));
        let color = SymbolicTensor::infer(spenso::trace_sym!(
            reps.cof_nc.to_symbolic([] as [Atom; 0]);
            ports.iter().chain(&ports).map(|port| crate::color_t!(port))
        ))
        .unwrap();
        let combined = SymbolicTensor::infer(&selected.expression * &color.expression).unwrap();
        let facts = DomainObservations::compose_terminal_product(
            combined.expression.as_view(),
            &combined.structure,
            selected.expression.as_view(),
            &DomainObservations::closed_scalar(false),
            std::slice::from_ref(&color),
        )
        .unwrap();
        assert!(!facts.candidates.complete && !facts.candidates.traversal_complete);
        assert!(
            facts
                .region(selected.expression.as_view())
                .unwrap()
                .any_leaf(|_| false)
                .is_none()
        );
        assert_eq!(facts.identity_candidates(), super::super::COLOR);
        assert!(facts.excludes_contraction_sources(Default::default()));
        // A changed spectator must reuse the scalar certificate without making
        // its unenumerated leaves look like a newly scanned expression.
        let changed_expression =
            &combined.expression * Atom::var(symbolica::symbol!("terminal_color_weight"));
        let changed = facts.updated(changed_expression.as_view());
        assert!(changed.excludes_contraction_sources(Default::default()));
        assert!(
            changed
                .region(selected.expression.as_view())
                .unwrap()
                .any_leaf(|_| false)
                .is_none()
        );

        let cached = SymbolicTensor::from_validated_parts(
            combined.expression.clone(),
            combined.structure.clone(),
        );
        cached
            .work
            .get_or_init()
            .observations
            .set(Arc::new(facts))
            .unwrap();
        let settings = AlgebraSettings {
            contract: AlgebraContraction::Dots,
            ..Default::default()
        };
        for result in [
            cached.contract(Default::default()).unwrap(),
            cached.simplify_algebra(&settings).unwrap(),
        ] {
            assert_eq!(result.expression, combined.expression);
            assert_eq!(result.structure, combined.structure);
            assert_eq!(result.reduction_status(), ReductionStatus::Complete);
            let repeated = result.simplify_algebra(&settings).unwrap();
            assert_eq!(repeated, result);
            assert_eq!(repeated.reduction_status(), ReductionStatus::Complete);
            let admitted = SymbolicTensor::infer(result.expression.clone())
                .unwrap()
                .simplify_algebra(&settings)
                .unwrap();
            assert_eq!(admitted, result);
            assert_eq!(admitted.reduction_status(), ReductionStatus::Complete);
        }
    }

    #[test]
    fn terminal_product_retains_nested_scalar_scopes_without_rescanning() {
        crate::test_support::test_initialize();
        let [a, b, c, d] =
            [99101, 99102, 99103, 99104].map(|index| spenso::mink!(4, Atom::num(index)));
        let first_weight = symbolica::parse_lit!((scope_weight_x + scope_weight_y) ^ 10);
        let second_weight = symbolica::parse_lit!((scope_weight_z + scope_weight_t) ^ 9);
        let spectators = [
            SymbolicTensor::infer(&first_weight * spenso::p!(&a) + spenso::q!(&a)).unwrap(),
            SymbolicTensor::infer(&second_weight * spenso::p!(&c) + spenso::q!(&c)).unwrap(),
        ];
        let selected = SymbolicTensor::infer(
            spenso::g!(&a, &b) * spenso::g!(&c, &d) + spenso::g!(&a, &c) * spenso::g!(&b, &d),
        )
        .unwrap();
        let terminal = DomainObservations::terminal_polynomial(&selected.structure, false);
        let combined = SymbolicTensor::infer(
            &selected.expression * &spectators[0].expression * &spectators[1].expression,
        )
        .unwrap();
        let weights = [first_weight, second_weight];
        let source_regions = std::array::from_fn::<_, 2, _>(|i| {
            spectators[i]
                .reduction_observations()
                .region(weights[i].as_view())
                .unwrap()
        });
        let scans = (
            INITIAL_SCANS.with(|count| count.get()),
            REPLACEMENT_SCANS.with(|count| count.get()),
        );
        let observed = DomainObservations::compose_terminal_product(
            combined.expression.as_view(),
            &combined.structure,
            selected.expression.as_view(),
            &terminal,
            &spectators,
        )
        .unwrap();
        assert!(!observed.excludes_internal_connections());
        for (weight, source) in weights.iter().zip(source_regions) {
            let retained = observed.region(weight.as_view()).unwrap();
            assert!(retained.certifies_scalar_interface_syntax());
            assert!(Arc::ptr_eq(&source, &retained));
        }
        assert_eq!(
            scans,
            (
                INITIAL_SCANS.with(|count| count.get()),
                REPLACEMENT_SCANS.with(|count| count.get())
            )
        );
    }

    #[test]
    fn terminal_product_does_not_hide_new_connections_or_normalized_factors() {
        crate::test_support::test_initialize();
        let ports = [98951, 98952, 98953, 98954].map(|index| spenso::mink!(4, Atom::num(index)));
        assert_eq!(ports.iter().collect::<HashSet<_>>().len(), 4);
        let [a, b, c, d] = ports;
        let polynomial =
            spenso::g!(&a, &b) * spenso::g!(&c, &d) + spenso::g!(&a, &c) * spenso::g!(&b, &d);
        let selected = SymbolicTensor::infer(polynomial).unwrap();
        let terminal = DomainObservations::terminal_polynomial(&selected.structure, false);
        let vector = SymbolicTensor::infer(spenso::p!(&a)).unwrap();
        let combined = SymbolicTensor::infer(&selected.expression * &vector.expression).unwrap();
        let observed = DomainObservations::compose_terminal_product(
            combined.expression.as_view(),
            &combined.structure,
            selected.expression.as_view(),
            &terminal,
            std::slice::from_ref(&vector),
        )
        .unwrap();
        assert!(!observed.excludes_internal_connections());
        assert!(!observed.excludes_contraction_sources(Default::default()));
        assert!(observed.candidates.repeated_indices);
        assert!(
            observed
                .region(selected.expression.as_view())
                .unwrap()
                .contraction_sources(Default::default())
        );
        assert!(
            DomainObservations::compose_terminal_product(
                selected.expression.pow(2).as_view(),
                &selected.structure,
                selected.expression.as_view(),
                &terminal,
                &[],
            )
            .is_none()
        );
    }

    #[test]
    fn scalar_certificate_excludes_work_without_fabricating_regional_inventory() {
        crate::test_support::test_initialize();
        let observed = DomainObservations::closed_scalar(true);
        assert!(observed.is_closed_scalar());
        assert!(observed.needs_dot_normalization());
        assert_eq!(observed.identity_candidates(), 0);
        assert!(observed.excludes_contraction_sources(Default::default()));
        assert!(!observed.candidates.complete);
        assert!(!observed.candidates.traversal_complete);

        let replacement = spenso::p!(spenso::mink!(4, 98925));
        let changed = observed.updated(replacement.as_view());
        assert!(!changed.is_closed_scalar());
        assert!(!changed.can_certify_scalar());
        assert!(!changed.excludes_contraction_sources(Default::default()));
        assert!(changed.region(replacement.as_view()).is_some());
    }

    #[test]
    fn scalar_region_certification_reuses_only_the_selected_spectator() {
        crate::test_support::test_initialize();
        let x = Atom::var(symbolica::symbol!("scalar_region::x"));
        let spectator = &x + Atom::one();
        let tensor = spenso::p!(spenso::mink!(4, 98926));
        let expression = &spectator * &tensor;
        let observed = DomainObservations::initial(expression.as_view());
        let scans = INITIAL_SCANS.with(|count| count.get());
        let certified = observed.certify_scalar_region(spectator.as_view()).unwrap();
        assert!(certified.is_closed_scalar());
        assert!(!certified.needs_dot_normalization());
        assert_eq!(INITIAL_SCANS.with(|count| count.get()), scans);
        assert!(observed.certify_scalar_region(tensor.as_view()).is_none());
        assert!(observed.certify_scalar_region(x.as_view()).is_none());
    }

    #[test]
    fn scalar_identity_powers_do_not_hide_compact_tensor_interfaces() {
        let reps = crate::test_support::test_initialize();
        let casimir = crate::color::CS.cas(Atom::num(2), reps.coad_da.to_symbolic([]));
        let x = Atom::var(symbolica::symbol!("scalar_power_observation::x"));
        for expression in [casimir.pow(2), (&x + &casimir).pow(3)] {
            let tensor = SymbolicTensor::infer(expression.clone()).unwrap();
            let observed = tensor.reduction_observations();
            assert!(
                !observed
                    .region(expression.as_view())
                    .unwrap()
                    .has_indexed_powers()
            );
            assert!(observed.excludes_internal_connections());
            assert_ne!(observed.identity_candidates() & super::super::COLOR, 0);
            assert!(!observed.can_certify_scalar());
        }

        let compact = reps.mink_d.to_symbolic([]);
        let tensor = spenso::tensor_symbol!("scalar_power_observation::T");
        let vector = spenso::p!(&compact);
        // Inspect the written form before intake lowers unresolved powers.
        for expression in [symbolica::function!(tensor, &compact).pow(2), vector.pow(2)] {
            let observed = DomainObservations::initial(expression.as_view());
            assert!(
                observed
                    .region(expression.as_view())
                    .unwrap()
                    .has_indexed_powers()
            );
            assert!(!observed.can_certify_scalar());
        }
        let dot = spenso::g!(spenso::p!(&compact), spenso::q!(&compact)).pow(2);
        let observed = DomainObservations::initial(dot.as_view());
        assert!(!observed.region(dot.as_view()).unwrap().has_indexed_powers());
        assert!(observed.can_certify_scalar());
    }

    #[test]
    fn admitted_index_identity_does_not_authorize_algebra_or_invalidate_observations() {
        use spenso::structure::slot::ParseableAind;
        crate::test_support::test_initialize();
        let named = spenso::index_symbol!("index_observation::hedge");
        let scope = symbolica::symbol!("index_observation::scope_");
        let tensor = spenso::tensor_symbol!("index_observation::T");
        for index in [
            AbstractIndex::Named(named.into(), 13, 1),
            AbstractIndex::Named(named.into(), 13, 1).scoped(scope),
            AbstractIndex::Symbol(AGS.gamma.into()),
            AbstractIndex::Symbol(crate::color::CS.f.into()),
            AbstractIndex::Symbol((*crate::epsilon::EPSILON_SYMBOL).into()),
            AbstractIndex::Symbol(SPENSO_TAG.trace.into()),
        ] {
            let port = spenso::mink!(4, index.to_atom());
            let source = SymbolicTensor::infer(symbolica::function!(tensor, &port)).unwrap();
            let observed = source.reduction_observations();
            assert!(observed.candidates.complete && observed.candidates.intrinsic);
            assert_eq!(observed.identity_candidates(), 0);
            assert_eq!(observed.reserved_indices, HashSet::from([index]));
            assert!(observed.excludes_contraction_sources(Default::default()));
            let result = source
                .simplify_algebra(&super::super::AlgebraSettings::hep())
                .unwrap();
            assert_eq!(result.expression, source.expression);
            assert_eq!(result.structure, source.structure);
            assert_eq!(
                result.reduction_status(),
                super::super::ReductionStatus::Complete
            );
            let again = result
                .simplify_algebra(&super::super::AlgebraSettings::hep())
                .unwrap();
            assert_eq!(again.expression, source.expression);
            assert_eq!(
                again.reduction_status(),
                super::super::ReductionStatus::Complete
            );
        }
    }

    #[test]
    fn external_incidence_proof_accepts_compound_labels_and_scalar_powers() {
        let reps = crate::test_support::test_initialize();
        let label = spenso::index_symbol!("external_incidence::hedge");
        let [a, b, c, d] = std::array::from_fn(|axis| {
            reps.mink_d
                .to_symbolic([symbolica::function!(label, 91, axis)])
        });
        let x = Atom::var(symbolica::symbol!("external_incidence::x"));
        let scalar = (&x + Atom::one()).pow(3);
        let polynomial =
            spenso::g!(&a, &b) * spenso::g!(&c, &d) + spenso::g!(&a, &c) * spenso::g!(&b, &d);
        let tensor = SymbolicTensor::infer(&scalar * &polynomial).unwrap();
        let observed = tensor.reduction_observations();
        assert!(observed.candidates.complete && observed.candidates.intrinsic);
        assert!(observed.excludes_internal_connections());
        assert!(!observed.is_terminal_polynomial());
        assert!(!observed.candidates.repeated_indices);
        assert_eq!(observed.max_indices, 4);
        super::super::super::collection::SHALLOW_BUILDS.with(|count| count.set(0));
        let contracted = tensor.contract(Default::default()).unwrap();
        assert_eq!(contracted.expression, tensor.expression);
        assert_eq!(contracted.structure, tensor.structure);
        assert_eq!(
            contracted.reduction_status(),
            super::super::ReductionStatus::Complete
        );
        super::super::super::collection::SHALLOW_BUILDS.with(|count| assert_eq!(count.get(), 0));

        let changed = tensor
            .with_identity_result((&x + Atom::num(2)).pow(4) * polynomial, None)
            .unwrap();
        assert!(
            changed
                .reduction_observations()
                .excludes_internal_connections()
        );

        // This proof excludes connections, not gamma identities.
        let left = reps.bis4.to_symbolic([Atom::num(98931)]);
        let right = reps.bis4.to_symbolic([Atom::num(98932)]);
        let gamma = SymbolicTensor::infer(crate::gamma!(&left, &right, &a)).unwrap();
        let observed = gamma.reduction_observations();
        assert!(observed.excludes_internal_connections());
        assert_ne!(observed.identity_candidates() & super::super::GAMMA, 0);
    }

    #[test]
    fn external_incidence_proof_requires_admission_and_no_hidden_connections() {
        crate::test_support::test_initialize();
        let a = spenso::mink!(4, 98933);
        let b = spenso::mink!(4, 98934);
        let c = spenso::mink!(4, 98935);
        let tensor = SymbolicTensor::infer(spenso::g!(&b, &c)).unwrap();
        let admitted = SymbolicTensor::from_declared_parts(
            tensor.expression.clone(),
            tensor.structure.clone(),
        )
        .unwrap();
        assert!(
            admitted
                .reduction_observations()
                .excludes_internal_connections()
        );

        let internal = SymbolicTensor::infer(
            spenso::g!(&b, &c) + spenso::p!(&a) * spenso::q!(&a) * spenso::g!(&b, &c),
        )
        .unwrap();
        assert!(
            !internal
                .reduction_observations()
                .excludes_internal_connections()
        );
        assert!(
            internal
                .reduction_observations()
                .candidates
                .repeated_indices
        );
        let indexed_power = SymbolicTensor::infer(spenso::p!(&a).pow(2)).unwrap();
        assert!(
            !indexed_power
                .reduction_observations()
                .excludes_internal_connections()
        );
        let unresolved = SymbolicTensor::infer(spenso::p!(spenso::mink!(4))).unwrap();
        assert!(
            !unresolved
                .reduction_observations()
                .excludes_internal_connections()
        );
    }

    #[test]
    fn changed_scalar_factor_reuses_sum_incidence_without_an_initial_rescan() {
        crate::test_support::test_initialize();
        let a = spenso::mink!(4, 98921);
        let b = spenso::mink!(4, 98922);
        let c = spenso::mink!(4, 98923);
        let d = spenso::mink!(4, 98924);
        let x = Atom::var(symbolica::symbol!("incidence_reuse::x"));
        let y = Atom::var(symbolica::symbol!("incidence_reuse::y"));
        let free_sum =
            spenso::g!(&a, &b) * spenso::g!(&c, &d) + spenso::g!(&a, &c) * spenso::g!(&b, &d);
        let source = SymbolicTensor::infer(&x * &free_sum).unwrap();
        let before = source.reduction_observations();
        let leaf = Arc::clone(before.regions.get(free_sum.as_view().get_data()).unwrap());
        let initial_scans = INITIAL_SCANS.with(|count| count.get());
        let changed = source.with_identity_result(&y * &free_sum, None).unwrap();
        changed.observe_replacement(&source);
        let after = changed.reduction_observations();
        assert_eq!(INITIAL_SCANS.with(|count| count.get()), initial_scans);
        assert!(Arc::ptr_eq(
            &leaf,
            after.regions.get(free_sum.as_view().get_data()).unwrap()
        ));
        assert_eq!(after.max_indices, 4);
        assert!(!after.candidates.repeated_indices);
        assert!(
            after
                .regions
                .values()
                .map(|region| region.indices)
                .sum::<usize>()
                > 4
        );

        // A scalar-interface leaf may still contain a genuine internal pair.
        // Taking the maximum over alternatives must retain that branch's work.
        let open_sum = spenso::g!(&c, &d) + spenso::p!(&a) * spenso::q!(&a) * spenso::g!(&c, &d);
        let source = SymbolicTensor::infer(&x * &open_sum).unwrap();
        source.reduction_observations();
        let changed = source.with_identity_result(&y * &open_sum, None).unwrap();
        changed.observe_replacement(&source);
        assert_eq!(changed.reduction_observations().max_indices, 4);
        assert!(changed.reduction_observations().candidates.repeated_indices);
    }
}
