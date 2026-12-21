//! Splitting of large or formal-separable product families into sub-families.

use std::borrow::Cow;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::mem;
use std::sync::Arc;

use color_eyre::Result;
use idenso::tensor::SymbolicTensor;
use spenso::network::parsing::{AtomStructureExt, StrictTensorFilter};
use spenso::shadowing::{ANTISYM, CYCLIC, SYM};
use spenso::structure::IndexedStructure;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::representation::{LibraryRep, RepName};
use spenso::structure::slot::{IsAbstractSlot, Slot};
use symbolica::evaluate::InliningPolicy;
use symbolica::prelude::*;

use crate::debug_tags;
use crate::integrands::process::ParamBuilder;
use crate::integrands::process::param_builder::FnMapEntry;
use crate::processes::NumeratorFamilySplit;

use super::catalog::{FamilyCatalog, FamilyKey, is_lorentz_rep, open_interface_component_count};
use super::{FamilySymbols, is_structural_function};

/// Maximum open-interface component count targeted when splitting a large
/// disconnected or Lorentz-bridged open-index numerator family.
const MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS: usize = 64;

/// Index slot identified by its base representation and abstract index.
pub(crate) type SlotKey = (LibraryRep, AbstractIndex);

/// Family calls and slots of the caller atoms of a family split.
struct FamilyCallSurvey<'a> {
    catalog: &'a FamilyCatalog,
    record_call_tuples: bool,
    /// Families called anywhere in the caller atoms.
    referenced: HashSet<usize>,
    /// Distinct argument tuples of every call, collected for the Tier 3 guard.
    call_tuples: HashMap<usize, HashSet<Vec<Atom>>>,
    /// Families whose bridges the caller could not contract exactly twice: a
    /// call inside a power or a scalar function, such as a conditional, or calls
    /// in two factors of one product at any depth.
    blocked_from_bridge_split: HashSet<usize>,
    /// Slots of the caller atoms.
    slots: HashSet<SlotKey>,
}

impl<'a> FamilyCallSurvey<'a> {
    fn new(catalog: &'a FamilyCatalog, record_call_tuples: bool) -> Self {
        Self {
            catalog,
            record_call_tuples,
            referenced: HashSet::new(),
            call_tuples: HashMap::new(),
            blocked_from_bridge_split: HashSet::new(),
            slots: HashSet::new(),
        }
    }

    fn visit_all<'b>(&mut self, views: impl Iterator<Item = AtomView<'b>>) -> HashSet<usize> {
        let mut called = HashSet::new();
        for view in views {
            called.extend(self.visit(view));
        }
        called
    }

    /// Record the calls and slots in `view` and return the families it calls.
    fn visit(&mut self, view: AtomView<'_>) -> HashSet<usize> {
        if let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(view) {
            self.slots.insert((slot.rep_name().base(), slot.aind()));
            return HashSet::new();
        }
        match view {
            AtomView::Fun(call) => {
                let mut called = HashSet::new();
                for arg in call.iter() {
                    for family in self.visit(arg) {
                        // Structural functions such as `trace`/`chain` multiply
                        // their arguments, so calls in two arguments share bridges.
                        if !called.insert(family) {
                            self.blocked_from_bridge_split.insert(family);
                        }
                    }
                }
                let is_family_call = self.catalog.is_family_head(call.get_symbol());
                if is_family_call || !is_structural_function(view) {
                    // The tensor network never contracts a bridge inside a scalar
                    // function or a family call, registered or not.
                    self.blocked_from_bridge_split.extend(&called);
                }
                if is_family_call && let Some(family) = self.catalog.resolve(call) {
                    self.referenced.insert(family);
                    if self.record_call_tuples {
                        self.call_tuples
                            .entry(family)
                            .or_default()
                            .insert(self.catalog.call_args(call));
                    }
                    called.insert(family);
                }
                called
            }
            AtomView::Pow(power) => {
                // A power repeats every call in its base.
                let (base, exponent) = power.get_base_exp();
                let mut called = self.visit(base);
                called.extend(self.visit(exponent));
                self.blocked_from_bridge_split.extend(&called);
                called
            }
            AtomView::Mul(product) => {
                let mut called = HashSet::new();
                for factor in product.iter() {
                    for family in self.visit(factor) {
                        // Calls in two factors would share every bridge index.
                        if !called.insert(family) {
                            self.blocked_from_bridge_split.insert(family);
                        }
                    }
                }
                called
            }
            AtomView::Add(sum) => self.visit_all(sum.iter()),
            _ => HashSet::new(),
        }
    }
}

/// Union-find over factor positions whose roots are the smallest members.
struct DisjointSet {
    parent: Vec<usize>,
}

impl DisjointSet {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
        }
    }

    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }

    fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra != rb {
            if ra < rb {
                self.parent[rb] = ra;
            } else {
                self.parent[ra] = rb;
            }
        }
    }
}

/// Reason a Tier 2 or Tier 3 family split was declined, for diagnostics.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SplitDeclineReason {
    /// The family body is not a product.
    NotMul,
    /// A caller cannot contract the family bridges exactly twice.
    BlockedFromBridgeSplit,
    /// Fewer than two tensor factors remain beside the bridge metrics.
    TooFewChainIndices,
    /// The chain factors form a single Lorentz-linked group.
    SingleTier2Group,
    /// The factors depend on the formals of fewer than two classes.
    SingleFormalClass,
    /// A formal-free metric touches no class.
    UnownedMetric,
    /// A part body has invalid chain-like nesting.
    InvalidChainNesting,
    /// The index structure of a part body could not be inferred.
    InferIndexedFailed,
    /// A part interface has a dimension that does not fit in `usize`.
    NoDim,
    /// A Tier 2 part interface is not smaller than both bounds.
    SubDimExceeded,
    /// A Tier 3 class interface exceeds `MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS`.
    ClassInterfaceExceeded,
    /// A part slot is neither an original port nor a private Lorentz bridge.
    NonLorentzOrCollidingBridge,
    /// A Tier 2 bridge metric slot is neither an original port nor a private
    /// Lorentz bridge.
    BridgeMetricSlotInvalid,
    /// The parts do not cover every port once and every bridge exactly twice.
    BridgeCountMismatch,
}

impl SplitDeclineReason {
    pub(crate) fn as_str(self) -> &'static str {
        match self {
            Self::NotMul => "not_mul",
            Self::BlockedFromBridgeSplit => "blocked_from_bridge_split",
            Self::TooFewChainIndices => "too_few_chain_indices",
            Self::SingleTier2Group => "single_tier2_group",
            Self::SingleFormalClass => "single_formal_class",
            Self::UnownedMetric => "unowned_metric",
            Self::InvalidChainNesting => "invalid_chain_nesting",
            Self::InferIndexedFailed => "infer_indexed_failed",
            Self::NoDim => "no_dim",
            Self::SubDimExceeded => "sub_dim_exceeded",
            Self::ClassInterfaceExceeded => "class_interface_exceeded",
            Self::NonLorentzOrCollidingBridge => "non_lorentz_or_colliding_bridge",
            Self::BridgeMetricSlotInvalid => "bridge_metric_slot_invalid",
            Self::BridgeCountMismatch => "bridge_count_mismatch",
        }
    }
}

/// Admissibility of the slots of split parts: each is an original port or an
/// internal Lorentz bridge that the caller contracts exactly once.
#[derive(Clone, Copy)]
struct BridgeRules<'a> {
    /// Open ports of the original family.
    ports: &'a HashSet<SlotKey>,
    /// Slots of caller atoms and of every family interface.
    reserved: &'a HashSet<SlotKey>,
    /// Number of referenced family bodies in which each slot occurs.
    definition_slot_counts: &'a HashMap<SlotKey, usize>,
}

impl<'a> BridgeRules<'a> {
    /// Whether `key` may join two parts: a Lorentz index in no caller atom,
    /// interface or other referenced family.
    fn admits_bridge(&self, key: &SlotKey) -> bool {
        is_lorentz_rep(key.0)
            && !self.reserved.contains(key)
            && self
                .definition_slot_counts
                .get(key)
                .is_none_or(|&count| count <= 1)
    }

    fn validator(self) -> BridgeValidator<'a> {
        BridgeValidator {
            rules: self,
            seen_ports: 0,
            bridge_counts: HashMap::new(),
            bridge_dims: HashMap::new(),
        }
    }
}

/// Port and bridge occurrences across the parts of one family split.
struct BridgeValidator<'a> {
    rules: BridgeRules<'a>,
    seen_ports: usize,
    bridge_counts: HashMap<SlotKey, usize>,
    /// Dimension of each bridge recorded with a known dimension.
    bridge_dims: HashMap<SlotKey, usize>,
}

impl BridgeValidator<'_> {
    /// Count one part slot as an original port or a bridge end, recording the
    /// bridge dimension when `dim` is known.
    fn record(&mut self, key: SlotKey, dim: Option<usize>) -> Result<(), SplitDeclineReason> {
        if self.rules.ports.contains(&key) {
            self.seen_ports += 1;
        } else if self.rules.admits_bridge(&key) {
            *self.bridge_counts.entry(key).or_default() += 1;
            if let Some(dim) = dim {
                self.bridge_dims.insert(key, dim);
            }
        } else {
            return Err(SplitDeclineReason::NonLorentzOrCollidingBridge);
        }
        Ok(())
    }

    /// Count every logical slot of a part body with its dimension.
    fn record_tensor(
        &mut self,
        tensor: &SymbolicTensor<IndexedStructure>,
    ) -> Result<(), SplitDeclineReason> {
        for slot in tensor.structure().logical_slots() {
            let dim = usize::try_from(slot.dim()).unwrap_or(usize::MAX);
            self.record((slot.rep_name().base(), slot.aind()), Some(dim))?;
        }
        Ok(())
    }

    /// Require `expected_ports` port occurrences and every bridge exactly twice,
    /// so the caller contraction reproduces the original body.
    fn finish(&self, expected_ports: usize) -> Result<(), SplitDeclineReason> {
        if self.seen_ports == expected_ports && self.bridge_counts.values().all(|&count| count == 2)
        {
            Ok(())
        } else {
            Err(SplitDeclineReason::BridgeCountMismatch)
        }
    }

    /// Terms of the caller contraction over all bridges with a known dimension.
    fn bridge_components(&self) -> usize {
        self.bridge_dims
            .values()
            .try_fold(1usize, |product, &dim| product.checked_mul(dim))
            .unwrap_or(usize::MAX)
    }
}

/// Factors of one product family body with the slots of each factor.
#[derive(Clone, Copy)]
struct BodyFactors<'a> {
    factors: &'a [AtomView<'a>],
    factor_slots: &'a [Vec<Slot<LibraryRep, AbstractIndex>>],
    /// Positions of the factors carrying at least one slot.
    tensor_indices: &'a [usize],
    formal_args: &'a [Atom],
}

impl BodyFactors<'_> {
    /// Distinct slot keys of a factor in order of first occurrence.
    fn unique_keys(&self, factor_idx: usize) -> Vec<SlotKey> {
        let mut keys = Vec::new();
        for slot in &self.factor_slots[factor_idx] {
            let key = (slot.rep_name().base(), slot.aind());
            if !keys.contains(&key) {
                keys.push(key);
            }
        }
        keys
    }

    fn has_formal(&self, factor_idx: usize) -> bool {
        self.formal_args
            .iter()
            .any(|formal| self.factors[factor_idx].contains(formal))
    }

    fn formal_positions(&self, factor_idx: usize) -> BTreeSet<usize> {
        self.formal_args
            .iter()
            .enumerate()
            .filter(|(_, formal)| self.factors[factor_idx].contains(*formal))
            .map(|(position, _)| position)
            .collect()
    }

    /// Exact index-connected components of the tensor factors, ordered by
    /// their first factor.
    fn connected_components(&self) -> Vec<Vec<usize>> {
        let mut components = DisjointSet::new(self.tensor_indices.len());
        let mut slot_owner = HashMap::<SlotKey, usize>::new();
        for (local, &factor_idx) in self.tensor_indices.iter().enumerate() {
            for slot in &self.factor_slots[factor_idx] {
                let key = (slot.rep_name().base(), slot.aind());
                if let Some(&previous) = slot_owner.get(&key) {
                    components.union(previous, local);
                } else {
                    slot_owner.insert(key, local);
                }
            }
        }
        let mut members = BTreeMap::<usize, Vec<usize>>::new();
        for (local, &factor_idx) in self.tensor_indices.iter().enumerate() {
            members
                .entry(components.find(local))
                .or_default()
                .push(factor_idx);
        }
        members.into_values().collect()
    }

    /// Split the tensor factors into formal-free two-slot Lorentz metrics and
    /// the remaining chain factors.
    fn partition_metrics(&self) -> (Vec<usize>, Vec<usize>) {
        self.tensor_indices
            .iter()
            .copied()
            .partition(|&factor_idx| {
                let keys = self.unique_keys(factor_idx);
                keys.len() == 2
                    && keys.iter().all(|key| is_lorentz_rep(key.0))
                    && !self.has_formal(factor_idx)
            })
    }

    /// Join chain factors sharing a non-Lorentz index, and single-slot Lorentz
    /// vectors with every factor sharing their index.
    fn link_blocks(&self, chain: &[usize]) -> DisjointSet {
        let mut blocks = DisjointSet::new(chain.len());
        let mut non_lorentz_owner = HashMap::<SlotKey, usize>::new();
        let mut lorentz_owners = HashMap::<SlotKey, Vec<(usize, bool)>>::new();
        for (local, &factor_idx) in chain.iter().enumerate() {
            let keys = self.unique_keys(factor_idx);
            // Only attach single-slot Lorentz vectors, such as `Q(e, mu)`, to
            // the factors sharing their index; multi-slot Lorentz propagators
            // and vertices stay independent blocks so they do not fuse separate
            // spinor chains back together.
            let is_vector = matches!(keys.as_slice(), [key] if is_lorentz_rep(key.0));
            for key in keys {
                if !is_lorentz_rep(key.0) {
                    if let Some(&previous) = non_lorentz_owner.get(&key) {
                        blocks.union(previous, local);
                    } else {
                        non_lorentz_owner.insert(key, local);
                    }
                } else {
                    lorentz_owners
                        .entry(key)
                        .or_default()
                        .push((local, is_vector));
                }
            }
        }
        for owners in lorentz_owners.values() {
            if let Some(&(vector, _)) = owners.iter().find(|(_, is_vector)| *is_vector) {
                for &(other, _) in owners {
                    blocks.union(vector, other);
                }
            }
        }
        blocks
    }

    /// Body of one split part and its open interface component count.
    fn part_tensor(
        &self,
        members: &[usize],
    ) -> Result<(SymbolicTensor<IndexedStructure>, usize), SplitDeclineReason> {
        let expr = Atom::product(members.iter().map(|&i| self.factors[i].to_owned()));
        if expr.validate_chain_like_nesting().is_err() {
            return Err(SplitDeclineReason::InvalidChainNesting);
        }
        let tensor = SymbolicTensor::infer_indexed(expr)
            .map_err(|_| SplitDeclineReason::InferIndexedFailed)?;
        let dim = open_interface_component_count(&tensor).ok_or(SplitDeclineReason::NoDim)?;
        Ok((tensor, dim))
    }

    /// Tier 1: bodies of exact index-disjoint components, each with a smaller
    /// interface than `orig_dim` and only original ports as slots.
    fn disjoint_parts(
        &self,
        components: &[Vec<usize>],
        orig_dim: usize,
        ports: &HashSet<SlotKey>,
        port_slots: usize,
    ) -> Option<SplitParts> {
        let mut tensors = Vec::with_capacity(components.len());
        let mut seen_ports = 0usize;
        for members in components {
            let (tensor, dim) = self.part_tensor(members).ok()?;
            if dim >= orig_dim {
                return None;
            }
            let slots = tensor.structure().logical_slots();
            if !slots
                .iter()
                .all(|slot| ports.contains(&(slot.rep_name().base(), slot.aind())))
            {
                return None;
            }
            seen_ports += slots.len();
            tensors.push(tensor);
        }
        (seen_ports == port_slots).then_some(SplitParts {
            bridge_metrics: Vec::new(),
            tensors,
        })
    }
}

/// Bridge metrics kept in the caller prefix and part bodies of a family split.
struct SplitParts {
    bridge_metrics: Vec<Atom>,
    tensors: Vec<SymbolicTensor<IndexedStructure>>,
}

/// Tier 2 outcome with the number of Lorentz-linked groups it found.
struct BridgeSplitAttempt {
    groups: usize,
    outcome: Result<SplitParts, SplitDeclineReason>,
}

/// Body factors and index context of one Tier 2 family split candidate.
struct BridgeSplitFactors<'a> {
    body: BodyFactors<'a>,
    rules: BridgeRules<'a>,
    /// Open interface component count of the original family.
    orig_dim: usize,
    /// Logical slot count of the original family interface.
    port_slots: usize,
}

impl BridgeSplitFactors<'_> {
    /// Split across internal Lorentz bridges into Lorentz-linked groups, each
    /// with an interface smaller than the original and at most
    /// `MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS`; every bridge metric stays in
    /// the caller prefix.
    fn split(&self) -> BridgeSplitAttempt {
        let (metrics, chain) = self.body.partition_metrics();
        if chain.len() < 2 {
            return BridgeSplitAttempt {
                groups: 0,
                outcome: Err(SplitDeclineReason::TooFewChainIndices),
            };
        }
        let mut blocks = self.body.link_blocks(&chain);
        let mut groups = BTreeMap::<usize, Vec<usize>>::new();
        for (local, &factor_idx) in chain.iter().enumerate() {
            groups
                .entry(blocks.find(local))
                .or_default()
                .push(factor_idx);
        }
        let groups = groups.into_values().collect::<Vec<_>>();
        let outcome = if groups.len() < 2 {
            Err(SplitDeclineReason::SingleTier2Group)
        } else {
            self.validate(&groups, &metrics)
        };
        BridgeSplitAttempt {
            groups: groups.len(),
            outcome,
        }
    }

    /// Validate the group bodies and the bridge metrics between them.
    fn validate(
        &self,
        groups: &[Vec<usize>],
        metrics: &[usize],
    ) -> Result<SplitParts, SplitDeclineReason> {
        let mut validator = self.rules.validator();
        let mut tensors = Vec::with_capacity(groups.len());
        for members in groups {
            let (tensor, dim) = self.body.part_tensor(members)?;
            if dim >= self.orig_dim || dim > MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS {
                return Err(SplitDeclineReason::SubDimExceeded);
            }
            validator.record_tensor(&tensor)?;
            tensors.push(tensor);
        }
        let mut bridge_metrics = Vec::with_capacity(metrics.len());
        for &metric in metrics {
            for key in self.body.unique_keys(metric) {
                validator
                    .record(key, None)
                    .map_err(|_| SplitDeclineReason::BridgeMetricSlotInvalid)?;
            }
            bridge_metrics.push(self.body.factors[metric].to_owned());
        }
        validator.finish(self.port_slots)?;
        Ok(SplitParts {
            bridge_metrics,
            tensors,
        })
    }
}

/// Tier 3 partition of a product family body into classes of factors that
/// share sign formals, contracted over internal Lorentz bridges.
pub(crate) struct FormalSupportClasses {
    /// Formal-free Lorentz metrics joining two classes, kept in the caller prefix.
    pub(crate) bridge_metrics: Vec<Atom>,
    /// Class bodies; each open interface has at most
    /// `MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS` components.
    pub(crate) classes: Vec<SymbolicTensor<IndexedStructure>>,
    /// Sorted formal positions each class body depends on.
    pub(crate) class_formals: Vec<Vec<usize>>,
    /// Terms of the caller contraction over all bridge indices.
    pub(crate) bridge_components: usize,
}

impl FormalSupportClasses {
    /// Distinct calls the classes receive together once every family call
    /// is projected onto the formals of each class.
    fn projected_calls(&self, call_tuples: &HashSet<Vec<Atom>>) -> usize {
        self.class_formals
            .iter()
            .map(|positions| {
                call_tuples
                    .iter()
                    .map(|tuple| {
                        positions
                            .iter()
                            .map(|&position| tuple[position].clone())
                            .collect::<Vec<_>>()
                    })
                    .collect::<HashSet<_>>()
                    .len()
            })
            .sum()
    }
}

/// Body factors and index context of one Tier 3 family split candidate.
pub(crate) struct FormalSupportFactors<'a> {
    pub(crate) factors: &'a [AtomView<'a>],
    pub(crate) factor_slots: &'a [Vec<Slot<LibraryRep, AbstractIndex>>],
    pub(crate) tensor_indices: &'a [usize],
    pub(crate) formal_args: &'a [Atom],
    /// Open ports of the original family.
    pub(crate) ports: &'a HashSet<SlotKey>,
    /// Slots of caller atoms and of every family interface.
    pub(crate) reserved: &'a HashSet<SlotKey>,
    /// Number of referenced family bodies in which each slot occurs.
    pub(crate) definition_slot_counts: &'a HashMap<SlotKey, usize>,
}

impl FormalSupportFactors<'_> {
    /// Partition the tensor factors by formal support.
    ///
    /// Factors sharing a non-Lorentz index, and single-slot Lorentz vectors
    /// with their partners, form blocks. Blocks sharing a formal form a class.
    /// Formal-free blocks join the class sharing most indices with them,
    /// directly or through one formal-free metric; the best-connected block
    /// is placed first, so chained blocks follow their placed neighbours.
    /// Formal-free two-slot Lorentz metrics join the class that owns both
    /// indices, or one index and an original port; a metric between two
    /// classes stays in the caller prefix as a bridge.
    ///
    /// Every index between classes must be an internal Lorentz index that
    /// occurs exactly twice, in no caller atom, interface or other referenced
    /// family, so the caller contraction reproduces the body exactly.
    pub(crate) fn split(&self) -> Result<FormalSupportClasses, SplitDeclineReason> {
        let body = BodyFactors {
            factors: self.factors,
            factor_slots: self.factor_slots,
            tensor_indices: self.tensor_indices,
            formal_args: self.formal_args,
        };
        let rules = BridgeRules {
            ports: self.ports,
            reserved: self.reserved,
            definition_slot_counts: self.definition_slot_counts,
        };

        let (metrics, chain) = body.partition_metrics();
        let mut blocks = body.link_blocks(&chain);

        // Blocks sharing a formal belong to one class.
        let mut classes = DisjointSet::new(chain.len());
        let mut formal_owner = HashMap::<usize, usize>::new();
        for (local, &factor_idx) in chain.iter().enumerate() {
            let block = blocks.find(local);
            classes.union(block, local);
            for position in body.formal_positions(factor_idx) {
                if let Some(&previous) = formal_owner.get(&position) {
                    classes.union(previous, block);
                } else {
                    formal_owner.insert(position, block);
                }
            }
        }
        let mut class_members = BTreeMap::<usize, Vec<usize>>::new();
        let mut class_formals = BTreeMap::<usize, BTreeSet<usize>>::new();
        let mut formal_free = BTreeMap::<usize, Vec<usize>>::new();
        for (local, &factor_idx) in chain.iter().enumerate() {
            let root = classes.find(local);
            class_formals
                .entry(root)
                .or_default()
                .extend(body.formal_positions(factor_idx));
            class_members.entry(root).or_default().push(factor_idx);
        }
        class_members.retain(|root, members| {
            if class_formals[root].is_empty() {
                formal_free.insert(*root, mem::take(members));
                false
            } else {
                true
            }
        });
        if class_members.len() < 2 {
            return Err(SplitDeclineReason::SingleFormalClass);
        }
        let mut members = class_members.into_values().collect::<Vec<_>>();
        let class_keys = |members: &[usize]| {
            members
                .iter()
                .flat_map(|&factor_idx| body.unique_keys(factor_idx))
                .collect::<HashSet<_>>()
        };
        let mut owned_keys = members
            .iter()
            .map(|members| class_keys(members))
            .collect::<Vec<_>>();
        // Metrics are placed only after the blocks, so a block may reach its
        // partner class through a metric alone, such as a propagator metric
        // between a formal-free trace and the class owning the other vertex.
        let metric_keys = metrics
            .iter()
            .map(|&metric| body.unique_keys(metric))
            .collect::<Vec<_>>();
        let connection = |block_keys: &HashSet<SlotKey>, keys: &HashSet<SlotKey>| {
            let through_metrics = metric_keys
                .iter()
                .filter(|pair| {
                    (block_keys.contains(&pair[0]) && keys.contains(&pair[1]))
                        || (block_keys.contains(&pair[1]) && keys.contains(&pair[0]))
                })
                .count();
            keys.intersection(block_keys).count() + through_metrics
        };
        let mut pending = formal_free
            .into_values()
            .map(|block| {
                let keys = class_keys(&block);
                (block, keys)
            })
            .collect::<Vec<_>>();
        // Place the best-connected block first, so that chained blocks follow
        // their already placed neighbours.
        while !pending.is_empty() {
            let (_, target, position) = pending
                .iter()
                .enumerate()
                .flat_map(|(position, (_, block_keys))| {
                    owned_keys
                        .iter()
                        .enumerate()
                        .map(move |(class, keys)| (connection(block_keys, keys), class, position))
                })
                .max_by_key(|&(score, class, position)| (score, Reverse(class), Reverse(position)))
                .expect("pending blocks are scored against at least two classes");
            let (block, block_keys) = pending.remove(position);
            owned_keys[target].extend(block_keys);
            members[target].extend(block);
        }

        let mut validator = rules.validator();
        let mut bridge_metrics = Vec::new();
        for (metric, keys) in metrics.into_iter().zip(metric_keys) {
            let owner = |key: &SlotKey| owned_keys.iter().position(|keys| keys.contains(key));
            let absorbed = match (owner(&keys[0]), owner(&keys[1])) {
                (Some(a), Some(b)) if a == b => Some(a),
                (Some(class), None) if self.ports.contains(&keys[1]) => Some(class),
                (None, Some(class)) if self.ports.contains(&keys[0]) => Some(class),
                (Some(_), Some(_)) => None,
                _ => return Err(SplitDeclineReason::UnownedMetric),
            };
            match absorbed {
                Some(class) => members[class].push(metric),
                None => {
                    for key in keys {
                        validator.record(key, None)?;
                    }
                    bridge_metrics.push(self.factors[metric].to_owned());
                }
            }
        }

        let mut tensors = Vec::with_capacity(members.len());
        for class in members {
            let (tensor, dim) = body.part_tensor(&class)?;
            if dim > MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS {
                return Err(SplitDeclineReason::ClassInterfaceExceeded);
            }
            validator.record_tensor(&tensor)?;
            tensors.push(tensor);
        }
        validator.finish(self.ports.len())?;
        let class_formals = tensors
            .iter()
            .map(|tensor| {
                self.formal_args
                    .iter()
                    .enumerate()
                    .filter(|(_, formal)| tensor.expression().contains(*formal))
                    .map(|(position, _)| position)
                    .collect()
            })
            .collect();
        Ok(FormalSupportClasses {
            bridge_metrics,
            classes: tensors,
            class_formals,
            bridge_components: validator.bridge_components(),
        })
    }
}

/// One part of a split family and the formal positions its call receives.
struct SplitPart {
    lhs: Atom,
    formal_positions: Vec<usize>,
}

/// Replacement of every call to one split family by a product of part calls.
struct SplitFamily {
    /// Scalar factors and bridge metrics of the body, in the family formals.
    prefix: Atom,
    formal_args: Vec<Atom>,
    parts: Vec<SplitPart>,
}

impl SplitFamily {
    /// The product of the prefix and part calls for one family call.
    fn expand(&self, call_args: &[Atom]) -> Atom {
        let mut factors = Vec::with_capacity(self.parts.len() + 1);
        if !self.prefix.is_one() {
            let prefix = if self.formal_args.is_empty() {
                self.prefix.clone()
            } else {
                self.prefix.replace_multiple(
                    self.formal_args
                        .iter()
                        .zip(call_args)
                        .map(|(formal, arg)| Replacement::new(formal.to_pattern(), arg.clone())),
                )
            };
            factors.push(prefix);
        }
        for part in &self.parts {
            let call = if part.formal_positions.is_empty() {
                part.lhs.clone()
            } else {
                part.lhs
                    .replace_multiple(part.formal_positions.iter().map(|&position| {
                        Replacement::new(
                            self.formal_args[position].to_pattern(),
                            call_args[position].clone(),
                        )
                    }))
            };
            factors.push(call);
        }
        Atom::product(factors)
    }
}

/// Split large open-index multiplicative numerator families (such as a
/// 4-bispinor disjoint-wood cograph `resnum`) into independent tensor
/// sub-families with strictly smaller open interfaces and restricted formal
/// argument sets.
///
/// Tier 1 splits exact index-disjoint connected components (e.g. two
/// disconnected 16-component `bis(4) x bis(4)` blocks inside a 256-component
/// cograph numerator) with zero bridge indices.
/// Tier 2 falls back to splitting a single >64-component family across
/// strictly internal Lorentz (`mink`/`lorentz`) propagator bridges when every
/// resulting block fits within `MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS`.
/// Tier 3, selected by [`NumeratorFamilySplit::FormalSupport`], splits any
/// remaining family, closed ones included, by the sign formals its factors
/// depend on (see [`FormalSupportFactors::split`]). Its classes are named
/// with `symbols.formal_support`, so their components can be inlined jointly.
/// Other split parts are named with `symbols.split_factored`.
///
/// Only `candidates` are split. Returns the borrowed `atoms` when no family is.
pub(crate) fn factor_disconnected_tensor_families<'a>(
    atoms: &'a [Atom],
    catalog: &mut FamilyCatalog,
    candidates: &HashSet<usize>,
    param_builder: &ParamBuilder,
    split_rule: NumeratorFamilySplit,
    symbols: &FamilySymbols,
) -> Result<Cow<'a, [Atom]>> {
    let split_symbol = symbols.split_factored;
    let formal_support_symbol = symbols.formal_support;
    let formal_support = split_rule == NumeratorFamilySplit::FormalSupport;
    let supplied_families = catalog.definitions().len();
    let mut survey = FamilyCallSurvey::new(catalog, formal_support);
    for atom in atoms {
        survey.visit(atom.as_view());
    }
    let FamilyCallSurvey {
        referenced,
        call_tuples,
        blocked_from_bridge_split,
        slots: mut all_atom_and_external_slots,
        ..
    } = survey;
    let definitions = catalog.definitions().to_vec();
    for definition in &definitions {
        for slot in definition.rhs.structure().logical_slots() {
            all_atom_and_external_slots.insert((slot.rep_name().base(), slot.aind()));
        }
    }

    let collect_factor_slots = |view: AtomView<'_>| -> Vec<Slot<LibraryRep, AbstractIndex>> {
        let mut out = Vec::new();
        view.visitor(&mut |part| {
            if let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(part) {
                out.push(slot);
                false
            } else if let AtomView::Fun(function) = part
                && !part.is_tensorial(StrictTensorFilter::Tagged)
                && ![*SYM, *ANTISYM, *CYCLIC].contains(&function.get_symbol())
            {
                false
            } else {
                true
            }
        });
        out
    };

    // A Tier 2 or Tier 3 bridge becomes a port of its split families and so
    // appears in the caller. It must not occur in any other referenced
    // family, whose internal indices could otherwise meet it in the same
    // product.
    let needs_definition_slot_counts = formal_support
        || referenced.iter().any(|&family_index| {
            open_interface_component_count(&definitions[family_index].rhs)
                .is_some_and(|dim| dim > MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS)
        });
    let mut definition_slot_counts = HashMap::<SlotKey, usize>::new();
    if needs_definition_slot_counts {
        for &family_index in &referenced {
            let slots = collect_factor_slots(definitions[family_index].rhs.expression().as_view())
                .into_iter()
                .map(|slot| (slot.rep_name().base(), slot.aind()))
                .collect::<HashSet<_>>();
            for key in slots {
                *definition_slot_counts.entry(key).or_default() += 1;
            }
        }
    }

    let mut replacements = HashMap::<usize, SplitFamily>::new();
    let mut split_families = 0usize;

    for (family_index, definition) in definitions.iter().enumerate() {
        if !referenced.contains(&family_index) || !candidates.contains(&family_index) {
            continue;
        }
        let Some(orig_dim) = open_interface_component_count(&definition.rhs) else {
            continue;
        };
        // Tiers 1 and 2 split large open interfaces; Tier 3 applies at any size.
        let interface_split = orig_dim > 16;
        if !interface_split && !formal_support {
            continue;
        }
        let AtomView::Mul(prod) = definition.rhs.expression().as_view() else {
            if orig_dim > MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS {
                debug_tags!(#generation, #profile, #summary;
                    stage = "evaluator_stack_large_family_unsplit",
                    family_index,
                    orig_dim,
                    reason = SplitDeclineReason::NotMul.as_str(),
                    "Large open numerator family remained unsplit"
                );
            }
            continue;
        };
        let factors = prod.iter().collect::<Vec<_>>();
        if factors.len() < 2 {
            continue;
        }
        let formal_args = catalog.formal_args(family_index);
        if !catalog.is_rewritable(family_index, param_builder) {
            continue;
        }
        let orig_slots = definition.rhs.structure().logical_slots();

        let orig_ext_keys = orig_slots
            .iter()
            .map(|s| (s.rep_name().base(), s.aind()))
            .collect::<HashSet<_>>();

        let factor_slots = factors
            .iter()
            .map(|&f| collect_factor_slots(f))
            .collect::<Vec<_>>();
        let mut scalar_factors = Vec::new();
        let mut tensor_indices = Vec::new();
        for (idx, slots) in factor_slots.iter().enumerate() {
            if slots.is_empty() {
                scalar_factors.push(factors[idx].to_owned());
            } else {
                tensor_indices.push(idx);
            }
        }
        if tensor_indices.len() < 2 {
            continue;
        }
        let body = BodyFactors {
            factors: &factors,
            factor_slots: &factor_slots,
            tensor_indices: &tensor_indices,
            formal_args: &formal_args,
        };

        // Tier 1: exact index-disjoint connected components.
        let components = body.connected_components();
        let mut chosen = None;
        if interface_split && components.len() >= 2 {
            chosen = body.disjoint_parts(&components, orig_dim, &orig_ext_keys, orig_slots.len());
        }

        // Tier 2: Lorentz-only bridge split when a single connected component
        // still exceeds `MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS`.
        let mut tier2_debug_reason = None;
        let mut tier2_groups_count = 0usize;
        if chosen.is_none() && orig_dim > MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS {
            if blocked_from_bridge_split.contains(&family_index) {
                tier2_debug_reason = Some(SplitDeclineReason::BlockedFromBridgeSplit);
            } else {
                let attempt = BridgeSplitFactors {
                    body,
                    rules: BridgeRules {
                        ports: &orig_ext_keys,
                        reserved: &all_atom_and_external_slots,
                        definition_slot_counts: &definition_slot_counts,
                    },
                    orig_dim,
                    port_slots: orig_slots.len(),
                }
                .split();
                tier2_groups_count = attempt.groups;
                match attempt.outcome {
                    Ok(parts) => chosen = Some(parts),
                    Err(reason) => tier2_debug_reason = Some(reason),
                }
            }
        }

        // Tier 3: classes of factors sharing sign formals, any interface size.
        let mut split_head = split_symbol;
        if chosen.is_none() && formal_support && !blocked_from_bridge_split.contains(&family_index)
        {
            let candidate = FormalSupportFactors {
                factors: &factors,
                factor_slots: &factor_slots,
                tensor_indices: &tensor_indices,
                formal_args: &formal_args,
                ports: &orig_ext_keys,
                reserved: &all_atom_and_external_slots,
                definition_slot_counts: &definition_slot_counts,
            }
            .split();
            let family_calls = call_tuples.get(&family_index);
            let joint_calls = family_calls.map_or(0, HashSet::len);
            match candidate {
                Ok(split) => {
                    let projected_calls =
                        family_calls.map_or(0, |calls| split.projected_calls(calls));
                    // Split only when the classes need fewer distinct calls.
                    let accepted = projected_calls < joint_calls;
                    debug_tags!(#generation, #profile;
                        stage = "evaluator_family_formal_support_split",
                        family_index,
                        orig_dim,
                        classes = split.classes.len(),
                        formals_per_class = ?split.class_formals.iter().map(Vec::len).collect::<Vec<_>>(),
                        bridge_components = split.bridge_components,
                        joint_calls,
                        projected_calls,
                        accepted,
                        "Partitioned numerator family by formal support"
                    );
                    if accepted {
                        split_head = formal_support_symbol;
                        chosen = Some(SplitParts {
                            bridge_metrics: split.bridge_metrics,
                            tensors: split.classes,
                        });
                    }
                }
                Err(reason) => {
                    debug_tags!(#generation, #profile;
                        stage = "evaluator_family_formal_support_declined",
                        family_index,
                        orig_dim,
                        joint_calls,
                        reason = reason.as_str(),
                        "Numerator family not split by formal support"
                    );
                }
            }
        }

        let Some(SplitParts {
            bridge_metrics,
            tensors,
        }) = chosen
        else {
            if orig_dim > MAX_SPLIT_FAMILY_INTERFACE_COMPONENTS {
                debug_tags!(#generation, #profile, #summary;
                    stage = "evaluator_stack_large_family_unsplit",
                    family_index,
                    orig_dim,
                    n_factors = factors.len(),
                    n_tensor_factors = tensor_indices.len(),
                    tier1_groups = components.len(),
                    tier2_groups = tier2_groups_count,
                    reason = tier2_debug_reason.map_or("unknown", SplitDeclineReason::as_str),
                    "Large open numerator family remained unsplit"
                );
            }
            continue;
        };

        let mut prefix_factors = scalar_factors;
        prefix_factors.extend(bridge_metrics);
        let prefix = if prefix_factors.is_empty() {
            Atom::one()
        } else {
            Atom::product(prefix_factors)
        };

        let mut parts = Vec::with_capacity(tensors.len());
        for (comp_idx, comp_tensor) in tensors.into_iter().enumerate() {
            let formal_positions = formal_args
                .iter()
                .enumerate()
                .filter_map(|(pos, formal)| {
                    comp_tensor.expression().contains(formal).then_some(pos)
                })
                .collect::<Vec<_>>();
            let tags = vec![Atom::num(family_index), Atom::num(comp_idx)];
            let lhs = FunctionBuilder::new(split_head)
                .add_args(&tags)
                .add_args(formal_positions.iter().map(|&pos| &formal_args[pos]))
                .finish();
            let key = FamilyKey {
                head: split_head,
                tags: tags.clone(),
            };
            catalog.register(
                key,
                Arc::new(FnMapEntry {
                    inlining: if split_head == formal_support_symbol {
                        InliningPolicy::Always
                    } else {
                        definition.inlining
                    },
                    is_alias: definition.is_alias,
                    lhs: lhs.clone(),
                    rhs: comp_tensor,
                    tags,
                    args: formal_positions
                        .iter()
                        .map(|&pos| definition.args[pos].clone())
                        .collect(),
                }),
            );
            parts.push(SplitPart {
                lhs,
                formal_positions,
            });
        }
        replacements.insert(
            family_index,
            SplitFamily {
                prefix,
                formal_args,
                parts,
            },
        );
        split_families += 1;
    }

    if replacements.is_empty() {
        return Ok(Cow::Borrowed(atoms));
    }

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
                **out = family.expand(&catalog.call_args(call));
            })
        })
        .collect::<Vec<_>>();

    debug_tags!(#generation, #profile, #summary;
        stage = "evaluator_stack_disconnected_families_split",
        supplied_families,
        split_families,
        total_definitions = catalog.definitions().len(),
        "Split disconnected or Lorentz-bridged open numerator families"
    );

    Ok(Cow::Owned(rewritten_atoms))
}
