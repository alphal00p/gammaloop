//! Closed colour networks: generator traces, structure constants and
//! symmetric invariant tensors, backed by [`linnet::half_edge::HedgeGraph`]
//! for canonical labelling, automorphism parity, connected components and
//! small edge cuts.

use std::collections::HashMap;

use blake3::Hasher;
use linnet::half_edge::builder::HedgeGraphBuilder;
use linnet::half_edge::canon::{CanonicalForm, Canonization};
use linnet::half_edge::involution::{EdgeIndex, Hedge, HedgePair, Orientation};
use linnet::half_edge::subgraph::{Inclusion, ModifySubSet, SubSetLike};
use linnet::half_edge::{HedgeGraph, NodeIndex};

use super::poly::{CA, CR, I2R, NA, NR, Poly};

pub(crate) type Ix = u16;

/// The (single) non-adjoint representation R, or the adjoint A.
#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Debug)]
pub(crate) enum Rep {
    R,
    A,
}

impl Rep {
    /// Tr(1).
    pub(crate) fn dimension(self) -> u16 {
        match self {
            Rep::R => NR,
            Rep::A => NA,
        }
    }

    /// Tr(T^a T^b) = index * delta^{ab}.
    pub(crate) fn index(self) -> u16 {
        match self {
            Rep::R => I2R,
            Rep::A => CA,
        }
    }

    /// T^a T^a = casimir * 1.
    pub(crate) fn casimir(self) -> u16 {
        match self {
            Rep::R => CR,
            Rep::A => CA,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Obj {
    /// f^{abc}, [T^a, T^b] = i f^{abc} T^c.
    F([Ix; 3]),
    /// Tr(T^{a1} ... T^{an}); for `Rep::A` the generators are (F^a)_{bc} = -i f^{abc}.
    Tr(Rep, Vec<Ix>),
    /// The normalized symmetrized trace Str(T^{a1} ... T^{an}).
    D(Rep, Vec<Ix>),
    /// Tr(S(T^{a1} ... T^{as}) T^{b1} ... T^{bk}): a trace whose first `s`
    /// generators are symmetrized, during the expansion of a trace.
    St(Rep, usize, Vec<Ix>),
}

impl Obj {
    pub(crate) fn indices(&self) -> &[Ix] {
        match self {
            Obj::F(i) => i,
            Obj::Tr(_, i) | Obj::D(_, i) | Obj::St(_, _, i) => i,
        }
    }

    fn indices_mut(&mut self) -> &mut [Ix] {
        match self {
            Obj::F(i) => i,
            Obj::Tr(_, i) | Obj::D(_, i) | Obj::St(_, _, i) => i,
        }
    }
}

/// Every index occurs exactly twice.
#[derive(Clone, Debug, Default)]
pub(crate) struct Net {
    pub(crate) objs: Vec<Obj>,
    pub(crate) next: Ix,
}

impl Net {
    pub(crate) fn new(objs: Vec<Obj>) -> Net {
        let next = objs
            .iter()
            .flat_map(|o| o.indices().iter().copied())
            .max()
            .map_or(0, |m| m + 1);
        Net { objs, next }
    }

    pub(crate) fn fresh(&mut self) -> Ix {
        let i = self.next;
        self.next += 1;
        i
    }

    /// (object, position) of both occurrences of every index.
    pub(crate) fn occurrences(&self) -> Vec<[(u16, u16); 2]> {
        let mut occ = vec![[(u16::MAX, u16::MAX); 2]; self.next as usize];
        for (o, obj) in self.objs.iter().enumerate() {
            for (p, &i) in obj.indices().iter().enumerate() {
                let slot = &mut occ[i as usize];
                if slot[0].0 == u16::MAX {
                    slot[0] = (o as u16, p as u16);
                } else {
                    debug_assert_eq!(slot[1].0, u16::MAX, "index {i} occurs more than twice");
                    slot[1] = (o as u16, p as u16);
                }
            }
        }
        occ
    }

    pub(crate) fn rename(&mut self, from: Ix, to: Ix) {
        for obj in &mut self.objs {
            for i in obj.indices_mut() {
                if *i == from {
                    *i = to;
                }
            }
        }
    }

    pub(crate) fn count_f(&self) -> usize {
        self.objs.iter().filter(|o| matches!(o, Obj::F(_))).count()
    }

    /// Remove trivial objects: empty, one- and two-generator traces and
    /// symmetric tensors, odd adjoint symmetric tensors and structure
    /// constants with a repeated index. `None` for a vanishing network.
    pub(crate) fn normalize(mut self) -> Option<(Poly, Net)> {
        let mut factor = Poly::one();
        let mut k = 0;
        while k < self.objs.len() {
            let (rep, idx, symmetric) = match &self.objs[k] {
                Obj::F(i) => {
                    if i[0] == i[1] || i[1] == i[2] || i[0] == i[2] {
                        return None;
                    }
                    k += 1;
                    continue;
                }
                Obj::Tr(rep, idx) => (*rep, idx.clone(), false),
                Obj::D(rep, idx) => (*rep, idx.clone(), true),
                Obj::St(rep, split, idx) => {
                    if *split == idx.len() {
                        self.objs[k] = Obj::D(*rep, idx.clone());
                        continue;
                    }
                    if idx.len() > 2 {
                        k += 1;
                        continue;
                    }
                    (*rep, idx.clone(), false)
                }
            };
            if symmetric && rep == Rep::A && !idx.len().is_multiple_of(2) {
                return None;
            }
            match idx.len() {
                0 => {
                    factor = factor.mul(&Poly::var(rep.dimension()));
                    self.objs.swap_remove(k);
                }
                1 => return None,
                2 => {
                    self.objs.swap_remove(k);
                    if idx[0] == idx[1] {
                        // Tr(T^a T^a) = C_X N_X, as the local rules write it.
                        factor = factor
                            .mul(&Poly::var(rep.casimir()))
                            .mul(&Poly::var(rep.dimension()));
                    } else {
                        factor = factor.mul(&Poly::var(rep.index()));
                        self.rename(idx[1], idx[0]);
                    }
                    k = 0;
                }
                _ => k += 1,
            }
        }
        Some((factor, self))
    }

    /// The canonical form: `(certificate, sign, canonical_net)`.
    pub(crate) fn canonicalize(&self) -> (Certificate, i8, Net) {
        let graph = ColorGraph::of(self);
        let canon = graph.canonical();
        if canon.sign == 0 {
            return (canon.certificate, 0, Net::default());
        }
        let net = graph.rebuild(self, &canon);
        (canon.certificate, canon.sign, net)
    }
}

/// Node colour key for [`linnet::half_edge::canon`].
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub(crate) enum NodeKind {
    Trace(Rep),
    StructureConstant,
    Symmetric(Rep, usize),
    SymBlock(Rep, usize),
}

impl NodeKind {
    fn feed_hash(self, hasher: &mut Hasher) {
        match self {
            NodeKind::Trace(rep) => {
                hasher.update(&[0, rep as u8]);
            }
            NodeKind::StructureConstant => {
                hasher.update(&[1]);
            }
            NodeKind::Symmetric(rep, rank) => {
                hasher.update(&[2, rep as u8]);
                hasher.update(&(rank as u64).to_le_bytes());
            }
            NodeKind::SymBlock(rep, split) => {
                hasher.update(&[3, rep as u8]);
                hasher.update(&(split as u64).to_le_bytes());
            }
        }
    }
}

/// Node metadata stored on the `linnet` graph.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) struct NodePayload {
    pub(crate) kind: NodeKind,
    /// `(object_index, position_in_object)` in the owning [`Net`].
    pub(crate) origin: (u16, u16),
}

/// Edge colour key for [`linnet::half_edge::canon`].
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub(crate) enum EdgeKind {
    Adjoint,
    Trace(Rep),
}

impl EdgeKind {
    fn feed_hash(self, hasher: &mut Hasher) {
        match self {
            EdgeKind::Adjoint => {
                hasher.update(&[0]);
            }
            EdgeKind::Trace(rep) => {
                hasher.update(&[1, rep as u8]);
            }
        }
    }
}

/// Edge metadata stored on the `linnet` graph.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) struct EdgePayload {
    pub(crate) kind: EdgeKind,
    /// Original adjoint index label in [`Net`], or `None` for trace-line edges.
    pub(crate) index: Option<Ix>,
}

/// Half-edge role key for [`linnet::half_edge::canon`].
///
/// All legs of a structure constant or symmetric block share [`SlotRole::SymmetricLeg`]
/// so `linnet` treats them as interchangeable; for structure constants the exact
/// antisymmetry sign is computed from the induced hedge permutations.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub(crate) enum SlotRole {
    TraceAdjoint,
    TraceIn,
    TraceOut,
    SymmetricLeg,
}

impl SlotRole {
    fn feed_hash(self, hasher: &mut Hasher) {
        hasher.update(&[self as u8]);
    }
}

/// Half-edge metadata stored on the `linnet` graph.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) struct HedgePayload {
    pub(crate) role: SlotRole,
    /// Written slot position on the incident node (`0..3` for `F`).
    pub(crate) slot: u16,
}

/// Exact isomorphism invariant produced by `linnet`.
pub(crate) type Certificate = CanonicalForm<NodeKind, EdgeKind, SlotRole>;

/// Deterministically hash a [`Certificate`] into a 128-bit memo key.
pub(crate) fn certificate_key(certificate: &Certificate) -> u128 {
    let mut hasher = Hasher::new();
    hasher.update(&(certificate.words().len() as u64).to_le_bytes());
    for &word in certificate.words() {
        hasher.update(&word.to_le_bytes());
    }
    hasher.update(&(certificate.node_keys().len() as u64).to_le_bytes());
    for &key in certificate.node_keys() {
        key.feed_hash(&mut hasher);
    }
    hasher.update(&(certificate.edge_keys().len() as u64).to_le_bytes());
    for &key in certificate.edge_keys() {
        key.feed_hash(&mut hasher);
    }
    hasher.update(&(certificate.hedge_keys().len() as u64).to_le_bytes());
    for &key in certificate.hedge_keys() {
        key.feed_hash(&mut hasher);
    }
    let bytes = hasher.finalize();
    u128::from_le_bytes(bytes.as_bytes()[..16].try_into().unwrap())
}

/// Result of canonical labelling a [`ColorGraph`].
pub(crate) struct Canonical {
    pub(crate) certificate: Certificate,
    /// `value(net) = sign * value(canonical)`; `0` when an odd automorphism
    /// proves the network vanishes identically.
    pub(crate) sign: i8,
    canon: Option<Canonization<NodeKind, EdgeKind, SlotRole>>,
}

/// A 1-edge (bridge) or 2-edge cut of a connected colour network.
pub(crate) enum SmallCut {
    Bridge,
    Two(EdgeIndex, EdgeIndex),
}

/// Half-edge graph of a closed colour network, built on `linnet`.
pub(crate) struct ColorGraph {
    graph: HedgeGraph<EdgePayload, NodePayload, HedgePayload>,
}

impl ColorGraph {
    pub(crate) fn of(net: &Net) -> ColorGraph {
        let mut builder = HedgeGraphBuilder::<EdgePayload, NodePayload, HedgePayload>::new();
        let mut first = Vec::with_capacity(net.objs.len());
        for (o, obj) in net.objs.iter().enumerate() {
            let start = match obj {
                Obj::F(_) => builder.add_node(NodePayload {
                    kind: NodeKind::StructureConstant,
                    origin: (o as u16, 0),
                }),
                Obj::D(rep, idx) => builder.add_node(NodePayload {
                    kind: NodeKind::Symmetric(*rep, idx.len()),
                    origin: (o as u16, 0),
                }),
                Obj::Tr(rep, idx) => {
                    let head = builder.add_node(NodePayload {
                        kind: NodeKind::Trace(*rep),
                        origin: (o as u16, 0),
                    });
                    for p in 1..idx.len() {
                        builder.add_node(NodePayload {
                            kind: NodeKind::Trace(*rep),
                            origin: (o as u16, p as u16),
                        });
                    }
                    head
                }
                Obj::St(rep, split, idx) => {
                    let block = builder.add_node(NodePayload {
                        kind: NodeKind::SymBlock(*rep, *split),
                        origin: (o as u16, 0),
                    });
                    for p in *split..idx.len() {
                        builder.add_node(NodePayload {
                            kind: NodeKind::Trace(*rep),
                            origin: (o as u16, p as u16),
                        });
                    }
                    block
                }
            };
            first.push(start);
        }

        // Directed trace-line edges (TraceOut -> TraceIn).
        for (o, obj) in net.objs.iter().enumerate() {
            match obj {
                Obj::Tr(rep, idx) => {
                    let base = first[o].0;
                    let len = idx.len();
                    for p in 0..len {
                        let from = NodeIndex(base + p);
                        let to = NodeIndex(base + (p + 1) % len);
                        builder.add_edge(
                            from.add_data(HedgePayload {
                                role: SlotRole::TraceOut,
                                slot: 2,
                            }),
                            to.add_data(HedgePayload {
                                role: SlotRole::TraceIn,
                                slot: 1,
                            }),
                            EdgePayload {
                                kind: EdgeKind::Trace(*rep),
                                index: None,
                            },
                            Orientation::Default,
                        );
                    }
                }
                Obj::St(rep, split, idx) => {
                    let block = first[o];
                    let ord = idx.len() - split;
                    if ord == 0 {
                        builder.add_edge(
                            block.add_data(HedgePayload {
                                role: SlotRole::TraceOut,
                                slot: 1,
                            }),
                            block.add_data(HedgePayload {
                                role: SlotRole::TraceIn,
                                slot: 0,
                            }),
                            EdgePayload {
                                kind: EdgeKind::Trace(*rep),
                                index: None,
                            },
                            Orientation::Default,
                        );
                    } else {
                        for step in 0..=ord {
                            let (from, from_slot) = if step == 0 {
                                (block, 1)
                            } else {
                                (NodeIndex(block.0 + step), 2)
                            };
                            let (to, to_slot) = if step == ord {
                                (block, 0)
                            } else {
                                (NodeIndex(block.0 + step + 1), 1)
                            };
                            builder.add_edge(
                                from.add_data(HedgePayload {
                                    role: SlotRole::TraceOut,
                                    slot: from_slot,
                                }),
                                to.add_data(HedgePayload {
                                    role: SlotRole::TraceIn,
                                    slot: to_slot,
                                }),
                                EdgePayload {
                                    kind: EdgeKind::Trace(*rep),
                                    index: None,
                                },
                                Orientation::Default,
                            );
                        }
                    }
                }
                Obj::F(_) | Obj::D(..) => {}
            }
        }

        // Undirected adjoint index connections.
        let occ = net.occurrences();
        let endpoint = |o: u16, p: u16| -> (NodeIndex, HedgePayload) {
            let base = first[o as usize].0;
            match &net.objs[o as usize] {
                Obj::Tr(..) => (
                    NodeIndex(base + p as usize),
                    HedgePayload {
                        role: SlotRole::TraceAdjoint,
                        slot: 0,
                    },
                ),
                Obj::St(_, split, _) if (p as usize) < *split => (
                    NodeIndex(base),
                    HedgePayload {
                        role: SlotRole::SymmetricLeg,
                        slot: 2 + p,
                    },
                ),
                Obj::St(_, split, _) => (
                    NodeIndex(base + 1 + (p as usize - *split)),
                    HedgePayload {
                        role: SlotRole::TraceAdjoint,
                        slot: 0,
                    },
                ),
                Obj::F(_) | Obj::D(..) => (
                    NodeIndex(base),
                    HedgePayload {
                        role: SlotRole::SymmetricLeg,
                        slot: p,
                    },
                ),
            }
        };
        for (ix, pair) in occ.iter().enumerate() {
            if pair[0].0 == u16::MAX {
                continue;
            }
            let (node_a, hedge_a) = endpoint(pair[0].0, pair[0].1);
            let (node_b, hedge_b) = endpoint(pair[1].0, pair[1].1);
            builder.add_edge(
                node_a.add_data(hedge_a),
                node_b.add_data(hedge_b),
                EdgePayload {
                    kind: EdgeKind::Adjoint,
                    index: Some(ix as Ix),
                },
                Orientation::Undirected,
            );
        }

        ColorGraph {
            graph: builder.build(),
        }
    }

    pub(crate) fn edge_payload(&self, edge: EdgeIndex) -> EdgePayload {
        self.graph[edge]
    }

    pub(crate) fn node_payload(&self, node: NodeIndex) -> NodePayload {
        self.graph[node]
    }

    pub(crate) fn edge_nodes(&self, edge: EdgeIndex) -> [NodeIndex; 2] {
        for (pair, index, _) in self.graph.iter_edges() {
            if index == edge
                && let HedgePair::Paired { source, sink } = pair
            {
                return [self.graph.node_id(source), self.graph.node_id(sink)];
            }
        }
        unreachable!("colour network contains only paired edges")
    }

    pub(crate) fn iter_nodes(&self) -> impl Iterator<Item = (NodeIndex, NodePayload)> + '_ {
        self.graph
            .iter_nodes()
            .map(|(node, _, payload)| (node, *payload))
    }

    /// Connected components of the nodes, ignoring the edges in `skip`.
    pub(crate) fn components(&self, skip: &[EdgeIndex]) -> (usize, Vec<usize>) {
        let mut sub = self.graph.full_filter();
        if !skip.is_empty() {
            for (pair, edge, _) in self.graph.iter_edges() {
                if skip.contains(&edge)
                    && let HedgePair::Paired { source, sink } = pair
                {
                    sub.sub(source);
                    sub.sub(sink);
                }
            }
        }
        let n = self.graph.n_live();
        let mut comp = vec![usize::MAX; n];
        let mut count = 0;
        for component in self.graph.connected_components(&sub) {
            for hedge in component.included_iter() {
                comp[self.graph.node_id(hedge).0] = count;
            }
            count += 1;
        }
        for c in &mut comp {
            if *c == usize::MAX {
                *c = count;
                count += 1;
            }
        }
        (count, comp)
    }

    /// Split `net` into one sub-network per connected component.
    pub(crate) fn split_components(&self, net: &Net, comp: &[usize], count: usize) -> Vec<Net> {
        let mut parts = vec![Vec::new(); count];
        let mut seen = vec![false; net.objs.len()];
        for (node, payload) in self.iter_nodes() {
            let o = payload.origin.0 as usize;
            if !seen[o] {
                seen[o] = true;
                parts[comp[node.0]].push(net.objs[o].clone());
            }
        }
        parts
            .into_iter()
            .map(|objs| Net {
                objs,
                next: net.next,
            })
            .collect()
    }

    /// Find a bridge (1-edge cut) or 2-edge cut of a connected network using
    /// `linnet`'s fundamental cycle basis over GF(2).
    pub(crate) fn small_cut(&self) -> Option<SmallCut> {
        let (cycles, _) = self.graph.cycle_basis();
        let edges: Vec<(EdgeIndex, Hedge)> = self
            .graph
            .iter_edges()
            .filter_map(|(pair, edge, _)| match pair {
                HedgePair::Paired { source, .. } => Some((edge, source)),
                _ => None,
            })
            .collect();

        if cycles.len() <= 64 {
            let mut masks = Vec::with_capacity(edges.len());
            for &(edge, hedge) in &edges {
                let mut mask = 0u64;
                for (bit, cycle) in cycles.iter().enumerate() {
                    if cycle.filter.includes(&hedge) {
                        mask |= 1u64 << bit;
                    }
                }
                if mask == 0 {
                    return Some(SmallCut::Bridge);
                }
                masks.push((edge, mask));
            }
            let mut seen: HashMap<u64, EdgeIndex> = HashMap::with_capacity(masks.len());
            for (edge, mask) in masks {
                if let Some(&first) = seen.get(&mask) {
                    return Some(SmallCut::Two(first, edge));
                }
                seen.insert(mask, edge);
            }
            return None;
        }

        let words = cycles.len().div_ceil(64);
        let mut signatures = Vec::with_capacity(edges.len());
        for &(edge, hedge) in &edges {
            let mut sig = vec![0u64; words];
            let mut any = false;
            for (bit, cycle) in cycles.iter().enumerate() {
                if cycle.filter.includes(&hedge) {
                    sig[bit / 64] |= 1u64 << (bit % 64);
                    any = true;
                }
            }
            if !any {
                return Some(SmallCut::Bridge);
            }
            signatures.push((edge, sig));
        }
        let mut seen: HashMap<Vec<u64>, EdgeIndex> = HashMap::with_capacity(signatures.len());
        for (edge, sig) in signatures {
            if let Some(&first) = seen.get(&sig) {
                return Some(SmallCut::Two(first, edge));
            }
            seen.insert(sig, edge);
        }
        None
    }

    /// Canonical labelling, isomorphism certificate, and exact antisymmetry sign
    /// using `linnet::half_edge::HedgeGraph::canonize_by`.
    pub(crate) fn canonical(&self) -> Canonical {
        let canon = self
            .graph
            .canonize_by(|node| node.kind, |edge| edge.kind, |hedge| hedge.role);

        // Collect every structure constant's three hedges in written slot order (0, 1, 2).
        let mut f_hedges = Vec::new();
        for (node, crown, payload) in self.graph.iter_nodes() {
            if payload.kind != NodeKind::StructureConstant {
                continue;
            }
            let mut ordered = [Hedge(0); 3];
            for hedge in crown {
                let slot = self.graph[hedge].slot as usize;
                debug_assert!(slot < 3, "structure constant {node:?} has slot {slot}");
                ordered[slot] = hedge;
            }
            f_hedges.push(ordered);
        }

        // The antisymmetry sign is a homomorphism Aut(G) -> {+1, -1}, so an
        // odd automorphism exists iff at least one group generator is odd.
        let has_odd_automorphism = canon.generators().any(|generator| {
            let mut odd = false;
            for &[h0, h1, h2] in &f_hedges {
                let slots = [
                    self.graph[generator.hedge(h0)].slot,
                    self.graph[generator.hedge(h1)].slot,
                    self.graph[generator.hedge(h2)].slot,
                ];
                odd ^= permutation_parity(slots);
            }
            odd
        });
        if has_odd_automorphism {
            return Canonical {
                certificate: canon.into_canonical_form(),
                sign: 0,
                canon: None,
            };
        }

        // Canonical sign: parity of sorting each structure constant's three legs
        // into ascending canonical-hedge order.
        let mut sign = 1i8;
        for &[h0, h1, h2] in &f_hedges {
            let canonical_hedges = [
                canon.canonical_hedge(h0),
                canon.canonical_hedge(h1),
                canon.canonical_hedge(h2),
            ];
            if permutation_parity(canonical_hedges) {
                sign = -sign;
            }
        }

        Canonical {
            certificate: canon.canonical_form().clone(),
            sign,
            canon: Some(canon),
        }
    }

    /// Rebuild `net` in canonical node order with canonical index labels
    /// and structure constants written in ascending canonical-hedge order.
    pub(crate) fn rebuild(&self, net: &Net, canonical: &Canonical) -> Net {
        let canon = canonical
            .canon
            .as_ref()
            .expect("rebuild called on a zero-sign canonicalization");
        let n = self.graph.n_live();
        let mut order = vec![NodeIndex(0); n];
        for (node, _, _) in self.graph.iter_nodes() {
            order[canon.canonical_node(node).0] = node;
        }

        // Assign canonical adjoint index labels in canonical edge order.
        let mut adjoint_edges: Vec<(EdgeIndex, EdgeIndex)> = self
            .graph
            .iter_edges()
            .filter_map(|(_, edge, data)| {
                (data.data.kind == EdgeKind::Adjoint).then_some((canon.canonical_edge(edge), edge))
            })
            .collect();
        adjoint_edges.sort_unstable();
        let mut edge_label: HashMap<EdgeIndex, Ix> = HashMap::with_capacity(adjoint_edges.len());
        for (label, (_, edge)) in adjoint_edges.into_iter().enumerate() {
            edge_label.insert(edge, label as Ix);
        }
        let next_label = edge_label.len() as Ix;

        let mut objs = Vec::with_capacity(net.objs.len());
        let mut done_trace = vec![false; net.objs.len()];
        for &node in &order {
            let payload = self.graph[node];
            let o = payload.origin.0 as usize;
            match &net.objs[o] {
                Obj::F(_) => {
                    let mut legs: Vec<(Hedge, Ix)> = self
                        .graph
                        .iter_crown(node)
                        .map(|h| (canon.canonical_hedge(h), edge_label[&self.graph[&h]]))
                        .collect();
                    legs.sort_unstable();
                    objs.push(Obj::F([legs[0].1, legs[1].1, legs[2].1]));
                }
                Obj::D(rep, _) => {
                    let mut legs: Vec<(Hedge, Ix)> = self
                        .graph
                        .iter_crown(node)
                        .map(|h| (canon.canonical_hedge(h), edge_label[&self.graph[&h]]))
                        .collect();
                    legs.sort_unstable();
                    objs.push(Obj::D(*rep, legs.into_iter().map(|(_, ix)| ix).collect()));
                }
                Obj::St(rep, split, idx) => {
                    if !matches!(payload.kind, NodeKind::SymBlock(..)) {
                        continue;
                    }
                    let mut sym_legs: Vec<(Hedge, Ix)> = self
                        .graph
                        .iter_crown(node)
                        .filter(|&h| self.graph[h].role == SlotRole::SymmetricLeg)
                        .map(|h| (canon.canonical_hedge(h), edge_label[&self.graph[&h]]))
                        .collect();
                    sym_legs.sort_unstable();
                    let mut seq: Vec<Ix> = sym_legs.into_iter().map(|(_, ix)| ix).collect();
                    let mut current = self.trace_next(node);
                    for _ in *split..idx.len() {
                        seq.push(edge_label[&self.trace_adjoint_edge(current)]);
                        current = self.trace_next(current);
                    }
                    objs.push(Obj::St(*rep, *split, seq));
                }
                Obj::Tr(rep, idx) => {
                    if done_trace[o] {
                        continue;
                    }
                    done_trace[o] = true;
                    let mut seq = Vec::with_capacity(idx.len());
                    let mut current = node;
                    for _ in 0..idx.len() {
                        seq.push(edge_label[&self.trace_adjoint_edge(current)]);
                        current = self.trace_next(current);
                    }
                    objs.push(Obj::Tr(*rep, seq));
                }
            }
        }
        Net {
            objs,
            next: next_label,
        }
    }

    fn trace_next(&self, node: NodeIndex) -> NodeIndex {
        let out_hedge = self
            .graph
            .iter_crown(node)
            .find(|&h| self.graph[h].role == SlotRole::TraceOut)
            .expect("trace node has an outgoing trace half-edge");
        self.graph.node_id(self.graph.inv(out_hedge))
    }

    fn trace_adjoint_edge(&self, node: NodeIndex) -> EdgeIndex {
        let adj_hedge = self
            .graph
            .iter_crown(node)
            .find(|&h| self.graph[h].role == SlotRole::TraceAdjoint)
            .expect("trace node has an adjoint half-edge");
        self.graph[&adj_hedge]
    }
}

/// Whether the permutation ordering `values` ascending is odd.
fn permutation_parity<T: Ord>(values: [T; 3]) -> bool {
    let mut inversions = 0usize;
    for i in 0..3 {
        for j in i + 1..3 {
            if values[i] > values[j] {
                inversions += 1;
            }
        }
    }
    !inversions.is_multiple_of(2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_form_respects_antisymmetry_and_relabelling() {
        // f(a,b,c) f(a,b,c) and f(b,a,c) f(a,b,c) differ by a sign.
        let x = Net::new(vec![Obj::F([0, 1, 2]), Obj::F([0, 1, 2])]);
        let y = Net::new(vec![Obj::F([1, 0, 2]), Obj::F([0, 1, 2])]);
        let (cx, sx, rx) = x.canonicalize();
        let (cy, sy, ry) = y.canonicalize();
        assert_eq!(cx, cy);
        assert_eq!(sx, -sy);
        assert_eq!(rx.objs, ry.objs);

        // Relabelled traces are equal.
        let t1 = Net::new(vec![
            Obj::Tr(Rep::R, vec![0, 1, 2]),
            Obj::Tr(Rep::R, vec![0, 1, 2]),
        ]);
        let t2 = Net::new(vec![
            Obj::Tr(Rep::R, vec![5, 3, 4]),
            Obj::Tr(Rep::R, vec![4, 5, 3]),
        ]);
        let (c1, s1, r1) = t1.canonicalize();
        let (c2, s2, r2) = t2.canonicalize();
        assert_eq!((c1, s1), (c2, s2));
        assert_eq!(r1.objs, r2.objs);

        // Tr(abc)Tr(acb) differs.
        let t3 = Net::new(vec![
            Obj::Tr(Rep::R, vec![0, 1, 2]),
            Obj::Tr(Rep::R, vec![0, 2, 1]),
        ]);
        assert_ne!(t3.canonicalize().0, t1.canonicalize().0);
    }

    #[test]
    fn odd_automorphism_is_detected() {
        // K_{3,3} of structure constants: exchanging two vertices of one side
        // reverses three of them (form_reference's six_f_k33 case).
        let (a, b, c, d, e, f, h, i, j) = (0, 1, 2, 3, 4, 5, 6, 7, 8);
        let x = Net::new(vec![
            Obj::F([a, b, c]),
            Obj::F([d, e, f]),
            Obj::F([h, i, j]),
            Obj::F([a, d, h]),
            Obj::F([b, e, i]),
            Obj::F([c, f, j]),
        ]);
        assert_eq!(x.canonicalize().1, 0);

        // Parallel-edge odd automorphism: f^{abc} d^{abd} vanishes identically.
        let parallel = Net::new(vec![Obj::F([0, 1, 2]), Obj::D(Rep::R, vec![0, 1, 2])]);
        assert_eq!(parallel.canonicalize().1, 0);

        // A symmetric tensor network has no sign.
        let y = Net::new(vec![
            Obj::D(Rep::R, vec![0, 1, 2]),
            Obj::D(Rep::R, vec![0, 1, 2]),
        ]);
        assert_eq!(y.canonicalize().1, 1);
    }

    #[test]
    fn linnet_components_and_small_cuts_match_topology() {
        // Two disconnected f*f bubbles.
        let disconnected = Net::new(vec![
            Obj::F([0, 1, 2]),
            Obj::F([0, 1, 2]),
            Obj::F([3, 4, 5]),
            Obj::F([3, 4, 5]),
        ]);
        let g = ColorGraph::of(&disconnected);
        let (count, comp) = g.components(&[]);
        assert_eq!(count, 2);
        assert_eq!(g.split_components(&disconnected, &comp, count).len(), 2);

        // Two triangles joined by a single bridge edge (index 0): 1-edge cut.
        let bridged = Net::new(vec![
            Obj::F([0, 1, 2]),
            Obj::D(Rep::R, vec![1, 2, 3, 3]),
            Obj::F([0, 4, 5]),
            Obj::D(Rep::R, vec![4, 5, 6, 6]),
        ]);
        assert!(matches!(
            ColorGraph::of(&bridged).small_cut(),
            Some(SmallCut::Bridge)
        ));

        // Two bubbles joined by two adjoint edges (0, 1): 2-edge cut.
        let two_cut = Net::new(vec![
            Obj::F([0, 2, 3]),
            Obj::F([1, 2, 3]),
            Obj::F([0, 4, 5]),
            Obj::F([1, 4, 5]),
        ]);
        let g = ColorGraph::of(&two_cut);
        let Some(SmallCut::Two(e1, e2)) = g.small_cut() else {
            panic!("expected a two-edge cut");
        };
        assert_eq!(g.components(&[e1, e2]).0, 2);

        // Tetrahedron of four structure constants is 3-edge-connected: no small cut.
        let tetra = Net::new(vec![
            Obj::F([0, 1, 2]),
            Obj::F([0, 3, 4]),
            Obj::F([1, 3, 5]),
            Obj::F([2, 4, 5]),
        ]);
        assert!(ColorGraph::of(&tetra).small_cut().is_none());
    }
}
