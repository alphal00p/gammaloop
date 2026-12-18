//! Persist authoritative tensor metadata and operation flags, never planner caches.
//!
//! These archives are trusted GammaLoop state files. Decoding trusts stored
//! metadata, restores stored regional facts without inference, and delegates
//! payload decoding to Symbolica, whose Atom decoder is
//! not safe for untrusted bytes. The fixed magic and version reject unsupported
//! formats before the Atom decoder can interpret their bytes as an allocation length.
use super::SymbolicTensor;
use super::composition::{
    BuiltOccurrenceExpr, ExplicitIndexOccurrences, OccurrenceExpr, OccurrenceMerge,
};
use super::inference::BorrowedTensorParts;
use super::regions::AdmittedInterfaces;
use crate::CookSettings;
use crate::tensor::TensorProofs;
use ahash::{AHashMap, AHashSet};
use bincode::config;
use bincode::de::Decoder;
use bincode::enc::Encoder;
use bincode::error::{AllowedEnumVariants, DecodeError, EncodeError};
use bincode::{Decode, Encode};
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{
    PartialIndex, PartialSlot, PartialStructure, PartialStructureExt,
};
use spenso::structure::representation::{LibrarySlot, RepName};
use spenso::structure::slot::IsAbstractSlot;
use std::collections::HashMap;
use std::io::{Cursor, Error as IoError, ErrorKind, Read, Result as IoResult, Write};
use std::sync::{Arc, Mutex};
use symbolica::atom::{Atom, AtomView};
use symbolica::state::HasStateMap;

pub(super) const TENSOR_ARCHIVE_MAGIC: [u8; 8] = [0xd9, b'I', b'D', b'E', b'N', b'S', b'O', 0];
/// Version 2 added regional tensor interfaces and raw leaf ports to the
/// persisted proofs. Version 3 keeps that layout and additionally stores native
/// composite slot dimensions (`Dimension::Expr`), producer-scoped private
/// indices (`AbstractIndex::Scoped`), and factored branch occurrence histories.
pub(super) const TENSOR_ARCHIVE_VERSION: u8 = 3;

/// Public Symbolica stream fragments. Payload bytes occur once in the archive;
/// every fact refers to the exact borrowed subtree bytes written by Symbolica.
/// Its framing is captured verbatim instead of reproducing its encoding format.
#[derive(Debug, Encode, Decode)]
enum AtomFragment {
    Bytes(Vec<u8>),
    Payload { offset: usize, length: usize },
}

struct AtomFragmentWriter<'a> {
    payload: &'a [u8],
    prefix_length: usize,
    fragments: Vec<AtomFragment>,
}

impl Write for AtomFragmentWriter<'_> {
    fn write(&mut self, bytes: &[u8]) -> IoResult<usize> {
        let offset = (bytes.as_ptr() as usize).checked_sub(self.payload.as_ptr() as usize);
        if let Some(offset) = offset
            && offset
                .checked_add(bytes.len())
                .is_some_and(|end| end <= self.payload.len())
        {
            self.fragments.push(AtomFragment::Payload {
                offset: self.prefix_length + offset,
                length: bytes.len(),
            });
        } else {
            self.fragments.push(AtomFragment::Bytes(bytes.to_vec()));
        }
        Ok(bytes.len())
    }

    fn flush(&mut self) -> IoResult<()> {
        Ok(())
    }
}

struct AtomFragmentReader<'a> {
    payload: &'a [u8],
    fragments: &'a [AtomFragment],
    fragment: usize,
    offset: usize,
}

impl Read for AtomFragmentReader<'_> {
    fn read(&mut self, output: &mut [u8]) -> IoResult<usize> {
        while let Some(fragment) = self.fragments.get(self.fragment) {
            let bytes = match fragment {
                AtomFragment::Bytes(bytes) => bytes.as_slice(),
                AtomFragment::Payload { offset, length } => offset
                    .checked_add(*length)
                    .and_then(|end| self.payload.get(*offset..end))
                    .ok_or_else(|| {
                        IoError::new(
                            ErrorKind::InvalidData,
                            "tensor fact payload range is outside its atom",
                        )
                    })?,
            };
            if self.offset == bytes.len() {
                self.fragment += 1;
                self.offset = 0;
                continue;
            }
            let count = output.len().min(bytes.len() - self.offset);
            output[..count].copy_from_slice(&bytes[self.offset..self.offset + count]);
            self.offset += count;
            return Ok(count);
        }
        Ok(0)
    }
}

#[cfg_attr(test, derive(Clone))]
enum WireOccurrenceNode {
    Leaf {
        indices: Vec<LibrarySlot<AbstractIndex>>,
        dummies: Vec<bool>,
        orientations: Vec<u8>,
    },
    Product(Vec<usize>),
    Alternatives(Vec<usize>),
}

impl Encode for WireOccurrenceNode {
    fn encode<E: Encoder>(&self, encoder: &mut E) -> Result<(), EncodeError> {
        match self {
            Self::Leaf {
                indices,
                dummies,
                orientations,
            } => {
                0u8.encode(encoder)?;
                indices.encode(encoder)?;
                dummies.encode(encoder)?;
                orientations.encode(encoder)
            }
            Self::Product(children) => {
                1u8.encode(encoder)?;
                children.encode(encoder)
            }
            Self::Alternatives(children) => {
                2u8.encode(encoder)?;
                children.encode(encoder)
            }
        }
    }
}

impl<C: HasStateMap> Decode<C> for WireOccurrenceNode {
    fn decode<D: Decoder<Context = C>>(decoder: &mut D) -> Result<Self, DecodeError> {
        match u8::decode(decoder)? {
            0 => Ok(Self::Leaf {
                indices: Vec::<LibrarySlot<AbstractIndex>>::decode(decoder)?,
                dummies: Vec::<bool>::decode(decoder)?,
                orientations: Vec::<u8>::decode(decoder)?,
            }),
            1 => Ok(Self::Product(Vec::<usize>::decode(decoder)?)),
            2 => Ok(Self::Alternatives(Vec::<usize>::decode(decoder)?)),
            found => Err(DecodeError::UnexpectedVariant {
                type_name: "WireOccurrenceNode",
                allowed: &AllowedEnumVariants::Allowed(&[0, 1, 2]),
                found: u32::from(found),
            }),
        }
    }
}

type WireFlatOccurrences = (Vec<LibrarySlot<AbstractIndex>>, Vec<bool>, Vec<u8>);

fn encode_flat_occurrences(
    occurrences: &ExplicitIndexOccurrences,
) -> Result<WireFlatOccurrences, EncodeError> {
    occurrences
        .validate()
        .map_err(|error| EncodeError::OtherString(error.to_string()))?;
    let mut indices = Vec::new();
    let mut dummies = Vec::new();
    let mut orientations = Vec::new();
    for (slot, total, base, dual) in occurrences.oriented_entries() {
        indices.push(slot);
        dummies.push(total == 2);
        orientations.push((base as u8) | ((dual as u8) << 2));
    }
    Ok((indices, dummies, orientations))
}

fn decode_flat_occurrences(
    indices: Vec<LibrarySlot<AbstractIndex>>,
    dummies: Vec<bool>,
    orientations: Vec<u8>,
) -> Result<ExplicitIndexOccurrences, DecodeError> {
    if indices.len() != dummies.len() || indices.len() != orientations.len() {
        return Err(DecodeError::OtherString(
            "serialized tensor index identities, dummy mask and orientation bounds have different lengths".into(),
        ));
    }
    let mut entries = Vec::with_capacity(indices.len());
    for ((slot, dummy), orientations) in indices.into_iter().zip(dummies).zip(orientations) {
        let total = 1 + usize::from(dummy);
        let base = usize::from(orientations & 3);
        let dual = usize::from((orientations >> 2) & 3);
        let representative = if !slot.rep().rep.is_base() {
            dual
        } else {
            base
        };
        if orientations & !15 != 0
            || base > 2
            || dual > 2
            || base > total
            || dual > total
            || base + dual < total
            || representative == 0
            || (slot.rep().rep.is_self_dual() && dual != 0)
        {
            return Err(DecodeError::OtherString(
                "serialized tensor orientation bounds disagree with its index multiplicity or representative".into(),
            ));
        }
        entries.push((slot, total, base, dual));
    }
    // Imported symbols can have a different ordering. Restore sorted identities
    // in linearithmic time and reject duplicate collision keys.
    if !entries
        .windows(2)
        .all(|pair| ExplicitIndexOccurrences::compare(&pair[0].0, &pair[1].0).is_lt())
    {
        entries.sort_by(|left, right| ExplicitIndexOccurrences::compare(&left.0, &right.0));
    }
    if entries
        .windows(2)
        .any(|pair| ExplicitIndexOccurrences::compare(&pair[0].0, &pair[1].0).is_eq())
    {
        return Err(DecodeError::OtherString(
            "serialized tensor index identities must have unique collision keys".into(),
        ));
    }
    Ok(ExplicitIndexOccurrences::from_raw_entries(
        entries,
        OccurrenceMerge::Product,
        None,
        false,
    ))
}

impl Encode for ExplicitIndexOccurrences {
    fn encode<E: Encoder>(&self, encoder: &mut E) -> Result<(), EncodeError> {
        let (indices, dummies, orientations) = encode_flat_occurrences(self)?;
        indices.encode(encoder)?;
        dummies.encode(encoder)?;
        orientations.encode(encoder)?;
        let mut nodes = Vec::<WireOccurrenceNode>::new();
        if let Some(root) = &self.expr {
            let (in_degree, topo) = Self::collect_flat_dag(root);
            let mut visited = AHashMap::<usize, usize>::with_capacity(topo.len());
            for node in topo {
                let key = Arc::as_ptr(node) as usize;
                let wire = match node.as_ref() {
                    OccurrenceExpr::Leaf(leaf) => {
                        let (indices, dummies, orientations) = encode_flat_occurrences(leaf)?;
                        WireOccurrenceNode::Leaf {
                            indices,
                            dummies,
                            orientations,
                        }
                    }
                    OccurrenceExpr::Product(_) => WireOccurrenceNode::Product(
                        Self::flattened_children(node, &in_degree)
                            .into_iter()
                            .map(|child| visited[&(Arc::as_ptr(child) as usize)])
                            .collect(),
                    ),
                    OccurrenceExpr::Alternatives(_) => WireOccurrenceNode::Alternatives(
                        Self::flattened_children(node, &in_degree)
                            .into_iter()
                            .map(|child| visited[&(Arc::as_ptr(child) as usize)])
                            .collect(),
                    ),
                };
                let index = nodes.len();
                nodes.push(wire);
                visited.insert(key, index);
            }
        }
        nodes.encode(encoder)
    }
}

impl<C: HasStateMap> Decode<C> for ExplicitIndexOccurrences {
    fn decode<D: Decoder<Context = C>>(decoder: &mut D) -> Result<Self, DecodeError> {
        let indices = Vec::<LibrarySlot<AbstractIndex>>::decode(decoder)?;
        let dummies = Vec::<bool>::decode(decoder)?;
        let orientations = Vec::<u8>::decode(decoder)?;
        let mut occurrences = decode_flat_occurrences(indices, dummies, orientations)?;
        let nodes = Vec::<WireOccurrenceNode>::decode(decoder)?;
        if !nodes.is_empty() {
            let node_count = nodes.len();
            for (index, node) in nodes.iter().enumerate() {
                match node {
                    WireOccurrenceNode::Leaf { .. } => {}
                    WireOccurrenceNode::Product(children) => {
                        if children.is_empty() || children.iter().any(|&child| child >= index) {
                            return Err(DecodeError::OtherString(
                                "serialized tensor occurrence graph has an invalid product child reference".into(),
                            ));
                        }
                    }
                    WireOccurrenceNode::Alternatives(children) => {
                        if children.is_empty() || children.iter().any(|&child| child >= index) {
                            return Err(DecodeError::OtherString(
                                "serialized tensor occurrence graph has an invalid branch child reference".into(),
                            ));
                        }
                    }
                }
            }

            // Count parent references in reverse topological order and absorb
            // single-parent nested chains (`Product`-in-`Product`,
            // `Alternatives`-in-`Alternatives`) before building any summaries.
            let mut remaining_uses = vec![0usize; node_count];
            let mut only_parent = vec![node_count; node_count];
            let mut absorbed = vec![false; node_count];
            remaining_uses[node_count - 1] = 1;
            for index in (0..node_count).rev() {
                if remaining_uses[index] == 0 {
                    return Err(DecodeError::OtherString(
                        "serialized tensor occurrence graph contains an unreachable node".into(),
                    ));
                }
                if remaining_uses[index] == 1 && only_parent[index] < node_count {
                    let parent = only_parent[index];
                    absorbed[index] = matches!(
                        (&nodes[index], &nodes[parent]),
                        (
                            WireOccurrenceNode::Product(_),
                            WireOccurrenceNode::Product(_)
                        ) | (
                            WireOccurrenceNode::Alternatives(_),
                            WireOccurrenceNode::Alternatives(_)
                        )
                    );
                }
                match &nodes[index] {
                    WireOccurrenceNode::Leaf { .. } => {}
                    WireOccurrenceNode::Product(children)
                    | WireOccurrenceNode::Alternatives(children) => {
                        for &child in children {
                            remaining_uses[child] += 1;
                            only_parent[child] = index;
                        }
                    }
                }
            }

            let mut raw_nodes = nodes.into_iter().map(Some).collect::<Vec<_>>();
            let mut rebuilt = vec![None::<BuiltOccurrenceExpr>; node_count];
            let take_built =
                |child: usize,
                 remaining_uses: &mut [usize],
                 rebuilt: &mut [Option<BuiltOccurrenceExpr>]| {
                    remaining_uses[child] -= 1;
                    if remaining_uses[child] == 0 {
                        rebuilt[child].take().expect("evaluated non-absorbed child")
                    } else {
                        rebuilt[child]
                            .as_ref()
                            .expect("evaluated shared child")
                            .clone()
                    }
                };

            for index in 0..node_count {
                if absorbed[index] {
                    continue;
                }
                let node = raw_nodes[index]
                    .take()
                    .expect("unvisited non-absorbed node");
                let built = match node {
                    WireOccurrenceNode::Leaf {
                        indices,
                        dummies,
                        orientations,
                    } => BuiltOccurrenceExpr::from_flat(decode_flat_occurrences(
                        indices,
                        dummies,
                        orientations,
                    )?),
                    WireOccurrenceNode::Product(children) => {
                        let mut stack = children.into_iter().rev().collect::<Vec<_>>();
                        let mut parts = Vec::with_capacity(stack.len());
                        while let Some(child) = stack.pop() {
                            if absorbed[child] {
                                let inner = match raw_nodes[child]
                                    .take()
                                    .expect("each absorbed node has a unique parent")
                                {
                                    WireOccurrenceNode::Product(inner) => inner,
                                    _ => unreachable!("product only absorbs product children"),
                                };
                                stack.extend(inner.into_iter().rev());
                            } else {
                                parts.push(take_built(child, &mut remaining_uses, &mut rebuilt));
                            }
                        }
                        BuiltOccurrenceExpr::combine(parts, OccurrenceMerge::Product)
                    }
                    WireOccurrenceNode::Alternatives(children) => {
                        let mut stack = children.into_iter().rev().collect::<Vec<_>>();
                        let mut parts = Vec::with_capacity(stack.len());
                        while let Some(child) = stack.pop() {
                            if absorbed[child] {
                                let inner = match raw_nodes[child]
                                    .take()
                                    .expect("each absorbed node has a unique parent")
                                {
                                    WireOccurrenceNode::Alternatives(inner) => inner,
                                    _ => unreachable!(
                                        "alternatives only absorbs alternatives children"
                                    ),
                                };
                                stack.extend(inner.into_iter().rev());
                            } else {
                                parts.push(take_built(child, &mut remaining_uses, &mut rebuilt));
                            }
                        }
                        BuiltOccurrenceExpr::combine(parts, OccurrenceMerge::Alternatives)
                    }
                };
                rebuilt[index] = Some(built.share_if_needed(remaining_uses[index] > 1));
            }

            let root =
                take_built(node_count - 1, &mut remaining_uses, &mut rebuilt).into_occurrences();
            root.validate()
                .map_err(|error| DecodeError::OtherString(error.to_string()))?;
            if !root.same_summary(&occurrences) {
                return Err(DecodeError::OtherString(
                    "serialized tensor occurrence branches disagree with aggregate index bounds"
                        .into(),
                ));
            }
            occurrences.expr = root.expr;
        }
        Ok(occurrences)
    }
}

impl Encode for BorrowedTensorParts<'_> {
    fn encode<E: Encoder>(&self, encoder: &mut E) -> Result<(), EncodeError> {
        let occurrences = self
            .explicit_index_occurrences()
            .map_err(|error| EncodeError::OtherString(error.to_string()))?;
        let _ = self.product_is_normalized();
        TENSOR_ARCHIVE_MAGIC.encode(encoder)?;
        TENSOR_ARCHIVE_VERSION.encode(encoder)?;
        let payload = bincode::encode_to_vec(self.expression, config::standard())?;
        let raw = self.expression.as_view().get_data();
        let prefix_length = payload
            .len()
            .checked_sub(raw.len())
            .ok_or(EncodeError::Other(
                "Symbolica atom stream does not contain its borrowed payload",
            ))?;
        if payload[prefix_length..] != *raw {
            return Err(EncodeError::Other(
                "Symbolica atom stream does not end with its borrowed payload",
            ));
        }
        payload.encode(encoder)?;
        // Canonical storage order alone cannot reconstruct the public axis order.
        self.structure.logical_slots().encode(encoder)?;
        // Operation flags need not match root syntax: negating a metric preserves
        // its metric classification.
        self.is_metric.encode(encoder)?;
        self.is_composite.encode(encoder)?;
        // Readiness controls the next product's notation, so import retains it
        // rather than classifying the normalized payload again.
        self.proofs
            .normalized_product
            .get()
            .copied()
            .encode(encoder)?;
        occurrences.encode(encoder)?;
        let read_leaf = self.proofs.leaf_interfaces.reader();
        let mut pending = vec![self.expression.as_view()];
        let mut seen = AHashSet::new();
        let mut records = Vec::new();
        while let Some(value) = pending.pop() {
            if !seen.insert(value.get_data()) {
                continue;
            }
            match value {
                AtomView::Fun(function) => pending.extend(function.iter()),
                AtomView::Add(sum) => pending.extend(sum.iter()),
                AtomView::Mul(product) => pending.extend(product.iter()),
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    pending.extend([base, exponent]);
                }
                AtomView::Num(_) | AtomView::Var(_) => {}
            }
            let interface = self.proofs.retained_interface(value);
            let leaf = read_leaf(value);
            if interface.is_none() && leaf.is_none() {
                continue;
            }
            let mut writer = AtomFragmentWriter {
                payload: raw,
                prefix_length,
                fragments: Vec::new(),
            };
            value
                .write(&mut writer)
                .map_err(|error| EncodeError::OtherString(error.to_string()))?;
            records.push((
                writer.fragments,
                interface.map(|value| value.logical_slots()),
                leaf,
            ));
        }
        records.encode(encoder)
    }
}

impl Encode for SymbolicTensor<PartialStructure> {
    fn encode<E: Encoder>(&self, encoder: &mut E) -> Result<(), EncodeError> {
        self.borrowed_parts().encode(encoder)
    }
}

impl<C: HasStateMap> Decode<C> for SymbolicTensor<PartialStructure> {
    fn decode<D: Decoder<Context = C>>(decoder: &mut D) -> Result<Self, DecodeError> {
        if <[u8; 8]>::decode(decoder)? != TENSOR_ARCHIVE_MAGIC {
            return Err(DecodeError::Other(
                "unrecognized symbolic tensor archive magic; legacy archives are unsupported",
            ));
        }
        let version = u8::decode(decoder)?;
        if version != TENSOR_ARCHIVE_VERSION {
            return Err(DecodeError::UnexpectedVariant {
                type_name: "symbolic tensor archive version",
                allowed: &AllowedEnumVariants::Allowed(&[TENSOR_ARCHIVE_VERSION as u32]),
                found: u32::from(version),
            });
        }
        let payload = Vec::<u8>::decode(decoder)?;
        let mut reader = Cursor::new(&payload);
        let expression = Atom::import_with_map(&mut reader, decoder.context().get_state_map())
            .map_err(|error| DecodeError::OtherString(error.to_string()))?;
        if reader.position() != payload.len() as u64 {
            return Err(DecodeError::Other("trailing bytes in tensor payload"));
        }
        let slots = Vec::<PartialSlot>::decode(decoder)?;
        let is_metric = bool::decode(decoder)?;
        let is_composite = bool::decode(decoder)?;
        let normalized_product = Option::<bool>::decode(decoder)?;
        let occurrences = ExplicitIndexOccurrences::decode(decoder)?;
        let structure = PartialStructure::from_logical_slots(slots.iter().copied());
        if structure.logical_slots() != slots {
            return Err(DecodeError::OtherString(
                "serialized tensor interface has noncanonical open-port identities".into(),
            ));
        }
        if normalized_product == Some(true) {
            for slot in &slots {
                let open = match slot.aind {
                    PartialIndex::Open(_) => true,
                    PartialIndex::Explicit(index) => CookSettings::index_has_open_port(index)
                        .map_err(|error| DecodeError::OtherString(error.to_string()))?,
                };
                if open {
                    return Err(DecodeError::OtherString(
                        "serialized tensor product readiness cannot include unresolved public ports".into(),
                    ));
                }
            }
        }
        let boundary = ExplicitIndexOccurrences::from_interface(&structure);
        boundary
            .validate()
            .map_err(|error| DecodeError::OtherString(error.to_string()))?;
        if !boundary.is_bounded_by(&occurrences) {
            return Err(DecodeError::OtherString(
                "serialized tensor index metadata does not cover its free interface".into(),
            ));
        }
        // This is an admitted tensor archive, not raw expression/parts intake.
        // Its construction history is authoritative even after cancellation or
        // power coalescence changes the normalized payload's apparent indices.
        // Retained uses and independent variance maxima are construction
        // history, so they need not equal the exposed free-port inventory.
        let mut proofs = TensorProofs::default();
        let _ = proofs.occurrences.set(Arc::new(occurrences));
        if let Some(normalized) = normalized_product {
            let _ = proofs.normalized_product.set(normalized);
        }
        let records = Vec::<(
            Vec<AtomFragment>,
            Option<Vec<PartialSlot>>,
            Option<(bool, Vec<Atom>)>,
        )>::decode(decoder)?;
        // Same-state decoding uses verified subtree ranges directly. If symbol
        // remapping changes layout or normalization, import each stored key
        // independently, so its facts follow the correct normalized subtree.
        // Storage is linear in payload plus fact records. Remapped decoding can
        // visit nested subtree bytes repeatedly; it never infers their interface.
        let raw = expression.as_view().get_data();
        let prefix_length = payload.len().checked_sub(raw.len());
        let mut borrowed = AHashMap::new();
        if let Some(prefix_length) = prefix_length
            && payload[prefix_length..] == *raw
        {
            let mut pending = vec![expression.as_view()];
            while let Some(value) = pending.pop() {
                let bytes = value.get_data();
                if let Some(offset) = (bytes.as_ptr() as usize).checked_sub(raw.as_ptr() as usize)
                    && offset
                        .checked_add(bytes.len())
                        .is_some_and(|end| end <= raw.len())
                {
                    borrowed.insert((prefix_length + offset, bytes.len()), value);
                }
                match value {
                    AtomView::Fun(function) => pending.extend(function.iter()),
                    AtomView::Add(sum) => pending.extend(sum.iter()),
                    AtomView::Mul(product) => pending.extend(product.iter()),
                    AtomView::Pow(power) => {
                        let (base, exponent) = power.get_base_exp();
                        pending.extend([base, exponent]);
                    }
                    AtomView::Num(_) | AtomView::Var(_) => {}
                }
            }
        }
        let mut interfaces = AdmittedInterfaces::for_expression(expression.as_view());
        let mut leaves = HashMap::new();
        for (fragments, interface, leaf) in records {
            let cached = match fragments.as_slice() {
                [prefix @ .., AtomFragment::Payload { offset, length }]
                    if prefix
                        .iter()
                        .all(|part| matches!(part, AtomFragment::Bytes(_))) =>
                {
                    borrowed.get(&(*offset, *length)).copied()
                }
                _ => None,
            };
            let imported;
            let value = if let Some(value) = cached {
                value
            } else {
                let mut reader = AtomFragmentReader {
                    payload: &payload,
                    fragments: &fragments,
                    fragment: 0,
                    offset: 0,
                };
                imported = Atom::import_with_map(&mut reader, decoder.context().get_state_map())
                    .map_err(|error| DecodeError::OtherString(error.to_string()))?;
                let mut extra = [0];
                if reader
                    .read(&mut extra)
                    .map_err(|error| DecodeError::OtherString(error.to_string()))?
                    != 0
                {
                    return Err(DecodeError::Other("trailing bytes in tensor fact key"));
                }
                imported.as_view()
            };
            if let Some(slots) = interface {
                let interface = PartialStructure::from_logical_slots(slots.iter().copied());
                if interface.logical_slots() != slots {
                    return Err(DecodeError::Other(
                        "serialized regional interface has noncanonical open-port identities",
                    ));
                }
                interfaces.insert(value, interface);
            }
            if let Some(leaf) = leaf {
                leaves.insert(value.to_owned(), leaf);
            }
        }
        interfaces.insert(expression.as_view(), structure.clone());
        let _ = proofs.admitted_interfaces.set(Arc::new(interfaces));
        proofs.leaf_interfaces = Arc::new(Mutex::new(leaves)).into();
        Ok(Self {
            expression,
            structure,
            is_metric,
            is_composite,
            work: Default::default(),
            proofs,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::super::inference::tests::{
        INFERENCE_CALLS, INFERENCE_VISITS, OCCURRENCE_FUNCTION_VISITS, SCOPE_VALIDATIONS,
        SPLIT_REBUILD_BYTES_PROCESSED,
    };
    use super::{
        ExplicitIndexOccurrences, OccurrenceExpr, SymbolicTensor, TENSOR_ARCHIVE_MAGIC,
        TENSOR_ARCHIVE_VERSION, WireOccurrenceNode,
    };
    use crate::representations::ColorFundamental;
    use crate::tensor::composition::{
        BOUNDS_PROD_MERGES, MatrixChannel, SCOPED_DUMMIES_GRAPH_PROBES, SCOPED_DUMMIES_LEAF_MAPS,
        SCOPED_DUMMIES_WORK_NODES, TensorCompositionError,
    };
    use crate::tensor::network_metadata_tests::RAW_PARSER_ADMISSIONS;
    use crate::tensor::{SymbolicNetExt, SymbolicNetParse};
    use crate::test_support;
    use base64::Engine;
    use base64::engine::general_purpose::STANDARD;
    use bincode::config;
    use bincode::error::{AllowedEnumVariants, DecodeError};
    use spenso::network::library::symbolic::ETS;
    use spenso::network::parsing::ParseSettings;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::structure::partial::{
        OpenPortId, PartialIndex, PartialStructure, PartialStructureExt,
    };
    use spenso::structure::representation::{
        Euclidean, LibraryRep, LibrarySlot, Minkowski, RepName, Representation,
    };
    use spenso::structure::slot::IsAbstractSlot;
    use spenso::{bracket, tensor_symbol};
    use std::collections::HashMap;
    use std::env;
    use std::io::Cursor;
    use std::process::Command;
    use std::sync::Arc;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::thread;
    use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
    use symbolica::state::{State, StateMap};
    use symbolica::{function, symbol};

    #[test]
    fn tensor_archive_shares_nested_fact_payload_bytes() {
        test_support::test_initialize();
        let wrapper = symbol!("archive_scalar_wrapper");
        let mut expression = Atom::var(symbol!("archive_scalar_argument"));
        for _ in 0..256 {
            expression = function!(wrapper, expression);
        }
        let source = SymbolicTensor::infer(expression).unwrap();
        let mut pending = vec![source.expression().as_view()];
        while let Some(value) = pending.pop() {
            source
                .proofs
                .retain_interface(value, PartialStructure::from_logical_slots([]));
            match value {
                AtomView::Fun(function) => pending.extend(function.iter()),
                AtomView::Add(sum) => pending.extend(sum.iter()),
                AtomView::Mul(product) => pending.extend(product.iter()),
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    pending.extend([base, exponent]);
                }
                AtomView::Num(_) | AtomView::Var(_) => {}
            }
        }
        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        let bytes = bincode::encode_to_vec(&source, config::standard()).unwrap();
        assert!(
            bytes.len() < 32 * source.expression().as_view().get_byte_size(),
            "nested facts must refer to shared payload bytes, not serialize every full subtree",
        );
        let (restored, used): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(
                &bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(used, bytes.len());
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
        let mut pending = vec![restored.expression().as_view()];
        while let Some(value) = pending.pop() {
            assert_eq!(
                restored.proofs.retained_interface(value),
                Some(PartialStructure::from_logical_slots([])),
            );
            match value {
                AtomView::Fun(function) => pending.extend(function.iter()),
                AtomView::Add(sum) => pending.extend(sum.iter()),
                AtomView::Mul(product) => pending.extend(product.iter()),
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    pending.extend([base, exponent]);
                }
                AtomView::Num(_) | AtomView::Var(_) => {}
            }
        }
    }

    #[test]
    fn tensor_archive_preserves_republished_subtree_facts() {
        test_support::test_initialize();
        let rep = Minkowski {}.new_rep(4).to_lib();
        let ports = [97215, 97211].map(|index| {
            rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(index))
                .to_atom()
        });
        let leaf = function!(tensor_symbol!("archive_kept_leaf"), &ports[0], &ports[1]);
        let sibling = function!(tensor_symbol!("archive_omitted_leaf"), &ports[0], &ports[1]);
        let term = SymbolicTensor::infer(Atom::num(2) * &leaf).unwrap();
        let other = SymbolicTensor::infer(sibling.clone()).unwrap();
        let leaf_interface = term.proofs.retained_interface(leaf.as_view()).unwrap();
        let sum = term.try_add(&other).unwrap();
        assert_eq!(
            sum.proofs.retained_interface(term.expression().as_view()),
            Some(term.structure.clone())
        );
        assert!(sum.proofs.retained_interface(sibling.as_view()).is_some());
        assert!(
            sum.admitted_leaf_interfaces()
                .lock()
                .unwrap()
                .contains_key(&sibling)
        );

        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        RAW_PARSER_ADMISSIONS.with(|count| count.set(0));
        let published = sum
            .with_produced_expression(term.expression().clone())
            .unwrap();
        let bytes = bincode::encode_to_vec(&published, config::standard()).unwrap();
        let (restored, used): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(
                &bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(used, bytes.len());
        for value in [&published, &restored] {
            assert_eq!(value.expression(), term.expression());
            assert_eq!(value.structure, sum.structure);
            assert_eq!(
                value.proofs.retained_interface(term.expression().as_view()),
                Some(sum.structure.clone())
            );
            assert_eq!(
                value.proofs.retained_interface(leaf.as_view()),
                Some(leaf_interface.clone())
            );
            assert!(value.proofs.retained_interface(sibling.as_view()).is_none());
            let leaves = value.admitted_leaf_interfaces();
            let leaves = leaves.lock().unwrap();
            let (tensorial, written_ports) = &leaves[&leaf];
            assert!(*tensorial);
            assert_eq!(written_ports.as_slice(), ports.as_slice());
            assert!(!leaves.contains_key(&sibling));
        }
        let network = restored
            .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
            .unwrap();
        assert_eq!(network.simple_execute::<()>().unwrap(), *term.expression());
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
        assert_eq!(RAW_PARSER_ADMISSIONS.with(|count| count.get()), 0);
    }

    #[test]
    fn decoded_nested_regions_remain_contractible_after_scalar_rewrites() {
        test_support::test_initialize();
        let representation = Minkowski {}.new_rep(4).to_lib();
        let [free, left, right] = [97201, 97203, 97205].map(|index| {
            representation
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(index))
                .to_atom()
        });
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let open = tensor_symbol!(
            "archive_nested_open",
            norm = move |_node, _out| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let pair = function!(ETS.metric, &left, &right)
            * function!(tensor_symbol!("archive_nested_left"), &left)
            * function!(tensor_symbol!("archive_nested_right"), &right);
        let weight = Atom::var(symbol!("archive_nested_weight"));
        for nested in [pair.clone(), (&pair + &weight).pow(2)] {
            let source = SymbolicTensor::infer(function!(open, &free) * nested).unwrap();
            let rewritten = Atom::num(2) * source.expression();
            let expected = source
                .with_produced_expression(rewritten.clone())
                .unwrap()
                .contract(Default::default())
                .unwrap();
            let bytes = bincode::encode_to_vec(&source, config::standard()).unwrap();
            calls.store(0, Ordering::Relaxed);
            INFERENCE_CALLS.with(|count| count.set(0));
            INFERENCE_VISITS.with(|count| count.set(0));
            let (restored, used): (SymbolicTensor<PartialStructure>, _) =
                bincode::decode_from_slice_with_context(
                    &bytes,
                    config::standard(),
                    StateMap::default(),
                )
                .unwrap();
            assert_eq!(used, bytes.len());
            assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
            assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
            assert_eq!(
                calls.load(Ordering::Relaxed),
                0,
                "decode must not replay normalizers"
            );
            assert_eq!(restored.structure, source.structure);
            assert_eq!(
                restored
                    .explicit_index_occurrences()
                    .unwrap()
                    .oriented_entries()
                    .collect::<Vec<_>>(),
                source
                    .explicit_index_occurrences()
                    .unwrap()
                    .oriented_entries()
                    .collect::<Vec<_>>()
            );
            INFERENCE_CALLS.with(|count| count.set(0));
            INFERENCE_VISITS.with(|count| count.set(0));
            let actual = restored
                .with_produced_expression(rewritten)
                .unwrap()
                .contract(Default::default())
                .unwrap();
            assert_eq!(actual, expected);
            assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
            assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
        }
    }

    #[test]
    fn tensor_archive_preserves_detached_zero_channel_inference_convention() {
        test_support::test_initialize();
        let minkowski = Minkowski {}.new_rep(4).to_lib();
        let euclidean = Euclidean {}.new_rep(4).to_lib();
        let fundamental = ColorFundamental {}.new_rep(3).to_lib();
        let port = |representation: Representation<LibraryRep>, index| {
            representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(index)))
        };
        let cases = [
            (
                SymbolicTensor::composite_interface([port(minkowski, 90), port(minkowski, 30)]),
                Some(MatrixChannel {
                    input: 0,
                    output: 1,
                }),
            ),
            (
                PartialStructure::from_logical_slots([
                    port(fundamental.dual(), 30),
                    port(fundamental, 90),
                ]),
                Some(MatrixChannel {
                    input: 1,
                    output: 0,
                }),
            ),
            (
                SymbolicTensor::composite_interface([
                    port(minkowski, 90),
                    port(minkowski, 30),
                    port(euclidean, 9),
                    port(euclidean, 8),
                ]),
                None,
            ),
        ];
        for (interface, expected) in cases {
            let source = SymbolicTensor::from_declared_parts(Atom::Zero, interface).unwrap();
            assert_eq!(source.matrix_channel(), expected);
            let bytes = bincode::encode_to_vec(&source, config::standard()).unwrap();
            let (decoded, consumed): (SymbolicTensor<PartialStructure>, _) =
                bincode::decode_from_slice_with_context(
                    &bytes,
                    config::standard(),
                    StateMap::default(),
                )
                .unwrap();
            assert_eq!(consumed, bytes.len());
            assert_eq!(decoded, source);
            assert_eq!(decoded.matrix_channel(), expected);
        }
    }

    #[test]
    fn tensor_archive_preserves_canonical_composite_axes_and_retires_zero_history() {
        test_support::test_initialize();
        let representation = Minkowski {}.new_rep(4).to_lib();
        let ports = [98197, 98191]
            .map(|index| representation.slot(PartialIndex::Explicit(AbstractIndex::Normal(index))));
        let atom = function!(
            tensor_symbol!("archive_composite_axes"),
            representation
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(98197))
                .to_atom(),
            representation
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(98191))
                .to_atom()
        );
        let leaf = SymbolicTensor::from_declared_parts(
            atom.clone(),
            PartialStructure::from_logical_slots(ports),
        )
        .unwrap();
        let scalar = SymbolicTensor::infer(Atom::num(2)).unwrap();
        let probe = SymbolicTensor::infer(function!(
            tensor_symbol!("archive_composite_probe"),
            representation
                .slot::<AbstractIndex, _>(AbstractIndex::Normal(98191))
                .to_atom()
        ))
        .unwrap();
        for source in [
            leaf.multiply(&scalar).unwrap(),
            leaf.try_sub(&leaf).unwrap(),
        ] {
            assert_eq!(source.structure.logical_slots(), [ports[1], ports[0]]);
            let bytes = bincode::encode_to_vec(&source, config::standard()).unwrap();
            let (decoded, consumed): (SymbolicTensor<PartialStructure>, _) =
                bincode::decode_from_slice_with_context(
                    &bytes,
                    config::standard(),
                    StateMap::default(),
                )
                .unwrap();
            assert_eq!(consumed, bytes.len());
            assert_eq!(decoded, source);
            assert_eq!(decoded.presentation_atom(), source.expression);
            let contracted = decoded.multiply(&probe).unwrap();
            assert_eq!(contracted.structure.logical_slots(), [ports[0]]);
            // The decoded pair stays recorded: a live pair is renamed apart
            // from a third use, while a zero's dead pair leaves it a new port.
            let third = contracted.multiply(&probe);
            if source.is_zero() {
                let third = third.unwrap();
                assert!(third.is_zero());
                assert_eq!(third.rank(), 2);
            } else {
                test_support::assert_port_kept_beside_renamed_pair(
                    &third.unwrap(),
                    representation.slot(AbstractIndex::Normal(98191)),
                );
            }
        }
        assert_eq!(leaf.structure.logical_slots(), ports);
        assert_eq!(leaf.expression, atom);
    }

    #[test]
    fn tensor_archive_preserves_ranked_zero_and_logical_open_port_order() {
        let structure = PartialStructure::from_logical_slots([
            Minkowski {}
                .new_rep(4)
                .to_lib()
                .slot(PartialIndex::Open(OpenPortId(0))),
            Euclidean {}
                .new_rep(3)
                .to_lib()
                .slot(PartialIndex::Open(OpenPortId(1))),
        ]);
        let source = SymbolicTensor::from_produced_parts(Atom::Zero, structure).unwrap();
        let bytes = bincode::encode_to_vec(&source, config::standard()).unwrap();
        let (decoded, consumed): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(
                &bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(consumed, bytes.len());
        assert!(decoded.same_value(&source));
        assert_eq!(decoded, source);
        assert_eq!(decoded.rank(), 2);
        assert_eq!(
            decoded.structure.logical_slots(),
            source.structure.logical_slots()
        );
        assert!(decoded.proofs.is_admitted());
        assert_eq!(
            decoded.proofs.normalized_product.get(),
            source.proofs.normalized_product.get()
        );
        assert!(decoded.work.observations().is_none());
        assert!(decoded.work.graph().is_none());
    }

    #[test]
    fn tensor_intake_rejects_invalid_parts_before_encoding() {
        let structure = PartialStructure::from_logical_slots([Minkowski {}
            .new_rep(4)
            .to_lib()
            .slot(PartialIndex::Open(OpenPortId(0)))]);
        assert!(SymbolicTensor::from_declared_parts(Atom::one(), structure).is_err());
    }

    #[test]
    fn tensor_archive_rejects_malformed_index_metadata() {
        let slot = Minkowski {}
            .new_rep(4)
            .to_lib()
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(97101));
        let free = vec![
            slot.rep()
                .slot::<PartialIndex<AbstractIndex>, _>(PartialIndex::Explicit(slot.aind)),
        ];
        let dual = ColorFundamental {}
            .new_rep(3)
            .to_lib()
            .dual()
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(97103));
        for (version, slots, indices, dummies, expected) in [
            (
                TENSOR_ARCHIVE_VERSION + 1,
                vec![],
                vec![],
                vec![],
                "version",
            ),
            (
                TENSOR_ARCHIVE_VERSION,
                vec![],
                vec![slot],
                vec![],
                "lengths",
            ),
            (
                TENSOR_ARCHIVE_VERSION,
                vec![],
                vec![slot, slot],
                vec![true, true],
                "unique",
            ),
            (
                TENSOR_ARCHIVE_VERSION,
                free.clone(),
                vec![],
                vec![],
                "cover",
            ),
            (
                TENSOR_ARCHIVE_VERSION,
                vec![free[0], free[0], free[0]],
                vec![slot],
                vec![true],
                "more than two",
            ),
            (
                TENSOR_ARCHIVE_VERSION,
                vec![],
                vec![dual, dual.rep().base().slot(dual.aind)],
                vec![false, true],
                "unique",
            ),
            (
                TENSOR_ARCHIVE_VERSION,
                vec![slot.rep().slot(PartialIndex::Open(OpenPortId(7)))],
                vec![],
                vec![],
                "noncanonical",
            ),
        ] {
            let orientations = indices
                .iter()
                .zip(&dummies)
                .map(|(slot, dummy)| {
                    let total = 1 + u8::from(*dummy);
                    if !slot.rep().rep.is_base() {
                        total << 2
                    } else {
                        total
                    }
                })
                .collect::<Vec<_>>();
            let bytes = bincode::encode_to_vec(
                (
                    TENSOR_ARCHIVE_MAGIC,
                    version,
                    bincode::encode_to_vec(Atom::Zero, config::standard()).unwrap(),
                    slots,
                    false,
                    true,
                    None::<bool>,
                    indices,
                    dummies,
                    orientations,
                    Vec::<u8>::new(),
                ),
                config::standard(),
            )
            .unwrap();
            let error = bincode::decode_from_slice_with_context::<
                _,
                SymbolicTensor<PartialStructure>,
                _,
            >(&bytes, config::standard(), StateMap::default())
            .unwrap_err()
            .to_string();
            assert!(error.contains(expected), "{error}");
        }
    }

    #[test]
    fn tensor_archive_preserves_independent_orientation_maxima() {
        test_support::test_initialize();
        let rep = ColorFundamental {}.new_rep(3).to_lib();
        let base = rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(97151));
        let dual = rep
            .dual()
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(97153));
        let self_dual = Minkowski {}
            .new_rep(4)
            .to_lib()
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(97155));
        let mut source = ExplicitIndexOccurrences::default();
        // Distinct alternatives can have a base maximum of two and a dual
        // maximum of one while no branch exceeds two total occurrences.
        source.add_oriented(base, 2, 2, 1);
        source.add_oriented(dual, 1, 0, 1);
        source.add_oriented(self_dual, 2, 2, 0);
        let bytes = bincode::encode_to_vec(&source, config::standard()).unwrap();
        let (restored, used): (ExplicitIndexOccurrences, _) =
            bincode::decode_from_slice_with_context(
                &bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(used, bytes.len());
        assert_eq!(
            restored.oriented_entries().collect::<Vec<_>>(),
            source.oriented_entries().collect::<Vec<_>>(),
        );
        assert_eq!(restored.count(base), 2);
        assert_eq!(restored.count(dual), 1);
        assert_eq!(restored.count(self_dual), 2);
    }

    #[test]
    fn tensor_archive_rejects_malformed_orientation_bounds() {
        test_support::test_initialize();
        let base = ColorFundamental {}
            .new_rep(3)
            .to_lib()
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(97157));
        let dual = base.rep().dual().slot::<AbstractIndex, _>(base.aind);
        let self_dual = Minkowski {}
            .new_rep(4)
            .to_lib()
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(97159));
        for (slot, dummy, bounds) in [
            (base, false, vec![]),
            (base, false, vec![1u8, 1]),
            (base, false, vec![0]),
            (base, true, vec![3]),
            (base, true, vec![12]),
            (base, false, vec![2]),
            (base, true, vec![1]),
            (base, false, vec![4]),
            (dual, false, vec![1]),
            (self_dual, true, vec![5]),
            (base, false, vec![17]),
        ] {
            let bytes =
                bincode::encode_to_vec((vec![slot], vec![dummy], bounds), config::standard())
                    .unwrap();
            assert!(
                bincode::decode_from_slice_with_context::<_, ExplicitIndexOccurrences, _>(
                    &bytes,
                    config::standard(),
                    StateMap::default(),
                )
                .is_err()
            );
        }
        // The representative can be base-oriented, but its bounds must still
        // cover a declared dual free port with the same collision identity.
        let bytes = bincode::encode_to_vec(
            (
                TENSOR_ARCHIVE_MAGIC,
                TENSOR_ARCHIVE_VERSION,
                bincode::encode_to_vec(Atom::Zero, config::standard()).unwrap(),
                vec![
                    dual.rep()
                        .slot::<PartialIndex<AbstractIndex>, _>(PartialIndex::Explicit(dual.aind)),
                ],
                false,
                true,
                Some(true),
                vec![base],
                vec![false],
                vec![1u8],
                Vec::<u8>::new(),
            ),
            config::standard(),
        )
        .unwrap();
        assert!(
            bincode::decode_from_slice_with_context::<_, SymbolicTensor<PartialStructure>, _>(
                &bytes,
                config::standard(),
                StateMap::default(),
            )
            .is_err()
        );
        // Reject malformed factored occurrence graphs (empty operators, forward/self
        // edges, unknown variant tags, or branches disagreeing with the aggregate).
        for bad_graph in [
            bincode::encode_to_vec(
                (
                    vec![base],
                    vec![false],
                    vec![1u8],
                    vec![(1u8, Vec::<usize>::new())],
                ),
                config::standard(),
            )
            .unwrap(),
            bincode::encode_to_vec(
                (
                    vec![base],
                    vec![false],
                    vec![1u8],
                    vec![(2u8, vec![0usize])],
                ),
                config::standard(),
            )
            .unwrap(),
            bincode::encode_to_vec(
                (
                    vec![base],
                    vec![false],
                    vec![1u8],
                    vec![(9u8, Vec::<usize>::new())],
                ),
                config::standard(),
            )
            .unwrap(),
            bincode::encode_to_vec(
                (
                    vec![base],
                    vec![true],
                    vec![2u8],
                    vec![(0u8, vec![base], vec![false], vec![1u8])],
                ),
                config::standard(),
            )
            .unwrap(),
        ] {
            assert!(
                bincode::decode_from_slice_with_context::<_, ExplicitIndexOccurrences, _>(
                    &bad_graph,
                    config::standard(),
                    StateMap::default(),
                )
                .is_err()
            );
        }
    }

    #[test]
    fn tensor_archive_retains_product_readiness_without_finishing_the_payload() {
        test_support::test_initialize();
        let slot = Minkowski {}
            .new_rep(4)
            .to_lib()
            .slot(AbstractIndex::Normal(97143));
        let expression = function!(tensor_symbol!("archive_unfinished_product"), slot.to_atom());
        let source = SymbolicTensor::from_declared_parts(
            bracket!(expression),
            PartialStructure::from_logical_slots([slot
                .rep()
                .slot(PartialIndex::Explicit(slot.aind))]),
        )
        .unwrap();
        assert_eq!(source.proofs.normalized_product.get(), Some(&false));
        let bytes = bincode::encode_to_vec(&source, config::standard()).unwrap();
        let (restored, used): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(
                &bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(used, bytes.len());
        assert!(restored.same_value(&source));
        assert_eq!(restored.proofs.normalized_product.get(), Some(&false));
    }

    #[test]
    fn tensor_archive_rejects_product_readiness_with_unresolved_public_ports() {
        let representation = Minkowski {}.new_rep(4).to_lib();
        for index in [
            PartialIndex::Open(OpenPortId(0)),
            PartialIndex::Explicit(AbstractIndex::Open {
                owner: 97145,
                axis: 0,
            }),
        ] {
            let bytes = bincode::encode_to_vec(
                (
                    TENSOR_ARCHIVE_MAGIC,
                    TENSOR_ARCHIVE_VERSION,
                    bincode::encode_to_vec(Atom::Zero, config::standard()).unwrap(),
                    vec![representation.slot::<PartialIndex<AbstractIndex>, _>(index)],
                    false,
                    true,
                    Some(true),
                    Vec::<LibrarySlot<AbstractIndex>>::new(),
                    Vec::<bool>::new(),
                    Vec::<u8>::new(),
                    Vec::<u8>::new(),
                ),
                config::standard(),
            )
            .unwrap();
            let error = bincode::decode_from_slice_with_context::<
                _,
                SymbolicTensor<PartialStructure>,
                _,
            >(&bytes, config::standard(), StateMap::default())
            .unwrap_err()
            .to_string();
            assert!(error.contains("readiness"), "{error}");
        }
    }

    #[test]
    fn tensor_archive_preserves_retained_dual_orientation() {
        test_support::test_initialize();
        let slot = ColorFundamental {}
            .new_rep(3)
            .to_lib()
            .dual()
            .slot(AbstractIndex::Normal(97141));
        let source = SymbolicTensor::<PartialStructure>::infer(function!(
            tensor_symbol!("archive_dual_orientation_tensor"),
            slot.to_atom()
        ))
        .unwrap();
        assert_eq!(source.rank(), 1);
        assert_eq!(
            source.structure.logical_slots(),
            [slot.rep().slot(PartialIndex::Explicit(slot.aind))],
        );
        assert_eq!(
            source
                .explicit_index_occurrences()
                .unwrap()
                .entries()
                .collect::<Vec<_>>(),
            [(slot, 1)],
        );
        let bytes = bincode::encode_to_vec(&source, config::standard()).unwrap();
        let (restored, used): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(
                &bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(used, bytes.len());
        assert!(restored.same_value(&source));
        let metadata = restored.explicit_index_occurrences().unwrap();
        assert_eq!(metadata.entries().collect::<Vec<_>>(), [(slot, 1)]);
        assert_eq!(metadata.count(slot), 1);
        assert_eq!(metadata.count(slot.rep().base().slot(slot.aind)), 1);
    }

    #[test]
    fn tensor_archive_preserves_scalar_singletons_and_conservative_free_port_counts() {
        test_support::test_initialize();
        let slot = Minkowski {}
            .new_rep(4)
            .to_lib()
            .slot(AbstractIndex::Normal(97131));
        let opaque = SymbolicTensor::<PartialStructure>::infer(slot.to_atom()).unwrap();
        assert!(opaque.is_scalar());
        assert!(opaque.explicit_index_occurrences().unwrap().is_empty());
        // Declared intake retains hidden index uses; opaque inference does not.
        let scalar = SymbolicTensor::from_declared_parts(
            slot.to_atom(),
            PartialStructure::from_logical_slots([]),
        )
        .unwrap();
        assert!(scalar.is_scalar());
        assert_eq!(scalar.explicit_index_occurrences().unwrap().count(slot), 1);
        let vector = SymbolicTensor::<PartialStructure>::infer(function!(
            tensor_symbol!("archive_scalar_singleton_vector"),
            slot.to_atom()
        ))
        .unwrap();
        let product = scalar.multiply(&vector).unwrap();
        assert_eq!(product.rank(), 1);
        assert_eq!(product.explicit_index_occurrences().unwrap().count(slot), 2);
        for source in [opaque, scalar, product] {
            let expected = source.explicit_index_occurrences().unwrap().count(slot);
            INFERENCE_CALLS.with(|count| count.set(0));
            INFERENCE_VISITS.with(|count| count.set(0));
            OCCURRENCE_FUNCTION_VISITS.with(|count| count.set(0));
            SCOPE_VALIDATIONS.with(|count| count.set(0));
            let bytes = bincode::encode_to_vec(&source, config::standard()).unwrap();
            let (restored, used): (SymbolicTensor<PartialStructure>, _) =
                bincode::decode_from_slice_with_context(
                    &bytes,
                    config::standard(),
                    StateMap::default(),
                )
                .unwrap();
            assert_eq!(used, bytes.len());
            assert!(restored.same_value(&source));
            assert_eq!(
                restored.explicit_index_occurrences().unwrap().count(slot),
                expected
            );
            assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
            assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
            assert_eq!(OCCURRENCE_FUNCTION_VISITS.with(|count| count.get()), 0);
            assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 0);
        }
    }

    #[test]
    fn tensor_archive_and_clones_retain_hidden_dummy_collisions_without_observation() {
        test_support::test_initialize();
        let slot = Minkowski {}
            .new_rep(4)
            .to_lib()
            .slot(AbstractIndex::Normal(97111));
        let pair = function!(tensor_symbol!("archive_cancel_left"), slot.to_atom())
            * function!(tensor_symbol!("archive_cancel_right"), slot.to_atom());
        let x = Atom::var(symbol!("archive_cancel_x"));
        // An algebra result keeps the pair which its payload erased; a zero
        // would retire it instead.
        let source = SymbolicTensor::<PartialStructure>::infer(pair)
            .unwrap()
            .with_algebra_result(x)
            .unwrap();
        assert!(!source.is_zero());
        assert_eq!(source.explicit_index_occurrences().unwrap().count(slot), 2);
        let extra = SymbolicTensor::<PartialStructure>::infer(function!(
            tensor_symbol!("archive_cancel_extra"),
            slot.to_atom()
        ))
        .unwrap();
        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        OCCURRENCE_FUNCTION_VISITS.with(|count| count.set(0));
        SCOPE_VALIDATIONS.with(|count| count.set(0));
        let bytes = bincode::encode_to_vec(&source, config::standard()).unwrap();
        let (restored, used): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(
                &bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(used, bytes.len());
        assert!(restored.same_value(&source));
        assert_eq!(restored.proofs.normalized_product.get(), Some(&true));
        let cloned = restored.clone();
        assert!(Arc::ptr_eq(
            restored.proofs.occurrences.get().unwrap(),
            cloned.proofs.occurrences.get().unwrap(),
        ));
        for value in [source, restored, cloned] {
            assert!(matches!(
                value.multiply(&extra),
                Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
            ));
        }
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
        assert_eq!(OCCURRENCE_FUNCTION_VISITS.with(|count| count.get()), 0);
        assert_eq!(SCOPE_VALIDATIONS.with(|count| count.get()), 0);
    }

    #[test]
    fn tensor_archive_preserves_operation_flags_after_negating_a_metric() {
        crate::test_support::test_initialize();
        let metric = SymbolicTensor::infer(function!(
            spenso::network::library::symbolic::ETS.metric,
            Minkowski {}.new_rep(4).to_symbolic([Atom::num(91)]),
            Minkowski {}.new_rep(4).to_symbolic([Atom::num(93)])
        ))
        .unwrap();
        let source = -metric;
        assert!(source.is_metric());
        assert!(source.is_composite());
        let bytes = bincode::encode_to_vec(&source, bincode::config::standard()).unwrap();
        let (decoded, consumed): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(
                &bytes,
                bincode::config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(consumed, bytes.len());
        assert_eq!(decoded, source);
    }

    fn indexed_tensor(dimension: Symbol, index: Symbol) -> SymbolicTensor<PartialStructure> {
        SymbolicTensor::infer(function!(
            tensor_symbol!("idenso::persistence_test::vector"),
            Minkowski {}
                .new_rep(dimension)
                .to_symbolic([Atom::var(index)])
        ))
        .unwrap()
    }

    fn indexed_pair(dimension: Symbol, index: Symbol) -> SymbolicTensor<PartialStructure> {
        let slot = Minkowski {}
            .new_rep(dimension)
            .to_symbolic([Atom::var(index)]);
        SymbolicTensor::infer(
            function!(tensor_symbol!("idenso::persistence_test::pair_left"), &slot)
                * function!(
                    tensor_symbol!("idenso::persistence_test::pair_right"),
                    &slot
                ),
        )
        .unwrap()
    }

    #[test]
    fn tensor_archive_remaps_symbols_in_both_payload_and_interface() {
        const CHILD: &str = "IDENSO_TENSOR_ARCHIVE_CHILD";
        if env::var_os(CHILD).is_some() {
            let dimension = symbol!("idenso::persistence_test::dimension");
            let index = symbol!("idenso::persistence_test::index");
            let source = indexed_tensor(dimension, index);
            let other_index = symbol!("idenso::persistence_test::other_index");
            let other = indexed_tensor(dimension, other_index);
            let bytes = bincode::encode_to_vec(&source, config::standard()).unwrap();
            let nested = indexed_pair(dimension, index)
                .try_add(&indexed_pair(dimension, other_index))
                .unwrap();
            let nested = bincode::encode_to_vec(&nested, config::standard()).unwrap();
            // An algebra result keeps the pairs which its payload erased; a
            // zero would retire them instead.
            let x = Atom::var(symbol!("idenso::persistence_test::cancel_x"));
            let hidden = source
                .multiply(&source)
                .unwrap()
                .multiply(&other.multiply(&other).unwrap())
                .unwrap()
                .with_algebra_result(x)
                .unwrap();
            assert!(!hidden.is_zero());
            assert!(hidden.is_scalar());
            let hidden = bincode::encode_to_vec(hidden, config::standard()).unwrap();
            let mut state = Vec::new();
            State::export(&mut state).unwrap();
            println!("TENSOR_INDEX={}", index.get_id());
            println!("TENSOR_STATE={}", STANDARD.encode(state));
            println!("TENSOR_BYTES={}", STANDARD.encode(bytes));
            println!("TENSOR_NESTED_BYTES={}", STANDARD.encode(nested));
            println!("TENSOR_HIDDEN_BYTES={}", STANDARD.encode(hidden));
            return;
        }

        let output = Command::new(env::current_exe().unwrap())
            .args([
                "--exact",
                "tensor::persistence::tests::tensor_archive_remaps_symbols_in_both_payload_and_interface",
                "--nocapture",
            ])
            .env(CHILD, "1")
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let output = String::from_utf8(output.stdout).unwrap();
        let field = |prefix| {
            output
                .lines()
                .find_map(|line| line.strip_prefix(prefix))
                .unwrap()
        };
        let old_index: u32 = field("TENSOR_INDEX=").parse().unwrap();
        // Register unrelated names first so remapping is exercised even when
        // this is the only selected test in the parent process.
        for position in 0..=old_index {
            let _ = symbol!(&format!("idenso::persistence_test::padding_{position}"));
        }
        // Reverse the registration order of the two hidden metadata identities.
        // Their imported ordering must be restored before binary-search lookup.
        let other_index = symbol!("idenso::persistence_test::other_index");
        let index = symbol!("idenso::persistence_test::index");
        let dimension = symbol!("idenso::persistence_test::dimension");
        assert_ne!(index.get_id(), old_index);
        let expected = indexed_tensor(dimension, index);
        let state = STANDARD.decode(field("TENSOR_STATE=")).unwrap();
        let map = State::import(&mut Cursor::new(&state), None).unwrap();
        let bytes = STANDARD.decode(field("TENSOR_BYTES=")).unwrap();
        let (decoded, consumed): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(&bytes, config::standard(), map).unwrap();
        assert_eq!(consumed, bytes.len());
        assert!(decoded.same_value(&expected));
        assert_eq!(decoded, expected);
        assert_eq!(
            decoded.structure.logical_slots(),
            expected.structure.logical_slots()
        );
        // The two sum branches reverse order when their symbolic indices are
        // remapped. Their retained leaf and regional interfaces must follow
        // the imported atoms, rather than their old preorder positions.
        let map = State::import(&mut Cursor::new(&state), None).unwrap();
        let bytes = STANDARD.decode(field("TENSOR_NESTED_BYTES=")).unwrap();
        INFERENCE_CALLS.with(|count| count.set(0));
        INFERENCE_VISITS.with(|count| count.set(0));
        let (nested, used): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(&bytes, config::standard(), map).unwrap();
        assert_eq!(used, bytes.len());
        assert_eq!(INFERENCE_CALLS.with(|count| count.get()), 0);
        assert_eq!(INFERENCE_VISITS.with(|count| count.get()), 0);
        for index in [index, other_index] {
            let expected = indexed_pair(dimension, index);
            assert_eq!(
                nested
                    .proofs
                    .retained_interface(expected.expression().as_view()),
                Some(expected.structure.clone()),
            );
            for factor in expected.expression().as_view().children() {
                assert!(nested.proofs.retained_interface(factor).is_some());
                assert!(
                    nested
                        .admitted_leaf_interfaces()
                        .lock()
                        .unwrap()
                        .contains_key(factor.get_data())
                );
            }
        }
        let map = State::import(&mut Cursor::new(state), None).unwrap();
        let bytes = STANDARD.decode(field("TENSOR_HIDDEN_BYTES=")).unwrap();
        let (hidden, used): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(&bytes, config::standard(), map).unwrap();
        assert_eq!(used, bytes.len());
        assert!(!hidden.is_zero());
        assert!(hidden.is_scalar());
        let index = AbstractIndex::Symbol(index.into());
        let slot = Minkowski {}.new_rep(dimension).to_lib().slot(index);
        assert_eq!(hidden.explicit_index_occurrences().unwrap().count(slot), 2);
        let other_slot = slot.rep().slot(AbstractIndex::Symbol(other_index.into()));
        assert_eq!(
            hidden
                .explicit_index_occurrences()
                .unwrap()
                .count(other_slot),
            2
        );
        assert!(hidden.multiply(&expected).is_err());
    }
    #[test]
    fn tensor_archive_rejects_legacy_and_crafted_lengths_before_atom_decode() {
        let legacy_atom = bincode::encode_to_vec(Atom::one(), config::standard()).unwrap();
        let mut old_tensor = vec![1u8];
        old_tensor.extend(&legacy_atom);
        let mut crafted = vec![1u8, 1u8];
        crafted.extend(u64::MAX.to_le_bytes());
        for bytes in [legacy_atom, old_tensor, crafted] {
            let error = bincode::decode_from_slice_with_context::<
                _,
                SymbolicTensor<PartialStructure>,
                _,
            >(&bytes, config::standard(), StateMap::default())
            .unwrap_err();
            assert!(matches!(
                error,
                DecodeError::Other(
                    "unrecognized symbolic tensor archive magic; legacy archives are unsupported"
                )
            ));
        }
    }

    #[test]
    fn tensor_archive_rejects_unknown_version_before_atom_decode() {
        // Version 3 adds native composite dimensions and scoped private indices
        // to the version-2 regional proof layout; neither earlier layout decodes.
        assert_eq!(TENSOR_ARCHIVE_VERSION, 3);
        for version in [1, 2, TENSOR_ARCHIVE_VERSION + 1] {
            let bytes = bincode::encode_to_vec((TENSOR_ARCHIVE_MAGIC, version), config::standard())
                .unwrap();
            let error = bincode::decode_from_slice_with_context::<
                _,
                SymbolicTensor<PartialStructure>,
                _,
            >(&bytes, config::standard(), StateMap::default())
            .unwrap_err();
            let DecodeError::UnexpectedVariant {
                type_name,
                allowed,
                found,
            } = error
            else {
                panic!("version {version} must be rejected by its tag: {error:?}");
            };
            assert_eq!(type_name, "symbolic tensor archive version");
            assert_eq!(allowed, &AllowedEnumVariants::Allowed(&[3]));
            assert_eq!(found, u32::from(version));
        }
    }

    #[test]
    fn occurrence_codec_flattens_nested_wire_spines_and_rejects_unreachable_nodes() {
        test_support::test_initialize();
        let rep = Minkowski {}.new_rep(4).to_lib();
        let factor_count = 64usize;
        let mut agg_indices = Vec::with_capacity(factor_count * 2);
        for offset in 0..(factor_count * 2) {
            agg_indices.push(rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(980_000 + offset)));
        }
        agg_indices.sort_by(ExplicitIndexOccurrences::compare);
        let agg_dummies = vec![true; agg_indices.len()];
        let agg_orientations = vec![2u8; agg_indices.len()];

        for right_leaning in [false, true] {
            let mut nodes = Vec::<WireOccurrenceNode>::new();
            let mut prev_product = None::<usize>;
            let mut product_ids = Vec::<usize>::new();
            for factor in 0..factor_count {
                let left_slot =
                    rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(980_000 + factor * 2));
                let right_slot =
                    rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(980_000 + factor * 2 + 1));
                let left_idx = nodes.len();
                nodes.push(WireOccurrenceNode::Leaf {
                    indices: vec![left_slot],
                    dummies: vec![true],
                    orientations: vec![2],
                });
                let right_idx = nodes.len();
                nodes.push(WireOccurrenceNode::Leaf {
                    indices: vec![right_slot],
                    dummies: vec![true],
                    orientations: vec![2],
                });
                let alt_idx = nodes.len();
                nodes.push(WireOccurrenceNode::Alternatives(vec![left_idx, right_idx]));
                prev_product = Some(match prev_product {
                    None => alt_idx,
                    Some(prev) => {
                        let prod_idx = nodes.len();
                        let children = if right_leaning {
                            vec![alt_idx, prev]
                        } else {
                            vec![prev, alt_idx]
                        };
                        nodes.push(WireOccurrenceNode::Product(children));
                        product_ids.push(prod_idx);
                        prod_idx
                    }
                });
            }
            let bytes = bincode::encode_to_vec(
                (&agg_indices, &agg_dummies, &agg_orientations, &nodes),
                config::standard(),
            )
            .unwrap();
            let (decoded, used): (ExplicitIndexOccurrences, _) =
                bincode::decode_from_slice_with_context(
                    &bytes,
                    config::standard(),
                    StateMap::default(),
                )
                .unwrap();
            assert_eq!(used, bytes.len());
            let Some(expr) = &decoded.expr else {
                panic!("decoded product of incomparable branches must retain its DAG");
            };
            let OccurrenceExpr::Product(children) = expr.as_ref() else {
                panic!("decoded root must be a flat Product");
            };
            assert_eq!(
                children.len(),
                factor_count,
                "single-parent nested wire product spine must flatten before summary construction",
            );
            assert!(
                children
                    .iter()
                    .all(|child| matches!(child.as_ref(), OccurrenceExpr::Alternatives(_)))
            );

            // Appending `Alternatives([P_2, ..., P_n])` gives every prefix two
            // consumers (the next product and the root), exercising shared-prefix
            // summary construction and `scoped_dummies` without quadratic maps.
            let mut shared_nodes = nodes;
            shared_nodes.push(WireOccurrenceNode::Alternatives(product_ids));
            let shared_bytes = bincode::encode_to_vec(
                (&agg_indices, &agg_dummies, &agg_orientations, &shared_nodes),
                config::standard(),
            )
            .unwrap();
            let (decoded_shared, shared_used): (ExplicitIndexOccurrences, _) =
                bincode::decode_from_slice_with_context(
                    &shared_bytes,
                    config::standard(),
                    StateMap::default(),
                )
                .unwrap();
            assert_eq!(shared_used, shared_bytes.len());
            let scope = symbol!("shared_prefix_archive_scope");
            let external = agg_indices
                .iter()
                .map(|&slot| (slot, 1usize))
                .collect::<HashMap<_, _>>();
            let scoped_shared = decoded_shared.scoped_dummies(&external, scope);
            for &slot in &agg_indices {
                assert_eq!(scoped_shared.count(slot), 1);
                assert_eq!(scoped_shared.count(rep.slot(slot.aind().scoped(scope))), 1);
            }
        }

        // Unreachable dead wire nodes must be rejected rather than silently retained.
        let slot_a = rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(981_000));
        let slot_b = rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(981_001));
        let mut sorted_pair = vec![slot_a, slot_b];
        sorted_pair.sort_by(ExplicitIndexOccurrences::compare);
        let dead_nodes = vec![
            WireOccurrenceNode::Leaf {
                indices: vec![slot_a],
                dummies: vec![false],
                orientations: vec![1],
            },
            WireOccurrenceNode::Leaf {
                indices: vec![slot_a],
                dummies: vec![false],
                orientations: vec![1],
            },
            WireOccurrenceNode::Leaf {
                indices: vec![slot_b],
                dummies: vec![false],
                orientations: vec![1],
            },
            // Node 0 is never referenced by root node 3.
            WireOccurrenceNode::Alternatives(vec![1, 2]),
        ];
        let bad_bytes = bincode::encode_to_vec(
            (
                &sorted_pair,
                &vec![false, false],
                &vec![1u8, 1u8],
                &dead_nodes,
            ),
            config::standard(),
        )
        .unwrap();
        let error = bincode::decode_from_slice_with_context::<_, ExplicitIndexOccurrences, _>(
            &bad_bytes,
            config::standard(),
            StateMap::default(),
        )
        .unwrap_err();
        assert!(
            error.to_string().contains("unreachable"),
            "unexpected error for unreachable wire node: {error:?}"
        );
    }

    #[test]
    fn deep_alternating_occurrence_history_drops_within_small_thread_stack() {
        test_support::test_initialize();
        let rep = Minkowski {}.new_rep(4).to_lib();
        let levels = 4_096usize;
        let total_slots = 2 + levels * 2;
        let mut agg_indices = Vec::with_capacity(total_slots);
        let mut nodes = Vec::<WireOccurrenceNode>::with_capacity(total_slots * 2);

        let mut push_singleton = |offset: usize, nodes: &mut Vec<WireOccurrenceNode>| {
            let slot = rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(990_000 + offset));
            agg_indices.push(slot);
            let idx = nodes.len();
            nodes.push(WireOccurrenceNode::Leaf {
                indices: vec![slot],
                dummies: vec![false],
                orientations: vec![1],
            });
            idx
        };

        let first = push_singleton(0, &mut nodes);
        let second = push_singleton(1, &mut nodes);
        let mut prev = nodes.len();
        nodes.push(WireOccurrenceNode::Alternatives(vec![first, second]));
        for step in 0..levels {
            let prod_leaf = push_singleton(2 + step * 2, &mut nodes);
            let prod_idx = nodes.len();
            nodes.push(WireOccurrenceNode::Product(vec![prev, prod_leaf]));
            let alt_leaf = push_singleton(2 + step * 2 + 1, &mut nodes);
            let alt_idx = nodes.len();
            nodes.push(WireOccurrenceNode::Alternatives(vec![prod_idx, alt_leaf]));
            prev = alt_idx;
        }

        agg_indices.sort_by(ExplicitIndexOccurrences::compare);
        let agg_dummies = vec![false; agg_indices.len()];
        let agg_orientations = vec![1u8; agg_indices.len()];
        let bytes = bincode::encode_to_vec(
            (&agg_indices, &agg_dummies, &agg_orientations, &nodes),
            config::standard(),
        )
        .unwrap();

        // Alternating `Product` / `Alternatives` chains are not absorbed, so
        // `prev` has >8,000 nested `Arc<OccurrenceExpr>` levels. Decoding and
        // dropping on a 256 KiB stack verifies iterative decode, summary, and Drop.
        thread::Builder::new()
            .name("occurrence-drop-small-stack".into())
            .stack_size(256 * 1024)
            .spawn(move || {
                let (decoded, used): (ExplicitIndexOccurrences, _) =
                    bincode::decode_from_slice_with_context(
                        &bytes,
                        config::standard(),
                        StateMap::default(),
                    )
                    .unwrap();
                assert_eq!(used, bytes.len());
                assert!(decoded.expr.is_some());
                drop(decoded);
            })
            .unwrap()
            .join()
            .unwrap();
    }

    #[test]
    fn shared_alternatives_and_shared_leaf_scoping_avoid_duplicate_leaf_work() {
        test_support::test_initialize();
        let rep = Minkowski {}.new_rep(4).to_lib();
        let k_slots = 64usize;
        let repeats = 64usize;

        // 1. `A = Alternatives(L, R)` with `K`-slot leaves referenced `N` times
        // in an outer `Alternatives` must stay shared by pointer identity rather
        // than expanding `L` and `R` per reference.
        let mut left_indices = (0..k_slots)
            .map(|idx| rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(995_000 + idx)))
            .collect::<Vec<_>>();
        let mut right_indices = (0..k_slots)
            .map(|idx| rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(996_000 + idx)))
            .collect::<Vec<_>>();
        left_indices.sort_by(ExplicitIndexOccurrences::compare);
        right_indices.sort_by(ExplicitIndexOccurrences::compare);
        let mut z_slots = (0..17usize)
            .map(|idx| rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(996_500 + idx)))
            .collect::<Vec<_>>();
        z_slots.sort_by(ExplicitIndexOccurrences::compare);
        let mut union_indices = left_indices
            .iter()
            .chain(&right_indices)
            .chain(&z_slots)
            .copied()
            .collect::<Vec<_>>();
        union_indices.sort_by(ExplicitIndexOccurrences::compare);

        let mut repeated_alt_nodes = vec![
            WireOccurrenceNode::Leaf {
                indices: left_indices.clone(),
                dummies: vec![false; k_slots],
                orientations: vec![1; k_slots],
            },
            WireOccurrenceNode::Leaf {
                indices: right_indices,
                dummies: vec![false; k_slots],
                orientations: vec![1; k_slots],
            },
            WireOccurrenceNode::Alternatives(vec![0, 1]),
        ];
        let mut outer_children = vec![2usize; repeats];
        for &z_slot in &z_slots {
            let z_id = repeated_alt_nodes.len();
            repeated_alt_nodes.push(WireOccurrenceNode::Leaf {
                indices: vec![z_slot],
                dummies: vec![false],
                orientations: vec![1],
            });
            outer_children.push(z_id);
        }
        repeated_alt_nodes.push(WireOccurrenceNode::Alternatives(outer_children));
        let repeated_bytes = bincode::encode_to_vec(
            (
                &union_indices,
                &vec![false; union_indices.len()],
                &vec![1u8; union_indices.len()],
                &repeated_alt_nodes,
            ),
            config::standard(),
        )
        .unwrap();
        let (decoded_repeated, used_repeated): (ExplicitIndexOccurrences, _) =
            bincode::decode_from_slice_with_context(
                &repeated_bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(used_repeated, repeated_bytes.len());
        let Some(OccurrenceExpr::Alternatives(root_children)) = decoded_repeated.expr.as_deref()
        else {
            panic!("shared two-branch alternative must remain an Alternatives node");
        };
        assert_eq!(
            root_children.len(),
            z_slots.len() + 1,
            "N references to shared Alternatives(L, R) alongside >16 leaves must keep one shared A node rather than expanding L and R",
        );

        // 2. Shared leaf `S` of `K` slots inside `Alternatives_i Product(x_i, Alternatives(S, x_i))`
        // with one external use of each `x_i` (absent from `S`) must map `S` once.
        let mut s_indices = (0..k_slots)
            .map(|idx| rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(997_000 + idx)))
            .collect::<Vec<_>>();
        s_indices.sort_by(ExplicitIndexOccurrences::compare);
        let mut s_dummies = vec![true; k_slots];
        let mut s_orientations = vec![2u8; k_slots];
        // Half of `S` are internal pairs (count 2, ext 0); half are split keys (count 2, ext 1).
        for idx in 0..(k_slots / 2) {
            s_dummies[idx] = true;
            s_orientations[idx] = 2;
        }

        let mut wire_nodes = Vec::<WireOccurrenceNode>::new();
        let s_node_id = wire_nodes.len();
        wire_nodes.push(WireOccurrenceNode::Leaf {
            indices: s_indices.clone(),
            dummies: s_dummies,
            orientations: s_orientations,
        });

        let mut x_slots = Vec::with_capacity(repeats);
        let mut branch_products = Vec::with_capacity(repeats);
        for branch in 0..repeats {
            let x_slot = rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(998_000 + branch));
            x_slots.push(x_slot);
            let x_leaf = wire_nodes.len();
            wire_nodes.push(WireOccurrenceNode::Leaf {
                indices: vec![x_slot],
                dummies: vec![false],
                orientations: vec![1],
            });
            let inner_alt = wire_nodes.len();
            wire_nodes.push(WireOccurrenceNode::Alternatives(vec![s_node_id, x_leaf]));
            let prod = wire_nodes.len();
            wire_nodes.push(WireOccurrenceNode::Product(vec![x_leaf, inner_alt]));
            branch_products.push(prod);
        }
        wire_nodes.push(WireOccurrenceNode::Alternatives(branch_products));

        let mut all_agg = s_indices
            .iter()
            .chain(&x_slots)
            .copied()
            .collect::<Vec<_>>();
        all_agg.sort_by(ExplicitIndexOccurrences::compare);
        let all_dummies = vec![true; all_agg.len()];
        let all_orientations = vec![2u8; all_agg.len()];
        let dag_bytes = bincode::encode_to_vec(
            (&all_agg, &all_dummies, &all_orientations, &wire_nodes),
            config::standard(),
        )
        .unwrap();
        let (decoded_dag, dag_used): (ExplicitIndexOccurrences, _) =
            bincode::decode_from_slice_with_context(
                &dag_bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(dag_used, dag_bytes.len());

        let mut external_counts = x_slots
            .iter()
            .map(|&slot| (slot, 1usize))
            .collect::<HashMap<_, _>>();
        for &slot in &s_indices[..(k_slots / 2)] {
            external_counts.insert(slot, 1);
        }

        let scope = symbol!("shared_leaf_restrict_scope");
        SCOPED_DUMMIES_LEAF_MAPS.with(|count| count.set(0));
        let scoped = decoded_dag.scoped_dummies(&external_counts, scope);
        let leaf_maps = SCOPED_DUMMIES_LEAF_MAPS.with(|count| count.get());
        assert_eq!(
            leaf_maps,
            1 + 2 * repeats,
            "shared K-slot leaf S must be mapped once across all {repeats} branches",
        );
        for &slot in &s_indices[..(k_slots / 2)] {
            assert_eq!(scoped.count(slot), 1);
            assert_eq!(scoped.count(rep.slot(slot.aind().scoped(scope))), 1);
        }
        for &slot in &s_indices[(k_slots / 2)..] {
            assert_eq!(scoped.count(slot), 0);
            assert_eq!(scoped.count(rep.slot(slot.aind().scoped(scope))), 2);
        }
        for &slot in &x_slots {
            assert_eq!(scoped.count(slot), 1);
            assert_eq!(scoped.count(rep.slot(slot.aind().scoped(scope))), 1);
        }
    }

    #[test]
    fn ambiguous_product_allowance_and_shared_disjoint_bounds_stay_exact_and_memoized() {
        test_support::test_initialize();
        let rep = Minkowski {}.new_rep(4).to_lib();
        let scope = symbol!("ambig_allowance_scope");

        // 1. `Product(Alternatives(x, s*s), Alternatives(x, z))` with `s = x.scoped(scope)`
        // and one external use of `x`: when the first factor takes `s*s` (0 uses of `x`),
        // the allowance of `x` must pass to the second factor rather than scoping its `x`
        // into a false third occurrence of `s`.
        let x_aind = AbstractIndex::Normal(998_500);
        let z_aind = AbstractIndex::Normal(998_501);
        let s_aind = x_aind.scoped(scope);
        let x_slot = rep.slot::<AbstractIndex, _>(x_aind);
        let s_slot = rep.slot::<AbstractIndex, _>(s_aind);
        let z_slot = rep.slot::<AbstractIndex, _>(z_aind);
        let z_scoped_slot = rep.slot::<AbstractIndex, _>(z_aind.scoped(scope));

        let mut ambig_header = [
            (x_slot, true, 2u8),
            (s_slot, true, 2u8),
            (z_slot, false, 1u8),
        ];
        ambig_header.sort_by(|left, right| ExplicitIndexOccurrences::compare(&left.0, &right.0));
        let ambig_indices = ambig_header.iter().map(|&(s, _, _)| s).collect::<Vec<_>>();
        let ambig_dummies = ambig_header.iter().map(|&(_, d, _)| d).collect::<Vec<_>>();
        let ambig_orientations = ambig_header.iter().map(|&(_, _, o)| o).collect::<Vec<_>>();

        let ambig_nodes = vec![
            WireOccurrenceNode::Leaf {
                indices: vec![x_slot],
                dummies: vec![false],
                orientations: vec![1],
            },
            WireOccurrenceNode::Leaf {
                indices: vec![s_slot],
                dummies: vec![true],
                orientations: vec![2],
            },
            WireOccurrenceNode::Alternatives(vec![0, 1]),
            WireOccurrenceNode::Leaf {
                indices: vec![z_slot],
                dummies: vec![false],
                orientations: vec![1],
            },
            WireOccurrenceNode::Alternatives(vec![0, 3]),
            WireOccurrenceNode::Product(vec![2, 4]),
        ];
        let ambig_bytes = bincode::encode_to_vec(
            (
                &ambig_indices,
                &ambig_dummies,
                &ambig_orientations,
                &ambig_nodes,
            ),
            config::standard(),
        )
        .unwrap();
        let (decoded_ambig, ambig_used): (ExplicitIndexOccurrences, _) =
            bincode::decode_from_slice_with_context(
                &ambig_bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(ambig_used, ambig_bytes.len());

        let scoped_ambig = decoded_ambig.scoped_dummies(&HashMap::from([(x_slot, 1usize)]), scope);
        scoped_ambig.validate().unwrap();
        assert_eq!(scoped_ambig.count(x_slot), 1);
        assert_eq!(scoped_ambig.count(s_slot), 2);
        assert_eq!(scoped_ambig.count(z_slot), 0);
        assert_eq!(scoped_ambig.count(z_scoped_slot), 1);

        // 2. `Alternatives_i(Product(S, T, z_i))` where `S` holds `K` even-ranked
        // split keys and `T` holds `K` odd-ranked split keys (interleaved trie
        // prefixes, zero collisions): `(S, T)` bounds and mapping must be reused
        // across all `N` products in O(N + K) rather than re-merging O(NK) tries.
        let k_slots = 64usize;
        let branches = 64usize;
        let mut s_even = (0..k_slots)
            .map(|idx| rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(999_000 + idx * 2)))
            .collect::<Vec<_>>();
        let mut t_odd = (0..k_slots)
            .map(|idx| rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(999_000 + idx * 2 + 1)))
            .collect::<Vec<_>>();
        s_even.sort_by(ExplicitIndexOccurrences::compare);
        t_odd.sort_by(ExplicitIndexOccurrences::compare);

        let mut st_nodes = vec![
            WireOccurrenceNode::Leaf {
                indices: s_even.clone(),
                dummies: vec![true; k_slots],
                orientations: vec![2; k_slots],
            },
            WireOccurrenceNode::Leaf {
                indices: t_odd.clone(),
                dummies: vec![true; k_slots],
                orientations: vec![2; k_slots],
            },
        ];
        let mut z_branch_slots = Vec::with_capacity(branches);
        let mut prod_ids = Vec::with_capacity(branches);
        for idx in 0..branches {
            let z_b = rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(999_500 + idx));
            z_branch_slots.push(z_b);
            let z_id = st_nodes.len();
            st_nodes.push(WireOccurrenceNode::Leaf {
                indices: vec![z_b],
                dummies: vec![true],
                orientations: vec![2],
            });
            let p_id = st_nodes.len();
            st_nodes.push(WireOccurrenceNode::Product(vec![0, 1, z_id]));
            prod_ids.push(p_id);
        }
        st_nodes.push(WireOccurrenceNode::Alternatives(prod_ids));

        let mut st_agg = s_even
            .iter()
            .chain(&t_odd)
            .chain(&z_branch_slots)
            .copied()
            .collect::<Vec<_>>();
        st_agg.sort_by(ExplicitIndexOccurrences::compare);
        let st_bytes = bincode::encode_to_vec(
            (
                &st_agg,
                &vec![true; st_agg.len()],
                &vec![2u8; st_agg.len()],
                &st_nodes,
            ),
            config::standard(),
        )
        .unwrap();
        let (decoded_st, st_used): (ExplicitIndexOccurrences, _) =
            bincode::decode_from_slice_with_context(
                &st_bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(st_used, st_bytes.len());

        let st_external = st_agg
            .iter()
            .map(|&slot| (slot, 1usize))
            .collect::<HashMap<_, _>>();
        BOUNDS_PROD_MERGES.with(|count| count.set(0));
        SCOPED_DUMMIES_LEAF_MAPS.with(|count| count.set(0));
        let scoped_st = decoded_st.scoped_dummies(&st_external, scope);
        scoped_st.validate().unwrap();
        let prod_merges = BOUNDS_PROD_MERGES.with(|count| count.get());
        let st_leaf_maps = SCOPED_DUMMIES_LEAF_MAPS.with(|count| count.get());
        assert_eq!(
            st_leaf_maps,
            2 + branches,
            "shared S and T leaves must each be mapped once across all {branches} products",
        );
        assert!(
            prod_merges < 16 * (k_slots + branches),
            "expected O((K + N) log(K + N)) bounds product merges, got {prod_merges}",
        );
        for &slot in &st_agg {
            assert_eq!(scoped_st.count(slot), 1);
            assert_eq!(scoped_st.count(rep.slot(slot.aind().scoped(scope))), 1);
        }
    }

    #[test]
    fn multi_key_ambiguity_dual_archive_and_factored_components_stay_exact_and_linear() {
        test_support::test_initialize();
        let mink = Minkowski {}.new_rep(4).to_lib();
        let cof = ColorFundamental {}.new_rep(3).to_lib();
        let scope = symbol!("v11_regression_scope");

        let encode_and_decode = |indices: &[LibrarySlot<AbstractIndex>],
                                 dummies: &[bool],
                                 orientations: &[u8],
                                 nodes: &[WireOccurrenceNode]| {
            let bytes =
                bincode::encode_to_vec((indices, dummies, orientations, nodes), config::standard())
                    .unwrap();
            let (decoded, used): (ExplicitIndexOccurrences, _) =
                bincode::decode_from_slice_with_context(
                    &bytes,
                    config::standard(),
                    StateMap::default(),
                )
                .unwrap();
            assert_eq!(used, bytes.len());
            decoded
        };

        let roundtrip_occurrences = |occ: &ExplicitIndexOccurrences| {
            let bytes = bincode::encode_to_vec(occ, config::standard()).unwrap();
            let (decoded, used): (ExplicitIndexOccurrences, _) =
                bincode::decode_from_slice_with_context(
                    &bytes,
                    config::standard(),
                    StateMap::default(),
                )
                .unwrap();
            assert_eq!(used, bytes.len());
            decoded
        };

        // 1a. `Product(A, A)` where `A = Alternatives(x, y, z)` and `ext(x) = ext(y) = 1`:
        // subtree-relative ambiguity caching must advance from `x` to `y` rather than looping.
        let x_slot = mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(997_000));
        let y_slot = mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(997_001));
        let z_slot = mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(997_002));
        let sx_slot = mink.slot::<AbstractIndex, _>(x_slot.aind().scoped(scope));
        let sy_slot = mink.slot::<AbstractIndex, _>(y_slot.aind().scoped(scope));
        let sz_slot = mink.slot::<AbstractIndex, _>(z_slot.aind().scoped(scope));

        let mut xyz_agg = [x_slot, y_slot, z_slot];
        xyz_agg.sort_by(ExplicitIndexOccurrences::compare);
        let xyz_nodes = vec![
            WireOccurrenceNode::Leaf {
                indices: vec![x_slot],
                dummies: vec![false],
                orientations: vec![1],
            },
            WireOccurrenceNode::Leaf {
                indices: vec![y_slot],
                dummies: vec![false],
                orientations: vec![1],
            },
            WireOccurrenceNode::Leaf {
                indices: vec![z_slot],
                dummies: vec![false],
                orientations: vec![1],
            },
            WireOccurrenceNode::Alternatives(vec![0, 1, 2]),
            WireOccurrenceNode::Product(vec![3, 3]),
        ];
        let decoded_xyz = encode_and_decode(&xyz_agg, &[true; 3], &[2; 3], &xyz_nodes);
        let scoped_xyz =
            decoded_xyz.scoped_dummies(&HashMap::from([(x_slot, 1usize), (y_slot, 1usize)]), scope);
        scoped_xyz.validate().unwrap();
        assert_eq!(scoped_xyz.count(x_slot), 1);
        assert_eq!(scoped_xyz.count(sx_slot), 1);
        assert_eq!(scoped_xyz.count(y_slot), 1);
        assert_eq!(scoped_xyz.count(sy_slot), 1);
        assert_eq!(scoped_xyz.count(sz_slot), 2);
        let mut with_sx_sy = scoped_xyz.clone();
        with_sx_sy.add(sx_slot, 1);
        with_sx_sy.add(sy_slot, 1);
        with_sx_sy.validate().unwrap();
        let mut with_extra_sz = scoped_xyz.clone();
        with_extra_sz.add(sz_slot, 1);
        assert!(matches!(
            with_extra_sz.validate(),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));
        let rt_xyz = roundtrip_occurrences(&scoped_xyz);
        assert!(rt_xyz.same_summary(&scoped_xyz));
        let mut rt_sx_sy = rt_xyz.clone();
        rt_sx_sy.add(sx_slot, 1);
        rt_sx_sy.add(sy_slot, 1);
        rt_sx_sy.validate().unwrap();
        assert!(roundtrip_occurrences(&rt_xyz).has_same_expr(&rt_xyz));

        // 1b. Exercise `find_first_ambig` + `slice_wid` directly on a 2-key dual-ambiguous leaf
        // `Product(L, L)` where `L = { cof(u): (1, 1, 1), cof(v): (1, 1, 1) }`.
        let u_aind = AbstractIndex::Normal(997_010);
        let v_aind = AbstractIndex::Normal(997_011);
        let cof_u = cof.slot::<AbstractIndex, _>(u_aind);
        let cof_v = cof.slot::<AbstractIndex, _>(v_aind);
        let mut uv_slots = [cof_u, cof_v];
        uv_slots.sort_by(ExplicitIndexOccurrences::compare);
        let uv_nodes = vec![
            WireOccurrenceNode::Leaf {
                indices: uv_slots.to_vec(),
                dummies: vec![false, false],
                orientations: vec![1 | (1 << 2), 1 | (1 << 2)],
            },
            WireOccurrenceNode::Product(vec![0, 0]),
        ];
        let decoded_uv = encode_and_decode(
            &uv_slots,
            &[true, true],
            &[2 | (2 << 2), 2 | (2 << 2)],
            &uv_nodes,
        );
        let scoped_uv =
            decoded_uv.scoped_dummies(&HashMap::from([(cof_u, 1usize), (cof_v, 1usize)]), scope);
        scoped_uv.validate().unwrap();
        let rt_uv = roundtrip_occurrences(&scoped_uv);
        assert!(rt_uv.same_summary(&scoped_uv));

        // 2. Flat color-fundamental archive with `(total, base_max, dual_max) = (2, 2, 2)`
        // and one protected base use: scoping must retain count 2 at the scoped identity
        // (for the 2-dual branch) and round-trip cleanly through the wire codec.
        let c_aind = AbstractIndex::Normal(997_020);
        let cof_c = cof.slot::<AbstractIndex, _>(c_aind);
        let cof_c_scoped = cof.slot::<AbstractIndex, _>(c_aind.scoped(scope));
        let dind_c_scoped = cof.dual().slot::<AbstractIndex, _>(c_aind.scoped(scope));
        let decoded_flat_dual = encode_and_decode(&[cof_c], &[true], &[2 | (2 << 2)], &[]);
        let scoped_dual =
            decoded_flat_dual.scoped_dummies(&HashMap::from([(cof_c, 1usize)]), scope);
        scoped_dual.validate().unwrap();
        assert_eq!(scoped_dual.count(cof_c), 1);
        assert_eq!(scoped_dual.count(cof_c_scoped), 2);
        let mut third_scoped = scoped_dual.clone();
        third_scoped.add(dind_c_scoped, 1);
        assert!(matches!(
            third_scoped.validate(),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));
        let rt_dual = roundtrip_occurrences(&scoped_dual);
        assert!(rt_dual.same_summary(&scoped_dual));
        assert!(rt_dual.has_same_expr(&scoped_dual));
        assert_eq!(rt_dual.count(cof_c_scoped), 2);
        let mut rt_third = rt_dual.clone();
        rt_third.add(cof_c_scoped, 1);
        assert!(matches!(
            rt_third.validate(),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));

        // 3a. `Product(A_1, ..., A_K, B_1, ..., B_K)` with power-of-two `K = 32`,
        // `A_i = Alternatives(x_i, z_i)`, `B_i = Alternatives(x_i, w_i)`, `ext(x_i) = 1`:
        // connected-component factoring must stay O(K) in work nodes rather than 2^K.
        let k = 32usize;
        let mut x_slots = Vec::with_capacity(k);
        let mut z_slots = Vec::with_capacity(k);
        let mut w_slots = Vec::with_capacity(k);
        let mut factor_nodes = Vec::new();
        let mut a_ids = Vec::with_capacity(k);
        let mut b_ids = Vec::with_capacity(k);
        for idx in 0..k {
            let x_i = mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(997_100 + idx * 3));
            let z_i = mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(997_100 + idx * 3 + 1));
            let w_i = mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(997_100 + idx * 3 + 2));
            x_slots.push(x_i);
            z_slots.push(z_i);
            w_slots.push(w_i);

            let x_id = factor_nodes.len();
            factor_nodes.push(WireOccurrenceNode::Leaf {
                indices: vec![x_i],
                dummies: vec![false],
                orientations: vec![1],
            });
            let z_id = factor_nodes.len();
            factor_nodes.push(WireOccurrenceNode::Leaf {
                indices: vec![z_i],
                dummies: vec![false],
                orientations: vec![1],
            });
            let w_id = factor_nodes.len();
            factor_nodes.push(WireOccurrenceNode::Leaf {
                indices: vec![w_i],
                dummies: vec![false],
                orientations: vec![1],
            });
            let a_id = factor_nodes.len();
            factor_nodes.push(WireOccurrenceNode::Alternatives(vec![x_id, z_id]));
            a_ids.push(a_id);
            let b_id = factor_nodes.len();
            factor_nodes.push(WireOccurrenceNode::Alternatives(vec![x_id, w_id]));
            b_ids.push(b_id);
        }

        let mut header_entries = Vec::with_capacity(3 * k);
        for idx in 0..k {
            header_entries.push((x_slots[idx], true, 2u8));
            header_entries.push((z_slots[idx], false, 1u8));
            header_entries.push((w_slots[idx], false, 1u8));
        }
        header_entries.sort_by(|left, right| ExplicitIndexOccurrences::compare(&left.0, &right.0));
        let hdr_indices = header_entries
            .iter()
            .map(|&(s, _, _)| s)
            .collect::<Vec<_>>();
        let hdr_dummies = header_entries
            .iter()
            .map(|&(_, d, _)| d)
            .collect::<Vec<_>>();
        let hdr_orientations = header_entries
            .iter()
            .map(|&(_, _, o)| o)
            .collect::<Vec<_>>();

        let mut flat_prod_nodes = factor_nodes.clone();
        let all_ab = a_ids.iter().chain(&b_ids).copied().collect::<Vec<_>>();
        flat_prod_nodes.push(WireOccurrenceNode::Product(all_ab));

        let decoded_ab = encode_and_decode(
            &hdr_indices,
            &hdr_dummies,
            &hdr_orientations,
            &flat_prod_nodes,
        );
        let ext_x = x_slots
            .iter()
            .map(|&slot| (slot, 1usize))
            .collect::<HashMap<_, _>>();
        SCOPED_DUMMIES_WORK_NODES.with(|count| count.set(0));
        SCOPED_DUMMIES_LEAF_MAPS.with(|count| count.set(0));
        let scoped_ab = decoded_ab.scoped_dummies(&ext_x, scope);
        scoped_ab.validate().unwrap();
        let ab_work_nodes = SCOPED_DUMMIES_WORK_NODES.with(|count| count.get());
        let ab_leaf_maps = SCOPED_DUMMIES_LEAF_MAPS.with(|count| count.get());
        assert!(
            ab_work_nodes < 20 * k,
            "expected O(K) work nodes for K={k} independent ambiguous pairs, got {ab_work_nodes}",
        );
        assert!(
            ab_leaf_maps < 12 * k,
            "expected O(K) leaf maps for K={k} independent ambiguous pairs, got {ab_leaf_maps}",
        );
        for &x_i in &x_slots {
            let sx_i = mink.slot::<AbstractIndex, _>(x_i.aind().scoped(scope));
            assert_eq!(scoped_ab.count(x_i), 1);
            assert_eq!(scoped_ab.count(sx_i), 1);
        }
        let sx_0 = mink.slot::<AbstractIndex, _>(x_slots[0].aind().scoped(scope));
        let mut plus_one_sx0 = scoped_ab.clone();
        plus_one_sx0.add(sx_0, 1);
        plus_one_sx0.validate().unwrap();
        plus_one_sx0.add(sx_0, 1);
        assert!(matches!(
            plus_one_sx0.validate(),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));
        let rt_ab = roundtrip_occurrences(&scoped_ab);
        assert!(rt_ab.same_summary(&scoped_ab));

        // 3b. Shared sub-products `P_A = Product(A_1..A_K)` and `P_B = Product(B_1..B_K)`
        // with `in_degree > 1` (`Alternatives([Product(P_A, P_B), P_A, P_B])`) and a star
        // `Product(Alternatives(x_1..x_K), B_1..B_K)` must also avoid exponential blowup.
        let mut shared_ab_nodes = factor_nodes;
        let pa_id = shared_ab_nodes.len();
        shared_ab_nodes.push(WireOccurrenceNode::Product(a_ids));
        let pb_id = shared_ab_nodes.len();
        shared_ab_nodes.push(WireOccurrenceNode::Product(b_ids));
        let pab_id = shared_ab_nodes.len();
        shared_ab_nodes.push(WireOccurrenceNode::Product(vec![pa_id, pb_id]));
        shared_ab_nodes.push(WireOccurrenceNode::Alternatives(vec![pab_id, pa_id, pb_id]));
        let decoded_shared_ab = encode_and_decode(
            &hdr_indices,
            &hdr_dummies,
            &hdr_orientations,
            &shared_ab_nodes,
        );
        SCOPED_DUMMIES_WORK_NODES.with(|count| count.set(0));
        let scoped_shared_ab = decoded_shared_ab.scoped_dummies(&ext_x, scope);
        scoped_shared_ab.validate().unwrap();
        let shared_ab_work_nodes = SCOPED_DUMMIES_WORK_NODES.with(|count| count.get());
        assert!(
            shared_ab_work_nodes < 24 * k,
            "expected O(K) work nodes for shared P_A * P_B (K={k}), got {shared_ab_work_nodes}",
        );
        roundtrip_occurrences(&scoped_shared_ab).validate().unwrap();

        let mut star_nodes = Vec::with_capacity(3 * k + 2);
        let mut star_x_ids = Vec::with_capacity(k);
        let mut star_b_ids = Vec::with_capacity(k);
        for idx in 0..k {
            let x_id = star_nodes.len();
            star_nodes.push(WireOccurrenceNode::Leaf {
                indices: vec![x_slots[idx]],
                dummies: vec![false],
                orientations: vec![1],
            });
            star_x_ids.push(x_id);
            let w_id = star_nodes.len();
            star_nodes.push(WireOccurrenceNode::Leaf {
                indices: vec![w_slots[idx]],
                dummies: vec![false],
                orientations: vec![1],
            });
            let b_id = star_nodes.len();
            star_nodes.push(WireOccurrenceNode::Alternatives(vec![x_id, w_id]));
            star_b_ids.push(b_id);
        }
        let hub_id = star_nodes.len();
        star_nodes.push(WireOccurrenceNode::Alternatives(star_x_ids));
        let mut star_prod_kids = vec![hub_id];
        star_prod_kids.extend(star_b_ids);
        star_nodes.push(WireOccurrenceNode::Product(star_prod_kids));
        let mut star_hdr = Vec::with_capacity(2 * k);
        for idx in 0..k {
            star_hdr.push((x_slots[idx], true, 2u8));
            star_hdr.push((w_slots[idx], false, 1u8));
        }
        star_hdr.sort_by(|left, right| ExplicitIndexOccurrences::compare(&left.0, &right.0));
        let decoded_star = encode_and_decode(
            &star_hdr.iter().map(|&(s, _, _)| s).collect::<Vec<_>>(),
            &star_hdr.iter().map(|&(_, d, _)| d).collect::<Vec<_>>(),
            &star_hdr.iter().map(|&(_, _, o)| o).collect::<Vec<_>>(),
            &star_nodes,
        );
        SCOPED_DUMMIES_WORK_NODES.with(|count| count.set(0));
        SCOPED_DUMMIES_GRAPH_PROBES.with(|count| count.set(0));
        let scoped_star = decoded_star.scoped_dummies(&ext_x, scope);
        scoped_star.validate().unwrap();
        let star_work_nodes = SCOPED_DUMMIES_WORK_NODES.with(|count| count.get());
        let star_graph_probes = SCOPED_DUMMIES_GRAPH_PROBES.with(|count| count.get());
        assert!(
            star_work_nodes < 24 * k,
            "expected O(K log K) work nodes for star hub * B_1..B_K (K={k}), got {star_work_nodes}",
        );
        assert!(
            star_graph_probes < 24 * k,
            "expected O(K log K) graph probes for star hub * B_1..B_K (K={k}), got {star_graph_probes}",
        );
        roundtrip_occurrences(&scoped_star).validate().unwrap();

        // 3c. Shuffled path `F_0, F_2, ..., F_1, F_3, ...` where `F_i = Alternatives(p_i, p_{i+1})`:
        // greedy neighbor ordering + `Alternatives` distribution must stay O(K) rather than 2^K.
        let path_slots = (0..=k)
            .map(|idx| mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(997_400 + idx)))
            .collect::<Vec<_>>();
        let mut path_nodes = Vec::with_capacity(2 * k + 2);
        for &slot in &path_slots {
            path_nodes.push(WireOccurrenceNode::Leaf {
                indices: vec![slot],
                dummies: vec![false],
                orientations: vec![1],
            });
        }
        let mut f_ids = Vec::with_capacity(k);
        for idx in 0..k {
            let f_id = path_nodes.len();
            path_nodes.push(WireOccurrenceNode::Alternatives(vec![idx, idx + 1]));
            f_ids.push(f_id);
        }
        let shuffled_f = (0..k)
            .step_by(2)
            .chain((1..k).step_by(2))
            .map(|idx| f_ids[idx])
            .collect::<Vec<_>>();
        path_nodes.push(WireOccurrenceNode::Product(shuffled_f));
        let mut path_hdr = Vec::with_capacity(k + 1);
        for (idx, &slot) in path_slots.iter().enumerate() {
            let is_interior = idx > 0 && idx < k;
            path_hdr.push((slot, is_interior, if is_interior { 2u8 } else { 1u8 }));
        }
        path_hdr.sort_by(|left, right| ExplicitIndexOccurrences::compare(&left.0, &right.0));
        let decoded_path = encode_and_decode(
            &path_hdr.iter().map(|&(s, _, _)| s).collect::<Vec<_>>(),
            &path_hdr.iter().map(|&(_, d, _)| d).collect::<Vec<_>>(),
            &path_hdr.iter().map(|&(_, _, o)| o).collect::<Vec<_>>(),
            &path_nodes,
        );
        let ext_path = path_slots[1..k]
            .iter()
            .map(|&slot| (slot, 1usize))
            .collect::<HashMap<_, _>>();
        SCOPED_DUMMIES_WORK_NODES.with(|count| count.set(0));
        let scoped_path = decoded_path.scoped_dummies(&ext_path, scope);
        scoped_path.validate().unwrap();
        let path_work_nodes = SCOPED_DUMMIES_WORK_NODES.with(|count| count.get());
        assert!(
            path_work_nodes < 20 * k,
            "expected O(K) work nodes for shuffled path of length K={k}, got {path_work_nodes}",
        );
        roundtrip_occurrences(&scoped_path).validate().unwrap();
    }

    #[test]
    fn dimension_mapping_and_multi_slot_dual_leaves_stay_exact_and_linear() {
        test_support::test_initialize();
        let mink = Minkowski {}.new_rep(4).to_lib();
        let cof = ColorFundamental {}.new_rep(3).to_lib();
        let scope = symbol!("v12_regression_scope");

        let encode_and_decode = |indices: &[LibrarySlot<AbstractIndex>],
                                 dummies: &[bool],
                                 orientations: &[u8],
                                 nodes: &[WireOccurrenceNode]| {
            let bytes =
                bincode::encode_to_vec((indices, dummies, orientations, nodes), config::standard())
                    .unwrap();
            let (decoded, used): (ExplicitIndexOccurrences, _) =
                bincode::decode_from_slice_with_context(
                    &bytes,
                    config::standard(),
                    StateMap::default(),
                )
                .unwrap();
            assert_eq!(used, bytes.len());
            decoded
        };

        // 1. `map_representation_dimensions` splitting base and dual of a valid flat `(2, 2, 2)`
        // color-fundamental history onto dimensions 4 and 5 and then mapping both back to 3 must
        // preserve the joint multiplicity bound of 2 rather than inflating it to 4.
        let c_aind = AbstractIndex::Normal(996_500);
        let cof_c = cof.slot::<AbstractIndex, _>(c_aind);
        let cof4_c = ColorFundamental {}.new_rep(4).to_lib().slot(c_aind);
        let dind5_c = ColorFundamental {}.new_rep(5).to_lib().dual().slot(c_aind);
        let decoded_flat_222 = encode_and_decode(&[cof_c], &[true], &[2 | (2 << 2)], &[]);
        let carrier = SymbolicTensor::from_validated_parts(
            Atom::one(),
            PartialStructure::from_logical_slots([]),
            Arc::new(decoded_flat_222),
        );
        let split_dims = carrier
            .map_representation_dimensions(|rep_kind, _| {
                Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
            })
            .unwrap();
        let split_hist = split_dims.explicit_index_occurrences().unwrap();
        assert_eq!(split_hist.count(cof4_c), 2);
        assert_eq!(split_hist.count(dind5_c), 2);
        let rejoined_dims = split_dims
            .map_representation_dimensions(|_, _| Atom::num(3))
            .unwrap();
        let rejoined_hist = rejoined_dims.explicit_index_occurrences().unwrap();
        rejoined_hist.validate().unwrap();
        assert_eq!(rejoined_hist.count(cof_c), 2);
        let mut third_use = rejoined_hist.clone();
        third_use.add(cof_c, 1);
        assert!(matches!(
            third_use.validate(),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));
        let rejoined_bytes =
            bincode::encode_to_vec(rejoined_dims.borrowed_parts(), config::standard()).unwrap();
        let (rejoined_rt, rejoined_used): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(
                &rejoined_bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(rejoined_used, rejoined_bytes.len());
        assert_eq!(
            rejoined_rt
                .explicit_index_occurrences()
                .unwrap()
                .count(cof_c),
            2
        );

        // 1b. Nonzero contracted product `A(fund_3(i)) * B(dual_fund_3(i))`: splitting base
        // to dimension 4 and dual to dimension 5 breaks the contraction and must expose both
        // unmatched ports (rank 2), while mapping both back to 3 restores the scalar contraction;
        // mismatched-index sums and broken metrics must be rejected.
        let head_a = tensor_symbol!("v13_split_dual_head_a");
        let head_b = tensor_symbol!("v13_split_dual_head_b");
        let dind_c = cof.dual().slot::<AbstractIndex, _>(c_aind);
        let contracted_ab = SymbolicTensor::infer(
            function!(head_a, cof_c.to_atom()) * function!(head_b, dind_c.to_atom()),
        )
        .unwrap();
        assert!(contracted_ab.is_scalar());
        let uncontracted_ab = contracted_ab
            .map_representation_dimensions(|rep_kind, _| {
                Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
            })
            .unwrap();
        assert_eq!(uncontracted_ab.rank(), 2);
        let uncontracted_slots = uncontracted_ab.structure.logical_slots();
        assert!(uncontracted_slots.contains(&cof4_c.rep().slot(PartialIndex::Explicit(c_aind))));
        assert!(uncontracted_slots.contains(&dind5_c.rep().slot(PartialIndex::Explicit(c_aind))));
        let recontracted_ab = uncontracted_ab
            .map_representation_dimensions(|_, _| Atom::num(3))
            .unwrap();
        assert!(recontracted_ab.is_scalar());
        assert_eq!(recontracted_ab.expression, contracted_ab.expression);

        let d_aind = AbstractIndex::Normal(996_501);
        let cof_d = cof.slot::<AbstractIndex, _>(d_aind);
        let dind_d = cof.dual().slot::<AbstractIndex, _>(d_aind);
        let mismatched_sum = SymbolicTensor::infer(
            function!(head_a, cof_c.to_atom()) * function!(head_b, dind_c.to_atom())
                + function!(head_a, cof_d.to_atom()) * function!(head_b, dind_d.to_atom()),
        )
        .unwrap();
        assert!(
            mismatched_sum
                .map_representation_dimensions(|rep_kind, _| {
                    Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
                })
                .is_err()
        );
        let color_delta =
            SymbolicTensor::infer(function!(ETS.metric, cof_c.to_atom(), dind_d.to_atom()))
                .unwrap();
        assert!(
            color_delta
                .map_representation_dimensions(|rep_kind, _| {
                    Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
                })
                .is_err()
        );

        // 1c. Declared rank-two zero with two identical explicit Euclidean slots must retain
        // both nominal ports under both identity and dimension-changing maps.
        let euc4 = spenso::structure::representation::Euclidean {}
            .new_rep(4)
            .to_lib();
        let euc6 = spenso::structure::representation::Euclidean {}
            .new_rep(6)
            .to_lib();
        let dup_aind = AbstractIndex::Normal(996_502);
        let euc4_dup = euc4.slot(PartialIndex::Explicit(dup_aind));
        let euc6_dup = euc6.slot(PartialIndex::Explicit(dup_aind));
        let nominal_pair_zero = SymbolicTensor::from_declared_parts(
            Atom::Zero,
            PartialStructure::from_logical_slots([euc4_dup, euc4_dup]),
        )
        .unwrap();
        let identity_zero = nominal_pair_zero
            .map_representation_dimensions(|_, dim| dim.to_owned())
            .unwrap();
        assert!(identity_zero.is_zero());
        assert_eq!(identity_zero.rank(), 2);
        assert_eq!(
            identity_zero.structure.logical_slots(),
            [euc4_dup, euc4_dup]
        );
        let mapped_zero = nominal_pair_zero
            .map_representation_dimensions(|_, _| Atom::num(6))
            .unwrap();
        assert!(mapped_zero.is_zero());
        assert_eq!(mapped_zero.rank(), 2);
        assert_eq!(mapped_zero.structure.logical_slots(), [euc6_dup, euc6_dup]);

        // 1d. Asymmetric 4/5 split must reject a formerly-scalar exponent, uncertified
        // non-self-dual square, color generator `CS.t`, and non-scalar tensor metadata,
        // while preserving a typed oriented square `v.multiply(&v) * w_dual`.
        let mu_aind = AbstractIndex::Normal(996_503);
        let mink_mu = mink.slot::<AbstractIndex, _>(mu_aind);
        let head_c = tensor_symbol!("v15_split_dual_head_c");
        let head_d = tensor_symbol!("v15_split_dual_head_d");
        let scalar_c =
            SymbolicTensor::infer(function!(head_c, mink_mu.to_atom(), mink_mu.to_atom())).unwrap();
        let scalar_base_tensor_exp = scalar_c.pow(&contracted_ab).unwrap();
        let prod_base_tensor_exp = SymbolicTensor::infer(
            (function!(head_c, mink_mu.to_atom()) * function!(head_d, mink_mu.to_atom()))
                .pow(contracted_ab.expression.clone()),
        )
        .unwrap();
        for power_with_split_exp in [scalar_base_tensor_exp, prod_base_tensor_exp] {
            assert!(power_with_split_exp.is_scalar());
            assert!(
                power_with_split_exp
                    .map_representation_dimensions(|rep_kind, _| {
                        Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
                    })
                    .is_err()
            );
        }

        let bracketed_square = SymbolicTensor::infer(
            function!(
                spenso::network::tags::SPENSO_TAG.bracket,
                function!(head_a, cof_c.to_atom()) * function!(head_b, dind_c.to_atom())
            )
            .pow(Atom::num(2)),
        )
        .unwrap();
        assert!(
            bracketed_square
                .map_representation_dimensions(|rep_kind, _| {
                    Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
                })
                .is_err()
        );

        let adj8_a = crate::representations::ColorAdjoint {}
            .new_rep(8)
            .to_lib()
            .slot::<AbstractIndex, _>(AbstractIndex::Normal(996_504));
        let color_gen = SymbolicTensor::infer(function!(
            crate::color::CS.t,
            adj8_a.to_atom(),
            cof_c.to_atom(),
            dind_d.to_atom()
        ))
        .unwrap();
        assert!(
            color_gen
                .map_representation_dimensions(|rep_kind, dim| {
                    if rep_kind == (crate::representations::ColorAdjoint {}).into() {
                        dim.to_owned()
                    } else if !rep_kind.is_base() {
                        Atom::num(5)
                    } else {
                        Atom::num(4)
                    }
                })
                .is_err()
        );

        let head_meta = tensor_symbol!("v15_split_dual_head_meta");
        let tensor_with_metadata = SymbolicTensor::infer(function!(
            head_meta,
            function!(head_a, cof_c.to_atom()) * function!(head_b, dind_c.to_atom()),
            mink_mu.to_atom()
        ))
        .unwrap();
        assert!(
            tensor_with_metadata
                .map_representation_dimensions(|rep_kind, dim| {
                    if rep_kind == (Minkowski {}).into() {
                        dim.to_owned()
                    } else if !rep_kind.is_base() {
                        Atom::num(5)
                    } else {
                        Atom::num(4)
                    }
                })
                .is_err()
        );

        let v_base = SymbolicTensor::infer(function!(head_a, cof_c.to_atom())).unwrap();
        let w_dual = SymbolicTensor::infer(function!(head_b, dind_d.to_atom())).unwrap();
        let v_sq = v_base.multiply(&v_base).unwrap();
        let oriented_sq_prod = v_sq.multiply(&w_dual).unwrap();
        assert_eq!(oriented_sq_prod.rank(), 3);
        let split_sq_prod = oriented_sq_prod
            .map_representation_dimensions(|rep_kind, _| {
                Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
            })
            .unwrap();
        assert_eq!(split_sq_prod.rank(), 3);
        assert_eq!(
            split_sq_prod.structure.logical_slots(),
            [
                cof4_c.rep().slot(PartialIndex::Explicit(c_aind)),
                cof4_c.rep().slot(PartialIndex::Explicit(c_aind)),
                dind5_c.rep().slot(PartialIndex::Explicit(d_aind)),
            ]
        );
        let split_again = split_sq_prod
            .map_representation_dimensions(|rep_kind, _| {
                Atom::num(if !rep_kind.is_base() { 7 } else { 6 })
            })
            .unwrap();
        assert_eq!(split_again.rank(), 3);
        let rejoined_sq_prod = split_again
            .map_representation_dimensions(|_, _| Atom::num(3))
            .unwrap();
        assert_eq!(
            rejoined_sq_prod.structure.logical_slots(),
            oriented_sq_prod.structure.logical_slots()
        );

        // Repeated content-equivalent oriented squares (`v^2 * w_dual + v^2 * z_dual`) share a
        // single deduplicated `ProjectedRegion` offset in `mapped`; both occurrences must resolve
        // their retained square proof across the 4/5 split, archive round-trip, and subsequent splits.
        let head_z = tensor_symbol!("v20_split_dual_head_z");
        let z_dual = SymbolicTensor::infer(function!(head_z, dind_d.to_atom())).unwrap();
        let oriented_sq_sum = oriented_sq_prod
            .try_add(&v_sq.multiply(&z_dual).unwrap())
            .unwrap();
        assert!(matches!(
            oriented_sq_sum.expression().as_view(),
            AtomView::Add(sum) if sum.get_nargs() == 2
        ));
        assert_eq!(oriented_sq_sum.rank(), 3);
        let split_sq_sum = oriented_sq_sum
            .map_representation_dimensions(|rep_kind, _| {
                Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
            })
            .unwrap();
        assert_eq!(split_sq_sum.rank(), 3);
        assert_eq!(
            split_sq_sum.structure.logical_slots(),
            [
                cof4_c.rep().slot(PartialIndex::Explicit(c_aind)),
                cof4_c.rep().slot(PartialIndex::Explicit(c_aind)),
                dind5_c.rep().slot(PartialIndex::Explicit(d_aind)),
            ]
        );
        let split_sq_sum_bytes = bincode::encode_to_vec(&split_sq_sum, config::standard()).unwrap();
        let (restored_sq_sum, _): (SymbolicTensor<PartialStructure>, _) =
            bincode::decode_from_slice_with_context(
                &split_sq_sum_bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        let split_sq_sum_again = restored_sq_sum
            .map_representation_dimensions(|rep_kind, _| {
                Atom::num(if !rep_kind.is_base() { 7 } else { 6 })
            })
            .unwrap();
        assert_eq!(split_sq_sum_again.rank(), 3);
        let rejoined_sq_sum = split_sq_sum_again
            .map_representation_dimensions(|_, _| Atom::num(3))
            .unwrap();
        assert_eq!(
            rejoined_sq_sum.structure.logical_slots(),
            oriented_sq_sum.structure.logical_slots()
        );

        // 1e. `dot` of compact fundamental and antifundamental vectors is valid at dimension 3
        // and must fail under the 4/5 split, while a generic `trace` factor carrying numeric
        // scalar metadata (`M(7, in, out)`) alongside an unrelated asymmetric color split must
        // succeed.
        let vec_u = spenso::vector_symbol!("v16_compact_fund_vec_u");
        let vec_v = spenso::vector_symbol!("v16_compact_antifund_vec_v");
        let compact_color_dot = SymbolicTensor::infer(function!(
            spenso::network::tags::SPENSO_TAG.dot,
            function!(vec_u, 0, cof.to_symbolic([])),
            function!(vec_v, 0, cof.dual().to_symbolic([]))
        ))
        .unwrap();
        assert!(compact_color_dot.is_scalar());
        assert!(
            compact_color_dot
                .map_representation_dimensions(|rep_kind, _| {
                    Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
                })
                .is_err()
        );

        let generic_mat = tensor_symbol!("v16_generic_trace_matrix");
        let chain_in = Atom::var(spenso::network::tags::SPENSO_TAG.chain_in);
        let chain_out = Atom::var(spenso::network::tags::SPENSO_TAG.chain_out);
        let trace_with_meta = SymbolicTensor::infer(
            function!(
                spenso::network::tags::SPENSO_TAG.trace,
                mink.to_symbolic([]),
                function!(generic_mat, 7, &chain_in, &chain_out)
            ) * function!(head_a, cof_c.to_atom())
                * function!(head_b, dind_d.to_atom()),
        )
        .unwrap();
        assert_eq!(trace_with_meta.rank(), 2);
        let split_trace_with_meta = trace_with_meta
            .map_representation_dimensions(|rep_kind, dim| {
                if rep_kind == (Minkowski {}).into() {
                    dim.to_owned()
                } else if !rep_kind.is_base() {
                    Atom::num(5)
                } else {
                    Atom::num(4)
                }
            })
            .unwrap();
        assert_eq!(split_trace_with_meta.rank(), 2);
        let split_trace_slots = split_trace_with_meta.structure.logical_slots();
        assert!(split_trace_slots.contains(&cof4_c.rep().slot(PartialIndex::Explicit(c_aind))));
        assert!(split_trace_slots.contains(&dind5_c.rep().slot(PartialIndex::Explicit(d_aind))));

        // Opaque scalar-metadata wrappers (`Scalar`-tagged heads as well as `spenso::scalar` and
        // `spenso::pure_scalar`) inside `trace` factors own their metadata scope: admission and the
        // 4/5 split must not validate or substitute the trace channel inside the wrapper, and trace
        // lowering must leave the wrapper subtree untouched while wiring the two direct matrix ports.
        let scalar_meta = symbolica::symbol!("v17_opaque_scalar_trace_meta"; Scalar);
        for wrapper in [
            scalar_meta,
            spenso::network::tags::SPENSO_TAG.scalar,
            spenso::network::tags::SPENSO_TAG.pure_scalar,
        ] {
            for (source_payload, mapped_payload) in [
                (chain_in.clone(), chain_in.clone()),
                (
                    function!(ETS.metric, &chain_in, cof.dual().to_symbolic([])),
                    function!(ETS.metric, &chain_in, dind5_c.rep().to_symbolic([])),
                ),
            ] {
                let trace_with_opaque_meta = SymbolicTensor::infer(function!(
                    spenso::network::tags::SPENSO_TAG.trace,
                    cof.to_symbolic([]),
                    function!(
                        generic_mat,
                        function!(wrapper, source_payload),
                        &chain_in,
                        &chain_out
                    )
                ))
                .unwrap();
                assert!(trace_with_opaque_meta.is_scalar());
                let split_opaque_trace = trace_with_opaque_meta
                    .map_representation_dimensions(|rep_kind, _| {
                        Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
                    })
                    .unwrap();
                assert!(split_opaque_trace.is_scalar());
                let expected_opaque_subtree = function!(wrapper, mapped_payload);
                let AtomView::Fun(pre_trace_fn) = split_opaque_trace.expression().as_view() else {
                    panic!("expected trace function before lowering");
                };
                let AtomView::Fun(pre_factor_fn) = pre_trace_fn.iter().nth(1).unwrap() else {
                    panic!("expected matrix factor inside trace");
                };
                let pre_meta_subtree = pre_factor_fn.iter().next().unwrap();
                assert_eq!(pre_meta_subtree, expected_opaque_subtree.as_view());

                let lowered_net = split_opaque_trace
                    .parse_to_symbolic_net::<AbstractIndex>(&ParseSettings::default())
                    .unwrap();
                let lowered_expr = lowered_net.simple_execute::<()>().unwrap();
                let AtomView::Fun(lowered_fn) = lowered_expr.as_view() else {
                    panic!("expected lowered matrix function, got {lowered_expr}");
                };
                assert_eq!(lowered_fn.get_symbol(), generic_mat);
                let mut lowered_args = lowered_fn.iter();
                let post_meta_subtree = lowered_args.next().unwrap();
                assert_eq!(post_meta_subtree, pre_meta_subtree);
                let wired_in =
                    spenso::structure::slot::Slot::<LibraryRep, AbstractIndex>::try_from(
                        lowered_args.next().unwrap(),
                    )
                    .unwrap();
                let wired_out =
                    spenso::structure::slot::Slot::<LibraryRep, AbstractIndex>::try_from(
                        lowered_args.next().unwrap(),
                    )
                    .unwrap();
                assert!(lowered_args.next().is_none());
                assert_eq!(wired_in.rep(), cof4_c.rep());
                assert_eq!(wired_out.rep(), cof4_c.rep().dual());
                assert_eq!(wired_in.aind(), wired_out.aind());
                assert!(spenso::structure::slot::DualSlotTo::matches(
                    &wired_in, &wired_out
                ));
            }
        }

        // 1f. Deeply nested unary tensor wrappers and deeply nested retained scalar coefficients
        // (both single and duplicated across summands) must process O(depth) bytes during the
        // asymmetric dimension rebuild, including proof lookup and root-relative proof publication.
        let deep_wrap = spenso::broadcast_symbol!("v19_deep_unary_broadcast");
        let measure_rebuild_bytes = |depth: usize| {
            let mut expr = function!(head_a, cof_c.to_atom()) * function!(head_b, dind_c.to_atom());
            for _ in 0..depth {
                expr = function!(deep_wrap, expr);
            }
            let admitted = SymbolicTensor::infer(expr).unwrap();
            assert!(admitted.is_scalar());
            SPLIT_REBUILD_BYTES_PROCESSED.with(|count| count.set(0));
            let split = admitted
                .map_representation_dimensions(|rep_kind, _| {
                    Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
                })
                .unwrap();
            let bytes = SPLIT_REBUILD_BYTES_PROCESSED.with(|count| count.get());
            assert_eq!(split.rank(), 2);
            let slots = split.structure.logical_slots();
            assert!(slots.contains(&cof4_c.rep().slot(PartialIndex::Explicit(c_aind))));
            assert!(slots.contains(&dind5_c.rep().slot(PartialIndex::Explicit(c_aind))));
            bytes
        };
        let bytes_32 = measure_rebuild_bytes(32);
        let bytes_256 = measure_rebuild_bytes(256);
        assert!(bytes_32 > 0);
        assert!(
            bytes_256 <= 10 * bytes_32,
            "expected O(depth) bytes processed in split rebuild (32 -> {bytes_32}, 256 -> {bytes_256})",
        );
        assert!(
            bytes_256 < 128 * 256,
            "expected linear byte budget at depth 256, got {bytes_256}",
        );

        let scalar_wrap = symbol!("v20_deep_retained_scalar_wrapper");
        let outer_visible_wrap = symbol!("v22_outer_visible_scalar_wrapper");
        let scalar_arg_a = symbol!("v20_deep_retained_scalar_arg_a");
        let scalar_arg_b = symbol!("v20_deep_retained_scalar_arg_b");
        assert_eq!(
            Atom::var(scalar_arg_a).as_view().get_byte_size(),
            Atom::var(scalar_arg_b).as_view().get_byte_size(),
        );
        let head_c = tensor_symbol!("v20_deep_retained_head_c");
        let head_d = tensor_symbol!("v20_deep_retained_head_d");
        let build_tower_atom = |leaf_sym: Symbol, depth: usize| {
            let mut coeff_expr = Atom::var(leaf_sym);
            for _ in 0..depth {
                coeff_expr = function!(scalar_wrap, coeff_expr);
            }
            coeff_expr
        };
        let retain_all_levels = |carrier: &SymbolicTensor<PartialStructure>, root: AtomView<'_>| {
            let mut pending = vec![root];
            while let Some(value) = pending.pop() {
                carrier
                    .proofs
                    .retain_interface(value, PartialStructure::from_logical_slots([]));
                if let AtomView::Fun(function) = value {
                    pending.extend(function.iter());
                }
            }
        };
        let build_retained_coeff = |leaf_sym: Symbol, depth: usize| {
            let coeff = SymbolicTensor::infer(build_tower_atom(leaf_sym, depth)).unwrap();
            retain_all_levels(&coeff, coeff.expression().as_view());
            coeff
        };
        let assert_tower_retention =
            |carrier: &SymbolicTensor<PartialStructure>,
             tower_root: AtomView<'_>,
             depth: usize,
             expected: Option<PartialStructure>| {
                let mut levels = 0usize;
                let mut cursor = Some(tower_root);
                while let Some(node) = cursor {
                    assert_eq!(carrier.proofs.retained_interface(node), expected);
                    levels += 1;
                    cursor = match node {
                        AtomView::Fun(f) => f.iter().next(),
                        _ => None,
                    };
                }
                assert_eq!(levels, depth + 1);
            };
        #[derive(Clone, Copy, Debug)]
        enum TowerMode {
            Single,
            DuplicateSameLeaf,
            DistinctEqualLengthLeaves,
            HiddenMetadataWithVisibleDuplicate,
            HiddenMetadataWithDistinctVisibleLeaf,
        }
        let measure_retained_scalar_rebuild_bytes = |depth: usize, mode: TowerMode| {
            let contracted_ab = SymbolicTensor::infer(
                function!(head_a, cof_c.to_atom()) * function!(head_b, dind_c.to_atom()),
            )
            .unwrap();
            let contracted_cd = SymbolicTensor::infer(
                function!(head_c, cof_c.to_atom()) * function!(head_d, dind_c.to_atom()),
            )
            .unwrap();
            let target = match mode {
                TowerMode::Single => {
                    let coeff_a = build_retained_coeff(scalar_arg_a, depth);
                    coeff_a.multiply(&contracted_ab).unwrap()
                }
                TowerMode::DuplicateSameLeaf => {
                    let coeff_a = build_retained_coeff(scalar_arg_a, depth);
                    coeff_a
                        .multiply(&contracted_ab)
                        .unwrap()
                        .try_add(&coeff_a.multiply(&contracted_cd).unwrap())
                        .unwrap()
                }
                TowerMode::DistinctEqualLengthLeaves => {
                    let coeff_a = build_retained_coeff(scalar_arg_a, depth);
                    let coeff_b = build_retained_coeff(scalar_arg_b, depth);
                    assert_eq!(
                        coeff_a.expression().as_view().get_byte_size(),
                        coeff_b.expression().as_view().get_byte_size(),
                    );
                    coeff_a
                        .multiply(&contracted_ab)
                        .unwrap()
                        .try_add(&coeff_b.multiply(&contracted_cd).unwrap())
                        .unwrap()
                }
                TowerMode::HiddenMetadataWithVisibleDuplicate => {
                    // Place the retained `f^d(a)` inside opaque `spenso::scalar(...)` at BFS depth 3
                    // and an unretained visible copy inside `outer_wrap(outer_wrap(f^d(a)))` at BFS
                    // depth 4 so `AdmittedInterfaces::project` records its representative spans inside
                    // the opaque metadata wrapper.
                    let tower_a = build_tower_atom(scalar_arg_a, depth);
                    let hidden = SymbolicTensor::infer(function!(
                        spenso::network::tags::SPENSO_TAG.scalar,
                        tower_a.clone()
                    ))
                    .unwrap();
                    let AtomView::Fun(hidden_fn) = hidden.expression().as_view() else {
                        panic!("expected spenso::scalar wrapper");
                    };
                    retain_all_levels(&hidden, hidden_fn.iter().next().unwrap());
                    let visible_unretained = SymbolicTensor::infer(function!(
                        outer_visible_wrap,
                        function!(outer_visible_wrap, tower_a)
                    ))
                    .unwrap();
                    let AtomView::Fun(vis_outer_1) = visible_unretained.expression().as_view()
                    else {
                        panic!("expected outer_visible_wrap");
                    };
                    let AtomView::Fun(vis_outer_2) = vis_outer_1.iter().next().unwrap() else {
                        panic!("expected second outer_visible_wrap");
                    };
                    assert_tower_retention(
                        &visible_unretained,
                        vis_outer_2.iter().next().unwrap(),
                        depth,
                        None,
                    );
                    hidden
                        .multiply(&contracted_ab)
                        .unwrap()
                        .try_add(&visible_unretained.multiply(&contracted_cd).unwrap())
                        .unwrap()
                }
                TowerMode::HiddenMetadataWithDistinctVisibleLeaf => {
                    let tower_a = build_tower_atom(scalar_arg_a, depth);
                    let tower_b = build_tower_atom(scalar_arg_b, depth);
                    assert_eq!(
                        tower_a.as_view().get_byte_size(),
                        tower_b.as_view().get_byte_size(),
                    );
                    let hidden = SymbolicTensor::infer(function!(
                        spenso::network::tags::SPENSO_TAG.scalar,
                        tower_a
                    ))
                    .unwrap();
                    let AtomView::Fun(hidden_fn) = hidden.expression().as_view() else {
                        panic!("expected spenso::scalar wrapper");
                    };
                    retain_all_levels(&hidden, hidden_fn.iter().next().unwrap());
                    let visible_b_unretained =
                        SymbolicTensor::infer(function!(outer_visible_wrap, tower_b)).unwrap();
                    let AtomView::Fun(vis_b_outer) = visible_b_unretained.expression().as_view()
                    else {
                        panic!("expected outer_visible_wrap");
                    };
                    assert_tower_retention(
                        &visible_b_unretained,
                        vis_b_outer.iter().next().unwrap(),
                        depth,
                        None,
                    );
                    hidden
                        .multiply(&contracted_ab)
                        .unwrap()
                        .try_add(&visible_b_unretained.multiply(&contracted_cd).unwrap())
                        .unwrap()
                }
            };
            assert!(target.is_scalar());
            SPLIT_REBUILD_BYTES_PROCESSED.with(|count| count.set(0));
            let split = target
                .map_representation_dimensions(|rep_kind, _| {
                    Atom::num(if !rep_kind.is_base() { 5 } else { 4 })
                })
                .unwrap();
            let bytes = SPLIT_REBUILD_BYTES_PROCESSED.with(|count| count.get());
            assert_eq!(split.rank(), 2);
            let slots = split.structure.logical_slots();
            assert!(slots.contains(&cof4_c.rep().slot(PartialIndex::Explicit(c_aind))));
            assert!(slots.contains(&dind5_c.rep().slot(PartialIndex::Explicit(c_aind))));
            let scalar_empty = Some(PartialStructure::from_logical_slots([]));
            match mode {
                TowerMode::Single => {
                    let split_view = split.expression().as_view();
                    let mapped_coeff = split_view
                        .children()
                        .find(
                            |f| matches!(f, AtomView::Fun(fun) if fun.get_symbol() == scalar_wrap),
                        )
                        .unwrap();
                    assert_tower_retention(&split, mapped_coeff, depth, scalar_empty);
                }
                TowerMode::DuplicateSameLeaf | TowerMode::DistinctEqualLengthLeaves => {
                    let AtomView::Add(sum) = split.expression().as_view() else {
                        panic!("expected two-summand split expression");
                    };
                    let terms = sum.iter().collect::<Vec<_>>();
                    assert_eq!(terms.len(), 2);
                    for term in terms {
                        let mapped_coeff = term
                            .children()
                            .find(|f| {
                                matches!(f, AtomView::Fun(fun) if fun.get_symbol() == scalar_wrap)
                            })
                            .unwrap();
                        assert_tower_retention(&split, mapped_coeff, depth, scalar_empty.clone());
                    }
                }
                TowerMode::HiddenMetadataWithVisibleDuplicate => {
                    let AtomView::Add(sum) = split.expression().as_view() else {
                        panic!("expected two-summand split expression");
                    };
                    let mut saw_hidden = false;
                    let mut saw_visible = false;
                    for term in sum.iter() {
                        for factor in term.children() {
                            if let AtomView::Fun(fun) = factor {
                                if fun.get_symbol() == spenso::network::tags::SPENSO_TAG.scalar {
                                    assert_tower_retention(
                                        &split,
                                        fun.iter().next().unwrap(),
                                        depth,
                                        scalar_empty.clone(),
                                    );
                                    saw_hidden = true;
                                } else if fun.get_symbol() == outer_visible_wrap {
                                    let AtomView::Fun(inner_outer) = fun.iter().next().unwrap()
                                    else {
                                        panic!("expected second outer_visible_wrap");
                                    };
                                    assert_tower_retention(
                                        &split,
                                        inner_outer.iter().next().unwrap(),
                                        depth,
                                        scalar_empty.clone(),
                                    );
                                    saw_visible = true;
                                }
                            }
                        }
                    }
                    assert!(saw_hidden && saw_visible);
                }
                TowerMode::HiddenMetadataWithDistinctVisibleLeaf => {
                    let AtomView::Add(sum) = split.expression().as_view() else {
                        panic!("expected two-summand split expression");
                    };
                    let mut saw_hidden = false;
                    let mut saw_visible_b = false;
                    for term in sum.iter() {
                        for factor in term.children() {
                            if let AtomView::Fun(fun) = factor {
                                if fun.get_symbol() == spenso::network::tags::SPENSO_TAG.scalar {
                                    assert_tower_retention(
                                        &split,
                                        fun.iter().next().unwrap(),
                                        depth,
                                        scalar_empty.clone(),
                                    );
                                    saw_hidden = true;
                                } else if fun.get_symbol() == outer_visible_wrap {
                                    assert_tower_retention(
                                        &split,
                                        fun.iter().next().unwrap(),
                                        depth,
                                        None,
                                    );
                                    saw_visible_b = true;
                                }
                            }
                        }
                    }
                    assert!(saw_hidden && saw_visible_b);
                }
            }
            bytes
        };
        for mode in [
            TowerMode::Single,
            TowerMode::DuplicateSameLeaf,
            TowerMode::DistinctEqualLengthLeaves,
            TowerMode::HiddenMetadataWithVisibleDuplicate,
            TowerMode::HiddenMetadataWithDistinctVisibleLeaf,
        ] {
            let retained_32 = measure_retained_scalar_rebuild_bytes(32, mode);
            let retained_256 = measure_retained_scalar_rebuild_bytes(256, mode);
            let wrapper_count = match mode {
                TowerMode::Single => 256,
                TowerMode::DuplicateSameLeaf
                | TowerMode::DistinctEqualLengthLeaves
                | TowerMode::HiddenMetadataWithVisibleDuplicate
                | TowerMode::HiddenMetadataWithDistinctVisibleLeaf => 2 * 256,
            };
            assert!(retained_32 > 0);
            assert!(
                retained_256 <= 10 * retained_32,
                "expected O(depth) bytes processed with retained scalar facts (mode={mode:?}: 32 -> {retained_32}, 256 -> {retained_256})",
            );
            assert!(
                retained_256 < 128 * wrapper_count,
                "expected linear byte budget with retained scalar facts at depth 256 (mode={mode:?}), got {retained_256}",
            );
        }

        // 2. `Alternatives(Product(L, L), z)` where `L` is a single flat leaf with `K = 32`
        // distinct `(1, 1, 1)` color-fundamental slots and `z` keeps `expr` in the decoded DAG:
        // scoping with 1 protected base use per slot must factor by slot in O(K) work nodes
        // rather than materializing 2^K conditioned K-slot leaves.
        let k = 32usize;
        let mut dual_slots = (0..k)
            .map(|idx| cof.slot::<AbstractIndex, _>(AbstractIndex::Normal(996_600 + idx)))
            .collect::<Vec<_>>();
        dual_slots.sort_by(ExplicitIndexOccurrences::compare);
        let z_slot = mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(996_800));
        let mut agg_entries = dual_slots
            .iter()
            .map(|&slot| (slot, true, 2 | (2 << 2)))
            .collect::<Vec<_>>();
        agg_entries.push((z_slot, false, 1));
        agg_entries.sort_by(|left, right| ExplicitIndexOccurrences::compare(&left.0, &right.0));

        let multi_dual_nodes = vec![
            WireOccurrenceNode::Leaf {
                indices: dual_slots.clone(),
                dummies: vec![false; k],
                orientations: vec![1 | (1 << 2); k],
            },
            WireOccurrenceNode::Product(vec![0, 0]),
            WireOccurrenceNode::Leaf {
                indices: vec![z_slot],
                dummies: vec![false],
                orientations: vec![1],
            },
            WireOccurrenceNode::Alternatives(vec![1, 2]),
        ];
        let decoded_multi_dual = encode_and_decode(
            &agg_entries.iter().map(|&(s, _, _)| s).collect::<Vec<_>>(),
            &agg_entries.iter().map(|&(_, d, _)| d).collect::<Vec<_>>(),
            &agg_entries.iter().map(|&(_, _, o)| o).collect::<Vec<_>>(),
            &multi_dual_nodes,
        );
        assert!(decoded_multi_dual.has_branch_expr());

        let ext_base_one = dual_slots
            .iter()
            .map(|&slot| (slot, 1usize))
            .collect::<HashMap<_, _>>();
        SCOPED_DUMMIES_WORK_NODES.with(|count| count.set(0));
        SCOPED_DUMMIES_LEAF_MAPS.with(|count| count.set(0));
        SCOPED_DUMMIES_GRAPH_PROBES.with(|count| count.set(0));
        let scoped_multi_dual = decoded_multi_dual.scoped_dummies(&ext_base_one, scope);
        scoped_multi_dual.validate().unwrap();
        let md_work_nodes = SCOPED_DUMMIES_WORK_NODES.with(|count| count.get());
        let md_leaf_maps = SCOPED_DUMMIES_LEAF_MAPS.with(|count| count.get());
        let md_graph_probes = SCOPED_DUMMIES_GRAPH_PROBES.with(|count| count.get());
        assert!(
            md_work_nodes < 20 * k,
            "expected O(K) work nodes for K={k} dual-ambiguous leaf slots, got {md_work_nodes}",
        );
        assert!(
            md_leaf_maps < 12 * k,
            "expected O(K) leaf maps for K={k} dual-ambiguous leaf slots, got {md_leaf_maps}",
        );
        assert!(
            md_graph_probes < 32 * k,
            "expected O(K log K) graph probes for K={k} dual-ambiguous leaf slots, got {md_graph_probes}",
        );
        for &slot in &dual_slots {
            let scoped_slot = cof.slot::<AbstractIndex, _>(slot.aind().scoped(scope));
            assert_eq!(scoped_multi_dual.count(slot), 1);
            assert_eq!(scoped_multi_dual.count(scoped_slot), 2);
        }
        let first_scoped_dual = cof
            .dual()
            .slot::<AbstractIndex, _>(dual_slots[0].aind().scoped(scope));
        let mut overflow_dual = scoped_multi_dual.clone();
        overflow_dual.add(first_scoped_dual, 1);
        assert!(matches!(
            overflow_dual.validate(),
            Err(TensorCompositionError::InvalidExplicitMultiplicity { occurrences: 3, .. })
        ));
        let md_bytes = bincode::encode_to_vec(&scoped_multi_dual, config::standard()).unwrap();
        let (md_rt, md_used): (ExplicitIndexOccurrences, _) =
            bincode::decode_from_slice_with_context(
                &md_bytes,
                config::standard(),
                StateMap::default(),
            )
            .unwrap();
        assert_eq!(md_used, md_bytes.len());
        assert!(md_rt.same_summary(&scoped_multi_dual));

        // 3. Distribution-exposed repeated product `Product(A, A)` where `A = Alternatives(L, z)`
        // (and `Product(A2, A2)` where `A2 = Alternatives(L * s1, L * s2)` with matching bounds):
        // distributed products must also group by slot rather than falling back to 2^K slicing.
        let dist_nodes = vec![
            WireOccurrenceNode::Leaf {
                indices: dual_slots.clone(),
                dummies: vec![false; k],
                orientations: vec![1 | (1 << 2); k],
            },
            WireOccurrenceNode::Leaf {
                indices: vec![z_slot],
                dummies: vec![false],
                orientations: vec![1],
            },
            WireOccurrenceNode::Alternatives(vec![0, 1]),
            WireOccurrenceNode::Product(vec![2, 2]),
        ];
        let mut dist_agg = dual_slots
            .iter()
            .map(|&slot| (slot, true, 2 | (2 << 2)))
            .collect::<Vec<_>>();
        dist_agg.push((z_slot, true, 2));
        dist_agg.sort_by(|left, right| ExplicitIndexOccurrences::compare(&left.0, &right.0));
        let decoded_dist = encode_and_decode(
            &dist_agg.iter().map(|&(s, _, _)| s).collect::<Vec<_>>(),
            &dist_agg.iter().map(|&(_, d, _)| d).collect::<Vec<_>>(),
            &dist_agg.iter().map(|&(_, _, o)| o).collect::<Vec<_>>(),
            &dist_nodes,
        );
        SCOPED_DUMMIES_WORK_NODES.with(|count| count.set(0));
        SCOPED_DUMMIES_LEAF_MAPS.with(|count| count.set(0));
        let scoped_dist = decoded_dist.scoped_dummies(&ext_base_one, scope);
        scoped_dist.validate().unwrap();
        let dist_work_nodes = SCOPED_DUMMIES_WORK_NODES.with(|count| count.get());
        let dist_leaf_maps = SCOPED_DUMMIES_LEAF_MAPS.with(|count| count.get());
        assert!(
            dist_work_nodes < 24 * k,
            "expected O(K) work nodes for distributed Product(Alternatives(L, z), Alternatives(L, z)) (K={k}), got {dist_work_nodes}",
        );
        assert!(
            dist_leaf_maps < 16 * k,
            "expected O(K) leaf maps for distributed Product(Alternatives(L, z), Alternatives(L, z)) (K={k}), got {dist_leaf_maps}",
        );
        for &slot in &dual_slots {
            let scoped_slot = cof.slot::<AbstractIndex, _>(slot.aind().scoped(scope));
            assert_eq!(scoped_dist.count(slot), 1);
            assert_eq!(scoped_dist.count(scoped_slot), 2);
        }

        let s1_slot = mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(996_801));
        let s2_slot = mink.slot::<AbstractIndex, _>(AbstractIndex::Normal(996_802));
        let mut l1_entries = dual_slots
            .iter()
            .map(|&slot| (slot, false, 1 | (1 << 2)))
            .collect::<Vec<_>>();
        l1_entries.push((s1_slot, false, 1));
        l1_entries.sort_by(|left, right| ExplicitIndexOccurrences::compare(&left.0, &right.0));
        let mut l2_entries = dual_slots
            .iter()
            .map(|&slot| (slot, false, 1 | (1 << 2)))
            .collect::<Vec<_>>();
        l2_entries.push((s2_slot, false, 1));
        l2_entries.sort_by(|left, right| ExplicitIndexOccurrences::compare(&left.0, &right.0));
        let same_bref_nodes = vec![
            WireOccurrenceNode::Leaf {
                indices: l1_entries.iter().map(|&(s, _, _)| s).collect(),
                dummies: l1_entries.iter().map(|&(_, d, _)| d).collect(),
                orientations: l1_entries.iter().map(|&(_, _, o)| o).collect(),
            },
            WireOccurrenceNode::Leaf {
                indices: l2_entries.iter().map(|&(s, _, _)| s).collect(),
                dummies: l2_entries.iter().map(|&(_, d, _)| d).collect(),
                orientations: l2_entries.iter().map(|&(_, _, o)| o).collect(),
            },
            WireOccurrenceNode::Alternatives(vec![0, 1]),
            WireOccurrenceNode::Product(vec![2, 2]),
        ];
        let mut same_bref_agg = dual_slots
            .iter()
            .map(|&slot| (slot, true, 2 | (2 << 2)))
            .collect::<Vec<_>>();
        same_bref_agg.push((s1_slot, true, 2));
        same_bref_agg.push((s2_slot, true, 2));
        same_bref_agg.sort_by(|left, right| ExplicitIndexOccurrences::compare(&left.0, &right.0));
        let decoded_same_bref = encode_and_decode(
            &same_bref_agg.iter().map(|&(s, _, _)| s).collect::<Vec<_>>(),
            &same_bref_agg.iter().map(|&(_, d, _)| d).collect::<Vec<_>>(),
            &same_bref_agg.iter().map(|&(_, _, o)| o).collect::<Vec<_>>(),
            &same_bref_nodes,
        );
        SCOPED_DUMMIES_WORK_NODES.with(|count| count.set(0));
        let scoped_same_bref = decoded_same_bref.scoped_dummies(&ext_base_one, scope);
        scoped_same_bref.validate().unwrap();
        let same_bref_work_nodes = SCOPED_DUMMIES_WORK_NODES.with(|count| count.get());
        assert!(
            same_bref_work_nodes < 36 * k,
            "expected O(K) work nodes for same-bounds Product(Alternatives(L1, L2), Alternatives(L1, L2)) (K={k}), got {same_bref_work_nodes}",
        );
    }
}
