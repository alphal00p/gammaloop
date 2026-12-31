//! Source notation for retained numerator payloads and their logical ports.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use feynkit_model::Model;
use idenso::tensor::SymbolicTensor;
use idenso::tensor::inference::{InterfaceInference, TensorInferenceError};
use idenso::{CookMode, CookSettings};
use serde::de::Error as DeserializeError;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::dimension::{DIMENSION_SYMBOLS, Dimension};
use spenso::structure::partial::{
    OpenPortId, PartialIndex, PartialSlot, PartialStructure, PartialStructureExt,
};
use spenso::structure::representation::LibraryRep;
use spenso::structure::slot::{AbsInd, IsAbstractSlot, ParseableAind, SlotMatch, SlotMatcher};
use spenso::structure::{Canonicalized, OrderedStructure, TensorStructure};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use crate::{DiagramError, FeynmanDiagram};

/// Optional source-artifact ports that cannot be recovered from the expression,
/// notably a computed zero's rank. Entries retain logical axis order; compact
/// representations denote distinct unresolved ports.
///
/// # Example
///
/// ```
/// use feynkit_graph::NumeratorInterface;
/// use symbolica::atom::Atom;
///
/// let ports = NumeratorInterface::parse(r#"["spenso::mink(4)"]"#)?;
/// let zero = NumeratorInterface::admit(Atom::Zero, Some(ports))?;
/// let (expression, interface) = NumeratorInterface::export(&zero);
/// let interface = interface.expect("zero syntax cannot carry its axis");
/// let restored = NumeratorInterface::admit(
///     expression, Some(NumeratorInterface::parse(&interface.to_json())?),
/// )?;
/// assert!(restored.same_value(&zero));
/// # Ok::<(), feynkit_graph::DiagramError>(())
/// ```
#[derive(Clone, Debug)]
pub struct NumeratorInterface(
    /// Source port declarations in logical order. `admit` validates them before
    /// they become the interface of a retained tensor.
    pub Vec<Atom>,
);

/// Decoded source-index labels collected once for repeated template transport;
/// see [`NumeratorInterface::source_labels`].
#[derive(Clone, Debug)]
pub struct NumeratorSourceLabels {
    labels: Vec<(AbstractIndex, Atom, bool)>,
    has_symbolic_dimension: bool,
}

impl NumeratorSourceLabels {
    /// Iterate each retained abstract index alongside its decoded source atom;
    /// see [`NumeratorInterface::source_labels`].
    pub fn iter(&self) -> impl Iterator<Item = (&AbstractIndex, &Atom)> {
        self.labels
            .iter()
            .map(|(index, decoded, _)| (index, decoded))
    }

    /// Whether any explicit slot in the source expression or logical interface
    /// carries a symbolic (non-concrete) representation dimension; see
    /// [`NumeratorInterface::source_labels`]. Produced transport does not remap
    /// representation dimensions or certify anonymous open ports, so callers
    /// whose translator can rewrite symbolic dimensions or that carry open
    /// ports fall back to [`NumeratorInterface::translate`].
    #[must_use]
    pub fn has_symbolic_dimension(&self) -> bool {
        self.has_symbolic_dimension
    }
}

struct SourceIndexMap {
    renaming: HashMap<AbstractIndex, AbstractIndex>,
    encoded: HashMap<Symbol, Atom>,
}

/// Keep the admission already performed during notation export available to the
/// checked graph serializer. Cached entries share their admitted carrier behind `Arc`.
#[derive(Clone, Debug)]
pub(crate) struct SourceNotation {
    pub(crate) expression: Atom,
    pub(crate) interface: Option<NumeratorInterface>,
    pub(crate) reconstructed: Option<Arc<SymbolicTensor<PartialStructure>>>,
}

/// Caller-owned memo for one batch of fragment exports. Aggregate numerators
/// must continue through `NumeratorInterface::export` directly.
///
/// ```
/// use feynkit_graph::{FeynmanDiagram, SourceNotationCache};
/// use feynkit_model::Model;
///
/// let row = FeynmanDiagram::from_dot(Model::qcd(), r#"digraph { a [num="1"]; }"#)?;
/// let mut cache = SourceNotationCache::default();
/// for diagram in [&row, &row] {
///     assert_eq!(diagram.to_json_with(&mut cache)?, diagram.to_json()?);
/// }
/// assert!(!cache.is_empty());
/// # Ok::<(), feynkit_graph::DiagramError>(())
/// ```
#[derive(Default)]
pub struct SourceNotationCache {
    strings: HashMap<Atom, String>,
    exports: HashMap<(Atom, Vec<PartialSlot>), SourceNotation>,
}

impl SourceNotationCache {
    /// Number of distinct certified fragment values retained. See [`SourceNotationCache`].
    #[must_use]
    pub fn len(&self) -> usize {
        self.exports.len()
    }

    /// Whether no certified fragment has been retained. See [`SourceNotationCache`].
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.exports.is_empty()
    }

    /// Export a fragment as canonical text and optional logical ports.
    pub fn export(
        &mut self,
        tensor: &SymbolicTensor<PartialStructure>,
    ) -> (String, Option<NumeratorInterface>) {
        let source = self.source(tensor);
        (self.fragment_text(source.expression), source.interface)
    }

    pub(crate) fn checked_fragment(
        &mut self,
        tensor: &SymbolicTensor<PartialStructure>,
    ) -> Result<SourceNotation, DiagramError> {
        let key = (
            tensor.expression().clone(),
            tensor.structure().logical_slots(),
        );
        let source = if let Some(cached) = self.exports.get_mut(&key) {
            cached.ensure_admitted()?;
            cached.clone()
        } else {
            let mut source = NumeratorInterface::source_notation(tensor);
            source.ensure_admitted()?;
            if InterfaceInference::admission_is_repeatable(source.expression.as_view())
                && Self::repeatable(tensor, source.interface.as_ref())
            {
                self.exports.insert(key, source.clone());
            }
            source
        };
        // The notation key does not capture the live collision history. Check it
        // on every call, including hits from a different live carrier.
        NumeratorInterface::check_source_history(
            tensor,
            source
                .reconstructed
                .as_deref()
                .expect("source admission completed"),
        )?;
        Ok(source)
    }

    fn source(&mut self, tensor: &SymbolicTensor<PartialStructure>) -> SourceNotation {
        let key = (
            tensor.expression().clone(),
            tensor.structure().logical_slots(),
        );
        if let Some(source) = self.exports.get(&key) {
            return source.clone();
        }
        let source = NumeratorInterface::source_notation(tensor);
        if InterfaceInference::admission_is_repeatable(source.expression.as_view())
            && Self::repeatable(tensor, source.interface.as_ref())
        {
            self.exports.insert(key, source.clone());
        }
        source
    }

    pub(crate) fn fragment_text(&mut self, expression: Atom) -> String {
        // Canonical printing can call user code even when two atoms compare equal.
        if InterfaceInference::admission_is_repeatable(expression.as_view()) {
            self.strings
                .entry(expression)
                .or_insert_with_key(Atom::to_canonical_string)
                .clone()
        } else {
            expression.to_canonical_string()
        }
    }

    fn repeatable(
        tensor: &SymbolicTensor<PartialStructure>,
        interface: Option<&NumeratorInterface>,
    ) -> bool {
        if !InterfaceInference::admission_is_repeatable(tensor.expression().as_view()) {
            return false;
        }
        // Check constructors *before* building a port. Named index heads and
        // representation heads may have callbacks even on a zero carrier.
        for slot in tensor.structure().logical_slots() {
            let head = slot.rep_name().symbol();
            if head.get_normalization_function().is_some() || head.get_evaluation_info().is_some() {
                return false;
            }
            let PartialIndex::Explicit(index) = slot.aind else {
                return false;
            };
            if !Self::repeatable_index(index) {
                return false;
            }
            let port = slot.rep().slot::<AbstractIndex, _>(index).to_atom();
            if !InterfaceInference::admission_is_repeatable(port.as_view()) {
                return false;
            }
        }
        interface.is_none_or(|ports| {
            ports
                .0
                .iter()
                .all(|port| InterfaceInference::admission_is_repeatable(port.as_view()))
        })
    }

    fn repeatable_index(mut index: AbstractIndex) -> bool {
        while let AbstractIndex::Scoped(scope) = index {
            index = scope.index();
        }
        match index {
            AbstractIndex::Named(name, _, _) => {
                let head = Symbol::from(name);
                head.get_normalization_function().is_none() && head.get_evaluation_info().is_none()
            }
            _ => InterfaceInference::admission_is_repeatable(index.to_atom().as_view()),
        }
    }
}

impl SourceNotation {
    fn ensure_admitted(&mut self) -> Result<(), DiagramError> {
        if self.reconstructed.is_none() {
            self.reconstructed = Some(Arc::new(NumeratorInterface::admit(
                self.expression.clone(),
                self.interface.clone(),
            )?));
        }
        Ok(())
    }
}
impl NumeratorInterface {
    /// Decode source port declarations from their JSON string-array representation.
    /// See the round trip in [`NumeratorInterface`].
    ///
    /// # Errors
    /// Returns a JSON or symbolic parse error for malformed declarations.
    pub fn parse(source: &str) -> Result<Self, DiagramError> {
        Self::from_ports(serde_json::from_str(source)?, "feynkit_graph", None, &[])
    }

    /// Parse port dimensions and labels in the same model as their numerator.
    ///
    /// ```
    /// use feynkit_graph::NumeratorInterface;
    /// use feynkit_model::Model;
    /// use symbolica::parse;
    /// let ports = NumeratorInterface::parse_with_model(r#"["mink(4,lam)"]"#, &Model::phi4())?;
    /// assert_eq!(ports.0, [parse!("spenso::mink(4,UFO::lam)")]);
    /// # Ok::<(), feynkit_graph::DiagramError>(())
    /// ```
    ///
    /// # Errors
    /// Returns a JSON or symbolic parse error for malformed declarations.
    pub fn parse_with_model(source: &str, model: &Model) -> Result<Self, DiagramError> {
        Self::from_ports(
            serde_json::from_str(source)?,
            "feynkit_graph",
            Some(model),
            &[],
        )
    }

    /// Parse port declarations in `default_namespace`, keeping bare scalar names
    /// in `local_scalars` local to that namespace instead of resolving them as
    /// model parameters.
    ///
    /// ```
    /// use feynkit_graph::NumeratorInterface;
    /// use feynkit_model::Model;
    /// use symbolica::parse;
    /// let ports = NumeratorInterface::parse_in_scope(
    ///     r#"["mink(4,source(0))", "mink(lam,1)"]"#,
    ///     "gammalooprs",
    ///     Some(&Model::phi4()),
    ///     &["lam"],
    /// )?;
    /// assert_eq!(
    ///     ports.0,
    ///     [
    ///         parse!("spenso::mink(4,gammalooprs::source(0))"),
    ///         parse!("spenso::mink(gammalooprs::lam,1)"),
    ///     ]
    /// );
    /// # Ok::<(), feynkit_graph::DiagramError>(())
    /// ```
    ///
    /// # Errors
    /// Returns a JSON or symbolic parse error for malformed declarations.
    pub fn parse_in_scope(
        source: &str,
        default_namespace: &str,
        model: Option<&Model>,
        local_scalars: &[&str],
    ) -> Result<Self, DiagramError> {
        Self::from_ports(
            serde_json::from_str(source)?,
            default_namespace,
            model,
            local_scalars,
        )
    }

    pub(crate) fn from_ports(
        ports: Vec<String>,
        default_namespace: &str,
        model: Option<&Model>,
        local_scalars: &[&str],
    ) -> Result<Self, DiagramError> {
        ports
            .into_iter()
            .map(|port| {
                FeynmanDiagram::parse_expression_in_scope(
                    default_namespace,
                    model,
                    local_scalars,
                    "numerator interface",
                    port,
                )
            })
            .collect::<Result<_, _>>()
            .map(Self)
    }

    pub(crate) fn canonical_port_strings(&self) -> Vec<String> {
        self.0.iter().map(AtomCore::to_canonical_string).collect()
    }

    /// Encode logical ports in canonical source notation; see [`NumeratorInterface`].
    #[must_use]
    pub fn to_json(&self) -> String {
        serde_json::to_string(self).expect("strings always serialize to JSON")
    }

    /// Admit authored source notation once, checking any declared logical ports.
    /// See [`NumeratorInterface`] for a zero with a retained axis.
    ///
    /// # Errors
    /// Returns the cooking, slot, or tensor-inference error when notation or
    /// declared ports are invalid or inconsistent with the expression.
    pub fn admit(
        expression: Atom,
        interface: Option<Self>,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let cook = |value: &Atom| {
            cooking
                .try_cook(value.as_view())
                .map_err(|error| DiagramError::TensorCooking {
                    operation: "admitting tensor source notation",
                    source: Box::new(error),
                })
        };
        let expression = cook(&expression)?;
        let Some(interface) = interface else {
            return Self::canonical_ports(SymbolicTensor::infer(expression)?);
        };
        let mut matcher = SlotMatcher::default();
        let ports = interface
            .0
            .into_iter()
            .map(|port| {
                let port = cook(&port)?;
                let invalid = |source| DiagramError::TensorSlot {
                    operation: "admitting tensor source interface",
                    source: Box::new(source),
                };
                if matcher.compact_representation(port.as_view()).is_some() {
                    Ok(matcher
                        .parse_representation::<LibraryRep>(port.as_view())
                        .map_err(invalid)?
                        .slot(PartialIndex::Open(OpenPortId(0))))
                } else {
                    let slot = matcher
                        .parse::<LibraryRep, AbstractIndex>(port.as_view())
                        .map_err(invalid)?;
                    Ok(slot.rep().slot(PartialIndex::Explicit(slot.aind)))
                }
            })
            .collect::<Result<Vec<_>, DiagramError>>()?;
        Ok(SymbolicTensor::from_declared_parts(
            expression,
            PartialStructure::from_logical_slots(ports),
        )?)
    }

    /// Whether `tensor` has a slot in a subspace, `slice(dimension, offset, length)`, of a
    /// representation that `selects` accepts, in the expression or in the ports of a zero.
    /// A slot inside a scalar function counts too, for example in `cas(2, coad(slice(8, 0, 2)))`
    /// or in a function of a hatted scalar product.
    ///
    /// ```
    /// use feynkit_graph::NumeratorInterface;
    /// use symbolica::parse;
    ///
    /// let hatted = parse!("spenso::g(spenso::mink(spenso::slice(8,4,2),1),spenso::mink(spenso::slice(8,4,2),2))");
    /// let hatted = NumeratorInterface::admit(hatted, None)?;
    /// assert!(NumeratorInterface::has_slice(&hatted, |_| true)?);
    /// # Ok::<(), feynkit_graph::DiagramError>(())
    /// ```
    ///
    /// # Errors
    /// Returns the inference error of a tensor with invalid slots.
    pub fn has_slice(
        tensor: &SymbolicTensor<PartialStructure>,
        selects: impl Fn(LibraryRep) -> bool,
    ) -> Result<bool, DiagramError> {
        // Only a zero can have a slot that its expression does not show.
        if !tensor.is_zero() && !tensor.expression().contains_symbol(DIMENSION_SYMBOLS.slice) {
            return Ok(false);
        }
        let mut found = false;
        tensor.map_representation_dimensions(|representation, dimension| {
            found |= selects(representation)
                && matches!(Dimension::try_from(dimension), Ok(Dimension::Slice(_)));
            dimension.to_owned()
        })?;
        Ok(found)
    }

    /// Order an inferred explicit interface by decoded source notation. Anonymous
    /// axes retain their positional meaning. The native permutation owner keeps
    /// index identities and collision history, including those hidden by zero.
    pub(crate) fn canonical_ports(
        tensor: SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let mut ports = Vec::new();
        for (position, slot) in tensor.structure().logical_slots().into_iter().enumerate() {
            let PartialIndex::Explicit(index) = slot.aind else {
                return Ok(tensor);
            };
            let port = slot.rep().slot::<AbstractIndex, _>(index).to_atom();
            ports.push((
                cooking.uncook(port.as_view()).to_canonical_string(),
                position,
            ));
        }
        if ports.is_sorted_by(|(left, _), (right, _)| left <= right) {
            return Ok(tensor);
        }
        ports.sort_by(|(left, _), (right, _)| left.cmp(right));
        Ok(tensor.permuted(
            &ports
                .into_iter()
                .map(|(_, position)| position)
                .collect::<Vec<_>>(),
        )?)
    }

    /// Export source notation with its authoritative logical ports.
    /// Every export includes the port declaration, including an empty scalar
    /// declaration, without re-admitting the already known tensor expression.
    /// This notation is not a native tensor archive: it does not encode
    /// contracted-index collision history. Diagram source serializers reject
    /// tensors whose history cannot be reconstructed from this notation.
    /// See the round trip in [`NumeratorInterface`].
    pub fn export<A>(
        tensor: &SymbolicTensor<Canonicalized<OrderedStructure<LibraryRep, A>>>,
    ) -> (Atom, Option<Self>)
    where
        A: AbsInd + Into<PartialIndex<AbstractIndex>>,
    {
        let source = Self::source_notation(tensor);
        (source.expression, source.interface)
    }

    fn source_notation<A>(
        tensor: &SymbolicTensor<Canonicalized<OrderedStructure<LibraryRep, A>>>,
    ) -> SourceNotation
    where
        A: AbsInd + Into<PartialIndex<AbstractIndex>>,
    {
        let canonical = tensor.structure().canonical().external_structure();
        let logical = tensor
            .structure()
            .layout()
            .canonical_to_logical(&canonical)
            .into_iter()
            .map(|slot| slot.rep().slot(slot.aind.into()))
            .collect::<Vec<_>>();
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let expression = cooking.uncook(tensor.expression().as_view());
        let ports = logical
            .into_iter()
            .map(|slot| {
                let port = match slot.aind {
                    PartialIndex::Explicit(index) => {
                        slot.rep().slot::<AbstractIndex, _>(index).to_atom()
                    }
                    PartialIndex::Open(_) => slot.rep().to_symbolic([]),
                };
                cooking.uncook(port.as_view())
            })
            .collect();
        SourceNotation {
            expression,
            interface: Some(Self(ports)),
            reconstructed: None,
        }
    }

    /// Check the source-artifact boundary without treating syntax or free ports
    /// as proof of the live carrier's contracted-index history. Trusted native
    /// tensor persistence has a separate, complete history format.
    #[cfg(test)]
    pub(crate) fn export_source(
        tensor: &SymbolicTensor<PartialStructure>,
    ) -> Result<(Atom, Option<Self>), DiagramError> {
        let source = Self::checked_source(tensor)?;
        Ok((source.expression, source.interface))
    }

    // Admit the value/interface summary without claiming it carries hidden history.
    // Derived graph export checks that history against the complete local product.
    pub(crate) fn admitted_source(
        tensor: &SymbolicTensor<PartialStructure>,
    ) -> Result<SourceNotation, DiagramError> {
        let mut source = Self::source_notation(tensor);
        source.ensure_admitted()?;
        Ok(source)
    }

    pub(crate) fn checked_source(
        tensor: &SymbolicTensor<PartialStructure>,
    ) -> Result<SourceNotation, DiagramError> {
        let source = Self::admitted_source(tensor)?;
        Self::check_source_history(
            tensor,
            source
                .reconstructed
                .as_deref()
                .expect("source admission completed"),
        )?;
        Ok(source)
    }

    pub(crate) fn check_source_history(
        tensor: &SymbolicTensor<PartialStructure>,
        restored: &SymbolicTensor<PartialStructure>,
    ) -> Result<(), DiagramError> {
        // Source notation decodes reversible aliases. Check that the live
        // explicit indices map injectively into the source index frame and
        // match the reconstructed tensor's live explicit indices.
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let mut renaming = HashMap::new();
        let mut targets = HashMap::new();
        for index in tensor.explicit_indices()? {
            let original = index.to_atom();
            let decoded = cooking.uncook(original.as_view());
            let source = match decoded.as_fun_view() {
                Some(function) => cooking.cook_function(function).map_err(|source| {
                    DiagramError::TensorCooking {
                        operation: "normalizing exported tensor index history",
                        source: Box::new(source),
                    }
                })?,
                None => decoded,
            };
            let target = AbstractIndex::try_from(source.as_view()).map_err(|source| {
                DiagramError::TensorIndex {
                    operation: "normalizing exported tensor index history",
                    source: Box::new(source),
                }
            })?;
            if let Some(&previous) = targets.get(&target)
                && previous != index
            {
                return Err(DiagramError::LossyTensorSourceHistory);
            }
            targets.insert(target, index);
            if target != index {
                renaming.insert(index, target);
            }
        }
        let target_set = targets.into_keys().collect::<HashSet<_>>();
        let restored_indices = restored.explicit_indices()?.collect::<HashSet<_>>();
        if target_set != restored_indices {
            return Err(DiagramError::LossyTensorSourceHistory);
        }
        if !renaming.is_empty() {
            let _ = tensor.with_renamed_indices(restored.expression().clone(), &renaming)?;
        }
        Ok(())
    }

    /// Transport source-owned labels while retaining the live tensor carrier.
    /// Native indices and individual reversible labels share one injective map,
    /// including indices carried only by a zero. The original expression is
    /// translated once; checked tensor parts retain the established port order.
    /// This includes declarations whose order happens to look canonical: the
    /// inference boundary, not transport, owns any canonicalization.
    /// See [`NumeratorInterface`] for constructing a zero with retained ports.
    ///
    /// # Errors
    /// Rejects noninjective mappings, invalid labels and callback results with
    /// an incompatible interface, and propagates translation failures.
    pub fn translate<E>(
        tensor: &SymbolicTensor<PartialStructure>,
        translate: impl Fn(&Atom) -> Result<Atom, E>,
    ) -> Result<SymbolicTensor<PartialStructure>, E>
    where
        E: From<DiagramError>,
    {
        let SourceIndexMap { renaming, encoded } = Self::translated_indices(tensor, &translate)?;
        let invalid = |message: String| {
            E::from(DiagramError::Invariant {
                operation: "transporting diagram indices",
                message,
            })
        };
        let original_slots = tensor.structure().logical_slots();
        let logical = original_slots
            .iter()
            .copied()
            .map(|mut slot| {
                if let PartialIndex::Explicit(index) = slot.aind {
                    slot.aind = PartialIndex::Explicit(renaming[&index]);
                }
                slot
            })
            .collect::<Vec<_>>();
        let expression = translate(tensor.expression())?;
        let expression = expression.replace_map(|node, _, output| {
            if let AtomView::Var(variable) = node
                && let Some(target) = encoded.get(&variable.get_symbol())
            {
                **output = target.clone();
            }
        });
        // Identity transport must retain the admitted carrier, including open
        // ports that indexed renaming cannot introduce. Check the entire retained
        // history map: a zero payload alone does not prove unchanged indices.
        if expression == *tensor.expression()
            && renaming.iter().all(|(source, target)| source == target)
        {
            return Ok(tensor.clone());
        }
        if !tensor.structure().open_positions().is_empty() && !expression.is_zero() {
            if logical == original_slots {
                return Ok(tensor
                    .with_checked_expression(expression)
                    .map_err(DiagramError::from)?);
            }
            if !InterfaceInference::normalization_is_intrinsic(tensor.expression().as_view()) {
                return Err(invalid(
                    "cannot certify unresolved port identities while transporting explicit indices through callbacks"
                        .into(),
                ));
            }
            let replacements = original_slots
                .iter()
                .zip(&logical)
                .enumerate()
                .filter_map(|(position, (source, target))| match target.aind {
                    PartialIndex::Explicit(index) if source.aind != target.aind => {
                        Some((position, index))
                    }
                    _ => None,
                })
                .collect();
            // The native positional rewrite certifies the mapped boundary.
            // Its checked-expression guard then protects anonymous occurrences
            // from changes to the remaining momentum and scalar heads.
            let boundary = tensor
                .reindex_interface_ports(&replacements)
                .map_err(DiagramError::from)?;
            return Ok(boundary
                .with_checked_expression(expression)
                .map_err(DiagramError::from)?);
        }
        // Check callback output before transferring authoritative index history.
        // Rebuilding declared parts here would discard identities hidden by zero.
        // Invalid boundaries must return typed errors in release and debug builds.
        SymbolicTensor::validate_interface(
            &expression,
            &PartialStructure::from_logical_slots(logical),
        )
        .map_err(DiagramError::from)?;
        Ok(tensor
            .with_renamed_indices(expression, &renaming)
            .map_err(DiagramError::from)?)
    }
    /// Bind known source-owner and scalar metadata constructors while transporting
    /// admitted regional facts. `node_map` runs bottom-up and must implement the
    /// same source-index mapping as `translate_index`; it must preserve tensor
    /// heads, dimensions, and slot roles. Unchecked user closures use [`Self::translate`].
    /// See [`NumeratorInterface`] for the retained zero/interface representation.
    ///
    /// # Errors
    /// Rejects noninjective owner mappings and propagates producer mapping errors.
    pub fn translate_produced<E>(
        tensor: &SymbolicTensor<PartialStructure>,
        translate_index: impl Fn(&Atom) -> Result<Atom, E>,
        node_map: impl for<'a> FnMut(AtomView<'a>) -> Result<Option<Atom>, E>,
    ) -> Result<SymbolicTensor<PartialStructure>, E>
    where
        E: From<DiagramError> + From<TensorInferenceError>,
    {
        let labels = Self::source_labels(tensor).map_err(E::from)?;
        Self::translate_produced_with_labels(tensor, &labels, translate_index, node_map)
    }

    /// Pre-collect decoded source labels once for a reusable admitted template;
    /// pass the result to [`Self::translate_produced_with_labels`].
    ///
    /// # Example
    ///
    /// ```
    /// use feynkit_graph::NumeratorInterface;
    /// use symbolica::atom::Atom;
    ///
    /// let scalar = NumeratorInterface::admit(Atom::num(3), None)?;
    /// let labels = NumeratorInterface::source_labels(&scalar)?;
    /// assert!(!labels.has_symbolic_dimension());
    /// assert_eq!(labels.iter().count(), 0);
    /// # Ok::<(), feynkit_graph::DiagramError>(())
    /// ```
    ///
    /// # Errors
    /// Returns an error if the tensor's explicit indices cannot be collected.
    pub fn source_labels(
        tensor: &SymbolicTensor<PartialStructure>,
    ) -> Result<NumeratorSourceLabels, DiagramError> {
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let mut indices = tensor.explicit_indices()?.collect::<HashSet<_>>();
        let mut slots = SlotMatcher::default();
        let mut has_symbolic_dimension = false;
        fn collect(
            value: &Atom,
            slots: &mut SlotMatcher,
            indices: &mut HashSet<AbstractIndex>,
            has_symbolic_dimension: &mut bool,
        ) -> Result<(), DiagramError> {
            let mut failure = None;
            value.visitor(&mut |node| {
                if let SlotMatch::Explicit(slot) = slots.classify(node) {
                    if !matches!(slot.dimension(), AtomView::Num(_)) {
                        *has_symbolic_dimension = true;
                    }
                    match AbstractIndex::try_from(slot.index()) {
                        Ok(index) => {
                            indices.insert(index);
                        }
                        Err(source) => {
                            failure = Some(DiagramError::TensorIndex {
                                operation: "collecting transported tensor indices",
                                source: Box::new(source),
                            })
                        }
                    }
                }
                if let AtomView::Var(variable) = node {
                    // Include scalar symbols too, so an encoded label cannot
                    // capture an existing coefficient or a scoped identity.
                    indices.insert(AbstractIndex::from(variable.get_symbol()));
                }
                failure.is_none()
            });
            failure.map_or(Ok(()), Err)
        }
        collect(
            tensor.expression(),
            &mut slots,
            &mut indices,
            &mut has_symbolic_dimension,
        )?;
        for slot in tensor.structure().logical_slots() {
            let concrete_dim = matches!(slot.rep().dim, Dimension::Concrete(_));
            if !concrete_dim {
                has_symbolic_dimension = true;
            }
            if let PartialIndex::Explicit(index) = slot.aind {
                if matches!(
                    index,
                    AbstractIndex::Symbol(_) | AbstractIndex::Normal(_) | AbstractIndex::Dummy(_)
                ) && concrete_dim
                {
                    indices.insert(index);
                } else {
                    collect(
                        &slot.rep().slot::<AbstractIndex, _>(index).to_atom(),
                        &mut slots,
                        &mut indices,
                        &mut has_symbolic_dimension,
                    )?;
                }
            }
        }
        let labels = indices
            .into_iter()
            .map(|index| {
                let original = index.to_atom();
                let decoded = cooking.uncook(original.as_view());
                let is_encoded = decoded != original;
                (index, decoded, is_encoded)
            })
            .collect();
        Ok(NumeratorSourceLabels {
            labels,
            has_symbolic_dimension,
        })
    }

    /// Transport a produced tensor using pre-collected [`NumeratorSourceLabels`];
    /// see [`Self::translate_produced`] and [`Self::source_labels`]. Produced
    /// transport preserves representation dimensions and requires explicit
    /// interfaces; fall back to [`Self::translate`] when symbolic dimensions
    /// may be rewritten or open ports are present.
    ///
    /// # Errors
    /// Rejects noninjective owner mappings and propagates producer mapping errors.
    pub fn translate_produced_with_labels<E>(
        tensor: &SymbolicTensor<PartialStructure>,
        labels: &NumeratorSourceLabels,
        translate_index: impl Fn(&Atom) -> Result<Atom, E>,
        mut node_map: impl for<'a> FnMut(AtomView<'a>) -> Result<Option<Atom>, E>,
    ) -> Result<SymbolicTensor<PartialStructure>, E>
    where
        E: From<DiagramError> + From<TensorInferenceError>,
    {
        let SourceIndexMap { renaming, encoded } =
            Self::translated_indices_from_labels(labels, &translate_index)?;
        tensor.map_produced_expression(&renaming, |node| {
            if let AtomView::Var(variable) = node
                && let Some(target) = encoded.get(&variable.get_symbol())
            {
                return Ok(Some(target.clone()));
            }
            node_map(node)
        })
    }

    fn translated_indices<E>(
        tensor: &SymbolicTensor<PartialStructure>,
        translate: &impl Fn(&Atom) -> Result<Atom, E>,
    ) -> Result<SourceIndexMap, E>
    where
        E: From<DiagramError>,
    {
        let labels = Self::source_labels(tensor).map_err(E::from)?;
        Self::translated_indices_from_labels(&labels, translate)
    }

    fn translated_indices_from_labels<E>(
        labels: &NumeratorSourceLabels,
        translate: &impl Fn(&Atom) -> Result<Atom, E>,
    ) -> Result<SourceIndexMap, E>
    where
        E: From<DiagramError>,
    {
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let invalid = |message: String| {
            E::from(DiagramError::Invariant {
                operation: "transporting diagram indices",
                message,
            })
        };
        let mut renaming = HashMap::with_capacity(labels.labels.len());
        let mut encoded = HashMap::<Symbol, Atom>::new();
        let mut targets = HashSet::with_capacity(labels.labels.len());
        for (index, decoded, is_encoded) in &labels.labels {
            let index = *index;
            let mut mapped = translate(decoded)?;
            let target = if mapped == *decoded {
                index
            } else {
                // Scopes are already native index structure. Re-encode only
                // their terminal label after decoding and mapping its owner.
                let mut scopes = Vec::new();
                while let Some(function) = mapped.as_fun_view()
                    && function.get_symbol() == AbstractIndex::scope_symbol()
                {
                    let arguments = function.iter().collect::<Vec<_>>();
                    let [AtomView::Var(scope), inner] = arguments.as_slice() else {
                        return Err(invalid(
                            "owner mapping produced an invalid index scope".into(),
                        ));
                    };
                    scopes.push(scope.get_symbol());
                    mapped = (*inner).to_owned();
                }
                let mapped = if let Some(function) = mapped.as_fun_view() {
                    cooking.cook_function(function).map_err(|source| {
                        DiagramError::TensorCooking {
                            operation: "encoding transported tensor indices",
                            source: Box::new(source),
                        }
                    })?
                } else {
                    mapped
                };
                scopes.into_iter().rev().fold(
                    AbstractIndex::try_from(mapped.as_view()).map_err(|source| {
                        DiagramError::TensorIndex {
                            operation: "parsing transported tensor indices",
                            source: Box::new(source),
                        }
                    })?,
                    |index, scope| index.scoped(scope),
                )
            };
            if !targets.insert(target) {
                return Err(invalid("index-owner transport must be injective".into()));
            }
            renaming.insert(index, target);
            if *is_encoded && target != index {
                // Native functions are mapped by the expression translator.
                // Encoded variables remain opaque until that pass has finished,
                // otherwise a newly native target would be transported twice.
                if let AbstractIndex::Symbol(symbol) = index {
                    encoded.insert(symbol.into(), target.to_atom());
                }
            }
        }
        Ok(SourceIndexMap { renaming, encoded })
    }
}

impl Serialize for NumeratorInterface {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        self.canonical_port_strings().serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for NumeratorInterface {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        Self::from_ports(
            Vec::<String>::deserialize(deserializer)?,
            "feynkit_graph",
            None,
            &[],
        )
        .map_err(DeserializeError::custom)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::symbols;
    use feynkit_kinematics::symbols as kinematics_symbols;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::abstract_index::AIND_SYMBOLS;
    use spenso::structure::representation::{Euclidean, Minkowski, RepName};
    use spenso::tensor_symbol;
    use std::sync::Arc;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use symbolica::atom::UserData;
    use symbolica::coefficient::{Coefficient, CoefficientView};
    use symbolica::domains::integer::Z;
    use symbolica::domains::rational::Q;
    use symbolica::function;
    use symbolica::id::Replacement;
    use symbolica::printer::PrintFragment;
    use symbolica::state::State;
    use symbolica::symbol;

    fn exact_export(tensor: &SymbolicTensor<PartialStructure>) -> String {
        let (expression, interface) = NumeratorInterface::export(tensor);
        serde_json::to_string(&(expression.to_canonical_string(), interface)).unwrap()
    }

    #[test]
    fn batch_export_matches_fresh_for_deep_scalar_metadata() {
        let mut value = Atom::one();
        for level in 0..32_768 {
            value = Atom::var(symbol!(
                format!("feynkit_graph::batch_export_depth_{level}"),
                data = UserData::Atom(value)
            ));
        }
        let tensor = NumeratorInterface::admit(value, None).unwrap();
        let (fresh, interface) = NumeratorInterface::export(&tensor);
        assert!(interface.is_some_and(|ports| ports.0.is_empty()));
        let expected = fresh.to_canonical_string();
        let mut cache = SourceNotationCache::default();
        for _ in 0..2 {
            let (cached, interface) = cache.export(&tensor);
            assert_eq!(cached, expected);
            assert!(interface.is_some_and(|ports| ports.0.is_empty()));
        }
        assert_eq!(cache.len(), 1);
    }

    #[test]
    fn batch_export_preserves_carriers_order_aliases_and_effects() {
        let head = tensor_symbol!("feynkit_graph::memo_matrix");
        let rep = Minkowski {}.new_rep(4);
        let port = |owner| rep.to_symbolic([function!(symbols::hedge_index(), owner)]);
        let source = function!(head, port(1), port(2));
        let mut cache = SourceNotationCache::default();
        for declarations in [None, Some(NumeratorInterface(vec![port(2), port(1)]))] {
            let tensor = NumeratorInterface::admit(source.clone(), declarations).unwrap();
            for tensor in [
                tensor.clone(),
                tensor.with_checked_expression(Atom::Zero).unwrap(),
            ] {
                let expected = exact_export(&tensor);
                let first = cache.export(&tensor);
                assert_eq!(serde_json::to_string(&first).unwrap(), expected);
                let retained = cache.len();
                assert!(retained > 0);
                let count = State::symbol_iter().count();
                assert_eq!(
                    serde_json::to_string(&cache.export(&tensor)).unwrap(),
                    expected
                );
                assert_eq!(cache.len(), retained);
                assert_eq!(State::symbol_iter().count(), count);
            }
        }
        assert_eq!(
            cache.len(),
            4,
            "zero and logical order are independent keys"
        );
        assert!(!InterfaceInference::admission_is_repeatable(
            function!(AIND_SYMBOLS.openind, 41, 0).as_view()
        ));
        assert!(!InterfaceInference::admission_is_repeatable(
            function!(AIND_SYMBOLS.aind, port(1), port(2)).as_view()
        ));
        let open = NumeratorInterface::admit(
            Atom::Zero,
            Some(NumeratorInterface(vec![rep.to_symbolic([])])),
        )
        .unwrap();
        let mut rejected = SourceNotationCache::default();
        assert_eq!(
            serde_json::to_string(&rejected.export(&open)).unwrap(),
            exact_export(&open)
        );
        assert!(rejected.is_empty());

        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let callback = tensor_symbol!(
            "feynkit_graph::memo_effect_witness",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let tensor = NumeratorInterface::admit(function!(callback, port(1)), None).unwrap();
        calls.store(0, Ordering::Relaxed);
        let expected = [exact_export(&tensor), exact_export(&tensor)];
        let fresh_calls = calls.swap(0, Ordering::Relaxed);
        let mut rejected = SourceNotationCache::default();
        for expected in expected {
            assert_eq!(
                serde_json::to_string(&rejected.export(&tensor)).unwrap(),
                expected
            );
        }
        assert!(fresh_calls > 0);
        assert_eq!(calls.load(Ordering::Relaxed), fresh_calls);
        assert!(rejected.is_empty());
    }

    #[test]
    fn batch_export_checks_encoded_and_hidden_port_callbacks() {
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let callback = symbol!(
            "feynkit_graph::memo_encoded_effect",
            norm = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
            }
        );
        let payload = function!(callback, 17);
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let encoded = cooking
            .cook_function(payload.as_fun_view().unwrap())
            .unwrap();
        let rep = Minkowski {}.new_rep(4);
        let head = tensor_symbol!("feynkit_graph::memo_encoded_vector");
        let tensor =
            NumeratorInterface::admit(function!(head, rep.to_symbolic([encoded.clone()])), None)
                .unwrap();
        for tensor in [
            tensor.clone(),
            tensor.with_checked_expression(Atom::Zero).unwrap(),
        ] {
            let mut cache = SourceNotationCache::default();
            calls.store(0, Ordering::Relaxed);
            let expected = [exact_export(&tensor), exact_export(&tensor)];
            let count = calls.swap(0, Ordering::Relaxed);
            for expected in expected {
                assert_eq!(
                    serde_json::to_string(&cache.export(&tensor)).unwrap(),
                    expected
                );
            }
            assert_eq!(calls.load(Ordering::Relaxed), count);
            assert!(
                cache.is_empty(),
                "encoded effects, including zero-only ports, decline"
            );
        }
        assert!(!InterfaceInference::admission_is_repeatable(
            encoded.as_view()
        ));
        let alias = function!(symbols::hedge_index(), 27);
        let tensor =
            NumeratorInterface::admit(function!(head, rep.to_symbolic([alias])), None).unwrap();
        let mut cache = SourceNotationCache::default();
        assert_eq!(
            serde_json::to_string(&cache.export(&tensor)).unwrap(),
            exact_export(&tensor)
        );
        assert_eq!(cache.len(), 1);
        assert_eq!(
            serde_json::to_string(&cache.export(&tensor)).unwrap(),
            exact_export(&tensor)
        );
    }

    #[test]
    fn batch_export_replays_index_diagnostics_even_when_the_probe_succeeds() {
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let printed_index = symbol!(
            "feynkit_graph::memo_index_diagnostic",
            tags = [SPENSO_TAG.index.clone()],
            print = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
                None::<PrintFragment>
            }
        );
        let rep = Minkowski {}.new_rep(4);
        let head = tensor_symbol!("feynkit_graph::memo_index_diagnostic_vector");
        let source = function!(head, rep.to_symbolic([function!(printed_index, 1, 2, 3)]));
        let tensor = NumeratorInterface::admit(source, None).unwrap();
        calls.store(0, Ordering::Relaxed);
        let expected = [exact_export(&tensor), exact_export(&tensor)];
        for _ in 0..2 {
            NumeratorInterface::checked_source(&tensor).unwrap();
        }
        let count = calls.swap(0, Ordering::Relaxed);
        assert!(count > 0);
        let mut cache = SourceNotationCache::default();
        for expected in expected {
            assert_eq!(
                serde_json::to_string(&cache.export(&tensor)).unwrap(),
                expected
            );
            cache.checked_fragment(&tensor).unwrap();
        }
        assert_eq!(calls.load(Ordering::Relaxed), count);
        assert!(cache.is_empty());
    }

    #[test]
    fn batch_export_replays_variable_printer_in_recovered_index() {
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let variable = symbol!(
            "feynkit_graph::memo_bad_index_variable",
            print = move |_, _| {
                observed.fetch_add(1, Ordering::Relaxed);
                None::<PrintFragment>
            }
        );
        let tagged = symbol!(
            "feynkit_graph::memo_bad_index_tagged",
            tags = [SPENSO_TAG.index.clone()]
        );
        let head = tensor_symbol!("feynkit_graph::memo_bad_index_vector");
        let rep = Minkowski {}.new_rep(4);
        let tensor = NumeratorInterface::admit(
            function!(
                head,
                rep.to_symbolic([function!(tagged, Atom::var(variable))])
            ),
            None,
        )
        .unwrap();
        calls.store(0, Ordering::Relaxed);
        let expected = [exact_export(&tensor), exact_export(&tensor)];
        for _ in 0..2 {
            NumeratorInterface::checked_source(&tensor).unwrap();
        }
        let fresh_calls = calls.swap(0, Ordering::Relaxed);
        assert!(fresh_calls > 0);
        let mut cache = SourceNotationCache::default();
        let actual = [
            serde_json::to_string(&cache.export(&tensor)).unwrap(),
            serde_json::to_string(&cache.export(&tensor)).unwrap(),
        ];
        cache.checked_fragment(&tensor).unwrap();
        cache.checked_fragment(&tensor).unwrap();
        assert_eq!(actual, expected);
        assert_eq!(calls.load(Ordering::Relaxed), fresh_calls);
        assert!(cache.is_empty());
    }

    #[test]
    fn batch_export_replays_stateful_polynomial_indeterminate_printer() {
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let printed = symbol!(
            "feynkit_graph::memo_poly_indeterminate",
            print = move |_, _| {
                let sequence = observed.fetch_add(1, Ordering::Relaxed);
                Some(PrintFragment::raw(format!("printed_{sequence}")))
            }
        );
        let polynomial = function!(printed, 1).to_rational_polynomial(&Q, &Z, None);
        let coefficient = Atom::num(Coefficient::RationalPolynomial(polynomial));
        assert!(matches!(coefficient.as_view(), AtomView::Num(number)
            if matches!(number.get_coeff_view(), CoefficientView::RationalPolynomial(_))));
        let outer = symbol!("feynkit_graph::memo_poly_outer");
        for expression in [coefficient.clone(), function!(outer, coefficient)] {
            let tensor = NumeratorInterface::admit(expression, None).unwrap();
            calls.store(0, Ordering::Relaxed);
            let expected = [exact_export(&tensor), exact_export(&tensor)];
            let fresh_calls = calls.swap(0, Ordering::Relaxed);
            assert!(fresh_calls >= 2);
            assert_ne!(
                expected[0], expected[1],
                "fresh exports observe printer state"
            );

            for strings_only in [false, true] {
                let mut cache = SourceNotationCache::default();
                let first = serde_json::to_string(&cache.export(&tensor)).unwrap();
                if strings_only {
                    // Force the second export through expression formatting.
                    cache.exports.clear();
                }
                let second = serde_json::to_string(&cache.export(&tensor)).unwrap();
                assert_eq!([first, second], expected, "strings_only={strings_only}");
                assert_eq!(calls.swap(0, Ordering::Relaxed), fresh_calls);
                assert!(cache.is_empty());
                assert!(cache.strings.is_empty());
            }
        }
    }

    #[test]
    fn batch_export_declines_failed_probe_and_reuses_reversible_aliases() {
        let head = tensor_symbol!("feynkit_graph::memo_alias_vector");
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let label_head = symbol!("feynkit_graph::memo_alias_label");
        let encode = |source: Atom| {
            cooking
                .cook_function(source.as_fun_view().unwrap())
                .unwrap()
        };
        let encoded = encode(function!(label_head, 19));
        let printable_alias = encode(function!(label_head, function!(symbols::hedge_index(), 19)));
        let rep = Minkowski {}.new_rep(4);
        for (label, expected_entries) in [(encoded.clone(), 1), (printable_alias, 0)] {
            let tensor = SymbolicTensor::infer(function!(head, rep.to_symbolic([label]))).unwrap();
            let mut cache = SourceNotationCache::default();
            for _ in 0..2 {
                assert_eq!(
                    serde_json::to_string(&cache.export(&tensor)).unwrap(),
                    exact_export(&tensor)
                );
                assert_eq!(cache.len(), expected_entries);
            }
        }
        // A cooked alias can be admitted as a symbolic dimension, but its source
        // notation is function-valued and therefore not a native slot dimension:
        // source_notation exports it without probing, while checked_fragment
        // rejects its re-admission without caching.
        let dimension = Minkowski {}.new_rep(encoded.get_symbol().unwrap());
        let tensor =
            SymbolicTensor::infer(function!(head, dimension.to_symbolic([Atom::num(7)]))).unwrap();
        assert!(InterfaceInference::admission_is_repeatable(
            tensor.expression().as_view()
        ));
        let mut cache = SourceNotationCache::default();
        for _ in 0..2 {
            assert_eq!(
                serde_json::to_string(&cache.export(&tensor)).unwrap(),
                exact_export(&tensor)
            );
            assert!(cache.checked_fragment(&tensor).is_err());
        }
    }

    #[test]
    fn composite_and_slice_dimensions_round_trip_natively() {
        let head = tensor_symbol!("feynkit_graph::native_dimension_tensor");
        let epsilon = Atom::var(symbol!("feynkit_graph::native_dimension_eps"));
        let nc = Atom::var(symbol!("feynkit_graph::native_dimension_nc"));
        let root = Dimension::from(symbol!("feynkit_graph::native_dimension_d"));
        let regulated = Dimension::try_from((Atom::num(4) - Atom::num(2) * epsilon).as_view());
        let adjoint = Dimension::try_from((nc.pow(2) - Atom::num(1)).as_view());
        let dimensions = [
            regulated.unwrap(),
            adjoint.unwrap(),
            root.slice(0, 4).unwrap(),
        ];
        assert!(matches!(
            dimensions,
            [Dimension::Expr(_), Dimension::Expr(_), Dimension::Slice(_)]
        ));
        let index = |owner: usize| function!(symbols::hedge_index(), owner);
        let source = function!(
            head,
            Minkowski {}.new_rep(dimensions[0]).to_symbolic([index(1)]),
            Euclidean {}.new_rep(dimensions[1]).to_symbolic([index(2)]),
            Minkowski {}.new_rep(dimensions[2]).to_symbolic([])
        );
        let tensor = NumeratorInterface::admit(source, None).unwrap();
        let sorted_dimensions = |tensor: &SymbolicTensor<PartialStructure>| {
            let mut dimensions = tensor
                .structure()
                .logical_slots()
                .iter()
                .map(|slot| slot.rep().dim)
                .collect::<Vec<_>>();
            dimensions.sort();
            dimensions
        };
        let mut expected = dimensions.to_vec();
        expected.sort();
        assert_eq!(sorted_dimensions(&tensor), expected);

        let (expression, interface) = NumeratorInterface::export(&tensor);
        assert!(!expression.to_canonical_string().contains("cooked"));
        for dimension in dimensions {
            assert!(expression.contains(dimension.to_symbolic().as_view()));
        }
        let readmitted = NumeratorInterface::admit(expression, interface).unwrap();
        assert_eq!(sorted_dimensions(&readmitted), expected);
        assert!(readmitted.same_value(&tensor));
    }

    #[test]
    fn inferred_ports_are_independent_of_symbol_registration_order() {
        let vector = |head, owner: usize| {
            let index = function!(symbols::hedge_index(), owner, 1);
            function!(head, Minkowski {}.new_rep(4).to_symbolic([index]))
        };
        let ports = |first, second| {
            NumeratorInterface::admit(vector(first, 1) * vector(second, 2), None)
                .unwrap()
                .structure()
                .logical_slots()
        };
        let a = tensor_symbol!("feynkit_graph::port_order_a");
        let b = tensor_symbol!("feynkit_graph::port_order_b");
        let d = tensor_symbol!("feynkit_graph::port_order_d");
        let c = tensor_symbol!("feynkit_graph::port_order_c");
        assert_eq!(ports(a, b), ports(c, d));
    }

    #[test]
    fn transport_preserves_canonical_declarations_and_inferred_axis_mapping() {
        let index = |owner: usize| function!(symbols::hedge_index(), owner, 1);
        let port = |owner| Minkowski {}.new_rep(4).to_symbolic([index(owner)]);
        let matrix = tensor_symbol!("feynkit_graph::transported_matrix");
        let source = function!(matrix, port(1), port(2));
        let declare = |owners: [usize; 2]| Some(NumeratorInterface(owners.map(port).to_vec()));
        let swap = |atom: &Atom| {
            Ok::<_, DiagramError>(atom.replace_multiple([
                Replacement::new(index(1).to_pattern(), index(2)),
                Replacement::new(index(2).to_pattern(), index(1)),
            ]))
        };
        for (interface, mapped_order) in [
            (None, [2, 1]),
            (declare([1, 2]), [2, 1]),
            (declare([2, 1]), [1, 2]),
        ] {
            let tensor = NumeratorInterface::admit(source.clone(), interface).unwrap();
            let mapped = NumeratorInterface::translate(&tensor, swap).unwrap();
            let expected =
                NumeratorInterface::admit(swap(&source).unwrap(), declare(mapped_order)).unwrap();
            assert!(mapped.same_value(&expected));
        }
    }

    #[test]
    fn canonical_inferred_layout_retains_zero_collision_history() {
        let [a, b, dummy] = [
            AbstractIndex::Named(symbols::hedge_index().into(), 2, 1),
            AbstractIndex::Named(symbols::hedge_index().into(), 1, 1),
            AbstractIndex::Named(symbols::vertex_index().into(), 7, 99),
        ];
        let port = |index: AbstractIndex| Minkowski {}.new_rep(4).to_symbolic([index.to_atom()]);
        let left = tensor_symbol!("feynkit_graph::canonical_history_left");
        let right = tensor_symbol!("feynkit_graph::canonical_history_right");
        let source = NumeratorInterface::admit(
            function!(left, port(a), port(dummy)) * function!(right, port(dummy), port(b)),
            None,
        )
        .unwrap()
        .permuted(&[1, 0])
        .unwrap();
        // Rewrite one established carrier to its exact algebraic zero. Adding
        // separate carriers would instead scope each summand's internal pairs.
        let zero = source
            .with_checked_expression(source.expression() - source.expression())
            .unwrap();
        let history = zero.explicit_indices().unwrap().collect::<HashSet<_>>();
        let ordered = NumeratorInterface::canonical_ports(zero).unwrap();
        assert!(ordered.is_zero());
        assert_eq!(ordered.rank(), 2);
        assert_eq!(
            ordered
                .structure()
                .logical_slots()
                .into_iter()
                .map(|slot| slot.aind)
                .collect::<Vec<_>>(),
            [b, a].map(PartialIndex::Explicit)
        );
        assert_eq!(
            ordered.explicit_indices().unwrap().collect::<HashSet<_>>(),
            history
        );
        // The zero keeps only its nominal ports: the closed pair died with the
        // payload, so a later use of its name is a new nominal port.
        assert_eq!(history, HashSet::from([a, b]));
        let slot = Minkowski {}
            .new_rep(4)
            .to_lib()
            .slot::<AbstractIndex, _>(dummy)
            .to_atom();
        let probe = SymbolicTensor::infer(function!(
            tensor_symbol!("feynkit_graph::canonical_history_probe"),
            slot
        ))
        .unwrap();
        let product = ordered.try_mul(&probe).unwrap();
        assert!(product.is_zero());
        assert_eq!(product.rank(), 3);
    }

    #[test]
    fn exports_always_carry_the_authoritative_logical_port_declaration() {
        let head = tensor_symbol!("feynkit_graph::export_declared_order");
        let left = Minkowski {}.new_rep(4).to_symbolic([Atom::num(71473)]);
        let right = Euclidean {}.new_rep(2).to_symbolic([Atom::num(71471)]);
        for expression in [Atom::one(), function!(head, &left, &right)] {
            let source = NumeratorInterface::admit(expression, None).unwrap();
            let (expression, metadata) = NumeratorInterface::export(&source);
            let metadata =
                metadata.expect("export carries the retained declaration, even for scalars");
            assert_eq!(metadata.0.len(), source.rank());
            let restored = NumeratorInterface::admit(expression, Some(metadata)).unwrap();
            assert!(restored.same_value(&source));
            assert_eq!(
                restored.structure().logical_slots(),
                source.structure().logical_slots()
            );
        }
    }

    #[test]
    fn source_codec_preserves_anonymous_axes_and_ranked_zero() {
        let matrix = tensor_symbol!("feynkit_graph::source_matrix");
        let input = function!(
            matrix,
            Minkowski {}.new_rep(4).to_symbolic([]),
            Euclidean {}.new_rep(2).to_symbolic([])
        );
        let source = NumeratorInterface::admit(input, None).unwrap();
        let zero = source.with_checked_expression(Atom::Zero).unwrap();
        let (expression, metadata) = NumeratorInterface::export(&zero);
        let metadata = metadata.expect("a ranked zero requires declared ports");
        let imported = NumeratorInterface::admit(
            expression,
            Some(NumeratorInterface::parse(&metadata.to_json()).unwrap()),
        )
        .unwrap();
        assert!(imported.same_value(&zero));
        assert_eq!(
            imported.structure().logical_slots(),
            source.structure().logical_slots()
        );
        assert!(NumeratorInterface::admit(Atom::one(), Some(metadata)).is_err());
    }

    #[test]
    fn native_label_permutations_retain_zero_ports_and_reject_collisions() {
        let matrix = tensor_symbol!("feynkit_graph::indexed_source_matrix");
        let indices = [1, 2].map(|owner| function!(symbols::hedge_index(), owner, 1));
        let input = function!(
            matrix,
            Minkowski {}.new_rep(4).to_symbolic([indices[0].clone()]),
            Euclidean {}.new_rep(2).to_symbolic([indices[1].clone()])
        );
        let source = NumeratorInterface::admit(input.clone(), None).unwrap();
        assert_eq!(source.expression(), &input);
        assert!(
            source
                .structure()
                .logical_slots()
                .iter()
                .all(|slot| matches!(slot.aind, PartialIndex::Explicit(AbstractIndex::Named(..))))
        );
        let translate = |atom: &Atom| -> Result<Atom, DiagramError> {
            Ok(atom.replace_multiple([
                Replacement::new(indices[0].to_pattern(), indices[1].clone()),
                Replacement::new(indices[1].to_pattern(), indices[0].clone()),
            ]))
        };
        let expected = NumeratorInterface::admit(translate(&input).unwrap(), None).unwrap();
        let mapped = NumeratorInterface::translate::<DiagramError>(&source, translate).unwrap();
        assert!(mapped.same_value(&expected));
        let zero = source.with_checked_expression(Atom::Zero).unwrap();
        let mapped_zero = NumeratorInterface::translate::<DiagramError>(&zero, translate).unwrap();
        assert!(mapped_zero.is_zero());
        assert_eq!(
            mapped_zero.structure().logical_slots(),
            expected.structure().logical_slots()
        );
        assert!(
            NumeratorInterface::translate::<DiagramError>(&source, |atom| Ok(atom
                .replace(indices[0].to_pattern())
                .with(indices[1].clone())))
            .is_err()
        );
    }

    #[test]
    fn native_owner_transport_preserves_scopes_and_declared_logical_order() {
        let head = tensor_symbol!("feynkit_graph::native_owner_transport");
        let scope = symbol!("feynkit_graph::source_scope");
        let rep = LibraryRep::from(Minkowski {}).new_rep(4);
        let source_indices = [
            AbstractIndex::Named(symbols::hedge_index().into(), 1, 0),
            AbstractIndex::Named(symbols::edge_index().into(), 2, 0).scoped(scope),
        ];
        let target_indices = [
            AbstractIndex::Named(symbols::hedge_index().into(), 7, 0),
            AbstractIndex::Named(symbols::edge_index().into(), 8, 0).scoped(scope),
        ];
        let expression = function!(
            head,
            rep.slot::<AbstractIndex, _>(source_indices[0]).to_atom(),
            rep.slot::<AbstractIndex, _>(source_indices[1]).to_atom()
        );
        let source = SymbolicTensor::from_declared_parts(
            expression,
            PartialStructure::from_logical_slots(
                source_indices
                    .into_iter()
                    .rev()
                    .map(|index| rep.slot(PartialIndex::Explicit(index))),
            ),
        )
        .unwrap();
        let translate = |atom: &Atom| -> Result<Atom, DiagramError> {
            Ok(atom.replace_multiple([
                Replacement::new(
                    source_indices[0].to_atom().to_pattern(),
                    target_indices[0].to_atom(),
                ),
                Replacement::new(
                    source_indices[1].to_atom().to_pattern(),
                    target_indices[1].to_atom(),
                ),
            ]))
        };
        for value in [
            source.clone(),
            source.with_checked_expression(Atom::Zero).unwrap(),
        ] {
            let expected = value
                .reindex_interface_ports(&HashMap::from([
                    (0, target_indices[1]),
                    (1, target_indices[0]),
                ]))
                .unwrap();
            let mapped = NumeratorInterface::translate::<DiagramError>(&value, translate).unwrap();
            assert!(mapped.same_value(&expected));
            assert_eq!(mapped.is_zero(), value.is_zero());
            assert_eq!(
                mapped.structure().logical_slots(),
                target_indices
                    .into_iter()
                    .rev()
                    .map(|index| rep.slot(PartialIndex::Explicit(index)))
                    .collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn identity_transport_preserves_open_ports_and_ranked_zero() {
        let rep = Minkowski {}.new_rep(4);
        let open = AbstractIndex::Open {
            owner: 801,
            axis: 0,
        };
        let head = tensor_symbol!("feynkit_graph::identity_open_ports");
        for port in [
            rep.to_symbolic([]),
            rep.slot::<AbstractIndex, _>(open).to_atom(),
            rep.slot::<AbstractIndex, _>(open.scoped(symbol!("identity_open_scope")))
                .to_atom(),
        ] {
            for (expression, interface) in [
                (Atom::Zero, Some(NumeratorInterface(vec![port.clone()]))),
                (function!(head, &port), None),
            ] {
                let source = NumeratorInterface::admit(expression, interface).unwrap();
                let mapped =
                    NumeratorInterface::translate::<DiagramError>(&source, |atom| Ok(atom.clone()))
                        .unwrap();
                assert!(mapped.same_value(&source));
                assert_eq!(
                    mapped.structure().logical_slots(),
                    source.structure().logical_slots()
                );
                assert_eq!(
                    mapped.explicit_indices().unwrap().collect::<HashSet<_>>(),
                    source.explicit_indices().unwrap().collect::<HashSet<_>>()
                );
            }
        }
    }

    #[test]
    fn scalar_transport_checks_hidden_indices_before_certifying_identity() {
        let rep = Minkowski {}.new_rep(4);
        let source_index = AbstractIndex::Named(symbols::hedge_index().into(), 1, 1);
        let target_index = AbstractIndex::Named(symbols::hedge_index().into(), 9, 1);
        let port = |index: AbstractIndex| rep.slot::<AbstractIndex, _>(index).to_atom();
        let left = tensor_symbol!("feynkit_graph::identity_history_left");
        let right = tensor_symbol!("feynkit_graph::identity_history_right");
        let pair = NumeratorInterface::admit(
            function!(left, port(source_index)) * function!(right, port(source_index)),
            None,
        )
        .unwrap();
        // Erased pairs carry no dead history, so both constant algebra results
        // and zeros have no remaining explicit indices and compose freely.
        for value in [Atom::num(4), Atom::Zero] {
            let source = pair.with_algebra_result(value.clone()).unwrap();
            assert!(source.is_scalar());
            let same =
                NumeratorInterface::translate::<DiagramError>(&source, |atom| Ok(atom.clone()))
                    .unwrap();
            let mapped = NumeratorInterface::translate::<DiagramError>(&source, |atom| {
                Ok(atom
                    .replace(source_index.to_atom().to_pattern())
                    .with(target_index.to_atom()))
            })
            .unwrap();
            for (result, index) in [(&same, source_index), (&mapped, target_index)] {
                assert_eq!(result.expression(), &value);
                assert!(result.is_scalar());
                assert_eq!(result.explicit_indices().unwrap().count(), 0);
                let probe = NumeratorInterface::admit(function!(left, port(index)), None).unwrap();
                let product = result.try_mul(&probe).unwrap();
                assert_eq!(product.is_zero(), value.is_zero());
                assert_eq!(product.rank(), 1);
            }
        }
    }

    #[test]
    fn native_transport_keeps_anonymous_and_interface_only_ports() {
        let rep = Minkowski {}.new_rep(4);
        let source_index = AbstractIndex::Named(symbols::hedge_index().into(), 1, 0);
        let target_index = AbstractIndex::Named(symbols::hedge_index().into(), 9, 0);
        let source = NumeratorInterface::admit(
            function!(
                tensor_symbol!("feynkit_graph::mixed_source_ports"),
                rep.to_symbolic([]),
                rep.slot::<AbstractIndex, _>(source_index).to_atom(),
                Euclidean {}.new_rep(2).to_symbolic([])
            ),
            None,
        )
        .unwrap();
        let translate = |atom: &Atom| -> Result<Atom, DiagramError> {
            Ok(atom
                .replace(source_index.to_atom().to_pattern())
                .with(target_index.to_atom()))
        };
        let mut expected = source.structure().logical_slots();
        expected[1].aind = PartialIndex::Explicit(target_index);
        for value in [
            source.clone(),
            source.with_checked_expression(Atom::Zero).unwrap(),
        ] {
            let mapped = NumeratorInterface::translate::<DiagramError>(&value, translate).unwrap();
            assert_eq!(mapped.structure().logical_slots(), expected);
            assert_eq!(mapped.structure().open_positions(), vec![0, 2]);
            assert_eq!(mapped.is_zero(), value.is_zero());
            if !mapped.is_zero() {
                assert_eq!(
                    mapped.expression(),
                    &translate(source.expression()).unwrap()
                );
            }
        }
    }

    #[test]
    fn anonymous_owner_transport_rejects_ambiguous_factor_reordering() {
        let rep = Minkowski {}.new_rep(4);
        let momentum = kinematics_symbols::momentum();
        let source_momenta = [0, 1].map(|owner| function!(momentum, owner, rep.to_symbolic([])));
        let target_momenta = [3, 2].map(|owner| function!(momentum, owner, rep.to_symbolic([])));
        let source =
            NumeratorInterface::admit(&source_momenta[0] * &source_momenta[1], None).unwrap();
        let translate = |atom: &Atom| -> Result<Atom, DiagramError> {
            Ok(atom.replace_multiple([
                Replacement::new(source_momenta[0].to_pattern(), target_momenta[0].clone()),
                Replacement::new(source_momenta[1].to_pattern(), target_momenta[1].clone()),
            ]))
        };
        let expression = translate(source.expression()).unwrap();
        assert!(source.with_checked_expression(expression).is_err());
        assert!(NumeratorInterface::translate::<DiagramError>(&source, translate).is_err());
    }

    #[test]
    fn source_export_preserves_reversible_index_histories() {
        let rep = Minkowski {}.new_rep(4);
        let source_index = function!(symbols::hedge_index(), 1, 2);
        let encoded = CookSettings::reversible()
            .cook_function(source_index.as_fun_view().unwrap())
            .unwrap();
        let encoded = AbstractIndex::try_from(encoded.as_view()).unwrap();
        let native = AbstractIndex::try_from(source_index.as_view()).unwrap();
        let scope = symbol!("feynkit_graph::source_export_alias_scope");
        for (encoded, native) in [
            (encoded, native),
            (encoded.scoped(scope), native.scoped(scope)),
        ] {
            let free = SymbolicTensor::infer(function!(
                kinematics_symbols::momentum(),
                0,
                rep.to_symbolic([encoded.to_atom()])
            ))
            .unwrap();
            // Compact dot notation erases the contracted index and exports cleanly.
            let compact = free.try_mul(&free).unwrap();
            let (compact_expr, compact_iface) =
                NumeratorInterface::export_source(&compact).unwrap();
            let compact_restored = NumeratorInterface::admit(compact_expr, compact_iface).unwrap();
            assert!(compact.same_value(&compact_restored));
            let contracted = SymbolicTensor::infer(free.expression() * free.expression()).unwrap();
            for tensor in [&free, &contracted] {
                let (expression, interface) = NumeratorInterface::export_source(tensor).unwrap();
                let restored = NumeratorInterface::admit(expression, interface).unwrap();
                let normalized = tensor
                    .with_renamed_indices(
                        restored.expression().clone(),
                        &HashMap::from([(encoded, native)]),
                    )
                    .unwrap();
                assert!(normalized.same_value(&restored));
                assert_eq!(
                    normalized
                        .explicit_indices()
                        .unwrap()
                        .collect::<HashSet<_>>(),
                    restored.explicit_indices().unwrap().collect::<HashSet<_>>()
                );
            }
            let (expression, interface) = NumeratorInterface::export_source(&contracted).unwrap();
            let restored = NumeratorInterface::admit(expression, interface).unwrap();
            let native_probe = NumeratorInterface::admit(
                function!(
                    kinematics_symbols::momentum(),
                    1,
                    rep.to_symbolic([native.to_atom()])
                ),
                None,
            )
            .unwrap();
            // The restored pair stays recorded: a third, free use of its name
            // is renamed apart instead of written beside it.
            for (pair, probe) in [(&contracted, &free), (&restored, &native_probe)] {
                let product = pair.try_mul(probe).unwrap();
                assert_eq!(product.rank(), probe.rank());
                assert!(SymbolicTensor::infer(product.expression().clone()).is_ok());
            }
            // Checked and algebraic constants carry no dead history and export cleanly.
            for expression in [Atom::Zero, Atom::one()] {
                let checked = contracted
                    .with_checked_expression(expression.clone())
                    .unwrap();
                let (exported, interface) = NumeratorInterface::export_source(&checked).unwrap();
                assert_eq!(exported, expression);
                let restored = NumeratorInterface::admit(exported, interface).unwrap();
                assert!(restored.same_value(&checked));
                assert_eq!(restored.explicit_indices().unwrap().count(), 0);
            }
            let algebra_one = contracted.with_algebra_result(Atom::one()).unwrap();
            let (exported, interface) = NumeratorInterface::export_source(&algebra_one).unwrap();
            assert_eq!(exported, Atom::one());
            let restored = NumeratorInterface::admit(exported, interface).unwrap();
            assert!(restored.same_value(&algebra_one));
            assert_eq!(restored.explicit_indices().unwrap().count(), 0);
            // Distinct live aliases may not collapse to one source identity.
            let collision = free.try_mul(&native_probe).unwrap();
            assert!(NumeratorInterface::export_source(&collision).is_err());
        }
    }

    #[test]
    fn derived_source_history_checks_aliases_across_local_factors() {
        let label = function!(symbols::hedge_index(), 37, 1);
        let encoded = CookSettings::reversible()
            .cook_function(label.as_fun_view().unwrap())
            .unwrap();
        let encoded = AbstractIndex::try_from(encoded.as_view()).unwrap();
        let native = AbstractIndex::try_from(label.as_view()).unwrap();
        let scope = symbol!("feynkit_graph::cross_factor_source_scope");
        for (encoded, native) in [
            (encoded, native),
            (encoded.scoped(scope), native.scoped(scope)),
        ] {
            for different_keys in [false, true] {
                let first = SymbolicTensor::infer(function!(
                    tensor_symbol!("feynkit_graph::alias_local_a"),
                    Minkowski {}.new_rep(4).to_symbolic([encoded.to_atom()])
                ))
                .unwrap();
                let port = if different_keys {
                    Euclidean {}.new_rep(2).to_symbolic([native.to_atom()])
                } else {
                    Minkowski {}.new_rep(4).to_symbolic([native.to_atom()])
                };
                let second = SymbolicTensor::infer(function!(
                    tensor_symbol!("feynkit_graph::alias_local_b"),
                    port
                ))
                .unwrap();
                for zero in [false, true] {
                    let first = if zero {
                        first.with_checked_expression(Atom::Zero).unwrap()
                    } else {
                        first.clone()
                    };
                    let sources = [&first, &second]
                        .map(|factor| NumeratorInterface::checked_source(factor).unwrap());
                    let original = FeynmanDiagram::compose_fragments([&first, &second]).unwrap();
                    let restored = FeynmanDiagram::compose_fragments(
                        sources
                            .iter()
                            .map(|source| source.reconstructed.as_deref().unwrap()),
                    )
                    .unwrap();
                    assert!(
                        NumeratorInterface::check_source_history(&original, &restored).is_err(),
                        "zero={zero}, different_keys={different_keys}"
                    );
                    if zero {
                        assert!(original.is_zero() && restored.is_zero());
                    }
                }
            }
        }
    }

    #[test]
    fn reversible_labels_remain_supported_and_can_transport_to_native_indices() {
        let head = tensor_symbol!("feynkit_graph::encoded_source_ports");
        let rep = Minkowski {}.new_rep(4);
        let source_index = function!(symbols::hedge_index(), 1);
        let target_index = function!(symbols::hedge_index(), 9);
        let opaque = symbol!("feynkit_graph::opaque_source_label");
        let translate = |atom: &Atom| -> Result<Atom, DiagramError> {
            Ok(atom
                .replace(source_index.to_pattern())
                .with(target_index.clone()))
        };
        for (label, encoding) in [
            (
                function!(opaque, &source_index),
                CookSettings::indices().with_mode(CookMode::ReversibleEncoding),
            ),
            (source_index.clone(), CookSettings::reversible()),
        ] {
            let encoded = encoding
                .cook_function(label.as_fun_view().unwrap())
                .unwrap();
            assert!(encoded.get_symbol().is_some());
            let source =
                SymbolicTensor::infer(function!(head, rep.to_symbolic([encoded]))).unwrap();
            let expected = NumeratorInterface::admit(
                function!(head, rep.to_symbolic([translate(&label).unwrap()])),
                None,
            )
            .unwrap();
            for value in [
                source.clone(),
                source.with_checked_expression(Atom::Zero).unwrap(),
            ] {
                let mapped =
                    NumeratorInterface::translate::<DiagramError>(&value, translate).unwrap();
                assert_eq!(
                    mapped.structure().logical_slots(),
                    expected.structure().logical_slots()
                );
                if !value.is_zero() {
                    assert!(mapped.same_value(&expected));
                } else {
                    assert!(mapped.is_zero());
                }
            }
            let slot = expected.structure().logical_slots()[0];
            assert_eq!(
                matches!(slot.aind, PartialIndex::Explicit(AbstractIndex::Named(..))),
                label == source_index
            );
        }
    }

    #[test]
    fn scoped_encoded_labels_transport_their_inner_owner_and_zero_ports() {
        let rep = Minkowski {}.new_rep(4);
        let head = tensor_symbol!("feynkit_graph::scoped_encoded_transport");
        let scope = symbol!("feynkit_graph::encoded_transport_scope");
        let original = function!(
            symbol!("feynkit_graph::scoped_opaque_label"),
            function!(symbols::hedge_index(), 1)
        );
        let translated = original
            .replace(function!(symbols::hedge_index(), 1).to_pattern())
            .with(function!(symbols::hedge_index(), 9));
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let encoded = cooking
            .cook_function(original.as_fun_view().unwrap())
            .unwrap();
        let target = cooking
            .cook_function(translated.as_fun_view().unwrap())
            .unwrap();
        let target = AbstractIndex::try_from(target.as_view())
            .unwrap()
            .scoped(scope);
        let scoped = AbstractIndex::try_from(encoded.as_view())
            .unwrap()
            .scoped(scope);
        let legacy = CookSettings::reversible()
            .cook_function(
                function!(AbstractIndex::scope_symbol(), Atom::var(scope), original)
                    .as_fun_view()
                    .unwrap(),
            )
            .unwrap();
        for source_index in [scoped.to_atom(), legacy] {
            let source =
                SymbolicTensor::infer(function!(head, rep.to_symbolic([source_index]))).unwrap();
            for value in [
                source.clone(),
                source.with_checked_expression(Atom::Zero).unwrap(),
            ] {
                let expected = value
                    .reindex_interface_ports(&HashMap::from([(0, target)]))
                    .unwrap();
                let mapped = NumeratorInterface::translate::<DiagramError>(&value, |atom| {
                    Ok(atom
                        .replace(function!(symbols::hedge_index(), 1).to_pattern())
                        .with(function!(symbols::hedge_index(), 9)))
                })
                .unwrap();
                assert!(mapped.same_value(&expected));
                assert_eq!(
                    mapped.structure().logical_slots(),
                    expected.structure().logical_slots()
                );
            }
        }
    }

    #[test]
    fn native_and_encoded_indices_cannot_capture_each_other() {
        let head = tensor_symbol!("feynkit_graph::mixed_identity_collision");
        let rep = Minkowski {}.new_rep(4);
        let native = function!(symbols::edge_index(), 2);
        let opaque = function!(symbol!("feynkit_graph::collision_label"), 7);
        let source = NumeratorInterface::admit(
            function!(
                head,
                rep.to_symbolic([native.clone()]),
                rep.to_symbolic([opaque.clone()])
            ),
            None,
        )
        .unwrap();
        for value in [
            source.clone(),
            source.with_checked_expression(Atom::Zero).unwrap(),
        ] {
            for (from, to) in [(&native, &opaque), (&opaque, &native)] {
                assert!(
                    NumeratorInterface::translate::<DiagramError>(&value, |atom| {
                        Ok(atom.replace(from.to_pattern()).with(to.clone()))
                    })
                    .is_err()
                );
            }
        }
    }

    #[test]
    fn native_transport_keeps_internal_contractions_and_rejects_capture() {
        let rep = Minkowski {}.new_rep(4);
        let [dummy, external, new_dummy, new_external] =
            [1, 2, 7, 8].map(|owner| function!(symbols::hedge_index(), owner));
        let left = tensor_symbol!("feynkit_graph::contracted_left");
        let right = tensor_symbol!("feynkit_graph::contracted_right");
        let input = function!(left, rep.to_symbolic([dummy.clone()]))
            * function!(
                right,
                rep.to_symbolic([dummy.clone()]),
                rep.to_symbolic([external.clone()])
            );
        let source = NumeratorInterface::admit(input.clone(), None).unwrap();
        assert_eq!(source.rank(), 1);
        let translate = |atom: &Atom| -> Result<Atom, DiagramError> {
            Ok(atom.replace_multiple([
                Replacement::new(dummy.to_pattern(), new_dummy.clone()),
                Replacement::new(external.to_pattern(), new_external.clone()),
            ]))
        };
        let expected = NumeratorInterface::admit(translate(&input).unwrap(), None).unwrap();
        let mapped = NumeratorInterface::translate::<DiagramError>(&source, translate).unwrap();
        assert!(mapped.same_value(&expected));
        assert_eq!(mapped.rank(), 1);
        assert!(mapped.expression().contains(&new_dummy));
        assert!(!mapped.expression().contains(&dummy));
        assert!(
            NumeratorInterface::translate::<DiagramError>(&source, |atom| {
                Ok(atom.replace(dummy.to_pattern()).with(external.clone()))
            })
            .is_err()
        );
    }

    #[test]
    fn native_transport_checks_callback_port_loss_without_replaying_normalization() {
        let source_index = function!(symbols::edge_index(), 1);
        let target_index = function!(symbols::edge_index(), 2);
        let rep = Minkowski {}.new_rep(4);
        let target = rep.to_symbolic([target_index.clone()]);
        let calls = Arc::new(AtomicUsize::new(0));
        let observed = Arc::clone(&calls);
        let head = tensor_symbol!(
            "feynkit_graph::transport_callback_port_loss",
            norm = move |node, output| {
                observed.fetch_add(1, Ordering::Relaxed);
                if let AtomView::Fun(function) = node
                    && function.iter().any(|argument| argument == target.as_view())
                {
                    **output = Atom::one();
                }
            }
        );
        let source = NumeratorInterface::admit(
            function!(head, rep.to_symbolic([source_index.clone()])),
            None,
        )
        .unwrap();
        calls.store(0, Ordering::Relaxed);
        assert!(
            NumeratorInterface::translate::<DiagramError>(&source, |atom| {
                Ok(atom
                    .replace(source_index.to_pattern())
                    .with(target_index.clone()))
            })
            .is_err()
        );
        assert_eq!(calls.load(Ordering::Relaxed), 1);
    }
}
