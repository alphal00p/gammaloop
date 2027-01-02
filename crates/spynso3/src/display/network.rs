//! Native SVG network drawing with direct MathML node and port labels.
use crate::display;
use crate::display::{DisplaySettings, metadata};
use crate::metadata::SpensoRepresentationName;
use crate::network::SpensoNet;
use crate::network::execution::ExecutionStatus;
use idenso::display::{IndexAliases, TensorDisplayMode, TensorDisplaySettings, TensorNotation};
use idenso::{CookMode, CookSettings};
use linnest::svg::{
    Dash, Details, EdgeDrawing, HALF_EDGE_INK, LabelSource, NodeDrawing, Scene, Stroke,
};
use linnest::{TypstEdgeSpec, TypstEndpointSpec, TypstGraphSpec, TypstNodeSpec};
use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{Flow, Hedge, HedgePair, HedgeVec, Orientation};
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph};
use linnet_render_py::PyErrExt;
use linnet_render_py::{PyDiagramView, PyRenderSettings};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::types::{PyAnyMethods, PyDictMethods, PyListMethods};
use pyo3::types::{PyDict, PyList};
use pyo3::{Bound, PyResult, Python};
use serde_json::{Value, json};
use spenso::network::graph::{NetworkEdge, NetworkGraph, NetworkLeaf, NetworkNode, NetworkOp};
use spenso::network::library::symbolic::ExplicitKey;
use spenso::network::parsing::ShadowedStructure;
use spenso::network::store::TensorScalarStore;
use spenso::structure::HasName;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialIndex;
use spenso::structure::representation::{LibraryRep, LibrarySlot, RepName, Representation};
use spenso::structure::slot::IsAbstractSlot;
use spenso::tensors::complex::RealOrComplexTensor;
use spenso::tensors::data::DataTensor;
use spenso::tensors::parametric::MixedTensor;
use std::collections::{BTreeMap, HashSet};
use std::fmt::{Display, Formatter, Result as FmtResult};
use std::iter;
use symbolica::atom::{Atom, FunctionBuilder, Symbol};
use symbolica::printer::RenderExt;

/// Longest MathML of a label inside the graph drawing.
const MAX_LABEL_BYTES: usize = 4096;
/// Longest expression in a row of a compact inspector card, in characters.
const MAX_ROW_CHARS: usize = 48;

/// [`HALF_EDGE_INK`] in dark themes, as in Feynman diagrams.
const HALF_EDGE_DARK_INK: &str = "#cbb8d9";
/// The distance between sibling nodes of a network drawing.
const SIBLING_DISTANCE: f64 = 0.35;
/// [`SIBLING_DISTANCE`] of a drawing with half-edge labels, which leaves room
/// for the labels between the nodes.
const LABELLED_SIBLING_DISTANCE: f64 = 1.0;

/// What a network graph drawing shows. The default is the standard view.
#[derive(Clone, Default)]
pub(crate) struct NetworkDisplay {
    /// Notation of every node and port label, and of the index that inspecting a
    /// half-edge shows.
    settings: DisplaySettings,
    /// Label every half-edge with its ID `h_k`.
    show_half_edge_index: bool,
}

impl NetworkDisplay {
    /// The display that the arguments of a rendering method select. Omitted
    /// `settings` are the defaults.
    ///
    /// # Errors
    ///
    /// Returns a `ValueError` for a setting outside its documented values.
    pub(crate) fn new(
        settings: Option<&DisplaySettings>,
        show_half_edge_index: bool,
    ) -> PyResult<Self> {
        let settings = settings.cloned().unwrap_or_default();
        settings
            .as_core()
            .validate()
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(Self {
            settings,
            show_half_edge_index,
        })
    }
}

/// The notation shared by every label of one network drawing.
struct NetworkNotation<'a> {
    settings: &'a TensorDisplaySettings,
    aliases: IndexAliases,
}

impl<'a> NetworkNotation<'a> {
    /// Label the indices of `ports` first, then those that only occur in `atoms`,
    /// so that nodes and ports show one label per index and the ports of a
    /// network never depend on the expressions stored in it.
    fn new<'b>(
        settings: &'a TensorDisplaySettings,
        ports: impl IntoIterator<Item = Atom>,
        atoms: impl IntoIterator<Item = &'b Atom>,
    ) -> Self {
        let (mut seen, mut slots, mut extra) = (HashSet::new(), Vec::new(), Vec::new());
        for port in ports {
            IndexAliases::collect_slots(port.as_view(), &mut seen, &mut slots);
        }
        for atom in atoms {
            IndexAliases::collect_slots(atom.as_view(), &mut seen, &mut extra);
        }
        Self {
            settings,
            aliases: IndexAliases::for_slots_with_base(slots, extra, &settings.index_style),
        }
    }

    /// The notation of the indices in `network`.
    fn of(network: &SpensoNet, settings: &'a TensorDisplaySettings) -> Self {
        let graph = &network.network.graph.graph;
        let store = &network.network.store;
        let mut ports = Vec::new();
        let mut bound = Vec::new();
        let mut atoms = Vec::new();
        for (_, _, edge) in graph.iter_edges() {
            match edge.data {
                NetworkEdge::Head => {}
                NetworkEdge::Slot(slot) => ports.push(slot.to_atom()),
                NetworkEdge::BoundPort { slot, value } => {
                    bound.push(slot.to_atom());
                    atoms.push(store.get_scalar_ref(*value));
                }
            }
        }
        let mut arguments = Vec::new();
        for (_, _, node) in graph.iter_nodes() {
            match node {
                NetworkNode::Leaf(NetworkLeaf::LibraryKey { key, .. }) => {
                    arguments.extend(key.canonical().args().unwrap_or_default());
                }
                NetworkNode::Leaf(NetworkLeaf::LocalTensor(index)) => {
                    arguments.extend(store.get_tensor(*index).args().unwrap_or_default());
                }
                NetworkNode::Leaf(NetworkLeaf::ScaledTensor(term)) => {
                    arguments.extend(store.get_tensor(term.tensor).args().unwrap_or_default());
                }
                NetworkNode::Leaf(NetworkLeaf::Scalar(scalar)) => {
                    atoms.push(store.get_scalar_ref(*scalar));
                }
                NetworkNode::Leaf(NetworkLeaf::TensorSum(_) | NetworkLeaf::ScaledTensorSum(_))
                | NetworkNode::Op(_) => {}
            }
        }
        // A filled port takes a label that the free and contracted ports leave.
        Self::new(settings, ports, bound.iter().chain(&arguments).chain(atoms))
    }

    /// `atom` in a text syntax.
    fn text(&self, atom: &Atom, mode: TensorDisplayMode) -> String {
        TensorNotation::new(atom.as_view(), &self.aliases)
            .format(&self.settings.render_options(mode))
    }

    /// The label in the middle of the edge that stores `slot`: its index, with its
    /// representation, dimension and duality when
    /// [`TensorDisplaySettings::show_dimensions`] is set.
    fn port(&self, slot: LibrarySlot<AbstractIndex>) -> LabelSource {
        if self.settings.show_dimensions {
            let atom = slot.to_atom();
            let mathml = self
                .aliases
                .slot_mathml(&atom, self.settings)
                .ok()
                .filter(|mathml| mathml.len() <= MAX_LABEL_BYTES);
            return LabelSource {
                mathml: mathml.unwrap_or_else(|| {
                    LabelSource::text(&self.aliases.slot_plain(&atom, self.settings)).mathml
                }),
                typst: Some(format!(
                    "${}$",
                    self.aliases.slot_typst(&atom, self.settings)
                )),
            };
        }
        let slot = slot.rep().slot(PartialIndex::Explicit(slot.aind()));
        let (index, display) = self.aliases.port_display(slot);
        let mathml = match display {
            Some(display) => display
                .to_mathml()
                .unwrap_or_else(|| LabelSource::text(&display.to_native_string()).mathml),
            None => {
                let mut label = NetworkLabel::new("slot", "Tensor port", "");
                label.atom(&index, self);
                label.source.mathml
            }
        };
        LabelSource {
            mathml,
            typst: Some(format!(
                "${}$",
                self.aliases.port_typst(slot, self.settings)
            )),
        }
    }
}

/// Where a slot half-edge attaches to its node.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SlotPlace {
    /// The position among the slots of a tensor as it was written.
    Position(u8),
    /// The axis of a computed result, which has no written slots.
    Axis(u8),
    /// The slot through which an operator reads an operand.
    Input,
    /// The slot of the result of an operator.
    Output,
}

impl Display for SlotPlace {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            Self::Position(position) => write!(f, "slot {position}"),
            Self::Axis(axis) => write!(f, "axis {axis}"),
            Self::Input => f.write_str("input"),
            Self::Output => f.write_str("output"),
        }
    }
}

/// The half-edges of a network graph with the slot each of them owns.
struct NetworkHalfEdges<'a> {
    graph: &'a NetworkGraph<ExplicitKey<AbstractIndex>, Symbol>,
    slots: HedgeVec<Option<LibrarySlot<AbstractIndex>>>,
    /// The slots through which operators read their operands.
    inputs: SuBitGraph,
}

impl<'a> NetworkHalfEdges<'a> {
    fn new(graph: &'a NetworkGraph<ExplicitKey<AbstractIndex>, Symbol>) -> Self {
        Self {
            graph,
            slots: graph.hedge_slots(),
            inputs: graph.slot_inputs(),
        }
    }

    fn place(&self, hedge: Hedge) -> SlotPlace {
        let graph = &self.graph.graph;
        match &graph[graph.node_id(hedge)] {
            NetworkNode::Leaf(_) => self.graph.logical_slot_order[hedge.0].map_or(
                SlotPlace::Axis(self.graph.slot_order[hedge.0]),
                SlotPlace::Position,
            ),
            NetworkNode::Op(_) if self.inputs.includes(&hedge) => SlotPlace::Input,
            NetworkNode::Op(_) => SlotPlace::Output,
        }
    }

    /// The unfilled slots of `node` with their places, those of a tensor in the
    /// order of its positions.
    fn of_node(&self, node: NodeIndex) -> Vec<(SlotPlace, LibrarySlot<AbstractIndex>)> {
        let graph = &self.graph.graph;
        let mut slots: Vec<_> = graph
            .iter_crown(node)
            .filter(|hedge| graph.get_edge_data(*hedge).is_slot())
            .filter_map(|hedge| Some((self.place(hedge), self.slots[hedge]?)))
            .collect();
        slots.sort_by_key(|(place, _)| match place {
            SlotPlace::Position(order) | SlotPlace::Axis(order) => *order,
            SlotPlace::Input | SlotPlace::Output => 0,
        });
        slots
    }

    /// What inspecting `hedge` of `node` shows: the index, representation and
    /// dimension of its own slot with its place on the node, their duality and
    /// metric, and once pinned the exact slot. An expression dependency only names
    /// its role. `value` is the expression bound to a filled port.
    fn inspection(
        &self,
        hedge: Hedge,
        node: &NetworkLabel,
        value: Option<&str>,
        notation: &NetworkNotation<'_>,
    ) -> Inspection {
        let graph = &self.graph.graph;
        let flow = graph.flow(hedge);
        let side = match flow {
            Flow::Source => "source",
            Flow::Sink => "sink",
        };
        let owner = node.owner();
        let Some(slot) = self.slots[hedge] else {
            let (role, part) = match flow {
                Flow::Source => ("Output", "output"),
                Flow::Sink => ("Input", "input"),
            };
            return Inspection {
                summary: format!("{owner} · {side} · {part}"),
                chip: role.to_owned(),
                context: vec![owner.to_owned()],
                ..Inspection::default()
            };
        };
        let place = self.place(hedge);
        let mut inspection = Inspection::of_slot(slot, notation);
        inspection.context = vec![owner.to_owned(), place.to_string()];
        let rep = slot.rep();
        inspection.summary = format!(
            "{owner} · {side} · {place} · {} · {} · {}",
            inspection.chip,
            Inspection::representation(rep),
            SpensoRepresentationName { rep: rep.rep }.duality(),
        );
        if let Some(value) = value {
            inspection.expression("Bound", value);
        }
        let node_id = graph.node_id(hedge).0;
        let named = match &node.name {
            Some(name) => format!("{node_id} · {} {name}", node.title),
            None => format!("{node_id} · {}", node.title),
        };
        inspection.expanded.push(("Node", named));
        if let Some(pair) = self.pair(hedge) {
            inspection.expanded.push(("Pair", format!("h{}", pair.0)));
        }
        inspection
    }

    /// The other half-edge of a paired `hedge`.
    fn pair(&self, hedge: Hedge) -> Option<Hedge> {
        let pair = self.graph.graph.inv(hedge);
        (pair != hedge).then_some(pair)
    }
}

/// `atom` in Spenso syntax with readable indices and without namespaces, such as
/// `dind(cof(3, i))`.
fn spenso_text(atom: &Atom) -> String {
    let source = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .uncook(atom.as_view());
    let printed = source.render().file_no_namespace().to_string();
    printed.replace(',', ", ")
}

/// What Linnet's inspector shows of a node, an edge or a half-edge: a compact card
/// while it is hovered, which pinning completes with the `expanded` rows.
#[derive(Default)]
struct Inspection {
    /// The line of the tooltip, which names the element on its own.
    summary: String,
    /// The symbol or name after the ID of the element.
    chip: String,
    /// The representation of a slot or the rank of a tensor, next to the chip.
    badge: Option<String>,
    /// The parts of the line below, before the topology.
    context: Vec<String>,
    properties: Vec<(&'static str, String)>,
    expanded: Vec<(&'static str, String)>,
}

impl Inspection {
    /// The index of `slot`, its representation and dimension, such as `cof*(3)`,
    /// its duality and metric, and once pinned the slot itself.
    fn of_slot(slot: LibrarySlot<AbstractIndex>, notation: &NetworkNotation<'_>) -> Self {
        let atom = slot.to_atom();
        let rep = slot.rep();
        let name = SpensoRepresentationName { rep: rep.rep };
        Self {
            chip: notation.aliases.index_text(&atom, notation.settings),
            badge: Some(Self::representation(rep)),
            properties: vec![(
                "Duality",
                format!("{} · {}", name.duality(), metadata::metric(rep)),
            )],
            expanded: vec![("Slot", spenso_text(&atom))],
            ..Self::default()
        }
    }

    /// A whole edge, which is a tensor index or, without `slot`, a dependency
    /// between expressions. `bound` is the expression bound to a filled port.
    fn of_edge(
        title: &str,
        slot: Option<LibrarySlot<AbstractIndex>>,
        bound: Option<&str>,
        notation: &NetworkNotation<'_>,
    ) -> Self {
        let Some(slot) = slot else {
            return Self {
                summary: title.to_owned(),
                chip: title.to_owned(),
                ..Self::default()
            };
        };
        let mut inspection = Self::of_slot(slot, notation);
        if let Some(bound) = bound {
            inspection.properties.clear();
            inspection.expression("Bound", bound);
        }
        inspection.summary = format!(
            "{title} · {} · {}",
            inspection.chip,
            Self::representation(slot.rep())
        );
        inspection
    }

    /// `rep` with its dimension, starred when it is the dual of another one.
    fn representation(rep: Representation<LibraryRep>) -> String {
        // `is_dual` also holds for every self-dual representation.
        let starred = rep.rep.is_dual() && !rep.rep.is_self_dual();
        format!(
            "{}{}({})",
            rep.rep.symbol().get_stripped_name(),
            if starred { "*" } else { "" },
            spenso_text(&rep.dim.to_symbolic())
        )
    }

    /// Add a compact row for the expression `value`. One of more than
    /// [`MAX_ROW_CHARS`] is cut there and complete among the expanded rows.
    fn expression(&mut self, label: &'static str, value: &str) {
        let Some((end, _)) = value.char_indices().nth(MAX_ROW_CHARS) else {
            self.properties.push((label, value.to_owned()));
            return;
        };
        self.properties.push((label, format!("{}…", &value[..end])));
        self.expanded.push((label, value.to_owned()));
    }

    /// The fields of Linnet's inspection data. Empty rows are explicit, so that a
    /// half-edge without any never shows those of its edge.
    fn details<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let details = PyDict::new(py);
        details.set_item("summary", &self.summary)?;
        details.set_item("chip", &self.chip)?;
        if let Some(badge) = &self.badge {
            details.set_item("badge", badge)?;
        }
        if !self.context.is_empty() {
            details.set_item("context", self.context.join(" · "))?;
        }
        details.set_item("properties", &self.properties)?;
        details.set_item("expanded-properties", &self.expanded)?;
        Ok(details)
    }
}

/// Domain details feed Linnet's common hover and click inspector.
struct NetworkLabel {
    kind: &'static str,
    title: String,
    /// The tensor's own name, without its namespace.
    name: Option<String>,
    value: String,
    source: LabelSource,
    inspection: Inspection,
}

impl NetworkLabel {
    fn new(kind: &'static str, title: impl Into<String>, value: impl Into<String>) -> Self {
        let value = value.into();
        Self {
            kind,
            title: title.into(),
            name: None,
            source: LabelSource::text(&value),
            value,
            inspection: Inspection::default(),
        }
    }

    /// The name of a tensor, otherwise what the node is.
    fn owner(&self) -> &str {
        self.name.as_deref().unwrap_or(&self.title)
    }

    fn context(&mut self, part: impl Into<String>) {
        self.inspection.context.push(part.into());
    }

    fn expanded(&mut self, label: &'static str, value: impl ToString) {
        self.inspection.expanded.push((label, value.to_string()));
    }

    fn atom(&mut self, atom: &Atom, notation: &NetworkNotation<'_>) {
        self.value = notation.text(atom, TensorDisplayMode::Plain);
        // Graph labels are bounded offers: a longer or rejected export keeps literal text.
        let mathml = TensorNotation::new(atom.as_view(), &notation.aliases)
            .export(&notation.settings.mathml_options())
            .ok()
            .filter(|mathml| mathml.len() <= MAX_LABEL_BYTES);
        self.source = LabelSource {
            mathml: mathml.unwrap_or_else(|| LabelSource::text(&self.value).mathml),
            typst: Some(format!(
                "${}$",
                notation.text(atom, TensorDisplayMode::Typst)
            )),
        };
    }

    fn named(
        &mut self,
        named: &impl HasName<Name = Symbol, Args = Vec<Atom>>,
        notation: &NetworkNotation<'_>,
    ) {
        if let Some(name) = named.name() {
            let args = named.args().unwrap_or_default();
            let atom = if args.is_empty() {
                Atom::var(name)
            } else {
                FunctionBuilder::new(name).add_args(&args).finish()
            };
            self.atom(&atom, notation);
            self.name = Some(name.get_stripped_name().to_owned());
            self.expanded("Tensor name", name.get_name());
            if !args.is_empty() {
                let args: Vec<_> = args.iter().map(spenso_text).collect();
                self.expanded("Arguments", args.join(", "));
            }
        }
    }

    /// The storage of `data` and its number of components.
    fn storage<T, S>(data: &DataTensor<T, S>) -> (&'static str, usize) {
        match data {
            DataTensor::Dense(data) => ("Dense", data.data.len()),
            DataTensor::Sparse(data) => ("Sparse", data.elements.len()),
        }
    }

    fn tensor(
        &mut self,
        tensor: &MixedTensor<f64, ShadowedStructure<AbstractIndex>>,
        index: usize,
        notation: &NetworkNotation<'_>,
    ) {
        self.named(tensor, notation);
        self.expanded("Store index", index);
        let (components, (storage, count)) = match tensor {
            MixedTensor::Param(data) => ("Symbolic", Self::storage(&data.tensor)),
            MixedTensor::Concrete(RealOrComplexTensor::Real(data)) => ("Real", Self::storage(data)),
            MixedTensor::Concrete(RealOrComplexTensor::Complex(data)) => {
                ("Complex", Self::storage(data))
            }
        };
        self.context(format!("{storage} {components} ({count})"));
        let noun = if count == 1 {
            "component"
        } else {
            "components"
        };
        self.expanded(
            "Storage",
            format!("{storage} · {components} · {count} {noun}"),
        );
    }

    /// Describe the unfilled `slots` of a node and name it on its card. The rank
    /// and dimensions of an operator are those of its result.
    fn finish_node(&mut self, slots: &[(SlotPlace, LibrarySlot<AbstractIndex>)]) {
        let computed = slots
            .iter()
            .any(|(place, _)| matches!(place, SlotPlace::Axis(_)));
        let tensor = self.kind == "tensor" || self.kind == "library";
        if self.name.is_none() && self.kind == "tensor" && computed {
            self.name = Some("Result".to_owned());
        }
        let dimensions: Vec<_> = slots
            .iter()
            .filter(|(place, _)| *place != SlotPlace::Input)
            .map(|(_, slot)| spenso_text(&slot.rep().dim.to_symbolic()))
            .collect();
        if !dimensions.is_empty() {
            self.inspection.badge = Some(format!("rank {}", dimensions.len()));
            self.context(dimensions.join(" × "));
        } else if tensor {
            self.inspection.badge = Some("scalar".to_owned());
        }
        if !slots.is_empty() {
            let slots: Vec<_> = slots
                .iter()
                .map(|(_, slot)| spenso_text(&slot.to_atom()))
                .collect();
            self.expanded("Slots", slots.join("\n"));
        }
        if self.name.is_some() {
            self.inspection.context.insert(0, self.title.clone());
        }
        self.inspection.chip = self.owner().to_owned();
        self.inspection.summary = iter::once(&self.inspection.chip)
            .chain(&self.inspection.badge)
            .chain(&self.inspection.context)
            .chain(self.inspection.properties.iter().map(|(_, value)| value))
            .cloned()
            .collect::<Vec<_>>()
            .join(" · ");
    }

    fn details<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let details = self.inspection.details(py)?;
        details.set_item("title", &self.title)?;
        Ok(details)
    }
}

impl SpensoNet {
    /// Copy native topology and leaf metadata into Linnet's typed configuration.
    /// No textual graph format is involved; original node/edge/half-edge IDs survive.
    fn render_snapshot<'py>(
        &self,
        py: Python<'py>,
        display: &NetworkDisplay,
    ) -> PyResult<Bound<'py, PyDict>> {
        let graph = &self.network.graph.graph;
        let store = &self.network.store;
        // Resolve compound indices together so different edges cannot receive
        // the same alphabet alias just because each slot was printed alone.
        let notation = NetworkNotation::of(self, display.settings.as_core());
        let half_edges = NetworkHalfEdges::new(&self.network.graph);
        let mut labels = BTreeMap::new();
        let nodes = PyList::empty(py);
        for (id, _, node) in graph.iter_nodes() {
            let mut label = match node {
                NetworkNode::Op(op) => {
                    let title = match op {
                        NetworkOp::Product => "Product",
                        NetworkOp::Sum => "Sum",
                        NetworkOp::Neg => "Negation",
                        NetworkOp::Power(_) => "Power",
                        NetworkOp::Function(_) => "Function",
                    };
                    let mut label =
                        NetworkLabel::new("operator", title, op.display_with(ToString::to_string));
                    let inputs = graph
                        .iter_crown(id)
                        .filter(|&h| {
                            graph.get_edge_data(h).is_head() && graph.flow(h) == Flow::Sink
                        })
                        .count();
                    let noun = if inputs == 1 { "input" } else { "inputs" };
                    match op {
                        NetworkOp::Power(power) => {
                            // The parenthesized dot denotes the incoming expression,
                            // without inventing a variable name for that subnetwork.
                            label.value = format!("(·)^{power}");
                            label.source = LabelSource {
                                mathml: format!(
                                    "<msup><mrow><mo>(</mo><mo>·</mo><mo>)</mo></mrow><mn>{}</mn></msup>",
                                    display::escape_html(&power.to_string())
                                ),
                                typst: Some(format!("$(dot.c)^({power})$")),
                            };
                            label.context(format!("exponent {power}"));
                        }
                        NetworkOp::Function(name) => {
                            label.context(name.get_stripped_name());
                            label.expanded("Function", name.get_name());
                        }
                        NetworkOp::Product | NetworkOp::Sum | NetworkOp::Neg => {}
                    }
                    label.context(format!("{inputs} {noun}"));
                    label
                }
                NetworkNode::Leaf(leaf) => match leaf {
                    NetworkLeaf::LibraryKey { key, .. } => {
                        let mut label = NetworkLabel::new("library", "Library tensor", "Tensor");
                        label.named(key.canonical(), &notation);
                        label
                    }
                    NetworkLeaf::LocalTensor(index) => {
                        let mut label = NetworkLabel::new("tensor", "Stored tensor", "Tensor");
                        label.tensor(store.get_tensor(*index), *index, &notation);
                        label
                    }
                    NetworkLeaf::TensorSum(indices) => {
                        let mut label = NetworkLabel::new(
                            "tensor",
                            "Tensor sum",
                            format!("Sum of {} tensors", indices.len()),
                        );
                        label.context(format!("{} terms", indices.len()));
                        label.expanded("Store indices", format!("{indices:?}"));
                        label
                    }
                    NetworkLeaf::ScaledTensor(term) => {
                        let mut label = NetworkLabel::new("tensor", "Scaled tensor", "Tensor");
                        label.tensor(store.get_tensor(term.tensor), term.tensor, &notation);
                        if let Some(scale) = term.scale {
                            label.expanded("Coefficient", spenso_text(store.get_scalar_ref(scale)));
                        }
                        label
                    }
                    NetworkLeaf::ScaledTensorSum(terms) => {
                        let mut label = NetworkLabel::new(
                            "tensor",
                            "Scaled tensor sum",
                            format!("Sum of {} terms", terms.len()),
                        );
                        label.context(format!("{} terms", terms.len()));
                        label.expanded(
                            "Store indices",
                            terms
                                .iter()
                                .map(|term| term.tensor.to_string())
                                .collect::<Vec<_>>()
                                .join(", "),
                        );
                        label
                    }
                    NetworkLeaf::Scalar(scalar) => {
                        let mut label = NetworkLabel::new("scalar", "Scalar", "");
                        let scalar = store.get_scalar_ref(*scalar);
                        label.atom(scalar, &notation);
                        label
                            .inspection
                            .expression("Expression", &spenso_text(scalar));
                        label
                    }
                },
            };
            label.finish_node(&half_edges.of_node(id));
            let record = PyDict::new(py);
            record.set_item("id", id.0)?;
            record.set_item("kind", label.kind)?;
            record.set_item("value", &label.value)?;
            record.set_item("label-mathml", &label.source.mathml)?;
            record.set_item("label-typst", &label.source.typst)?;
            record.set_item("inspection", label.details(py)?)?;
            nodes.append(record)?;
            labels.insert(id, label);
        }
        let edges = PyList::empty(py);
        for (pair, id, edge) in graph.iter_edges() {
            let (source, sink) = match pair {
                HedgePair::Paired { source, sink } => (Some(source), Some(sink)),
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Source,
                } => (Some(hedge), None),
                HedgePair::Unpaired {
                    hedge,
                    flow: Flow::Sink,
                } => (None, Some(hedge)),
                HedgePair::Split { .. } => unreachable!("whole network graphs have no split edges"),
            };
            let record = PyDict::new(py);
            record.set_item("id", id.0)?;
            record.set_item("source", source.map(|h| (graph.node_id(h).0, h.0)))?;
            record.set_item("sink", sink.map(|h| (graph.node_id(h).0, h.0)))?;
            record.set_item(
                "orientation",
                match edge.orientation {
                    Orientation::Default => "default",
                    Orientation::Reversed => "reversed",
                    Orientation::Undirected => "undirected",
                },
            )?;
            record.set_item("tree", edge.data.is_head())?;
            record.set_item(
                "slot",
                match edge.data {
                    NetworkEdge::Head => String::new(),
                    NetworkEdge::Slot(slot) | NetworkEdge::BoundPort { slot, .. } => {
                        slot.to_string()
                    }
                },
            )?;
            let port_source = match edge.data {
                NetworkEdge::Head => None,
                NetworkEdge::Slot(slot) | NetworkEdge::BoundPort { slot, .. } => {
                    Some(notation.port(*slot))
                }
            };
            record.set_item(
                "label-mathml",
                port_source.as_ref().map(|source| &source.mathml),
            )?;
            record.set_item(
                "label-typst",
                port_source
                    .as_ref()
                    .and_then(|source| source.typst.as_ref()),
            )?;
            let open = source.is_none() || sink.is_none();
            let (title, slot, bound) = match edge.data {
                NetworkEdge::Head if open => ("Network output", None, None),
                NetworkEdge::Head => ("Expression dependency", None, None),
                NetworkEdge::BoundPort { slot, value } => {
                    let value =
                        notation.text(store.get_scalar_ref(*value), TensorDisplayMode::Plain);
                    ("Bound tensor port", Some(slot), Some(value))
                }
                NetworkEdge::Slot(slot) if open => ("Free tensor slot", Some(slot), None),
                NetworkEdge::Slot(slot) => ("Tensor contraction", Some(slot), None),
            };
            let details = Inspection::of_edge(title, slot.copied(), bound.as_deref(), &notation)
                .details(py)?;
            details.set_item("title", title)?;
            record.set_item("inspection", details)?;
            for (side, hedge) in [("source", source), ("sink", sink)] {
                let Some(hedge) = hedge else { continue };
                let node = &labels[&graph.node_id(hedge)];
                let half = half_edges
                    .inspection(hedge, node, bound.as_deref(), &notation)
                    .details(py)?;
                record.set_item(format!("{side}-details"), half)?;
                let id = display.show_half_edge_index.then_some(hedge.0);
                if let Some(label) = LabelSource::half_edge(id, &[]) {
                    record.set_item(format!("{side}-label"), [Some(label.mathml), label.typst])?;
                }
            }
            edges.append(record)?;
        }
        let snapshot = PyDict::new(py);
        snapshot.set_item("nodes", nodes)?;
        snapshot.set_item("edges", edges)?;
        snapshot.set_item("root", graph.node_id(self.network.graph.head()).0)?;
        Ok(snapshot)
    }

    pub(crate) fn render_graph(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        display: &NetworkDisplay,
    ) -> PyResult<PyDiagramView> {
        PyDiagramView::from_scene(py, self.scene(py, display)?, config)
    }

    /// The drawing of the current graph with the labels that `display` selects.
    fn scene(&self, py: Python<'_>, display: &NetworkDisplay) -> PyResult<Scene> {
        let json = py.import("json")?;
        let snapshot: Value = serde_json::from_str(
            &json
                .call_method1("dumps", (self.render_snapshot(py, display)?,))?
                .extract::<String>()?,
        )
        .map_err(|e| PyRuntimeError::new_err(e.to_string()).with_rust_cause(&e))?;
        Self::network_scene(&snapshot).map_err(PyRuntimeError::new_err)
    }

    /// The interactive view of the current graph with its progress summary.
    pub(crate) fn render_view(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        display: &NetworkDisplay,
    ) -> PyResult<PyDiagramView> {
        let drawing = self
            .render_graph(py, config, display)?
            .map_svg(|svg| svg_theme(&svg))?;
        Ok(drawing.with_html(html("<!--linnet-svg-0-->", &self.status())))
    }

    fn network_scene(snapshot: &Value) -> Result<Scene, String> {
        let nodes = snapshot["nodes"]
            .as_array()
            .ok_or("missing network nodes")?;
        let edges = snapshot["edges"]
            .as_array()
            .ok_or("missing network edges")?;
        let mut scene = Scene {
            graph: TypstGraphSpec {
                name: None,
                data: None,
                statements: BTreeMap::new(),
                default_edge_statements: BTreeMap::new(),
                default_node_statements: BTreeMap::new(),
                nodes: vec![],
                edges: vec![],
            },
            nodes: vec![],
            edges: vec![],
            preamble: "#set text(size: 9pt, fill: rgb(\"#000000\"))".into(),
            title: None,
            pages: vec![],
            layout: serde_json::from_value(json!({
                "layout-algo": "dot",
                "tree-dx": SIBLING_DISTANCE,
                "tree-dy": 2.2,
                "route-label-width-cap": 0.0,
                "label-steps": 40,
                "internal-label-length-scale": 0.35,
                "external-label-length-scale": 0.35,
            }))
            .expect("the built-in network layout settings are valid"),
            layout_passes: Vec::new(),
            layout_edges: Some(Vec::new()),
            label_feedback: false,
            overlays: Default::default(),
            svg_theme: None,
        };
        let mut indices = BTreeMap::new();
        for (index, record) in nodes.iter().enumerate() {
            let original = record["id"].as_u64().ok_or("invalid network node ID")? as usize;
            indices.insert(original, index);
            let page = scene.pages.len();
            scene.pages.push(LabelSource {
                mathml: record["label-mathml"]
                    .as_str()
                    .ok_or("missing node MathML label")?
                    .into(),
                typst: record["label-typst"].as_str().map(str::to_owned),
            });
            let mut details: Details = record["inspection"]
                .as_object()
                .ok_or("missing node inspection")?
                .iter()
                .map(|(k, v)| (k.clone(), v.clone()))
                .collect();
            details.insert("node", original);
            for field in ["label-mathml", "label-typst"] {
                if let Some(label) = record[field].as_str() {
                    details.insert(field, label);
                }
            }
            let operator = record["kind"] == "operator";
            scene.graph.nodes.push(TypstNodeSpec {
                name: Some(format!("n{original}")),
                index: Some(index),
                data: None,
                pos: None,
                statements: BTreeMap::new(),
            });
            scene.nodes.push(NodeDrawing {
                radius: if operator { 0.6 } else { 0.35 },
                label_padding: Some(0.25),
                label: Some(page),
                rectangular: !operator,
                fill: if operator { "#f5f5f5" } else { "#ffffff" }.into(),
                literal_fill: false,
                stroke: Stroke {
                    paint: if operator { "#666666" } else { "#aeb4bd" }.into(),
                    width: 0.3,
                    dash: Dash::Solid,
                    round_cap: false,
                },
                details,
            });
        }
        let root = snapshot["root"].as_u64().ok_or("missing network root")? as usize;
        let root = *indices.get(&root).ok_or("unknown network root")?;
        scene.layout.insert("layout-roots".into(), json!([root]));
        for (index, record) in edges.iter().enumerate() {
            let tree = record["tree"] == true;
            if tree {
                scene.layout_edges.as_mut().unwrap().push(index);
            }
            let endpoint =
                |value: &Value, source: bool| -> Result<Option<TypstEndpointSpec>, String> {
                    if value.is_null() {
                        return Ok(None);
                    }
                    let node = value[0].as_u64().ok_or("invalid network endpoint")? as usize;
                    let node = *indices.get(&node).ok_or("unknown network node")?;
                    Ok(Some(TypstEndpointSpec {
                        node,
                        id: value[1].as_u64().map(|h| h as usize),
                        statement: None,
                        data: None,
                        port_label: None,
                        compass: if tree {
                            Some(if source { "n" } else { "s" }.into())
                        } else {
                            scene.nodes[node].rectangular.then(|| "s".into())
                        },
                        in_subgraph: false,
                        route_points: vec![],
                    }))
                };
            let source = endpoint(&record["source"], true)?;
            let sink = endpoint(&record["sink"], false)?;
            let mut details: Details = record["inspection"]
                .as_object()
                .ok_or("missing edge inspection")?
                .iter()
                .map(|(k, v)| (k.clone(), v.clone()))
                .collect();
            details.insert("edge", record["id"].clone());
            for endpoint in ["source", "sink"] {
                details.insert(
                    endpoint,
                    record[endpoint].get(0).cloned().unwrap_or(Value::Null),
                );
            }
            for field in ["label-mathml", "label-typst"] {
                if let Some(label) = record[field].as_str() {
                    details.insert(field, label);
                }
            }
            details.insert(
                "source-hedge",
                record["source"].get(1).cloned().unwrap_or(Value::Null),
            );
            details.insert(
                "sink-hedge",
                record["sink"].get(1).cloned().unwrap_or(Value::Null),
            );
            for field in ["source-details", "sink-details"] {
                if !record[field].is_null() {
                    details.insert(field, record[field].clone());
                }
            }
            let mut page = |mathml: &Value, typst: &Value| {
                let page = scene.pages.len();
                scene.pages.push(LabelSource {
                    mathml: mathml.as_str()?.into(),
                    typst: typst.as_str().map(str::to_owned),
                });
                Some(page)
            };
            let label = page(&record["label-mathml"], &record["label-typst"]);
            let [source_label, sink_label] = ["source-label", "sink-label"]
                .map(|field| page(&record[field][0], &record[field][1]));
            let orientation = record["orientation"].as_str().unwrap_or("default");
            scene.graph.edges.push(TypstEdgeSpec {
                name: None,
                source,
                sink,
                data: None,
                orientation: Some(orientation.into()),
                flow: None,
                id: Some(index),
                pos: None,
                statements: BTreeMap::from([(
                    "route".into(),
                    if tree { "direct" } else { "hobby-through" }.into(),
                )]),
            });
            scene.edges.push(EdgeDrawing {
                stroke: Stroke {
                    paint: if tree { "#555555" } else { "#7f95b8" }.into(),
                    width: if tree { 0.65 } else { 1.0 },
                    dash: Dash::Solid,
                    round_cap: true,
                },
                pattern: None,
                flow: tree.then_some(orientation != "reversed"),
                momentum: false,
                momentum_offset: EdgeDrawing::DEFAULT_MOMENTUM_OFFSET,
                split_gap: 0.0,
                label,
                source_label,
                sink_label,
                details,
            });
        }
        if (scene.edges.iter()).any(|edge| edge.source_label.is_some() || edge.sink_label.is_some())
        {
            scene
                .layout
                .insert("tree-dx".into(), json!(LABELLED_SIBLING_DISTANCE));
        }
        Ok(scene)
    }
}

pub(crate) fn html(svg: &str, status: &ExecutionStatus) -> String {
    let state = if status.complete {
        "Graph reduced"
    } else {
        "Pending"
    };
    let counts = [
        (status.nodes, "node"),
        (status.operations, "operation"),
        (status.contractions, "contraction"),
    ]
    .map(|(count, noun)| format!("{count} {noun}{}", if count == 1 { "" } else { "s" }))
    .join(" · ");
    let ready = if status.complete {
        String::new()
    } else {
        format!(" · Ready operations: {}", status.ready.len())
    };
    format!(
        "<figure class=\"spenso-network\" style=\"max-width:100%;margin:.5rem 0\">\
         <figcaption style=\"font:11px/1.45 ui-monospace,monospace;opacity:.7;margin-bottom:10px\">TensorNetwork</figcaption>\
         <div class=\"spenso-network-status\" data-complete=\"{}\" role=\"status\" \
         style=\"display:flex;flex-wrap:wrap;align-items:baseline;gap:6px 12px;font:12px/1.5 system-ui,sans-serif;margin-bottom:6px\" \
         title=\"Current graph snapshot; counts are not time or cost estimates. Graph reduced means no operations or contractions remain; library and deferred results may still need materialization.\">\
         <strong style=\"font-weight:600\">{state}</strong><span>{counts}{ready}</span></div>\
         <div style=\"max-width:100%;overflow:auto\">{svg}</div></figure>",
        status.complete
    )
}

pub(crate) fn svg_theme(svg: &str) -> String {
    // Keep the example's light palette as the exported SVG fallback. Linnet's
    // existing theme bridge sets data-theme on interactive notebook SVGs.
    let mut css = String::from(
        ".spenso-network-svg{color-scheme:light dark;max-width:100%;height:auto}\
         .spenso-network-svg[data-theme=light]{color-scheme:light}\
         .spenso-network-svg[data-theme=dark]{color-scheme:dark}\
         .spenso-network-svg .linnet-half-edge-leader{pointer-events:none}",
    );
    for (light, dark) in [
        ("#000000", "#e6ebf1"),
        ("#3d2645", "#c8b6dc"),
        ("#f5f5f5", "#2b3139"),
        ("#ffffff", "#1c2025"),
        ("#ffffff80", "#1c202580"),
        ("#666666", "#a6b3c5"),
        ("#555555", "#b4bdc9"),
        ("#aeb4bd", "#566477"),
        ("#7f95b8", "#a4cdf7"),
        ("#d8dce3", "#596578"),
        ("#737985", "#b2bdce"),
        ("#fde8e8", "#482e35"),
        ("#e7f6e9", "#263e30"),
        ("#e7f0ff", "#293d55"),
        (HALF_EDGE_INK, HALF_EDGE_DARK_INK),
    ] {
        for paint in ["fill", "stroke"] {
            css.push_str(&format!(
                ".spenso-network-svg [{paint}=\"{light}\"]{{{paint}:light-dark({light},{dark})}}"
            ));
        }
    }
    // MathML labels have no fill to replace.
    css.push_str(&format!(
        ".spenso-network-svg .linnet-half-edge-label .linnet-math-label\
         {{color:light-dark({HALF_EDGE_INK},{HALF_EDGE_DARK_INK})}}"
    ));
    svg.replacen("<svg ", "<svg class=\"spenso-network-svg\" ", 1)
        .replacen('>', &format!("><style>{css}</style>"), 1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::network::ExecutionMode;
    use idenso::representations;
    use idenso::representations::ColorFundamental;
    use pyo3::IntoPyObject;
    use spenso::network::graph::ScalarRef;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::representation::{LibraryRep, Minkowski};
    use spenso::structure::slot::DualSlotTo;
    use std::f64::consts;
    use symbolica::api::python::PythonExpression;
    use symbolica::atom::{AtomCore, AtomView, NamespacedSymbol, SymbolBuilder};
    use symbolica::{symbol, wrap_symbol};

    /// A quark slot of the color fundamental, which is not self-dual.
    fn quark(index: usize) -> LibrarySlot<AbstractIndex> {
        LibraryRep::from(ColorFundamental {})
            .new_rep(3)
            .slot(AbstractIndex::Normal(index))
    }

    fn lorentz(index: usize) -> LibrarySlot<AbstractIndex> {
        LibraryRep::from(Minkowski {})
            .new_rep(4)
            .slot(AbstractIndex::Normal(index))
    }

    fn tensor(name: &str, slots: &[LibrarySlot<AbstractIndex>]) -> Atom {
        let name = SPENSO_TAG.tensor_symbol(&format!("network_half_edges::{name}"));
        FunctionBuilder::new(name)
            .add_args(slots.iter().map(|slot| slot.to_atom()).collect::<Vec<_>>())
            .finish()
    }

    /// Run `check` on the network of `expression`.
    fn with_network(expression: Atom, check: impl FnOnce(Python<'_>, SpensoNet)) {
        representations::initialize();
        Python::initialize();
        Python::attach(|py| {
            let expression = PythonExpression { expr: expression }
                .into_pyobject(py)
                .unwrap();
            check(
                py,
                SpensoNet::from_expression(expression.as_any(), None).unwrap(),
            );
        });
    }

    fn display(
        change: impl FnOnce(&mut TensorDisplaySettings),
        show_half_edge_index: bool,
    ) -> NetworkDisplay {
        let mut settings = TensorDisplaySettings::default();
        change(&mut settings);
        NetworkDisplay::new(
            Some(&DisplaySettings::from_core(settings)),
            show_half_edge_index,
        )
        .unwrap()
    }

    /// The compact card of a scene element and the rows that pinning it adds.
    struct Card {
        summary: String,
        chip: String,
        badge: Option<String>,
        context: Option<String>,
        rows: Vec<[String; 2]>,
        expanded: BTreeMap<String, String>,
    }

    impl Card {
        /// The card of `details`, which names every row once.
        fn of(details: &Value) -> Self {
            let text = |field: &str| details[field].as_str().map(str::to_owned);
            let rows = |field: &str| -> Vec<[String; 2]> {
                serde_json::from_value(details[field].clone()).unwrap()
            };
            let pinned = rows("expanded-properties");
            let expanded: BTreeMap<_, _> = pinned
                .iter()
                .cloned()
                .map(|[key, row]| (key, row))
                .collect();
            assert_eq!(expanded.len(), pinned.len(), "{pinned:?}");
            let summary = text("summary").unwrap();
            assert!(!summary.contains('\n'), "{summary}");
            Self {
                summary,
                chip: text("chip").unwrap(),
                badge: text("badge"),
                context: text("context"),
                rows: rows("properties"),
                expanded,
            }
        }

        /// The card of a node or of a whole edge.
        fn of_element(details: &Details) -> Self {
            Self::of(&details.fields().iter().cloned().collect())
        }

        fn row(&self, label: &str) -> Option<&str> {
            let row = self.rows.iter().find(|[name, _]| name == label);
            row.map(|[_, value]| value.as_str())
        }
    }

    /// One half-edge of a scene with its label and its own details.
    struct Half {
        hedge: usize,
        source: bool,
        /// Whether it belongs to a tensor slot, free or contracted.
        slot: bool,
        label: Option<LabelSource>,
        card: Card,
    }

    fn halves(scene: &Scene) -> Vec<Half> {
        let mut halves = Vec::new();
        for (edge, drawing) in scene.graph.edges.iter().zip(&scene.edges) {
            for (end, label, field) in [
                (&edge.source, drawing.source_label, "source-details"),
                (&edge.sink, drawing.sink_label, "sink-details"),
            ] {
                let Some(end) = end else {
                    assert!(label.is_none());
                    assert!(drawing.details.get(field).is_none());
                    continue;
                };
                let details = drawing.details.get(field).expect("every half has details");
                halves.push(Half {
                    hedge: end.id.unwrap(),
                    source: field == "source-details",
                    slot: drawing.stroke.paint == "#7f95b8",
                    label: label.map(|page| scene.pages[page].clone()),
                    card: Card::of(details),
                });
            }
        }
        halves
    }

    /// The slot half-edges of the tensor `name`, in the order of its positions.
    fn slots_of(scene: &Scene, name: &str) -> Vec<Half> {
        let mut slots: Vec<_> = halves(scene)
            .into_iter()
            .filter(|half| {
                let place = format!("{name} · slot ");
                half.slot && half.card.context.as_ref().unwrap().starts_with(&place)
            })
            .collect();
        slots.sort_by_key(|half| half.card.context.clone());
        slots
    }

    /// The card of the node with the `chip`.
    fn node_of(scene: &Scene, chip: &str) -> Card {
        let cards = scene
            .nodes
            .iter()
            .map(|node| Card::of_element(&node.details));
        let mut cards = cards.filter(|card| card.chip == chip);
        let card = cards.next().expect("a node has the chip");
        assert!(cards.next().is_none(), "one node is {chip}");
        card
    }

    /// The representation and dimension of `slot` on a card.
    fn badge(slot: LibrarySlot<AbstractIndex>) -> Option<String> {
        Some(Inspection::representation(slot.rep()))
    }

    /// The labels in the middle of the edges of `scene`.
    fn midpoints(scene: &Scene) -> Vec<Option<LabelSource>> {
        (scene.edges.iter())
            .map(|edge| edge.label.map(|page| scene.pages[page].clone()))
            .collect()
    }

    #[test]
    fn half_edge_ids_label_every_half_and_keep_the_edge_labels() {
        let slot = quark(1);
        let expression = tensor("A", &[slot]) * tensor("B", &[slot.dual(), lorentz(2)]);
        with_network(expression, |py, network| {
            let plain = network.scene(py, &NetworkDisplay::default()).unwrap();
            assert!(halves(&plain).iter().all(|half| half.label.is_none()));
            let labelled = midpoints(&plain).into_iter().flatten().count();
            assert_eq!(labelled, 2, "one contraction and one free slot");

            let ids = network.scene(py, &display(|_| {}, true)).unwrap();
            assert_eq!(midpoints(&ids), midpoints(&plain));
            let halves = halves(&ids);
            assert!(halves.iter().any(|half| !half.slot), "dependencies too");
            for half in halves {
                let id = format!(
                    r##"text(size: 0.60em, fill: rgb("#6d597a"))[$ h_({}) $]"##,
                    half.hedge
                );
                assert_eq!(half.label.unwrap().typst, Some(id));
            }
            // The labels do not change what inspecting an edge shows.
            for (plain, ids) in plain.edges.iter().zip(&ids.edges) {
                assert_eq!(plain.details, ids.details);
            }
        });
    }

    /// Cards are compact: the symbol, representation and place of a slot in the
    /// header lines and a single row, and everything else once they are pinned.
    #[test]
    fn contracted_half_edges_show_the_duality_of_their_own_tensor() {
        assert_eq!(badge(quark(1)).unwrap(), "cof(3)");
        assert_eq!(badge(quark(1).dual()).unwrap(), "cof*(3)");
        assert_eq!(spenso_text(&quark(1).dual().to_atom()), "dind(cof(3, 1))");
        for slot in [quark(1), quark(1).dual()] {
            let expression = tensor("A", &[slot, lorentz(2)]) * tensor("B", &[slot.dual()]);
            with_network(expression, |py, network| {
                let shown = display(|settings| settings.show_dimensions = true, false);
                let scene = network.scene(py, &shown).unwrap();
                let halves = halves(&scene);
                for (name, position, slot) in
                    [("A", 0, slot), ("A", 1, lorentz(2)), ("B", 0, slot.dual())]
                {
                    let half = &slots_of(&scene, name)[position];
                    let card = &half.card;
                    let duality = SpensoRepresentationName {
                        rep: slot.rep().rep,
                    }
                    .duality();
                    let representation = badge(slot);
                    assert_eq!(card.badge, representation);
                    assert_eq!(card.context, Some(format!("{name} · slot {position}")));
                    let metric = metadata::metric(slot.rep());
                    let row = ["Duality".to_owned(), format!("{duality} · {metric}")];
                    assert_eq!(card.rows, [row]);
                    let side = if half.source { "source" } else { "sink" };
                    assert_eq!(
                        card.summary,
                        format!(
                            "{name} · {side} · slot {position} · {} · {} · {duality}",
                            card.chip,
                            representation.unwrap(),
                        )
                    );
                    assert_eq!(card.expanded["Slot"], spenso_text(&slot.to_atom()));
                    let node = &card.expanded["Node"];
                    assert!(
                        node.ends_with(&format!(" · Stored tensor {name}")),
                        "{node}"
                    );
                    // Both halves of a contraction name each other.
                    let pair = card.expanded.get("Pair").map(|pair| {
                        let other = |other: &&Half| format!("h{}", other.hedge) == *pair;
                        &halves.iter().find(other).unwrap().card
                    });
                    assert_eq!(
                        pair.is_none(),
                        slot == lorentz(2),
                        "a free slot has no pair"
                    );
                    if let Some(pair) = pair {
                        assert_eq!(pair.expanded["Pair"], format!("h{}", half.hedge));
                        assert_eq!(pair.chip, card.chip);
                        assert_ne!(pair.badge, card.badge);
                    }
                }
                // The tensors list the same slots as their half-edges.
                for (name, dimensions, slots) in [
                    ("A", "3 × 4", vec![slot, lorentz(2)]),
                    ("B", "3", vec![slot.dual()]),
                ] {
                    let card = node_of(&scene, name);
                    assert_eq!(card.badge, Some(format!("rank {}", slots.len())));
                    let context = card.context.unwrap();
                    assert!(context.starts_with("Stored tensor · "), "{context}");
                    assert!(context.ends_with(&format!(" · {dimensions}")), "{context}");
                    assert!(card.summary.contains(&context), "{}", card.summary);
                    assert!(card.rows.is_empty());
                    assert_eq!(
                        card.expanded["Tensor name"],
                        format!("network_half_edges::{name}")
                    );
                    let slots: Vec<_> = slots
                        .iter()
                        .map(|slot| spenso_text(&slot.to_atom()))
                        .collect();
                    assert_eq!(card.expanded["Slots"], slots.join("\n"));
                }
            });
        }
    }

    /// A half-edge merges the rows of its edge, which therefore only has rows that
    /// every half replaces. The viewer names the half-edges of an edge itself.
    #[test]
    fn edges_show_their_index_without_rows_of_their_half_edges() {
        let slot = quark(1);
        let expression = tensor("A", &[slot]) * tensor("B", &[slot.dual(), lorentz(2)]);
        with_network(expression, |py, network| {
            let scene = network.scene(py, &NetworkDisplay::default()).unwrap();
            let mut summaries = Vec::new();
            for drawing in &scene.edges {
                let card = Card::of_element(&drawing.details);
                assert_eq!(card.context, None);
                for side in ["source-details", "sink-details"] {
                    let Some(half) = drawing.details.get(side).map(Card::of) else {
                        continue;
                    };
                    for [label, _] in &card.rows {
                        assert!(half.row(label).is_some(), "{label} leaks into {side}");
                    }
                }
                match &card.badge {
                    Some(badge) => {
                        let labels: Vec<_> = card.rows.iter().map(|[label, _]| label).collect();
                        assert_eq!(labels, ["Duality"]);
                        assert_eq!(card.expanded.keys().collect::<Vec<_>>(), ["Slot"]);
                        assert!(
                            card.summary
                                .ends_with(&format!(" · {} · {badge}", card.chip))
                        );
                    }
                    None => {
                        assert!(card.rows.is_empty() && card.expanded.is_empty());
                        assert_eq!(card.summary, card.chip);
                    }
                }
                let (title, _) = card
                    .summary
                    .split_once(" · ")
                    .unwrap_or((&card.summary, ""));
                summaries.push(title.to_owned());
            }
            summaries.sort();
            summaries.dedup();
            assert_eq!(
                summaries,
                [
                    "Expression dependency",
                    "Free tensor slot",
                    "Network output",
                    "Tensor contraction"
                ]
            );
        });
    }

    #[test]
    fn operator_half_edges_name_their_role_and_share_the_slot_of_their_operand() {
        let slot = quark(1);
        let sum = tensor("A", &[slot]) + tensor("B", &[slot]);
        with_network(sum * tensor("C", &[slot.dual()]), |py, network| {
            let scene = network.scene(py, &NetworkDisplay::default()).unwrap();
            let halves = halves(&scene);
            let own = spenso_text(&slot.to_atom());
            let of_sum = |place: &str| -> Vec<&Half> {
                let place = Some(format!("Sum · {place}"));
                let halves = halves.iter();
                halves.filter(|half| half.card.context == place).collect()
            };
            assert_eq!(of_sum("input").len(), 2);
            assert_eq!(of_sum("output").len(), 1);
            for half in of_sum("input").iter().chain(&of_sum("output")) {
                assert_eq!(half.card.expanded["Slot"], own);
            }
            assert_eq!(slots_of(&scene, "A")[0].card.expanded["Slot"], own);
            assert_eq!(slots_of(&scene, "B")[0].card.expanded["Slot"], own);
            assert_ne!(slots_of(&scene, "C")[0].card.expanded["Slot"], own);
            // The rank of an operator is that of its result.
            let sum = node_of(&scene, "Sum");
            assert_eq!(sum.badge.as_deref(), Some("rank 1"));
            assert_eq!(sum.context.as_deref(), Some("2 inputs · 3"));
            let product = node_of(&scene, "Product");
            assert_eq!(
                (product.badge, product.summary),
                (None, "Product · 2 inputs".into())
            );
            assert!(product.expanded.is_empty());

            let heads: Vec<_> = halves.iter().filter(|half| !half.slot).collect();
            for Half { source, card, .. } in &heads {
                let (role, side) = match source {
                    true => ("Output", "source · output"),
                    false => ("Input", "sink · input"),
                };
                assert_eq!(card.chip, role);
                let owner = card.context.as_deref().unwrap();
                assert!(
                    ["A", "B", "C", "Sum", "Product"].contains(&owner),
                    "{owner}"
                );
                assert_eq!(card.summary, format!("{owner} · {side}"));
                assert_eq!(card.badge, None);
                assert!(card.rows.is_empty() && card.expanded.is_empty());
            }
            // A, B and C each feed an operator, the sum feeds the product.
            assert_eq!(heads.len(), 9);
        });
    }

    /// A long expression is cut in its compact row and complete once pinned.
    #[test]
    fn bound_ports_show_their_index_and_value() {
        let long = (0..20).fold(Atom::new(), |sum, term| {
            sum + FunctionBuilder::new(symbol!("network_half_edges::f"))
                .add_arg(Atom::num(term))
                .finish()
        });
        for value in [Atom::var(symbol!("network_half_edges::x")), long] {
            let short = matches!(value.as_view(), AtomView::Var(_));
            with_network(
                tensor("A", &[quark(1).dual(), lorentz(2)]),
                |py, mut network| {
                    let position = network.network.store.add_scalar(value);
                    let graph = &mut network.network.graph;
                    let node = graph.graph.node_id(graph.head());
                    let port = (graph.port_bindings(node).iter())
                        .find(|(_, slot, _)| *slot == quark(1).dual())
                        .unwrap()
                        .0;
                    assert!(graph.bind_dangling_port(node, port, ScalarRef::Store(position)));
                    let scene = network.scene(py, &NetworkDisplay::default()).unwrap();
                    let half = &slots_of(&scene, "A")[0].card;
                    assert_eq!(half.badge.as_deref(), Some("cof*(3)"));
                    assert_eq!(half.row("Duality"), Some("dual · dual pairing"));
                    assert_eq!(half.expanded["Slot"], "dind(cof(3, 1))");
                    let edge = scene
                        .edges
                        .iter()
                        .map(|edge| Card::of_element(&edge.details))
                        .find(|card| card.summary.starts_with("Bound tensor port · "))
                        .unwrap();
                    let labels: Vec<_> = edge.rows.iter().map(|[label, _]| label).collect();
                    assert_eq!(labels, ["Bound"]);
                    for card in [half, &edge] {
                        let bound = card.row("Bound").unwrap();
                        if short {
                            assert_eq!(bound, "x");
                            assert!(!card.expanded.contains_key("Bound"));
                        } else {
                            let start = bound.strip_suffix('…').unwrap();
                            assert_eq!(start.chars().count(), MAX_ROW_CHARS);
                            assert!(card.expanded["Bound"].starts_with(start));
                        }
                    }
                    assert_eq!(midpoints(&scene).iter().flatten().count(), 2);
                },
            );
        }
    }

    #[test]
    fn computed_results_show_the_storage_axis_of_their_slots() {
        let expression = tensor("A", &[lorentz(1), lorentz(2)]) * tensor("B", &[lorentz(2)]);
        with_network(expression, |py, mut network| {
            network
                .execute(None, None, None, ExecutionMode::All)
                .unwrap();
            let scene = network.scene(py, &NetworkDisplay::default()).unwrap();
            let halves = halves(&scene);
            let free = &halves.iter().find(|half| half.slot).unwrap().card;
            assert_eq!(free.context.as_deref(), Some("Result · axis 0"));
            assert_eq!(free.expanded["Slot"], "mink(4, 1)");
            assert!(free.summary.contains(" · axis 0 · μ"), "{}", free.summary);
            let result = node_of(&scene, "Result");
            assert_eq!(result.badge.as_deref(), Some("rank 1"));
            assert!(result.context.unwrap().starts_with("Stored tensor · "));
        });
    }

    #[test]
    fn settings_reach_every_label_and_nodes_agree_with_ports() {
        let head = SymbolBuilder::new(wrap_symbol!("gammalooprs::hedge"))
            .with_tags([SPENSO_TAG.index.clone()])
            .build()
            .unwrap();
        let slot = |edge: i64, half: i64| {
            let index = FunctionBuilder::new(head)
                .add_arg(Atom::num(edge))
                .add_arg(Atom::num(half))
                .finish();
            LibraryRep::from(Minkowski {}).to_symbolic([Atom::num(4), index])
        };
        let ports = [slot(4, 1), slot(4, 2)];
        // The second index only occurs in the expression of a node.
        let stored = [ports[0].clone() * Atom::num(2), slot(5, 1) * &ports[1]];
        for style in ["alphabet", "graph", "raw"] {
            let settings = TensorDisplaySettings {
                index_style: style.to_owned(),
                ..TensorDisplaySettings::default()
            };
            let alone = NetworkNotation::new(&settings, ports.iter().cloned(), &[]);
            let notation = NetworkNotation::new(&settings, ports.iter().cloned(), &stored);
            for port in &ports {
                let label = notation.aliases.slot_typst(port, &settings);
                assert_eq!(label, alone.aliases.slot_typst(port, &settings));
                let printed: Vec<_> = stored
                    .iter()
                    .map(|atom| notation.text(atom, TensorDisplayMode::Typst))
                    .collect();
                assert!(
                    printed.iter().any(|printed| printed.contains(&label)),
                    "{style}: {label} in {printed:?}"
                );
            }
        }

        let expression = tensor("A", &[quark(1)]) * tensor("B", &[quark(1).dual()]);
        with_network(expression, |py, network| {
            let dimensions = display(|settings| settings.show_dimensions = true, false);
            let scene = network.scene(py, &dimensions).unwrap();
            let label = (scene.edges.iter())
                .find_map(|edge| edge.label)
                .map(|page| &scene.pages[page])
                .unwrap();
            // The midpoint shows the stored slot, the one of the source half-edge.
            let source = halves(&scene)
                .into_iter()
                .find(|half| half.slot && half.source)
                .unwrap();
            let slot = if source.card.badge.as_deref() == Some("cof*(3)") {
                quark(1).dual()
            } else {
                quark(1)
            };
            let settings = dimensions.settings.as_core();
            let aliases = IndexAliases::for_atom(&slot.to_atom(), "alphabet");
            assert_eq!(
                *label,
                LabelSource {
                    mathml: aliases.slot_mathml(&slot.to_atom(), settings).unwrap(),
                    typst: Some(format!(
                        "${}$",
                        aliases.slot_typst(&slot.to_atom(), settings)
                    )),
                }
            );
        });
    }

    #[test]
    fn invalid_settings_are_rejected_as_value_errors() {
        Python::initialize();
        let invalid = TensorDisplaySettings {
            index_style: "greek".to_owned(),
            ..TensorDisplaySettings::default()
        };
        let result = NetworkDisplay::new(Some(&DisplaySettings::from_core(invalid)), true);
        Python::attach(|py| {
            let error = result.err().expect("an unknown index style");
            assert!(error.is_instance_of::<PyValueError>(py));
            assert!(error.to_string().contains("index_style must be"), "{error}");
        });
    }

    /// The boxes `[left, top, width, height]` of a native SVG drawing, in points.
    struct DrawnBoxes {
        nodes: Vec<[f64; 4]>,
        half_edge_labels: Vec<[f64; 4]>,
    }

    impl DrawnBoxes {
        fn of(svg: &str) -> Self {
            let attribute = |tag: &str, name: &str| -> f64 {
                let (_, value) = tag.split_once(&format!(" {name}=\"")).expect(name);
                value.split('"').next().unwrap().parse().unwrap()
            };
            let tags = |start: &'static str| {
                svg.split(start)
                    .skip(1)
                    .map(|rest| rest.split('>').next().unwrap())
            };
            let mut nodes: Vec<_> = tags("<rect data-linnet-node=")
                .map(|tag| ["x", "y", "width", "height"].map(|name| attribute(tag, name)))
                .collect();
            nodes.extend(tags("<circle data-linnet-node=").map(|tag| {
                let [x, y, radius] = ["cx", "cy", "r"].map(|name| attribute(tag, name));
                // The square inside the circle: its corners may stay empty.
                let half = radius * consts::FRAC_1_SQRT_2;
                [x - half, y - half, 2.0 * half, 2.0 * half]
            }));
            let half_edge_labels = svg
                .split(r#"class="linnet-half-edge-label""#)
                .skip(1)
                .map(|group| {
                    let (_, at) = group.split_once(r#"transform="translate("#).unwrap();
                    let (at, tag) = at.split_once(r#")"><foreignObject"#).unwrap();
                    let (x, y) = at.split_once(' ').unwrap();
                    [
                        x.parse().unwrap(),
                        y.parse().unwrap(),
                        attribute(tag, "width"),
                        attribute(tag, "height"),
                    ]
                })
                .collect();
            Self {
                nodes,
                half_edge_labels,
            }
        }

        /// Asserts that every half-edge label can be read: that none meets
        /// another one or a node, which would be painted over it.
        fn assert_labels_are_clear(&self) {
            for (at, label) in self.half_edge_labels.iter().enumerate() {
                for other in self.half_edge_labels[at + 1..].iter().chain(&self.nodes) {
                    let overlap = |axis: usize| {
                        (label[axis] + label[axis + 2]).min(other[axis] + other[axis + 2])
                            - label[axis].max(other[axis])
                    };
                    assert!(
                        overlap(0) <= 0.05 || overlap(1) <= 0.05,
                        "{label:?} overlaps {other:?}"
                    );
                }
            }
        }
    }

    /// The native SVG drawing of `scene`, before it is themed.
    fn drawn(scene: &Scene) -> String {
        let metrics: Vec<_> = (scene.title.iter().chain(&scene.pages))
            .map(|page| page.estimated_metrics().unwrap())
            .collect();
        scene
            .render(&scene.typeset_mathml(&metrics).unwrap())
            .unwrap()
    }

    #[test]
    fn half_edge_labels_stay_clear_of_nodes_and_each_other() {
        let mixed = tensor("A", &[quark(1), lorentz(2), lorentz(5)])
            * (tensor("B", &[quark(1).dual(), quark(3)])
                + tensor("C", &[quark(1).dual(), quark(3)]))
            * tensor("D", &[quark(3).dual(), lorentz(2), lorentz(7)]);
        let shared = [lorentz(1), lorentz(2)];
        let sums = (tensor("A", &shared) + tensor("B", &shared))
            * (tensor("C", &shared) + tensor("D", &shared));
        for expression in [mixed, sums] {
            with_network(expression, |py, network| {
                for show_dimensions in [false, true] {
                    let shown =
                        display(|settings| settings.show_dimensions = show_dimensions, true);
                    let scene = network.scene(py, &shown).unwrap();
                    let boxes = DrawnBoxes::of(&drawn(&scene));
                    assert_eq!(boxes.nodes.len(), scene.nodes.len());
                    assert_eq!(boxes.half_edge_labels.len(), halves(&scene).len());
                    boxes.assert_labels_are_clear();
                }
            });
        }
    }

    #[test]
    fn only_half_edge_labels_widen_the_drawing() {
        with_network(
            tensor("A", &[quark(1)]) * tensor("B", &[quark(1).dual()]),
            |py, network| {
                for (show_half_edge_index, distance) in
                    [(false, SIBLING_DISTANCE), (true, LABELLED_SIBLING_DISTANCE)]
                {
                    let shown = display(|_| {}, show_half_edge_index);
                    let scene = network.scene(py, &shown).unwrap();
                    assert_eq!(scene.layout["tree-dx"], json!(distance));
                }
            },
        );
    }

    #[test]
    fn half_edge_labels_and_leaders_follow_the_theme() {
        with_network(
            tensor("A", &[quark(1)]) * tensor("B", &[quark(1).dual()]),
            |py, network| {
                let shown = display(|_| {}, true);
                let svg = drawn(&network.scene(py, &shown).unwrap());
                let themed = svg_theme(&svg);
                assert!(svg.contains(r#"class="linnet-half-edge-leader""#));
                assert!(themed.contains(&format!(
                    ".linnet-half-edge-label .linnet-math-label\
                     {{color:light-dark({HALF_EDGE_INK},{HALF_EDGE_DARK_INK})}}"
                )));
                for paint in ["fill", "stroke"] {
                    for rest in svg.split(&format!(" {paint}=\"#")).skip(1) {
                        let color = rest.split('"').next().unwrap();
                        assert!(
                            themed.contains(&format!(
                                "[{paint}=\"#{color}\"]{{{paint}:light-dark(#{color},"
                            )),
                            "{paint} #{color} ignores the theme"
                        );
                    }
                }
            },
        );
    }

    #[test]
    fn network_labels_keep_literal_and_complete_expression_sources() {
        let text = "<&>\" #import \"evil.typ\"";
        let label = NetworkLabel::new("tensor", "Tensor", text);
        assert_eq!(label.source, LabelSource::text(text));
        let atom = Atom::num(2) + Atom::var(symbol!("network_mathml_tests::x"));
        let mut label = NetworkLabel::new("scalar", "Scalar", "");
        let settings = TensorDisplaySettings::default();
        let notation = NetworkNotation {
            settings: &settings,
            aliases: IndexAliases::default(),
        };
        label.atom(&atom, &notation);
        assert!(
            label
                .source
                .mathml
                .contains(r#"<mo form="infix">+</mo><mi>x</mi>"#),
            "{}",
            label.source.mathml
        );
        assert!(label.source.mathml.contains("<mn>2</mn>"));
        assert!(label.source.typst.as_deref().unwrap().starts_with('$'));
        assert!(!label.source.mathml.contains("<math"));

        let large = Atom::var(
            SymbolBuilder::new(NamespacedSymbol::parse(&format!(
                "network_mathml_tests::{}",
                "x".repeat(5000)
            )))
            .build()
            .unwrap(),
        );
        label.atom(&large, &notation);
        assert_eq!(label.source.mathml, LabelSource::text(&label.value).mathml);
        assert!(label.source.typst.is_some());
    }

    #[test]
    fn network_aliases_are_shared_without_rewriting_source_atoms() {
        let head = SymbolBuilder::new(wrap_symbol!("gammalooprs::hedge"))
            .with_tags([SPENSO_TAG.index.clone()])
            .build()
            .unwrap();
        let index = |edge| {
            FunctionBuilder::new(head)
                .add_arg(Atom::num(edge))
                .add_arg(Atom::num(1))
                .finish()
        };
        let rep = LibraryRep::from(Minkowski {});
        let tensor = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("network_mathml_tests::T"))
            .add_arg(rep.to_symbolic([Atom::num(4), index(0)]))
            .add_arg(rep.to_symbolic([Atom::num(4), index(1)]))
            .finish();
        let original = tensor.to_canonical_string();
        let aliases = IndexAliases::for_atom(&tensor, "alphabet");
        assert_eq!(aliases.entries.len(), 2);
        let settings = TensorDisplaySettings::default();
        let mut notation = NetworkNotation {
            settings: &settings,
            aliases,
        };
        let mut label = NetworkLabel::new("tensor", "Tensor", "");
        label.atom(&tensor, &notation);
        // hedge(0, 1) and hedge(1, 1) take the first two letters, without subscripts.
        for name in ["𝜇", "𝜈"] {
            assert!(
                label.source.mathml.contains(&format!(">{name}</mi>")),
                "{}",
                label.source.mathml
            );
        }
        assert!(
            !label.source.mathml.contains("<msub>"),
            "{}",
            label.source.mathml
        );
        assert!(!label.source.mathml.contains("hedge"));
        assert_eq!(tensor.to_canonical_string(), original);

        // A decoded index which cannot be exported must decline the entire
        // label offer, rather than silently displaying its encoded identity.
        let aliases = &mut notation.aliases;
        let key = aliases.entries.keys().next().unwrap().clone();
        aliases.entries.remove(&key);
        let source = Atom::var(
            SymbolBuilder::new(NamespacedSymbol::parse(&format!(
                "network_mathml_tests::{}",
                "s".repeat(5000)
            )))
            .build()
            .unwrap(),
        );
        aliases.source_indices.insert(key, source);
        label.atom(&tensor, &notation);
        assert_eq!(label.source.mathml, LabelSource::text(&label.value).mathml);
        assert_eq!(tensor.to_canonical_string(), original);
    }

    #[test]
    fn mathml_network_scene_preserves_topology_styles_and_inspection() {
        let source = LabelSource::text("A <&>");
        let snapshot = json!({
            "root": 19,
            "nodes": [
                {"id": 19, "kind": "operator", "label-mathml": "<mo>∏</mo>", "label-typst": "$product$", "inspection": {"title": "Product", "summary": "2 inputs"}},
                {"id": 7, "kind": "tensor", "label-mathml": source.mathml, "label-typst": source.typst, "inspection": {"title": "Tensor", "properties": [["Rank", "1"]]}},
            ],
            "edges": [
                {"id": 23, "source": [7, 31], "sink": [19, 47], "tree": true, "orientation": "default", "label-mathml": null, "label-typst": null, "inspection": {"title": "Dependency"}},
                {"id": 41, "source": [7, 53], "sink": null, "tree": false, "orientation": "reversed", "label-mathml": "<mi>μ</mi>", "label-typst": "$mu$", "inspection": {"title": "Free tensor slot"}},
            ],
        });
        let before = snapshot.clone();
        let scene = SpensoNet::network_scene(&snapshot).unwrap();
        assert_eq!(snapshot, before);
        assert_eq!(
            scene
                .graph
                .nodes
                .iter()
                .map(|node| node.name.as_deref())
                .collect::<Vec<_>>(),
            vec![Some("n19"), Some("n7")]
        );
        let edge = &scene.graph.edges[0];
        assert_eq!(
            (
                edge.source.as_ref().unwrap().node,
                edge.source.as_ref().unwrap().id
            ),
            (1, Some(31))
        );
        assert_eq!(
            (
                edge.sink.as_ref().unwrap().node,
                edge.sink.as_ref().unwrap().id
            ),
            (0, Some(47))
        );
        assert_eq!(scene.graph.edges[1].source.as_ref().unwrap().id, Some(53));
        assert!(scene.graph.edges[1].sink.is_none());
        assert_eq!(scene.layout_edges, Some(vec![0]));
        assert_eq!(scene.layout["layout-roots"], json!([0]));
        assert_eq!(scene.pages[1], source);
        assert_eq!(scene.pages[2].mathml, "<mi>μ</mi>");
        assert_eq!(scene.pages[2].typst.as_deref(), Some("$mu$"));
        assert_eq!(scene.nodes[0].fill, "#f5f5f5");
        assert_eq!(scene.nodes[1].fill, "#ffffff");
        assert_eq!(scene.edges[0].stroke.paint, "#555555");
        assert_eq!(scene.edges[1].stroke.paint, "#7f95b8");
        assert_eq!(scene.nodes[0].details.get("title"), Some(&json!("Product")));
        assert_eq!(
            scene.nodes[1].details.get("properties"),
            Some(&json!([["Rank", "1"]]))
        );
        assert_eq!(scene.edges[1].details.get("edge"), Some(&json!(41)));
        assert_eq!(scene.edges[1].details.get("source-hedge"), Some(&json!(53)));
    }
}
