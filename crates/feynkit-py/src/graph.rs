use feynkit_kinematics::symbols as kinematics_symbols;
use linnet_render_py::PyDiagramView;
use linnet_render_py::PyRenderSettings;
use linnet_render_py::typst_export;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use feynkit_generator::FeynmanDiagramRulesExt;
use feynkit_graph::expressions::{GraphExpressions, PropagatorSymbols};
use feynkit_graph::symbols;
use feynkit_graph::{
    DiagramCut, DiagramCutSide, DiagramEdge, DiagramEndpoint, DiagramError, DiagramHalfEdge,
    DiagramThresholdCandidate, DiagramVertex, EdgeId, FeynmanDiagram, LoopMomentumBasis,
    MomentumSignature, NumeratorInterface, VertexId,
};
use feynkit_model::Model;
use feynkit_tensor::FeynmanDiagramTensorExt;
use idenso::tensor::SymbolicTensor;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{EdgeIndex, Flow, Hedge};
use linnet::half_edge::subgraph::{Inclusion, ModifySubSet, SuBitGraph, SubSetLike, SubSetOps};
use linnet::half_edge::tree::SimpleTraversalTree;
use pyo3::exceptions::{PyIndexError, PyTypeError, PyValueError};
use pyo3::prelude::{
    Bound, FromPyObject, IntoPyObject, Py, PyAnyMethods, PyModuleMethods, PyRef, PyResult, Python,
    pyclass, pymethods,
};
use pyo3::types::{PyAny, PyModule};
use pyo3::{PyTraverseError, PyVisit};
use spenso::structure::partial::PartialStructure;
use spynso3::expression::TensorExpression;
use spynso3::structure::SpensoName;
use symbolica::api::python::{
    ConvertibleToExpression, ConvertibleToPattern, ConvertibleToReplaceWith, PythonExpression,
    PythonReplacement,
};
use symbolica::atom::{Atom, AtomCore};
use symbolica::id::{ReplaceWith, Replacement};
use symbolica::{function, symbol};

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_methods_from_python, gen_stub_pyclass, gen_stub_pymethods};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::inventory::submit;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::{PyStubType, TypeInfo};

use crate::cff::{PyCffRepresentation, PyCutPropagator};
use crate::display;
use crate::error;
use crate::integrals::PyIntegralFamily;
use crate::kinematics::{PyFourMomentum, PyKinematics, PyThreeMomentum};
use crate::ltd::PyLtdRepresentation;
use crate::model::{PyModel, PyParticle, PyPropagator};
use crate::render_settings::PyDiagramStyle;
use crate::tensor::PyTensorReducer;

#[cfg(feature = "linnet-python")]
use crate::graph_interop::LinnetCache;

/// An interaction point in a Feynman diagram.
///
/// External states belong to edges; every public vertex references an interaction.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep, graph
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> result = process.generate_diagrams(loops=1, one_pi="loops", self_energies="all", tadpoles="all", snails="massless", name_prefix="D")
/// >>> diagram = result.diagrams[0]
/// >>> vertex = diagram.vertices[0]
/// >>> interaction = model.vertex_rule(vertex.interaction)
/// >>> factor = vertex.numerator_expression()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "DiagramVertex",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyDiagramVertex {
    /// Return this vertex's integer ID within the diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramVertex`` class example:
    ///
    /// >>> vertices_by_id = {item.id: item for item in diagram.vertices}
    #[pyo3(get)]
    id: usize,
    inner: DiagramVertex,
    model: Arc<Model>,
    diagram: Arc<FeynmanDiagram>,
}

impl PyDiagramVertex {
    /// Stable IDs of the diagram edges attached to this vertex, in edge order.
    /// A self-loop appears once.
    fn incident_edges(&self) -> Vec<usize> {
        let vertex = Some(VertexId(self.id));
        self.diagram
            .edges()
            .filter(|(_, endpoints, _)| endpoints.source == vertex || endpoints.target == vertex)
            .map(|(edge, _, _)| edge.0)
            .collect()
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyDiagramVertex {
    /// Return the stable vertex label stored in the diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramVertex`` class example:
    ///
    /// >>> vertex_names = [item.name for item in diagram.vertices]
    #[getter]
    fn name(&self) -> &str {
        &self.inner.name
    }

    /// Return the interaction name.
    ///
    /// Raises :class:`DiagramError` for an incomplete imported diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramVertex`` class example:
    ///
    /// >>> vertex = diagram.vertices[0]
    /// >>> rule = model.vertex_rule(vertex.interaction)
    #[getter]
    fn interaction(&self) -> PyResult<String> {
        let interaction = self.inner.interaction.ok_or_else(|| {
            error::DiagramError::new_err(format!(
                "vertex {} has no interaction annotation",
                self.id
            ))
        })?;
        self.model
            .vertex_rule_by_id(interaction)
            .map(|rule| rule.name.clone())
            .map_err(error::model)
    }

    /// Return the symbolic numerator annotation as source text.
    ///
    /// Raises :class:`DiagramError` when the diagram does not carry an
    /// instantiated Feynman-rule numerator for this vertex.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramVertex`` class example:
    ///
    /// >>> source_text = vertex.numerator
    /// >>> factor = vertex.numerator_expression()
    #[getter]
    fn numerator(&self) -> PyResult<String> {
        Ok(NumeratorInterface::export(&self.inner.numerator)
            .0
            .to_plain_string())
    }

    /// Return the numerator annotation as a Spenso TensorExpression.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramVertex`` class example:
    ///
    /// >>> vertex = diagram.vertices[0]
    /// >>> vertex_factor = vertex.numerator_expression()
    /// >>> weighted_vertex_factor = diagram.overall_factor_expression() * vertex_factor
    fn numerator_expression(&self, py: Python<'_>) -> PyResult<Py<TensorExpression>> {
        TensorExpression::from_structured(py, self.inner.numerator.as_ref().clone())
    }

    /// Return a concise, unambiguous description of the vertex.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramVertex`` class example:
    ///
    /// >>> vertex = diagram.vertices[0]
    /// >>> print(vertex)  # includes its external state or interaction rule
    fn __repr__(&self) -> String {
        format!(
            "DiagramVertex(id={}, name={:?}, interaction={:?})",
            self.id, self.inner.name, self.inner.interaction
        )
    }

    /// Render the vertex label, interaction rule, and incident edges as a notebook card.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramVertex`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(vertex)
    /// >>> assert "Incident edges" in vertex._repr_html_()
    fn _repr_html_(&self) -> PyResult<String> {
        let mut rows = Vec::new();
        if !self.inner.name.is_empty() {
            rows.push(("Label", display::escape_html(&self.inner.name)));
        }
        let interaction = match self.inner.interaction {
            Some(rule) => display::escape_html(
                &self
                    .model
                    .vertex_rule_by_id(rule)
                    .map_err(error::model)?
                    .name,
            ),
            None => "none".to_owned(),
        };
        rows.push(("Interaction", interaction));
        rows.push(("Incident edges", id_list(&self.incident_edges())));
        Ok(display::record_html(
            "DiagramVertex",
            &format!("Vertex {}", self.id),
            &rows,
        ))
    }

    /// Write the vertex summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramVertex`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(vertex)
    ///
    /// Parameters
    /// ----------
    /// pretty : Any
    ///     The IPython pretty-printer object.
    /// cycle : bool
    ///     Whether this object is part of a recursive formatting cycle.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "...".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// A particle propagator joining two vertices in a Feynman diagram.
///
/// Edges retain their particle identity, endpoints, flow direction, and an
/// symbolic numerator contribution when Feynman rules have been instantiated.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep, graph
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> result = process.generate_diagrams(loops=1, one_pi="loops", self_energies="all", tadpoles="all", snails="massless", name_prefix="D")
/// >>> diagram = result.diagrams[0]
/// >>> edge = diagram.internal_edges[0]
/// >>> endpoints = (edge.source, edge.target)
/// >>> particle = edge.particle
/// >>> factor = edge.numerator_expression()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "DiagramEdge",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyDiagramEdge {
    /// Return this edge's integer ID within the diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> numerators = {line.id: line.numerator_expression() for line in diagram.internal_edges}
    #[pyo3(get)]
    id: usize,
    /// Return the source interaction ID, or None at a dangling sink.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> edge = diagram.internal_edges[0]
    /// >>> vertices = {vertex.id: vertex for vertex in diagram.vertices}
    /// >>> source_vertex = vertices[edge.source]
    #[pyo3(get)]
    source: Option<usize>,
    /// Return the target interaction ID, or None at a dangling source.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> edge = diagram.internal_edges[0]
    /// >>> vertices = {vertex.id: vertex for vertex in diagram.vertices}
    /// >>> target_vertex = vertices[edge.target]
    #[pyo3(get)]
    target: Option<usize>,
    inner: DiagramEdge,
    model: Arc<Model>,
    diagram: Arc<FeynmanDiagram>,
    owner: Arc<()>,
}

impl PyDiagramEdge {
    fn basis<'a>(
        &'a self,
        lmb: Option<&'a PyLoopMomentumBasis>,
    ) -> PyResult<&'a LoopMomentumBasis> {
        match lmb {
            Some(basis) if !Arc::ptr_eq(&basis.owner, &self.owner) => Err(
                error::DiagramError::new_err("momentum basis belongs to a different diagram"),
            ),
            Some(basis) => Ok(&basis.inner),
            None => Ok(self.diagram.loop_momentum_basis()),
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyDiagramEdge {
    /// The model particle, including symbolic mass, width parameter, spin and charge.
    ///
    /// >>> edge.particle.mass
    /// >>> edge.particle.width_parameter
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> assert edge.particle.name == edge.particle_name
    #[getter]
    fn particle(&self) -> PyParticle {
        PyParticle::new(self.inner.particle, Arc::clone(&self.model))
    }

    /// The model propagator template for an internal physical line, or None.
    ///
    /// Template expressions retain model placeholders. Use numerator_expression()
    /// and denominator_expression() for the instantiated diagram factors.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> propagator = edge.propagator
    #[getter]
    fn propagator(&self) -> PyResult<Option<PyPropagator>> {
        if self.is_external() || self.is_dummy() || self.is_dangling() {
            return Ok(None);
        }
        let particle = self
            .model
            .particle_by_id(self.inner.particle)
            .map_err(error::model)?;
        Ok(self
            .model
            .particle_propagator(particle)
            .map_err(error::model)?
            .map(|(id, _)| PyPropagator::new(id, Arc::clone(&self.model))))
    }

    /// Return this edge's tagged q² - m² denominator as a scalar TensorExpression.
    ///
    /// Uses the shared diagram denominator builder, excluding widths, iε and custom
    /// UFO formulas. External, dummy and dangling lines raise DiagramError.
    /// Signed power and dimension follow FeynmanDiagram.denominator_expression().
    /// ``in_lmb=True`` uses the stored basis; an explicit ``lmb`` takes precedence.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> edge = diagram.internal_edges[0]
    /// >>> denominator = edge.denominator_expression(in_lmb=True)
    ///
    /// Parameters
    /// ----------
    /// power : int, optional
    ///     Signed propagator power; defaults to one.
    /// dimension : Expression or int or None, optional
    ///     Lorentz dimension; defaults to the shared symbolic dimension.
    /// in_lmb : bool, optional
    ///     Route through the diagram's stored loop-momentum basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit basis from this diagram, overriding ``in_lmb``.
    #[pyo3(signature = (*, power=1, dimension=None, in_lmb=false, lmb=None))]
    fn denominator_expression(
        &self,
        py: Python<'_>,
        power: isize,
        dimension: Option<ConvertibleToExpression>,
        in_lmb: bool,
        lmb: Option<&PyLoopMomentumBasis>,
    ) -> PyResult<Py<TensorExpression>> {
        if self.is_external() || self.is_dummy() || self.is_dangling() {
            return Err(error::DiagramError::new_err(format!(
                "edge {} is not an internal propagator",
                self.id
            )));
        }
        let mut hedges = SuBitGraph::empty(self.diagram.underlying().n_hedges());
        for endpoint in [DiagramEndpoint::Source, DiagramEndpoint::Target] {
            let half = DiagramHalfEdge {
                edge: feynkit_graph::EdgeId(self.id),
                endpoint,
            };
            hedges.add(
                self.diagram
                    .half_edge_id(half)
                    .expect("internal edge has both endpoints"),
            );
        }
        let region = PyFeynmanDiagram {
            inner: Arc::clone(&self.diagram),
            #[cfg(feature = "linnet-python")]
            linnet: LinnetCache::default(),
            owner: Arc::clone(&self.owner),
            selected_region: Some(DiagramSelection {
                hedges,
                isolated: BTreeSet::new(),
            }),
        };
        region.denominator_expression(
            py,
            Some(BTreeMap::from([(self.id, power)])),
            dimension,
            in_lmb,
            lmb,
        )
    }

    /// Return this physical edge's symbolic energy component before momentum routing.
    ///
    /// Use this scalar expression to build polynomial numerators for CFF energy integration.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> energy = edge.energy_expression()
    /// >>> quadratic = energy ** 2
    fn energy_expression(&self) -> PyResult<PythonExpression> {
        if self.is_dummy() {
            return Err(error::DiagramError::new_err("dummy edges have no momentum"));
        }
        let symbols = PropagatorSymbols {
            momentum: kinematics_symbols::momentum(),
            denominator: feynkit_graph::symbols::denominator(),
        };
        Ok(symbols.energy(EdgeIndex(self.id)).into())
    }

    /// Return the oriented edge momentum as a rank-one Minkowski TensorExpression.
    ///
    /// The default is Q(edge, mink(D)). With ``in_lmb=True``, return its linear
    /// combination of loop and external momenta. An explicit ``lmb`` from this
    /// diagram takes precedence. Dummy edges have no momentum and raise DiagramError.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> momentum = edge.momentum_expression(dimension=4, in_lmb=True)
    ///
    /// Parameters
    /// ----------
    /// dimension : Expression or int or None, optional
    ///     Lorentz dimension; defaults to the shared symbolic dimension.
    /// in_lmb : bool, optional
    ///     Route through the diagram's stored loop-momentum basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit basis from this diagram, overriding ``in_lmb``.
    #[pyo3(signature = (*, dimension=None, in_lmb=false, lmb=None))]
    fn momentum_expression(
        &self,
        py: Python<'_>,
        dimension: Option<ConvertibleToExpression>,
        in_lmb: bool,
        lmb: Option<&PyLoopMomentumBasis>,
    ) -> PyResult<Py<TensorExpression>> {
        if self.is_dummy() {
            return Err(error::DiagramError::new_err("dummy edges have no momentum"));
        }
        let dimension = match dimension {
            Some(dimension) => dimension
                .to_expression()
                .expr
                .as_view()
                .try_into()
                .map_err(error::dimension_argument)?,
            None => feynkit_graph::symbols::dimension().into(),
        };
        let symbols = PropagatorSymbols {
            momentum: kinematics_symbols::momentum(),
            denominator: feynkit_graph::symbols::denominator(),
        };
        let momentum =
            symbols.momentum(linnet::half_edge::involution::EdgeIndex(self.id), dimension);
        let tensor = TensorExpression::from_atom_interface(py, momentum.clone(), None)?;
        if in_lmb || lmb.is_some() {
            let routed = self.basis(lmb)?.route_expression(&momentum);
            TensorExpression::preserving_interface(&tensor.borrow(py), py, routed)
        } else {
            Ok(tensor)
        }
    }

    /// Return integer loop and external momentum coefficients in the selected basis.
    ///
    /// Defaults to the diagram's stored basis. Dummy edges have no signature.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> edge.momentum_signature().loops
    /// >>> edge.momentum_signature().external
    ///
    /// Parameters
    /// ----------
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit basis from this diagram; defaults to its stored basis.
    #[pyo3(signature = (*, lmb=None))]
    fn momentum_signature(
        &self,
        lmb: Option<&PyLoopMomentumBasis>,
    ) -> PyResult<PyMomentumSignature> {
        self.basis(lmb)?
            .edge_signatures
            .get(&feynkit_graph::EdgeId(self.id))
            .cloned()
            .map(Into::into)
            .ok_or_else(|| {
                error::DiagramError::new_err("edge has no momentum signature in this basis")
            })
    }

    /// Return the external-leg index.
    ///
    /// Raises :class:`DiagramError` for an internal edge. Use
    /// :attr:`is_external` before accessing external-state metadata.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> external_labels = [(edge.id, edge.external_index) for edge in diagram.external_edges]
    #[getter]
    fn external_index(&self) -> PyResult<usize> {
        self.inner
            .external
            .as_ref()
            .map(|leg| leg.index)
            .ok_or_else(|| {
                error::DiagramError::new_err(format!("edge {} is not external", self.id))
            })
    }

    /// Return ``"incoming"`` or ``"outgoing"`` for an external edge.
    ///
    /// Raises :class:`DiagramError` for an internal edge.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> states = [(line.id, line.external_state) for line in diagram.external_edges]
    #[getter]
    fn external_state(&self) -> PyResult<&'static str> {
        self.inner
            .external
            .as_ref()
            .map(|leg| match leg.state {
                feynkit_graph::ExternalState::Incoming => "incoming",
                feynkit_graph::ExternalState::Outgoing => "outgoing",
            })
            .ok_or_else(|| {
                error::DiagramError::new_err(format!("edge {} is not external", self.id))
            })
    }

    /// Report whether this edge represents an external particle state.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> external_edges = [edge for edge in diagram.edges if edge.is_external]
    #[getter]
    fn is_external(&self) -> bool {
        self.inner.external.is_some()
    }

    /// Return the shared sewing identity of an external momentum carrier.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> connections = [(line.id, line.external_connection) for line in diagram.edges]
    #[getter]
    fn external_connection(&self) -> Option<usize> {
        self.inner.external.as_ref().map(|leg| leg.connection)
    }

    /// Return the external-state label retained during finalization.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> labels = [line.external_name for line in diagram.external_edges]
    #[getter]
    fn external_name(&self) -> Option<String> {
        self.inner.external.as_ref().map(|leg| leg.name.clone())
    }

    /// Report whether this line is a dummy graph attachment.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> physical_lines = [line for line in diagram.edges if not line.is_dummy]
    #[getter]
    fn is_dummy(&self) -> bool {
        self.inner.is_dummy
    }

    /// Report whether this line has only one incident interaction vertex.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> dangling_lines = [line for line in diagram.edges if line.is_dangling]
    #[getter]
    fn is_dangling(&self) -> bool {
        self.source.is_none() || self.target.is_none()
    }

    /// Return the particle name associated with this propagator edge.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> assert edge.particle_name == "phi"
    #[getter]
    fn particle_name(&self) -> PyResult<String> {
        self.model
            .particle_by_id(self.inner.particle)
            .map(|particle| particle.name.clone())
            .map_err(error::model)
    }

    /// Return the PDG code of the particle carried by this edge.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> edge = diagram.edges[0]
    /// >>> edge.particle.pdg_code == edge.particle_pdg
    /// True
    #[getter]
    fn particle_pdg(&self) -> PyResult<i64> {
        self.model
            .particle_by_id(self.inner.particle)
            .map(|particle| particle.pdg_code)
            .map_err(error::model)
    }

    /// Report whether the edge carries an oriented particle-flow arrow.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> fermion_edges = [edge for edge in diagram.edges if edge.directed]
    #[getter]
    fn directed(&self) -> bool {
        self.inner.directed
    }

    /// Return the symbolic numerator annotation as source text.
    ///
    /// Raises :class:`DiagramError` for an incomplete imported diagram that has
    /// no instantiated propagator numerator.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> source_text = edge.numerator
    /// >>> factor = edge.numerator_expression()
    #[getter]
    fn numerator(&self) -> PyResult<String> {
        Ok(NumeratorInterface::export(&self.inner.numerator)
            .0
            .to_plain_string())
    }

    /// Return the numerator annotation as a Spenso TensorExpression.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> edge = diagram.edges[0]
    /// >>> propagator_factor = edge.numerator_expression()
    /// >>> weighted_propagator = diagram.overall_factor_expression() * propagator_factor
    fn numerator_expression(&self, py: Python<'_>) -> PyResult<Py<TensorExpression>> {
        TensorExpression::from_structured(py, self.inner.numerator.as_ref().clone())
    }

    /// Return a concise description of the edge and its endpoints.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> edge = diagram.edges[0]
    /// >>> print(edge)  # shows particle identity, endpoints, and flow direction
    fn __repr__(&self) -> String {
        let connector = if self.inner.directed { "->" } else { "--" };
        let particle = self
            .model
            .particle_by_id(self.inner.particle)
            .expect("diagram particle IDs are model-validated");
        format!(
            "DiagramEdge(id={}, {:?}{}{:?}, particle={:?}, pdg={})",
            self.id, self.source, connector, self.target, particle.name, particle.pdg_code,
        )
    }

    /// Render the particle, endpoints, and external or cut status as a notebook card.
    ///
    /// Dangling endpoints are shown as ``external``. External legs show their
    /// state and leg index, and edges crossed by physical cuts list those cuts.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(edge)
    /// >>> assert "Endpoints" in edge._repr_html_()
    fn _repr_html_(&self) -> PyResult<String> {
        let particle = self
            .model
            .particle_by_id(self.inner.particle)
            .map_err(error::model)?;
        let endpoint =
            |vertex: Option<usize>| vertex.map_or_else(|| "external".to_owned(), |v| v.to_string());
        let mut rows = vec![
            (
                "Particle",
                format!(
                    "<math display=\"inline\">{}</math> <code>{}</code>",
                    display::particle_mathml(particle),
                    display::escape_html(&particle.name)
                ),
            ),
            ("PDG code", particle.pdg_code.to_string()),
            (
                "Endpoints",
                format!(
                    "{} \u{2192} {}",
                    endpoint(self.source),
                    endpoint(self.target)
                ),
            ),
        ];
        if let Some(leg) = &self.inner.external {
            let state = self.external_state()?;
            let description = if leg.name.is_empty() {
                format!("{state} leg {}", leg.index)
            } else {
                format!(
                    "{state} leg {} \u{b7} {}",
                    leg.index,
                    display::escape_html(&leg.name)
                )
            };
            rows.push(("External state", description));
        }
        if self.inner.is_dummy {
            rows.push(("Dummy attachment", "yes".to_owned()));
        }
        let cuts = self
            .diagram
            .cuts()
            .iter()
            .enumerate()
            .filter(|(_, cut)| cut.cut.iter().any(|half| half.edge.0 == self.id))
            .map(|(index, _)| index.to_string())
            .collect::<Vec<_>>();
        if !cuts.is_empty() {
            rows.push(("Crossed by cuts", cuts.join(", ")));
        }
        Ok(display::record_html(
            "DiagramEdge",
            &format!("Edge {}", self.id),
            &rows,
        ))
    }

    /// Write the edge summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramEdge`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(edge)
    ///
    /// Parameters
    /// ----------
    /// pretty : Any
    ///     The IPython pretty-printer object.
    /// cycle : bool
    ///     Whether this object is part of a recursive formatting cycle.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "...".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// One amplitude region of a physical cut, with generation metadata.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep, graph
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> result = process.cross_section(loops=1, self_energies="all", tadpoles="all", snails="massless", cuts=hep.diagram.Cuts(blobs=hep.diagram.Range.exact(1), spectators=hep.diagram.Range.exact(0)), name_prefix="D")
/// >>> diagram = result.diagrams[0]
/// >>> cut = diagram.cuts[0]
/// >>> side = cut.left
/// >>> side_numerator = side.subgraph.numerator_expression()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "DiagramCutSide",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyDiagramCutSide {
    diagram: Py<PyFeynmanDiagram>,
    inner: DiagramCutSide,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyDiagramCutSide {
    /// Return a physics view of this amplitude side, retaining its original diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramCutSide`` class example:
    ///
    /// >>> side_numerator = side.subgraph.numerator_expression()
    #[getter]
    fn subgraph(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.diagram
            .borrow(py)
            .half_edge_selection(py, &self.inner.half_edges)
    }
    /// Return coupling powers of this amplitude side.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramCutSide`` class example:
    ///
    /// >>> orders = side.coupling_orders
    #[getter]
    fn coupling_orders(&self) -> BTreeMap<String, usize> {
        self.inner.coupling_orders.clone()
    }
    /// Return the number of loops in this amplitude side.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramCutSide`` class example:
    ///
    /// >>> assert side.loop_count == 0  # tree amplitude on this side
    #[getter]
    fn loop_count(&self) -> usize {
        self.inner.loop_count
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.diagram)
    }
}

/// A generated physical final-state cut; each side retains its physics metadata.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep, graph
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> result = process.cross_section(loops=1, self_energies="all", tadpoles="all", snails="massless", cuts=hep.diagram.Cuts(blobs=hep.diagram.Range.exact(1), spectators=hep.diagram.Range.exact(0)), name_prefix="D")
/// >>> diagram = result.diagrams[0]
/// >>> cut = diagram.cuts[0]
/// >>> factors = cut.propagators()
/// >>> assert len(factors) == len(cut.edges)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "DiagramCut",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyDiagramCut {
    diagram: Py<PyFeynmanDiagram>,
    inner: DiagramCut,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyDiagramCut {
    /// Return the left amplitude and its generation metadata.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramCut`` class example:
    ///
    /// >>> left_numerator = cut.left.subgraph.numerator_expression()
    #[getter]
    fn left(&self, py: Python<'_>) -> PyDiagramCutSide {
        PyDiagramCutSide {
            diagram: self.diagram.clone_ref(py),
            inner: self.inner.left.clone(),
        }
    }
    /// Return the right amplitude and its generation metadata.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramCut`` class example:
    ///
    /// >>> right_numerator = cut.right.subgraph.numerator_expression()
    #[getter]
    fn right(&self, py: Python<'_>) -> PyDiagramCutSide {
        PyDiagramCutSide {
            diagram: self.diagram.clone_ref(py),
            inner: self.inner.right.clone(),
        }
    }
    /// Return the oriented crossing half-edges as a reusable selection.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramCut`` class example:
    ///
    /// >>> crossing_region = cut.subgraph
    #[getter]
    fn subgraph(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.diagram
            .borrow(py)
            .half_edge_selection(py, &self.inner.cut)
    }
    /// Return the crossing particle lines in their stored cut order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramCut`` class example:
    ///
    /// >>> cut_edge_ids = [edge.id for edge in cut.edges]
    #[getter]
    fn edges(&self, py: Python<'_>) -> Vec<PyDiagramEdge> {
        let edges = self.diagram.borrow(py).whole().edges();
        self.inner
            .cut
            .iter()
            .map(|half| edges[half.edge.0].clone())
            .collect()
    }
    /// Return physical final-state particles in the stored cut-edge order.
    ///
    /// The finalized left side contains the incoming initial-state endpoints.
    /// A source-oriented cut line carries its stored species into the final
    /// state; a target-oriented line carries its antiparticle. Momentum
    /// orientations use the same left-to-right positive-energy routing.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramCut`` class example:
    ///
    /// >>> cut_particles = cut.particles
    #[getter]
    fn particles(&self, py: Python<'_>) -> PyResult<Vec<PyParticle>> {
        let diagram = self.diagram.borrow(py);
        let model = diagram.inner.model_arc();
        Ok(diagram
            .inner
            .cut_particles(&self.inner)
            .map_err(error::diagram)?
            .into_iter()
            .map(|particle| PyParticle::new(particle, Arc::clone(&model)))
            .collect())
    }

    /// Orient crossing lines from the left side to the right side.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramCut`` class example:
    ///
    /// >>> cut_directions = cut.orientations
    #[getter]
    fn orientations(&self) -> BTreeMap<usize, i32> {
        self.inner
            .cut
            .iter()
            .map(|half| {
                (
                    half.edge.0,
                    match half.endpoint {
                        DiagramEndpoint::Source => 1,
                        DiagramEndpoint::Target => -1,
                    },
                )
            })
            .collect()
    }
    /// Return stored edge momenta in the diagram's selected routing.
    /// Multiply by :attr:`orientations` for momenta directed from left to right.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramCut`` class example:
    ///
    /// >>> cut_momenta = cut.momentum_signatures
    #[getter]
    fn momentum_signatures(&self, py: Python<'_>) -> BTreeMap<usize, PyMomentumSignature> {
        let diagram = self.diagram.borrow(py);
        self.inner
            .cut
            .iter()
            .map(|half| {
                (
                    half.edge.0,
                    diagram.inner.loop_momentum_basis().edge_signatures[&half.edge]
                        .clone()
                        .into(),
                )
            })
            .collect()
    }
    /// Construct the oriented cut-propagator distributions, separately from
    /// the remaining numerator, uncut propagators, and global factors.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramCut`` class example:
    ///
    /// >>> factors = diagram.cuts[0].propagators(edge_powers={2: 2})
    /// >>> distributions = [factor.to_expression() for factor in factors]
    ///
    /// Parameters
    /// ----------
    /// edge_powers : mapping[int, int] or None, optional
    ///     Positive propagator powers by diagram edge ID; omitted edges have power one.
    /// prescription : int, optional
    ///     Sign of the imaginary prescription, either +1 or -1.
    /// normalization : Expression or None, optional
    ///     Explicit replacement normalization; defaults to -2*pi*i.
    #[pyo3(signature = (*, edge_powers=None, prescription=1, normalization=None))]
    fn propagators(
        &self,
        edge_powers: Option<BTreeMap<usize, usize>>,
        prescription: i8,
        normalization: Option<ConvertibleToExpression>,
    ) -> PyResult<Vec<PyCutPropagator>> {
        let powers = edge_powers.unwrap_or_default();
        let normalization = normalization.map_or_else(
            || -2 * Atom::var(symbolica::atom::Symbol::PI) * Atom::i(),
            |value| value.to_expression().expr,
        );
        self.inner
            .cut
            .iter()
            .map(|half| {
                let edge = feynkit_cff::EdgeId::new(half.edge.0);
                let inner = feynkit_cff::CutPropagator {
                    energy: feynkit_cff::symbols::energy_atom(edge),
                    on_shell_energy: feynkit_cff::symbols::on_shell_atom(edge),
                    power: powers.get(&half.edge.0).copied().unwrap_or(1),
                    orientation: match half.endpoint {
                        DiagramEndpoint::Source => 1,
                        DiagramEndpoint::Target => -1,
                    },
                    prescription,
                    normalization: normalization.clone(),
                };
                inner.validate().map_err(error::cff)?;
                Ok(PyCutPropagator { inner })
            })
            .collect()
    }

    /// Render this physical cut interactively in Marimo, Jupyter, and IPython.
    ///
    /// Draws hollow left ($L$) vs solid right ($R$) vertices, split cut
    /// propagators, red dashed final-state cut ray + puncture + flag, and blue
    /// initial-state seam rays (or the canonical conformal annulus when
    /// ``view="annulus"`` or ``style=DiagramStyle(annulus=True)``).
    ///
    /// Pass ``live=True`` for direct-drag live ImPrEd WASM layout (in the exact
    /// requested ``view``, with no extra gallery chrome) and ``animate=True``
    /// (or ``view="annulus-animate"``) for smooth strip-to-conformal-annulus animation.
    ///
    /// Examples
    /// --------
    /// >>> view = cut.render(momenta=True)
    /// >>> ann_view = cut.render(view="annulus", momenta=True)
    /// >>> live_view = cut.render(momenta=True, live=True)
    /// >>> anim_view = cut.render(view="annulus", animate=True, momenta=True)
    ///
    /// Parameters
    /// ----------
    /// view : {"strip", "annulus", "annulus-animate"} or None, optional
    ///     Projection mode; defaults to the strip view (or ``style.annulus``).
    /// config : RenderSettings or None, optional
    ///     Immutable layout, drawing, and graph style overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation overrides.
    /// momenta : bool, optional
    ///     Draw routed momentum arrows and labels in the diagram's stored basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit momentum basis from this diagram; also enables momentum display.
    /// live : bool, optional
    ///     Enable direct-drag live ImPrEd WASM layout on the displayed view.
    /// animate : bool, optional
    ///     Animate the conformal strip-to-annulus wrap for cross-section diagrams.
    #[pyo3(signature = (*, view=None, config=None, style=None, momenta=false, lmb=None, live=false, animate=false))]
    #[allow(clippy::too_many_arguments)]
    fn render(
        &self,
        py: Python<'_>,
        view: Option<&str>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        live: bool,
        animate: bool,
    ) -> PyResult<Py<PyAny>> {
        let lower_view = view.map(str::to_ascii_lowercase);
        let view_anim = matches!(
            lower_view.as_deref(),
            Some("annulus-animate" | "annulus_animate" | "animate")
        );
        let want_animate = animate || view_anim;
        let want_annulus = want_animate || matches!(lower_view.as_deref(), Some("annulus"));
        if live || want_animate {
            let owner = self.diagram.borrow(py);
            let base = style
                .cloned()
                .unwrap_or_default()
                .clear_cuts()
                .with_annulus(false);
            let opts = PyDiagramStyle::resolve(Some(&base), momenta || lmb.is_some());
            let scene = owner
                .inner
                .to_cut_scene(&self.inner, lmb.map(|b| &b.inner), &opts)
                .map_err(|err| PyValueError::new_err(err.to_string()))?;
            let svg = scene.metadata_svg();
            let mut trace = scene.live_layout_trace(true).ok();
            if !live && let Some(t) = trace.as_mut() {
                t.impred_state = None;
            }
            let mut gallery = linnest::svg::HtmlGallery::new("Physical cut");
            gallery.options.bare = true;
            gallery.options.columns = 1;
            gallery.options.searchable = false;
            gallery.options.start_annulus = want_annulus && !want_animate;
            gallery.options.animate_annulus = want_animate;
            gallery.push(linnest::svg::HtmlCard {
                id: "cut-0".to_owned(),
                title: "Physical cut".to_owned(),
                section: None,
                subtitle: None,
                tags: Vec::new(),
                views: vec![linnest::svg::HtmlView::new(
                    if want_annulus { "Annulus" } else { "Strip" },
                    svg,
                )],
                trace,
            });
            return Ok(Py::new(py, PyDiagramGallery { inner: gallery })?.into_any());
        }
        let drawing = self.render_view(py, view, config, style, momenta, lmb)?;
        Ok(Py::new(py, drawing)?.into_any())
    }

    /// Export a static SVG of this physical cut with the same options as ``render``.
    ///
    /// Examples
    /// --------
    /// >>> svg = cut.to_svg(momenta=True, browser="chromium")
    ///
    /// Parameters
    /// ----------
    /// view : {"strip", "annulus"} or None, optional
    ///     Projection mode; defaults to the strip view (or ``style.annulus``).
    /// config : RenderSettings or None, optional
    ///     Immutable layout, drawing, and graph style overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation overrides.
    /// momenta : bool, optional
    ///     Draw routed momentum arrows and labels in the diagram's stored basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit momentum basis from this diagram; also enables momentum display.
    /// browser : {"chromium"} or None, optional
    ///     Explicit headless browser for script exports; none is started implicitly.
    #[pyo3(signature = (*, view=None, config=None, style=None, momenta=false, lmb=None, browser=None))]
    #[allow(clippy::too_many_arguments)]
    fn to_svg(
        &self,
        py: Python<'_>,
        view: Option<&str>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        browser: Option<&str>,
    ) -> PyResult<String> {
        let drawing = self.render_view(py, view, config, style, momenta, lmb)?;
        drawing.snapshot(py, browser)?.to_svg()
    }

    /// Export a complete static HTML figure of this physical cut with the same options as ``render``.
    ///
    /// Examples
    /// --------
    /// >>> html = cut.to_html(momenta=True, browser="chromium")
    ///
    /// Parameters
    /// ----------
    /// view : {"strip", "annulus"} or None, optional
    ///     Projection mode; defaults to the strip view (or ``style.annulus``).
    /// config : RenderSettings or None, optional
    ///     Immutable layout, drawing, and graph style overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation overrides.
    /// momenta : bool, optional
    ///     Draw routed momentum arrows and labels in the diagram's stored basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit momentum basis from this diagram; also enables momentum display.
    /// browser : {"chromium"} or None, optional
    ///     Explicit headless browser for script exports; none is started implicitly.
    #[pyo3(signature = (*, view=None, config=None, style=None, momenta=false, lmb=None, browser=None))]
    #[allow(clippy::too_many_arguments)]
    fn to_html(
        &self,
        py: Python<'_>,
        view: Option<&str>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        browser: Option<&str>,
    ) -> PyResult<String> {
        let drawing = self.render_view(py, view, config, style, momenta, lmb)?;
        drawing.snapshot(py, browser)?.to_html()
    }

    /// Render this physical cut interactively in Marimo, Jupyter, and IPython.
    ///
    /// Examples
    /// --------
    /// >>> from IPython.display import display
    /// >>> display(cut)
    ///
    /// Parameters
    /// ----------
    /// include : list[str] or None, optional
    ///     MIME types requested by the frontend; None allows all available types.
    /// exclude : list[str] or None, optional
    ///     MIME types omitted from the frontend response.
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        let view = self.render_view(py, None, None, None, false, None)?;
        view._repr_mimebundle_(py, include, exclude)
    }
}

impl PyDiagramCut {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn render_view(
        &self,
        py: Python<'_>,
        view: Option<&str>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
    ) -> PyResult<PyDiagramView> {
        let diagram = self.diagram.borrow(py);
        if let Some(basis) = lmb
            && !Arc::ptr_eq(&basis.owner, &diagram.owner)
        {
            return Err(error::DiagramError::new_err(
                "momentum basis belongs to a different diagram",
            ));
        }
        let effective_style = PyDiagramStyle::apply_view(style, view)?;
        let options = PyDiagramStyle::resolve(effective_style.as_ref(), momenta || lmb.is_some());
        let scene = diagram
            .inner
            .to_cut_scene(&self.inner, lmb.map(|b| &b.inner), &options)
            .map_err(error::diagram)?;
        let drawing = PyDiagramView::from_scene(py, scene, config)?.map_svg(display::themed_svg)?;
        let html = display::render_diagram_html(&diagram.inner, "<!--linnet-svg-0-->");
        Ok(drawing.with_html(html))
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyDiagramCut {
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.diagram)
    }
}

/// A topology threshold partition, independent of the requested physical final state.
///
/// Examples
/// --------
/// Topology candidates depend on the generated graph and may be empty;
/// physical final-state cuts are available separately through ``diagram.cuts``.
///
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep, graph
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> result = process.cross_section(loops=1, self_energies="all", tadpoles="all", snails="massless", cuts=hep.diagram.Cuts(blobs=hep.diagram.Range.exact(1), spectators=hep.diagram.Range.exact(0)), name_prefix="D")
/// >>> diagram = result.diagrams[0]
/// >>> cut = diagram.cuts[0]
/// >>> thresholds = diagram.topology_threshold_candidates
/// >>> for threshold in thresholds:
/// ...     crossing_lines = threshold.edges
/// ...     left_region = threshold.left
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "DiagramThresholdCandidate",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyDiagramThresholdCandidate {
    diagram: Py<PyFeynmanDiagram>,
    inner: DiagramThresholdCandidate,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyDiagramThresholdCandidate {
    /// Return the left topology selection.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramThresholdCandidate`` class example:
    ///
    /// >>> left_regions = [candidate.left for candidate in thresholds]
    #[getter]
    fn left(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.diagram
            .borrow(py)
            .half_edge_selection(py, &self.inner.left)
    }
    /// Return the right topology selection.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramThresholdCandidate`` class example:
    ///
    /// >>> right_regions = [candidate.right for candidate in thresholds]
    #[getter]
    fn right(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.diagram
            .borrow(py)
            .half_edge_selection(py, &self.inner.right)
    }
    /// Return the oriented crossing half-edge selection.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramThresholdCandidate`` class example:
    ///
    /// >>> crossing_regions = [candidate.subgraph for candidate in thresholds]
    #[getter]
    fn subgraph(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.diagram
            .borrow(py)
            .half_edge_selection(py, &self.inner.cut)
    }
    /// Return threshold-crossing lines in their stored order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``DiagramThresholdCandidate`` class example:
    ///
    /// >>> crossing_edges = [candidate.edges for candidate in thresholds]
    #[getter]
    fn edges(&self, py: Python<'_>) -> Vec<PyDiagramEdge> {
        let edges = self.diagram.borrow(py).whole().edges();
        self.inner
            .cut
            .iter()
            .map(|half| edges[half.edge.0].clone())
            .collect()
    }
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        visit.call(&self.diagram)
    }
}

/// Integer coefficients expressing one edge momentum in a chosen basis.
///
/// A signature separates coefficients of independent loop momenta from those
/// of external momenta, for example ``-l1 + p2``.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep, graph
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> result = process.generate_diagrams(loops=1, one_pi="loops", self_energies="all", tadpoles="all", snails="massless", name_prefix="D")
/// >>> diagram = result.diagrams[0]
/// >>> basis = diagram.loop_momentum_basis
/// >>> edge_id = basis.loop_edges[0]
/// >>> signature = basis.edge_signatures[edge_id]
/// >>> routing = signature.format_momentum()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "MomentumSignature",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyMomentumSignature {
    inner: MomentumSignature,
}

impl From<MomentumSignature> for PyMomentumSignature {
    fn from(inner: MomentumSignature) -> Self {
        Self { inner }
    }
}

#[derive(FromPyObject)]
enum MomentumInput {
    Three(PyThreeMomentum),
    Four(PyFourMomentum),
}

#[derive(IntoPyObject)]
enum RoutedMomentum {
    Three(PyThreeMomentum),
    Four(PyFourMomentum),
}

#[cfg(feature = "python-stubs")]
impl PyStubType for MomentumInput {
    fn type_input() -> TypeInfo {
        PyThreeMomentum::type_input() | PyFourMomentum::type_input()
    }

    fn type_output() -> TypeInfo {
        PyThreeMomentum::type_output() | PyFourMomentum::type_output()
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for RoutedMomentum {
    fn type_input() -> TypeInfo {
        PyThreeMomentum::type_input() | PyFourMomentum::type_input()
    }

    fn type_output() -> TypeInfo {
        PyThreeMomentum::type_output() | PyFourMomentum::type_output()
    }
}

fn components_close<const N: usize>(left: [f64; N], right: [f64; N]) -> bool {
    left.into_iter().zip(right).all(|(left, right)| {
        let scale = 1.0 + left.abs().max(right.abs());
        (left - right).abs() <= 1.0e-10 * scale
    })
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyMomentumSignature {
    /// Return the integer coefficients of the independent loop momenta.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``MomentumSignature`` class example:
    ///
    /// >>> assert len(signature.loops) == diagram.loop_count
    #[getter]
    fn loops(&self) -> Vec<isize> {
        self.inner.loops.integer_coefficients()
    }

    /// Return the integer coefficients of the external momenta.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``MomentumSignature`` class example:
    ///
    /// >>> external_coefficients = signature.external
    #[getter]
    fn external(&self) -> Vec<isize> {
        self.inner.external.integer_coefficients()
    }

    /// Return loop and external coefficients as a pair of integer lists.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``MomentumSignature`` class example:
    ///
    /// >>> signature = next(iter(basis.edge_signatures.values()))
    /// >>> loops, external = signature.integer_coefficients()
    /// >>> print("loop coefficients:", loops, "external coefficients:", external)
    fn integer_coefficients(&self) -> (Vec<isize>, Vec<isize>) {
        self.inner.integer_coefficients()
    }

    /// Format the signature as a conventional momentum sum.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``MomentumSignature`` class example:
    ///
    /// Print the momentum routing assigned to every propagator:
    ///
    /// >>> for edge_id, signature in basis.edge_signatures.items():
    /// ...     print(edge_id, signature.format_momentum())
    fn format_momentum(&self) -> String {
        self.inner.format_momentum()
    }

    /// Return the conventional momentum sum for ``str(signature)``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``MomentumSignature`` class example:
    ///
    /// >>> signature = next(iter(basis.edge_signatures.values()))
    /// >>> print(f"propagator momentum: {signature}")
    fn __str__(&self) -> String {
        self.inner.format_momentum()
    }

    /// Return an unambiguous momentum-signature summary.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``MomentumSignature`` class example:
    ///
    /// >>> edge_id, signature = next(iter(basis.edge_signatures.items()))
    /// >>> print(f"edge {edge_id}: {signature!r}")
    fn __repr__(&self) -> String {
        format!("MomentumSignature({})", self.inner.format_momentum())
    }

    /// Write the momentum signature to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``MomentumSignature`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(signature)
    ///
    /// Parameters
    /// ----------
    /// pretty : Any
    ///     The IPython pretty-printer object.
    /// cycle : bool
    ///     Whether this object is part of a recursive formatting cycle.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "...".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

/// A consistent routing of independent loop and external momenta.
///
/// Chords of the spanning tree define the loop momenta; every diagram edge is
/// then assigned an integer ``MomentumSignature`` by momentum conservation.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep, graph
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> result = process.generate_diagrams(loops=1, one_pi="loops", self_energies="all", tadpoles="all", snails="massless", name_prefix="D")
/// >>> diagram = result.diagrams[0]
/// >>> basis = diagram.loop_momentum_basis
/// >>> assert len(basis.loop_edges) == diagram.loop_count
/// >>> assignments = basis.edge_signatures
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "LoopMomentumBasis",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyLoopMomentumBasis {
    inner: LoopMomentumBasis,
    owner: Arc<()>,
}

impl PyLoopMomentumBasis {
    pub(crate) fn from_routing(inner: LoopMomentumBasis) -> Self {
        Self {
            inner,
            owner: Arc::new(()),
        }
    }
    fn from_diagram(inner: LoopMomentumBasis, diagram: &PyFeynmanDiagram) -> Self {
        Self {
            inner,
            owner: Arc::clone(&diagram.owner),
        }
    }
}

/// Plain integer IDs of stable diagram edges, preserving their order.
fn edge_ids(edges: &[EdgeId]) -> Vec<usize> {
    edges.iter().map(|id| id.0).collect()
}

/// Comma-separated IDs for notebook displays, or ``none`` when empty.
fn id_list(ids: &[usize]) -> String {
    if ids.is_empty() {
        return "none".to_owned();
    }
    ids.iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(", ")
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyLoopMomentumBasis {
    /// Return the edge identifiers belonging to the spanning tree.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoopMomentumBasis`` class example:
    ///
    /// >>> rerouted = diagram.with_loop_momentum_tree_edges(basis.tree_edges)
    #[getter]
    fn tree_edges(&self) -> Vec<usize> {
        self.inner.tree_edges.iter().map(|id| id.0).collect()
    }

    /// Return the edge identifiers chosen as independent loop momenta.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoopMomentumBasis`` class example:
    ///
    /// >>> basis = diagram.loop_momentum_bases(limit=1)[0]
    /// >>> len(basis.loop_edges) == diagram.loop_count
    /// True
    #[getter]
    fn loop_edges(&self) -> Vec<usize> {
        self.inner.loop_edges.iter().map(|id| id.0).collect()
    }

    /// Return the identifiers of edges attached to external states.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoopMomentumBasis`` class example:
    ///
    /// >>> external_ids = basis.external_edges
    /// >>> external_routings = [basis.edge_signatures[i] for i in external_ids]
    #[getter]
    fn external_edges(&self) -> Vec<usize> {
        self.inner.external_edges.iter().map(|id| id.0).collect()
    }

    /// Return external-edge identifiers fixed by momentum conservation.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoopMomentumBasis`` class example:
    ///
    /// >>> basis = diagram.loop_momentum_bases(limit=1)[0]
    /// >>> set(basis.dependent_externals) <= set(basis.external_edges)
    /// True
    #[getter]
    fn dependent_externals(&self) -> Vec<usize> {
        self.inner
            .dependent_externals
            .iter()
            .map(|id| id.0)
            .collect()
    }

    /// Return momentum signatures keyed by stable diagram edge ID.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoopMomentumBasis`` class example:
    ///
    /// >>> basis = diagram.loop_momentum_bases(limit=1)[0]
    /// >>> momentum_by_edge = {
    /// ...     edge_id: signature.format_momentum()
    /// ...     for edge_id, signature in basis.edge_signatures.items()
    /// ... }
    /// >>> for edge in diagram.edges:
    /// ...     print(edge.particle_name, momentum_by_edge[edge.id])
    #[getter]
    fn edge_signatures(&self) -> BTreeMap<usize, PyMomentumSignature> {
        self.inner
            .edge_signatures
            .iter()
            .map(|(edge, signature)| (edge.0, signature.clone().into()))
            .collect()
    }

    /// Return Symbolica Replacement objects using the same routing as numerical momenta.
    /// Tensor index arguments are retained on every routed vector.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoopMomentumBasis`` class example:
    ///
    /// >>> rules = diagram.loop_momentum_basis.momentum_replacements()
    /// >>> routed = diagram.numerator_expression().to_expression().replace_multiple(rules)
    fn momentum_replacements(&self, py: Python<'_>) -> PyResult<Vec<Py<PyAny>>> {
        self.inner
            .momentum_replacements()
            .into_iter()
            .map(|rule| {
                let pattern = rule.pat.to_atom().map_err(error::DiagramError::new_err)?;
                let ReplaceWith::Pattern(rhs) = rule.rhs else {
                    unreachable!("momentum substitutions are symbolic patterns")
                };
                let pattern = Py::new(py, PythonExpression { expr: pattern })?;
                let pattern = pattern.extract::<ConvertibleToExpression>(py)?;
                let rhs = ConvertibleToReplaceWith::Pattern(ConvertibleToPattern::Held(
                    rhs.yield_owned().into(),
                ));
                // Match the canonical constructor's validation and defaults.
                let replacement = PythonReplacement::new(
                    pattern, rhs, None, None, 0, None, false, true, false, 100,
                )?;
                Py::new(py, replacement).map(Py::into_any)
            })
            .collect()
    }

    /// Express edge momenta in this basis while retaining tensor index arguments.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoopMomentumBasis`` class example:
    ///
    /// >>> routed = basis.route_expression(diagram.numerator_expression().to_expression())
    ///
    /// Parameters
    /// ----------
    /// expression : Expression or number
    ///     Expression with canonical edge momenta to route, or a scalar constant.
    /// loop_momenta : sequence[TensorName] or None, optional
    ///     Vector names in ``loop_edges`` order. None retains indexed ``K`` calls.
    /// external_momenta : sequence[TensorName] or None, optional
    ///     Vector names in ``external_edges`` order, excluding ``dependent_externals``.
    ///     None retains indexed ``P`` calls. Naming also applies to already routed vectors.
    #[gen_stub(skip)]
    #[pyo3(signature = (expression, *, loop_momenta=None, external_momenta=None))]
    fn route_expression(
        &self,
        py: Python<'_>,
        expression: &Bound<'_, PyAny>,
        loop_momenta: Option<Vec<SpensoName>>,
        external_momenta: Option<Vec<SpensoName>>,
    ) -> PyResult<Py<PyAny>> {
        let arguments = symbol!("feynkit_py::routing_ports___");
        let mut replacements = Vec::new();
        for (parameter, names, head, positions) in [
            (
                "loop_momenta",
                loop_momenta,
                kinematics_symbols::loop_momentum(),
                (0..self.inner.loop_edges.len()).collect::<Vec<_>>(),
            ),
            (
                "external_momenta",
                external_momenta,
                kinematics_symbols::external_momentum(),
                self.inner
                    .external_edges
                    .iter()
                    .enumerate()
                    .filter(|(_, edge)| !self.inner.dependent_externals.contains(edge))
                    .map(|(position, _)| position)
                    .collect(),
            ),
        ] {
            let Some(names) = names else { continue };
            if names.len() != positions.len() {
                return Err(PyValueError::new_err(format!(
                    "{parameter} requires {} independent vector names, got {}",
                    positions.len(),
                    names.len(),
                )));
            }
            for (position, name) in positions.into_iter().zip(names) {
                if !name.is_vector() {
                    return Err(PyValueError::new_err(format!(
                        "{parameter} entries must be created with TensorName.vector"
                    )));
                }
                replacements.push(Replacement::new(
                    function!(head, position, arguments).to_pattern(),
                    function!(name.name, arguments).to_pattern(),
                ));
            }
        }
        if let Ok(tensor) = expression.extract::<PyRef<'_, TensorExpression>>() {
            let routed = self
                .inner
                .route_expression(tensor.structured().expression())
                .replace_multiple(replacements);
            return TensorExpression::preserving_interface(&tensor, py, routed).map(Py::into_any);
        }
        let atom = expression
            .extract::<ConvertibleToExpression>()?
            .to_expression()
            .expr;
        let routed = self
            .inner
            .route_expression(&atom)
            .replace_multiple(replacements);
        Py::new(py, PythonExpression { expr: routed }).map(Py::into_any)
    }

    /// Route four-momenta through every diagram edge.
    ///
    /// Examples
    /// --------
    /// Using ``basis`` from the class example; zero external momenta keep this
    /// routing illustration momentum-conserving:
    ///
    /// >>> loop_momentum = hep.FourMomentum(2.0, 1.0, 0.0, 0.0)
    /// >>> external_four_momenta = [hep.FourMomentum(0.0, 0.0, 0.0, 0.0)
    /// ...                          for edge in basis.external_edges]
    /// >>> routed = basis.route([loop_momentum], external_four_momenta)
    /// >>> internal_momentum = routed[basis.loop_edges[0]]
    ///
    /// Parameters
    /// ----------
    /// loop_momenta : sequence[FourMomentum]
    ///     Independent loop momenta in ``basis.loop_edges`` order.
    /// external_momenta : sequence[FourMomentum]
    ///     External momenta in ``basis.external_edges`` order.
    #[gen_stub(skip)]
    fn route(
        &self,
        loop_momenta: Vec<MomentumInput>,
        external_momenta: Vec<MomentumInput>,
    ) -> PyResult<BTreeMap<usize, RoutedMomentum>> {
        let use_four_momenta = loop_momenta
            .iter()
            .chain(&external_momenta)
            .next()
            .map(|momentum| matches!(momentum, MomentumInput::Four(_)))
            .ok_or_else(|| {
                PyTypeError::new_err(
                    "cannot infer momentum dimension when both basis inputs are empty",
                )
            })?;

        if use_four_momenta {
            let loops = loop_momenta
                .into_iter()
                .map(|momentum| match momentum {
                    MomentumInput::Four(momentum) => Ok(momentum.inner),
                    MomentumInput::Three(_) => Err(PyTypeError::new_err(
                        "loop_momenta and external_momenta must use one momentum dimension",
                    )),
                })
                .collect::<PyResult<Vec<_>>>()?;
            let external = external_momenta
                .into_iter()
                .map(|momentum| match momentum {
                    MomentumInput::Four(momentum) => Ok(momentum.inner),
                    MomentumInput::Three(_) => Err(PyTypeError::new_err(
                        "loop_momenta and external_momenta must use one momentum dimension",
                    )),
                })
                .collect::<PyResult<Vec<_>>>()?;
            let mut routed = BTreeMap::new();
            for (edge, signature) in &self.inner.edge_signatures {
                let momentum = signature
                    .apply(&loops, &external)
                    .map_err(|error| error::DiagramError::new_err(error.to_string()))?
                    .ok_or_else(|| {
                        error::DiagramError::new_err(format!(
                            "edge {} has an all-zero momentum signature",
                            edge.0
                        ))
                    })?;
                if let Some(index) = self
                    .inner
                    .external_edges
                    .iter()
                    .position(|external_edge| external_edge == edge)
                    && !components_close(<[f64; 4]>::from(momentum), external[index].into())
                {
                    return Err(error::DiagramError::new_err(format!(
                        "external momentum at edge {} violates the basis momentum-conservation relation",
                        edge.0
                    )));
                }
                routed.insert(edge.0, RoutedMomentum::Four(momentum.into()));
            }
            Ok(routed)
        } else {
            let loops = loop_momenta
                .into_iter()
                .map(|momentum| match momentum {
                    MomentumInput::Three(momentum) => Ok(momentum.inner),
                    MomentumInput::Four(_) => Err(PyTypeError::new_err(
                        "loop_momenta and external_momenta must use one momentum dimension",
                    )),
                })
                .collect::<PyResult<Vec<_>>>()?;
            let external = external_momenta
                .into_iter()
                .map(|momentum| match momentum {
                    MomentumInput::Three(momentum) => Ok(momentum.inner),
                    MomentumInput::Four(_) => Err(PyTypeError::new_err(
                        "loop_momenta and external_momenta must use one momentum dimension",
                    )),
                })
                .collect::<PyResult<Vec<_>>>()?;
            let mut routed = BTreeMap::new();
            for (edge, signature) in &self.inner.edge_signatures {
                let momentum = signature
                    .apply(&loops, &external)
                    .map_err(|error| error::DiagramError::new_err(error.to_string()))?
                    .ok_or_else(|| {
                        error::DiagramError::new_err(format!(
                            "edge {} has an all-zero momentum signature",
                            edge.0
                        ))
                    })?;
                if let Some(index) = self
                    .inner
                    .external_edges
                    .iter()
                    .position(|external_edge| external_edge == edge)
                    && !components_close(<[f64; 3]>::from(momentum), external[index].into())
                {
                    return Err(error::DiagramError::new_err(format!(
                        "external momentum at edge {} violates the basis momentum-conservation relation",
                        edge.0
                    )));
                }
                routed.insert(edge.0, RoutedMomentum::Three(momentum.into()));
            }
            Ok(routed)
        }
    }

    /// Return a concise description of the selected momentum basis.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoopMomentumBasis`` class example:
    ///
    /// >>> basis = diagram.loop_momentum_bases(limit=1)[0]
    /// >>> print(basis)
    fn __repr__(&self) -> String {
        format!(
            "LoopMomentumBasis(loop_edges={:?}, tree_edges={:?}, external_edges={:?})",
            edge_ids(&self.inner.loop_edges),
            edge_ids(&self.inner.tree_edges),
            edge_ids(&self.inner.external_edges),
        )
    }

    /// Return an HTML table of edge roles and routed momenta for notebooks.
    ///
    /// A summary line lists the loop, tree, and external edges. Each edge
    /// momentum is rendered as mathematics through the same routing as
    /// ``DiagramEdge.momentum_expression(lmb=basis)``, without the Lorentz index.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoopMomentumBasis`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(basis)
    /// >>> assert "Loop-momentum basis" in basis._repr_html_()
    fn _repr_html_(&self, py: Python<'_>) -> PyResult<String> {
        let basis = &self.inner;
        let mut roles = BTreeMap::new();
        for &edge in &basis.tree_edges {
            roles.insert(edge, "tree");
        }
        for &edge in &basis.external_edges {
            roles.insert(edge, "external");
        }
        for &edge in &basis.loop_edges {
            roles.insert(edge, "loop");
        }
        let rows = basis
            .routed_edge_momenta()
            .map(|(edge, routed)| {
                let role = roles.get(&edge).copied().unwrap_or("");
                let momentum = function!(kinematics_symbols::momentum(), edge.0);
                Ok(format!(
                    "<tr><td style=\"padding:.2rem .6rem;text-align:right\">{}</td>\
                     <td style=\"padding:.2rem .6rem;opacity:.7\">{role}</td>\
                     <td style=\"padding:.2rem .6rem\">{} = {}</td></tr>",
                    edge.0,
                    display::expression_html(py, momentum.into())?,
                    display::expression_html(py, routed.into())?,
                ))
            })
            .collect::<PyResult<String>>()?;
        let list = |edges: &[EdgeId]| id_list(&edge_ids(edges));
        Ok(format!(
            "<div class=\"feynkit-loop-momentum-basis\" style=\"display:inline-block;\
             max-width:100%;overflow-x:auto\"><strong>Loop-momentum basis</strong>\
             <div style=\"opacity:.75;margin-top:.15rem\">loop edges: {} \u{b7} tree edges: {} \
             \u{b7} external edges: {}</div>\
             <table style=\"border-collapse:collapse;margin-top:.25rem\"><thead><tr>\
             <th style=\"padding:.2rem .6rem;text-align:right\">edge</th>\
             <th style=\"padding:.2rem .6rem;text-align:left\">role</th>\
             <th style=\"padding:.2rem .6rem;text-align:left\">momentum</th>\
             </tr></thead><tbody>{rows}</tbody></table></div>",
            list(&basis.loop_edges),
            list(&basis.tree_edges),
            list(&basis.external_edges),
        ))
    }

    /// Write the basis summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoopMomentumBasis`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(basis)
    ///
    /// Parameters
    /// ----------
    /// pretty : Any
    ///     The IPython pretty-printer object.
    /// cycle : bool
    ///     Whether this object is part of a recursive formatting cycle.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        pretty.call_method1(
            "text",
            (if cycle {
                "...".to_owned()
            } else {
                self.__repr__()
            },),
        )?;
        Ok(())
    }
}

#[cfg(feature = "python-stubs")]
submit! {
    // Keep the common documentation on both overloads: Jedi exposes the last
    // overload's docstring for either call, even when it lists both signatures.
    gen_methods_from_python! {
        r#"
        import typing
        import symbolica

        class PyFeynmanDiagram:
            @typing.overload
            def integrate_energy(self, *, method: typing.Literal["cff"], max_orientations: typing.Optional[int] = None, fixed_orientations: typing.Optional[typing.Mapping[int, bool]] = None, contracted_edges: typing.Optional[typing.Sequence[int]] = None, initial_state_edges: typing.Optional[typing.Sequence[int]] = None, numerator: typing.Optional[symbolica.Expression] = None) -> pyo3_stub_gen.RustType["PyCffRepresentation"]:
                r"""
                Integrate propagators and an optional CFF numerator over loop energies.
                
                The measure is :math:`d\ell^0/(2\pi i)` per loop, with contours closed below.
                Both representations include contour signs and on-shell factors, and share
                ``gammalooprs::OSE(e)`` for :math:`E_e=\sqrt{\boldsymbol{q}_e^2+m_e^2}`.
                CFF accepts a polynomial numerator; couplings, graph weights and the spatial measure are separate.
                
                CFF supports subgraph selections and the constraints below. LTD requires a
                complete ordinary diagram and uses its stored ordered loop-momentum basis.
                Display either result directly to explore its terms and surfaces in a notebook.
                
                Examples
                --------
                Using the setup in the ``FeynmanDiagram`` class example:
                
                >>> cff = diagram.integrate_energy(method="cff")
                >>> ltd = diagram.integrate_energy(method="ltd")
                >>> expression = cff.to_expression()
                
                Parameters
                ----------
                method : {"cff", "ltd"}
                    Required representation choice. Literal arguments retain the concrete
                    return type in editors and type checkers.
                max_orientations : int or None, optional
                    CFF-only limit on candidate orientations. None imposes no limit.
                fixed_orientations : mapping[int, bool] or None, optional
                    CFF-only constraints by physical edge ID: False keeps the stored
                    direction; True reverses it. None leaves orientations unconstrained.
                contracted_edges : sequence[int] or None, optional
                    CFF-only physical edge IDs to contract before constructing surfaces.
                    None contracts no edges.
                initial_state_edges : sequence[int] or None, optional
                    CFF-only physical edge IDs whose on-shell energies are moved into
                    external energy shifts. None performs no such replacements.
                numerator : Expression or None, optional
                    CFF polynomial in ``gammalooprs::Q(e, spenso::cind(0))``, using physical
                    internal edge IDs. Degree bounds are inferred before momentum routing.
                    None selects scalar topology generation. Supplying a numerator uses the
                    generalized backend and currently requires an unconstrained complete
                    diagram. Express energy dependence explicitly; loop-basis energies and
                    unevaluated energy-dependent functions are unsupported.
                
                Returns
                -------
                CffRepresentation or LtdRepresentation
                    The selected scalar energy representation, with structured term and
                    surface inspection, expression conversion and notebook display.
                
                Raises
                ------
                ValueError
                    The method is unknown, or CFF-only options are supplied for LTD.
                """

            @typing.overload
            def integrate_energy(self, *, method: typing.Literal["ltd"]) -> pyo3_stub_gen.RustType["PyLtdRepresentation"]:
                r"""
                Integrate propagators and an optional CFF numerator over loop energies.
                
                The measure is :math:`d\ell^0/(2\pi i)` per loop, with contours closed below.
                Both representations include contour signs and on-shell factors, and share
                ``gammalooprs::OSE(e)`` for :math:`E_e=\sqrt{\boldsymbol{q}_e^2+m_e^2}`.
                CFF accepts a polynomial numerator; couplings, graph weights and the spatial measure are separate.
                
                CFF supports subgraph selections and the constraints below. LTD requires a
                complete ordinary diagram and uses its stored ordered loop-momentum basis.
                Display either result directly to explore its terms and surfaces in a notebook.
                
                Examples
                --------
                Using the setup in the ``FeynmanDiagram`` class example:
                
                >>> cff = diagram.integrate_energy(method="cff")
                >>> ltd = diagram.integrate_energy(method="ltd")
                >>> expression = cff.to_expression()
                
                Parameters
                ----------
                method : {"cff", "ltd"}
                    Required representation choice. Literal arguments retain the concrete
                    return type in editors and type checkers.
                max_orientations : int or None, optional
                    CFF-only limit on candidate orientations. None imposes no limit.
                fixed_orientations : mapping[int, bool] or None, optional
                    CFF-only constraints by physical edge ID: False keeps the stored
                    direction; True reverses it. None leaves orientations unconstrained.
                contracted_edges : sequence[int] or None, optional
                    CFF-only physical edge IDs to contract before constructing surfaces.
                    None contracts no edges.
                initial_state_edges : sequence[int] or None, optional
                    CFF-only physical edge IDs whose on-shell energies are moved into
                    external energy shifts. None performs no such replacements.
                numerator : Expression or None, optional
                    CFF polynomial in ``gammalooprs::Q(e, spenso::cind(0))``, using physical
                    internal edge IDs. Degree bounds are inferred before momentum routing.
                    None selects scalar topology generation. Supplying a numerator uses the
                    generalized backend and currently requires an unconstrained complete
                    diagram. Express energy dependence explicitly; loop-basis energies and
                    unevaluated energy-dependent functions are unsupported.
                
                Returns
                -------
                CffRepresentation or LtdRepresentation
                    The selected scalar energy representation, with structured term and
                    surface inspection, expression conversion and notebook display.
                
                Raises
                ------
                ValueError
                    The method is unknown, or CFF-only options are supplied for LTD.
                """


        "#
    }
}

#[cfg(feature = "python-stubs")]
submit! {
    gen_methods_from_python! {
        r#"
        import typing

        class PyLoopMomentumBasis:
            @typing.overload
            def route_expression(
                self,
                expression: pyo3_stub_gen.RustType["TensorExpression"],
                *,
                loop_momenta: pyo3_stub_gen.RustType["Option<Vec<SpensoName>>"] = None,
                external_momenta: pyo3_stub_gen.RustType["Option<Vec<SpensoName>>"] = None,
            ) -> pyo3_stub_gen.RustType["TensorExpression"]:
                """
                Express edge momenta in this basis while retaining tensor index arguments.

                Examples
                --------
                Using the setup in the ``LoopMomentumBasis`` class example:

                >>> routed = basis.route_expression(diagram.numerator_expression().to_expression())

                Parameters
                ----------
                expression : Expression or number
                    Expression with canonical edge momenta to route, or a scalar constant.
                loop_momenta : sequence[TensorName] or None, optional
                    Vector names in ``loop_edges`` order. None retains indexed ``K`` calls.
                external_momenta : sequence[TensorName] or None, optional
                    Vector names in ``external_edges`` order, excluding ``dependent_externals``.
                    None retains indexed ``P`` calls. Naming also applies to already routed vectors.
                """

            @typing.overload
            def route_expression(
                self,
                expression: pyo3_stub_gen.RustType["ConvertibleToExpression"],
                *,
                loop_momenta: pyo3_stub_gen.RustType["Option<Vec<SpensoName>>"] = None,
                external_momenta: pyo3_stub_gen.RustType["Option<Vec<SpensoName>>"] = None,
            ) -> pyo3_stub_gen.RustType["PythonExpression"]:
                """
                Express edge momenta in this basis while retaining tensor index arguments.

                Examples
                --------
                Using the setup in the ``LoopMomentumBasis`` class example:

                >>> routed = basis.route_expression(diagram.numerator_expression().to_expression())

                Parameters
                ----------
                expression : Expression or number
                    Expression with canonical edge momenta to route, or a scalar constant.
                loop_momenta : sequence[TensorName] or None, optional
                    Vector names in ``loop_edges`` order. None retains indexed ``K`` calls.
                external_momenta : sequence[TensorName] or None, optional
                    Vector names in ``external_edges`` order, excluding ``dependent_externals``.
                    None retains indexed ``P`` calls. Naming also applies to already routed vectors.
                """

            @typing.overload
            def route(
                self,
                loop_momenta: pyo3_stub_gen.RustType["Vec<PyThreeMomentum>"],
                external_momenta: pyo3_stub_gen.RustType["Vec<PyThreeMomentum>"],
            ) -> pyo3_stub_gen.RustType["BTreeMap<usize, PyThreeMomentum>"]:
                """
                Route four-momenta through every diagram edge.

                Examples
                --------
                Using ``basis`` from the class example; zero external momenta keep this
                routing illustration momentum-conserving:

                >>> loop_momentum = hep.FourMomentum(2.0, 1.0, 0.0, 0.0)
                >>> external_four_momenta = [hep.FourMomentum(0.0, 0.0, 0.0, 0.0)
                ...                          for edge in basis.external_edges]
                >>> routed = basis.route([loop_momentum], external_four_momenta)
                >>> internal_momentum = routed[basis.loop_edges[0]]

                Parameters
                ----------
                loop_momenta : sequence[FourMomentum]
                    Independent loop momenta in ``basis.loop_edges`` order.
                external_momenta : sequence[FourMomentum]
                    External momenta in ``basis.external_edges`` order.
                """

            @typing.overload
            def route(
                self,
                loop_momenta: pyo3_stub_gen.RustType["Vec<PyFourMomentum>"],
                external_momenta: pyo3_stub_gen.RustType["Vec<PyFourMomentum>"],
            ) -> pyo3_stub_gen.RustType["BTreeMap<usize, PyFourMomentum>"]:
                """
                Route four-momenta through every diagram edge.

                Examples
                --------
                Using ``basis`` from the class example; zero external momenta keep this
                routing illustration momentum-conserving:

                >>> loop_momentum = hep.FourMomentum(2.0, 1.0, 0.0, 0.0)
                >>> external_four_momenta = [hep.FourMomentum(0.0, 0.0, 0.0, 0.0)
                ...                          for edge in basis.external_edges]
                >>> routed = basis.route([loop_momentum], external_four_momenta)
                >>> internal_momentum = routed[basis.loop_edges[0]]

                Parameters
                ----------
                loop_momenta : sequence[FourMomentum]
                    Independent loop momenta in ``basis.loop_edges`` order.
                external_momenta : sequence[FourMomentum]
                    External momenta in ``basis.external_edges`` order.
                """
        "#
    }
}

/// A generated or imported Feynman diagram, with particles, momenta and Feynman rules.
///
/// Obtain diagrams from ``Model.process(...).generate_diagrams(loops=0, name_prefix="D").diagrams``;
/// use ``from_json`` or ``from_dot`` to restore a saved diagram with its model.
/// There is no direct Python constructor. ``internal_edges`` are propagators,
/// whereas ``external_edges`` carry the scattering or decay states.
///
/// Use ``numerator_expression()`` for symbolic algebra, ``integral_family()``
/// for loop-integral preparation, and ``render()`` for an SVG. Graph selections
/// from ``subgraph`` and ``filter`` retain the original routing and identities.
/// Routing changes return new diagrams. A diagram alone does not perform loop
/// integration or supply a cross section.
///
/// Examples
/// --------
/// Generate a one-loop scalar scattering diagram, inspect its propagators,
/// and prepare its integral family. In a notebook, displaying ``diagram``
/// renders the graph. The methods below reuse this setup.
///
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep, graph
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> result = process.generate_diagrams(loops=1, one_pi="loops", self_energies="all", tadpoles="all", snails="massless", name_prefix="D")
/// >>> diagram = result.diagrams[0]
/// >>> diagram.validate()
/// >>> assert diagram.loop_count == 1
/// >>> propagators = [(edge.id, edge.particle_name) for edge in diagram.internal_edges]
/// >>> numerator = diagram.numerator_expression()
/// >>> family = diagram.integral_family()
/// >>> assert family.is_complete
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "FeynmanDiagram",
    module = "symbolica.community.hepkit.diagram",
    subclass,
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyFeynmanDiagram {
    pub(crate) inner: Arc<FeynmanDiagram>,
    #[cfg(feature = "linnet-python")]
    linnet: LinnetCache,
    owner: Arc<()>,
    selected_region: Option<DiagramSelection>,
}

impl From<FeynmanDiagram> for PyFeynmanDiagram {
    fn from(inner: FeynmanDiagram) -> Self {
        Self::from(Arc::new(inner))
    }
}

impl From<Arc<FeynmanDiagram>> for PyFeynmanDiagram {
    fn from(inner: Arc<FeynmanDiagram>) -> Self {
        Self {
            inner,
            #[cfg(feature = "linnet-python")]
            linnet: LinnetCache::default(),
            owner: Arc::new(()),
            selected_region: None,
        }
    }
}

#[derive(Clone)]
struct DiagramSelection {
    hedges: SuBitGraph,
    isolated: BTreeSet<usize>,
}

/// A particle-line endpoint identified by its half-edge index in the diagram.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.phi4()
/// >>> diagram = model.process(["phi", "phi"], ["phi", "phi"]).generate_diagrams(loops=1, one_pi="loops", self_energies="all", tadpoles="all", snails="massless", name_prefix="D").diagrams[0]
///
/// >>> endpoints = [(half.id, half.vertex, half.edge.particle_name) for half in diagram.half_edges]
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "DiagramHalfEdge",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyDiagramHalfEdge {
    /// Half-edge ID, also used in symbolic hedge annotations.
    ///
    /// Examples
    /// --------
    /// >>> ids = [half.id for half in diagram.half_edges]
    #[pyo3(get)]
    id: usize,
    /// Incident interaction vertex ID.
    ///
    /// Examples
    /// --------
    /// >>> incident = [half.vertex for half in diagram.half_edges]
    #[pyo3(get)]
    vertex: usize,
    /// Physics edge containing this half-edge.
    ///
    /// Examples
    /// --------
    /// >>> particles = [half.edge.particle_name for half in diagram.half_edges]
    #[pyo3(get)]
    edge: PyDiagramEdge,
    /// Underlying endpoint flow: ``source`` or ``sink``.
    ///
    /// Examples
    /// --------
    /// >>> incoming = [half.id for half in diagram.half_edges if half.flow == "sink"]
    #[pyo3(get)]
    flow: &'static str,
}

/// A separating topology partition, independent of physical final-state cuts.
///
/// Both boundary selections retain half-edges on their respective sides.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.phi4()
/// >>> diagram = model.process(["phi", "phi"], ["phi", "phi"]).generate_diagrams(loops=1, one_pi="loops", self_energies="all", tadpoles="all", snails="massless", name_prefix="D").diagrams[0]
///
/// >>> partitions = diagram.all_cuts([0], [1])
/// >>> boundary_edges = partitions[0].boundary_left.edges
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "CutPartition",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyCutPartition {
    diagram: PyFeynmanDiagram,
    source_side: SuBitGraph,
    target_side: SuBitGraph,
    boundary_left: SuBitGraph,
    boundary_right: SuBitGraph,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyCutPartition {
    /// Region containing the requested source vertices.
    ///
    /// Examples
    /// --------
    /// >>> source = diagram.all_cuts([0], [1])[0].source_side
    #[getter]
    fn source_side(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.diagram.subgraph_view(py, self.source_side.clone())
    }

    /// Region containing the requested target vertices.
    ///
    /// Examples
    /// --------
    /// >>> target = diagram.all_cuts([0], [1])[0].target_side
    #[getter]
    fn target_side(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.diagram.subgraph_view(py, self.target_side.clone())
    }

    /// Crossing half-edges incident to the source side.
    ///
    /// Examples
    /// --------
    /// >>> source_ports = diagram.all_cuts([0], [1])[0].boundary_left.half_edges
    #[getter]
    fn boundary_left(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.diagram.subgraph_view(py, self.boundary_left.clone())
    }

    /// Crossing half-edges incident to the target side.
    ///
    /// Examples
    /// --------
    /// >>> target_ports = diagram.all_cuts([0], [1])[0].boundary_right.half_edges
    #[getter]
    fn boundary_right(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.diagram.subgraph_view(py, self.boundary_right.clone())
    }

    #[cfg(feature = "linnet-python")]
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        self.diagram.linnet.traverse(visit)
    }

    #[cfg(feature = "linnet-python")]
    #[gen_stub(skip)]
    fn __clear__(&self) {
        self.diagram.linnet.clear();
    }
}

/// The result of a depth-first (DFS) or breadth-first (BFS) traversal, together with the diagram it traversed.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.phi4()
/// >>> diagram = model.process(["phi", "phi"], ["phi", "phi"]).generate_diagrams(loops=1, one_pi="loops", self_energies="all", tadpoles="all", snails="massless", name_prefix="D").diagrams[0]
///
/// >>> tree = diagram.depth_first_traverse(0)
/// >>> traversal_order = [vertex.id for vertex in tree.nodes]
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "TraversalTree",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyTraversalTree {
    diagram: PyFeynmanDiagram,
    tree: SimpleTraversalTree,
    root: usize,
}

impl PyTraversalTree {
    fn check_node(&self, node: usize) -> PyResult<NodeIndex> {
        let node = self.diagram.check_node(node)?;
        if node.0 != self.root && !self.tree.node_data(node).includes() {
            return Err(PyValueError::new_err(
                "vertex is not part of this traversal tree",
            ));
        }
        Ok(node)
    }

    fn vertex(&self, node: NodeIndex) -> PyDiagramVertex {
        PyDiagramVertex {
            id: node.0,
            inner: self.diagram.inner.underlying()[node].clone(),
            model: self.diagram.inner.model_arc(),
            diagram: Arc::clone(&self.diagram.inner),
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyTraversalTree {
    /// Traversal edges as a reusable physics region, retaining isolated roots.
    ///
    /// Examples
    /// --------
    /// >>> edges = diagram.depth_first_traverse(0).subgraph.edges
    #[getter]
    fn subgraph(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.diagram.view(
            py,
            DiagramSelection {
                hedges: self.tree.tree_subgraph.clone(),
                isolated: self
                    .diagram
                    .isolated_nodes()
                    .contains(&self.root)
                    .then_some(self.root)
                    .into_iter()
                    .collect(),
            },
        )
    }

    /// Physics vertices in traversal order.
    ///
    /// Examples
    /// --------
    /// >>> order = [vertex.id for vertex in diagram.depth_first_traverse(0).nodes]
    #[getter]
    fn nodes(&self) -> Vec<PyDiagramVertex> {
        let mut nodes = self.tree.node_order();
        if nodes.is_empty() {
            nodes.push(NodeIndex(self.root));
        }
        nodes.into_iter().map(|node| self.vertex(node)).collect()
    }

    /// Restrict a physics region to vertices visited by this traversal.
    ///
    /// Examples
    /// --------
    /// >>> region = diagram.subgraph(edges=[0])
    /// >>> covered = diagram.depth_first_traverse(0).covers(region)
    ///
    /// Parameters
    /// ----------
    /// subgraph : Subgraph
    ///     Region from the same original diagram.
    fn covers(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "Subgraph"))] subgraph: &Bound<'_, PyAny>,
    ) -> PyResult<Py<PySubgraph>> {
        let region = self.diagram.region_argument(py, subgraph)?;
        self.diagram.view(
            py,
            DiagramSelection {
                hedges: self.tree.covers(&region.hedges),
                isolated: region
                    .isolated
                    .into_iter()
                    .filter(|node| *node == self.root)
                    .collect(),
            },
        )
    }

    /// Immediate parent vertex, or None for the traversal root.
    ///
    /// Examples
    /// --------
    /// >>> tree = diagram.depth_first_traverse(0)
    /// >>> parent = tree.parent(tree.nodes[-1].id)
    ///
    /// Parameters
    /// ----------
    /// node : int
    ///     Diagram vertex ID in this traversal.
    fn parent(&self, node: usize) -> PyResult<Option<PyDiagramVertex>> {
        let node = self.check_node(node)?;
        Ok(self
            .tree
            .node_parent(node, self.diagram.inner.underlying())
            .map(|node| self.vertex(node)))
    }

    /// Immediate children in traversal order.
    ///
    /// Examples
    /// --------
    /// >>> children = diagram.depth_first_traverse(0).children(0)
    ///
    /// Parameters
    /// ----------
    /// node : int
    ///     Diagram vertex ID in this traversal.
    fn children(&self, node: usize) -> PyResult<Vec<PyDiagramVertex>> {
        let node = self.check_node(node)?;
        Ok(self
            .tree
            .node_order()
            .into_iter()
            .filter(|child| {
                self.tree
                    .node_parent(*child, self.diagram.inner.underlying())
                    == Some(node)
            })
            .map(|child| self.vertex(child))
            .collect())
    }

    /// Strict ancestors from the immediate parent to the root.
    ///
    /// Examples
    /// --------
    /// >>> tree = diagram.depth_first_traverse(0)
    /// >>> ancestors = tree.ancestors(tree.nodes[-1].id)
    ///
    /// Parameters
    /// ----------
    /// node : int
    ///     Diagram vertex ID in this traversal.
    fn ancestors(&self, node: usize) -> PyResult<Vec<PyDiagramVertex>> {
        let mut node = self.check_node(node)?;
        let mut ancestors = Vec::new();
        while let Some(parent) = self.tree.node_parent(node, self.diagram.inner.underlying()) {
            ancestors.push(self.vertex(parent));
            node = parent;
        }
        Ok(ancestors)
    }

    /// Fundamental cycle closed by a half-edge, or None for a tree edge.
    ///
    /// Examples
    /// --------
    /// >>> tree = diagram.depth_first_traverse(0)
    /// >>> cycles = [tree.fundamental_cycle(half.id) for half in diagram.half_edges if not half.edge.is_dangling]
    ///
    /// Parameters
    /// ----------
    /// half_edge : int
    ///     Diagram half-edge ID whose endpoints are in this traversal.
    fn fundamental_cycle(
        &self,
        py: Python<'_>,
        half_edge: usize,
    ) -> PyResult<Option<Py<PySubgraph>>> {
        let hedge = self.diagram.check_half_edge(half_edge)?;
        let graph = self.diagram.inner.underlying();
        if graph.inv(hedge) == hedge {
            return Err(PyValueError::new_err(
                "a dangling half-edge cannot close a cycle",
            ));
        }
        self.check_node(graph.node_id(hedge).0)?;
        self.check_node(graph.node_id(graph.inv(hedge)).0)?;
        self.tree
            .get_cycle(hedge, graph)
            .map(|cycle| self.diagram.subgraph_view(py, cycle.filter))
            .transpose()
    }

    #[cfg(feature = "linnet-python")]
    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        self.diagram.linnet.traverse(visit)
    }

    #[cfg(feature = "linnet-python")]
    #[gen_stub(skip)]
    fn __clear__(&self) {
        self.diagram.linnet.clear();
    }
}

impl PyFeynmanDiagram {
    /// Borrow the native diagram without discarding a partial selected region.
    ///
    /// As with family construction, partial subgraphs must first be excised
    /// into independent diagrams; complete selections retain their graph.
    /// See [`Self::as_shared_diagram`] for borrowed native-owner access.
    ///
    /// # Errors
    /// Returns a Python `DiagramError` when the selection omits part of the diagram.
    pub fn as_diagram(&self) -> PyResult<&FeynmanDiagram> {
        self.require_complete()?;
        Ok(&self.inner)
    }

    fn traverse(
        &self,
        root: usize,
        include: Option<usize>,
        depth_first: bool,
    ) -> PyResult<PyTraversalTree> {
        let root = self.check_node(root)?;
        let include = include.map(|id| self.check_half_edge(id)).transpose()?;
        let graph = self.inner.underlying();
        let tree = if self.isolated_nodes().contains(&root.0) {
            if include.is_some() {
                return Err(PyValueError::new_err(
                    "an isolated root has no includable half-edge",
                ));
            }
            SimpleTraversalTree::empty(graph)
        } else if depth_first {
            SimpleTraversalTree::depth_first_traverse(graph, &self.selection(), &root, include)
                .map_err(|error| PyValueError::new_err(error.to_string()))?
        } else {
            SimpleTraversalTree::breadth_first_traverse(graph, &self.selection(), &root, include)
                .map_err(|error| PyValueError::new_err(error.to_string()))?
        };
        Ok(PyTraversalTree {
            diagram: self.clone(),
            tree,
            root: root.0,
        })
    }

    /// Borrow the shared native owner for computations that outlive this wrapper.
    /// Partial selections must first be excised into independent diagrams.
    ///
    /// # Example
    ///
    /// ```
    /// use feynkit_py::PyFeynmanDiagram;
    /// use pyo3::PyResult;
    /// use std::sync::Arc;
    /// use std::ptr;
    /// # fn retain(diagram: &PyFeynmanDiagram) -> PyResult<()> {
    /// let shared = Arc::clone(diagram.as_shared_diagram()?);
    /// assert!(ptr::eq(diagram.as_diagram()?, shared.as_ref()));
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns a Python `DiagramError` when the selection omits part of the diagram.
    pub fn as_shared_diagram(&self) -> PyResult<&Arc<FeynmanDiagram>> {
        self.require_complete()?;
        Ok(&self.inner)
    }

    pub(crate) fn is_whole_diagram(&self) -> bool {
        self.selected_region.is_none()
    }

    pub(crate) fn whole(&self) -> Self {
        let mut whole = self.clone();
        whole.selected_region = None;
        whole
    }

    pub(crate) fn selection(&self) -> SuBitGraph {
        self.selected_region.as_ref().map_or_else(
            || self.inner.underlying().full_filter(),
            |region| region.hedges.clone(),
        )
    }

    fn isolated_nodes(&self) -> BTreeSet<usize> {
        self.selected_region.as_ref().map_or_else(
            || {
                self.inner
                    .underlying()
                    .iter_nodes()
                    .filter_map(|(node, mut crown, _)| crown.next().is_none().then_some(node.0))
                    .collect()
            },
            |region| region.isolated.clone(),
        )
    }

    fn region_argument(
        &self,
        py: Python<'_>,
        value: &Bound<'_, PyAny>,
    ) -> PyResult<DiagramSelection> {
        if let Ok(diagram) = value.extract::<PyRef<'_, PyFeynmanDiagram>>() {
            if !Arc::ptr_eq(&self.inner, &diagram.inner) {
                return Err(PyValueError::new_err(
                    "subgraph belongs to a different original diagram",
                ));
            }
            return Ok(DiagramSelection {
                hedges: diagram.selection(),
                isolated: diagram.isolated_nodes(),
            });
        }
        #[cfg(feature = "linnet-python")]
        {
            Ok(DiagramSelection {
                hedges: self.linnet.selection(py, self, Some(value))?,
                isolated: value
                    .call_method0("isolated_node_indices")?
                    .extract::<Vec<usize>>()?
                    .into_iter()
                    .collect(),
            })
        }
        #[cfg(not(feature = "linnet-python"))]
        {
            let _ = py;
            Err(PyTypeError::new_err(
                "subgraph must be a FeynmanDiagram or its Subgraph",
            ))
        }
    }

    pub(crate) fn selection_argument(
        &self,
        py: Python<'_>,
        value: &Bound<'_, PyAny>,
    ) -> PyResult<SuBitGraph> {
        Ok(self.region_argument(py, value)?.hedges)
    }

    fn view(&self, py: Python<'_>, region: DiagramSelection) -> PyResult<Py<PySubgraph>> {
        // Share the canonical export holder with the original diagram.
        let mut base = self.clone();
        base.selected_region = Some(region);
        Py::new(py, (PySubgraph {}, base))
    }

    fn subgraph_view(&self, py: Python<'_>, hedges: SuBitGraph) -> PyResult<Py<PySubgraph>> {
        self.view(
            py,
            DiagramSelection {
                hedges,
                isolated: BTreeSet::new(),
            },
        )
    }

    fn check_node(&self, node: usize) -> PyResult<NodeIndex> {
        if node >= self.inner.underlying().node_bound() {
            return Err(PyIndexError::new_err("vertex ID out of range"));
        }
        Ok(NodeIndex(node))
    }

    fn check_half_edge(&self, hedge: usize) -> PyResult<Hedge> {
        if hedge >= self.inner.underlying().n_hedges() {
            return Err(PyIndexError::new_err("half-edge ID out of range"));
        }
        Ok(Hedge(hedge))
    }

    fn restrict_region(
        &self,
        py: Python<'_>,
        region: DiagramSelection,
    ) -> PyResult<Py<PySubgraph>> {
        self.view(
            py,
            DiagramSelection {
                hedges: region.hedges.intersection(&self.selection()),
                isolated: region
                    .isolated
                    .intersection(&self.isolated_nodes())
                    .copied()
                    .collect(),
            },
        )
    }

    fn restrict_selection(
        &self,
        py: Python<'_>,
        selection: &Bound<'_, PyAny>,
    ) -> PyResult<Py<PySubgraph>> {
        let region = self.region_argument(py, selection)?;
        self.restrict_region(py, region)
    }

    fn half_edge_selection(
        &self,
        py: Python<'_>,
        halves: &[DiagramHalfEdge],
    ) -> PyResult<Py<PySubgraph>> {
        let graph = self.inner.underlying();
        let mut selected = SuBitGraph::empty(graph.n_hedges());
        for half in halves {
            selected.add(self.inner.half_edge_id(*half).ok_or_else(|| {
                error::DiagramError::new_err("cut references a missing half-edge")
            })?);
        }
        self.view(
            py,
            DiagramSelection {
                hedges: selected,
                isolated: BTreeSet::new(),
            },
        )
    }

    fn local_numerator(
        &self,
        without: Option<&DiagramSelection>,
    ) -> PyResult<SymbolicTensor<PartialStructure>> {
        let graph = self.inner.underlying();
        let excluded = without.map_or_else(
            || SuBitGraph::empty(graph.n_hedges()),
            |region| region.hedges.clone(),
        );
        let isolated = self.isolated_nodes();
        let one = NumeratorInterface::admit(Atom::one(), None).map_err(error::diagram)?;
        let fragments = graph
            .collect_numerator_fragments(
                &self.selection(),
                &excluded,
                |node, vertex| {
                    if graph.iter_crown(node).next().is_none()
                        && (!isolated.contains(&node.0)
                            || without.is_some_and(|region| region.isolated.contains(&node.0)))
                    {
                        Ok(one.clone())
                    } else {
                        vertex.scoped_numerator(node)
                    }
                },
                |edge_id, edge| edge.scoped_numerator(edge_id),
                |edge| edge.is_dummy,
            )
            .map_err(error::diagram)?;
        SymbolicTensor::try_mul_many(&fragments)
            .map_err(|err| error::diagram(DiagramError::from(err)))
    }

    fn is_complete(&self) -> bool {
        self.selected_region.as_ref().is_none_or(|region| {
            region.hedges == self.inner.underlying().full_filter()
                && self
                    .inner
                    .underlying()
                    .iter_nodes()
                    .all(|(node, mut crown, _)| {
                        crown.next().is_some() || region.isolated.contains(&node.0)
                    })
        })
    }

    pub(crate) fn require_complete(&self) -> PyResult<()> {
        if !self.is_complete() {
            return Err(error::DiagramError::new_err(
                "this operation needs an independent diagram; call subgraph.excise() first",
            ));
        }
        Ok(())
    }

    fn includes_vertex(&self, vertex: usize) -> bool {
        self.selected_region.as_ref().is_none_or(|region| {
            region.isolated.contains(&vertex)
                || self
                    .inner
                    .underlying()
                    .iter_crown(NodeIndex(vertex))
                    .any(|hedge| region.hedges.includes(&hedge))
        })
    }

    fn includes_edge(&self, edge: feynkit_graph::EdgeId) -> bool {
        self.selected_region.as_ref().is_none_or(|region| {
            [DiagramEndpoint::Source, DiagramEndpoint::Target]
                .into_iter()
                .any(|endpoint| {
                    self.inner
                        .half_edge_id(DiagramHalfEdge { edge, endpoint })
                        .is_some_and(|hedge| region.hedges.includes(&hedge))
                })
        })
    }
}

#[cfg(feature = "linnet-python")]
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyFeynmanDiagram {
    /// Return the canonical installed Linnet graph with physics objects as payloads.
    ///
    /// Node, edge, and half-edge identities are mapped explicitly. Structural
    /// edits affect this analysis graph only; the next export starts a fresh
    /// graph, and selections from the modified topology cannot be used here.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> graph = diagram.to_graph()
    /// >>> gluons = graph.filter(edge=lambda edge: edge.data.particle_name == "g")
    #[gen_stub(override_return_type(type_repr="symbolica.community.graph.Graph", imports=("symbolica.community.graph")))]
    fn to_graph(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self.linnet.graph(py, self)
    }

    /// Return the canonical Linnet selection representing this physics region.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> region = diagram.subgraph(diagram.linnet_selection)
    /// >>> assert region.n_half_edges == len(diagram.half_edges)
    #[getter]
    #[gen_stub(override_return_type(type_repr="symbolica.community.graph.Subgraph", imports=("symbolica.community.graph")))]
    fn linnet_selection(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self.linnet
            .export_selection(py, self, &self.selection(), &self.isolated_nodes())
    }

    #[gen_stub(skip)]
    fn __traverse__(&self, visit: PyVisit<'_>) -> Result<(), PyTraverseError> {
        self.linnet.traverse(visit)
    }

    #[gen_stub(skip)]
    fn __clear__(&self) {
        self.linnet.clear();
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyFeynmanDiagram {
    /// Select graph elements by diagram ID or from an existing physics region.
    /// Nested selections intersect this region and retain its immutable original diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> region = diagram.subgraph(edges=[0, 1])
    /// >>> numerator = region.numerator_expression()
    ///
    /// Parameters
    /// ----------
    /// selection : Subgraph or None, optional
    ///     Existing selection from the same original diagram; exclusive with element IDs.
    ///     Generic Linnet selections additionally require the ``linnet-python`` Cargo feature.
    /// nodes : list[int] or None, optional
    ///     Diagram vertex IDs to include, with all incident half-edges.
    /// edges : list[int] or None, optional
    ///     Diagram edge IDs to include.
    /// half_edges : list[int] or None, optional
    ///     Diagram half-edge IDs to include.
    #[pyo3(signature = (selection=None, *, nodes=None, edges=None, half_edges=None))]
    fn subgraph(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "Subgraph | None"))] selection: Option<
            &Bound<'_, PyAny>,
        >,
        nodes: Option<Vec<usize>>,
        edges: Option<Vec<usize>>,
        half_edges: Option<Vec<usize>>,
    ) -> PyResult<Py<PySubgraph>> {
        if let Some(selection) = selection {
            if nodes.is_some() || edges.is_some() || half_edges.is_some() {
                return Err(PyTypeError::new_err(
                    "pass either a selection or element IDs, not both",
                ));
            }
            return self.restrict_selection(py, selection);
        }
        let graph = self.inner.underlying();
        let mut region = DiagramSelection {
            hedges: SuBitGraph::empty(graph.n_hedges()),
            isolated: BTreeSet::new(),
        };
        for id in nodes.unwrap_or_default() {
            let node = self.check_node(id)?;
            if graph.iter_crown(node).next().is_none() {
                region.isolated.insert(id);
            } else {
                region.hedges.union_with_iter(graph.iter_crown(node));
            }
        }
        for id in edges.unwrap_or_default() {
            if id >= graph.n_edges() {
                return Err(PyIndexError::new_err("edge ID out of range"));
            }
            region.hedges.add(graph[&EdgeIndex(id)].1);
        }
        for id in half_edges.unwrap_or_default() {
            region.hedges.add(self.check_half_edge(id)?);
        }
        self.restrict_region(py, region)
    }

    /// Select by predicates on diagram vertices, edges, and half-edges.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> region = diagram.filter(edge=lambda edge: edge.particle_name == "g")
    ///
    /// Parameters
    /// ----------
    /// node : callable or None, optional
    ///     Predicate on DiagramVertex objects.
    /// edge : callable or None, optional
    ///     Predicate on DiagramEdge objects.
    /// half_edge : callable or None, optional
    ///     Predicate on DiagramHalfEdge objects.
    #[pyo3(signature = (*, node=None, edge=None, half_edge=None))]
    fn filter(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr="typing.Callable[[DiagramVertex], bool] | None", imports=("typing")))]
        node: Option<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Callable[[DiagramEdge], bool] | None", imports=("typing")))]
        edge: Option<Py<PyAny>>,
        #[gen_stub(override_type(type_repr="typing.Callable[[DiagramHalfEdge], bool] | None", imports=("typing")))]
        half_edge: Option<Py<PyAny>>,
    ) -> PyResult<Py<PySubgraph>> {
        let graph = self.inner.underlying();
        let mut region = DiagramSelection {
            hedges: SuBitGraph::empty(graph.n_hedges()),
            isolated: BTreeSet::new(),
        };
        if let Some(predicate) = node {
            for vertex in self.vertices() {
                let id = vertex.id;
                if predicate.call1(py, (vertex,))?.bind(py).is_truthy()? {
                    if graph.iter_crown(NodeIndex(id)).next().is_none() {
                        region.isolated.insert(id);
                    } else {
                        region
                            .hedges
                            .union_with_iter(graph.iter_crown(NodeIndex(id)));
                    }
                }
            }
        }
        if let Some(predicate) = edge {
            for edge in self.edges() {
                let id = edge.id;
                if predicate.call1(py, (edge,))?.bind(py).is_truthy()? {
                    region.hedges.add(graph[&EdgeIndex(id)].1);
                }
            }
        }
        if let Some(predicate) = half_edge {
            for half in self.half_edges() {
                let id = half.id;
                if predicate.call1(py, (half,))?.bind(py).is_truthy()? {
                    region.hedges.add(Hedge(id));
                }
            }
        }
        self.restrict_region(py, region)
    }

    /// Return boundaries around the selected interaction region.
    ///
    /// The current region determines which interaction boundaries are returned.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> region = diagram.subgraph(nodes=[0])
    /// >>> boundary = region.boundary()
    fn boundary(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.subgraph_view(py, self.inner.underlying().full_crown(&self.selection()))
    }

    /// Return connected interaction regions as reusable selections.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> components = diagram.connected_components()
    fn connected_components(&self, py: Python<'_>) -> PyResult<Vec<Py<PySubgraph>>> {
        let graph = self.inner.underlying();
        let mut components = graph
            .connected_components(&self.selection())
            .into_iter()
            .map(|hedges| self.subgraph_view(py, hedges))
            .collect::<PyResult<Vec<_>>>()?;
        for node in self.isolated_nodes() {
            components.push(self.view(
                py,
                DiagramSelection {
                    hedges: SuBitGraph::empty(graph.n_hedges()),
                    isolated: [node].into_iter().collect(),
                },
            )?);
        }
        Ok(components)
    }

    /// Test connectivity of the current diagram or selected region.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> connected = diagram.is_connected()
    fn is_connected(&self) -> bool {
        self.inner
            .underlying()
            .count_connected_components(&self.selection())
            + self.isolated_nodes().len()
            <= 1
    }

    /// Return lines whose removal disconnects the selection.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> bridges = diagram.bridges()
    fn bridges(&self, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        self.subgraph_view(py, self.inner.underlying().bridges_of(&self.selection()))
    }

    /// Return structural cycles and the spanning forest used to construct them.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> cycles, forest = diagram.cycle_basis()
    fn cycle_basis(&self, py: Python<'_>) -> PyResult<(Vec<Py<PySubgraph>>, Py<PySubgraph>)> {
        let (cycles, forest) = self.inner.underlying().cycle_basis_of(&self.selection());
        let cycles = cycles
            .into_iter()
            .map(|cycle| self.subgraph_view(py, cycle.filter))
            .collect::<PyResult<Vec<_>>>()?;
        Ok((cycles, self.subgraph_view(py, forest)?))
    }

    /// Enumerate spanning forests within the selected topology.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> forests = diagram.all_spanning_forests()
    fn all_spanning_forests(&self, py: Python<'_>) -> PyResult<Vec<Py<PySubgraph>>> {
        let graph = self.inner.underlying();
        let isolated = self.isolated_nodes();
        let mut forests = graph.all_spanning_forests_of(&self.selection());
        if forests.is_empty() && !isolated.is_empty() {
            forests.push(SuBitGraph::empty(graph.n_hedges()));
        }
        forests
            .into_iter()
            .map(|hedges| {
                self.view(
                    py,
                    DiagramSelection {
                        hedges,
                        isolated: isolated.clone(),
                    },
                )
            })
            .collect()
    }

    /// Enumerate minimal cutsets, independently of physical final-state cuts.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> bonds = diagram.all_bonds(min_size=2, max_size=3)
    ///
    /// Parameters
    /// ----------
    /// min_size : int or None, optional
    ///     Minimum number of crossing edges.
    /// max_size : int or None, optional
    ///     Maximum number of crossing edges.
    #[pyo3(signature = (*, min_size=None, max_size=None))]
    fn all_bonds(
        &self,
        py: Python<'_>,
        min_size: Option<usize>,
        max_size: Option<usize>,
    ) -> PyResult<Vec<Py<PySubgraph>>> {
        let minimum = min_size.unwrap_or(1);
        let maximum = max_size.unwrap_or(usize::MAX);
        if minimum == 0 || minimum > maximum {
            return Err(PyValueError::new_err(
                "bond sizes must satisfy 1 <= min_size <= max_size",
            ));
        }
        let mut bonds = self
            .inner
            .underlying()
            .all_bonds_of(&self.selection(), &(minimum..=maximum));
        bonds.sort();
        bonds
            .into_iter()
            .map(|hedges| self.subgraph_view(py, hedges))
            .collect()
    }

    /// Enumerate separating partitions between disjoint interaction vertex groups.
    ///
    /// Returns an empty list if no terminal-rooted partition exists (for example, when the graph
    /// contains live isolated vertices or components disconnected from both terminal groups).
    /// Disconnected terminal-rooted components yield a partition with an empty boundary.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> partitions = diagram.all_cuts([0], [1])
    ///
    /// Parameters
    /// ----------
    /// source : list[int]
    ///     Diagram vertex IDs required on the first side.
    /// target : list[int]
    ///     Diagram vertex IDs required on the opposite side.
    fn all_cuts(&self, source: Vec<usize>, target: Vec<usize>) -> PyResult<Vec<PyCutPartition>> {
        self.require_complete()?;
        if source.is_empty() || target.is_empty() || source.iter().any(|id| target.contains(id)) {
            return Err(PyValueError::new_err(
                "source and target must be nonempty, disjoint vertex groups",
            ));
        }
        let source = source
            .into_iter()
            .map(|id| self.check_node(id))
            .collect::<PyResult<Vec<_>>>()?;
        let target = target
            .into_iter()
            .map(|id| self.check_node(id))
            .collect::<PyResult<Vec<_>>>()?;
        let graph = self.inner.underlying();
        if source
            .iter()
            .chain(&target)
            .any(|node| graph.iter_crown(*node).next().is_none())
        {
            return Err(PyValueError::new_err(
                "every source and target vertex must have an incident half-edge",
            ));
        }
        let source = graph.combine_to_single_hedgenode(&source);
        let target = graph.combine_to_single_hedgenode(&target);
        if source.hairs.is_empty() || target.hairs.is_empty() {
            return Err(PyValueError::new_err(
                "source and target groups must each have a boundary half-edge",
            ));
        }
        let mut cuts = graph.all_cuts(source, target);
        cuts.sort_by(|a, b| (&a.0, &a.1.left, &a.2).cmp(&(&b.0, &b.1.left, &b.2)));
        Ok(cuts
            .into_iter()
            .map(|(source, boundary, target)| PyCutPartition {
                diagram: self.clone(),
                source_side: source,
                target_side: target,
                boundary_left: boundary.left,
                boundary_right: boundary.right,
            })
            .collect())
    }

    /// Traverse a selected interaction region in depth-first order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> tree = diagram.depth_first_traverse(0)
    ///
    /// Parameters
    /// ----------
    /// root : int
    ///     Diagram vertex ID at which traversal starts.
    /// include : int or None, optional
    ///     Diagram half-edge ID to prioritize at the root.
    #[pyo3(signature = (root, *, include=None))]
    fn depth_first_traverse(
        &self,
        root: usize,
        include: Option<usize>,
    ) -> PyResult<PyTraversalTree> {
        self.traverse(root, include, true)
    }

    /// Traverse a selected interaction region in breadth-first order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> tree = diagram.breadth_first_traverse(0)
    ///
    /// Parameters
    /// ----------
    /// root : int
    ///     Diagram vertex ID at which traversal starts.
    /// include : int or None, optional
    ///     Diagram half-edge ID to prioritize at the root.
    #[pyo3(signature = (root, *, include=None))]
    fn breadth_first_traverse(
        &self,
        root: usize,
        include: Option<usize>,
    ) -> PyResult<PyTraversalTree> {
        self.traverse(root, include, false)
    }

    /// Deserialize a Feynman diagram from its JSON representation.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> encoded = diagram.to_json()
    /// >>> restored = hep.FeynmanDiagram.from_json(model, encoded)
    /// >>> restored.validate()
    /// >>> restored  # render the recovered graph in a notebook
    ///
    /// Parameters
    /// ----------
    /// model : Model
    ///     Model whose stable IDs and fingerprint are referenced by the diagram.
    /// json : str
    ///     JSON text produced by :meth:`FeynmanDiagram.to_json` or another
    ///     schema-compatible producer.
    #[staticmethod]
    fn from_json(model: &PyModel, json: &str) -> PyResult<Self> {
        FeynmanDiagram::from_json(Arc::clone(&model.inner), json)
            .map(Into::into)
            .map_err(error::diagram)
    }

    /// Parse a Feynman diagram from Graphviz DOT text.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> dot = diagram.to_dot()
    /// >>> restored = hep.FeynmanDiagram.from_dot(model, dot)
    /// >>> restored.validate()
    /// >>> restored  # preserve topology through a Graphviz workflow
    ///
    /// Parameters
    /// ----------
    /// model : Model
    ///     Model used to resolve particles and interactions or validate annotated IDs.
    /// dot : str
    ///     Compact physics DOT or annotated HEP DOT. Compact cross-sections mark
    ///     their initial states with is_cut, on an incoming and an outgoing leg or on
    ///     one internal edge. They keep every separating cut as physical unless a
    ///     comma-separated final_state names the particles of the physical cuts.
    #[staticmethod]
    fn from_dot(model: &PyModel, dot: &str) -> PyResult<Self> {
        FeynmanDiagram::from_dot(Arc::clone(&model.inner), dot)
            .map(Into::into)
            .map_err(error::diagram)
    }

    /// Instantiate the model's vertex and propagator Feynman rules.
    ///
    /// Returns a new diagram whose local numerator fragments are built in the
    /// existing half-edge frame. Momentum routing, graph weights, numerator
    /// prefactors and the external-state projector are retained. Only the local
    /// fragments come from the model: a compact DOT graph without ``projector``
    /// and ``overall_factor`` attributes keeps both at 1, whereas a generated
    /// diagram also carries its external-state projector and its sign and
    /// symmetry factors.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep, graph
    /// >>> model = hep.Model.phi4()
    /// >>> diagram = hep.FeynmanDiagram.from_dot(model, '''digraph sunrise {
    /// ...     ext [style=invis];
    /// ...     ext -> a [particle="phi"];
    /// ...     a -> b [particle="phi"];
    /// ...     a -> b [particle="phi"];
    /// ...     a -> b [particle="phi"];
    /// ...     b -> ext [particle="phi"];
    /// ... }''').apply_feynman_rules()
    /// >>> numerator = diagram.numerator_expression(in_lmb=True)
    fn apply_feynman_rules(&self, py: Python<'_>) -> PyResult<Self> {
        let diagram = Arc::clone(&self.inner);
        py.detach(|| diagram.apply_feynman_rules())
            .map(Into::into)
            .map_err(error::generation)
    }

    /// Parse a document containing multiple Feynman diagrams in DOT format.
    /// Graphs are returned in document order and validated against the model.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> dot = "\n".join(item.to_dot() for item in result.diagrams)
    /// >>> restored = hep.FeynmanDiagram.from_dot_set(model, dot)
    /// >>> len(restored) == len(result.diagrams)
    /// True
    ///
    /// Parameters
    /// ----------
    /// model : Model
    ///     Model used to resolve particles and validate diagram metadata.
    /// dot : str
    ///     DOT document containing graph definitions. Annotated exports retain
    ///     each diagram's momentum basis and physical cuts. Invalid graphs fail
    ///     the entire import without returning a partial list.
    #[staticmethod]
    fn from_dot_set(model: &PyModel, dot: &str) -> PyResult<Vec<Self>> {
        FeynmanDiagram::from_dot_set(Arc::clone(&model.inner), dot)
            .map(|diagrams| diagrams.into_iter().map(Into::into).collect())
            .map_err(error::diagram)
    }

    /// Return the diagram name, or ``None`` for an unnamed diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> by_name = {item.name: item for item in result.diagrams}
    #[getter]
    fn name(&self) -> Option<&str> {
        self.inner.name()
    }

    /// Return the stable content-derived hexadecimal diagram ID.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> selected = process.generate_diagrams(loops=1, one_pi="loops", self_energies="all", tadpoles="all", snails="massless", name_prefix="D").select(hep.diagram.Selection(select=[diagram.id]))
    /// >>> assert len(selected.diagrams) == 1
    #[getter]
    fn id(&self) -> PyResult<String> {
        self.inner
            .id()
            .map(|id| id.to_string())
            .map_err(error::diagram)
    }

    /// Return the automorphism count of the graph, the denominator of its symmetry factor.
    ///
    /// The diagram's weight is ``overall_factor_expression(evaluate=True)``, which also
    /// carries fermion signs and the number of graphs that symmetrization or grouping
    /// identified with this one.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> automorphisms = diagram.symmetry_factor
    /// >>> weight = diagram.overall_factor_expression(evaluate=True)
    #[getter]
    fn symmetry_factor(&self) -> u128 {
        self.inner.symmetry_factor()
    }

    /// Return the diagram-wide multiplicative factor as Symbolica source text.
    ///
    /// This string form is useful for serialization. For algebra or notebook
    /// display, prefer ``overall_factor_expression()`` so Symbolica's
    /// rich formatting is preserved.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> source = diagram.overall_factor
    /// >>> factor = diagram.overall_factor_expression()
    /// >>> factor  # rich Symbolica output in a notebook
    #[getter]
    fn overall_factor(&self) -> String {
        self.inner.overall_factor().to_plain_string()
    }

    /// Return the diagram-wide multiplicative factor as a Symbolica expression.
    ///
    /// ``evaluate=True`` evaluates the generator's sign, multiplicity and
    /// symmetry annotations using the shared graph-factor evaluator. Other
    /// symbolic factors remain unchanged.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> factor = diagram.overall_factor_expression()
    /// >>> weighted_numerator = factor * diagram.numerator_expression()
    /// >>> weighted_numerator
    ///
    /// Parameters
    /// ----------
    /// evaluate : bool
    ///     Evaluate known graph-factor annotations while preserving other symbols.
    #[pyo3(signature = (*, evaluate=false))]
    fn overall_factor_expression(&self, evaluate: bool) -> PythonExpression {
        PythonExpression {
            expr: if evaluate {
                feynkit_graph::expressions::evaluate_overall_factor(
                    self.inner.overall_factor().as_view(),
                )
            } else {
                self.inner.overall_factor().clone()
            },
        }
    }

    /// Return the diagram numerator annotation as source text.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> source_text = diagram.numerator
    /// >>> numerator = diagram.numerator_expression()
    #[getter]
    fn numerator(&self) -> PyResult<String> {
        Ok(NumeratorInterface::export(&self.local_numerator(None)?)
            .0
            .to_plain_string())
    }

    /// Return the product of internal propagator denominators as a scalar TensorExpression.
    ///
    /// Each factor retains GammaLoop's four-argument ``denom`` annotation around
    /// q_e² - m_e², with matching momentum labels and symbolic masses. Dimension
    /// defaults to GammaLoop's symbolic dimension; powers may be signed.
    /// The default region excludes external carriers and dummy edges. An explicit
    /// region follows GammaLoop and includes every complete selected edge. Widths,
    /// an imaginary prescription, and custom UFO denominator formulas are excluded.
    /// A selection without internal edges returns one.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> denominator = diagram.denominator_expression(in_lmb=True)
    /// >>> integrand = diagram.numerator_expression(in_lmb=True) / denominator
    /// >>> basis = diagram.loop_momentum_bases()[0]
    /// >>> denominator = diagram.denominator_expression(lmb=basis)
    ///
    /// Parameters
    /// ----------
    /// A complete diagram defaults to internal propagators; a Subgraph uses its region.
    /// edge_powers : mapping[int, int] or None, optional
    ///     Signed propagator powers by diagram edge ID; omitted edges have power one.
    /// dimension : Expression or int or None, optional
    ///     Lorentz dimension; defaults to the shared symbolic dimension.
    /// in_lmb : bool, optional
    ///     Express edge momenta in the diagram's stored loop-momentum basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Basis from this diagram instance. Supplying it enables routing and
    ///     takes precedence over ``in_lmb``, including for a selected region.
    #[pyo3(signature = (*, edge_powers=None, dimension=None, in_lmb=false, lmb=None))]
    fn denominator_expression(
        &self,
        py: Python<'_>,
        edge_powers: Option<BTreeMap<usize, isize>>,
        dimension: Option<ConvertibleToExpression>,
        in_lmb: bool,
        lmb: Option<&PyLoopMomentumBasis>,
    ) -> PyResult<Py<TensorExpression>> {
        let selected = self.selected_region.as_ref().map_or_else(
            || self.inner.internal_subgraph(),
            |region| region.hedges.clone(),
        );
        let powers = edge_powers
            .unwrap_or_default()
            .into_iter()
            .map(|(edge, power)| (feynkit_graph::EdgeId(edge), power))
            .collect();
        let denominator = match dimension {
            Some(dimension) => {
                let dimension = dimension.to_expression();
                let dimension = dimension
                    .expr
                    .as_view()
                    .try_into()
                    .map_err(error::dimension_argument)?;
                self.inner
                    .denominator_of_in_dimension(&selected, &powers, dimension)
            }
            None => self.inner.denominator_of(&selected, &powers),
        }
        .map_err(error::diagram)?;
        let denominator = match lmb {
            Some(basis) => {
                if !Arc::ptr_eq(&basis.owner, &self.owner) {
                    return Err(error::DiagramError::new_err(
                        "momentum basis belongs to a different diagram",
                    ));
                }
                basis.inner.route_expression(&denominator)
            }
            None if in_lmb => self
                .inner
                .loop_momentum_basis()
                .route_expression(&denominator),
            None => denominator,
        };
        TensorExpression::from_atom_interface(py, denominator, None)
    }

    /// Build a complete integral family with preferred or automatic ISPs.
    ///
    /// Physical propagators retain their edge order and model masses. Preferred
    /// independent dot products are appended when they increase the rank;
    /// automatic scalar products fill any remaining directions. Auxiliary
    /// entries have zero powers in the original scalar integral.
    /// Equivalent to ``IntegralFamily.from_diagram(self, independent_dot_products,
    /// kinematics=kinematics)``. Tree diagrams and dependent propagators raise
    /// DiagramError. Use ``propagator_family()`` to extract dependent propagators
    /// for partial fractioning before completing their families.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> family = diagram.integral_family()
    ///
    /// Parameters
    /// ----------
    /// independent_dot_products : list[Expression] or None, optional
    ///     Preferred auxiliary inverse propagators in the routed momenta.
    ///     None selects a suitable basis automatically.
    /// kinematics : Kinematics or None, optional
    ///     External assumptions and dimension; defaults to the diagram's
    ///     symbolic dimension with no on-shell assumptions.
    #[pyo3(signature = (independent_dot_products=None, *, kinematics=None))]
    fn integral_family(
        &self,
        independent_dot_products: Option<Vec<PythonExpression>>,
        kinematics: Option<&PyKinematics>,
    ) -> PyResult<PyIntegralFamily> {
        PyIntegralFamily::from_diagram(self, independent_dot_products, kinematics)
    }

    /// Extract the physical propagators using the diagram's stored momentum routing.
    ///
    /// Reuses the shared propagator builder and model masses. Denominators follow
    /// ascending internal edge IDs, as in ``internal_edges``, retaining bridges
    /// and repeated propagators. Dependent external coordinates are eliminated;
    /// external carriers and dummy edges are excluded. Widths, prescriptions and
    /// custom UFO denominator formulas are not inferred. Tree diagrams raise
    /// DiagramError because they contain no loop integral.
    /// Use ``diagram.integral_family()`` to also complete the basis
    /// with automatic or explicitly chosen auxiliary scalar products.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> family = diagram.propagator_family()
    /// >>> assert len(family.denominators) == len(diagram.internal_edges)
    ///
    /// Parameters
    /// ----------
    /// kinematics : Kinematics or None, optional
    ///     Assumptions on routed momentum names and the Lorentz dimension.
    ///     None uses the shared symbolic dimension with no on-shell assumptions.
    #[pyo3(signature = (*, kinematics=None))]
    fn propagator_family(&self, kinematics: Option<&PyKinematics>) -> PyResult<PyIntegralFamily> {
        self.require_complete()?;
        let default;
        let kinematics = match kinematics {
            Some(context) => &context.inner,
            None => {
                default = feynkit_kinematics::Kinematics::in_dimension(&Atom::var(
                    feynkit_graph::symbols::dimension(),
                ))
                .expect("the shared dimension is a Symbolica symbol");
                &default
            }
        };
        Ok(PyIntegralFamily {
            inner: self
                .inner
                .propagator_family(kinematics)
                .map_err(error::diagram)?,
        })
    }

    /// Return the diagram numerator as a Spenso TensorExpression.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> numerator = diagram.numerator_expression(in_lmb=True)
    /// >>> basis = diagram.loop_momentum_bases()[0]
    /// >>> numerator = diagram.numerator_expression(lmb=basis)
    /// >>> integrand_numerator = diagram.overall_factor_expression() * numerator
    /// >>> integrand_numerator  # native Symbolica algebra and rich display
    ///
    /// Parameters
    /// ----------
    /// without : Subgraph or None, optional
    ///     Ignored region, using GammaLoop boundary and local-factor selection semantics.
    /// in_lmb : bool, optional
    ///     Express edge momenta in the diagram's stored loop-momentum basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Basis from this diagram instance. Supplying it enables routing and
    ///     takes precedence over ``in_lmb``, including for a selected region.
    #[pyo3(signature = (*, without=None, in_lmb=false, lmb=None))]
    fn numerator_expression(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "Subgraph | None"))] without: Option<
            &Bound<'_, PyAny>,
        >,
        in_lmb: bool,
        lmb: Option<&PyLoopMomentumBasis>,
    ) -> PyResult<Py<TensorExpression>> {
        let without = without
            .map(|region| self.region_argument(py, region))
            .transpose()?;
        let numerator = self.local_numerator(without.as_ref())?;
        let numerator = match lmb {
            Some(basis) => {
                if !Arc::ptr_eq(&basis.owner, &self.owner) {
                    return Err(error::DiagramError::new_err(
                        "momentum basis belongs to a different diagram",
                    ));
                }
                basis
                    .inner
                    .route_tensor(&numerator)
                    .map_err(|error| crate::error::DiagramError::new_err(error.to_string()))?
            }
            None if in_lmb => self
                .inner
                .loop_momentum_basis()
                .route_tensor(&numerator)
                .map_err(|error| crate::error::DiagramError::new_err(error.to_string()))?,
            None => numerator,
        };
        TensorExpression::from_structured(py, numerator)
    }

    /// Expand the local integrand through its UV degree of divergence.
    ///
    /// The selected region's loop momenta are scaled together. Propagators are
    /// expanded about the auxiliary mass ``uv_mass``, retaining every power
    /// through logarithmic divergence in ``dimension`` spacetime dimensions.
    /// The result uses edge momenta and the same tagged ``denom`` convention as
    /// :meth:`denominator_expression`; the diagram is unchanged.
    ///
    /// ``numerator`` optionally replaces the local numerator (in edge momenta),
    /// for example after contracting a projector. Overall factors, numerator
    /// prefactors and projectors remain separate unless supplied in it.
    /// ``edge_powers`` uses the signed powers of :meth:`denominator_expression`.
    /// Move rational propagator factors out of a prepared numerator into these
    /// powers so they receive the same auxiliary-mass expansion. Powers do not
    /// change the selected region or its loop integration measure.
    /// Without ``numerator``, an internal line of a region with a loop is refused if its
    /// propagator in the model file has another denominator than ``P^2 - M^2`` (the term
    /// ``i M Gamma`` of its particle is not used), or if it has none and the edge has only
    /// the generated numerator: 1, on a colored line the color identity. If the denominator
    /// is a power of ``P^2 - M^2``, give this power; otherwise give ``numerator``.
    /// Empty, tree and UV-convergent regions return zero. This performs one UV
    /// limit; it does not enumerate forests or integrate the counterterm.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> expanded = diagram.uv_expansion(0)
    /// >>> expansion = expanded  # symbolic Taylor-expanded integrand
    ///
    /// Parameters
    /// ----------
    /// uv_mass : Expression or int
    ///     Auxiliary mass used for the propagator expansion.
    /// dimension : int, optional
    ///     Positive spacetime dimension for UV power counting; defaults to four.
    /// numerator : Expression or TensorExpression or None, optional
    ///     Prepared numerator in edge momenta; None uses the selected local numerator.
    /// edge_powers : mapping[int, int] or None, optional
    ///     Signed propagator powers by diagram edge ID; omitted edges have power one.
    ///     Zero omits the denominator; negative powers put it in the numerator.
    ///     Entries outside the selected internal edges are ignored.
    #[pyo3(signature = (uv_mass, *, dimension=4, numerator=None, edge_powers=None))]
    fn uv_expansion(
        &self,
        py: Python<'_>,
        uv_mass: ConvertibleToExpression,
        dimension: i32,
        #[gen_stub(override_type(type_repr="symbolica.Expression | symbolica.community.tensor.TensorExpression | None", imports=("symbolica", "symbolica.community.tensor")))]
        numerator: Option<&Bound<'_, PyAny>>,
        edge_powers: Option<BTreeMap<usize, isize>>,
    ) -> PyResult<Py<TensorExpression>> {
        let selected = self.selection();
        let powers = edge_powers
            .unwrap_or_default()
            .into_iter()
            .map(|(edge, power)| (feynkit_graph::EdgeId(edge), power))
            .collect();
        let numerator = match numerator {
            Some(value) => match value.extract::<PyRef<'_, TensorExpression>>() {
                Ok(value) => value.structured().clone(),
                Err(_) => NumeratorInterface::admit(
                    value
                        .extract::<ConvertibleToExpression>()?
                        .to_expression()
                        .expr,
                    None,
                )
                .map_err(error::diagram)?,
            },
            None => {
                // A region without a loop gives zero, whatever its lines are.
                if self.loop_count()? > 0 {
                    (self.inner.validate_denominators(&selected, &powers))
                        .map_err(error::diagram)?;
                }
                self.local_numerator(None)?
            }
        };
        let expanded = self
            .inner
            .uv_expansion_tensor_of(
                &selected,
                &uv_mass.to_expression().expr,
                dimension,
                Some(&numerator),
                &powers,
            )
            .map_err(error::diagram)?;
        TensorExpression::from_structured(py, expanded)
    }

    /// Return the additive local UV counterterm, the negative of ``uv_expansion``.
    ///
    /// Arguments and selection semantics are those of :meth:`uv_expansion`.
    /// Add this unintegrated expression to the selected integrand to subtract
    /// its simultaneous UV limit. Subdivergences require separate forest terms.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> from symbolica import S
    /// >>> mass = S("mUV", is_scalar=True)
    /// >>> counterterm = diagram.uv_counterterm(mass)
    ///
    /// Parameters
    /// ----------
    /// uv_mass : Expression or int
    ///     Auxiliary mass used for the propagator expansion.
    /// dimension : int, optional
    ///     Positive spacetime dimension for UV power counting; defaults to four.
    /// numerator : Expression or TensorExpression or None, optional
    ///     Prepared numerator in edge momenta; None uses the selected local numerator.
    /// edge_powers : mapping[int, int] or None, optional
    ///     Signed propagator powers by diagram edge ID; omitted edges have power one.
    ///     Zero omits the denominator; negative powers put it in the numerator.
    ///     Entries outside the selected internal edges are ignored.
    #[pyo3(signature = (uv_mass, *, dimension=4, numerator=None, edge_powers=None))]
    fn uv_counterterm(
        &self,
        py: Python<'_>,
        uv_mass: ConvertibleToExpression,
        dimension: i32,
        #[gen_stub(override_type(type_repr="symbolica.Expression | symbolica.community.tensor.TensorExpression | None", imports=("symbolica", "symbolica.community.tensor")))]
        numerator: Option<&Bound<'_, PyAny>>,
        edge_powers: Option<BTreeMap<usize, isize>>,
    ) -> PyResult<Py<TensorExpression>> {
        let expanded = self.uv_expansion(py, uv_mass, dimension, numerator, edge_powers)?;
        let counterterm = -expanded.borrow(py).structured().clone();
        TensorExpression::from_structured(py, counterterm)
    }

    /// Return the request-wide numerator multiplier with its tensor interface.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> prefactor = diagram.numerator_prefactor_expression()
    /// >>> weighted_numerator = prefactor * diagram.numerator_expression()
    /// >>> weighted_numerator
    fn numerator_prefactor_expression(&self, py: Python<'_>) -> PyResult<Py<TensorExpression>> {
        TensorExpression::from_structured(py, self.inner.numerator_prefactor().clone())
    }

    /// Return the external-state projector with its tensor interface.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> projector = diagram.projector_expression()
    /// >>> projected_numerator = projector * diagram.numerator_expression()
    /// >>> projected_numerator
    fn projector_expression(&self, py: Python<'_>) -> PyResult<Py<TensorExpression>> {
        TensorExpression::from_structured(py, self.inner.projector().clone())
    }

    /// Reduce the numerator and projector using the diagram's internal edge momenta.
    ///
    /// Four-dimensional Lorentz slots are promoted to `D` before reduction.
    /// External momenta remain projector vectors, and the scalar numerator
    /// prefactor remains separate. Requires at least one internal edge.
    /// A supplied expression replaces the numerator and projector, for example
    /// after a UV expansion; it must use the diagram's edge momentum names.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> from symbolica import E
    /// >>> reduced = diagram.tensor_reduce(E("D"))
    ///
    /// Parameters
    /// ----------
    /// dimension : Expression or int
    ///     Lorentz dimension used for the reduction and four-dimensional input slots.
    /// expression : Expression or TensorExpression, optional
    ///     Complete prepared input to reduce instead of the numerator and projector.
    ///     Cannot be combined with an explicit projector.
    /// projector : Expression or TensorExpression or None, optional
    ///     Explicit external tensor projector, required for partial regions unless expression is supplied.
    #[pyo3(signature = (dimension, *, expression=None, projector=None))]
    fn tensor_reduce(
        &self,
        py: Python<'_>,
        dimension: ConvertibleToExpression,
        #[gen_stub(override_type(type_repr="symbolica.Expression | symbolica.community.tensor.TensorExpression | None", imports=("symbolica", "symbolica.community.tensor")))]
        expression: Option<&Bound<'_, PyAny>>,
        #[gen_stub(override_type(type_repr="symbolica.Expression | symbolica.community.tensor.TensorExpression | None", imports=("symbolica", "symbolica.community.tensor")))]
        projector: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Py<TensorExpression>> {
        if expression.is_some() && projector.is_some() {
            return Err(error::DiagramError::new_err(
                "tensor reduction accepts either an expression or a projector, not both",
            ));
        }
        let selected = self.selection();
        let expression = expression
            .map(
                |expression| match expression.extract::<PyRef<'_, TensorExpression>>() {
                    Ok(value) => Ok(value.structured().clone()),
                    Err(_) => NumeratorInterface::admit(
                        expression
                            .extract::<ConvertibleToExpression>()?
                            .to_expression()
                            .expr,
                        None,
                    )
                    .map_err(error::diagram),
                },
            )
            .transpose()?;
        let projector = match projector {
            Some(projector) => match projector.extract::<PyRef<'_, TensorExpression>>() {
                Ok(value) => value.structured().clone(),
                Err(_) => NumeratorInterface::admit(
                    projector
                        .extract::<ConvertibleToExpression>()?
                        .to_expression()
                        .expr,
                    None,
                )
                .map_err(error::diagram)?,
            },
            None if expression.is_some() => {
                NumeratorInterface::admit(Atom::one(), None).map_err(error::diagram)?
            }
            None if self.is_complete() => self.inner.projector().clone(),
            None => {
                return Err(error::DiagramError::new_err(
                    "partial-subgraph tensor reduction requires an explicit projector",
                ));
            }
        };
        let expression = match expression {
            Some(expression) => expression,
            None => {
                // The projector is written independently of the fragments.
                let projector = projector
                    .claim_private_indices(symbols::projector_scope())
                    .map_err(|error| crate::error::DiagramError::new_err(error.to_string()))?;
                self.local_numerator(None)?
                    .try_mul(&projector)
                    .map_err(|error| crate::error::DiagramError::new_err(error.to_string()))?
            }
        };
        let reduction = self
            .inner
            .tensor_reduce_of(
                &selected,
                dimension.to_expression().expr,
                &projector,
                Some(&expression),
            )
            .map_err(error::tensor)?;
        TensorExpression::from_structured(py, reduction.into_expression().map_err(error::tensor)?)
    }

    /// Reduce the finalized numerator and projector with a tensor reducer.
    ///
    /// The result is a Symbolica ``Expression`` using ``spenso::dot`` and
    /// ``spenso::g``. For a fully projected vacuum numerator, all Lorentz
    /// indices disappear and only scalar invariants remain. Residual free
    /// projector indices are preserved as metric tensors; use
    /// :meth:`reduce_tensor_graphs` when scalar graph contributions are
    /// required. The scalar numerator prefactor remains separate and is not
    /// included in this expression.
    ///
    /// Examples
    /// --------
    /// Reduce a vacuum graph after explicitly selecting its integrated momentum head:
    ///
    /// >>> from symbolica import S, E
    /// >>> from symbolica.community import hepkit as hep, graph
    /// >>> model = hep.Model.phi4()
    /// >>> vacuum_diagram = model.process([], []).generate_diagrams(loops=2).diagrams[0]
    /// >>> reducer = hep.TensorReducer(E("4"), integrated=[E("gammalooprs::Q")])
    /// >>> scalar_numerator = vacuum_diagram.reduce_tensor_numerator(reducer)
    ///
    /// Parameters
    /// ----------
    /// reducer : TensorReducer
    ///     Tensor projector and integrated-momentum selection to apply.
    fn reduce_tensor_numerator(
        &self,
        py: Python<'_>,
        reducer: &PyTensorReducer,
    ) -> PyResult<Py<TensorExpression>> {
        self.require_complete()?;
        let reduction = self
            .inner
            .reduce_tensor_numerator(&reducer.inner)
            .map_err(error::tensor)?;
        TensorExpression::from_structured(py, reduction.into_expression().map_err(error::tensor)?)
    }

    /// Split the tensor numerator into scalar contributions on this topology.
    ///
    /// Each returned diagram has one compact reduction term as its numerator,
    /// including that term's exact projector coefficient. The graph topology,
    /// model, denominator data, and topology ID are preserved; deterministic
    /// ``.tensor[index]`` name suffixes distinguish the derived contributions.
    /// The external-state projector is consumed and reset to one, while the
    /// scalar numerator prefactor is retained. The projection must be fully
    /// contracted: any residual indexed Minkowski slot raises
    /// ``TensorReductionError``. Use
    /// :meth:`reduce_tensor_numerator` when residual free Lorentz indices are
    /// intentional.
    ///
    /// Examples
    /// --------
    /// Construct scalar numerator graphs for a vacuum diagram:
    ///
    /// >>> from symbolica import S, E
    /// >>> from symbolica.community import hepkit as hep, graph
    /// >>> model = hep.Model.phi4()
    /// >>> vacuum_diagram = model.process([], []).generate_diagrams(loops=2).diagrams[0]
    /// >>> reducer = hep.TensorReducer(E("4"), integrated=[E("gammalooprs::Q")])
    /// >>> scalar_graphs = vacuum_diagram.reduce_tensor_graphs(reducer)
    ///
    /// Parameters
    /// ----------
    /// reducer : TensorReducer
    ///     Tensor projector and integrated-momentum selection to apply.
    fn reduce_tensor_graphs(&self, reducer: &PyTensorReducer) -> PyResult<Vec<PyFeynmanDiagram>> {
        self.require_complete()?;
        self.inner
            .reduce_tensor_graphs(&reducer.inner)
            .map(|diagrams| diagrams.into_iter().map(Into::into).collect())
            .map_err(error::tensor)
    }

    /// Return physical final-state cuts selected during generation.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> physical_cuts = [cut.edges for cut in diagram.cuts]
    /// >>> assert physical_cuts == []  # ordinary amplitude, not a sewn cross section
    #[getter]
    fn cuts(slf: Py<Self>, py: Python<'_>) -> Vec<PyDiagramCut> {
        let diagram = slf.borrow(py);
        let selected = diagram.selection();
        diagram
            .inner
            .cuts()
            .iter()
            .filter(|cut| {
                cut.left
                    .half_edges
                    .iter()
                    .chain(&cut.right.half_edges)
                    .chain(&cut.cut)
                    .all(|half| {
                        diagram
                            .inner
                            .half_edge_id(*half)
                            .is_some_and(|hedge| selected.includes(&hedge))
                    })
            })
            .map(|inner| PyDiagramCut {
                diagram: slf.clone_ref(py),
                inner: inner.clone(),
            })
            .collect()
    }

    /// Return topology threshold candidates separately from physical cuts.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> partitions = [candidate.edges for candidate in diagram.topology_threshold_candidates]
    #[getter]
    fn topology_threshold_candidates(
        slf: Py<Self>,
        py: Python<'_>,
    ) -> Vec<PyDiagramThresholdCandidate> {
        let diagram = slf.borrow(py);
        let selected = diagram.selection();
        diagram
            .inner
            .topology_threshold_candidates()
            .iter()
            .filter(|cut| {
                cut.left
                    .iter()
                    .chain(&cut.right)
                    .chain(&cut.cut)
                    .all(|half| {
                        diagram
                            .inner
                            .half_edge_id(*half)
                            .is_some_and(|hedge| selected.includes(&hedge))
                    })
            })
            .map(|inner| PyDiagramThresholdCandidate {
                diagram: slf.clone_ref(py),
                inner: inner.clone(),
            })
            .collect()
    }

    /// Return a diagram using the specified loop-edge coordinates, in the supplied order.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> rerouted = diagram.with_loop_momentum_edges(diagram.loop_momentum_basis.loop_edges)
    ///
    /// Parameters
    /// ----------
    /// edges : list[int]
    ///     Diagram edge IDs specifying the requested routing coordinates.
    fn with_loop_momentum_edges(&self, edges: Vec<usize>) -> PyResult<Self> {
        self.require_complete()?;
        self.inner
            .as_ref()
            .clone()
            .with_loop_momentum_edges(
                &edges
                    .into_iter()
                    .map(feynkit_graph::EdgeId)
                    .collect::<Vec<_>>(),
            )
            .map(Into::into)
            .map_err(error::diagram)
    }

    /// Return a diagram whose momentum routing uses the specified spanning forest.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> rerouted = diagram.with_loop_momentum_tree_edges(diagram.loop_momentum_basis.tree_edges)
    ///
    /// Parameters
    /// ----------
    /// edges : list[int]
    ///     Diagram edge IDs specifying the requested routing coordinates.
    fn with_loop_momentum_tree_edges(&self, edges: Vec<usize>) -> PyResult<Self> {
        self.require_complete()?;
        self.inner
            .as_ref()
            .clone()
            .with_loop_momentum_tree_edges(
                &edges
                    .into_iter()
                    .map(feynkit_graph::EdgeId)
                    .collect::<Vec<_>>(),
            )
            .map(Into::into)
            .map_err(error::diagram)
    }

    /// Construct the canonical routing of the selected interaction region.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> basis = diagram.momentum_basis()
    /// >>> routed = basis.route_expression(diagram.numerator_expression())
    #[pyo3(signature = (*))]
    fn momentum_basis(&self) -> PyResult<PyLoopMomentumBasis> {
        self.inner
            .momentum_basis_of(&self.selection())
            .map(|basis| PyLoopMomentumBasis::from_diagram(basis, self))
            .map_err(error::diagram)
    }

    /// Reuse a parent basis's loop coordinates wherever the selected topology permits it.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> basis = diagram.compatible_momentum_basis(diagram.loop_momentum_basis)
    ///
    /// Parameters
    /// ----------
    /// parent : LoopMomentumBasis
    ///     Parent coordinates belonging to this same diagram instance.
    #[pyo3(signature = (parent))]
    fn compatible_momentum_basis(
        &self,
        parent: &PyLoopMomentumBasis,
    ) -> PyResult<PyLoopMomentumBasis> {
        if !Arc::ptr_eq(&parent.owner, &self.owner) {
            return Err(error::DiagramError::new_err(
                "parent momentum basis belongs to a different diagram",
            ));
        }
        self.inner
            .compatible_momentum_basis_of(&self.selection(), &parent.inner)
            .map(|basis| PyLoopMomentumBasis::from_diagram(basis, self))
            .map_err(error::diagram)
    }

    /// Route the selected region after contracting complete internal edges.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> contracted = diagram.filter(edge=lambda edge: edge.is_dummy)
    /// >>> basis = diagram.contracted_momentum_basis(contracted)
    ///
    /// Parameters
    /// ----------
    /// contracted : Subgraph
    ///     Complete internal edges to contract, selected from this diagram.
    #[pyo3(signature = (contracted))]
    fn contracted_momentum_basis(
        &self,
        py: Python<'_>,
        #[gen_stub(override_type(type_repr = "Subgraph"))] contracted: &Bound<'_, PyAny>,
    ) -> PyResult<PyLoopMomentumBasis> {
        let selected = self.selection();
        let contracted = self.selection_argument(py, contracted)?;
        let contracted = linnet::half_edge::subgraph::InternalSubGraph::try_new(
            contracted,
            self.inner.underlying(),
        )
        .ok_or_else(|| {
            error::DiagramError::new_err("contracted region must contain complete internal edges")
        })?;
        self.inner
            .contracted_momentum_basis_of(&selected, &contracted)
            .map(|basis| PyLoopMomentumBasis::from_diagram(basis, self))
            .map_err(error::diagram)
    }

    /// Return the loop-momentum routing selected during generation.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> basis = diagram.loop_momentum_basis
    /// >>> assert len(basis.loop_edges) == diagram.loop_count
    #[getter]
    fn loop_momentum_basis(&self) -> PyResult<PyLoopMomentumBasis> {
        let basis = if self.selected_region.is_some() {
            self.inner
                .compatible_momentum_basis_of(&self.selection(), self.inner.loop_momentum_basis())
                .map_err(error::diagram)?
        } else {
            self.inner.loop_momentum_basis().clone()
        };
        Ok(PyLoopMomentumBasis::from_diagram(basis, self))
    }

    /// Return the number of independent loops in the diagram topology.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> basis = diagram.loop_momentum_bases(limit=1)[0]
    /// >>> len(basis.loop_edges) == diagram.loop_count
    /// True
    #[getter]
    fn loop_count(&self) -> PyResult<usize> {
        if self.selected_region.is_none() {
            return Ok(self.inner.loop_count());
        }
        self.inner
            .momentum_basis_of(&self.selection())
            .map(|basis| basis.loop_edges.len())
            .map_err(error::diagram)
    }

    /// Return the local superficial UV degree of divergence.
    ///
    /// Counts ``dimension * loops`` plus vertex momentum powers and internal
    /// propagator numerator powers minus two per internal propagator. Uses the
    /// stored local numerators; excludes external legs, projectors, and global
    /// prefactors. Vertex momenta scale together, before tensor cancellations.
    /// Zero is logarithmic, positive is power divergent, and negative is
    /// superficially convergent. Subdivergences are not tested. A line with another
    /// denominator in the model file is counted with minus two as well.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> degree = diagram.superficial_degree_of_divergence()
    /// >>> degree_in_six_dimensions = diagram.superficial_degree_of_divergence(dimension=6)
    ///
    /// Parameters
    /// ----------
    /// dimension : int, optional
    ///     Spacetime dimension for each loop integration measure; defaults to four.
    #[pyo3(signature = (*, dimension=4))]
    fn superficial_degree_of_divergence(&self, dimension: i32) -> PyResult<i32> {
        self.inner
            .superficial_degree_of_divergence_of(&self.selection(), dimension)
            .map_err(error::diagram)
    }

    /// Return the diagram's interaction vertices with stable integer identifiers.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> interactions = [model.vertex_rule(vertex.interaction) for vertex in diagram.vertices]
    #[getter]
    pub(crate) fn vertices(&self) -> Vec<PyDiagramVertex> {
        let model = self.inner.model_arc();
        self.inner
            .vertices()
            .filter(|(id, _)| self.includes_vertex(id.0))
            .map(|(id, inner)| PyDiagramVertex {
                id: id.0,
                inner: inner.clone(),
                model: Arc::clone(&model),
                diagram: Arc::clone(&self.inner),
            })
            .collect()
    }

    /// Return every particle line, including dangling and sewn external carriers.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> particles_by_edge = {edge.id: edge.particle_name for edge in diagram.edges}
    #[getter]
    pub(crate) fn edges(&self) -> Vec<PyDiagramEdge> {
        let model = self.inner.model_arc();
        self.inner
            .edges()
            .filter(|(id, _, _)| self.includes_edge(*id))
            .map(|(id, endpoints, inner)| PyDiagramEdge {
                id: id.0,
                source: endpoints.source.map(|vertex| vertex.0),
                target: endpoints.target.map(|vertex| vertex.0),
                inner: inner.clone(),
                model: Arc::clone(&model),
                diagram: Arc::clone(&self.inner),
                owner: Arc::clone(&self.owner),
            })
            .collect()
    }

    /// Return diagram half-edges with their IDs and physics edge objects.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> half_edge_ids = [half_edge.id for half_edge in diagram.half_edges]
    #[getter]
    fn half_edges(&self) -> Vec<PyDiagramHalfEdge> {
        let edges = self
            .edges()
            .into_iter()
            .map(|edge| (edge.id, edge))
            .collect::<BTreeMap<_, _>>();
        let graph = self.inner.underlying();
        self.selection()
            .included_iter()
            .map(|hedge| PyDiagramHalfEdge {
                id: hedge.0,
                vertex: graph.node_id(hedge).0,
                edge: edges[&graph[&hedge].0].clone(),
                flow: match graph.flow(hedge) {
                    Flow::Source => "source",
                    Flow::Sink => "sink",
                },
            })
            .collect()
    }

    /// Return propagators excluding external momentum carriers and dummy edges.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> propagators = [(edge.id, edge.particle_name) for edge in diagram.internal_edges]
    /// >>> assert len(propagators) == 2
    #[getter]
    fn internal_edges(&self) -> Vec<PyDiagramEdge> {
        let complete: BTreeSet<_> = self
            .inner
            .underlying()
            .iter_edges_of(&self.selection())
            .filter_map(|(pair, id, _)| pair.is_paired().then_some(id.0))
            .collect();
        self.edges()
            .into_iter()
            .filter(|edge| {
                !edge.is_external() && !edge.inner.is_dummy && complete.contains(&edge.id)
            })
            .collect()
    }

    /// Return incoming or outgoing external-state momentum carriers.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> external_particles = [edge.particle_name for edge in diagram.external_edges]
    #[getter]
    fn external_edges(&self) -> Vec<PyDiagramEdge> {
        self.edges()
            .into_iter()
            .filter(PyDiagramEdge::is_external)
            .collect()
    }

    /// Validate particle and interaction references against a physics model.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// Validation raises ``DiagramError`` for invalid particle or interaction
    /// references:
    ///
    /// >>> diagram.validate()
    fn validate(&self) -> PyResult<()> {
        self.inner.validate().map_err(error::diagram)
    }

    /// Integrate propagators and an optional CFF numerator over loop energies.
    ///
    /// The measure is :math:`d\ell^0/(2\pi i)` per loop, with contours closed below.
    /// Both representations include contour signs and on-shell factors, and share
    /// ``gammalooprs::OSE(e)`` for :math:`E_e=\sqrt{\boldsymbol{q}_e^2+m_e^2}`.
    /// CFF accepts a polynomial numerator; couplings, graph weights and the spatial measure are separate.
    ///
    /// CFF supports subgraph selections and the constraints below. LTD requires a
    /// complete ordinary diagram and uses its stored ordered loop-momentum basis.
    /// Display either result directly to explore its terms and surfaces in a notebook.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> cff = diagram.integrate_energy(method="cff")
    /// >>> ltd = diagram.integrate_energy(method="ltd")
    /// >>> expression = cff.to_expression()
    ///
    /// Parameters
    /// ----------
    /// method : {"cff", "ltd"}
    ///     Required representation choice. Literal arguments retain the concrete
    ///     return type in editors and type checkers.
    /// max_orientations : int or None, optional
    ///     CFF-only limit on candidate orientations. None imposes no limit.
    /// fixed_orientations : mapping[int, bool] or None, optional
    ///     CFF-only constraints by physical edge ID: False keeps the stored
    ///     direction; True reverses it. None leaves orientations unconstrained.
    /// contracted_edges : sequence[int] or None, optional
    ///     CFF-only physical edge IDs to contract before constructing surfaces.
    ///     None contracts no edges.
    /// initial_state_edges : sequence[int] or None, optional
    ///     CFF-only physical edge IDs whose on-shell energies are moved into
    ///     external energy shifts. None performs no such replacements.
    /// numerator : Expression or None, optional
    ///     CFF polynomial in ``gammalooprs::Q(e, spenso::cind(0))``, using physical
    ///     internal edge IDs. Degree bounds are inferred before momentum routing.
    ///     None selects scalar topology generation. Supplying a numerator uses the
    ///     generalized backend and currently requires an unconstrained complete
    ///     diagram. Express energy dependence explicitly; loop-basis energies and
    ///     unevaluated energy-dependent functions are unsupported.
    ///
    /// Returns
    /// -------
    /// CffRepresentation or LtdRepresentation
    ///     The selected scalar energy representation, with structured term and
    ///     surface inspection, expression conversion and notebook display.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     The method is unknown, or CFF-only options are supplied for LTD.
    #[gen_stub(skip)]
    #[pyo3(signature = (*, method, max_orientations=None, fixed_orientations=None, contracted_edges=None, initial_state_edges=None, numerator=None))]
    #[allow(clippy::too_many_arguments)] // Python options remain explicit keyword-only arguments.
    fn integrate_energy(
        &self,
        py: Python<'_>,
        method: &str,
        max_orientations: Option<usize>,
        fixed_orientations: Option<BTreeMap<usize, bool>>,
        contracted_edges: Option<Vec<usize>>,
        initial_state_edges: Option<Vec<usize>>,
        numerator: Option<ConvertibleToExpression>,
    ) -> PyResult<Py<PyAny>> {
        match method {
            "cff" => Py::new(
                py,
                PyCffRepresentation::from_diagram(
                    py,
                    self,
                    max_orientations,
                    fixed_orientations,
                    contracted_edges,
                    initial_state_edges,
                    numerator,
                )?,
            )
            .map(Py::into_any),
            "ltd" => {
                if max_orientations.is_some()
                    || fixed_orientations.is_some()
                    || contracted_edges.is_some()
                    || initial_state_edges.is_some()
                    || numerator.is_some()
                {
                    return Err(PyValueError::new_err(
                        "numerator, orientation and contraction options apply only to method='cff'",
                    ));
                }
                Py::new(py, PyLtdRepresentation::from_diagram(py, self)?).map(Py::into_any)
            }
            _ => Err(PyValueError::new_err("method must be 'cff' or 'ltd'")),
        }
    }

    /// Serialize the complete diagram to JSON text.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> encoded = diagram.to_json()
    /// >>> restored = hep.FeynmanDiagram.from_json(model, encoded)
    /// >>> restored.validate()
    fn to_json(&self) -> PyResult<String> {
        self.require_complete()?;
        self.inner.to_json().map_err(error::diagram)
    }

    /// Serialize the diagram topology and annotations to Graphviz DOT text.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> dot = diagram.to_dot()
    /// >>> restored = hep.FeynmanDiagram.from_dot(model, dot)
    /// >>> restored.validate()
    fn to_dot(&self) -> PyResult<String> {
        self.require_complete()?;
        self.inner.to_dot().map_err(error::diagram)
    }

    /// Export a self-contained Typst document embedding an outlined SVG.
    ///
    /// Uses the same ``config``, ``momenta``, ``lmb`` and ``highlight`` settings
    /// as ``render``. This explicit vector export uses the optional Python
    /// ``typst`` compiler to outline labels; compiling the exported source
    /// needs no Linnest, Kurvst, MiTeX, or model assets.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> from pathlib import Path
    /// >>> Path("diagram.typ").write_text(diagram.to_linnest(momenta=True))
    ///
    /// Parameters
    /// ----------
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation.
    /// config : RenderSettings or None, optional
    ///     Layout, drawing, and graph style settings, as in ``render``.
    /// momenta : bool, optional
    ///     Draw momentum arrows and labels in the stored basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Routing from this diagram; also enables momentum display.
    /// highlight : Subgraph or None, optional
    ///     Region to highlight in the complete diagram.
    #[pyo3(signature = (*, config=None, style=None, momenta=false, lmb=None, highlight=None))]
    fn to_linnest(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        #[gen_stub(override_type(type_repr = "Subgraph | None"))] highlight: Option<
            &Bound<'_, PyAny>,
        >,
    ) -> PyResult<String> {
        let view = self.render_drawing(py, config, style, momenta, lmb, highlight)?;
        let drawing = view.outlined(py)?;
        let svg = drawing.to_svg()?;
        Ok(typst_export::svg_source(&svg))
    }

    /// Prepare a browser-measured view using the shared physics renderer.
    ///
    /// The notebook browser measures MathML labels and titles before rendering
    /// graph geometry. ``LayoutSettings(impred_labels=True)`` refines the layout
    /// around those measurements. Outside a notebook, ``to_svg()`` and ``save()``
    /// use Typst outlines (when installed) or estimated label sizes; pass
    /// ``drawing.measured(browser="chromium")`` or explicit measurements for
    /// browser-measured output.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> from symbolica.community.graph import LayoutSettings, RenderSettings
    /// >>> settings = RenderSettings(
    /// ...     layouts=LayoutSettings(impred_steps=100))
    /// >>> drawing = diagram.render(momenta=True, config=settings, style=hep.diagram.DiagramStyle(show_particle=False))
    /// >>> drawing
    /// >>> svg = drawing.measured(browser="chromium").to_svg()
    /// >>> drawing = diagram.render(lmb=next(iter(diagram.loop_momentum_bases())))
    ///
    /// Parameters
    /// ----------
    /// view : {"strip", "annulus", "annulus-animate"} or None, optional
    ///     Projection mode; defaults to the strip view (or ``style.annulus``).
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation.
    /// config : RenderSettings or None, optional
    ///     Immutable layout, styling, and physics overrides. Use ``help(RenderSettings)``
    ///     and ``help(LayoutSettings)`` to list the supported options.
    ///     Cross sections open initial-state connections by default; set
    ///     ``split_initial_state=False`` to draw the sewn graph.
    /// momenta : bool, optional
    ///     Show momentum arrows and labels routed in the diagram's stored basis.
    ///     Explicit fields in ``style`` override these display defaults.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit routing from this diagram; also enables momentum display.
    ///     Rendering never changes the diagram's stored loop-momentum basis.
    /// highlight : Subgraph or None, optional
    ///     Highlight a region while preserving the full diagram as muted context.
    ///     A Subgraph highlights its own region by default.
    /// live : bool, optional
    ///     Enable direct-drag live ImPrEd WASM layout on the displayed view.
    /// animate : bool, optional
    ///     Animate the conformal strip-to-annulus wrap for cross-section diagrams.
    #[pyo3(signature = (*, view=None, config=None, style=None, momenta=false, lmb=None, highlight=None, live=false, animate=false))]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn render(
        &self,
        py: Python<'_>,
        view: Option<&str>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        #[gen_stub(override_type(type_repr = "Subgraph | None"))] highlight: Option<
            &Bound<'_, PyAny>,
        >,
        live: bool,
        animate: bool,
    ) -> PyResult<Py<PyAny>> {
        let lower_view = view.map(str::to_ascii_lowercase);
        let view_anim = matches!(
            lower_view.as_deref(),
            Some("annulus-animate" | "annulus_animate" | "animate")
        );
        let want_animate = animate || view_anim;
        let has_is = self.inner.edges().any(|(_, ends, d)| {
            ends.source.is_some() && ends.target.is_some() && d.external.is_some()
        });
        let want_annulus =
            has_is && (want_animate || matches!(lower_view.as_deref(), Some("annulus")));
        if live || want_animate {
            let base = style.cloned().unwrap_or_default().with_annulus(false);
            let opts = PyDiagramStyle::resolve(Some(&base), momenta || lmb.is_some());
            let scene = self
                .inner
                .to_scene(None, &BTreeSet::new(), lmb.map(|b| &b.inner), &opts)
                .map_err(|err| PyValueError::new_err(err.to_string()))?;
            let svg = scene.metadata_svg();
            let mut trace = scene.live_layout_trace(has_is).ok();
            if !live && let Some(t) = trace.as_mut() {
                t.impred_state = None;
            }
            let title = self.inner.name().unwrap_or("Feynman Diagram").to_owned();
            let mut gallery = linnest::svg::HtmlGallery::new(&title);
            gallery.options.bare = true;
            gallery.options.columns = 1;
            gallery.options.searchable = false;
            gallery.options.start_annulus = want_annulus && !want_animate;
            gallery.options.animate_annulus = want_animate && has_is;
            gallery.push(linnest::svg::HtmlCard {
                id: "diagram-0".to_owned(),
                title,
                section: None,
                subtitle: None,
                tags: Vec::new(),
                views: vec![linnest::svg::HtmlView::new(
                    if want_annulus { "Annulus" } else { "Strip" },
                    svg,
                )],
                trace,
            });
            return Ok(Py::new(py, PyDiagramGallery { inner: gallery })?.into_any());
        }
        let drawing = self.render_view(py, view, config, style, momenta, lmb, highlight)?;
        Ok(Py::new(py, drawing)?.into_any())
    }

    /// Export a complete static HTML figure with the same options as ``render``.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> import marimo as mo
    /// >>> mo.iframe(diagram.to_html(momenta=True, browser="chromium"))
    ///
    /// Parameters
    /// ----------
    /// view : {"strip", "annulus"} or None, optional
    ///     Projection mode; defaults to the strip view (or ``style.annulus``).
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation.
    /// config : RenderSettings or None, optional
    ///     Layout, drawing, and graph style settings, as in ``render``.
    /// momenta : bool, optional
    ///     Draw momentum arrows and labels in the stored basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Routing from this diagram; also enables momentum display.
    /// highlight : Subgraph or None, optional
    ///     Region to highlight in the complete diagram.
    /// live : bool, optional
    ///     Embed live ImPrEd WASM dragging into the exported standalone HTML.
    /// browser : {"chromium"} or None, optional
    ///     Explicit headless browser for script exports; none is started implicitly.
    ///     Defaults use a completed measurement, optional Typst, or estimated
    ///     MathML label sizes. For exact notebook measurements, use
    ///     ``render().measured().to_html()`` on the displayed view instead.
    #[pyo3(signature = (*, view=None, config=None, style=None, momenta=false, lmb=None, highlight=None, live=false, browser=None))]
    #[allow(clippy::too_many_arguments)] // Mirrors render's Python keywords plus explicit live/browser selection.
    fn to_html(
        &self,
        py: Python<'_>,
        view: Option<&str>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        #[gen_stub(override_type(type_repr = "Subgraph | None"))] highlight: Option<
            &Bound<'_, PyAny>,
        >,
        live: bool,
        browser: Option<&str>,
    ) -> PyResult<String> {
        let drawing = self.render_view(py, view, config, style, momenta, lmb, highlight)?;
        if !live {
            return drawing.snapshot(py, browser)?.to_html();
        }
        let svg = drawing.snapshot(py, browser)?.to_svg()?;
        let title = self.inner.name().unwrap_or("Feynman Diagram").to_owned();
        let has_is_cuts = self.inner.edges().any(|(_, ends, d)| {
            ends.source.is_some() && ends.target.is_some() && d.external.is_some()
        });
        let base = style.cloned().unwrap_or_default().with_annulus(false);
        let opts = PyDiagramStyle::resolve(Some(&base), momenta || lmb.is_some());
        let scene = self
            .inner
            .to_scene(None, &BTreeSet::new(), lmb.map(|b| &b.inner), &opts)
            .map_err(error::diagram)?;
        let trace = scene.live_layout_trace(has_is_cuts).ok();
        let mut gallery = linnest::svg::HtmlGallery::new(&title);
        gallery.options.columns = 1;
        gallery.options.searchable = false;
        gallery.options.autoplay_trace = false;
        gallery.push(linnest::svg::HtmlCard {
            id: "diagram-0".to_owned(),
            title,
            section: None,
            subtitle: None,
            tags: Vec::new(),
            views: vec![linnest::svg::HtmlView::new("Diagram", svg)],
            trace,
        });
        Ok(gallery.render())
    }

    /// Build a displayable :class:`DiagramGallery` covering this diagram and its selected
    /// physical cuts (with Strip, Annulus, and side-by-side Both comparison + linked hover).
    ///
    /// Examples
    /// --------
    /// >>> gal = diagram.gallery(momenta=True)
    /// >>> len(gal) >= 1
    /// True
    ///
    /// Parameters
    /// ----------
    /// cuts : list[int] or None, optional
    ///     Physical cut indices to include; defaults to all cuts on this diagram.
    /// views : list[str] or None, optional
    ///     Projection views per card (``"strip"`` and/or ``"annulus"``).
    /// config : RenderSettings or None, optional
    ///     Layout, drawing, and graph style overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation overrides.
    /// momenta : bool, optional
    ///     Draw routed momentum arrows and labels in the diagram's stored basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit momentum basis from this diagram; also enables momentum display.
    /// live : bool, optional
    ///     Enable live ImPrEd WASM dragging on gallery cards.
    /// include_trace : bool, optional
    ///     Record the full ImPrEd solver trajectory for replay controls.
    /// browser : {"chromium"} or None, optional
    ///     Explicit headless browser for script exports; none is started implicitly.
    #[pyo3(signature = (*, cuts=None, views=None, config=None, style=None, momenta=false, lmb=None, live=false, include_trace=false, browser=None))]
    #[allow(clippy::too_many_arguments)]
    fn gallery(
        &self,
        py: Python<'_>,
        cuts: Option<Vec<usize>>,
        views: Option<Vec<String>>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        live: bool,
        include_trace: bool,
        browser: Option<&str>,
    ) -> PyResult<PyDiagramGallery> {
        let title = self.inner.name().unwrap_or("Feynman Diagram").to_owned();
        let has_is_cuts = self.inner.edges().any(|(_, ends, d)| {
            ends.source.is_some() && ends.target.is_some() && d.external.is_some()
        });
        let all_cuts = self.inner.cuts();
        let selected_cuts: Vec<usize> = match cuts {
            Some(indices) => {
                for &idx in &indices {
                    if idx >= all_cuts.len() {
                        return Err(PyIndexError::new_err(format!(
                            "cut index {idx} out of range (diagram has {} cuts)",
                            all_cuts.len()
                        )));
                    }
                }
                indices
            }
            None => (0..all_cuts.len()).collect(),
        };
        let requested_views: Vec<String> = match views {
            Some(list) if !list.is_empty() => list,
            _ if has_is_cuts => vec!["strip".to_owned(), "annulus".to_owned()],
            _ => vec!["strip".to_owned()],
        };

        let mut gallery = linnest::svg::HtmlGallery::new(&title);
        gallery.options.subtitle = Some(format!(
            "{} edges · {} physical cuts",
            self.inner.edges().count(),
            selected_cuts.len()
        ));

        let clean_base = style.cloned().unwrap_or_default().clear_cuts();
        let build_views = |card_style: &PyDiagramStyle| -> PyResult<Vec<linnest::svg::HtmlView>> {
            let mut out = Vec::with_capacity(requested_views.len());
            for view_name in &requested_views {
                let lower = view_name.to_ascii_lowercase();
                let (label, annulus) = match lower.as_str() {
                    "strip" | "flat" => ("Strip", false),
                    "annulus" => {
                        if !has_is_cuts {
                            continue;
                        }
                        ("Annulus", true)
                    }
                    other => {
                        return Err(PyValueError::new_err(format!(
                            "unsupported view {other:?}; expected 'strip' or 'annulus'"
                        )));
                    }
                };
                let s = card_style.with_annulus(annulus);
                let svg = self
                    .render_view(py, None, config, Some(&s), momenta, lmb, None)?
                    .snapshot(py, browser)?
                    .to_svg()?;
                out.push(linnest::svg::HtmlView::new(label, svg));
            }
            if out.is_empty() {
                let s = card_style.with_annulus(false);
                let svg = self
                    .render_view(py, None, config, Some(&s), momenta, lmb, None)?
                    .snapshot(py, browser)?
                    .to_svg()?;
                out.push(linnest::svg::HtmlView::new("Strip", svg));
            }
            Ok(out)
        };

        let want_annulus = has_is_cuts
            && requested_views
                .iter()
                .any(|v| v.eq_ignore_ascii_case("annulus"));
        let trace = if include_trace {
            let opts = PyDiagramStyle::resolve(Some(&clean_base), momenta || lmb.is_some());
            let scene = self
                .inner
                .to_scene(None, &BTreeSet::new(), lmb.map(|b| &b.inner), &opts)
                .map_err(error::diagram)?;
            let trace_opts = linnest::svg::TraceOptions {
                include_annulus_morph: want_annulus,
                ..Default::default()
            };
            Some(
                scene
                    .record_layout_trace(&trace_opts)
                    .map_err(PyValueError::new_err)?,
            )
        } else if live {
            let opts = PyDiagramStyle::resolve(Some(&clean_base), momenta || lmb.is_some());
            let scene = self
                .inner
                .to_scene(None, &BTreeSet::new(), lmb.map(|b| &b.inner), &opts)
                .map_err(error::diagram)?;
            scene.live_layout_trace(want_annulus).ok()
        } else {
            None
        };

        gallery.push(linnest::svg::HtmlCard {
            id: "overview".to_owned(),
            title: format!("{title} — full diagram"),
            section: Some("Overview".to_owned()),
            subtitle: Some(if has_is_cuts {
                "cross-section topology".to_owned()
            } else {
                "amplitude topology".to_owned()
            }),
            tags: Vec::new(),
            views: build_views(&clean_base)?,
            trace,
        });

        for idx in selected_cuts {
            let cut = &all_cuts[idx];
            let cut_edges: Vec<String> = cut.cut.iter().map(|e| format!("e{}", e.edge.0)).collect();
            let cut_style = clean_base.with_cut(idx);
            let cut_trace = if live {
                let opts = PyDiagramStyle::resolve(Some(&cut_style), momenta || lmb.is_some());
                self.inner
                    .to_scene(None, &BTreeSet::new(), lmb.map(|b| &b.inner), &opts)
                    .ok()
                    .and_then(|scene| scene.live_layout_trace(want_annulus).ok())
            } else {
                None
            };
            gallery.push(linnest::svg::HtmlCard {
                id: format!("cut-{idx}"),
                title: format!("Cut #{idx}"),
                section: Some("Physical cuts".to_owned()),
                subtitle: Some(format!("cut edges: {}", cut_edges.join(", "))),
                tags: cut_edges,
                views: build_views(&cut_style)?,
                trace: cut_trace,
            });
        }

        Ok(PyDiagramGallery { inner: gallery })
    }

    /// Export a self-contained interactive HTML gallery string.
    ///
    /// Examples
    /// --------
    /// >>> html = diagram.to_gallery_html(momenta=True)
    /// >>> "<html" in html
    /// True
    ///
    /// Parameters
    /// ----------
    /// cuts : list[int] or None, optional
    ///     Physical cut indices to include; defaults to all cuts on this diagram.
    /// views : list[str] or None, optional
    ///     Projection views per card (``"strip"`` and/or ``"annulus"``).
    /// config : RenderSettings or None, optional
    ///     Layout, drawing, and graph style overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation overrides.
    /// momenta : bool, optional
    ///     Draw routed momentum arrows and labels in the diagram's stored basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit momentum basis from this diagram; also enables momentum display.
    /// live : bool, optional
    ///     Enable live ImPrEd WASM dragging on gallery cards.
    /// include_trace : bool, optional
    ///     Record the full ImPrEd solver trajectory for replay controls.
    /// browser : {"chromium"} or None, optional
    ///     Explicit headless browser for script exports; none is started implicitly.
    #[pyo3(signature = (*, cuts=None, views=None, config=None, style=None, momenta=false, lmb=None, live=false, include_trace=false, browser=None))]
    #[allow(clippy::too_many_arguments)]
    fn to_gallery_html(
        &self,
        py: Python<'_>,
        cuts: Option<Vec<usize>>,
        views: Option<Vec<String>>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        live: bool,
        include_trace: bool,
        browser: Option<&str>,
    ) -> PyResult<String> {
        Ok(self
            .gallery(
                py,
                cuts,
                views,
                config,
                style,
                momenta,
                lmb,
                live,
                include_trace,
                browser,
            )?
            .to_html())
    }

    /// Record the ImPrEd (+ optional Conformal Wrap) solver trajectory and return an
    /// auto-playing :class:`DiagramGallery` player widget for notebooks or standalone HTML.
    ///
    /// Examples
    /// --------
    /// >>> player = diagram.watch_layout(annulus=True, momenta=True)
    /// >>> len(player)
    /// 1
    ///
    /// Parameters
    /// ----------
    /// annulus : bool, optional
    ///     Include the conformal strip-to-annulus wrap phase for cross sections.
    /// cut : int or None, optional
    ///     Optional physical cut index to overlay during replay.
    /// progress_every : int, optional
    ///     Number of ImPrEd iterations between recorded trace frames.
    /// config : RenderSettings or None, optional
    ///     Layout, drawing, and graph style overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation overrides.
    /// momenta : bool, optional
    ///     Draw routed momentum arrows and labels in the diagram's stored basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit momentum basis from this diagram; also enables momentum display.
    /// browser : {"chromium"} or None, optional
    ///     Explicit headless browser for script exports; none is started implicitly.
    #[pyo3(signature = (*, annulus=true, cut=None, progress_every=4, config=None, style=None, momenta=false, lmb=None, browser=None))]
    #[allow(clippy::too_many_arguments)]
    fn watch_layout(
        &self,
        py: Python<'_>,
        annulus: bool,
        cut: Option<usize>,
        progress_every: usize,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        browser: Option<&str>,
    ) -> PyResult<PyDiagramGallery> {
        let title = self.inner.name().unwrap_or("Feynman Diagram").to_owned();
        let has_is_cuts = self.inner.edges().any(|(_, ends, d)| {
            ends.source.is_some() && ends.target.is_some() && d.external.is_some()
        });
        let mut base = style.cloned().unwrap_or_default().clear_cuts();
        if let Some(idx) = cut {
            base = base.with_cut(idx);
        }
        let strip_style = base.with_annulus(false);
        let opts = PyDiagramStyle::resolve(Some(&strip_style), momenta || lmb.is_some());
        let scene = self
            .inner
            .to_scene(None, &BTreeSet::new(), lmb.map(|b| &b.inner), &opts)
            .map_err(error::diagram)?;
        let trace_opts = linnest::svg::TraceOptions {
            progress_every: progress_every.max(1),
            include_annulus_morph: annulus && has_is_cuts,
            ..linnest::svg::TraceOptions::default()
        };
        let trace = scene
            .record_layout_trace(&trace_opts)
            .map_err(PyValueError::new_err)?;

        let mut views = vec![linnest::svg::HtmlView::new(
            "Strip",
            self.render_view(py, None, config, Some(&strip_style), momenta, lmb, None)?
                .snapshot(py, browser)?
                .to_svg()?,
        )];
        if annulus && has_is_cuts {
            let ann_style = base.with_annulus(true);
            views.push(linnest::svg::HtmlView::new(
                "Annulus",
                self.render_view(py, None, config, Some(&ann_style), momenta, lmb, None)?
                    .snapshot(py, browser)?
                    .to_svg()?,
            ));
        }

        let mut gallery = linnest::svg::HtmlGallery::new(format!("{title} — live layout"));
        gallery.options.subtitle = Some(format!(
            "{} recorded frames · EC-planar seed → ImPrEd{}",
            trace.frames.len(),
            if annulus && has_is_cuts {
                " → Conformal wrap"
            } else {
                ""
            }
        ));
        gallery.options.columns = 1;
        gallery.options.searchable = false;
        gallery.options.autoplay_trace = true;
        gallery.push(linnest::svg::HtmlCard {
            id: "live-layout".to_owned(),
            title: format!("{title} — live layout"),
            section: None,
            subtitle: gallery.options.subtitle.clone(),
            tags: Vec::new(),
            views,
            trace: Some(trace),
        });
        Ok(PyDiagramGallery { inner: gallery })
    }

    /// Start an interactive, crossing-free live ImPrEd layout stream
    /// bound to this diagram's geometry.
    ///
    /// Returns an `ImpredStream` with `.frame()`, `.step(iterations=1)`,
    /// `.set_drag(node, x, y)`, `.clear_drag()`, `.set_pinned(node, pinned)`,
    /// `.clear_pins()`, and `.reheat(warm_u=0.25)` for driving live ImPrEd
    /// directly from Python / Marimo / Jupyter widgets.
    ///
    /// Examples
    /// --------
    /// >>> stream = diagram.impred_stream()
    /// >>> frame = stream.step(5)
    /// >>> frame["iteration"] >= 5
    /// True
    ///
    /// Parameters
    /// ----------
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation overrides.
    /// momenta : bool, optional
    ///     Include routed momentum metadata when building the scene.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit momentum basis from this diagram.
    #[pyo3(signature = (*, style=None, momenta=false, lmb=None))]
    fn impred_stream(
        &self,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
    ) -> PyResult<PyDiagramImpredStream> {
        let base = style.cloned().unwrap_or_default().with_annulus(false);
        let opts = PyDiagramStyle::resolve(Some(&base), momenta || lmb.is_some());
        let scene = self
            .inner
            .to_scene(None, &BTreeSet::new(), lmb.map(|b| &b.inner), &opts)
            .map_err(error::diagram)?;
        let stream = linnest::ImpredStream::from_scene(&scene).map_err(PyValueError::new_err)?;
        Ok(PyDiagramImpredStream { inner: stream })
    }

    /// Render the diagram as HTML in Marimo, Jupyter, and IPython.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(diagram)
    ///
    /// Parameters
    /// ----------
    /// include : list[str] or None, optional
    ///     MIME types requested by the frontend; None allows all available types.
    /// exclude : list[str] or None, optional
    ///     MIME types omitted from the frontend response.
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        let view = self.render_view(py, None, None, None, false, None, None)?;
        view._repr_mimebundle_(py, include, exclude)
    }

    /// Return Marimo MIME data for the browser-measured diagram view.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> view = diagram.render(momenta=True)
    /// >>> view  # notebook display measures labels before mounting the diagram
    /// >>> snapshot = view.measured(browser="chromium")
    fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let view = self.render_view(py, None, None, None, false, None, None)?;
        view._mime_(py)
    }

    /// Write a concise summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(diagram)
    ///
    /// Parameters
    /// ----------
    /// pretty : Any
    ///     The IPython pretty-printer object.
    /// cycle : bool
    ///     Whether this object is part of a recursive formatting cycle.
    fn _repr_pretty_(&self, pretty: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        let text = if cycle {
            "...".to_owned()
        } else {
            self.__repr__()?
        };
        pretty.call_method1("text", (text,))?;
        Ok(())
    }

    /// Enumerate valid loop-momentum bases for this diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// Limit exploratory calculations to the first basis:
    ///
    /// >>> basis = diagram.loop_momentum_bases(limit=1)[0]
    /// >>> routing = {
    /// ...     edge_id: signature.format_momentum()
    /// ...     for edge_id, signature in basis.edge_signatures.items()
    /// ... }
    ///
    /// Parameters
    /// ----------
    /// limit : int or None
    ///     Maximum number of bases to return. Pass ``None`` to enumerate every
    ///     valid basis.
    #[pyo3(signature = (limit=None))]
    fn loop_momentum_bases(
        &self,
        py: Python<'_>,
        limit: Option<usize>,
    ) -> PyResult<Vec<PyLoopMomentumBasis>> {
        let selected = self.selection();
        let diagram = self.inner.clone();
        py.detach(move || diagram.loop_momentum_bases_of(&selected, limit.unwrap_or(usize::MAX)))
            .map(|bases| {
                bases
                    .into_iter()
                    .map(|basis| PyLoopMomentumBasis::from_diagram(basis, self))
                    .collect()
            })
            .map_err(error::diagram)
    }

    /// Return a concise description of the diagram and its loop count.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``FeynmanDiagram`` class example:
    ///
    /// >>> print(diagram)
    fn __repr__(&self) -> PyResult<String> {
        Ok(format!(
            "{}(name={}, loops={}, vertices={}, edges={})",
            if self.selected_region.is_some() {
                "Subgraph"
            } else {
                "FeynmanDiagram"
            },
            self.inner
                .name()
                .map_or_else(|| "None".to_owned(), |name| format!("{name:?}")),
            self.loop_count()?,
            self.vertices().len(),
            self.edges().len()
        ))
    }
}

/// A selected region (subgraph) within a ``FeynmanDiagram``.
///
/// Construct with ``diagram.subgraph(...)`` or ``diagram.filter(...)``. Inherited
/// physics operations use this selection, with original edge IDs and momentum
/// coordinates. Display keeps the full original graph as muted context.
/// ``excise()`` creates independent topology and routing when those are needed.
///
/// Examples
/// --------
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep, graph
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> result = process.generate_diagrams(loops=1, one_pi="loops", self_energies="all", tadpoles="all", snails="massless", name_prefix="D")
/// >>> diagram = result.diagrams[0]
/// >>> region = diagram.filter(edge=lambda edge: not edge.is_external)
/// >>> left = diagram.subgraph(nodes=[0])
/// >>> right = diagram.subgraph(nodes=[1])
/// >>> common = left & right
/// >>> independent = region.excise()
/// >>> independent.validate()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Subgraph", module = "symbolica.community.hepkit.diagram", extends=PyFeynmanDiagram, frozen)]
pub struct PySubgraph {}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PySubgraph {
    /// Return a full view of the immutable original diagram, sharing the same underlying diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> assert region.original.id == diagram.id
    #[getter]
    fn original(slf: PyRef<'_, Self>) -> PyFeynmanDiagram {
        slf.into_super().whole()
    }

    /// Extract this selected region as an independent ``FeynmanDiagram`` with external legs along its boundary.
    ///
    /// Complete interaction crowns are retained. Only selected internal pairs stay
    /// paired; remaining incident halves become boundary legs. Proper regions get
    /// independent momentum coordinates and unit global weights and projector.
    /// Excising the complete original preserves its factors, cuts and routing.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> region = diagram.subgraph(nodes=[0])
    /// >>> independent = region.excise()
    /// >>> independent.validate()
    fn excise(slf: PyRef<'_, Self>) -> PyResult<PyFeynmanDiagram> {
        let diagram = slf.into_super();
        diagram
            .inner
            .excise(
                &diagram.selection(),
                &diagram
                    .isolated_nodes()
                    .into_iter()
                    .map(feynkit_graph::VertexId)
                    .collect::<Vec<_>>(),
            )
            .map(Into::into)
            .map_err(error::diagram)
    }

    /// Return the diagram half-edge IDs in this region.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> selected_half_edges = region.half_edge_indices()
    /// >>> selected = region.original.subgraph(half_edges=selected_half_edges)
    fn half_edge_indices(slf: PyRef<'_, Self>) -> Vec<usize> {
        slf.into_super()
            .selection()
            .included_iter()
            .map(|hedge| hedge.0)
            .collect()
    }

    /// Return explicitly selected vertices with no incident half-edges.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> isolated_vertices = region.isolated_node_indices()
    fn isolated_node_indices(slf: PyRef<'_, Self>) -> Vec<usize> {
        slf.into_super().isolated_nodes().into_iter().collect()
    }

    /// Return the number of selected half-edges, excluding isolated vertices.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> assert region.n_half_edges == len(region.half_edge_indices())
    #[getter]
    fn n_half_edges(slf: PyRef<'_, Self>) -> usize {
        slf.into_super().selection().n_included()
    }

    /// Count selected half-edges and explicitly selected isolated vertices.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> size = len(region)
    fn __len__(slf: PyRef<'_, Self>) -> usize {
        let diagram = slf.into_super();
        diagram.selection().n_included() + diagram.isolated_nodes().len()
    }

    /// Test whether any half-edge or isolated vertex is selected.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> nonempty = bool(region)
    fn __bool__(slf: PyRef<'_, Self>) -> bool {
        Self::__len__(slf) != 0
    }

    /// Intersect two regions belonging to the same original diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> common = left & right
    ///
    /// Parameters
    /// ----------
    /// other : FeynmanDiagram
    ///     Region or full diagram sharing this region's immutable original.
    fn __and__(
        slf: PyRef<'_, Self>,
        py: Python<'_>,
        other: &PyFeynmanDiagram,
    ) -> PyResult<Py<PySubgraph>> {
        let diagram = slf.into_super();
        if !Arc::ptr_eq(&diagram.inner, &other.inner) {
            return Err(PyValueError::new_err(
                "subgraphs belong to different original diagrams",
            ));
        }
        diagram.view(
            py,
            DiagramSelection {
                hedges: diagram.selection().intersection(&other.selection()),
                isolated: diagram
                    .isolated_nodes()
                    .intersection(&other.isolated_nodes())
                    .copied()
                    .collect(),
            },
        )
    }

    /// Unite two regions belonging to the same original diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> combined = left | right
    ///
    /// Parameters
    /// ----------
    /// other : FeynmanDiagram
    ///     Region or full diagram sharing this region's immutable original.
    fn __or__(
        slf: PyRef<'_, Self>,
        py: Python<'_>,
        other: &PyFeynmanDiagram,
    ) -> PyResult<Py<PySubgraph>> {
        let diagram = slf.into_super();
        if !Arc::ptr_eq(&diagram.inner, &other.inner) {
            return Err(PyValueError::new_err(
                "subgraphs belong to different original diagrams",
            ));
        }
        diagram.view(
            py,
            DiagramSelection {
                hedges: diagram.selection().union(&other.selection()),
                isolated: diagram
                    .isolated_nodes()
                    .union(&other.isolated_nodes())
                    .copied()
                    .collect(),
            },
        )
    }

    /// Select elements present in exactly one of two regions.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> exclusive = left ^ right
    ///
    /// Parameters
    /// ----------
    /// other : FeynmanDiagram
    ///     Region or full diagram sharing this region's immutable original.
    fn __xor__(
        slf: PyRef<'_, Self>,
        py: Python<'_>,
        other: &PyFeynmanDiagram,
    ) -> PyResult<Py<PySubgraph>> {
        let diagram = slf.into_super();
        if !Arc::ptr_eq(&diagram.inner, &other.inner) {
            return Err(PyValueError::new_err(
                "subgraphs belong to different original diagrams",
            ));
        }
        diagram.view(
            py,
            DiagramSelection {
                hedges: diagram.selection().sym_diff(&other.selection()),
                isolated: diagram
                    .isolated_nodes()
                    .symmetric_difference(&other.isolated_nodes())
                    .copied()
                    .collect(),
            },
        )
    }

    /// Remove the other region's elements from this selection.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> remaining = left - right
    ///
    /// Parameters
    /// ----------
    /// other : FeynmanDiagram
    ///     Region or full diagram sharing this region's immutable original.
    fn __sub__(
        slf: PyRef<'_, Self>,
        py: Python<'_>,
        other: &PyFeynmanDiagram,
    ) -> PyResult<Py<PySubgraph>> {
        let diagram = slf.into_super();
        if !Arc::ptr_eq(&diagram.inner, &other.inner) {
            return Err(PyValueError::new_err(
                "subgraphs belong to different original diagrams",
            ));
        }
        diagram.view(
            py,
            DiagramSelection {
                hedges: diagram.selection().subtract(&other.selection()),
                isolated: diagram
                    .isolated_nodes()
                    .difference(&other.isolated_nodes())
                    .copied()
                    .collect(),
            },
        )
    }

    /// Complement the region relative to its immutable original diagram.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``Subgraph`` class example:
    ///
    /// >>> outside = ~region
    fn __invert__(slf: PyRef<'_, Self>, py: Python<'_>) -> PyResult<Py<PySubgraph>> {
        let diagram = slf.into_super();
        diagram.view(
            py,
            DiagramSelection {
                hedges: diagram
                    .inner
                    .underlying()
                    .full_filter()
                    .subtract(&diagram.selection()),
                isolated: diagram
                    .whole()
                    .isolated_nodes()
                    .difference(&diagram.isolated_nodes())
                    .copied()
                    .collect(),
            },
        )
    }
}

/// A self-contained interactive HTML diagram gallery and live-layout player.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> diagram = process.generate_diagrams(loops=1, name_prefix="D").diagrams[0]
/// >>> gal = diagram.gallery(momenta=True)
/// >>> len(gal) >= 1
/// True
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "DiagramGallery",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    skip_from_py_object
)]
#[derive(Clone, Debug)]
pub(crate) struct PyDiagramGallery {
    inner: linnest::svg::HtmlGallery,
}

impl From<linnest::svg::HtmlGallery> for PyDiagramGallery {
    fn from(inner: linnest::svg::HtmlGallery) -> Self {
        Self { inner }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage)]
#[pymethods]
impl PyDiagramGallery {
    /// Build an interactive :class:`DiagramGallery` from any sequence of :class:`FeynmanDiagram`
    /// and/or :class:`DiagramCut` objects.
    ///
    /// Examples
    /// --------
    /// >>> gal = hep.diagram.DiagramGallery([diagram], title="Diagrams", momenta=True)
    /// >>> len(gal)
    /// 1
    ///
    /// Parameters
    /// ----------
    /// items : iterable[FeynmanDiagram | DiagramCut]
    ///     Diagrams and/or physical cuts to include in the gallery.
    /// title : str, optional
    ///     Title shown in the gallery header.
    /// views : list[str] or None, optional
    ///     Projection views per card (``"strip"`` and/or ``"annulus"``). Cards
    ///     without an applicable view, including for an empty list, show the strip view.
    /// config : RenderSettings or None, optional
    ///     Layout, drawing, and graph style overrides.
    /// style : DiagramStyle or None, optional
    ///     Particle, momentum, and physical index presentation overrides.
    /// momenta : bool, optional
    ///     Draw routed momentum arrows and labels in each diagram's stored basis.
    /// lmb : LoopMomentumBasis or None, optional
    ///     Explicit momentum basis applied to matching diagrams.
    /// live : bool, optional
    ///     Enable live ImPrEd WASM dragging on gallery cards.
    /// browser : {"chromium"} or None, optional
    ///     Explicit headless browser for script exports; none is started implicitly.
    #[new]
    #[pyo3(signature = (items, *, title="Feynman Diagrams", views=None, config=None, style=None, momenta=false, lmb=None, live=false, browser=None))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python<'_>,
        items: &Bound<'_, PyAny>,
        title: &str,
        views: Option<Vec<String>>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        live: bool,
        browser: Option<&str>,
    ) -> PyResult<Self> {
        let mut out = linnest::svg::HtmlGallery::new(title);
        let requested_views =
            views.unwrap_or_else(|| vec!["strip".to_owned(), "annulus".to_owned()]);
        for (idx, item) in items.try_iter()?.enumerate() {
            let item = item?;
            if let Ok(diagram) = item.extract::<PyRef<'_, PyFeynmanDiagram>>() {
                let name = diagram
                    .inner
                    .name()
                    .map(str::to_owned)
                    .unwrap_or_else(|| format!("Diagram #{idx}"));
                let has_is = diagram.inner.edges().any(|(_, ends, d)| {
                    ends.source.is_some() && ends.target.is_some() && d.external.is_some()
                });
                let mut card_views = Vec::new();
                for v in &requested_views {
                    let lower = v.to_ascii_lowercase();
                    let (label, view_arg) = match lower.as_str() {
                        "strip" | "flat" => ("Strip", "strip"),
                        "annulus" if has_is => ("Annulus", "annulus"),
                        "annulus" => continue,
                        other => {
                            return Err(PyValueError::new_err(format!(
                                "unsupported view {other:?}; expected 'strip' or 'annulus'"
                            )));
                        }
                    };
                    let svg = diagram
                        .render_view(py, Some(view_arg), config, style, momenta, lmb, None)?
                        .snapshot(py, browser)?
                        .to_svg()?;
                    card_views.push(linnest::svg::HtmlView::new(label, svg));
                }
                if card_views.is_empty() {
                    let svg = diagram
                        .render_view(py, Some("strip"), config, style, momenta, lmb, None)?
                        .snapshot(py, browser)?
                        .to_svg()?;
                    card_views.push(linnest::svg::HtmlView::new("Strip", svg));
                }
                let trace = if live {
                    let base = style.cloned().unwrap_or_default().with_annulus(false);
                    let opts = PyDiagramStyle::resolve(Some(&base), momenta || lmb.is_some());
                    diagram
                        .inner
                        .to_scene(None, &BTreeSet::new(), lmb.map(|b| &b.inner), &opts)
                        .ok()
                        .and_then(|scene| scene.live_layout_trace(has_is).ok())
                } else {
                    None
                };
                out.push(linnest::svg::HtmlCard {
                    id: format!("item-{idx}"),
                    title: name,
                    section: Some(if has_is {
                        "Cross-sections".to_owned()
                    } else {
                        "Amplitudes".to_owned()
                    }),
                    subtitle: Some(format!("{} edges", diagram.inner.edges().count())),
                    tags: Vec::new(),
                    views: card_views,
                    trace,
                });
            } else if let Ok(cut) = item.extract::<PyRef<'_, PyDiagramCut>>() {
                let cut_edges: Vec<String> = cut
                    .inner
                    .cut
                    .iter()
                    .map(|e| format!("e{}", e.edge.0))
                    .collect();
                let mut card_views = Vec::new();
                for v in &requested_views {
                    let lower = v.to_ascii_lowercase();
                    let (label, view_arg) = match lower.as_str() {
                        "strip" | "flat" => ("Strip", "strip"),
                        "annulus" => ("Annulus", "annulus"),
                        other => {
                            return Err(PyValueError::new_err(format!(
                                "unsupported view {other:?}; expected 'strip' or 'annulus'"
                            )));
                        }
                    };
                    let svg = cut
                        .render_view(py, Some(view_arg), config, style, momenta, lmb)?
                        .snapshot(py, browser)?
                        .to_svg()?;
                    card_views.push(linnest::svg::HtmlView::new(label, svg));
                }
                if card_views.is_empty() {
                    let svg = cut
                        .render_view(py, Some("strip"), config, style, momenta, lmb)?
                        .snapshot(py, browser)?
                        .to_svg()?;
                    card_views.push(linnest::svg::HtmlView::new("Strip", svg));
                }
                let trace = if live {
                    let owner = cut.diagram.borrow(py);
                    let base = style
                        .cloned()
                        .unwrap_or_default()
                        .clear_cuts()
                        .with_annulus(false);
                    let opts = PyDiagramStyle::resolve(Some(&base), momenta || lmb.is_some());
                    owner
                        .inner
                        .to_cut_scene(&cut.inner, lmb.map(|b| &b.inner), &opts)
                        .ok()
                        .and_then(|scene| scene.live_layout_trace(true).ok())
                } else {
                    None
                };
                out.push(linnest::svg::HtmlCard {
                    id: format!("item-{idx}"),
                    title: format!("Cut #{idx}"),
                    section: Some("Physical cuts".to_owned()),
                    subtitle: Some(format!("cut edges: {}", cut_edges.join(", "))),
                    tags: cut_edges,
                    views: card_views,
                    trace,
                });
            } else {
                return Err(PyTypeError::new_err(
                    "DiagramGallery() items must be FeynmanDiagram or DiagramCut instances",
                ));
            }
        }
        out.options.subtitle = Some(format!("{} diagram(s)", out.cards.len()));
        Ok(Self { inner: out })
    }

    /// Return the self-contained HTML5 document string.
    ///
    /// Examples
    /// --------
    /// >>> html = gal.to_html()
    /// >>> "<html" in html
    /// True
    fn to_html(&self) -> String {
        self.inner.render()
    }

    /// Write the interactive HTML gallery to ``path``.
    ///
    /// Examples
    /// --------
    /// >>> import pathlib, tempfile
    /// >>> with tempfile.TemporaryDirectory() as tmp:
    /// ...     path = pathlib.Path(tmp) / "diagrams.html"
    /// ...     gal.save(path)
    /// ...     assert path.read_text() == gal.to_html()
    ///
    /// Parameters
    /// ----------
    /// path : os.PathLike or str
    ///     Destination HTML file path to write.
    fn save(&self, path: std::path::PathBuf) -> PyResult<()> {
        self.inner
            .write_to(&path)
            .map_err(|err| pyo3::exceptions::PyIOError::new_err(err.to_string()))
    }

    /// Write the gallery to a temporary HTML file and open it in the default web browser.
    ///
    /// Examples
    /// --------
    /// >>> path = gal.open()
    fn open(&self, py: Python<'_>) -> PyResult<String> {
        let path = std::env::temp_dir().join(format!(
            "linnest-gallery-{}.html",
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_or(0, |d| d.as_millis())
        ));
        self.inner
            .write_to(&path)
            .map_err(|err| pyo3::exceptions::PyIOError::new_err(err.to_string()))?;
        let webbrowser = py.import("webbrowser")?;
        let path_str = path.to_string_lossy().into_owned();
        let _ = webbrowser.call_method1("open", (format!("file://{path_str}"),))?;
        Ok(path_str)
    }

    /// Return the number of diagram cards in this gallery.
    ///
    /// Examples
    /// --------
    /// >>> len(gal) >= 1
    /// True
    fn __len__(&self) -> usize {
        self.inner.cards.len()
    }

    /// Return a concise summary of the gallery title and card count.
    ///
    /// Examples
    /// --------
    /// >>> "DiagramGallery(" in repr(gal)
    /// True
    fn __repr__(&self) -> String {
        format!(
            "DiagramGallery(title={:?}, cards={})",
            self.inner.options.title,
            self.inner.cards.len()
        )
    }

    /// Render the gallery inside an inline ``srcdoc`` iframe in Jupyter and HTML hosts.
    ///
    /// Examples
    /// --------
    /// >>> "<iframe" in gal._repr_html_()
    /// True
    fn _repr_html_(&self) -> String {
        let escaped = self
            .inner
            .render()
            .replace('&', "&amp;")
            .replace('"', "&quot;")
            .replace('<', "&lt;")
            .replace('>', "&gt;");
        let height = if self.inner.options.bare {
            360
        } else if self.inner.cards.len() <= 1 {
            540
        } else {
            760
        };
        let border = if self.inner.options.bare {
            "0"
        } else {
            "1px solid #e2e8f0;border-radius:10px"
        };
        format!(
            "<iframe srcdoc=\"{escaped}\" style=\"width:100%;height:{height}px;border:{border};display:block\"></iframe>"
        )
    }

    /// Marimo display hook: embed via inline ``srcdoc`` iframe inside ``marimo.Html``
    /// so the diagram arrives over the active compressed WebSocket with zero ``/@file/``
    /// HTML round-trip, while serving the ImPrEd WASM kernel lazily out-of-band (and
    /// caching the compiled WASM module across notebook iframes via ``window.parent``).
    ///
    /// Examples
    /// --------
    /// >>> html_el = gal._display_()
    fn _display_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let marimo = py.import("marimo")?;
        let needs_wasm = self.inner.cards.iter().any(|c| {
            c.trace
                .as_ref()
                .and_then(|t| t.impred_state.as_ref())
                .is_some()
        });
        let html_doc = if needs_wasm {
            let wasm_url = py
                .import("marimo._output.data.data")
                .and_then(|mo_data| {
                    let bytes = pyo3::types::PyBytes::new(py, linnest::svg::IMPRED_WASM_GZ);
                    mo_data
                        .call_method1("any_data", (bytes, "wasm.gz"))
                        .and_then(|vf| vf.getattr("url"))
                        .and_then(|u| u.extract::<String>())
                })
                .ok()
                .filter(|u| !u.is_empty());
            if let Some(url) = wasm_url {
                let mut cloned = self.inner.clone();
                cloned.options.wasm_url = Some(url);
                cloned.render()
            } else {
                self.inner.render()
            }
        } else {
            self.inner.render()
        };
        let escaped = html_doc
            .replace('&', "&amp;")
            .replace('"', "&quot;")
            .replace('<', "&lt;")
            .replace('>', "&gt;");
        let height = if self.inner.options.bare {
            360
        } else if self.inner.cards.len() <= 1 {
            420
        } else {
            480
        };
        let iframe = format!(
            "<iframe srcdoc=\"{escaped}\" onload=\"__resizeIframe(this)\" frameborder=\"0\" style=\"width:100%;height:{height}px;border:0;display:block\"></iframe>"
        );
        marimo.call_method1("Html", (iframe,)).map(Bound::unbind)
    }

    /// Marimo MIME protocol hook delegating to :meth:`_display_`.
    ///
    /// Examples
    /// --------
    /// >>> mime, data = gal._mime_()
    fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self._display_(py)?.call_method0(py, "_mime_")
    }

    /// Return a Jupyter/IPython MIME bundle for this gallery.
    ///
    /// Examples
    /// --------
    /// >>> bundle = gal._repr_mimebundle_()
    /// >>> "text/html" in bundle
    /// True
    ///
    /// Parameters
    /// ----------
    /// include : list[str] or None, optional
    ///     MIME types requested by the frontend; None allows all available types.
    /// exclude : list[str] or None, optional
    ///     MIME types omitted from the frontend response.
    #[pyo3(signature = (include=None, exclude=None))]
    fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        let bundle = pyo3::types::PyDict::new(py);
        let allowed = |mime: &str| {
            let inc = include
                .as_ref()
                .is_none_or(|list| list.iter().any(|m| m == mime));
            let exc = exclude
                .as_ref()
                .is_some_and(|list| list.iter().any(|m| m == mime));
            inc && !exc
        };
        if allowed("text/html") {
            bundle.set_item("text/html", self._repr_html_())?;
        }
        if allowed("text/plain") {
            bundle.set_item("text/plain", self.__repr__())?;
        }
        Ok(bundle.into_any().unbind())
    }
}

/// Interactive, crossing-free live ImPrEd solver stream bound to a `FeynmanDiagram`.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.phi4()
/// >>> process = model.process(["phi", "phi"], ["phi", "phi"])
/// >>> diagram = process.generate_diagrams(loops=1, name_prefix="D").diagrams[0]
/// >>> stream = diagram.impred_stream()
/// >>> frame = stream.step(5)
/// >>> frame["iteration"] >= 5
/// True
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    unsendable,
    name = "ImpredStream",
    module = "symbolica.community.hepkit.diagram"
)]
pub(crate) struct PyDiagramImpredStream {
    inner: linnest::ImpredStream,
}

fn frame_to_py_dict<'py>(
    py: Python<'py>,
    frame: linnest::LayoutFrame,
) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
    let dict = pyo3::types::PyDict::new(py);
    let nodes: Vec<(f64, f64)> = frame.nodes.into_iter().map(|p| (p.x, p.y)).collect();
    let paths: Vec<Vec<(f64, f64)>> = frame
        .paths
        .into_iter()
        .map(|route| route.into_iter().map(|p| (p.x, p.y)).collect())
        .collect();
    dict.set_item("nodes", nodes)?;
    dict.set_item("paths", paths)?;
    dict.set_item("iteration", frame.iteration)?;
    dict.set_item("done", frame.done)?;
    dict.set_item("max_movement", frame.max_movement)?;
    Ok(dict)
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyDiagramImpredStream {
    /// Snapshot the current geometry without advancing the solver.
    ///
    /// Examples
    /// --------
    /// >>> snap = stream.frame()
    /// >>> "nodes" in snap
    /// True
    fn frame<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
        frame_to_py_dict(py, self.inner.frame())
    }

    /// Advance the live ImPrEd layout solver by `iterations` crossing-free steps.
    ///
    /// Examples
    /// --------
    /// >>> frame = stream.step(5)
    /// >>> frame["iteration"] >= 5
    /// True
    ///
    /// Parameters
    /// ----------
    /// iterations : int, optional
    ///     Number of ImPrEd solver iterations to execute.
    #[pyo3(signature = (iterations=1))]
    fn step<'py>(
        &mut self,
        py: Python<'py>,
        iterations: usize,
    ) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
        let frame = self.inner.step(iterations).map_err(PyValueError::new_err)?;
        frame_to_py_dict(py, frame)
    }

    /// Pull vertex `node` toward `(x, y)` under ImPrEd's crossing-free constraints.
    ///
    /// Examples
    /// --------
    /// >>> stream.set_drag(0, 1.0, 0.5)
    ///
    /// Parameters
    /// ----------
    /// node : int
    ///     Zero-based vertex index to drag.
    /// x : float
    ///     Target horizontal coordinate in layout units.
    /// y : float
    ///     Target vertical coordinate in layout units.
    fn set_drag(&mut self, node: usize, x: f64, y: f64) {
        self.inner.set_drag(node, x, y);
    }

    /// Pull an internal edge midpoint or dangling half-edge tip toward `(x, y)`
    /// under ImPrEd's crossing-free constraints.
    ///
    /// Examples
    /// --------
    /// >>> stream.set_drag_edge(0, 0.5, 0.5)
    ///
    /// Parameters
    /// ----------
    /// edge : int
    ///     Zero-based edge index to drag.
    /// x : float
    ///     Target horizontal coordinate in layout units.
    /// y : float
    ///     Target vertical coordinate in layout units.
    fn set_drag_edge(&mut self, edge: usize, x: f64, y: f64) {
        self.inner.set_drag_edge(edge, x, y);
    }

    /// Pull a glued pair of left/right seam half-edges together to strip height `y`.
    ///
    /// Examples
    /// --------
    /// >>> stream.set_drag_seam_pair(0, 1, 0.25)
    ///
    /// Parameters
    /// ----------
    /// left_edge : int
    ///     Zero-based index of the left-seam half-edge.
    /// right_edge : int
    ///     Zero-based index of the right-seam half-edge.
    /// y : float
    ///     Shared vertical strip coordinate in layout units.
    fn set_drag_seam_pair(&mut self, left_edge: usize, right_edge: usize, y: f64) {
        self.inner.set_drag_seam_pair(left_edge, right_edge, y);
    }

    /// Release any active vertex drag and leave a warm relaxation tail.
    ///
    /// Examples
    /// --------
    /// >>> stream.clear_drag()
    fn clear_drag(&mut self) {
        self.inner.clear_drag();
    }

    /// Pin or unpin vertex `node` at its current position.
    ///
    /// Examples
    /// --------
    /// >>> stream.set_pinned(0, True)
    ///
    /// Parameters
    /// ----------
    /// node : int
    ///     Zero-based vertex index to pin or unpin.
    /// pinned : bool
    ///     Whether the vertex remains fixed during subsequent iterations.
    fn set_pinned(&mut self, node: usize, pinned: bool) -> PyResult<()> {
        self.inner
            .set_pinned(node, pinned)
            .map_err(PyValueError::new_err)
    }

    /// Unpin all user-pinned vertices.
    ///
    /// Examples
    /// --------
    /// >>> stream.clear_pins()
    fn clear_pins(&mut self) -> PyResult<()> {
        self.inner.clear_pins().map_err(PyValueError::new_err)
    }

    /// Reheat the cooling schedule to `warm_u` in `[0, 1)`.
    ///
    /// Examples
    /// --------
    /// >>> stream.reheat(0.25)
    ///
    /// Parameters
    /// ----------
    /// warm_u : float, optional
    ///     Normalized schedule coordinate in ``[0, 1)`` to rewind to.
    #[pyo3(signature = (warm_u=0.25))]
    fn reheat(&mut self, warm_u: f64) {
        self.inner.reheat(warm_u);
    }
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyDiagramVertex>()?;
    module.add_class::<PyDiagramEdge>()?;
    module.add_class::<PyDiagramHalfEdge>()?;
    module.add_class::<PyCutPartition>()?;
    module.add_class::<PyTraversalTree>()?;
    module.add_class::<PyMomentumSignature>()?;
    module.add_class::<PyLoopMomentumBasis>()?;
    module.add_class::<PyFeynmanDiagram>()?;
    module.add_class::<PySubgraph>()?;
    module.add_class::<PyDiagramCut>()?;
    module.add_class::<PyDiagramCutSide>()?;
    module.add_class::<PyDiagramThresholdCandidate>()?;
    module.add_class::<PyDiagramGallery>()?;
    module.add_class::<PyDiagramImpredStream>()?;
    Ok(())
}

impl PyFeynmanDiagram {
    fn render_drawing(
        &self,
        py: Python<'_>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        highlight: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<PyDiagramView> {
        if let Some(basis) = lmb
            && !Arc::ptr_eq(&basis.owner, &self.owner)
        {
            return Err(error::DiagramError::new_err(
                "momentum basis belongs to a different diagram",
            ));
        }
        let options = PyDiagramStyle::resolve(style, momenta || lmb.is_some());
        let region = self.render_region(py, highlight)?;
        let isolated = region
            .as_ref()
            .map_or_else(BTreeSet::new, |r| r.isolated.clone());
        let scene = self
            .inner
            .to_scene(
                region.as_ref().map(|r| &r.hedges),
                &isolated,
                lmb.map(|b| &b.inner),
                &options,
            )
            .map_err(error::diagram)?;
        PyDiagramView::from_scene(py, scene, config)?.map_svg(display::themed_svg)
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn render_view(
        &self,
        py: Python<'_>,
        view: Option<&str>,
        config: Option<&PyRenderSettings>,
        style: Option<&PyDiagramStyle>,
        momenta: bool,
        lmb: Option<&PyLoopMomentumBasis>,
        highlight: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<PyDiagramView> {
        let effective_style = PyDiagramStyle::apply_view(style, view)?;
        let drawing = self.render_drawing(
            py,
            config,
            effective_style.as_ref(),
            momenta,
            lmb,
            highlight,
        )?;
        let html = display::render_diagram_html(&self.inner, "<!--linnet-svg-0-->");
        Ok(drawing.with_html(html))
    }

    /// The highlighted region: the argument, or this subgraph's own region.
    fn render_region(
        &self,
        py: Python<'_>,
        highlight: Option<&Bound<'_, PyAny>>,
    ) -> PyResult<Option<DiagramSelection>> {
        Ok(highlight
            .map(|value| self.region_argument(py, value))
            .transpose()?
            .or_else(|| self.selected_region.clone()))
    }
}

#[cfg(test)]
mod tests {
    use feynkit_generator::FeynmanDiagramRulesExt;
    use pyo3::Python;
    use pyo3::prelude::{IntoPyObject, PyAnyMethods, PyDictMethods};

    use super::{BTreeMap, ConvertibleToExpression, DiagramSelection, PyFeynmanDiagram};
    use crate::display::tests as display_tests;
    use feynkit_graph::FeynmanDiagram;
    use feynkit_kinematics::symbols as kinematics_symbols;
    use feynkit_model::Model;
    use linnet::half_edge::involution::EdgeIndex;
    use linnet::half_edge::subgraph::{ModifySubSet, SuBitGraph, SubSetLike};
    use pyo3::types::PyDict;
    use pyo3::types::PyModule;
    use std::ptr;
    use std::sync::Arc;
    use symbolica::atom::Atom;
    use symbolica::atom::FunctionBuilder;

    #[test]
    fn native_diagram_borrow_preserves_complete_selection_semantics() {
        let native = FeynmanDiagram::from_dot(
            Model::phi4(),
            r#"digraph { a -> a [particle="phi"]; a -> a [particle="phi"]; }"#,
        )
        .unwrap();
        let shared = Arc::new(native);
        let mut diagram = PyFeynmanDiagram::from(Arc::clone(&shared));
        assert!(Arc::ptr_eq(&diagram.inner, &shared));
        assert!(ptr::eq(
            diagram.as_diagram().unwrap(),
            diagram.inner.as_ref()
        ));
        assert!(Arc::ptr_eq(
            diagram.as_shared_diagram().unwrap(),
            &diagram.inner
        ));

        let graph = diagram.inner.underlying();
        let empty = SuBitGraph::empty(graph.n_hedges());
        let complete = graph.full_filter();
        diagram.selected_region = Some(DiagramSelection {
            hedges: empty,
            isolated: Default::default(),
        });
        assert!(diagram.as_diagram().is_err());
        assert!(diagram.as_shared_diagram().is_err());

        diagram.selected_region = Some(DiagramSelection {
            hedges: complete,
            isolated: Default::default(),
        });
        assert!(ptr::eq(
            diagram.as_diagram().unwrap(),
            diagram.inner.as_ref()
        ));
        let retained = Arc::clone(diagram.as_shared_diagram().unwrap());
        assert!(Arc::ptr_eq(&retained, &diagram.inner));
        drop(diagram);
        retained.validate().unwrap();
    }

    /// Python builds the numerator of the diagram before the expansion, so it asks for the
    /// denominators itself.
    #[test]
    fn uv_expansion_needs_the_power_of_a_line_with_another_denominator() {
        let mut model = serde_json::to_value(Model::phi4()).unwrap();
        model["propagators"][0]["denominator"] = "(P^2-mass^2)^2".into();
        let model = Model::from_json(&model.to_string()).unwrap();
        let dot = r#"digraph { a -> a [particle="phi"]; a -> a [particle="phi"]; }"#;
        let diagram =
            PyFeynmanDiagram::from(Arc::new(FeynmanDiagram::from_dot(model, dot).unwrap()));
        Python::initialize();
        Python::attach(|py| {
            let one = 1_i64.into_pyobject(py).unwrap().into_any();
            let expand = |numerator, powers: Option<[(usize, isize); 2]>| {
                let mass = one.extract::<ConvertibleToExpression>().unwrap();
                diagram.uv_expansion(py, mass, 8, numerator, powers.map(BTreeMap::from))
            };
            let error = expand(None, None).unwrap_err().to_string();
            assert!(
                error.contains(
                    "propagator 'phi_prop' for the line of particle 'phi' has the denominator"
                ),
                "{error}"
            );
            expand(None, Some([(0, 2), (1, 2)])).unwrap();
            expand(Some(&one), None).unwrap();
        });
    }

    /// The expansion of a region without a loop is zero, also if one of its lines has another
    /// denominator.
    #[test]
    fn uv_expansion_of_a_tree_region_is_zero_for_every_denominator() {
        let mut model = serde_json::to_value(Model::phi3()).unwrap();
        model["propagators"][0]["denominator"] = "(P^2-mass^2)^2".into();
        let model = Model::from_json(&model.to_string()).unwrap();
        let dot =
            r#"digraph { edge [particle="phi"]; a -> a [id=0]; a -> b [id=1]; b -> b [id=2]; }"#;
        let mut diagram =
            PyFeynmanDiagram::from(Arc::new(FeynmanDiagram::from_dot(model, dot).unwrap()));
        Python::initialize();
        Python::attach(|py| {
            let mass = || {
                let one = 1_i64.into_pyobject(py).unwrap().into_any();
                one.extract::<ConvertibleToExpression>().unwrap()
            };
            assert!(diagram.uv_expansion(py, mass(), 4, None, None).is_err());
            let graph = diagram.inner.underlying();
            let mut line = SuBitGraph::empty(graph.n_hedges());
            line.add(graph[&EdgeIndex(1)].1);
            diagram.selected_region = Some(DiagramSelection {
                hedges: line,
                isolated: Default::default(),
            });
            for result in [
                diagram.uv_expansion(py, mass(), 4, None, None),
                diagram.uv_counterterm(py, mass(), 4, None, None),
            ] {
                assert!(result.unwrap().borrow(py).structured().is_zero());
            }
        });
    }

    #[test]
    fn canonical_denominator_has_a_scalar_interface() {
        let denominator = feynkit_graph::symbols::denominator();
        assert!(denominator.is_scalar());
        let momentum = FunctionBuilder::new(kinematics_symbols::momentum())
            .add_arg(0)
            .finish();
        let atom = FunctionBuilder::new(denominator)
            .add_arg(0)
            .add_arg(momentum)
            .add_arg(0)
            .add_arg(Atom::one())
            .finish();
        let symbolica::atom::AtomView::Fun(function) = atom.as_view() else {
            unreachable!()
        };
        assert!(function.get_symbol().is_scalar());
        pyo3::Python::initialize();
        pyo3::Python::attach(|py| {
            spynso3::expression::TensorExpression::from_atom_interface(py, atom, None).unwrap();
        });
    }
    #[test]
    fn apply_feynman_rules_returns_the_ruled_diagram() {
        const SUNRISE: &str = r#"digraph sunrise {
            ext [style=invis];
            ext -> a [particle="phi"];
            a -> b [particle="phi"];
            a -> b [particle="phi"];
            a -> b [particle="phi"];
            b -> ext [particle="phi"];
        }"#;
        let expected = FeynmanDiagram::from_dot(Model::phi4(), SUNRISE)
            .unwrap()
            .apply_feynman_rules()
            .unwrap()
            .to_json()
            .unwrap();
        Python::initialize();
        Python::attach(|py| {
            let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
            crate::initialize_feynkit(&module).unwrap();
            let locals = PyDict::new(py);
            locals.set_item("fk", &module).unwrap();
            locals.set_item("SUNRISE", SUNRISE).unwrap();
            locals.set_item("EXPECTED", expected).unwrap();
            py.run(
                c"
diagram = fk.FeynmanDiagram.from_dot(fk.Model.phi4(), SUNRISE)
imported = diagram.to_json()
ruled = diagram.apply_feynman_rules()
assert ruled.numerator != diagram.numerator
assert ruled.to_json() == EXPECTED
assert ruled.apply_feynman_rules().to_json() == EXPECTED
assert diagram.to_json() == imported
",
                Some(&locals),
                Some(&locals),
            )
            .unwrap();
        });
    }

    const BUBBLE: &str = r#"digraph bubble {
        ext [style=invis];
        ext -> a [particle="phi"];
        ext -> a [particle="phi"];
        a -> b [particle="phi"];
        a -> b [particle="phi"];
        b -> ext [particle="phi"];
        b -> ext [particle="phi"];
    }"#;

    fn bubble() -> PyFeynmanDiagram {
        let diagram = FeynmanDiagram::from_dot(Model::phi4(), BUBBLE)
            .unwrap()
            .apply_feynman_rules()
            .unwrap();
        PyFeynmanDiagram::from(Arc::new(diagram))
    }

    fn row<'a>(html: &'a str, label: &str) -> Option<&'a str> {
        html.split("<tr>")
            .find(|row| row.contains(&format!(">{label}</th>")))
    }

    #[test]
    fn edge_html_shows_particle_endpoints_and_external_state() {
        let diagram = bubble();
        let edges = diagram.edges();
        let external = edges.iter().find(|edge| edge.is_external()).unwrap();
        let html = external._repr_html_().unwrap();
        display_tests::assert_well_formed(&html);
        display_tests::assert_theme_neutral(&html);
        assert!(html.contains(&format!("Edge {}", external.id)), "{html}");
        let particle = row(&html, "Particle").unwrap();
        assert!(particle.contains("<math display=\"inline\">"), "{particle}");
        assert!(particle.contains("<code>phi</code>"), "{particle}");
        let pdg = format!(">{}</td>", external.particle_pdg().unwrap());
        assert!(row(&html, "PDG code").unwrap().contains(&pdg), "{html}");
        assert!(
            row(&html, "Endpoints").unwrap().contains("external"),
            "{html}"
        );
        let state = row(&html, "External state").unwrap();
        assert!(
            state.contains(&format!("{} leg", external.external_state().unwrap())),
            "{state}"
        );
        assert!(row(&html, "Crossed by cuts").is_none());

        let internal = edges.iter().find(|edge| !edge.is_external()).unwrap();
        let html = internal._repr_html_().unwrap();
        display_tests::assert_well_formed(&html);
        let endpoints = row(&html, "Endpoints").unwrap();
        assert!(
            endpoints.contains(&format!(
                ">{} \u{2192} {}</td>",
                internal.source.unwrap(),
                internal.target.unwrap()
            )),
            "{endpoints}"
        );
        assert!(row(&html, "External state").is_none(), "{html}");
    }

    #[test]
    fn vertex_html_lists_interaction_and_incident_edges() {
        let diagram = bubble();
        let edges = diagram.edges();
        let mut incidences = 0;
        for vertex in diagram.vertices() {
            let html = vertex._repr_html_().unwrap();
            display_tests::assert_well_formed(&html);
            display_tests::assert_theme_neutral(&html);
            assert!(html.contains(&format!("Vertex {}", vertex.id)), "{html}");
            let interaction = vertex.interaction().unwrap();
            assert!(row(&html, "Interaction").unwrap().contains(&interaction));
            let incident = vertex.incident_edges();
            assert_eq!(incident.len(), 4, "{html}");
            for edge in &edges {
                let attached = edge.source == Some(vertex.id) || edge.target == Some(vertex.id);
                assert_eq!(incident.contains(&edge.id), attached);
            }
            let listed = incident
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(", ");
            assert!(row(&html, "Incident edges").unwrap().contains(&listed));
            incidences += incident.len();
        }
        assert_eq!(incidences, 8);

        let mut labelled = diagram.vertices().remove(0);
        labelled.inner.name = "<v&w>".to_owned();
        let html = labelled._repr_html_().unwrap();
        assert!(row(&html, "Label").unwrap().contains("&lt;v&amp;w&gt;"));
        assert!(!html.contains("<v&w>"));
    }

    #[test]
    fn loop_momentum_basis_html_summarizes_roles_and_routes_momenta() {
        Python::initialize();
        let diagram = bubble();
        let basis = diagram.loop_momentum_basis().unwrap();
        Python::attach(|py| {
            let html = basis._repr_html_(py).unwrap();
            display_tests::assert_theme_neutral(&html);
            assert!(html.contains("Loop-momentum basis"), "{html}");
            let summary = format!(
                "loop edges: {} \u{b7} tree edges: {} \u{b7} external edges: {}",
                super::id_list(&super::edge_ids(&basis.inner.loop_edges)),
                super::id_list(&super::edge_ids(&basis.inner.tree_edges)),
                super::id_list(&super::edge_ids(&basis.inner.external_edges)),
            );
            assert!(html.contains(&summary), "{html}");
            let rows = html.split("<tr>").skip(2).collect::<Vec<_>>();
            assert_eq!(rows.len(), basis.inner.edge_signatures.len());
            for row in rows {
                assert!(!row.contains("<code>"), "{row}");
                assert_eq!(row.matches("<div data-spenso-math>").count(), 2, "{row}");
            }
            for edge in &basis.inner.loop_edges {
                let row = html
                    .split("<tr>")
                    .find(|row| row.contains(&format!(">{}</td>", edge.0)))
                    .unwrap();
                assert!(row.contains(">loop</td>"), "{row}");
            }
        });
    }
}
