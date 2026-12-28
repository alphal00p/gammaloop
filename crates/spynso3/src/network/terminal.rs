//! Terminal execution that keeps disconnected factors apart or shares large
//! subexpressions of the result components.
use std::mem;
use std::ops::Deref;

use idenso::tensor::SymbolicTensor;
use idenso::tensor::composition::port_atom;
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::{Bound, Py, PyResult, Python, pyclass, pymethods};
use pyo3::types::PyTuple;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;
use spenso::network::parsing::ShadowedStructure;
use spenso::network::tags::register_tensor_symbol;
use spenso::network::{
    ComponentSharingPolicy, ComponentSharingStats, ContractionOrder as NetworkContractionOrder,
    FactorAxis, FactorizedProduct, FactorizedResult, MinDagWork, MinIntermediateCost,
    MinResultRank, ScalarAliases, SmallestDegree,
};
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use spenso::structure::{HasStructure, TensorStructure};
use spenso::tensors::data::StorageTensor;
use spenso::tensors::parametric::{MixedTensor, ParamOrConcrete};
use spenso_hep_lib::{FUN_LIB, HEP_LIB};
use symbolica::api::python::PythonExpression;
use symbolica::atom::{Atom, AtomView, FunctionBuilder, Symbol};
use symbolica::wrap_symbol;

use super::{
    ContractionOrder, ContractionOrderArg, SpensoNet, Spensor, SpensorFunctionLibrary,
    SpensorLibrary, network_error,
};

/// Component storage of network tensors.
type NetworkTensor = MixedTensor<f64, ShadowedStructure<AbstractIndex>>;

/// Terminal result of ``TensorNetwork.to_factorized()``: disconnected tensor
/// factors and an overall scale.
///
/// The factors are the contracted connected components of the network's root
/// product that keep open axes; components that close into a scalar and
/// rank-zero tensors are folded into ``scale``. ``materialize()`` builds the
/// exterior product of the factors times the scale, the tensor that
/// ``to_tensor()`` returns, with the same dense or sparse storage. Keeping the
/// factors apart avoids building that exterior product, whose size is the
/// product of the factor sizes.
///
/// Factors are kept apart only when reassociating their exterior product
/// cannot change a component, as for exact symbolic or rational components.
/// Floating-point components are contracted into one factor.
///
/// The factor order is unspecified. Each factor carries a disjoint, nonempty
/// subset of the network axes, with their labels and relative order, and
/// ``factor_axes`` gives their positions in ``TensorNetwork.axes``; unlike
/// ``factor.axes``, these positions locate a factor whose axes are
/// unresolved. Its expression is the reserved reference
/// ``spenso::factor(position, ...)``, since a factor has no source expression
/// of its own.
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
/// >>> space = Representation.euc(2)
/// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
/// >>> w = Tensor.dense(TensorName("w")(space), [S("y"), S("x")])
/// >>> network = u("i") * w("i") * u("j") * w("k")
/// >>> factorized = network.to_factorized()
/// >>> len(factorized)
/// 2
/// >>> sorted(factorized.factor_axes)
/// [(0,), (1,)]
/// >>> factorized.scale == 2 * S("x") * S("y")
/// True
/// >>> (factorized.materialize()[0, 1] - network.to_tensor()[0, 1]).expand() == 0
/// True
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    frozen,
    from_py_object,
    name = "FactorizedTensor",
    module = "symbolica.community.tensor"
)]
#[derive(Clone)]
pub(crate) struct FactorizedTensor {
    /// The executed network copy, which provides the logical interface.
    network: SpensoNet,
    /// The complete result, which `materialize()` combines.
    result: FactorizedResult<NetworkTensor, Atom, AbstractIndex>,
    /// The scale of `result` times the values of its rank-zero factors.
    scale: Atom,
    /// The factors of `result` with open axes, each with the positions of
    /// those axes in the logical network interface.
    factors: Vec<(Spensor, Vec<usize>)>,
}

/// Terminal result of ``TensorNetwork.to_shared()``: result components that
/// refer to shared subexpression definitions.
///
/// Execution replaces every large subexpression that the result would repeat
/// by a handle ``spenso::scalar(n)`` and defines it once. ``tensor`` holds the
/// components with handles, ``definitions`` the handle bodies, and
/// ``resolve()`` substitutes them back, giving the components of
/// ``to_tensor()`` up to their algebraic form.
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
/// >>> space = Representation.euc(2)
/// >>> def entries(name):
/// ...     return [S(f"{name}{n}") + S("x") * S(f"{name}{n + 1}") for n in range(4)]
/// >>> a = Tensor.dense(TensorName("a")(space, space), entries("a"))
/// >>> b = Tensor.dense(TensorName("b")(space, space), entries("b"))
/// >>> network = a("i", "j") * b("j", "k") * a("k", "l")
/// >>> shared = network.to_shared(min_bytes=32)
/// >>> shared.stats.retained == len(shared.definitions)
/// True
/// >>> (shared.resolve()[0, 1] - network.to_tensor()[0, 1]).expand() == 0
/// True
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    frozen,
    from_py_object,
    name = "SharedTensor",
    module = "symbolica.community.tensor"
)]
#[derive(Clone)]
pub(crate) struct SharedTensor {
    /// The executed network copy, whose scalar store holds the definitions.
    network: SpensoNet,
    aliases: ScalarAliases,
    tensor: Spensor,
    stats: SharingStats,
}

/// Bookkeeping of one ``TensorNetwork.to_shared()`` execution.
///
/// Execution introduces ``definitions`` subexpression definitions and reuses
/// them ``reused`` times. Afterwards, definitions used once are inlined,
/// unreachable ones pruned, and the ``retained`` rest are kept, one per entry
/// of ``SharedTensor.definitions``.
///
/// Examples
/// --------
/// >>> from symbolica import S
/// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
/// >>> space = Representation.euc(2)
/// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
/// >>> stats = (u("i") * u("i")).to_shared().stats
/// >>> stats.retained
/// 0
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    frozen,
    from_py_object,
    name = "SharingStats",
    module = "symbolica.community.tensor"
)]
#[derive(Clone, Copy)]
pub(crate) struct SharingStats {
    /// Distinct subexpression definitions introduced during execution.
    ///
    /// Returns
    /// -------
    /// int
    ///     Definitions before inlining and pruning.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> count = (u("i") * u("i")).to_shared().stats.definitions
    #[pyo3(get)]
    definitions: usize,
    /// Subexpressions that reused an existing definition.
    ///
    /// Returns
    /// -------
    /// int
    ///     Reuses during execution.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> count = (u("i") * u("i")).to_shared().stats.reused
    #[pyo3(get)]
    reused: usize,
    /// Introduced definitions used once and inlined at that use.
    ///
    /// Returns
    /// -------
    /// int
    ///     Inlined definitions.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> count = (u("i") * u("i")).to_shared().stats.inlined
    #[pyo3(get)]
    inlined: usize,
    /// Introduced definitions that the result no longer reaches.
    ///
    /// Returns
    /// -------
    /// int
    ///     Discarded definitions.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> count = (u("i") * u("i")).to_shared().stats.pruned
    #[pyo3(get)]
    pruned: usize,
    /// Introduced definitions used at least twice and kept.
    ///
    /// Returns
    /// -------
    /// int
    ///     The number of ``SharedTensor.definitions``.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> count = (u("i") * u("i")).to_shared().stats.retained
    #[pyo3(get)]
    retained: usize,
}

impl From<ComponentSharingStats> for SharingStats {
    fn from(stats: ComponentSharingStats) -> Self {
        Self {
            definitions: stats.definitions,
            reused: stats.reused,
            inlined: stats.inlined,
            pruned: stats.pruned,
            retained: stats.retained,
        }
    }
}

/// Declares the reserved tensor head of factor references, or returns it when
/// it is already declared.
///
/// Module initialization declares the head. A symbol of the same name that was
/// created otherwise before that cannot carry factor references.
pub(crate) fn factor_head() -> PyResult<Symbol> {
    register_tensor_symbol(wrap_symbol!("spenso::factor"), Vec::new(), false).map_err(|error| {
        PyRuntimeError::new_err(format!(
            "the reserved factor head is unavailable: {error}; \
             import symbolica.community.tensor before creating that symbol"
        ))
    })
}

/// The positions in the logical interface of `network` of the axes of factor
/// `position` of `product`, in increasing order.
///
/// The layout positions of `product` are the canonical positions of the
/// network interface.
fn factor_positions(
    network: &SpensoNet,
    product: &FactorizedProduct<NetworkTensor, Atom, AbstractIndex>,
    position: usize,
) -> PyResult<Vec<usize>> {
    let interface = network.structure.structure();
    let layout = product.layout();
    if layout.order() != interface.logical_slots().len() {
        return Err(PyRuntimeError::new_err(
            "factorized result does not match the network interface",
        ));
    }
    let mut axes = layout
        .factor_axes()
        .iter()
        .enumerate()
        .filter(|(_, FactorAxis { factor, .. })| *factor == position)
        .map(|(canonical, _)| interface.layout().canonical_to_logical_position(canonical))
        .collect::<Vec<_>>();
    axes.sort_unstable();
    Ok(axes)
}

/// Wraps `factor` as a tensor over the network `axes` at the given logical
/// positions, keeping their labels and relative order, with the reference
/// `head(position, ...)`.
///
/// A factor stores its axes in the canonical order of the network interface
/// restricted to them, which the factor interface reproduces.
fn factor_tensor(
    network: &SpensoNet,
    factor: &NetworkTensor,
    head: Symbol,
    position: usize,
    axes: &[usize],
) -> PyResult<Spensor> {
    let slots = network.structure.structure().logical_slots();
    let interface = PartialStructure::from_logical_slots(axes.iter().map(|&axis| slots[axis]));
    let index = i64::try_from(position).expect("factor positions fit in i64");
    let reference = FunctionBuilder::new(head)
        .add_arg(Atom::num(index))
        .add_args(interface.logical_slots().into_iter().map(port_atom))
        .finish();
    let descriptor = SymbolicTensor::from_produced_parts(reference, interface)
        .map_err(|error| PyRuntimeError::new_err(error.to_string()))?;
    Ok(Spensor::from_storage_with_descriptor(
        factor.clone(),
        descriptor,
        None,
        Vec::new(),
    ))
}

impl FactorizedTensor {
    /// Wraps `result` of executing `network`, folding its rank-zero factors,
    /// such as standalone scalar tensors, into the exposed scale.
    fn new(
        network: SpensoNet,
        result: FactorizedResult<NetworkTensor, Atom, AbstractIndex>,
    ) -> PyResult<Self> {
        let mut scale = match &result {
            FactorizedResult::One => Some(Atom::num(1)),
            FactorizedResult::Zero => Some(Atom::Zero),
            FactorizedResult::Product(product) => product.scale().cloned(),
        };
        let mut factors = Vec::new();
        if let FactorizedResult::Product(product) = &result {
            let head = factor_head()?;
            for (position, factor) in product.factors().iter().enumerate() {
                if factor.is_scalar() {
                    let value = Atom::from(factor.clone().scalar().ok_or_else(|| {
                        PyRuntimeError::new_err("a rank-zero factor has no scalar value")
                    })?);
                    scale = Some(match scale {
                        Some(scale) => scale * value,
                        None => value,
                    });
                } else {
                    let axes = factor_positions(&network, product, position)?;
                    let tensor = factor_tensor(&network, factor, head, position, &axes)?;
                    factors.push((tensor, axes));
                }
            }
        }
        Ok(Self {
            network,
            result,
            scale: scale.unwrap_or_else(|| Atom::num(1)),
            factors,
        })
    }
}

/// Reads the symbol of a protected variable or function head.
fn protected_symbol(expression: &PythonExpression) -> PyResult<Symbol> {
    match expression.expr.as_view() {
        AtomView::Var(variable) => Ok(variable.get_symbol()),
        AtomView::Fun(function) => Ok(function.get_symbol()),
        _ => Err(PyValueError::new_err(format!(
            "protected entries must be variables or function heads, not {}",
            expression.expr
        ))),
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage, on_success)]
#[pymethods]
impl FactorizedTensor {
    /// Overall scalar factor of the result.
    ///
    /// Returns
    /// -------
    /// Expression
    ///     Product of the scalar operands, the components that close into
    ///     scalars and the rank-zero tensors. It is 1 when a lazily summed
    ///     factor already carries it, and 0 for a vanishing result.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName, TensorNetwork
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> (u("i") * u("i") * u("j")).to_factorized().scale == S("x")**2 + S("y")**2
    /// True
    /// >>> seven = Tensor.dense(TensorName("seven")(), [7])
    /// >>> TensorNetwork(seven).to_factorized().scale == 7
    /// True
    #[getter]
    fn scale(&self) -> PythonExpression {
        self.scale.clone().into()
    }

    /// Contracted tensor factors, in an unspecified order.
    ///
    /// Returns
    /// -------
    /// list of Tensor
    ///     One tensor per connected component with open axes, or a single
    ///     tensor for floating-point components. Empty for a scalar result.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> [factor.rank for factor in (u("i") * u("j")).to_factorized().factors]
    /// [1, 1]
    #[getter]
    fn factors(&self) -> Vec<Spensor> {
        self.factors
            .iter()
            .map(|(factor, _)| factor.clone())
            .collect()
    }

    /// Positions of the axes of each factor in the network axes.
    ///
    /// Returns
    /// -------
    /// tuple of tuple of int
    ///     For each entry of ``factors``, in the same order, the increasing
    ///     positions of its axes in ``TensorNetwork.axes`` and in the shape of
    ///     ``materialize()``. Each result axis belongs to at most one factor,
    ///     and to exactly one unless ``is_zero``, so the positions locate a
    ///     factor even when its axes are unresolved.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName, TensorNetwork
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> v = Tensor.dense(TensorName("v")(space), [S("y"), S("x")])
    /// >>> factorized = TensorNetwork(u).outer(v).to_factorized()
    /// >>> sorted(factorized.factor_axes)
    /// [(0,), (1,)]
    /// >>> factor = factorized.factors[factorized.factor_axes.index((1,))]
    /// >>> factor[0] == S("y")
    /// True
    #[getter]
    #[gen_stub(override_return_type(type_repr = "tuple[tuple[int, ...], ...]"))]
    fn factor_axes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyTuple>> {
        let axes = self
            .factors
            .iter()
            .map(|(_, axes)| PyTuple::new(py, axes))
            .collect::<PyResult<Vec<_>>>()?;
        PyTuple::new(py, axes)
    }

    /// Dimensions of the materialized result in logical axis order.
    ///
    /// Returns
    /// -------
    /// tuple of int or Expression
    ///     The shape of ``materialize()`` and of the network.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> (u("i") * u("j")).to_factorized().shape
    /// (2, 2)
    #[getter]
    #[gen_stub(override_return_type(type_repr = "tuple[int | Expression, ...]"))]
    fn shape(&self, py: Python<'_>) -> PyResult<Py<PyTuple>> {
        crate::metadata::axis_shape(py, self.network.structure.structure().logical_slots())
    }

    /// Number of open axes of the materialized result.
    ///
    /// Returns
    /// -------
    /// int
    ///     The total rank of the factors.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> (u("i") * u("j")).to_factorized().rank
    /// 2
    #[getter]
    fn rank(&self) -> usize {
        self.network.structure.rank()
    }

    /// Whether the result has no open axes.
    ///
    /// Returns
    /// -------
    /// bool
    ///     True exactly when rank is zero.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> (u("i") * u("i")).to_factorized().is_scalar
    /// True
    #[getter]
    fn is_scalar(&self) -> bool {
        self.network.structure.is_scalar()
    }

    /// Whether the result vanishes through an empty sum or a zero scale.
    ///
    /// Returns
    /// -------
    /// bool
    ///     True when the result is identically zero for that reason. Factors
    ///     whose components all vanish are not inspected.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> (0 * u("i") * u("j")).to_factorized().is_zero
    /// True
    #[getter]
    fn is_zero(&self) -> bool {
        self.scale.as_view().is_zero()
    }

    /// Build the exterior product of the factors times the scale.
    ///
    /// Returns
    /// -------
    /// Tensor
    ///     The components of ``to_tensor()`` in logical axis order, up to the
    ///     algebraic form of symbolic components and floating-point rounding.
    ///
    /// Raises
    /// ------
    /// RuntimeError
    ///     A factor cannot be combined with the others or with the scale.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> (u("i") * u("j")).to_factorized().materialize()[0, 1] == S("x") * S("y")
    /// True
    fn materialize(&self) -> PyResult<Spensor> {
        let result = self
            .result
            .clone()
            .materialize()
            .map_err(|error| PyRuntimeError::new_err(error.to_string()))?;
        Ok(self.network.wrap_result(result))
    }

    /// Return the number of tensor factors.
    ///
    /// Returns
    /// -------
    /// int
    ///     Length of ``factors``; zero for a scalar result.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> len((u("i") * u("j")).to_factorized())
    /// 2
    fn __len__(&self) -> usize {
        self.factors.len()
    }

    /// Return a readable object description for inspection.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> repr((u("i") * u("j")).to_factorized())
    /// 'FactorizedTensor(rank=2, factors=2, scale=1)'
    fn __repr__(&self) -> String {
        format!(
            "FactorizedTensor(rank={}, factors={}, scale={})",
            self.rank(),
            self.factors.len(),
            self.scale().expr
        )
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage, on_success)]
#[pymethods]
impl SharedTensor {
    /// Result components that refer to the shared definitions.
    ///
    /// Returns
    /// -------
    /// Tensor
    ///     Components in logical axis order. Symbolic components may contain
    ///     handles ``spenso::scalar(n)`` listed in ``definitions``.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> (u("i") * u("j")).to_shared().tensor.shape
    /// (2, 2)
    #[getter]
    fn tensor(&self) -> Spensor {
        self.tensor.clone()
    }

    /// Handles and bodies of the retained shared definitions.
    ///
    /// Returns
    /// -------
    /// list of tuple of (Expression, Expression)
    ///     Each body refers only to handles listed before it, so substituting
    ///     the bodies in reverse order resolves the components.
    ///
    /// Raises
    /// ------
    /// RuntimeError
    ///     A definition refers to itself.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> (u("i") * u("j")).to_shared().definitions
    /// []
    #[getter]
    fn definitions(&self) -> PyResult<Vec<(PythonExpression, PythonExpression)>> {
        Ok(self
            .network
            .network
            .alias_definitions(&self.aliases)
            .map_err(network_error)?
            .into_iter()
            .map(|(handle, body)| (handle.into(), body.into()))
            .collect())
    }

    /// Bookkeeping of the sharing execution.
    ///
    /// Returns
    /// -------
    /// SharingStats
    ///     Counts of introduced, reused, inlined, pruned and retained
    ///     definitions.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> (u("i") * u("j")).to_shared().stats.retained
    /// 0
    #[getter]
    fn stats(&self) -> SharingStats {
        self.stats
    }

    /// Substitute the shared definitions into the result components.
    ///
    /// Returns
    /// -------
    /// Tensor
    ///     The components of ``to_tensor()`` up to their algebraic form.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> (u("i") * u("j")).to_shared().resolve()[0, 1] == S("x") * S("y")
    /// True
    fn resolve(&self) -> Spensor {
        let mut resolved = self.tensor.clone();
        if let ParamOrConcrete::Param(tensor) = &mut resolved.tensor {
            tensor.tensor.map_data_mut(|component| {
                *component = self
                    .network
                    .network
                    .resolve_scalar_aliases(&self.aliases, mem::take(component));
            });
        }
        resolved
    }

    /// Return a readable object description for inspection.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> repr((u("i") * u("j")).to_shared())
    /// 'SharedTensor(rank=2, definitions=0)'
    fn __repr__(&self) -> String {
        format!(
            "SharedTensor(rank={}, definitions={})",
            self.network.structure.rank(),
            self.stats.retained
        )
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage, on_success)]
#[pymethods]
impl SharingStats {
    /// Return a readable object description for inspection.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> text = repr((u("i") * u("i")).to_shared().stats)
    fn __repr__(&self) -> String {
        format!(
            "SharingStats(definitions={}, reused={}, inlined={}, pruned={}, retained={})",
            self.definitions, self.reused, self.inlined, self.pruned, self.retained
        )
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[spenso_macros::track_usage(crate::record_usage, on_success)]
#[pymethods]
impl SpensoNet {
    /// Evaluate a copy of this network but keep disconnected factors apart.
    ///
    /// Parameters
    /// ----------
    /// library : TensorLibrary, optional
    ///     Component definitions. Defaults to the built-in four-dimensional Dirac
    ///     and SU(3) library. Unregistered tensors receive symbolic components.
    /// function_library : TensorFunctionLibrary, optional
    ///     Numerical implementations of broadcast functions. Defaults to the
    ///     built-in function library.
    /// order : ContractionOrder or str, optional
    ///     Greedy pair order inside each component. Defaults to
    ///     IntermediateCost.
    ///
    /// Returns
    /// -------
    /// FactorizedTensor
    ///     The connected components of the root product contracted
    ///     separately, with the scalar factors folded into one scale.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     ``order`` names no contraction order.
    /// RuntimeError
    ///     A contraction or library lookup fails.
    ///
    /// Notes
    /// -----
    /// Components follow the index connections of the network. A network
    /// whose root is not a product, such as a sum, is evaluated completely and
    /// returned as at most one factor. Floating-point components are
    /// contracted into one factor, since reassociating their exterior product
    /// could change rounding.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> factorized = (u("i") * u("j")).to_factorized(order="result_rank")
    /// >>> len(factorized), factorized.rank
    /// (2, 2)
    #[pyo3(signature = (library=None, *, function_library=None, order=None))]
    fn to_factorized(
        &self,
        py: Python<'_>,
        library: Option<&SpensorLibrary>,
        function_library: Option<&SpensorFunctionLibrary>,
        order: Option<ContractionOrderArg>,
    ) -> PyResult<FactorizedTensor> {
        let lib = library.map(|l| &l.library).unwrap_or(HEP_LIB.deref());
        let fn_lib = function_library
            .map(|l| &l.library)
            .unwrap_or(FUN_LIB.deref());
        let order = ContractionOrderArg::or(order, ContractionOrder::IntermediateCost);
        let mut network = self.clone();
        let executed = &mut network.network;
        // Function-library callbacks reacquire the GIL for each call.
        let result = py
            .detach(|| match order {
                NetworkContractionOrder::IntermediateCost => {
                    executed.execute_factorized::<MinIntermediateCost, _, _, _>(lib, fn_lib)
                }
                NetworkContractionOrder::ResultRank => {
                    executed.execute_factorized::<MinResultRank, _, _, _>(lib, fn_lib)
                }
                NetworkContractionOrder::SmallestDegree => {
                    executed.execute_factorized::<SmallestDegree, _, _, _>(lib, fn_lib)
                }
                NetworkContractionOrder::DagWork => {
                    executed.execute_factorized::<MinDagWork, _, _, _>(lib, fn_lib)
                }
            })
            .map_err(network_error)?;
        let factorized = FactorizedTensor::new(network, result)?;
        crate::citations::Usage::Network.record();
        Ok(factorized)
    }

    /// Evaluate a copy of this network while sharing large subexpressions.
    ///
    /// Parameters
    /// ----------
    /// library : TensorLibrary, optional
    ///     Component definitions. Defaults to the built-in four-dimensional Dirac
    ///     and SU(3) library. Unregistered tensors receive symbolic components.
    /// function_library : TensorFunctionLibrary, optional
    ///     Numerical implementations of broadcast functions. Defaults to the
    ///     built-in function library.
    /// order : ContractionOrder or str, optional
    ///     Greedy pair order. Defaults to DagWork, which scores the work each
    ///     pair adds to the shared expression graph directly.
    /// min_bytes : int, default 256
    ///     Minimum encoded size of a shared subexpression.
    /// protected : list of Expression, optional
    ///     Variables and function applications whose symbols must stay visible:
    ///     a subexpression that mentions one is never replaced by a handle,
    ///     although its own unprotected subexpressions may be.
    ///
    /// Returns
    /// -------
    /// SharedTensor
    ///     Components with handles, the handle definitions, and statistics.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     ``order`` names no contraction order or a ``protected`` entry is
    ///     neither a variable nor a function application.
    /// RuntimeError
    ///     A contraction or library lookup fails.
    ///
    /// Notes
    /// -----
    /// Numeric components are never shared. Execution is sequential.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> from symbolica.community.tensor import Representation, Tensor, TensorName
    /// >>> space = Representation.euc(2)
    /// >>> u = Tensor.dense(TensorName("u")(space), [S("x"), S("y")])
    /// >>> shared = (u("i") * u("j")).to_shared(min_bytes=64, protected=[S("x")])
    /// >>> shared.resolve()[1, 1] == S("y")**2
    /// True
    #[pyo3(signature = (
        library=None,
        *,
        function_library=None,
        order=None,
        min_bytes=ComponentSharingPolicy::DEFAULT_MIN_BYTES,
        protected=None,
    ))]
    fn to_shared(
        &self,
        py: Python<'_>,
        library: Option<&SpensorLibrary>,
        function_library: Option<&SpensorFunctionLibrary>,
        order: Option<ContractionOrderArg>,
        min_bytes: usize,
        protected: Option<Vec<PythonExpression>>,
    ) -> PyResult<SharedTensor> {
        let lib = library.map(|l| &l.library).unwrap_or(HEP_LIB.deref());
        let fn_lib = function_library
            .map(|l| &l.library)
            .unwrap_or(FUN_LIB.deref());
        let policy = ComponentSharingPolicy::new(min_bytes).with_protected(
            protected
                .iter()
                .flatten()
                .map(protected_symbol)
                .collect::<PyResult<Vec<_>>>()?,
        );
        let mut aliases = ScalarAliases::default();
        let order = ContractionOrderArg::or(order, ContractionOrder::DagWork);
        let mut network = self.clone();
        let executed = &mut network.network;
        // Function-library callbacks reacquire the GIL for each call.
        let stats = py
            .detach(|| match order {
                NetworkContractionOrder::IntermediateCost => executed
                    .execute_with_sharing::<MinIntermediateCost, _, _>(
                        lib,
                        fn_lib,
                        &policy,
                        &mut aliases,
                    ),
                NetworkContractionOrder::ResultRank => executed
                    .execute_with_sharing::<MinResultRank, _, _>(
                        lib,
                        fn_lib,
                        &policy,
                        &mut aliases,
                    ),
                NetworkContractionOrder::SmallestDegree => executed
                    .execute_with_sharing::<SmallestDegree, _, _>(
                        lib,
                        fn_lib,
                        &policy,
                        &mut aliases,
                    ),
                NetworkContractionOrder::DagWork => executed
                    .execute_with_sharing::<MinDagWork, _, _>(lib, fn_lib, &policy, &mut aliases),
            })
            .map_err(network_error)?;
        let tensor = network.result_tensor(library)?;
        crate::citations::Usage::Network.record();
        Ok(SharedTensor {
            network,
            aliases,
            tensor,
            stats: stats.into(),
        })
    }
}

#[cfg(test)]
mod tests {
    use std::ffi::CStr;

    use pyo3::prelude::{PyAnyMethods, PyModule, PyResult, Python};
    use pyo3::types::{PyDict, PyDictMethods};
    use symbolica::api::python::{PythonExpression, SymbolicaCommunityModule};

    use crate::SpensoModule;

    /// Runs `code` against a freshly imported Spenso module bound to `sp`, with
    /// Symbolica's symbol constructor bound to `S` and shared helpers in scope.
    fn run(code: &CStr) {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let module = PyModule::new(py, "spenso")?;
            // As importing the module does: register its surface, then initialize.
            SpensoModule::register_module(&module)?;
            SpensoModule::initialize(py)?;
            let globals = PyDict::new(py);
            globals.set_item("sp", module)?;
            globals.set_item("S", py.get_type::<PythonExpression>().getattr("symbol")?)?;
            py.run(
                c"
import itertools

def raises(error, call, text):
    try:
        call()
    except error as caught:
        assert text in str(caught), str(caught)
    else:
        raise AssertionError(f'expected {error.__name__} mentioning {text!r}')

def indices(shape):
    return itertools.product(*(range(extent) for extent in shape))

def same(left, right):
    return left == right or (left - right).expand() == 0

space = sp.Representation.euc(2)
wide = sp.Representation.euc(3)
M = sp.Tensor.dense(sp.TensorName('M')(space, space), [1.0, 2.0, 3.0, 4.0])
P = sp.Tensor.dense(sp.TensorName('P')(space, space), [5.0, 6.0, 7.0, 8.0])
N = sp.Tensor.dense(sp.TensorName('N')(wide, space), [1.0, -2.0, 3.0, -4.0, 5.0, -6.0])
x, y = S('x'), S('y')
u = sp.Tensor.dense(sp.TensorName('u')(space), [x, y])
v = sp.Tensor.dense(sp.TensorName('v')(space), [y, x])
",
                Some(&globals),
                None,
            )?;
            py.run(code, Some(&globals), None)
        })
        .unwrap();
    }

    #[test]
    fn every_contraction_order_reaches_the_same_result() {
        run(c"
O, Mode = sp.ContractionOrder, sp.ExecutionMode
cube = [37.0, 54.0, 81.0, 118.0]

def chain():
    return M('i', 'j') * M('j', 'k') * M('k', 'l')

def flat(tensor):
    return [tensor[position] for position in range(len(tensor))]

orders = [O.IntermediateCost, O.ResultRank, O.SmallestDegree, O.DagWork]
names = ['intermediate_cost', 'result_rank', 'smallest_degree', 'dag_work']
for order, name in zip(orders, names):
    for spelled in (order, name):
        for parallel in (False, True):
            assert flat(chain().to_tensor(order=spelled, parallel=parallel)) == cube, name
        network = chain()
        network.execute(order=spelled, parallel=True)
        assert network.status.complete and flat(network.to_tensor()) == cube, name
        network = chain()
        network.execute(n_steps=1, order=spelled)
        assert flat(network.to_tensor()) == cube, name
        single = chain()
        single.execute(n_steps=1, mode=Mode.Single, order=spelled)
        assert single.status.contractions == 1, (name, single.status)
        stepped = chain().step(order=spelled)
        assert stepped.status.contractions == 1, (name, stepped.status)
        single.execute(mode=Mode.Single, order=spelled)
        assert single.status.complete and flat(single.to_tensor()) == cube, name
        expression = M('i', 'j') * M('j', 'k')
        assert flat(expression.to_tensor(order=spelled, parallel=True)) == [7.0, 10.0, 15.0, 22.0]
")
    }

    #[test]
    fn contraction_order_arguments_reject_invalid_combinations() {
        run(c"
Mode = sp.ExecutionMode
chain = M('i', 'j') * M('j', 'k') * M('k', 'l')
raises(ValueError, lambda: chain.to_tensor(order='fastest'), 'unknown contraction order')
raises(TypeError, lambda: chain.to_tensor(order=3), 'expected a ContractionOrder or its name')
raises(ValueError, lambda: chain.step(order='fastest'), 'unknown contraction order')
raises(ValueError, lambda: chain.to_factorized(order='fastest'), 'unknown contraction order')
raises(ValueError, lambda: chain.to_shared(order='fastest'), 'unknown contraction order')
raises(ValueError, lambda: chain.execute(n_steps=1, parallel=True), 'parallel')
raises(ValueError, lambda: chain.execute(mode=Mode.Single, parallel=True), 'parallel')
raises(ValueError, lambda: chain.execute(mode=Mode.Scalar, parallel=True), 'parallel')
raises(ValueError, lambda: chain.execute(mode=Mode.Scalar, order='dag_work'), 'no order')
raises(ValueError, lambda: chain.step(parallel=True), 'parallel')
assert chain.step(order='result_rank', parallel=False).status.contractions == 1
assert chain.status.contractions == 2
chain.execute(mode=Mode.Scalar)
assert chain.status.contractions == 2
")
    }

    #[test]
    fn factorized_results_match_ordinary_execution() {
        run(c"
def symbolic(name, *reps, size):
    head = sp.TensorName(name)(*reps)
    return sp.Tensor.dense(head, [S(f'{name}{n}') for n in range(size)])

A = symbolic('A', space, space, size=4)
B = symbolic('B', wide, space, size=6)
C = symbolic('C', space, space, size=4)

def check(network, ranks=None):
    expected = network.to_tensor()
    axes = list(network.axes)
    for order in ('intermediate_cost', 'result_rank', 'smallest_degree', 'dag_work'):
        factorized = network.to_factorized(order=order)
        if ranks is not None:
            assert sorted(factor.rank for factor in factorized.factors) == ranks, (order, factorized)
        assert factorized.rank == expected.rank and factorized.shape == expected.shape
        assert not factorized.is_scalar and not factorized.is_zero
        # Every factor carries a disjoint subset of the network axes, by label,
        # at the positions that factor_axes reports.
        where = [[axes.index(axis) for axis in factor.axes] for factor in factorized.factors]
        assert [list(positions) for positions in factorized.factor_axes] == where, order
        assert sorted(sum(where, [])) == list(range(len(axes))), (order, where)
        materialized = factorized.materialize()
        for index in indices(expected.shape):
            value = factorized.scale
            for factor, positions in zip(factorized.factors, where):
                value = value * factor[tuple(index[position] for position in positions)]
            assert same(value, expected[index]), (order, index)
            assert same(materialized[index], expected[index]), (order, index)
    return factorized

# Disconnected exact factors whose open axes interleave and run against storage order.
for network in (
    A('i', 'j') * B('a', 'b') * C('j', 'k'),
    A('j', 'i') * B('a', 'b') * C('j', 'k'),
    B('a', 'b') * C('k', 'j') * A('j', 'i'),
    C('j', 'k') * B('b', 'a') * A('i', 'j'),
):
    factorized = check(network, [2, 2])
    assert sorted(sorted(factor.shape) for factor in factorized.factors) == [[2, 2], [2, 3]]

# Closed components are folded into the scale.
factorized = check(u('i') * v('i') * u('j') * v('k'), [1, 1])
assert same(factorized.scale, 2 * x * y)
assert repr(factorized) == f'FactorizedTensor(rank=2, factors=2, scale={factorized.scale})'

# Inexact floating-point factors may be contracted together, but stay consistent.
check(M('i', 'j') * N('a', 'b') * P('j', 'k'))
check(u('j') * M('i', 'k'))

# One connected tensor is its own factor.
factorized = check(M('i', 'j'), [2])
assert [factorized.factors[0][index] for index in indices((2, 2))] == [1.0, 2.0, 3.0, 4.0]

# A closed network keeps no factors and is its scale.
for scalar, value in ((u('i') * v('i'), 2 * x * y), (M('i', 'j') * M('j', 'i'), 29.0)):
    factorized = scalar.to_factorized()
    assert factorized.is_scalar and factorized.rank == 0 and factorized.shape == ()
    assert len(factorized) == 0 and factorized.factors == []
    assert same(factorized.scale, value)
    assert same(factorized.materialize().scalar(), scalar.to_tensor().scalar())

# A vanishing scalar coefficient leaves a zero result with its interface.
factorized = (0 * u('i') * u('j')).to_factorized()
assert factorized.is_zero and factorized.scale == 0 and factorized.shape == (2, 2)
materialized = factorized.materialize()
assert all(materialized[index] == 0 for index in indices((2, 2)))
")
    }

    #[test]
    fn factor_axes_locate_factors_with_unresolved_axes() {
        run(c"
# Unresolved axes of one representation share no labels, only positions.
network = sp.TensorNetwork(u).outer(v)
expected = network.to_tensor()
for order in ('intermediate_cost', 'result_rank', 'smallest_degree', 'dag_work'):
    factorized = network.to_factorized(order=order)
    assert sorted(factorized.factor_axes) == [(0,), (1,)], (order, factorized.factor_axes)
    located = dict(zip(factorized.factor_axes, factorized.factors))
    assert [located[(0,)][n] for n in range(2)] == [x, y], order
    assert [located[(1,)][n] for n in range(2)] == [y, x], order
    materialized = factorized.materialize()
    for index in indices((2, 2)):
        value = factorized.scale * located[(0,)][index[0]] * located[(1,)][index[1]]
        assert same(value, expected[index]), (order, index)
        assert same(materialized[index], expected[index]), (order, index)
")
    }

    #[test]
    fn rank_zero_tensors_fold_into_the_scale() {
        run(c"
Expression = type(x)

def rank_zero(name, value, storage):
    head = sp.TensorName(f'terminal_tests::{name}')()
    if storage == 'dense':
        return sp.Tensor.dense(head, [value])
    tensor = sp.Tensor.sparse(head, float if isinstance(value, float) else Expression)
    if value != 0:
        tensor[0] = value
    return tensor

cases = [
    ('seven', 7, 'dense'),
    ('half', 2.5, 'dense'),
    ('complex', 1 + 2j, 'dense'),
    ('symbolic', x + y, 'dense'),
    ('zero', 0, 'dense'),
    ('sparse_float', 7.0, 'sparse'),
    ('sparse_empty', 0.0, 'sparse'),
    ('sparse_symbolic', x * y, 'sparse'),
    ('sparse_zero', x - x, 'sparse'),
]
for name, value, storage in cases:
    tensor = rank_zero(name, value, storage)
    network = sp.TensorNetwork(tensor)
    expected = network.to_tensor()
    factorized = network.to_factorized()
    assert factorized.is_scalar and factorized.rank == 0 and factorized.shape == (), name
    assert len(factorized) == 0 and factorized.factors == [], name
    assert factorized.factor_axes == (), name
    assert same(factorized.scale, expected.scalar()), (name, factorized.scale)
    assert factorized.is_zero == same(expected.scalar(), 0), name
    # The complete result keeps the storage that to_tensor() returns.
    materialized = factorized.materialize()
    assert materialized.storage == expected.storage == storage, (name, materialized.storage)
    assert same(materialized.scalar(), expected.scalar()), name

# Beside a factor with open axes, a rank-zero tensor only scales it.
network = sp.TensorNetwork(rank_zero('seven', 7, 'dense')).outer(u)
expected = network.to_tensor()
factorized = network.to_factorized()
assert len(factorized) == 1 and factorized.factor_axes == ((0,),)
assert same(factorized.scale, 7)
materialized = factorized.materialize()
for index in range(2):
    assert same(factorized.scale * factorized.factors[0][index], expected[index]), index
    assert same(materialized[index], expected[index]), index
")
    }

    #[test]
    fn a_user_symbol_named_like_the_factor_head_keeps_factorization_working() {
        run(c"
# Created after the import, as user code can, but before any factorization.
head = S('spenso::factor')
network = u('i') * v('j')
expected = network.to_tensor()
factorized = network.to_factorized()
assert len(factorized) == 2
materialized = factorized.materialize()
for index in indices((2, 2)):
    assert same(materialized[index], expected[index]), index
assert S('spenso::factor') == head
")
    }

    #[test]
    fn parallel_execution_calls_python_callbacks_without_deadlock() {
        run(c"
import faulthandler

square = sp.BroadcastFunction('terminal_tests::square')
functions = sp.TensorFunctionLibrary()
functions.register(square, lambda value: value * value)
# Concurrent broadcasts call back into Python from worker threads. A deadlock
# cannot raise, so end the process instead of hanging the test run.
faulthandler.dump_traceback_later(300, exit=True)
try:
    for _ in range(8):
        network = square(M) + square(P)
        result = network.to_tensor(function_library=functions, parallel=True)
        assert [result[position] for position in range(4)] == [26.0, 40.0, 58.0, 80.0]
        network.execute(function_library=functions, parallel=True)
        assert network.result_tensor()[1, 1] == 80.0
finally:
    faulthandler.cancel_dump_traceback_later()
")
    }

    #[test]
    fn shared_results_resolve_to_ordinary_execution() {
        run(c"
def entries(name):
    return [S(f'{name}{n}') + x * S(f'{name}{n + 1}') for n in range(4)]

a = sp.Tensor.dense(sp.TensorName('a')(space, space), entries('a'))
b = sp.Tensor.dense(sp.TensorName('b')(space, space), entries('b'))
network = a('i', 'j') * b('j', 'k') * a('k', 'l') * b('l', 'm')
expected = network.to_tensor()
for order in ('intermediate_cost', 'result_rank', 'smallest_degree', 'dag_work'):
    shared = network.to_shared(order=order, min_bytes=32)
    stats = shared.stats
    definitions = shared.definitions
    assert stats.retained == len(definitions) > 0, (order, stats)
    assert stats.definitions == stats.inlined + stats.pruned + stats.retained, (order, stats)
    assert shared.tensor.shape == expected.shape
    resolved = shared.resolve()
    for index in indices(expected.shape):
        assert same(resolved[index], expected[index]), (order, index)
    # Each definition refers only to the handles that precede it.
    handles = [handle for handle, _ in definitions]
    for position, (_, body) in enumerate(definitions):
        assert not any(body.contains(later) for later in handles[position:]), (order, position)
    assert repr(shared) == f'SharedTensor(rank=2, definitions={stats.retained})'
    assert repr(stats) == (
        f'SharingStats(definitions={stats.definitions}, reused={stats.reused}, '
        f'inlined={stats.inlined}, pruned={stats.pruned}, retained={stats.retained})'
    )

# Protected symbols stay visible in every component.
shared = network.to_shared(min_bytes=32, protected=[x])
assert all(not body.contains(x) for _, body in shared.definitions)
resolved = shared.resolve()
for index in indices(expected.shape):
    assert same(resolved[index], expected[index]), index
raises(ValueError, lambda: network.to_shared(protected=[x + y]), 'variables or function heads')

# Numeric and closed networks share nothing.
numeric = (M('i', 'j') * M('j', 'k')).to_shared()
assert numeric.definitions == [] and numeric.stats.retained == 0
assert [numeric.tensor[index] for index in indices((2, 2))] == [7.0, 10.0, 15.0, 22.0]
closed = (u('i') * u('i')).to_shared()
assert closed.stats.retained == 0 and closed.tensor.rank == 0
assert same(closed.resolve().scalar(), x**2 + y**2)
")
    }
}
