//! Native-backed specifications for each explicit generation stage.

use spenso_macros::track_usage;
use std::collections::BTreeMap;
use std::ops::RangeInclusive;

use feynkit_amplitude::AmplitudeOptions;
use feynkit_generator::{
    CutAmplitude, Cuts, GraphGroupingOptions, Grouping, Loops, Naming, NumeratorOptions, Orders,
    Range, Restrict, Selection, Symmetrize, TopologyRules, Veto,
};
use feynkit_graph::EdgeId;
use linnet_py::{PyBridges, PyClasses};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::Bound;
use pyo3::prelude::PyAny;
use pyo3::prelude::PyAnyMethods;
use pyo3::prelude::PyModuleMethods;
use pyo3::prelude::PyResult;
use pyo3::prelude::Python;
use pyo3::prelude::pyclass;
use pyo3::prelude::pymethods;
use pyo3::types::{PyBool, PyDict, PyDictMethods, PyInt, PyModule};
use pyo3::{Borrowed, FromPyObject, PyErr};
use symbolica::api::python::{ConvertibleToExpression, PythonExpression};

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::{PyStubType, TypeInfo};

use super::{DiagramSelectionInput, OrderRangeInput, SelectorInput, VertexInput};
use crate::error;

/// An inclusive nonnegative count interval. Unrestricted ranges have no upper bound; conflicting bounds retain an empty interval.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> bounds = hep.diagram.Range.between(1, 3)
/// >>> assert 2 in bounds and 4 not in bounds
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Range",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Copy, Default)]
pub struct PyRange {
    pub(super) inner: Range,
}

impl PyRange {
    pub(super) fn integer(value: &Bound<'_, PyAny>) -> PyResult<usize> {
        if value.is_instance_of::<PyBool>() {
            return Err(PyTypeError::new_err(
                "a non-negative integer is required, not bool",
            ));
        }
        value.extract()
    }

    /// Parse an exact non-negative count or a `(minimum, maximum)` pair whose maximum may be
    /// None. Booleans are rejected in either form; ordering checks belong to the caller.
    pub(super) fn bounds(value: &Bound<'_, PyAny>) -> PyResult<(usize, Option<usize>)> {
        if value.is_instance_of::<PyBool>() {
            return Err(PyTypeError::new_err(
                "expected a non-negative integer or a (minimum, maximum) pair, not bool",
            ));
        }
        match value.extract::<usize>() {
            Ok(exact) => return Ok((exact, Some(exact))),
            // A negative integer keeps the OverflowError of Range.exact and the pair form.
            Err(error) if value.is_instance_of::<PyInt>() => return Err(error),
            Err(_) => {}
        }
        if let Ok((minimum, maximum)) =
            value.extract::<(Bound<'_, PyAny>, Option<Bound<'_, PyAny>>)>()
        {
            Ok((
                Self::integer(&minimum)?,
                maximum.as_ref().map(Self::integer).transpose()?,
            ))
        } else {
            Err(PyTypeError::new_err(
                "expected a non-negative integer or a (minimum, maximum) pair",
            ))
        }
    }
}

/// Count-interval input: a `Range`, an exact count `n` (`Range.exact(n)`), or a
/// `(minimum, maximum)` pair (`Range.between`, or `Range.at_least` for a None maximum).
/// Contradictory pairs give the same empty interval as `Range.between`.
pub(super) struct RangeInput(Range);

impl From<RangeInput> for Range {
    fn from(value: RangeInput) -> Self {
        value.0
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for RangeInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if let Ok(range) = value.cast::<PyRange>() {
            return Ok(Self(range.get().inner));
        }
        let (min, max) = PyRange::bounds(&value)?;
        Ok(Self(Range::Inclusive { min, max }))
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for RangeInput {
    fn type_input() -> TypeInfo {
        PyRange::type_input() | usize::type_input() | <(usize, Option<usize>)>::type_input()
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

/// Non-negative integer input that rejects Python `bool` values (`True`/`False`) instead of
/// silently coercing them to `1`/`0`.
pub(super) struct NonNegativeInt(pub(super) usize);

impl<'a, 'py> FromPyObject<'a, 'py> for NonNegativeInt {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        PyRange::integer(&value).map(Self)
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for NonNegativeInt {
    fn type_input() -> TypeInfo {
        usize::type_input()
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

/// String-keyed mapping input matching `typing.Mapping[str, V]` in stubs, accepting both `dict`
/// and any `collections.abc.Mapping` (such as `collections.UserDict` or `MappingProxyType`).
pub(super) struct StringMapping<V>(BTreeMap<String, V>);

impl<'a, 'py, V> FromPyObject<'a, 'py> for StringMapping<V>
where
    for<'b> V: FromPyObject<'b, 'py, Error = PyErr>,
{
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        let mut map = BTreeMap::new();
        if let Ok(dict) = value.cast::<PyDict>() {
            for (key, item) in dict.iter() {
                map.insert(key.extract::<String>()?, item.extract::<V>()?);
            }
            return Ok(Self(map));
        }
        let mapping_abc = value.py().import("collections.abc")?.getattr("Mapping")?;
        if !value.is_instance(&mapping_abc)? {
            return Err(PyTypeError::new_err("expected a mapping with string keys"));
        }
        for pair in value.call_method0("items")?.try_iter()? {
            let (key, item): (String, V) = pair?.extract()?;
            map.insert(key, item);
        }
        Ok(Self(map))
    }
}

#[cfg(feature = "python-stubs")]
impl<V: PyStubType> PyStubType for StringMapping<V> {
    fn type_input() -> TypeInfo {
        BTreeMap::<String, V>::type_input()
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

/// Convert optional shorthand bounds keyed by coupling label.
fn ranges(map: Option<StringMapping<RangeInput>>) -> BTreeMap<String, Range> {
    map.map(|mapping| mapping.0)
        .unwrap_or_default()
        .into_iter()
        .map(|(name, range)| (name, range.into()))
        .collect()
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyRange {
    /// Allow every nonnegative count.
    ///
    /// Examples
    /// --------
    /// >>> bounds = hep.diagram.Range.unrestricted()
    /// >>> assert 100 in bounds
    #[staticmethod]
    fn unrestricted() -> Self {
        Self::default()
    }

    /// Accept exactly one count.
    ///
    /// Examples
    /// --------
    /// >>> bounds = hep.diagram.Range.exact(2)
    /// >>> assert 2 in bounds and 3 not in bounds
    ///
    /// Parameters
    /// ----------
    /// value : int
    ///     Required nonnegative count.
    #[staticmethod]
    fn exact(#[pyo3(from_py_with=PyRange::integer)] value: usize) -> Self {
        Self {
            inner: Range::exact(value),
        }
    }

    /// Bound the count from above, inclusively.
    ///
    /// Examples
    /// --------
    /// >>> bounds = hep.diagram.Range.at_most(2)
    /// >>> assert 0 in bounds and 3 not in bounds
    ///
    /// Parameters
    /// ----------
    /// maximum : int
    ///     Largest accepted count.
    #[staticmethod]
    fn at_most(#[pyo3(from_py_with=PyRange::integer)] maximum: usize) -> Self {
        Self {
            inner: Range::at_most(maximum),
        }
    }

    /// Bound the count from below, inclusively.
    ///
    /// Examples
    /// --------
    /// >>> bounds = hep.diagram.Range.at_least(2)
    /// >>> assert 2 in bounds and 1 not in bounds
    ///
    /// Parameters
    /// ----------
    /// minimum : int
    ///     Smallest accepted count.
    #[staticmethod]
    fn at_least(#[pyo3(from_py_with=PyRange::integer)] minimum: usize) -> Self {
        Self {
            inner: Range::at_least(minimum),
        }
    }

    /// Set both inclusive bounds, preserving contradictory bounds as empty.
    ///
    /// Examples
    /// --------
    /// >>> bounds = hep.diagram.Range.between(3, 1)
    /// >>> assert bounds.is_empty()
    ///
    /// Parameters
    /// ----------
    /// minimum : int
    ///     Smallest accepted count.
    /// maximum : int
    ///     Largest accepted count.
    #[staticmethod]
    fn between(
        #[pyo3(from_py_with=PyRange::integer)] minimum: usize,
        #[pyo3(from_py_with=PyRange::integer)] maximum: usize,
    ) -> Self {
        Self {
            inner: Range::Inclusive {
                min: minimum,
                max: Some(maximum),
            },
        }
    }

    /// Smallest count allowed by the lower bound.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Range.at_least(2).minimum == 2
    #[getter]
    fn minimum(&self) -> usize {
        self.inner.bounds().0
    }

    /// Inclusive upper bound, or None for an unbounded interval.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Range.unrestricted().maximum is None
    /// >>> assert hep.diagram.Range.exact(2).maximum == 2
    #[getter]
    fn maximum(&self) -> Option<usize> {
        self.inner.bounds().1
    }

    /// Report whether the bounds exclude every count.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Range.between(3, 1).is_empty()
    fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }

    /// Return the common interval without changing either operand.
    ///
    /// Examples
    /// --------
    /// >>> bounds = hep.diagram.Range.at_least(2).intersect(hep.diagram.Range.at_most(4))
    /// >>> assert bounds.minimum == 2 and bounds.maximum == 4
    ///
    /// Parameters
    /// ----------
    /// other : Range
    ///     Interval to intersect.
    fn intersect(&self, other: &Self) -> Self {
        Self {
            inner: self.inner.intersect(other.inner),
        }
    }

    /// Test membership in the inclusive interval.
    ///
    /// Examples
    /// --------
    /// >>> assert 2 in hep.diagram.Range.between(1, 3)
    ///
    /// Parameters
    /// ----------
    /// value : int
    ///     Nonnegative count to test.
    fn __contains__(&self, #[pyo3(from_py_with=PyRange::integer)] value: usize) -> bool {
        self.inner.contains(value)
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "Range" in repr(hep.diagram.Range.exact(2))
    fn __repr__(&self) -> String {
        format!("Range({:?})", self.inner)
    }
}

/// A finite loop interval with an explicit amplitude or forward-graph domain.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> loops = hep.diagram.Loops.total((0, 2))
/// >>> assert loops.minimum == 0 and loops.maximum == 2
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Loops",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyLoops {
    pub(super) inner: Loops,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyLoops {
    /// Specify total amplitude loops, including vacuum amplitudes.
    ///
    /// Examples
    /// --------
    /// >>> loops = hep.diagram.Loops.total((0, 2))
    /// >>> assert loops.minimum == 0 and loops.maximum == 2
    ///
    /// Parameters
    /// ----------
    /// range : int | tuple[int, int]
    ///     Exact loop count or finite inclusive bounds.
    #[staticmethod]
    fn total(range: OrderRangeInput) -> Self {
        Self {
            inner: Loops::total(range.finite()),
        }
    }

    /// Specify loops of the sewn forward graph for a cross section.
    ///
    /// Examples
    /// --------
    /// >>> loops = hep.diagram.Loops.forward((0, 2))
    /// >>> assert loops.minimum == 0 and loops.maximum == 2
    ///
    /// Parameters
    /// ----------
    /// range : int | tuple[int, int]
    ///     Exact loop count or finite inclusive bounds.
    #[staticmethod]
    fn forward(range: OrderRangeInput) -> Self {
        Self {
            inner: Loops::forward(range.finite()),
        }
    }

    /// Inclusive minimum loop count.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Loops.total((0, 2)).minimum == 0
    #[getter]
    fn minimum(&self) -> usize {
        *self.inner.range().start()
    }

    /// Inclusive maximum loop count.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Loops.total((0, 2)).maximum == 2
    #[getter]
    fn maximum(&self) -> usize {
        *self.inner.range().end()
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "Loops" in repr(hep.diagram.Loops.total(0))
    fn __repr__(&self) -> String {
        format!("Loops({:?})", self.inner)
    }
}

/// Required loop input: an explicit `Loops`, or a finite count or `(minimum, maximum)` pair
/// in the domain of the request receiving it.
pub(super) enum LoopsInput {
    Loops(Loops),
    Range(OrderRangeInput),
}

impl LoopsInput {
    /// Place a shorthand in `domain`. Explicit `Loops` keep their own domain, so the native
    /// request validation still rejects a total range for a cross section and vice versa.
    pub(super) fn into_loops(self, domain: fn(RangeInclusive<usize>) -> Loops) -> Loops {
        match self {
            Self::Loops(loops) => loops,
            Self::Range(range) => domain(range.finite()),
        }
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for LoopsInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        match value.cast::<PyLoops>() {
            Ok(loops) => Ok(Self::Loops(loops.get().inner.clone())),
            Err(_) => value.extract().map(Self::Range),
        }
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for LoopsInput {
    fn type_input() -> TypeInfo {
        PyLoops::type_input() | OrderRangeInput::<false>::type_input()
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

/// Immutable coupling-order constraints. Plain and squared bounds intersect; contradictory intervals remain empty.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> orders = hep.diagram.Orders().min("QED", 3).max("QED", 2)
/// >>> assert orders.is_empty()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Orders",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyOrders {
    pub(super) inner: Orders,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyOrders {
    /// Construct coupling-order bounds for diagram generation and resolved interference.
    ///
    /// Examples
    /// --------
    /// >>> orders = hep.diagram.Orders(plain={"QED": hep.diagram.Range.exact(2), "QCD": (0, 2)})
    /// >>> assert not orders.is_empty()
    /// >>> assert repr(hep.diagram.Orders(plain={"QED": 2})) == repr(hep.diagram.Orders().exact("QED", 2))
    ///
    /// Parameters
    /// ----------
    /// plain : Mapping[str, Range | int | tuple[int, int | None]] | None
    ///     Bounds on coupling powers of each amplitude or generated diagram. An int is an
    ///     exact power and a pair matches Range.between, or Range.at_least for a None maximum.
    /// squared : Mapping[str, Range | int | tuple[int, int | None]] | None
    ///     Bounds on summed coupling powers of interfering amplitude pairs, with the same
    ///     shorthands as plain.
    /// perturbative : Mapping[str, int] | None
    ///     Perturbative expansion powers for cross-section cut-content resolution.
    #[new]
    #[pyo3(signature = (*, plain=None, squared=None, perturbative=None))]
    fn new(
        plain: Option<StringMapping<RangeInput>>,
        squared: Option<StringMapping<RangeInput>>,
        perturbative: Option<StringMapping<NonNegativeInt>>,
    ) -> Self {
        Self {
            inner: Orders {
                plain: ranges(plain),
                squared: ranges(squared),
                perturbative: perturbative
                    .map(|mapping| {
                        mapping
                            .0
                            .into_iter()
                            .map(|(name, power)| (name, power.0))
                            .collect()
                    })
                    .unwrap_or_default(),
            },
        }
    }

    /// Return a specification with an inclusive upper bound intersected into the named coupling constraint.
    ///
    /// Examples
    /// --------
    /// >>> orders = hep.diagram.Orders().max("QED", 2)
    /// >>> assert orders.min("QED", 3).max("QED", 2).is_empty()
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Coupling-order label from the model.
    /// maximum : int
    ///     Nonnegative coupling power.
    fn max(&self, name: String, #[pyo3(from_py_with=PyRange::integer)] maximum: usize) -> Self {
        Self {
            inner: self.inner.clone().max(name, maximum),
        }
    }

    /// Return a specification with an inclusive lower bound intersected into the named coupling constraint.
    ///
    /// Examples
    /// --------
    /// >>> orders = hep.diagram.Orders().min("QED", 2)
    /// >>> assert orders.min("QED", 3).max("QED", 2).is_empty()
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Coupling-order label from the model.
    /// minimum : int
    ///     Nonnegative coupling power.
    fn min(&self, name: String, #[pyo3(from_py_with=PyRange::integer)] minimum: usize) -> Self {
        Self {
            inner: self.inner.clone().min(name, minimum),
        }
    }

    /// Return a specification with an exact power intersected into the named coupling constraint.
    ///
    /// Examples
    /// --------
    /// >>> orders = hep.diagram.Orders().exact("QED", 2)
    /// >>> assert orders.min("QED", 3).max("QED", 2).is_empty()
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Coupling-order label from the model.
    /// value : int
    ///     Nonnegative coupling power.
    fn exact(&self, name: String, #[pyo3(from_py_with=PyRange::integer)] value: usize) -> Self {
        Self {
            inner: self.inner.clone().exact(name, value),
        }
    }

    /// Return a specification with an inclusive upper bound on pair powers intersected into the named coupling constraint.
    ///
    /// Examples
    /// --------
    /// >>> orders = hep.diagram.Orders().squared_max("QED", 2)
    /// >>> assert orders.squared_min("QED", 3).squared_max("QED", 2).is_empty()
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Coupling-order label from the model.
    /// maximum : int
    ///     Nonnegative coupling power.
    fn squared_max(
        &self,
        name: String,
        #[pyo3(from_py_with=PyRange::integer)] maximum: usize,
    ) -> Self {
        Self {
            inner: self.inner.clone().squared_max(name, maximum),
        }
    }

    /// Return a specification with an inclusive lower bound on pair powers intersected into the named coupling constraint.
    ///
    /// Examples
    /// --------
    /// >>> orders = hep.diagram.Orders().squared_min("QED", 2)
    /// >>> assert orders.squared_min("QED", 3).squared_max("QED", 2).is_empty()
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Coupling-order label from the model.
    /// minimum : int
    ///     Nonnegative coupling power.
    fn squared_min(
        &self,
        name: String,
        #[pyo3(from_py_with=PyRange::integer)] minimum: usize,
    ) -> Self {
        Self {
            inner: self.inner.clone().squared_min(name, minimum),
        }
    }

    /// Return a specification with an exact pair power intersected into the named coupling constraint.
    ///
    /// Examples
    /// --------
    /// >>> orders = hep.diagram.Orders().squared_exact("QED", 2)
    /// >>> assert orders.squared_min("QED", 3).squared_max("QED", 2).is_empty()
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Coupling-order label from the model.
    /// value : int
    ///     Nonnegative coupling power.
    fn squared_exact(
        &self,
        name: String,
        #[pyo3(from_py_with=PyRange::integer)] value: usize,
    ) -> Self {
        Self {
            inner: self.inner.clone().squared_exact(name, value),
        }
    }

    /// Set a perturbative expansion power for cross-section cut-content resolution. Amplitude requests reject this constraint.
    ///
    /// Examples
    /// --------
    /// >>> orders = hep.diagram.Orders().perturbative("QCD", 1)
    /// >>> model = hep.Model.standard_model()
    /// >>> request = model.process([21, 21], [21, 21]).cross_section(loops=hep.diagram.Loops.forward(1), orders=orders)
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Coupling-order label from the model.
    /// power : int
    ///     Nonnegative perturbative expansion power.
    fn perturbative(
        &self,
        name: String,
        #[pyo3(from_py_with=PyRange::integer)] power: usize,
    ) -> Self {
        Self {
            inner: self.inner.clone().perturbative(name, power),
        }
    }

    /// Intersect ordinary bounds and keep the stricter perturbative power for each shared label.
    ///
    /// Examples
    /// --------
    /// >>> orders = hep.diagram.Orders().min("QED", 3).merge(hep.diagram.Orders().max("QED", 2))
    /// >>> assert orders.is_empty()
    ///
    /// Parameters
    /// ----------
    /// other : Orders
    ///     Additional order constraints.
    fn merge(&self, other: &Self) -> Self {
        Self {
            inner: self.inner.clone().merge(other.inner.clone()),
        }
    }

    /// Report contradictory plain or squared coupling bounds.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Orders().min("QED", 3).max("QED", 2).is_empty()
    fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "Orders" in repr(hep.diagram.Orders())
    fn __repr__(&self) -> String {
        format!("Orders({:?})", self.inner)
    }
}

/// Order input: explicit `Orders`, or a mapping of plain bounds equivalent to `Orders(plain=...)`.
/// Squared and perturbative constraints always require an explicit `Orders`.
pub(super) struct OrdersInput(Orders);

impl From<OrdersInput> for Orders {
    fn from(value: OrdersInput) -> Self {
        value.0
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for OrdersInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if let Ok(orders) = value.cast::<PyOrders>() {
            return Ok(Self(orders.get().inner.clone()));
        }
        let plain = value.extract::<StringMapping<RangeInput>>()?;
        Ok(Self(Orders {
            plain: ranges(Some(plain)),
            ..Orders::default()
        }))
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for OrdersInput {
    fn type_input() -> TypeInfo {
        PyOrders::type_input() | StringMapping::<RangeInput>::type_input()
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

/// Restrict which particles and vertices may appear inside generated diagrams.
///
/// Chain ``only_*`` (allow lists) and ``exclude_*`` (deny lists) methods and pass the result
/// as ``restrict=`` to ``Process.amplitude`` or ``Process.cross_section``; names are checked
/// against the request's model. Several allow lists intersect, exclusions accumulate, and an
/// explicit empty allow list selects nothing.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> restriction = hep.diagram.Restrict().only_particles([11, 22])
/// >>> request = model.process([11, -11], [22, 22]).amplitude(loops=hep.diagram.Loops.total(0), restrict=restriction)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Restrict",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyRestrict {
    pub(super) inner: Restrict,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyRestrict {
    /// Start with unrestricted particles and vertices.
    ///
    /// Examples
    /// --------
    /// >>> restriction = hep.diagram.Restrict()
    /// >>> request = model.process([11, -11], [22, 22]).amplitude(loops=hep.diagram.Loops.total(0), restrict=restriction)
    #[new]
    fn new() -> Self {
        Self::default()
    }

    /// Intersect the allowed particle species with this clause. Return a new restriction.
    ///
    /// Examples
    /// --------
    /// >>> restriction = hep.diagram.Restrict().only_particles([11, 22])
    /// >>> request = model.process([11, -11], [22, 22]).amplitude(loops=hep.diagram.Loops.total(0), restrict=restriction)
    ///
    /// Parameters
    /// ----------
    /// particles : sequence[Particle | ParticleSelector | str | int]
    ///     Model-bound records or selectors to resolve in the request model.
    fn only_particles(&self, particles: Vec<SelectorInput>) -> Self {
        Self {
            inner: self.inner.clone().only_particles(particles),
        }
    }

    /// Exclude the selected particle species. Return a new restriction.
    ///
    /// Examples
    /// --------
    /// >>> restriction = hep.diagram.Restrict().exclude_particles([11, 22])
    /// >>> request = model.process([11, -11], [22, 22]).amplitude(loops=hep.diagram.Loops.total(0), restrict=restriction)
    ///
    /// Parameters
    /// ----------
    /// particles : sequence[Particle | ParticleSelector | str | int]
    ///     Model-bound records or selectors to resolve in the request model.
    fn exclude_particles(&self, particles: Vec<SelectorInput>) -> Self {
        Self {
            inner: self.inner.clone().exclude_particles(particles),
        }
    }

    /// Intersect the allowed vertex rules with this clause. Return a new restriction.
    ///
    /// Examples
    /// --------
    /// >>> restriction = hep.diagram.Restrict().only_vertices([])
    /// >>> request = model.process([11, -11], [22, 22]).amplitude(loops=hep.diagram.Loops.total(0), restrict=restriction)
    ///
    /// Parameters
    /// ----------
    /// vertices : sequence[VertexRule | str]
    ///     Model-bound records or selectors to resolve in the request model.
    fn only_vertices(&self, vertices: Vec<VertexInput>) -> Self {
        Self {
            inner: self.inner.clone().only_vertices(vertices),
        }
    }

    /// Exclude the selected vertex rules. Return a new restriction.
    ///
    /// Examples
    /// --------
    /// >>> restriction = hep.diagram.Restrict().exclude_vertices([])
    /// >>> request = model.process([11, -11], [22, 22]).amplitude(loops=hep.diagram.Loops.total(0), restrict=restriction)
    ///
    /// Parameters
    /// ----------
    /// vertices : sequence[VertexRule | str]
    ///     Model-bound records or selectors to resolve in the request model.
    fn exclude_vertices(&self, vertices: Vec<VertexInput>) -> Self {
        Self {
            inner: self.inner.clone().exclude_vertices(vertices),
        }
    }

    /// Combine restrictions by intersecting allow clauses and uniting exclusions.
    ///
    /// Examples
    /// --------
    /// >>> restriction = hep.diagram.Restrict().only_particles([11, 22]).merge(hep.diagram.Restrict().exclude_particles([13]))
    /// >>> request = model.process([11, -11], [22, 22]).amplitude(loops=hep.diagram.Loops.total(0), restrict=restriction)
    ///
    /// Parameters
    /// ----------
    /// other : Restrict
    ///     Additional restrictions.
    fn merge(&self, other: &Self) -> Self {
        Self {
            inner: self.inner.clone().merge(other.inner.clone()),
        }
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "Restrict" in repr(hep.diagram.Restrict())
    fn __repr__(&self) -> String {
        format!("Restrict({:?})", self.inner)
    }
}

/// Mass qualifiers for an opt-in topology veto. Both qualifiers are disabled by default.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> assert not hep.diagram.Veto().enabled()
/// >>> assert hep.diagram.Veto.massless().enabled()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Veto",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Copy, Default)]
pub struct PyVeto {
    pub(super) inner: Veto,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyVeto {
    /// Choose the mass categories to reject.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Veto(massive=True).enabled()
    ///
    /// Parameters
    /// ----------
    /// massive : bool
    ///     Reject massive instances of this topology.
    /// massless : bool
    ///     Reject massless instances of this topology.
    #[new]
    #[pyo3(signature = (*, massive=false, massless=false))]
    fn new(massive: bool, massless: bool) -> Self {
        Self {
            inner: Veto { massive, massless },
        }
    }

    /// Reject both massive and massless instances.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Veto.all().enabled()
    #[staticmethod]
    fn all() -> Self {
        Self { inner: Veto::all() }
    }

    /// Reject massive instances only.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Veto.massive().enabled()
    #[staticmethod]
    fn massive() -> Self {
        Self {
            inner: Veto::massive(),
        }
    }

    /// Reject massless instances only.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Veto.massless().enabled()
    #[staticmethod]
    fn massless() -> Self {
        Self {
            inner: Veto::massless(),
        }
    }

    /// Report whether either mass category is vetoed.
    ///
    /// Examples
    /// --------
    /// >>> assert not hep.diagram.Veto().enabled()
    /// >>> assert hep.diagram.Veto.all().enabled()
    fn enabled(&self) -> bool {
        self.inner.enabled()
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "Veto" in repr(hep.diagram.Veto())
    fn __repr__(&self) -> String {
        format!("Veto({:?})", self.inner)
    }
}

/// Topology constraints for diagram generation.
///
/// ``TopologyRules()`` is unrestricted. Two presets cover the common cases:
///
/// - ``TopologyRules.one_pi()`` keeps only one-particle irreducible (1PI) diagrams: no
///   internal propagator may disconnect the diagram when cut. External legs never count, so
///   self-energy insertions on external legs and tadpoles hanging off a propagator are
///   removed as well.
/// - ``TopologyRules.amputated()`` keeps one-particle reducible diagrams but vetoes
///   self-energy insertions on external legs, tadpoles and snails.
///
/// Strict 1PI also removes tree-level exchanges. For amplitude loop ranges that include tree
/// level, pass ``bridges=hep.diagram.Bridges.one_pi_in_loops()`` instead. Forward
/// cross-section graphs for a two-particle final state already contain a loop at tree level,
/// so any 1PI restriction can remove their physical s-channel bridges; keep
/// ``hep.diagram.Bridges.any()`` (the default) or an explicit ``Bridges.at_most(...)`` for
/// cross sections.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> process = hep.Model.phi4().process(["phi", "phi"], ["phi", "phi"])
/// >>> one_loop = process.amplitude(loops=1, topology=hep.diagram.TopologyRules.one_pi())
/// >>> mixed = hep.diagram.TopologyRules(bridges=hep.diagram.Bridges.one_pi_in_loops())
/// >>> rules = hep.diagram.TopologyRules(self_loops=False, tadpoles=hep.diagram.Veto.all())
/// >>> assert not rules.self_loops and rules.tadpoles.enabled()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "TopologyRules",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyTopologyRules {
    pub(super) inner: TopologyRules,
}

impl PyTopologyRules {
    /// Apply the Python keyword fields to `base`; None keeps the field of `base`.
    #[allow(
        clippy::too_many_arguments,
        reason = "mirrors the independent keyword-only TopologyRules fields"
    )]
    fn configure(
        mut inner: TopologyRules,
        bridges: Option<PyBridges>,
        self_loops: bool,
        zero_flow_edges: bool,
        max_vertices: Option<usize>,
        self_energies: Option<PyVeto>,
        tadpoles: Option<PyVeto>,
        snails: Option<PyVeto>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
    ) -> Self {
        if let Some(bridges) = bridges {
            inner.bridges = bridges.into();
        }
        inner.self_loops = self_loops;
        inner.zero_flow_edges = zero_flow_edges;
        inner.max_vertices = max_vertices;
        for (field, veto) in [
            (&mut inner.self_energies, self_energies),
            (&mut inner.tadpoles, tadpoles),
            (&mut inner.snails, snails),
        ] {
            if let Some(veto) = veto {
                *field = veto.inner;
            }
        }
        for (field, range) in [
            (&mut inner.fermion_loops, fermion_loops),
            (&mut inner.factorized_loops, factorized_loops),
        ] {
            if let Some(range) = range {
                *field = range.into();
            }
        }
        Self { inner }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyTopologyRules {
    /// Set independent topology constraints for diagram generation.
    ///
    /// Examples
    /// --------
    /// >>> rules = hep.diagram.TopologyRules(max_vertices=4, fermion_loops=0, factorized_loops=(0, 1))
    /// >>> assert rules.max_vertices == 4 and 1 not in rules.fermion_loops
    /// >>> assert 1 in rules.factorized_loops and 2 not in rules.factorized_loops
    ///
    /// Parameters
    /// ----------
    /// bridges : Bridges | None
    ///     One-particle irreducibility (1PI) policy, such as ``Bridges.one_pi()``; None
    ///     allows any number of bridges.
    /// self_loops : bool
    ///     Allow graph edges joining a vertex to itself.
    /// zero_flow_edges : bool
    ///     Allow edges carrying identically zero momentum.
    /// max_vertices : int | None
    ///     Optional upper bound on the number of internal vertices.
    /// self_energies : Veto | None
    ///     Mass-qualified veto of bridge-attached self-energy insertions on external legs;
    ///     None disables it.
    /// tadpoles : Veto | None
    ///     Mass-qualified tadpole veto; None disables it.
    /// snails : Veto | None
    ///     Mass-qualified snail veto; None disables it.
    /// fermion_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of closed fermion loops; an int is exact, a pair matches
    ///     Range.between (Range.at_least for a None maximum), and None is unrestricted.
    /// factorized_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of factorized loops, with the same shorthands; None is unrestricted.
    #[new]
    #[pyo3(signature = (*, bridges=None, self_loops=true, zero_flow_edges=false, max_vertices=None, self_energies=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python exposes the independent topology fields as keyword-only arguments"
    )]
    fn new(
        bridges: Option<PyBridges>,
        self_loops: bool,
        zero_flow_edges: bool,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<PyVeto>,
        tadpoles: Option<PyVeto>,
        snails: Option<PyVeto>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
    ) -> Self {
        Self::configure(
            TopologyRules::default(),
            bridges,
            self_loops,
            zero_flow_edges,
            max_vertices.map(|limit| limit.0),
            self_energies,
            tadpoles,
            snails,
            fermion_loops,
            factorized_loops,
        )
    }

    /// Amputated-amplitude preset shared with Rust's ``TopologyRules::amputated()``.
    ///
    /// Enables the self_energies, tadpoles and snails vetoes for both massive and massless
    /// insertions (``Veto.all()``) while keeping one-particle reducible diagrams such as
    /// tree-level exchanges. All other fields retain their ``TopologyRules()`` defaults; use
    /// ``TopologyRules.one_pi()`` for one-particle irreducible (1PI) diagrams instead.
    ///
    /// The keywords match the constructor. Omitted or None self_energies, tadpoles and snails
    /// keep the preset's ``Veto.all()``; an explicit Veto, such as ``Veto()`` or
    /// ``Veto.massless()``, replaces it.
    ///
    /// Examples
    /// --------
    /// >>> rules = hep.diagram.TopologyRules.amputated(snails=hep.diagram.Veto.massless())
    /// >>> assert rules.self_energies.enabled() and rules.tadpoles.enabled()
    /// >>> assert repr(rules.snails) == repr(hep.diagram.Veto.massless())
    /// >>> assert not hep.diagram.TopologyRules.amputated(tadpoles=hep.diagram.Veto()).tadpoles.enabled()
    ///
    /// Parameters
    /// ----------
    /// bridges : Bridges | None
    ///     One-particle irreducibility (1PI) policy, such as ``Bridges.one_pi()``; None
    ///     allows any number of bridges.
    /// self_loops : bool
    ///     Allow graph edges joining a vertex to itself.
    /// zero_flow_edges : bool
    ///     Allow edges carrying identically zero momentum.
    /// max_vertices : int | None
    ///     Optional upper bound on the number of internal vertices.
    /// self_energies : Veto | None
    ///     Mass-qualified self-energy veto; None keeps Veto.all().
    /// tadpoles : Veto | None
    ///     Mass-qualified tadpole veto; None keeps Veto.all().
    /// snails : Veto | None
    ///     Mass-qualified snail veto; None keeps Veto.all().
    /// fermion_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of closed fermion loops, with the constructor's shorthands; None is
    ///     unrestricted.
    /// factorized_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of factorized loops, with the constructor's shorthands; None is
    ///     unrestricted.
    #[staticmethod]
    #[pyo3(signature = (*, bridges=None, self_loops=true, zero_flow_edges=false, max_vertices=None, self_energies=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python exposes the independent topology fields as keyword-only arguments"
    )]
    fn amputated(
        bridges: Option<PyBridges>,
        self_loops: bool,
        zero_flow_edges: bool,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<PyVeto>,
        tadpoles: Option<PyVeto>,
        snails: Option<PyVeto>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
    ) -> Self {
        Self::configure(
            TopologyRules::amputated(),
            bridges,
            self_loops,
            zero_flow_edges,
            max_vertices.map(|limit| limit.0),
            self_energies,
            tadpoles,
            snails,
            fermion_loops,
            factorized_loops,
        )
    }

    /// One-particle irreducible (1PI) preset shared with Rust's ``TopologyRules::one_pi()``.
    ///
    /// Forbids every bridge with ``Bridges.one_pi()``: no internal propagator may disconnect
    /// the diagram when cut, at any loop order. External legs never count as bridges, so
    /// bridge-attached tadpoles and self-energy insertions on external legs are already
    /// excluded. Snails and self-loops create no bridge and remain configurable. All other
    /// fields keep their ``TopologyRules()`` defaults.
    ///
    /// Strict 1PI also removes tree-level exchanges and the forward s-channel bridges of
    /// cross-section graphs. Use ``TopologyRules(bridges=Bridges.one_pi_in_loops())`` to keep
    /// tree diagrams in amplitude loop ranges such as ``loops=(0, 1)``. Cross sections need
    /// ``Bridges.any()`` (the default) or an explicit ``Bridges.at_most(...)``, because
    /// ``one_pi_in_loops()`` also restricts their tree-level forward loop.
    ///
    /// Examples
    /// --------
    /// >>> rules = hep.diagram.TopologyRules.one_pi(snails=hep.diagram.Veto.massless())
    /// >>> assert repr(rules.bridges) == repr(hep.diagram.Bridges.one_pi())
    /// >>> process = hep.Model.phi4().process(["phi", "phi"], ["phi", "phi"])
    /// >>> bubbles = process.amplitude(loops=1, topology=hep.diagram.TopologyRules.one_pi()).build()
    /// >>> assert len(bubbles) == 3
    ///
    /// Parameters
    /// ----------
    /// self_loops : bool
    ///     Allow graph edges joining a vertex to itself.
    /// zero_flow_edges : bool
    ///     Allow edges carrying identically zero momentum.
    /// max_vertices : int | None
    ///     Optional upper bound on the number of internal vertices.
    /// self_energies : Veto | None
    ///     Mass-qualified self-energy veto; strict 1PI already excludes these insertions.
    /// tadpoles : Veto | None
    ///     Mass-qualified tadpole veto; strict 1PI already excludes bridge-attached tadpoles.
    /// snails : Veto | None
    ///     Mass-qualified snail veto; None keeps snails.
    /// fermion_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of closed fermion loops, with the constructor's shorthands; None is
    ///     unrestricted.
    /// factorized_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of factorized loops, with the constructor's shorthands; None is
    ///     unrestricted.
    #[staticmethod]
    #[pyo3(signature = (*, self_loops=true, zero_flow_edges=false, max_vertices=None, self_energies=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python exposes the independent topology fields as keyword-only arguments"
    )]
    fn one_pi(
        self_loops: bool,
        zero_flow_edges: bool,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<PyVeto>,
        tadpoles: Option<PyVeto>,
        snails: Option<PyVeto>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
    ) -> Self {
        Self::configure(
            TopologyRules::one_pi(),
            None,
            self_loops,
            zero_flow_edges,
            max_vertices.map(|limit| limit.0),
            self_energies,
            tadpoles,
            snails,
            fermion_loops,
            factorized_loops,
        )
    }

    /// One-particle irreducibility (1PI) policy: which bridges a diagram may contain.
    ///
    /// A bridge is an internal propagator whose removal disconnects the diagram; external
    /// legs never count. ``hep.diagram.Bridges.one_pi()`` forbids bridges at every loop order,
    /// including tree-level exchanges, while ``hep.diagram.Bridges.one_pi_in_loops()`` keeps
    /// tree diagrams and requires 1PI only for diagrams with loops.
    ///
    /// Examples
    /// --------
    /// >>> rules = hep.diagram.TopologyRules(bridges=hep.diagram.Bridges.one_pi_in_loops())
    /// >>> assert repr(rules.bridges) == repr(hep.diagram.Bridges.one_pi_in_loops())
    /// >>> assert repr(hep.diagram.TopologyRules().bridges) == repr(hep.diagram.Bridges.any())
    #[getter]
    fn bridges(&self) -> PyBridges {
        self.inner.bridges.into()
    }

    /// Allow graph edges joining a vertex to itself.
    ///
    /// Examples
    /// --------
    /// >>> assert not hep.diagram.TopologyRules(self_loops=False).self_loops
    #[getter]
    fn self_loops(&self) -> bool {
        self.inner.self_loops
    }

    /// Allow edges carrying identically zero momentum.
    ///
    /// Examples
    /// --------
    /// >>> assert not hep.diagram.TopologyRules().zero_flow_edges
    #[getter]
    fn zero_flow_edges(&self) -> bool {
        self.inner.zero_flow_edges
    }

    /// Optional upper bound on the number of internal vertices.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.TopologyRules(max_vertices=4).max_vertices == 4
    #[getter]
    fn max_vertices(&self) -> Option<usize> {
        self.inner.max_vertices
    }

    /// Mass-qualified veto of self-energy insertions on external legs.
    ///
    /// Only bridge-attached insertions count: a loop correction joined to one external leg by
    /// a propagator that disconnects it when cut. Strict 1PI (``Bridges.one_pi()``) already
    /// excludes them; the veto matters for one-particle reducible requests.
    ///
    /// Examples
    /// --------
    /// >>> assert not hep.diagram.TopologyRules().self_energies.enabled()
    /// >>> assert hep.diagram.TopologyRules.amputated().self_energies.enabled()
    #[getter]
    fn self_energies(&self) -> PyVeto {
        PyVeto {
            inner: self.inner.self_energies,
        }
    }

    /// Mass-qualified tadpole veto; None disables it.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.TopologyRules(tadpoles=hep.diagram.Veto.all()).tadpoles.enabled()
    #[getter]
    fn tadpoles(&self) -> PyVeto {
        PyVeto {
            inner: self.inner.tadpoles,
        }
    }

    /// Mass-qualified snail veto; None disables it.
    ///
    /// Examples
    /// --------
    /// >>> assert not hep.diagram.TopologyRules().snails.enabled()
    #[getter]
    fn snails(&self) -> PyVeto {
        PyVeto {
            inner: self.inner.snails,
        }
    }

    /// Allowed number of closed fermion loops; None is unrestricted.
    ///
    /// Examples
    /// --------
    /// >>> assert 2 in hep.diagram.TopologyRules().fermion_loops
    #[getter]
    fn fermion_loops(&self) -> PyRange {
        PyRange {
            inner: self.inner.fermion_loops,
        }
    }

    /// Allowed number of factorized loops; None is unrestricted.
    ///
    /// Examples
    /// --------
    /// >>> assert 1 not in hep.diagram.TopologyRules(factorized_loops=hep.diagram.Range.exact(0)).factorized_loops
    #[getter]
    fn factorized_loops(&self) -> PyRange {
        PyRange {
            inner: self.inner.factorized_loops,
        }
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "TopologyRules" in repr(hep.diagram.TopologyRules())
    fn __repr__(&self) -> String {
        format!("TopologyRules({:?})", self.inner)
    }
}

/// Order and loop constraints applied to each amplitude on a physical cut.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> side = hep.diagram.CutAmplitude(loops=hep.diagram.Range.exact(0))
/// >>> assert 0 in side.loops and 1 not in side.loops
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "CutAmplitude",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyCutAmplitude {
    pub(super) inner: CutAmplitude,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyCutAmplitude {
    /// Constrain each amplitude separated by a physical cut.
    ///
    /// Examples
    /// --------
    /// >>> side = hep.diagram.CutAmplitude(orders=hep.diagram.Orders().max("QED", 2), loops=hep.diagram.Range.exact(0))
    /// >>> assert not side.orders.is_empty()
    /// >>> short = hep.diagram.CutAmplitude(orders={"QED": (0, 2)}, loops=0)
    /// >>> assert repr(short) == repr(side)
    ///
    /// Parameters
    /// ----------
    /// orders : Orders | Mapping[str, Range | int | tuple[int, int | None]] | None
    ///     Coupling-order constraints for each cut amplitude; a mapping gives plain orders,
    ///     exactly as Orders(plain=...).
    /// loops : Range | int | tuple[int, int | None] | None
    ///     Loop interval for each cut amplitude; an int is exact, a pair matches Range.between
    ///     (Range.at_least for a None maximum), and None is unrestricted.
    #[new]
    #[pyo3(signature = (*, orders=None, loops=None))]
    fn new(orders: Option<OrdersInput>, loops: Option<RangeInput>) -> Self {
        Self {
            inner: CutAmplitude {
                orders: orders.map(Into::into).unwrap_or_default(),
                loops: loops.map(Into::into).unwrap_or_default(),
            },
        }
    }

    /// Coupling-order constraints for each cut amplitude.
    ///
    /// Examples
    /// --------
    /// >>> side = hep.diagram.CutAmplitude(orders=hep.diagram.Orders().min("QED", 3).max("QED", 2))
    /// >>> assert side.orders.is_empty()
    #[getter]
    fn orders(&self) -> PyOrders {
        PyOrders {
            inner: self.inner.orders.clone(),
        }
    }

    /// Allowed loops in each cut amplitude.
    ///
    /// Examples
    /// --------
    /// >>> assert 1 not in hep.diagram.CutAmplitude(loops=hep.diagram.Range.exact(0)).loops
    #[getter]
    fn loops(&self) -> PyRange {
        PyRange {
            inner: self.inner.loops,
        }
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "CutAmplitude" in repr(hep.diagram.CutAmplitude())
    fn __repr__(&self) -> String {
        format!("CutAmplitude({:?})", self.inner)
    }
}

/// Physical cut constraints. Use Selection for forced-cut selection after building.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> cuts = hep.diagram.Cuts(amplitude=hep.diagram.CutAmplitude(loops=hep.diagram.Range.exact(0)))
/// >>> assert 1 not in cuts.amplitude.loops
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Cuts",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyCuts {
    pub(super) inner: Cuts,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyCuts {
    /// Configure the enumeration of physical cuts.
    ///
    /// Examples
    /// --------
    /// >>> cuts = hep.diagram.Cuts(blobs=1, spectators=hep.diagram.Range.exact(0), symmetrize_left_right=True)
    /// >>> assert 1 not in cuts.spectators and cuts.symmetrize_left_right
    /// >>> assert 2 not in cuts.blobs and 5 in hep.diagram.Cuts(blobs=(1, None)).blobs
    ///
    /// Parameters
    /// ----------
    /// amplitude : CutAmplitude | None
    ///     Constraints on each amplitude separated by the cut.
    /// blobs : Range | int | tuple[int, int | None] | None
    ///     Allowed number of cut blobs; an int is exact, a pair matches Range.between
    ///     (Range.at_least for a None maximum), and None is unrestricted.
    /// spectators : Range | int | tuple[int, int | None] | None
    ///     Allowed spectator count, with the same shorthands; None is unrestricted.
    /// sewn_tadpoles : bool
    ///     Veto graphs in which sewing each incoming leg to its outgoing partner
    ///     creates a tadpole; False keeps them.
    /// symmetrize_left_right : bool
    ///     Identify equivalent left-right cut assignments.
    #[new]
    #[pyo3(signature = (*, amplitude=None, blobs=None, spectators=None, sewn_tadpoles=false, symmetrize_left_right=false))]
    fn new(
        amplitude: Option<PyCutAmplitude>,
        blobs: Option<RangeInput>,
        spectators: Option<RangeInput>,
        sewn_tadpoles: bool,
        symmetrize_left_right: bool,
    ) -> Self {
        Self {
            inner: Cuts {
                amplitude: amplitude.unwrap_or_default().inner,
                blobs: blobs.map(Into::into).unwrap_or_default(),
                spectators: spectators.map(Into::into).unwrap_or_default(),
                sewn_tadpoles,
                symmetrize_left_right,
            },
        }
    }

    /// Constraints on each amplitude separated by the cut.
    ///
    /// Examples
    /// --------
    /// >>> assert 1 not in hep.diagram.Cuts(amplitude=hep.diagram.CutAmplitude(loops=hep.diagram.Range.exact(0))).amplitude.loops
    #[getter]
    fn amplitude(&self) -> PyCutAmplitude {
        PyCutAmplitude {
            inner: self.inner.amplitude.clone(),
        }
    }

    /// Allowed number of cut blobs; None is unrestricted.
    ///
    /// Examples
    /// --------
    /// >>> assert 3 in hep.diagram.Cuts().blobs
    #[getter]
    fn blobs(&self) -> PyRange {
        PyRange {
            inner: self.inner.blobs,
        }
    }

    /// Allowed spectator count; None is unrestricted.
    ///
    /// Examples
    /// --------
    /// >>> assert 1 not in hep.diagram.Cuts(spectators=hep.diagram.Range.exact(0)).spectators
    #[getter]
    fn spectators(&self) -> PyRange {
        PyRange {
            inner: self.inner.spectators,
        }
    }

    /// Whether graphs whose initial-state sewing creates a tadpole are vetoed.
    ///
    /// Examples
    /// --------
    /// >>> assert not hep.diagram.Cuts().sewn_tadpoles
    #[getter]
    fn sewn_tadpoles(&self) -> bool {
        self.inner.sewn_tadpoles
    }

    /// Identify equivalent left-right cut assignments.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Cuts(symmetrize_left_right=True).symmetrize_left_right
    #[getter]
    fn symmetrize_left_right(&self) -> bool {
        self.inner.symmetrize_left_right
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "Cuts" in repr(hep.diagram.Cuts())
    fn __repr__(&self) -> String {
        format!("Cuts({:?})", self.inner)
    }
}

/// Independent external-state symmetrizations, combined with the | operator.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> symmetry = hep.diagram.Symmetrize.INITIAL | hep.diagram.Symmetrize.FINAL
/// >>> assert symmetry.initial and symmetry.final_state
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Symmetrize",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Copy, Default)]
pub struct PySymmetrize {
    pub(super) inner: Symmetrize,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PySymmetrize {
    /// Choose independent external-state symmetries.
    ///
    /// Examples
    /// --------
    /// >>> symmetry = hep.diagram.Symmetrize(initial=True)
    /// >>> assert symmetry.initial and not symmetry.final_state
    ///
    /// Parameters
    /// ----------
    /// initial : bool
    ///     Symmetrize incoming external states.
    /// final_state : bool
    ///     Symmetrize outgoing external states.
    /// external_fermions : bool
    ///     Apply external-fermion symmetrization.
    /// left_right : bool
    ///     For amplitudes, also permute the symmetrized legs across the two states, an outgoing
    ///     leg counting as its incoming antiparticle. Generation requires both states.
    #[new]
    #[pyo3(signature = (*, initial=false, final_state=false, external_fermions=false, left_right=false))]
    fn new(initial: bool, final_state: bool, external_fermions: bool, left_right: bool) -> Self {
        Self {
            inner: Symmetrize {
                initial,
                final_state,
                external_fermions,
                left_right,
            },
        }
    }

    /// Enable only the initial symmetry.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Symmetrize.INITIAL.initial
    #[classattr]
    #[pyo3(name = "INITIAL")]
    fn initial_symmetry() -> PySymmetrize {
        Self {
            inner: Symmetrize::INITIAL,
        }
    }

    /// Enable only the final state symmetry.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Symmetrize.FINAL.final_state
    #[classattr]
    #[pyo3(name = "FINAL")]
    fn final_symmetry() -> PySymmetrize {
        Self {
            inner: Symmetrize::FINAL,
        }
    }

    /// Enable only the external fermions symmetry.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Symmetrize.EXTERNAL_FERMIONS.external_fermions
    #[classattr]
    #[pyo3(name = "EXTERNAL_FERMIONS")]
    fn external_fermion_symmetry() -> PySymmetrize {
        Self {
            inner: Symmetrize::EXTERNAL_FERMIONS,
        }
    }

    /// Enable only the amplitude left/right symmetry; generation also needs both state symmetries.
    ///
    /// Examples
    /// --------
    /// >>> symmetry = hep.diagram.Symmetrize.INITIAL | hep.diagram.Symmetrize.FINAL | hep.diagram.Symmetrize.LEFT_RIGHT
    /// >>> assert symmetry.left_right
    #[classattr]
    #[pyo3(name = "LEFT_RIGHT")]
    fn left_right_symmetry() -> PySymmetrize {
        Self {
            inner: Symmetrize::LEFT_RIGHT,
        }
    }

    /// Whether initial symmetrization is enabled.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Symmetrize(initial=True).initial
    #[getter]
    fn initial(&self) -> bool {
        self.inner.initial
    }

    /// Whether final state symmetrization is enabled.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Symmetrize(final_state=True).final_state
    #[getter]
    fn final_state(&self) -> bool {
        self.inner.final_state
    }

    /// Whether external fermions symmetrization is enabled.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Symmetrize(external_fermions=True).external_fermions
    #[getter]
    fn external_fermions(&self) -> bool {
        self.inner.external_fermions
    }

    /// Whether amplitude left/right symmetrization is enabled.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Symmetrize(left_right=True).left_right
    #[getter]
    fn left_right(&self) -> bool {
        self.inner.left_right
    }

    /// Combine enabled symmetry flags.
    ///
    /// Examples
    /// --------
    /// >>> symmetry = hep.diagram.Symmetrize.INITIAL | hep.diagram.Symmetrize.FINAL
    /// >>> assert symmetry.initial and symmetry.final_state
    ///
    /// Parameters
    /// ----------
    /// other : Symmetrize
    ///     Additional flags to enable.
    fn __or__(&self, other: &Self) -> Self {
        Self {
            inner: self.inner | other.inner,
        }
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "Symmetrize" in repr(hep.diagram.Symmetrize())
    fn __repr__(&self) -> String {
        format!("Symmetrize({:?})", self.inner)
    }
}

/// An explicit naming demand for built diagrams. Generation and default builds do not compute names.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> assert repr(hep.diagram.Naming.none()) == "Naming.none()"
/// >>> assert "sample" in repr(hep.diagram.Naming.named("sample"))
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Naming",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyNaming {
    pub(super) inner: Naming,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyNaming {
    /// Leave built graph names unrequested.
    ///
    /// Examples
    /// --------
    /// >>> assert repr(hep.diagram.Naming.none()) == "Naming.none()"
    #[staticmethod]
    fn none() -> Self {
        Self::default()
    }

    /// Request built diagram names with the supplied prefix.
    ///
    /// Examples
    /// --------
    /// >>> assert "sample" in repr(hep.diagram.Naming.named("sample"))
    ///
    /// Parameters
    /// ----------
    /// prefix : str
    ///     Prefix for deterministic generated names.
    #[staticmethod]
    #[pyo3(signature = (prefix="GL"))]
    fn named(prefix: &str) -> Self {
        Self {
            inner: Naming::prefix(prefix),
        }
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "Naming" in repr(hep.diagram.Naming.named("sample"))
    fn __repr__(&self) -> String {
        match &self.inner {
            Naming::None => "Naming.none()".to_owned(),
            Naming::Named { prefix } => format!("Naming.named({prefix:?})"),
        }
    }
}

/// Naming input: an explicit `Naming`, or a prefix string equivalent to `Naming.named(prefix)`.
/// Callers keep None as `Naming.none()`, so names remain an explicit demand.
pub(super) struct NamingInput(Naming);

impl From<NamingInput> for Naming {
    fn from(value: NamingInput) -> Self {
        value.0
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for NamingInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if let Ok(naming) = value.cast::<PyNaming>() {
            return Ok(Self(naming.get().inner.clone()));
        }
        let prefix = value
            .extract::<String>()
            .map_err(|_| PyTypeError::new_err("naming must be a Naming or a prefix string"))?;
        Ok(Self(Naming::prefix(prefix)))
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for NamingInput {
    fn type_input() -> TypeInfo {
        PyNaming::type_input() | String::type_input()
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

/// Options for the explicit numerator-build stage. These do not construct graphs during generation.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> options = hep.diagram.NumeratorOptions(naming=hep.diagram.Naming.named("sample"))
/// >>> assert options.prefactor == 1 and "sample" in repr(options.naming)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "NumeratorOptions",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyNumeratorOptions {
    pub(super) inner: NumeratorOptions,
}

/// Loop-momentum edge indices keyed by a diagram, stable ID string, or explicit name.
pub(super) type LoopMomentumBases = Vec<(DiagramSelectionInput, Vec<NonNegativeInt>)>;

impl PyNumeratorOptions {
    /// Resolve a build stage's `options=` argument and its inline keyword fields.
    ///
    /// Inline fields construct `NumeratorOptions(...)` with the same defaults. Supplying
    /// `options=` alongside any non-`None` inline field (including `filter_zero_color=False`)
    /// raises TypeError instead of letting either silently override the other; omitted or `None`
    /// inline fields do not conflict.
    pub(super) fn resolve(
        options: Option<&Self>,
        prefactor: Option<PythonExpression>,
        projector: Option<PythonExpression>,
        naming: Option<NamingInput>,
        filter_zero_color: Option<bool>,
        loop_momentum_bases: Option<LoopMomentumBases>,
    ) -> PyResult<NumeratorOptions> {
        let inline = prefactor.is_some()
            || projector.is_some()
            || naming.is_some()
            || filter_zero_color.is_some()
            || loop_momentum_bases.is_some();
        match options {
            Some(_) if inline => Err(PyTypeError::new_err(
                "pass numerator options either as options=NumeratorOptions(...) or as keyword \
                 fields, not both",
            )),
            Some(options) => Ok(options.inner.clone()),
            None => Self::new(
                prefactor,
                projector,
                naming,
                filter_zero_color.unwrap_or_default(),
                loop_momentum_bases,
            )
            .map(|options| options.inner),
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyNumeratorOptions {
    /// Set numerator, naming, color filtering, and loop-momentum-basis demands.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> factor = S("factor")
    /// >>> options = hep.diagram.NumeratorOptions(prefactor=factor)
    /// >>> assert options.prefactor == factor
    /// >>> assert repr(hep.diagram.NumeratorOptions(naming="D").naming) == repr(hep.diagram.Naming.named("D"))
    ///
    /// Parameters
    /// ----------
    /// prefactor : Expression | None
    ///     Global numerator prefactor; None uses one.
    /// projector : Expression | None
    ///     Optional numerator projector.
    /// naming : Naming | str | None
    ///     Explicit graph naming policy; a string is the prefix of Naming.named(prefix), and
    ///     None requests no names.
    /// filter_zero_color : bool
    ///     Remove diagrams whose constructed color numerator vanishes.
    /// loop_momentum_bases : sequence[tuple[FeynmanDiagram | str, sequence[int]]] | None
    ///     Loop-momentum edge indices keyed by a diagram, stable ID string, or explicit name.
    #[new]
    #[pyo3(signature = (*, prefactor=None, projector=None, naming=None, filter_zero_color=false, loop_momentum_bases=None))]
    fn new(
        prefactor: Option<PythonExpression>,
        projector: Option<PythonExpression>,
        naming: Option<NamingInput>,
        filter_zero_color: bool,
        loop_momentum_bases: Option<LoopMomentumBases>,
    ) -> PyResult<Self> {
        let mut inner = NumeratorOptions::default();
        if let Some(prefactor) = prefactor {
            inner.prefactor = prefactor.expr;
        }
        inner.projector = projector.map(|value| value.expr);
        inner.naming = naming.map(Into::into).unwrap_or_default();
        inner.filter_zero_color = filter_zero_color;
        for (diagram, edges) in loop_momentum_bases.unwrap_or_default() {
            let (mut ids, mut names) = (Vec::new(), Vec::new());
            diagram.split(&mut ids, &mut names)?;
            let edges = edges
                .into_iter()
                .map(|edge| EdgeId(edge.0))
                .collect::<Vec<_>>();
            inner = if let Some(id) = ids.into_iter().next() {
                inner.with_loop_momentum_basis(id, edges)
            } else {
                inner.with_named_loop_momentum_basis(names.pop().expect("one selector"), edges)
            };
        }
        Ok(Self { inner })
    }

    /// Global numerator prefactor; None uses one.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.NumeratorOptions().prefactor == 1
    #[getter]
    fn prefactor(&self) -> PythonExpression {
        PythonExpression {
            expr: self.inner.prefactor.clone(),
        }
    }

    /// Optional numerator projector.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.NumeratorOptions().projector is None
    #[getter]
    fn projector(&self) -> Option<PythonExpression> {
        self.inner
            .projector
            .clone()
            .map(|expr| PythonExpression { expr })
    }

    /// Explicit graph naming policy; None requests no names.
    ///
    /// Examples
    /// --------
    /// >>> assert repr(hep.diagram.NumeratorOptions().naming) == "Naming.none()"
    #[getter]
    fn naming(&self) -> PyNaming {
        PyNaming {
            inner: self.inner.naming.clone(),
        }
    }

    /// Remove diagrams whose constructed color numerator vanishes.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.NumeratorOptions(filter_zero_color=True).filter_zero_color
    #[getter]
    fn filter_zero_color(&self) -> bool {
        self.inner.filter_zero_color
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "NumeratorOptions" in repr(hep.diagram.NumeratorOptions())
    fn __repr__(&self) -> String {
        format!("NumeratorOptions({:?})", self.inner)
    }
}

/// Selection after numerator construction. None leaves selection unrestricted; an explicit empty selection keeps no diagrams. Mixed stable-ID and name selectors form a union.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> selection = hep.diagram.Selection(select=[])
/// >>> assert "Selection" in repr(selection)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Selection",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PySelection {
    pub(super) inner: Selection,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PySelection {
    /// Specify diagram inclusion, vetoes, and optional forced cuts.
    ///
    /// Examples
    /// --------
    /// >>> selection = hep.diagram.Selection(select=["sample_0"], veto=["sample_1"])
    /// >>> assert "sample_0" in repr(selection)
    ///
    /// Parameters
    /// ----------
    /// select : sequence[FeynmanDiagram | str] | None
    ///     Diagrams, stable IDs, or explicit names to retain; None retains all and [] retains none.
    /// veto : sequence[FeynmanDiagram | str] | None
    ///     Diagrams, stable IDs, or names to exclude.
    /// forced_cuts : sequence[sequence[int]] | None
    ///     Accepted cuts represented by edge indices.
    #[new]
    #[pyo3(signature = (*, select=None, veto=None, forced_cuts=None))]
    fn new(
        select: Option<Vec<DiagramSelectionInput>>,
        veto: Option<Vec<DiagramSelectionInput>>,
        forced_cuts: Option<Vec<Vec<usize>>>,
    ) -> PyResult<Self> {
        let mut inner = Selection::default();
        if let Some(diagrams) = select {
            let (mut ids, mut names) = (Vec::new(), Vec::new());
            for diagram in diagrams {
                diagram.split(&mut ids, &mut names)?;
            }
            // Preserve None versus an explicit empty selection and the native ID/name union.
            if !ids.is_empty() || names.is_empty() {
                inner = inner.select_ids(ids);
            }
            if !names.is_empty() {
                inner = inner.select_names(names);
            }
        }
        if let Some(diagrams) = veto {
            let (mut ids, mut names) = (Vec::new(), Vec::new());
            for diagram in diagrams {
                diagram.split(&mut ids, &mut names)?;
            }
            inner = inner.veto_ids(ids).veto_names(names);
        }
        if let Some(cuts) = forced_cuts {
            inner = inner.with_forced_cuts(cuts.into_iter().map(|cut| cut.into_iter().map(EdgeId)));
        }
        Ok(Self { inner })
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "Selection" in repr(hep.diagram.Selection())
    fn __repr__(&self) -> String {
        format!("Selection({:?})", self.inner)
    }
}

/// Compare completed numerators exactly, up to a sign, or up to a scalar.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> grouping = hep.diagram.Grouping("up_to_sign", number_of_numerical_samples=7)
/// >>> assert "UpToSign" in repr(grouping)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "Grouping",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyGrouping {
    pub(super) inner: Grouping,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyGrouping {
    /// Select the numerator equivalence relation and comparison settings.
    ///
    /// Examples
    /// --------
    /// >>> assert "Identical" in repr(hep.diagram.Grouping("identical"))
    ///
    /// Parameters
    /// ----------
    /// mode : str
    ///     One of none, identical, up_to_sign, or up_to_scalar.
    /// numerical_sample_seed : int
    ///     Seed for deterministic numerical comparison samples.
    /// number_of_numerical_samples : int
    ///     Number of comparison samples. up_to_scalar needs at least two, since one sample
    ///     makes any two nonzero numerators look proportional; identical and up_to_sign
    ///     accept one with a warning.
    /// differentiate_particle_masses_only : bool
    ///     Distinguish particle masses while sharing other substitutions.
    /// fully_numerical_substitution : bool
    ///     Substitute all supported numerator variables numerically.
    /// check_canonical_numerator : bool
    ///     Also compare canonicalized numerators; pairs they do not match are still compared
    ///     at the numerical samples.
    /// symmetric_polarizations : bool
    ///     Use symmetric external polarization treatment during comparison.
    /// identify_equal_denominators : bool
    ///     Let lines of uncut diagrams with equal propagator denominators share a class
    ///     whatever their species. Turn it off when line weights depend on more than the
    ///     denominator, as in a thermal medium.
    #[new]
    #[pyo3(signature = (mode="none", *, numerical_sample_seed=3, number_of_numerical_samples=5, differentiate_particle_masses_only=true, fully_numerical_substitution=false, check_canonical_numerator=false, symmetric_polarizations=false, identify_equal_denominators=true))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        mode: &str,
        numerical_sample_seed: u16,
        number_of_numerical_samples: usize,
        differentiate_particle_masses_only: bool,
        fully_numerical_substitution: bool,
        check_canonical_numerator: bool,
        symmetric_polarizations: bool,
        identify_equal_denominators: bool,
    ) -> PyResult<Self> {
        let options = GraphGroupingOptions {
            numerical_sample_seed,
            number_of_numerical_samples,
            differentiate_particle_masses_only,
            fully_numerical_substitution,
            check_canonical_numerator,
            symmetric_polarizations,
            identify_equal_denominators,
        };
        let inner = match mode {
            "none" => Grouping::None,
            "identical" => Grouping::Identical(options),
            "up_to_sign" => Grouping::UpToSign(options),
            "up_to_scalar" => Grouping::UpToScalar(options),
            _ => {
                return Err(PyValueError::new_err(
                    "grouping mode must be 'none', 'identical', 'up_to_sign', or 'up_to_scalar'",
                ));
            }
        };
        Ok(Self { inner })
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "Grouping" in repr(hep.diagram.Grouping())
    fn __repr__(&self) -> String {
        format!("Grouping({:?})", self.inner)
    }
}

/// Lorentz dimension and additional reality assumptions for amplitude construction.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> from symbolica import S
/// >>> mass = S("mass")
/// >>> options = hep.amplitude.AmplitudeOptions(dimension=4, real=[mass])
/// >>> assert options.real == [mass]
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "AmplitudeOptions",
    module = "symbolica.community.hepkit.amplitude",
    frozen,
    from_py_object
)]
#[derive(Clone, Default)]
pub struct PyAmplitudeOptions {
    pub(super) inner: AmplitudeOptions,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyAmplitudeOptions {
    /// Set amplitude dimension and symbols treated as real.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> mass = S("mass")
    /// >>> options = hep.amplitude.AmplitudeOptions(dimension=4, real=[mass])
    /// >>> assert options.real == [mass]
    ///
    /// Parameters
    /// ----------
    /// dimension : int | Expression | None
    ///     Positive integer or symbol used as the Lorentz dimension; None uses the native default.
    /// real : sequence[Expression] | None
    ///     Additional expressions treated as real under conjugation.
    #[new]
    #[pyo3(signature = (*, dimension=None, real=None))]
    fn new(
        dimension: Option<ConvertibleToExpression>,
        real: Option<Vec<PythonExpression>>,
    ) -> PyResult<Self> {
        let mut inner = AmplitudeOptions::default();
        if let Some(dimension) = dimension {
            inner.dimension = dimension
                .to_expression()
                .expr
                .as_view()
                .try_into()
                .map_err(|_| {
                    error::AmplitudeError::new_err(
                        "dimension must be a positive integer or a symbol",
                    )
                })?;
        }
        inner.real = real
            .unwrap_or_default()
            .into_iter()
            .map(|value| value.expr)
            .collect();
        Ok(Self { inner })
    }

    /// Additional expressions treated as real.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica import S
    /// >>> mass = S("mass")
    /// >>> assert hep.amplitude.AmplitudeOptions(real=[mass]).real == [mass]
    #[getter]
    fn real(&self) -> Vec<PythonExpression> {
        self.inner
            .real
            .iter()
            .cloned()
            .map(|expr| PythonExpression { expr })
            .collect()
    }

    /// Return a compact representation of the configured options.
    ///
    /// Examples
    /// --------
    /// >>> assert "AmplitudeOptions" in repr(hep.amplitude.AmplitudeOptions())
    fn __repr__(&self) -> String {
        format!("AmplitudeOptions({:?})", self.inner)
    }
}

pub(super) fn register(_py: Python<'_>, module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyClasses>()?;
    module.add_class::<PyBridges>()?;
    module.add_class::<PyRange>()?;
    module.add_class::<PyLoops>()?;
    module.add_class::<PyOrders>()?;
    module.add_class::<PyRestrict>()?;
    module.add_class::<PyVeto>()?;
    module.add_class::<PyTopologyRules>()?;
    module.add_class::<PyCutAmplitude>()?;
    module.add_class::<PyCuts>()?;
    module.add_class::<PySymmetrize>()?;
    module.add_class::<PyNaming>()?;
    module.add_class::<PyNumeratorOptions>()?;
    module.add_class::<PySelection>()?;
    module.add_class::<PyGrouping>()?;
    Ok(())
}
