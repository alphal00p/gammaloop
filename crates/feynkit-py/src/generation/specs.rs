//! Native-backed specifications for each explicit generation stage.

use spenso_macros::track_usage;
use std::collections::BTreeMap;
use std::convert::Infallible;
use std::ops::RangeInclusive;

use feynkit_amplitude::AmplitudeOptions;
use feynkit_generator::{
    Bridges, CutAmplitude, Cuts, GraphGroupingOptions, Grouping, Loops, Naming, NumeratorOptions,
    Orders, Range, Restrict, Selection, Symmetrize, TopologyRules, Veto,
};
use feynkit_graph::EdgeId;
use linnet_py::{PyBridges, PyClasses};
use linnet_render_py::PyErrExt;
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::Bound;
use pyo3::prelude::PyAny;
use pyo3::prelude::PyAnyMethods;
use pyo3::prelude::PyModuleMethods;
use pyo3::prelude::PyResult;
use pyo3::prelude::Python;
use pyo3::prelude::pyclass;
use pyo3::prelude::pymethods;
use pyo3::types::{
    PyBool, PyBoolMethods, PyDict, PyDictMethods, PyInt, PyModule, PyString, PyTypeMethods,
};
use pyo3::{Borrowed, FromPyObject, IntoPyObject, PyErr};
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

/// Render the stub annotation `typing.Literal['a', 'b', ...]` of a string-choice input.
#[cfg(feature = "python-stubs")]
fn string_literal(choices: &[&str]) -> TypeInfo {
    let quoted = choices
        .iter()
        .map(|choice| format!("'{choice}'"))
        .collect::<Vec<_>>()
        .join(", ");
    TypeInfo::with_module(&format!("typing.Literal[{quoted}]"), "typing".into())
}

/// The string choice of a shorthand input, or None when `value` is not a Python `str`.
fn string_choice(value: &Bound<'_, PyAny>) -> PyResult<Option<String>> {
    if value.is_instance_of::<PyString>() {
        value.extract().map(Some)
    } else {
        Ok(None)
    }
}

/// The veto shorthands, in the order the stubs list them.
#[cfg(feature = "python-stubs")]
const VETO_CHOICES: [&str; 4] = ["all", "massless", "massive", "none"];

/// Veto input: a `Veto`, or `"all"`, `"massless"`, `"massive"` or `"none"` for `Veto.all()`,
/// `Veto.massless()`, `Veto.massive()` or `Veto()`. Booleans are rejected because they do not
/// say which mass categories to veto.
pub(super) struct VetoInput(Veto);

impl VetoInput {
    /// The ``"all"`` veto, the default of the request veto refinements.
    pub(super) fn all() -> Self {
        Self(Veto::all())
    }
}

/// The veto as its named choice, which every combination of mass classes has.
impl<'py> IntoPyObject<'py> for VetoInput {
    type Target = PyString;
    type Output = Bound<'py, PyString>;
    type Error = Infallible;

    fn into_pyobject(self, py: Python<'py>) -> Result<Self::Output, Self::Error> {
        let choice = match (self.0.massive, self.0.massless) {
            (true, true) => "all",
            (false, true) => "massless",
            (true, false) => "massive",
            (false, false) => "none",
        };
        Ok(PyString::new(py, choice))
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for VetoInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if let Ok(veto) = value.cast::<PyVeto>() {
            return Ok(Self(veto.get().inner));
        }
        if value.is_instance_of::<PyBool>() {
            return Err(PyTypeError::new_err(
                "expected Veto or 'all' | 'massless' | 'massive' | 'none', not bool (bool is \
                 ambiguous for veto fields)",
            ));
        }
        let Some(choice) = string_choice(&value)? else {
            return Err(PyTypeError::new_err(format!(
                "expected Veto or 'all' | 'massless' | 'massive' | 'none', not {}",
                value.get_type().name()?
            )));
        };
        match choice.as_str() {
            "all" => Ok(Self(Veto::all())),
            "massless" => Ok(Self(Veto::massless())),
            "massive" => Ok(Self(Veto::massive())),
            "none" => Ok(Self(Veto::default())),
            _ => Err(PyValueError::new_err(format!(
                "unknown veto '{choice}'; expected 'all', 'massless', 'massive' or 'none'"
            ))),
        }
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for VetoInput {
    fn type_input() -> TypeInfo {
        PyVeto::type_input() | string_literal(&VETO_CHOICES)
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

/// The bridge-policy shorthands, in the order the stubs list them.
#[cfg(feature = "python-stubs")]
const BRIDGES_CHOICES: [&str; 3] = ["any", "one_pi", "one_pi_in_loops"];

/// Bridge-policy input: a `Bridges`; `"any"`, `"one_pi"` or `"one_pi_in_loops"` for
/// `Bridges.any()`, `Bridges.one_pi()` or `Bridges.one_pi_in_loops()`; or a non-negative count
/// `n` for `Bridges.at_most(n)`. Booleans are rejected rather than read as counts.
pub(super) struct BridgesInput(Bridges);

impl<'a, 'py> FromPyObject<'a, 'py> for BridgesInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if let Ok(bridges) = value.cast::<PyBridges>() {
            return Ok(Self(bridges.get().clone().into()));
        }
        if value.is_instance_of::<PyBool>() {
            return Err(PyTypeError::new_err(
                "expected Bridges, 'any' | 'one_pi' | 'one_pi_in_loops' or a non-negative int, \
                 not bool",
            ));
        }
        if let Some(choice) = string_choice(&value)? {
            return match choice.as_str() {
                "any" => Ok(Self(Bridges::Any)),
                "one_pi" => Ok(Self(Bridges::OnePI)),
                "one_pi_in_loops" => Ok(Self(Bridges::OnePIInLoops)),
                _ => Err(PyValueError::new_err(format!(
                    "unknown bridge policy '{choice}'; expected 'any', 'one_pi', \
                     'one_pi_in_loops' or a non-negative int"
                ))),
            };
        }
        if value.is_instance_of::<PyInt>() {
            // A negative count keeps the OverflowError of the other count inputs.
            return value.extract().map(|count| Self(Bridges::AtMost(count)));
        }
        Err(PyTypeError::new_err(format!(
            "expected Bridges, 'any' | 'one_pi' | 'one_pi_in_loops' or a non-negative int, not {}",
            value.get_type().name()?
        )))
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for BridgesInput {
    fn type_input() -> TypeInfo {
        PyBridges::type_input() | string_literal(&BRIDGES_CHOICES) | usize::type_input()
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

/// One-particle-irreducibility shorthand: `True` for `Bridges.one_pi()`, `"loops"` for
/// `Bridges.one_pi_in_loops()`, and `False` for no 1PI requirement, which keeps the bridge
/// policy of the starting rules.
pub(super) struct OnePiInput(Option<Bridges>);

impl OnePiInput {
    /// The ``True`` choice, the default of ``AmplitudeRequest.one_pi()``.
    pub(super) fn one_pi() -> Self {
        Self(Some(Bridges::OnePI))
    }
}

/// The choice as written: True, ``"loops"`` or False.
impl<'py> IntoPyObject<'py> for OnePiInput {
    type Target = PyAny;
    type Output = Bound<'py, PyAny>;
    type Error = Infallible;

    fn into_pyobject(self, py: Python<'py>) -> Result<Self::Output, Self::Error> {
        Ok(match self.0 {
            Some(Bridges::OnePI) => PyBool::new(py, true).to_owned().into_any(),
            Some(Bridges::OnePIInLoops) => PyString::new(py, "loops").into_any(),
            _ => PyBool::new(py, false).to_owned().into_any(),
        })
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for OnePiInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if let Ok(flag) = value.cast::<PyBool>() {
            return Ok(Self(flag.is_true().then_some(Bridges::OnePI)));
        }
        match string_choice(&value)? {
            Some(choice) if choice == "loops" => Ok(Self(Some(Bridges::OnePIInLoops))),
            Some(choice) => Err(PyValueError::new_err(format!(
                "unknown one_pi value '{choice}'; expected True, False or 'loops'"
            ))),
            None => Err(PyTypeError::new_err(format!(
                "one_pi must be True, False or 'loops', not {}",
                value.get_type().name()?
            ))),
        }
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for OnePiInput {
    fn type_input() -> TypeInfo {
        bool::type_input() | string_literal(&["loops"])
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

/// QGRAF `options` keywords: one keyword or a sequence of keywords, translated by
/// `TopologyRules::from_qgraf`.
pub(super) struct QgrafOptionsInput(Vec<String>);

impl QgrafOptionsInput {
    /// Translate the keywords, raising ValueError for keywords without a topology rule.
    fn rules(&self) -> PyResult<TopologyRules> {
        self.apply(TopologyRules::default())
    }

    /// Apply the keywords to `rules`, keeping the fields they do not set; raise ValueError for
    /// keywords without a topology rule.
    pub(super) fn apply(&self, rules: TopologyRules) -> PyResult<TopologyRules> {
        rules
            .with_qgraf(self.0.iter().map(String::as_str))
            .map_err(|error| PyValueError::new_err(error.to_string()).with_rust_cause(&error))
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for QgrafOptionsInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if let Some(option) = string_choice(&value)? {
            return Ok(Self(vec![option]));
        }
        let items = value.extract::<Vec<Bound<'py, PyAny>>>().map_err(|_| {
            PyTypeError::new_err("qgraf must be a QGRAF option string or a sequence of them")
        })?;
        items
            .iter()
            .map(|item| match string_choice(item)? {
                Some(option) => Ok(option),
                None => Err(PyTypeError::new_err(format!(
                    "QGRAF options must be strings, not {}",
                    item.get_type().name()?
                ))),
            })
            .collect::<PyResult<_>>()
            .map(Self)
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for QgrafOptionsInput {
    fn type_input() -> TypeInfo {
        let option = string_literal(&TopologyRules::QGRAF_OPTIONS);
        let sequence = TypeInfo::with_module(
            &format!("typing.Sequence[{}]", option.name),
            "typing".into(),
        );
        option | sequence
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

    /// Show the allowed range of counts.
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

    /// Show the loop order and whether it counts total or forward-graph loops.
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

// The constructor sections of `Orders`, shared by its class docstring, which `help()` shows,
// and by its `__new__` docstring; see `ConstructorDoc`.
macro_rules! orders_constructor_doc {
    () => {
        r#"Parameters
----------
plain : Mapping[str, Range | int | tuple[int, int | None]] | None
    Bounds on coupling powers of each amplitude or generated diagram. An int is an
    exact power and a pair matches Range.between, or Range.at_least for a None maximum.
squared : Mapping[str, Range | int | tuple[int, int | None]] | None
    Bounds on the summed coupling powers of each interfering pair of an amplitude
    and a conjugate amplitude, that is on the orders of the squared matrix element,
    keyed by coupling-order name. An int is an exact power and a pair an inclusive
    ``(minimum, maximum)`` range, with None for no maximum.
perturbative : Mapping[str, int] | None
    Cross sections only: perturbative powers, keyed by coupling-order name, of the
    unresolved radiation a physical cut may carry beyond the requested final state.
    A cut matches when its extra particles number at most the sum of the powers and
    are all massless particles of vertex rules carrying one of the named orders, so
    ``{"QCD": 1}`` admits one extra gluon or massless quark, as in a real-emission
    correction. Only rules of role ``"tree"`` count."#
    };
}

macro_rules! orders_class_doc {
    () => {
        concat!(
            r#"Immutable coupling-order constraints. Plain and squared bounds intersect; contradictory intervals remain empty.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> orders = hep.diagram.Orders().min("QED", 3).max("QED", 2)
>>> assert orders.is_empty()"#,
            "\n\n",
            orders_constructor_doc!()
        )
    };
}

macro_rules! orders_new_doc {
    () => {
        concat!(
            r#"Construct coupling-order bounds for diagram generation and resolved interference.

Examples
--------
>>> orders = hep.diagram.Orders(plain={"QED": hep.diagram.Range.exact(2), "QCD": (0, 2)})
>>> assert not orders.is_empty()
>>> assert repr(hep.diagram.Orders(plain={"QED": 2})) == repr(hep.diagram.Orders().exact("QED", 2))"#,
            "\n\n",
            orders_constructor_doc!()
        )
    };
}

#[doc = orders_class_doc!()]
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
    #[doc = orders_new_doc!()]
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
    /// >>> request = model.process([21, 21], [21, 21]).cross_section_request(loops=1, orders=orders)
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

    /// Show the coupling-order constraints.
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

// The constructor sections of `Restrict`, shared by its class docstring, which `help()` shows,
// and by its `__new__` docstring; see `ConstructorDoc`.
macro_rules! restrict_constructor_doc {
    () => {
        r#"Parameters
----------
only_particles : sequence[Particle | ParticleSelector | str | int] | None
    The only particle species the diagrams may contain, given as particles, selectors,
    names or PDG codes; antiparticles are included. Only vertex rules whose particles
    all belong to this set are used, so the external particles must be listed too. An
    empty list allows no particle. None, the default, allows every particle.
exclude_particles : sequence[Particle | ParticleSelector | str | int] | None
    Particle species, with their antiparticles, that no diagram may contain: every
    vertex rule involving one is dropped, and excluding an external particle leaves
    no diagram. None, the default, excludes nothing.
only_vertices : sequence[VertexRule | str] | None
    The only vertex rules the diagrams may use, given as ``VertexRule`` records or
    model rule names. An empty list allows no vertex. None, the default, allows every
    vertex rule.
exclude_vertices : sequence[VertexRule | str] | None
    Vertex rules, given as ``VertexRule`` records or model rule names, that no diagram
    may use. None, the default, excludes nothing."#
    };
}

macro_rules! restrict_class_doc {
    () => {
        concat!(
            r#"Restrict which particles and vertices may appear inside generated diagrams.

Create a restriction such as ``hep.diagram.Restrict(exclude_particles=["H"])`` and pass
it as ``restrict=`` to a ``Process`` generation method such as
``Process.generate_diagrams`` or ``Process.amplitude_request``. Those methods also accept
``only_particles=``, ``exclude_particles=``, ``only_vertices=`` and ``exclude_vertices=``
directly, so a ``Restrict`` object is mainly useful for reusing one restriction across
several requests; requests can be narrowed further with ``restrict()`` or
``exclude_particles()``. Names are checked against the request's model. The ``only_*``
and ``exclude_*`` methods return extended restrictions: several allow lists intersect,
exclusions accumulate, and an explicit empty allow list selects nothing.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> model = hep.Model.standard_model()
>>> restriction = hep.diagram.Restrict(only_particles=[11, 22])
>>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0, restrict=restriction)
>>> direct = model.process([11, -11], [22, 22]).amplitude_request(loops=0, only_particles=[11, 22])
>>> assert repr(direct.restrict()) == repr(request.restrict())"#,
            "\n\n",
            restrict_constructor_doc!()
        )
    };
}

macro_rules! restrict_new_doc {
    () => {
        concat!(
            r#"Restrict the particles and vertices allowed inside generated diagrams.

Each keyword adds one restriction; omitted keywords leave particles and vertices
unrestricted, so ``Restrict()`` allows everything.

Examples
--------
>>> restriction = hep.diagram.Restrict(exclude_particles=["Z"], only_vertices=[])
>>> chained = hep.diagram.Restrict().exclude_particles(["Z"]).only_vertices([])
>>> assert repr(restriction) == repr(chained)
>>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0, restrict=hep.diagram.Restrict())"#,
            "\n\n",
            restrict_constructor_doc!()
        )
    };
}

#[doc = restrict_class_doc!()]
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

/// The keyword clauses of `Restrict(...)`, also accepted inline by the `Process` generation
/// methods. None leaves a clause unrestricted.
#[derive(Default)]
pub(super) struct RestrictFields {
    pub(super) only_particles: Option<Vec<SelectorInput>>,
    pub(super) exclude_particles: Option<Vec<SelectorInput>>,
    pub(super) only_vertices: Option<Vec<VertexInput>>,
    pub(super) exclude_vertices: Option<Vec<VertexInput>>,
}

impl RestrictFields {
    fn is_empty(&self) -> bool {
        self.only_particles.is_none()
            && self.exclude_particles.is_none()
            && self.only_vertices.is_none()
            && self.exclude_vertices.is_none()
    }

    fn into_restrict(self) -> Restrict {
        let mut restrict = Restrict::new();
        if let Some(particles) = self.only_particles {
            restrict = restrict.only_particles(particles);
        }
        if let Some(particles) = self.exclude_particles {
            restrict = restrict.exclude_particles(particles);
        }
        if let Some(vertices) = self.only_vertices {
            restrict = restrict.only_vertices(vertices);
        }
        if let Some(vertices) = self.exclude_vertices {
            restrict = restrict.exclude_vertices(vertices);
        }
        restrict
    }
}

impl PyRestrict {
    /// Resolve ``restrict=`` against the inline restriction keywords. None means that neither
    /// was given, so the request keeps its unrestricted default.
    ///
    /// # Errors
    ///
    /// Raises TypeError when ``restrict=`` is combined with any non-None inline clause.
    pub(super) fn resolve(
        restrict: Option<&Self>,
        fields: RestrictFields,
    ) -> PyResult<Option<Restrict>> {
        match restrict {
            Some(_) if !fields.is_empty() => Err(PyTypeError::new_err(
                "pass restrictions either as restrict=Restrict(...) or as keyword clauses, not \
                 both",
            )),
            Some(restrict) => Ok(Some(restrict.inner.clone())),
            None if fields.is_empty() => Ok(None),
            None => Ok(Some(fields.into_restrict())),
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyRestrict {
    #[doc = restrict_new_doc!()]
    #[new]
    #[pyo3(signature = (*, only_particles=None, exclude_particles=None, only_vertices=None, exclude_vertices=None))]
    fn new(
        only_particles: Option<Vec<SelectorInput>>,
        exclude_particles: Option<Vec<SelectorInput>>,
        only_vertices: Option<Vec<VertexInput>>,
        exclude_vertices: Option<Vec<VertexInput>>,
    ) -> Self {
        let fields = RestrictFields {
            only_particles,
            exclude_particles,
            only_vertices,
            exclude_vertices,
        };
        Self {
            inner: fields.into_restrict(),
        }
    }

    /// Narrow the allowed particle species by intersecting with ``particles``. Return a new restriction.
    ///
    /// Examples
    /// --------
    /// >>> restriction = hep.diagram.Restrict().only_particles([11, 22])
    /// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0, restrict=restriction)
    ///
    /// Parameters
    /// ----------
    /// particles : sequence[Particle | ParticleSelector | str | int]
    ///     Particle species, with their antiparticles, that the diagrams may contain. Only
    ///     vertex rules whose particles all belong to the set are used, so the external
    ///     particles must be listed too. They resolve in the request model.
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
    /// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0, restrict=restriction)
    ///
    /// Parameters
    /// ----------
    /// particles : sequence[Particle | ParticleSelector | str | int]
    ///     Particle species, with their antiparticles, that no diagram may contain: every
    ///     vertex rule involving one is dropped, and excluding an external particle leaves
    ///     no diagram. They resolve in the request model.
    fn exclude_particles(&self, particles: Vec<SelectorInput>) -> Self {
        Self {
            inner: self.inner.clone().exclude_particles(particles),
        }
    }

    /// Narrow the allowed vertex rules by intersecting with ``vertices``. Return a new restriction.
    ///
    /// Examples
    /// --------
    /// >>> restriction = hep.diagram.Restrict().only_vertices([])
    /// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0, restrict=restriction)
    ///
    /// Parameters
    /// ----------
    /// vertices : sequence[VertexRule | str]
    ///     Vertex rules, given as records or model rule names, that the diagrams may use.
    ///     They resolve in the request model.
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
    /// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0, restrict=restriction)
    ///
    /// Parameters
    /// ----------
    /// vertices : sequence[VertexRule | str]
    ///     Vertex rules, given as records or model rule names, that no diagram may use.
    ///     They resolve in the request model.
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
    /// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0, restrict=restriction)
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

    /// Show the particle and vertex restrictions.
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

    /// Show which masses are vetoed.
    ///
    /// Examples
    /// --------
    /// >>> assert "Veto" in repr(hep.diagram.Veto())
    fn __repr__(&self) -> String {
        format!("Veto({:?})", self.inner)
    }
}

// The constructor sections of `TopologyRules`, shared by its class docstring, which `help()` shows,
// and by its `__new__` docstring; see `ConstructorDoc`.
macro_rules! topology_rules_constructor_doc {
    () => {
        r#"Parameters
----------
one_pi : bool | 'loops' | None
    Require one-particle-irreducible (1PI) diagrams — diagrams that cannot be
    disconnected by cutting any single internal propagator. Pass ``True`` to require 1PI
    at all loop orders, ``"loops"`` to keep tree diagrams while requiring 1PI from one
    loop onward, or ``False`` for no 1PI restriction. Defaults to ``None`` (no 1PI
    restriction). Cannot be combined with ``bridges``.
bridges : Bridges | 'any' | 'one_pi' | 'one_pi_in_loops' | int | None
    Maximum number of bridges (internal propagators whose removal disconnects the
    diagram; external legs never count). Pass ``"any"`` for no limit, ``"one_pi"`` for
    zero bridges (1PI), ``"one_pi_in_loops"`` for zero bridges from one loop onward, a
    non-negative integer ``n`` for at most ``n`` bridges, or a ``Bridges`` value.
    Defaults to ``None`` (any number of bridges). Cannot be combined with ``one_pi``.
self_loops : bool
    Allow propagators that start and end at the same vertex, one-edge loops such as
    the snail of a quartic vertex. Default True.
zero_flow_edges : bool
    Allow bridges with no external leg beyond them, which carry identically zero
    momentum, such as tadpole stems and the bridges of vacuum diagrams; QGRAF keeps
    them. Default False, which also removes the tadpoles hanging from such bridges.
max_vertices : int | None
    Largest number of internal interaction vertices, None for no bound. Models with
    one- or two-point vertex rules need a bound to keep the search finite, unless the
    maximum of a coupling order limits how often each of these rules occurs.
self_energies : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    Veto of self-energy insertions on external legs, as GammaLoop's
    ``--filter-selfenergies``: loops cut off with exactly one leg by an internal bridge
    and carrying that leg's momentum, by the mass of the leg. ``"massless"`` vetoes
    those on massless legs, ``"massive"`` those on massive legs, ``"all"`` both and
    ``"none"`` neither. None disables it.
leg_insertions : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    Veto of every loop insertion on an external leg, as QGRAF's ``onshell``:
    self-energy insertions and the snails and tadpoles cut off with the leg, by the
    mass of the leg. ``"massless"`` vetoes those on massless legs, ``"massive"`` those
    on massive legs, ``"all"`` both and ``"none"`` neither. None disables it.
tadpoles : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    Veto of tadpoles, loops without external momentum that hang from the rest of the
    diagram through bridges, by the mass of the lines they hang from (massive if any
    is massive): ``"massless"`` vetoes those on massless lines, ``"massive"`` those
    on massive lines, ``"all"`` both and ``"none"`` neither. None disables it.
snails : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    Veto of snails, loops without external momentum that touch the rest of the
    diagram at a single vertex, such as a self-loop at a quartic vertex, by the mass
    of the lines at that vertex (massive if any is massive): ``"massless"`` vetoes
    those on massless lines, ``"massive"`` those on massive lines, ``"all"`` both
    and ``"none"`` neither. None disables it.
fermion_loops : Range | int | tuple[int, int | None] | None
    Allowed number of closed fermion loops, fermion lines that close on themselves
    and each contribute a factor of -1 and a spinor trace; ghost loops do not count.
    An int is an exact count, a pair an inclusive ``(minimum, maximum)`` range
    matching Range.between (Range.at_least for a None maximum). None is
    unrestricted.
factorized_loops : Range | int | tuple[int, int | None] | None
    Allowed number of factorized loops, the loop blocks (biconnected components
    containing a cycle) through which the momentum of at most one external leg
    flows: vacuum bubbles, snails, tadpoles and self-energy insertions on external
    legs. An int is an exact count, a pair an inclusive ``(minimum, maximum)`` range
    matching Range.between (Range.at_least for a None maximum). None is
    unrestricted.

Raises
------
TypeError
    If one_pi and bridges are both given, or a veto is a bool."#
    };
}

macro_rules! topology_rules_class_doc {
    () => {
        concat!(
            r#"Topology constraints for diagram generation.

``TopologyRules()`` imposes no bridge, loop or insertion vetoes, except
``zero_flow_edges=False``, which drops zero-momentum-flow stems such as tadpole stems
unless enabled. Two presets cover the common cases:

- ``TopologyRules.one_pi()`` keeps only one-particle irreducible (1PI) diagrams: no
  internal propagator may disconnect the diagram when cut. External legs never count, so
  self-energy insertions on external legs and tadpoles hanging off a propagator are
  removed as well.
- ``TopologyRules.amputated()`` keeps one-particle reducible diagrams but vetoes
  self-energy insertions on external legs, tadpoles and snails, as GammaLoop's
  ``--filter-selfenergies --filter-tadpoles --filter-snails`` do.

Strict 1PI also removes tree-level exchanges. For amplitude loop ranges that include tree
level, pass ``one_pi="loops"`` (``Bridges.one_pi_in_loops()``) instead. Forward
cross-section graphs for a two-particle final state already contain a loop at tree level,
so any 1PI restriction can remove their physical s-channel bridges; keep
``hep.diagram.Bridges.any()`` (the default) or an explicit ``Bridges.at_most(...)`` for
cross sections.

Strings abbreviate the common field values. ``bridges`` accepts ``"any"``, ``"one_pi"``
and ``"one_pi_in_loops"``, or a count ``n`` for ``Bridges.at_most(n)``. The
``self_energies``, ``leg_insertions``, ``tadpoles`` and ``snails`` vetoes accept
``"all"``, ``"massless"``, ``"massive"`` and ``"none"`` for ``Veto.all()``,
``Veto.massless()``, ``Veto.massive()`` and ``Veto()``; a bool does not say which masses
to veto and is rejected.

Two vetoes remove insertions on external legs: an internal propagator that cuts off one
external leg together with a loop. ``self_energies`` follows GammaLoop's
``--filter-selfenergies`` and vetoes only the insertions whose loop carries the leg
momentum. ``leg_insertions`` follows QGRAF's ``onshell`` and vetoes every such
insertion, including snails and tadpoles cut off with the leg; a snail at a vertex
holding two legs, or a tadpole on a propagator between legs, is not one.

Both keep a counterterm with two legs on an external leg, because it has no loop; the
propagator next to it carries the momentum of the leg, so it diverges on shell if the
masses agree. To leave out such a rule, name it in ``exclude_vertices``, which removes
it from internal lines as well, or drop only these diagrams with a ``select`` hook.

``TopologyRules.qgraf(...)`` translates QGRAF ``options`` keywords:

- ``"onepi"``: ``bridges=Bridges.one_pi()``.
- ``"onshell"``: ``leg_insertions=Veto.all()``, no insertions on external legs.
- ``"notadpole"``: ``tadpoles=Veto.all()``.
- ``"nosnail"``: ``snails=Veto.all()`` and ``tadpoles=Veto.all()``, since QGRAF counts
  a tadpole as a snail at the end of its stem.

QGRAF keeps the zero-momentum stems of tadpoles, so compare its counts with
``zero_flow_edges=True``. In one-point functions the external momentum flows through
every propagator, so FeynKit finds no tadpoles there and classifies snails differently
from QGRAF; ``"onshell"`` and ``"onepi"`` still agree.

Other QGRAF options raise ValueError naming an alternative. In particular ``"nosigma"``
also vetoes self-energy insertions on internal propagators, which no veto covers;
express it with a custom ``prune_skeletons``, ``prune_dressings`` or ``select`` hook.
QGRAF's ``"floop"`` vetoes fermion loops with an odd number of vertices (Furry's
theorem), which a bound on the total ``fermion_loops`` cannot express; use a custom
``prune_dressings`` or ``select`` hook, or ``fermion_loops=0`` to forbid every fermion
loop.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> process = hep.Model.phi4().process(["phi", "phi"], ["phi", "phi"])
>>> one_loop = process.amplitude_request(loops=1, topology=hep.diagram.TopologyRules.one_pi())
>>> mixed = hep.diagram.TopologyRules(one_pi="loops")
>>> assert repr(mixed.bridges) == repr(hep.diagram.Bridges.one_pi_in_loops())
>>> rules = hep.diagram.TopologyRules(self_loops=False, tadpoles="all")
>>> assert not rules.self_loops and rules.tadpoles.enabled()
>>> qgraf = hep.diagram.TopologyRules.qgraf(["onshell", "nosnail"])
>>> assert repr(qgraf) == repr(hep.diagram.TopologyRules(leg_insertions="all", tadpoles="all", snails="all"))
>>> legs = hep.Model.phi4().process(["phi"], ["phi"] * 3)
>>> assert len(legs.generate_diagrams(loops=1, numerators=False)) == 7
>>> assert len(legs.generate_diagrams(loops=1, qgraf="onshell", numerators=False)) == 3"#,
            "\n\n",
            topology_rules_constructor_doc!()
        )
    };
}

macro_rules! topology_rules_new_doc {
    () => {
        concat!(
            r#"Set independent topology constraints for diagram generation.

Examples
--------
>>> rules = hep.diagram.TopologyRules(max_vertices=4, fermion_loops=0, factorized_loops=(0, 1))
>>> assert rules.max_vertices == 4 and 1 not in rules.fermion_loops
>>> assert 1 in rules.factorized_loops and 2 not in rules.factorized_loops
>>> strict = hep.diagram.TopologyRules(one_pi=True, snails="massless")
>>> assert repr(strict) == repr(hep.diagram.TopologyRules.one_pi(snails=hep.diagram.Veto.massless()))"#,
            "\n\n",
            topology_rules_constructor_doc!()
        )
    };
}

#[doc = topology_rules_class_doc!()]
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

/// The keyword fields shared by the `TopologyRules` constructors and the inline topology
/// keywords of the `Process` generation methods. None keeps the field of the starting rules.
#[derive(Default)]
pub(super) struct TopologyFields {
    pub(super) one_pi: Option<OnePiInput>,
    pub(super) bridges: Option<BridgesInput>,
    pub(super) self_loops: Option<bool>,
    pub(super) zero_flow_edges: Option<bool>,
    pub(super) max_vertices: Option<NonNegativeInt>,
    pub(super) self_energies: Option<VetoInput>,
    pub(super) leg_insertions: Option<VetoInput>,
    pub(super) tadpoles: Option<VetoInput>,
    pub(super) snails: Option<VetoInput>,
    pub(super) fermion_loops: Option<RangeInput>,
    pub(super) factorized_loops: Option<RangeInput>,
}

impl TopologyFields {
    fn is_empty(&self) -> bool {
        self.one_pi.is_none()
            && self.bridges.is_none()
            && self.self_loops.is_none()
            && self.zero_flow_edges.is_none()
            && self.max_vertices.is_none()
            && self.self_energies.is_none()
            && self.leg_insertions.is_none()
            && self.tadpoles.is_none()
            && self.snails.is_none()
            && self.fermion_loops.is_none()
            && self.factorized_loops.is_none()
    }

    /// Override the fields of `rules` that are set here.
    ///
    /// # Errors
    ///
    /// Raises TypeError when `one_pi` and `bridges` both choose the bridge policy.
    pub(super) fn apply(self, mut rules: TopologyRules) -> PyResult<TopologyRules> {
        let bridges = match (self.one_pi, self.bridges) {
            (Some(_), Some(_)) => {
                return Err(PyTypeError::new_err(
                    "pass the bridge policy either as one_pi= or as bridges=, not both",
                ));
            }
            (Some(one_pi), None) => one_pi.0,
            (None, bridges) => bridges.map(|bridges| bridges.0),
        };
        if let Some(bridges) = bridges {
            rules.bridges = bridges;
        }
        if let Some(self_loops) = self.self_loops {
            rules.self_loops = self_loops;
        }
        if let Some(zero_flow_edges) = self.zero_flow_edges {
            rules.zero_flow_edges = zero_flow_edges;
        }
        if let Some(NonNegativeInt(limit)) = self.max_vertices {
            rules.max_vertices = Some(limit);
        }
        for (field, veto) in [
            (&mut rules.self_energies, self.self_energies),
            (&mut rules.leg_insertions, self.leg_insertions),
            (&mut rules.tadpoles, self.tadpoles),
            (&mut rules.snails, self.snails),
        ] {
            if let Some(veto) = veto {
                *field = veto.0;
            }
        }
        for (field, range) in [
            (&mut rules.fermion_loops, self.fermion_loops),
            (&mut rules.factorized_loops, self.factorized_loops),
        ] {
            if let Some(range) = range {
                *field = range.into();
            }
        }
        Ok(rules)
    }
}

/// The inline topology keywords of the `Process` generation methods: an optional starting
/// preset, `amputated=True` or `qgraf=...`, and field overrides applied on top of it.
#[derive(Default)]
pub(super) struct InlineTopology {
    pub(super) amputated: Option<bool>,
    pub(super) qgraf: Option<QgrafOptionsInput>,
    pub(super) fields: TopologyFields,
}

impl PyTopologyRules {
    /// Resolve ``topology=`` against the inline topology keywords. None means that neither was
    /// given, so the request keeps its unrestricted default.
    ///
    /// Inline keywords start from ``TopologyRules.qgraf(qgraf)``, from
    /// ``TopologyRules.amputated()`` for ``amputated=True``, or from ``TopologyRules()``, and
    /// then apply the field overrides.
    ///
    /// # Errors
    ///
    /// Raises TypeError when ``topology=`` is combined with any non-None inline keyword, when
    /// ``qgraf=`` is combined with ``amputated=``, ``one_pi=`` or ``bridges=``, or when
    /// ``one_pi=`` is combined with ``bridges=``. Raises ValueError for unsupported QGRAF
    /// options.
    pub(super) fn resolve(
        topology: Option<&Self>,
        inline: InlineTopology,
    ) -> PyResult<Option<TopologyRules>> {
        let InlineTopology {
            amputated,
            qgraf,
            fields,
        } = inline;
        let has_inline = amputated.is_some() || qgraf.is_some() || !fields.is_empty();
        match topology {
            Some(_) if has_inline => {
                return Err(PyTypeError::new_err(
                    "pass topology rules either as topology=TopologyRules(...) or as keyword \
                     fields, not both",
                ));
            }
            Some(topology) => return Ok(Some(topology.inner.clone())),
            None if !has_inline => return Ok(None),
            None => {}
        }
        let base = match qgraf {
            Some(_)
                if amputated.is_some() || fields.one_pi.is_some() || fields.bridges.is_some() =>
            {
                return Err(PyTypeError::new_err(
                    "qgraf= is a complete preset; combine it with field overrides such as \
                     snails= or self_loops=, not with amputated=, one_pi= or bridges=",
                ));
            }
            Some(qgraf) => qgraf.rules()?,
            None if amputated == Some(true) => TopologyRules::amputated(),
            None => TopologyRules::default(),
        };
        fields.apply(base).map(Some)
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyTopologyRules {
    #[doc = topology_rules_new_doc!()]
    #[new]
    #[pyo3(signature = (*, one_pi=None, bridges=None, self_loops=true, zero_flow_edges=false, max_vertices=None, self_energies=None, leg_insertions=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python exposes the independent topology fields as keyword-only arguments"
    )]
    fn new(
        one_pi: Option<OnePiInput>,
        bridges: Option<BridgesInput>,
        self_loops: bool,
        zero_flow_edges: bool,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<VetoInput>,
        leg_insertions: Option<VetoInput>,
        tadpoles: Option<VetoInput>,
        snails: Option<VetoInput>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
    ) -> PyResult<Self> {
        let fields = TopologyFields {
            one_pi,
            bridges,
            self_loops: Some(self_loops),
            zero_flow_edges: Some(zero_flow_edges),
            max_vertices,
            self_energies,
            leg_insertions,
            tadpoles,
            snails,
            fermion_loops,
            factorized_loops,
        };
        let inner = fields.apply(TopologyRules::default())?;
        Ok(Self { inner })
    }

    /// Topology rules for amputated Green's functions.
    ///
    /// Removes self-energy insertions on external legs, tadpoles and snails on both massive
    /// and massless lines, while keeping one-particle-reducible diagrams such as tree-level
    /// exchanges, as GammaLoop's ``--filter-selfenergies --filter-tadpoles --filter-snails``
    /// do. Every other rule has the same default as in ``TopologyRules()``; use
    /// ``TopologyRules.one_pi()`` for one-particle-irreducible (1PI) diagrams instead.
    ///
    /// The keywords match the constructor. Here self_energies, tadpoles and snails default
    /// to ``"all"``; pass another value, such as ``"none"`` or ``"massless"``, to relax one
    /// of them. ``leg_insertions``, QGRAF's ``onshell``, stays off unless given.
    ///
    /// Examples
    /// --------
    /// >>> rules = hep.diagram.TopologyRules.amputated(snails="massless")
    /// >>> assert rules.self_energies.enabled() and rules.tadpoles.enabled()
    /// >>> assert repr(rules.snails) == repr(hep.diagram.Veto.massless())
    /// >>> assert not hep.diagram.TopologyRules.amputated(tadpoles="none").tadpoles.enabled()
    ///
    /// Parameters
    /// ----------
    /// bridges : Bridges | 'any' | 'one_pi' | 'one_pi_in_loops' | int | None
    ///     One-particle irreducibility (1PI) policy, such as ``Bridges.one_pi()`` or its
    ///     string name; an int ``n`` means ``Bridges.at_most(n)``, and None allows any number
    ///     of bridges.
    /// self_loops : bool
    ///     Allow propagators that start and end at the same vertex, one-edge loops such as
    ///     the snail of a quartic vertex.
    /// zero_flow_edges : bool
    ///     Allow bridges with no external leg beyond them, which carry identically zero
    ///     momentum, such as tadpole stems and the bridges of vacuum diagrams; QGRAF keeps
    ///     them.
    /// max_vertices : int | None
    ///     Largest number of internal interaction vertices, None for no bound. Models with
    ///     one- or two-point vertex rules need a bound to keep the search finite, unless the
    ///     maximum of a coupling order limits how often each of these rules occurs.
    /// self_energies : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of self-energy insertions on external legs, cut off with exactly one leg by
    ///     an internal bridge and with a loop carrying that leg's momentum, by the mass of
    ///     the leg: ``"massless"`` vetoes those on massless legs, ``"massive"`` those on
    ///     massive legs, ``"all"`` both and ``"none"`` neither. None, the default, means
    ///     ``"all"``.
    /// leg_insertions : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of every loop insertion on an external leg, as QGRAF's ``onshell``: self-
    ///     energy insertions and the snails and tadpoles cut off with the leg, by the mass
    ///     of the leg: ``"massless"`` vetoes those on massless legs, ``"massive"`` those on
    ///     massive legs, ``"all"`` both and ``"none"`` neither. None disables it.
    /// tadpoles : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of tadpoles, loops without external momentum that hang from the rest of the
    ///     diagram through bridges, by the mass of the lines they hang from (massive if any
    ///     is massive): ``"massless"`` vetoes those on massless lines, ``"massive"`` those
    ///     on massive lines, ``"all"`` both and ``"none"`` neither. None, the default,
    ///     means ``"all"``.
    /// snails : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of snails, loops without external momentum that touch the rest of the
    ///     diagram at a single vertex, such as a self-loop at a quartic vertex, by the mass
    ///     of the lines at that vertex (massive if any is massive): ``"massless"`` vetoes
    ///     those on massless lines, ``"massive"`` those on massive lines, ``"all"`` both
    ///     and ``"none"`` neither. None, the default, means ``"all"``.
    /// fermion_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of closed fermion loops, fermion lines that close on themselves
    ///     and each contribute a factor of -1 and a spinor trace; ghost loops do not count.
    ///     An int is an exact count, a pair an inclusive ``(minimum, maximum)`` range
    ///     matching Range.between (Range.at_least for a None maximum). None is
    ///     unrestricted.
    /// factorized_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of factorized loops, the loop blocks (biconnected components
    ///     containing a cycle) through which the momentum of at most one external leg
    ///     flows: vacuum bubbles, snails, tadpoles and self-energy insertions on external
    ///     legs. An int is an exact count, a pair an inclusive ``(minimum, maximum)`` range
    ///     matching Range.between (Range.at_least for a None maximum). None is
    ///     unrestricted.
    #[staticmethod]
    #[pyo3(signature = (*, bridges=None, self_loops=true, zero_flow_edges=false, max_vertices=None, self_energies=None, leg_insertions=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python exposes the independent topology fields as keyword-only arguments"
    )]
    fn amputated(
        bridges: Option<BridgesInput>,
        self_loops: bool,
        zero_flow_edges: bool,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<VetoInput>,
        leg_insertions: Option<VetoInput>,
        tadpoles: Option<VetoInput>,
        snails: Option<VetoInput>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
    ) -> PyResult<Self> {
        let fields = TopologyFields {
            one_pi: None,
            bridges,
            self_loops: Some(self_loops),
            zero_flow_edges: Some(zero_flow_edges),
            max_vertices,
            self_energies,
            leg_insertions,
            tadpoles,
            snails,
            fermion_loops,
            factorized_loops,
        };
        let inner = fields.apply(TopologyRules::amputated())?;
        Ok(Self { inner })
    }

    /// Topology rules that keep only one-particle-irreducible (1PI) diagrams, equivalent to
    /// ``TopologyRules(one_pi=True)``.
    ///
    /// Forbids every bridge with ``Bridges.one_pi()``: no internal propagator may disconnect
    /// the diagram when cut, at any loop order. External legs never count as bridges, so
    /// bridge-attached tadpoles and self-energy insertions on external legs are already
    /// excluded. Snails and self-loops create no bridge and remain configurable. Every other
    /// rule has the same default as in ``TopologyRules()``.
    ///
    /// Strict 1PI also removes tree-level exchanges and the forward s-channel bridges of
    /// cross-section graphs. Use ``TopologyRules(one_pi="loops")`` to keep tree diagrams in
    /// amplitude loop ranges such as ``loops=(0, 1)``. Cross sections need ``Bridges.any()``
    /// (the default) or an explicit ``Bridges.at_most(...)``, because
    /// ``one_pi_in_loops()`` also restricts their tree-level forward loop.
    ///
    /// Examples
    /// --------
    /// >>> rules = hep.diagram.TopologyRules.one_pi(snails="massless")
    /// >>> assert repr(rules.bridges) == repr(hep.diagram.Bridges.one_pi())
    /// >>> process = hep.Model.phi4().process(["phi", "phi"], ["phi", "phi"])
    /// >>> bubbles = process.generate_diagrams(loops=1, topology=hep.diagram.TopologyRules.one_pi())
    /// >>> assert len(bubbles) == 3
    ///
    /// Parameters
    /// ----------
    /// self_loops : bool
    ///     Allow propagators that start and end at the same vertex, one-edge loops such as
    ///     the snail of a quartic vertex.
    /// zero_flow_edges : bool
    ///     Allow bridges with no external leg beyond them, which carry identically zero
    ///     momentum, such as tadpole stems and the bridges of vacuum diagrams; QGRAF keeps
    ///     them.
    /// max_vertices : int | None
    ///     Largest number of internal interaction vertices, None for no bound. Models with
    ///     one- or two-point vertex rules need a bound to keep the search finite, unless the
    ///     maximum of a coupling order limits how often each of these rules occurs.
    /// self_energies : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of self-energy insertions on external legs, cut off with exactly one leg by
    ///     an internal bridge and with a loop carrying that leg's momentum, by the mass of
    ///     the leg: ``"massless"`` vetoes those on massless legs, ``"massive"`` those on
    ///     massive legs, ``"all"`` both and ``"none"`` neither. Strict 1PI already excludes
    ///     these insertions.
    /// leg_insertions : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of every loop insertion on an external leg, as QGRAF's ``onshell``: self-
    ///     energy insertions and the snails and tadpoles cut off with the leg, by the mass
    ///     of the leg: ``"massless"`` vetoes those on massless legs, ``"massive"`` those on
    ///     massive legs, ``"all"`` both and ``"none"`` neither. Strict 1PI already excludes
    ///     these insertions.
    /// tadpoles : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of tadpoles, loops without external momentum that hang from the rest of the
    ///     diagram through bridges, by the mass of the lines they hang from (massive if any
    ///     is massive): ``"massless"`` vetoes those on massless lines, ``"massive"`` those
    ///     on massive lines, ``"all"`` both and ``"none"`` neither. Strict 1PI already
    ///     excludes the tadpoles hanging from a bridge.
    /// snails : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of snails, loops without external momentum that touch the rest of the
    ///     diagram at a single vertex, such as a self-loop at a quartic vertex, by the mass
    ///     of the lines at that vertex (massive if any is massive): ``"massless"`` vetoes
    ///     those on massless lines, ``"massive"`` those on massive lines, ``"all"`` both
    ///     and ``"none"`` neither. None keeps snails.
    /// fermion_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of closed fermion loops, fermion lines that close on themselves
    ///     and each contribute a factor of -1 and a spinor trace; ghost loops do not count.
    ///     An int is an exact count, a pair an inclusive ``(minimum, maximum)`` range
    ///     matching Range.between (Range.at_least for a None maximum). None is
    ///     unrestricted.
    /// factorized_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of factorized loops, the loop blocks (biconnected components
    ///     containing a cycle) through which the momentum of at most one external leg
    ///     flows: vacuum bubbles, snails, tadpoles and self-energy insertions on external
    ///     legs. An int is an exact count, a pair an inclusive ``(minimum, maximum)`` range
    ///     matching Range.between (Range.at_least for a None maximum). None is
    ///     unrestricted.
    #[staticmethod]
    #[pyo3(signature = (*, self_loops=true, zero_flow_edges=false, max_vertices=None, self_energies=None, leg_insertions=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python exposes the independent topology fields as keyword-only arguments"
    )]
    fn one_pi(
        self_loops: bool,
        zero_flow_edges: bool,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<VetoInput>,
        leg_insertions: Option<VetoInput>,
        tadpoles: Option<VetoInput>,
        snails: Option<VetoInput>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
    ) -> PyResult<Self> {
        let fields = TopologyFields {
            one_pi: None,
            bridges: None,
            self_loops: Some(self_loops),
            zero_flow_edges: Some(zero_flow_edges),
            max_vertices,
            self_energies,
            leg_insertions,
            tadpoles,
            snails,
            fermion_loops,
            factorized_loops,
        };
        let inner = fields.apply(TopologyRules::one_pi())?;
        Ok(Self { inner })
    }

    /// Topology rules matching QGRAF ``options`` keywords.
    ///
    /// ``"onepi"`` forbids bridges; ``"onshell"`` vetoes every loop insertion on an external
    /// leg (``leg_insertions``), snails and tadpoles cut off with the leg included;
    /// ``"notadpole"`` vetoes tadpoles; and ``"nosnail"`` vetoes snails and tadpoles, which
    /// QGRAF counts as snails at the end of a stem. Each veto applies to every mass. Options
    /// can be given in any order and repeats have no further effect. The other keywords then
    /// adjust the result; a keyword left at None keeps what the options set.
    ///
    /// ``"onshell"`` differs from ``self_energies``, GammaLoop's veto, which keeps the snails
    /// and tadpoles on external legs. Compare QGRAF's counts with ``zero_flow_edges=True``,
    /// since QGRAF keeps the zero-momentum stems of tadpoles.
    ///
    /// Examples
    /// --------
    /// >>> rules = hep.diagram.TopologyRules.qgraf(["onepi", "nosnail"], snails="massless")
    /// >>> assert repr(rules.bridges) == repr(hep.diagram.Bridges.one_pi())
    /// >>> assert repr(rules.snails) == repr(hep.diagram.Veto.massless())
    /// >>> assert rules.tadpoles.enabled()
    /// >>> onshell = hep.diagram.TopologyRules.qgraf("onshell")
    /// >>> assert onshell.leg_insertions.enabled() and not onshell.self_energies.enabled()
    /// >>> phi3 = hep.Model.phi3().process(["phi"], ["phi"])
    /// >>> unrestricted = phi3.generate_diagrams(loops=1, zero_flow_edges=True, numerators=False)
    /// >>> no_snails = phi3.generate_diagrams(loops=1, qgraf="nosnail", zero_flow_edges=True, numerators=False)
    /// >>> assert (len(unrestricted), len(no_snails)) == (2, 1)
    ///
    /// Parameters
    /// ----------
    /// options : str | sequence[str]
    ///     One QGRAF option keyword or a sequence of them: ``"onepi"``, ``"onshell"``,
    ///     ``"notadpole"`` or ``"nosnail"``.
    /// self_loops : bool
    ///     Allow propagators that start and end at the same vertex, one-edge loops such as
    ///     the snail of a quartic vertex.
    /// zero_flow_edges : bool
    ///     Allow bridges with no external leg beyond them, which carry identically zero
    ///     momentum, such as tadpole stems and the bridges of vacuum diagrams; QGRAF keeps
    ///     them.
    /// max_vertices : int | None
    ///     Largest number of internal interaction vertices, None for no bound. Models with
    ///     one- or two-point vertex rules need a bound to keep the search finite, unless the
    ///     maximum of a coupling order limits how often each of these rules occurs.
    /// self_energies : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of self-energy insertions on external legs, cut off with exactly one leg by
    ///     an internal bridge and with a loop carrying that leg's momentum, by the mass of
    ///     the leg: ``"massless"`` vetoes those on massless legs, ``"massive"`` those on
    ///     massive legs, ``"all"`` both and ``"none"`` neither. No QGRAF option sets it;
    ///     None disables it.
    /// leg_insertions : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of every loop insertion on an external leg, as QGRAF's ``onshell``: self-
    ///     energy insertions and the snails and tadpoles cut off with the leg, by the mass
    ///     of the leg: ``"massless"`` vetoes those on massless legs, ``"massive"`` those on
    ///     massive legs, ``"all"`` both and ``"none"`` neither. None keeps the veto that
    ///     ``"onshell"`` sets.
    /// tadpoles : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of tadpoles, loops without external momentum that hang from the rest of the
    ///     diagram through bridges, by the mass of the lines they hang from (massive if any
    ///     is massive): ``"massless"`` vetoes those on massless lines, ``"massive"`` those
    ///     on massive lines, ``"all"`` both and ``"none"`` neither. None keeps the veto
    ///     that ``"notadpole"`` or ``"nosnail"`` sets.
    /// snails : Veto | 'all' | 'massless' | 'massive' | 'none' | None
    ///     Veto of snails, loops without external momentum that touch the rest of the
    ///     diagram at a single vertex, such as a self-loop at a quartic vertex, by the mass
    ///     of the lines at that vertex (massive if any is massive): ``"massless"`` vetoes
    ///     those on massless lines, ``"massive"`` those on massive lines, ``"all"`` both
    ///     and ``"none"`` neither. None keeps the veto that ``"nosnail"`` sets.
    /// fermion_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of closed fermion loops, fermion lines that close on themselves
    ///     and each contribute a factor of -1 and a spinor trace; ghost loops do not count.
    ///     An int is an exact count, a pair an inclusive ``(minimum, maximum)`` range
    ///     matching Range.between (Range.at_least for a None maximum). None is
    ///     unrestricted.
    /// factorized_loops : Range | int | tuple[int, int | None] | None
    ///     Allowed number of factorized loops, the loop blocks (biconnected components
    ///     containing a cycle) through which the momentum of at most one external leg
    ///     flows: vacuum bubbles, snails, tadpoles and self-energy insertions on external
    ///     legs. An int is an exact count, a pair an inclusive ``(minimum, maximum)`` range
    ///     matching Range.between (Range.at_least for a None maximum). None is
    ///     unrestricted.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If an option has no topology-rule equivalent, such as ``"nosigma"`` or ``"floop"``,
    ///     or is unknown; the message names the alternative.
    #[staticmethod]
    #[pyo3(signature = (options, *, self_loops=true, zero_flow_edges=false, max_vertices=None, self_energies=None, leg_insertions=None, tadpoles=None, snails=None, fermion_loops=None, factorized_loops=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python exposes the independent topology fields as keyword-only arguments"
    )]
    fn qgraf(
        options: QgrafOptionsInput,
        self_loops: bool,
        zero_flow_edges: bool,
        max_vertices: Option<NonNegativeInt>,
        self_energies: Option<VetoInput>,
        leg_insertions: Option<VetoInput>,
        tadpoles: Option<VetoInput>,
        snails: Option<VetoInput>,
        fermion_loops: Option<RangeInput>,
        factorized_loops: Option<RangeInput>,
    ) -> PyResult<Self> {
        let fields = TopologyFields {
            one_pi: None,
            bridges: None,
            self_loops: Some(self_loops),
            zero_flow_edges: Some(zero_flow_edges),
            max_vertices,
            self_energies,
            leg_insertions,
            tadpoles,
            snails,
            fermion_loops,
            factorized_loops,
        };
        let inner = fields.apply(options.rules()?)?;
        Ok(Self { inner })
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

    /// Allow propagators that start and end at the same vertex, one-edge loops such as the
    /// snail of a quartic vertex.
    ///
    /// Examples
    /// --------
    /// >>> assert not hep.diagram.TopologyRules(self_loops=False).self_loops
    #[getter]
    fn self_loops(&self) -> bool {
        self.inner.self_loops
    }

    /// Allow bridges with no external leg beyond them, which carry identically zero momentum,
    /// such as tadpole stems and the bridges of vacuum diagrams.
    ///
    /// Examples
    /// --------
    /// >>> assert not hep.diagram.TopologyRules().zero_flow_edges
    #[getter]
    fn zero_flow_edges(&self) -> bool {
        self.inner.zero_flow_edges
    }

    /// Largest number of internal interaction vertices, or None for no bound.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.TopologyRules(max_vertices=4).max_vertices == 4
    #[getter]
    fn max_vertices(&self) -> Option<usize> {
        self.inner.max_vertices
    }

    /// Veto of self-energy insertions on external legs, by leg mass, as GammaLoop's
    /// ``--filter-selfenergies``.
    ///
    /// Only bridge-attached insertions count: a loop correction joined to one external leg by
    /// a propagator that disconnects it when cut, whose loop carries the leg momentum. Snails
    /// and tadpoles cut off with the leg are left to ``snails`` and ``tadpoles``;
    /// ``leg_insertions`` vetoes them too. Strict 1PI (``Bridges.one_pi()``) already excludes
    /// them; the veto matters for one-particle reducible requests.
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

    /// Veto of every loop insertion on an external leg, by leg mass, as QGRAF's ``onshell``.
    ///
    /// An insertion is an internal propagator that cuts off one external leg together with a
    /// loop of any kind: the self-energy insertions of ``self_energies`` and also the snails
    /// and tadpoles cut off with the leg. A snail at a vertex holding two legs, or a tadpole
    /// on a propagator between legs, is not one. The insertion has the mass of its leg; with
    /// two external legs, both must have a vetoed mass.
    ///
    /// Examples
    /// --------
    /// >>> assert not hep.diagram.TopologyRules().leg_insertions.enabled()
    /// >>> assert hep.diagram.TopologyRules.qgraf("onshell").leg_insertions.enabled()
    /// >>> massive = hep.diagram.TopologyRules(leg_insertions="massive").leg_insertions
    /// >>> assert repr(massive) == repr(hep.diagram.Veto.massive())
    #[getter]
    fn leg_insertions(&self) -> PyVeto {
        PyVeto {
            inner: self.inner.leg_insertions,
        }
    }

    /// Veto of tadpoles, loops without external momentum hanging from the rest of the diagram
    /// through bridges, by the mass of the lines they hang from (massive if any is massive).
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

    /// Veto of snails, loops without external momentum touching the rest of the diagram at a
    /// single vertex, by the mass of the lines at that vertex (massive if any is massive).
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

    /// Allowed number of closed fermion loops; ghost loops do not count.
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

    /// Allowed number of factorized loops, loop blocks through which the momentum of at most
    /// one external leg flows.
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

    /// Show every topology rule with its current value.
    ///
    /// Examples
    /// --------
    /// >>> assert "TopologyRules" in repr(hep.diagram.TopologyRules())
    fn __repr__(&self) -> String {
        format!("TopologyRules({:?})", self.inner)
    }
}

// The constructor sections of `CutAmplitude`, shared by its class docstring, which `help()` shows,
// and by its `__new__` docstring; see `ConstructorDoc`.
macro_rules! cut_amplitude_constructor_doc {
    () => {
        r#"Parameters
----------
orders : Orders | Mapping[str, Range | int | tuple[int, int | None]] | None
    Coupling-order constraints on each of the two amplitudes a physical cut
    separates, the amplitude and its complex conjugate, keyed by coupling-order
    name. Only plain bounds apply: a mapping constrains plain orders exactly as
    ``Orders(plain=...)``, and an ``Orders`` with squared or perturbative orders
    raises GenerationError when the request is validated. The order that counts the
    loops of counterterms is 0 unless it is named here or in the orders of the request.
loops : Range | int | tuple[int, int | None] | None
    Allowed loop count of each of the two amplitudes a physical cut separates, so
    ``0`` keeps only cuts between tree amplitudes. An int is an exact count, a pair
    an inclusive ``(minimum, maximum)`` range matching Range.between (Range.at_least
    for a None maximum), and None is unrestricted."#
    };
}

macro_rules! cut_amplitude_class_doc {
    () => {
        concat!(
            r#"Order and loop constraints applied to each amplitude on a physical cut.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> side = hep.diagram.CutAmplitude(loops=hep.diagram.Range.exact(0))
>>> assert 0 in side.loops and 1 not in side.loops"#,
            "\n\n",
            cut_amplitude_constructor_doc!()
        )
    };
}

macro_rules! cut_amplitude_new_doc {
    () => {
        concat!(
            r#"Constrain each amplitude separated by a physical cut.

Examples
--------
>>> side = hep.diagram.CutAmplitude(orders=hep.diagram.Orders().max("QED", 2), loops=hep.diagram.Range.exact(0))
>>> assert not side.orders.is_empty()
>>> short = hep.diagram.CutAmplitude(orders={"QED": (0, 2)}, loops=0)
>>> assert repr(short) == repr(side)"#,
            "\n\n",
            cut_amplitude_constructor_doc!()
        )
    };
}

#[doc = cut_amplitude_class_doc!()]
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
    #[doc = cut_amplitude_new_doc!()]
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

    /// Show the loop and coupling-order constraints on each cut amplitude.
    ///
    /// Examples
    /// --------
    /// >>> assert "CutAmplitude" in repr(hep.diagram.CutAmplitude())
    fn __repr__(&self) -> String {
        format!("CutAmplitude({:?})", self.inner)
    }
}

// The constructor sections of `Cuts`, shared by its class docstring, which `help()` shows,
// and by its `__new__` docstring; see `ConstructorDoc`.
macro_rules! cuts_constructor_doc {
    () => {
        r#"Parameters
----------
amplitude : CutAmplitude | None
    Loop and coupling-order constraints on each of the two amplitudes a physical cut
    separates, the amplitude and its complex conjugate; None keeps every cut.
blobs : Range | int | tuple[int, int | None] | None
    Allowed number of blobs on each side of a cut: connected pieces of the amplitude
    into which the side splits, so ``1`` keeps only cuts whose amplitudes are
    connected. An int is an exact count, a pair an inclusive ``(minimum, maximum)``
    range matching Range.between (Range.at_least for a None maximum), and None is
    unrestricted.
spectators : Range | int | tuple[int, int | None] | None
    Allowed number of spectators on each side of a cut: initial-state legs crossing
    the cut without interacting. Cuts with spectators only select a graph and are
    never physical cuts. They are enumerated only for a range with a finite positive
    maximum, such as ``(0, 1)``; a range without a maximum enumerates none, so
    ``(1, None)`` selects no graph. An int is an exact count and a pair an inclusive
    ``(minimum, maximum)`` range matching Range.between (Range.at_least for a None
    maximum). None, the default, enumerates no spectator cuts.
sewn_tadpoles : bool
    Veto graphs in which sewing each incoming leg to its outgoing partner
    creates a tadpole; False keeps them.
symmetrize_left_right : bool
    Identify each forward-scattering graph with its mirror image, in which the
    amplitude and conjugate-amplitude sides of the cut are exchanged, incoming legs
    with outgoing ones and particles with antiparticles, so that mirror pairs count
    as one graph. False keeps both orientations."#
    };
}

macro_rules! cuts_class_doc {
    () => {
        concat!(
            r#"Physical cut constraints. Use Selection for forced-cut selection after building.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> cuts = hep.diagram.Cuts(amplitude=hep.diagram.CutAmplitude(loops=hep.diagram.Range.exact(0)))
>>> assert 1 not in cuts.amplitude.loops"#,
            "\n\n",
            cuts_constructor_doc!()
        )
    };
}

macro_rules! cuts_new_doc {
    () => {
        concat!(
            r#"Configure the enumeration of physical cuts.

Examples
--------
>>> cuts = hep.diagram.Cuts(blobs=1, spectators=hep.diagram.Range.exact(0), symmetrize_left_right=True)
>>> assert 1 not in cuts.spectators and cuts.symmetrize_left_right
>>> assert 2 not in cuts.blobs and 5 in hep.diagram.Cuts(blobs=(1, None)).blobs"#,
            "\n\n",
            cuts_constructor_doc!()
        )
    };
}

#[doc = cuts_class_doc!()]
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
    #[doc = cuts_new_doc!()]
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

    /// Loop and coupling-order constraints on each of the two amplitudes a physical cut
    /// separates.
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

    /// Allowed number of blobs, connected pieces of the amplitude, on each side of a cut.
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

    /// Allowed number of spectators, initial-state legs crossing a cut without interacting.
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

    /// Whether each forward-scattering graph is identified with its mirror image, with the
    /// amplitude and conjugate-amplitude sides of the cut exchanged.
    ///
    /// Examples
    /// --------
    /// >>> assert hep.diagram.Cuts(symmetrize_left_right=True).symmetrize_left_right
    #[getter]
    fn symmetrize_left_right(&self) -> bool {
        self.inner.symmetrize_left_right
    }

    /// Show the physical-cut constraints.
    ///
    /// Examples
    /// --------
    /// >>> assert "Cuts" in repr(hep.diagram.Cuts())
    fn __repr__(&self) -> String {
        format!("Cuts({:?})", self.inner)
    }
}

// The constructor sections of `Symmetrize`, shared by its class docstring, which `help()` shows,
// and by its `__new__` docstring; see `ConstructorDoc`.
macro_rules! symmetrize_constructor_doc {
    () => {
        r#"Parameters
----------
initial : bool
    Make incoming external legs of the same species interchangeable, so diagrams
    that differ only by permuting them are generated once.
final_state : bool
    Make outgoing external legs of the same species interchangeable, so diagrams
    that differ only by permuting them are generated once.
external_fermions : bool
    Amplitudes only: include fermion and ghost legs, the anticommuting ones, in the
    symmetrized states; without it they stay distinguishable. Cross sections do not
    use it.
left_right : bool
    For amplitudes, also permute the symmetrized legs across the two states, an outgoing
    leg counting as its incoming antiparticle. Generation requires both states."#
    };
}

macro_rules! symmetrize_class_doc {
    () => {
        concat!(
            r#"Independent external-state symmetrizations, combined with the | operator.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> symmetry = hep.diagram.Symmetrize.INITIAL | hep.diagram.Symmetrize.FINAL
>>> assert symmetry.initial and symmetry.final_state"#,
            "\n\n",
            symmetrize_constructor_doc!()
        )
    };
}

macro_rules! symmetrize_new_doc {
    () => {
        concat!(
            r#"Choose independent external-state symmetries.

Examples
--------
>>> symmetry = hep.diagram.Symmetrize(initial=True)
>>> assert symmetry.initial and not symmetry.final_state"#,
            "\n\n",
            symmetrize_constructor_doc!()
        )
    };
}

#[doc = symmetrize_class_doc!()]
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
    #[doc = symmetrize_new_doc!()]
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

    /// Show the enabled symmetrization flags.
    ///
    /// Examples
    /// --------
    /// >>> assert "Symmetrize" in repr(hep.diagram.Symmetrize())
    fn __repr__(&self) -> String {
        format!("Symmetrize({:?})", self.inner)
    }
}

/// An explicit naming demand for Feynman diagrams. Generation does not compute names; pass
/// ``name_prefix="D"`` (or ``Naming.named("D")``) to name them ``D0``, ``D1``, ...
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

    /// Show the naming scheme as the call that creates it, such as ``Naming.named("D")``.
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

/// `name_prefix` input: an explicit `Naming`, or a prefix string equivalent to
/// `Naming.named(prefix)`. Callers keep None as `Naming.none()`, so names remain an explicit
/// demand.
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
            .map_err(|_| PyTypeError::new_err("name_prefix must be a Naming or a prefix string"))?;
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

// The constructor sections of `NumeratorOptions`, shared by its class docstring, which `help()` shows,
// and by its `__new__` docstring; see `ConstructorDoc`.
macro_rules! numerator_options_constructor_doc {
    () => {
        concat!(
            "Parameters\n----------\n",
            numerator_option_parameters_doc!("")
        )
    };
}

macro_rules! numerator_options_class_doc {
    () => {
        concat!(
            r#"Options for applying Feynman rules: numerator prefactor and projector, diagram names,
zero-color filtering and loop-momentum bases. Generation alone does not use them.

Methods that construct or route diagrams with Feynman rules — such as
``Process.generate_diagrams``, ``Process.amplitude``, ``Process.cross_section``,
``DiagramSet.route``, and ``DiagramSet.apply_feynman_rules`` — also accept these settings
directly as keyword arguments (``RoutedSet.apply_feynman_rules`` reuses the options already
supplied to ``route()``). A ``NumeratorOptions`` object is mainly useful for reusing one
set of settings across calls.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> options = hep.diagram.NumeratorOptions(name_prefix="sample")
>>> assert options.prefactor == 1 and "sample" in repr(options.name_prefix)"#,
            "\n\n",
            numerator_options_constructor_doc!()
        )
    };
}

macro_rules! numerator_options_new_doc {
    () => {
        concat!(
            r#"Set numerator, diagram-name, color filtering, and loop-momentum-basis demands.

Examples
--------
>>> from symbolica import S
>>> factor = S("factor")
>>> options = hep.diagram.NumeratorOptions(prefactor=factor)
>>> assert options.prefactor == factor
>>> assert repr(hep.diagram.NumeratorOptions(name_prefix="D").name_prefix) == repr(hep.diagram.Naming.named("D"))"#,
            "\n\n",
            numerator_options_constructor_doc!()
        )
    };
}

#[doc = numerator_options_class_doc!()]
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

/// The inline `NumeratorOptions` keyword fields of every method that applies Feynman rules.
/// None leaves a field at its `NumeratorOptions()` default.
#[derive(Default)]
pub(super) struct NumeratorFields {
    pub(super) prefactor: Option<PythonExpression>,
    pub(super) projector: Option<PythonExpression>,
    pub(super) name_prefix: Option<NamingInput>,
    pub(super) filter_zero_color: Option<bool>,
    pub(super) loop_momentum_bases: Option<LoopMomentumBases>,
}

impl NumeratorFields {
    /// The numerator fields of a shorthand generation method, whose `filter_zero_color` is a
    /// plain `bool` defaulting to `False`.
    ///
    /// `False` is the `NumeratorOptions()` default, so it is stored as unset: it neither
    /// demands Feynman rules nor counts as a numerator setting under `numerators=False`.
    pub(super) fn shorthand(
        prefactor: Option<PythonExpression>,
        projector: Option<PythonExpression>,
        name_prefix: Option<NamingInput>,
        filter_zero_color: bool,
        loop_momentum_bases: Option<LoopMomentumBases>,
    ) -> Self {
        Self {
            prefactor,
            projector,
            name_prefix,
            filter_zero_color: filter_zero_color.then_some(true),
            loop_momentum_bases,
        }
    }

    /// Whether every field is None, so the fields neither conflict with `options=` nor demand
    /// Feynman rules.
    pub(super) fn is_empty(&self) -> bool {
        self.prefactor.is_none()
            && self.projector.is_none()
            && self.name_prefix.is_none()
            && self.filter_zero_color.is_none()
            && self.loop_momentum_bases.is_none()
    }

    /// The `NumeratorOptions(...)` these fields construct, with unset fields at their defaults.
    pub(super) fn into_options(self) -> PyResult<NumeratorOptions> {
        PyNumeratorOptions::new(
            self.prefactor,
            self.projector,
            self.name_prefix,
            self.filter_zero_color.unwrap_or_default(),
            self.loop_momentum_bases,
        )
        .map(|options| options.inner)
    }
}

impl PyNumeratorOptions {
    /// Resolve a method's `options=` argument against its inline keyword fields.
    ///
    /// Inline fields construct `NumeratorOptions(...)` with the same defaults. Supplying
    /// `options=` alongside any non-`None` inline field (including `filter_zero_color=False`)
    /// raises TypeError instead of letting either silently override the other; omitted or `None`
    /// inline fields do not conflict.
    pub(super) fn resolve(
        options: Option<&Self>,
        fields: NumeratorFields,
    ) -> PyResult<NumeratorOptions> {
        match options {
            Some(_) if !fields.is_empty() => Err(PyTypeError::new_err(
                "pass numerator options either as options=NumeratorOptions(...) or as keyword \
                 fields, not both",
            )),
            Some(options) => Ok(options.inner.clone()),
            None => fields.into_options(),
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyNumeratorOptions {
    #[doc = numerator_options_new_doc!()]
    #[new]
    #[pyo3(signature = (*, prefactor=None, projector=None, name_prefix=None, filter_zero_color=false, loop_momentum_bases=None))]
    fn new(
        prefactor: Option<PythonExpression>,
        projector: Option<PythonExpression>,
        name_prefix: Option<NamingInput>,
        filter_zero_color: bool,
        loop_momentum_bases: Option<LoopMomentumBases>,
    ) -> PyResult<Self> {
        let mut inner = NumeratorOptions::default();
        if let Some(prefactor) = prefactor {
            inner.prefactor = prefactor.expr;
        }
        inner.projector = projector.map(|value| value.expr);
        inner.naming = name_prefix.map(Into::into).unwrap_or_default();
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

    /// Diagram naming policy, from ``name_prefix``; ``Naming.none()`` requests no names.
    ///
    /// Examples
    /// --------
    /// >>> assert repr(hep.diagram.NumeratorOptions().name_prefix) == "Naming.none()"
    /// >>> assert repr(hep.diagram.NumeratorOptions(name_prefix="D").name_prefix) == 'Naming.named("D")'
    #[getter]
    fn name_prefix(&self) -> PyNaming {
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

    /// Return a constructor-style representation with the Python keyword names.
    ///
    /// Examples
    /// --------
    /// >>> assert repr(hep.diagram.NumeratorOptions(name_prefix="D")) == (
    /// ...     'NumeratorOptions(prefactor=1, projector=None, name_prefix=Naming.named("D"), '
    /// ...     'filter_zero_color=False, loop_momentum_bases=[])'
    /// ... )
    fn __repr__(&self) -> String {
        let options = &self.inner;
        let projector = options
            .projector
            .as_ref()
            .map_or_else(|| "None".to_owned(), ToString::to_string);
        let naming = PyNaming {
            inner: options.naming.clone(),
        };
        let filter_zero_color = if options.filter_zero_color {
            "True"
        } else {
            "False"
        };
        let bases = options
            .loop_momentum_bases
            .iter()
            .map(|(id, edges)| (id.to_string(), edges))
            .chain(
                options
                    .named_loop_momentum_bases
                    .iter()
                    .map(|(name, edges)| (name.clone(), edges)),
            )
            .map(|(diagram, edges)| {
                let edges = edges
                    .iter()
                    .map(|edge| edge.0.to_string())
                    .collect::<Vec<_>>();
                format!("({diagram:?}, [{}])", edges.join(", "))
            })
            .collect::<Vec<_>>();
        format!(
            "NumeratorOptions(prefactor={}, projector={projector}, name_prefix={}, \
             filter_zero_color={filter_zero_color}, loop_momentum_bases=[{}])",
            options.prefactor,
            naming.__repr__(),
            bases.join(", "),
        )
    }
}

// The constructor sections of `Selection`, shared by its class docstring, which `help()` shows,
// and by its `__new__` docstring; see `ConstructorDoc`.
macro_rules! selection_constructor_doc {
    () => {
        r#"Parameters
----------
select : sequence[FeynmanDiagram | str] | None
    Diagrams, stable IDs, or explicit names to retain; None retains all and [] retains none.
veto : sequence[FeynmanDiagram | str] | None
    Diagrams, given as diagrams, stable ID strings or explicit names, to remove
    after select is applied; None removes none.
forced_cuts : sequence[sequence[int]] | None
    Cross sections: the physical cuts to accept, each given as the indices of the
    edges it crosses; None accepts every physical cut."#
    };
}

macro_rules! selection_class_doc {
    () => {
        concat!(
            r#"Selection after numerator construction. None leaves selection unrestricted; an explicit empty selection keeps no diagrams. Mixed stable-ID and name selectors form a union.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> selection = hep.diagram.Selection(select=[])
>>> assert "Selection" in repr(selection)"#,
            "\n\n",
            selection_constructor_doc!()
        )
    };
}

macro_rules! selection_new_doc {
    () => {
        concat!(
            r#"Specify diagram inclusion, vetoes, and optional forced cuts.

Examples
--------
>>> selection = hep.diagram.Selection(select=["sample_0"], veto=["sample_1"])
>>> assert "sample_0" in repr(selection)"#,
            "\n\n",
            selection_constructor_doc!()
        )
    };
}

#[doc = selection_class_doc!()]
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
    #[doc = selection_new_doc!()]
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

    /// Show the selection criteria.
    ///
    /// Examples
    /// --------
    /// >>> assert "Selection" in repr(hep.diagram.Selection())
    fn __repr__(&self) -> String {
        format!("Selection({:?})", self.inner)
    }
}

/// The grouping modes, in the order the stubs list them.
#[cfg(feature = "python-stubs")]
const GROUPING_MODES: [&str; 4] = ["none", "identical", "up_to_sign", "up_to_scalar"];

/// The error message for an unknown grouping mode string.
const GROUPING_MODE_ERROR: &str =
    "grouping mode must be 'none', 'identical', 'up_to_sign', or 'up_to_scalar'";

/// Numerator equivalence relation of a `Grouping`: `"none"`, `"identical"`, `"up_to_sign"` or
/// `"up_to_scalar"`.
#[derive(Clone, Copy, Default)]
pub(super) enum GroupingMode {
    /// No grouping: every diagram is its own group.
    #[default]
    None,
    /// Group numerators that agree exactly.
    Identical,
    /// Group numerators that agree up to a sign.
    UpToSign,
    /// Group numerators that agree up to a scalar factor.
    UpToScalar,
}

impl GroupingMode {
    /// The mode named `choice`, raising ValueError for any other string.
    fn parse(choice: &str) -> PyResult<Self> {
        match choice {
            "none" => Ok(Self::None),
            "identical" => Ok(Self::Identical),
            "up_to_sign" => Ok(Self::UpToSign),
            "up_to_scalar" => Ok(Self::UpToScalar),
            _ => Err(PyValueError::new_err(GROUPING_MODE_ERROR)),
        }
    }

    /// The Python spelling of the mode.
    const fn name(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Identical => "identical",
            Self::UpToSign => "up_to_sign",
            Self::UpToScalar => "up_to_scalar",
        }
    }

    /// The grouping that compares numerators under this mode with `options`.
    fn grouping(self, options: GraphGroupingOptions) -> Grouping {
        match self {
            Self::None => Grouping::None,
            Self::Identical => Grouping::Identical(options),
            Self::UpToSign => Grouping::UpToSign(options),
            Self::UpToScalar => Grouping::UpToScalar(options),
        }
    }
}

/// The mode as its Python string, which renders the stub default.
impl<'py> IntoPyObject<'py> for GroupingMode {
    type Target = PyString;
    type Output = Bound<'py, PyString>;
    type Error = Infallible;

    fn into_pyobject(self, py: Python<'py>) -> Result<Self::Output, Self::Error> {
        Ok(PyString::new(py, self.name()))
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for GroupingMode {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        match string_choice(&value)? {
            Some(choice) => Self::parse(&choice),
            None => Err(PyTypeError::new_err(format!(
                "grouping mode must be 'none', 'identical', 'up_to_sign', or 'up_to_scalar', \
                 not {}",
                value.get_type().name()?
            ))),
        }
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for GroupingMode {
    fn type_input() -> TypeInfo {
        string_literal(&GROUPING_MODES)
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

/// Grouping input: a `Grouping`, or a mode string for `Grouping(mode)` with the default
/// comparison settings.
pub(super) struct GroupingInput(Grouping);

impl From<GroupingInput> for Grouping {
    fn from(value: GroupingInput) -> Self {
        value.0
    }
}

impl<'a, 'py> FromPyObject<'a, 'py> for GroupingInput {
    type Error = PyErr;

    fn extract(value: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if let Ok(grouping) = value.cast::<PyGrouping>() {
            return Ok(Self(grouping.get().inner.clone()));
        }
        match string_choice(&value)? {
            Some(choice) => GroupingMode::parse(&choice)
                .map(|mode| Self(mode.grouping(GraphGroupingOptions::default()))),
            None => Err(PyTypeError::new_err(format!(
                "grouping must be a Grouping or 'none' | 'identical' | 'up_to_sign' | \
                 'up_to_scalar', not {}",
                value.get_type().name()?
            ))),
        }
    }
}

#[cfg(feature = "python-stubs")]
impl PyStubType for GroupingInput {
    fn type_input() -> TypeInfo {
        PyGrouping::type_input() | GroupingMode::type_input()
    }

    fn type_output() -> TypeInfo {
        Self::type_input()
    }
}

// The constructor sections of `Grouping`, shared by its class docstring, which `help()` shows,
// and by its `__new__` docstring; see `ConstructorDoc`.
macro_rules! grouping_constructor_doc {
    () => {
        r#"Parameters
----------
mode : 'none' | 'identical' | 'up_to_sign' | 'up_to_scalar'
    Numerator equivalence relation; ``"none"`` (the default) keeps every diagram in
    its own group.
numerical_sample_seed : int
    Seed of the random kinematic points at which numerators are compared, so a
    grouping is reproducible.
number_of_numerical_samples : int
    Number of comparison samples. ``0`` groups by canonicalized numerators alone and
    requires ``check_canonical_numerator=True``. With numerical sampling
    (``number_of_numerical_samples > 0``), up_to_scalar needs at least two,
    since one sample makes any two nonzero numerators look proportional; identical
    and up_to_sign accept one with a warning.
differentiate_particle_masses_only : bool
    Class internal lines by mass and spin only, so lines of different species with
    the same mass and statistics, such as massless quarks of different flavours, can
    be mapped onto each other. False requires the exact particle on every line.
fully_numerical_substitution : bool
    Substitute integer-valued complex numbers for the model parameters, and 3 for the
    number of colours, as well as for the kinematics at each sample, so the samples
    compare as exact numbers. False keeps the model parameters symbolic and compares
    the samples exactly as expressions in them. Neither compares floating-point
    values.
check_canonical_numerator : bool
    Also compare canonicalized numerators; pairs they do not match are still compared
    at the numerical samples, if any.
symmetric_polarizations : bool
    Reuse the external wavefunction samples of a sewn state for both of its sides,
    so the amplitude and conjugate-amplitude legs of one particle see the same
    polarization.
identify_equal_denominators : bool
    Let lines of uncut diagrams with equal propagator denominators share a class
    whatever their species. Turn it off when line weights depend on more than the
    denominator, as in a thermal medium.

Raises
------
TypeError
    If mode is not a string.
ValueError
    If mode is not one of the four grouping modes."#
    };
}

macro_rules! grouping_class_doc {
    () => {
        concat!(
            r#"Compare completed numerators exactly, up to a sign, or up to a scalar.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> grouping = hep.diagram.Grouping("up_to_sign", number_of_numerical_samples=7)
>>> assert "UpToSign" in repr(grouping)

``FeynmanDiagramSet.group`` also accepts the mode string alone, as in
``diagrams.group("identical")``, for the default comparison settings."#,
            "\n\n",
            grouping_constructor_doc!()
        )
    };
}

macro_rules! grouping_new_doc {
    () => {
        concat!(
            r#"Select the numerator equivalence relation and comparison settings.

Examples
--------
>>> assert "Identical" in repr(hep.diagram.Grouping("identical"))"#,
            "\n\n",
            grouping_constructor_doc!()
        )
    };
}

#[doc = grouping_class_doc!()]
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
    #[doc = grouping_new_doc!()]
    #[new]
    #[pyo3(
        signature = (mode=GroupingMode::None, *, numerical_sample_seed=3, number_of_numerical_samples=5, differentiate_particle_masses_only=true, fully_numerical_substitution=false, check_canonical_numerator=false, symmetric_polarizations=false, identify_equal_denominators=true),
        text_signature = "(mode='none', *, numerical_sample_seed=3, number_of_numerical_samples=5, differentiate_particle_masses_only=True, fully_numerical_substitution=False, check_canonical_numerator=False, symmetric_polarizations=False, identify_equal_denominators=True)"
    )]
    #[allow(clippy::too_many_arguments)]
    fn new(
        mode: GroupingMode,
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
        Ok(Self {
            inner: mode.grouping(options),
        })
    }

    /// Show the grouping mode and comparison settings.
    ///
    /// Examples
    /// --------
    /// >>> assert "Grouping" in repr(hep.diagram.Grouping())
    fn __repr__(&self) -> String {
        format!("Grouping({:?})", self.inner)
    }
}

// The constructor sections of `AmplitudeOptions`, shared by its class docstring, which `help()` shows,
// and by its `__new__` docstring; see `ConstructorDoc`.
macro_rules! amplitude_options_constructor_doc {
    () => {
        concat!(
            "Parameters\n----------\n",
            amplitude_option_parameters_doc!("")
        )
    };
}

macro_rules! amplitude_options_class_doc {
    () => {
        concat!(
            r#"Lorentz dimension and additional reality assumptions for amplitude construction.

Examples
--------
>>> from symbolica.community import hepkit as hep
>>> from symbolica import S
>>> mass = S("mass")
>>> options = hep.amplitude.AmplitudeOptions(dimension=4, real=[mass])
>>> assert options.real == [mass]"#,
            "\n\n",
            amplitude_options_constructor_doc!()
        )
    };
}

macro_rules! amplitude_options_new_doc {
    () => {
        concat!(
            r#"Set amplitude dimension and symbols treated as real.

Examples
--------
>>> from symbolica import S
>>> mass = S("mass")
>>> options = hep.amplitude.AmplitudeOptions(dimension=4, real=[mass])
>>> assert options.real == [mass]"#,
            "\n\n",
            amplitude_options_constructor_doc!()
        )
    };
}

#[doc = amplitude_options_class_doc!()]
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

impl PyAmplitudeOptions {
    /// Resolve an `AmplitudeOptions` argument against the inline `dimension=` and `real=`
    /// fields, which construct `AmplitudeOptions(dimension=..., real=...)`.
    ///
    /// # Errors
    ///
    /// Raises TypeError when the options are combined with a non-None inline field, and the
    /// constructor's errors for an invalid dimension.
    pub(super) fn resolve(
        options: Option<&Self>,
        dimension: Option<ConvertibleToExpression>,
        real: Option<Vec<PythonExpression>>,
    ) -> PyResult<AmplitudeOptions> {
        match options {
            Some(_) if dimension.is_some() || real.is_some() => Err(PyTypeError::new_err(
                "pass amplitude options either as AmplitudeOptions(...) or as dimension= and \
                 real=, not both",
            )),
            Some(options) => Ok(options.inner.clone()),
            None => Self::new(dimension, real).map(|options| options.inner),
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[track_usage(crate::record_usage)]
#[pymethods]
impl PyAmplitudeOptions {
    #[doc = amplitude_options_new_doc!()]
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

    /// Show the spacetime dimension and the expressions treated as real.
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
