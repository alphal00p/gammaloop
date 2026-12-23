//! Exact counting results and the diagnostics produced when compiling a plan.

use linnet::half_edge::generate::{
    Counts, LoopCounts, PlanCriterion, PlanReport, PlanRole, PlanStage,
};
use pyo3::prelude::pyclass;
use pyo3::prelude::pymethods;
use pyo3::prelude::Bound;
use pyo3::prelude::PyAny;
use pyo3::prelude::PyAnyMethods;
use pyo3::prelude::PyDictMethods;
use pyo3::prelude::PyModule;
use pyo3::prelude::PyModuleMethods;
use pyo3::prelude::PyResult;
use pyo3::prelude::Python;
use pyo3::types::PyDict;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::gen_stub_pyclass;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::gen_stub_pymethods;
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;
use std::fmt::Display;

use crate::graph::display;
use crate::graph::display::{Cell, Row};

/// Exact totals for a generation run, including whether the search completed.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Counts", frozen)]
#[pyo3(module = "symbolica.community.graph")]
pub(super) struct PyCounts(pub(super) Counts);

impl PyCounts {
    // A power-of-two radix avoids Python's decimal digit limit for exact large totals.
    fn integer(py: Python<'_>, value: impl std::fmt::LowerHex) -> PyResult<Bound<'_, PyAny>> {
        py.import("builtins")?
            .getattr("int")?
            .call1((format!("{value:x}"), 16))
    }

    fn fraction(
        py: Python<'_>,
        numerator: impl std::fmt::LowerHex,
        denominator: impl std::fmt::LowerHex,
    ) -> PyResult<Bound<'_, PyAny>> {
        let numerator = Self::integer(py, numerator)?;
        let denominator = Self::integer(py, denominator)?;
        py.import("fractions")?
            .getattr("Fraction")?
            .call1((numerator, denominator))
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyCounts {
    #[getter]
    #[gen_stub(override_return_type(type_repr = "builtins.int", imports = ("builtins")))]
    fn skeletons<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        Self::integer(py, &self.0.skeletons)
    }

    #[getter]
    #[gen_stub(override_return_type(type_repr = "builtins.int", imports = ("builtins")))]
    fn diagrams<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        Self::integer(py, &self.0.diagrams)
    }

    /// The exact sum of inverse automorphism orders, without process-specific factors.
    #[getter]
    #[gen_stub(override_return_type(type_repr = "fractions.Fraction", imports = ("fractions")))]
    fn sum_inv_aut<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        Self::fraction(py, self.0.sum_inv_aut.numer(), self.0.sum_inv_aut.denom())
    }

    #[getter]
    #[gen_stub(override_return_type(type_repr = "dict[int, LoopCounts]"))]
    fn per_loop<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let result = PyDict::new(py);
        for (&loops, counts) in &self.0.per_loop {
            result.set_item(loops, PyLoopCounts(counts.clone()))?;
        }
        Ok(result)
    }

    #[getter]
    fn complete(&self) -> bool {
        self.0.complete
    }

    /// Exact totals with their completion status.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> gluon = g.EdgeSignature("g")
    /// >>> counts = g.Theory([[gluon] * 3]).query(
    /// ...     g.Legs([(1, gluon), (2, gluon)]), loops=range(2)
    /// ... ).count()
    /// >>> assert repr(counts).startswith("Counts(")
    fn __repr__(&self) -> String {
        format!(
            "Counts(skeletons={}, diagrams={}, sum_inv_aut={}, complete={})",
            self.0.skeletons,
            self.0.diagrams,
            self.0.sum_inv_aut,
            if self.0.complete { "True" } else { "False" },
        )
    }

    /// Print the exact totals in IPython.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> gluon = g.EdgeSignature("g")
    /// >>> counts = g.Theory([[gluon] * 3]).query(
    /// ...     g.Legs([(1, gluon), (2, gluon)]), loops=range(2)
    /// ... ).count()
    /// >>> class Printer:
    /// ...     def text(self, value):
    /// ...         self.value = value
    /// >>> printer = Printer()
    /// >>> counts._repr_pretty_(printer, False)
    /// >>> assert printer.value == repr(counts)
    fn _repr_pretty_(&self, printer: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        display::pretty(
            printer,
            if cycle {
                "Counts(...)".to_owned()
            } else {
                self.__repr__()
            },
        )
    }

    /// Summarize the completion status and exact totals, broken down per loop order, as a
    /// theme-neutral HTML table.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> gluon = g.EdgeSignature("g")
    /// >>> counts = g.Theory([[gluon] * 3]).query(
    /// ...     g.Legs([(1, gluon), (2, gluon)]), loops=range(2)
    /// ... ).count()
    /// >>> html = counts._repr_html_()
    /// >>> assert "completed" in html and "Total" in html
    fn _repr_html_(&self) -> String {
        let counts = &self.0;
        let mut rows = counts
            .per_loop
            .iter()
            .map(|(loops, counts)| Row {
                header: loops.to_string(),
                cells: count_cells(&counts.skeletons, &counts.diagrams, &counts.sum_inv_aut),
            })
            .collect::<Vec<_>>();
        rows.push(Row {
            header: "Total".to_owned(),
            cells: count_cells(&counts.skeletons, &counts.diagrams, &counts.sum_inv_aut),
        });
        let status = if counts.complete {
            "completed"
        } else {
            "incomplete"
        };
        display::summary_card("Diagram counts", Some(status), &COUNT_COLUMNS, &rows)
    }
}

/// Column headers of a count table; the first heads the loop-order rows.
const COUNT_COLUMNS: [&str; 4] = ["Loops", "Skeletons", "Diagrams", "\u{2211} 1/|Aut(D)|"];

fn count_cells(
    skeletons: &impl Display,
    diagrams: &impl Display,
    sum_inv_aut: &impl Display,
) -> Vec<Cell> {
    vec![
        Cell::Number(skeletons.to_string()),
        Cell::Number(diagrams.to_string()),
        Cell::Number(sum_inv_aut.to_string()),
    ]
}

/// Exact totals for one loop order.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "LoopCounts", frozen)]
#[pyo3(module = "symbolica.community.graph")]
pub(super) struct PyLoopCounts(pub(super) LoopCounts);

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyLoopCounts {
    #[getter]
    #[gen_stub(override_return_type(type_repr = "builtins.int", imports = ("builtins")))]
    fn skeletons<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.0.skeletons)
    }

    #[getter]
    #[gen_stub(override_return_type(type_repr = "builtins.int", imports = ("builtins")))]
    fn diagrams<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.0.diagrams)
    }

    #[getter]
    #[gen_stub(override_return_type(type_repr = "fractions.Fraction", imports = ("fractions")))]
    fn sum_inv_aut<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::fraction(py, self.0.sum_inv_aut.numer(), self.0.sum_inv_aut.denom())
    }

    /// Exact totals for this loop order.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> gluon = g.EdgeSignature("g")
    /// >>> counts = g.Theory([[gluon] * 3]).query(
    /// ...     g.Legs([(1, gluon), (2, gluon)]), loops=1
    /// ... ).count()
    /// >>> assert repr(counts.per_loop[1]).startswith("LoopCounts(")
    fn __repr__(&self) -> String {
        format!(
            "LoopCounts(skeletons={}, diagrams={}, sum_inv_aut={})",
            self.0.skeletons, self.0.diagrams, self.0.sum_inv_aut
        )
    }

    /// Print the exact totals of this loop order in IPython.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> gluon = g.EdgeSignature("g")
    /// >>> counts = g.Theory([[gluon] * 3]).query(
    /// ...     g.Legs([(1, gluon), (2, gluon)]), loops=1
    /// ... ).count()
    /// >>> loop = counts.per_loop[1]
    /// >>> class Printer:
    /// ...     def text(self, value):
    /// ...         self.value = value
    /// >>> printer = Printer()
    /// >>> loop._repr_pretty_(printer, False)
    /// >>> assert printer.value == repr(loop)
    fn _repr_pretty_(&self, printer: &Bound<'_, PyAny>, cycle: bool) -> PyResult<()> {
        display::pretty(
            printer,
            if cycle {
                "LoopCounts(...)".to_owned()
            } else {
                self.__repr__()
            },
        )
    }

    /// Summarize the exact totals of this loop order as a theme-neutral HTML table.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import graph as g
    /// >>> gluon = g.EdgeSignature("g")
    /// >>> counts = g.Theory([[gluon] * 3]).query(
    /// ...     g.Legs([(1, gluon), (2, gluon)]), loops=1
    /// ... ).count()
    /// >>> assert "Skeletons" in counts.per_loop[1]._repr_html_()
    fn _repr_html_(&self) -> String {
        let counts = &self.0;
        let rows = [
            ("Skeletons", counts.skeletons.to_string()),
            ("Diagrams", counts.diagrams.to_string()),
            (COUNT_COLUMNS[3], counts.sum_inv_aut.to_string()),
        ]
        .into_iter()
        .map(|(header, value)| Row {
            header: header.to_owned(),
            cells: vec![Cell::Number(value)],
        })
        .collect::<Vec<_>>();
        display::summary_card("Loop counts", None, &[], &rows)
    }
}

/// Effective restrictions and propagation decisions from compiling a query.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "PlanReport", frozen)]
#[pyo3(module = "symbolica.community.graph")]
#[doc(hidden)]
pub struct PyPlanReport(pub(super) PlanReport);

impl From<PlanReport> for PyPlanReport {
    fn from(value: PlanReport) -> Self {
        Self(value)
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyPlanReport {
    #[getter]
    fn criteria(&self) -> Vec<PyPlanCriterion> {
        self.0
            .criteria
            .iter()
            .cloned()
            .map(PyPlanCriterion)
            .collect()
    }

    #[getter]
    fn empty_partitions(&self) -> Vec<(usize, String)> {
        self.0.empty_partitions.clone()
    }

    #[getter]
    fn infeasible(&self) -> Option<String> {
        self.0.infeasible.clone()
    }

    fn __str__(&self) -> String {
        self.0.to_string()
    }
}

/// One effective constraint and where it is enforced.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "PlanCriterion", frozen)]
#[pyo3(module = "symbolica.community.graph")]
pub(super) struct PyPlanCriterion(pub(super) PlanCriterion);

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyPlanCriterion {
    #[getter]
    fn criterion(&self) -> &str {
        &self.0.criterion
    }

    #[getter]
    fn effective(&self) -> &str {
        &self.0.effective
    }

    #[getter]
    fn stage(&self) -> &'static str {
        match self.0.stage {
            PlanStage::Planning => "planning",
            PlanStage::Skeletons => "skeletons",
            PlanStage::Dressing => "dressing",
            PlanStage::Rules => "rules",
            PlanStage::Selection => "selection",
            PlanStage::Preparation => "preparation",
        }
    }

    #[getter]
    fn hereditary(&self) -> bool {
        self.0.hereditary
    }

    #[getter]
    fn role(&self) -> &'static str {
        match self.0.role {
            PlanRole::Restriction => "restriction",
            PlanRole::Propagator => "propagator",
            PlanRole::FinalCheck => "final_check",
        }
    }
}

/// Progress at an exact committed-output boundary; returning false stops before further work.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Progress", frozen)]
#[pyo3(module = "symbolica.community.graph")]
pub(super) struct PyProgress(pub(super) linnet::half_edge::generate::Progress);
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyProgress {
    #[getter]
    fn loops(&self) -> usize {
        self.0.loops
    }
    #[getter]
    #[gen_stub(override_return_type(type_repr = "int"))]
    fn topologies<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.0.topologies)
    }
    #[getter]
    #[gen_stub(override_return_type(type_repr = "int"))]
    fn diagrams<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.0.diagrams)
    }
}

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyCounts>()?;
    module.add_class::<PyProgress>()?;
    module.add_class::<PyLoopCounts>()?;
    module.add_class::<PyPlanReport>()?;
    module.add_class::<PyPlanCriterion>()?;
    Ok(())
}
