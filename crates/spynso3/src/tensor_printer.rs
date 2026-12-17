//! Python print callables of tensor names, as Symbolica calls them.
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyType};
use spenso::network::tags::structured::SCOPED_OPTION;
use symbolica::api::python::{PythonPrecedence, PythonPrint, PythonPrintMode};
use symbolica_notation::{MathMl, MathMlSubset};

/// The print callable of a tensor name, adapted to the notation of tensors.
///
/// Symbolica registers and calls this object like any other printer, so `None` and a
/// layout that does not fit continue with tensor notation. Two details are added. Text
/// that is not MathML markup counts as `None` instead of corrupting the page. The
/// settings are those of an ordinary display, so that a callable can pass them on to
/// `format` for an argument.
///
/// Symbolica passes a `PrintContext` to a callable whose second parameter is named `ctx`
/// or `context`, and keyword settings to any other. It reads that signature through
/// `__wrapped__`, so the callable receives here what it would receive without adapter.
///
/// Like a bound method, the object names its function and a shared owner. Symbolica
/// then recognizes the same callable when a tensor name is constructed again.
#[pyclass(frozen, module = "symbolica.community.spenso")]
pub(crate) struct TensorPrinter {
    #[pyo3(get, name = "__func__")]
    callable: Py<PyAny>,
}

impl TensorPrinter {
    pub(crate) fn new(callable: Py<PyAny>) -> Self {
        Self { callable }
    }

    /// Remove the mark of a scoped display, and report whether there was one.
    fn unscope(custom: &Bound<'_, PyAny>) -> PyResult<bool> {
        let Ok(custom) = custom.cast::<PyDict>() else {
            return Ok(false);
        };
        let scoped = custom.contains(SCOPED_OPTION)?;
        if scoped {
            custom.del_item(SCOPED_OPTION)?;
        }
        Ok(scoped)
    }
}

#[pymethods]
impl TensorPrinter {
    #[getter(__self__)]
    fn owner(slf: &Bound<'_, Self>) -> Py<PyType> {
        slf.get_type().unbind()
    }

    /// The callable whose signature `inspect` reports, as for `functools.wraps`.
    #[getter(__wrapped__)]
    fn wrapped(&self, py: Python<'_>) -> Py<PyAny> {
        self.callable.clone_ref(py)
    }

    #[pyo3(signature = (expression, context=None, /, **settings))]
    fn __call__<'py>(
        &self,
        expression: &Bound<'py, PyAny>,
        context: Option<&Bound<'py, PyAny>>,
        settings: Option<&Bound<'py, PyDict>>,
    ) -> PyResult<Option<Bound<'py, PyAny>>> {
        let py = expression.py();
        let callable = self.callable.bind(py);
        let (mode, display) = match (context, settings) {
            (Some(_), Some(_)) => {
                return Err(PyTypeError::new_err(
                    "a print callable receives either a context or keyword settings",
                ));
            }
            (Some(context), None) => {
                // The context returns the same dict to every reader.
                Self::unscope(&context.getattr("custom_print_mode")?)?;
                let display = callable.call1((expression, context))?;
                (Some(context.getattr("mode")?), display)
            }
            (None, settings) => {
                let mut mode = None;
                if let Some(settings) = settings {
                    mode = settings.get_item("mode")?;
                    if let Some(custom) = settings.get_item("custom_print_mode")?
                        && Self::unscope(&custom)?
                    {
                        settings.set_item("printer_order", "scoped_first")?;
                    }
                }
                (mode, callable.call((expression,), settings)?)
            }
        };
        let mathml = match mode {
            Some(mode) => mode.extract::<PythonPrintMode>()? == PythonPrintMode::MathML,
            None => false,
        };
        if !mathml || display.is_none() || display.extract::<PythonPrint>().is_ok() {
            return Ok(Some(display));
        }
        let Some(source) = MathMl::fragment(display.extract()?, usize::MAX) else {
            return Ok(None);
        };
        // Symbolica never encloses source without a precedence in a product or power.
        // Operators join a compound label, and other source may contain them, so both
        // count as a sum: `2(a+b)` and `(a+b)^2` need parentheses, but `x+a+b` does not.
        // A head uses the lowest precedence instead, since it also carries scripts.
        let precedence = match MathMlSubset::parse(&source) {
            Ok(label) if !label.is_compound() => {
                if label.needs_power_fence() {
                    PythonPrecedence::Power
                } else {
                    PythonPrecedence::Atom
                }
            }
            _ => PythonPrecedence::Sum,
        };
        py.get_type::<PythonPrint>()
            .call_method1("raw", (source,))?
            .call_method1("with_precedence", (precedence,))
            .map(Some)
    }
}
