use std::path::PathBuf;

use feynkit_ufo::{LoadedModel, UfoLoadDiagnostics, UfoLoadOptions, UfoLoader};
use pyo3::{
    prelude::*,
    types::{PyAny, PyModule},
};

#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};

use crate::display;
use crate::error;
use crate::model::{PyModel, PyParameterCard};

/// Provenance, options, and entity counts from loading a UFO model.
///
/// Diagnostics make it easy to verify which restriction was applied and how
/// many particles, interactions, and auxiliary structures were normalized.
///
/// Examples
/// --------
/// Replace ``path/to/MyUFO`` with the directory containing your UFO model
/// (``particles.py``, ``vertices.py``, and related files).
///
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> loaded = hep.UfoLoader().load("path/to/MyUFO")
/// >>> diagnostics = loaded.diagnostics
/// >>> print(diagnostics.source, diagnostics.particle_count, diagnostics.vertex_rule_count)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "UfoLoadDiagnostics",
    module = "symbolica.community.hepkit.ufo",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyUfoLoadDiagnostics {
    inner: UfoLoadDiagnostics,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_ufo)]
#[pymethods]
impl PyUfoLoadDiagnostics {
    /// Return the UFO source directory.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> source = diagnostics.source
    #[getter]
    fn source(&self) -> PathBuf {
        self.inner.source.clone()
    }

    /// Return the applied restriction-card name, if any.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> restriction_name = diagnostics.restriction_name
    #[getter]
    fn restriction_name(&self) -> Option<String> {
        self.inner.options.restriction_name.clone()
    }

    /// Return whether model expressions were simplified while loading.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> simplify_model = diagnostics.simplify_model
    #[getter]
    fn simplify_model(&self) -> bool {
        self.inner.options.simplify_model
    }

    /// Return whether normalized Lorentz indices were wrapped.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> wrap_indices_in_lorentz_structures = diagnostics.wrap_indices_in_lorentz_structures
    #[getter]
    fn wrap_indices_in_lorentz_structures(&self) -> bool {
        self.inner.options.wrap_indices_in_lorentz_structures
    }

    /// Return the number of coupling orders loaded from the UFO model.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> order_count = diagnostics.order_count
    #[getter]
    fn order_count(&self) -> usize {
        self.inner.order_count
    }

    /// Return the number of model parameters loaded.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> model_parameter_count = diagnostics.model_parameter_count
    #[getter]
    fn model_parameter_count(&self) -> usize {
        self.inner.model_parameter_count
    }

    /// Return the number of particles loaded.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> particle_count = diagnostics.particle_count
    #[getter]
    fn particle_count(&self) -> usize {
        self.inner.particle_count
    }

    /// Return the number of propagators loaded.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> propagator_count = diagnostics.propagator_count
    #[getter]
    fn propagator_count(&self) -> usize {
        self.inner.propagator_count
    }

    /// Return the number of Lorentz structures loaded.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> lorentz_structure_count = diagnostics.lorentz_structure_count
    #[getter]
    fn lorentz_structure_count(&self) -> usize {
        self.inner.lorentz_structure_count
    }

    /// Return the number of couplings loaded.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> coupling_count = diagnostics.coupling_count
    #[getter]
    fn coupling_count(&self) -> usize {
        self.inner.coupling_count
    }

    /// Return the number of vertex rules loaded.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> vertex_rule_count = diagnostics.vertex_rule_count
    #[getter]
    fn vertex_rule_count(&self) -> usize {
        self.inner.vertex_rule_count
    }

    /// Return the number of model functions loaded.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> function_count = diagnostics.function_count
    #[getter]
    fn function_count(&self) -> usize {
        self.inner.function_count
    }

    /// Return the number of form factors loaded.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> form_factor_count = diagnostics.form_factor_count
    #[getter]
    fn form_factor_count(&self) -> usize {
        self.inner.form_factor_count
    }

    /// Return the number of parameter values loaded into the parameter card.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> parameter_value_count = diagnostics.parameter_value_count
    #[getter]
    fn parameter_value_count(&self) -> usize {
        self.inner.parameter_value_count
    }

    /// Return a concise summary of the UFO import diagnostics.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> print(loaded.diagnostics)
    fn __repr__(&self) -> String {
        format!(
            "UfoLoadDiagnostics(source={:?}, particles={}, vertices={})",
            self.inner.source, self.inner.particle_count, self.inner.vertex_rule_count,
        )
    }

    /// Render the UFO source, normalization options, and imported counts as a notebook card.
    ///
    /// Zero counts are omitted; the ``simplified`` and ``wrapped Lorentz
    /// indices`` options are always shown.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(diagnostics)
    /// >>> assert "UFO import" in diagnostics._repr_html_()
    fn _repr_html_(&self) -> String {
        let diagnostics = &self.inner;
        let options = &diagnostics.options;
        let restriction = options.restriction_name.as_deref().unwrap_or("none");
        let flag = |enabled: bool| if enabled { "yes" } else { "no" }.to_owned();
        let mut rows = vec![
            (
                "Source",
                display::escape_html(&diagnostics.source.to_string_lossy()),
            ),
            ("Restriction", display::escape_html(restriction)),
        ];
        rows.extend(
            [
                ("Particles", diagnostics.particle_count),
                ("Parameters", diagnostics.model_parameter_count),
                ("Parameter values", diagnostics.parameter_value_count),
                ("Couplings", diagnostics.coupling_count),
                ("Coupling orders", diagnostics.order_count),
                ("Vertex rules", diagnostics.vertex_rule_count),
                ("Lorentz structures", diagnostics.lorentz_structure_count),
                ("Propagators", diagnostics.propagator_count),
                ("Functions", diagnostics.function_count),
                ("Form factors", diagnostics.form_factor_count),
            ]
            .into_iter()
            .filter(|(_, count)| *count > 0)
            .map(|(label, count)| (label, count.to_string())),
        );
        rows.push(("Simplified", flag(options.simplify_model)));
        rows.push((
            "Wrapped Lorentz indices",
            flag(options.wrap_indices_in_lorentz_structures),
        ));
        display::record_html("UfoLoadDiagnostics", "UFO import", &rows)
    }

    /// Write the concise diagnostic summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoadDiagnostics`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(diagnostics)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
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

/// A normalized model, its parameter card, and its loading diagnostics.
///
/// This is the complete result returned by ``UfoLoader.load``; use ``model``
/// for diagram generation and ``parameters`` for external numerical inputs.
///
/// Examples
/// --------
/// Replace ``path/to/MyUFO`` with the directory containing your UFO model
/// (``particles.py``, ``vertices.py``, and related files).
///
/// >>> from symbolica import S, E
/// >>> from symbolica.community import hepkit as hep
/// >>> loaded = hep.UfoLoader().load("path/to/MyUFO")
/// >>> model = loaded.model
/// >>> particle_names = [particle.name for particle in model.particles]
/// >>> parameters = loaded.parameters
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "LoadedModel",
    module = "symbolica.community.hepkit.ufo",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyLoadedModel {
    inner: LoadedModel,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_ufo)]
#[pymethods]
impl PyLoadedModel {
    /// Return the normalized HEP model.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoadedModel`` class example:
    ///
    /// >>> model = loaded.model
    /// >>> particles = model.particles
    #[getter]
    fn model(&self) -> PyModel {
        self.inner.model.clone().into()
    }

    /// Return the parameter card loaded alongside the model.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoadedModel`` class example:
    ///
    /// >>> parameters = loaded.parameters
    /// >>> shifted = loaded.model.with_parameter_card(parameters)
    #[getter]
    fn parameters(&self) -> PyParameterCard {
        self.inner.parameters.clone().into()
    }

    /// Return counts and options recorded while loading the UFO model.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoadedModel`` class example:
    ///
    /// >>> counts = (loaded.diagnostics.particle_count, loaded.diagnostics.vertex_rule_count)
    #[getter]
    fn diagnostics(&self) -> PyUfoLoadDiagnostics {
        PyUfoLoadDiagnostics {
            inner: self.inner.diagnostics.clone(),
        }
    }

    /// Return a concise summary of the loaded model and its source.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoadedModel`` class example:
    ///
    /// >>> print(loaded)
    fn __repr__(&self) -> String {
        format!(
            "LoadedModel(name={:?}, source={:?}, particles={})",
            self.inner.model.name(),
            self.inner.diagnostics.source,
            self.inner.model.particles().len(),
        )
    }

    /// Render a compact overview of the normalized UFO model.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoadedModel`` class example:
    ///
    /// >>> from IPython.display import display
    /// >>> display(loaded)
    fn _repr_html_(&self) -> String {
        format!(
            "<div class=\"feynkit-loaded-model\" style=\"display:inline-block;max-width:100%;\
             overflow-x:auto\"><strong>{}</strong><div style=\"opacity:.75\">loaded from {}\
             </div><table style=\"border-collapse:collapse;margin-top:.3rem\"><thead><tr><th \
             style=\"padding:.2rem .6rem;text-align:right\">particles</th><th style=\"padding:\
             .2rem .6rem;text-align:right\">parameters</th><th style=\"padding:.2rem .6rem;\
             text-align:right\">couplings</th><th style=\"padding:.2rem .6rem;text-align:right\">\
             vertex rules</th></tr></thead><tbody><tr><td style=\"padding:.2rem .6rem;text-align:\
             right\">{}</td><td style=\"padding:.2rem .6rem;text-align:right\">{}</td><td \
             style=\"padding:.2rem .6rem;text-align:right\">{}</td><td style=\"padding:.2rem \
             .6rem;text-align:right\">{}</td></tr></tbody></table></div>",
            display::escape_html(self.inner.model.name()),
            display::escape_html(&self.inner.diagnostics.source.to_string_lossy()),
            self.inner.model.particles().len(),
            self.inner.model.parameters().len(),
            self.inner.model.couplings().len(),
            self.inner.model.vertex_rules().len(),
        )
    }

    /// Write the concise loaded-model summary to an IPython pretty printer.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``LoadedModel`` class example:
    ///
    /// >>> from IPython.lib.pretty import pretty
    /// >>> text = pretty(loaded)
    ///
    /// Parameters
    /// ----------
    /// pretty : object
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

/// Load and normalize a Universal FeynRules Output model.
///
/// The loader delegates UFO parsing to ``ufo_model_loader`` and returns typed
/// HEP model entities suitable for process and diagram generation.
///
/// Examples
/// --------
/// Replace ``path/to/MyUFO`` with the directory containing your UFO model
/// (``particles.py``, ``vertices.py``, and related files).
///
/// >>> from symbolica.community import hepkit as hep
/// >>> loader = hep.UfoLoader()
/// >>> loaded = loader.load("path/to/MyUFO")
///
/// Parameters
/// ----------
/// restriction_name : str, optional
///     Restriction-card name to apply while loading.
/// simplify_model : bool, optional
///     Simplify normalized symbolic model expressions.
/// wrap_indices_in_lorentz_structures : bool, optional
///     Wrap normalized indices in Lorentz structures.
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "UfoLoader",
    module = "symbolica.community.hepkit.ufo",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyUfoLoader {
    inner: UfoLoader,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_ufo)]
#[pymethods]
impl PyUfoLoader {
    /// Construct a UFO loader with normalization options.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoader`` class example:
    ///
    /// >>> loader = hep.UfoLoader(restriction_name="massless")
    ///
    /// Parameters
    /// ----------
    /// restriction_name : str, optional
    ///     Restriction-card name passed to the UFO loader.
    /// simplify_model : bool, optional
    ///     Simplify expressions in the normalized model.
    /// wrap_indices_in_lorentz_structures : bool, optional
    ///     Wrap indices in normalized Lorentz structures.
    #[new]
    #[pyo3(signature = (*, restriction_name=None, simplify_model=true, wrap_indices_in_lorentz_structures=true))]
    fn new(
        restriction_name: Option<String>,
        simplify_model: bool,
        wrap_indices_in_lorentz_structures: bool,
    ) -> Self {
        Self {
            inner: UfoLoader::with_options(UfoLoadOptions {
                restriction_name,
                simplify_model,
                wrap_indices_in_lorentz_structures,
            }),
        }
    }

    /// Return the configured restriction-card name.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoader`` class example:
    ///
    /// >>> loader = hep.UfoLoader(restriction_name="massless")
    /// >>> assert loader.restriction_name == "massless"
    #[getter]
    fn restriction_name(&self) -> Option<String> {
        self.inner.options().restriction_name.clone()
    }

    /// Return whether model simplification is enabled.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoader`` class example:
    ///
    /// >>> loader = hep.UfoLoader(simplify_model=False)
    /// >>> assert not loader.simplify_model
    #[getter]
    fn simplify_model(&self) -> bool {
        self.inner.options().simplify_model
    }

    /// Return whether normalized Lorentz indices are wrapped.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoader`` class example:
    ///
    /// >>> loader = hep.UfoLoader(wrap_indices_in_lorentz_structures=True)
    /// >>> assert loader.wrap_indices_in_lorentz_structures
    #[getter]
    fn wrap_indices_in_lorentz_structures(&self) -> bool {
        self.inner.options().wrap_indices_in_lorentz_structures
    }

    /// Load through the caller's attached interpreter without changing Python globals.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``UfoLoader`` class example:
    ///
    /// >>> loaded = hep.UfoLoader().load("path/to/ufo_model")
    /// >>> model = loaded.model
    ///
    /// Parameters
    /// ----------
    /// path : str or os.PathLike
    ///     Directory containing the UFO Python modules.
    fn load(&self, py: Python<'_>, path: PathBuf) -> PyResult<PyLoadedModel> {
        self.inner
            .load(py, path)
            .map(|inner| PyLoadedModel { inner })
            .map_err(error::ufo)
    }
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyUfoLoadDiagnostics>()?;
    module.add_class::<PyLoadedModel>()?;
    module.add_class::<PyUfoLoader>()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::env;
    use std::ffi::CString;
    use std::path::PathBuf;

    use pyo3::types::PyDict;

    use super::*;
    use crate::display::tests as display_tests;

    const MODEL_JSON: &str = include_str!("../tests/fixtures/scalars_2p_3p.json");

    #[test]
    fn exposes_frozen_diagnostics_from_the_normalized_loader_output() {
        let crate_root = env::var_os("GAMMALOOP_WORKSPACE_ROOT")
            .or_else(|| env::var_os("NEXTEST_WORKSPACE_ROOT"))
            .map(|root| PathBuf::from(root).join("crates/feynkit-py"))
            .unwrap_or_else(|| {
                env::var_os("CARGO_MANIFEST_DIR")
                    .map(PathBuf::from)
                    .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")))
            });
        Python::initialize();
        Python::attach(|py| {
            let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
            crate::initialize_feynkit(&module).unwrap();
            let locals = PyDict::new(py);
            locals.set_item("fk", &module).unwrap();
            locals.set_item("MODEL_JSON", MODEL_JSON).unwrap();
            locals
                .set_item(
                    "MODEL_PATH",
                    crate_root
                        .join("tests/fixtures/scalars_2p_3p.json")
                        .to_string_lossy()
                        .as_ref(),
                )
                .unwrap();
            let code = CString::new(
                r#"
import sys
import types

class JsonValue:
    def __init__(self, value):
        self.value = value

    def to_json(self):
        return self.value

def load_model(**kwargs):
    return JsonValue(MODEL_JSON), JsonValue('{"mass_scalar_0":[2.5,0.0]}')

package = types.ModuleType("ufo_model_loader")
package.__path__ = []
common = types.ModuleType("ufo_model_loader.common")
common.DATA_PATH = "/unused"
sys.modules["ufo_model_loader.common"] = common
commands = types.ModuleType("ufo_model_loader.commands")
commands.load_model = load_model
package.commands = commands
sys.modules["ufo_model_loader"] = package
sys.modules["ufo_model_loader.commands"] = commands

loaded = fk.UfoLoader(
    restriction_name="massless",
    simplify_model=False,
    wrap_indices_in_lorentz_structures=False,
).load(MODEL_PATH)
diagnostics = loaded.diagnostics
assert isinstance(diagnostics, fk.ufo.UfoLoadDiagnostics)
assert str(diagnostics.source) == MODEL_PATH
assert diagnostics.restriction_name == "massless"
assert diagnostics.simplify_model is False
assert diagnostics.wrap_indices_in_lorentz_structures is False
assert diagnostics.order_count == 2
assert diagnostics.model_parameter_count == 12
assert diagnostics.particle_count == 3
assert diagnostics.propagator_count == 3
assert diagnostics.lorentz_structure_count == 2
assert diagnostics.coupling_count == 1
assert diagnostics.vertex_rule_count == 16
assert diagnostics.function_count == 0
assert diagnostics.form_factor_count == 0
assert diagnostics.parameter_value_count == 1

try:
    diagnostics.particle_count = 0
except AttributeError:
    pass
else:
    raise AssertionError("UfoLoadDiagnostics is mutable")

del sys.modules["ufo_model_loader.common"]
del sys.modules["ufo_model_loader.commands"]
del sys.modules["ufo_model_loader"]
"#,
            )
            .unwrap();

            py.run(&code, Some(&locals), Some(&locals)).unwrap();
        });
    }

    #[test]
    fn diagnostics_html_reports_every_nontrivial_count_and_option() {
        let diagnostics = PyUfoLoadDiagnostics {
            inner: UfoLoadDiagnostics {
                source: PathBuf::from("/models/<sm&ufo>"),
                options: UfoLoadOptions {
                    restriction_name: Some("no_b<mass>".to_owned()),
                    simplify_model: false,
                    wrap_indices_in_lorentz_structures: true,
                },
                order_count: 2,
                model_parameter_count: 12,
                particle_count: 3,
                propagator_count: 4,
                lorentz_structure_count: 5,
                coupling_count: 6,
                vertex_rule_count: 16,
                function_count: 7,
                form_factor_count: 0,
                parameter_value_count: 8,
            },
        };
        let html = diagnostics._repr_html_();
        display_tests::assert_well_formed(&html);
        display_tests::assert_theme_neutral(&html);
        assert!(html.contains("UFO import"), "{html}");
        assert!(html.contains("/models/&lt;sm&amp;ufo&gt;"), "{html}");
        assert!(html.contains("no_b&lt;mass&gt;"), "{html}");
        for (label, count) in [
            ("Particles", 3),
            ("Parameters", 12),
            ("Parameter values", 8),
            ("Couplings", 6),
            ("Coupling orders", 2),
            ("Vertex rules", 16),
            ("Lorentz structures", 5),
            ("Propagators", 4),
            ("Functions", 7),
        ] {
            let row = html
                .split("<tr>")
                .find(|row| row.contains(&format!(">{label}</th>")))
                .unwrap_or_else(|| panic!("missing {label}: {html}"));
            assert!(row.contains(&format!(">{count}</td>")), "{label}: {row}");
        }
        assert!(!html.contains("Form factors"), "{html}");
        for (label, value) in [("Simplified", "no"), ("Wrapped Lorentz indices", "yes")] {
            let row = html
                .split("<tr>")
                .find(|row| row.contains(&format!(">{label}</th>")))
                .unwrap_or_else(|| panic!("missing {label}: {html}"));
            assert!(row.contains(&format!(">{value}</td>")), "{label}: {row}");
        }
    }
}
