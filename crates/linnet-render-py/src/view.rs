//! Prepared native scenes provide static snapshots and optional live measurements.
use crate::PyErrExt;
use std::collections::BTreeMap;
use std::ffi::CString;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};

use linnest::svg::{LabelMetrics, LabelSource, Scene};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::sync::PyOnceLock;
use pyo3::types::{
    PyAny, PyAnyMethods, PyDict, PyDictMethods, PyList, PyListMethods, PyModule, PyTuple,
};
use pyo3::{pyclass, pymethods, Bound, Py, PyResult, Python};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;
use serde::Deserialize;
#[cfg(test)]
use serde_json::json;

use crate::data_assets::{STIX_TWO_MATH, STIX_TWO_MATH_LICENSE};
use crate::{typst_export, PyDiagramRender};

type SvgMap = Arc<dyn Fn(String) -> String + Send + Sync>;

enum Source {
    Scenes(Vec<Scene>),
    Views(Vec<PyDiagramView>),
    Captured(PyDiagramRender),
}

struct Completed {
    metrics: Vec<LabelMetrics>,
    snapshot: PyDiagramRender,
}

struct FontResource {
    css: String,
    key: String,
}

/// A resolved drawing with static exports and optional browser measurements.
///
/// Clones retain the same scenes, receipt identity, and completion cells. A
/// widget and its caller therefore observe the same completed snapshot. Each
/// freshly constructed view has a new identity; receipts belong to that view,
/// and a completed view rejects different measurements. SVG/HTML exports are
/// immutable snapshots and never trigger implicit remeasurement.
///
/// With the generic graph bindings installed:
///
/// >>> from symbolica.community.graph import DotCodec, Graph
/// >>> graph = Graph.from_dot("graph { a -- b }", DotCodec.topology())
/// >>> view = graph.render()
/// >>> static = view.snapshot()  # Complete static output with default settings.
/// >>> svg = static.to_svg()
/// >>> measured = view.measured(browser="chromium")  # Explicit Playwright capture.
/// >>> outlined = view.outlined()  # Optional typst-py vector labels.
/// >>> static.to_svg() == svg  # Earlier snapshots remain immutable.
/// True
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    module = "symbolica.community.graph",
    name = "DiagramView",
    frozen,
    skip_from_py_object
)]
#[derive(Clone)]
pub struct PyDiagramView {
    id: String,
    source: Arc<Source>,
    html_template: Option<String>,
    maps: Vec<SvgMap>,
    completed: Arc<OnceLock<Completed>>,
    vector: Arc<OnceLock<PyDiagramRender>>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Receipt {
    id: String,
    metrics: Vec<MeasuredLabel>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct MeasuredLabel {
    id: usize,
    width: f64,
    height: f64,
    baseline: f64,
}

impl PyDiagramView {
    fn new(source: Source, html_template: Option<String>) -> Self {
        static NEXT_ID: AtomicU64 = AtomicU64::new(1);
        Self {
            id: format!("linnet-view-{}", NEXT_ID.fetch_add(1, Ordering::Relaxed)),
            source: Arc::new(source),
            html_template,
            maps: Vec::new(),
            completed: Arc::new(OnceLock::new()),
            vector: Arc::new(OnceLock::new()),
        }
    }

    pub(crate) fn prepared(scenes: Vec<Scene>) -> Self {
        Self::new(Source::Scenes(scenes), None)
    }

    /// Collections retain child owners; their template slots contain child SVGs.
    ///
    /// See [`Self`] for an example. The collection gets its own receipt identity;
    /// its ordered probes recursively include all children. Completing it also
    /// completes those retained children. Construction itself is infallible;
    /// the result type is retained as part of the external rendering API.
    pub fn from_views(views: Vec<Self>, html_template: Option<String>) -> PyResult<Self> {
        Ok(Self::new(Source::Views(views), html_template))
    }

    /// Include a captured render without reconstructing or measuring its geometry.
    ///
    /// ```no_run
    /// use linnet_render_py::{PyDiagramRender, PyDiagramView};
    /// # fn captured(snapshot: PyDiagramRender) {
    /// let view = PyDiagramView::from_render(snapshot);
    /// assert!(view.diagrams().is_empty());
    /// # }
    /// ```
    #[must_use]
    pub fn from_render(snapshot: PyDiagramRender) -> Self {
        Self::new(Source::Captured(snapshot), None)
    }

    /// Slots are `<!--linnet-svg-0-->`, `<!--linnet-svg-1-->`, and so on.
    /// Existing snapshots are reframed without rerunning layout or measurement.
    /// Other clones retain their original wrappers.
    ///
    /// ```no_run
    /// use linnet_render_py::PyDiagramView;
    /// # fn wrap(view: PyDiagramView) {
    /// let view = view.with_html("<figure><!--linnet-svg-0--></figure>".into());
    /// # }
    /// ```
    ///
    /// # Panics
    /// Panics if a completed collection lacks its completed child snapshots;
    /// that would violate the collection completion invariant.
    #[must_use]
    pub fn with_html(mut self, template: String) -> Self {
        self.html_template = Some(template);
        let previous = self.completed.get().map(|done| Completed {
            metrics: done.metrics.clone(),
            snapshot: self.reframe(done.snapshot.clone(), false),
        });
        let vector = self
            .vector
            .get()
            .map(|snapshot| self.reframe(snapshot.clone(), true));
        self.completed = Arc::new(OnceLock::new());
        self.vector = Arc::new(OnceLock::new());
        if let Some(done) = previous {
            let _ = self.completed.set(done);
        }
        if let Some(snapshot) = vector {
            let _ = self.vector.set(snapshot);
        }
        self
    }

    /// Configure an owned SVG transformation before either completion route runs.
    ///
    /// ```no_run
    /// use linnet_render_py::PyDiagramView;
    /// use pyo3::PyResult;
    /// # fn style(view: PyDiagramView) -> PyResult<PyDiagramView> {
    /// view.map_svg(|svg| svg.replacen("<svg ", "<svg class=\"highlighted\" ", 1))
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns `ValueError` if this view is already measured or outlined. The
    /// transformation must preserve SVG validity and any geometry it needs.
    pub fn map_svg(
        mut self,
        f: impl Fn(String) -> String + Send + Sync + 'static,
    ) -> PyResult<Self> {
        if self.completed.get().is_some() || self.vector.get().is_some() {
            return Err(PyValueError::new_err(
                "configure SVG styling before measurement or outlined export",
            ));
        }
        self.maps.push(Arc::new(f));
        self.completed = Arc::new(OnceLock::new());
        self.vector = Arc::new(OnceLock::new());
        Ok(self)
    }

    // Changing an HTML wrapper never repeats native layout or label compilation.
    fn reframe(&self, snapshot: PyDiagramRender, vector: bool) -> PyDiagramRender {
        if let Source::Views(views) = self.source.as_ref() {
            let diagrams = views
                .iter()
                .map(|view| {
                    if vector {
                        view.vector
                            .get()
                            .expect("an outlined collection has outlined every child")
                            .clone()
                    } else {
                        view.completed
                            .get()
                            .expect("a measured collection has completed every child")
                            .snapshot
                            .clone()
                    }
                })
                .collect();
            return self
                .present(diagrams, true)
                .expect("reframing captured pages does not compile or measure them");
        }
        let html = self
            .html_template
            .as_ref()
            .expect("with_html installs a template before reframing")
            .replace("<!--linnet-svg-0-->", &snapshot.pages().join("\n"));
        snapshot.with_html(html)
    }

    fn labels<'a>(&'a self, labels: &mut Vec<&'a LabelSource>) {
        match self.source.as_ref() {
            Source::Scenes(scenes) => {
                for scene in scenes {
                    labels.extend(scene.title.iter().chain(&scene.pages));
                }
            }
            Source::Views(views) => {
                for view in views {
                    view.labels(labels);
                }
            }
            Source::Captured(_) => {}
        }
    }

    // Templates are trusted Rust-authored controls, before label substitution.
    fn templates<'a>(&'a self, templates: &mut Vec<&'a str>) {
        if let Some(template) = &self.html_template {
            templates.push(template);
        }
        if let Source::Views(views) = self.source.as_ref() {
            for view in views {
                view.templates(templates);
            }
        }
    }

    fn label_count(&self) -> usize {
        match self.source.as_ref() {
            Source::Scenes(scenes) => scenes
                .iter()
                .map(|scene| scene.pages.len() + usize::from(scene.title.is_some()))
                .sum(),
            Source::Views(views) => views.iter().map(Self::label_count).sum(),
            Source::Captured(_) => 0,
        }
    }

    fn font_resource(_py: Python<'_>) -> PyResult<&'static FontResource> {
        static FONT: OnceLock<FontResource> = OnceLock::new();
        if let Some(font) = FONT.get() {
            return Ok(font);
        }
        let bytes = STIX_TWO_MATH
            .bytes()
            .map_err(|error| PyRuntimeError::new_err(error.to_string()).with_rust_cause(&error))?;
        let encoded = encode_base64(&bytes);
        let css = format!(
            "/* {} */\n@font-face{{font-family:\"Linnet Offline Math\";src:url(\"data:font/woff2;base64,{encoded}\") format(\"woff2\");font-display:block}}\n.linnet-math-label,.linnet-math-label math{{font-family:\"Linnet Offline Math\";font-weight:400;font-style:normal;letter-spacing:normal}}",
            STIX_TWO_MATH_LICENSE,
        );
        // Include the rules as well as the font bytes in browser cache identity.
        let key = sha256_hex(css.as_bytes());
        let _ = FONT.set(FontResource { css, key });
        Ok(FONT.get().expect("font resource was initialized"))
    }

    fn python<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyModule>> {
        static MODULE: PyOnceLock<Py<PyModule>> = PyOnceLock::new();
        MODULE
            .get_or_try_init(py, || {
                let source =
                    CString::new(include_str!("view.py")).expect("Python source has no NUL");
                PyModule::from_code(
                    py,
                    &source,
                    c"linnet_diagram_view.py",
                    c"_linnet_diagram_view",
                )
                .map(Bound::unbind)
            })
            .map(|module| module.bind(py).clone())
    }

    fn receipt(&self, py: Python<'_>, value: &Bound<'_, PyDict>) -> PyResult<Vec<LabelMetrics>> {
        let json: String = py
            .import("json")?
            .call_method1("dumps", (value,))?
            .extract()?;
        let receipt: Receipt = serde_json::from_str(&json).map_err(|error| {
            PyValueError::new_err(format!("invalid label measurements: {error}"))
                .with_rust_cause(&error)
        })?;
        if receipt.id != self.id {
            return Err(PyValueError::new_err(
                "stale label measurements: request id does not match this view",
            ));
        }
        if receipt.metrics.len() != self.label_count() {
            return Err(PyValueError::new_err(
                "label measurements must cover every requested label exactly once",
            ));
        }
        receipt
            .metrics
            .into_iter()
            .enumerate()
            .map(|(index, label)| {
                if label.id != index {
                    return Err(PyValueError::new_err(
                        "label measurements must contain every label id in request order",
                    ));
                }
                let metrics = LabelMetrics {
                    width: label.width,
                    height: label.height,
                    baseline: label.baseline,
                };
                metrics.validate().map_err(|error| {
                    PyValueError::new_err(error.to_string()).with_rust_cause(&error)
                })?;
                Ok(metrics)
            })
            .collect()
    }

    fn complete(
        &self,
        py: Python<'_>,
        metrics: &[LabelMetrics],
        css: &str,
    ) -> PyResult<PyDiagramRender> {
        if self.completed.get().is_none() {
            let snapshot = self.capture(py, Some(metrics), css)?;
            // Callbacks can reenter completion. The first published snapshot
            // wins, and every caller must observe that same immutable result.
            let _ = self.completed.set(Completed {
                metrics: metrics.to_vec(),
                snapshot,
            });
        }
        let done = self
            .completed
            .get()
            .expect("this call or a reentrant/concurrent caller published completion");
        if done.metrics.as_slice() != metrics {
            return Err(PyValueError::new_err(
                "view already has different label measurements; create a new view to measure again",
            ));
        }
        Ok(done.snapshot.clone())
    }

    fn capture(
        &self,
        py: Python<'_>,
        metrics: Option<&[LabelMetrics]>,
        css: &str,
    ) -> PyResult<PyDiagramRender> {
        self.capture_inner(py, metrics, css, false)
    }

    fn capture_inner(
        &self,
        py: Python<'_>,
        metrics: Option<&[LabelMetrics]>,
        css: &str,
        widget_compact: bool,
    ) -> PyResult<PyDiagramRender> {
        let mut offset = 0;
        let (diagrams, collection) = match self.source.as_ref() {
            Source::Scenes(scenes) => {
                let mut figures = Vec::with_capacity(scenes.len());
                for scene in scenes {
                    let count = scene.pages.len() + usize::from(scene.title.is_some());
                    let typeset = if let Some(metrics) = metrics {
                        scene
                            .typeset_mathml(&metrics[offset..offset + count])
                            .map_err(|error| {
                                PyValueError::new_err(error.to_string()).with_rust_cause(&error)
                            })?
                    } else if count == 0 {
                        scene.typeset(&[]).map_err(|error| {
                            PyValueError::new_err(error.to_string()).with_rust_cause(&error)
                        })?
                    } else {
                        let source = scene.label_document().map_err(|error| {
                            PyValueError::new_err(error.to_string()).with_rust_cause(&error)
                        })?;
                        let pages = typst_export::compile_sources(
                            py,
                            &BTreeMap::from([("main.typ".into(), source.into_bytes())]),
                            "svg",
                        )?
                        .into_iter()
                        .map(|bytes| {
                            String::from_utf8(bytes).map_err(|error| {
                                PyRuntimeError::new_err(error.to_string()).with_rust_cause(&error)
                            })
                        })
                        .collect::<PyResult<Vec<_>>>()?;
                        scene.typeset(&pages).map_err(|error| {
                            PyValueError::new_err(error.to_string()).with_rust_cause(&error)
                        })?
                    };
                    offset += count;
                    let svg = scene.render(&typeset).map_err(PyRuntimeError::new_err)?;
                    // Identity, focus and selection belong to each channel's SVG.
                    // The combined outer viewport must not own their targets.
                    let decorated = if widget_compact {
                        Scene::interactive_svg_widget(&svg)
                    } else {
                        Scene::interactive_svg(&svg)
                    }
                    .map_err(PyRuntimeError::new_err)?;
                    figures.push(decorated);
                }
                let mut svg = Scene::combine_svgs(&figures).map_err(PyRuntimeError::new_err)?;
                if scenes.len() > 1 {
                    svg = svg.replacen(
                        "<svg ",
                        "<svg style=\"display:block;max-width:100%;height:auto\" ",
                        1,
                    );
                }
                if !css.is_empty() && !widget_compact {
                    svg = svg.replacen(
                        '>',
                        &format!("><style data-linnet-font=\"true\"><![CDATA[{css}]]></style>"),
                        1,
                    );
                }
                (
                    vec![PyDiagramRender::new(
                        svg.clone(),
                        format!("<figure>{svg}</figure>"),
                    )],
                    false,
                )
            }
            Source::Views(views) => {
                let mut diagrams = Vec::with_capacity(views.len());
                for view in views {
                    let count = view.label_count();
                    diagrams.push(if let Some(metrics) = metrics {
                        if widget_compact {
                            view.capture_inner(
                                py,
                                Some(&metrics[offset..offset + count]),
                                "",
                                true,
                            )?
                        } else {
                            view.complete(py, &metrics[offset..offset + count], css)?
                        }
                    } else {
                        view.outlined(py)?
                    });
                    offset += count;
                }
                (diagrams, true)
            }
            Source::Captured(snapshot) => {
                if metrics.is_none()
                    && snapshot
                        .pages()
                        .iter()
                        .any(|page| page.contains("linnet-math-label"))
                {
                    return Err(PyValueError::new_err("captured MathML pages have no retained scene for outlining; call outlined() on their original DiagramView"));
                }
                (vec![snapshot.clone()], false)
            }
        };
        self.present(diagrams, collection)
    }

    // Estimates never publish completion, including for retained child views.
    fn estimated(&self, py: Python<'_>) -> PyResult<PyDiagramRender> {
        if let Some(done) = self.completed.get() {
            return Ok(done.snapshot.clone());
        }
        let mut labels = Vec::new();
        self.labels(&mut labels);
        let metrics = labels
            .iter()
            .map(|label| {
                label.estimated_metrics().map_err(|error| {
                    PyValueError::new_err(error.to_string()).with_rust_cause(&error)
                })
            })
            .collect::<PyResult<Vec<_>>>()?;
        let css = if metrics.is_empty() {
            ""
        } else {
            &Self::font_resource(py)?.css
        };
        self.capture(py, Some(&metrics), css)
    }

    /// Render static escaped-MathML output without invoking optional Typst outlining.
    ///
    /// Reuses an existing browser measurement when present and never publishes
    /// completion for pending views or child views.
    ///
    /// # Errors
    /// Propagates label estimation, bundled font loading, or rendering errors.
    pub fn estimated_render(&self, py: Python<'_>) -> PyResult<PyDiagramRender> {
        if let Some(done) = self.completed.get() {
            return Ok(done.snapshot.clone());
        }
        if let Source::Views(views) = self.source.as_ref() {
            let diagrams = views
                .iter()
                .map(|view| view.estimated_render(py))
                .collect::<PyResult<Vec<_>>>()?;
            return self.present(diagrams, true);
        }
        self.estimated(py)
    }

    fn present(
        &self,
        diagrams: Vec<PyDiagramRender>,
        collection: bool,
    ) -> PyResult<PyDiagramRender> {
        let diagrams = diagrams
            .into_iter()
            .map(|mut diagram| {
                for map in &self.maps {
                    diagram = diagram.map_svg(|svg| map(svg))?;
                }
                Ok(diagram)
            })
            .collect::<PyResult<Vec<_>>>()?;
        let html = if let Some(template) = &self.html_template {
            let mut html = template.clone();
            for (index, diagram) in diagrams.iter().enumerate() {
                html = html.replace(
                    &format!("<!--linnet-svg-{index}-->"),
                    &diagram.pages().join("\n"),
                );
            }
            html
        } else {
            diagrams
                .iter()
                .map(PyDiagramRender::to_html)
                .collect::<PyResult<Vec<_>>>()?
                .join("\n")
        };
        if collection {
            PyDiagramRender::from_diagrams(diagrams, html)
        } else {
            Ok(diagrams
                .into_iter()
                .next()
                .expect("one captured drawing")
                .with_html(html))
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyDiagramView {
    /// Configured child views for a collection, retaining their original scenes.
    /// See [`Self`] for an example. Returned clones share child completion state.
    #[getter]
    pub fn diagrams(&self) -> Vec<PyDiagramView> {
        match self.source.as_ref() {
            Source::Views(views) => views.clone(),
            _ => Vec::new(),
        }
    }

    /// The exact ordered MathML probes, fixed font, and receipt identity.
    ///
    /// See [`Self`] for the measurement lifecycle. A receipt must echo this
    /// request's `id` and contain one finite, nonnegative rectangle per label in
    /// request order. All dimensions and the baseline are SVG user units (points).
    ///
    /// # Errors
    /// Returns a Python error if bundled font loading, hashing, or request
    /// serialization fails. No browser or notebook dependency is imported here.
    pub fn measurement_request(&self, py: Python<'_>) -> PyResult<Py<PyDict>> {
        let mut labels = Vec::new();
        self.labels(&mut labels);
        let label_items = PyList::empty(py);
        for (id, source) in labels.iter().enumerate() {
            let item = PyDict::new(py);
            item.set_item("id", id)?;
            item.set_item("mathml", &source.mathml)?;
            label_items.append(item)?;
        }
        let font = if labels.is_empty() {
            None
        } else {
            Some(Self::font_resource(py)?)
        };
        let font_style = PyDict::new(py);
        font_style.set_item("fontFamily", "Linnet Offline Math")?;
        font_style.set_item("fontSize", "9px")?;
        font_style.set_item("lineHeight", "1")?;
        font_style.set_item("whiteSpace", "nowrap")?;
        font_style.set_item("fontWeight", "400")?;
        font_style.set_item("fontStyle", "normal")?;
        font_style.set_item("letterSpacing", "normal")?;

        let request = PyDict::new(py);
        request.set_item("id", &self.id)?;
        request.set_item("labels", label_items)?;
        request.set_item("font_css", font.map_or("", |font| font.css.as_str()))?;
        request.set_item("font_key", font.map_or("", |font| font.key.as_str()))?;
        request.set_item("font_style", font_style)?;
        request.set_item("coordinate_system", "svg-user-units")?;
        Ok(request.unbind())
    }

    /// Obtain a completed immutable snapshot, or explicitly measure using Chromium.
    ///
    /// See [`Self`] for an example. Calling without arguments reuses completion;
    /// pending labels need either an external receipt or explicit browser mode.
    /// The same receipt is idempotent, including through a retained clone.
    /// Notebook widgets allow 15 seconds for font-resource transfer, followed by
    /// a separate five-second browser layout deadline. Explicit Chromium capture
    /// has the font inline and a five-second measurement deadline; expiry raises
    /// Python `TimeoutError`. Widgets retain static output on either timeout.
    ///
    /// Parameters
    /// ----------
    /// measurements : dict or None, optional
    ///     Receipt for this view's `measurement_request()`: a dictionary with the request's
    ///     `"id"` and a `"metrics"` list holding one `{"id", "width", "height", "baseline"}`
    ///     entry per requested label, in request order, in SVG user units. Sizes are finite
    ///     and non-negative and `baseline` is at most `height`. `None` uses an earlier
    ///     completion or `browser`.
    /// browser : {'chromium'} or None, optional
    ///     Measure pending labels in headless Chromium. It cannot be combined with
    ///     `measurements`.
    ///
    /// Returns
    /// -------
    /// DiagramRender
    ///     The completed snapshot; later calls return the same snapshot.
    ///
    /// # Errors
    /// Returns `ValueError` for conflicting arguments, an unsupported browser,
    /// stale/malformed receipts, changed measurements, or invalid label sources.
    /// Returns `RuntimeError` while measurement is pending or native rendering
    /// fails. Optional browser setup and execution errors propagate as Python
    /// errors. Failed capture does not publish this view's completed snapshot;
    /// child views already completed remain independently usable.
    #[pyo3(signature = (measurements=None, *, browser=None))]
    pub fn measured(
        &self,
        py: Python<'_>,
        measurements: Option<&Bound<'_, PyDict>>,
        browser: Option<&str>,
    ) -> PyResult<PyDiagramRender> {
        if measurements.is_some() && browser.is_some() {
            return Err(PyValueError::new_err(
                "pass measurements or browser, not both",
            ));
        }
        if let Some(browser) = browser {
            if browser != "chromium" {
                return Err(PyValueError::new_err(
                    "the headless measurement browser must be 'chromium'",
                ));
            }
        }
        let metrics = if let Some(measurements) = measurements {
            self.receipt(py, measurements)?
        } else if let Some(done) = self.completed.get() {
            return Ok(done.snapshot.clone());
        } else if self.label_count() == 0 {
            Vec::new()
        } else if browser.is_some() {
            let request = self.measurement_request(py)?;
            let receipt =
                Self::python(py)?.call_method1("headless", (request, include_str!("view.js")))?;
            self.receipt(py, receipt.cast::<PyDict>()?)?
        } else {
            return Err(PyRuntimeError::new_err("diagram measurement is pending; display this view in a live notebook, pass measurement_request() results to measured(measurements=...), or explicitly use measured(browser='chromium')"));
        };
        let css = if metrics.is_empty() {
            ""
        } else {
            Self::font_resource(py)?.css.as_str()
        };
        self.complete(py, &metrics, css)
    }

    /// Outline labels with the optional Python Typst compiler; no browser is used.
    ///
    /// See [`Self`] for an example. The vector snapshot has its own completion
    /// cell, shared by clones, and never changes an existing measured export.
    ///
    /// # Errors
    /// Returns `ValueError` if labels lack Typst sources or captured MathML has
    /// no retained scene, `ImportError` if the optional `typst` package is absent,
    /// or a Python error on compilation/rendering failure. Compiler exceptions
    /// retain their Python cause via [`typst_export::compile_sources`].
    pub fn outlined(&self, py: Python<'_>) -> PyResult<PyDiagramRender> {
        if self.vector.get().is_none() {
            let snapshot = self.capture(py, None, "")?;
            let _ = self.vector.set(snapshot);
        }
        Ok(self
            .vector
            .get()
            .expect("this call or a reentrant/concurrent caller published outlined completion")
            .clone())
    }

    /// Static export owner: completed measurement, optional Typst, then estimates.
    ///
    /// Estimates use [`LabelSource::estimated_metrics`] at the request's fixed
    /// 9px STIX style. They never complete measurement; a later receipt replaces
    /// them. See [`Self::to_svg`] for an export example.
    ///
    /// Parameters
    /// ----------
    /// browser : {'chromium'} or None, optional
    ///     Measure pending labels in headless Chromium, as `measured(browser=...)` does.
    ///     `None` uses a completed measurement, then outlined Typst labels when the optional
    ///     `typst` package is available, then estimated label sizes.
    ///
    /// Returns
    /// -------
    /// DiagramRender
    ///     The static snapshot.
    ///
    /// # Errors
    /// Propagates label validation, optional compiler, and rendering errors.
    #[pyo3(signature = (*, browser=None))]
    pub fn snapshot(&self, py: Python<'_>, browser: Option<&str>) -> PyResult<PyDiagramRender> {
        if browser.is_some() || self.completed.get().is_some() || self.label_count() == 0 {
            return self.measured(py, None, browser);
        }
        // Each child keeps the same precedence, including a measured child
        // alongside pending or already captured siblings.
        if let Source::Views(views) = self.source.as_ref() {
            let diagrams = views
                .iter()
                .map(|view| view.snapshot(py, None))
                .collect::<PyResult<Vec<_>>>()?;
            return self.present(diagrams, true);
        }
        if Self::python(py)?
            .call_method1("available", ("typst",))?
            .extract::<bool>()?
        {
            self.outlined(py)
        } else {
            self.estimated(py)
        }
    }

    /// Return a static single-page SVG; see [`Self`] for an example.
    ///
    /// # Errors
    /// Propagates [`Self::snapshot`] errors and rejects multipage snapshots.
    pub fn to_svg(&self, py: Python<'_>) -> PyResult<String> {
        self.snapshot(py, None)?.to_svg()
    }
    /// Return independent strings for all static pages; see [`Self`].
    ///
    /// # Errors
    /// Propagates [`Self::snapshot`] errors.
    pub fn to_svg_pages(&self, py: Python<'_>) -> PyResult<Vec<String>> {
        self.snapshot(py, None)?.to_svg_pages()
    }
    /// Internal compact HTML renderer for live Marimo widgets (omits embedded
    /// font CSS and interactive JS/CSS runtime, deduplicates detail payloads,
    /// and never mutates `self.completed` on optimistic previews).
    #[pyo3(name = "_widget_html", signature = (measurements=None))]
    pub fn widget_html(
        &self,
        py: Python<'_>,
        measurements: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<String> {
        if let Some(measurements) = measurements {
            let metrics = self.receipt(py, measurements)?;
            return self.capture_inner(py, Some(&metrics), "", true)?.to_html();
        }
        if let Some(done) = self.completed.get() {
            return self
                .capture_inner(py, Some(&done.metrics), "", true)?
                .to_html();
        }
        if self.label_count() == 0 {
            return self.capture_inner(py, Some(&[]), "", true)?.to_html();
        }
        let mut labels = Vec::new();
        self.labels(&mut labels);
        let metrics = labels
            .iter()
            .map(|label| {
                label.estimated_metrics().map_err(|error| {
                    PyValueError::new_err(error.to_string()).with_rust_cause(&error)
                })
            })
            .collect::<PyResult<Vec<_>>>()?;
        self.capture_inner(py, Some(&metrics), "", true)?.to_html()
    }

    /// Return static HTML with its shared font resource; see [`Self`].
    ///
    /// # Errors
    /// Propagates [`Self::snapshot`] errors.
    pub fn to_html(&self, py: Python<'_>) -> PyResult<String> {
        self.snapshot(py, None)?.to_html()
    }
    /// Save a static snapshot, selecting the format by suffix.
    ///
    /// >>> from symbolica.community.graph import DotCodec, Graph
    /// >>> view = Graph.from_dot("graph { a -- b }", DotCodec.topology()).render()
    /// >>> path = view.save("diagram.svg")
    ///
    /// Parameters
    /// ----------
    /// output : str or os.PathLike[str]
    ///     Destination file; its suffix (`.svg`, `.html`, `.typ`, `.pdf` or `.png`) selects
    ///     the format, as in `DiagramRender.save`.
    ///
    /// Returns
    /// -------
    /// pathlib.Path
    ///     The written path, `output`.
    ///
    /// # Errors
    /// Propagates [`Self::snapshot`] errors, filesystem/export errors, and
    /// invalid format/page-count errors. PDF/PNG need an outlined snapshot.
    pub fn save(&self, py: Python<'_>, output: PathBuf) -> PyResult<PathBuf> {
        Py::new(py, self.snapshot(py, None)?)?
            .call_method1(py, "save", (output,))?
            .extract(py)
    }

    /// Optional notebook dependencies are imported only when displaying a view.
    /// The widget retains a clone of the backend owner until it is closed.
    ///
    /// >>> from symbolica.community.graph import DotCodec, Graph
    /// >>> view = Graph.from_dot("graph { a -- b }", DotCodec.topology()).render()
    /// >>> widget = view.widget()  # Requires anywidget in this environment.
    ///
    /// # Errors
    /// Propagates font/request errors and Python import or widget setup errors.
    pub fn widget(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let (request, completed, scripts) = self.widget_inputs(py, true)?;
        Self::python(py)?
            .call_method1(
                "widget",
                (
                    Py::new(py, self.clone())?,
                    request,
                    include_str!("view.js"),
                    completed,
                    scripts,
                ),
            )
            .map(Bound::unbind)
    }

    /// Static Jupyter bundle with an optional widget, respecting MIME filters.
    /// See [`Self::widget`] for explicit notebook construction.
    ///
    /// # Errors
    /// Propagates widget setup and Python MIME protocol errors.
    #[pyo3(signature = (include=None, exclude=None))]
    pub fn _repr_mimebundle_(
        &self,
        py: Python<'_>,
        include: Option<Vec<String>>,
        exclude: Option<Vec<String>>,
    ) -> PyResult<Py<PyAny>> {
        let wanted = |mime: &str| {
            include
                .as_ref()
                .is_none_or(|values| values.iter().any(|value| value == mime))
                && !exclude
                    .as_ref()
                    .is_some_and(|values| values.iter().any(|value| value == mime))
        };
        let bundle = PyDict::new(py);
        let snapshot = self.snapshot(py, None)?;
        if wanted("text/plain") {
            bundle.set_item("text/plain", self.__repr__())?;
        }
        if wanted("text/html") {
            bundle.set_item("text/html", snapshot.to_html()?)?;
        }
        if wanted("image/svg+xml") && snapshot.pages().len() == 1 {
            bundle.set_item("image/svg+xml", snapshot.to_svg()?)?;
        }
        if wanted("application/vnd.jupyter.widget-view+json")
            && Self::python(py)?
                .call_method1("available", ("anywidget",))?
                .extract::<bool>()?
        {
            let live = self.widget(py)?.call_method0(py, "_repr_mimebundle_")?;
            let live = if live.bind(py).is_instance_of::<PyTuple>() {
                live.bind(py).get_item(0)?
            } else {
                live.bind(py).clone()
            };
            let live = live.cast::<PyDict>()?;
            if let Some(value) = live.get_item("application/vnd.jupyter.widget-view+json")? {
                bundle.set_item("application/vnd.jupyter.widget-view+json", value)?;
            }
        }
        Ok(bundle.into_any().unbind())
    }

    /// Marimo adapter: retained widget when available, otherwise isolated HTML.
    /// See [`Self::widget`] for explicit widget construction.
    ///
    /// # Errors
    /// Propagates widget errors and missing/failed Marimo imports or adapters.
    pub fn _display_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let marimo = py.import("marimo")?;
        if Self::python(py)?
            .call_method1("available", ("anywidget",))?
            .extract::<bool>()?
        {
            marimo
                .getattr("ui")?
                .call_method1("anywidget", (self.widget(py)?,))
                .map(Bound::unbind)
        } else if Self::python(py)?
            .call_method0("marimo_comm_available")?
            .extract::<bool>()?
        {
            // Live Marimo sessions run browser measurement immediately; skip the
            // redundant Pass #1 estimated layout + throwaway SVG when pending.
            let include_estimated = self.completed.get().is_some() || self.label_count() == 0;
            let (request, completed, scripts) =
                self.widget_inputs_compact(py, include_estimated)?;
            Self::python(py)?
                .call_method1(
                    "marimo_widget",
                    (
                        Py::new(py, self.clone())?,
                        request,
                        include_str!("view.js"),
                        completed,
                        scripts,
                        include_str!("../../linnest/src/svg/interactive.js"),
                        include_str!("../../linnest/src/svg/interactive.css"),
                    ),
                )
                .map(Bound::unbind)
        } else {
            // Interactive SVG controls mutate their document. Keep those
            // mutations outside Marimo's React-owned output tree on reruns.
            Self::python(py)?
                .call_method1("iframe", (self.to_html(py)?, include_str!("iframe.js")))
                .map(Bound::unbind)
        }
    }
    /// Marimo MIME hook for [`Self::_display_`]; see [`Self::widget`].
    ///
    /// # Errors
    /// Propagates display adapter and Python MIME protocol errors.
    pub fn _mime_(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        self._display_(py)?.call_method0(py, "_mime_")
    }
    fn __repr__(&self) -> &'static str {
        if self.completed.get().is_some() {
            "DiagramView(measured)"
        } else {
            "DiagramView(awaiting browser measurement)"
        }
    }
}

impl PyDiagramView {
    fn widget_inputs(
        &self,
        py: Python<'_>,
        include_estimated: bool,
    ) -> PyResult<(Py<PyDict>, Option<String>, Py<PyAny>)> {
        let completed = if include_estimated {
            Some(self.to_html(py)?)
        } else {
            None
        };
        let request = self.measurement_request(py)?;
        request
            .bind(py)
            .set_item("pending", self.completed.get().is_none())?;
        // Captured children can already contain MathML without pending probes.
        if completed
            .as_ref()
            .is_some_and(|html| html.contains("<style data-linnet-font=\"true\">"))
        {
            let font = Self::font_resource(py)?;
            request.bind(py).set_item("font_css", &font.css)?;
            request.bind(py).set_item("font_key", &font.key)?;
        }
        let mut templates = Vec::new();
        self.templates(&mut templates);
        let scripts = Self::python(py)?
            .call_method1(
                "scripts",
                (
                    templates,
                    include_str!("../../linnest/src/svg/interactive.js"),
                ),
            )?
            .unbind();
        Ok((request, completed, scripts))
    }

    /// Compact inputs for `marimo_widget`: uses compact widget HTML (no font or
    /// interactive JS/CSS embedded) and puts only template-specific scripts in
    /// `scripts` (the shared interactive JS/CSS runtime is cached by hash).
    fn widget_inputs_compact(
        &self,
        py: Python<'_>,
        include_completed: bool,
    ) -> PyResult<(Py<PyDict>, Option<String>, Py<PyAny>)> {
        let completed = if include_completed {
            Some(self.widget_html(py, None)?)
        } else {
            None
        };
        let request = self.measurement_request(py)?;
        request
            .bind(py)
            .set_item("pending", self.completed.get().is_none())?;
        if completed
            .as_ref()
            .is_some_and(|html| html.contains("linnet-math-label"))
            && request
                .bind(py)
                .get_item("font_key")?
                .and_then(|v| v.extract::<String>().ok())
                .unwrap_or_default()
                .is_empty()
        {
            let font = Self::font_resource(py)?;
            request.bind(py).set_item("font_css", &font.css)?;
            request.bind(py).set_item("font_key", &font.key)?;
        }
        let mut templates = Vec::new();
        self.templates(&mut templates);
        let scripts = Self::python(py)?
            .call_method1("scripts", (templates, ""))?
            .unbind();
        Ok((request, completed, scripts))
    }
}

fn encode_base64(input: &[u8]) -> String {
    const TABLE: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(input.len().div_ceil(3) * 4);
    for chunk in input.chunks(3) {
        let b0 = u32::from(chunk[0]);
        let b1 = chunk.get(1).copied().map_or(0, u32::from);
        let b2 = chunk.get(2).copied().map_or(0, u32::from);
        let triple = (b0 << 16) | (b1 << 8) | b2;
        out.push(TABLE[((triple >> 18) & 0x3f) as usize] as char);
        out.push(TABLE[((triple >> 12) & 0x3f) as usize] as char);
        out.push(if chunk.len() > 1 {
            TABLE[((triple >> 6) & 0x3f) as usize] as char
        } else {
            '='
        });
        out.push(if chunk.len() > 2 {
            TABLE[(triple & 0x3f) as usize] as char
        } else {
            '='
        });
    }
    out
}

fn sha256_hex(input: &[u8]) -> String {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let mut state: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    let bit_len = (input.len() as u64).wrapping_mul(8);
    let pad_len = (64 - (input.len() + 9) % 64) % 64;
    let total = input.len() + 1 + pad_len + 8;
    let mut padded = Vec::with_capacity(total);
    padded.extend_from_slice(input);
    padded.push(0x80);
    padded.resize(total - 8, 0);
    padded.extend_from_slice(&bit_len.to_be_bytes());

    let mut w = [0u32; 64];
    for block in padded.as_chunks::<64>().0 {
        for (slot, chunk) in w[..16].iter_mut().zip(block.as_chunks::<4>().0) {
            *slot = u32::from_be_bytes(*chunk);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = state;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let temp1 = h
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let temp2 = s0.wrapping_add(maj);
            h = g;
            g = f;
            f = e;
            e = d.wrapping_add(temp1);
            d = c;
            c = b;
            b = a;
            a = temp1.wrapping_add(temp2);
        }
        for (slot, delta) in state.iter_mut().zip([a, b, c, d, e, f, g, h]) {
            *slot = slot.wrapping_add(delta);
        }
    }
    let mut hex = String::with_capacity(64);
    for word in state {
        use std::fmt::Write;
        let _ = write!(hex, "{word:08x}");
    }
    hex
}

#[cfg(test)]
mod tests {
    use super::*;
    use linnest::svg::{Dash, Details, EdgeDrawing, NodeDrawing, Stroke};
    use roxmltree::Document;
    use std::sync::Weak;

    #[test]
    fn reentrant_completion_returns_the_first_published_snapshot() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            for mode in ["measured", "outlined"] {
                let owner = Arc::new(OnceLock::<Weak<PyDiagramView>>::new());
                let callback_owner = Arc::clone(&owner);
                let calls = Arc::new(AtomicU64::new(0));
                let callback_calls = Arc::clone(&calls);
                let svg = r#"<svg xmlns="http://www.w3.org/2000/svg"/>"#;
                let snapshot = PyDiagramRender::new(svg.into(), format!("<figure>{svg}</figure>"));
                let view = Arc::new(PyDiagramView::from_render(snapshot).map_svg(move |svg| {
                    let call = callback_calls.fetch_add(1, Ordering::Relaxed);
                    if call == 0 {
                        let view = callback_owner.get().unwrap().upgrade().unwrap();
                        Python::attach(|py| {
                            let snapshot = if mode == "measured" {
                                view.measured(py, None, None)
                            } else {
                                view.outlined(py)
                            }
                            .unwrap();
                            assert!(snapshot.to_svg().unwrap().contains("data-pass=\"1\""));
                        });
                    }
                    svg.replacen("<svg ", &format!("<svg data-pass=\"{call}\" "), 1)
                })?);
                assert!(owner.set(Arc::downgrade(&view)).is_ok());
                for _ in 0..2 {
                    let snapshot = if mode == "measured" {
                        view.measured(py, None, None)?
                    } else {
                        view.outlined(py)?
                    };
                    assert!(snapshot.to_svg()?.contains("data-pass=\"1\""));
                    assert!(!snapshot.to_svg()?.contains("data-pass=\"0\""));
                }
                assert_eq!(calls.load(Ordering::Relaxed), 2);
            }
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn reentrant_measurement_rejects_the_losing_receipt() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let prepared = channel_view(py, 1)?;
            let Source::Scenes(mut scenes) = Arc::try_unwrap(prepared.source).ok().unwrap() else {
                panic!("fixture must own prepared scenes");
            };
            scenes[0].title = Some(LabelSource::text("receipt"));
            // Explicit external-metrics fixtures exercise receipt conflict,
            // independently of browser/font setup.
            let first = LabelMetrics {
                width: 12.0,
                height: 9.0,
                baseline: 7.0,
            };
            let winner = LabelMetrics {
                width: 13.0,
                ..first
            };
            let owner = Arc::new(OnceLock::<Weak<PyDiagramView>>::new());
            let callback_owner = Arc::clone(&owner);
            let calls = AtomicU64::new(0);
            let view = Arc::new(PyDiagramView::prepared(scenes).map_svg(move |svg| {
                if calls.fetch_add(1, Ordering::Relaxed) == 0 {
                    let view = callback_owner.get().unwrap().upgrade().unwrap();
                    Python::attach(|py| view.complete(py, &[winner], "")).unwrap();
                }
                svg
            })?);
            assert!(owner.set(Arc::downgrade(&view)).is_ok());
            let Err(error) = view.complete(py, &[first], "") else {
                panic!("a different winning receipt must reject the losing call");
            };
            assert!(error.is_instance_of::<PyValueError>(py));
            assert!(error.to_string().contains("different label measurements"));
            assert_eq!(view.completed.get().unwrap().metrics, [winner]);
            let saved = view.measured(py, None, None)?.to_svg()?;
            assert_eq!(view.complete(py, &[winner], "")?.to_svg()?, saved);
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn measurement_request_uses_the_saved_svgs_local_font_and_coordinate_system() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            // The protocol is available without loading fonts or notebook tools.
            let view = PyDiagramView::prepared(Vec::new());
            let locals = PyDict::new(py);
            locals.set_item("request", view.measurement_request(py)?)?;
            py.run(
                cr#"
assert request['font_style']['fontSize'] == '9px'
assert request['font_style']['lineHeight'] == '1'
assert request['coordinate_system'] == 'svg-user-units'
assert 'points_per_css_pixel' not in request
assert request['labels'] == []
assert request['font_css'] == request['font_key'] == ''
"#,
                Some(&locals),
                Some(&locals),
            )?;
            Ok(())
        })
        .unwrap();
    }

    #[test]
    #[ignore = "requires the optional AnyWidget package and bundled font"]
    fn notebook_transport_reuses_its_class_and_preserves_complete_exports() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let original = channel_view(py, 1)?;
            let Source::Scenes(mut scenes) = Arc::try_unwrap(original.source).ok().unwrap() else {
                unreachable!()
            };
            scenes[0].title = Some(LabelSource::text("transport <font>"));
            let view = PyDiagramView::prepared(scenes);
            let request = view.measurement_request(py)?;
            let receipt = py.import("json")?.call_method1(
                "loads",
                (format!(
                    r#"{{"id":"{}","metrics":[{{"id":0,"width":80,"height":10,"baseline":8}}]}}"#,
                    view.id
                ),),
            )?;
            let snapshot = view.measured(py, Some(receipt.cast()?), None)?;
            let locals = PyDict::new(py);
            locals.set_item("request", request)?;
            locals.set_item("view", Py::new(py, view.clone())?)?;
            locals.set_item("widget", view.widget(py)?)?;
            locals.set_item("other", view.widget(py)?)?;
            locals.set_item("svg", snapshot.to_svg()?)?;
            locals.set_item("html", snapshot.to_html()?)?;
            locals.set_item("receipt", receipt)?;
            py.run(
                cr#"
import base64, hashlib, json
try:
    # AnyWidget adds an instance-specific trait subclass; its class owner is shared.
    assert type(widget).__base__ is type(other).__base__
    assert 'data:text/javascript;base64,' in widget._esm
    assert len(json.dumps(widget.request)) < 4096
    assert 'font_css' not in widget.request
    assert request['font_key'] == hashlib.sha256(request['font_css'].encode()).hexdigest()
    assert widget.font == other.font == {}
    widget._receive(widget, {'action': 'font', 'key': 'wrong'}, [])
    assert widget.font == {}
    widget._receive(widget, {'action': 'font', 'key': request['font_key']}, [])
    assert widget.font == {'key': request['font_key'], 'css': request['font_css']}
    block = '<style data-linnet-font="true"><![CDATA[' + request['font_css'] + ']]></style>'
    html_block = '<style data-linnet-font="true">' + request['font_css'] + '</style>'
    assert block in svg and html_block in html
    assert widget.rendered['html'] == html.replace(html_block, '')
    assert 'transport &lt;font&gt;' in widget.rendered['html']
    widget._receive(widget, {'action':'measure', 'measurements':receipt}, [])
    assert widget.rendered['html'] == html.replace(html_block, '')
    assert view.to_svg() == svg and view.to_html() == html
    # Exact owned-block removal preserves text and arbitrary other styles.
    literal = '<mtext>data-linnet-font="true"</mtext><style>mtext{color:red}</style>'
    assert widget._notebook_html(literal + block) == literal
    owner, comm = widget._view, widget.comm
    widget._receive(widget, {'action':'attach','view':'first'}, [])
    widget._receive(widget, {'action':'dispose','view':'first'}, [])
    assert widget._view is owner and widget.comm is comm
    assert widget._receive in widget._msg_callbacks.callbacks
finally:
    widget.close()
    other.close()
assert widget._view is None and widget._font_css == ''
"#,
                Some(&locals),
                Some(&locals),
            )?;
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn pure_rust_font_encoding_matches_python_stdlib() {
        assert_eq!(encode_base64(b""), "");
        assert_eq!(encode_base64(b"f"), "Zg==");
        assert_eq!(encode_base64(b"fo"), "Zm8=");
        assert_eq!(encode_base64(b"foo"), "Zm9v");
        assert_eq!(encode_base64(b"foobar"), "Zm9vYmFy");
        assert_eq!(
            sha256_hex(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
        assert_eq!(
            sha256_hex(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let font = PyDiagramView::font_resource(py)?;
            let expected_key: String = py
                .import("hashlib")?
                .call_method1("sha256", (font.css.as_bytes(),))?
                .call_method0("hexdigest")?
                .extract()?;
            assert_eq!(font.key, expected_key);
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn marimo_comm_displays_without_importing_anywidget() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let mut view = channel_view(py, 1)?;
            let Source::Scenes(scenes) = Arc::get_mut(&mut view.source).unwrap() else {
                unreachable!()
            };
            scenes[0].title = Some(LabelSource::text("g"));
            let locals = PyDict::new(py);
            locals.set_item("view", Py::new(py, view)?)?;
            PyDiagramView::python(py)?;
            py.run(
                cr#"
import sys
import types
from unittest.mock import patch

sent = []
callbacks = []
lifecycle = []

class FakeComm:
    def __init__(self, comm_id, comm_manager, target_name, data, buffers):
        self.comm_id = comm_id
        self.closed = False
        self.opened = (target_name, data)
        self._cb = None
    def on_msg(self, cb):
        self._cb = cb
        callbacks.append(cb)
    def send(self, data=None, buffers=None):
        sent.append((data, buffers))
    def close(self):
        self.closed = True

class FakeLifecycleItem:
    def __init__(self, comm):
        self.comm = comm

class FakeContextNotInitialized(Exception):
    pass

marimo_mod = types.ModuleType("marimo")
wrapped = []
def fake_ui_anywidget(widget):
    wrapped.append(widget)
    return types.SimpleNamespace(_mime_=lambda: ("text/html", f"<marimo-anywidget id='{widget._model_id}'/>"))
marimo_mod.ui = types.SimpleNamespace(anywidget=fake_ui_anywidget)

comm_mod = types.ModuleType("marimo._plugins.ui._impl.comm")
comm_mod.MarimoComm = FakeComm
init_mod = types.ModuleType("marimo._plugins.ui._impl.anywidget.init")
init_mod.WIDGET_COMM_MANAGER = object()
init_mod.CommLifecycleItem = FakeLifecycleItem
ctx_mod = types.ModuleType("marimo._runtime.context")
ctx_mod.ContextNotInitializedError = FakeContextNotInitialized
ctx_mod.get_context = lambda: types.SimpleNamespace(
    cell_lifecycle_registry=types.SimpleNamespace(add=lifecycle.append)
)

patched = {
    "anywidget": None,
    "ipywidgets": None,
    "IPython": None,
    "marimo": marimo_mod,
    "marimo._plugins": types.ModuleType("marimo._plugins"),
    "marimo._plugins.ui": types.ModuleType("marimo._plugins.ui"),
    "marimo._plugins.ui._impl": types.ModuleType("marimo._plugins.ui._impl"),
    "marimo._plugins.ui._impl.comm": comm_mod,
    "marimo._plugins.ui._impl.anywidget": types.ModuleType("marimo._plugins.ui._impl.anywidget"),
    "marimo._plugins.ui._impl.anywidget.init": init_mod,
    "marimo._runtime": types.ModuleType("marimo._runtime"),
    "marimo._runtime.context": ctx_mod,
}
with patch.dict(sys.modules, patched):
    mime = view._mime_()
    assert mime[0] == "text/html" and "marimo-anywidget" in mime[1]
    assert len(wrapped) == 1 and len(lifecycle) == 1
    w = wrapped[0]
    assert "measure" in w._esm
    assert w.request["pending"] is True
    assert w.rendered["html"]
    # Font request responds with a trait update over MarimoComm.
    w.comm._cb({"content": {"data": {"method": "custom", "content": {"action": "font", "key": w.request["font_key"]}}}, "buffers": []})
    assert sent[-1][0]["method"] == "update"
    assert sent[-1][0]["state"]["font"]["key"] == w.request["font_key"]
    w.close()
    assert w.comm.closed is True
"#,
                Some(&locals),
                Some(&locals),
            )?;
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn marimo_without_anywidget_isolates_interactive_output() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let html = "<figure><svg></svg><script>document.body.append('graph')</script></figure>";
            let snapshot = PyDiagramRender::new("<svg/>".into(), html.into());
            let view = PyDiagramView::from_render(snapshot);
            let locals = PyDict::new(py);
            locals.set_item("view", Py::new(py, view)?)?;
            locals.set_item("html", html)?;
            PyDiagramView::python(py)?;
            py.run(
                cr#"
import sys
from types import SimpleNamespace
from unittest.mock import patch

calls = []
def iframe(source):
    calls.append(source)
    def style(css):
        assert css == {'visibility': 'hidden'}
        return SimpleNamespace(_mime_=lambda: ('text/html', '<iframe>isolated</iframe>'))
    return SimpleNamespace(style=style)

# Deliberately provide no Html factory: raw interactive HTML in the React tree
# renders once but can break insertBefore when a reactive cell replaces it.
with patch.dict(sys.modules, {'anywidget': None, 'marimo': SimpleNamespace(iframe=iframe)}):
    assert view._display_()._mime_() == ('text/html', '<iframe>isolated</iframe>')
    assert view._mime_() == ('text/html', '<iframe>isolated</iframe>')
    assert calls[0] == calls[1]
    assert calls[0].startswith('<script>') and calls[0].endswith(html)
    assert 'DOMContentLoaded' in calls[0]
    assert view.to_html() == html
"#,
                Some(&locals),
                Some(&locals),
            )?;
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn estimated_empty_labels_remain_pending_and_static_without_anywidget() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let mut view = channel_view(py, 1)?;
            let Source::Scenes(scenes) = Arc::get_mut(&mut view.source).unwrap() else {
                unreachable!()
            };
            scenes[0].pages.push(LabelSource::text(""));
            scenes[0].nodes[0].label = Some(0);
            let locals = PyDict::new(py);
            locals.set_item("view", Py::new(py, view.clone())?)?;
            py.run(
                cr#"
import sys
from unittest.mock import patch
with patch.dict(sys.modules, {'anywidget': None, 'typst': None}):
    bundle = view._repr_mimebundle_()
    assert {'text/plain', 'text/html', 'image/svg+xml'} == set(bundle)
    assert '<svg' in view.to_svg() and '<svg' in view.to_html()
    assert set(view._repr_mimebundle_(include=['text/html'])) == {'text/html'}
    assert 'image/svg+xml' not in view._repr_mimebundle_(exclude=['image/svg+xml'])
"#,
                Some(&locals),
                Some(&locals),
            )?;
            assert!(view.completed.get().is_none());
            assert!(view.measured(py, None, None).is_err());
            let request = view.measurement_request(py)?;
            locals.set_item("request", request)?;
            py.run(
                cr#"
receipt = {'id': request['id'], 'metrics': [
    {'id': 0, 'width': 0, 'height': 0, 'baseline': 0}]}
view.measured(measurements=receipt)
assert '<svg' in view.to_svg()
"#,
                Some(&locals),
                Some(&locals),
            )?;
            assert!(view.completed.get().is_some());
            Ok(())
        })
        .unwrap();
    }

    #[test]
    #[ignore = "requires Playwright and installed Chromium"]
    fn notebook_empty_labels_measure_in_a_sandbox() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let mut view = channel_view(py, 1)?;
            let Source::Scenes(scenes) = Arc::get_mut(&mut view.source).unwrap() else { unreachable!() };
            scenes[0].title = Some(LabelSource::text(""));
            scenes[0].pages.push(LabelSource { mathml: String::new(), typst: Some("\"\"".into()) });
            scenes[0].nodes[0].label = Some(0);
            let locals = PyDict::new(py);
            locals.set_item("request", view.measurement_request(py)?)?;
            locals.set_item("javascript", include_str!("view.js"))?;
            py.run(cr#"
import os
from playwright.sync_api import sync_playwright
with sync_playwright() as driver:
    browser = driver.chromium.launch(executable_path=os.environ.get('LINNET_TEST_CHROMIUM'))
    try:
        page = browser.new_page()
        receipt = page.evaluate('''async ({request, javascript}) => {
            const frames = [];
            const create = document.createElement.bind(document);
            document.createElement = (...args) => {
                const element = create(...args);
                if (args[0] === 'iframe') frames.push(element);
                return element;
            };
            const url = URL.createObjectURL(new Blob([javascript], {type:'text/javascript'}));
            try {
                const module = await import(url);
                const receipt = await module.measure(request);
                if (!frames.length || frames.some(frame => frame.getAttribute('sandbox') !== 'allow-same-origin'))
                    throw new Error('measurement frame is not sandboxed');
                return receipt;
            } finally {
                document.createElement = create;
                URL.revokeObjectURL(url);
            }
        }''', {'request':request, 'javascript':javascript})
        assert len(receipt['metrics']) == 2
        assert all(metric['width'] == 0 for metric in receipt['metrics'])
    finally:
        browser.close()
"#, Some(&locals), Some(&locals))?;
            let receipt = locals.get_item("receipt")?.unwrap();
            view.measured(py, Some(receipt.cast()?), None)?;
            assert!(view.completed.get().is_some());
            Ok(())
        }).unwrap();
    }

    #[test]
    #[ignore = "requires the optional Typst compiler"]
    fn empty_label_outlining_retains_explicit_measurement_lifecycle() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let mut view = channel_view(py, 1)?;
            let Source::Scenes(scenes) = Arc::get_mut(&mut view.source).unwrap() else {
                unreachable!()
            };
            scenes[0].title = Some(LabelSource::text(""));
            scenes[0].pages.push(LabelSource::text(""));
            scenes[0].nodes[0].label = Some(0);
            let svg = view.outlined(py)?.to_svg()?;
            Document::parse(&svg).unwrap();
            assert!(view.completed.get().is_none());
            // A captured MathML sibling has no Typst source to recompile.
            // Static collections must preserve each child's snapshot choice.
            let captured = PyDiagramView::from_render(view.estimated(py)?);
            let collection = PyDiagramView::from_views(vec![captured, view], None)?;
            let snapshot = collection.snapshot(py, None)?;
            assert_eq!(snapshot.pages().len(), 2);
            assert_eq!(
                snapshot
                    .to_html()?
                    .matches("data:font/woff2;base64,")
                    .count(),
                1
            );
            assert!(collection.completed.get().is_none());
            Ok(())
        })
        .unwrap();
    }

    #[test]
    #[ignore = "requires Playwright and installed Chromium"]
    fn notebook_timeout_retains_the_static_snapshot() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let locals = PyDict::new(py);
            locals.set_item("javascript", include_str!("view.js"))?;
            py.run(cr#"
import os
from playwright.sync_api import sync_playwright
with sync_playwright() as driver:
    browser = driver.chromium.launch(executable_path=os.environ.get('LINNET_TEST_CHROMIUM'))
    try:
        page = browser.new_page()
        result = page.evaluate('''async javascript => {
            const url = URL.createObjectURL(new Blob([javascript], {type:'text/javascript'}));
            const element = document.createElement('div');
            document.body.append(element);
            let cleanup;
            try {
                const module = await import(url);
                const state = {
                    request: {id:'timeout', labels:[{id:0,mathml:'<mtext>x</mtext>'}],font_key:'unanswered'},
                    rendered: {id:'timeout',html:'<figure>Static snapshot survives timeout</figure>'},
                };
                const model = {get:name=>state[name],on(){},off(){},send(){}};
                const started = performance.now();
                const ready = new Promise(resolve => element.addEventListener('linnet:rendered', resolve, {once:true}));
                const rendering = module.default.render({model,el:element});
                // The layout timer must not expire while the font is in transit.
                await new Promise(resolve => setTimeout(resolve, 6000));
                const earlyFailure = element.querySelector('[role="alert"]')?.textContent;
                cleanup = await rendering;
                const event = await ready;
                return {text:event.detail.document.body.innerText,elapsed:performance.now()-started,earlyFailure};
            } finally {
                cleanup?.();
                element.remove();
                URL.revokeObjectURL(url);
            }
        }''', javascript)
        assert 'Static snapshot survives timeout' in result['text']
        assert result.get('earlyFailure') is None, result
        assert 14500 <= result['elapsed'] < 18000, result
    finally:
        browser.close()
"#, Some(&locals), Some(&locals))?;
            Ok(())
        }).unwrap();
    }

    fn channel_view(py: Python<'_>, count: usize) -> PyResult<PyDiagramView> {
        let stroke = Stroke {
            paint: "#333333".into(),
            width: 0.5,
            dash: Dash::Solid,
            round_cap: false,
        };
        let node = NodeDrawing {
            radius: 0.2,
            label_padding: None,
            label: None,
            rectangular: false,
            fill: "none".into(),
            literal_fill: false,
            stroke: stroke.clone(),
            details: Details::default(),
        };
        let scenes = (0..count).map(|_| Scene {
                graph: serde_json::from_value(json!({
                    "nodes": [{"index": 0}, {"index": 1}],
                    "edges": [{"id": 0, "source": {"node": 0, "id": 0}, "sink": {"node": 1, "id": 1}}],
                })).unwrap(),
                nodes: vec![node.clone(), node.clone()],
                edges: vec![EdgeDrawing {
                    stroke: stroke.clone(),
                    pattern: None,
                    flow: None,
                    momentum: false,
                    momentum_offset: EdgeDrawing::DEFAULT_MOMENTUM_OFFSET,
                    split_gap: 0.0,
                    label: None,
                    details: Details::default(),
                }],
                preamble: String::new(),
                title: None,
                pages: Vec::new(),
                layout: serde_json::from_value(json!({"layout-algo": "dot"})).unwrap(),
                layout_passes: Vec::new(),
                layout_edges: None,
                label_feedback: false,
                overlays: Default::default(),
            }).collect();
        PyDiagramView::from_scenes(py, scenes, None)
    }

    #[test]
    fn combined_channels_keep_separate_edge_identity_and_keyboard_focus() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let view = channel_view(py, 2)?;
            let svg = view.measured(py, None, None)?.to_svg()?;
            let document = Document::parse(&svg).unwrap();
            assert!(!document
                .root_element()
                .has_attribute("data-linnet-interactive"));
            assert!(document
                .root_element()
                .attribute("style")
                .unwrap()
                .contains("max-width:100%"));
            let owners = document
                .descendants()
                .filter(|node| node.has_attribute("data-linnet-interactive"))
                .collect::<Vec<_>>();
            assert_eq!(owners.len(), 2);
            for owner in owners {
                let targets = owner
                    .descendants()
                    .filter(|node| {
                        node.attribute("data-linnet-kind") == Some("edge")
                            && node.attribute("data-linnet-id") == Some("0")
                    })
                    .collect::<Vec<_>>();
                assert!(!targets.is_empty());
                assert_eq!(
                    targets
                        .iter()
                        .filter(|node| node.attribute("tabindex") == Some("0"))
                        .count(),
                    1
                );
                for target in targets {
                    assert_eq!(
                        target
                            .ancestors()
                            .find(|node| node.has_attribute("data-linnet-interactive")),
                        Some(owner)
                    );
                }
            }
            Ok(())
        })
        .unwrap();
    }

    #[test]
    #[ignore = "requires the optional AnyWidget package"]
    fn retained_widget_keeps_its_backend_owner_and_comm_after_detach() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let mut view = channel_view(py, 1)?;
            let Source::Scenes(scenes) = Arc::get_mut(&mut view.source).unwrap() else {
                unreachable!()
            };
            scenes[0].title = Some(LabelSource::text("remount"));
            let locals = PyDict::new(py);
            locals.set_item("widget", view.widget(py)?)?;
            py.run(
                cr#"
comm = widget.comm
assert comm is not None
handler = widget._receive
assert handler in widget._msg_callbacks.callbacks

def deliver(message):
    widget._msg_callbacks(widget, message, [])

try:
    deliver({'action': 'attach', 'view': 'first'})
    assert widget.request['pending'] is True
    receipt = {'id': widget.request['id'], 'metrics': [
        {'id': label['id'], 'width': 35, 'height': 19, 'baseline': 12}
        for label in widget.request['labels']
    ]}
    deliver({'action': 'measure', 'measurements': {**receipt, 'id': 'stale'}})
    assert widget.request['pending'] is True
    deliver({'action': 'measure', 'measurements': receipt})
    assert widget.request['pending'] is False
    html = widget.rendered['html']
    deliver({'action': 'dispose', 'view': 'first'})
    assert widget._views == set()
    assert widget.comm is comm
    assert widget._view is not None
    assert handler in widget._msg_callbacks.callbacks

    deliver({'action': 'attach', 'view': 'second'})
    assert widget._views == {'second'}
    assert widget.request['pending'] is False
    completed = widget._view.widget()
    try:
        assert completed.request['pending'] is False
    finally:
        completed.close()
    deliver({'action': 'measure', 'measurements': receipt})
    assert widget.rendered['html'] == html
    assert widget._notebook_html(widget._view.measured().to_html()) == html
    deliver({'action': 'dispose', 'view': 'second'})
    assert widget.comm is comm
finally:
    widget.close()
assert widget.comm is None
assert widget._view is None
assert handler not in widget._msg_callbacks.callbacks
"#,
                Some(&locals),
                Some(&locals),
            )?;
            Ok(())
        })
        .unwrap();
    }

    #[test]
    #[ignore = "requires Playwright and installed Chromium"]
    fn channel_bounds_and_widget_frame_height_survive_zoom_and_reset() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let documents = (1..=2).map(|count| {
                channel_view(py, count)?
                    .with_html("<figure style=\"margin:17px 0 29px\"><!--linnet-svg-0--></figure>".into())
                    .measured(py, None, None)?.to_html()
            }).collect::<PyResult<Vec<_>>>()?;
            let locals = PyDict::new(py);
            locals.set_item("documents", documents)?;
            locals.set_item("controls", include_str!("../../linnest/src/svg/interactive.js"))?;
            locals.set_item("javascript", include_str!("view.js"))?;
            py.run(cr#"
import os
from playwright.sync_api import sync_playwright

with sync_playwright() as driver:
    browser = driver.chromium.launch(executable_path=os.environ.get('LINNET_TEST_CHROMIUM'))
    try:
        page = browser.new_page()
        for html in documents:
            page.evaluate('''async ({javascript, html, controls}) => {
                const url = URL.createObjectURL(new Blob([javascript], {type: 'text/javascript'}));
                const el = document.createElement('div');
                el.style.width = '350px';
                document.body.append(el);
                let cleanup, timer;
                const assert = (value, message) => { if (!value) throw new Error(message); };
                const attributes = svg => ['x', 'y', 'width', 'height', 'viewBox', 'style']
                    .map(name => svg.getAttribute(name));
                try {
                    const module = await import(url);
                    const original = [...new DOMParser().parseFromString(html, 'text/html')
                        .querySelectorAll('svg[data-linnet-interactive]')].map(attributes);
                    const state = {request: {id: 'channels', labels: []}, scripts: [controls], rendered: {id: 'channels', html: html + '<script>window.untrustedScriptRan = true</script><button hidden id=untrusted onclick="window.untrustedHandlerRan=true">Untrusted</button>'}};
                    const ready = new Promise((resolve, reject) => {
                        timer = setTimeout(() => reject(new Error('render event timed out')), 10000);
                        el.addEventListener('linnet:rendered', resolve, {once: true});
                    });
                    const model = {get: name => state[name], on() {}, off() {}, send() {}};
                    cleanup = await module.default.render({model, el});
                    const doc = (await ready).detail.document;
                    assert(el.querySelector('iframe').getAttribute('sandbox') === 'allow-same-origin allow-scripts', 'display frame sandbox changed');
                    assert(doc.querySelector('meta[http-equiv="Content-Security-Policy"]').content.includes("script-src 'none'"), 'display frame must block markup scripts and handlers');
                    doc.querySelector('#untrusted').click();
                    assert(!doc.defaultView.untrustedHandlerRan, 'snapshot inline handler executed');
                    assert(!doc.defaultView.untrustedScriptRan, 'snapshot script escaped the sandbox');
                    const settle = async () => {
                        for (let i = 0; i < 4; i++) await new Promise(resolve => doc.defaultView.requestAnimationFrame(resolve));
                    };
                    await settle();
                    assert(doc.body.hasAttribute('data-linnet-frame-owner'), 'widget must own frame sizing before controls initialize');
                    const owners = [...doc.querySelectorAll('svg[data-linnet-interactive]')];
                    assert(owners.length === original.length, 'lost channel controllers');
                    if (owners.length > 1) {
                        assert(JSON.stringify(owners.map(attributes)) === JSON.stringify(original), 'controller resized a composite channel');
                        const first = owners[0].getBoundingClientRect(), second = owners[1].getBoundingClientRect();
                        assert(first.right <= second.left, 'composite channels overlap');
                        const outer = owners[0].parentElement.getBoundingClientRect();
                        assert(second.right <= outer.right + .01 && second.bottom <= outer.bottom + .01, 'composite channel is clipped');
                    }
                    const before = owners.map(owner => owner.querySelector('.linnet-viewport').getAttribute('viewBox'));
                    for (const owner of owners) {
                        const viewport = owner.querySelector('.linnet-viewport');
                        viewport.dispatchEvent(new doc.defaultView.KeyboardEvent('keydown', {key: '+', bubbles: true}));
                        viewport.dispatchEvent(new doc.defaultView.KeyboardEvent('keydown', {key: '0', bubbles: true}));
                    }
                    await settle();
                    assert(JSON.stringify(owners.map(owner => owner.querySelector('.linnet-viewport').getAttribute('viewBox'))) === JSON.stringify(before), 'reset changed the fitted channel cameras');
                    if (owners.length > 1) {
                        assert(JSON.stringify(owners.map(attributes)) === JSON.stringify(original), 'reset changed composite geometry');
                        owners[0].querySelector('[data-linnet-kind="edge"][data-linnet-id="0"][tabindex="0"]')
                            .dispatchEvent(new doc.defaultView.MouseEvent('click', {bubbles: true, shiftKey: true}));
                        assert(owners[0].linnetSelection.edges.includes(0), 'first channel selection is inert');
                        assert(owners[1].linnetSelection.edges.length === 0, 'channel selection leaked');
                    }
                    await settle();
                    const figure = doc.querySelector('figure');
                    const bottom = figure.getBoundingClientRect().bottom + parseFloat(doc.defaultView.getComputedStyle(figure).marginBottom);
                    const height = el.querySelector('iframe').getBoundingClientRect().height;
                    assert(height >= bottom, 'a controller overwrote frame height and clipped the figure margin');
                } finally {
                    clearTimeout(timer);
                    cleanup?.();
                    el.remove();
                    URL.revokeObjectURL(url);
                }
            }''', {'javascript': javascript, 'html': html, 'controls': controls})
    finally:
        browser.close()
"#, Some(&locals), Some(&locals))?;
            Ok(())
        }).unwrap();
    }

    #[test]
    fn explicit_headless_measurement_joins_workers_with_an_active_asyncio_loop() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let source = CString::new(include_str!("view.py")).unwrap();
            let adapter = PyModule::from_code(py, &source, c"view.py", c"_view_worker_fixture")?;
            let locals = PyDict::new(py);
            locals.set_item("adapter", adapter)?;
            py.run(
                cr#"
import asyncio
import threading

main = threading.current_thread()
workers = []

def measure_fixture(request, javascript):
    assert javascript == 'source'
    current = threading.current_thread()
    if request == 'direct':
        assert current is main
    else:
        assert current is not main
        workers.append(current)
        try:
            asyncio.get_running_loop()
        except RuntimeError:
            pass
        else:
            raise AssertionError('worker inherited the caller event loop')
    if request == 'failure':
        raise RuntimeError('measurement failed')
    return request

adapter._headless = measure_fixture
assert adapter.headless('direct', 'source') == 'direct'

async def notebook():
    assert adapter.headless('success', 'source') == 'success'
    assert not workers[-1].is_alive()
    try:
        adapter.headless('failure', 'source')
    except RuntimeError as error:
        assert str(error) == 'measurement failed'
    else:
        raise AssertionError('measurement failure was swallowed')
    assert not workers[-1].is_alive()

asyncio.run(notebook())
assert len(workers) == 2
assert all(not worker.is_alive() for worker in workers)
"#,
                Some(&locals),
                Some(&locals),
            )?;
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn headless_browser_closes_after_success_and_evaluation_failure() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let source = CString::new(include_str!("view.py")).unwrap();
            let adapter =
                PyModule::from_code(py, &source, c"view.py", c"_view_browser_cleanup_fixture")?;
            let locals = PyDict::new(py);
            locals.set_item("adapter", adapter)?;
            py.run(
                cr#"
import sys
import types
from unittest.mock import patch

browsers = []
exits = []

class Browser:
    def __init__(self):
        self.closed = False
        browsers.append(self)
    def new_page(self):
        return self
    def route(self, pattern, handler):
        assert pattern == '**/*'
    def evaluate(self, javascript, payload):
        if payload['request'] == 'failure':
            raise RuntimeError('evaluation failed')
        if payload['request'] == 'timeout':
            return {'__linnet_timeout': 'browser measurement timer elapsed'}
        return {'id': payload['request'], 'metrics': []}
    def close(self):
        self.closed = True

class Driver:
    chromium = types.SimpleNamespace(launch=Browser)
    def __enter__(self):
        return self
    def __exit__(self, *error):
        exits.append(error)

playwright = types.ModuleType('playwright')
sync_api = types.ModuleType('playwright.sync_api')
sync_api.sync_playwright = Driver
with patch.dict(sys.modules, {'playwright': playwright, 'playwright.sync_api': sync_api}):
    assert adapter.headless('success', 'source') == {'id': 'success', 'metrics': []}
    try:
        adapter.headless('failure', 'source')
    except RuntimeError as error:
        assert str(error) == 'evaluation failed'
    else:
        raise AssertionError('evaluation failure was swallowed')
    try:
        adapter.headless('timeout', 'source')
    except TimeoutError as error:
        assert '5 seconds' in str(error)
        assert error.__cause__ is not None
    else:
        raise AssertionError('measurement timeout was swallowed')
assert len(browsers) == len(exits) == 3
assert all(browser.closed for browser in browsers)
"#,
                Some(&locals),
                Some(&locals),
            )?;
            Ok(())
        })
        .unwrap();
    }

    #[test]
    #[ignore = "requires Playwright and installed Chromium"]
    fn notebook_iframe_height_includes_outer_figure_margins() {
        Python::initialize();
        Python::attach(|py| -> PyResult<()> {
            let locals = PyDict::new(py);
            locals.set_item("javascript", include_str!("view.js"))?;
            py.run(cr#"
import os
from playwright.sync_api import sync_playwright

with sync_playwright() as driver:
    browser = driver.chromium.launch(executable_path=os.environ.get('LINNET_TEST_CHROMIUM'))
    try:
        page = browser.new_page()
        dimensions = page.evaluate('''async javascript => {
            const url = URL.createObjectURL(new Blob([javascript], {type: 'text/javascript'}));
            const el = document.createElement('div');
            document.body.append(el);
            let cleanup;
            let timer;
            try {
                const module = await import(url);
                const state = {
                    request: {id: 'margins', labels: []},
                    rendered: {id: 'margins', html: '<figure style="margin:17px 0 29px"><svg style="display:block" width="80" height="40"></svg></figure>'},
                };
                const ready = new Promise((resolve, reject) => {
                    timer = setTimeout(() => reject(new Error('render event timed out')), 10000);
                    el.addEventListener('linnet:rendered', resolve, {once: true});
                });
                const model = {get: name => state[name], on() {}, off() {}, send() {}};
                cleanup = await module.default.render({model, el});
                const event = await ready;
                const doc = event.detail.document;
                const figure = doc.querySelector('figure').getBoundingClientRect();
                return {
                    frame: el.querySelector('iframe').getBoundingClientRect().height,
                    body: doc.body.getBoundingClientRect().height,
                    bottom: figure.bottom + parseFloat(doc.defaultView.getComputedStyle(doc.querySelector('figure')).marginBottom),
                };
            } finally {
                clearTimeout(timer);
                cleanup?.();
                el.remove();
                URL.revokeObjectURL(url);
            }
        }''', javascript)
        assert dimensions['body'] == 86, dimensions
        assert dimensions['frame'] >= dimensions['bottom'], dimensions
    finally:
        browser.close()
"#, Some(&locals), Some(&locals))?;
            Ok(())
        }).unwrap();
    }
}
