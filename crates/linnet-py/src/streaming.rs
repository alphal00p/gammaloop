//! Incremental native force layout for notebook previews.

use std::collections::BTreeMap;

use linnest::{ForceLayoutStream, ImpredStream, LayoutFrame};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::pyclass;
use pyo3::prelude::pymethods;
use pyo3::prelude::Bound;
use pyo3::prelude::PyModule;
use pyo3::prelude::PyModuleMethods;
use pyo3::prelude::PyRef;
use pyo3::prelude::PyResult;

/// A position snapshot from one continuous force-layout run.
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
#[pyclass(frozen, name = "LayoutFrame", get_all)]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyLayoutFrame {
    /// Node positions `(x, y)` in node index order, the order of `LayoutStream.node_names`.
    nodes: Vec<(f64, f64)>,
    /// One anchor point `(x, y)` per edge, in edge index order.
    edges: Vec<(f64, f64)>,
    /// One polyline per edge, in edge index order: the complete source-to-sink carrier
    /// through the route bends and the edge anchor. A dangling edge has only one node end.
    paths: Vec<Vec<(f64, f64)>>,
    /// Number of solver iterations completed so far.
    iteration: usize,
    /// Whether the run has finished: its schedule ended or it converged, and nothing is
    /// being dragged.
    done: bool,
    /// Largest point displacement during the most recent solver iteration.
    max_movement: f64,
}

/// A synchronous iterator that advances the native force solver in batches.
///
/// Topology is fixed for the lifetime of the stream. Frames contain only
/// coordinates and progress, so notebook viewers can retain their SVG elements.
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
#[pyclass(unsendable, name = "LayoutStream")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyLayoutStream {
    stream: ForceLayoutStream,
    every: usize,
    started: bool,
    finished: bool,
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyLayoutStream {
    /// Start a force-layout preview from a single DOT graph.
    ///
    /// This preview uses native graph geometry, without Typst label measurement
    /// or final edge-label relaxation. A new stream restarts from the same seed.
    /// Iterating yields the starting frame first, then one frame every `every`
    /// solver iterations, and stops after the frame whose `done` is true.
    ///
    /// Parameters
    /// ----------
    /// dot : str
    ///     Source text of exactly one DOT graph.
    /// every : int, optional
    ///     Solver iterations between consecutive frames; must be positive. Defaults to 4.
    /// steps : int, optional
    ///     Solver iterations per cooling epoch. Defaults to 200.
    /// epochs : int, optional
    ///     Number of cooling epochs; the iteration budget is `steps * epochs`. Defaults to 8.
    /// seed : int, optional
    ///     Seed of the random jitter that breaks symmetric starting positions. Defaults to 1.
    /// step : float, optional
    ///     Initial solver step, capped at the explicit-Euler stability limit of the springs.
    ///     Defaults to 0.02.
    /// cool : float, optional
    ///     Factor in `[0, 1]` that scales the step after every epoch. Defaults to 0.85.
    /// spring_strength : float, optional
    ///     Stiffness of the edge springs. Defaults to 1.0.
    /// repulsion : float, optional
    ///     Strength of the vertex-vertex repulsion. Defaults to 1.5.
    /// length_scale : float, optional
    ///     Positive multiplier of the natural length shared by springs and repulsion.
    ///     Defaults to 1.0.
    /// spring_length_scale : float, optional
    ///     Positive multiplier of the spring rest lengths only, leaving repulsion unscaled.
    ///     Defaults to 1.0.
    /// external_pull : float, optional
    ///     Constant pull on external endpoints, relative to `spring_strength` times the natural
    ///     length: left/right for mixed external flows, radial when all flows agree. Defaults
    ///     to 0.0, which disables the pull.
    /// external_pull_balance : float, optional
    ///     Exponent on the topology weights of the left/right pull: 0 gives uniform pull, 1
    ///     balances topology and values above 1 strengthen balancing. It does not change the
    ///     radial pull. Defaults to 1.0.
    /// external_pull_attachment : float, optional
    ///     Multiplier of the extra pull demanded by distributed owners sharing an external X
    ///     coordinate; 0 disables that correction. Defaults to 1.0.
    /// initial_repulsion : float, optional
    ///     Starting fraction in `[0, 1]` of the final repulsion. Defaults to 1.0.
    /// repulsion_growth : float, optional
    ///     Fraction in `[0, 1]` of the iteration budget over which repulsion grows from
    ///     `initial_repulsion` to its final strength. Defaults to 0.7.
    /// depth_scale : float, optional
    ///     Initial multiplier of the auxiliary out-of-plane depths. Defaults to 1.0.
    /// flattening_end : float, optional
    ///     Fraction in `[0, 1]` of the iteration budget over which the depths collapse onto the
    ///     plane; 0 starts planar. Defaults to 0.5.
    /// delta : float, optional
    ///     Largest movement of a point per iteration, as a multiple of the natural spring
    ///     length. Defaults to 0.1.
    /// early_tolerance : float, optional
    ///     The run may finish early once the largest movement falls below this multiple of the
    ///     natural spring length. Defaults to 1e-6.
    ///
    /// Returns
    /// -------
    /// LayoutStream
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `every` is zero, a float setting is negative or not finite, `cool`,
    ///     `initial_repulsion`, `repulsion_growth` or `flattening_end` lies outside `[0, 1]`,
    ///     `length_scale` or `spring_length_scale` is zero, or `dot` is not exactly one valid
    ///     DOT graph with supported layout settings.
    #[staticmethod]
    #[pyo3(signature = (dot, *, every=4, steps=200, epochs=8, seed=1, step=0.02, cool=0.85, spring_strength=1.0, repulsion=1.5, length_scale=1.0, spring_length_scale=1.0, external_pull=0.0, external_pull_balance=1.0, external_pull_attachment=1.0, initial_repulsion=1.0, repulsion_growth=0.7, depth_scale=1.0, flattening_end=0.5, delta=0.1, early_tolerance=0.000001))]
    #[allow(clippy::too_many_arguments)]
    fn from_dot(
        dot: &str,
        every: usize,
        steps: usize,
        epochs: usize,
        seed: u64,
        step: f64,
        cool: f64,
        spring_strength: f64,
        repulsion: f64,
        length_scale: f64,
        spring_length_scale: f64,
        external_pull: f64,
        external_pull_balance: f64,
        external_pull_attachment: f64,
        initial_repulsion: f64,
        repulsion_growth: f64,
        depth_scale: f64,
        flattening_end: f64,
        delta: f64,
        early_tolerance: f64,
    ) -> PyResult<Self> {
        if every == 0 {
            return Err(PyValueError::new_err("every must be greater than zero"));
        }
        let mut settings = BTreeMap::new();
        for (key, value) in [
            ("step", step),
            ("cool", cool),
            ("k-spring", spring_strength),
            ("beta", repulsion),
            ("length-scale", length_scale),
            ("spring-length-scale", spring_length_scale),
            ("external-pull", external_pull),
            ("external-pull-balance", external_pull_balance),
            ("external-pull-attachment", external_pull_attachment),
            ("initial-repulsion", initial_repulsion),
            ("repulsion-growth", repulsion_growth),
            ("depth-scale", depth_scale),
            ("flattening-end", flattening_end),
            ("delta", delta),
            ("early-tol", early_tolerance),
        ] {
            if !value.is_finite() || value < 0.0 {
                return Err(PyValueError::new_err(format!(
                    "{key} must be a non-negative finite number"
                )));
            }
            settings.insert(key, value.to_string());
        }
        for (key, value) in [
            ("cool", cool),
            ("flattening_end", flattening_end),
            ("initial_repulsion", initial_repulsion),
            ("repulsion_growth", repulsion_growth),
        ] {
            if !(0.0..=1.0).contains(&value) {
                return Err(PyValueError::new_err(format!(
                    "{key} must be between zero and one"
                )));
            }
        }
        for (key, value) in [
            ("length_scale", length_scale),
            ("spring_length_scale", spring_length_scale),
        ] {
            if value == 0.0 {
                return Err(PyValueError::new_err(format!("{key} must be positive")));
            }
        }
        settings.insert("steps", steps.to_string());
        settings.insert("epochs", epochs.to_string());
        settings.insert("seed", seed.to_string());
        settings.insert("layout-algo", "force".to_owned());
        let mut bytes = Vec::new();
        ciborium::ser::into_writer(&settings, &mut bytes)
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        let stream = ForceLayoutStream::from_dot(dot, &bytes).map_err(PyValueError::new_err)?;
        Ok(Self {
            stream,
            every,
            started: false,
            finished: false,
        })
    }

    /// Node names in the same stable index order as every frame's coordinates.
    #[getter]
    fn node_names(&self) -> Vec<String> {
        self.stream.node_names()
    }

    /// Source and sink node indices; a missing endpoint denotes a dangling edge.
    #[getter]
    fn endpoints(&self) -> Vec<(Option<usize>, Option<usize>)> {
        self.stream.endpoints()
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    #[gen_stub(override_return_type(type_repr = "LayoutFrame"))]
    fn __next__(&mut self) -> Option<PyLayoutFrame> {
        if self.finished {
            return None;
        }
        let count = if self.started { self.every } else { 0 };
        self.started = true;
        let frame = self.stream.step(count);
        self.finished = frame.done;
        Some(PyLayoutFrame {
            paths: frame
                .paths
                .into_iter()
                .map(|path| path.into_iter().map(|point| (point.x, point.y)).collect())
                .collect(),
            nodes: frame
                .nodes
                .into_iter()
                .map(|point| (point.x, point.y))
                .collect(),
            edges: frame
                .edges
                .into_iter()
                .map(|point| (point.x, point.y))
                .collect(),
            iteration: frame.iteration,
            done: frame.done,
            max_movement: frame.max_movement,
        })
    }
}

fn to_py_frame(frame: LayoutFrame) -> PyLayoutFrame {
    PyLayoutFrame {
        paths: frame
            .paths
            .into_iter()
            .map(|path| path.into_iter().map(|point| (point.x, point.y)).collect())
            .collect(),
        nodes: frame
            .nodes
            .into_iter()
            .map(|point| (point.x, point.y))
            .collect(),
        edges: frame
            .edges
            .into_iter()
            .map(|point| (point.x, point.y))
            .collect(),
        iteration: frame.iteration,
        done: frame.done,
        max_movement: frame.max_movement,
    }
}

/// Interactive, crossing-free live ImPrEd solver stream for notebooks and widgets.
///
/// Backed directly by `linnet::ImpredLayoutSession`, supporting incremental
/// stepping, live crossing-free vertex dragging (`set_drag` / `clear_drag`),
/// dynamic vertex pinning (`set_pinned` / `clear_pins`), and cooling reheat.
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
#[pyclass(unsendable, name = "ImpredStream")]
#[pyo3(module = "symbolica.community.graph")]
pub(crate) struct PyImpredStream {
    stream: ImpredStream,
    every: usize,
    started: bool,
    finished: bool,
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), pyo3_stub_gen_derive::remove_gen_stub)]
#[pymethods]
impl PyImpredStream {
    /// Start an interactive crossing-free ImPrEd stream from a DOT graph.
    ///
    /// Iterating yields the starting frame first, then one frame every `every` solver
    /// iterations, and stops after the frame whose `done` is true.
    ///
    /// Parameters
    /// ----------
    /// dot : str
    ///     Source text of exactly one DOT graph.
    /// every : int, optional
    ///     Solver iterations between consecutive iterator frames; must be positive. Defaults
    ///     to 4.
    /// steps : int or None, optional
    ///     Nominal duration of the cooling schedule, in reference steps. `None` uses 500.
    /// spacing : float or None, optional
    ///     Target vertex spacing in layout units; must be finite and positive. `None` uses 2.4.
    /// external_length : float or None, optional
    ///     Preferred length multiplier for external (dangling) routes; must be finite and
    ///     positive. `None` uses 1.0.
    ///
    /// Returns
    /// -------
    /// ImpredStream
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `every` is zero, an option is invalid, or `dot` is not exactly one valid DOT
    ///     graph.
    #[staticmethod]
    #[pyo3(signature = (dot, *, every=4, steps=None, spacing=None, external_length=None))]
    fn from_dot(
        dot: &str,
        every: usize,
        steps: Option<usize>,
        spacing: Option<f64>,
        external_length: Option<f64>,
    ) -> PyResult<Self> {
        if every == 0 {
            return Err(PyValueError::new_err("every must be greater than zero"));
        }
        let mut opts = serde_json::Map::new();
        opts.insert(
            "layout-algo".to_owned(),
            serde_json::Value::String("impred".to_owned()),
        );
        if let Some(steps) = steps {
            opts.insert("impred-steps".to_owned(), serde_json::json!(steps));
        }
        if let Some(spacing) = spacing {
            opts.insert("impred-spacing".to_owned(), serde_json::json!(spacing));
        }
        if let Some(external_length) = external_length {
            opts.insert(
                "impred-external-length".to_owned(),
                serde_json::json!(external_length),
            );
        }
        let stream = ImpredStream::from_dot(dot, &serde_json::Value::Object(opts))
            .map_err(PyValueError::new_err)?;
        Ok(Self {
            stream,
            every,
            started: false,
            finished: false,
        })
    }

    /// Return the current frame without advancing the solver.
    ///
    /// Returns
    /// -------
    /// LayoutFrame
    fn frame(&self) -> PyLayoutFrame {
        to_py_frame(self.stream.frame())
    }

    /// Advance the live ImPrEd solver by `iterations` crossing-free steps.
    ///
    /// Stepping stops early once the cooling schedule has ended and nothing is dragged.
    ///
    /// Parameters
    /// ----------
    /// iterations : int, optional
    ///     Largest number of solver iterations to run; 0 leaves the geometry unchanged.
    ///     Defaults to 1.
    ///
    /// Returns
    /// -------
    /// LayoutFrame
    ///     The geometry after stepping.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If the solver fails.
    #[pyo3(signature = (iterations=1))]
    fn step(&mut self, iterations: usize) -> PyResult<PyLayoutFrame> {
        let frame = self
            .stream
            .step(iterations)
            .map_err(PyValueError::new_err)?;
        self.finished = frame.done;
        Ok(to_py_frame(frame))
    }

    /// Pull vertex `node` toward `(x, y)` on subsequent `step()` calls while
    /// enforcing ImPrEd's crossing-free separating halfplanes.
    ///
    /// The drag replaces any previous one and lasts until `clear_drag()`. An out-of-range
    /// node index or a non-finite coordinate is ignored.
    ///
    /// Parameters
    /// ----------
    /// node : int
    ///     Node index, in the order of the frame's `nodes`.
    /// x : float
    ///     Target x coordinate in layout units.
    /// y : float
    ///     Target y coordinate in layout units.
    fn set_drag(&mut self, node: usize, x: f64, y: f64) {
        self.finished = false;
        self.stream.set_drag(node, x, y);
    }

    /// Pull an internal edge midpoint or dangling half-edge tip toward `(x, y)`
    /// under ImPrEd's crossing-free constraints.
    ///
    /// An internal edge drags its middle route point, or translates both endpoints of a
    /// straight two-point route together. The drag replaces any previous one and lasts
    /// until `clear_drag()`. An out-of-range edge index or a non-finite coordinate is
    /// ignored.
    ///
    /// Parameters
    /// ----------
    /// edge : int
    ///     Edge index, in the order of the frame's `edges`.
    /// x : float
    ///     Target x coordinate in layout units.
    /// y : float
    ///     Target y coordinate in layout units.
    fn set_drag_edge(&mut self, edge: usize, x: f64, y: f64) {
        self.finished = false;
        self.stream.set_drag_edge(edge, x, y);
    }

    /// Pull a glued pair of left/right seam half-edges together to strip height `y`.
    ///
    /// Each edge's tip moves vertically to `y`, keeping its x coordinate, so the pair stays
    /// combined across the seam. An edge index without a route is skipped and a non-finite
    /// `y` is ignored. The drag lasts until `clear_drag()`.
    ///
    /// Parameters
    /// ----------
    /// left_edge : int
    ///     Edge index of the dangling half-edge on the left side of the seam.
    /// right_edge : int
    ///     Edge index of the dangling half-edge on the right side of the seam.
    /// y : float
    ///     Target height of both tips in layout units.
    fn set_drag_seam_pair(&mut self, left_edge: usize, right_edge: usize, y: f64) {
        self.finished = false;
        self.stream.set_drag_seam_pair(left_edge, right_edge, y);
    }

    /// Stop dragging and leave a warm relaxation tail.
    fn clear_drag(&mut self) {
        self.stream.clear_drag();
    }

    /// Pin or unpin vertex `node` at its current position.
    ///
    /// Parameters
    /// ----------
    /// node : int
    ///     Node index, in the order of the frame's `nodes`.
    /// pinned : bool
    ///     `True` fixes the vertex where it is; `False` restores its original constraints
    ///     at its current position.
    ///
    /// Raises
    /// ------
    /// ValueError
    ///     If `node` is out of range or is a grouped reference node whose pin state cannot
    ///     change.
    fn set_pinned(&mut self, node: usize, pinned: bool) -> PyResult<()> {
        self.stream
            .set_pinned(node, pinned)
            .map_err(PyValueError::new_err)
    }

    /// Unpin all user-pinned vertices.
    fn clear_pins(&mut self) -> PyResult<()> {
        self.stream.clear_pins().map_err(PyValueError::new_err)
    }

    /// Reheat the cooling schedule to `warm_u` in `[0, 1)`.
    ///
    /// Parameters
    /// ----------
    /// warm_u : float, optional
    ///     Cooling progress to resume from, clamped to `[0, 0.95]`; smaller values restart
    ///     hotter. Defaults to 0.25.
    #[pyo3(signature = (warm_u=0.25))]
    fn reheat(&mut self, warm_u: f64) {
        self.finished = false;
        self.stream.reheat(warm_u);
    }

    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    #[gen_stub(override_return_type(type_repr = "LayoutFrame"))]
    fn __next__(&mut self) -> Option<PyLayoutFrame> {
        if self.finished {
            return None;
        }
        let count = if self.started { self.every } else { 0 };
        self.started = true;
        let frame = self.stream.step(count).ok()?;
        self.finished = frame.done;
        Some(to_py_frame(frame))
    }
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyLayoutFrame>()?;
    module.add_class::<PyLayoutStream>()?;
    module.add_class::<PyImpredStream>()?;
    Ok(())
}
