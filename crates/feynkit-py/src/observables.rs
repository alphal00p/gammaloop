//! Shared-host bindings for producer-independent event analysis.

use crate::error;
use crate::kinematics::PyFourMomentum;
use feynkit_observables::{
    Event, EventMetadata, EventProcessingRuntime, EventProcessingSettings, HistogramSnapshot,
    ObservableAccumulatorBundle, ObservableBatchDelta, ObservableBundleDefinition,
    ObservableCoordinate, ObservableEntry, ObservableError, ObservableSample, ObservableSettings,
    ObservableSnapshotBundle, QuantityEvaluator, QuantitySettings, RebinningDescriptor,
};
use pyo3::prelude::{Bound, PyModule, PyRef, PyResult, Python, pyclass, pymethods};
use pyo3::types::{PyBytes, PyBytesMethods, PyModuleMethods};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};
use spenso::algebra::complex::Complex;
use std::collections::BTreeMap;

/// Producer-neutral double-precision event; momenta are HEPkit FourMomentum objects.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> event = hep.observables.ObservableEvent([], [hep.FourMomentum(5, 3, 4, 0)], [], [1])
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ObservableEvent",
    module = "symbolica.community.hepkit.observables",
    frozen,
    from_py_object
)]
#[derive(Debug, Clone, PartialEq)]
pub struct PyObservableEvent {
    inner: Event<f64>,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_observables)]
#[pymethods]
impl PyObservableEvent {
    /// Construct an event with a complex weight expressed as (real, imaginary).
    ///
    /// Metadata JSON optionally supplies graph_id, graph_group_id, orientation_id,
    /// and sampling_channel_id. No generator state or precomputed jets are required.
    /// Mismatched momentum and PDG-code lengths raise ObservableError.
    ///
    /// Examples
    /// --------
    /// >>> from symbolica.community import hepkit as hep
    /// >>> event = hep.observables.ObservableEvent([], [hep.FourMomentum(5, 3, 4, 0)], [], [1])
    ///
    /// Parameters
    /// ----------
    /// incoming : list[FourMomentum]
    ///     Incoming momenta in beam order.
    /// outgoing : list[FourMomentum]
    ///     Outgoing momenta in particle order.
    /// incoming_pdgs : list[int]
    ///     PDG codes corresponding to incoming momenta.
    /// outgoing_pdgs : list[int]
    ///     PDG codes corresponding to outgoing momenta.
    /// weight : tuple[float, float]
    ///     Complex event contribution before the sampling coefficient.
    /// metadata_json : str, optional
    ///     Optional categorical coordinates as a JSON object.
    #[new]
    #[pyo3(signature = (incoming, outgoing, incoming_pdgs, outgoing_pdgs, weight=(1.0, 0.0), metadata_json=None))]
    fn new(
        incoming: Vec<PyFourMomentum>,
        outgoing: Vec<PyFourMomentum>,
        incoming_pdgs: Vec<isize>,
        outgoing_pdgs: Vec<isize>,
        weight: (f64, f64),
        metadata_json: Option<&str>,
    ) -> PyResult<Self> {
        let metadata = metadata_json
            .map(serde_json::from_str)
            .transpose()
            .map_err(error::observable)?
            .unwrap_or_else(EventMetadata::default);
        Ok(Self {
            inner: Event::new(
                incoming
                    .into_iter()
                    .map(|momentum| momentum.inner)
                    .collect(),
                outgoing
                    .into_iter()
                    .map(|momentum| momentum.inner)
                    .collect(),
                incoming_pdgs,
                outgoing_pdgs,
                Complex::new(weight.0, weight.1),
                metadata,
            )
            .map_err(error::observable)?,
        })
    }

    /// Return the event weight without an outer sampling coefficient.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableEvent`` class example:
    ///
    /// >>> assert event.weight == (1.0, 0.0)
    #[getter]
    fn weight(&self) -> (f64, f64) {
        (self.inner.weight().re, self.inner.weight().im)
    }
}

/// One continuous or discrete quantity entry with its weight modifier.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> event = hep.observables.ObservableEvent([], [hep.FourMomentum(5, 3, 4, 0)], [], [1])
/// >>> quantity = hep.observables.ObservableQuantity('{"type":"particle","pdgs":[1],"quantity":"PT"}')
/// >>> entry = quantity.evaluate(event)[0]
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ObservableEntry",
    module = "symbolica.community.hepkit.observables",
    frozen,
    from_py_object
)]
#[derive(Debug, Clone, PartialEq)]
pub struct PyObservableEntry {
    inner: ObservableEntry<f64>,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_observables)]
#[pymethods]
impl PyObservableEntry {
    /// Continuous coordinate, or None for discrete entries.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableEntry`` class example:
    ///
    /// >>> assert entry.value == 5.0
    #[getter]
    fn value(&self) -> Option<f64> {
        match self.inner.coordinate {
            ObservableCoordinate::Continuous(value) => Some(value),
            _ => None,
        }
    }
    /// Exact integer coordinate, or None for continuous entries.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableEntry`` class example:
    ///
    /// >>> assert entry.bin_id is None
    #[getter]
    fn bin_id(&self) -> Option<isize> {
        match self.inner.coordinate {
            ObservableCoordinate::Discrete(value) => Some(value),
            _ => None,
        }
    }
    /// Multiplicative entry weight as (real, imaginary).
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableEntry`` class example:
    ///
    /// >>> assert entry.weight_modifier == (1.0, 0.0)
    #[getter]
    fn weight_modifier(&self) -> (f64, f64) {
        (self.inner.weight_modifier.re, self.inner.weight_modifier.im)
    }
}

/// Compile and evaluate a quantity without histogramming.
///
/// Examples
/// --------
/// >>> import json
/// >>> from symbolica.community import hepkit as hep
/// >>> quantity = hep.observables.ObservableQuantity(json.dumps({"type": "particle", "pdgs": [1], "quantity": "PT"}))
/// >>> event = hep.observables.ObservableEvent([], [hep.FourMomentum(5, 3, 4, 0)], [], [1])
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ObservableQuantity",
    module = "symbolica.community.hepkit.observables",
    frozen,
    from_py_object
)]
#[derive(Debug, Clone)]
pub struct PyObservableQuantity {
    inner: QuantityEvaluator,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_observables)]
#[pymethods]
impl PyObservableQuantity {
    /// Construct a quantity using the GammaLoop quantity-definition schema.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableQuantity`` class example:
    ///
    /// >>> quantity = hep.observables.ObservableQuantity('{"type":"integral"}')
    ///
    /// Parameters
    /// ----------
    /// definition_json : str
    ///     One serialized quantity definition.
    /// default_clustered_pdgs : list[int], optional
    ///     Allowed constituent PDGs when a jet definition omits its own list.
    #[new]
    #[pyo3(signature = (definition_json, default_clustered_pdgs=None))]
    fn new(definition_json: &str, default_clustered_pdgs: Option<Vec<isize>>) -> PyResult<Self> {
        let definition: QuantitySettings =
            serde_json::from_str(definition_json).map_err(error::observable)?;
        Ok(Self {
            inner: QuantityEvaluator::new(&definition, default_clustered_pdgs.as_deref())
                .map_err(error::observable)?,
        })
    }

    /// Evaluate entries; clustering belongs to this definition, never another processor.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableQuantity`` class example:
    ///
    /// >>> entries = quantity.evaluate(event)
    ///
    /// Parameters
    /// ----------
    /// event : ObservableEvent
    ///     Event to analyze without accumulating statistics.
    fn evaluate(&self, event: &PyObservableEvent) -> Vec<PyObservableEntry> {
        self.inner
            .evaluate(&event.inner)
            .into_iter()
            .map(|inner| PyObservableEntry { inner })
            .collect()
    }
}

/// Raw mergeable histogram statistics, including sample and misbinning counters.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> snapshot = hep.observables.ObservableAccumulator('{}').snapshot()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ObservableSnapshot",
    module = "symbolica.community.hepkit.observables",
    frozen,
    from_py_object
)]
#[derive(Debug, Clone, PartialEq)]
pub struct PyObservableSnapshot {
    inner: ObservableSnapshotBundle,
}

impl PyObservableSnapshot {
    fn histogram(&self, name: &str) -> PyResult<&HistogramSnapshot> {
        self.inner.histograms.get(name).ok_or_else(|| {
            error::observable(ObservableError::InvalidDefinition(format!(
                "unknown observable '{name}'"
            )))
        })
    }

    fn with_histogram(&self, name: &str, histogram: HistogramSnapshot) -> Self {
        let mut histograms: BTreeMap<String, HistogramSnapshot> = self
            .inner
            .histograms
            .iter()
            .filter(|(key, _)| key.as_str() != name)
            .map(|(key, histogram)| (key.clone(), histogram.clone()))
            .collect();
        histograms.insert(name.to_owned(), histogram);
        Self {
            inner: ObservableSnapshotBundle {
                definition: self.inner.definition.clone(),
                histograms,
            },
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_observables)]
#[pymethods]
impl PyObservableSnapshot {
    /// Describe supported merges on the current grid, independently of sample values.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ObservableAccumulator`` class example:
    ///
    /// >>> options = snapshot.rebinning_descriptor("pt")
    /// >>> factors = options.uniform_factors()
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Histogram whose current recorded coverage should be described.
    fn rebinning_descriptor(&self, name: &str) -> PyResult<PyRebinningDescriptor> {
        Ok(PyRebinningDescriptor {
            inner: self.histogram(name)?.rebinning_descriptor(),
        })
    }

    /// Merge at current bin-boundary indices after checking the descriptor.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ObservableAccumulator`` class example:
    ///
    /// >>> coarse = snapshot.rebin_at("pt", [0, 2])
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Histogram to coarsen.
    /// boundaries : list[int]
    ///     Increasing current boundary indices, starting at zero and ending at the bin count.
    fn rebin_at(&self, name: &str, boundaries: Vec<usize>) -> PyResult<Self> {
        let histogram = self
            .histogram(name)?
            .rebin_at(&boundaries)
            .map_err(error::observable)?;
        Ok(self.with_histogram(name, histogram))
    }

    /// Return a fresh bundle with one named histogram rebinned. Required cross
    /// moments must have been recorded. Derived histograms cannot be resumed.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ObservableAccumulator`` class example:
    ///
    /// >>> coarse = snapshot.rebin("pt", 2)
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Histogram to coarsen, leaving other histograms unchanged.
    /// factor : int
    ///     Positive divisor of the current bin count.
    fn rebin(&self, name: &str, factor: usize) -> PyResult<Self> {
        let histogram = self
            .histogram(name)?
            .rebin(factor)
            .map_err(error::observable)?;
        Ok(self.with_histogram(name, histogram))
    }

    /// Coarsen one histogram at existing coordinate edges, allowing unequal widths.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ObservableAccumulator`` class example:
    ///
    /// >>> coarse = snapshot.rebin_to_edges("pt", [0.0, 10.0])
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Histogram to coarsen.
    /// edges : list[float]
    ///     Increasing existing edges covering the full original range.
    fn rebin_to_edges(&self, name: &str, edges: Vec<f64>) -> PyResult<Self> {
        let histogram = self
            .histogram(name)?
            .rebin_to_edges(&edges)
            .map_err(error::observable)?;
        Ok(self.with_histogram(name, histogram))
    }

    /// Covariance of estimated bin means; unavailable statistics raise ObservableError.
    /// Diagonal entries are variances. Indices B and B+1 denote the two flow bins.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ObservableAccumulator`` class example:
    ///
    /// >>> accumulator.accumulate_sample([])
    /// >>> variance = accumulator.snapshot().covariance("pt", 1, 1)
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Histogram name.
    /// left : int
    ///     First bin index in snapshot display order.
    /// right : int
    ///     Second bin index in snapshot display order.
    fn covariance(&self, name: &str, left: usize, right: usize) -> PyResult<f64> {
        self.histogram(name)?
            .covariance(left, right)
            .map_err(error::observable)
    }

    /// Return uncertainty availability, recording policy and estimator provenance as JSON.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ObservableAccumulator`` class example:
    ///
    /// >>> status = json.loads(snapshot.statistical_status_json("pt"))
    /// >>> assert status["estimator"]["type"] == "unmodified"
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Histogram name.
    fn statistical_status_json(&self, name: &str) -> PyResult<String> {
        serde_json::to_string(&self.histogram(name)?.statistical_status())
            .map_err(error::observable)
    }

    /// Return the in-range integral as (mean, standard error). Insufficient samples
    /// produce None; missing covariance raises ObservableError.
    ///
    /// Examples
    /// --------
    /// Using the setup in the ``ObservableAccumulator`` class example:
    ///
    /// >>> mean, error = snapshot.integral("pt")
    /// >>> assert mean == 1.0
    ///
    /// Parameters
    /// ----------
    /// name : str
    ///     Histogram name.
    /// start : int, optional
    ///     First included bin in display order.
    /// end : int, optional
    ///     Exclusive end, defaulting to the bin count.
    #[pyo3(signature = (name, start=0, end=None))]
    fn integral(
        &self,
        name: &str,
        start: usize,
        end: Option<usize>,
    ) -> PyResult<(Option<f64>, Option<f64>)> {
        let histogram = self.histogram(name)?;
        let estimate = histogram
            .integral(start..end.unwrap_or(histogram.bins.len()))
            .map_err(error::observable)?;
        Ok((estimate.mean, estimate.error))
    }

    /// Restore a raw JSON snapshot without a process or an integrator.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableSnapshot`` class example:
    ///
    /// >>> restored = hep.observables.ObservableSnapshot.from_json(snapshot.to_json())
    ///
    /// Parameters
    /// ----------
    /// source : str
    ///     Complete raw snapshot JSON, including sample counts and bin moments.
    #[staticmethod]
    fn from_json(source: &str) -> PyResult<Self> {
        let inner: ObservableSnapshotBundle =
            serde_json::from_str(source).map_err(error::observable)?;
        inner.validate().map_err(error::observable)?;
        Ok(Self { inner })
    }

    /// Serialize complete raw statistics for later merging or resumption.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableSnapshot`` class example:
    ///
    /// >>> source = snapshot.to_json()
    fn to_json(&self) -> PyResult<String> {
        serde_json::to_string(&self.inner).map_err(error::observable)
    }

    /// Merge independent sample batches without modifying either source.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableSnapshot`` class example:
    ///
    /// >>> merged = snapshot.merge(snapshot)
    ///
    /// Parameters
    /// ----------
    /// other : ObservableSnapshot
    ///     Compatible raw statistics from another independent batch.
    fn merge(&self, other: &Self) -> PyResult<Self> {
        let mut inner = self.inner.clone();
        inner
            .merge_in_place(&other.inner)
            .map_err(error::observable)?;
        Ok(Self { inner })
    }
}

/// Correlated histogram accumulator independent of GammaLoop.
///
/// Settings JSON contains named quantities, selectors, and observables. Apply
/// passes_selectors when collecting events, then pass all retained groups from
/// one independent draw together to accumulate_sample.
///
/// Examples
/// --------
/// >>> import json
/// >>> from symbolica.community import hepkit as hep
/// >>> settings = json.dumps({"quantities": {"pt": {"type": "particle", "pdgs": [1], "quantity": "PT"}}, "observables": {"pt": {"quantity": "pt", "kind": "continuous", "x_min": 0, "x_max": 10, "n_bins": 2}}})
/// >>> accumulator = hep.observables.ObservableAccumulator(settings)
/// >>> event = hep.observables.ObservableEvent([], [hep.FourMomentum(5, 3, 4, 0)], [], [1])
/// >>> accumulator.accumulate_sample([[event]])
/// >>> snapshot = accumulator.snapshot()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ObservableAccumulator",
    module = "symbolica.community.hepkit.observables",
    from_py_object
)]
#[derive(Debug, Clone)]
pub struct PyObservableAccumulator {
    inner: EventProcessingRuntime,
}

/// Compact supported-merge rules. Obtain this from snapshot.rebinning_descriptor(name).
/// Coverage does not certify numerical accuracy or sufficient independent samples.
///
/// Examples
/// --------
/// Using the setup in the ``ObservableAccumulator`` class example:
///
/// >>> options = snapshot.rebinning_descriptor("pt")
/// >>> assert options.allows([0, options.bin_count])
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "RebinningDescriptor",
    module = "symbolica.community.hepkit.observables",
    frozen,
    from_py_object
)]
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PyRebinningDescriptor {
    inner: RebinningDescriptor,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_observables)]
#[pymethods]
impl PyRebinningDescriptor {
    /// Number of current in-range bins. See the class example.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert options.bin_count == 2
    #[getter]
    fn bin_count(&self) -> usize {
        self.inner.bin_count()
    }
    /// Whether this histogram kind supports contiguous rebinning.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert options.supported
    #[getter]
    fn supported(&self) -> bool {
        self.inner.is_supported()
    }
    /// For each start, every exclusive end up to this limit is supported.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> limits = options.contiguous_end_limits
    #[getter]
    fn contiguous_end_limits(&self) -> Vec<usize> {
        self.inner.contiguous_end_limits().to_vec()
    }
    /// Additional supported (start, exclusive end) ranges, sorted and unique.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> ranges = options.aggregate_ranges
    #[getter]
    fn aggregate_ranges(&self) -> Vec<(usize, usize)> {
        self.inner
            .aggregate_ranges()
            .iter()
            .map(|range| (range.start, range.end))
            .collect()
    }
    /// Supported equal-size merge factors, in ascending order.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert options.uniform_factors() == [1, 2]
    fn uniform_factors(&self) -> Vec<usize> {
        self.inner.uniform_factors().collect()
    }
    /// Test a full partition without constructing statistics or raising for unsupported merges.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert options.allows([0, 2])
    ///
    /// Parameters
    /// ----------
    /// boundaries : list[int]
    ///     Increasing boundary indices covering the complete current grid.
    fn allows(&self, boundaries: Vec<usize>) -> bool {
        self.inner.check_boundaries(&boundaries).is_ok()
    }
    /// Explain an unsupported partition; None means structurally supported.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> assert options.rejection_reason([0, 2]) is None
    ///
    /// Parameters
    /// ----------
    /// boundaries : list[int]
    ///     Increasing boundary indices covering the complete current grid.
    fn rejection_reason(&self, boundaries: Vec<usize>) -> Option<String> {
        self.inner
            .check_boundaries(&boundaries)
            .err()
            .map(|error| error.to_string())
    }
    /// Serialize the canonical index-based descriptor, not histogram moments.
    ///
    /// Examples
    /// --------
    /// Using the class example:
    ///
    /// >>> source = options.to_json()
    fn to_json(&self) -> PyResult<String> {
        serde_json::to_string(&self.inner).map_err(error::observable)
    }
}

/// A compact batch of sufficient statistics, independently mergeable once.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> worker = hep.observables.ObservableAccumulator('{}')
/// >>> worker.accumulate_sample([])
/// >>> delta = worker.take_delta()
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ObservableBatchDelta",
    module = "symbolica.community.hepkit.observables",
    frozen,
    from_py_object
)]
#[derive(Debug, Clone, PartialEq)]
pub struct PyObservableBatchDelta {
    inner: ObservableBatchDelta,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_observables)]
#[pymethods]
impl PyObservableBatchDelta {
    /// Encode the compact, versioned format shared with GammaLoop.
    ///
    /// Examples
    /// --------
    /// >>> payload = delta.to_bytes()
    fn to_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        let bytes = self.inner.to_bytes().map_err(error::observable)?;
        Ok(PyBytes::new(py, &bytes))
    }

    /// Restore exactly one binary delta; malformed or unsupported payloads raise ObservableError.
    ///
    /// Examples
    /// --------
    /// >>> restored = hep.observables.ObservableBatchDelta.from_bytes(delta.to_bytes())
    ///
    /// Parameters
    /// ----------
    /// source : bytes
    ///     One payload encoded by to_bytes in either FeynKit or GammaLoop.
    #[staticmethod]
    fn from_bytes(source: &Bound<'_, PyBytes>) -> PyResult<Self> {
        Ok(Self {
            inner: ObservableBatchDelta::from_bytes(source.as_bytes())
                .map_err(error::observable)?,
        })
    }

    /// Attempt count including empty draws. See the class example.
    ///
    /// Examples
    /// --------
    /// >>> assert delta.sample_count == 1
    #[getter]
    fn sample_count(&self) -> usize {
        self.inner.sample_count()
    }

    /// Serialize only touched moments and the definition identity.
    ///
    /// Examples
    /// --------
    /// >>> source = delta.to_json()
    fn to_json(&self) -> PyResult<String> {
        serde_json::to_string(&self.inner).map_err(error::observable)
    }

    /// Restore a payload; compatibility and structure are checked when merging.
    ///
    /// Examples
    /// --------
    /// >>> restored = hep.observables.ObservableBatchDelta.from_json(delta.to_json())
    ///
    /// Parameters
    /// ----------
    /// source : str
    ///     Serialized sparse batch, including its version and definition identity.
    #[staticmethod]
    fn from_json(source: &str) -> PyResult<Self> {
        Ok(Self {
            inner: serde_json::from_str(source).map_err(error::observable)?,
        })
    }
}

/// Prepared sparse contributions before second-moment reduction. Accumulation
/// counts one draw; combine_same_draw assembles complete-group parts first.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> worker = hep.observables.ObservableAccumulator('{}')
/// >>> contribution = worker.prepare_sample([])
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ObservableSample",
    module = "symbolica.community.hepkit.observables",
    frozen,
    from_py_object
)]
#[derive(Debug, Clone, PartialEq)]
pub struct PyObservableSample {
    inner: ObservableSample,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_observables)]
#[pymethods]
impl PyObservableSample {
    /// Encode a contribution for same-draw assembly before moment reduction.
    ///
    /// Examples
    /// --------
    /// >>> payload = contribution.to_bytes()
    fn to_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        let bytes = self.inner.to_bytes().map_err(error::observable)?;
        Ok(PyBytes::new(py, &bytes))
    }

    /// Restore one versioned contribution; its structure is checked on use.
    ///
    /// Examples
    /// --------
    /// >>> restored = hep.observables.ObservableSample.from_bytes(contribution.to_bytes())
    ///
    /// Parameters
    /// ----------
    /// source : bytes
    ///     One payload encoded by to_bytes in either FeynKit or GammaLoop.
    #[staticmethod]
    fn from_bytes(source: &Bound<'_, PyBytes>) -> PyResult<Self> {
        Ok(Self {
            inner: ObservableSample::from_bytes(source.as_bytes()).map_err(error::observable)?,
        })
    }

    /// Serialize one sample without losing its statistical boundary.
    ///
    /// Examples
    /// --------
    /// >>> source = contribution.to_json()
    fn to_json(&self) -> PyResult<String> {
        serde_json::to_string(&self.inner).map_err(error::observable)
    }

    /// Restore sample data for validation and accumulation by a compatible receiver.
    ///
    /// Examples
    /// --------
    /// >>> restored = hep.observables.ObservableSample.from_json(contribution.to_json())
    ///
    /// Parameters
    /// ----------
    /// source : str
    ///     One serialized complete sample contribution.
    #[staticmethod]
    fn from_json(source: &str) -> PyResult<Self> {
        Ok(Self {
            inner: serde_json::from_str(source).map_err(error::observable)?,
        })
    }
}

/// Persistent receiver instantiated separately from sparse evaluation workers.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> worker = hep.observables.ObservableAccumulator('{}')
/// >>> bundle = hep.observables.ObservableBundle(worker.definition_json())
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "ObservableBundle",
    module = "symbolica.community.hepkit.observables",
    skip_from_py_object
)]
#[derive(Debug, Clone)]
pub struct PyObservableBundle {
    inner: ObservableAccumulatorBundle,
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_observables)]
#[pymethods]
impl PyObservableBundle {
    /// Instantiate an exported definition, including application-resolved domains.
    ///
    /// Examples
    /// --------
    /// >>> bundle = hep.observables.ObservableBundle(worker.definition_json())
    ///
    /// Parameters
    /// ----------
    /// definition_json : str
    ///     A definition exported by a worker or GammaLoop's observable_bundle_definition.
    #[new]
    fn new(definition_json: &str) -> PyResult<Self> {
        let definition: ObservableBundleDefinition =
            serde_json::from_str(definition_json).map_err(error::observable)?;
        Ok(Self {
            inner: definition.accumulator(),
        })
    }

    /// Merge one independent sparse batch; the caller prevents duplicate delivery.
    ///
    /// Examples
    /// --------
    /// >>> bundle.merge_delta(worker.take_delta())
    ///
    /// Parameters
    /// ----------
    /// delta : ObservableBatchDelta
    ///     Compatible worker statistics, to be added exactly once.
    fn merge_delta(&mut self, delta: &PyObservableBatchDelta) -> PyResult<()> {
        self.inner
            .merge_delta(&delta.inner)
            .map_err(error::observable)
    }

    /// Accumulate a complete prepared sample without evaluating quantities again.
    ///
    /// Examples
    /// --------
    /// >>> bundle.accumulate_sample(worker.prepare_sample([]))
    ///
    /// Parameters
    /// ----------
    /// sample : ObservableSample
    ///     One complete independent draw after weighting and group-local mitigation.
    fn accumulate_sample(&mut self, sample: &PyObservableSample) -> PyResult<()> {
        self.inner
            .accumulate_sample(&sample.inner)
            .map_err(error::observable)
    }

    /// Inspect complete statistics, including covariance and transformation provenance.
    ///
    /// Examples
    /// --------
    /// >>> snapshot = bundle.snapshot()
    fn snapshot(&self) -> PyObservableSnapshot {
        PyObservableSnapshot {
            inner: self.inner.snapshot_bundle(),
        }
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[spenso_macros::track_usage(crate::citations::record_observables)]
#[pymethods]
impl PyObservableAccumulator {
    /// Combine disjoint parts of one draw, not independent samples. Each part must
    /// contain complete mitigation groups. Weights and mitigation have already been applied.
    ///
    /// Examples
    /// --------
    /// >>> parts = [accumulator.prepare_sample([]), accumulator.prepare_sample([])]
    /// >>> combined = accumulator.combine_same_draw(parts)
    /// >>> accumulator.accumulate_contribution(combined)
    ///
    /// Parameters
    /// ----------
    /// parts : list[ObservableSample]
    ///     Disjoint contributions from the same draw, each containing complete mitigation groups.
    fn combine_same_draw(
        &self,
        parts: Vec<PyRef<'_, PyObservableSample>>,
    ) -> PyResult<PyObservableSample> {
        Ok(PyObservableSample {
            inner: self
                .inner
                .definition()
                .combine_same_draw(parts.iter().map(|part| &part.inner))
                .map_err(error::observable)?,
        })
    }

    /// Accumulate one assembled draw without recalculating quantities or weights.
    /// See combine_same_draw for an example.
    ///
    /// Examples
    /// --------
    /// >>> worker = hep.observables.ObservableAccumulator('{}')
    /// >>> worker.accumulate_contribution(worker.prepare_sample([]))
    ///
    /// Parameters
    /// ----------
    /// sample : ObservableSample
    ///     Complete, already weighted contribution to count as one independent draw.
    fn accumulate_contribution(&mut self, sample: &PyObservableSample) -> PyResult<()> {
        self.inner
            .accumulate_contribution(&sample.inner)
            .map_err(error::observable)
    }

    /// Export definitions without any accumulated statistics.
    ///
    /// Examples
    /// --------
    /// >>> source = accumulator.definition_json()
    fn definition_json(&self) -> PyResult<String> {
        serde_json::to_string(self.inner.definition()).map_err(error::observable)
    }

    /// Construct a sparse worker from a resolved standalone or GammaLoop definition.
    ///
    /// Examples
    /// --------
    /// >>> worker = hep.observables.ObservableAccumulator.from_definition_json(accumulator.definition_json())
    ///
    /// Parameters
    /// ----------
    /// source : str
    ///     Exported bundle definition, not a snapshot.
    #[staticmethod]
    fn from_definition_json(source: &str) -> PyResult<Self> {
        let definition: ObservableBundleDefinition =
            serde_json::from_str(source).map_err(error::observable)?;
        Ok(Self {
            inner: definition.worker(),
        })
    }

    /// Transfer only new sparse statistics and reset the pending worker batch.
    ///
    /// Examples
    /// --------
    /// >>> delta = accumulator.take_delta()
    fn take_delta(&mut self) -> PyObservableBatchDelta {
        PyObservableBatchDelta {
            inner: self.inner.take_delta(),
        }
    }

    /// Reduce a compatible sparse batch, for example in a tree of workers.
    ///
    /// Examples
    /// --------
    /// >>> definition = accumulator.definition_json()
    /// >>> worker = hep.observables.ObservableAccumulator.from_definition_json(definition)
    /// >>> worker.accumulate_sample([[event]])
    /// >>> accumulator.merge_delta(worker.take_delta())
    ///
    /// Parameters
    /// ----------
    /// delta : ObservableBatchDelta
    ///     Independent batch to add exactly once.
    fn merge_delta(&mut self, delta: &PyObservableBatchDelta) -> PyResult<()> {
        self.inner
            .merge_delta(&delta.inner)
            .map_err(error::observable)
    }

    /// Finalize one retained draw without accumulating its moments.
    ///
    /// Examples
    /// --------
    /// >>> contribution = accumulator.prepare_sample([[event]])
    ///
    /// Parameters
    /// ----------
    /// event_groups : list[list[ObservableEvent]]
    ///     All retained correlated groups from one independent draw.
    /// coefficient : float, optional
    ///     Complete finite outer sampling weight.
    #[pyo3(signature = (event_groups, coefficient=1.0))]
    fn prepare_sample(
        &mut self,
        event_groups: Vec<Vec<PyObservableEvent>>,
        coefficient: f64,
    ) -> PyResult<PyObservableSample> {
        let groups: Vec<_> = event_groups
            .into_iter()
            .map(|group| group.into_iter().map(|event| event.inner).collect())
            .collect();
        Ok(PyObservableSample {
            inner: self
                .inner
                .prepare_sample(&groups, &coefficient)
                .map_err(error::observable)?,
        })
    }
    /// Explicitly estimate one definition's statistical storage, without allocation.
    /// The JSON report excludes event-dependent buffers and allocator overhead.
    ///
    /// Examples
    /// --------
    /// >>> import json
    /// >>> from symbolica.community import hepkit as hep
    /// >>> report = hep.observables.ObservableAccumulator.estimate_memory('{"quantity":"x","n_bins":100,"covariance":{"type":"full"}}')
    /// >>> assert json.loads(report)["bin_count"] == 100
    ///
    /// Parameters
    /// ----------
    /// definition_json : str
    ///     One observable definition, not an entire processing configuration.
    /// resolved_discrete_bins : int, optional
    ///     Bin count for a process-dependent discrete domain.
    #[staticmethod]
    #[pyo3(signature = (definition_json, resolved_discrete_bins=None))]
    fn estimate_memory(
        definition_json: &str,
        resolved_discrete_bins: Option<usize>,
    ) -> PyResult<String> {
        let definition: ObservableSettings =
            serde_json::from_str(definition_json).map_err(error::observable)?;
        let estimate = definition
            .estimate_memory(resolved_discrete_bins)
            .map_err(error::observable)?;
        serde_json::to_string(&estimate).map_err(error::observable)
    }

    /// Compile settings, supplying explicit jet defaults when no model is present.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableAccumulator`` class example:
    ///
    /// >>> accumulator = hep.observables.ObservableAccumulator(settings)
    ///
    /// Parameters
    /// ----------
    /// settings_json : str
    ///     Named quantities, selectors, and observables using the GammaLoop settings schema.
    /// default_clustered_pdgs : list[int], optional
    ///     Application-resolved defaults for jet definitions with no explicit PDGs.
    #[new]
    #[pyo3(signature = (settings_json, default_clustered_pdgs=None))]
    fn new(settings_json: &str, default_clustered_pdgs: Option<Vec<isize>>) -> PyResult<Self> {
        let settings: EventProcessingSettings =
            serde_json::from_str(settings_json).map_err(error::observable)?;
        Ok(Self {
            inner: EventProcessingRuntime::from_settings_with_context(
                &settings,
                default_clustered_pdgs.as_deref(),
                None,
            )
            .map_err(error::observable)?,
        })
    }

    /// Test active global selectors without adding a statistical sample.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableAccumulator`` class example:
    ///
    /// >>> assert accumulator.passes_selectors(event)
    ///
    /// Parameters
    /// ----------
    /// event : ObservableEvent
    ///     Candidate event to select before collecting a sample's retained groups.
    fn passes_selectors(&mut self, event: &PyObservableEvent) -> bool {
        self.inner.process_event(&event.inner)
    }

    /// Accumulate one complete independent draw; a zero coefficient still counts.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableAccumulator`` class example:
    ///
    /// >>> accumulator.accumulate_sample([[event]], coefficient=2.0)
    ///
    /// Parameters
    /// ----------
    /// event_groups : list[list[ObservableEvent]]
    ///     All retained groups from one draw, with mitigation confined to each group.
    /// coefficient : float
    ///     Finite complete outer sampling weight; it is not already in event weights.
    #[pyo3(signature = (event_groups, coefficient=1.0))]
    fn accumulate_sample(
        &mut self,
        event_groups: Vec<Vec<PyObservableEvent>>,
        coefficient: f64,
    ) -> PyResult<()> {
        let groups: Vec<_> = event_groups
            .into_iter()
            .map(|group| group.into_iter().map(|event| event.inner).collect())
            .collect();
        self.inner
            .accumulate_sample(&groups, &coefficient)
            .map_err(error::observable)
    }

    /// Return complete raw statistics.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableAccumulator`` class example:
    ///
    /// >>> snapshot = accumulator.snapshot()
    ///
    /// Raises
    /// ------
    /// ObservableError
    ///     If pending and committed moments cannot be combined. The worker is unchanged.
    fn snapshot(&self) -> PyResult<PyObservableSnapshot> {
        Ok(PyObservableSnapshot {
            inner: self.inner.snapshot_bundle().map_err(error::observable)?,
        })
    }

    /// Resume compatible raw statistics without accumulating an extra sample.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableAccumulator`` class example:
    ///
    /// >>> accumulator.restore_snapshot(snapshot)
    ///
    /// Parameters
    /// ----------
    /// snapshot : ObservableSnapshot
    ///     Complete raw statistics to replace the current accumulator state.
    fn restore_snapshot(&mut self, snapshot: &PyObservableSnapshot) -> PyResult<()> {
        self.inner
            .restore_snapshot_bundle(&snapshot.inner)
            .map_err(error::observable)
    }

    /// Merge the complete statistics of another independent sample batch.
    ///
    /// Examples
    /// --------
    /// Using the ``ObservableAccumulator`` class example:
    ///
    /// >>> accumulator.merge_snapshot(snapshot)
    ///
    /// Parameters
    /// ----------
    /// snapshot : ObservableSnapshot
    ///     Compatible raw statistics to add to the current state.
    fn merge_snapshot(&mut self, snapshot: &PyObservableSnapshot) -> PyResult<()> {
        self.inner
            .merge_snapshot(&snapshot.inner)
            .map_err(error::observable)
    }
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyObservableEvent>()?;
    module.add_class::<PyObservableEntry>()?;
    module.add_class::<PyObservableQuantity>()?;
    module.add_class::<PyObservableSnapshot>()?;
    module.add_class::<PyObservableAccumulator>()?;
    module.add_class::<PyObservableBundle>()?;
    module.add_class::<PyObservableBatchDelta>()?;
    module.add_class::<PyObservableSample>()?;
    module.add_class::<PyRebinningDescriptor>()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::PACKAGE;
    use pyo3::Python;
    use pyo3::types::{PyDict, PyDictMethods, PyModule};

    #[test]
    fn standalone_observable_bindings_preserve_misbinning() {
        Python::initialize();
        Python::attach(|python| {
            let module = PyModule::new(python, PACKAGE).unwrap();
            crate::initialize_feynkit(&module).unwrap();
            let locals = PyDict::new(python);
            locals.set_item("hep", module).unwrap();
            python
                .run(
                    c"
import json
momentum = hep.FourMomentum(5, 3, 4, 0)
for incoming, outgoing, incoming_pdgs, outgoing_pdgs in [
    ([momentum], [], [], []),
    ([], [], [1], []),
    ([], [momentum], [], []),
    ([], [], [], [1]),
]:
    try:
        hep.observables.ObservableEvent(incoming, outgoing, incoming_pdgs, outgoing_pdgs)
    except hep.observables.ObservableError as error:
        assert error.__cause__ is not None
    else:
        raise AssertionError('mismatched momentum and PDG lengths accepted')
try:
    hep.observables.ObservableEvent([], [], [], [], metadata_json='invalid JSON')
except hep.observables.ObservableError as error:
    assert error.__cause__ is not None
else:
    raise AssertionError('invalid metadata accepted')
definition = {'type': 'particle', 'pdgs': [1], 'quantity': 'Px'}
quantity = hep.observables.ObservableQuantity(json.dumps(definition))
events = [hep.observables.ObservableEvent([], [hep.FourMomentum(4, value, 0, 0)], [], [1], (weight, 0))
          for value, weight in [(0.75, 10), (1.25, -6)]]
assert quantity.evaluate(events[0])[0].value == 0.75
settings = {'quantities': {'px': definition}, 'observables': {'px': {
    'quantity': 'px', 'kind': 'continuous', 'x_min': 0, 'x_max': 2, 'n_bins': 2,
    'misbinning_max_normalized_distance': 0.51}}}
accumulator = hep.observables.ObservableAccumulator(json.dumps(settings))
accumulator.accumulate_sample([events])
accumulator.accumulate_sample([events], 0)
snapshot = accumulator.snapshot()
raw = json.loads(snapshot.to_json())['histograms']['px']
assert raw['sample_count'] == 2
assert raw['statistics']['mitigated_cluster_count'] == 1
assert [entry['sum_weights'] for entry in raw['bins']] == [2, 2]
assert snapshot.integral('px') == (2.0, 2.0)
coarse = snapshot.rebin('px', 2)
assert json.loads(coarse.to_json())['histograms']['px']['bins'][0]['sum_weights_squared'] == 16
assert json.loads(coarse.statistical_status_json('px'))['rebinned']
assert snapshot.rebin_to_edges('px', [0.0, 2.0]).to_json() == coarse.to_json()
assert snapshot.covariance('px', 0, 1) == 1.0
options = snapshot.rebinning_descriptor('px')
assert options.supported and options.bin_count == 2
assert options.uniform_factors() == [1, 2]
assert options.allows([0, 2]) and options.rejection_reason([0, 2]) is None
assert not options.allows([0, 3]) and options.rejection_reason([0, 3])
assert snapshot.rebin_at('px', [0, 2]).to_json() == coarse.to_json()
multi_settings = json.loads(json.dumps(settings))
multi_settings['observables']['untouched'] = dict(settings['observables']['px'])
multi = hep.observables.ObservableAccumulator(json.dumps(multi_settings))
multi.accumulate_sample([events])
multi_snapshot = multi.snapshot()
original_json = multi_snapshot.to_json()
original = json.loads(original_json)
for replacement in [
    multi_snapshot.rebin('px', 2),
    multi_snapshot.rebin_at('px', [0, 2]),
    multi_snapshot.rebin_to_edges('px', [0.0, 2.0]),
]:
    replaced = json.loads(replacement.to_json())
    assert replaced['histograms']['untouched'] == original['histograms']['untouched']
    assert len(replaced['histograms']['px']['bins']) == 1
assert multi_snapshot.to_json() == original_json
estimate = json.loads(hep.observables.ObservableAccumulator.estimate_memory(json.dumps(settings['observables']['px'])))
assert estimate['bin_count'] == 2
receiver = hep.observables.ObservableBundle(accumulator.definition_json())
worker = hep.observables.ObservableAccumulator.from_definition_json(accumulator.definition_json())
prepared = worker.prepare_sample([events])
receiver.accumulate_sample(hep.observables.ObservableSample.from_json(prepared.to_json()))
worker.accumulate_sample([events], 0)
delta = worker.take_delta()
assert delta.sample_count == 1
receiver.merge_delta(hep.observables.ObservableBatchDelta.from_json(delta.to_json()))
assert receiver.snapshot().to_json() == snapshot.to_json()
assert worker.take_delta().sample_count == 0
assert isinstance(delta.to_bytes(), bytes)
assert hep.observables.ObservableBatchDelta.from_bytes(delta.to_bytes()).to_json() == delta.to_json()
assert hep.observables.ObservableSample.from_bytes(prepared.to_bytes()).to_json() == prepared.to_json()
for malformed in [delta.to_bytes()[:-1], delta.to_bytes() + b'x', prepared.to_bytes()]:
    try:
        hep.observables.ObservableBatchDelta.from_bytes(malformed)
    except hep.observables.ObservableError:
        pass
    else:
        raise AssertionError('invalid binary framing accepted')
combined = worker.combine_same_draw([prepared, hep.observables.ObservableSample.from_bytes(prepared.to_bytes())])
assert combined.to_json() == worker.prepare_sample([events, events]).to_json()
worker.accumulate_contribution(combined)
assert worker.take_delta().sample_count == 1
restored = hep.observables.ObservableSnapshot.from_json(snapshot.to_json())
malformed = json.loads(snapshot.to_json())
malformed['histograms']['px']['bins'][0]['sum_weights_squared'] = -1.0
try:
    hep.observables.ObservableSnapshot.from_json(json.dumps(malformed))
except hep.observables.ObservableError as error:
    assert error.__cause__ is not None
else:
    raise AssertionError('invalid snapshot moments accepted')
accumulator.merge_snapshot(restored)
assert json.loads(accumulator.snapshot().to_json())['histograms']['px']['sample_count'] == 4
try:
    accumulator.accumulate_sample([events], float('inf'))
except hep.observables.ObservableError:
    pass
else:
    raise AssertionError('nonfinite coefficient accepted')
",
                    Some(&locals),
                    Some(&locals),
                )
                .unwrap();
        });
    }
}
