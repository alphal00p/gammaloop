//! Python metadata access independent of GammaLoopAPI construction.

use crate::python;
use crate::state_metadata::{CoordinateSpace, DescribeRequest, MetadataError, StateMetadataReader};
use pyo3::exceptions::PyValueError;
use pyo3::{pyclass, pymethods, Bound, PyAny, PyErr, PyResult, Python};
use std::path::PathBuf;

/// Read saved-state metadata without constructing GammaLoopAPI or loading evaluators.
///
/// Example: reader = StateMetadataReader("state"); description = reader.describe_integrand().
/// Metadata failures raise ValueError(code, message); codes include missing,
/// incomplete_save, revision_mismatch, requires_preparation, and invalid_selection.
#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pyclass)]
#[pyclass(name = "StateMetadataReader", frozen, from_py_object)]
#[derive(Clone)]
pub(super) struct PyStateMetadataReader {
    inner: StateMetadataReader,
}

#[cfg_attr(feature = "python-stubs", pyo3_stub_gen::derive::gen_stub_pymethods)]
#[pymethods]
impl PyStateMetadataReader {
    /// Open a committed metadata revision, without repairing or upgrading the state.
    /// Example: reader = StateMetadataReader("state", expected_revision=revision).
    #[new]
    #[pyo3(signature = (state_folder, expected_revision=None))]
    fn new(state_folder: PathBuf, expected_revision: Option<&str>) -> PyResult<Self> {
        let inner = StateMetadataReader::open(state_folder).map_err(Self::error)?;
        if expected_revision.is_some_and(|revision| revision != inner.metadata().revision) {
            return Err(Self::error(MetadataError::RevisionMismatch));
        }
        Ok(Self { inner })
    }

    /// Portable identity of the saved metadata and recorded artifact contents.
    #[getter]
    fn revision(&self) -> &str {
        &self.inner.metadata().revision
    }

    /// Detached catalogue, model references, artifact inventory, and saved definitions.
    #[getter]
    fn metadata<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let value =
            serde_json::to_value(self.inner.metadata()).map_err(python::to_py_value_error)?;
        python::py_builtin_from_json_value(py, &value)
    }

    /// Resolve selection and supported runtime overrides using data only.
    /// `graph_groups` indexes the catalogue after sampling.graph_names filtering.
    /// `overrides_json` is a runtime-settings object; arrays replace, objects merge.
    /// Arbitrary preprocessing commands explicitly require full preparation.
    /// Example: reader.describe_integrand(process_id=0, overrides_json='{"sampling":{"graphs":"monte_carlo"}}').
    #[pyo3(signature = (*, process_id=None, process_name=None, integrand_name=None, graph_groups=None, momentum_space=false, overrides_json="{}", preprocessing_commands=None))]
    #[allow(
        clippy::too_many_arguments,
        reason = "Python keyword-only arguments preserve the existing introspection interface"
    )]
    fn describe_integrand<'py>(
        &self,
        py: Python<'py>,
        process_id: Option<usize>,
        process_name: Option<String>,
        integrand_name: Option<String>,
        graph_groups: Option<Vec<usize>>,
        momentum_space: bool,
        overrides_json: &str,
        preprocessing_commands: Option<Vec<String>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let request = DescribeRequest {
            process_id,
            process_name,
            integrand_name,
            graph_groups,
            coordinate_space: if momentum_space {
                CoordinateSpace::MomentumSpace
            } else {
                CoordinateSpace::XSpace
            },
            overrides: serde_json::from_str(overrides_json)
                .map_err(|error| Self::error(error.into()))?,
            preprocessing_commands: preprocessing_commands.unwrap_or_default(),
        };
        let description = self
            .inner
            .describe_integrand(&request)
            .map_err(Self::error)?;
        let value = serde_json::to_value(description).map_err(python::to_py_value_error)?;
        python::py_builtin_from_json_value(py, &value)
    }

    /// Check for a managed revision change without hashing large artifacts.
    /// Example: reader.ensure_current().
    fn ensure_current(&self) -> PyResult<()> {
        self.inner.ensure_current().map_err(Self::error)
    }

    /// Explicitly hash saved artifacts to detect unmanaged edits or incomplete copies.
    /// Example: reader.verify_integrity().
    fn verify_integrity(&self) -> PyResult<()> {
        self.inner.verify_integrity().map_err(Self::error)
    }

    /// Read and verify one referenced JSON artifact, without constructing a Model.
    /// Example: model = reader.read_json_artifact(reader.metadata["model"]["definition"]).
    fn read_json_artifact<'py>(&self, py: Python<'py>, path: &str) -> PyResult<Bound<'py, PyAny>> {
        let value = self.inner.read_json_artifact(path).map_err(Self::error)?;
        python::py_builtin_from_json_value(py, &value)
    }
}

impl PyStateMetadataReader {
    fn error(error: MetadataError) -> PyErr {
        let code = match &error {
            MetadataError::Missing => "missing",
            MetadataError::ReadLeaseUnavailable => "read_lease_unavailable",
            MetadataError::IncompleteSave => "incomplete_save",
            MetadataError::UnsupportedSchema(_) => "unsupported_schema",
            MetadataError::RevisionMismatch => "revision_mismatch",
            MetadataError::Selection(_) | MetadataError::SelectionResolution(_) => {
                "invalid_selection"
            }
            MetadataError::Configuration(_)
            | MetadataError::ConfigurationResolution(_)
            | MetadataError::Sampling(_) => "invalid_configuration",
            MetadataError::RequiresPreparation { .. } => "requires_preparation",
            MetadataError::ArtifactPath(_) => "invalid_artifact_path",
            MetadataError::ArtifactChanged(_) => "artifact_changed",
            MetadataError::Io(_) => "io",
            MetadataError::Json(_) => "invalid_json",
        };
        PyValueError::new_err((code, error.to_string()))
    }
}

#[cfg(test)]
mod tests {
    use super::PyStateMetadataReader;
    use crate::state::State;
    use pyo3::types::PyAnyMethods;
    use pyo3::{PyResult, Python};
    use tempfile::TempDir;

    #[test]
    fn python_state_metadata_reader_is_independent_and_reports_error_codes() {
        let folder = TempDir::new().unwrap();
        State::new_test().save(folder.path(), true, false).unwrap();
        Python::attach(|py| -> PyResult<()> {
            let reader = PyStateMetadataReader::new(folder.path().to_path_buf(), None)?;
            assert_eq!(reader.revision().len(), 64);
            let metadata = reader.metadata(py)?;
            assert_eq!(metadata.get_item("processes")?.len()?, 0);
            let error = reader
                .describe_integrand(py, None, None, None, None, false, "not JSON", None)
                .unwrap_err();
            let (code, _message): (String, String) = error.value(py).getattr("args")?.extract()?;
            assert_eq!(code, "invalid_json");
            reader.verify_integrity()?;
            Ok(())
        })
        .unwrap();
    }
}
