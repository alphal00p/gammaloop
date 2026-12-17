//! Saved external evaluator reference, without loading the referenced library.

use bincode::{Decode, Encode};
use serde::{Deserialize, Serialize};
use spenso::algebra::complex::Complex;
use spenso::algebra::complex::symbolica_traits::CompiledComplexEvaluatorSpenso;
use std::marker::PhantomData;
use std::path::{Path, PathBuf};
use symbolica::evaluate::EvaluatorLoader;

/// Data-only compiled library reference. Its wire fields match Symbolica's compiled
/// code reference, so inspecting [`Self::path`] never loads a shared library.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize, Encode, Decode)]
pub struct ExternalCompiledArtifact {
    path: PathBuf,
    function_name: String,
    _phantom: PhantomData<Complex<f64>>,
}

impl ExternalCompiledArtifact {
    pub(super) fn new(path: &Path, function_name: &str) -> Self {
        Self {
            path: path.to_path_buf(),
            function_name: function_name.to_owned(),
            _phantom: PhantomData,
        }
    }

    /// Stored library location, without checking existence or activating the evaluator.
    /// See [`super::ProcessIntegrand::external_artifact_paths`] for inventory collection.
    pub fn path(&self) -> &Path {
        &self.path
    }

    pub(super) fn load(&self) -> Result<CompiledComplexEvaluatorSpenso, String> {
        CompiledComplexEvaluatorSpenso::load(&self.path, &self.function_name)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use bincode::config;
    use serde_json::json;
    use symbolica::evaluate::CompiledCode;

    #[test]
    fn reference_preserves_symbolica_wire_format_without_loading() {
        let reference =
            json!({"path":"missing-library.so", "function_name":"evaluate", "_phantom":null});
        let symbolica: CompiledCode<Complex<f64>> =
            serde_json::from_value(reference.clone()).unwrap();
        let owned = ExternalCompiledArtifact::new(Path::new("missing-library.so"), "evaluate");
        assert_eq!(serde_json::to_value(&owned).unwrap(), reference);
        let bytes = bincode::encode_to_vec(&symbolica, config::standard()).unwrap();
        assert_eq!(
            bytes,
            bincode::encode_to_vec(&owned, config::standard()).unwrap()
        );
        let (decoded, consumed): (ExternalCompiledArtifact, _) =
            bincode::decode_from_slice(&bytes, config::standard()).unwrap();
        assert_eq!(consumed, bytes.len());
        assert_eq!(decoded.path(), Path::new("missing-library.so"));
    }
}
