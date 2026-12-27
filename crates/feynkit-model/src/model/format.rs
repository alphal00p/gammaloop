//! Version and key checks at the model JSON boundary.

use serde::de::Error;
use serde::{Deserialize, Deserializer};
use serde_json::Error as JsonError;

use crate::ModelError;

/// The version of the model file format read here, and that of a file that names none.
pub(super) const SCHEMA_VERSION: u32 = 1;

pub(super) const fn schema_version() -> u32 {
    SCHEMA_VERSION
}

fn check_version(found: u32) -> Result<u32, ModelError> {
    if found == SCHEMA_VERSION {
        Ok(found)
    } else {
        Err(ModelError::UnsupportedSchemaVersion {
            expected: SCHEMA_VERSION,
            found,
        })
    }
}

/// Read the `schema_version` of a model definition.
///
/// The definition is read key by key, so an unknown key that stands before the version is
/// reported first. [`read_error`] looks ahead where the whole text is at hand.
pub(super) fn supported_version<'de, D>(deserializer: D) -> Result<u32, D::Error>
where
    D: Deserializer<'de>,
{
    check_version(u32::deserialize(deserializer)?).map_err(D::Error::custom)
}

/// The part of a model file that is read whatever its version.
#[derive(Deserialize)]
#[serde(expecting = "a model object")]
struct Header {
    #[serde(default = "schema_version")]
    schema_version: u32,
}

/// The error for a model text that could not be read as a definition.
///
/// A file of another version is reported as such, and not by the first key that this version
/// does not have.
pub(super) fn read_error(json: &str, error: JsonError) -> ModelError {
    serde_json::from_str(json)
        .ok()
        .and_then(|Header { schema_version }| check_version(schema_version).err())
        .unwrap_or_else(|| error.into())
}
