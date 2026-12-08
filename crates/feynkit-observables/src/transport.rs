//! Shared binary transport for both Python hosts and standalone Rust callers.

use crate::definition::PROTOCOL_VERSION;
use crate::{ObservableBatchDelta, ObservableError, ObservableSample, Result};
use bincode::config;
use bincode::serde as bincode_serde;
use serde::Serialize;
use serde::de::DeserializeOwned;
use std::io::Write;

const DELTA_MAGIC: &[u8; 8] = b"FKOBD\0\0\x03";
const SAMPLE_MAGIC: &[u8; 8] = b"FKOBS\0\0\x03";

fn encode(value: &impl Serialize, magic: &[u8; 8]) -> Result<Vec<u8>> {
    let mut bytes = Vec::new();
    encode_into(value, magic, &mut bytes)?;
    Ok(bytes)
}

fn encode_into(value: &impl Serialize, magic: &[u8; 8], mut writer: impl Write) -> Result<()> {
    writer.write_all(magic)?;
    bincode_serde::encode_into_std_write(value, &mut writer, config::standard())?;
    Ok(())
}

fn decode<Value: DeserializeOwned>(bytes: &[u8], magic: &[u8; 8]) -> Result<Value> {
    let payload = bytes.strip_prefix(magic.as_slice()).ok_or_else(|| {
        ObservableError::InvalidContribution("unknown binary payload kind or wire version".into())
    })?;
    let (value, consumed) = bincode_serde::decode_from_slice(payload, config::standard())?;
    if consumed != payload.len() {
        return Err(ObservableError::InvalidContribution(
            "trailing binary payload bytes".into(),
        ));
    }
    Ok(value)
}

impl ObservableBatchDelta {
    /// Write the same envelope as [`Self::to_bytes`] directly to a writer or reused
    /// buffer. No intermediate byte vector is allocated. On I/O failure the writer
    /// may contain a partial envelope; numerical state is unchanged.
    ///
    /// ```
    /// use feynkit_observables::ObservableBundleDefinition;
    /// let delta = ObservableBundleDefinition::default().worker().take_delta();
    /// let mut buffer = Vec::new();
    /// delta.write_to(&mut buffer)?;
    /// assert_eq!(buffer, delta.to_bytes()?);
    /// # Ok::<(), feynkit_observables::ObservableError>(())
    /// ```
    ///
    /// # Errors
    /// Propagates encoding and writer errors.
    pub fn write_to(&self, writer: impl Write) -> Result<()> {
        encode_into(self, DELTA_MAGIC, writer)
    }

    /// Encode a versioned binary delta shared by the GammaLoop and FeynKit
    /// Python APIs. No definition or dense histogram storage is included.
    ///
    /// ```
    /// use feynkit_observables::{EventProcessingSettings, ObservableBatchDelta, ObservableBundleDefinition};
    /// let definition = ObservableBundleDefinition::new(&EventProcessingSettings::default())?;
    /// let mut worker = definition.worker();
    /// worker.accumulate_sample(&Vec::new(), &1.0_f64)?;
    /// let delta = worker.take_delta();
    /// assert_eq!(ObservableBatchDelta::from_bytes(&delta.to_bytes()?)?, delta);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Propagates binary encoding errors.
    pub fn to_bytes(&self) -> Result<Vec<u8>> {
        encode(self, DELTA_MAGIC)
    }

    /// Decode exactly one payload produced by [`Self::to_bytes`]. Definition
    /// compatibility and statistical structure are validated when merging.
    ///
    /// # Errors
    /// Rejects unsupported versions, wrong payload kinds, truncation, and trailing bytes.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let delta: Self = decode(bytes, DELTA_MAGIC)?;
        if delta.version != PROTOCOL_VERSION {
            return Err(ObservableError::InvalidContribution(
                "unsupported observable protocol version".into(),
            ));
        }
        Ok(delta)
    }
}

impl ObservableSample {
    /// Encode directly to a writer; see [`ObservableBatchDelta::write_to`] for
    /// buffer reuse and the partial-write failure contract.
    ///
    /// # Errors
    /// Propagates encoding and writer errors.
    pub fn write_to(&self, writer: impl Write) -> Result<()> {
        encode_into(self, SAMPLE_MAGIC, writer)
    }

    /// Encode a same-draw contribution for transport before forming moments.
    /// See [`ObservableBundleDefinition::combine_same_draw`](crate::ObservableBundleDefinition::combine_same_draw).
    ///
    /// # Errors
    /// Propagates binary encoding errors.
    pub fn to_bytes(&self) -> Result<Vec<u8>> {
        encode(self, SAMPLE_MAGIC)
    }

    /// Decode a contribution produced by [`Self::to_bytes`]. Its definition and
    /// bin structure are checked on combination or accumulation.
    ///
    /// # Errors
    /// Rejects unsupported versions, wrong payload kinds, truncation, and trailing bytes.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self> {
        let sample: Self = decode(bytes, SAMPLE_MAGIC)?;
        if sample.version != PROTOCOL_VERSION {
            return Err(ObservableError::InvalidContribution(
                "unsupported observable protocol version".into(),
            ));
        }
        Ok(sample)
    }
}
