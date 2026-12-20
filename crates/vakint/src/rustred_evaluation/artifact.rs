use std::sync::Arc;
#[cfg(test)]
use std::sync::LazyLock;

#[cfg(test)]
use rustred::foundry::artifact::ArtifactSchemaVersion;
use rustred::foundry::artifact::{ArtifactPersistenceError, ClosedArtifact};
use sha2::{Digest, Sha256};

use super::RustRedEvaluationError;
#[cfg(test)]
use super::terminal::{TerminalCatalog, TerminalManifest, TerminalSource};

#[cfg(test)]
const K1_BYTES: &[u8] = include_bytes!("../../data/rustred/vacuum/1L/ibps/rules.rrbin");
#[cfg(test)]
const K3_BYTES: &[u8] = include_bytes!("../../data/rustred/vacuum/2L/ibps/rules.rrbin");
#[cfg(test)]
const K6_BYTES: &[u8] = include_bytes!("../../data/rustred/vacuum/3L/ibps/rules.rrbin");

#[cfg(test)]
const K1_ALGORITHM_ID: &str = "rustred.generated.one-loop-unit-mass-tadpole.v1";
const K1_FAMILY_FINGERPRINT: &str = "rustred-integral-family-v2;N37:rustred-one-loop-unit-mass-tadpole-v1;L1;1:k;E0;P1;1:d;Q1,0,1;M;RY1,1;I+1;X1;Y1,1;I+1;X0;D1;RY1,1;I-1;X0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;G0;U1;RY1,0;Y1,1;I+1;X0;";
#[cfg(test)]
const K3_ALGORITHM_ID: &str = "rustred.generated.two-loop-unit-mass-sunset.v1";
const K3_FAMILY_FINGERPRINT: &str = "rustred-integral-family-v2;N36:rustred-two-loop-unit-mass-sunset-v1;L2;2:k1;2:k2;E0;P1;1:d;Q2,0,3;M;RY1,1;I+1;X1;Y1,1;I+1;X0;D3;RY1,1;I-1;X0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,1;I-1;X0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;RY1,1;I-1;X0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;RY1,1;I+2;X0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;G0;U3;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;";

#[cfg(test)]
const K6_ALGORITHM_ID: &str = "rustred.source-port-original-domain.v1";
const K6_FAMILY_FINGERPRINT: &str = "rustred-integral-family-v2;N41:rustred_three_loop_unit_mass_vacuum_k6_v1;L3;2:k1;2:k2;2:k3;E0;P1;1:d;Q3,0,6;M;RY1,1;I+1;X1;Y1,1;I+1;X0;D6;RY1,1;I-1;X0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,1;I-1;X0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,1;I-1;X0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;RY1,1;I-1;X0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,1;I-2;X0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;RY1,1;I-1;X0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;RY1,1;I-2;X0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,1;I-1;X0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;RY1,1;I-2;X0;Y1,1;I+1;X0;RY1,1;I+1;X0;Y1,1;I+1;X0;G0;U6;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;RY1,0;Y1,1;I+1;X0;";

fn decode_current_artifact(bytes: &[u8]) -> Result<ClosedArtifact, ArtifactPersistenceError> {
    ClosedArtifact::decode_durable(bytes)
}

// The shipped files and the pinned RustRed revision are one atomic versioned
// contract. These are verified generated native Symbolica payloads, not arbitrary
// user files. Decode and replay only the current RustRed schema: obsolete schemas
// intentionally have no Vakint migration, compatibility reader, or fallback.
#[cfg(test)]
struct FamilyAssets {
    artifact: Arc<ClosedArtifact>,
    source_digest: [u8; 32],
}

/// The digest and artifact originate from the same authenticated immutable
/// byte buffer. Cache identity never rereads a path or reencodes Symbolica state.
#[derive(Clone)]
pub(super) struct ArtifactSnapshot {
    artifact: Arc<ClosedArtifact>,
    source_digest: [u8; 32],
}

impl ArtifactSnapshot {
    pub(super) fn program(&self) -> rustred::reduction::ClosedUnitMassProgram<'static> {
        rustred::reduction::ClosedUnitMassProgram::from_shared(
            Arc::clone(&self.artifact),
            self.source_digest,
        )
    }

    pub(super) fn artifact(&self) -> &ClosedArtifact {
        &self.artifact
    }

    pub(super) fn source_digest(&self) -> [u8; 32] {
        self.source_digest
    }

    /// The Ordered step-cache identity of this closed program loaded from
    /// data `data_version`: its rule tables are the sha256 of the rule bytes
    /// computed on load (the pack manifest's verified digest, or a local
    /// override's own digest).
    pub(super) fn ordered_cache_program(
        &self,
        loop_count: usize,
        name: &str,
        data_version: &str,
    ) -> super::cache::OrderedCacheProgram {
        super::cache::OrderedCacheProgram::new(
            loop_count,
            name,
            data_version,
            self.source_digest,
            self.ordered_step_cache_binding(),
        )
    }

    /// Binding of an Ordered step cache to this closed program: adapter,
    /// family and coefficient variables (closed artifacts have no unresolved
    /// policy or terminal convention). The rule bytes are not digested again;
    /// Vakint keys its caches by their load-time sha256 as well.
    pub(super) fn ordered_step_cache_binding(&self) -> rustred::reduction::OrderedStepCacheBinding {
        rustred::reduction::OrderedStepCacheBinding::new(
            rustred::reduction::OrderedStepCacheAdapter::ClosedArtifact,
            self.artifact.family_fingerprint(),
            self.artifact.coefficient_context(),
            None,
        )
    }
}

#[cfg(test)]
fn load_assets(
    bytes: &[u8],
    terminal_manifest: &TerminalManifest<'_>,
) -> Result<FamilyAssets, String> {
    let artifact = decode_current_artifact(bytes).map_err(|error| error.to_string())?;
    TerminalCatalog::compile(&artifact, terminal_manifest)?;
    Ok(FamilyAssets {
        artifact: Arc::new(artifact),
        source_digest: Sha256::digest(bytes).into(),
    })
}

#[cfg(test)]
static K1_ASSETS: LazyLock<Result<FamilyAssets, String>> = LazyLock::new(|| {
    let sources = [TerminalSource::exact_matad_basis(
        &[1],
        "-Gam(1,1)/(ep*(ep-1))",
    )];
    load_assets(
        K1_BYTES,
        &TerminalManifest::new(
            ArtifactSchemaVersion::V6,
            K1_ALGORITHM_ID,
            K1_FAMILY_FINGERPRINT,
            &sources,
        ),
    )
});
#[cfg(test)]
static K3_ASSETS: LazyLock<Result<FamilyAssets, String>> = LazyLock::new(|| {
    let sources = [
        TerminalSource::exact_matad_basis(&[0, 1, 1], "(Gam(1,1)/(ep*(ep-1)))^2"),
        TerminalSource::exact_matad_basis(&[1, 1, 1], "-miT111"),
    ];
    load_assets(
        K3_BYTES,
        &TerminalManifest::new(
            ArtifactSchemaVersion::V6,
            K3_ALGORITHM_ID,
            K3_FAMILY_FINGERPRINT,
            &sources,
        ),
    )
});

#[cfg(test)]
static K6_ASSETS: LazyLock<Result<FamilyAssets, String>> = LazyLock::new(|| {
    load_assets(
        K6_BYTES,
        &TerminalManifest::new(
            ArtifactSchemaVersion::V6,
            K6_ALGORITHM_ID,
            K6_FAMILY_FINGERPRINT,
            &super::terminal::k6::SOURCES,
        ),
    )
});

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ArtifactFamily {
    UnitMassVacuumK1,
    UnitMassVacuumK3,
    UnitMassVacuumK6,
}

/// Build-time registry view used by the matcher and future artifact loaders.
///
/// The registry deliberately contains only sealed assets.  A four-loop family
/// must be added here together with its durable bytes, authenticated family
/// fingerprint, and terminal manifest; there is no placeholder artifact and
/// no topology-name dispatch.  Keeping this lookup separate from matching
/// makes that addition an atomic registry change rather than a change to the
/// scalar reducer.
pub(super) const fn shipped_family_for_loop_count(loop_count: usize) -> Option<ArtifactFamily> {
    match loop_count {
        1 => Some(ArtifactFamily::UnitMassVacuumK1),
        2 => Some(ArtifactFamily::UnitMassVacuumK3),
        3 => Some(ArtifactFamily::UnitMassVacuumK6),
        _ => None,
    }
}

impl ArtifactFamily {
    pub(super) const fn name(self) -> &'static str {
        match self {
            Self::UnitMassVacuumK1 => "unit-mass-vacuum-k1",
            Self::UnitMassVacuumK3 => "unit-mass-vacuum-k3",
            Self::UnitMassVacuumK6 => "unit-mass-vacuum-k6",
        }
    }

    #[cfg(test)]
    fn assets(self) -> Result<&'static FamilyAssets, RustRedEvaluationError> {
        let loaded = match self {
            Self::UnitMassVacuumK1 => &*K1_ASSETS,
            Self::UnitMassVacuumK3 => &*K3_ASSETS,
            Self::UnitMassVacuumK6 => &*K6_ASSETS,
        };
        loaded
            .as_ref()
            .map_err(|detail| RustRedEvaluationError::ArtifactLoad {
                family: self.name(),
                detail: detail.clone(),
            })
    }

    #[cfg(test)]
    pub(super) fn artifact(self) -> Result<&'static ClosedArtifact, RustRedEvaluationError> {
        Ok(&self.assets()?.artifact)
    }

    #[cfg(test)]
    pub(super) fn snapshot(self) -> Result<ArtifactSnapshot, RustRedEvaluationError> {
        let assets = self.assets()?;
        Ok(ArtifactSnapshot {
            artifact: Arc::clone(&assets.artifact),
            source_digest: assets.source_digest,
        })
    }

    pub(super) fn loop_count(self) -> usize {
        match self {
            Self::UnitMassVacuumK1 => 1,
            Self::UnitMassVacuumK3 => 2,
            Self::UnitMassVacuumK6 => 3,
        }
    }

    pub(super) fn load_snapshot(
        self,
        bytes: &[u8],
    ) -> Result<ArtifactSnapshot, RustRedEvaluationError> {
        let artifact = decode_current_artifact(bytes).map_err(|error| {
            match RustRedEvaluationError::resource_cause(&error) {
                Some(resource) => RustRedEvaluationError::ResourceLimit(resource.clone()),
                None => super::data::failure(error),
            }
        })?;
        let expected = match self {
            Self::UnitMassVacuumK1 => K1_FAMILY_FINGERPRINT,
            Self::UnitMassVacuumK3 => K3_FAMILY_FINGERPRINT,
            Self::UnitMassVacuumK6 => K6_FAMILY_FINGERPRINT,
        };
        if artifact.family_fingerprint() != expected || artifact.common_mass_homogeneity().is_none()
        {
            return Err(super::data::failure(
                "external closed program has an incompatible family or capability",
            ));
        }
        Ok(ArtifactSnapshot {
            artifact: Arc::new(artifact),
            source_digest: Sha256::digest(bytes).into(),
        })
    }
}

#[cfg(test)]
mod tests {
    use rustred::foundry::artifact::{
        ArtifactPersistenceError, derive_one_loop_unit_mass_tadpole,
        derive_two_loop_unit_mass_sunset,
    };
    use rustred::persistence::{
        BinarySection, SectionTag, encode_program, equivalent_generated_programs, inspect_program,
    };

    use super::{
        ArtifactFamily, K1_BYTES, K3_BYTES, K6_BYTES, decode_current_artifact,
        shipped_family_for_loop_count,
    };
    use sha2::{Digest, Sha256};

    #[test]
    fn cache_snapshot_digest_belongs_to_the_loaded_immutable_bytes() {
        for (family, bytes) in [
            (ArtifactFamily::UnitMassVacuumK1, K1_BYTES),
            (ArtifactFamily::UnitMassVacuumK3, K3_BYTES),
            (ArtifactFamily::UnitMassVacuumK6, K6_BYTES),
        ] {
            let snapshot = family.snapshot().unwrap();
            let expected: [u8; 32] = Sha256::digest(bytes).into();
            assert_eq!(snapshot.source_digest(), expected);
            assert!(std::ptr::eq(
                snapshot.artifact(),
                family.artifact().unwrap()
            ));
        }
    }

    #[test]
    fn registry_exposes_only_sealed_assets_until_four_loop_artifact_exists() {
        assert_eq!(
            shipped_family_for_loop_count(1),
            Some(ArtifactFamily::UnitMassVacuumK1)
        );
        assert_eq!(
            shipped_family_for_loop_count(2),
            Some(ArtifactFamily::UnitMassVacuumK3)
        );
        assert_eq!(
            shipped_family_for_loop_count(3),
            Some(ArtifactFamily::UnitMassVacuumK6)
        );
        assert_eq!(shipped_family_for_loop_count(4), None);
    }

    #[test]
    fn embedded_artifacts_match_current_rustred_generators() {
        let k1 = derive_one_loop_unit_mass_tadpole()
            .expect("derive the registered K=1 artifact")
            .encode_durable()
            .expect("encode the registered K=1 artifact");
        let k3 = derive_two_loop_unit_mass_sunset()
            .expect("derive the registered K=3 artifact")
            .encode_durable()
            .expect("encode the registered K=3 artifact");

        // Symbol IDs in the saved state can depend on unrelated ambient symbols.
        // Compare all structural records and ordered native coefficient values,
        // including their variable maps, rather than process-local wire IDs.
        assert!(equivalent_generated_programs(&k1, K1_BYTES, Default::default()).unwrap());
        assert!(equivalent_generated_programs(&k3, K3_BYTES, Default::default()).unwrap());
    }

    #[test]
    fn embedded_artifact_contract_rejects_obsolete_schemas() {
        let envelope = inspect_program(K1_BYTES, Default::default()).unwrap();
        let program = envelope.section(SectionTag::PROGRAM).unwrap();
        let proof_magic = b"RRPROOF\0";
        assert!(program.starts_with(proof_magic));
        let schema_offset = proof_magic.len();
        for schema in [1_u32, 2, 3, 4, 5] {
            let mut obsolete_program = program.to_vec();
            obsolete_program[schema_offset..schema_offset + std::mem::size_of::<u32>()]
                .copy_from_slice(&schema.to_le_bytes());
            let sections: Vec<_> = envelope
                .sections()
                .iter()
                .map(|section| BinarySection {
                    tag: section.tag,
                    bytes: if section.tag == SectionTag::PROGRAM {
                        &obsolete_program
                    } else {
                        section.bytes
                    },
                })
                .collect();
            let obsolete = encode_program(envelope.kind(), &sections, Default::default()).unwrap();
            assert!(matches!(
                decode_current_artifact(&obsolete),
                Err(ArtifactPersistenceError::UnsupportedSchema { actual })
                    if actual == schema
            ));
        }
    }
}
