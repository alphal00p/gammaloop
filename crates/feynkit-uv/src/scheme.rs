//! Renormalization schemes and the rules that assign them to UV subgraphs.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::{self, Display, Formatter};
use std::num::NonZeroU32;

use bincode_trait_derive::{Decode, Encode};
use feynkit_model::Model;
#[cfg(feature = "python")]
use pyo3::pymethods;
use schemars::JsonSchema;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use thiserror::Error;

use crate::{ComponentTopology, DivergenceBucket};

/// The approximation, or renormalization scheme, applied to one UV spinney:
/// `MUV` subtracts with an auxiliary UV mass, `PolePart` subtracts the
/// integrated pole only, `OS` subtracts on shell, `IR` applies the completed
/// soft prescription and `Unsubtracted` leaves the subgraph out of the wood.
///
/// ```
/// use feynkit_uv::ApproximationType;
///
/// let scheme: ApproximationType = serde_json::from_str("\"pole_part\"").unwrap();
/// assert_eq!(scheme, ApproximationType::PolePart);
/// assert_eq!(scheme.to_string(), "PolePart");
/// ```
#[derive(
    Debug,
    Clone,
    Copy,
    Serialize,
    Deserialize,
    Encode,
    Decode,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Hash,
    JsonSchema,
    Default,
)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[schemars(description = "Renormalization scheme applied to one UV subgraph.")]
#[serde(deny_unknown_fields)]
pub enum ApproximationType {
    #[default]
    #[serde(rename = "MUV", alias = "muv")]
    MUV,
    #[serde(rename = "PolePart", alias = "pole_part")]
    PolePart,
    #[serde(rename = "OS", alias = "os")]
    OS,
    #[serde(rename = "IR", alias = "ir")]
    IR,
    #[serde(rename = "Unsubtracted", alias = "unsubtracted")]
    Unsubtracted,
}

impl Display for ApproximationType {
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        match self {
            ApproximationType::MUV => write!(f, "MUV"),
            ApproximationType::PolePart => write!(f, "PolePart"),
            ApproximationType::OS => write!(f, "OS"),
            ApproximationType::IR => write!(f, "IR"),
            ApproximationType::Unsubtracted => write!(f, "Unsubtracted"),
        }
    }
}

/// Rule set that assigns schemes to the components no override matches.
///
/// ```
/// use feynkit_uv::{RenormalizationPrescriptionSettings, RenormalizationPreset};
///
/// let prescription: RenormalizationPrescriptionSettings =
///     toml::from_str("preset = \"qcd_hybrid\"\non_shell_quarks = [6]")?;
/// assert_eq!(prescription.preset, RenormalizationPreset::QcdHybrid);
/// # Ok::<(), toml::de::Error>(())
/// ```
#[derive(
    Debug,
    Clone,
    Copy,
    Serialize,
    Deserialize,
    Encode,
    Decode,
    PartialEq,
    Eq,
    Hash,
    JsonSchema,
    Default,
)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
// The example stays out of the settings schema.
#[schemars(description = "Rule set that assigns schemes to the components no override matches.")]
pub enum RenormalizationPreset {
    /// Only the degree-and-mass defaults of the prescription.
    #[default]
    Custom,
    /// `T` of arXiv:2203.11038, Eq. 4.26: the soft-improved operator for
    /// massless self-energies and linear vertices, the on-shell operator for
    /// massive quarks and `log_divergent` for logarithmic components.
    QcdHybrid,
}

impl Display for RenormalizationPreset {
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        match self {
            RenormalizationPreset::Custom => write!(f, "custom"),
            RenormalizationPreset::QcdHybrid => write!(f, "qcd_hybrid"),
        }
    }
}

/// Particle content and topology of a UV component, or a pattern for it.
///
/// The boundary codes form a multiset with every leg incoming: an outgoing
/// particle counts as its antiparticle. They are kept sorted, so equality and
/// matching never depend on the order in which they were given.
///
/// ```
/// use feynkit_uv::{CTIdentifier, ComponentTopology};
///
/// let pattern: CTIdentifier = toml::from_str("external_pdg_set = [6, -6]")?;
/// assert_eq!(pattern.external_pdgs(), [-6, 6]);
///
/// let component = CTIdentifier::new(vec![-6, 6], Some([6, 21].into()))
///     .with_topology(ComponentTopology::SelfEnergy);
/// assert!(pattern.matches(&component));
/// assert!(!component.matches(&pattern));
/// # Ok::<(), toml::de::Error>(())
/// ```
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[derive(
    Debug,
    Clone,
    Serialize,
    Deserialize,
    Encode,
    Decode,
    Default,
    PartialEq,
    Eq,
    PartialOrd,
    Ord,
    Hash,
    JsonSchema,
)]
#[schemars(description = "Particle content and topology of a UV component, or a pattern for it.")]
#[serde(default, deny_unknown_fields)]
pub struct CTIdentifier {
    /// PDG codes of every boundary leg with all particles incoming: an outgoing particle counts
    /// as its antiparticle. Repeat a code for each leg, e.g. `[21, 21]` for a gluon self-energy
    /// and `[-6, 6]` for a top self-energy. Order is irrelevant. Omitting it selects components
    /// without legs.
    // Sorted; `new` is the only writer.
    #[serde(
        rename = "external_pdg_set",
        skip_serializing_if = "Vec::is_empty",
        deserialize_with = "CTIdentifier::deserialize_sorted"
    )]
    external_pdgs: Vec<isize>,
    /// Optional internal PDG identifiers; omitting them makes the rule match any internal set.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub internal_pdg_set: Option<BTreeSet<isize>>,
    /// Optional attachment of the boundary legs: `vacuum`, `tadpole`, `self_energy` or `vertex(n)`.
    /// Omitting it makes the rule match any topology.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub topology: Option<ComponentTopology>,
}

impl CTIdentifier {
    /// Match this boundary multiset, given in any order, with any topology.
    ///
    /// See [`CTIdentifier`] for an example.
    pub fn new(mut external_pdgs: Vec<isize>, internal_pdg_set: Option<BTreeSet<isize>>) -> Self {
        external_pdgs.sort_unstable();
        Self {
            external_pdgs,
            internal_pdg_set,
            topology: None,
        }
    }

    /// Restrict this identifier to components with `topology`.
    pub fn with_topology(mut self, topology: ComponentTopology) -> Self {
        self.topology = Some(topology);
        self
    }

    /// Incoming PDG code of every boundary leg, sorted and with multiplicity.
    pub fn external_pdgs(&self) -> &[isize] {
        &self.external_pdgs
    }

    /// Replace the negated code of a self-conjugate particle, which names no
    /// separate particle, by the particle's own code.
    pub fn canonicalized(&self, model: &Model) -> Self {
        let canonical = |pdg: &isize| {
            let Some(negated) = pdg.checked_neg() else {
                return *pdg;
            };
            let is_negated_self_conjugate = i64::try_from(negated)
                .ok()
                .and_then(|pdg| model.particle_id_by_pdg(pdg).ok())
                .is_some_and(|particle| model.particle_is_self_conjugate(particle));
            if is_negated_self_conjugate {
                negated
            } else {
                *pdg
            }
        };
        Self {
            topology: self.topology,
            ..Self::new(
                self.external_pdgs.iter().map(canonical).collect(),
                self.internal_pdg_set
                    .as_ref()
                    .map(|internal| internal.iter().map(canonical).collect()),
            )
        }
    }

    /// Whether this pattern selects the canonical identifier `candidate`.
    ///
    /// See [`CTIdentifier`] for an example.
    pub fn matches(&self, candidate: &Self) -> bool {
        self.external_pdgs == candidate.external_pdgs
            && self
                .internal_pdg_set
                .as_ref()
                .is_none_or(|internal| candidate.internal_pdg_set.as_ref() == Some(internal))
            && self
                .topology
                .is_none_or(|topology| candidate.topology == Some(topology))
    }

    /// Convert a model PDG code into the signed identifier integer, optionally
    /// reversing its sign.
    pub(crate) fn checked_pdg(pdg_code: i64, negate: bool) -> Option<isize> {
        let signed = if negate {
            pdg_code.checked_neg()?
        } else {
            pdg_code
        };
        isize::try_from(signed).ok()
    }

    fn deserialize_sorted<'de, D>(deserializer: D) -> Result<Vec<isize>, D::Error>
    where
        D: Deserializer<'de>,
    {
        let pdgs = Vec::deserialize(deserializer)?;
        Ok(Self::new(pdgs, None).external_pdgs)
    }
}

/// Python uses the settings names and sorts the boundary on assignment.
#[cfg(feature = "python")]
#[pymethods]
impl CTIdentifier {
    #[getter]
    fn external_pdg_set(&self) -> Vec<isize> {
        self.external_pdgs.clone()
    }

    #[setter]
    fn set_external_pdg_set(&mut self, external_pdgs: Vec<isize>) {
        self.external_pdgs = Self::new(external_pdgs, None).external_pdgs;
    }

    #[getter]
    fn internal_pdg_set(&self) -> Option<BTreeSet<isize>> {
        self.internal_pdg_set.clone()
    }

    #[setter]
    fn set_internal_pdg_set(&mut self, internal_pdg_set: Option<BTreeSet<isize>>) {
        self.internal_pdg_set = internal_pdg_set;
    }

    #[getter]
    fn topology(&self) -> Option<ComponentTopology> {
        self.topology
    }

    #[setter]
    fn set_topology(&mut self, topology: Option<ComponentTopology>) {
        self.topology = topology;
    }
}

/// A scheme override for the counterterms selected by a [`CTIdentifier`].
///
/// ```
/// use feynkit_uv::{ApproximationType, CTIdentifier, CTRenormalizationRule};
///
/// let rule = CTRenormalizationRule::new(
///     CTIdentifier::new(vec![21, 21], None),
///     ApproximationType::IR,
/// );
/// assert_eq!(rule.prescription, ApproximationType::IR);
/// ```
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object, get_all, set_all))]
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema)]
#[schemars(description = "Scheme override for the counterterms matching an identifier.")]
#[serde(deny_unknown_fields)]
pub struct CTRenormalizationRule {
    /// Particle-content pattern that selects the counterterms to which this rule applies.
    pub ct_identifier: CTIdentifier,
    /// Approximation that replaces the default prescription for matching counterterms.
    pub prescription: ApproximationType,
}

impl CTRenormalizationRule {
    /// Override the prescription of the counterterms matched by `ct_identifier`.
    ///
    /// See [`CTRenormalizationRule`] for an example.
    pub fn new(ct_identifier: CTIdentifier, prescription: ApproximationType) -> Self {
        Self {
            ct_identifier,
            prescription,
        }
    }
}

/// Two overrides of a prescription that name the same components of a model.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error(
    "renormalization_prescription.overrides {first} and {second} both select {identifier:?} in this model"
)]
pub struct DuplicateOverrideError {
    /// Positions of the two entries of `overrides`.
    pub first: usize,
    pub second: usize,
    /// Their common identifier, after self-conjugate codes were normalized.
    pub identifier: CTIdentifier,
}

/// Default and counterterm-specific renormalization schemes.
///
/// Serialization omits fields equal to their defaults. Hosts that display every
/// setting use [`Self::serialize_with_defaults`] instead.
///
/// ```
/// use feynkit_uv::{ApproximationType, RenormalizationPrescriptionSettings, RenormalizationPreset};
///
/// let settings = RenormalizationPrescriptionSettings {
///     preset: RenormalizationPreset::QcdHybrid,
///     log_divergent: ApproximationType::MUV,
///     ..Default::default()
/// };
/// assert_eq!(settings.preset, RenormalizationPreset::QcdHybrid);
/// ```
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object, get_all, set_all))]
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[schemars(description = "Default and counterterm-specific renormalization schemes.")]
#[serde(default, deny_unknown_fields)]
pub struct RenormalizationPrescriptionSettings {
    /// Derive schemes from the physical role of each component. `qcd_hybrid` applies the hybrid
    /// MSbar and on-shell operator for QCD corrections of arXiv:2203.11038, Eq. 4.26. Overrides take
    /// precedence; components the preset does not cover keep the defaults below.
    #[serde(skip_serializing_if = "is_default")]
    pub preset: RenormalizationPreset,
    /// Positive PDG codes of the massive quarks that `qcd_hybrid` renormalizes on shell. Omit it to
    /// select every massive quark; the others use `massive_power_divergent`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub on_shell_quarks: Option<BTreeSet<NonZeroU32>>,
    /// Approximation applied to logarithmically divergent ultraviolet counterterms.
    #[serde(skip_serializing_if = "is_default")]
    pub log_divergent: ApproximationType,
    /// Approximation applied to power-divergent counterterms with massive external structure.
    #[serde(skip_serializing_if = "is_default")]
    pub massive_power_divergent: ApproximationType,
    /// Approximation applied to power-divergent counterterms with massless external structure.
    #[serde(skip_serializing_if = "is_default")]
    pub massless_power_divergent: ApproximationType,
    /// Counterterm-specific prescription rules evaluated before the divergence-class defaults.
    #[serde(
        default,
        skip_serializing_if = "Vec::is_empty",
        with = "ct_renormalization_overrides_serde"
    )]
    #[schemars(with = "Vec<CTRenormalizationRule>")]
    pub overrides: Vec<CTRenormalizationRule>,
}

impl Default for RenormalizationPrescriptionSettings {
    fn default() -> Self {
        Self {
            preset: RenormalizationPreset::Custom,
            on_shell_quarks: None,
            log_divergent: ApproximationType::MUV,
            massive_power_divergent: ApproximationType::MUV,
            massless_power_divergent: ApproximationType::MUV,
            overrides: Vec::new(),
        }
    }
}

/// Every field of [`RenormalizationPrescriptionSettings`], including defaults.
#[derive(Serialize)]
struct PrescriptionWithDefaults<'a> {
    preset: RenormalizationPreset,
    on_shell_quarks: &'a Option<BTreeSet<NonZeroU32>>,
    log_divergent: ApproximationType,
    massive_power_divergent: ApproximationType,
    massless_power_divergent: ApproximationType,
    overrides: &'a [CTRenormalizationRule],
}

impl RenormalizationPrescriptionSettings {
    /// Identifiers of the overrides in the model's canonical codes, by position.
    pub(crate) fn canonical_overrides(
        &self,
        model: &Model,
    ) -> Result<Vec<CTIdentifier>, DuplicateOverrideError> {
        let mut positions = BTreeMap::new();
        self.overrides
            .iter()
            .enumerate()
            .map(|(second, rule)| {
                let identifier = rule.ct_identifier.canonicalized(model);
                match positions.insert(identifier.clone(), second) {
                    Some(first) => Err(DuplicateOverrideError {
                        first,
                        second,
                        identifier,
                    }),
                    None => Ok(identifier),
                }
            })
            .collect()
    }

    pub(crate) fn default_scheme(&self, bucket: DivergenceBucket) -> ApproximationType {
        match bucket {
            DivergenceBucket::LogDivergent => self.log_divergent,
            DivergenceBucket::MassivePowerDivergent => self.massive_power_divergent,
            DivergenceBucket::MasslessPowerDivergent => self.massless_power_divergent,
        }
    }

    /// Serialize every field, including those equal to their defaults.
    ///
    /// # Errors
    ///
    /// Returns the serializer's error.
    ///
    /// ```
    /// use feynkit_uv::RenormalizationPrescriptionSettings;
    ///
    /// let defaults = RenormalizationPrescriptionSettings::default();
    /// assert_eq!(serde_json::to_string(&defaults).unwrap(), "{}");
    /// let mut full = Vec::new();
    /// defaults
    ///     .serialize_with_defaults(&mut serde_json::Serializer::new(&mut full))
    ///     .unwrap();
    /// assert!(String::from_utf8(full).unwrap().contains("\"log_divergent\":\"MUV\""));
    /// ```
    pub fn serialize_with_defaults<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        PrescriptionWithDefaults {
            preset: self.preset,
            on_shell_quarks: &self.on_shell_quarks,
            log_divergent: self.log_divergent,
            massive_power_divergent: self.massive_power_divergent,
            massless_power_divergent: self.massless_power_divergent,
            overrides: &self.overrides,
        }
        .serialize(serializer)
    }
}

fn is_default<T: Default + PartialEq>(value: &T) -> bool {
    value == &T::default()
}

mod ct_renormalization_overrides_serde {
    use std::collections::BTreeSet;

    use serde::de::Error;
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    use super::CTRenormalizationRule;

    pub fn serialize<S>(
        overrides: &[CTRenormalizationRule],
        serializer: S,
    ) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        overrides.serialize(serializer)
    }

    pub fn deserialize<'de, D>(deserializer: D) -> Result<Vec<CTRenormalizationRule>, D::Error>
    where
        D: Deserializer<'de>,
    {
        let rules = Vec::<CTRenormalizationRule>::deserialize(deserializer)?;
        let mut seen = BTreeSet::new();

        for rule in &rules {
            if !seen.insert(rule.ct_identifier.clone()) {
                return Err(D::Error::custom(format!(
                    "duplicate CTIdentifier in renormalization_prescription.overrides: {:?}",
                    rule.ct_identifier
                )));
            }
        }

        Ok(rules)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_suppression_and_full_serialization_agree_on_values() {
        let settings = RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            ..Default::default()
        };
        let compact = toml::to_string(&settings).unwrap();
        assert_eq!(compact.trim(), "log_divergent = \"PolePart\"");

        let mut full = Vec::new();
        settings
            .serialize_with_defaults(&mut serde_json::Serializer::new(&mut full))
            .unwrap();
        let full = String::from_utf8(full).unwrap();
        assert_eq!(
            full,
            r#"{"preset":"custom","on_shell_quarks":null,"log_divergent":"PolePart","massive_power_divergent":"MUV","massless_power_divergent":"MUV","overrides":[]}"#
        );
        assert_eq!(
            serde_json::from_str::<RenormalizationPrescriptionSettings>(&full).unwrap(),
            settings
        );
    }

    #[test]
    fn checked_pdg_rejects_unrepresentable_codes_and_min_negation() {
        assert_eq!(CTIdentifier::checked_pdg(21, false), Some(21));
        assert_eq!(CTIdentifier::checked_pdg(21, true), Some(-21));
        assert_eq!(CTIdentifier::checked_pdg(i64::MIN, true), None);
        assert_eq!(CTIdentifier::checked_pdg(isize::MIN as i64, true), None);
        assert_eq!(
            CTIdentifier::checked_pdg(isize::MIN as i64, false),
            Some(isize::MIN)
        );
        assert_eq!(
            CTIdentifier::checked_pdg(3_000_000_000, false),
            isize::try_from(3_000_000_000_i64).ok()
        );
    }
}
