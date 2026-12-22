//! Named quantity, selector, and histogram configuration schemas.

use crate::projections;
use crate::quantities::{
    BeamReference, MomentBasis, ResolvedQuantityComputation, ScalarProjection, ValueDomain,
};
use crate::{CovarianceMode, HistogramEstimator, ObservableError, ObservableScalar, Result};
use bincode_trait_derive::{Decode, Encode};
use feynkit_kinematics::{FourMomentum, JetAlgorithm};
use schemars::{JsonSchema, Schema, SchemaGenerator};
use serde::de::Error as DeserializeError;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::fmt::{Display, Formatter, Result as FormatResult};
use std::result::Result as StdResult;
use symbolica_utils::serde_defaults;
use symbolica_utils::serde_defaults::IsDefault;

/// Quantity definitions indexed by stable names. See [`EventProcessingSettings`].
pub type QuantitiesSettings = BTreeMap<String, QuantitySettings>;
/// Histograms indexed by stable names independent of display titles. See [`EventProcessingSettings`].
pub type ObservablesSettings = BTreeMap<String, ObservableSettings>;
/// Selection definitions indexed by stable names. See [`EventProcessingSettings`].
pub type SelectorsSettings = BTreeMap<String, SelectorSettings>;

/// Optional producer catalogues for categorical bin domains and labels.
///
/// ```
/// use feynkit_observables::{EventProcessingSettings, HistogramProcessInfo, ObservableBundleDefinition};
/// let context = HistogramProcessInfo {
///     graph_names: vec!["born".into()], graph_to_group_id: vec![0],
///     graph_group_master_names: vec!["born".into()], ..HistogramProcessInfo::default()
/// };
/// let definition = ObservableBundleDefinition::with_context(
///     &EventProcessingSettings::default(), Some(&[1, 21]), Some(&context))?;
/// assert!(!definition.worker().has_observables());
/// # Ok::<(), feynkit_observables::ObservableError>(())
/// ```
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct HistogramProcessInfo {
    pub graph_names: Vec<String>,
    pub graph_to_group_id: Vec<usize>,
    pub graph_group_master_names: Vec<String>,
    pub orientation_labels_by_group: Vec<Vec<String>>,
    pub sampling_channel_labels_by_group: Vec<Vec<String>>,
}

#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
/// Choose all, the leading, or one indexed quantity entry. See [`EventProcessingSettings`].
pub enum EntrySelection {
    #[default]
    All,
    LeadingOnly,
    NthOnly,
}

#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
/// Whether any or every selected entry must pass a continuous cut. See [`EventProcessingSettings`].
pub enum SelectorReduction {
    #[default]
    AnyInRange,
    AllInRange,
}

#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
/// Coordinate transformation applied before bin assignment. See [`EventProcessingSettings`].
pub enum ObservableValueTransform {
    #[default]
    Identity,
    Log10,
}

#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
/// Real or imaginary component of the weighted contribution. See [`EventProcessingSettings`].
pub enum ObservablePhase {
    #[default]
    Real,
    Imag,
}

#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
/// Histogram export format; see [`crate::ObservableSnapshotBundle::to_json_file`].
pub enum ObservableFileFormat {
    #[serde(rename = "none")]
    None,
    #[serde(rename = "hwu", alias = "HwU")]
    Hwu,
    #[default]
    #[serde(rename = "json")]
    Json,
}

#[derive(Debug, Copy, Clone, Serialize, Deserialize, PartialEq, Encode, Decode, JsonSchema)]
/// Scalar momentum projection for particle and jet quantities. See [`QuantityComputationSettings::scalar`].
pub enum FilterQuantity {
    #[serde(rename = "E")]
    Energy,
    #[serde(rename = "CosTheta")]
    CosThetaP,
    #[serde(rename = "PT")]
    PT,
    #[serde(rename = "y")]
    Rapidity,
    #[serde(rename = "eta")]
    PseudoRapidity,
    #[serde(rename = "Px")]
    Px,
    #[serde(rename = "Py")]
    Py,
    #[serde(rename = "Pz")]
    Pz,
    #[serde(rename = "Mass")]
    Mass,
}

impl FilterQuantity {
    pub(crate) fn setting_name(&self) -> &'static str {
        match self {
            FilterQuantity::Energy => "E",
            FilterQuantity::CosThetaP => "CosTheta",
            FilterQuantity::PT => "PT",
            FilterQuantity::Rapidity => "y",
            FilterQuantity::PseudoRapidity => "eta",
            FilterQuantity::Px => "Px",
            FilterQuantity::Py => "Py",
            FilterQuantity::Pz => "Pz",
            FilterQuantity::Mass => "Mass",
        }
    }

    pub(crate) fn project_momentum<Scalar: ObservableScalar>(
        &self,
        momentum: &FourMomentum<Scalar>,
        incoming_beam: Option<&FourMomentum<Scalar>>,
    ) -> Option<Scalar> {
        match self {
            FilterQuantity::Energy => Some(momentum.temporal.value.clone()),
            FilterQuantity::CosThetaP => {
                incoming_beam.map(|beam| projections::cos_theta(&beam.spatial, &momentum.spatial))
            }
            FilterQuantity::PT => Some(momentum.pt()),
            FilterQuantity::Rapidity => Some(momentum.rapidity()),
            FilterQuantity::PseudoRapidity => Some(projections::pseudorapidity(momentum)),
            FilterQuantity::Px => Some(momentum.spatial.px.clone()),
            FilterQuantity::Py => Some(momentum.spatial.py.clone()),
            FilterQuantity::Pz => Some(momentum.spatial.pz.clone()),
            FilterQuantity::Mass => Some(momentum.mass_squared().norm().sqrt()),
        }
    }

    /// Values attainable by construction: `CosTheta` is clamped to `[-1, 1]`, while transverse
    /// momentum and mass are norms. Other components and rapidities are unbounded.
    pub(crate) fn value_domain(&self) -> ValueDomain {
        match self {
            FilterQuantity::CosThetaP => ValueDomain::COSINE,
            FilterQuantity::PT | FilterQuantity::Mass => ValueDomain::NON_NEGATIVE,
            FilterQuantity::Energy
            | FilterQuantity::Rapidity
            | FilterQuantity::PseudoRapidity
            | FilterQuantity::Px
            | FilterQuantity::Py
            | FilterQuantity::Pz => ValueDomain::UNBOUNDED,
        }
    }
}

impl Display for FilterQuantity {
    fn fmt(&self, f: &mut Formatter) -> FormatResult {
        write!(f, "{}", self.setting_name())
    }
}

#[derive(Debug, Copy, Clone, Serialize, Deserialize, PartialEq, Encode, Decode, JsonSchema)]
/// Key used to order quantity entries before entry selection. See [`EventProcessingSettings`].
pub enum QuantityOrdering {
    #[serde(rename = "PT")]
    PT,
    #[serde(rename = "Energy")]
    Energy,
    #[serde(rename = "AbsRapidity")]
    AbsRapidity,
    #[serde(rename = "Quantity")]
    Quantity,
}

impl QuantityOrdering {
    pub(crate) fn setting_name(&self) -> &'static str {
        match self {
            QuantityOrdering::PT => "PT",
            QuantityOrdering::Energy => "Energy",
            QuantityOrdering::AbsRapidity => "AbsRapidity",
            QuantityOrdering::Quantity => "Quantity",
        }
    }

    pub(crate) fn scalar_sort_key<Scalar: ObservableScalar>(
        &self,
        momentum: &FourMomentum<Scalar>,
        quantity_value: &Scalar,
    ) -> Scalar {
        match self {
            QuantityOrdering::PT => momentum.pt(),
            QuantityOrdering::Energy => momentum.temporal.value.clone(),
            QuantityOrdering::AbsRapidity => momentum.rapidity().norm(),
            QuantityOrdering::Quantity => quantity_value.clone(),
        }
    }
}

impl Display for QuantityOrdering {
    fn fmt(&self, f: &mut Formatter) -> FormatResult {
        write!(f, "{}", self.setting_name())
    }
}

#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
/// Ascending or descending entry order. See [`EventProcessingSettings`].
pub enum QuantityOrder {
    #[serde(rename = "Ascending")]
    Ascending,
    #[default]
    #[serde(rename = "Descending")]
    Descending,
}

impl QuantityOrder {
    pub(crate) fn setting_name(&self) -> &'static str {
        match self {
            QuantityOrder::Ascending => "Ascending",
            QuantityOrder::Descending => "Descending",
        }
    }
}

impl Display for QuantityOrder {
    fn fmt(&self, f: &mut Formatter) -> FormatResult {
        write!(f, "{}", self.setting_name())
    }
}

#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
/// Produce one scalar per object, a count, pairwise coordinates, or weighted
/// moments of one scalar per object. See [`EventProcessingSettings`] and
/// [`MomentBasisSettings`].
pub enum QuantityComputation {
    #[default]
    Scalar,
    Count,
    Pair,
    Moments,
}

/// Polynomials `p_i` of a per-object scalar `x` for `computation = "moments"`.
///
/// Every selected object fills discrete bin `i` once for each polynomial, with
/// weight modifier `p_i(x)`. One draw therefore records all moments of the same
/// events, so a histogram with full covariance yields their exact draw-level
/// covariance. Use the discrete domain [`DiscreteBinDomainSettings::Moments`].
///
/// A single smooth moment, such as the forward-backward numerator weight
/// `1.5 cos(theta)`, is one explicit polynomial with ascending coefficients:
///
/// ```
/// use feynkit_observables::{EventProcessingSettings, ObservableBundleDefinition};
/// let settings: EventProcessingSettings = toml::from_str(r#"
/// [quantities.top_afb]
/// type = "particle"
/// pdgs = [6]
/// computation = "moments"
/// quantity = "CosTheta"
/// beam_pdg = 11
/// moments = { basis = "polynomials", coefficients = [[0.0, 1.5]] }
///
/// [quantities.top_legendre]
/// type = "particle"
/// pdgs = [6]
/// computation = "moments"
/// quantity = "CosTheta"
/// beam_pdg = 11
/// moments = { basis = "legendre", degree = 2 }
///
/// [observables.top_afb]
/// quantity = "top_afb"
/// domain = { type = "moments" }
///
/// [observables.top_legendre]
/// quantity = "top_legendre"
/// domain = { type = "moments" }
/// covariance = { type = "full" }
/// "#)?;
/// let definition = ObservableBundleDefinition::new(&settings)?;
/// assert!(definition.worker().has_observables());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(tag = "basis", rename_all = "snake_case", deny_unknown_fields)]
pub enum MomentBasisSettings {
    /// Powers `x^i` for `i = 0, ..., degree`.
    Monomial { degree: usize },
    /// Legendre polynomials `P_i(x)` for `i = 0, ..., degree`, for example
    /// `P_2(x) = (3 x^2 - 1) / 2`.
    Legendre { degree: usize },
    /// Explicit nonempty polynomials, each with finite coefficients in ascending
    /// powers: `[c_0, c_1, ...]` is `c_0 + c_1 x + ...`.
    Polynomials { coefficients: Vec<Vec<f64>> },
}

impl MomentBasisSettings {
    /// Number of moments, which is the number of filled discrete bins.
    ///
    /// ```
    /// use feynkit_observables::MomentBasisSettings;
    /// assert_eq!(MomentBasisSettings::Legendre { degree: 2 }.moment_count(), 3);
    /// let afb = MomentBasisSettings::Polynomials { coefficients: vec![vec![0.0, 1.5]] };
    /// assert_eq!(afb.moment_count(), 1);
    /// assert_eq!(afb.to_string(), "polynomials([[0.0, 1.5]])");
    /// ```
    #[must_use]
    pub fn moment_count(&self) -> usize {
        match self {
            Self::Monomial { degree } | Self::Legendre { degree } => degree.saturating_add(1),
            Self::Polynomials { coefficients } => coefficients.len(),
        }
    }
}

/// Compact summary, for example `legendre(degree=2)` or `polynomials([[0.0, 1.5]])`.
impl Display for MomentBasisSettings {
    fn fmt(&self, f: &mut Formatter) -> FormatResult {
        match self {
            Self::Monomial { degree } => write!(f, "monomial(degree={degree})"),
            Self::Legendre { degree } => write!(f, "legendre(degree={degree})"),
            Self::Polynomials { coefficients } => write!(f, "polynomials({coefficients:?})"),
        }
    }
}

#[derive(Debug, Copy, Clone, Serialize, Deserialize, PartialEq, Encode, Decode, JsonSchema)]
/// Pairwise momentum projection; DeltaR uses pseudorapidity and wrapped azimuth.
/// See [`EventProcessingSettings`] for quantity configuration.
pub enum PairQuantity {
    #[serde(rename = "DeltaR")]
    DeltaR,
}

impl PairQuantity {
    pub(crate) fn setting_name(&self) -> &'static str {
        match self {
            PairQuantity::DeltaR => "DeltaR",
        }
    }

    pub(crate) fn project_momenta<Scalar: ObservableScalar>(
        &self,
        left: &FourMomentum<Scalar>,
        right: &FourMomentum<Scalar>,
    ) -> Scalar {
        match self {
            PairQuantity::DeltaR => projections::delta_r(left, right),
        }
    }

    /// Angular separations are non-negative.
    pub(crate) fn value_domain(&self) -> ValueDomain {
        match self {
            PairQuantity::DeltaR => ValueDomain::NON_NEGATIVE,
        }
    }
}

impl Display for PairQuantity {
    fn fmt(&self, f: &mut Formatter) -> FormatResult {
        write!(f, "{}", self.setting_name())
    }
}

#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
/// Pair selection before computing a pairwise quantity. See [`EventProcessingSettings`].
pub enum PairingMode {
    #[default]
    AllPairs,
}

impl PairingMode {
    pub(crate) fn setting_name(&self) -> &'static str {
        match self {
            PairingMode::AllPairs => "all_pairs",
        }
    }
}

impl Display for PairingMode {
    fn fmt(&self, f: &mut Formatter) -> FormatResult {
        write!(f, "{}", self.setting_name())
    }
}

fn filter_quantity_completion_example() -> FilterQuantity {
    FilterQuantity::PT
}

fn pair_quantity_completion_example() -> PairQuantity {
    PairQuantity::DeltaR
}

fn pairing_mode_completion_example() -> PairingMode {
    PairingMode::AllPairs
}

fn quantity_ordering_completion_example() -> QuantityOrdering {
    QuantityOrdering::Quantity
}

fn quantity_order_completion_example() -> QuantityOrder {
    QuantityOrder::Descending
}

#[derive(Debug, Clone, Copy)]
pub(crate) enum QuantitySourceKind {
    Particle,
    Jet,
}

impl QuantitySourceKind {
    fn default_scalar_ordering(self) -> QuantityOrdering {
        match self {
            QuantitySourceKind::Particle => QuantityOrdering::Quantity,
            QuantitySourceKind::Jet => QuantityOrdering::PT,
        }
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[serde(default, deny_unknown_fields)]
/// Shared projection, pairing and ordering settings. See [`Self::scalar`].
pub struct QuantityComputationSettings {
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Quantity computation mode: scalar projection per object, exact object count, pairwise quantity, or weighted moments of a scalar projection per object."
    )]
    pub computation: QuantityComputation,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Per-object scalar quantity used when computation = \"scalar\" or \"moments\".",
        example = filter_quantity_completion_example()
    )]
    pub quantity: Option<FilterQuantity>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Pairwise quantity used when computation = \"pair\".",
        example = pair_quantity_completion_example()
    )]
    pub pair_quantity: Option<PairQuantity>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Pairing strategy used when computation = \"pair\".",
        example = pairing_mode_completion_example()
    )]
    pub pairing: Option<PairingMode>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Ordering key used before entry_selection. Particle scalar quantities default to Quantity, jet scalar quantities default to PT, and pair quantities default to Quantity.",
        example = quantity_ordering_completion_example()
    )]
    pub ordering: Option<QuantityOrdering>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Sorting direction applied together with ordering.",
        example = quantity_order_completion_example()
    )]
    pub order: QuantityOrder,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Beam for quantity = \"CosTheta\": the first incoming particle with this PDG, independent of the incoming order. Without a matching particle the quantity has no entries. Omit to use the second incoming particle."
    )]
    pub beam_pdg: Option<isize>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Required by computation = \"moments\": polynomials p_i of the scalar quantity. Each selected object fills discrete bin i with weight modifier p_i(quantity)."
    )]
    pub moments: Option<MomentBasisSettings>,
}

impl QuantityComputationSettings {
    /// Construct a descending scalar projection with source-appropriate default ordering.
    ///
    /// ```
    /// use feynkit_observables::{FilterQuantity, QuantityComputationSettings};
    /// let computation = QuantityComputationSettings::scalar(FilterQuantity::PT);
    /// assert_eq!(computation.quantity, Some(FilterQuantity::PT));
    /// ```
    pub fn scalar(quantity: FilterQuantity) -> Self {
        Self {
            computation: QuantityComputation::Scalar,
            quantity: Some(quantity),
            pair_quantity: None,
            pairing: None,
            ordering: None,
            order: QuantityOrder::Descending,
            beam_pdg: None,
            moments: None,
        }
    }

    /// Construct weighted moments of a scalar projection; see [`MomentBasisSettings`].
    ///
    /// ```
    /// use feynkit_observables::{FilterQuantity, MomentBasisSettings, QuantityComputationSettings};
    /// let legendre = QuantityComputationSettings {
    ///     beam_pdg: Some(11),
    ///     ..QuantityComputationSettings::moments(
    ///         FilterQuantity::CosThetaP, MomentBasisSettings::Legendre { degree: 2 })
    /// };
    /// assert_eq!(legendre.moments.unwrap().moment_count(), 3);
    /// ```
    #[must_use]
    pub fn moments(quantity: FilterQuantity, basis: MomentBasisSettings) -> Self {
        Self {
            computation: QuantityComputation::Moments,
            moments: Some(basis),
            ..Self::scalar(quantity)
        }
    }

    fn try_normalized_for_source(&self, source: QuantitySourceKind) -> Result<Self> {
        match self.resolve_for_source(source)? {
            ResolvedQuantityComputation::Scalar(projection) => Ok(Self::projected(
                QuantityComputation::Scalar,
                projection,
                None,
            )),
            ResolvedQuantityComputation::Count => Ok(Self {
                computation: QuantityComputation::Count,
                quantity: None,
                pair_quantity: None,
                pairing: None,
                ordering: None,
                order: QuantityOrder::Descending,
                beam_pdg: None,
                moments: None,
            }),
            ResolvedQuantityComputation::Pair {
                quantity,
                pairing,
                order,
            } => Ok(Self {
                computation: QuantityComputation::Pair,
                quantity: None,
                pair_quantity: Some(quantity),
                pairing: Some(pairing),
                ordering: Some(QuantityOrdering::Quantity),
                order,
                beam_pdg: None,
                moments: None,
            }),
            ResolvedQuantityComputation::Moments { projection, .. } => Ok(Self::projected(
                QuantityComputation::Moments,
                projection,
                self.moments.clone(),
            )),
        }
    }

    fn projected(
        computation: QuantityComputation,
        projection: ScalarProjection,
        moments: Option<MomentBasisSettings>,
    ) -> Self {
        Self {
            computation,
            quantity: Some(projection.quantity),
            pair_quantity: None,
            pairing: None,
            ordering: Some(projection.ordering),
            order: projection.order,
            beam_pdg: projection.beam.and_then(BeamReference::pdg),
            moments,
        }
    }

    fn scalar_projection(&self, source: QuantitySourceKind) -> ScalarProjection {
        let quantity = self.quantity.unwrap_or(FilterQuantity::PT);
        ScalarProjection {
            quantity,
            ordering: self.ordering.unwrap_or(source.default_scalar_ordering()),
            order: self.order,
            beam: (quantity == FilterQuantity::CosThetaP)
                .then(|| BeamReference::from_pdg(self.beam_pdg)),
        }
    }

    pub(crate) fn resolve_for_source(
        &self,
        source: QuantitySourceKind,
    ) -> Result<ResolvedQuantityComputation> {
        let resolved = match self.computation {
            QuantityComputation::Scalar => {
                ResolvedQuantityComputation::Scalar(self.scalar_projection(source))
            }
            QuantityComputation::Count => ResolvedQuantityComputation::Count,
            QuantityComputation::Pair => {
                let ordering = self.ordering.unwrap_or(QuantityOrdering::Quantity);
                if ordering != QuantityOrdering::Quantity {
                    return Err(ObservableError::InvalidDefinition(format!(
                        "Pair quantities only support ordering=Quantity, got ordering={ordering}"
                    )));
                }
                ResolvedQuantityComputation::Pair {
                    quantity: self.pair_quantity.unwrap_or(PairQuantity::DeltaR),
                    pairing: self.pairing.unwrap_or_default(),
                    order: self.order,
                }
            }
            QuantityComputation::Moments => {
                let basis = self.moments.as_ref().ok_or_else(|| {
                    ObservableError::InvalidDefinition(
                        "computation = \"moments\" requires a moments basis".into(),
                    )
                })?;
                ResolvedQuantityComputation::Moments {
                    projection: self.scalar_projection(source),
                    basis: MomentBasis::try_new(basis)?,
                }
            }
        };
        if self.moments.is_some() && self.computation != QuantityComputation::Moments {
            return Err(ObservableError::InvalidDefinition(
                "moments only applies to computation = \"moments\"".into(),
            ));
        }
        if self.beam_pdg.is_some()
            && !matches!(
                resolved,
                ResolvedQuantityComputation::Scalar(ScalarProjection { beam: Some(_), .. })
                    | ResolvedQuantityComputation::Moments {
                        projection: ScalarProjection { beam: Some(_), .. },
                        ..
                    }
            )
        {
            return Err(ObservableError::InvalidDefinition(
                "beam_pdg only applies to scalar or moments CosTheta quantities".into(),
            ));
        }
        Ok(resolved)
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[allow(
    non_snake_case,
    reason = "dR is the established serialized jet-radius setting"
)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[serde(default, deny_unknown_fields)]
/// Jet algorithm, radius, minimum transverse momentum and constituent filter.
/// See [`EventProcessingSettings`] for serialized configuration.
pub struct JetClusteringSettings {
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    pub algorithm: JetAlgorithm,
    #[serde(skip_serializing_if = "serde_defaults::is_float::<0>")]
    pub dR: f64,
    #[serde(skip_serializing_if = "serde_defaults::is_float::<0>")]
    pub min_jpt: f64,
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Optional list of PDG IDs allowed to be clustered. Use null for caller-supplied defaults, or a compact list like [-1,1,21,82] in CLI key-value assignments.",
        example = clustered_pdgs_completion_example()
    )]
    pub clustered_pdgs: Option<Vec<isize>>,
}

fn clustered_pdgs_completion_example() -> Option<Vec<isize>> {
    Some(vec![-1, 1, 21, 82])
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub(crate) struct ResolvedJetClusteringSettings {
    pub(crate) algorithm: JetAlgorithm,
    pub(crate) d_r: f64,
    pub(crate) min_jpt: f64,
    pub(crate) clustered_pdgs: Vec<isize>,
}

impl JetClusteringSettings {
    pub(crate) fn resolve(
        &self,
        default_clustered_pdgs: Option<&[isize]>,
    ) -> Result<ResolvedJetClusteringSettings> {
        if !self.min_jpt.is_finite() || self.min_jpt < 0.0 {
            return Err(ObservableError::InvalidDefinition(
                "minimum jet transverse momentum must be finite and nonnegative".to_string(),
            ));
        }
        Ok(ResolvedJetClusteringSettings {
            algorithm: self.algorithm,
            d_r: self.dR,
            min_jpt: self.min_jpt,
            clustered_pdgs: self.resolve_clustered_pdgs(default_clustered_pdgs)?,
        })
    }

    pub(crate) fn resolve_clustered_pdgs(
        &self,
        default_clustered_pdgs: Option<&[isize]>,
    ) -> Result<Vec<isize>> {
        let clustered_pdgs = match &self.clustered_pdgs {
            Some(clustered_pdgs) => clustered_pdgs.clone(),
            None => default_clustered_pdgs.ok_or_else(|| {
                ObservableError::InvalidDefinition("Cannot resolve default clustered_pdgs without defaults. Provide default clustered PDGs or set clustered_pdgs explicitly.".to_string())
            })?.to_vec(),
        };
        Ok(Self::normalize_clustered_pdgs(clustered_pdgs))
    }

    fn normalize_clustered_pdgs(mut clustered_pdgs: Vec<isize>) -> Vec<isize> {
        clustered_pdgs.sort_unstable();
        clustered_pdgs.dedup();
        clustered_pdgs
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[serde(deny_unknown_fields)]
/// PDG-filtered outgoing-particle quantity. See [`EventProcessingSettings`].
pub struct ParticleQuantitySettings {
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub pdgs: Vec<isize>,
    #[serde(flatten)]
    pub computation: QuantityComputationSettings,
}

impl ParticleQuantitySettings {
    fn try_normalized(&self) -> Result<Self> {
        Ok(Self {
            pdgs: self.pdgs.clone(),
            computation: self
                .computation
                .try_normalized_for_source(QuantitySourceKind::Particle)?,
        })
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[serde(deny_unknown_fields)]
/// Quantity of clustered outgoing jets. See [`EventProcessingSettings`].
pub struct JetQuantitySettings {
    #[serde(flatten)]
    pub clustering: JetClusteringSettings,
    #[serde(flatten)]
    pub computation: QuantityComputationSettings,
}

impl JetQuantitySettings {
    fn try_normalized(&self) -> Result<Self> {
        Ok(Self {
            clustering: self.clustering.clone(),
            computation: self
                .computation
                .try_normalized_for_source(QuantitySourceKind::Jet)?,
        })
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(tag = "type", rename_all = "snake_case")]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
/// Named quantity source and computation. See [`EventProcessingSettings`].
pub enum QuantitySettings {
    Particle(ParticleQuantitySettings),
    Jet(JetQuantitySettings),
    Integral {},
    GraphId {},
    GraphGroupId {},
    OrientationId {},
    SamplingChannelId {},
}

impl QuantitySettings {
    /// Resolve source-dependent defaults and discard settings irrelevant to the computation.
    ///
    /// ```
    /// use feynkit_observables::{FilterQuantity, ParticleQuantitySettings,
    ///     QuantityComputationSettings, QuantityOrdering, QuantitySettings};
    /// let quantity = QuantitySettings::Particle(ParticleQuantitySettings {
    ///     pdgs: vec![6], computation: QuantityComputationSettings::scalar(FilterQuantity::PT),
    /// });
    /// let normalized = quantity.try_normalized()?;
    /// if let QuantitySettings::Particle(settings) = normalized {
    ///     assert_eq!(settings.computation.ordering, Some(QuantityOrdering::Quantity));
    /// }
    /// # Ok::<(), feynkit_observables::ObservableError>(())
    /// ```
    ///
    /// # Errors
    /// Rejects pair computations ordered by anything other than their computed quantity.
    pub fn try_normalized(&self) -> Result<Self> {
        match self {
            QuantitySettings::Particle(settings) => {
                Ok(QuantitySettings::Particle(settings.try_normalized()?))
            }
            QuantitySettings::Jet(settings) => {
                Ok(QuantitySettings::Jet(settings.try_normalized()?))
            }
            QuantitySettings::Integral {} => Ok(QuantitySettings::Integral {}),
            QuantitySettings::GraphId {} => Ok(QuantitySettings::GraphId {}),
            QuantitySettings::GraphGroupId {} => Ok(QuantitySettings::GraphGroupId {}),
            QuantitySettings::OrientationId {} => Ok(QuantitySettings::OrientationId {}),
            QuantitySettings::SamplingChannelId {} => Ok(QuantitySettings::SamplingChannelId {}),
        }
    }

    /// The moment basis of a `computation = "moments"` particle or jet quantity.
    /// Such quantities carry non-unit weight modifiers: they cannot drive selectors,
    /// and their histograms keep every entry.
    pub(crate) fn moment_basis(&self) -> Option<&MomentBasisSettings> {
        let computation = match self {
            QuantitySettings::Particle(settings) => &settings.computation,
            QuantitySettings::Jet(settings) => &settings.computation,
            QuantitySettings::Integral {}
            | QuantitySettings::GraphId {}
            | QuantitySettings::GraphGroupId {}
            | QuantitySettings::OrientationId {}
            | QuantitySettings::SamplingChannelId {} => return None,
        };
        computation
            .moments
            .as_ref()
            .filter(|_| computation.computation == QuantityComputation::Moments)
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[serde(deny_unknown_fields)]
/// Inclusive scalar bounds; nonfinite coordinates never pass. See [`EventProcessingSettings`].
pub struct ValueRangeSelectorSettings {
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(description = "Optional lower bound. Use null to disable the lower cut.")]
    pub min: Option<f64>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(description = "Optional upper bound. Use null to disable the upper cut.")]
    pub max: Option<f64>,
    #[serde(default, skip_serializing_if = "is_default_selector_reduction")]
    pub reduction: SelectorReduction,
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[serde(deny_unknown_fields)]
/// Inclusive bounds on categorical coordinates. See [`EventProcessingSettings`].
pub struct DiscreteRangeSelectorSettings {
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(description = "Optional inclusive lower bound. Use null to disable.")]
    pub min: Option<isize>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(description = "Optional inclusive upper bound. Use null to disable.")]
    pub max: Option<isize>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[serde(deny_unknown_fields)]
/// Inclusive bounds on the number of selected entries. See [`EventProcessingSettings`].
pub struct CountRangeSelectorSettings {
    pub min_count: usize,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    pub max_count: Option<usize>,
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(tag = "selector", rename_all = "snake_case")]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
/// Scalar, categorical, or entry-count selection criterion. See [`EventProcessingSettings`].
pub enum SelectorDefinitionSettings {
    ValueRange(ValueRangeSelectorSettings),
    DiscreteRange(DiscreteRangeSelectorSettings),
    CountRange(CountRangeSelectorSettings),
}

#[derive(Debug, Clone, Encode, Decode, PartialEq)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
/// Named quantity selection, optionally also applied globally. See [`EventProcessingSettings`].
pub struct SelectorSettings {
    pub quantity: String,
    pub active: bool,
    pub entry_selection: EntrySelection,
    pub entry_index: usize,
    pub selector: SelectorDefinitionSettings,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum ValueRangeSelectorSerdeTag {
    ValueRange,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum DiscreteRangeSelectorSerdeTag {
    DiscreteRange,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum CountRangeSelectorSerdeTag {
    CountRange,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ValueRangeSelectorSettingsSerde {
    quantity: String,
    #[serde(
        default = "default_true",
        skip_serializing_if = "serde_defaults::is_true"
    )]
    active: bool,
    #[serde(default, skip_serializing_if = "is_default_entry_selection")]
    entry_selection: EntrySelection,
    #[serde(default, skip_serializing_if = "is_default_entry_index")]
    entry_index: usize,
    selector: ValueRangeSelectorSerdeTag,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    min: Option<f64>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    max: Option<f64>,
    #[serde(default, skip_serializing_if = "is_default_selector_reduction")]
    reduction: SelectorReduction,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct DiscreteRangeSelectorSettingsSerde {
    quantity: String,
    #[serde(
        default = "default_true",
        skip_serializing_if = "serde_defaults::is_true"
    )]
    active: bool,
    #[serde(default, skip_serializing_if = "is_default_entry_selection")]
    entry_selection: EntrySelection,
    #[serde(default, skip_serializing_if = "is_default_entry_index")]
    entry_index: usize,
    selector: DiscreteRangeSelectorSerdeTag,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    min: Option<isize>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    max: Option<isize>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct CountRangeSelectorSettingsSerde {
    quantity: String,
    #[serde(
        default = "default_true",
        skip_serializing_if = "serde_defaults::is_true"
    )]
    active: bool,
    #[serde(default, skip_serializing_if = "is_default_entry_selection")]
    entry_selection: EntrySelection,
    #[serde(default, skip_serializing_if = "is_default_entry_index")]
    entry_index: usize,
    selector: CountRangeSelectorSerdeTag,
    min_count: usize,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    max_count: Option<usize>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(untagged)]
enum SelectorSettingsSerde {
    Value(ValueRangeSelectorSettingsSerde),
    Discrete(DiscreteRangeSelectorSettingsSerde),
    Count(CountRangeSelectorSettingsSerde),
}

impl JsonSchema for SelectorSettings {
    fn schema_name() -> Cow<'static, str> {
        "SelectorSettings".into()
    }

    fn json_schema(generator: &mut SchemaGenerator) -> Schema {
        <SelectorSettingsSerde as JsonSchema>::json_schema(generator)
    }
}

impl Serialize for SelectorSettings {
    fn serialize<S>(&self, serializer: S) -> StdResult<S::Ok, S::Error>
    where
        S: Serializer,
    {
        match &self.selector {
            SelectorDefinitionSettings::ValueRange(selector) => ValueRangeSelectorSettingsSerde {
                quantity: self.quantity.clone(),
                active: self.active,
                entry_selection: self.entry_selection,
                entry_index: self.entry_index,
                selector: ValueRangeSelectorSerdeTag::ValueRange,
                min: selector.min,
                max: selector.max,
                reduction: selector.reduction,
            }
            .serialize(serializer),
            SelectorDefinitionSettings::DiscreteRange(selector) => {
                DiscreteRangeSelectorSettingsSerde {
                    quantity: self.quantity.clone(),
                    active: self.active,
                    entry_selection: self.entry_selection,
                    entry_index: self.entry_index,
                    selector: DiscreteRangeSelectorSerdeTag::DiscreteRange,
                    min: selector.min,
                    max: selector.max,
                }
                .serialize(serializer)
            }
            SelectorDefinitionSettings::CountRange(selector) => CountRangeSelectorSettingsSerde {
                quantity: self.quantity.clone(),
                active: self.active,
                entry_selection: self.entry_selection,
                entry_index: self.entry_index,
                selector: CountRangeSelectorSerdeTag::CountRange,
                min_count: selector.min_count,
                max_count: selector.max_count,
            }
            .serialize(serializer),
        }
    }
}

impl<'de> Deserialize<'de> for SelectorSettings {
    fn deserialize<D>(deserializer: D) -> StdResult<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let settings = SelectorSettingsSerde::deserialize(deserializer)?;
        Ok(match settings {
            SelectorSettingsSerde::Value(settings) => SelectorSettings {
                quantity: settings.quantity,
                active: settings.active,
                entry_selection: settings.entry_selection,
                entry_index: settings.entry_index,
                selector: SelectorDefinitionSettings::ValueRange(ValueRangeSelectorSettings {
                    min: settings.min,
                    max: settings.max,
                    reduction: settings.reduction,
                }),
            },
            SelectorSettingsSerde::Discrete(settings) => SelectorSettings {
                quantity: settings.quantity,
                active: settings.active,
                entry_selection: settings.entry_selection,
                entry_index: settings.entry_index,
                selector: SelectorDefinitionSettings::DiscreteRange(
                    DiscreteRangeSelectorSettings {
                        min: settings.min,
                        max: settings.max,
                    },
                ),
            },
            SelectorSettingsSerde::Count(settings) => SelectorSettings {
                quantity: settings.quantity,
                active: settings.active,
                entry_selection: settings.entry_selection,
                entry_index: settings.entry_index,
                selector: SelectorDefinitionSettings::CountRange(CountRangeSelectorSettings {
                    min_count: settings.min_count,
                    max_count: settings.max_count,
                }),
            },
        })
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[serde(default, deny_unknown_fields)]
/// Uniform continuous bins on the half-open interval `[x_min, x_max)`, or on the
/// closed interval `[x_min, x_max]` with [`Self::include_upper_edge`]. Bounds and
/// bin count are validated when building a definition; see [`EventProcessingSettings`].
pub struct ContinuousHistogramSettings {
    #[serde(skip_serializing_if = "serde_defaults::is_float::<0>")]
    pub x_min: f64,
    #[serde(skip_serializing_if = "serde_defaults::is_float::<0>")]
    pub x_max: f64,
    #[serde(skip_serializing_if = "serde_defaults::is_usize::<0>")]
    pub n_bins: usize,
    /// Assign a transformed coordinate equal to `x_max` to the last bin instead of
    /// the overflow, for example the physical endpoint `CosTheta = 1`.
    #[serde(skip_serializing_if = "serde_defaults::is_false")]
    #[schemars(
        description = "Assign a transformed coordinate equal to x_max to the last bin instead of the overflow, for example the physical endpoint CosTheta = 1."
    )]
    pub include_upper_edge: bool,
    #[serde(skip_serializing_if = "serde_defaults::is_false")]
    pub log_x_axis: bool,
    #[serde(
        default = "default_true",
        skip_serializing_if = "serde_defaults::is_true"
    )]
    pub log_y_axis: bool,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Optional histogram title. Defaults to the observable name when omitted."
    )]
    pub title: Option<String>,
    #[serde(
        default = "default_histogram_type_description",
        skip_serializing_if = "is_default_histogram_type_description"
    )]
    #[schemars(description = "HwU TYPE description written after TYPE@ in the histogram header.")]
    pub type_description: String,
}

impl Default for ContinuousHistogramSettings {
    fn default() -> Self {
        Self {
            x_min: 0.0,
            x_max: 0.0,
            n_bins: 0,
            include_upper_edge: false,
            log_x_axis: false,
            log_y_axis: true,
            title: None,
            type_description: default_histogram_type_description(),
        }
    }
}

#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
/// Display ordering, independent of canonical bin identifiers. See [`EventProcessingSettings`].
pub enum DiscreteBinOrdering {
    #[default]
    AscendingBinId,
    ValueDescending,
    AbsValueDescending,
}

impl DiscreteBinOrdering {
    /// Serialized display-order key. See [`EventProcessingSettings`] for settings serialization.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::AscendingBinId => "ascending_bin_id",
            Self::ValueDescending => "value_descending",
            Self::AbsValueDescending => "abs_value_descending",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
// Domains without fields are empty struct variants because Serde ignores unknown
// fields of internally tagged unit variants.
/// Explicit or producer-inferred categorical bin domain. See [`EventProcessingSettings`].
pub enum DiscreteBinDomainSettings {
    ExplicitRange {
        min: isize,
        max: isize,
    },
    SingleBin {},
    GraphIds {},
    GraphGroupIds {},
    OrientationIds {},
    SamplingChannelIds {},
    /// Bins `0, ..., n - 1` for the `n` moments of a `computation = "moments"`
    /// quantity; see [`MomentBasisSettings`].
    Moments {},
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(tag = "type", rename_all = "snake_case")]
/// Explicit or producer-inferred display labels. See [`EventProcessingSettings`].
pub enum DiscreteBinLabelsSettings {
    Custom { labels: Vec<String> },
    BinId,
    GraphName,
    GraphGroupMasterName,
    Orientation,
    SamplingChannelEdgeIds,
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[serde(default, deny_unknown_fields)]
/// Categorical bin domain, labels and presentation settings. See [`EventProcessingSettings`].
pub struct DiscreteHistogramSettings {
    pub domain: DiscreteBinDomainSettings,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    pub ordering: DiscreteBinOrdering,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    pub labels: Option<DiscreteBinLabelsSettings>,
    #[serde(
        default = "default_true",
        skip_serializing_if = "serde_defaults::is_true"
    )]
    pub log_y_axis: bool,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Optional histogram title. Defaults to the observable name when omitted."
    )]
    pub title: Option<String>,
    #[serde(
        default = "default_histogram_type_description",
        skip_serializing_if = "is_default_histogram_type_description"
    )]
    #[schemars(description = "HwU TYPE description written after TYPE@ in the histogram header.")]
    pub type_description: String,
}

impl Default for DiscreteHistogramSettings {
    fn default() -> Self {
        Self {
            domain: DiscreteBinDomainSettings::SingleBin {},
            ordering: DiscreteBinOrdering::AscendingBinId,
            labels: None,
            log_y_axis: true,
            title: None,
            type_description: default_histogram_type_description(),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case")]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
/// Continuous or categorical histogram layout. See [`EventProcessingSettings`].
pub enum HistogramSettings {
    Continuous(ContinuousHistogramSettings),
    Discrete(DiscreteHistogramSettings),
}

impl Default for HistogramSettings {
    fn default() -> Self {
        Self::Continuous(ContinuousHistogramSettings::default())
    }
}

#[derive(Debug, Clone, Encode, Decode, PartialEq)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
/// One histogram's source, selectors, moments and resolution policy.
/// See [`EventProcessingSettings`] for a complete serialized definition.
pub struct ObservableSettings {
    pub covariance: CovarianceMode,
    pub quantity: String,
    pub selections: Vec<String>,
    pub entry_selection: EntrySelection,
    pub entry_index: usize,
    pub value_transform: ObservableValueTransform,
    pub phase: ObservablePhase,
    /// Maximum separation in units of the transformed histogram's bin width.
    /// Omit or set to zero for ordinary filling. Positive finite distances link nearby
    /// entries within a complete event group, using a strict cutoff.
    pub misbinning_max_normalized_distance: Option<f64>,
    /// Width of the linear ramp replacing each interior bin edge, in units of the
    /// transformed histogram's bin width. Omit or set to zero for sharp edges. An entry
    /// within half a width of an interior edge is shared between the bins on both sides,
    /// so a bin's share changes by at most `1 / width` per bin width. One gives triangular
    /// interior bins. The outermost edges stay sharp, so in-range entries stay in range.
    pub edge_ramp_width: Option<f64>,
    pub histogram: HistogramSettings,
}

impl ObservableSettings {
    pub(crate) fn estimator(&self) -> Result<HistogramEstimator> {
        let distance = self
            .misbinning_max_normalized_distance
            .filter(|&distance| distance != 0.0);
        let width = self.edge_ramp_width.filter(|&width| width != 0.0);
        let estimator = match (distance, width) {
            (None, None) => return Ok(HistogramEstimator::Unmodified),
            (Some(distance), None) => HistogramEstimator::cluster(distance)?,
            (None, Some(width)) => HistogramEstimator::edge_ramp(width)?,
            (Some(_), Some(_)) => {
                return Err(ObservableError::InvalidDefinition(
                    "misbinning_max_normalized_distance and edge_ramp_width are mutually exclusive"
                        .into(),
                ));
            }
        };
        if matches!(self.histogram, HistogramSettings::Discrete(_)) {
            return Err(ObservableError::InvalidDefinition(
                "observable uses a discrete histogram, so misbinning mitigation is not supported"
                    .into(),
            ));
        }
        Ok(estimator)
    }
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
enum HistogramKindSerde {
    #[default]
    Continuous,
    Discrete,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ObservableSettingsSerde {
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    covariance: CovarianceMode,
    quantity: String,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    selections: Vec<String>,
    #[serde(default, skip_serializing_if = "is_default_entry_selection")]
    entry_selection: EntrySelection,
    #[serde(default, skip_serializing_if = "is_default_entry_index")]
    entry_index: usize,
    #[serde(default, skip_serializing_if = "is_default_value_transform")]
    value_transform: ObservableValueTransform,
    #[serde(default, skip_serializing_if = "is_default_observable_phase")]
    phase: ObservablePhase,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        range(min = 0.0),
        description = "Strict cluster link distance in transformed bin widths. Omitted or zero disables mitigation."
    )]
    misbinning_max_normalized_distance: Option<f64>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        range(min = 0.0),
        description = "Width of the linear ramp replacing each interior bin edge, in transformed bin widths. Omitted or zero keeps sharp edges; one gives triangular interior bins. The outermost edges stay sharp. Excludes misbinning_max_normalized_distance."
    )]
    edge_ramp_width: Option<f64>,
    #[serde(default)]
    kind: Option<HistogramKindSerde>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    x_min: Option<f64>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    x_max: Option<f64>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    n_bins: Option<usize>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    #[schemars(
        description = "Continuous histograms only: assign a transformed coordinate equal to x_max to the last bin instead of the overflow."
    )]
    include_upper_edge: Option<bool>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    log_x_axis: Option<bool>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    log_y_axis: Option<bool>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    title: Option<String>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    type_description: Option<String>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    domain: Option<DiscreteBinDomainSettings>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    ordering: Option<DiscreteBinOrdering>,
    #[serde(default, skip_serializing_if = "IsDefault::is_default")]
    labels: Option<DiscreteBinLabelsSettings>,
}

impl JsonSchema for ObservableSettings {
    fn schema_name() -> Cow<'static, str> {
        "ObservableSettings".into()
    }

    fn json_schema(generator: &mut SchemaGenerator) -> Schema {
        <ObservableSettingsSerde as JsonSchema>::json_schema(generator)
    }
}

impl Serialize for ObservableSettings {
    fn serialize<S>(&self, serializer: S) -> StdResult<S::Ok, S::Error>
    where
        S: Serializer,
    {
        let mut raw = ObservableSettingsSerde {
            covariance: self.covariance,
            quantity: self.quantity.clone(),
            selections: self.selections.clone(),
            entry_selection: self.entry_selection,
            entry_index: self.entry_index,
            value_transform: self.value_transform,
            phase: self.phase,
            misbinning_max_normalized_distance: self.misbinning_max_normalized_distance,
            edge_ramp_width: self.edge_ramp_width,
            kind: None,
            x_min: None,
            x_max: None,
            n_bins: None,
            include_upper_edge: None,
            log_x_axis: None,
            log_y_axis: None,
            title: None,
            type_description: None,
            domain: None,
            ordering: None,
            labels: None,
        };
        match &self.histogram {
            HistogramSettings::Continuous(histogram) => {
                raw.kind = Some(HistogramKindSerde::Continuous);
                raw.x_min = Some(histogram.x_min);
                raw.x_max = Some(histogram.x_max);
                raw.n_bins = Some(histogram.n_bins);
                raw.include_upper_edge = histogram.include_upper_edge.then_some(true);
                raw.log_x_axis = Some(histogram.log_x_axis);
                raw.log_y_axis = Some(histogram.log_y_axis);
                raw.title = histogram.title.clone();
                raw.type_description = Some(histogram.type_description.clone());
            }
            HistogramSettings::Discrete(histogram) => {
                raw.kind = Some(HistogramKindSerde::Discrete);
                raw.log_y_axis = Some(histogram.log_y_axis);
                raw.title = histogram.title.clone();
                raw.type_description = Some(histogram.type_description.clone());
                raw.domain = Some(histogram.domain.clone());
                raw.ordering = Some(histogram.ordering);
                raw.labels = histogram.labels.clone();
            }
        }
        raw.serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for ObservableSettings {
    fn deserialize<D>(deserializer: D) -> StdResult<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let raw = ObservableSettingsSerde::deserialize(deserializer)?;
        let inferred_kind = raw.kind.unwrap_or_else(|| {
            if raw.domain.is_some() || raw.ordering.is_some() || raw.labels.is_some() {
                HistogramKindSerde::Discrete
            } else {
                HistogramKindSerde::Continuous
            }
        });
        let histogram = match inferred_kind {
            HistogramKindSerde::Continuous => {
                if raw.domain.is_some() || raw.ordering.is_some() || raw.labels.is_some() {
                    return Err(serde::de::Error::custom(
                        "continuous observables cannot specify discrete histogram fields",
                    ));
                }
                HistogramSettings::Continuous(ContinuousHistogramSettings {
                    x_min: raw.x_min.unwrap_or_default(),
                    x_max: raw.x_max.unwrap_or_default(),
                    n_bins: raw.n_bins.unwrap_or_default(),
                    include_upper_edge: raw.include_upper_edge.unwrap_or(false),
                    log_x_axis: raw.log_x_axis.unwrap_or(false),
                    log_y_axis: raw.log_y_axis.unwrap_or(true),
                    title: raw.title,
                    type_description: raw
                        .type_description
                        .unwrap_or_else(default_histogram_type_description),
                })
            }
            HistogramKindSerde::Discrete => {
                if raw.x_min.is_some()
                    || raw.x_max.is_some()
                    || raw.n_bins.is_some()
                    || raw.include_upper_edge.is_some()
                    || raw.log_x_axis.is_some()
                {
                    return Err(serde::de::Error::custom(
                        "discrete observables cannot specify continuous histogram fields",
                    ));
                }
                HistogramSettings::Discrete(DiscreteHistogramSettings {
                    domain: raw
                        .domain
                        .unwrap_or(DiscreteBinDomainSettings::SingleBin {}),
                    ordering: raw.ordering.unwrap_or_default(),
                    labels: raw.labels,
                    log_y_axis: raw.log_y_axis.unwrap_or(true),
                    title: raw.title,
                    type_description: raw
                        .type_description
                        .unwrap_or_else(default_histogram_type_description),
                })
            }
        };
        let settings = ObservableSettings {
            covariance: raw.covariance,
            quantity: raw.quantity,
            selections: raw.selections,
            entry_selection: raw.entry_selection,
            entry_index: raw.entry_index,
            value_transform: raw.value_transform,
            phase: raw.phase,
            misbinning_max_normalized_distance: raw.misbinning_max_normalized_distance,
            edge_ramp_width: raw.edge_ramp_width,
            histogram,
        };
        settings.estimator().map_err(D::Error::custom)?;
        Ok(settings)
    }
}

fn default_true() -> bool {
    true
}

fn default_histogram_type_description() -> String {
    "AL".to_string()
}

fn is_default_histogram_type_description(value: &str) -> bool {
    serde_defaults::show_defaults_helper(value == default_histogram_type_description())
}

fn is_default_entry_selection(selection: &EntrySelection) -> bool {
    serde_defaults::show_defaults_helper(selection == &EntrySelection::All)
}

fn is_default_entry_index(index: &usize) -> bool {
    serde_defaults::show_defaults_helper(*index == 0)
}

fn is_default_selector_reduction(reduction: &SelectorReduction) -> bool {
    serde_defaults::show_defaults_helper(reduction == &SelectorReduction::AnyInRange)
}

fn is_default_value_transform(transform: &ObservableValueTransform) -> bool {
    serde_defaults::show_defaults_helper(transform == &ObservableValueTransform::Identity)
}

fn is_default_observable_phase(phase: &ObservablePhase) -> bool {
    serde_defaults::show_defaults_helper(phase == &ObservablePhase::Real)
}

/// Named definitions compiled independently of any event generator or integrator.
///
/// ```
/// use feynkit_observables::{EventProcessingSettings, ObservableBundleDefinition};
/// let settings: EventProcessingSettings = serde_json::from_str(r#"{
///   "quantities": {"pt": {"type": "particle", "pdgs": [6], "quantity": "PT"}},
///   "selectors": {"positive": {"quantity": "pt", "selector": "value_range", "min": 0.0}},
///   "observables": {"top_pt": {"quantity": "pt", "selections": ["positive"],
///     "x_min": 0.0, "x_max": 100.0, "n_bins": 10}}
/// }"#)?;
/// let definition = ObservableBundleDefinition::new(&settings)?;
/// assert!(definition.worker().has_observables());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct EventProcessingSettings {
    pub quantities: QuantitiesSettings,
    pub selectors: SelectorsSettings,
    pub observables: ObservablesSettings,
}
