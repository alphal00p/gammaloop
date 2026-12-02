use std::{
    collections::BTreeSet,
    fmt::{Display, Formatter},
    sync::OnceLock,
};

use crate::utils::{
    GS,
    serde_utils::{
        IsDefault, is_default_form_path, is_default_pysecdec_relative_precision,
        is_default_python_path, is_default_vakint_evaluation_methods,
        is_default_vakint_normalization, is_false, is_minus_one_string, is_true, is_usize,
        show_defaults_helper,
    },
};
use bincode_trait_derive::{Decode, Encode};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use vakint::{
    AlphaLoopOptions, EvaluationMethod, FMFTOptions, MATADOptions, PySecDecOptions,
    TensorReductionMethod,
};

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
#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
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
    #[serde(rename = "VaccuumLimit", alias = "vaccuum_limit")]
    VaccuumLimit,
}

impl Display for ApproximationType {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match self {
            ApproximationType::MUV => write!(f, "MUV"),
            ApproximationType::PolePart => write!(f, "PolePart"),
            ApproximationType::OS => write!(f, "OS"),
            ApproximationType::IR => write!(f, "IR"),
            ApproximationType::Unsubtracted => write!(f, "Unsubtracted"),
            ApproximationType::VaccuumLimit => write!(f, "VaccuumLimit"),
        }
    }
}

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
#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
#[serde(deny_unknown_fields)]
pub enum UVOrchestrator {
    #[serde(rename = "legacy_dag_forest", alias = "LegacyDagForest")]
    LegacyDagForest,
    #[default]
    #[serde(rename = "hedge_poset", alias = "HedgePoset")]
    HedgePoset,
    #[serde(rename = "compare", alias = "Compare")]
    Compare,
}

impl Display for UVOrchestrator {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match self {
            UVOrchestrator::LegacyDagForest => write!(f, "legacy_dag_forest"),
            UVOrchestrator::HedgePoset => write!(f, "hedge_poset"),
            UVOrchestrator::Compare => write!(f, "compare"),
        }
    }
}

#[cfg_attr(
    feature = "python_api",
    pyo3::pyclass(from_py_object, get_all, set_all)
)]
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
#[serde(default, deny_unknown_fields)]
pub struct CTIdentifier {
    /// Signed PDG identifiers on the counterterm's external boundary.
    #[serde(skip_serializing_if = "BTreeSet::is_empty")]
    pub external_pdg_set: BTreeSet<isize>,
    /// Optional internal PDG identifiers; omitting them makes the rule match any internal set.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub internal_pdg_set: Option<BTreeSet<isize>>,
}

impl CTIdentifier {
    pub fn new(
        external_pdg_set: BTreeSet<isize>,
        internal_pdg_set: Option<BTreeSet<isize>>,
    ) -> Self {
        Self {
            external_pdg_set,
            internal_pdg_set,
        }
    }

    pub fn matches(&self, candidate: &Self) -> bool {
        self.external_pdg_set == candidate.external_pdg_set
            && self
                .internal_pdg_set
                .as_ref()
                .is_none_or(|internal| candidate.internal_pdg_set.as_ref() == Some(internal))
    }
}

#[cfg_attr(
    feature = "python_api",
    pyo3::pyclass(from_py_object, get_all, set_all)
)]
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CTRenormalizationRule {
    /// Particle-content pattern that selects the counterterms to which this rule applies.
    pub ct_identifier: CTIdentifier,
    /// Approximation that replaces the default prescription for matching counterterms.
    pub prescription: ApproximationType,
}

impl CTRenormalizationRule {
    pub fn new(ct_identifier: CTIdentifier, prescription: ApproximationType) -> Self {
        Self {
            ct_identifier,
            prescription,
        }
    }
}

#[cfg_attr(
    feature = "python_api",
    pyo3::pyclass(from_py_object, get_all, set_all)
)]
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct RenormalizationPrescriptionSettings {
    /// Approximation applied to logarithmically divergent ultraviolet counterterms.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub log_divergent: ApproximationType,
    /// Approximation applied to power-divergent counterterms with massive external structure.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub massive_power_divergent: ApproximationType,
    /// Approximation applied to power-divergent counterterms with massless external structure.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub massless_power_divergent: ApproximationType,
    /// Counterterm-specific prescription rules evaluated before the divergence-class defaults.
    #[serde(
        default,
        skip_serializing_if = "IsDefault::is_default",
        with = "ct_renormalization_overrides_serde"
    )]
    #[schemars(with = "Vec<CTRenormalizationRule>")]
    pub overrides: Vec<CTRenormalizationRule>,
}

impl Default for RenormalizationPrescriptionSettings {
    fn default() -> Self {
        Self {
            log_divergent: ApproximationType::MUV,
            massive_power_divergent: ApproximationType::MUV,
            massless_power_divergent: ApproximationType::MUV,
            overrides: Vec::new(),
        }
    }
}

impl RenormalizationPrescriptionSettings {
    pub fn approximation_scheme_for(
        &self,
        ct_identifier: &CTIdentifier,
        dod: i32,
        has_massive_externals: bool,
    ) -> ApproximationType {
        if let Some(rule) = self
            .overrides
            .iter()
            .find(|rule| &rule.ct_identifier == ct_identifier)
        {
            return rule.prescription;
        }

        if let Some(rule) = self.overrides.iter().find(|rule| {
            rule.ct_identifier.internal_pdg_set.is_none()
                && rule.ct_identifier.matches(ct_identifier)
        }) {
            return rule.prescription;
        }

        if dod == 0 {
            self.log_divergent
        } else if has_massive_externals {
            self.massive_power_divergent
        } else {
            self.massless_power_divergent
        }
    }
}

#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct MATADSettings {
    /// Expand MATAD master-integral abbreviations before returning the result.
    #[serde(skip_serializing_if = "is_true")]
    pub expand_masters: bool,
    /// Substitute MATAD master integrals by their known analytic expressions.
    #[serde(skip_serializing_if = "is_true")]
    pub susbstitute_masters: bool,
    /// Substitute harmonic polylogarithms produced by MATAD where formulas are available.
    #[serde(skip_serializing_if = "is_true")]
    pub substitute_hpls: bool,
    /// Numerically substitute constants directly in the MATAD result.
    #[serde(skip_serializing_if = "is_true")]
    pub direct_numerical_substition: bool,
}

impl Default for MATADSettings {
    fn default() -> Self {
        Self {
            expand_masters: true,
            susbstitute_masters: true,
            substitute_hpls: true,
            direct_numerical_substition: true,
        }
    }
}

#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct AlphaLoopSettings {
    /// Substitute AlphaLoop master integrals by their registered expressions.
    #[serde(skip_serializing_if = "is_true")]
    pub susbstitute_masters: bool,
}

impl Default for AlphaLoopSettings {
    fn default() -> Self {
        Self {
            susbstitute_masters: true,
        }
    }
}

#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct FMFTSettings {
    /// Expand FMFT master-integral abbreviations before returning the result.
    #[serde(skip_serializing_if = "is_true")]
    pub expand_masters: bool,
    /// Substitute FMFT master integrals by their known analytic expressions.
    #[serde(skip_serializing_if = "is_true")]
    pub susbstitute_masters: bool,
}

impl Default for FMFTSettings {
    fn default() -> Self {
        Self {
            expand_masters: true,
            susbstitute_masters: true,
        }
    }
}
#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct PySecDecSettings {
    /// Suppress pySecDec progress output while Vakint evaluates an integral.
    #[serde(skip_serializing_if = "is_true")]
    pub quiet: bool,
    /// Requested relative precision for the pySecDec numerical integration.
    #[serde(skip_serializing_if = "is_default_pysecdec_relative_precision")]
    pub relative_precision: f64,
    /// Minimum pySecDec sample count before a precision-based stop is accepted.
    #[serde(skip_serializing_if = "is_usize::<10_000>")]
    pub min_n_evals: usize,
    /// Maximum pySecDec sample count before the numerical integration stops.
    #[serde(skip_serializing_if = "is_usize::<1_000_000_000_000>")]
    pub max_n_evals: usize,
    /// Existing pySecDec output directory to reuse instead of regenerating integration code.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub reuse_existing_output: Option<String>,
}

impl Default for PySecDecSettings {
    fn default() -> Self {
        Self {
            quiet: true,
            relative_precision: 1.0e-7,
            min_n_evals: 10_000,
            max_n_evals: 1_000_000_000_000,
            reuse_existing_output: None,
        }
    }
}

/// Master basis of Vakint's five-loop p results (vakint `p_master_basis`).
#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum VakintPMasterBasis {
    /// The published GGPPSS five-loop masters (default; unchanged results).
    #[default]
    Original,
    /// GGPPSS's new basis plus further exchanges (a versioned data file):
    /// no reduction coefficient has a pole deeper than its master's known order.
    PoleBounded,
}

impl Display for VakintPMasterBasis {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Original => write!(f, "original"),
            Self::PoleBounded => write!(f, "pole_bounded"),
        }
    }
}

impl From<VakintPMasterBasis> for vakint::PMasterBasis {
    fn from(value: VakintPMasterBasis) -> Self {
        match value {
            VakintPMasterBasis::Original => Self::Original,
            VakintPMasterBasis::PoleBounded => Self::PoleBounded,
        }
    }
}

/// Numerator tensor-reduction backend used by Vakint.
#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
#[derive(
    Debug, Clone, Copy, Default, Serialize, Deserialize, Encode, Decode, PartialEq, Eq, JsonSchema,
)]
#[serde(rename_all = "lowercase")]
pub enum VakintTensorReductionMethod {
    /// Historical FORM implementation shipped with AlphaLoop.
    AlphaLoop,
    /// Native, FORM-less FeynKit tensor projector.
    #[default]
    FeynKit,
}

impl Display for VakintTensorReductionMethod {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::AlphaLoop => write!(f, "alphaloop"),
            Self::FeynKit => write!(f, "feynkit"),
        }
    }
}

impl From<VakintTensorReductionMethod> for TensorReductionMethod {
    fn from(value: VakintTensorReductionMethod) -> Self {
        match value {
            VakintTensorReductionMethod::AlphaLoop => Self::AlphaLoop,
            VakintTensorReductionMethod::FeynKit => Self::FeynKit,
        }
    }
}

#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct VakintSettings {
    /// FORM executable used by analytic Vakint evaluation backends.
    #[serde(skip_serializing_if = "is_default_form_path")]
    pub form_exe_path: String,
    /// Reuse raw FORCER reductions and share in-flight requests.
    #[serde(skip_serializing_if = "is_true")]
    pub forcer_cache: bool,
    /// Python interpreter used to invoke pySecDec.
    #[serde(skip_serializing_if = "is_default_python_path")]
    pub python_exe_path: String,
    /// Worker budget for each Vakint evaluation, including RustRed and FORM.
    #[serde(skip_serializing_if = "VakintSettings::is_default_n_cores")]
    pub n_cores: usize,
    /// Ordered Vakint evaluation backends tried for each matched vacuum integral.
    #[serde(skip_serializing_if = "is_default_vakint_evaluation_methods")]
    pub evaluation_methods: Vec<String>,
    /// Backend used by Vakint to reduce numerator tensors.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub tensor_reduction_method: VakintTensorReductionMethod,
    /// MATAD-specific master-integral and substitution controls.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub matad: MATADSettings,
    /// AlphaLoop-specific master-integral substitution controls.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub alphaloop: AlphaLoopSettings,
    /// FMFT-specific master-integral expansion and substitution controls.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub fmft: FMFTSettings,
    /// pySecDec precision, sample, and output-reuse controls.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub pysecdec: PySecDecSettings,
    /// Decimal precision used when substituting backend results at run time.
    #[serde(skip_serializing_if = "is_usize::<16>")]
    pub run_time_decimal_precision: usize,
    /// Remove Vakint's temporary backend directory after a successful evaluation.
    #[serde(skip_serializing_if = "is_true")]
    pub clean_tmp_dir: bool,
    /// Parent directory for temporary Vakint backend files; the system default is used when absent.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub temporary_directory: Option<String>,
    /// Named normalization convention applied to matched vacuum integrals.
    #[serde(skip_serializing_if = "is_default_vakint_normalization")]
    pub normalization: String,
    /// Extra symbolic normalization factor multiplied into every Vakint result.
    #[serde(skip_serializing_if = "is_minus_one_string")]
    pub additional_normalization: String,
    /// Master basis of five-loop p results: `original` (published GGPPSS masters) or `pole_bounded`.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub p_master_basis: VakintPMasterBasis,
}

/// vakint's tangent-field sweep of the p requests of this process
/// ([`vakint::VakintSettings::rustred_p_sweep`]): what
/// [`VakintSettings::true_settings`] hands to every vakint call. vakint's
/// default (policy `Off`) unless the caller set it once, before the first
/// `true_settings` of the process ([`set_rustred_p_sweep`]).
///
/// It is not a field of [`VakintSettings`]: the serialised settings, their
/// schema, their bincode and their `Debug` text (the Δ store context) stay as
/// they were, and with it unset every vakint call receives exactly the
/// settings it received before. The sweep changes no value (exact results,
/// certified at every value), only which reducer reduces a request.
static RUSTRED_P_SWEEP: OnceLock<vakint::RustRedPSweepSettings> = OnceLock::new();

/// The sweep settings every later [`VakintSettings::true_settings`] of this
/// process passes to vakint (policy, cost limit, campaign directory, loop
/// floor). Refused when they are already set, or when a `true_settings` has
/// already run with the default: no two vakint calls of one process see two
/// policies.
pub fn set_rustred_p_sweep(sweep: vakint::RustRedPSweepSettings) -> eyre::Result<()> {
    set_sweep_slot(&RUSTRED_P_SWEEP, sweep)
}

/// The sweep settings in force ([`set_rustred_p_sweep`]; vakint's default
/// when nothing was set). The first read fixes them for the process.
pub fn rustred_p_sweep() -> &'static vakint::RustRedPSweepSettings {
    sweep_slot(&RUSTRED_P_SWEEP)
}

fn set_sweep_slot(
    slot: &OnceLock<vakint::RustRedPSweepSettings>,
    sweep: vakint::RustRedPSweepSettings,
) -> eyre::Result<()> {
    slot.set(sweep).map_err(|sweep| {
        eyre::eyre!(
            "the vakint p sweep settings of this process are fixed already ({:?}): set them once, before the first \
             vakint call; refused {sweep:?}",
            slot.get()
        )
    })
}

fn sweep_slot(slot: &OnceLock<vakint::RustRedPSweepSettings>) -> &vakint::RustRedPSweepSettings {
    slot.get_or_init(vakint::RustRedPSweepSettings::default)
}

/// A p request that vakint left as a sweep campaign package (its
/// `PSweepCampaign`, which vakint's factorised entry hands over as
/// `FactorizedError::Evaluation` text): the message is the text the caller
/// saw before, unchanged. Only a sweep-on call produces it. A two-point row
/// goes on with its other terms and channels and ends with one
/// `PSweepPending` carrying every term's campaign, so a request-only pass
/// leaves ALL the entry's packages, not the first one alone.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PSweepPending(pub String);

impl Display for PSweepPending {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for PSweepPending {}

impl PSweepPending {
    /// Whether vakint's evaluation error `detail` (the text of
    /// `FactorizedError::Evaluation`) is a sweep campaign (vakint's
    /// `PSweepCampaign` display) of a sweep-on call.
    pub fn is_campaign_text(settings: &vakint::VakintSettings, detail: &str) -> bool {
        settings.rustred_p_sweep.policy != vakint::RustRedPSweepPolicy::Off
            && detail.starts_with("the sweep of ")
            && detail.contains(" package(s) without a result in ")
    }

    /// Whether `error` (anywhere in its chain) is a [`PSweepPending`].
    pub fn in_report(error: &eyre::Report) -> bool {
        error
            .chain()
            .any(|cause| cause.downcast_ref::<PSweepPending>().is_some())
    }

    /// One error of the pending messages of several calls (`None`: none).
    pub fn combined(messages: Vec<String>) -> Option<eyre::Report> {
        (!messages.is_empty()).then(|| eyre::Report::new(PSweepPending(messages.join("\n"))))
    }
}

impl VakintSettings {
    fn is_default_n_cores(value: &usize) -> bool {
        show_defaults_helper(*value == vakint::default_n_cores())
    }

    pub fn true_settings(&self) -> vakint::VakintSettings {
        vakint::VakintSettings {
            form_exe_path: self.form_exe_path.clone(),
            forcer_cache: self.forcer_cache,
            python_exe_path: self.python_exe_path.clone(),
            rustred_artifact_path: None,
            rustred_resources: Default::default(),
            n_cores: self.n_cores,
            p_request_concurrency: Default::default(),
            ordered_weight_arithmetic: Default::default(),
            rustred_application_options: Default::default(),
            ordered_cache: Default::default(),
            rustred_scalar_numerator_limits: Default::default(),
            rustred_product_limits: Default::default(),
            rustred_momentum_match_limits: Default::default(),
            rustred_p_uncovered: Default::default(),
            // the caller's sweep ([`set_rustred_p_sweep`]); vakint's default (Off) unless set
            rustred_p_sweep: rustred_p_sweep().clone(),
            rustred_p_relation_cache: Default::default(),
            rustred_p_outside: Default::default(),
            p_checkpoint_dir: None,
            p_master_basis: self.p_master_basis.into(),
            // Expected but unknown five-loop master coefficients: refused unless
            // VAKINT_ALLOW_UNKNOWN_MASTER_COEFFICIENTS allows them (no gammaloop
            // setting yet: it would change the settings schemas).
            allow_unknown_master_coefficients: vakint::allow_unknown_master_coefficients_default(),
            verify_numerator_identification: false,
            run_time_decimal_precision: self.run_time_decimal_precision as u32,
            allow_unknown_integrals: false,
            clean_tmp_dir: self.clean_tmp_dir,
            precision_for_input_float_rationalization:
                vakint::InputFloatRationalizationPrecision::FullPrecision,
            evaluation_order: vakint::EvaluationOrder(
                self.evaluation_methods
                    .iter()
                    .map(|a| match a.as_str() {
                        "alphaloop" => EvaluationMethod::AlphaLoop(AlphaLoopOptions {
                            susbstitute_masters: self.alphaloop.susbstitute_masters,
                        }),
                        "matad" => EvaluationMethod::MATAD(MATADOptions {
                            expand_masters: self.matad.expand_masters,
                            susbstitute_masters: self.matad.susbstitute_masters,
                            substitute_hpls: self.matad.substitute_hpls,
                            direct_numerical_substition: self.matad.direct_numerical_substition,
                        }),
                        "fmft" => EvaluationMethod::FMFT(FMFTOptions {
                            expand_masters: self.fmft.expand_masters,
                            susbstitute_masters: self.fmft.susbstitute_masters,
                        }),
                        "rustred" => EvaluationMethod::RustRed(vakint::RustRedEvaluationOptions {
                            master_mode: vakint::RustRedMasterMode::Symbolic,
                        }),
                        "forcer" => EvaluationMethod::Forcer(vakint::ForcerOptions {
                            master_mode: vakint::RustRedMasterMode::Symbolic,
                        }),
                        "pysecdec" => EvaluationMethod::PySecDec(PySecDecOptions {
                            quiet: self.pysecdec.quiet,
                            relative_precision: self.pysecdec.relative_precision,
                            min_n_evals: self.pysecdec.min_n_evals as u64,
                            max_n_evals: self.pysecdec.max_n_evals as u64,
                            reuse_existing_output: self.pysecdec.reuse_existing_output.clone(),
                            ..Default::default()
                        }),
                        _ => panic!("Unknown vakint evaluation method: {}", a),
                    })
                    .collect(),
            ),
            tensor_reduction_method: self.tensor_reduction_method.into(),
            use_dot_product_notation: false,
            temporary_directory: self.temporary_directory.clone(),
            epsilon_symbol: GS.dim_epsilon.get_name().into(),
            mu_r_sq_symbol: GS.mu_r_sq.get_name().into(),
            integral_normalization_factor: match self.normalization.as_str() {
                "MSbar" => vakint::LoopNormalizationFactor::MSbar,
                "FMFTandMATAD" => vakint::LoopNormalizationFactor::FMFTandMATAD,
                "GScheme" => vakint::LoopNormalizationFactor::GScheme,
                "pySecDec" => vakint::LoopNormalizationFactor::pySecDec,
                _ => vakint::LoopNormalizationFactor::Custom(self.normalization.clone()),
            },
            //Custom("1".to_string()),
            number_of_terms_in_epsilon_expansion: 5,
            // ..Default::default()
        }
    }
}

impl Default for VakintSettings {
    fn default() -> Self {
        Self {
            form_exe_path: "form".to_string(),
            forcer_cache: true,
            python_exe_path: "python3".to_string(),
            n_cores: vakint::default_n_cores(),
            // Forcer can be selected explicitly for massless propagator integrals.
            evaluation_methods: vec![
                "alphaloop".to_string(),
                "matad".to_string(),
                "fmft".to_string(),
            ],
            tensor_reduction_method: VakintTensorReductionMethod::FeynKit,
            matad: MATADSettings::default(),
            alphaloop: AlphaLoopSettings::default(),
            fmft: FMFTSettings::default(),
            pysecdec: PySecDecSettings::default(),
            run_time_decimal_precision: 100,
            clean_tmp_dir: true,
            temporary_directory: None,
            normalization: "MSbar".to_string(),
            additional_normalization: "-1".to_string(),
            p_master_basis: VakintPMasterBasis::Original,
        }
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[cfg_attr(
    feature = "python_api",
    pyo3::pyclass(from_py_object, get_all, set_all)
)]
pub enum FinalIntegrandDimension {
    FourD,
    #[default]
    ThreeD,
}

impl Display for FinalIntegrandDimension {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FinalIntegrandDimension::FourD => write!(f, "4D"),
            FinalIntegrandDimension::ThreeD => write!(f, "3D"),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
#[cfg_attr(
    feature = "python_api",
    pyo3::pyclass(from_py_object, get_all, set_all)
)]
#[serde(default, deny_unknown_fields)]
pub struct UVgenerationSettings {
    /// Generate soft ultraviolet counterterms where required by the selected prescription.
    #[serde(skip_serializing_if = "is_true")]
    pub softct: bool,
    /// Generate analytically integrated ultraviolet counterterms.
    #[serde(skip_serializing_if = "is_true")]
    pub generate_integrated: bool,
    /// Subtract generated ultraviolet counterterms from the final integrand.
    #[serde(skip_serializing_if = "is_true")]
    pub subtract_uv: bool,
    /// Dimensional representation used for the final locally subtracted integrand.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub final_integrand: FinalIntegrandDimension,
    /// Insert explicit marker functions around generated ultraviolet counterterms.
    #[serde(skip_serializing_if = "is_false")]
    pub add_marker: bool,
    /// Preserve ultraviolet marker functions after counterterm orchestration.
    #[serde(skip_serializing_if = "is_true")]
    pub keep_marker: bool,
    /// Rewrite Lorentz contractions into scalar inner products during ultraviolet processing.
    #[serde(skip_serializing_if = "is_true")]
    pub inner_products: bool,
    /// Algorithm used to enumerate and combine nested ultraviolet counterterms.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub orchestrator: UVOrchestrator,
    /// Default and counterterm-specific renormalization approximation schemes.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub renormalization_prescription: RenormalizationPrescriptionSettings,
    /// Vakint backend configuration for integrated ultraviolet counterterms.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub vakint: VakintSettings,
}

impl Default for UVgenerationSettings {
    fn default() -> Self {
        UVgenerationSettings {
            softct: true,
            generate_integrated: true,
            subtract_uv: true,
            final_integrand: FinalIntegrandDimension::default(),
            inner_products: true,
            orchestrator: UVOrchestrator::default(),
            add_marker: false,
            keep_marker: true,
            renormalization_prescription: RenormalizationPrescriptionSettings::default(),
            vakint: VakintSettings::default(),
        }
    }
}

impl UVgenerationSettings {
    pub fn approximation_scheme_for(
        &self,
        ct_identifier: &CTIdentifier,
        dod: i32,
        has_massive_externals: bool,
    ) -> ApproximationType {
        self.renormalization_prescription.approximation_scheme_for(
            ct_identifier,
            dod,
            has_massive_externals,
        )
    }
}

mod ct_renormalization_overrides_serde {
    use super::CTRenormalizationRule;
    use serde::{Deserialize, Deserializer, Serialize, Serializer, de::Error};
    use std::collections::BTreeSet;

    pub fn serialize<S>(
        overrides: &Vec<CTRenormalizationRule>,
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
    use super::{
        ApproximationType, CTIdentifier, CTRenormalizationRule,
        RenormalizationPrescriptionSettings, UVOrchestrator, UVgenerationSettings, VakintSettings,
        VakintTensorReductionMethod,
    };
    use crate::utils::serde_utils::ShowDefaultsGuard;
    use std::collections::BTreeSet;
    use vakint::TensorReductionMethod;

    fn pdg_set(values: impl IntoIterator<Item = isize>) -> BTreeSet<isize> {
        values.into_iter().collect()
    }

    #[test]
    fn forcer_cache_setting_roundtrips_and_maps_to_backend() {
        let defaults: VakintSettings = toml::from_str("").unwrap();
        assert!(defaults.forcer_cache);
        assert!(defaults.true_settings().forcer_cache);
        assert!(vakint::VakintSettings::default().forcer_cache);
        {
            let _guard = ShowDefaultsGuard::new(false);
            assert!(!toml::to_string(&defaults).unwrap().contains("forcer_cache"));
            let disabled: VakintSettings = toml::from_str("forcer_cache = false").unwrap();
            assert!(!disabled.true_settings().forcer_cache);
            let serialized = toml::to_string(&disabled).unwrap();
            assert!(serialized.contains("forcer_cache = false"));
            assert_eq!(
                toml::from_str::<VakintSettings>(&serialized).unwrap(),
                disabled
            );
        }
        let _guard = ShowDefaultsGuard::new(true);
        assert!(
            toml::to_string(&defaults)
                .unwrap()
                .contains("forcer_cache = true")
        );
    }

    #[test]
    fn vakint_worker_budget_roundtrips_and_maps_to_backend() {
        let defaults: VakintSettings = toml::from_str("").unwrap();
        assert_eq!(defaults.n_cores, vakint::default_n_cores());
        assert_eq!(defaults.true_settings().n_cores, vakint::default_n_cores());
        let _guard = ShowDefaultsGuard::new(false);
        for n_cores in [1, 10] {
            let settings: VakintSettings = toml::from_str(&format!("n_cores = {n_cores}")).unwrap();
            assert_eq!(settings.true_settings().n_cores, n_cores);
            assert_eq!(
                toml::from_str::<VakintSettings>(&toml::to_string(&settings).unwrap()).unwrap(),
                settings
            );
        }
        let different = VakintSettings {
            n_cores: if defaults.n_cores == 1 { 2 } else { 1 },
            ..defaults.clone()
        };
        assert_ne!(
            serde_json::to_string(&different).unwrap(),
            serde_json::to_string(&defaults).unwrap()
        );
    }

    #[test]
    fn vakint_worker_default_serialization_respects_show_defaults() {
        let settings = VakintSettings::default();
        {
            let _guard = ShowDefaultsGuard::new(false);
            assert!(!toml::to_string(&settings).unwrap().contains("n_cores"));
        }
        let _guard = ShowDefaultsGuard::new(true);
        let serialized = toml::to_string(&settings).unwrap();
        assert!(serialized.contains(&format!("n_cores = {}", vakint::default_n_cores())));
    }

    #[test]
    fn vakint_tensor_reduction_defaults_to_feynkit() {
        let settings = VakintSettings::default();
        let deserialized: VakintSettings = toml::from_str("").unwrap();

        assert_eq!(
            settings.tensor_reduction_method,
            VakintTensorReductionMethod::FeynKit
        );
        assert_eq!(
            TensorReductionMethod::from(settings.tensor_reduction_method),
            TensorReductionMethod::FeynKit
        );
        assert_eq!(
            deserialized.tensor_reduction_method,
            settings.tensor_reduction_method
        );
        assert_eq!(
            settings.true_settings().tensor_reduction_method,
            TensorReductionMethod::FeynKit
        );
    }

    #[test]
    fn vakint_rustred_option_uses_exact_symbolic_masters() {
        let settings: VakintSettings =
            toml::from_str("evaluation_methods = [\"rustred\", \"forcer\"]").unwrap();
        let mapped = settings.true_settings();
        assert!(matches!(
            mapped.evaluation_order.0[0],
            vakint::EvaluationMethod::RustRed(vakint::RustRedEvaluationOptions {
                master_mode: vakint::RustRedMasterMode::Symbolic,
            })
        ));
        assert_eq!(
            toml::from_str::<VakintSettings>(&toml::to_string(&settings).unwrap()).unwrap(),
            settings
        );
    }

    /// The caller's p sweep (beta's BETA_P_SWEEP): unset, `true_settings`
    /// hands vakint its default sweep (Off) and the serialised settings, their
    /// `Debug` text (the Δ store context) and their schema have no sweep field;
    /// set, the slot passes policy, limit, campaign and floor through, once.
    #[test]
    fn the_p_sweep_passes_through_and_is_off_unless_set() {
        // this process never sets the global slot: vakint's default (Off)
        let settings = VakintSettings::default();
        assert_eq!(
            settings.true_settings().rustred_p_sweep,
            vakint::RustRedPSweepSettings::default()
        );
        assert_eq!(
            super::rustred_p_sweep().policy,
            vakint::RustRedPSweepPolicy::Off
        );
        let debug = format!("{settings:?}");
        assert!(!debug.contains("sweep"), "{debug}");
        assert!(!toml::to_string(&settings).unwrap().contains("sweep"));
        let schema = serde_json::to_string(&schemars::schema_for!(VakintSettings)).unwrap();
        assert!(!schema.contains("sweep"));
        // a slot of its own (the global one is the process's): set once, then fixed
        let slot = std::sync::OnceLock::new();
        let mut sweep = vakint::RustRedPSweepSettings::default();
        sweep.policy = vakint::RustRedPSweepPolicy::Always;
        sweep.cost_limit_core_hours = 0.0;
        sweep.campaign_directory = Some("/x/p-sweep/L5-a".into());
        sweep.min_loops = 5;
        super::set_sweep_slot(&slot, sweep.clone()).unwrap();
        assert_eq!(super::sweep_slot(&slot), &sweep);
        assert!(
            super::set_sweep_slot(&slot, sweep.clone()).is_err(),
            "set twice"
        );
        // a slot read before any set is fixed at the default
        let read = std::sync::OnceLock::new();
        assert_eq!(
            super::sweep_slot(&read),
            &vakint::RustRedPSweepSettings::default()
        );
        let error = super::set_sweep_slot(&read, sweep).unwrap_err().to_string();
        assert!(error.contains("fixed already"), "{error}");
    }

    /// A sweep-on call's campaign is typed (the row goes on with its other
    /// terms); the same text with the sweep off, or another evaluation error,
    /// is not; the type survives the callers' wrap_err and one error carries
    /// every campaign.
    #[test]
    fn a_sweep_campaign_is_typed_only_with_the_sweep_on() {
        use super::PSweepPending;
        let campaign = "the sweep of 1 p-integral topologies was not run: 1 package(s) without a result in \
                        /x/p-sweep/L5-a (estimated 1.38 core-hours; run ...)\n  /x/p-sweep/L5-a/5L-P-0123456789abcdef: \
                        5L P, 1 right-hand side(s), 983 keys, 1.38 core-hours";
        let mut on = vakint::VakintSettings::default();
        on.rustred_p_sweep.policy = vakint::RustRedPSweepPolicy::Always;
        let off = vakint::VakintSettings::default();
        assert!(PSweepPending::is_campaign_text(&on, campaign));
        assert!(!PSweepPending::is_campaign_text(&off, campaign));
        assert!(!PSweepPending::is_campaign_text(
            &on,
            "vakint could not reduce the integral"
        ));
        let first = eyre::Report::new(PSweepPending(format!("term 1: {campaign}")));
        let wrapped = first
            .wrap_err("one-graph two-point row of g")
            .wrap_err("two-point row of g");
        assert!(PSweepPending::in_report(&wrapped));
        assert!(!PSweepPending::in_report(&eyre::eyre!(
            "term 1: {campaign}"
        )));
        assert!(PSweepPending::combined(vec![]).is_none());
        let both = PSweepPending::combined(vec!["a".into(), "b".into()]).unwrap();
        assert!(PSweepPending::in_report(&both));
        assert_eq!(both.to_string(), "a\nb");
    }

    #[test]
    fn vakint_tensor_reduction_deserializes_alphaloop_and_maps_to_core() {
        let settings: VakintSettings =
            toml::from_str(r#"tensor_reduction_method = "alphaloop""#).unwrap();

        assert_eq!(
            settings.tensor_reduction_method,
            VakintTensorReductionMethod::AlphaLoop
        );
        assert_eq!(
            TensorReductionMethod::from(settings.tensor_reduction_method),
            TensorReductionMethod::AlphaLoop
        );
        assert_eq!(
            settings.true_settings().tensor_reduction_method,
            TensorReductionMethod::AlphaLoop
        );

        let serialized = toml::to_string(&settings).unwrap();
        assert!(serialized.contains(r#"tensor_reduction_method = "alphaloop""#));
        assert_eq!(
            toml::from_str::<VakintSettings>(&serialized).unwrap(),
            settings
        );
    }

    #[test]
    fn vakint_tensor_reduction_default_is_omitted_from_toml() {
        let _guard = ShowDefaultsGuard::new(false);
        let serialized = toml::to_string(&VakintSettings::default()).unwrap();

        assert!(!serialized.contains("tensor_reduction_method"));
    }

    #[test]
    fn renormalization_prescription_prefers_exact_internal_match_over_wildcard() {
        let exact_identifier = CTIdentifier::new(pdg_set([1]), Some(pdg_set([1, 22])));
        let wildcard_identifier = CTIdentifier::new(pdg_set([1]), None);
        let settings = UVgenerationSettings {
            renormalization_prescription: RenormalizationPrescriptionSettings {
                overrides: vec![
                    CTRenormalizationRule::new(
                        wildcard_identifier,
                        ApproximationType::Unsubtracted,
                    ),
                    CTRenormalizationRule::new(exact_identifier.clone(), ApproximationType::OS),
                ],
                ..Default::default()
            },
            ..Default::default()
        };

        assert_eq!(
            settings.approximation_scheme_for(&exact_identifier, 0, false),
            ApproximationType::OS
        );
    }

    #[test]
    fn renormalization_prescription_matches_wildcard_internal_rule() {
        let candidate_identifier = CTIdentifier::new(pdg_set([1]), Some(pdg_set([1, 22])));
        let settings = UVgenerationSettings {
            renormalization_prescription: RenormalizationPrescriptionSettings {
                overrides: vec![CTRenormalizationRule::new(
                    CTIdentifier::new(pdg_set([1]), None),
                    ApproximationType::OS,
                )],
                ..Default::default()
            },
            ..Default::default()
        };

        assert_eq!(
            settings.approximation_scheme_for(&candidate_identifier, 0, false),
            ApproximationType::OS
        );
    }

    #[test]
    fn renormalization_prescription_can_select_unsubtracted() {
        let candidate_identifier = CTIdentifier::new(pdg_set([1]), Some(pdg_set([1, 22])));
        let settings = UVgenerationSettings {
            renormalization_prescription: RenormalizationPrescriptionSettings {
                overrides: vec![CTRenormalizationRule::new(
                    CTIdentifier::new(pdg_set([1]), None),
                    ApproximationType::Unsubtracted,
                )],
                ..Default::default()
            },
            ..Default::default()
        };

        assert_eq!(
            settings.approximation_scheme_for(&candidate_identifier, 0, false),
            ApproximationType::Unsubtracted
        );
    }

    #[test]
    fn renormalization_prescription_defaults_to_msbar() {
        let settings = UVgenerationSettings::default();

        assert_eq!(
            settings.approximation_scheme_for(
                &CTIdentifier::new(pdg_set([1]), Some(pdg_set([1, 22]))),
                1,
                false
            ),
            ApproximationType::MUV
        );
    }

    #[test]
    fn renormalization_prescription_accepts_blanket_pole_part() {
        let settings: RenormalizationPrescriptionSettings = toml::from_str(
            r#"
log_divergent = "PolePart"
massive_power_divergent = "PolePart"
massless_power_divergent = "PolePart"
"#,
        )
        .unwrap();

        assert_eq!(settings.log_divergent, ApproximationType::PolePart);
        assert_eq!(
            settings.massive_power_divergent,
            ApproximationType::PolePart
        );
        assert_eq!(
            settings.massless_power_divergent,
            ApproximationType::PolePart
        );
    }

    #[test]
    fn renormalization_prescription_uses_log_divergent_bucket() {
        let settings = UVgenerationSettings {
            renormalization_prescription: RenormalizationPrescriptionSettings {
                log_divergent: ApproximationType::OS,
                massive_power_divergent: ApproximationType::IR,
                massless_power_divergent: ApproximationType::Unsubtracted,
                ..Default::default()
            },
            ..Default::default()
        };

        assert_eq!(
            settings.approximation_scheme_for(
                &CTIdentifier::new(pdg_set([1]), Some(pdg_set([1, 22]))),
                0,
                false
            ),
            ApproximationType::OS
        );
    }

    #[test]
    fn renormalization_prescription_uses_massive_power_divergent_bucket() {
        let settings = UVgenerationSettings {
            renormalization_prescription: RenormalizationPrescriptionSettings {
                massive_power_divergent: ApproximationType::OS,
                massless_power_divergent: ApproximationType::IR,
                ..Default::default()
            },
            ..Default::default()
        };

        assert_eq!(
            settings.approximation_scheme_for(
                &CTIdentifier::new(pdg_set([1]), Some(pdg_set([1, 22]))),
                1,
                true
            ),
            ApproximationType::OS
        );
    }

    #[test]
    fn renormalization_prescription_uses_massless_power_divergent_bucket() {
        let settings = UVgenerationSettings {
            renormalization_prescription: RenormalizationPrescriptionSettings {
                massive_power_divergent: ApproximationType::OS,
                massless_power_divergent: ApproximationType::IR,
                ..Default::default()
            },
            ..Default::default()
        };

        assert_eq!(
            settings.approximation_scheme_for(
                &CTIdentifier::new(pdg_set([1]), Some(pdg_set([1, 22]))),
                1,
                false
            ),
            ApproximationType::IR
        );
    }

    #[test]
    fn renormalization_prescription_rejects_duplicate_overrides() {
        let toml = r#"
[[overrides]]
prescription = "OS"

[overrides.ct_identifier]
external_pdg_set = [1]

[[overrides]]
prescription = "IR"

[overrides.ct_identifier]
external_pdg_set = [1]
"#;

        let err = toml::from_str::<RenormalizationPrescriptionSettings>(toml).unwrap_err();
        assert!(
            err.to_string()
                .contains("duplicate CTIdentifier in renormalization_prescription.overrides"),
            "{err}"
        );
    }

    #[test]
    fn orchestrator_defaults_to_hedge_poset_and_accepts_explicit_modes() {
        assert_eq!(UVOrchestrator::default(), UVOrchestrator::HedgePoset);
        assert_eq!(
            UVgenerationSettings::default().orchestrator,
            UVOrchestrator::HedgePoset
        );
        assert_eq!(
            toml::from_str::<UVgenerationSettings>("")
                .unwrap()
                .orchestrator,
            UVOrchestrator::HedgePoset
        );

        let legacy = UVgenerationSettings {
            orchestrator: UVOrchestrator::LegacyDagForest,
            ..Default::default()
        };
        assert_eq!(legacy.orchestrator, UVOrchestrator::LegacyDagForest);
        let legacy_toml = toml::to_string(&legacy).unwrap();
        assert!(legacy_toml.contains("orchestrator = \"legacy_dag_forest\""));
        assert_eq!(
            toml::from_str::<UVgenerationSettings>(&legacy_toml).unwrap(),
            legacy
        );

        let compare = UVgenerationSettings {
            orchestrator: UVOrchestrator::Compare,
            ..Default::default()
        };
        assert_eq!(compare.orchestrator, UVOrchestrator::Compare);
    }
}
