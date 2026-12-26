use std::{
    collections::BTreeSet,
    fmt::{Display, Formatter},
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
use crate::uv::lorentz::UvLorentzScheme;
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
    /// The pole part and the four-dimensionally projected constant of a
    /// forest element that contains the source vertex (the direct method's coloured element, `-K - PiBar P [.]_0`; the top of a
    /// ghost-number-one graph is read, not subtracted). Written by the engine
    /// only (`classify_spinney_in` under `UvLorentzScheme::BmhvDirect`); a
    /// consumer that does not know it refuses it. Appended last: the encodings
    /// of the variants above are unchanged.
    #[serde(rename = "ColouredPolePart", alias = "coloured_pole_part")]
    ColouredPolePart,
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
            ApproximationType::ColouredPolePart => write!(f, "ColouredPolePart"),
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
    /// Optional vertex roles (the model's role names, e.g. breaking): a rule with roles matches a proper subgraph that contains a vertex of one of these roles; omitting them adds no role condition.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub vertex_roles: Option<BTreeSet<String>>,
}

/// The `Debug` text omits `vertex_roles` when it is `None`, so that it equals
/// the derived text of the fields that existed before it (R\* keys a store on
/// the `Debug` text of the UV settings).
impl std::fmt::Debug for CTIdentifier {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        let mut debug = f.debug_struct("CTIdentifier");
        debug
            .field("external_pdg_set", &self.external_pdg_set)
            .field("internal_pdg_set", &self.internal_pdg_set);
        if let Some(roles) = &self.vertex_roles {
            debug.field("vertex_roles", roles);
        }
        debug.finish()
    }
}

impl CTIdentifier {
    pub fn new(
        external_pdg_set: BTreeSet<isize>,
        internal_pdg_set: Option<BTreeSet<isize>>,
    ) -> Self {
        Self {
            external_pdg_set,
            internal_pdg_set,
            vertex_roles: None,
        }
    }

    /// A role rule: matches a proper subgraph that contains a vertex of one of
    /// `roles` (the model's role names), with no particle-content condition.
    ///
    /// ```
    /// use gammalooprs::uv::{ApproximationType, CTRenormalizationRule, settings::CTIdentifier};
    ///
    /// // Bookkeeping A of the BMHV scheme: subgraphs with a breaking insertion are not subtracted.
    /// let rule = CTRenormalizationRule::new(
    ///     CTIdentifier::with_vertex_roles(["breaking"]),
    ///     ApproximationType::Unsubtracted,
    /// );
    /// assert!(rule.ct_identifier.vertex_roles.as_ref().unwrap().contains("breaking"));
    /// ```
    pub fn with_vertex_roles<'a>(roles: impl IntoIterator<Item = &'a str>) -> Self {
        Self {
            vertex_roles: Some(roles.into_iter().map(str::to_owned).collect()),
            ..Self::default()
        }
    }

    /// Equality of the particle-content fields (the roles of `candidate` are
    /// those of a support, not of a rule).
    fn matches_exactly(&self, candidate: &Self) -> bool {
        self.external_pdg_set == candidate.external_pdg_set
            && self.internal_pdg_set == candidate.internal_pdg_set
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
        self.approximation_scheme_for_support(
            ct_identifier,
            &BTreeSet::new(),
            false,
            dod,
            has_massive_externals,
        )
    }

    /// [`Self::approximation_scheme_for`] of a support whose vertices have the
    /// roles `support_roles`. In this order: (1) for a proper subgraph only,
    /// the first rule with `vertex_roles` that meet `support_roles` (and whose
    /// particle-content fields, where given, match); (2) a rule without roles
    /// equal to `ct_identifier`; (3) a rule without roles and without an
    /// internal set whose external set matches; (4) the divergence classes.
    /// Without a role rule this is [`Self::approximation_scheme_for`].
    ///
    /// ```
    /// use std::collections::BTreeSet;
    /// use gammalooprs::uv::{
    ///     ApproximationType, CTRenormalizationRule, RenormalizationPrescriptionSettings,
    ///     settings::CTIdentifier,
    /// };
    ///
    /// let settings = RenormalizationPrescriptionSettings {
    ///     overrides: vec![CTRenormalizationRule::new(
    ///         CTIdentifier::with_vertex_roles(["breaking"]),
    ///         ApproximationType::Unsubtracted,
    ///     )],
    ///     ..Default::default()
    /// };
    /// let support = CTIdentifier::new(BTreeSet::from([1]), Some(BTreeSet::from([2])));
    /// let roles = BTreeSet::from(["breaking".to_string()]);
    /// // A proper subgraph with a breaking vertex is not subtracted; the whole graph is.
    /// assert_eq!(
    ///     settings.approximation_scheme_for_support(&support, &roles, true, 0, false),
    ///     ApproximationType::Unsubtracted
    /// );
    /// assert_eq!(
    ///     settings.approximation_scheme_for_support(&support, &roles, false, 0, false),
    ///     ApproximationType::MUV
    /// );
    /// ```
    pub fn approximation_scheme_for_support(
        &self,
        ct_identifier: &CTIdentifier,
        support_roles: &BTreeSet<String>,
        proper: bool,
        dod: i32,
        has_massive_externals: bool,
    ) -> ApproximationType {
        if proper
            && let Some(rule) = self.overrides.iter().find(|rule| {
                let rule_id = &rule.ct_identifier;
                rule_id
                    .vertex_roles
                    .as_ref()
                    .is_some_and(|roles| !roles.is_disjoint(support_roles))
                    && (rule_id.external_pdg_set.is_empty()
                        || rule_id.external_pdg_set == ct_identifier.external_pdg_set)
                    && rule_id.internal_pdg_set.as_ref().is_none_or(|internal| {
                        ct_identifier.internal_pdg_set.as_ref() == Some(internal)
                    })
            })
        {
            return rule.prescription;
        }

        let without_roles = || {
            self.overrides
                .iter()
                .filter(|rule| rule.ct_identifier.vertex_roles.is_none())
        };
        if let Some(rule) =
            without_roles().find(|rule| rule.ct_identifier.matches_exactly(ct_identifier))
        {
            return rule.prescription;
        }

        if let Some(rule) = without_roles().find(|rule| {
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
            rustred_p_sweep: Default::default(),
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

// `Debug` is written by hand below: its text is a cache key.
#[derive(Clone, Serialize, Deserialize, Encode, Decode, PartialEq, JsonSchema)]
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
    /// Lorentz and Dirac scheme of the UV forest: `conventional` (default), `bmhv` or `bmhv_direct`.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub lorentz_scheme: UvLorentzScheme,
    /// Diagnostic of the forest's child counterterms: the Taylor expansion of the root (the whole graph) keeps this many orders beyond its degree (0: the counterterm). With correct children the extra orders have no pole.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub root_extra_taylor_order: u32,
}

/// The derived text of the fields, with `lorentz_scheme` omitted at its
/// default and `root_extra_taylor_order` omitted at zero. The `Debug` text of
/// the settings is a cache key (R\*'s insertion values and the context of
/// its Delta store key on it), so a field added with its default value must
/// leave the text unchanged; a non-default value is named.
///
/// ```
/// use gammalooprs::uv::{BmhvSchemeSettings, UVgenerationSettings, UvLorentzScheme};
///
/// let settings = UVgenerationSettings::default();
/// let text = format!("{settings:?}");
/// assert!(!text.contains("lorentz_scheme") && !text.contains("root_extra_taylor_order"));
/// let diagnostic = UVgenerationSettings {
///     lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
///     root_extra_taylor_order: 2,
///     ..Default::default()
/// };
/// let text = format!("{diagnostic:?}");
/// assert!(text.contains("lorentz_scheme: Bmhv(") && text.contains("root_extra_taylor_order: 2"));
/// ```
impl std::fmt::Debug for UVgenerationSettings {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let Self {
            softct,
            generate_integrated,
            subtract_uv,
            final_integrand,
            add_marker,
            keep_marker,
            inner_products,
            orchestrator,
            renormalization_prescription,
            vakint,
            lorentz_scheme,
            root_extra_taylor_order,
        } = self;
        let mut debug = f.debug_struct("UVgenerationSettings");
        debug
            .field("softct", softct)
            .field("generate_integrated", generate_integrated)
            .field("subtract_uv", subtract_uv)
            .field("final_integrand", final_integrand)
            .field("add_marker", add_marker)
            .field("keep_marker", keep_marker)
            .field("inner_products", inner_products)
            .field("orchestrator", orchestrator)
            .field("renormalization_prescription", renormalization_prescription)
            .field("vakint", vakint);
        if !lorentz_scheme.is_conventional() {
            debug.field("lorentz_scheme", lorentz_scheme);
        }
        if *root_extra_taylor_order != 0 {
            debug.field("root_extra_taylor_order", root_extra_taylor_order);
        }
        debug.finish()
    }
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
            lorentz_scheme: UvLorentzScheme::default(),
            root_extra_taylor_order: 0,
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

    /// The rule on vertex roles of the BMHV scheme: it applies to proper
    /// subgraphs only, before the particle-content rules, and the
    /// particle-content rules ignore it.
    #[test]
    fn renormalization_prescription_role_rule_precedence() {
        let support = CTIdentifier::new(pdg_set([1]), Some(pdg_set([1, 22])));
        let breaking = BTreeSet::from(["breaking".to_string()]);
        let tree = BTreeSet::from(["tree".to_string()]);
        let role_rule = CTRenormalizationRule::new(
            CTIdentifier::with_vertex_roles(["breaking"]),
            ApproximationType::Unsubtracted,
        );
        let pdg_rule = CTRenormalizationRule::new(support.clone(), ApproximationType::OS);
        for overrides in [
            vec![role_rule.clone(), pdg_rule.clone()],
            vec![pdg_rule.clone(), role_rule.clone()],
        ] {
            let settings = RenormalizationPrescriptionSettings {
                overrides,
                ..Default::default()
            };
            // (1) a proper subgraph with a breaking vertex: the role rule, in
            // either list order.
            assert_eq!(
                settings.approximation_scheme_for_support(&support, &breaking, true, 0, false),
                ApproximationType::Unsubtracted
            );
            // The whole graph, or no breaking vertex: the particle-content rule.
            assert_eq!(
                settings.approximation_scheme_for_support(&support, &breaking, false, 0, false),
                ApproximationType::OS
            );
            assert_eq!(
                settings.approximation_scheme_for_support(&support, &tree, true, 0, false),
                ApproximationType::OS
            );
            // Without roles the old entry point sees the particle-content rule.
            assert_eq!(
                settings.approximation_scheme_for(&support, 0, false),
                ApproximationType::OS
            );
        }
        // A role rule with an empty boundary never matches through the
        // particle-content passes.
        let settings = RenormalizationPrescriptionSettings {
            overrides: vec![role_rule.clone()],
            ..Default::default()
        };
        assert_eq!(
            settings.approximation_scheme_for(&CTIdentifier::default(), 0, false),
            ApproximationType::MUV
        );
        // A role rule with particle content matches only that content.
        let narrowed = RenormalizationPrescriptionSettings {
            overrides: vec![CTRenormalizationRule::new(
                CTIdentifier {
                    external_pdg_set: pdg_set([2]),
                    ..CTIdentifier::with_vertex_roles(["breaking"])
                },
                ApproximationType::Unsubtracted,
            )],
            ..Default::default()
        };
        assert_eq!(
            narrowed.approximation_scheme_for_support(&support, &breaking, true, 0, false),
            ApproximationType::MUV
        );
        // Serialisation: the roles are omitted when absent and round-trip.
        assert!(
            !serde_json::to_string(&support)
                .unwrap()
                .contains("vertex_roles")
        );
        let text = serde_json::to_string(&role_rule).unwrap();
        assert_eq!(
            serde_json::from_str::<CTRenormalizationRule>(&text).unwrap(),
            role_rule
        );
    }

    /// The `Debug` text of a `CTIdentifier` and of an override without roles is
    /// the text of the derived implementation of the fields that existed
    /// before the roles (R* keys a store on the `Debug` text of the settings).
    #[test]
    fn ct_identifier_debug_text_is_unchanged_without_roles() {
        mod before {
            use std::collections::BTreeSet;
            #[derive(Debug)]
            #[allow(dead_code)]
            pub struct CTIdentifier {
                pub external_pdg_set: BTreeSet<isize>,
                pub internal_pdg_set: Option<BTreeSet<isize>>,
            }
            #[derive(Debug)]
            #[allow(dead_code)]
            pub struct CTRenormalizationRule {
                pub ct_identifier: CTIdentifier,
                pub prescription: super::ApproximationType,
            }
        }
        for internal in [None, Some(pdg_set([1, 22]))] {
            let identifier = CTIdentifier::new(pdg_set([-1, 1]), internal.clone());
            let old = before::CTIdentifier {
                external_pdg_set: pdg_set([-1, 1]),
                internal_pdg_set: internal.clone(),
            };
            assert_eq!(format!("{identifier:?}"), format!("{old:?}"));
            assert_eq!(format!("{identifier:#?}"), format!("{old:#?}"));
            let rule = CTRenormalizationRule::new(identifier, ApproximationType::PolePart);
            let old_rule = before::CTRenormalizationRule {
                ct_identifier: old,
                prescription: ApproximationType::PolePart,
            };
            assert_eq!(format!("{rule:?}"), format!("{old_rule:?}"));
        }
        let with_roles = CTIdentifier::with_vertex_roles(["breaking"]);
        assert!(format!("{with_roles:?}").contains("vertex_roles"));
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
