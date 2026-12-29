//! Lorentz and Dirac scheme of the UV forest.
//!
//! The kernel sites of the local and the integrated counterterm (`grow` and
//! `t` of the local Taylor step, `Integrated::run`) ask a [`LorentzCtx`],
//! built from [`UVgenerationSettings::lorentz_scheme`], how Lorentz
//! dimensions, the Dirac algebra and the scalar dimension are handled. Its
//! `Conventional` arms are the expressions the forest has always used (one
//! `d`-dimensional Lorentz space, Idenso's default gamma algebra). The power
//! counting of the conventional scheme (`compute_dod`), the counterterm
//! identity (the key of the counterterm cache and of R\*'s Δ store) and R\*
//! itself still map every Lorentz slot to `d` themselves; the cache and R\*
//! refuse a non-conventional scheme, and the BMHV forest counts powers with
//! the scheme's numerator dimensions. A further scheme is one variant of
//! [`UvLorentzScheme`] plus its arms in this module.
//!
//! [`UvLorentzScheme::Bmhv`] (Breitenlohner-Maison-'t Hooft-Veltman, with the
//! evanescent tag) keeps the four-dimensional (barred, `mink(4)`), the
//! `d - 4`-dimensional (hatted, `mink(dh)`) and the full (`mink(d)`) Lorentz
//! slots of the numerator apart through the Taylor step, contracts only
//! metrics and dot products before the vacuum integration, carries every loop
//! momentum into the full space before Vakint (Idenso's
//! [`BmhvSpaces::embed_in_full_space`]), hides every other object with a slot
//! that is not `d` from Vakint behind an alias ([`SpectatorAliases`]), and
//! applies Idenso's BMHV algebra once after the integration, with the hatted
//! dimension of every closed hatted cycle replaced by `-2 eta`.

use std::{
    borrow::Cow,
    collections::{BTreeMap, BTreeSet, HashMap},
};

use bincode_trait_derive::{Decode, Encode};
use idenso::{
    CookMode, CookSettings,
    dirac::{AGS, BMHV, BmhvSpaces, GammaScheme, GammaSimplifySettings},
    tensor::{AlgebraContraction, AlgebraSettings, SymbolicTensor},
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::representation::{BaseRepName, LibraryRep, Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    domains::atom::AtomField,
    id::Replacement,
    poly::series::Series,
};

use feynkit_model::{LineForm, UnknownVertexRole, UnreadNumerator, VertexRole};
use idenso::epsilon::EPSILON_SYMBOL;

use crate::{
    graph::Graph,
    model::{Model, Particle, ParticleIdGammaLoopExt},
    numerator::symbolica_ext::NumeratorAtomExt,
    utils::{GS, W_},
    uv::{
        ApproximationType, UVOrchestrator, UVgenerationSettings,
        approx::integrated::{
            DimensionAtTruncation, Integrated, scalar_dimension_in, series_guarded,
        },
        evaluation::KeyForm,
        rstar::regularity::{has_tensor_structure, normalise_weight},
    },
};

pub(crate) fn early_traces_enabled_raw() -> bool {
    static EARLY_TRACES: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
        crate::uv::approx::parse_bool_env("GAMMALOOP_BMHV_EARLY_TRACES", true)
    });
    *EARLY_TRACES
}

pub(crate) fn early_trace_max_terms_raw() -> usize {
    static MAX_TRACE_TERMS_SINGLE: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| {
        crate::uv::approx::parse_usize_env("GAMMALOOP_EARLY_TRACE_MAX_TERMS", 4)
    });
    *MAX_TRACE_TERMS_SINGLE
}

pub(crate) fn early_trace_max_multi_terms_raw() -> usize {
    static MAX_TRACE_TERMS_MULTI: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| {
        crate::uv::approx::parse_usize_env("GAMMALOOP_EARLY_TRACE_MAX_MULTI_TERMS", 2)
    });
    *MAX_TRACE_TERMS_MULTI
}

pub(crate) fn early_traces_enabled() -> bool {
    crate::uv::approx::log_fast_path_switches_once();
    early_traces_enabled_raw()
}

/// Lorentz and Dirac scheme of the UV forest. `Conventional` is the behaviour
/// of every release so far and the default; it is omitted when settings are
/// serialised, so the serialisation (and every cache key built from it) of
/// existing settings is unchanged.
///
/// ```
/// use gammalooprs::uv::{UVgenerationSettings, lorentz::UvLorentzScheme};
///
/// let settings = UVgenerationSettings::default();
/// assert_eq!(settings.lorentz_scheme, UvLorentzScheme::Conventional {});
/// assert!(!serde_json::to_string(&settings).unwrap().contains("lorentz_scheme"));
///
/// let bmhv: UvLorentzScheme = serde_json::from_str(r#"{"scheme": "bmhv"}"#).unwrap();
/// assert!(matches!(bmhv, UvLorentzScheme::Bmhv(_)));
/// ```
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Encode, Decode, JsonSchema)]
#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
#[serde(tag = "scheme", rename_all = "snake_case", deny_unknown_fields)]
#[schemars(
    description = "Lorentz and Dirac scheme of the UV forest: `conventional` (default), `bmhv` or `bmhv_direct`. `bmhv` and `bmhv_direct` are two methods of subtraction in the BMHV scheme, with the same counterterms.",
    transform = describe_scheme_tag
)]
pub enum UvLorentzScheme {
    /// One `d`-dimensional Lorentz space; gamma5 is not given a scheme.
    // An empty struct variant, not a unit variant: pyo3 does not support unit
    // variants in an enum with a data-carrying variant.
    Conventional {},
    /// BMHV: four-dimensional (barred), `d - 4`-dimensional (hatted) and full
    /// `d`-dimensional slots kept apart, evanescent tag on hatted traces.
    Bmhv(BmhvSchemeSettings),
    /// The direct (coloured-vertex) method in the BMHV scheme: the slots of [`Self::Bmhv`],
    /// no evanescent tag (`dh = -2 eps` everywhere), a forest element that
    /// contains the source vertex subtracted with `-K - PiBar P [.]_0`, and the
    /// projected constant of a ghost-number-one root read beside its open pole.
    /// It gives the same counterterms as [`Self::Bmhv`], in the same normalisation;
    /// the two differ in intermediate quantities and in cost.
    /// Appended last: the JSON, `Debug` text and binary encoding of every
    /// configuration of the variants above are unchanged.
    BmhvDirect(BmhvDirectSettings),
}

/// The sub-option of the direct method: how the ghost-number-one root keeps
/// its product through `eps^0`.
///
/// ```
/// use gammalooprs::uv::lorentz::DirectOption;
///
/// let option: DirectOption = serde_json::from_str(r#""A""#).unwrap();
/// assert_eq!(option, DirectOption::A);
/// assert_eq!(option.label(), "A");
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Encode, Decode, JsonSchema)]
#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
#[schemars(
    description = "Sub-option of the direct method: `A` (the complete product at every ghost-one root, the reference) or `C` (coefficient orders at ghost-one roots)."
)]
pub enum DirectOption {
    /// The complete product at every ghost-number-one root: one more order of
    /// `epsilon` for every pair of the root.
    #[serde(rename = "A")]
    A,
    /// The coefficient orders at ghost-number-one roots: each coefficient's
    /// open pole through `1/eps` and its projected constant at `eps^0`, each
    /// integral requested through the order its coefficient's valuation needs;
    /// a coefficient whose split is not certified keeps the complete product
    /// (counted as a fallback).
    #[serde(rename = "C")]
    C,
}

impl DirectOption {
    /// The option as written in the settings and the records (`A` or `C`).
    pub fn label(self) -> &'static str {
        match self {
            Self::A => "A",
            Self::C => "C",
        }
    }
}

/// Settings of the direct (coloured-vertex) method in the BMHV scheme: the sub-option and
/// the settings of the BMHV scheme's slots, algebra and integration.
///
/// ```
/// use gammalooprs::uv::lorentz::{BmhvDirectSettings, DirectOption, UvLorentzScheme};
///
/// let scheme: UvLorentzScheme =
///     serde_json::from_str(r#"{"scheme": "bmhv_direct", "direct_option": "A"}"#).unwrap();
/// let UvLorentzScheme::BmhvDirect(direct) = &scheme else { unreachable!() };
/// assert_eq!(direct.direct_option, DirectOption::A);
/// assert_eq!(direct.bmhv.open_slot_threshold, 5);
/// // the option is required
/// assert!(serde_json::from_str::<UvLorentzScheme>(r#"{"scheme": "bmhv_direct"}"#).is_err());
/// ```
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Encode, Decode, JsonSchema)]
#[cfg_attr(
    feature = "python_api",
    pyo3::pyclass(from_py_object, get_all, set_all)
)]
#[serde(deny_unknown_fields)]
#[schemars(description = "Settings of the direct (coloured-vertex) method in the BMHV scheme.")]
pub struct BmhvDirectSettings {
    /// `A` (the complete product at every ghost-one root) or `C` (coefficient orders at ghost-one roots).
    pub direct_option: DirectOption,
    /// The settings of the BMHV scheme's slots, algebra and integration (as for `bmhv`).
    #[serde(default)]
    pub bmhv: BmhvSchemeSettings,
    /// The sha256 of the publication manifest a direct run is bound to (the frozen source of the manifest pin is
    /// the run settings file); validated when read, absent when `None` (not written).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub publication_manifest_sha256: Option<Sha256Hex>,
}

/// A sha256 digest as the text `sha256sum` writes: 64 lowercase hexadecimal digits. Any other text is refused when
/// read (`InvalidSha256Hex`).
///
/// ```
/// use gammalooprs::uv::lorentz::Sha256Hex;
///
/// let digest = Sha256Hex::new("0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef").unwrap();
/// assert_eq!(digest.as_str().len(), 64);
/// assert!(Sha256Hex::new("0123456789ABCDEF0123456789ABCDEF0123456789ABCDEF0123456789ABCDEF").is_err());
/// assert!(serde_json::from_str::<Sha256Hex>(r#""abc""#).is_err());
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize, Encode, Decode)]
#[cfg_attr(feature = "python_api", pyo3::pyclass(from_py_object))]
#[serde(try_from = "String", into = "String")]
pub struct Sha256Hex(String);

impl Sha256Hex {
    /// The digest of a text of 64 lowercase hexadecimal digits; refused by name otherwise.
    pub fn new(text: &str) -> Result<Self, String> {
        if text.len() == 64 && text.bytes().all(|byte| matches!(byte, b'0'..=b'9' | b'a'..=b'f')) {
            Ok(Self(text.to_owned()))
        } else {
            Err(format!("InvalidSha256Hex: {text:?} is not a sha256 (64 lowercase hexadecimal digits)"))
        }
    }

    /// The digest's text.
    pub fn as_str(&self) -> &str {
        &self.0
    }
}

impl TryFrom<String> for Sha256Hex {
    type Error = String;

    fn try_from(text: String) -> Result<Self, String> {
        Self::new(&text)
    }
}

impl From<Sha256Hex> for String {
    fn from(digest: Sha256Hex) -> String {
        digest.0
    }
}

impl JsonSchema for Sha256Hex {
    fn schema_name() -> Cow<'static, str> {
        "Sha256Hex".into()
    }

    // inlined: the settings schema changes only in the variant that holds the field
    fn inline_schema() -> bool {
        true
    }

    fn json_schema(_generator: &mut schemars::SchemaGenerator) -> schemars::Schema {
        schemars::json_schema!({
            "description": "A sha256 digest: 64 lowercase hexadecimal digits.",
            "type": "string",
            "pattern": "^[0-9a-f]{64}$"
        })
    }
}

/// Schemars synthesizes the `scheme` tag property of each variant without a
/// description; the settings reference requires one on every setting.
fn describe_scheme_tag(schema: &mut schemars::Schema) {
    let Some(variants) = schema
        .get_mut("oneOf")
        .and_then(|value| value.as_array_mut())
    else {
        return;
    };
    for variant in variants {
        if let Some(tag) = variant
            .pointer_mut("/properties/scheme")
            .and_then(|value| value.as_object_mut())
        {
            tag.insert(
                "description".into(),
                "Selects the Lorentz scheme and its method of subtraction: `conventional` (default), or `bmhv_direct` or `bmhv` for the BMHV scheme.".into(),
            );
        }
    }
}

impl Default for UvLorentzScheme {
    fn default() -> Self {
        Self::Conventional {}
    }
}

impl UvLorentzScheme {
    /// Whether this is the default, conventional scheme.
    ///
    /// ```
    /// use gammalooprs::uv::lorentz::{BmhvSchemeSettings, UvLorentzScheme};
    ///
    /// assert!(UvLorentzScheme::Conventional {}.is_conventional());
    /// assert!(!UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()).is_conventional());
    /// ```
    pub fn is_conventional(&self) -> bool {
        matches!(self, Self::Conventional {})
    }

    /// The scheme's name as written in the settings (`scheme` key).
    pub(crate) fn name(&self) -> &'static str {
        match self {
            Self::Conventional {} => "conventional",
            Self::Bmhv(_) => "bmhv",
            Self::BmhvDirect(_) => "bmhv_direct",
        }
    }

    /// The settings of the BMHV scheme's slots, algebra and integration, of
    /// either BMHV variant (tagged or direct); `None` for the conventional
    /// scheme.
    ///
    /// ```
    /// use gammalooprs::uv::lorentz::{BmhvSchemeSettings, UvLorentzScheme};
    ///
    /// assert!(UvLorentzScheme::Conventional {}.bmhv_settings().is_none());
    /// assert!(UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()).bmhv_settings().is_some());
    /// ```
    pub fn bmhv_settings(&self) -> Option<&BmhvSchemeSettings> {
        match self {
            Self::Conventional {} => None,
            Self::Bmhv(bmhv) => Some(bmhv),
            Self::BmhvDirect(direct) => Some(&direct.bmhv),
        }
    }

    /// [`Self::bmhv_settings`], mutable.
    pub fn bmhv_settings_mut(&mut self) -> Option<&mut BmhvSchemeSettings> {
        match self {
            Self::Conventional {} => None,
            Self::Bmhv(bmhv) => Some(bmhv),
            Self::BmhvDirect(direct) => Some(&mut direct.bmhv),
        }
    }

    /// The sub-option of the direct method; `None` for every other setting.
    pub fn direct_option(&self) -> Option<DirectOption> {
        match self {
            Self::BmhvDirect(direct) => Some(direct.direct_option),
            _ => None,
        }
    }

    /// The graph's overall factor as the root of the forest multiplies it
    /// (after the pole part is taken). Conventional: as stored. BMHV: with
    /// every bookkeeping head of the graph generator replaced by its value
    /// (the symmetry factor `AutG(n)`, the chain signs and the Wick sign
    /// `GrassmannSign(±1)`; FeynKit's own evaluator), so that the keys hold
    /// the number the admission checked and no generator head.
    pub(crate) fn root_overall_factor<'a>(&self, stored: &'a Atom) -> Cow<'a, Atom> {
        match self {
            Self::Conventional {} => Cow::Borrowed(stored),
            Self::Bmhv(_) | Self::BmhvDirect(_) => Cow::Owned(generator_heads_evaluated(stored)),
        }
    }
}

/// `factor` with the graph generator's bookkeeping heads evaluated by
/// FeynKit's [`evaluate_overall_factor`](feynkit_graph::expressions::evaluate_overall_factor),
/// which knows every head the generator writes (GammaLoop's
/// [`crate::graph::global::evaluate_overall_factor`] does not know the Wick
/// sign `GrassmannSign` yet).
fn generator_heads_evaluated(factor: &Atom) -> Atom {
    feynkit_graph::expressions::evaluate_overall_factor(factor.as_view()).expand()
}

/// Keys `(r, k)` that are already in the key form of the records (a group's
/// summed keys, the difference of two records' keys) in the key writer's normal
/// form, by THE key writer itself ([`LorentzCtx::canonical_keys`]: the scheme's
/// canonical form, the building blocks, the colour basis, the Levi-Civita
/// tensor, the numeric group invariants), zero keys dropped; conventional,
/// unchanged. The writer is a fixed point on what it writes, so a written key
/// comes back as written; the scheme's canonical form alone is not (it writes a
/// Levi-Civita slot contracted with a momentum back with a summed label, and
/// colour factors in Idenso's form).
pub fn canonical_keys_of(
    settings: &UVgenerationSettings,
    model: &Model,
    keys: &BTreeMap<(u32, u32), Atom>,
) -> eyre::Result<BTreeMap<(u32, u32), Atom>> {
    LorentzCtx::new(settings, model)?.canonical_keys(keys)
}

/// Settings of the BMHV scheme.
///
/// ```
/// use gammalooprs::uv::lorentz::BmhvSchemeSettings;
///
/// let settings = BmhvSchemeSettings::default();
/// assert_eq!(settings.max_split_gammas, 12);
/// assert!(settings.symbols.is_none());
/// assert!(settings.insertion_roles.contains("breaking"));
/// assert!(!settings.loop_momentum_rule);
/// assert!(settings.separate_term_calls_above_bytes.is_none());
/// assert!(!settings.alias_loop_coefficients);
/// assert_eq!(settings.open_slot_threshold, 5);
/// assert!(!settings.barred_line_indices);
/// ```
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Encode, Decode, JsonSchema)]
#[cfg_attr(
    feature = "python_api",
    pyo3::pyclass(from_py_object, get_all, set_all)
)]
#[serde(default, deny_unknown_fields)]
#[schemars(description = "Settings of the BMHV scheme.")]
pub struct BmhvSchemeSettings {
    /// Refuse a term that splits more full-dimensional gamma matrices than this.
    pub max_split_gammas: usize,
    /// Explicit symbol names; `None`: the symbols of the model's `regularization` block. Refused under the direct method (`bmhv_direct`), which reads the model's block only.
    pub symbols: Option<BmhvSymbols>,
    /// Vertex roles (serde names of the model's vertex roles) of insertion vertices, which carry ghost number one.
    pub insertion_roles: BTreeSet<String>,
    /// Give the forest the cheapest loop-momentum basis of the graph by the rule of `uv::bmhv_routing` (the values do not depend on it); `false`: the graph's own basis.
    #[serde(skip_serializing_if = "is_false")]
    pub loop_momentum_rule: bool,
    /// Evaluate the vacuum integrals of a forest node one Vakint term at a time and add the values (the value is linear in the terms; the peak memory of a heavy node falls): `None` one call for all terms; `Some(n)` separate calls when the node has two terms or more and their numerators after tensor reduction take at least `n` bytes together (`Some(0)`: always).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub separate_term_calls_above_bytes: Option<usize>,
    /// Hand the vacuum integration each loop-scalar monomial of a term's numerator with ONE opaque alias for its loop-free coefficient, and put the coefficients back afterwards (truncated in epsilon as the integration truncated); `false`: the numerators as written.
    #[serde(skip_serializing_if = "is_false")]
    pub alias_loop_coefficients: bool,
    /// The open-slot path of the node's Dirac algebra: a prefactor with at most this many open slots takes its algebra once with its slots open and is contracted by index bookkeeping; one with more is contracted first and then goes through the scheme's algebra (the present path). `0`: every prefactor is contracted first (no open-slot path). The two paths give identical records; the choice is one of cost.
    pub open_slot_threshold: usize,
    /// The space of the TRUE external momenta and of the open Lorentz indices of the external legs: `d_dimensional` (default; not written), or `four_dimensional` (their hatted parts zero from the Feynman rules on; the keys are `P_ext` of the full keys; only for the ghost-number-one classes of an order whose hatted external dependence nothing reads; the records name the space). See [`crate::uv::external_space`].
    #[serde(skip_serializing_if = "crate::uv::external_space::ExternalSpace::is_default")]
    pub external_space: crate::uv::external_space::ExternalSpace,
    /// Admit a graph with an index of a line or of an external leg in dimension 4 (`mink(4, hedge(n))`): the line or the leg is read as barred, only its four-dimensional part is kept; `false`: such a graph is refused by name. The check is on an index: a momentum written as a compact scalar product in four dimensions (`dot(Q(n, mink(4)), Q(n, mink(4)))`) is not seen. The records of such a run name the switch, and `gammaloop-contract-networks` does not take them.
    #[serde(skip_serializing_if = "is_false")]
    pub barred_line_indices: bool,
}

fn is_false(value: &bool) -> bool {
    !*value
}

impl Default for BmhvSchemeSettings {
    fn default() -> Self {
        Self {
            max_split_gammas: 12,
            symbols: None,
            insertion_roles: BTreeSet::from(["breaking".to_string()]),
            loop_momentum_rule: false,
            separate_term_calls_above_bytes: None,
            alias_loop_coefficients: false,
            open_slot_threshold: 5,
            external_space: crate::uv::external_space::ExternalSpace::DDimensional,
            barred_line_indices: false,
        }
    }
}

/// Symbol names of the BMHV scheme, for graphs whose model has no
/// `regularization` block.
///
/// ```
/// use gammalooprs::uv::lorentz::BmhvSymbols;
///
/// let symbols: BmhvSymbols = serde_json::from_str(
///     r#"{"epsilon": "eps", "dimension": "d", "hat_dimension": "dh", "evanescent_tag": "eta"}"#,
/// )
/// .unwrap();
/// assert_eq!(symbols.hat_dimension, "dh");
/// ```
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Encode, Decode, JsonSchema)]
#[cfg_attr(
    feature = "python_api",
    pyo3::pyclass(from_py_object, get_all, set_all)
)]
#[serde(deny_unknown_fields)]
#[schemars(
    description = "Symbol names of the BMHV scheme, for graphs whose model has no `regularization` block."
)]
pub struct BmhvSymbols {
    /// The dimensional regulator, `d = 4 - 2 epsilon`.
    pub epsilon: String,
    /// The full Lorentz dimension `d`.
    pub dimension: String,
    /// The hatted dimension `d - 4`.
    pub hat_dimension: String,
    /// The evanescent tag `eta` (`dh = -2 eta` on closed hatted cycles); the key
    /// index `r` counts its total power in a term.
    pub evanescent_tag: String,
}

/// A refusal of the Lorentz-scheme layer, named so that callers and tests can
/// tell the reasons apart (downcast an `eyre::Report` to this type).
///
/// ```
/// use gammalooprs::uv::lorentz::LorentzError;
///
/// let error = LorentzError::UnsupportedOrchestrator("compare".into());
/// assert!(error.to_string().contains("compare"));
/// ```
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum LorentzError {
    /// A part of the scheme that is not implemented yet.
    #[error("the {0} of the UV forest's Lorentz scheme is not implemented yet")]
    NotImplemented(&'static str),
    /// An orchestrator or an entry point that the scheme does not support.
    #[error(
        "the UV forest under a non-conventional Lorentz scheme supports only the hedge-poset renormalization part; refused: {0}"
    )]
    UnsupportedOrchestrator(String),
    /// R\* works in one Lorentz space only.
    #[error("R* supports only the conventional Lorentz scheme of the UV forest")]
    RstarNeedsConventional,
    /// The counterterm cache identifies every Lorentz slot with `d`.
    #[error("the UV counterterm cache supports only the conventional Lorentz scheme")]
    CacheNeedsConventional,
    /// The counterterm cache stores complete counterterms; a non-zero
    /// `root_extra_taylor_order` (the diagnostic of the child checks) would
    /// store a child expanded as a root.
    #[error(
        "the UV counterterm cache needs root_extra_taylor_order = 0 (it is a diagnostic of the forest); found {0}"
    )]
    CacheNeedsRootTaylorOrderZero(u32),
    /// The BMHV scheme needs the symbols of the model's `regularization`
    /// block (or [`BmhvSchemeSettings::symbols`]); the text names what is
    /// missing.
    #[error("the BMHV scheme needs the model's regularization symbols: {0}")]
    MissingRegularization(String),
    /// A name in [`BmhvSchemeSettings::insertion_roles`] that no vertex role has.
    /// Vertices of the role that was meant would be taken for ordinary ones.
    #[error("insertion_roles: {0}")]
    UnknownInsertionRole(#[from] UnknownVertexRole),
    /// A loop momentum with a Minkowski slot that is not the full dimension
    /// reached the vacuum integration (Vakint would treat it as the full
    /// momentum).
    #[error(
        "a loop momentum outside the full dimension reached the vacuum integration: {momentum}"
    )]
    ForeignLoopMomentum {
        /// The offending factor.
        momentum: String,
    },
    /// A failure of Idenso's BMHV operations.
    #[error("BMHV algebra: {0}")]
    Bmhv(String),
    /// A Vakint evaluation method other than RustRed with symbolic masters
    /// (the BMHV scheme needs exact values).
    #[error("the BMHV scheme needs exact vacuum integrals (rustred only); refused methods: {0}")]
    InexactVakintMethod(String),
    /// A prescription other than the pole part (or `unsubtracted` of a role
    /// rule).
    #[error("the BMHV scheme needs the pole-part prescription; refused: {support}")]
    NotPolePart {
        /// The prescription and where it is set.
        support: String,
    },
    /// A vertex whose coupling has a power of the regulator: the pole part
    /// does not commute with its substitution after the forest.
    #[error(
        "vertex {vertex}: coupling {coupling} has a power of epsilon; insert it as a symbol without epsilon"
    )]
    CouplingWithEpsilon {
        /// The vertex rule.
        vertex: String,
        /// The coupling.
        coupling: String,
    },
    /// A coupling of a graph's numerator whose expression in the model's
    /// input parameters (internal parameters expanded) holds the evanescent
    /// tag, the hatted dimension, the full dimension or the regulator
    /// (`LorentzCtx::symbols_refused_in_couplings`): written into the
    /// numerator, its tag would be counted in the key index `r` (closed
    /// hatted cycles) as if the forest had made it, and a dimension or the
    /// regulator hidden in an internal parameter would escape the admission's
    /// literal check. Refused until the treatment of such couplings (the
    /// remainders `E*`, `hatDelta*` of the next order) is defined, whatever
    /// `--symbolic-couplings` says.
    #[error(
        "graph {graph}: coupling {coupling} holds the forest's symbol '{symbol}' once written in the input parameters (expression {expression}); a coupling with the evanescent tag, a dimension or the regulator is refused inside the BMHV forest until its treatment is defined"
    )]
    CouplingWithForestSymbol {
        /// The graph.
        graph: String,
        /// The coupling.
        coupling: String,
        /// The symbol (the tag or the hatted dimension).
        symbol: String,
        /// The coupling's expression.
        expression: String,
    },
    /// A key value (the coefficient of `eta^r eps^-k`) that holds a symbol
    /// which belongs to the key's index or to the Feynman rules, never to a
    /// value: the regulator, a symbol named like the evanescent tag, or a
    /// coupling of the model (under BMHV every coupling is written in the
    /// model's input parameters before the forest). Checked wherever the
    /// forest reads keys off a value (`laurent_keys` sites).
    #[error("{site}: the key (r {r}, k {k}) holds {what} '{symbol}'")]
    KeyValueSymbol {
        /// Where the keys were read off.
        site: &'static str,
        /// The key's power of the tag.
        r: u32,
        /// The key's pole order.
        k: u32,
        /// What the symbol is.
        what: &'static str,
        /// The symbol.
        symbol: String,
    },
    /// A key or element value in the scheme's canonical form that holds a
    /// function head outside the vocabulary of key values (the Lorentz-Dirac
    /// heads of the exact reduction and the written building blocks, `log`, the
    /// heads of the model's couplings in its input parameters, Idenso's colour
    /// heads when the model has a colour group, and `UFO::lab(<integer>,
    /// <integer>)`), or a label of another form
    /// (`multiplet_guard::HeadVocabulary`).
    #[error("{site}: the key (r {r}, k {k}) holds {why}: '{head}'")]
    KeyValueHead {
        /// Where the keys were written.
        site: &'static str,
        /// The key's power of the tag.
        r: u32,
        /// The key's pole order.
        k: u32,
        /// The head (or the whole label of another form).
        head: String,
        /// Why it is refused.
        why: &'static str,
    },
    /// A counterterm or insertion vertex whose numerator holds a scalar `d`,
    /// `dh` or `epsilon`.
    #[error(
        "vertex {vertex} of a counterterm or insertion role holds a scalar dimension or epsilon"
    )]
    DimensionInInsertion {
        /// The vertex rule.
        vertex: String,
    },
    /// More than one vertex of an insertion role in one graph.
    #[error("a graph holds {count} vertices of an insertion role; at most one is admitted")]
    SeveralInsertions {
        /// The number of insertion vertices.
        count: usize,
    },
    /// The colour step of the key writer: the model's colour group, a
    /// colour factor with too many open slots, or a group invariant that is
    /// not a number of the group ([`crate::uv::blocks::ColourError`]).
    #[error("colour: {0}")]
    Colour(crate::uv::blocks::ColourError),
    /// A projector, numerator prefactor or overall factor that is not an exact
    /// scalar free of `d`, `dh`, `epsilon` and of every tensor (they act
    /// after the pole part is taken).
    #[error("the graph's {weight} must be an exact scalar without dimension or tensor ({class})")]
    DimensionInPrefactor {
        /// `projector`, `numerator_prefactor` or `overall_factor`.
        weight: String,
        /// The refusal class.
        class: String,
    },
    /// A Minkowski slot whose dimension is neither the full dimension, `4`
    /// nor the hatted dimension of the scheme.
    #[error(
        "a Lorentz slot of dimension {found}: the BMHV scheme knows the full dimension, 4 and the hatted dimension only"
    )]
    ForeignDimension {
        /// The dimension found.
        found: String,
    },
    /// An index of a line or of an external leg of the graph in dimension 4
    /// without [`BmhvSchemeSettings::barred_line_indices`]: the line or the leg
    /// would be read as barred.
    #[error(
        "{site}: the index {slot} of a line or of an external leg of the graph stands in dimension 4, which reads the line or the leg as barred; write it in the full dimension (a barred vertex embeds it with PiBar), or, if this is meant, set barred_line_indices = true in the settings of the BMHV scheme (for bmhv_direct in its nested table bmhv)"
    )]
    BarredLineIndex {
        /// `vertex NAME` or `edge ID`.
        site: String,
        /// The slot.
        slot: String,
    },
    /// The numerator of a vertex or an edge has a Lorentz or a spinor object, or a slot of another space, in the data of a
    /// scalar, `F(PiHat(a, a))`, or one of the first two in a denominator. The algebra of the scheme takes such data for a
    /// label, and its projection cancels no fraction.
    #[error(
        "{site}: a tensor, a vector or a scalar product stands in {place}, where the BMHV scheme does not read it: {part}"
    )]
    UnreadTensor {
        /// `vertex NAME` or `edge ID`.
        site: String,
        /// `the data of a scalar` or `a denominator, or a power that is no natural number`.
        place: &'static str,
        /// The scalar or the power.
        part: String,
    },
    /// An inner line whose particle has another propagator in the model file than the mass of the particle asks for. The
    /// file is read for this check only and does not set the line: a line gets `P^2 - M^2` with the mass of its particle,
    /// or with the one that the graph gives the line, which this check does not look at.
    #[error(
        "{site}: the model file has {found} for the particle {particle}, whose own mass asks for the denominator {required}, alone or with the width term 1𝑖*M*Gamma; a mass that the graph gives the line does not change this, and a propagator of another form is not supported"
    )]
    UnsupportedPropagator {
        /// `edge ID`.
        site: String,
        /// The particle of the line.
        particle: String,
        /// What the file has: the denominator of an entry with its name, or no propagator.
        found: String,
        /// The denominator that belongs to the mass of the particle.
        required: String,
    },
    /// An inner line whose propagator in the model file has a form in its numerator that is not calculated with:
    /// `Mass(id)` or `Width(id)`, for which nothing puts in the parameter, or a momentum that names a line or its end.
    #[error(
        "{site}: the propagator {propagator} of the particle {particle} has {part} in its numerator {numerator}, which is not supported there; write the mass and the width by the names of their parameters and the momentum of the line as P(mu) or PSlash(i,j)"
    )]
    UnreadPropagatorNumerator {
        /// `edge ID`.
        site: String,
        /// The particle of the line.
        particle: String,
        /// The part, for example `Mass(id)`.
        part: String,
        /// The numerator of the entry.
        numerator: String,
        /// The name of the entry.
        propagator: String,
    },
    /// An index of a written key has one of the names that the program gives to the summed indices of a term, `d_` and a
    /// number (`AbstractIndex::Dummy`), and is not summed. The program numbers them anew in every key. An index `d_5` of
    /// a graph file is another name, which only looks the same in print.
    #[error(
        "the open index {index} has the name that the program gives to a summed index; give it another name: {term}"
    )]
    OpenIndexNamedAsSummed {
        /// The name.
        index: String,
        /// The term, truncated.
        term: String,
    },
    /// A Levi-Civita tensor with a slot outside `mink(4)`.
    #[error("a Levi-Civita tensor with a slot outside mink(4): {slot}")]
    ForeignEpsilon {
        /// The slot.
        slot: String,
    },
    /// A coefficient of the counterterm that is not a polynomial in the
    /// evanescent tag.
    #[error("not a polynomial in the evanescent tag: {term}")]
    NotPolynomialInTag {
        /// The coefficient.
        term: String,
    },
    /// A distinct Dirac structure of the integrated value (one monomial of
    /// tensor objects, as the BMHV algebra receives it) whose Dirac words the
    /// algebra would split into barred and hatted parts with more full gamma
    /// matrices than [`BmhvSchemeSettings::max_split_gammas`] (the split of
    /// `n` full gammas costs `2^n` terms).
    #[error(
        "a distinct Dirac structure of the integrated value has {units} full gamma matrices to split into barred and hatted parts, more than max_split_gammas = {limit} (the cost grows like 2^n; raise the limit if that cost is acceptable): {term}"
    )]
    SplitLimit {
        /// The full gamma matrices of the structure (a contracted pair and a
        /// slashed vector count once).
        units: usize,
        /// The limit of the settings.
        limit: usize,
        /// The structure, truncated.
        term: String,
    },
    /// A vertex without a vertex rule (its role, hence its ghost number, is
    /// undefined).
    #[error("vertex {vertex} has no vertex rule; the BMHV scheme needs every vertex's role")]
    VertexWithoutRule {
        /// The vertex.
        vertex: String,
    },
    /// The direct method writes the colour of its forest elements itself: a
    /// configured role rule, `ColouredPolePart` or `Unsubtracted` is refused.
    #[error(
        "the direct method writes its own colour rule; refused prescription setting: {setting}"
    )]
    DirectPrescription {
        /// The setting and where it is set.
        setting: String,
    },
    /// A barred boundary port of a coloured child's projected constant that is
    /// not re-embedded into the parent's full space (`PiBar`) when it is sewn
    /// into the parent.
    #[error(
        "a barred boundary port of a coloured child's projected constant is not re-embedded: {port}"
    )]
    UnembeddedBarredPort {
        /// The port, as text.
        port: String,
    },
    /// A graph whose top is not a forest element (a negative degree, or not
    /// one-particle irreducible) but which holds a divergent proper spinney:
    /// the tagged method's readout would write that spinney's own integrated
    /// pole (a function of the cograph's loop momenta, no cograph factor) as
    /// the graph's keys, which is not the graph's counterterm; the direct
    /// method reads only a full root and refuses the graph.
    #[error(
        "graph {graph}: the top is not a forest element but the proper spinney {child} is \
         divergent; the direct method reads only a full root"
    )]
    ConvergentRootWithDivergentChild {
        /// The graph.
        graph: String,
        /// The divergent proper spinney, as its subgraph label.
        child: String,
    },
    /// A setting that skips the integration or the subtraction of the forest
    /// (`generate_integrated = false`, `subtract_uv = false`): the direct
    /// method's readout would certify a constant that was never computed.
    #[error("the direct method needs the forest integrated and subtracted; refused: {setting}")]
    DirectSkipsForest {
        /// The setting.
        setting: String,
    },
    /// The embedding of a coloured child's projected constant into the parent's
    /// full space is malformed (the sewing check): a `PiHat`, a `PiBar` that
    /// does not join one of the term's open barred ports to a full slot of the
    /// same label once, a barred label that occurs more than twice, or a
    /// non-integer power of an object with a barred slot.
    #[error("the embedding of a coloured child's projected constant is malformed: {reason}")]
    MalformedEmbedding {
        /// What is wrong, as text.
        reason: String,
    },
    /// A numerator of a direct-method graph the direct method does not admit: a
    /// source (insertion) vertex numerator that is not a polynomial in the
    /// regulator with non-negative integer powers (`1/eps`, `log(eps)`, `eps`
    /// inside a function or an exponent), or any vertex or edge numerator
    /// holding the evanescent tag.
    #[error("the direct method's {site}: {why}")]
    DirectNumerator {
        /// The vertex rule or the edge.
        site: String,
        /// What is wrong.
        why: String,
    },
    /// A contraction that the algebra left in a value of the direct method and that hides a factor of `d` or `dh`
    /// ([`crate::uv::open_contractions`]): the poles of such a value are not the ones of the contracted value. In a
    /// written key of either BMHV scheme, a closed sum of metrics and embeddings.
    #[error("{site}: a repeated Lorentz index hides a dimension: {reason}; in {term}")]
    OpenContraction {
        /// Where it was found.
        site: &'static str,
        /// The rule it breaks.
        reason: String,
        /// The tensor monomial, truncated.
        term: String,
    },
    /// A finished node value of the direct method that still holds a label `uvind(..)` once the pipeline's own labels
    /// are renamed (`approx::prefactor::finish_labels`): a disjoint component can hold the same one, and the product
    /// of the two values would be summed over it.
    #[error(
        "a finished node value still holds the label {label}, which a sibling can share; in {term}"
    )]
    UnreleasedLabel {
        /// The label.
        label: String,
        /// The term that holds it, truncated.
        term: String,
    },
    /// One name for two summed indices, or a name that cannot be told from another node's ([`crate::uv::index_guards`]).
    #[error("index name ({guard}): graph {graph}, node {node}: {label}; in {term}")]
    IndexName {
        /// The guard that refused.
        guard: &'static str,
        /// The graph.
        graph: String,
        /// The forest node.
        node: String,
        /// The label (of a power that shares its names: the power).
        label: String,
        /// The term, truncated.
        term: String,
    },
    /// An entry that evaluates the direct method without its records path: the
    /// library's `AmplitudeGraph::renormalization_part` skips the couplings'
    /// conversion to the input parameters, the key guard, the evidence and the
    /// C1 checks of the records path, as the CLI's plain output does
    /// (`DirectWithoutRecords`).
    #[error("the direct method is evaluated through the forest's records path only; refused at {entry}")]
    DirectAtLibraryEntry {
        /// The entry.
        entry: &'static str,
    },
    /// A symbol override of the direct method (`symbols` set): the direct
    /// method reads its four symbols from the model's `regularization` block
    /// only. Its text begins with its name.
    #[error(
        "DirectSymbolOverrideRefused: the direct method reads its symbols from the model's regularization block; \
         refused: the symbols override {symbols}"
    )]
    DirectSymbolOverrideRefused {
        /// The override, as written.
        symbols: String,
    },
    /// The direct method with a loop normalisation other than Vakint's `MSbar`
    /// with `additional_normalization = "-1"` ([`admit_direct_normalisation`]).
    #[error(
        "DirectNormalisationRefused: the direct method runs with Vakint's normalization \"MSbar\" and \
         additional_normalization \"-1\" only (exact strings); refused: normalization {normalization:?}, \
         additional_normalization {additional_normalization:?}"
    )]
    DirectNormalisationRefused {
        /// Vakint's `normalization`, as set.
        normalization: String,
        /// Vakint's `additional_normalization`, as set.
        additional_normalization: String,
    },
    /// Vakint has no answer for a scalar integral: neither a value nor a zero
    /// with its reason. The graph has no value, and a second attempt that
    /// happens to succeed would not explain the first.
    #[error("MissingIntegral: {0}")]
    MissingIntegral(String),
}

/// Vakint's `normalization` of every direct run.
pub const DIRECT_NORMALIZATION: &str = "MSbar";

/// Vakint's `additional_normalization` of every direct run.
pub const DIRECT_ADDITIONAL_NORMALIZATION: &str = "-1";

/// The direct method's loop normalisation, checked before anything of a run is
/// created: Vakint's `normalization` must be [`DIRECT_NORMALIZATION`] and its
/// `additional_normalization` [`DIRECT_ADDITIONAL_NORMALIZATION`], exact
/// strings: the normalisation for which a group or class sum weights its
/// members by `(-1)^(order - loops)` (`FMFTandMATAD` gives the same per-loop
/// ratio and other constants). Every other setting passes. Called first by the
/// CLI, before its trace or dump files, and by the public forest entry
/// ([`crate::uv::evaluation::evaluate_forest_with_depth`]).
///
/// # Errors
///
/// [`LorentzError::DirectNormalisationRefused`].
pub fn admit_direct_normalisation(settings: &UVgenerationSettings) -> Result<(), LorentzError> {
    let vakint = &settings.vakint;
    if settings.lorentz_scheme.direct_option().is_none()
        || (vakint.normalization == DIRECT_NORMALIZATION
            && vakint.additional_normalization == DIRECT_ADDITIONAL_NORMALIZATION)
    {
        return Ok(());
    }
    Err(LorentzError::DirectNormalisationRefused {
        normalization: vakint.normalization.clone(),
        additional_normalization: vakint.additional_normalization.clone(),
    })
}

/// The resolved scheme of one forest computation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LorentzKind {
    Conventional,
    Bmhv(BmhvKind),
}

/// The BMHV scheme resolved against the model: the forest's spaces (full
/// dimension GammaLoop's `d`, hatted dimension the model's symbol) and the
/// model's own symbols, identified with GammaLoop's at the boundary.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct BmhvKind {
    /// `BmhvSpaces::new(GS.dim, hat)`.
    spaces: BmhvSpaces,
    /// The model's full dimension; its slots become `mink(GS.dim)`.
    model_full: Symbol,
    /// The model's regulator; identified with `GS.dim_epsilon`.
    model_epsilon: Symbol,
    /// The evanescent tag `eta`: `dh = -2 eta` after the integration.
    tag: Symbol,
    /// [`BmhvSchemeSettings::max_split_gammas`].
    max_split_gammas: usize,
    /// [`BmhvSchemeSettings::separate_term_calls_above_bytes`].
    separate_term_calls_above_bytes: Option<usize>,
    /// [`BmhvSchemeSettings::alias_loop_coefficients`].
    alias_loop_coefficients: bool,
    /// [`BmhvSchemeSettings::open_slot_threshold`].
    open_slot_threshold: usize,
    /// [`BmhvSchemeSettings::external_space`].
    external_space: crate::uv::external_space::ExternalSpace,
    /// The model's colour group (SU(N), N from the model;
    /// [`crate::uv::blocks::ColourGroup::of_model`]); `None` when the model
    /// lowers no gauge group to the colour index space.
    colour: Option<crate::uv::blocks::ColourGroup>,
    /// The direct method's sub-option ([`UvLorentzScheme::BmhvDirect`]):
    /// `None` for the tagged method B\*, whose every path reads `None`.
    direct: Option<DirectOption>,
}

/// The objects that [`LorentzCtx::before_canonicalize`] hid from Vakint behind
/// an alias symbol (every factor with a Minkowski slot that is not the full
/// dimension and holds no loop momentum), restored by
/// [`LorentzCtx::restore_spectators`] on the integrated value. One table per
/// vacuum integration; an alias symbol lives in its own namespace and is
/// never a user symbol. Empty in the conventional scheme.
#[derive(Debug, Clone, Default)]
pub(crate) struct SpectatorAliases {
    aliases: Vec<(Symbol, Atom)>,
}

impl SpectatorAliases {
    /// The alias of `original`, created if new.
    fn alias(&mut self, original: Atom) -> Atom {
        if let Some((alias, _)) = self.aliases.iter().find(|(_, known)| *known == original) {
            return Atom::var(*alias);
        }
        let alias = symbolica::symbol!(format!(
            "gammalooprs_uv_bmhv_spectator::alias{}",
            self.aliases.len()
        ));
        self.aliases.push((alias, original));
        Atom::var(alias)
    }

    /// `value` with every alias replaced by its object.
    fn restore(&self, value: Atom) -> Atom {
        if self.aliases.is_empty() {
            return value;
        }
        let replacements = self
            .aliases
            .iter()
            .map(|(alias, original)| {
                Replacement::new(Atom::var(*alias).to_pattern(), original.to_pattern())
            })
            .collect::<Vec<_>>();
        value.replace_multiple(&replacements)
    }
}

/// The canonical keys and, beside them, the same keys before the numeric
/// step of the colour group ([`LorentzCtx::canonical_keys_with_symbolic_colour`]).
pub(crate) type CanonicalAndSymbolic = (BTreeMap<(u32, u32), Atom>, BTreeMap<(u32, u32), Atom>);

/// [`CanonicalAndSymbolic`] and what the key writer left uncovered per key
/// ([`LorentzCtx::canonical_keys_reporting`]).
pub(crate) type CanonicalReported = (
    BTreeMap<(u32, u32), Atom>,
    BTreeMap<(u32, u32), Atom>,
    Vec<UncoveredKey>,
);

/// What the key writer left uncovered in one key (`LorentzCtx::canonical_keys_reporting`): the colour
/// signatures `colour_in_basis` names (a colour factor kept as written, which the numeric step refuses) and the
/// full Minkowski slots outside the building blocks.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UncoveredKey {
    /// The key `(r, k)`.
    pub key: (u32, u32),
    /// The colour signatures without a basis.
    pub colour: Vec<String>,
    /// The full Minkowski slots outside the building blocks.
    pub minkowski: Vec<String>,
}

/// The Lorentz scheme resolved for one kernel call site (from the settings
/// and the model). Every kernel site of the forest asks it instead of
/// hard-coding the conventional choice.
#[derive(Debug, Clone)]
pub(crate) struct LorentzCtx {
    kind: LorentzKind,
    /// The roles of insertion vertices (ghost number one).
    insertion_roles: BTreeSet<String>,
    /// Whether the node being integrated is the coloured top of a
    /// ghost-number-one graph ([`Self::at_ghost_one_root`]): read only by
    /// option C of the direct method (its coefficient orders).
    ghost_one_root: bool,
    /// Whether the node being integrated is the graph's top (any scheme):
    /// read only by the integral-request census.
    top: bool,
}

/// The idenso algebra of the local Taylor step (contraction to dot products,
/// gamma-matrix and Levi-Civita simplification), conventional scheme.
pub(crate) fn conventional_local_algebra() -> AlgebraSettings {
    AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default()),
        epsilon: true,
        contract: AlgebraContraction::Dots,
        ..Default::default()
    }
}

/// The idenso algebra before and after the vacuum integration, conventional
/// scheme.
pub(crate) fn conventional_integration_algebra() -> AlgebraSettings {
    AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical()),
        epsilon: true,
        ..Default::default()
    }
}

/// The symbol of a name of [`BmhvSymbols`], parsed as the model parses its
/// `regularization` block (namespace `UFO` unless the name has one).
fn settings_symbol(field: &str, name: &str) -> Result<Symbol, LorentzError> {
    let atom = Atom::parse(name, "UFO", Default::default()).map_err(|error| {
        LorentzError::MissingRegularization(format!("symbols.{field} = '{name}': {error}"))
    })?;
    match atom.as_view() {
        AtomView::Var(variable) => Ok(variable.get_symbol()),
        _ => Err(LorentzError::MissingRegularization(format!(
            "symbols.{field} = '{name}' is not a single symbol"
        ))),
    }
}

/// The four symbols of the model's `regularization` block (format 2), in the
/// order `dimension`, `hat_dimension`, `epsilon`, `evanescent_tag`: the ONE
/// resolution the BMHV scheme reads without a symbol override, and the only
/// one of the direct method (whose records state the sha256 of these four
/// names). A model without the block or without one of the three optional
/// declarations is refused by name (`MissingRegularization`).
pub fn regularization_symbols(model: &Model) -> Result<[Symbol; 4], LorentzError> {
    let regularization = model.regularization().ok_or_else(|| {
        LorentzError::MissingRegularization(format!(
            "model '{}' has no regularization block",
            model.name()
        ))
    })?;
    let missing = |field: &str| {
        LorentzError::MissingRegularization(format!(
            "model '{}' declares no '{field}'",
            model.name()
        ))
    };
    Ok([
        regularization
            .dimension
            .ok_or_else(|| missing("dimension"))?,
        regularization
            .hat_dimension
            .ok_or_else(|| missing("hat_dimension"))?,
        regularization.epsilon,
        regularization
            .evanescent_tag
            .ok_or_else(|| missing("evanescent_tag"))?,
    ])
}

impl BmhvKind {
    /// The scheme's symbols from `settings.symbols`, else from the model's
    /// `regularization` block (format 2).
    fn new(
        settings: &BmhvSchemeSettings,
        direct: Option<DirectOption>,
        model: &Model,
    ) -> Result<Self, LorentzError> {
        for role in &settings.insertion_roles {
            role.parse::<VertexRole>()?;
        }
        // The direct method reads its four symbols from the model's
        // `regularization` block only (a configured symbol was carried by the
        // records but not by the class sum's key writer, and one that differs
        // from the model's left the model's own symbol unmapped): an override
        // is refused, and a model without the four declarations is refused
        // below.
        if direct.is_some()
            && let Some(symbols) = &settings.symbols
        {
            return Err(LorentzError::DirectSymbolOverrideRefused {
                symbols: serde_json::to_string(symbols).unwrap_or_else(|_| format!("{symbols:?}")),
            });
        }
        let (model_full, hat, model_epsilon, tag) = match &settings.symbols {
            Some(symbols) => (
                settings_symbol("dimension", &symbols.dimension)?,
                settings_symbol("hat_dimension", &symbols.hat_dimension)?,
                settings_symbol("epsilon", &symbols.epsilon)?,
                settings_symbol("evanescent_tag", &symbols.evanescent_tag)?,
            ),
            None => {
                let [dimension, hat_dimension, epsilon, evanescent_tag] =
                    regularization_symbols(model)?;
                (dimension, hat_dimension, epsilon, evanescent_tag)
            }
        };
        if hat == GS.dim || hat == model_full {
            return Err(LorentzError::MissingRegularization(format!(
                "the hatted dimension {} must differ from the full one",
                hat.get_name()
            )));
        }
        let spaces =
            BmhvSpaces::new(GS.dim, hat).map_err(|error| LorentzError::Bmhv(error.to_string()))?;
        Ok(Self {
            spaces,
            model_full,
            model_epsilon,
            tag,
            max_split_gammas: settings.max_split_gammas,
            separate_term_calls_above_bytes: settings.separate_term_calls_above_bytes,
            alias_loop_coefficients: settings.alias_loop_coefficients,
            open_slot_threshold: settings.open_slot_threshold,
            external_space: settings.external_space,
            colour: crate::uv::blocks::ColourGroup::of_model(model)
                .map_err(LorentzError::Colour)?,
            direct,
        })
    }

    /// The hatted dimension symbol.
    fn hat(&self) -> Symbol {
        self.spaces.hat()
    }

    /// `numerator` with the model's full dimension as GammaLoop's `d` (its
    /// Minkowski slots and its scalar occurrences) and the model's regulator
    /// as GammaLoop's `epsilon`; barred `mink(4)` and hatted `mink(dh)`
    /// slots are kept.
    fn mapped(&self, numerator: Atom) -> Atom {
        let mut mapped = numerator.map_mink_dim_from(self.model_full, GS.dim);
        if self.model_full != GS.dim && mapped.contains_symbol(self.model_full) {
            mapped = mapped
                .replace(Atom::var(self.model_full))
                .with(Atom::var(GS.dim));
        }
        if self.model_epsilon != GS.dim_epsilon && mapped.contains_symbol(self.model_epsilon) {
            mapped = mapped
                .replace(Atom::var(self.model_epsilon))
                .with(Atom::var(GS.dim_epsilon));
        }
        mapped
    }

    /// The idenso algebra of the scheme after the vacuum integration: the
    /// BMHV Dirac algebra (rule alpha) and the barred Levi-Civita pairs.
    fn integrated_algebra(&self) -> AlgebraSettings {
        AlgebraSettings {
            gamma: Some(
                GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(self.spaces)),
            ),
            epsilon: true,
            ..Default::default()
        }
    }

    /// Refuse a term of `value` (each summand at the top level) whose Dirac
    /// words the BMHV algebra has to split, a `gamma5`, a chiral projector or
    /// a barred or hatted gamma beside full ones, with more full gamma
    /// matrices than [`BmhvSchemeSettings::max_split_gammas`] (a contracted
    /// pair and a slashed vector count once). A word of full gammas alone is
    /// not split under rule alpha (it is evaluated in `4 + dh`) and is never
    /// refused. Conservative: every gamma of a summand counts, also when the
    /// summand holds several words.
    ///
    /// [`Self::reduce_after_integration`] calls it on each distinct Dirac
    /// structure (one monomial of tensor objects, [`collect_structures`]),
    /// which is exactly what one call of the algebra receives: the count is
    /// the number of independent splits of that call (at most `2^units`
    /// terms), not a count of dummy labels across the terms of an
    /// unexpanded product.
    fn check_split_cost(&self, value: &Atom) -> Result<(), LorentzError> {
        let summands = match value.as_view() {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            view => vec![view],
        };
        let full = Atom::var(GS.dim);
        for term in summands {
            let mut indices: Vec<Atom> = Vec::new();
            let mut slashes = 0usize;
            let mut chiral = false;
            let mut split_slot = false;
            term.visitor(&mut |node| {
                let AtomView::Fun(function) = node else {
                    return true;
                };
                let symbol = function.get_symbol();
                if [AGS.gamma5, AGS.projp, AGS.projm].contains(&symbol) {
                    chiral = true;
                    return false;
                }
                if symbol != AGS.gamma {
                    return true;
                }
                if let Some((dimension, index)) = function.iter().last().and_then(gamma_slot) {
                    if dimension != full.as_view() {
                        split_slot = true;
                    } else if let Some(index) = index {
                        if !indices.iter().any(|known| known.as_view() == index) {
                            indices.push(index.to_owned());
                        }
                    } else {
                        slashes += 1;
                    }
                }
                false
            });
            let units = indices.len() + slashes;
            if (chiral || split_slot) && units > self.max_split_gammas {
                let text = term.to_canonical_string();
                return Err(LorentzError::SplitLimit {
                    units,
                    limit: self.max_split_gammas,
                    term: if text.chars().count() > 200 {
                        format!("{}...", text.chars().take(200).collect::<String>())
                    } else {
                        text
                    },
                });
            }
        }
        Ok(())
    }

    /// The canonical form of a key (of a value without an object that the
    /// algebra or the labels rewrite, `needs_tensor_algebra`: its
    /// expansion), else the compact vectors of an embedding or a
    /// Levi-Civita tensor in components ([`compact_vectors_in_components`];
    /// the root's momentum replacement can leave `PiBar(a, -P(0, mink(4)))`,
    /// which Spenso does not parse), Idenso's BMHV algebra of the scheme (it
    /// closes the embedding pairs that the root multiplies after the pole
    /// part as far as they close, absorbs embeddings into vectors, metrics,
    /// gamma matrices and the Levi-Civita tensor, and brings Dirac words and
    /// Levi-Civita products to Idenso's canonical form), dot products, then
    /// every monomial with its dummy labels made canonical from its own
    /// structure (scalar products kept as they are). The expansion comes before
    /// the labels: a product of sums would get one labelling per factor, and two
    /// equal monomials of different factors would keep different labels and
    /// never cancel. A label is a dummy only within one representation: a
    /// contraction written across two dimensions without an embedding,
    /// `p(mink(d, x)) p(mink(d, y)) g(mink(4, x), mink(4, y))`, is refused by
    /// name and not identified with `p(mink(4, x))^2` (the forest writes such a
    /// contraction through `PiBar`, so no key holds it).
    #[track_caller]
    fn canonical(&self, value: &Atom) -> eyre::Result<Atom> {
        let _frame = idenso::index_watch::word_powers::frame("canonical");
        crate::uv::index_guards::count_two_spaces("canonical", value.as_view());
        crate::uv::index_guards::opposite_embedding(
            "opposite embedding, canonical",
            &self.spaces,
            value.as_view(),
        )?;
        crate::uv::index_guards::open_in_two_spaces(
            "open in two spaces, canonical",
            value.as_view(),
        )?;
        if !needs_tensor_algebra(value.as_view()) {
            return Ok(value.expand());
        }
        crate::uv::index_guards::no_index_below(
            "index in a denominator, canonical",
            value.as_view(),
        )?;
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let components = compact_vectors_in_components(&crate::uv::index_guards::expand(
            "canonical keys",
            value.as_view(),
        )?)?
        .expand();
        let simplified = SymbolicTensor::infer_indexed(cooking.try_cook(components.as_view())?)?
            .simplify_algebra(&self.integrated_algebra())?
            .to_dots()?;
        let monomials = simplified.expression().expand();
        // `canonize` would write a scalar product `dot(p, q)` (it has no index)
        // with an index, `p(mink(D, x)) q(mink(D, x))`, a square as a power that
        // `to_dots` no longer reads: the products stand behind aliases while the
        // labels are made canonical, numbered in the order of their text so
        // that the form does not depend on the run.
        let mut products = Vec::new();
        monomials.as_view().visitor(&mut |view| {
            if let AtomView::Fun(function) = view
                && function.get_symbol() == SPENSO_TAG.dot
            {
                products.push(view.to_owned());
                return false;
            }
            true
        });
        products.sort_by_cached_key(|product| product.to_canonical_string());
        products.dedup();
        let alias = |index: usize| {
            Atom::var(symbolica::symbol!(format!(
                "gammalooprs_uv_bmhv_canonical::product{index}"
            )))
        };
        let shielded = monomials.replace_map(|view, _, out| {
            if let AtomView::Fun(function) = view
                && function.get_symbol() == SPENSO_TAG.dot
                && let Some(index) = products
                    .iter()
                    .position(|product| product.as_view() == view)
            {
                **out = alias(index);
            }
        });
        crate::uv::index_guards::no_index_below("canonical labels", shielded.as_view())?;
        let canonized = SymbolicTensor::infer_indexed(shielded)?.canonize()?;
        let restored = canonized.expression().replace_multiple(
            products
                .iter()
                .enumerate()
                .map(|(index, product)| {
                    Replacement::new(alias(index).to_pattern(), product.to_pattern())
                })
                .collect::<Vec<_>>(),
        );
        Ok(cooking.uncook(restored.as_view()).expand())
    }

    /// The BMHV algebra after the vacuum integration, once per distinct Dirac
    /// structure: `integrated` as `sum_s c_s S_s` over its distinct tensor
    /// monomials `S_s` up to the renaming of summed indices, with scalar
    /// coefficients `c_s` ([`collect_structures`]); the split guard on every
    /// `S_s` before any algebra ([`Self::check_split_cost`]); Idenso's BMHV
    /// algebra on each `S_s` alone (as written, with its own dummy labels);
    /// then `sum_s c_s R(S_s)` with the scalar
    /// `d` as `4 - 2 epsilon` and every scalar hatted dimension as `-2 eta`
    /// ([`Self::tag_hatted_cycles`]).
    ///
    /// Exact: the algebra is linear over the coefficients (they hold no
    /// tensor object; a scalar `d` or `dh` in them is substituted on the
    /// recombined sum, as it was when the algebra ran on the whole value),
    /// and canonical dummy labels change no value. The terms of the result
    /// are those of the one-call form in another order and grouping.
    ///
    /// `before_cut`: the value is a node's last form before its poles are cut.
    /// The direct method then settles every repeated Lorentz index left in a
    /// reduced structure ([`crate::uv::open_contractions::settle`]): harmless,
    /// contracted, or refused. Before that point it warns only of an index that
    /// hides a dimension. Every other setting warns of any repeated index.
    fn reduce_after_integration(&self, integrated: &Atom, before_cut: bool) -> eyre::Result<Atom> {
        let direct = self.direct.is_some();
        let mut warn = !direct;
        let structures = collect_structures_fast(integrated);
        for (structure, _) in &structures {
            self.check_split_cost(structure)?;
        }
        let algebra = self.integrated_algebra();
        let mut terms = Vec::with_capacity(structures.len());
        for (structure, coefficient) in structures {
            if coefficient.is_zero() {
                continue;
            }
            if holds_tensor(structure.as_view()) {
                let clock = std::time::Instant::now();
                let (factor, key) =
                    crate::uv::approx::open_slots::bound_normal_form_signed(&structure);
                if factor.is_zero() {
                    continue;
                }
                let reduced = crate::uv::approx::prefactor::memoized_algebra(
                    &key,
                    self.hat().get_name(),
                    |key| crate::uv::approx::integrated::simplify(key, &algebra),
                )?;
                let reduced = if direct && before_cut {
                    crate::uv::open_contractions::settle(reduced, self.hat(), &algebra)?
                } else {
                    warn =
                        warn || crate::uv::open_contractions::hides_dimension(&reduced, self.hat());
                    reduced
                };
                let reduced = if factor == Atom::num(1) {
                    reduced
                } else {
                    reduced * factor
                };
                crate::uv::approx::prefactor::structure_stat(
                    5,
                    clock.elapsed().as_nanos() as usize,
                );
                terms.push(coefficient * reduced);
            } else {
                terms.push(coefficient * structure);
            }
        }
        let reduced = Atom::add_many(terms);
        if warn {
            Integrated::warn_repeated_lorentz_indices(&reduced, "R", None);
        }
        Ok(self.tag_hatted_cycles(&Integrated::dimensionally_regularized(&reduced)))
    }

    /// Independent, non-memoised reference algebra for `GAMMALOOP_BMHV_CHECK_ALGEBRA=1`: bypasses
    /// `collect_structures_fast`, `bound_normal_form_signed`, `colour_split`, `open_slots`, and all
    /// process-wide algebra memos, running original `collect_structures` + `check_split_cost` +
    /// `integrated::simplify` directly on each structure.
    fn reduce_after_integration_independent(&self, integrated: &Atom) -> eyre::Result<Atom> {
        let structures = collect_structures(integrated);
        for (structure, _) in &structures {
            self.check_split_cost(structure)?;
        }
        let algebra = self.integrated_algebra();
        let mut warn = self.direct.is_none();
        let mut terms = Vec::with_capacity(structures.len());
        for (structure, coefficient) in structures {
            if coefficient.is_zero() {
                continue;
            }
            if holds_tensor(structure.as_view()) {
                let reduced = crate::uv::approx::integrated::simplify(&structure, &algebra)?;
                warn = warn || crate::uv::open_contractions::hides_dimension(&reduced, self.hat());
                terms.push(coefficient * reduced);
            } else {
                terms.push(coefficient * structure);
            }
        }
        let reduced = Atom::add_many(terms);
        if warn {
            Integrated::warn_repeated_lorentz_indices(&reduced, "R", None);
        }
        Ok(self.tag_hatted_cycles(&Integrated::dimensionally_regularized(&reduced)))
    }

    /// The BMHV algebra on one loop-free prefactor WITHOUT substituting `d` or
    /// `dh`, returning `(structure, scalar_coefficient)` pairs ready for
    /// [`crate::uv::approx::prefactor::Coefficient::done`]. Uses
    /// [`crate::uv::approx::prefactor::memoized_algebra_split`] so each
    /// distinct canonical structure is expanded, split by [`tensor_monomials`],
    /// filtered by [`crate::uv::approx::open_slots::vanishes_by_antisymmetry`],
    /// and bound-normalized once across the process.
    fn reduce_prefactor_unregulated(&self, prefactor: &Atom) -> eyre::Result<Vec<(Atom, Atom)>> {
        idenso::index_watch::word_powers::sums("reduce_prefactor_unregulated", prefactor.as_view());
        let structures = collect_structures_fast(prefactor);
        let algebra = self.integrated_algebra();
        let mut grouped: HashMap<Atom, Vec<Atom>> = HashMap::new();
        for (structure, coefficient) in structures {
            if coefficient.is_zero() {
                continue;
            }
            if holds_tensor(structure.as_view()) {
                if let Some((colour, lorentz_part)) =
                    crate::uv::approx::open_slots::colour_split(&structure)
                {
                    let (factor, pairs) =
                        self.reduce_lorentz_monomial_cached(&lorentz_part, &algebra)?;
                    if pairs.is_empty() || factor.is_zero() {
                        continue;
                    }
                    let scale = if factor == Atom::num(1) {
                        coefficient
                    } else {
                        coefficient * factor
                    };
                    let colour_norm = crate::uv::approx::open_slots::bound_normal_form(&colour)
                        .unwrap_or_else(|| colour.clone());
                    for (red_coeff, red_struct) in pairs.iter() {
                        let (sign, full_struct) = if *red_struct == Atom::num(1) {
                            (Atom::num(1), colour_norm.clone())
                        } else {
                            let combined = red_struct * &colour;
                            crate::uv::approx::open_slots::bound_normal_form_signed(&combined)
                        };
                        if sign.is_zero() {
                            continue;
                        }
                        let c = if sign == Atom::num(1) {
                            &scale * red_coeff
                        } else {
                            &scale * red_coeff * sign
                        };
                        grouped.entry(full_struct).or_default().push(c);
                    }
                    continue;
                }
                let (factor, pairs) = self.reduce_lorentz_monomial_cached(&structure, &algebra)?;
                if pairs.is_empty() || factor.is_zero() {
                    continue;
                }
                let scale = if factor == Atom::num(1) {
                    coefficient
                } else {
                    coefficient * factor
                };
                for (red_coeff, red_struct) in pairs.iter() {
                    grouped
                        .entry(red_struct.clone())
                        .or_default()
                        .push(&scale * red_coeff);
                }
            } else {
                grouped
                    .entry(Atom::num(1))
                    .or_default()
                    .push(coefficient * structure);
            }
        }
        let mut out = Vec::with_capacity(grouped.len());
        for (structure, cs) in grouped {
            let sum = Atom::add_many(cs);
            if !sum.is_zero() {
                out.push((structure, sum));
            }
        }
        Ok(out)
    }

    /// Reduce a single colour-free Lorentz/Dirac monomial without substituting
    /// `d` or `dh`, returning `(sign_factor, Arc<Vec<(red_coeff, red_struct)>>)`
    /// directly from `ALGEBRA_SPLIT_MEMO` keyed by pure-Rust
    /// [`crate::uv::approx::open_slots::bound_normal_form_signed`] (zero Spenso
    /// `CookSettings`/`SymbolicTensor::infer_indexed`/`canonize`, zero
    /// `check_split_cost` AST walk on memo hits, zero `Vec` clone).
    fn reduce_lorentz_monomial_cached(
        &self,
        monomial: &Atom,
        algebra: &AlgebraSettings,
    ) -> eyre::Result<(Atom, std::sync::Arc<Vec<(Atom, Atom)>>)> {
        static EMPTY: std::sync::LazyLock<std::sync::Arc<Vec<(Atom, Atom)>>> =
            std::sync::LazyLock::new(|| std::sync::Arc::new(Vec::new()));
        if monomial.is_zero() {
            return Ok((Atom::Zero, EMPTY.clone()));
        }
        if !holds_tensor(monomial.as_view()) {
            return Ok((
                Atom::num(1),
                std::sync::Arc::new(vec![(monomial.clone(), Atom::num(1))]),
            ));
        }
        idenso::index_watch::word_powers::sums(
            "reduce_lorentz_monomial_cached",
            monomial.as_view(),
        );
        idenso::index_watch::word_powers::words(
            "reduce_lorentz_monomial_cached",
            monomial.as_view(),
        );
        let key_clock = std::time::Instant::now();
        if crate::uv::approx::open_slots::vanishes_by_antisymmetry(monomial.as_view()) {
            crate::uv::approx::prefactor::structure_stat(4, key_clock.elapsed().as_nanos() as usize);
            return Ok((Atom::Zero, EMPTY.clone()));
        }
        let (wl_factor, wl_key, open_back) =
            crate::uv::approx::open_slots::all_labels_normal_form_signed(monomial);
        if wl_factor.is_zero() {
            crate::uv::approx::prefactor::structure_stat(4, key_clock.elapsed().as_nanos() as usize);
            return Ok((Atom::Zero, EMPTY.clone()));
        }
        let canon = canonical_key_full_memo(&wl_key);
        if idenso::index_watch::word_powers::is_on() {
            let answer = match &canon {
                CanonicalKeyResult::Zero => "zero".to_owned(),
                CanonicalKeyResult::Key(..) => "a key".to_owned(),
                CanonicalKeyResult::Unsupported => refusal_of_the_canonical_form(&wl_key),
            };
            idenso::index_watch::word_powers::note(
                "reduce_lorentz_monomial_cached, the canonical form",
                answer,
                wl_key.as_view(),
            );
        }
        crate::uv::approx::prefactor::structure_stat(4, key_clock.elapsed().as_nanos() as usize);
        let (factor, memo_key) = match canon {
            CanonicalKeyResult::Zero => return Ok((Atom::Zero, EMPTY.clone())),
            CanonicalKeyResult::Key(k, f) => {
                let combined = if wl_factor == Atom::num(1) {
                    f
                } else if f == Atom::num(1) {
                    wl_factor
                } else {
                    wl_factor * f
                };
                (combined, k)
            }
            CanonicalKeyResult::Unsupported => (wl_factor, wl_key),
        };
        idenso::index_watch::word_powers::words("the key of the monomial", memo_key.as_view());
        let clock = std::time::Instant::now();
        let pairs = crate::uv::approx::prefactor::memoized_algebra_split(
            &memo_key,
            self.hat(),
            self.max_split_gammas,
            |k| {
                self.check_split_cost(k)?;
                crate::uv::approx::integrated::simplify(k, algebra)
            },
        )?;
        crate::uv::approx::prefactor::structure_stat(5, clock.elapsed().as_nanos() as usize);
        if open_back.is_empty() || pairs.is_empty() {
            return Ok((factor, pairs));
        }
        let open_target_views: std::collections::HashSet<AtomView<'_>> =
            open_back.iter().map(Atom::as_view).collect();
        let mut restored = Vec::with_capacity(pairs.len());
        for (red_coeff, red_struct) in pairs.iter() {
            let safe_struct = crate::uv::approx::open_slots::freshen_colliding_internal_labels(
                red_struct,
                &open_target_views,
                false,
            )?;
            let (sign, restored_struct) =
                crate::uv::approx::open_slots::restore_open_labels_signed(
                    &safe_struct,
                    &open_back,
                )?;
            if sign.is_zero() {
                continue;
            }
            let restored_coeff = if sign == Atom::num(1) {
                red_coeff.clone()
            } else {
                red_coeff * sign
            };
            restored.push((restored_coeff, restored_struct));
        }
        Ok((factor, std::sync::Arc::new(restored)))
    }

    /// The scheme's algebra on ONE tensor monomial with its open slots, as
    /// [`Self::reduce_after_integration`] runs it on a structure (the split
    /// guard, then Idenso's BMHV algebra), WITHOUT the substitutions of `d`
    /// and `dh`, which the caller applies after the contraction
    /// ([`Self::regulate_reduced`]).
    fn open_slot_algebra(&self, monomial: &Atom) -> eyre::Result<Atom> {
        idenso::index_watch::word_powers::sums("open_slot_algebra", monomial.as_view());
        self.check_split_cost(monomial)?;
        crate::uv::approx::integrated::simplify(monomial, &self.integrated_algebra())
    }

    /// The last two steps of [`Self::reduce_after_integration`] alone: the
    /// scalar `d` as `4 - 2 eps`, then every scalar hatted dimension as
    /// `-2 eta`.
    fn regulate_reduced(&self, reduced: &Atom) -> Atom {
        self.tag_hatted_cycles(&Integrated::dimensionally_regularized(reduced))
    }

    /// Every scalar occurrence of the hatted dimension (outside a Minkowski
    /// representation) replaced by `-2 eta`; in the direct method by
    /// `-2 eps` (`dh = d - 4`, no tag).
    fn tag_hatted_cycles(&self, value: &Atom) -> Atom {
        let minkowski = Minkowski::selfless_symbol();
        let hat = Atom::var(self.hat());
        let tagged = match self.direct {
            None => Atom::num(-2) * Atom::var(self.tag),
            Some(_) => Atom::num(-2) * Atom::var(GS.dim_epsilon),
        };
        value.replace_map(|view, _, out| {
            if view.get_symbol() == Some(minkowski) {
                **out = view.to_owned();
            } else if view == hat.as_view() {
                **out = tagged.clone();
            }
        })
    }
}

/// Whether `view` holds a Minkowski representation whose dimension is not
/// GammaLoop's full dimension `d`.
fn has_foreign_slot(view: AtomView<'_>) -> bool {
    let minkowski = Minkowski::selfless_symbol();
    let full = Atom::var(GS.dim);
    let mut found = false;
    view.visitor(&mut |part| {
        if found {
            return false;
        }
        if let AtomView::Fun(function) = part
            && function.get_symbol() == minkowski
        {
            if function.iter().next() != Some(full.as_view()) {
                found = true;
            }
            return false;
        }
        true
    });
    found
}

/// The Lorentz argument of a gamma matrix as `(dimension, index)`: a slot
/// `mink(D, i)` gives `(D, Some(i))`, a slashed vector `p(.., mink(D))` gives
/// `(D, None)`.
fn gamma_slot(argument: AtomView<'_>) -> Option<(AtomView<'_>, Option<AtomView<'_>>)> {
    let minkowski = Minkowski::selfless_symbol();
    let AtomView::Fun(function) = argument else {
        return None;
    };
    if function.get_symbol() == minkowski {
        return Some((function.iter().next()?, function.iter().nth(1)));
    }
    match function.iter().last()? {
        AtomView::Fun(slot) if slot.get_symbol() == minkowski => Some((slot.iter().next()?, None)),
        _ => None,
    }
}

/// A function head of a tensor object: a symbol with a spenso tensor,
/// representation, index, rank-one or duality tag, a Dirac matrix, `gamma5`,
/// a chiral projector, a Dirac chain or trace, a dot product, a metric or the
/// Levi-Civita symbol.
fn tensor_head(symbol: Symbol) -> bool {
    let tags = &SPENSO_TAG;
    symbol.has_tag(&tags.tensor)
        || symbol.has_tag(&tags.representation)
        || symbol.has_tag(&tags.index)
        || symbol.has_tag(&tags.rank1)
        || symbol.has_tag(&tags.upper)
        || symbol.has_tag(&tags.lower)
        || [
            AGS.gamma,
            AGS.gamma5,
            AGS.projp,
            AGS.projm,
            tags.chain,
            tags.trace,
            tags.dot,
            ETS.metric,
            *EPSILON_SYMBOL,
        ]
        .contains(&symbol)
}

/// Whether `view` holds a tensor object ([`tensor_head`]) anywhere.
pub(crate) fn holds_tensor(view: AtomView<'_>) -> bool {
    let mut found = false;
    view.visitor(&mut |part| {
        if let AtomView::Fun(function) = part
            && tensor_head(function.get_symbol())
        {
            found = true;
        }
        !found
    });
    found
}

/// `view` as a sum of `coefficient * monomial` pairs pushed onto `out`: a
/// monomial is a product of tensor objects ([`holds_tensor`]), `1` for a
/// term without one; a coefficient holds no tensor object. Sums are
/// distributed only where they hold a tensor object: a factor without one
/// (a coupling, a sum of scalar terms, a power of `epsilon`) stays in the
/// coefficient unexpanded. A function or a power that holds a tensor object
/// is one factor of the monomial as written (its arguments are not
/// expanded).
pub(crate) fn tensor_monomials(view: AtomView<'_>, out: &mut Vec<(Atom, Atom)>) {
    if !holds_tensor(view) {
        out.push((view.to_owned(), Atom::num(1)));
        return;
    }
    match view {
        AtomView::Add(sum) => {
            for term in sum.iter() {
                tensor_monomials(term, out);
            }
        }
        AtomView::Mul(product) => {
            let mut scalars = Vec::new();
            let mut partial = vec![(Atom::num(1), Atom::num(1))];
            for factor in product.iter() {
                if !holds_tensor(factor) {
                    scalars.push(factor);
                    continue;
                }
                let mut parts = Vec::new();
                tensor_monomials(factor, &mut parts);
                partial = partial
                    .iter()
                    .flat_map(|(coefficient, monomial)| {
                        parts
                            .iter()
                            .map(move |(c, m)| (coefficient * c, monomial * m))
                    })
                    .collect();
            }
            let scalar = Atom::mul_many(scalars);
            out.extend(
                partial
                    .into_iter()
                    .map(|(coefficient, monomial)| (coefficient * &scalar, monomial)),
            );
        }
        view => out.push((Atom::num(1), view.to_owned())),
    }
}

/// The key of `monomial` up to the renaming of its summed indices: Idenso's
/// canonical form of the cooked tensor, uncooked, written `factor * key` with
/// a number `factor` (a sign of the canonical order of an antisymmetric
/// tensor) and one tensor monomial `key`; `None` when the monomial cannot be
/// read as an indexed tensor or its canonical form is not of that shape
/// (zero included).
#[derive(Clone)]
enum CanonicalKeyResult {
    Zero,
    Key(Atom, Atom),
    Unsupported,
}

fn canonical_key_full(monomial: &Atom) -> CanonicalKeyResult {
    let cooking = idenso::CookSettings::indices()
        .with_mode(idenso::CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let Ok(cooked) = cooking.try_cook(monomial.as_view()) else {
        return CanonicalKeyResult::Unsupported;
    };
    let Ok(inferred) = SymbolicTensor::infer_indexed(cooked) else {
        return CanonicalKeyResult::Unsupported;
    };
    let Ok(canonical) = inferred.canonize() else {
        return CanonicalKeyResult::Unsupported;
    };
    let canonical = cooking.uncook(canonical.expression().as_view());
    if canonical.is_zero() {
        return CanonicalKeyResult::Zero;
    }
    // the indices of a denominator, `dot(p, q)^-1` written with one, are numbered like those of the text around it
    if idenso::copies::in_a_denominator(canonical.as_view()).is_some() {
        return CanonicalKeyResult::Unsupported;
    }
    let mut parts = Vec::new();
    tensor_monomials(canonical.as_view(), &mut parts);
    match parts.as_slice() {
        [(factor, key)]
            if matches!(factor.as_view(), AtomView::Num(_))
                && !factor.is_zero()
                && holds_tensor(key.as_view()) =>
        {
            CanonicalKeyResult::Key(key.clone(), factor.clone())
        }
        _ => CanonicalKeyResult::Unsupported,
    }
}

/// The step of [`canonical_key_full`] at which `monomial` gets no key, with the reason; the names in it are left out.
fn refusal_of_the_canonical_form(monomial: &Atom) -> String {
    let without_names = |step: &str, why: String| {
        let mut depth = 0;
        let why: String = why
            .chars()
            .filter(|c| {
                depth += i32::from(*c == '(');
                let outside = depth == 0;
                depth -= i32::from(*c == ')');
                outside && !c.is_ascii_digit()
            })
            .collect();
        format!("refused by {step}: {why}")
    };
    let cooking = idenso::CookSettings::indices()
        .with_mode(idenso::CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let cooked = match cooking.try_cook(monomial.as_view()) {
        Ok(cooked) => cooked,
        Err(why) => return without_names("try_cook", why.to_string()),
    };
    let inferred = match SymbolicTensor::infer_indexed(cooked) {
        Ok(inferred) => inferred,
        Err(why) => return without_names("infer_indexed", why.to_string()),
    };
    match inferred.canonize() {
        Err(why) => without_names("canonize", why.to_string()),
        Ok(form) if idenso::copies::in_a_denominator(form.expression().as_view()).is_some() => {
            "an index in a denominator of the canonical form".to_owned()
        }
        Ok(_) => "no refusal, the canonical form is not a number times one monomial".to_owned(),
    }
}

/// Process-wide memo of [`canonical_key_full`] keyed by WL-bound-normalized
/// tensor monomials (`open_slots::bound_normal_form`).
static CANONICAL_KEY_MEMO: std::sync::LazyLock<
    std::sync::Mutex<HashMap<Atom, CanonicalKeyResult>>,
> = std::sync::LazyLock::new(|| std::sync::Mutex::new(HashMap::new()));
static CANONICAL_KEY_BUDGET: crate::uv::approx::open_slots::MemoBudget =
    crate::uv::approx::open_slots::MemoBudget::new();

/// Process-wide memo of Idenso's `physical_projection` on a single tensor
/// monomial (`projected_raw_monomial_memo`), keyed by `(hat, bound_normal_form)`.
static PROJECTED_RAW_MEMO: std::sync::LazyLock<
    std::sync::Mutex<HashMap<(Symbol, Atom), Atom>>,
> = std::sync::LazyLock::new(|| std::sync::Mutex::new(HashMap::new()));
static PROJECTED_RAW_BUDGET: crate::uv::approx::open_slots::MemoBudget =
    crate::uv::approx::open_slots::MemoBudget::new();

/// For the planted case of [`crate::uv::index_guards::stored_projection`]: every stored projection becomes `change` of it.
#[cfg(test)]
pub(crate) fn change_stored_projections(change: &dyn Fn(&Atom) -> Atom) -> usize {
    let mut memo = PROJECTED_RAW_MEMO.lock().unwrap();
    memo.values_mut().for_each(|value| *value = change(value));
    memo.len()
}

fn projected_raw_monomial_memo(bmhv: &BmhvKind, monomial: &Atom) -> eyre::Result<Atom> {
    if !holds_tensor(monomial.as_view()) {
        return Ok(monomial.clone());
    }
    let key = (bmhv.hat(), monomial.clone());
    let found = PROJECTED_RAW_MEMO.lock().unwrap().get(&key).cloned();
    if let Some(found) = found {
        crate::uv::index_guards::stored_projection(found.as_view(), monomial.as_view(), true)?;
        return Ok(found);
    }
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let tensor = SymbolicTensor::infer(cooking.try_cook(monomial.as_view())?)
        .map_err(|error| crate::uv::index_guards::algebra("physical projection", error))?;
    let projected = bmhv
        .spaces
        .physical_projection(&tensor)
        .map_err(|error| crate::uv::index_guards::algebra("physical projection", error))?;
    let result = cooking.uncook(projected.expression().as_view()).expand();
    crate::uv::index_guards::stored_projection(result.as_view(), monomial.as_view(), false)?;
    let bytes = monomial.as_view().get_byte_size() + result.as_view().get_byte_size() + 64;
    crate::uv::approx::open_slots::insert_within_budget(
        &mut PROJECTED_RAW_MEMO.lock().unwrap(),
        &PROJECTED_RAW_BUDGET,
        key,
        result.clone(),
        bytes,
    );
    Ok(result)
}

pub(crate) fn collect_structures(value: &Atom) -> Vec<(Atom, Atom)> {
    collect_structures_keyed(value)
        .into_iter()
        .map(|(structure, coefficient, _)| (structure, coefficient))
        .collect()
}

/// [`collect_structures`] with each representative's canonical key and
/// factor (`S = factor * key` as values), `None` without a key.
/// A structure, its coefficient and its canonical key and factor (if any).
pub(crate) type KeyedStructure = (Atom, Atom, Option<(Atom, Atom)>);

fn canonical_key_full_memo(monomial: &Atom) -> CanonicalKeyResult {
    if let Some(found) = CANONICAL_KEY_MEMO.lock().unwrap().get(monomial) {
        return found.clone();
    }
    let computed = canonical_key_full(monomial);
    let bytes = monomial.as_view().get_byte_size()
        + match &computed {
            CanonicalKeyResult::Key(k, f) => {
                k.as_view().get_byte_size() + f.as_view().get_byte_size()
            }
            _ => 16,
        }
        + 64;
    crate::uv::approx::open_slots::insert_within_budget(
        &mut CANONICAL_KEY_MEMO.lock().unwrap(),
        &CANONICAL_KEY_BUDGET,
        monomial.clone(),
        computed.clone(),
        bytes,
    );
    computed
}

fn canonical_key_memo(monomial: &Atom) -> Option<(Atom, Atom)> {
    match canonical_key_full_memo(monomial) {
        CanonicalKeyResult::Key(k, f) => Some((k, f)),
        _ => None,
    }
}

/// Fast pure-Rust grouping of tensor structures by exact bound-dummy renaming
/// and antisymmetry sign (`bound_normal_form_signed`), avoiding Spenso's
/// `CookSettings`/`SymbolicTensor::infer_indexed`/`canonize` overhead on hot
/// prefactor paths.
pub(crate) fn collect_structures_fast(value: &Atom) -> Vec<(Atom, Atom)> {
    use crate::uv::approx::prefactor::structure_stat;
    let clock = std::time::Instant::now();
    let mut monomials = Vec::new();
    tensor_monomials(value.as_view(), &mut monomials);
    structure_stat(0, monomials.len());
    let mut written_index: HashMap<Atom, usize> = HashMap::new();
    let mut written: Vec<(Atom, Vec<Atom>)> = Vec::new();
    for (coefficient, monomial) in monomials {
        if coefficient.is_zero() {
            continue;
        }
        match written_index.get(&monomial) {
            Some(&position) => written[position].1.push(coefficient),
            None => {
                written_index.insert(monomial.clone(), written.len());
                written.push((monomial, vec![coefficient]));
            }
        }
    }
    structure_stat(1, written.len());
    structure_stat(3, clock.elapsed().as_nanos() as usize);
    let clock = std::time::Instant::now();
    let mut norm_index: HashMap<Atom, usize> = HashMap::new();
    let mut groups: Vec<(Atom, Vec<Atom>)> = Vec::with_capacity(written.len());
    for (monomial, coefficients) in written {
        if !holds_tensor(monomial.as_view()) {
            match norm_index.get(&monomial) {
                Some(&position) => groups[position].1.extend(coefficients),
                None => {
                    norm_index.insert(monomial.clone(), groups.len());
                    groups.push((monomial, coefficients));
                }
            }
            continue;
        }
        if crate::uv::approx::open_slots::vanishes_by_antisymmetry(monomial.as_view()) {
            continue;
        }
        let (sign, key) = crate::uv::approx::open_slots::bound_normal_form_signed(&monomial);
        if sign.is_zero() {
            continue;
        }
        let coeff = Atom::add_many(coefficients);
        if coeff.is_zero() {
            continue;
        }
        let signed_coeff = if sign == Atom::num(1) {
            coeff
        } else {
            coeff * sign
        };
        match norm_index.get(&key) {
            Some(&position) => groups[position].1.push(signed_coeff),
            None => {
                norm_index.insert(key.clone(), groups.len());
                groups.push((key, vec![signed_coeff]));
            }
        }
    }
    structure_stat(2, groups.len());
    structure_stat(4, clock.elapsed().as_nanos() as usize);
    groups
        .into_iter()
        .filter_map(|(structure, cs)| {
            let sum = Atom::add_many(cs);
            (!sum.is_zero()).then_some((structure, sum))
        })
        .collect()
}

pub(crate) fn collect_structures_keyed(value: &Atom) -> Vec<KeyedStructure> {
    use crate::uv::approx::prefactor::structure_stat;
    let clock = std::time::Instant::now();
    let mut monomials = Vec::new();
    tensor_monomials(value.as_view(), &mut monomials);
    structure_stat(0, monomials.len());
    let mut written_index: HashMap<Atom, usize> = HashMap::new();
    let mut written: Vec<(Atom, Vec<Atom>)> = Vec::new();
    for (coefficient, monomial) in monomials {
        match written_index.get(&monomial) {
            Some(&position) => written[position].1.push(coefficient),
            None => {
                written_index.insert(monomial.clone(), written.len());
                written.push((monomial, vec![coefficient]));
            }
        }
    }
    structure_stat(1, written.len());
    structure_stat(3, clock.elapsed().as_nanos() as usize);
    let clock = std::time::Instant::now();
    // Stage 1: collapse monomials identical up to exact bound-dummy renaming
    // before invoking Spenso's `canonical_key`. Keeps the first written
    // monomial as representative while looking up the memo on the bound-normal
    // form (equal as a tensor with sign +1).
    let mut norm_index: HashMap<Atom, usize> = HashMap::new();
    // (first written monomial, bound-normal key, accumulated scalar coeffs, holds_tensor)
    let mut normalized: Vec<(Atom, Atom, Vec<Atom>, bool)> = Vec::with_capacity(written.len());
    for (monomial, coefficients) in written {
        if !holds_tensor(monomial.as_view()) {
            normalized.push((monomial.clone(), monomial, coefficients, false));
            continue;
        }
        let norm = crate::uv::approx::open_slots::bound_normal_form(&monomial)
            .unwrap_or_else(|| monomial.clone());
        match norm_index.get(&norm) {
            Some(&position) => normalized[position].2.extend(coefficients),
            None => {
                norm_index.insert(norm.clone(), normalized.len());
                normalized.push((monomial, norm, coefficients, true));
            }
        }
    }
    // Stage 2: canonical key lookup (process-wide memo) -> (group, representative's factor).
    let mut canonical_index: HashMap<Atom, (usize, Atom)> = HashMap::new();
    // (structure, its coefficients, its key)
    type Group = (Atom, Vec<Atom>, Option<(Atom, Atom)>);
    let mut groups: Vec<Group> = Vec::new();
    for (monomial, norm, coefficients, has_tensor) in normalized {
        let coefficient = Atom::add_many(coefficients);
        let key = if has_tensor {
            canonical_key_memo(&norm)
        } else {
            None
        };
        match key {
            Some((key, factor)) => match canonical_index.get(&key) {
                Some((position, representative_factor)) => groups[*position]
                    .1
                    .push(coefficient * factor / representative_factor),
                None => {
                    canonical_index.insert(key.clone(), (groups.len(), factor.clone()));
                    groups.push((monomial, vec![coefficient], Some((key, factor))));
                }
            },
            None => groups.push((monomial, vec![coefficient], None)),
        }
    }
    structure_stat(2, groups.len());
    structure_stat(4, clock.elapsed().as_nanos() as usize);
    groups
        .into_iter()
        .map(|(monomial, coefficients, key)| (monomial, Atom::add_many(coefficients), key))
        .collect()
}

/// Whether `view` contains a Vakint loop momentum `k(..)`.
fn has_loop_momentum(view: AtomView<'_>) -> bool {
    let loop_momentum = vakint::symbols::S.k;
    let mut found = false;
    view.visitor(&mut |part| {
        if found {
            return false;
        }
        if let AtomView::Fun(function) = part
            && function.get_symbol() == loop_momentum
        {
            found = true;
            return false;
        }
        true
    });
    found
}

/// Whether `view` is a compact vector expression: a rank-one tensor whose
/// last argument is a Minkowski representation without an index
/// (`q(.., mink(4))`), a scalar multiple of one, or a sum of such terms.
fn is_compact_vector(view: AtomView<'_>) -> bool {
    let minkowski = Minkowski::selfless_symbol();
    let compact = |view: AtomView<'_>| -> bool {
        let AtomView::Fun(function) = view else {
            return false;
        };
        function.get_symbol().has_tag(&SPENSO_TAG.rank1)
            && matches!(function.iter().last(), Some(AtomView::Fun(slot))
                if slot.get_symbol() == minkowski && slot.get_nargs() == 1)
    };
    // A scalar factor of a term: nothing with a Minkowski representation.
    let scalar = |view: AtomView<'_>| -> bool {
        let mut found = false;
        view.visitor(&mut |part| {
            if found {
                return false;
            }
            if let AtomView::Fun(function) = part
                && function.get_symbol() == minkowski
            {
                found = true;
                return false;
            }
            true
        });
        !found
    };
    let term = |view: AtomView<'_>| -> bool {
        match view {
            AtomView::Mul(product) => {
                let mut vectors = 0;
                for factor in product.iter() {
                    if compact(factor) {
                        vectors += 1;
                    } else if !scalar(factor) {
                        return false;
                    }
                }
                vectors == 1
            }
            view => compact(view),
        }
    };
    match view {
        AtomView::Add(sum) => sum.iter().all(term),
        view => term(view),
    }
}

/// `value` with every compact vector that a tensor head without Symbolica's
/// `Linear` attribute holds (the embeddings `PiBar`/`PiHat`, the Levi-Civita
/// tensor) written in components: `PiBar(mink(d, a), q(mink(4)))`, Idenso's
/// dot form of `PiBar(mink(d, a), mink(4, x)) q(mink(4, x))`, becomes that
/// product with a fresh dummy `x` (a sum of vectors gives the sum of their
/// components). The value is unchanged.
///
/// The BMHV algebra after the vacuum integration leaves the barred or hatted
/// part of a momentum of the subgraph's boundary in this dot form. When the
/// counterterm is inserted into an enclosing subgraph, that momentum is one of
/// the enclosing subgraph's loop momenta, which its UV rescaling divides by
/// `t`; Symbolica moves a scalar factor out of the arguments of a `Linear`
/// head only, so inside an embedding the `1/t` would stay and the Taylor
/// series in `t` would fail. In components the momentum is a factor of its
/// own and the rescaling reaches it, as for a momentum of a vertex rule.
///
/// Every copy of a power `n >= 2` has its own `x`. Refused by [`crate::uv::index_guards`]: such a head below another power,
/// where the sum over the dummy would stand below the power, and a dummy that stands in the value already.
#[track_caller]
pub(crate) fn compact_vectors_in_components(value: &Atom) -> eyre::Result<Atom> {
    static NEXT: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let minkowski = Minkowski::selfless_symbol();
    let component = symbolica::symbol!("gammalooprs_uv_bmhv::component");
    let split = |view: AtomView<'_>| {
        let AtomView::Fun(function) = view else {
            return false;
        };
        let head = function.get_symbol();
        head.has_tag(&SPENSO_TAG.tensor)
            && !head.has_tag(&SPENSO_TAG.rank1)
            && !head.is_linear()
            && head != SPENSO_TAG.dot
            && function.iter().any(is_compact_vector)
    };
    let names = std::cell::RefCell::new(crate::uv::index_guards::component_names(
        value.as_view(),
        component,
        &split,
    )?);
    let fresh = || {
        let index = symbolica::function!(
            component,
            NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
        );
        names.borrow_mut().drawn(&index);
        index
    };
    let components = in_components(value.as_view(), minkowski, &split, &fresh);
    names.into_inner().finish(value.as_view())?;
    Ok(components)
}

fn in_components(
    value: AtomView<'_>,
    minkowski: Symbol,
    split: &dyn Fn(AtomView<'_>) -> bool,
    fresh: &dyn Fn() -> Atom,
) -> Atom {
    value.replace_map(|view, _, out| {
        if let AtomView::Pow(power) = view {
            if let Some(copies) = idenso::copies::rewrite_copies(power, fresh, &mut |base| {
                in_components(base, minkowski, split, fresh)
            }) {
                **out = copies;
            }
            return;
        }
        let AtomView::Fun(function) = view else {
            return;
        };
        if !split(view) {
            return;
        }
        let head = function.get_symbol();
        let mut components = Atom::one();
        let mut arguments = Vec::with_capacity(function.get_nargs());
        for argument in function.iter() {
            if !is_compact_vector(argument) {
                arguments.push(argument.to_owned());
                continue;
            }
            let index = fresh();
            let mut dimension = None;
            let indexed = argument.replace_map(|part, _, slot| {
                if let AtomView::Fun(rep) = part
                    && rep.get_symbol() == minkowski
                    && rep.get_nargs() == 1
                {
                    dimension = Some(rep.get(0).to_owned());
                    **slot = symbolica::function!(minkowski, rep.get(0), &index);
                }
            });
            let dimension = dimension.expect("a compact vector has a compact slot");
            arguments.push(symbolica::function!(minkowski, dimension, &index));
            components *= indexed;
        }
        let head = arguments
            .into_iter()
            .fold(
                symbolica::atom::FunctionBuilder::new(head),
                |builder, argument| builder.add_arg(argument),
            )
            .finish();
        **out = head * components;
    })
}

/// Every Vakint loop momentum `k(n, ..)` of `numerator` carried into the full
/// space by Idenso's [`BmhvSpaces::embed_in_full_space`]: a barred or hatted
/// component becomes `PiBar`/`PiHat` times the full momentum, a barred or
/// hatted scalar product the product of embedded components. A numerator
/// whose loop momenta are all full is returned unchanged.
pub(crate) fn embed_loop_momenta(spaces: &BmhvSpaces, numerator: Atom) -> eyre::Result<Atom> {
    let loop_momentum = vakint::symbols::S.k;
    let mut labels = BTreeMap::new();
    let mut foreign = false;
    numerator.as_view().visitor(&mut |part| {
        if let AtomView::Fun(function) = part
            && function.get_symbol() == loop_momentum
            && let Some(label) = function.iter().next()
        {
            labels.insert(label.to_canonical_string(), label.to_owned());
            foreign |= has_foreign_slot(part);
            return false;
        }
        true
    });
    if !foreign {
        return Ok(numerator);
    }
    // Fast pure-Atom embedding path: when every foreign loop momentum appears
    // directly as `k(j, mink(4|hat, label))` outside any `Pow`, `dot`, `vkdot`,
    // `g`, `metric`, `trace`, or `chain`, substitute each directly with
    // `k(j, mink(d, fresh)) * PiBar/PiHat(mink(d, fresh), mink(4|hat, label))`
    // in one `replace_map` pass (zero `expand()`, zero `cooking`, zero
    // `SymbolicTensor::infer`). Falls back to Idenso for any unusual form.
    {
        use idenso::dirac::BMHV;
        use spenso::network::parsing::ParseState;
        use spenso::structure::abstract_index::AbstractIndex;
        use spenso::structure::slot::ParseableAind;
        let mink_sym = Minkowski::selfless_symbol();
        let full_dim = Atom::var(spaces.full());
        let hat_dim = Atom::var(spaces.hat());
        let bar_dim = Atom::num(4);
        let s = &vakint::symbols::S;
        let bad_heads = [
            s.dot,
            s.vkdot,
            s.g,
            s.metric,
            SPENSO_TAG.dot,
            SPENSO_TAG.trace,
            SPENSO_TAG.chain,
        ];
        let mut can_fast = crate::uv::approx::open_slots::classify_typed_slots_with_add_bound(
            numerator.as_view(),
            false,
        )
        .is_some();
        fn check_fast(
            view: AtomView<'_>,
            in_bad: bool,
            k_sym: Symbol,
            mink_sym: Symbol,
            bar_dim: AtomView<'_>,
            hat_dim: AtomView<'_>,
            bad_heads: &[Symbol],
            can_fast: &mut bool,
        ) {
            if !*can_fast {
                return;
            }
            match view {
                AtomView::Fun(f) => {
                    let sym = f.get_symbol();
                    if sym == k_sym {
                        if has_foreign_slot(view) {
                            if in_bad || f.get_nargs() != 2 {
                                *can_fast = false;
                                return;
                            }
                            if let AtomView::Fun(slot) = f.get(1)
                                && slot.get_symbol() == mink_sym
                                && slot.get_nargs() == 2
                                && (slot.get(0) == bar_dim || slot.get(0) == hat_dim)
                                && !crate::uv::approx::open_slots::is_concrete_slot_label(
                                    slot.get(1),
                                )
                            {
                                return;
                            }
                            *can_fast = false;
                        }
                        return;
                    }
                    let next_bad = in_bad || bad_heads.contains(&sym);
                    for a in f.iter() {
                        check_fast(
                            a, next_bad, k_sym, mink_sym, bar_dim, hat_dim, bad_heads, can_fast,
                        );
                    }
                }
                AtomView::Pow(p) => {
                    let (b, e) = p.get_base_exp();
                    check_fast(b, true, k_sym, mink_sym, bar_dim, hat_dim, bad_heads, can_fast);
                    check_fast(e, true, k_sym, mink_sym, bar_dim, hat_dim, bad_heads, can_fast);
                }
                AtomView::Add(a) => {
                    for t in a.iter() {
                        check_fast(
                            t, in_bad, k_sym, mink_sym, bar_dim, hat_dim, bad_heads, can_fast,
                        );
                    }
                }
                AtomView::Mul(m) => {
                    for t in m.iter() {
                        check_fast(
                            t, in_bad, k_sym, mink_sym, bar_dim, hat_dim, bad_heads, can_fast,
                        );
                    }
                }
                _ => {}
            }
        }
        check_fast(
            numerator.as_view(),
            false,
            loop_momentum,
            mink_sym,
            bar_dim.as_view(),
            hat_dim.as_view(),
            &bad_heads,
            &mut can_fast,
        );
        if can_fast {
            let dummies = ParseState::<AbstractIndex>::default();
            dummies.reserve_indices(numerator.as_view());
            let embedded = numerator.replace_map(|view, _, out| {
                if let AtomView::Fun(f) = view
                    && f.get_symbol() == loop_momentum
                    && f.get_nargs() == 2
                    && let AtomView::Fun(slot) = f.get(1)
                    && slot.get_symbol() == mink_sym
                    && slot.get_nargs() == 2
                {
                    let d = slot.get(0);
                    let emb_head = if d == bar_dim.as_view() {
                        BMHV.bar
                    } else if d == hat_dim.as_view() {
                        BMHV.hat
                    } else {
                        return;
                    };
                    let fresh = dummies.fresh_index().to_atom();
                    let full_slot = symbolica::function!(mink_sym, &full_dim, fresh);
                    let k_full = symbolica::function!(loop_momentum, f.get(0), &full_slot);
                    let pi = symbolica::function!(emb_head, &full_slot, slot.as_view());
                    **out = k_full * pi;
                }
            });
            return Ok(embedded);
        }
    }
    // Function-valued index labels (`hedge(n)` on spinor and vector slots of
    // GammaLoop's numerators) are cooked first, as in the integrated
    // reduction (`approx::integrated::simplify`): Idenso's inference reads
    // only atomic labels. Undone on the result.
    let cooking = idenso::CookSettings::indices()
        .with_mode(idenso::CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    // Vakint's metric (`vakint_rename` writes every Minkowski metric with
    // it) holds index slots: it reaches the inference as spenso's metric, so
    // that the indices it carries count in every summand, and is Vakint's
    // again on the result.
    let numerator = numerator
        .replace(minkowski_metric(vakint::symbols::S.metric))
        .with(minkowski_metric(ETS.metric));
    let numerator = cooking.try_cook(numerator.as_view())?;
    let full = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
    let vectors = labels
        .into_values()
        .map(|label| symbolica::function!(loop_momentum, label, &full))
        .collect::<Vec<_>>();
    // Vakint's own scalar products (written by `vakint_rename` for full
    // slots, with momenta that carry no slot) are not spenso tensors and hold
    // no index: they pass the embedding as aliases. One that holds a split
    // loop momentum comes back unchanged and is refused by the shield that
    // follows ([`alias_spectators`], [`LorentzError::ForeignLoopMomentum`]).
    let symbols = &vakint::symbols::S;
    let vakint_heads = [symbols.dot, symbols.vkdot, symbols.g, symbols.metric];
    let mut protected = SpectatorAliases::default();
    let shielded = numerator.replace_map(|view, _, out| {
        if let AtomView::Fun(function) = view
            && vakint_heads.contains(&function.get_symbol())
        {
            **out = protected.alias(view.to_owned());
        }
    });
    let expanded = crate::uv::index_guards::expand("embed_loop_momenta", shielded.as_view())
        .map_err(|error| crate::uv::index_guards::algebra("loop-momentum embedding", error))?;
    let tensor = SymbolicTensor::infer(expanded)
        .map_err(|error| LorentzError::Bmhv(format!("loop-momentum embedding: {error}")))?;
    let embedded = spaces
        .embed_in_full_space(&tensor, vectors)
        .map_err(|error| LorentzError::Bmhv(error.to_string()))?;
    let restored = protected.restore(embedded.expression().clone());
    Ok(cooking
        .uncook(restored.as_view())
        .replace(minkowski_metric(ETS.metric))
        .with(minkowski_metric(vakint::symbols::S.metric)))
}

/// The pattern `head(mink(..), mink(..))` of a metric between two Minkowski
/// slots of any dimension (the form `vakint_rename` gives Vakint's metric).
fn minkowski_metric(head: Symbol) -> Atom {
    symbolica::function!(
        head,
        Minkowski {}.to_symbolic([W_.a__]),
        Minkowski {}.to_symbolic([W_.b__])
    )
}

/// The alias shield of the Vakint boundary: every vector, metric or scalar
/// product with a Minkowski slot that is not the full dimension, and with no
/// loop momentum inside, is replaced by an alias of `aliases`; a loop
/// momentum with such a slot is refused ([`LorentzError::ForeignLoopMomentum`]).
/// The embedding tensors `PiBar`/`PiHat` and other opaque tensors stay: Vakint
/// passes them through with their ports.
pub(crate) fn alias_spectators(
    numerator: &Atom,
    aliases: &mut SpectatorAliases,
) -> Result<Atom, LorentzError> {
    let symbols = &vakint::symbols::S;
    let heads = [
        symbols.p,
        symbols.k,
        symbols.g,
        symbols.metric,
        symbols.dot,
        symbols.vkdot,
        ETS.metric,
        SPENSO_TAG.dot,
    ];
    let mut refusal = None;
    let shielded = numerator.replace_map(|view, _, out| {
        let AtomView::Fun(function) = view else {
            return;
        };
        let head = function.get_symbol();
        if !(heads.contains(&head) || head.has_tag(&SPENSO_TAG.rank1)) || !has_foreign_slot(view) {
            return;
        }
        if has_loop_momentum(view) {
            refusal.get_or_insert(LorentzError::ForeignLoopMomentum {
                momentum: view.to_canonical_string(),
            });
            return;
        }
        **out = aliases.alias(view.to_owned());
    });
    match refusal {
        Some(refusal) => Err(refusal),
        None => Ok(shielded),
    }
}

impl LorentzCtx {
    /// Resolve the scheme of `settings` against `model` (the BMHV symbols come
    /// from the model's `regularization` block unless the settings name them).
    pub(crate) fn new(
        settings: &UVgenerationSettings,
        model: &Model,
    ) -> Result<Self, LorentzError> {
        match &settings.lorentz_scheme {
            UvLorentzScheme::Conventional {} => Ok(Self {
                kind: LorentzKind::Conventional,
                insertion_roles: BmhvSchemeSettings::default().insertion_roles,
                ghost_one_root: false,
                top: false,
            }),
            UvLorentzScheme::Bmhv(bmhv) => Ok(Self {
                kind: LorentzKind::Bmhv(BmhvKind::new(bmhv, None, model)?),
                insertion_roles: bmhv.insertion_roles.clone(),
                ghost_one_root: false,
                top: false,
            }),
            UvLorentzScheme::BmhvDirect(direct) => Ok(Self {
                kind: LorentzKind::Bmhv(BmhvKind::new(
                    &direct.bmhv,
                    Some(direct.direct_option),
                    model,
                )?),
                insertion_roles: direct.bmhv.insertion_roles.clone(),
                ghost_one_root: false,
                top: false,
            }),
        }
    }

    /// This context for the integration of the coloured top of a
    /// ghost-number-one graph (every pair whose current node is that top).
    pub(crate) fn at_ghost_one_root(mut self) -> Self {
        self.ghost_one_root = true;
        self.top = true;
        self
    }

    /// This context for the integration of the graph's top (every pair whose
    /// current node holds every loop of the graph), for the census.
    pub(crate) fn at_top(mut self) -> Self {
        self.top = true;
        self
    }

    /// Whether the node being integrated is the graph's top.
    pub(crate) fn is_top(&self) -> bool {
        self.top
    }

    /// Whether the coefficients of this node take option C's planned orders:
    /// the direct method, option C, at the coloured top of a ghost-number-one
    /// graph ([`crate::uv::approx::prefactor::aliased_expression`]).
    pub(crate) fn root_coefficient_orders(&self) -> bool {
        self.ghost_one_root && self.direct_option() == Some(DirectOption::C)
    }

    /// `P` on a loop-free coefficient of a ghost-number-one root before its integration (option C's split): the
    /// coefficient after the node's own algebra and regulation, its full index labels written `mink(4 - 2 eps,
    /// x)` read as the full space `mink(d, x)` (the regulated dimension labels), then Idenso's physical
    /// projection term by term ([`Self::projected_constant`]: a term with a hatted external object vanishes,
    /// every full slot becomes barred). `Err` (with the reason) when the split is NOT certified, so that the
    /// coefficient keeps a complete product: a summed full or hatted index left (a contraction left to the
    /// final pass; `OpenDummy`), a scalar `d` or hatted dimension left (an unregulated dimension), a full slot
    /// left after the projection, MORE THAN ONE group of full ports whose projection is not zero (nothing is
    /// certified across port groups), or any refusal of the projection. Option C only.
    pub(crate) fn root_coefficient_projection(&self, coefficient: &Atom) -> Result<Atom, String> {
        let LorentzKind::Bmhv(bmhv) = self.kind else {
            return Err("the split is the direct method's".to_owned());
        };
        if bmhv.direct != Some(DirectOption::C) {
            return Err("the split is option C's".to_owned());
        }
        let minkowski = Minkowski::selfless_symbol();
        let regulated = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
        let full = Atom::var(GS.dim);
        let read = if coefficient.contains_symbol(minkowski) {
            coefficient.replace_map(|view, _, out| {
                if let AtomView::Fun(f) = view
                    && f.get_symbol() == minkowski
                    && f.get_nargs() >= 1
                    && f.get(0) == regulated.as_view()
                {
                    let mut b = symbolica::atom::FunctionBuilder::new(minkowski);
                    b = b.add_arg(full.as_view());
                    for a in f.iter().skip(1) {
                        b = b.add_arg(a);
                    }
                    **out = b.finish();
                }
            })
        } else {
            coefficient.clone()
        };
        if let Some(detail) = scalar_dimension_in(&read, &[GS.dim, bmhv.hat(), bmhv.model_full]) {
            return Err(format!("an unregulated scalar dimension: {detail}"));
        }
        // an indexed full or hatted object under a power (`T(mink(dh, e),
        // ..)^2` holds its labels twice, a summed index, but Idenso's
        // projection visits the base of a power once and reads them as free):
        // not certified; ordinary summations are the projection's to refuse or
        // contract Group by distinct tensor monomials before projecting so
        // Idenso's `physical_projection` runs ONCE per distinct tensor
        // structure instead of once per scalar-expanded monomial (fixes a
        // 70-fold growth of the time of option C's aliases). If any tensor sits
        // under a Pow with an Add base, fall back to full expansion so Pow sums
        // distribute identically.
        let mut has_tensor_add_pow = false;
        read.as_view().visitor(&mut |node| {
            if let AtomView::Pow(p) = node {
                let (b, _) = p.get_base_exp();
                if matches!(b, AtomView::Add(_)) && holds_tensor(b) {
                    has_tensor_add_pow = true;
                }
            }
            !has_tensor_add_pow
        });
        let grouped_source = if has_tensor_add_pow {
            read.expand()
        } else {
            read
        };
        let mut raw_monomials = Vec::new();
        tensor_monomials(grouped_source.as_view(), &mut raw_monomials);
        let mut by_mono: Vec<(Atom, Vec<Atom>)> = Vec::new();
        let mut mono_idx: HashMap<Atom, usize> = HashMap::new();
        for (c, m) in raw_monomials {
            match mono_idx.get(&m) {
                Some(&pos) => by_mono[pos].1.push(c),
                None => {
                    mono_idx.insert(m.clone(), by_mono.len());
                    by_mono.push((m, vec![c]));
                }
            }
        }
        let mut active_monomials: Vec<(Atom, Atom)> = Vec::with_capacity(by_mono.len());
        for (m, cs) in by_mono {
            let c_sum = Atom::add_many(cs).expand();
            if c_sum.is_zero() {
                continue;
            }
            if let Some(slot) = summed_unbarred_slot(m.as_view())? {
                return Err(format!(
                    "an indexed full or hatted object under a power (a summed index): {slot}"
                ));
            }
            active_monomials.push((m, c_sum));
        }
        let full_forms = full_port_forms(coefficient, &[&regulated, &full]);
        let mut groups: BTreeMap<BTreeSet<String>, Vec<Atom>> = BTreeMap::new();
        for (mono, c_sum) in active_monomials {
            let full_ports =
                open_slot_labels(mono.as_view(), &full).map_err(|error| format!("{error}"))?;
            let projected_mono = projected_raw_monomial_memo(&bmhv, &mono)
                .map_err(|error| format!("{error}"))?;
            if !projected_mono.is_zero() {
                groups.entry(full_ports).or_default().push(c_sum * projected_mono);
            }
        }
        let mut non_zero: Vec<(&BTreeSet<String>, Atom)> = Vec::new();
        for (full_ports, raw) in &groups {
            let group = Atom::add_many(raw).expand();
            if group.is_zero() {
                continue;
            }
            // after the projection every Minkowski slot of the group is barred (any other dimension
            // is refused)
            let mut unbarred_left = false;
            group.as_view().visitor(&mut |node| {
                if let AtomView::Fun(function) = node
                    && function.get_symbol() == minkowski
                {
                    if function.iter().next() != Some(Atom::num(4).as_view()) {
                        unbarred_left = true;
                    }
                    return false;
                }
                !unbarred_left
            });
            if unbarred_left {
                return Err(
                    "a slot of a dimension other than 4 left after the projection".to_owned(),
                );
            }
            if let Some(detail) =
                scalar_dimension_in(&group, &[GS.dim, bmhv.hat(), bmhv.model_full])
            {
                return Err(format!("a scalar dimension after the projection: {detail}"));
            }
            // Canonicalize bound barred/colour/spinor dummies and isolated 4D
            // metric squares after confirming no unbarred slots remain, so
            // cancelling terms with distinct process-local dummy names always
            // combine deterministically (independent of DUMMYCOUNTER), while
            // keeping the first surviving original representative so caller
            // dummy labels are not rewritten to internal normal-chart indices.
            let mut g_mons = Vec::new();
            tensor_monomials(group.as_view(), &mut g_mons);
            let mut norm_grouped: HashMap<Atom, (Atom, Atom, Vec<Atom>)> = HashMap::new();
            for (c, m) in g_mons {
                if c.is_zero()
                    || crate::uv::approx::open_slots::vanishes_by_antisymmetry(m.as_view())
                {
                    continue;
                }
                let (ms, cleaned) =
                    crate::uv::approx::open_slots::contract_isolated_metric_squares(
                        &m,
                        bmhv.hat(),
                    );
                if ms.is_zero()
                    || crate::uv::approx::open_slots::vanishes_by_antisymmetry(cleaned.as_view())
                {
                    continue;
                }
                let (sg, nm) = crate::uv::approx::open_slots::bound_normal_form_signed(&cleaned);
                if sg.is_zero() {
                    continue;
                }
                let mut sc = if ms == Atom::num(1) { c } else { c * ms };
                if sg != Atom::num(1) {
                    sc = sc * &sg;
                }
                norm_grouped
                    .entry(nm)
                    .or_insert_with(|| (cleaned, sg, Vec::new()))
                    .2
                    .push(sc);
            }
            let norm_terms: Vec<Atom> = norm_grouped
                .into_iter()
                .filter_map(|(_, (rep, rep_sg, cs))| {
                    let sum = Atom::add_many(cs).expand();
                    if sum.is_zero() {
                        None
                    } else if rep_sg == Atom::num(1) {
                        Some(sum * rep)
                    } else {
                        Some((sum * rep_sg).expand() * rep)
                    }
                })
                .collect();
            if norm_terms.is_empty() {
                continue;
            }
            non_zero.push((full_ports, Atom::add_many(norm_terms)));
        }
        match non_zero.as_slice() {
            [] => Ok(Atom::Zero),
            [(full_ports, group)] => {
                let components = compact_vectors_in_components(group)
                    .map_err(|error| format!("{error}"))?
                    .expand();
                let embedded = self
                    .embed_barred_ports_of(&components, Some(*full_ports))
                    .map_err(|error| format!("{error}"))?;
                Ok(full_slots_in_their_form(&embedded, full_ports, &full_forms, &full))
            }
            groups => Err(format!(
                "{} groups of full ports with a non-zero projection (nothing is certified across port groups)",
                groups.len()
            )),
        }
    }

    /// The direct method's sub-option; `None` for the tagged method and the
    /// conventional scheme.
    pub(crate) fn direct_option(&self) -> Option<DirectOption> {
        match self.kind {
            LorentzKind::Bmhv(bmhv) => bmhv.direct,
            LorentzKind::Conventional => None,
        }
    }

    /// Whether this is the direct method.
    pub(crate) fn is_direct(&self) -> bool {
        self.direct_option().is_some()
    }

    /// The symbol whose name the key guard refuses in a key value: the
    /// model's evanescent tag in both BMHV methods (the direct method produces
    /// no tag, so a symbol named like it in a direct key is a stray one);
    /// `None` for the conventional scheme.
    pub(crate) fn guard_tag(&self) -> Option<Symbol> {
        match self.kind {
            LorentzKind::Conventional => None,
            LorentzKind::Bmhv(bmhv) => Some(bmhv.tag),
        }
    }

    /// Whether this is the BMHV scheme.
    pub(crate) fn is_bmhv(&self) -> bool {
        matches!(self.kind, LorentzKind::Bmhv(_))
    }

    /// The evanescent tag `eta` (BMHV), the variable of the keys `(r, k)`: `r`
    /// is the total power of `eta` of a term (`dh = -2 eta` from closed hatted
    /// lines and the power of `eta` of an admitted coupling, today none).
    pub(crate) fn evanescent_tag(&self) -> Option<Symbol> {
        match self.kind {
            LorentzKind::Conventional => None,
            // the direct method has no tag: keys `(0, k)`
            LorentzKind::Bmhv(bmhv) if bmhv.direct.is_some() => None,
            LorentzKind::Bmhv(bmhv) => Some(bmhv.tag),
        }
    }

    /// The symbols a coupling may not hold once written in the model's input
    /// parameters (BMHV; none for the conventional scheme): the evanescent
    /// tag `eta` and the hatted dimension `dh` (only the forest brings them
    /// into a value; a coupling `gX (1 + eta)` would be counted in the key
    /// index `r` as if the forest had made it), the full dimension (the
    /// model's and GammaLoop's `d`) and the regulator (the model's and
    /// GammaLoop's `epsilon`), which the admission refuses only when they
    /// stand in the coupling's own expression, not in an internal
    /// parameter's.
    pub(crate) fn symbols_refused_in_couplings(&self) -> Vec<Symbol> {
        match self.kind {
            LorentzKind::Conventional => Vec::new(),
            LorentzKind::Bmhv(bmhv) => {
                let mut symbols = vec![
                    bmhv.tag,
                    bmhv.hat(),
                    bmhv.model_full,
                    GS.dim,
                    bmhv.model_epsilon,
                    GS.dim_epsilon,
                ];
                symbols.dedup();
                symbols
            }
        }
    }

    /// The regulator symbols of the scheme (BMHV: the model's and
    /// GammaLoop's `epsilon`; conventional: GammaLoop's).
    pub(crate) fn regulator_symbols(&self) -> Vec<Symbol> {
        match self.kind {
            LorentzKind::Conventional => vec![GS.dim_epsilon],
            LorentzKind::Bmhv(bmhv) => vec![bmhv.model_epsilon, GS.dim_epsilon],
        }
    }

    /// Whether the vacuum integration of one forest node issues its Vakint
    /// terms as separate calls ([`BmhvSchemeSettings::separate_term_calls_above_bytes`]):
    /// BMHV only, at least two terms, and `numerator_bytes` (the terms'
    /// numerators after tensor reduction, together) at the threshold or above.
    /// The conventional scheme never does.
    pub(crate) fn separate_term_calls(&self, terms: usize, numerator_bytes: usize) -> bool {
        match self.kind {
            LorentzKind::Conventional => false,
            LorentzKind::Bmhv(bmhv) => {
                terms >= 2
                    && bmhv
                        .separate_term_calls_above_bytes
                        .is_some_and(|threshold| numerator_bytes >= threshold)
            }
        }
    }

    /// Whether the vacuum integration hides loop-free coefficients behind
    /// aliases ([`BmhvSchemeSettings::alias_loop_coefficients`]). BMHV only.
    pub(crate) fn alias_loop_coefficients(&self) -> bool {
        match self.kind {
            LorentzKind::Conventional => false,
            LorentzKind::Bmhv(bmhv) => bmhv.alias_loop_coefficients,
        }
    }

    /// The space of the true external objects ([`BmhvSchemeSettings::external_space`]; the conventional scheme is
    /// `d_dimensional`).
    pub(crate) fn external_space(&self) -> crate::uv::external_space::ExternalSpace {
        match self.kind {
            LorentzKind::Conventional => crate::uv::external_space::ExternalSpace::DDimensional,
            LorentzKind::Bmhv(bmhv) => bmhv.external_space,
        }
    }

    /// The projector of `graph`'s true external objects when the scheme is BMHV with the four-dimensional external
    /// space; `None` otherwise.
    pub(crate) fn external_projector(
        &self,
        graph: &crate::graph::Graph,
    ) -> Option<crate::uv::external_space::ExternalProjector> {
        match self.kind {
            LorentzKind::Bmhv(bmhv)
                if bmhv.external_space == crate::uv::external_space::ExternalSpace::FourDimensional =>
            {
                Some(crate::uv::external_space::ExternalProjector::of_graph(
                    graph,
                    &[bmhv.model_full, GS.dim],
                    bmhv.hat(),
                ))
            }
            _ => None,
        }
    }

    /// The projector of the given true external edges and half-edges under this BMHV scheme, whatever its external
    /// space: `P_ext` of a FULL run's keys outside the engine
    /// ([`crate::uv::external_space::projector_of_legs`]); `None` for the conventional scheme.
    pub(crate) fn projector_of(
        &self,
        edges: std::collections::BTreeSet<i64>,
        hedges: std::collections::BTreeSet<i64>,
    ) -> Option<crate::uv::external_space::ExternalProjector> {
        match self.kind {
            LorentzKind::Bmhv(bmhv) => Some(crate::uv::external_space::ExternalProjector::new(
                edges,
                hedges,
                &[bmhv.model_full, GS.dim],
                bmhv.hat(),
            )),
            LorentzKind::Conventional => None,
        }
    }

    /// The most slots a prefactor may have for the open-slot path
    /// ([`BmhvSchemeSettings::open_slot_threshold`]; `0`: none takes it).
    /// BMHV only (conventional: `0`).
    pub(crate) fn open_slot_threshold(&self) -> usize {
        match self.kind {
            LorentzKind::Conventional => 0,
            LorentzKind::Bmhv(bmhv) => bmhv.open_slot_threshold,
        }
    }

    pub(crate) fn max_split_gammas(&self) -> usize {
        match self.kind {
            LorentzKind::Conventional => usize::MAX,
            LorentzKind::Bmhv(bmhv) => bmhv.max_split_gammas,
        }
    }

    /// The roles of insertion vertices (ghost number one).
    pub(crate) fn insertion_roles(&self) -> BTreeSet<String> {
        self.insertion_roles.clone()
    }

    /// The node numerator with its Lorentz slots mapped to the forest's
    /// dimensions. Conventional: every `mink(*, i)` becomes `mink(d, i)`.
    /// BMHV: only the model's full dimension becomes `d` (also as a scalar),
    /// the model's regulator becomes GammaLoop's `epsilon`; barred `mink(4)`
    /// and hatted `mink(dh)` slots are kept.
    pub(crate) fn numerator_dimensions(&self, numerator: Atom) -> Atom {
        match self.kind {
            LorentzKind::Conventional => numerator.map_mink_dim(GS.dim),
            LorentzKind::Bmhv(bmhv) => bmhv.mapped(numerator),
        }
    }

    /// The algebra of the local Taylor step. BMHV: metric contraction and dot
    /// products only (no Dirac algebra, no Levi-Civita contraction before
    /// the integration).
    pub(crate) fn local_algebra(&self) -> AlgebraSettings {
        match self.kind {
            LorentzKind::Conventional => conventional_local_algebra(),
            LorentzKind::Bmhv(_) => AlgebraSettings {
                gamma: None,
                epsilon: false,
                contract: AlgebraContraction::Dots,
                ..Default::default()
            },
        }
    }

    /// The algebra applied to the local counterterm before the vacuum
    /// integration. BMHV: no Dirac algebra and no Levi-Civita contraction.
    pub(crate) fn pre_integration_algebra(&self) -> AlgebraSettings {
        match self.kind {
            LorentzKind::Conventional => conventional_integration_algebra(),
            LorentzKind::Bmhv(_) => AlgebraSettings {
                gamma: None,
                epsilon: false,
                ..Default::default()
            },
        }
    }

    /// Early closed BMHV traces: evaluate closed Dirac fermion traces on the
    /// integrand BEFORE materialisation, expansion, and Vakint tensor
    /// reduction. Controlled by `GAMMALOOP_BMHV_EARLY_TRACES` (default on;
    /// `"0"` disables). Summands refused by `check_split_cost` stay untouched.
    ///
    /// Handles factorized products containing spinor-bearing `Add` vertices
    /// (such as ghost-1 evanescent `Delta1` vertices `Q1*gamma*P_+ + Q2*gamma*g5`
    /// or chiral `B`-fermion vertices `Y_L P_L + Y_R P_R`) by expanding ONLY
    /// the spinor subproduct (plus its 1-to-1 single-factor embedding/vector
    /// partners) while leaving denominators, colour factors, and unexpanded
    /// loop-momentum sums (`Q9 = k1 - k2 + k3 - p`) completely untouched.
    pub(crate) fn closed_traces_first(&self, value: &Atom) -> eyre::Result<Atom> {
        use crate::uv::index_guards::early_traces;
        use idenso::representations::Bispinor;
        static BIS_SYM: std::sync::LazyLock<Symbol> = std::sync::LazyLock::new(|| {
            Bispinor {}
                .to_symbolic([Atom::Zero])
                .get_symbol()
                .unwrap()
        });
        static MINK_SYM: std::sync::LazyLock<Symbol> =
            std::sync::LazyLock::new(|| Minkowski::selfless_symbol());

        let LorentzKind::Bmhv(bmhv) = self.kind else {
            return Ok(value.clone());
        };
        if !early_traces_enabled()
            || (!value.contains_symbol(SPENSO_TAG.trace) && !value.contains_symbol(AGS.gamma))
        {
            return Ok(value.clone());
        }
        // where Idenso refuses a product, the steps below leave it as it is: the question stands before them
        crate::uv::index_guards::opposite_embedding(
            "opposite embedding, closed traces",
            &bmhv.spaces,
            value.as_view(),
        )?;
        let bis = *BIS_SYM;
        let mink = *MINK_SYM;
        let algebra = bmhv.integrated_algebra();

        // Fast Path A: directly evaluate `SPENSO_TAG.trace(...)` nodes in place
        // (strictly outside any `Pow`) via a process-wide memo keyed on `(hat,
        // max_split_gammas, all_labels_renamed_fast(trace))`, using shared
        // typed slot classification and output interface verification.
        let mut current = value.clone();
        if current.contains_symbol(SPENSO_TAG.trace) {
            use spenso::network::parsing::ParseState;
            use spenso::structure::abstract_index::AbstractIndex;
            use spenso::structure::slot::ParseableAind;
            use std::sync::{LazyLock, Mutex};
            static EARLY_TRACE_MEMO: LazyLock<
                Mutex<HashMap<(Symbol, usize, Atom), Option<Atom>>>,
            > = LazyLock::new(|| Mutex::new(HashMap::new()));
            static EARLY_TRACE_BUDGET: crate::uv::approx::open_slots::MemoBudget =
                crate::uv::approx::open_slots::MemoBudget::new();

            let mut trace_count = 0usize;
            current.as_view().visitor(&mut |n| {
                if let AtomView::Fun(f) = n
                    && f.get_symbol() == SPENSO_TAG.trace
                {
                    trace_count += 1;
                    return false;
                }
                !matches!(n, AtomView::Fun(f) if SPENSO_TAG.is_scalar_metadata(f.get_symbol()))
            });
            let term_limit = if trace_count >= 2 {
                early_trace_max_multi_terms_raw()
            } else {
                early_trace_max_terms_raw()
            };

            let dummies = ParseState::<AbstractIndex>::default();
            dummies.reserve_indices(current.as_view());
            let mut any_replaced = false;
            let mut skipped_large_trace = false;

            #[allow(clippy::too_many_arguments)]
            fn replace_traces_outside_pow(
                view: AtomView<'_>,
                bmhv: &BmhvKind,
                algebra: &AlgebraSettings,
                dummies: &ParseState<AbstractIndex>,
                term_limit: usize,
                memo: &Mutex<HashMap<(Symbol, usize, Atom), Option<Atom>>>,
                budget: &crate::uv::approx::open_slots::MemoBudget,
                any_replaced: &mut bool,
                skipped_large_trace: &mut bool,
            ) -> Atom {
                if !view.contains_symbol(SPENSO_TAG.trace) {
                    return view.to_owned();
                }
                match view {
                    // Never rewrite a `trace(...)` sitting under a `Pow`: internal dummies
                    // introduced inside the base would repeat across factors of the power.
                    AtomView::Pow(_) => view.to_owned(),
                    // Nor one in the data of a scalar: they are a label, and `F(trace(..))` is not `F` of its value.
                    AtomView::Fun(fun) if SPENSO_TAG.is_scalar_metadata(fun.get_symbol()) => {
                        view.to_owned()
                    }
                    AtomView::Add(sum) => Atom::add_many(
                        sum.iter()
                            .map(|t| {
                                replace_traces_outside_pow(
                                    t,
                                    bmhv,
                                    algebra,
                                    dummies,
                                    term_limit,
                                    memo,
                                    budget,
                                    any_replaced,
                                    skipped_large_trace,
                                )
                            })
                            .collect::<Vec<_>>(),
                    ),
                    AtomView::Mul(prod) => Atom::mul_many(
                        prod.iter()
                            .map(|f| {
                                replace_traces_outside_pow(
                                    f,
                                    bmhv,
                                    algebra,
                                    dummies,
                                    term_limit,
                                    memo,
                                    budget,
                                    any_replaced,
                                    skipped_large_trace,
                                )
                            })
                            .collect::<Vec<_>>(),
                    ),
                    AtomView::Fun(fun) => {
                        if fun.get_symbol() != SPENSO_TAG.trace {
                            let mut b = symbolica::atom::FunctionBuilder::new(fun.get_symbol());
                            for arg in fun.iter() {
                                b = b.add_arg(replace_traces_outside_pow(
                                    arg,
                                    bmhv,
                                    algebra,
                                    dummies,
                                    term_limit,
                                    memo,
                                    budget,
                                    any_replaced,
                                    skipped_large_trace,
                                ));
                            }
                            return b.finish();
                        }
                        let trace_atom = view.to_owned();
                        if bmhv.check_split_cost(&trace_atom).is_err() {
                            return trace_atom;
                        }
                        let Some(input_open) =
                            crate::uv::approx::open_slots::open_slot_interface(trace_atom.as_view())
                        else {
                            return trace_atom;
                        };
                        let Some((renamed, back)) =
                            crate::uv::approx::open_slots::all_labels_renamed_fast(&trace_atom)
                        else {
                            return trace_atom;
                        };
                        let memo_key = (bmhv.hat(), bmhv.max_split_gammas, renamed.clone());
                        let cached = memo.lock().unwrap().get(&memo_key).cloned();
                        let evaluated: Option<Atom> = match cached {
                            Some(hit) => hit,
                            None => {
                                let cooking = CookSettings::indices()
                                    .with_mode(CookMode::ReversibleEncoding)
                                    .with_representation_payloads(true, true);
                                let computed = cooking
                                    .try_cook(renamed.as_view())
                                    .ok()
                                    .and_then(|cooked| {
                                        bmhv.spaces.evaluate_single_trace(&cooked, algebra)
                                    })
                                    .map(|tr| cooking.uncook(tr.as_view()).expand_num());
                                let bytes = memo_key.2.as_view().get_byte_size()
                                    + computed.as_ref().map_or(0, |a| a.as_view().get_byte_size())
                                    + 128;
                                crate::uv::approx::open_slots::insert_within_budget(
                                    &mut memo.lock().unwrap(),
                                    budget,
                                    memo_key,
                                    computed.clone(),
                                    bytes,
                                );
                                computed
                            }
                        };
                        let Some(val) = evaluated else {
                            return trace_atom;
                        };
                        let out_terms = match val.as_view() {
                            AtomView::Add(a) => a.get_nargs(),
                            _ => 1,
                        };
                        if out_terms > term_limit {
                            *skipped_large_trace = true;
                            return trace_atom;
                        }
                        // Freshen every internal slot label (not in `OPEN_CHART`) to a
                        // globally unique fresh dummy, then restore `OPEN_CHART(k)` back
                        // to the original open labels.
                        let open_set: std::collections::HashSet<AtomView<'_>> =
                            back.iter().map(|(k, _)| k.as_view()).collect();
                        let back_map: HashMap<AtomView<'_>, AtomView<'_>> =
                            back.iter().map(|(k, v)| (k.as_view(), v.as_view())).collect();
                        let mut internal_map: HashMap<Atom, Atom> = HashMap::new();
                        let mut output_has_concrete = false;
                        val.as_view().visitor(&mut |n| {
                            if let AtomView::Fun(f) = n
                                && f.get_nargs() == 2
                                && f.get_symbol().has_tag(&SPENSO_TAG.representation)
                            {
                                let lbl = f.get(1);
                                if crate::uv::approx::open_slots::is_concrete_slot_label(lbl) {
                                    output_has_concrete = true;
                                    return false;
                                }
                                if !open_set.contains(&lbl) {
                                    internal_map
                                        .entry(lbl.to_owned())
                                        .or_insert_with(|| dummies.fresh_index().to_atom());
                                }
                                return false;
                            }
                            true
                        });
                        if output_has_concrete {
                            return trace_atom;
                        }
                        let final_val = if internal_map.is_empty() && back_map.is_empty() {
                            val
                        } else {
                            let int_views: HashMap<AtomView<'_>, AtomView<'_>> = internal_map
                                .iter()
                                .map(|(k, v)| (k.as_view(), v.as_view()))
                                .collect();
                            val.replace_map(|v, _, o| {
                                if let AtomView::Fun(f) = v
                                    && f.get_nargs() == 2
                                    && f.get_symbol().has_tag(&SPENSO_TAG.representation)
                                {
                                    let lbl = f.get(1);
                                    if let Some(&orig) = back_map.get(&lbl) {
                                        **o = symbolica::atom::FunctionBuilder::new(f.get_symbol())
                                            .add_arg(f.get(0))
                                            .add_arg(orig)
                                            .finish();
                                    } else if let Some(&fresh) = int_views.get(&lbl) {
                                        **o = symbolica::atom::FunctionBuilder::new(f.get_symbol())
                                            .add_arg(f.get(0))
                                            .add_arg(fresh)
                                            .finish();
                                    }
                                }
                            })
                        };
                        // Confirm the output open interface after inverse renaming: every non-zero
                        // output summand must preserve every free port's space, allowing only full
                        // Minkowski (`GS.dim` or `bmhv.model_full`) -> `{4, hat}` splitting (never
                        // `4 <-> hat`).
                        let full_dim = Atom::var(GS.dim);
                        let model_full_dim = Atom::var(bmhv.model_full);
                        let regulated_full_dim =
                            Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
                        let hat_dim = Atom::var(bmhv.hat());
                        if !crate::uv::approx::open_slots::trace_output_interface_compatible(
                            &input_open,
                            final_val.as_view(),
                            &[
                                full_dim.as_view(),
                                model_full_dim.as_view(),
                                regulated_full_dim.as_view(),
                            ],
                            hat_dim.as_view(),
                        ) {
                            return trace_atom;
                        }
                        *any_replaced = true;
                        final_val
                    }
                    _ => view.to_owned(),
                }
            }

            let replaced = replace_traces_outside_pow(
                current.as_view(),
                &bmhv,
                &algebra,
                &dummies,
                term_limit,
                &EARLY_TRACE_MEMO,
                &EARLY_TRACE_BUDGET,
                &mut any_replaced,
                &mut skipped_large_trace,
            );
            if any_replaced {
                current = replaced;
            }
            if skipped_large_trace {
                return Ok(current);
            }
        }
        if !current.contains_symbol(AGS.gamma) {
            return Ok(current);
        }

        fn trace_atom_batch(
            expr: &Atom,
            reserve_extra: Option<AtomView<'_>>,
            bmhv: &BmhvKind,
            algebra: &AlgebraSettings,
        ) -> Option<Atom> {
            let summands: Vec<Atom> = match expr.as_view() {
                AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect(),
                _ => vec![expr.clone()],
            };
            let (eligible, kept): (Vec<Atom>, Vec<Atom>) = summands
                .into_iter()
                .partition(|term| bmhv.check_split_cost(term).is_ok());
            if eligible.is_empty() {
                return None;
            }
            let cooking = CookSettings::indices()
                .with_mode(CookMode::ReversibleEncoding)
                .with_representation_payloads(true, true);
            let eligible_atom = Atom::add_many(&eligible);
            // a refusal leaves the text as it is; no record shows it, so it is counted and named in the log
            early_traces::asked();
            let cooked = early_traces::left(cooking.try_cook(eligible_atom.as_view()))?;
            let tensor = early_traces::left(SymbolicTensor::<
                spenso::structure::partial::PartialStructure,
            >::infer(cooked))?;
            let traced = early_traces::left(
                bmhv.spaces
                    .evaluate_closed_traces(&tensor, algebra, reserve_extra)
                    .and_then(|t| t.to_dots()),
            )?;
            if traced.expression() == tensor.expression() {
                return None;
            }
            let uncooked = cooking.uncook(traced.expression().as_view()).expand_num();
            Some(if kept.is_empty() {
                uncooked
            } else {
                uncooked + Atom::add_many(&kept)
            })
        }

        fn collect_mink_labels(view: AtomView<'_>, mink: Symbol, out: &mut std::collections::HashSet<Atom>) {
            view.visitor(&mut |n| {
                if let AtomView::Fun(f) = n
                    && f.get_symbol() == mink
                    && f.get_nargs() == 2
                {
                    out.insert(f.get(1).to_owned());
                    return false;
                }
                true
            });
        }

        fn trace_factorized_mul(
            mul_view: AtomView<'_>,
            full_reserve: AtomView<'_>,
            bmhv: &BmhvKind,
            algebra: &AlgebraSettings,
            bis: Symbol,
            mink: Symbol,
        ) -> Option<Atom> {
            let AtomView::Mul(prod) = mul_view else {
                return None;
            };
            let factors: Vec<AtomView<'_>> = prod.iter().collect();
            let mut spinor_idx: Vec<usize> = Vec::new();
            let mut has_spinor_add = false;
            for (i, &f) in factors.iter().enumerate() {
                if f.contains_symbol(bis) {
                    spinor_idx.push(i);
                    if matches!(f, AtomView::Add(_)) {
                        has_spinor_add = true;
                    }
                }
            }
            if spinor_idx.is_empty() {
                return None;
            }
            // Pull single-factor (non-Add, non-Pow) embedding/metric/vector partners
            // whose Minkowski label appears in spinor_factors and nowhere else among
            // the remaining factors, so `gamma^mu PiBar(mu, x)` -> `gammabar^x` and
            // single-vector slashes resolve cleanly before splitting.
            let mut is_spinor = vec![false; factors.len()];
            for &i in &spinor_idx {
                is_spinor[i] = true;
            }
            let mut spinor_labels: std::collections::HashSet<Atom> =
                std::collections::HashSet::new();
            for &i in &spinor_idx {
                collect_mink_labels(factors[i], mink, &mut spinor_labels);
            }
            // Count occurrences of each Minkowski label in non-spinor factors.
            let mut other_label_counts: HashMap<Atom, usize> = HashMap::new();
            for (i, &f) in factors.iter().enumerate() {
                if is_spinor[i] {
                    continue;
                }
                f.visitor(&mut |n| {
                    if let AtomView::Fun(fun) = n
                        && fun.get_symbol() == mink
                        && fun.get_nargs() == 2
                    {
                        *other_label_counts.entry(fun.get(1).to_owned()).or_insert(0) += 1;
                        return false;
                    }
                    true
                });
            }
            let mut pulled_any = false;
            for (i, &f) in factors.iter().enumerate() {
                if is_spinor[i] {
                    continue;
                }
                let AtomView::Fun(fun) = f else {
                    continue;
                };
                let sym = fun.get_symbol();
                let is_partner_head = sym == BMHV.bar
                    || sym == BMHV.hat
                    || sym.has_tag(&SPENSO_TAG.rank1);
                if !is_partner_head {
                    continue;
                }
                let mut flabels: std::collections::HashSet<Atom> = std::collections::HashSet::new();
                collect_mink_labels(f, mink, &mut flabels);
                if !flabels.is_empty()
                    && flabels
                        .iter()
                        .any(|l| spinor_labels.contains(l) && other_label_counts.get(l) == Some(&1))
                {
                    is_spinor[i] = true;
                    pulled_any = true;
                }
            }
            // Only expand spinor_part when it contains a spinor Add (or we isolated a clean
            // subproduct away from denominators/unexpanded sums). Decline if any pulled spinor
            // factor contains a `Pow` holding a spinor/Minkowski slot or gamma matrix: expanding a
            // `Pow` alongside a spinor `Add` can duplicate internal dummies.
            let mut has_spinor_pow = false;
            for (i, &f) in factors.iter().enumerate() {
                if is_spinor[i] {
                    f.visitor(&mut |node| {
                        if let AtomView::Pow(p) = node {
                            let (b, _) = p.get_base_exp();
                            if b.contains_symbol(bis) || b.contains_symbol(AGS.gamma) {
                                has_spinor_pow = true;
                            } else if b.contains_symbol(mink) {
                                b.visitor(&mut |inner| {
                                    if let AtomView::Fun(fun) = inner
                                        && fun.get_symbol() == mink
                                        && fun.get_nargs() == 2
                                    {
                                        has_spinor_pow = true;
                                        return false;
                                    }
                                    !has_spinor_pow
                                });
                            }
                        }
                        !has_spinor_pow
                    });
                }
            }
            if has_spinor_pow {
                return None;
            }
            let mut est_terms: usize = 1;
            let mut spinor_atoms: Vec<Atom> = Vec::new();
            let mut other_atoms: Vec<Atom> = Vec::new();
            for (i, &f) in factors.iter().enumerate() {
                if is_spinor[i] {
                    if let AtomView::Add(a) = f {
                        est_terms = est_terms.saturating_mul(a.get_nargs());
                    }
                    spinor_atoms.push(f.to_owned());
                } else {
                    other_atoms.push(f.to_owned());
                }
            }
            if !has_spinor_add && other_atoms.is_empty() && !pulled_any {
                return None;
            }
            if est_terms > 128 {
                return None;
            }
            let spinor_prod = Atom::mul_many(spinor_atoms);
            let spinor_expanded = if has_spinor_add {
                // a refusal is kept for the end of the node: this walk has no error to hand on
                let _ = crate::uv::index_guards::multiplied_out(
                    "factors with traces",
                    spinor_prod.as_view(),
                );
                spinor_prod.expand()
            } else {
                spinor_prod
            };
            let traced = trace_atom_batch(&spinor_expanded, Some(full_reserve), bmhv, algebra)?;
            if other_atoms.is_empty() {
                Some(traced)
            } else {
                Some(traced * Atom::mul_many(other_atoms))
            }
        }

        // Walk top-level sums / factorized products, extracting and tracing
        // spinor subproducts (including spinor-Add vertices like Delta1)
        // without expanding denominators or loop-momentum sums. Threads
        // `extra_reserve` across factors of any `Mul` so two separately traced
        // `Add` factors in one product can never receive identical fresh dummy
        // indices.
        fn walk_trace(
            view: AtomView<'_>,
            extra_reserve: &mut Atom,
            bmhv: &BmhvKind,
            algebra: &AlgebraSettings,
            bis: Symbol,
            mink: Symbol,
        ) -> Option<Atom> {
            if !view.contains_symbol(AGS.gamma) {
                return None;
            }
            match view {
                AtomView::Add(sum) => {
                    let mut changed = false;
                    let mut out = Vec::with_capacity(sum.get_nargs());
                    for term in sum.iter() {
                        if let Some(t) =
                            walk_trace(term, extra_reserve, bmhv, algebra, bis, mink)
                        {
                            changed = true;
                            out.push(t);
                        } else {
                            out.push(term.to_owned());
                        }
                    }
                    changed.then(|| Atom::add_many(out))
                }
                AtomView::Mul(_) => {
                    if let Some(traced) = trace_factorized_mul(
                        view,
                        extra_reserve.as_view(),
                        bmhv,
                        algebra,
                        bis,
                        mink,
                    ) {
                        *extra_reserve = extra_reserve.clone() + traced.clone();
                        return Some(traced);
                    }
                    // Also recurse into any Add factor inside a Mul that holds its own
                    // self-contained closed trace (e.g. `1/den * (trace1 + trace2)`), reserving
                    // each traced factor's newly allocated dummies before tracing subsequent
                    // factors of the same product.
                    let AtomView::Mul(prod) = view else {
                        unreachable!()
                    };
                    let mut changed = false;
                    let mut out = Vec::with_capacity(prod.get_nargs());
                    for f in prod.iter() {
                        if matches!(f, AtomView::Add(_)) && f.contains_symbol(AGS.gamma) {
                            if let Some(t) =
                                walk_trace(f, extra_reserve, bmhv, algebra, bis, mink)
                            {
                                *extra_reserve = extra_reserve.clone() + t.clone();
                                changed = true;
                                out.push(t);
                                continue;
                            }
                        }
                        out.push(f.to_owned());
                    }
                    changed.then(|| Atom::mul_many(out))
                }
                _ => None,
            }
        }

        let mut reserve_acc = current.clone();
        if let Some(traced) = walk_trace(
            current.as_view(),
            &mut reserve_acc,
            &bmhv,
            &algebra,
            bis,
            mink,
        ) {
            return Ok(traced);
        }
        // Fallback: try whole-expression batch trace for flat expressions.
        Ok(trace_atom_batch(&current, None, &bmhv, &algebra).unwrap_or(current))
    }

    /// A numerator of a vacuum term (in Vakint's names) before Vakint's
    /// topology canonicalization. Conventional: unchanged. BMHV: every loop
    /// momentum carried into the full space ([`embed_loop_momenta`]), then
    /// every other object with a slot that is not `d` aliased into `aliases`
    /// ([`alias_spectators`]).
    pub(crate) fn before_canonicalize(
        &self,
        numerator: Atom,
        aliases: &mut SpectatorAliases,
    ) -> eyre::Result<Atom> {
        match self.kind {
            LorentzKind::Conventional => Ok(numerator),
            LorentzKind::Bmhv(bmhv) => {
                let before = spenso::structure::abstract_index::dummy_counter();
                let embedded = embed_loop_momenta(&bmhv.spaces, numerator)?;
                crate::uv::index_guards::copies("embed_loop_momenta", embedded.as_view(), &|label| {
                    idenso::index_watch::spenso_dummy(label).is_some_and(|n| n >= before)
                })?;
                Ok(alias_spectators(&embedded, aliases)?)
            }
        }
    }

    /// The integrated value with the objects of `aliases` restored (before
    /// `Integrated::restore_numerator`, which renames Vakint's momenta and
    /// metrics back and keeps the barred and hatted slots).
    pub(crate) fn restore_spectators(&self, integrated: Atom, aliases: &SpectatorAliases) -> Atom {
        aliases.restore(integrated)
    }

    /// A loop-free prefactor of the BMHV pipeline through the scheme's
    /// algebra ([`BmhvKind::reduce_after_integration`]: distinct structures,
    /// the split guard, Idenso's BMHV algebra, `d -> 4 - 2 eps`,
    /// `dh -> -2 eta`). Conventional: refused (the pipeline is BMHV's).
    #[track_caller]
    pub(crate) fn reduce_prefactor(&self, prefactor: &Atom) -> eyre::Result<Atom> {
        let _frame = idenso::index_watch::word_powers::frame("reduce_prefactor");
        idenso::index_watch::word_powers::sums("reduce_prefactor", prefactor.as_view());
        match self.kind {
            LorentzKind::Bmhv(bmhv) => {
                bmhv.reduce_after_integration(prefactor, false)
                    .map_err(|error| {
                        let text = prefactor.to_canonical_string();
                        let cut: String = text.chars().take(3000).collect();
                        error.wrap_err(format!("the scheme's algebra on the prefactor {cut}"))
                    })
            }
            LorentzKind::Conventional => {
                Err(eyre::eyre!("the prefactor pipeline is the BMHV scheme's"))
            }
        }
    }

    /// Independent, non-memoised reference reduction of `prefactor` used by
    /// `GAMMALOOP_BMHV_CHECK_ALGEBRA=1`.
    #[track_caller]
    pub(crate) fn reduce_prefactor_independent(&self, prefactor: &Atom) -> eyre::Result<Atom> {
        let _frame = idenso::index_watch::word_powers::frame("reduce_prefactor_independent");
        match self.kind {
            LorentzKind::Bmhv(bmhv) => bmhv
                .reduce_after_integration_independent(prefactor)
                .map_err(|error| {
                    let text = prefactor.to_canonical_string();
                    let cut: String = text.chars().take(3000).collect();
                    error.wrap_err(format!(
                        "independent reference algebra on the prefactor {cut}"
                    ))
                }),
            LorentzKind::Conventional => {
                Err(eyre::eyre!("the prefactor pipeline is the BMHV scheme's"))
            }
        }
    }

    /// [`BmhvKind::reduce_prefactor_unregulated`]. Conventional: refused.
    #[track_caller]
    pub(crate) fn reduce_prefactor_unregulated(
        &self,
        prefactor: &Atom,
    ) -> eyre::Result<Vec<(Atom, Atom)>> {
        let _frame = idenso::index_watch::word_powers::frame("reduce_prefactor_unregulated");
        match self.kind {
            LorentzKind::Bmhv(bmhv) => {
                bmhv.reduce_prefactor_unregulated(prefactor)
                    .map_err(|error| {
                        let text = prefactor.to_canonical_string();
                        let cut: String = text.chars().take(3000).collect();
                        error.wrap_err(format!("the scheme's algebra on the prefactor {cut}"))
                    })
            }
            LorentzKind::Conventional => {
                Err(eyre::eyre!("the prefactor pipeline is the BMHV scheme's"))
            }
        }
    }

    /// [`BmhvKind::reduce_lorentz_monomial_cached`]. Conventional: refused.
    #[track_caller]
    pub(crate) fn reduce_lorentz_monomial_cached(
        &self,
        monomial: &Atom,
    ) -> eyre::Result<(Atom, std::sync::Arc<Vec<(Atom, Atom)>>)> {
        let _frame = idenso::index_watch::word_powers::frame("reduce_lorentz_monomial_cached");
        match self.kind {
            LorentzKind::Bmhv(bmhv) => {
                let algebra = bmhv.integrated_algebra();
                bmhv.reduce_lorentz_monomial_cached(monomial, &algebra)
                    .map_err(|error| {
                        let text = monomial.to_canonical_string();
                        let cut: String = text.chars().take(3000).collect();
                        error.wrap_err(format!("the scheme's algebra on the prefactor {cut}"))
                    })
            }
            LorentzKind::Conventional => {
                Err(eyre::eyre!("the prefactor pipeline is the BMHV scheme's"))
            }
        }
    }

    /// [`BmhvKind::open_slot_algebra`] (the open-slot pipeline of
    /// [`crate::uv::approx::open_slots`]). Conventional: refused.
    #[track_caller]
    pub(crate) fn open_slot_algebra(&self, monomial: &Atom) -> eyre::Result<Atom> {
        let _frame = idenso::index_watch::word_powers::frame("open_slot_algebra");
        match self.kind {
            LorentzKind::Bmhv(bmhv) => bmhv.open_slot_algebra(monomial).map_err(|error| {
                let text = monomial.to_canonical_string();
                let cut: String = text.chars().take(3000).collect();
                error.wrap_err(format!(
                    "the scheme's algebra on the open-slot prefactor {cut}"
                ))
            }),
            LorentzKind::Conventional => {
                Err(eyre::eyre!("the prefactor pipeline is the BMHV scheme's"))
            }
        }
    }

    /// The check mode's second stage ([`crate::uv::approx::prefactor`]):
    /// the scheme's integrated algebra with Idenso's colour algebra added
    /// (closed colour traces evaluated), on a value that the scheme's algebra
    /// alone leaves nonzero. Never on the engine's values. Conventional:
    /// refused.
    #[track_caller]
    pub(crate) fn colour_reduced(&self, value: &Atom) -> eyre::Result<Atom> {
        let _frame = idenso::index_watch::word_powers::frame("colour_reduced");
        match self.kind {
            LorentzKind::Bmhv(bmhv) => {
                let mut algebra = bmhv.integrated_algebra();
                algebra.color = Some(idenso::color::ColorSimplifySettings::default());
                crate::uv::approx::integrated::simplify(value, &algebra)
            }
            LorentzKind::Conventional => {
                Err(eyre::eyre!("the prefactor pipeline is the BMHV scheme's"))
            }
        }
    }

    /// [`BmhvKind::regulate_reduced`]; conventional: refused.
    pub(crate) fn regulate_reduced(&self, reduced: &Atom) -> eyre::Result<Atom> {
        match self.kind {
            LorentzKind::Bmhv(bmhv) => Ok(bmhv.regulate_reduced(reduced)),
            LorentzKind::Conventional => {
                Err(eyre::eyre!("the prefactor pipeline is the BMHV scheme's"))
            }
        }
    }

    /// The hatted dimension symbol `dh` of the scheme (BMHV), `None` otherwise
    /// (the dimension of the hatted Minkowski slots; `crate::uv::exact_zero`
    /// reads keys with it).
    pub(crate) fn hatted_dimension(&self) -> Option<Symbol> {
        match self.kind {
            LorentzKind::Bmhv(bmhv) => Some(bmhv.hat()),
            LorentzKind::Conventional => None,
        }
    }

    /// The integrated value after Vakint and the restoration of GammaLoop's
    /// symbols. Conventional: the Clifford and metric reduction of
    /// [`Integrated::reduce_integrated_numerator_with`]; a scalar `d` left after it
    /// is a bug of the reduction (panic).
    ///
    /// BMHV: the integrated value collected by its distinct Dirac and Lorentz
    /// structures ([`collect_structures`]), the split guard on each of them
    /// ([`LorentzError::SplitLimit`]), Idenso's BMHV algebra once per distinct
    /// structure (rule alpha, the barred Levi-Civita pairs) with the scalar
    /// coefficients multiplied back, the scalar `d` as `4 - 2 epsilon`, then
    /// the hatted dimension of every closed hatted cycle as `-2 eta`
    /// ([`BmhvKind::reduce_after_integration`]); the compact vectors that the
    /// algebra leaves in an embedding or a Levi-Civita tensor are written in
    /// components ([`compact_vectors_in_components`]), so that the UV
    /// rescaling of an enclosing subgraph reaches them.
    #[track_caller]
    pub(crate) fn after_integration(&self, integrated: Atom) -> eyre::Result<Atom> {
        let _frame = idenso::index_watch::word_powers::frame("after_integration");
        idenso::index_watch::word_powers::sums("after_integration", integrated.as_view());
        match self.kind {
            LorentzKind::Bmhv(bmhv) => {
                compact_vectors_in_components(&bmhv.reduce_after_integration(&integrated, true)?)
            }
            LorentzKind::Conventional => {
                let res = Integrated::reduce_integrated_numerator_with(
                    &integrated,
                    &self.pre_integration_algebra(),
                )?;
                if res
                    .replace(GS.dim)
                    .max_level(0)
                    .match_iter()
                    .next()
                    .is_some()
                {
                    panic!(
                        "The t_arg should not contain dim after expansion, found {}",
                        res
                    );
                }
                Ok(res)
            }
        }
    }

    /// [`crate::uv::open_contractions::settle`] alone on a value of the direct method, with the algebra and the
    /// dimensions of [`Self::after_integration`] but without the algebra that runs before it there.
    #[cfg(test)]
    pub(crate) fn settled(&self, value: Atom) -> eyre::Result<Atom> {
        let LorentzKind::Bmhv(bmhv) = self.kind else {
            return Err(eyre::eyre!("the settlement is the BMHV scheme's"));
        };
        let settled =
            crate::uv::open_contractions::settle(value, bmhv.hat(), &bmhv.integrated_algebra())?;
        Ok(bmhv.tag_hatted_cycles(&Integrated::dimensionally_regularized(&settled)))
    }

    /// The keys `(r, k)` of a forest evaluation in the scheme's canonical
    /// form, zero keys dropped: the form in which a BMHV evaluation writes its
    /// keys and element values, and on which the checks of the records are
    /// evaluated (C1, C12). Conventional: unchanged (the same map). BMHV:
    /// every key through [`BmhvKind::canonical`], so that keys equal as values
    /// are equal as expressions whatever the dummy labels of the run, and a
    /// term that cancels only once the embedding pairs and dummies are
    /// identified (an auxiliary mass, a logarithm) is gone; a scalar dimension
    /// left by the algebra is refused (`DimensionAtTruncation`), never
    /// rewritten.
    #[track_caller]
    pub(crate) fn canonical_keys(
        &self,
        keys: &BTreeMap<(u32, u32), Atom>,
    ) -> eyre::Result<BTreeMap<(u32, u32), Atom>> {
        let _frame = idenso::index_watch::word_powers::frame("canonical_keys");
        Ok(self.canonical_keys_with_symbolic_colour(keys)?.0)
    }

    /// [`Self::canonical_keys`] and, beside them, the same keys BEFORE the
    /// numeric step of the colour group (`bmhv_blocks/2`: every group
    /// invariant written as its number for the model's SU(N) by
    /// [`crate::uv::blocks::numeric_group_invariants`], the last step): the
    /// symbolic values (`cas`, `idx`, `gram`, ...) for display only, never
    /// canonical, never compared; zero symbolic keys dropped. Conventional:
    /// the keys twice.
    pub(crate) fn canonical_keys_with_symbolic_colour(
        &self,
        keys: &BTreeMap<(u32, u32), Atom>,
    ) -> eyre::Result<CanonicalAndSymbolic> {
        let (canonical, symbolic, _) = self.canonical_keys_reporting(keys)?;
        Ok((canonical, symbolic))
    }

    /// [`Self::canonical_keys_with_symbolic_colour`] and, per key, what the
    /// key writer left uncovered (the same lists it logs as warnings): the
    /// colour signatures `colour_in_basis` names (a colour factor kept as
    /// written) and the full Minkowski slots outside the building blocks
    /// (`blocks::uncovered`); keys with neither are not listed. The values
    /// are the same as those of [`Self::canonical_keys_with_symbolic_colour`]
    /// (one code path).
    #[track_caller]
    pub(crate) fn canonical_keys_reporting(
        &self,
        keys: &BTreeMap<(u32, u32), Atom>,
    ) -> eyre::Result<CanonicalReported> {
        let _frame = idenso::index_watch::word_powers::frame("canonical_keys_reporting");
        let LorentzKind::Bmhv(bmhv) = self.kind else {
            return Ok((keys.clone(), keys.clone(), Vec::new()));
        };
        let dimensions = self.scalar_dimensions();
        let mut canonical = BTreeMap::new();
        let mut symbolic = BTreeMap::new();
        let mut report = Vec::new();
        for (key, value) in keys {
            idenso::index_watch::word_powers::sums("C, canonical_keys", value.as_view());
            let value = bmhv
                .canonical(value)
                .map_err(|error| error.wrap_err("the canonical form of a key"))?;
            // building blocks (`bmhv_blocks/2`): every full external object
            // by its barred and hatted parts, then the canonical form again
            // (skipped when zero or when `split_full` changed nothing: a
            // second canonical form of a finished text is the first; what is
            // not finished is refused below).
            let value = if value.is_zero() {
                value
            } else {
                let split = crate::uv::blocks::split_full(&value, GS.dim, bmhv.hat());
                crate::uv::index_guards::pending()?;
                if split == value {
                    value
                } else {
                    bmhv.canonical(&split)
                        .map_err(|error| error.wrap_err("the key in building blocks"))?
                }
            };
            // the colour factor of every term in a basis of its open slots
            let colour = match bmhv.colour {
                Some(group) => Some(group),
                None if crate::uv::blocks::holds_colour_slot(&value) => {
                    return Err(eyre::Report::new(LorentzError::Colour(
                        crate::uv::blocks::ColourError::NoGroup,
                    )));
                }
                None => None,
            };
            let (value, colour_uncovered) = match colour {
                Some(group) => crate::uv::blocks::colour_in_basis(&value, group)?,
                None => (value, Vec::new()),
            };
            if !colour_uncovered.is_empty() {
                tracing::warn!(
                    key = ?key,
                    signatures = ?colour_uncovered,
                    "a key holds colour factors without a basis here (kept as written)"
                );
            }
            let uncovered = crate::uv::blocks::uncovered(&value, GS.dim);
            if !uncovered.is_empty() {
                tracing::warn!(
                    key = ?key,
                    uncovered = ?uncovered,
                    "a key holds full Minkowski slots outside the building blocks"
                );
            }
            if !colour_uncovered.is_empty() || !uncovered.is_empty() {
                report.push(UncoveredKey {
                    key: *key,
                    colour: colour_uncovered.clone(),
                    minkowski: uncovered.clone(),
                });
            }
            // the blocks, then the summed labels renumbered without the gaps the
            // contractions of the blocks leave (a fixed point on written keys)
            let value = crate::uv::blocks::convert_idenso_levi_civita(&value);
            crate::uv::index_guards::before_the_blocks(&bmhv.spaces, value.as_view())?;
            let value = crate::uv::blocks::compact_summed_labels(
                &crate::uv::blocks::written_blocks(&value),
            )?;
            if let Some(detail) = scalar_dimension_in(&value, &dimensions) {
                return Err(eyre::Report::new(DimensionAtTruncation {
                    site: "canonical_keys",
                    detail,
                }));
            }
            // no written key holds a closed sum that is not a number, and none hides a dimension in a contraction (direct
            // method)
            crate::uv::open_contractions::refuse_closed_sums(&value, bmhv.hat(), "canonical_keys")?;
            if bmhv.direct.is_some() {
                crate::uv::open_contractions::refuse_open(&value, bmhv.hat(), "canonical_keys")?;
            }
            // THE LAST STEP: every group invariant as its number for the
            // model's SU(N); the value before it is kept for display
            let numeric = match colour {
                Some(group) => crate::uv::blocks::numeric_group_invariants(&value, group)
                    .map_err(|error| eyre::Report::new(LorentzError::Colour(error)))?,
                None => value.clone(),
            };
            if !value.is_zero() {
                symbolic.insert(*key, value);
            }
            if !numeric.is_zero() {
                idenso::index_watch::word_powers::sums("a key, written", numeric.as_view());
                canonical.insert(*key, numeric);
            }
        }
        Ok((canonical, symbolic, report))
    }

    /// The form in which [`Self::canonical_keys`] writes keys, as the records
    /// name it (`ForestEvaluation::key_form`): conventional, the keys as
    /// written ([`KeyForm::Raw`]); the tagged method,
    /// [`KeyForm::BMHV_BLOCKS`]; the direct method, [`KeyForm::BMHV_DIRECT`]
    /// (the same writer); a version changes with every change of the written
    /// form of `BmhvKind::canonical`.
    pub(crate) fn key_form(&self) -> KeyForm {
        match self.kind {
            LorentzKind::Conventional => KeyForm::Raw,
            LorentzKind::Bmhv(bmhv) if bmhv.direct.is_some() => KeyForm::BMHV_DIRECT,
            LorentzKind::Bmhv(_) => KeyForm::BMHV_BLOCKS,
        }
    }

    /// The scalar dimension symbols that must be gone before any expansion
    /// in `epsilon` (the truncation guard). Conventional: `[d]`.
    pub(crate) fn scalar_dimensions(&self) -> Vec<Symbol> {
        match self.kind {
            LorentzKind::Conventional => vec![GS.dim],
            LorentzKind::Bmhv(bmhv) => vec![GS.dim, bmhv.hat()],
        }
    }

    /// The Laurent series in `epsilon` of an integrated value to `depth`,
    /// behind the truncation guard over [`Self::scalar_dimensions`]: a scalar
    /// `d` is rewritten as `4 - 2 epsilon` first, and any scalar dimension
    /// symbol left after that is refused (`DimensionAtTruncation`).
    pub(crate) fn epsilon_series(
        &self,
        integrated: &Atom,
        depth: usize,
    ) -> eyre::Result<Series<AtomField>> {
        series_guarded(integrated, depth, &self.scalar_dimensions())
    }

    /// The Vakint settings of the vacuum integrals of one forest node whose
    /// children have `child_loops` loops, from the wood's settings `wood`.
    /// Conventional: `None` (the wood's settings, `L + 1` terms for every
    /// node). BMHV, where every node takes the pole part: the wood's number of
    /// terms less `child_loops`, so that the node asks Vakint for its own
    /// result to the same absolute order of `epsilon` whatever the split
    /// between children and cograph: the children's poles sit in the
    /// integrand's coefficients and Vakint raises the master orders for them.
    /// With the wood at `L + margin` (`orchestrator::apply_depth_margin`), the
    /// root's integrals are computed through `epsilon^(margin - 1)`: exactly
    /// their poles at margin 0.
    #[cfg(test)]
    pub(crate) fn node_vakint_settings(
        &self,
        wood: &vakint::VakintSettings,
        child_loops: usize,
    ) -> Option<vakint::VakintSettings> {
        self.node_vakint_settings_at(wood, child_loops, false)
    }

    /// The node settings (as `node_vakint_settings`) of a pair whose current node may be the
    /// coloured top of a ghost-number-one graph (`ghost_one_root`). Direct method, option A: such a
    /// pair gets one more term, so that the root keeps its product of coefficient and integral
    /// through `epsilon^0` (the cut of `restore` and Vakint's depth both read the node's number of
    /// terms); every other pair, and every pair of the tagged method, is unchanged.
    pub(crate) fn node_vakint_settings_at(
        &self,
        wood: &vakint::VakintSettings,
        child_loops: usize,
        ghost_one_root: bool,
    ) -> Option<vakint::VakintSettings> {
        match self.kind {
            LorentzKind::Conventional => None,
            LorentzKind::Bmhv(bmhv) => {
                let mut node = wood.clone();
                node.number_of_terms_in_epsilon_expansion -=
                    i64::try_from(child_loops).unwrap_or(i64::MAX);
                if ghost_one_root && bmhv.direct == Some(DirectOption::A) {
                    node.number_of_terms_in_epsilon_expansion += 1;
                }
                Some(node)
            }
        }
    }

    /// The projected constant `P c` of a coloured element or of a
    /// ghost-number-one root: Idenso's physical projection
    /// ([`BmhvSpaces::physical_projection`]: a term with a hatted external
    /// object vanishes, every full slot becomes barred, a summed full or
    /// hatted index is refused as `OpenDummy`) of `constant`, the `epsilon^0`
    /// coefficient of a node's value after its own integration and algebra.
    /// Never applied to a pole. Direct method only.
    ///
    /// `P` is linear and acts TERM BY TERM: the terms of a constant carry an
    /// open external index in different spaces (full, barred, hatted: `eps P(0,
    /// mink(d, a)) + P(0, mink(dh, a))`), whose sum the tensor inference
    /// refuses as a whole ("tensor summands do not have compatible tensor
    /// interfaces"); each term is inferred and projected alone. The result holds no
    /// compact vector in a head without the `Linear` attribute
    /// ([`compact_vectors_in_components`]).
    #[track_caller]
    pub(crate) fn projected_constant(&self, constant: &Atom) -> eyre::Result<Atom> {
        let _frame = idenso::index_watch::word_powers::frame("projected_constant");
        // the compact vectors the projection's contraction leaves in a head
        // without the `Linear` attribute (the Levi-Civita tensor, an embedding)
        // written in components, as `after_integration` writes the integrated
        // value: a parent's loop momentum must stand as a factor of its own, so
        // that the parent's UV rescaling and the embedding of its loop momenta
        // reach it (a sum or a negated momentum inside `spenso::epsilon` is
        // otherwise corrupted by `embed_in_full_space`)
        crate::uv::index_guards::expand(
            "projected constant",
            compact_vectors_in_components(&self.projected_raw(constant)?)?.as_view(),
        )
    }

    /// [`Self::projected_constant`] before its compact vectors are written in
    /// components (the expanded sum of the projected terms): the component
    /// writing allocates fresh dummies per call, so option C's split sums the
    /// raw projections of its terms first.
    pub(crate) fn projected_raw(&self, constant: &Atom) -> eyre::Result<Atom> {
        idenso::index_watch::word_powers::sums("D, projected_constant", constant.as_view());
        let LorentzKind::Bmhv(bmhv) = self.kind else {
            return Err(eyre::eyre!("the projected constant is the direct method's"));
        };
        if bmhv.direct.is_none() {
            return Err(eyre::eyre!("the projected constant is the direct method's"));
        }
        if constant.is_zero() {
            return Ok(Atom::Zero);
        }
        crate::uv::index_guards::multiplied_out("projected constant", constant.as_view())?;
        // Guard against unregulated scalar dimensions (`d`, `dh`, model full
        // dimension) before grouping by tensor monomial: if any scalar
        // dimension is present, fall back to the exact per-term
        // `physical_projection` loop so scalar-dimension behavior matches the
        // reference identically.
        if scalar_dimension_in(constant, &[GS.dim, bmhv.hat(), bmhv.model_full]).is_some() {
            let expanded = constant.expand();
            if expanded.is_zero() {
                return Ok(Atom::Zero);
            }
            let terms: Vec<AtomView<'_>> = match expanded.as_view() {
                AtomView::Add(sum) => sum.iter().collect(),
                view => vec![view],
            };
            let cooking = CookSettings::indices()
                .with_mode(CookMode::ReversibleEncoding)
                .with_representation_payloads(true, true);
            let mut projected_terms = Vec::with_capacity(terms.len());
            for term in terms {
                let refused = |error: &dyn std::fmt::Display| {
                    crate::uv::index_guards::algebra("physical projection", error)
                };
                let tensor = SymbolicTensor::infer(cooking.try_cook(term)?)
                    .map_err(|error| refused(&error))?;
                let projected = bmhv
                    .spaces
                    .physical_projection(&tensor)
                    .map_err(|error| refused(&error))?;
                projected_terms.push(cooking.uncook(projected.expression().as_view()));
            }
            return Ok(Atom::add_many(&projected_terms).expand());
        }
        let mut has_tensor_add_pow = false;
        constant.as_view().visitor(&mut |node| {
            if let AtomView::Pow(p) = node {
                let (b, _) = p.get_base_exp();
                if matches!(b, AtomView::Add(_)) && holds_tensor(b) {
                    has_tensor_add_pow = true;
                }
            }
            !has_tensor_add_pow
        });
        let source = if has_tensor_add_pow {
            constant.expand()
        } else {
            constant.clone()
        };
        if source.is_zero() {
            return Ok(Atom::Zero);
        }
        let mut raw_monomials = Vec::new();
        tensor_monomials(source.as_view(), &mut raw_monomials);
        let mut by_mono: Vec<(Atom, Vec<Atom>)> = Vec::new();
        let mut mono_idx: HashMap<Atom, usize> = HashMap::new();
        for (c, m) in raw_monomials {
            match mono_idx.get(&m) {
                Some(&pos) => by_mono[pos].1.push(c),
                None => {
                    mono_idx.insert(m.clone(), by_mono.len());
                    by_mono.push((m, vec![c]));
                }
            }
        }
        let mut projected_terms = Vec::with_capacity(by_mono.len());
        for (mono, cs) in by_mono {
            let c_sum = Atom::add_many(cs).expand();
            if c_sum.is_zero() {
                continue;
            }
            let proj = projected_raw_monomial_memo(&bmhv, &mono)?;
            if !proj.is_zero() {
                projected_terms.push(c_sum * proj);
            }
        }
        Ok(Atom::add_many(&projected_terms).expand())
    }

    /// `PiBar`: every open barred index port of a coloured child's projected
    /// constant re-embedded into the parent's full space, TERM BY TERM: in a
    /// term, a `mink(4, l)` slot whose label occurs once (counted with powers,
    /// [`barred_slots`]) becomes `X(mink(4, p)) PiBar(mink(d, l), mink(4, p))`
    /// with `p` = `gammalooprs_uv_direct::port<k>`, `k` counted from 0 in the
    /// term and skipping a label the term already holds (a handful of symbols
    /// in the whole process, and equal terms of different children merge), so
    /// that the parent's full slot `mink(d, l)` contracts with the embedding.
    /// Each embedded term passes the sewing check
    /// ([`Self::refuse_unembedded_barred_port`]) against its projected term.
    /// Compact barred momenta (no label) are left to the Vakint boundary
    /// ([`embed_loop_momenta`]). Direct method only. The engine embeds through
    /// [`Self::projected_and_embedded`]; this form (every open barred port) is
    /// the unit tests'.
    #[cfg(test)]
    pub(crate) fn embed_barred_ports(&self, projected: &Atom) -> eyre::Result<Atom> {
        self.embed_barred_ports_of(projected, None)
    }

    /// `E = PiBar P` of a coloured node's `epsilon^0` coefficient `constant`,
    /// TERM BY TERM: each term is projected (`P`, [`Self::projected_constant`])
    /// and, in each of its projected terms, only the open barred ports whose
    /// slot was FULL (`mink(d, l)`, counted once) in the term before `P` are
    /// re-embedded; a port the term had BARRED before `P` (an external slot the
    /// graph writes barred: chiral QED's photon) stays an open barred port, as
    /// the pole has it. Each embedded term passes the sewing check against its
    /// projected term and that set.
    pub(crate) fn projected_and_embedded(&self, constant: &Atom) -> eyre::Result<Atom> {
        let expanded = crate::uv::index_guards::expand("projected constant", constant.as_view())?;
        crate::uv::index_guards::port_spaces("constant before the projection", expanded.as_view());
        if expanded.is_zero() {
            return Ok(Atom::Zero);
        }
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            view => vec![view],
        };
        let full = Atom::var(GS.dim);
        let mut embedded = Vec::with_capacity(terms.len());
        for term in terms {
            let full_ports: BTreeSet<String> = open_slot_labels(term, &full)?;
            let projected = self.projected_constant(&term.to_owned())?;
            embedded.push(self.embed_barred_ports_of(&projected, Some(&full_ports))?);
        }
        Ok(Atom::add_many(&embedded))
    }

    /// [`Self::embed_barred_ports`] with the labels to embed (`None`: every
    /// open barred port).
    fn embed_barred_ports_of(
        &self,
        projected: &Atom,
        ports: Option<&BTreeSet<String>>,
    ) -> eyre::Result<Atom> {
        let LorentzKind::Bmhv(bmhv) = self.kind else {
            return Err(eyre::eyre!("the re-embedding is the direct method's"));
        };
        if bmhv.direct.is_none() {
            return Err(eyre::eyre!("the re-embedding is the direct method's"));
        }
        let expanded = crate::uv::index_guards::expand("projected constant", projected.as_view())?;
        if expanded.is_zero() {
            return Ok(Atom::Zero);
        }
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            view => vec![view],
        };
        let mut embedded = Vec::with_capacity(terms.len());
        for term in terms {
            let one = Self::embed_barred_ports_of_term(term, ports)?;
            self.refuse_unembedded_barred_port(term, &one, ports)?;
            embedded.push(one);
        }
        Ok(Atom::add_many(&embedded))
    }

    /// [`Self::embed_barred_ports`] of one term (no check): the open barred
    /// ports whose label is in `ports` (`None`: every one).
    fn embed_barred_ports_of_term(
        term: AtomView<'_>,
        ports: Option<&BTreeSet<String>>,
    ) -> Result<Atom, LorentzError> {
        let slots = barred_slots(term)?;
        let open: Vec<Atom> = slots
            .counts
            .into_values()
            .filter(|(slot, count)| *count == 1 && ports.is_none_or(|ports| ports.contains(&slot_label(slot))))
            .map(|(slot, _)| slot)
            .collect();
        let mut embedded = term.to_owned();
        let mut next = 0usize;
        for slot in open {
            let AtomView::Fun(function) = slot.as_view() else {
                continue;
            };
            let label = function
                .iter()
                .nth(1)
                .expect("a slot with a label")
                .to_owned();
            let port = loop {
                let candidate = symbolica::symbol!(format!("gammalooprs_uv_direct::port{next}"));
                next += 1;
                if !embedded.contains_symbol(candidate) {
                    break candidate;
                }
            };
            // an atomic label (a function label is not an index of spenso's slots
            // unless its head carries the index tag)
            let inner = Minkowski {}.to_symbolic([Atom::num(4), Atom::var(port)]);
            let outer = Minkowski {}.to_symbolic([Atom::var(GS.dim), label]);
            embedded = embedded.replace(slot.clone()).with(inner.clone())
                * symbolica::function!(BMHV.bar, outer, inner);
        }
        Ok(embedded)
    }

    /// The sewing check of one term of a coloured child's counterterm:
    /// `embedded` must be the re-embedding of `projected` (one term of the
    /// projected constant). Refused: a barred label occurring once in
    /// `embedded` ([`LorentzError::UnembeddedBarredPort`]); a barred label
    /// occurring more than twice, a `PiHat`, a `PiBar` that is not
    /// `PiBar(mink(d, L), mink(4, p))` once with `p` no slot of `projected`, a
    /// projector already in `projected`, a non-integer power of an object with
    /// a barred slot, or outer labels `L` that are not the open barred labels
    /// of `projected` one for one ([`LorentzError::MalformedEmbedding`]).
    /// Multiplicities are counted with powers (`V(mink(4, x))^2` is a pair; a
    /// power of a projector is read too). THE invariant: the inner ports are
    /// distinct and UNDOING the embedding (each `PiBar` factor removed, its
    /// inner port renamed back to its outer label) gives `projected` itself; so
    /// a crossed, swapped or disconnected attachment is refused
    /// ([`LorentzError::MalformedEmbedding`]). `ports`: the labels that had to
    /// be embedded (those that were full before `P`); an open barred port
    /// outside it was barred before `P` and stays open. `None`: every open
    /// barred port of `projected`.
    pub(crate) fn refuse_unembedded_barred_port(
        &self,
        projected: AtomView<'_>,
        embedded: &Atom,
        ports: Option<&BTreeSet<String>>,
    ) -> Result<(), LorentzError> {
        let malformed = |reason: String| LorentzError::MalformedEmbedding { reason };
        let before = barred_slots(projected)?;
        if before.hat || !before.bars.is_empty() {
            return Err(malformed(format!(
                "the projected constant holds a projector: {projected}"
            )));
        }
        let label_of = |slot: &Atom| -> String {
            match slot.as_view() {
                AtomView::Fun(function) => function
                    .iter()
                    .nth(1)
                    .map(|label| label.to_canonical_string())
                    .unwrap_or_default(),
                _ => String::new(),
            }
        };
        let to_embed = |label: &String| ports.is_none_or(|ports| ports.contains(label));
        let mut expected: Vec<String> = before
            .counts
            .values()
            .filter(|(_, count)| *count == 1)
            .map(|(slot, _)| label_of(slot))
            .filter(|label| to_embed(label))
            .collect();
        expected.sort();
        let after = barred_slots(embedded.as_view())?;
        if after.hat {
            return Err(malformed(format!("a PiHat in the embedding: {embedded}")));
        }
        // a single barred slot is an unembedded port, unless it is one that was
        // barred before `P` (outside `ports`) and the projected term has it open
        if let Some((_, (slot, _))) = after.counts.iter().find(|(key, (slot, count))| {
            *count == 1
                && (to_embed(&label_of(slot))
                    || !before.counts.get(*key).is_some_and(|(_, before)| *before == 1))
        }) {
            return Err(LorentzError::UnembeddedBarredPort {
                port: slot.to_canonical_string(),
            });
        }
        if let Some((_, (slot, count))) = after.counts.iter().find(|(_, (_, count))| *count > 2) {
            return Err(malformed(format!(
                "the barred slot {slot} occurs {count} times in {embedded}"
            )));
        }
        let minkowski = Minkowski::selfless_symbol();
        let is_slot = |view: AtomView<'_>, dimension: &Atom| -> bool {
            matches!(view, AtomView::Fun(slot)
                if slot.get_symbol() == minkowski
                    && slot.get_nargs() == 2
                    && slot.iter().next() == Some(dimension.as_view()))
        };
        let full = Atom::var(GS.dim);
        let four = Atom::num(4);
        let mut outer = Vec::with_capacity(after.bars.len());
        // the embedding undone: the `PiBar` factors removed, then each inner port
        // renamed back to its outer label
        let is_bar = |view: AtomView<'_>| after.bars.iter().any(|(bar, _)| bar.as_view() == view);
        let mut restored = match embedded.as_view() {
            AtomView::Mul(product) => {
                let kept: Vec<AtomView<'_>> = product.iter().filter(|factor| !is_bar(*factor)).collect();
                Atom::mul_many(&kept)
            }
            view if is_bar(view) => Atom::num(1),
            view => view.to_owned(),
        };
        let mut inner_ports = BTreeSet::new();
        for (bar, multiplicity) in &after.bars {
            let AtomView::Fun(function) = bar.as_view() else {
                return Err(malformed(format!("not an embedding: {bar}")));
            };
            let arguments: Vec<AtomView<'_>> = function.iter().collect();
            if *multiplicity != 1
                || arguments.len() != 2
                || !is_slot(arguments[0], &full)
                || !is_slot(arguments[1], &four)
            {
                return Err(malformed(format!(
                    "not an embedding PiBar(mink(d, L), mink(4, p)) once: {bar}"
                )));
            }
            if before
                .counts
                .contains_key(&arguments[1].to_canonical_string())
            {
                return Err(malformed(format!(
                    "the inner port of {bar} is a slot of the projected constant"
                )));
            }
            outer.push(label_of(&arguments[0].to_owned()));
            let inner = arguments[1].to_owned();
            if !inner_ports.insert(inner.to_canonical_string()) {
                return Err(malformed(format!(
                    "the inner port {inner} joins two embeddings in {embedded}"
                )));
            }
            let AtomView::Fun(outer_slot) = arguments[0] else {
                return Err(malformed(format!("not an embedding: {bar}")));
            };
            let label = outer_slot
                .iter()
                .nth(1)
                .expect("a slot with a label")
                .to_owned();
            restored = restored
                .replace(inner)
                .with(Minkowski {}.to_symbolic([Atom::num(4), label]));
        }
        outer.sort();
        if outer != expected {
            return Err(malformed(format!(
                "the embedding joins the full labels {outer:?}; the projected constant's open barred \
                 labels are {expected:?}"
            )));
        }
        if !(&restored - &projected.to_owned()).expand().is_zero() {
            return Err(malformed(format!(
                "the embedding undone is {restored}, not the projected term {projected}: an attachment \
                 is crossed, swapped or disconnected"
            )));
        }
        Ok(())
    }

    /// The numerator record at tag zero (with Dirac traces): `numerator` with
    /// its slots mapped by [`Self::numerator_dimensions`], after the scheme's
    /// algebra of an integrated value without the integration (BMHV: Idenso's
    /// BMHV algebra once, rule alpha, then every scalar `dh` as `-2 eta`), at
    /// `eta = 0`, with every term that holds a hatted object dropped. A full
    /// object stays full (it is not identified with its barred part): a
    /// structure written "full minus barred" keeps its component in the third
    /// subspace (dimension `d - 4 - dh = 2 (eta - eps)`, not evanescent at `eta
    /// = 0`) and does not vanish; Idenso's `physical_projection` maps full onto
    /// barred and would drop that component. Conventional: the mapped
    /// numerator.
    pub(crate) fn numerator_at_tag_zero(&self, numerator: Atom) -> eyre::Result<Atom> {
        let mapped = self.numerator_dimensions(numerator);
        let LorentzKind::Bmhv(bmhv) = self.kind else {
            return Ok(mapped);
        };
        if bmhv.direct.is_some() {
            return Err(eyre::eyre!(
                "the numerator record at tag zero (C3) has no meaning in the direct method"
            ));
        }
        let reduced = crate::uv::approx::integrated::simplify(&mapped, &bmhv.integrated_algebra())?;
        let at_zero = bmhv
            .tag_hatted_cycles(&reduced)
            .replace(Atom::var(bmhv.tag))
            .with(Atom::Zero)
            .expand();
        let terms: Vec<Atom> = match at_zero.as_view() {
            AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect(),
            _ => vec![at_zero.clone()],
        };
        // After the tag, a hatted dimension is left only in a slot (or an
        // embedding) of a hatted object.
        let kept: Vec<Atom> = terms
            .into_iter()
            .filter(|term| !term.contains_symbol(bmhv.hat()))
            .collect();
        Ok(if kept.is_empty() {
            Atom::Zero
        } else {
            Atom::add_many(kept.iter())
        })
    }

    /// The hatted part of `value` (C12 (ii): no hatted object in an ordinary
    /// child), as a value: the terms of its canonical form that
    /// hold the hatted dimension (a `mink(dh)` slot, an embedding `PiHat`, a
    /// scalar `dh`); zero exactly when `value` holds no hatted object.
    ///
    /// The projection reads the value after the scheme's algebra, which
    /// splits every object of `W = V_4 + V_h` written in full (a full gamma
    /// matrix, a slashed vector, a word of full matrices, a free full index
    /// through the embeddings) into its barred and hatted parts. So a hatted
    /// part written without a hatted slot, as "full minus barred" Dirac
    /// matrices, `kslash kslash = k_W^2` or a trace of full matrices, is seen;
    /// hatted terms that cancel as values are not. A bosonic full object
    /// (trace `d`) is not split: in a child in place it lives in
    /// `V = V_4 + V_h + V_r`, where `g - gbar = ghat + g_r` is not a hatted
    /// object (2.10, step (5) of the proof: an evanescent pole
    /// `(k^2 - kbar^2) gbar^{mu nu}` of an ordinary child is untagged in its
    /// parent). Conventional: zero (there is no hatted space).
    pub(crate) fn hatted_part(&self, value: &Atom) -> eyre::Result<Atom> {
        let LorentzKind::Bmhv(bmhv) = self.kind else {
            return Ok(Atom::Zero);
        };
        // Only the hatted dimension, an embedding `PiHat` or a gamma matrix
        // (the one object of `W` that the algebra splits when it is written
        // in full) can carry a hatted part; without them the algebra is not
        // run.
        if !value.contains_symbol(bmhv.hat())
            && !value.contains_symbol(BMHV.hat)
            && !value.contains_symbol(AGS.gamma)
        {
            return Ok(Atom::Zero);
        }
        let canonical = bmhv.canonical(value)?;
        let terms: Vec<AtomView<'_>> = match canonical.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            view => vec![view],
        };
        let hatted: Vec<AtomView<'_>> = terms
            .into_iter()
            .filter(|term| term.contains_symbol(bmhv.hat()) || term.contains_symbol(BMHV.hat))
            .collect();
        Ok(if hatted.is_empty() {
            Atom::Zero
        } else {
            Atom::add_many(&hatted)
        })
    }
}

/// Whether `value` holds an object that the scheme's algebra or the dummy
/// canonicalisation rewrites: a Minkowski slot with an index, a gamma
/// matrix, `gamma5` or a chiral projector, an embedding `PiBar`/`PiHat`, or
/// a Levi-Civita tensor. A value of scalar products (Spenso's `dot` is
/// symmetric and linear) and scalars only is in canonical form once
/// expanded.
fn needs_tensor_algebra(value: AtomView<'_>) -> bool {
    let minkowski = Minkowski::selfless_symbol();
    let heads = [
        AGS.gamma,
        AGS.gamma5,
        AGS.projp,
        AGS.projm,
        BMHV.bar,
        BMHV.hat,
        *EPSILON_SYMBOL,
    ];
    let mut found = false;
    value.visitor(&mut |view| {
        if found {
            return false;
        }
        if let AtomView::Fun(function) = view {
            let symbol = function.get_symbol();
            if heads.contains(&symbol) || (symbol == minkowski && function.get_nargs() >= 2) {
                found = true;
                return false;
            }
        }
        true
    });
    found
}

/// An entry point of the forest at which a Lorentz scheme is admitted
/// ([`UvLorentzScheme::admit`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ForestEntry {
    /// `UVOrchestrator::renormalization_part` (the four-dimensional
    /// renormalization part: `renormalize`, amplitude generation,
    /// `AmplitudeGraph::renormalization_part`).
    RenormalizationPart,
    /// `UVOrchestrator::parametric_integrands` (three-dimensional final
    /// integrands).
    ParametricIntegrands,
    /// The UV forest export of `save` (`ProcessIntegrand::export_uv_forest_graph`).
    Export,
}

impl ForestEntry {
    fn name(self) -> &'static str {
        match self {
            Self::RenormalizationPart => "renormalization_part",
            Self::ParametricIntegrands => "parametric_integrands",
            Self::Export => "export",
        }
    }
}

impl UvLorentzScheme {
    /// The admission of this scheme at an entry point of the forest. The
    /// conventional scheme is admitted at once, before the model is looked
    /// at. A non-conventional scheme is admitted only at the hedge-poset
    /// renormalization part, and only once its kernel exists
    /// ([`LorentzCtx::new`]).
    pub(crate) fn admit(
        &self,
        entry: ForestEntry,
        orchestrator: UVOrchestrator,
        settings: &UVgenerationSettings,
        model: &Model,
    ) -> Result<(), LorentzError> {
        if self.is_conventional() {
            return Ok(());
        }
        match entry {
            ForestEntry::RenormalizationPart => {}
            ForestEntry::ParametricIntegrands => {
                return Err(LorentzError::UnsupportedOrchestrator(format!(
                    "{} (three-dimensional final integrands)",
                    entry.name()
                )));
            }
            ForestEntry::Export => {
                return Err(LorentzError::UnsupportedOrchestrator(format!(
                    "{} of the UV forest",
                    entry.name()
                )));
            }
        }
        if orchestrator != UVOrchestrator::HedgePoset {
            return Err(LorentzError::UnsupportedOrchestrator(format!(
                "{} with orchestrator {orchestrator}",
                entry.name()
            )));
        }
        LorentzCtx::new(settings, model).map(|_| ())
    }

    /// The admission of `graph` under this scheme (after [`Self::admit`] at the
    /// hedge-poset renormalization part). Conventional: admitted at once. BMHV:
    /// RustRed only; the pole-part prescription; every vertex with a vertex
    /// rule; no coupling with a power of `epsilon`; no scalar `d`, `dh` or
    /// `epsilon` in a vertex of a counterterm or insertion role; at most one
    /// insertion vertex; Lorentz slots of the full dimension, `4` or the hatted
    /// dimension only; no index of a line or of an external leg in dimension 4
    /// unless [`BmhvSchemeSettings::barred_line_indices`] is set; no Lorentz or
    /// spinor slot in the data of a declared scalar or below a power that is no
    /// natural number, in the numerator of a vertex or an edge; for the particle of every inner line a propagator in the
    /// model file with the denominator that the mass of the particle asks for, whatever mass the graph gives the line;
    /// projector,
    /// numerator prefactor and overall factor exact scalars without dimension or
    /// tensor; Levi-Civita tensors in `mink(4)` only. The direct method, besides: no coupling of the graph (in a vertex,
    /// edge or global numerator, the projector or the overall factor) whose
    /// expression in the input parameters (internal parameters expanded) holds
    /// the tag, a dimension or the regulator
    /// (`LorentzError::CouplingWithForestSymbol`, after the literal checks).
    /// This is the one admission every direct entry calls: the forest
    /// evaluation ([`crate::uv::evaluation::evaluate_forest`]) and the
    /// orchestrator's renormalization part (before, only the evaluation's key
    /// path refused an expanded coupling). The guard is the direct method's
    /// only (the tagged method's library callers are unchanged); the public
    /// Rust entry `AmplitudeGraph::renormalization_part` refuses the direct
    /// method (`LorentzError::DirectAtLibraryEntry`).
    pub(crate) fn admit_graph(
        &self,
        graph: &Graph,
        model: &Model,
        settings: &UVgenerationSettings,
    ) -> Result<(), LorentzError> {
        let Some(bmhv_settings) = self.bmhv_settings() else {
            return Ok(());
        };
        let ctx = LorentzCtx::new(settings, model)?;
        let refused_in_couplings = if self.direct_option().is_some() {
            ctx.symbols_refused_in_couplings()
        } else {
            Vec::new()
        };
        let LorentzKind::Bmhv(bmhv) = ctx.kind else {
            unreachable!("the BMHV scheme resolves to the BMHV kind");
        };
        admit_bmhv_graph(&bmhv, bmhv_settings, graph, model, settings)?;
        crate::uv::evaluation::refuse_couplings_with_forest_symbols(graph, model, &refused_in_couplings, true).map_err(
            |error| match error.downcast::<LorentzError>() {
                Ok(refusal) => refusal,
                Err(other) => LorentzError::Bmhv(format!("the expansion of the graph's couplings: {other}")),
            },
        )
    }
}

/// The serde name of a vertex role (`tree`, `breaking`, ...).
pub(crate) fn role_name(role: VertexRole) -> String {
    match serde_json::to_value(role) {
        Ok(serde_json::Value::String(name)) => name,
        _ => format!("{role:?}"),
    }
}

/// The barred slots `mink(4, l)` of one term with their multiplicities (a
/// power counts its exponent; a sum inside an argument counts the largest
/// multiplicity of its summands), and the `PiBar` and `PiHat` objects in it
/// (the sewing check of the direct method, [`LorentzCtx::refuse_unembedded_barred_port`]).
#[derive(Default)]
struct BarredSlots {
    /// The slot's canonical text -> (the slot, its multiplicity).
    counts: BTreeMap<String, (Atom, i64)>,
    /// Every `PiBar(..)` object with its multiplicity.
    bars: Vec<(Atom, i64)>,
    /// Whether a `PiHat(..)` occurs.
    hat: bool,
}

/// The label of a slot `mink(dim, label)` (canonical text; empty for another atom).
fn slot_label(slot: &Atom) -> String {
    match slot.as_view() {
        AtomView::Fun(function) => function
            .iter()
            .nth(1)
            .map(|label| label.to_canonical_string())
            .unwrap_or_default(),
        _ => String::new(),
    }
}

/// The labels of the open slots `mink(dimension, l)` of `term` (a label that
/// occurs once, counted with powers as [`barred_slots`] counts).
fn open_slot_labels(term: AtomView<'_>, dimension: &Atom) -> Result<BTreeSet<String>, LorentzError> {
    fn walk(
        view: AtomView<'_>,
        weight: i64,
        dimension: &Atom,
        counts: &mut BTreeMap<String, i64>,
    ) -> Result<(), LorentzError> {
        let minkowski = Minkowski::selfless_symbol();
        match view {
            AtomView::Fun(function) if function.get_symbol() == minkowski => {
                if function.get_nargs() == 2 && function.iter().next() == Some(dimension.as_view()) {
                    *counts.entry(slot_label(&view.to_owned())).or_insert(0) += weight;
                }
                Ok(())
            }
            AtomView::Fun(function) => {
                for argument in function.iter() {
                    walk(argument, weight, dimension, counts)?;
                }
                Ok(())
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                match i64::try_from(exponent) {
                    Ok(n) if n > 0 => walk(base, weight * n, dimension, counts),
                    _ => Ok(()),
                }
            }
            AtomView::Mul(product) => {
                for factor in product.iter() {
                    walk(factor, weight, dimension, counts)?;
                }
                Ok(())
            }
            AtomView::Add(sum) => {
                let mut merged: BTreeMap<String, i64> = BTreeMap::new();
                for summand in sum.iter() {
                    let mut one = BTreeMap::new();
                    walk(summand, weight, dimension, &mut one)?;
                    for (label, count) in one {
                        let entry = merged.entry(label).or_insert(0);
                        *entry = (*entry).max(count);
                    }
                }
                for (label, count) in merged {
                    *counts.entry(label).or_insert(0) += count;
                }
                Ok(())
            }
            _ => Ok(()),
        }
    }
    let mut counts = BTreeMap::new();
    walk(term, 1, dimension, &mut counts)?;
    Ok(counts
        .into_iter()
        .filter(|(_, count)| *count == 1)
        .map(|(label, _)| label)
        .collect())
}

/// The first Minkowski slot of a dimension other than 4 (full or hatted) under
/// a POWER in `term` (`T(mink(dh, e), ..)^n`, `n >= 2`, as Symbolica writes `T
/// T`): its labels occur `n` times, a summed index, but Idenso's projection
/// visits the base of a power once and reads them as free slots. Ordinary
/// summations (two factors) are left to the projection, which refuses them
/// (`OpenDummy`) or contracts them itself (a slashed momentum `gamma^a Q_a`
/// becomes `gamma(.., Q)`). `Err` for a non-integer or negative power of an
/// object with such a slot (not certified). Option C's split.
fn summed_unbarred_slot(term: AtomView<'_>) -> Result<Option<String>, String> {
    let minkowski = Minkowski::selfless_symbol();
    let mut found: Option<Result<String, String>> = None;
    term.visitor(&mut |node| {
        if found.is_some() {
            return false;
        }
        if let AtomView::Pow(power) = node {
            let (base, exponent) = power.get_base_exp();
            let mut slot = None;
            base.visitor(&mut |inner| {
                if slot.is_some() {
                    return false;
                }
                if let AtomView::Fun(function) = inner
                    && function.get_symbol() == minkowski
                {
                    if function.get_nargs() == 2
                        && function.iter().next() != Some(Atom::num(4).as_view())
                    {
                        slot = Some(inner.to_canonical_string());
                    }
                    return false;
                }
                true
            });
            if let Some(slot) = slot {
                let integer = match exponent {
                    AtomView::Num(_) => exponent.to_canonical_string().parse::<i64>().ok(),
                    _ => None,
                };
                found = Some(match integer {
                    Some(n) if n >= 2 => Ok(slot),
                    _ => Err(format!("a power {exponent} of an object with an index slot")),
                });
            }
            return false;
        }
        true
    });
    found.transpose()
}

/// The forms of the full slots of `coefficient`: label (canonical text) ->
/// (the label, the slot's dimension), for every `mink(dim, l)` with `dim` one
/// of `dims`.
fn full_port_forms(coefficient: &Atom, dims: &[&Atom]) -> BTreeMap<String, (Atom, Atom)> {
    let minkowski = Minkowski::selfless_symbol();
    let mut forms = BTreeMap::new();
    coefficient.as_view().visitor(&mut |node| {
        if let AtomView::Fun(function) = node
            && function.get_symbol() == minkowski
        {
            if function.get_nargs() == 2
                && let (Some(dimension), Some(label)) = (function.iter().next(), function.iter().nth(1))
                && dims.iter().any(|dim| dim.as_view() == dimension)
            {
                forms
                    .entry(label.to_canonical_string())
                    .or_insert_with(|| (label.to_owned(), dimension.to_owned()));
            }
            return false;
        }
        true
    });
    forms
}

/// Option C's constant readout: in `embedded` (a projected coefficient whose
/// ports `ports` were re-embedded, `mink(full, l)`), each such full slot
/// written in its form in the coefficient (`forms`), so that the readout's
/// labels are those of the pole readout.
fn full_slots_in_their_form(
    embedded: &Atom,
    ports: &BTreeSet<String>,
    forms: &BTreeMap<String, (Atom, Atom)>,
    full: &Atom,
) -> Atom {
    let minkowski = Minkowski::selfless_symbol();
    let mut out = embedded.clone();
    for port in ports {
        if let Some((label, form)) = forms.get(port)
            && form != full
        {
            out = out
                .replace(symbolica::function!(minkowski, full, label))
                .with(symbolica::function!(minkowski, form, label));
        }
    }
    out
}

/// [`BarredSlots`] of `term`; a non-integer or non-positive power of an object
/// with a barred slot is refused.
fn barred_slots(term: AtomView<'_>) -> Result<BarredSlots, LorentzError> {
    let mut slots = BarredSlots::default();
    collect_barred_slots(term, 1, &mut slots)?;
    Ok(slots)
}

fn has_barred_slot(view: AtomView<'_>) -> bool {
    let minkowski = Minkowski::selfless_symbol();
    let four = Atom::num(4);
    let mut found = false;
    view.visitor(&mut |part| {
        if found {
            return false;
        }
        if let AtomView::Fun(function) = part
            && function.get_symbol() == minkowski
        {
            found = function.get_nargs() == 2 && function.iter().next() == Some(four.as_view());
            return false;
        }
        true
    });
    found
}

fn collect_barred_slots(
    view: AtomView<'_>,
    weight: i64,
    slots: &mut BarredSlots,
) -> Result<(), LorentzError> {
    let minkowski = Minkowski::selfless_symbol();
    match view {
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            if symbol == minkowski {
                if function.get_nargs() == 2
                    && function.iter().next() == Some(Atom::num(4).as_view())
                {
                    let entry = slots
                        .counts
                        .entry(view.to_canonical_string())
                        .or_insert((view.to_owned(), 0));
                    entry.1 += weight;
                }
                return Ok(());
            }
            if symbol == BMHV.hat {
                slots.hat = true;
            }
            if symbol == BMHV.bar {
                slots.bars.push((view.to_owned(), weight));
            }
            for argument in function.iter() {
                collect_barred_slots(argument, weight, slots)?;
            }
            Ok(())
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            // a power of a projector is read as well (`PiHat(..)^2`)
            if !has_barred_slot(base)
                && !base.contains_symbol(BMHV.bar)
                && !base.contains_symbol(BMHV.hat)
            {
                return Ok(());
            }
            let n = i64::try_from(exponent)
                .ok()
                .filter(|n| *n > 0)
                .ok_or_else(|| LorentzError::MalformedEmbedding {
                    reason: format!("the power {view} of an object with a barred slot or a projector"),
                })?;
            collect_barred_slots(base, weight * n, slots)
        }
        AtomView::Mul(product) => {
            for factor in product.iter() {
                collect_barred_slots(factor, weight, slots)?;
            }
            Ok(())
        }
        AtomView::Add(sum) => {
            let mut merged = BarredSlots::default();
            for summand in sum.iter() {
                let mut one = BarredSlots::default();
                collect_barred_slots(summand, weight, &mut one)?;
                for (label, (slot, count)) in one.counts {
                    let entry = merged.counts.entry(label).or_insert((slot, 0));
                    entry.1 = entry.1.max(count);
                }
                merged.bars.extend(one.bars);
                merged.hat |= one.hat;
            }
            for (label, (slot, count)) in merged.counts {
                slots.counts.entry(label).or_insert((slot, 0)).1 += count;
            }
            slots.bars.extend(merged.bars);
            slots.hat |= merged.hat;
            Ok(())
        }
        _ => Ok(()),
    }
}

/// The checks of [`UvLorentzScheme::admit_graph`] under BMHV.
fn admit_bmhv_graph(
    bmhv: &BmhvKind,
    bmhv_settings: &BmhvSchemeSettings,
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
) -> Result<(), LorentzError> {
    let methods = &settings.vakint.evaluation_methods;
    if methods.is_empty() || methods.iter().any(|method| method != "rustred") {
        return Err(LorentzError::InexactVakintMethod(methods.join(", ")));
    }
    let prescription = &settings.renormalization_prescription;
    if bmhv.direct.is_some() {
        // a readout of a forest that was not integrated or not subtracted would read zero for a
        // value never computed
        for (setting, on) in [
            ("generate_integrated = false", settings.generate_integrated),
            ("subtract_uv = false", settings.subtract_uv),
        ] {
            if !on {
                return Err(LorentzError::DirectSkipsForest {
                    setting: setting.to_owned(),
                });
            }
        }
        // The direct method writes the colour itself (`ColouredPolePart` on the
        // supports that hold the source): no role rule, no configured colour, no
        // skipped support.
        for rule in &prescription.overrides {
            if rule.ct_identifier.vertex_roles.is_some()
                || rule.prescription != ApproximationType::PolePart
            {
                return Err(LorentzError::DirectPrescription {
                    setting: format!("override {:?} = {}", rule.ct_identifier, rule.prescription),
                });
            }
        }
    }
    for (name, approximation) in [
        ("log_divergent", prescription.log_divergent),
        (
            "massive_power_divergent",
            prescription.massive_power_divergent,
        ),
        (
            "massless_power_divergent",
            prescription.massless_power_divergent,
        ),
    ] {
        if approximation != ApproximationType::PolePart {
            return Err(LorentzError::NotPolePart {
                support: format!("{name} = {approximation}"),
            });
        }
    }
    for rule in &prescription.overrides {
        if !matches!(
            rule.prescription,
            ApproximationType::PolePart | ApproximationType::Unsubtracted
        ) {
            return Err(LorentzError::NotPolePart {
                support: format!("override {:?} = {}", rule.ct_identifier, rule.prescription),
            });
        }
    }

    let dimensions = [
        GS.dim,
        bmhv.model_full,
        bmhv.hat(),
        bmhv.model_epsilon,
        GS.dim_epsilon,
    ];
    let epsilon_symbols = [bmhv.model_epsilon, GS.dim_epsilon];
    let lorentz_dimensions = [
        Atom::num(4),
        Atom::var(GS.dim),
        Atom::var(bmhv.model_full),
        Atom::var(bmhv.hat()),
    ];
    // THE check of the evanescent tag: the direct method produces no tag, so no object of the graph
    // may carry one (vertex and edge numerators and the three weights of the graph, all through
    // this check)
    let refuse_tag = |site: String, value: &Atom| -> Result<(), LorentzError> {
        if bmhv.direct.is_some() && value.contains_symbol(bmhv.tag) {
            return Err(LorentzError::DirectNumerator {
                site,
                why: format!("it holds the evanescent tag {}", bmhv.tag.get_name()),
            });
        }
        Ok(())
    };
    let refuse_barred_line = |site: String, numerator: &Atom, in_edge: bool| {
        match barred_line_slot(numerator, in_edge) {
            Some(slot) if !bmhv_settings.barred_line_indices => {
                Err(LorentzError::BarredLineIndex { site, slot })
            }
            _ => Ok(()),
        }
    };
    let mut insertions = 0;
    for (_, _, vertex) in graph.underlying.iter_nodes() {
        let name = vertex.name.value.clone();
        let Some(rule_id) = vertex.vertex_rule else {
            return Err(LorentzError::VertexWithoutRule { vertex: name });
        };
        let rule =
            model
                .vertex_rule_by_id(rule_id)
                .map_err(|_| LorentzError::VertexWithoutRule {
                    vertex: name.clone(),
                })?;
        // A coupling's `laurent` block (variable: the model's regulator) agrees
        // with its expression, and a regulator in an expression needs the
        // block (the model loader refuses either mismatch), so a power of the
        // regulator of either sign shows in the expression.
        for coupling_id in rule.couplings.iter().flatten().flatten() {
            let Ok(coupling) = model.coupling_by_id(*coupling_id) else {
                continue;
            };
            if epsilon_symbols
                .iter()
                .any(|epsilon| coupling.expression.contains_symbol(*epsilon))
            {
                return Err(LorentzError::CouplingWithEpsilon {
                    vertex: rule.name.clone(),
                    coupling: coupling.name.clone(),
                });
            }
        }
        let insertion = bmhv_settings
            .insertion_roles
            .contains(&role_name(rule.role));
        // The direct method admits explicit powers of the regulator in the
        // NUMERATOR of the source vertex (`a^(j)` with its `eps^n` terms, kept
        // through the window); a scalar `d` or `dh` stays refused there, and a
        // coupling holding the regulator stays refused (`CouplingWithEpsilon`).
        let refused_scalars: &[Symbol] = if bmhv.direct.is_some() && insertion {
            &dimensions[..3]
        } else {
            &dimensions
        };
        if !matches!(rule.role, VertexRole::Tree | VertexRole::Source)
            && scalar_dimension_in(&vertex.num.value, refused_scalars).is_some()
        {
            return Err(LorentzError::DimensionInInsertion {
                vertex: rule.name.clone(),
            });
        }
        if insertion {
            insertions += 1;
        }
        if bmhv.direct.is_some() {
            if insertion
                && let Some(why) = not_regular_polynomial(vertex.num.value.as_view(), &epsilon_symbols)
            {
                return Err(LorentzError::DirectNumerator {
                    site: format!("source vertex {}", rule.name),
                    why,
                });
            }
        }
        refuse_tag(format!("vertex {}", rule.name), &vertex.num.value)?;
        foreign_dimension(&vertex.num.value, &lorentz_dimensions)?;
        refuse_barred_line(format!("vertex {}", rule.name), &vertex.num.value, false)?;
        foreign_epsilon(&vertex.num.value)?;
        unread_tensor(format!("vertex {}", rule.name), &vertex.num.value)?;
    }
    if insertions > 1 {
        return Err(LorentzError::SeveralInsertions { count: insertions });
    }
    for (pair, id, edge) in graph.underlying.iter_edges() {
        refuse_tag(format!("edge {}", usize::from(id)), &edge.data.num.value)?;
        foreign_dimension(&edge.data.num.value, &lorentz_dimensions)?;
        refuse_barred_line(
            format!("edge {}", usize::from(id)),
            &edge.data.num.value,
            true,
        )?;
        foreign_epsilon(&edge.data.num.value)?;
        unread_tensor(format!("edge {}", usize::from(id)), &edge.data.num.value)?;
        if pair.is_paired()
            && let Some(particle) = edge.data.particle.particle()
        {
            unsupported_propagator(format!("edge {}", usize::from(id)), particle.resolve(model), model)?;
        }
    }

    // The factor the root multiplies ([`UvLorentzScheme::root_overall_factor`]).
    let overall_factor = generator_heads_evaluated(&graph.overall_factor);
    for (weight, value) in [
        ("projector", &graph.global_prefactor.projector),
        ("numerator_prefactor", &graph.global_prefactor.num),
        ("overall_factor", &overall_factor),
    ] {
        refuse_tag(format!("the graph's {weight}"), value)?;
        foreign_epsilon(value)?;
        let refuse = |class: &str| LorentzError::DimensionInPrefactor {
            weight: weight.to_owned(),
            class: class.to_owned(),
        };
        // The tensor test on the weight as stored: a symbol replacement
        // rebuilds the expression, and a closed metric would then be contracted
        // to its dimension before the test sees it.
        if has_tensor_structure(value) {
            return Err(refuse("tensor"));
        }
        // The scalar test with the model's dimension and regulator in
        // GammaLoop's symbols, so that a scalar `d` is read as `4 - 2 eps`.
        let normalised = normalise_weight(weight, &bmhv.mapped(value.clone()))
            .map_err(|refused| refuse(refused.class.label()))?;
        if !normalised.is_epsilon_free() || normalised.order() != 0 {
            return Err(refuse("epsilon"));
        }
    }
    Ok(())
}

/// Why `value` is not a polynomial in the regulators `epsilons` with
/// non-negative integer powers (`None`: it is one, or it holds none): a
/// negative or non-integer power, a regulator inside a function or an exponent
/// (the direct method's source numerators).
fn not_regular_polynomial(value: AtomView<'_>, epsilons: &[Symbol]) -> Option<String> {
    let holds = |view: AtomView<'_>| epsilons.iter().any(|epsilon| view.contains_symbol(*epsilon));
    if !holds(value) {
        return None;
    }
    match value {
        AtomView::Var(_) | AtomView::Num(_) => None,
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            if holds(exponent) {
                return Some(format!("the regulator in the exponent of {value}"));
            }
            match i64::try_from(exponent) {
                Ok(n) if n >= 0 => not_regular_polynomial(base, epsilons),
                _ => Some(format!(
                    "a negative or non-integer power of an expression holding the regulator: {value}"
                )),
            }
        }
        AtomView::Mul(product) => product
            .iter()
            .find_map(|factor| not_regular_polynomial(factor, epsilons)),
        AtomView::Add(sum) => sum
            .iter()
            .find_map(|term| not_regular_polynomial(term, epsilons)),
        AtomView::Fun(function) => Some(format!(
            "the regulator inside the function {} in {value}",
            function.get_symbol().get_name()
        )),
    }
}

/// Refuse a Minkowski slot of `value` whose dimension is not one of `known`.
fn foreign_dimension(value: &Atom, known: &[Atom]) -> Result<(), LorentzError> {
    let minkowski = Minkowski::selfless_symbol();
    let mut refusal = None;
    value.as_view().visitor(&mut |part| {
        if refusal.is_some() {
            return false;
        }
        if let AtomView::Fun(function) = part
            && function.get_symbol() == minkowski
        {
            if let Some(dimension) = function.iter().next()
                && !known.iter().any(|known| known.as_view() == dimension)
            {
                refusal = Some(LorentzError::ForeignDimension {
                    found: dimension.to_canonical_string(),
                });
            }
            return false;
        }
        true
    });
    match refusal {
        Some(refusal) => Err(refusal),
        None => Ok(()),
    }
}

/// The first slot of dimension 4 of a numerator that is an index of a line or
/// of an external leg of the graph. In a vertex this is a slot with the label
/// `hedge(..)`; a pair with the label `edge(..)` is contracted inside the
/// vertex. In an edge (`in_edge`) it is a slot with either label, except the
/// target of an embedding, the explicit form of a barred part: a slot with the
/// label `edge(..)` that is the second port of a `PiBar` whose first port is
/// not in dimension 4. The exemption is by slot and holds for the whole
/// numerator. A compact `mink(4)` has no index.
fn barred_line_slot(numerator: &Atom, in_edge: bool) -> Option<String> {
    let minkowski = Minkowski::selfless_symbol();
    let four = Atom::num(4);
    let in_four = |part: AtomView<'_>| {
        matches!(part, AtomView::Fun(slot)
            if slot.get_symbol() == minkowski && slot.iter().next() == Some(four.as_view()))
    };
    let mut slots = Vec::new();
    let mut embedded = Vec::new();
    numerator.as_view().visitor(&mut |part| {
        let AtomView::Fun(function) = part else {
            return true;
        };
        if in_edge && function.get_symbol() == BMHV.bar {
            let mut ports = function.iter();
            if let (Some(full), Some(target)) = (ports.next(), ports.next())
                && !in_four(full)
            {
                embedded.push(target.to_owned());
            }
        }
        if function.get_symbol() != minkowski {
            return true;
        }
        if in_four(part)
            && let Some(AtomView::Fun(label)) = function.iter().nth(1)
            && (label.get_symbol() == GS.hedgeaind
                || (in_edge && label.get_symbol() == GS.edgeaind))
        {
            slots.push(part.to_owned());
        }
        false
    });
    slots
        .iter()
        .find(|slot| slot.contains_symbol(GS.hedgeaind) || !embedded.contains(slot))
        .map(|slot| slot.to_canonical_string())
}

/// Refuse a Lorentz or a spinor space in the data of a scalar or in a denominator of the numerator of `site`, and in the
/// data of a scalar a slot of any space: the steps in front of the algebra would take it for a port of the term and give it
/// another name. A scalar product is no such scalar, and a denominator is every power but a natural one. Colour invariants
/// pass: they hold colour representations and numbers. A momentum in components, `Q(3, cind(0))^-1`, passes. The
/// import comes before: it refuses a vector without a slot, and it panics at a momentum in the data of a scalar or of an
/// unknown function, where it counts powers.
fn unread_tensor(site: String, numerator: &Atom) -> Result<(), LorentzError> {
    let spaces = [
        Minkowski::selfless_symbol(),
        LibraryRep::from(idenso::representations::Bispinor {}).symbol(),
    ];
    let has_slot = |scalar: AtomView<'_>| {
        let mut found = false;
        scalar.visitor(&mut |part| {
            found |= crate::uv::index_guards::is_slot(part);
            !found
        });
        found
    };
    let mut found = None;
    numerator.as_view().visitor(&mut |part| {
        let mut in_scalar = false;
        let place = match part {
            AtomView::Fun(function) if SPENSO_TAG.is_scalar_metadata(function.get_symbol()) => {
                in_scalar = true;
                Some("the data of a scalar")
            }
            AtomView::Pow(power) => i64::try_from(power.get_base_exp().1)
                .map_or(true, |exponent| exponent < 0)
                .then_some("a denominator, or a power that is no natural number"),
            _ => None,
        };
        if found.is_none()
            && let Some(place) = place
            && (spaces.iter().any(|space| part.contains_symbol(*space))
                || in_scalar && has_slot(part))
        {
            found = Some((place, part.to_canonical_string()));
        }
        found.is_none()
    });
    match found {
        Some((place, part)) => Err(LorentzError::UnreadTensor { site, place, part }),
        None => Ok(()),
    }
}

/// Refuse a line of `particle` unless the model file gives it, or its antiparticle, a propagator with the denominator
/// `P^2 - M^2`, where `M^2` is the squared mass of the particle ([`Model::line_form`]). The width term `i M Gamma` of the
/// particle may stand beside it; it is not written. If the graph gives the line a mass of its own, that one is written, and
/// the file is still compared with the mass of the particle. A numerator in the file with a form that is not
/// calculated with is refused too ([`Model::unread_in_numerator`]): the graph no longer shows where a sign came from.
fn unsupported_propagator(site: String, particle: &Particle, model: &Model) -> Result<(), LorentzError> {
    use crate::graph::parse::string_utils::ToOrderedSimple;
    let found = match model.line_form(particle) {
        Ok(LineForm::Mass | LineForm::MassAndWidth) => {
            let Ok(Some(unread)) = model.unread_in_numerator(particle) else { return Ok(()) };
            let UnreadNumerator { part, numerator, propagator } = unread;
            return Err(LorentzError::UnreadPropagatorNumerator {
                site,
                particle: particle.name.clone(),
                part,
                numerator,
                propagator,
            });
        }
        Ok(LineForm::Other { propagator, denominator }) => {
            format!("the denominator {denominator} in {propagator}")
        }
        Ok(LineForm::Missing) | Err(_) => "no propagator, neither its own nor one of its antiparticle,".to_owned(),
    };
    let momentum = Atom::var(symbolica::symbol!("gammalooprs_uv_bmhv::line_momentum"));
    let required = momentum.pow(2) - particle.symbolic_mass_squared(model);
    Err(LorentzError::UnsupportedPropagator {
        site,
        particle: particle.name.clone(),
        found,
        required: required.to_ordered_simple().replace("line_momentum", "P"),
    })
}

/// Refuse a Levi-Civita tensor of `value` with a Minkowski slot that is not
/// four-dimensional.
fn foreign_epsilon(value: &Atom) -> Result<(), LorentzError> {
    let levi_civita = *EPSILON_SYMBOL;
    let minkowski = Minkowski::selfless_symbol();
    let four = Atom::num(4);
    let mut refusal = None;
    value.as_view().visitor(&mut |part| {
        if refusal.is_some() {
            return false;
        }
        if let AtomView::Fun(function) = part
            && function.get_symbol() == levi_civita
        {
            part.visitor(&mut |inner| {
                if let AtomView::Fun(slot) = inner
                    && slot.get_symbol() == minkowski
                {
                    if slot.iter().next() != Some(four.as_view()) && refusal.is_none() {
                        refusal = Some(LorentzError::ForeignEpsilon {
                            slot: inner.to_canonical_string(),
                        });
                    }
                    return false;
                }
                true
            });
            return false;
        }
        true
    });
    match refusal {
        Some(refusal) => Err(refusal),
        None => Ok(()),
    }
}

#[cfg(test)]
#[path = "lorentz_embed_tests.rs"]
mod embed_tests;

#[cfg(test)]
#[path = "lorentz_propagator_tests.rs"]
mod propagator_tests;

#[cfg(test)]
#[path = "lorentz_direct_tests.rs"]
mod direct_tests;
