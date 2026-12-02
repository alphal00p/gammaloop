//! Lorentz and Dirac scheme of the UV forest.
//!
//! The kernel sites of the local and the integrated counterterm (`grow` and
//! `t` of the local Taylor step, `Integrated::run`) ask a [`LorentzCtx`],
//! built from [`UVgenerationSettings::lorentz_scheme`], how Lorentz
//! dimensions, the Dirac algebra and the scalar dimension are handled. Its
//! `Conventional` arms are the expressions the forest has always used (one
//! `d`-dimensional Lorentz space, Idenso's default gamma algebra). The power
//! counting (`compute_dod`), the counterterm identity (the key of the
//! counterterm cache and of R\*'s Δ store) and R\* itself still map every
//! Lorentz slot to `d` themselves; every entry of the cache, of R\* and of
//! R\*'s insertion evaluator refuses a non-conventional scheme with
//! [`ensure_conventional`] before it computes, looks up or stores anything. A
//! further scheme is one variant of [`UvLorentzScheme`] plus its arms in this
//! module.
//!
//! [`UvLorentzScheme::Bmhv`] (Breitenlohner-Maison-'t Hooft-Veltman, with the
//! evanescent tag) exists in the settings and their schemas; its kernel is not
//! implemented yet, so every entry point refuses it by name
//! ([`LorentzError`]: the forest's entries with
//! [`LorentzError::UnsupportedOrchestrator`] or
//! [`LorentzError::NotImplemented`], the conventional-only entries with
//! [`LorentzError::NeedsConventional`]).

use std::collections::BTreeSet;

use bincode_trait_derive::{Decode, Encode};
use idenso::{
    dirac::GammaSimplifySettings,
    tensor::{AlgebraContraction, AlgebraSettings},
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use symbolica::{
    atom::{Atom, Symbol},
    domains::atom::AtomField,
    poly::series::Series,
};
use vakint::VakintExpression;

use crate::{
    model::Model,
    numerator::{AppliedFeynmanRule, Numerator},
    utils::GS,
    uv::{
        UVOrchestrator, UVgenerationSettings,
        approx::integrated::{Integrated, series_guarded},
    },
};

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
    description = "Lorentz and Dirac scheme of the UV forest: `conventional` (default) or `bmhv`.",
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
                "Selects the Lorentz scheme: `conventional` (default) or `bmhv`.".into(),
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
        }
    }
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
    /// Explicit symbol names; `None`: the symbols of the model's `regularization` block.
    pub symbols: Option<BmhvSymbols>,
    /// Vertex roles (serde names of the model's vertex roles) of insertion vertices, which carry ghost number one.
    pub insertion_roles: BTreeSet<String>,
}

impl Default for BmhvSchemeSettings {
    fn default() -> Self {
        Self {
            max_split_gammas: 12,
            symbols: None,
            insertion_roles: BTreeSet::from(["breaking".to_string()]),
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
    /// The evanescent tag `eta` of closed hatted cycles.
    pub evanescent_tag: String,
}

/// A refusal of the Lorentz-scheme layer, named so that callers and tests can
/// tell the reasons apart (downcast an `eyre::Report` to this type).
///
/// Every text names the scheme and the setting that selects it
/// (`generation.uv.lorentz_scheme`).
///
/// ```
/// use gammalooprs::uv::lorentz::LorentzError;
///
/// let error = LorentzError::NeedsConventional {
///     scheme: "bmhv",
///     entry: "RStarPlan::counterterm",
/// };
/// let text = error.to_string();
/// assert!(text.contains("generation.uv.lorentz_scheme = bmhv"));
/// assert!(text.contains("RStarPlan::counterterm"));
/// ```
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum LorentzError {
    /// The scheme's kernel is not implemented yet: refused by a kernel site
    /// of the forest or by the admission of the renormalization part
    /// (`site` tells them apart).
    #[error(
        "generation.uv.lorentz_scheme = {scheme}: the {scheme} Lorentz scheme of the UV forest is not implemented yet (refused at {site})"
    )]
    NotImplemented {
        /// The scheme's name as written in the settings.
        scheme: &'static str,
        /// The refusing site: a kernel site (`grow`, `t`, `Integrated::run`)
        /// or the admission ([`UvLorentzScheme::admit`]).
        site: &'static str,
    },
    /// An orchestrator or an entry point of the forest that the scheme does
    /// not support.
    #[error(
        "generation.uv.lorentz_scheme = {scheme}: the UV forest under a non-conventional Lorentz scheme supports only the hedge-poset renormalization part; refused: {entry}"
    )]
    UnsupportedOrchestrator {
        /// The scheme's name as written in the settings.
        scheme: &'static str,
        /// The refused entry point.
        entry: String,
    },
    /// An entry that supports only the conventional scheme (R\*, its
    /// insertion evaluator, the counterterm cache: they identify every
    /// Lorentz slot with `d`), refused by [`ensure_conventional`] before it
    /// computes, looks up or stores anything.
    #[error(
        "generation.uv.lorentz_scheme = {scheme}: refused by {entry}, which supports only the conventional Lorentz scheme of the UV forest"
    )]
    NeedsConventional {
        /// The scheme's name as written in the settings.
        scheme: &'static str,
        /// The refusing entry.
        entry: &'static str,
    },
}

/// The refusal of a non-conventional scheme at an `entry` that supports only
/// the conventional one: one discriminant test, no allocation; called first,
/// before the entry computes, looks up or stores anything (after a
/// `MassiveRoutes::catch_all`, which stays first where an entry has one).
#[inline]
pub(crate) fn ensure_conventional(
    settings: &UVgenerationSettings,
    entry: &'static str,
) -> Result<(), LorentzError> {
    if matches!(settings.lorentz_scheme, UvLorentzScheme::Conventional {}) {
        return Ok(());
    }
    Err(LorentzError::NeedsConventional {
        scheme: settings.lorentz_scheme.name(),
        entry,
    })
}

/// The resolved scheme of one forest computation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LorentzKind {
    Conventional,
}

/// The Lorentz scheme resolved for one kernel call site (from the settings
/// and the model). Every kernel site of the forest asks it instead of
/// hard-coding the conventional choice.
#[derive(Debug, Clone)]
pub(crate) struct LorentzCtx {
    kind: LorentzKind,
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

impl LorentzCtx {
    /// Resolve the scheme of `settings` at `site` (the kernel site or the
    /// admission that asks); refuses a scheme whose kernel is not
    /// implemented.
    pub(crate) fn new(
        settings: &UVgenerationSettings,
        _model: &Model,
        site: &'static str,
    ) -> Result<Self, LorentzError> {
        match &settings.lorentz_scheme {
            UvLorentzScheme::Conventional {} => Ok(Self {
                kind: LorentzKind::Conventional,
            }),
            scheme @ UvLorentzScheme::Bmhv(_) => Err(LorentzError::NotImplemented {
                scheme: scheme.name(),
                site,
            }),
        }
    }

    /// The node numerator with its Lorentz slots mapped to the forest's
    /// dimensions. Conventional: every `mink(*, i)` becomes `mink(d, i)`
    /// (`to_d_dim`, in place).
    pub(crate) fn numerator_dimensions(
        &self,
        numerator: Numerator<AppliedFeynmanRule>,
    ) -> Numerator<AppliedFeynmanRule> {
        match self.kind {
            LorentzKind::Conventional => numerator.to_d_dim(GS.dim),
        }
    }

    /// The algebra of the local Taylor step.
    pub(crate) fn local_algebra(&self) -> AlgebraSettings {
        match self.kind {
            LorentzKind::Conventional => conventional_local_algebra(),
        }
    }

    /// The algebra applied to the local counterterm before the vacuum
    /// integration.
    pub(crate) fn pre_integration_algebra(&self) -> AlgebraSettings {
        match self.kind {
            LorentzKind::Conventional => conventional_integration_algebra(),
        }
    }

    /// The vacuum terms before Vakint's topology canonicalization.
    /// Conventional: left as they are (no pass over the terms).
    pub(crate) fn before_canonicalize(&self, _terms: &mut VakintExpression) -> eyre::Result<()> {
        match self.kind {
            LorentzKind::Conventional => Ok(()),
        }
    }

    /// The integrated value after Vakint and the restoration of GammaLoop's
    /// symbols. Conventional: the Clifford and metric reduction of
    /// [`Integrated::reduce_integrated_numerator_with`]. The caller's check
    /// that no scalar `d` is left follows, as before the scheme existed.
    pub(crate) fn after_integration(&self, integrated: &Atom) -> eyre::Result<Atom> {
        match self.kind {
            LorentzKind::Conventional => Integrated::reduce_integrated_numerator_with(
                integrated,
                &self.pre_integration_algebra(),
            ),
        }
    }

    /// The scalar dimension symbols that must be gone before any expansion
    /// in `epsilon` (the truncation guard). Conventional: `[d]`, a slice of
    /// the static symbol table (no allocation).
    pub(crate) fn scalar_dimensions(&self) -> &'static [Symbol] {
        match self.kind {
            LorentzKind::Conventional => std::slice::from_ref(&GS.dim),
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
        series_guarded(integrated, depth, self.scalar_dimensions())
    }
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

/// The site of [`LorentzError::NotImplemented`] raised by the admission of
/// the hedge-poset renormalization part ([`UvLorentzScheme::admit`]), before
/// any forest is built.
pub(crate) const ADMISSION: &str = "the admission of renormalization_part";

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
        let scheme = self.name();
        match entry {
            ForestEntry::RenormalizationPart => {}
            ForestEntry::ParametricIntegrands => {
                return Err(LorentzError::UnsupportedOrchestrator {
                    scheme,
                    entry: format!("{} (three-dimensional final integrands)", entry.name()),
                });
            }
            ForestEntry::Export => {
                return Err(LorentzError::UnsupportedOrchestrator {
                    scheme,
                    entry: format!("{} of the UV forest", entry.name()),
                });
            }
        }
        if orchestrator != UVOrchestrator::HedgePoset {
            return Err(LorentzError::UnsupportedOrchestrator {
                scheme,
                entry: format!("{} with orchestrator {orchestrator}", entry.name()),
            });
        }
        LorentzCtx::new(settings, model, ADMISSION).map(|_| ())
    }
}
