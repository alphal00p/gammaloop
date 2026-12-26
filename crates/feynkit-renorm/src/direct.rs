//! The DIRECT key form (the direct subtraction method).
//!
//! The closing's typed form of the direct (coloured-vertex) mode's data: the key form, the scheme's run-field value,
//! the record fields `direct_option` and `constant` and their values as the driver reads them. THE admission of a
//! direct document and its closed vocabularies are the [`crate::direct_admission`]: this module re-exports them and
//! adds no second spelling.
//!
//! # What a direct record is
//!
//! - `key_form` [`DIRECT_KEY_FORM`]; keys `{r, k, value}` with `r = 0` always (no evanescent tag);
//! - `k >= 1`: the coefficient of `eps^-k` of `Z(G) = -K[Rbar G]`, the OPEN pole (not projected);
//! - `k = 0` (ghost-number-one roots): the coefficient of `eps^0` of `-P[Rbar G]_0`, the PROJECTED constant, with the
//!   poles' sign convention, present only under the certificate [`COMPLETE`] (a missing `k = 0` key then MEANS zero);
//! - `constant`: [`COMPLETE`], [`NOT_REQUESTED`] (a ghost-zero graph, a pole-only readout: never a constant),
//!   [`ZERO_CONVERGENT_ROOT`] (a ghost-one graph whose top has negative degree: poles and constant zero by the
//!   definition shared with B\*; it carries no key) or [`INCOMPLETE`] (refused by every consumer);
//! - `direct_option`: `"A"` or `"C"` ([`DirectOptionLabel`]); two options never meet in one sum.
//!
//! # What this module decides
//!
//! The FORM of a record ([`record_form`]: a key form it does not know is refused, the direct fields on a tagged record
//! are refused, a direct record without its option or certificate is refused), the admission of each key of a direct
//! record ([`admit_key`]: a key with `r != 0` is a stray tag, a `k = 0` key without the certificate is refused, a
//! positive power of `eps` is refused), and the form of a SUM ([`same_form`]: a tagged and a direct record, two options
//! or two certificates never meet in one sum). Every refusal is by name ([`DirectError::name`]).
//!
//! On tagged (B\*) data nothing here changes what the driver does: [`DataForm::Tagged`] keeps the old rule (keys with
//! `k <= 0` are not read).
//!
//! Merge of `direct-core` into `direct-closing`: the closed vocabularies of a direct document are the
//! ([`crate::direct_admission`]: [`DirectOptionLabel`], [`DirectCertificate`], its field lists
//! [`crate::direct_admission::DIRECT_FIELDS`] and [`crate::direct_admission::D21_FIELDS`]); this module keeps the
//! closing's typed form of data ([`DataForm`]) built from them, and the conditions only the closing reads (the key
//! window, the certificate against a ghost number, the form of a sum).

use serde_json::Value;
use thiserror::Error;

pub use crate::direct_admission::{DirectCertificate, DirectOptionLabel};

/// The key form of a record of the direct mode.
pub const DIRECT_KEY_FORM: &str = "bmhv_direct/1";

/// The value of the run field `lorentz_scheme` of a direct record, defined once in the [`crate::direct_completion`]
/// (which imports std, `serde_json` and `sha2` only).
pub use crate::direct_completion::DIRECT_SCHEME;

/// The record field naming the sub-option of the direct mode.
pub const OPTION_FIELD: &str = "direct_option";

/// The record field holding the completeness certificate of the projected constant.
pub const CONSTANT_FIELD: &str = "constant";

/// The certificate: the `eps^0` window of the projected constant was complete (a missing `k = 0` key means zero).
pub const COMPLETE: &str = "complete";

/// The certificate of a pole-only readout: no constant may be read.
pub const NOT_REQUESTED: &str = "not_requested";

/// The certificate of a ghost-one graph whose top has negative degree: no root element; poles and constant zero.
pub const ZERO_CONVERGENT_ROOT: &str = "zero_convergent_root";

/// The certificate of a ghost-one graph without a computed constant: every consumer refuses it.
pub const INCOMPLETE: &str = "incomplete";

/// The default evanescent tag's name (the model's `regularization.evanescent_tag` when it names none). The guard uses
/// the name the model file DECLARES ([`declared_tag`]), as the engine's own guard keeps the model's tag name for the
/// same refusal (`KeyValueGuard`).
pub const TAG_NAME: &str = "eta";

/// The evanescent tag a model file declares (`regularization.evanescent_tag`); `None` for a file without one.
#[must_use]
pub fn declared_tag(model_json: &str) -> Option<String> {
    let v: Value = serde_json::from_str(model_json).ok()?;
    v["regularization"]["evanescent_tag"].as_str().map(str::to_owned)
}

/// A refusal of the direct form, by name.
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum DirectError {
    /// A record of the direct form on the COMPONENT route: the direct mode does not exist
    /// there; direct records are read by the multiplet route only
    /// ([`crate::forest_keys::class_records::ClassRecordSource`]).
    #[error("DirectOnComponentRoute: {what}: a record of key form {DIRECT_KEY_FORM} is not read on the component route (the direct mode is deleted there; direct records are read by the multiplet route only; refused)")]
    DirectOnComponentRoute {
        /// Where (the record or the entry point).
        what: String,
    },
    /// A key form the driver does not know.
    #[error("UnknownKeyForm: key form {form:?} is not one the driver reads (refused)")]
    UnknownKeyForm {
        /// The form.
        form: String,
    },
    /// A field of the direct form on a record of the tagged form.
    #[error("DirectFieldOnTaggedRecord: the record of key form {form:?} carries the direct field {field:?} (refused)")]
    DirectFieldOnTaggedRecord {
        /// The record's key form.
        form: String,
        /// The field.
        field: String,
    },
    /// A key off the direct domain `(r = 0, k)` (as [`crate::direct_admission`] writes it).
    #[error("InvalidDirectKey: key ({r}, {k}) in data of key form {DIRECT_KEY_FORM} (a direct key has r = 0; refused)")]
    InvalidDirectKey {
        /// The key's `r`.
        r: i32,
        /// The key's `k`.
        k: i32,
    },
    /// A direct record without one of its fields.
    #[error("MissingDirectField: a record of key form {DIRECT_KEY_FORM} without its field {field:?} (refused)")]
    MissingDirectField {
        /// The field.
        field: String,
    },
    /// A value of `direct_option` other than `"A"`, `"C"`.
    #[error("UnknownDirectOption: {OPTION_FIELD} = {value} (the options are \"A\" and \"C\"; refused)")]
    UnknownDirectOption {
        /// The value as written.
        value: String,
    },
    /// A value of `constant` other than the four certificates.
    #[error("UnknownCertificate: {CONSTANT_FIELD} = {value} (the certificates are {COMPLETE:?}, {NOT_REQUESTED:?}, {ZERO_CONVERGENT_ROOT:?}, {INCOMPLETE:?}; refused)")]
    UnknownCertificate {
        /// The value as written.
        value: String,
    },
    /// A class sum over one chunk (`constant` [`crate::networks::formats::PARTIAL_CONSTANT`]): never a class record
    /// nor a member.
    #[error("PartialClassRecord: {CONSTANT_FIELD} = \"partial\" (a sum over one chunk, --chunk, not a class record; refused)")]
    PartialClassRecord,
    /// A record certified `incomplete`.
    #[error("IncompleteConstant: a record of key form {DIRECT_KEY_FORM} certified {INCOMPLETE:?} (a ghost-one graph without a computed constant; refused)")]
    IncompleteConstant,
    /// A key in data certified `zero_convergent_root`.
    #[error("ZeroConvergentRootWithKey: key ({r}, {k}) in data certified {ZERO_CONVERGENT_ROOT:?} (poles and constant are zero by definition; refused)")]
    ZeroConvergentRootWithKey {
        /// The key's `r`.
        r: i32,
        /// The key's `k`.
        k: i32,
    },
    /// A value holding the model's tag symbol in direct data (a key with `r != 0` is `InvalidDirectKey`).
    #[error("StrayEta: {what} in data of key form {DIRECT_KEY_FORM} (the direct mode has no evanescent tag; refused)")]
    StrayEta {
        /// Where.
        what: String,
    },
    /// Direct data read without the model's declared tag name.
    #[error("NoDeclaredTag: direct data are read only with the model file's evanescent tag (regularization.evanescent_tag) to refuse a stray tag; none is declared (refused)")]
    NoDeclaredTag,
    /// A key with `k < 0` (a positive power of `eps`) in direct data.
    #[error("PositivePower: key (0, {k}) in data of key form {DIRECT_KEY_FORM} (keys are the poles k >= 1 and the constant k = 0; refused)")]
    PositivePower {
        /// The key's `k`.
        k: i32,
    },
    /// A pole beyond the window of the data (the record's loops, the class's order).
    #[error("PoleOutsideWindow: key (0, {k}) in data of key form {DIRECT_KEY_FORM} whose poles end at eps^-{max} (an excess pole is refused, never dropped)")]
    PoleOutsideWindow {
        /// The key's `k`.
        k: i32,
        /// The last pole of the window.
        max: u32,
    },
    /// A constant key without the certificate `complete`.
    #[error("ConstantWithoutCertificate: key (0, 0) in data whose {CONSTANT_FIELD} is {certificate:?}, not {COMPLETE:?} (a constant is read only under that certificate; refused)")]
    ConstantWithoutCertificate {
        /// The certificate the data carry.
        certificate: String,
    },
    /// Two key forms in one sum.
    #[error("MixedKeyForms: {a} and {b} in one sum (a tagged and a direct record never meet in a sum; refused)")]
    MixedKeyForms {
        /// One form.
        a: String,
        /// The other.
        b: String,
    },
    /// Two options of the direct mode in one sum.
    #[error("DirectOptionMix: {OPTION_FIELD} {a} and {b} in one sum (two options never meet in a sum; refused)")]
    DirectOptionMix {
        /// One option.
        a: String,
        /// The other.
        b: String,
    },
    /// A certificate that does not belong to the class's ghost number.
    #[error("CertificateGhostMismatch: {CONSTANT_FIELD} {certificate:?} on a class of ghost number {ghost} (ghost number 1: {COMPLETE:?} or {ZERO_CONVERGENT_ROOT:?}; every other ghost number: {NOT_REQUESTED:?}; refused)")]
    CertificateGhostMismatch {
        /// The certificate.
        certificate: String,
        /// The class's ghost number.
        ghost: i32,
    },
    /// Two certificates in one sum.
    #[error("CertificateMix: {CONSTANT_FIELD} {a} and {b} in one sum (a sum's constant is certified only if every part's is; refused)")]
    CertificateMix {
        /// One certificate.
        a: String,
        /// The other.
        b: String,
    },
    /// An `external_space` value other than [`D_DIMENSIONAL`] and [`FOUR_DIMENSIONAL`].
    #[error("UnknownExternalSpace: {EXTERNAL_SPACE_FIELD} {value} (\"d_dimensional\" or \"four_dimensional\"; refused)")]
    UnknownExternalSpace {
        /// The value as read.
        value: String,
    },
    /// Two external spaces where one is required: two parts of one sum, or two records of one ghost number of a run
    /// ([`same_sector`]).
    #[error("MixedExternalSpace: {EXTERNAL_SPACE_FIELD} {a} and {b} in one sum or one ghost number of a run (refused)")]
    MixedExternalSpace {
        /// One space (`unattested` when none is stated).
        a: String,
        /// The other.
        b: String,
    },
    /// A converted record of key form `raw` without its recorded canonicalisation error.
    #[error("RawWithoutCanonicalError: a converted record of key form \"raw\" without a recorded canonicalisation error (refused on every route)")]
    RawWithoutCanonicalError,
}

impl DirectError {
    /// The refusal's name (the first word of its text).
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::DirectOnComponentRoute { .. } => "DirectOnComponentRoute",
            Self::UnknownKeyForm { .. } => "UnknownKeyForm",
            Self::DirectFieldOnTaggedRecord { .. } => "DirectFieldOnTaggedRecord",
            Self::MissingDirectField { .. } => "MissingDirectField",
            Self::UnknownDirectOption { .. } => "UnknownDirectOption",
            Self::UnknownCertificate { .. } => "UnknownCertificate",
            Self::IncompleteConstant => "IncompleteConstant",
            Self::PartialClassRecord => "PartialClassRecord",
            Self::ZeroConvergentRootWithKey { .. } => "ZeroConvergentRootWithKey",
            Self::StrayEta { .. } => "StrayEta",
            Self::InvalidDirectKey { .. } => "InvalidDirectKey",
            Self::PositivePower { .. } => "PositivePower",
            Self::NoDeclaredTag => "NoDeclaredTag",
            Self::PoleOutsideWindow { .. } => "PoleOutsideWindow",
            Self::ConstantWithoutCertificate { .. } => "ConstantWithoutCertificate",
            Self::MixedKeyForms { .. } => "MixedKeyForms",
            Self::DirectOptionMix { .. } => "DirectOptionMix",
            Self::CertificateMix { .. } => "CertificateMix",
            Self::CertificateGhostMismatch { .. } => "CertificateGhostMismatch",
            Self::RawWithoutCanonicalError => "RawWithoutCanonicalError",
            Self::UnknownExternalSpace { .. } => "UnknownExternalSpace",
            Self::MixedExternalSpace { .. } => "MixedExternalSpace",
        }
    }
}

/// The option of a direct document's JSON value (`"A"`, `"C"`: [`DirectOptionLabel::from_label`]).
///
/// # Errors
///
/// `UnknownDirectOption` for anything but the strings `"A"`, `"C"`.
pub fn option_from_json(v: &Value) -> Result<DirectOptionLabel, DirectError> {
    v.as_str()
        .and_then(DirectOptionLabel::from_label)
        .ok_or_else(|| DirectError::UnknownDirectOption { value: v.to_string() })
}

/// The certificate of a direct document's JSON value, one of the three a reader admits ([`COMPLETE`],
/// [`NOT_REQUESTED`], [`ZERO_CONVERGENT_ROOT`]): [`INCOMPLETE`] is refused by name.
///
/// # Errors
///
/// `IncompleteConstant`; `PartialClassRecord`; `UnknownCertificate` for any other value.
pub fn certificate_from_json(v: &Value) -> Result<DirectCertificate, DirectError> {
    match v.as_str().and_then(DirectCertificate::from_label) {
        Some(
            c @ (DirectCertificate::Complete | DirectCertificate::NotRequested | DirectCertificate::ZeroConvergentRoot),
        ) => Ok(c),
        Some(DirectCertificate::Incomplete) => Err(DirectError::IncompleteConstant),
        Some(DirectCertificate::Partial) => Err(DirectError::PartialClassRecord),
        None => Err(DirectError::UnknownCertificate { value: v.to_string() }),
    }
}

/// True if a constant may be read under the certificate `c` ([`COMPLETE`], [`ZERO_CONVERGENT_ROOT`]).
#[must_use]
pub fn constant_readable(c: DirectCertificate) -> bool {
    matches!(c, DirectCertificate::Complete | DirectCertificate::ZeroConvergentRoot)
}

/// The form of a record's (or a sum's) data.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Default)]
pub enum DataForm {
    /// The tagged method B\* (keys `(r, k)` of `eta^r / eps^k`).
    #[default]
    Tagged,
    /// The direct method: keys `(0, k)`, the option and the constant's certificate.
    Direct {
        /// The sub-option.
        option: DirectOptionLabel,
        /// The constant's certificate: [`COMPLETE`], [`NOT_REQUESTED`] or [`ZERO_CONVERGENT_ROOT`] (a form is made only
        /// by [`stamp_of`], [`DataForm::of_stamp`] and [`DataForm::of_class_stamp`], which admit no other).
        constant: DirectCertificate,
        /// The external space of the record's legs ([`ExternalSpace`]); `None`: the record states none (unattested).
        /// Read from the object's `external_space` ([`stamp_of`]; the class header's), and the direct step refuses
        /// an unattested record by name (`ExternalSpaceUnattested`). Compared by [`join`] within a sum and by
        /// [`same_sector`] between the records of ONE ghost number, never by [`same_run`] (ghost zero full with
        /// ghost one physical-only is one run).
        space: Option<ExternalSpace>,
    },
}

/// The external space of a direct record's legs: the full space, or the physical (four-dimensional) legs only,
/// whose hatted parts are not measured.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum ExternalSpace {
    /// [`D_DIMENSIONAL`]: the full space.
    DDimensional,
    /// [`FOUR_DIMENSIONAL`]: physical-only legs.
    FourDimensional,
}

/// The field of a record's (a class header's) external space.
pub const EXTERNAL_SPACE_FIELD: &str = "external_space";

/// The full space.
pub const D_DIMENSIONAL: &str = "d_dimensional";

/// Physical-only legs.
pub const FOUR_DIMENSIONAL: &str = "four_dimensional";

impl ExternalSpace {
    /// The spelling in records.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::DDimensional => D_DIMENSIONAL,
            Self::FourDimensional => FOUR_DIMENSIONAL,
        }
    }

    /// True for physical-only legs.
    #[must_use]
    pub fn is_physical_only(self) -> bool {
        self == Self::FourDimensional
    }

    /// From a JSON value (a string of the two).
    ///
    /// # Errors
    ///
    /// `UnknownExternalSpace`.
    pub fn from_json(v: &Value) -> Result<Self, DirectError> {
        match v.as_str() {
            Some(D_DIMENSIONAL) => Ok(Self::DDimensional),
            Some(FOUR_DIMENSIONAL) => Ok(Self::FourDimensional),
            _ => Err(DirectError::UnknownExternalSpace {
                value: v.to_string(),
            }),
        }
    }

    /// The text of an optional space (`unattested` when none is stated).
    #[must_use]
    pub fn describe(space: Option<Self>) -> &'static str {
        space.map_or("unattested", Self::as_str)
    }
}

impl DataForm {
    /// The form of a member or a line THE admission admitted ([`crate::direct_admission::admit_direct_member`]): its
    /// option and certificate, no external space stated.
    ///
    /// # Errors
    ///
    /// Those of [`option_from_json`] and [`certificate_from_json`] (never for an admitted stamp).
    pub fn of_stamp(stamp: &crate::direct_admission::DirectStamp) -> Result<Self, DirectError> {
        Ok(Self::Direct {
            option: option_from_json(&Value::from(stamp.option.as_str()))?,
            constant: certificate_from_json(&Value::from(stamp.constant.as_str()))?,
            space: None,
        })
    }

    /// The form of a `/2` class record's admitted header ([`crate::direct_admission::admit_direct_class_record`]:
    /// `complete` or `not_requested`), no external space stated.
    #[must_use]
    pub fn of_class_stamp(stamp: &crate::direct_admission::DirectClassStamp) -> Self {
        Self::Direct { option: stamp.option, constant: stamp.constant, space: None }
    }

    /// True for the direct form.
    #[must_use]
    pub fn is_direct(self) -> bool {
        matches!(self, Self::Direct { .. })
    }

    /// The option of direct data.
    #[must_use]
    pub fn option(self) -> Option<DirectOptionLabel> {
        match self {
            Self::Tagged => None,
            Self::Direct { option, .. } => Some(option),
        }
    }

    /// The external space of direct data (`None` for tagged data and for direct data stating none).
    #[must_use]
    pub fn space(self) -> Option<ExternalSpace> {
        match self {
            Self::Tagged => None,
            Self::Direct { space, .. } => space,
        }
    }

    /// The same form with external space `space` (tagged data unchanged).
    #[must_use]
    pub fn with_space(self, space: Option<ExternalSpace>) -> Self {
        match self {
            Self::Tagged => self,
            Self::Direct { option, constant, .. } => Self::Direct { option, constant, space },
        }
    }

    /// True for direct data whose constant is certified (`complete`, `zero_convergent_root`): the only data a constant
    /// is read from.
    #[must_use]
    pub fn constant_complete(self) -> bool {
        matches!(self, Self::Direct { constant, .. } if constant_readable(constant))
    }

    /// A short text for messages and reports.
    #[must_use]
    pub fn describe(self) -> String {
        match self {
            Self::Tagged => "tagged (B*)".to_owned(),
            Self::Direct {
                option,
                constant,
                space: None,
            } => format!(
                "{DIRECT_KEY_FORM} ({OPTION_FIELD} {}, {CONSTANT_FIELD} {})",
                option.label(),
                constant.label()
            ),
            Self::Direct {
                option,
                constant,
                space: Some(space),
            } => format!(
                "{DIRECT_KEY_FORM} ({OPTION_FIELD} {}, {CONSTANT_FIELD} {}, {EXTERNAL_SPACE_FIELD} {})",
                option.label(),
                constant.label(),
                space.as_str()
            ),
        }
    }

    /// The direct fields as they are written in a record or a header (`None` for tagged data).
    #[must_use]
    pub fn fields(self) -> Option<[(&'static str, &'static str); 2]> {
        match self {
            Self::Tagged => None,
            Self::Direct {
                option, constant, ..
            } => Some([
                (OPTION_FIELD, option.label()),
                (CONSTANT_FIELD, constant.label()),
            ]),
        }
    }
}

/// The direct stamp read from an object's fields `direct_option` and `constant` (both required), with its
/// `external_space` when it states one.
///
/// # Errors
///
/// `MissingDirectField`, `UnknownDirectOption`, `UnknownCertificate`, `UnknownExternalSpace`.
pub fn stamp_of(get: impl Fn(&str) -> Option<Value>) -> Result<DataForm, DirectError> {
    let need = |f: &str| {
        get(f).ok_or_else(|| DirectError::MissingDirectField {
            field: f.to_owned(),
        })
    };
    Ok(DataForm::Direct {
        option: option_from_json(&need(OPTION_FIELD)?)?,
        constant: certificate_from_json(&need(CONSTANT_FIELD)?)?,
        // the space the object states (lifted on `direct-ext4-carrier`); `None` when it states none
        // (unattested)
        space: get(EXTERNAL_SPACE_FIELD).map(|v| ExternalSpace::from_json(&v)).transpose()?,
    })
}

/// The form of a raw record of the engine: [`DIRECT_KEY_FORM`] with its stamp, or one of `tagged_forms` (the forms
/// the caller reads as B\*) without any direct field.
///
/// # Errors
///
/// `UnknownKeyForm`, `DirectFieldOnTaggedRecord`, and those of [`stamp_of`].
pub fn record_form(form: &str, rec: &Value, tagged_forms: &[&str]) -> Result<DataForm, DirectError> {
    if form == DIRECT_KEY_FORM {
        return stamp_of(|f| rec.get(f).cloned());
    }
    if !tagged_forms.contains(&form) {
        return Err(DirectError::UnknownKeyForm {
            form: form.to_owned(),
        });
    }
    if let Some(f) = crate::direct_admission::DIRECT_FIELDS.iter().find(|f| rec.get(**f).is_some()) {
        return Err(DirectError::DirectFieldOnTaggedRecord {
            form: form.to_owned(),
            field: (*f).to_owned(),
        });
    }
    Ok(DataForm::Tagged)
}

/// Two records of ONE RUN: the same form and, for the direct form, the same option. The certificate is the class's
/// own (ghost number 0 `not_requested`, ghost number 1 `complete`): it is compared within a sum ([`join`]), never
/// across the classes of a run.
///
/// # Errors
///
/// `MixedKeyForms`, `DirectOptionMix`.
pub fn same_run(a: DataForm, b: DataForm) -> Result<(), DirectError> {
    match (a, b) {
        (DataForm::Tagged, DataForm::Tagged) => Ok(()),
        (DataForm::Direct { option: oa, .. }, DataForm::Direct { option: ob, .. }) => {
            if oa == ob {
                Ok(())
            } else {
                Err(DirectError::DirectOptionMix {
                    a: oa.label().to_owned(),
                    b: ob.label().to_owned(),
                })
            }
        }
        _ => Err(DirectError::MixedKeyForms {
            a: a.describe(),
            b: b.describe(),
        }),
    }
}

/// Two records of ONE GHOST NUMBER of one run: [`same_run`], and the same external space (the space is compared
/// only between records of the same ghost number; the caller pairs them).
///
/// # Errors
///
/// Those of [`same_run`]; `MixedExternalSpace`.
pub fn same_sector(a: DataForm, b: DataForm) -> Result<(), DirectError> {
    same_run(a, b)?;
    if a.space() != b.space() {
        return Err(DirectError::MixedExternalSpace {
            a: ExternalSpace::describe(a.space()).to_owned(),
            b: ExternalSpace::describe(b.space()).to_owned(),
        });
    }
    Ok(())
}

/// Whether key `(r, k)` of data of form `form` is read: on tagged data the old rule (`k >= 1`; a key with `k <= 0` is
/// not read); on direct data `(0, k)` with `1 <= k <= max_pole` (the window: a graph record's loops, a class's
/// order) and `(0, 0)` under a readable certificate, everything else refused.
///
/// # Errors
///
/// On direct data: `ZeroConvergentRootWithKey` (any key under that certificate), `InvalidDirectKey` (`r != 0`),
/// `PositivePower` (`k < 0`), `PoleOutsideWindow` (`k > max_pole`), `ConstantWithoutCertificate`.
pub fn admit_key(form: DataForm, r: i32, k: i32, max_pole: u32) -> Result<bool, DirectError> {
    match form {
        DataForm::Tagged => Ok(k > 0),
        DataForm::Direct { constant, .. } => {
            if constant == DirectCertificate::ZeroConvergentRoot {
                return Err(DirectError::ZeroConvergentRootWithKey { r, k });
            }
            if r != 0 {
                return Err(DirectError::InvalidDirectKey { r, k });
            }
            if k < 0 {
                return Err(DirectError::PositivePower { k });
            }
            if i64::from(k) > i64::from(max_pole) {
                return Err(DirectError::PoleOutsideWindow { k, max: max_pole });
            }
            if k == 0 && constant != DirectCertificate::Complete {
                return Err(DirectError::ConstantWithoutCertificate {
                    certificate: constant.label().to_owned(),
                });
            }
            Ok(true)
        }
    }
}

/// Refuses a symbol named `tag` (the model's declared tag, [`declared_tag`]) in a value of direct data (`what` names
/// the value).
///
/// # Errors
///
/// `NoDeclaredTag` (`tag` is `None`), `StrayEta`.
pub fn refuse_tag_symbol(
    value: symbolica::atom::AtomView<'_>,
    what: &str,
    tag: Option<&str>,
) -> Result<(), DirectError> {
    use symbolica::atom::AtomCore;
    let tag = tag.ok_or(DirectError::NoDeclaredTag)?;
    if value
        .get_all_symbols(true)
        .iter()
        .any(|s| s.get_stripped_name() == tag)
    {
        return Err(DirectError::StrayEta {
            what: format!("the symbol {tag} in {what}"),
        });
    }
    Ok(())
}

/// The certificate of a class's direct data against the class's ghost number: a ghost-number-1 class (its root is
/// coloured) carries `complete` or `zero_convergent_root`; every other class (ghost number 0: pole-only readouts)
/// carries `not_requested`. Tagged data are not concerned.
///
/// # Errors
///
/// `CertificateGhostMismatch`.
pub fn admit_certificate(form: DataForm, ghost: i32) -> Result<(), DirectError> {
    let DataForm::Direct { constant, .. } = form else {
        return Ok(());
    };
    let ok = if ghost == 1 {
        constant_readable(constant)
    } else {
        constant == DirectCertificate::NotRequested
    };
    if ok {
        Ok(())
    } else {
        Err(DirectError::CertificateGhostMismatch {
            certificate: constant.label().to_owned(),
            ghost,
        })
    }
}

/// The one form of a sum of parts of forms `forms` (`Tagged` for an empty sum).
///
/// # Errors
///
/// `MixedKeyForms`, `DirectOptionMix`, `CertificateMix`, `MixedExternalSpace`.
pub fn same_form(forms: impl IntoIterator<Item = DataForm>) -> Result<DataForm, DirectError> {
    let mut it = forms.into_iter();
    let Some(mut acc) = it.next() else {
        return Ok(DataForm::Tagged);
    };
    for f in it {
        acc = join(acc, f)?;
    }
    Ok(acc)
}

/// The form of the sum of two parts.
///
/// # Errors
///
/// As [`same_form`].
pub fn join(a: DataForm, b: DataForm) -> Result<DataForm, DirectError> {
    match (a, b) {
        (DataForm::Tagged, DataForm::Tagged) => Ok(a),
        (
            DataForm::Direct {
                option: oa,
                constant: ca,
                space: sa,
            },
            DataForm::Direct {
                option: ob,
                constant: cb,
                space: sb,
            },
        ) => {
            if oa != ob {
                return Err(DirectError::DirectOptionMix {
                    a: oa.label().to_owned(),
                    b: ob.label().to_owned(),
                });
            }
            // A sum is `complete` iff every part is `complete` or `zero_convergent_root` (two
            // `zero_convergent_root` parts included), through THE decider
            let constant = match crate::direct_admission::join_certificates(ca, cb) {
                Some(joined) => joined,
                None => {
                    return Err(DirectError::CertificateMix {
                        a: ca.label().to_owned(),
                        b: cb.label().to_owned(),
                    });
                }
            };
            if sa != sb {
                return Err(DirectError::MixedExternalSpace {
                    a: ExternalSpace::describe(sa).to_owned(),
                    b: ExternalSpace::describe(sb).to_owned(),
                });
            }
            Ok(DataForm::Direct {
                option: oa,
                constant,
                space: sa,
            })
        }
        _ => Err(DirectError::MixedKeyForms {
            a: a.describe(),
            b: b.describe(),
        }),
    }
}
