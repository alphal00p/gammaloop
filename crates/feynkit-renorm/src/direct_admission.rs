//! THE admission of a document of the direct (coloured-vertex) method in the BMHV scheme: a raw record (form field `key_form`), a
//! contracted line (`value_form`) or a member a class sum flattened from one ([`admit_direct_member`]), its stamp
//! ([`DirectStamp`]), the join of a sum's stamps ([`join_direct_stamps`]) and the strict reading of a contracted line
//! ([`contracted_line_v1`]), with the closed vocabularies they use ([`DirectOptionLabel`], [`DirectCertificate`],
//! [`FlaggedGroups`]), the flagged-group field names ([`D21_FIELDS`]) and the typed reason of a witness C12 that is not
//! computed ([`C12NotComputed`]).
//!
//! ONE admission: moved here unchanged from `gammaloop-api` (`commands::renormalize`, `commands::contract_networks`,
//! which re-export it), so that the forest gate (`gammaloop-renorm-forest`, which cannot depend on `gammaloop-api`)
//! calls the same function. A refusal is a text that starts with its name (`Name: detail`).
//!
//! The admission of a `/2` class document, a chunk sum or a class record ([`admit_direct_class_document`]), with its
//! mode ([`ClassDocumentMode`]) and the join of the members' admitted stamps.
//!
//! A contracted line and a class header may carry [`ERASED_GROUPS_FIELD`] beside the fields (never a raw record), and
//! `flagged_all_resolved` counts as resolved ONLY when those entries cover every retained group of the same document by
//! content, each erased by both deciders with the complete identity, and the coloured elements are clean: ONE rule
//! ([`erasure_coverage`] inside the one decider) for the member stamp ([`DirectStamp::unresolved`]), the join
//! ([`join_direct_stamps`]) and the class header ([`admit_direct_class_record`]).
//!
//! The same two-decider erasure. Its document keeps `no_flagged_group`, states the elements clean and carries the
//! erased groups, every one of an element ([`elements_erased`], inside the same decider).

use std::collections::BTreeSet;

use serde_json::{json, Value};

use crate::campaign::{CAMPAIGN_FIELD, CLOSED_ELEMENTS_FIELD, RAW_LINE_FIELD, VALUES_OF_FIELD, admit_campaign, closed_elements};
use crate::direct_verdict::is_sha256_hex;
use crate::index_model::canonical_json_bytes;
use crate::mu_ladder::binding::{ErasedGroup, GATE_ELEMENT_DECIDERS};
use crate::networks::formats::{
    CLASS_RECORD_SCHEMA, CLASS_RECORD_SCHEMA_V2, CONTRACTED_SCHEMA, DIRECT_VALUE_FORM, DUPLICATE_KEY, PARTIAL_CONSTANT,
};
use crate::record_admission::{read_stamp, STAMP_FIELD, STATE_CONTRACTED};

/// The schema of a contracted line with the direct stamp, defined once in
/// [`crate::networks::formats`].
pub use crate::networks::formats::CONTRACTED_SCHEMA_V2;

/// The option of the direct method as a document writes it (`direct_option`; the engine's `DirectOption::label`): `A`
/// (the complete product at every ghost-one root, the reference) or `C` (coefficient orders at ghost-one roots).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum DirectOptionLabel {
    A,
    C,
}

impl DirectOptionLabel {
    /// Every option.
    pub const ALL: [Self; 2] = [Self::A, Self::C];

    /// The text a document writes.
    pub fn label(self) -> &'static str {
        match self {
            Self::A => "A",
            Self::C => "C",
        }
    }

    /// The option a text names; `None` for any other text.
    pub fn from_label(label: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|option| option.label() == label)
    }
}

/// The certificate of a direct document's constant (`constant`): `complete`, `zero_convergent_root` and `not_requested`
/// are admitted; `incomplete` (no computed constant) is written by a run and refused by the admission; `partial` is the
/// header of a class sum over one chunk (`class-sum --chunk`; [`PARTIAL_CONSTANT`]), refused by every final reader.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum DirectCertificate {
    Complete,
    ZeroConvergentRoot,
    NotRequested,
    Incomplete,
    Partial,
}

impl DirectCertificate {
    /// Every certificate.
    pub const ALL: [Self; 5] =
        [Self::Complete, Self::ZeroConvergentRoot, Self::NotRequested, Self::Incomplete, Self::Partial];

    /// The text a document writes.
    pub fn label(self) -> &'static str {
        match self {
            Self::Complete => "complete",
            Self::ZeroConvergentRoot => "zero_convergent_root",
            Self::NotRequested => "not_requested",
            Self::Incomplete => "incomplete",
            Self::Partial => PARTIAL_CONSTANT,
        }
    }

    /// The certificate a text names; `None` for any other text.
    pub fn from_label(label: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|certificate| certificate.label() == label)
    }
}

/// The constant's flagged groups (the field [`FLAGGED_GROUPS_FIELD`]): no flagged group, every flagged group
/// resolved, or a flagged group unresolved.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FlaggedGroups {
    NoFlaggedGroup,
    FlaggedAllResolved,
    Unresolved,
}

impl FlaggedGroups {
    /// Every status.
    pub const ALL: [Self; 3] = [Self::NoFlaggedGroup, Self::FlaggedAllResolved, Self::Unresolved];

    /// The text a document writes.
    pub fn label(self) -> &'static str {
        match self {
            Self::NoFlaggedGroup => "no_flagged_group",
            Self::FlaggedAllResolved => "flagged_all_resolved",
            Self::Unresolved => "unresolved",
        }
    }

    /// The status a text names; `None` for any other text.
    pub fn from_label(label: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|status| status.label() == label)
    }
}

/// The field of the constant's flagged groups ([`FlaggedGroups`]).
pub const FLAGGED_GROUPS_FIELD: &str = "constant_flagged_groups";
/// The field of the retained constant groups (an array).
pub const RETAINED_GROUPS_FIELD: &str = "retained_constant_groups";
/// The field of the coloured elements' support-level checks (a boolean).
pub const ELEMENTS_CLEAN_FIELD: &str = "coloured_elements_clean";
/// The three flagged-group fields a direct document carries: raw records, contracted lines and the header of a
/// `/2` class record.
pub const D21_FIELDS: [&str; 3] = [FLAGGED_GROUPS_FIELD, RETAINED_GROUPS_FIELD, ELEMENTS_CLEAN_FIELD];

/// The field of the erased retained groups: an array of [`ErasedGroup`] entries that the contraction tool writes on a
/// contracted line (`gammaloop-contract-networks contract --second-verdicts`) and the class sum on a class header,
/// beside the three flagged-group fields, with `constant_flagged_groups` `flagged_all_resolved`, or
/// `no_flagged_group` when every entry is of an element ([`elements_erased`]). It is NOT one of [`DIRECT_FIELDS`] and
/// a raw record never carries it (`ErasedGroupsOnRawRecord`: the engine never writes it).
pub const ERASED_GROUPS_FIELD: &str = "erased_groups";

/// The location of a document's own retained groups (its `retained_constant_groups`) in an erased group's name; an
/// element's groups are at `element:<i>` (the raw record's `elements[i]`).
pub const RECORD_LOCATION: &str = "record";

/// The mass states a retained group names (`identified`: after the mass identification; `before_mass_identification`).
pub const RETAINED_MASS_STATES: [&str; 2] = ["identified", "before_mass_identification"];

/// The CONTENT of a retained group: the graph, the location (`record` or `element:<i>`), the key `(r, k)`, the mass
/// state and the sha256 of the group's `terms` text. It is what an erased group's name states
/// ([`RetainedContent::name`]: `<graph>/<location>/(r,k)/<mass_state>/<first 16 hex of terms_sha256>`, with its
/// `terms_sha256` beside). The group's `factor` is bound through its terms (every term of a group carries the group's
/// factor; the contraction tool compares the factor with the second decider's verdict line), and two retained groups of
/// one document with the same content are refused by [`erasure_coverage`] (the erasure could not tell them apart).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct RetainedContent {
    /// The graph.
    pub graph: String,
    /// `record` or `element:<i>`.
    pub location: String,
    /// The key's `r`.
    pub r: u64,
    /// The key's `k`.
    pub k: u64,
    /// One of [`RETAINED_MASS_STATES`].
    pub mass_state: String,
    /// The sha256 of the group's `terms` text.
    pub terms_sha256: String,
}

impl RetainedContent {
    /// The content of the retained group `group` (an object with the texts `graph`, `mass_state`, `factor`, `terms`
    /// and the unsigned integers `r`, `k`, as the engine writes it) at `location`, and its factor beside.
    ///
    /// # Errors
    ///
    /// A field missing or mistyped, an unknown mass state, empty terms.
    pub fn of_group(group: &Value, location: &str) -> Result<(Self, String), String> {
        let text = |name: &str| {
            group[name].as_str().map(str::to_owned).ok_or_else(|| format!("the retained group has no text {name}"))
        };
        let number = |name: &str| {
            group[name].as_u64().ok_or_else(|| format!("the retained group has no unsigned integer {name}"))
        };
        let mass_state = text("mass_state")?;
        if !RETAINED_MASS_STATES.contains(&mass_state.as_str()) {
            return Err(format!("the retained group has the unknown mass_state {mass_state}"));
        }
        let terms = text("terms")?;
        if terms.is_empty() {
            return Err("the retained group has empty terms".into());
        }
        let content = Self {
            graph: text("graph")?,
            location: location.to_owned(),
            r: number("r")?,
            k: number("k")?,
            mass_state,
            terms_sha256: crate::group_graphs::sha256_hex(terms.as_bytes()),
        };
        Ok((content, text("factor")?))
    }

    /// The erased group's name: `<graph>/<location>/(r,k)/<mass_state>/<first 16 hex of terms_sha256>`.
    pub fn name(&self) -> String {
        format!(
            "{}/{}/({},{})/{}/{}",
            self.graph,
            self.location,
            self.r,
            self.k,
            self.mass_state,
            self.terms_sha256.get(..16).unwrap_or(self.terms_sha256.as_str())
        )
    }

    /// The content an erased group states: its name read back ([`RetainedContent::name`] of the result must be the
    /// name, the 16 hex its `terms_sha256`'s first 16), its `terms_sha256`.
    ///
    /// # Errors
    ///
    /// No `terms_sha256`, a name of another shape, a location other than `record` or `element:<i>`, an unknown mass
    /// state, a name that does not state the `terms_sha256`; a group of the record itself that the gate's word on a
    /// group at an element erases ([`GATE_ELEMENT_DECIDERS`]).
    pub fn of_erased(entry: &ErasedGroup) -> Result<Self, String> {
        let name = &entry.group;
        let terms_sha256 =
            entry.terms_sha256.clone().ok_or_else(|| format!("the erased group {name} has no terms_sha256"))?;
        let parts: Vec<&str> = name.rsplitn(5, '/').collect();
        let [_, mass_state, rk, location, graph] = parts.as_slice() else {
            return Err(format!("the erased group's name {name} is not <graph>/<location>/(r,k)/<mass_state>/<sha16>"));
        };
        let (r, k) = rk
            .strip_prefix('(')
            .and_then(|x| x.strip_suffix(')'))
            .and_then(|x| x.split_once(','))
            .and_then(|(r, k)| Some((r.parse::<u64>().ok()?, k.parse::<u64>().ok()?)))
            .ok_or_else(|| format!("the erased group's name {name} has the key {rk}, not (r,k)"))?;
        let element = location
            .strip_prefix("element:")
            .is_some_and(|i| !i.is_empty() && i.bytes().all(|b| b.is_ascii_digit()));
        if *location != RECORD_LOCATION && !element {
            return Err(format!("the erased group's name {name} has the location {location}"));
        }
        if !element && entry.deciders.contains_key(GATE_ELEMENT_DECIDERS[0]) {
            return Err(format!("the erased group {name} is of the record itself, and the words on it are for an element"));
        }
        if !RETAINED_MASS_STATES.contains(mass_state) {
            return Err(format!("the erased group's name {name} has the unknown mass state {mass_state}"));
        }
        let content = Self {
            graph: (*graph).to_owned(),
            location: (*location).to_owned(),
            r,
            k,
            mass_state: (*mass_state).to_owned(),
            terms_sha256,
        };
        if content.name() != *name {
            return Err(format!(
                "the erased group's name {name} does not state its terms_sha256 {} (or is not canonical)",
                content.terms_sha256
            ));
        }
        Ok(content)
    }
}

/// THE coverage of the flagged-group resolution (the ONE rule for every reader of the fields:
/// [`DirectStamp::unresolved`] for a member's stamp and a class's join, [`admit_direct_class_record`] for a class
/// header). `Ok` only if:
/// - every entry of `erased` is read by the binding's reader ([`ErasedGroup::read`]) and is a COMPLETE two-decider
///   erasure ([`ErasedGroup::complete_erasure`]: deciders exactly [`crate::mu_ladder::binding::ERASED_GROUP_DECIDERS`],
///   each `zero`, the terms' sha256 and the complete identity), and no two entries state one content;
/// - the document's retained groups `retained` (location `record`) are non-empty, each with `reader_outcome` `zero`,
///   no two of one content ([`RetainedContent`]), and each is named by an entry;
/// - every entry of location `record` names one of them.
///
/// Entries of an element location (`element:<i>`) name groups the document does not hold (a contracted line drops its
/// elements); the gate's fill re-derives the coverage of every entry from the RAW record.
///
/// # Errors
///
/// The first gap, in words.
pub fn erasure_coverage(retained: &[Value], erased: &[Value]) -> Result<(), String> {
    if retained.is_empty() {
        return Err("no retained group to erase".into());
    }
    let named = erased_contents(erased)?;
    let mut held: BTreeSet<RetainedContent> = BTreeSet::new();
    for (i, group) in retained.iter().enumerate() {
        let at = format!("{RETAINED_GROUPS_FIELD}[{i}]");
        if group["reader_outcome"] != "zero" {
            return Err(format!(
                "{at}: reader_outcome {} (an erasure needs the exact reduction's zero)",
                group["reader_outcome"]
            ));
        }
        let (content, _) = RetainedContent::of_group(group, RECORD_LOCATION).map_err(|e| format!("{at}: {e}"))?;
        if !named.contains(&content) {
            return Err(format!("{at}: the retained group {} is not erased", content.name()));
        }
        if !held.insert(content.clone()) {
            return Err(format!("{at}: two retained groups of the content {} (refused)", content.name()));
        }
    }
    if let Some(extra) = named.iter().find(|c| c.location == RECORD_LOCATION && !held.contains(*c)) {
        return Err(format!("the erased group {} names no retained group of the document", extra.name()));
    }
    Ok(())
}

/// The contents the entries of `erased` name, each entry a COMPLETE two-decider erasure, no content twice.
///
/// # Errors
///
/// The first defect, in words.
pub fn erased_contents(erased: &[Value]) -> Result<BTreeSet<RetainedContent>, String> {
    let mut named: BTreeSet<RetainedContent> = BTreeSet::new();
    for (i, entry) in erased.iter().enumerate() {
        let at = format!("{ERASED_GROUPS_FIELD}[{i}]");
        let group = ErasedGroup::read(entry, &at)?;
        group.complete_erasure().map_err(|e| format!("{at}: {e}"))?;
        let content = RetainedContent::of_erased(&group).map_err(|e| format!("{at}: {e}"))?;
        if !named.insert(content) {
            return Err(format!("{at}: the erased group {} is stated twice", group.group));
        }
    }
    Ok(named)
}

/// Whether the erased groups `erased` of a document whose own constant has NO flagged group (`no_flagged_group`, no
/// retained group) are the two-decider erasure of coloured elements' groups: at least one entry, each complete, no
/// content twice, and every one at an element (`element:<i>`), none of the record itself. That they are ALL the raw
/// record's groups is decided where the raw record is at hand (the contraction tool's erasure; the gate).
///
/// # Errors
///
/// The first gap, in words.
pub fn elements_erased(erased: &[Value]) -> Result<(), String> {
    let named = erased_contents(erased)?;
    if named.is_empty() {
        return Err(format!("{ERASED_GROUPS_FIELD} is empty"));
    }
    match named.iter().find(|c| c.location == RECORD_LOCATION) {
        Some(own) => Err(format!(
            "the erased group {} is of the record itself, which states no retained group",
            own.name()
        )),
        None => Ok(()),
    }
}

/// The empty state of the three flagged-group fields: no flagged group, no retained group, the coloured
/// elements clean.
pub fn d21_empty() -> [(&'static str, Value); 3] {
    [
        (FLAGGED_GROUPS_FIELD, Value::from(FlaggedGroups::NoFlaggedGroup.label())),
        (RETAINED_GROUPS_FIELD, json!([])),
        (ELEMENTS_CLEAN_FIELD, Value::from(true)),
    ]
}

/// Why a document's witness C12 was not computed (`c12.not_computed`, beside `computed: false`). A closed enum: one
/// reason, the direct method (C12 reads the evanescent tag, which the direct method does not produce). A tagged
/// record carries no `not_computed`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum C12NotComputed {
    DirectScheme,
}

impl C12NotComputed {
    /// Every reason.
    pub const ALL: [Self; 1] = [Self::DirectScheme];

    /// The text a document writes (`not_computed`).
    pub fn label(self) -> &'static str {
        match self {
            Self::DirectScheme => "direct_scheme",
        }
    }

    /// The sentence a raw record writes beside it (`reason`).
    pub fn reason(self) -> &'static str {
        match self {
            Self::DirectScheme => {
                "direct scheme: C12 reads the evanescent tag, which the direct scheme does not produce (not run)"
            }
        }
    }

    /// The reason a text names; `None` for any other text.
    pub fn from_label(label: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|reason| reason.label() == label)
    }
}

/// THE coordinate `(r, k)` of a record's key: both fields unsigned integers that fit the key writer's `u32` (checked
/// once here, never narrowed later); `None` otherwise.
pub fn key_coordinate(key: &Value) -> Option<(u32, u32)> {
    let r = u32::try_from(key["r"].as_u64()?).ok()?;
    let k = u32::try_from(key["k"].as_u64()?).ok()?;
    Some((r, k))
}

/// The fields of a document of the direct form beyond a tagged one (a raw record or a contracted line): the stamp
/// (`direct_option`, `constant`), the run's identity of the colour (`insertion_roles`), the symbols (`symbols`, always
/// `null`: the direct method takes no override, and `regularization_sha256`, the digest of the model's four
/// regularization symbols, `gammaloop_api::commands::renormalize::regularization_sha256`), the run's loop
/// normalisation (`loop_normalisation`, `gammaloop_api::commands::renormalize::loop_normalisation`), the support-level
/// checks of the coloured elements (`coloured_elements_clean`) and the constant's flagged groups.
pub const DIRECT_FIELDS: [&str; 9] = [
    "direct_option",
    "constant",
    "insertion_roles",
    "symbols",
    "regularization_sha256",
    "loop_normalisation",
    "coloured_elements_clean",
    "constant_flagged_groups",
    "retained_constant_groups",
];

/// The fields of a document of option C beside [`DIRECT_FIELDS`]: the fallbacks, the counts by channel at the root and
/// the requested orders. Admitted only on a direct document of option C (a raw record, a contracted line, a member a
/// class sum flattened from one), where they are REQUIRED with their types ([`check_option_c_fields`]); a tagged
/// document or one of option A carrying one is refused by name. The `/1` reading of a contracted line
/// ([`contracted_line_v1`]) strips them with the direct fields. Moved here from `gammaloop-api`'s `contract_networks`
/// with the admission.
pub const OPTION_C_LINE_FIELDS: [&str; 6] = [
    "fallbacks",
    "root_channels",
    "scalar_order_max",
    "root_scalar_order_max",
    "master_order_max",
    "master_depth_max",
];

/// The eight counts of option C's `root_channels` (`gammalooprs::uv::evaluation::RootChannels`; written by
/// `gammaloop_api::commands::renormalize::insert_option_c_fields`).
pub const ROOT_CHANNEL_KEYS: [&str; 8] =
    ["certified", "pole", "constant", "zero_constant", "fallbacks", "margin", "empty", "mixed"];

/// The six fields of an option-C graph document, a raw record or a contracted line (both admitted by
/// [`admit_direct_member`]), REQUIRED with their types: `fallbacks` a count equal to `root_channels.fallbacks`;
/// `root_channels` an object of exactly the eight counts [`ROOT_CHANNEL_KEYS`]; `scalar_order_max`,
/// `root_scalar_order_max`, `master_order_max` and `master_depth_max` an integer or null, the last two both null
/// or both set. Refusals: `MissingOptionCField`, `InvalidOptionCField`, `OptionCFallbacksDisagree`. Moved here
/// unchanged from `gammaloop-api`'s `renormalize` with the admission.
pub fn check_option_c_fields(document: &Value, id: &str) -> std::result::Result<(), String> {
    let field = |name: &str| {
        document
            .get(name)
            .ok_or_else(|| format!("MissingOptionCField: {id} of direct_option C has no field {name}"))
    };
    let invalid = |name: &str, value: &Value| format!("InvalidOptionCField: {id} has {name} {value}");
    let fallbacks = field("fallbacks")?;
    let fallbacks = fallbacks.as_u64().ok_or_else(|| invalid("fallbacks", fallbacks))?;
    let channels = field("root_channels")?;
    let counts = channels.as_object().ok_or_else(|| invalid("root_channels", channels))?;
    let names: BTreeSet<&str> = counts.keys().map(String::as_str).collect();
    if names != ROOT_CHANNEL_KEYS.into_iter().collect::<BTreeSet<_>>()
        || counts.values().any(|count| count.as_u64().is_none())
    {
        return Err(invalid("root_channels", channels));
    }
    if counts["fallbacks"].as_u64() != Some(fallbacks) {
        return Err(format!(
            "OptionCFallbacksDisagree: {id} has fallbacks {fallbacks} and root_channels.fallbacks {}",
            counts["fallbacks"]
        ));
    }
    for name in ["scalar_order_max", "root_scalar_order_max", "master_order_max", "master_depth_max"] {
        let value = field(name)?;
        if !(value.is_null() || value.is_i64()) {
            return Err(invalid(name, value));
        }
    }
    let (order, depth) = (field("master_order_max")?, field("master_depth_max")?);
    if order.is_null() != depth.is_null() {
        return Err(format!(
            "InvalidOptionCField: {id} has master_order_max {order} and master_depth_max {depth} (both null or both set)"
        ));
    }
    Ok(())
}

/// The stamp of a document of the direct form, as admitted ([`admit_direct_member`]) and as joined
/// ([`join_direct_stamps`]).
#[derive(Debug, Clone, PartialEq)]
pub struct DirectStamp {
    /// `A` or `C`.
    pub option: String,
    /// `complete`, `zero_convergent_root` or `not_requested` (`incomplete` is refused at admission).
    pub constant: String,
    /// The constant's flagged groups: `no_flagged_group`, `flagged_all_resolved`, `unresolved`.
    pub flagged: String,
    /// The support-level checks of the coloured elements, done and clean (always a boolean; a record without the
    /// checks is refused at admission).
    pub elements_clean: bool,
    /// The retained constant groups (a contracted line carries them without their terms' text).
    pub retained: Vec<Value>,
    /// The run's insertion roles, sorted (which vertices are sources: the colour).
    pub insertion_roles: Vec<String>,
    /// The run's symbol override: always `null` (an override is refused at admission).
    pub symbols: Value,
    /// The digest of the model's four regularization symbols (`gammaloop_api::commands::renormalize::regularization_sha256`).
    pub regularization_sha256: String,
    /// The run's loop normalisation (`gammaloop_api::commands::renormalize::loop_normalisation`).
    pub loop_normalisation: Value,
    /// The erased retained groups ([`ERASED_GROUPS_FIELD`]): `None` on a raw record (always) and on a document
    /// without the field; the entries as the document carries them (a join: every member's, in order).
    pub erased: Option<Vec<Value>>,
}

impl DirectStamp {
    /// The stamp's fields as a document writes them ([`ERASED_GROUPS_FIELD`] last, only when the stamp carries erased
    /// groups).
    pub fn fields(&self) -> Vec<(&'static str, Value)> {
        let mut fields = vec![
            ("direct_option", Value::from(self.option.clone())),
            ("constant", Value::from(self.constant.clone())),
            ("constant_flagged_groups", Value::from(self.flagged.clone())),
            ("coloured_elements_clean", Value::from(self.elements_clean)),
            ("retained_constant_groups", Value::from(self.retained.clone())),
            ("insertion_roles", Value::from(self.insertion_roles.clone())),
            ("symbols", self.symbols.clone()),
            ("regularization_sha256", Value::from(self.regularization_sha256.clone())),
            ("loop_normalisation", self.loop_normalisation.clone()),
        ];
        fields.extend(self.erased_field());
        fields
    }

    /// The stamp's [`ERASED_GROUPS_FIELD`] as a document writes it beside the fields (a contracted line's raw
    /// fields, a class record's `/2` header); `None` when the stamp carries no erased group.
    pub fn erased_field(&self) -> Option<(&'static str, Value)> {
        self.erased.as_ref().map(|erased| (ERASED_GROUPS_FIELD, Value::from(erased.clone())))
    }

    /// The stamp's three flagged-group fields ([`D21_FIELDS`]), as a class record's `/2` header writes them.
    pub fn d21_fields(&self) -> [(&'static str, Value); 3] {
        [
            (FLAGGED_GROUPS_FIELD, Value::from(self.flagged.clone())),
            (RETAINED_GROUPS_FIELD, Value::from(self.retained.clone())),
            (ELEMENTS_CLEAN_FIELD, Value::from(self.elements_clean)),
        ]
    }

    /// Whether the stamp leaves the value unresolved (a flagged group of the constant retained and not erased by both
    /// deciders, or a coloured element whose support-level checks failed; [`unresolved_d21`]).
    pub fn unresolved(&self) -> bool {
        unresolved_d21(
            FlaggedGroups::from_label(&self.flagged),
            self.elements_clean,
            &self.retained,
            self.erased.as_deref(),
        )
    }
}

/// THE decider of the flagged-group rule (one place for a member's stamp, [`DirectStamp::unresolved`], and a class
/// header's, [`admit_direct_class_record`]: ONE rule for every reader of the fields). Resolved: `no_flagged_group`
/// with the coloured elements clean, and any erased groups it carries the complete erasure of elements' groups
/// ([`elements_erased`]); `flagged_all_resolved` ONLY with the coloured elements clean AND the document's own
/// `erased_groups` covering every one of its retained groups by content, each a complete two-decider erasure
/// ([`erasure_coverage`]). Everything else is unresolved: `unresolved`, an unknown status, `flagged_all_resolved`
/// without `erased_groups` or with a gap. (The engine never writes `flagged_all_resolved`:
/// `exact_zero::constant_status`.)
fn unresolved_d21(
    flagged: Option<FlaggedGroups>,
    elements_clean: bool,
    retained: &[Value],
    erased: Option<&[Value]>,
) -> bool {
    match flagged {
        Some(FlaggedGroups::NoFlaggedGroup) => {
            !elements_clean || erased.is_some_and(|erased| elements_erased(erased).is_err())
        }
        Some(FlaggedGroups::FlaggedAllResolved) => {
            !elements_clean || erased.is_none_or(|erased| erasure_coverage(retained, erased).is_err())
        }
        Some(FlaggedGroups::Unresolved) | None => true,
    }
}

/// A document's [`ERASED_GROUPS_FIELD`]: `None` when absent; else an array on a document that TRANSPORTS the stamp (a
/// contracted line, a member a class sum flattened from one, a class header) whose flagged status is
/// `flagged_all_resolved`, or `no_flagged_group` with entries of elements only ([`elements_erased`]). Refused by name:
/// on a raw record (`ErasedGroupsOnRawRecord`: the engine never writes it), not an array (`InvalidDirectField`), beside
/// another flagged status or `no_flagged_group` with any other entry (`InconsistentErasedGroups`). Whether the entries
/// cover the retained groups is the rule's ([`erasure_coverage`]), never a refusal here.
fn admit_erased(
    document: &Value,
    at: &str,
    flagged: FlaggedGroups,
    transported: bool,
) -> Result<Option<Vec<Value>>, String> {
    let Some(erased) = document.get(ERASED_GROUPS_FIELD) else {
        return Ok(None);
    };
    if !transported {
        return Err(format!(
            "ErasedGroupsOnRawRecord: {at} is a raw record and carries {ERASED_GROUPS_FIELD} (only the contraction \
             tool writes it, on a contracted line)"
        ));
    }
    let erased = erased
        .as_array()
        .ok_or_else(|| format!("InvalidDirectField: {at} has {ERASED_GROUPS_FIELD} {erased}"))?;
    let gap = match flagged {
        FlaggedGroups::FlaggedAllResolved => None,
        FlaggedGroups::NoFlaggedGroup => elements_erased(erased).err(),
        FlaggedGroups::Unresolved => Some("no erasure resolves that status".to_owned()),
    };
    if let Some(gap) = gap {
        return Err(format!(
            "InconsistentErasedGroups: {at} has {ERASED_GROUPS_FIELD} beside constant_flagged_groups {} ({gap})",
            flagged.label()
        ));
    }
    Ok(Some(erased.clone()))
}

/// A document's `direct_option` (one reading for a member and a class header; `at` names the document in the
/// refusal).
fn admit_option(document: &Value, at: &str) -> Result<DirectOptionLabel, String> {
    let option = document["direct_option"]
        .as_str()
        .ok_or_else(|| format!("MissingDirectField: {at} has no field direct_option"))?;
    DirectOptionLabel::from_label(option).ok_or_else(|| format!("UnknownDirectOption: {at} has direct_option {option}"))
}

/// A document's `constant`, one of the three admitted certificates (one reading for a member and a class header):
/// `incomplete` and `partial` refused by name, any other text `UnknownCertificate`. The join's sample asks it too,
/// before two records are compared (`compare_records::join_sample`).
///
/// # Errors
///
/// The refusal by its name.
pub fn admit_constant(document: &Value, at: &str) -> Result<DirectCertificate, String> {
    let constant = document["constant"]
        .as_str()
        .ok_or_else(|| format!("MissingDirectField: {at} has no field constant"))?;
    match DirectCertificate::from_label(constant) {
        Some(
            certificate @ (DirectCertificate::Complete
            | DirectCertificate::ZeroConvergentRoot
            | DirectCertificate::NotRequested),
        ) => Ok(certificate),
        Some(DirectCertificate::Incomplete) => {
            Err(format!("IncompleteConstant: {at} is certified incomplete (no computed constant)"))
        }
        // a class sum over one chunk (`class-sum --chunk`): never summed further
        Some(DirectCertificate::Partial) => Err(format!(
            "PartialClassRecord: {at} has the constant partial (a sum over one chunk, not a class's sum)"
        )),
        None => Err(format!("UnknownCertificate: {at} has the certificate {constant}")),
    }
}

/// The keys of a graph's document whose constant has the certificate `certificate`: an array of direct coordinates
/// `(r = 0, k >= 0)`, each once; none under `zero_convergent_root`, and not the constant `(0, 0)` under `not_requested`.
/// The join's sample asks it too, before two records are compared (`compare_records::join_sample`).
///
/// # Errors
///
/// The refusal by its name.
pub fn admit_graph_keys(document: &Value, certificate: DirectCertificate, at: &str) -> Result<(), String> {
    let keys = document["keys"]
        .as_array()
        .ok_or_else(|| format!("MissingDirectField: {at} has no array keys"))?;
    let mut holds_constant = false;
    let mut seen = BTreeSet::new();
    for key in keys {
        match key_coordinate(key) {
            Some((0, k)) => holds_constant |= k == 0,
            _ => return Err(format!("InvalidDirectKey: {at} has the key (r {}, k {})", key["r"], key["k"])),
        }
        if !seen.insert(key_coordinate(key)) {
            return Err(format!("{DUPLICATE_KEY}: {at} has the key (r {}, k {}) twice", key["r"], key["k"]));
        }
    }
    if certificate == DirectCertificate::ZeroConvergentRoot && !keys.is_empty() {
        return Err(format!("ZeroConvergentRootWithKey: {at} is certified zero_convergent_root and carries keys"));
    }
    if certificate == DirectCertificate::NotRequested && holds_constant {
        return Err(format!("ConstantWithoutCertificate: {at} is pole-only (not_requested) and carries (0, 0)"));
    }
    Ok(())
}

/// A document's three flagged-group fields (one reading for a member and a class header): the flagged status, one of
/// the three and agreeing with the retained groups (`InconsistentFlaggedGroups`); the retained groups, an array;
/// `coloured_elements_clean`, a boolean, never absent or null (`UncheckedColouredElements`: the checks are owed on
/// every direct document).
fn admit_d21(document: &Value, at: &str) -> Result<(FlaggedGroups, Vec<Value>, bool), String> {
    let flagged = document["constant_flagged_groups"]
        .as_str()
        .ok_or_else(|| format!("MissingDirectField: {at} has no field constant_flagged_groups"))?;
    let retained = document["retained_constant_groups"]
        .as_array()
        .ok_or_else(|| format!("MissingDirectField: {at} has no array retained_constant_groups"))?
        .clone();
    let status = match (FlaggedGroups::from_label(flagged), retained.is_empty()) {
        (Some(status @ FlaggedGroups::NoFlaggedGroup), true)
        | (Some(status @ (FlaggedGroups::FlaggedAllResolved | FlaggedGroups::Unresolved)), false) => status,
        _ => {
            return Err(format!(
                "InconsistentFlaggedGroups: {at} has constant_flagged_groups {flagged} with {} retained groups",
                retained.len()
            ));
        }
    };
    // the coloured elements' support-level checks: a boolean, never absent or null (the checks are owed on every
    // direct record)
    let elements_clean = match document.get("coloured_elements_clean") {
        Some(Value::Bool(clean)) => *clean,
        None | Some(Value::Null) => {
            return Err(format!(
                "UncheckedColouredElements: {at} has no coloured_elements_clean (the coloured elements' checks were not \
                 done)"
            ));
        }
        Some(other) => return Err(format!("InvalidDirectField: {at} has coloured_elements_clean {other}")),
    };
    Ok((status, retained, elements_clean))
}

/// THE admission of ONE document of the direct form (the same function for a raw record, `form_field` = `key_form`,
/// and a contracted line, `value_form`): `None` for a tagged document, which may carry no direct field. Refused by
/// name: a missing field; an option outside `A`, `C`; a certificate outside the four, or `incomplete`; keys that are
/// not an array of direct coordinates `(r = 0, k >= 0)`; a key under `zero_convergent_root`; the constant `(0, 0)`
/// under `not_requested`; a flagged status that is not one of the three or does not agree with the retained groups; a
/// `coloured_elements_clean` that is not a boolean; a document written at record level `none` or with `elements: null`
/// (a raw record, a contracted line or a member flattened from one); on a raw record, element records missing,
/// incomplete or contradicting the aggregate. The constant `partial` of a one-chunk class sum (`PartialClassRecord`);
/// a symbols override (`DirectSymbolOverrideRefused`), a `regularization_sha256` that is not a sha256, a
/// `loop_normalisation` without its two texts or with a `loop_ratio` other than the record's own; a
/// `loop_normalisation` with a key other than the three of [`DIRECT_LOOP_NORMALISATION`] or a `normalization` that is
/// not a text; a loop normalisation other than [`DIRECT_LOOP_NORMALISATION`] (`DirectNormalisationRefused`: a legacy
/// stamp without `normalization`, `FMFTandMATAD`; the join checks it again). The admission checks that a record is
/// CONSISTENT as the engine writes it; it is not a tamper detector, an edited or disguised record is refused by the
/// completion check's binding, at every production reader. On a raw record an element without the key `prescription`
/// (an explicit `null` is a convergent support), and a subtracted element of a source-bearing support with ghost
/// number 1 whose prescription is not `ColouredPolePart` (`UncheckedColouredElements`); a document that supplies
/// `elements` beside a transported stamp (`ElementsBesideTransportedStamp`). Option C (ported onto `ng-direct`): its
/// six fields [`OPTION_C_LINE_FIELDS`] on a tagged document (`DirectFieldOnTaggedRecord`) or on one of option A
/// (`OptionCFieldOnOptionA`), and on a document of option C a missing or ill-typed one ([`check_option_c_fields`]).
pub fn admit_direct_member(document: &Value, form_field: &str) -> std::result::Result<Option<DirectStamp>, String> {
    let id = document["id"].as_str().unwrap_or("?").to_owned();
    // option C's instrumentation is carried by option C's documents only
    if document[form_field] != DIRECT_VALUE_FORM {
        // The erased groups are a direct field too (never on a tagged document); option C's six fields after them
        // (a document the earlier checks refuse keeps their message)
        if let Some(field) = DIRECT_FIELDS
            .iter()
            .chain([&ERASED_GROUPS_FIELD])
            .chain(OPTION_C_LINE_FIELDS.iter())
            .find(|field| document.get(**field).is_some())
        {
            return Err(format!(
                "DirectFieldOnTaggedRecord: {id} of {form_field} {} carries the direct field {field}",
                document[form_field]
            ));
        }
        return Ok(None);
    }
    let text = |name: &str| -> std::result::Result<String, String> {
        document[name]
            .as_str()
            .map(str::to_owned)
            .ok_or_else(|| format!("MissingDirectField: {id} has no field {name}"))
    };
    let option_label = admit_option(document, &id)?;
    let option = option_label.label().to_owned();
    if option_label != DirectOptionLabel::C {
        if let Some(field) = OPTION_C_LINE_FIELDS.iter().find(|field| document.get(**field).is_some()) {
            return Err(format!(
                "OptionCFieldOnOptionA: {id} of direct_option {option} carries option C's field {field}"
            ));
        }
    } else {
        check_option_c_fields(document, &id)?;
    }
    let certificate = admit_constant(document, &id)?;
    let constant = certificate.label().to_owned();
    admit_graph_keys(document, certificate, &id)?;
    // the colour and the symbols of the run: compared across a sum's members
    let mut insertion_roles: Vec<String> = document["insertion_roles"]
        .as_array()
        .ok_or_else(|| format!("MissingDirectField: {id} has no array insertion_roles"))?
        .iter()
        .map(|role| role.as_str().map(str::to_owned))
        .collect::<Option<_>>()
        .ok_or_else(|| format!("InvalidDirectField: {id} has insertion_roles {}", document["insertion_roles"]))?;
    insertion_roles.sort();
    // the symbols are the model's: `symbols` is null, and the digest of the model's four regularization symbols is
    // stated (a join refuses two digests, a sum one that is not its model's)
    let symbols = document
        .get("symbols")
        .cloned()
        .ok_or_else(|| format!("MissingDirectField: {id} has no field symbols"))?;
    if !symbols.is_null() {
        return Err(format!(
            "DirectSymbolOverrideRefused: {id} carries the symbols override {symbols} (the direct method reads the \
             model's regularization block)"
        ));
    }
    let regularization_sha256 = text("regularization_sha256")?;
    if regularization_sha256.len() != 64 || !regularization_sha256.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err(format!("InvalidDirectField: {id} has regularization_sha256 {regularization_sha256}"));
    }
    // the run's loop normalisation: both texts, and the record's own loop ratio (an index-model run writes it
    // beside) the same
    let loop_normalisation = document
        .get("loop_normalisation")
        .cloned()
        .ok_or_else(|| format!("MissingDirectField: {id} has no field loop_normalisation"))?;
    let normalisation_text = |name: &str| loop_normalisation.get(name).and_then(Value::as_str).map(str::to_owned);
    let (Some(_), Some(ratio)) = (normalisation_text("additional_normalization"), normalisation_text("loop_ratio")) else {
        return Err(format!("InvalidDirectField: {id} has loop_normalisation {loop_normalisation}"));
    };
    // Beside the two texts, the run's `normalization` (a text)
    let shaped = loop_normalisation.as_object().is_some_and(|object| {
        object.keys().all(|key| DIRECT_LOOP_NORMALISATION.iter().any(|(name, _)| name == key))
            && object.get("normalization").is_none_or(Value::is_string)
    });
    if !shaped {
        return Err(format!("InvalidDirectField: {id} has loop_normalisation {loop_normalisation}"));
    }
    // The ONE admitted loop normalisation is checked at the member's own admission too (a stamp of an older build
    // without `normalization`, whose FMFTandMATAD and MSbar runs wrote the same two texts, and an FMFTandMATAD run are
    // refused HERE), and again by the join (`join_direct_stamps`)
    if !admitted_loop_normalisation(&loop_normalisation) {
        return Err(format!(
            "DirectNormalisationRefused: {id} has the loop normalisation {loop_normalisation}, not {}",
            admitted_loop_normalisation_value()
        ));
    }
    if let Some(own) = document.get("loop_ratio").filter(|own| own.as_str() != Some(ratio.as_str())) {
        return Err(format!(
            "InconsistentLoopRatio: {id} has the loop_ratio {own} beside the loop normalisation's {ratio}"
        ));
    }
    // the three flagged-group fields (a boolean coloured_elements_clean) and, where the record holds its element
    // records, the one their checks give (every coloured element's C1 clean in both mass states, no retained group)
    let (status, retained, elements_clean) = admit_d21(document, &id)?;
    let flagged = status.label().to_owned();
    // the coloured elements' evidence. A RAW direct record must hold its element records (not at record level none);
    // every element of prescription ColouredPolePart must carry its checks in BOTH mass states with all four flags of
    // C1, and its retained groups; the evidence (every coloured element clean in both states, none retained) must be
    // the aggregate. A contracted line, or a member the class sum flattened from one (its stamp says `contracted`),
    // transports the stamp this check established on the raw record. Every document of the direct form: one written at
    // record level none, or with `elements: null`, had no element records, so its aggregate was never checked: refused
    // (a contracted line copies `record_level` and drops `elements`).
    if document["record_level"] == "none" {
        return Err(format!("UncheckedColouredElements: {id} was written at record level none (no element records)"));
    }
    if document.get("elements").is_some_and(Value::is_null) {
        return Err(format!("UncheckedColouredElements: {id} has elements null (no element records)"));
    }
    let transported = form_field != "key_form"
        || read_stamp(document)
            .ok()
            .flatten()
            .is_some_and(|(_, state)| state == STATE_CONTRACTED);
    // The erased groups, only on a document that transports the stamp, only beside
    // `flagged_all_resolved` or, of elements only, `no_flagged_group` (a raw record never carries them:
    // `ErasedGroupsOnRawRecord`)
    let erased = admit_erased(document, &id, status, transported)?;
    if transported {
        // A transported stamp's document holds no element records (a contracted line drops them; its elements were
        // checked on the raw record): one that supplies them beside the stamp is a contradictory shape
        if document.get("elements").is_some() {
            return Err(format!(
                "ElementsBesideTransportedStamp: {id} supplies element records beside a transported stamp \
                 ({form_field} {}, the stamp {}): its elements are checked on the raw record only",
                document[form_field], document[STAMP_FIELD]
            ));
        }
    } else {
        let elements = document["elements"]
            .as_array()
            .ok_or_else(|| format!("UncheckedColouredElements: {id} has no array of element records"))?;
        // The record is CONSISTENT as the engine writes it (an edited or disguised record is refused by the completion
        // check's binding, at every production reader): every element names its prescription (an explicit null is a
        // convergent support), and a subtracted element (a prescription that is not null) of a source-bearing support
        // (a vertex role of the run's insertion roles) with ghost number 1 is ColouredPolePart, the writer's
        // prescription of such a support. No further inference.
        for element in elements {
            let support = &element["support"];
            let Some(prescription) = element.get("prescription") else {
                return Err(format!(
                    "UncheckedColouredElements: {id}: the element {support} has no prescription (an explicit null \
                     names a convergent support)"
                ));
            };
            let source_bearing = element["ct_identifier"]["vertex_roles"].as_array().is_some_and(|roles| {
                roles.iter().any(|role| role.as_str().is_some_and(|role| insertion_roles.iter().any(|own| own == role)))
            });
            if source_bearing
                && element["ghost_number"] == 1
                && !prescription.is_null()
                && prescription.as_str() != Some("ColouredPolePart")
            {
                return Err(format!(
                    "UncheckedColouredElements: {id}: the element {support} of a source-bearing support with ghost \
                     number 1 has the prescription {prescription}, not ColouredPolePart (the writer's prescription \
                     of a subtracted coloured support, whose checks are owed)"
                ));
            }
        }
        // the checked set: every element of prescription ColouredPolePart AND every element carrying checks (a
        // prescription changed by hand cannot hide a failed check); the evidence is compared with the aggregate always
        // (no element checked: the evidence is clean)
        let mut evidence = true;
        for element in elements
            .iter()
            .filter(|element| element["prescription"] == "ColouredPolePart" || element.get("checks").is_some())
        {
            let support = &element["support"];
            let clean = |name: &str| -> std::result::Result<bool, String> {
                let checks = element[name].as_object().ok_or_else(|| {
                    format!("UncheckedColouredElements: {id}: the coloured element {support} has no {name}")
                })?;
                let mut clean = true;
                for flag in ["auxiliary_mass", "logarithm", "master_constant", "float"] {
                    match checks.get(flag) {
                        Some(Value::Bool(raised)) => clean &= !raised,
                        _ => {
                            return Err(format!(
                                "UncheckedColouredElements: {id}: the coloured element {support} has no flag {flag} in \
                                 its {name}"
                            ));
                        }
                    }
                }
                Ok(clean)
            };
            let after = clean("checks")?;
            let before = clean("checks_before_mass_identification")?;
            let retained = element["retained_constant_groups"].as_array().ok_or_else(|| {
                format!("UncheckedColouredElements: {id}: the coloured element {support} has no retained_constant_groups")
            })?;
            evidence &= after && before && retained.is_empty();
        }
        if evidence != elements_clean {
            return Err(format!(
                "InconsistentColouredChecks: {id} has coloured_elements_clean {elements_clean} while its coloured element \
                 records say {evidence}"
            ));
        }
    }
    Ok(Some(DirectStamp {
        option,
        constant,
        flagged,
        elements_clean,
        retained,
        insertion_roles,
        symbols,
        regularization_sha256,
        loop_normalisation,
        erased,
    }))
}

/// THE join of the stamps of a sum's members (FINAL; the `direct.rs`): one option; the certificate is `complete` if
/// and only if every member is `complete` or `zero_convergent_root`, `not_requested` only if every member is
/// `not_requested`, every other mix refused by name; the flagged status is the worst of the members' (`unresolved`
/// over `flagged_all_resolved` over `no_flagged_group`), the elements are clean only if every member says so, and the
/// retained groups of every member are carried (a sum is never `complete` with the evidence dropped).
pub fn join_direct_stamps(members: &[DirectStamp]) -> std::result::Result<DirectStamp, String> {
    let Some(first) = members.first() else {
        return Err("DirectJoinEmpty: no member".into());
    };
    if let Some(other) = members.iter().find(|member| member.option != first.option) {
        return Err(format!("DirectOptionMix: the options {} and {} in one sum", first.option, other.option));
    }
    // one colour and one set of symbols (two role sets are two settings of the method)
    if let Some(other) = members.iter().find(|member| member.insertion_roles != first.insertion_roles) {
        return Err(format!(
            "DirectInsertionRolesMix: the insertion roles {:?} and {:?} in one sum",
            first.insertion_roles, other.insertion_roles
        ));
    }
    if let Some(other) = members.iter().find(|member| member.symbols != first.symbols) {
        return Err(format!("DirectSymbolsMix: the symbols {} and {} in one sum", first.symbols, other.symbols));
    }
    // one model's symbols and one loop normalisation
    if let Some(other) = members.iter().find(|member| member.regularization_sha256 != first.regularization_sha256) {
        return Err(format!(
            "DirectRegularizationMix: the regularization digests {} and {} in one sum",
            first.regularization_sha256, other.regularization_sha256
        ));
    }
    if let Some(other) = members.iter().find(|member| member.loop_normalisation != first.loop_normalisation) {
        return Err(format!(
            "DirectLoopNormalisationMix: the loop normalisations {} and {} in one sum",
            first.loop_normalisation, other.loop_normalisation
        ));
    }
    // The one loop normalisation for which the weight (-1)^(order - loops) of a sum holds, checked
    // HERE for every member, not only by the callers
    if let Some(member) = members.iter().find(|member| !admitted_loop_normalisation(&member.loop_normalisation)) {
        return Err(format!(
            "DirectNormalisationRefused: the loop normalisation {} is not {} (a stamp without normalization is of an \
             older build, whose FMFTandMATAD and MSbar runs wrote the same two texts)",
            member.loop_normalisation,
            admitted_loop_normalisation_value()
        ));
    }
    let certificates: BTreeSet<&str> = members.iter().map(|member| member.constant.as_str()).collect();
    // THE decider of a sum's certificate, from the first member joined with itself (one `zero_convergent_root`
    // member: `complete`)
    let constant = members
        .iter()
        .try_fold(None, |joined: Option<DirectCertificate>, member| {
            let certificate = DirectCertificate::from_label(&member.constant)?;
            join_certificates(joined.unwrap_or(certificate), certificate).map(Some)
        })
        .flatten()
        .ok_or_else(|| format!("CertificateMix: the certificates {certificates:?} in one sum"))?
        .label();
    let rank = |flagged: &str| match flagged {
        "unresolved" => 2,
        "flagged_all_resolved" => 1,
        _ => 0,
    };
    let flagged = members
        .iter()
        .map(|member| member.flagged.as_str())
        .max_by_key(|flagged| rank(flagged))
        .unwrap_or("no_flagged_group");
    let elements_clean = members.iter().all(|member| member.elements_clean);
    // The members' erased groups, every member's in order (as the retained groups); none when no member carries
    // any
    let erased = members.iter().any(|member| member.erased.is_some()).then(|| {
        members.iter().flat_map(|member| member.erased.iter().flatten().cloned()).collect::<Vec<Value>>()
    });
    Ok(DirectStamp {
        option: first.option.clone(),
        constant: constant.into(),
        flagged: flagged.into(),
        elements_clean,
        retained: members.iter().flat_map(|member| member.retained.iter().cloned()).collect(),
        insertion_roles: first.insertion_roles.clone(),
        symbols: first.symbols.clone(),
        regularization_sha256: first.regularization_sha256.clone(),
        loop_normalisation: first.loop_normalisation.clone(),
        erased,
    })
}

/// THE join of the certificates of two parts of a sum (one decider for the class sum's join, [`join_direct_stamps`],
/// and the closing's, `crate::direct::join`): `complete` if each is `complete` or `zero_convergent_root` (two
/// `zero_convergent_root` parts included), `not_requested` if both are `not_requested`; `None` for any other pair (a
/// mix, or a certificate no sum holds).
#[must_use]
pub fn join_certificates(a: DirectCertificate, b: DirectCertificate) -> Option<DirectCertificate> {
    use DirectCertificate::{Complete, NotRequested, ZeroConvergentRoot};
    match (a, b) {
        (Complete | ZeroConvergentRoot, Complete | ZeroConvergentRoot) => Some(Complete),
        (NotRequested, NotRequested) => Some(NotRequested),
        _ => None,
    }
}

/// The loop normalisation of every direct stamp that a join admits: Vakint's `normalization`, its
/// `additional_normalization` and the per-loop ratio they give, exact strings
/// (`gammaloop_api::commands::renormalize::loop_normalisation` writes them).
pub const DIRECT_LOOP_NORMALISATION: [(&str, &str); 3] =
    [("normalization", "MSbar"), ("additional_normalization", "-1"), ("loop_ratio", "-1")];

/// [`DIRECT_LOOP_NORMALISATION`] as the object a stamp carries.
fn admitted_loop_normalisation_value() -> Value {
    Value::Object(DIRECT_LOOP_NORMALISATION.iter().map(|(name, text)| ((*name).to_owned(), Value::from(*text))).collect())
}

/// Whether `loop_normalisation` is exactly [`DIRECT_LOOP_NORMALISATION`].
fn admitted_loop_normalisation(loop_normalisation: &Value) -> bool {
    loop_normalisation.as_object().is_some_and(|object| {
        object.len() == DIRECT_LOOP_NORMALISATION.len()
            && DIRECT_LOOP_NORMALISATION
                .iter()
                .all(|(name, text)| object.get(*name).and_then(Value::as_str) == Some(*text))
    })
}

/// The `/1` reading of a contracted line (the strict reader of this tree reads `/1`): a `/2` line is ADMITTED first
/// ([`admit_direct_member`] on the line, form `value_form`: the same admission as a raw record's), then read as the
/// line less its direct fields, with the tagged value form and schema; its stamp is kept beside. A `/1` line
/// unchanged. The version rule: `/2` if and only if the line carries the stamp.
pub fn contracted_line_v1(v: &Value) -> Result<(Value, Option<DirectStamp>), String> {
    let stamp = admit_direct_member(v, "value_form").map_err(|e| format!("contracted line: {e}"))?;
    let schema = v["contraction"]["schema"].clone();
    match (&stamp, schema.as_str()) {
        (Some(stamp_of), Some(CONTRACTED_SCHEMA_V2)) => {
            let mut plain = v.clone();
            let o = plain.as_object_mut().expect("an object");
            for f in DIRECT_FIELDS {
                o.remove(f);
            }
            // The erased groups travel with the stamp, not in the tagged reading
            o.remove(ERASED_GROUPS_FIELD);
            // so does a direct line's external space (`ContractedLine::read_any` reads it into the line's form; a
            // tagged line stating one keeps it here and is refused)
            o.remove(crate::direct::EXTERNAL_SPACE_FIELD);
            // option C's fields only on option C's lines (an option-A line carrying them is refused at the admission)
            if stamp_of.option == DirectOptionLabel::C.label() {
                for f in OPTION_C_LINE_FIELDS {
                    o.remove(f);
                }
            }
            o.insert("value_form".into(), json!("bmhv_blocks/2"));
            // the digest of the raw record too: a direct line's alone, and a sha256
            let digest = plain["contraction"].as_object_mut().and_then(|contraction| contraction.remove(RAW_LINE_FIELD));
            if let Some(digest) = digest.filter(|digest| !digest.as_str().is_some_and(is_sha256_hex)) {
                return Err(format!("RawLineDigest: a contracted line with the {RAW_LINE_FIELD} {digest}"));
            }
            // and the elements that the contraction closed
            closed_elements(&plain["contraction"]).map_err(|e| format!("contracted line: {e}"))?;
            if let Some(contraction) = plain["contraction"].as_object_mut() {
                contraction.remove(CLOSED_ELEMENTS_FIELD);
            }
            plain["contraction"]["schema"] = json!(CONTRACTED_SCHEMA);
            Ok((plain, stamp))
        }
        (None, Some(s)) if s != CONTRACTED_SCHEMA_V2 => Ok((v.clone(), None)),
        (Some(_), _) => Err(format!("DirectStampInSchemaV1: a contracted line of schema {schema} carries the direct stamp")),
        (None, _) => Err(format!("SchemaV2WithoutDirectStamp: a contracted line of schema {schema} without the direct stamp")),
    }
}

/// The two documents of the schema `/2` of a direct class: a sum over one chunk's contracted lines (`class-sum
/// --chunk`, its constant [`PARTIAL_CONSTANT`]) and the class record (the sum over the class's whole roster, its
/// constant the join's).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ClassDocumentMode {
    ChunkSum,
    ClassRecord,
}

impl ClassDocumentMode {
    /// Every mode.
    pub const ALL: [Self; 2] = [Self::ChunkSum, Self::ClassRecord];

    /// The mode's name (in refusals).
    pub fn label(self) -> &'static str {
        match self {
            Self::ChunkSum => "chunk_sum",
            Self::ClassRecord => "class_record",
        }
    }
}

/// THE admission of a `/2` class document of the direct form: `document` is the document as written (schema `/2`),
/// `mode` says which of the two it is, and `members` is the join ([`join_direct_stamps`]) of the admitted stamps of
/// the members the caller summed (a `partial` chunk sum's header carries no member certificate, so the caller passes
/// them). Refused by name:
/// - not a direct class document (`SchemaV2WithoutDirectStamp`, `DirectStampInSchemaV1`, `NotADirectClassDocument`);
/// - a join that is unresolved (`UnresolvedDirectConstant`: no class document is written for one) or that holds no
///   class certificate (`UnknownCertificate`: a join is `complete` or `not_requested`);
/// - a header that does not state the join: its option or one of the three flagged-group fields
///   (`ClassStampMismatch`), its constant (`partial` for a chunk sum, the join's for a class record:
///   `PartialClassRecord`, `ClassStampMismatch`), its `loop_ratio` (`ClassStampMismatch`: the join's loop
///   normalisation's);
/// - a join whose loop normalisation is not [`DIRECT_LOOP_NORMALISATION`] (`DirectNormalisationRefused`:
///   [`join_direct_stamps`] refuses one, and a join the caller passes is checked again);
/// - an outer key that is not a direct coordinate `(r = 0, k)` (`InvalidDirectKey`) or that repeats
///   (`duplicate_key`), and an outer key with no value (`EmptyClassKey`: the class sum writes a key only for a
///   non-zero sum, so an empty `by_invariant` is invalid);
/// - a full coordinate `(r, k, j, dimension_factor)` that repeats among the values or among the zero entries
///   (`duplicate_key`), a zero entry and a value at one full coordinate (`duplicate_key`; the seam), a basis index `j`
///   outside the record's basis (`BasisIndexOutOfRange`) or a malformed coordinate (`InvalidClassCoordinate`);
/// - the certificate's restriction on class keys: a join of pole-only members (`not_requested`) with a constant key
///   `k = 0`, as a value or as a zero entry (`ConstantWithoutCertificate`), in both modes.
///
/// Two invariants at one pole (one `(r, k)`, two `(j, dimension_factor)`) are two coordinates and pass.
pub fn admit_direct_class_document(
    document: &Value,
    mode: ClassDocumentMode,
    members: &DirectStamp,
    form: crate::networks::formats::ValueForm<'_>,
) -> Result<(), String> {
    let (header, class) = direct_class_header(document)?;
    // the join: resolved, of one class certificate
    if members.unresolved() {
        return Err(format!(
            "UnresolvedDirectConstant: class {class}: the members' join has constant_flagged_groups {} and \
             coloured_elements_clean {}",
            members.flagged, members.elements_clean
        ));
    }
    let certificate = DirectCertificate::from_label(&members.constant)
        .filter(|certificate| [DirectCertificate::Complete, DirectCertificate::NotRequested].contains(certificate))
        .ok_or_else(|| {
            format!("UnknownCertificate: class {class}: the members' join has the certificate {}", members.constant)
        })?;
    // the header states the join
    if header["direct_option"] != members.option.as_str() {
        return Err(format!(
            "ClassStampMismatch: class {class} states direct_option {}, its members {}",
            header["direct_option"], members.option
        ));
    }
    for (field, value) in members.d21_fields() {
        if header[field] != value {
            return Err(format!(
                "ClassStampMismatch: class {class} states {field} {}, its members {value}",
                header[field]
            ));
        }
    }
    // The members' erased groups beside the fields (absent when the join carries none)
    let joined_erased = members.erased_field().map(|(_, value)| value);
    if header.get(ERASED_GROUPS_FIELD) != joined_erased.as_ref() {
        return Err(format!(
            "ClassStampMismatch: class {class} states {ERASED_GROUPS_FIELD} {}, its members {}",
            header.get(ERASED_GROUPS_FIELD).unwrap_or(&Value::Null),
            joined_erased.as_ref().unwrap_or(&Value::Null)
        ));
    }
    // the join's loop normalisation: the one the weight (-1)^(order - loops) assumes, also for a join the caller
    // built; the header's loop ratio is the join's
    if !admitted_loop_normalisation(&members.loop_normalisation) {
        return Err(format!(
            "DirectNormalisationRefused: class {class}: the members' join has the loop normalisation {}",
            members.loop_normalisation
        ));
    }
    if header["loop_ratio"] != members.loop_normalisation["loop_ratio"] {
        return Err(format!(
            "ClassStampMismatch: class {class} states loop_ratio {}, its members' loop normalisation {}",
            header["loop_ratio"], members.loop_normalisation["loop_ratio"]
        ));
    }
    let constant = &header["constant"];
    match mode {
        // the gate judges whole classes
        ClassDocumentMode::ChunkSum if [CAMPAIGN_FIELD, VALUES_OF_FIELD].iter().any(|field| header.get(*field).is_some()) => {
            return Err(format!("CampaignMember: class {class}: a chunk sum with the verdict on a class"));
        }
        ClassDocumentMode::ChunkSum if constant != PARTIAL_CONSTANT => {
            return Err(format!(
                "ClassStampMismatch: class {class}: a chunk sum states the constant {constant}, not \
                 {PARTIAL_CONSTANT:?}"
            ));
        }
        ClassDocumentMode::ClassRecord if constant == PARTIAL_CONSTANT => {
            return Err(partial_class_refusal(&class));
        }
        ClassDocumentMode::ClassRecord if constant != members.constant.as_str() => {
            return Err(format!(
                "ClassStampMismatch: class {class} states the constant {constant}, its members' join {}",
                members.constant
            ));
        }
        _ => {}
    }
    // the header and the keys: a class record through the header-only admission (its header states the join, checked
    // above), a chunk sum's keys under the join's certificate (its header's constant is `partial`)
    match mode {
        ClassDocumentMode::ClassRecord => admit_direct_class_record(document, form).map(|_| ()),
        ClassDocumentMode::ChunkSum => {
            admit_class_keys(document, &class, certificate == DirectCertificate::NotRequested, form)
        }
    }
}

/// THE predicate of a class header with the direct stamp (the one predicate): the value form [`DIRECT_VALUE_FORM`] or
/// any of the header's five stamp fields (`direct_option`, `constant`, [`D21_FIELDS`]) or its [`ERASED_GROUPS_FIELD`].
pub fn class_header_stamped(header: &Value) -> bool {
    header["value_form"] == DIRECT_VALUE_FORM
        || ["direct_option", "constant"]
            .into_iter()
            .chain(D21_FIELDS)
            .chain([ERASED_GROUPS_FIELD])
            .any(|field| header.get(field).is_some())
}

/// The header of a `/2` class document (one check for both admissions) and its class; refused by name if the document
/// is not one: the schema rule v18, a `/2` document without the stamp (`SchemaV2WithoutDirectStamp`: `flavour` key of
/// `/2` is not read here) and a `/1` document with it (`DirectStampInSchemaV1`), any other (`NotADirectClassDocument`:
/// schema or header value form).
fn direct_class_header(document: &Value) -> Result<(&Value, String), String> {
    let header = &document["header"];
    let class = header["class"].as_str().unwrap_or("?").to_owned();
    let stamped = class_header_stamped(header);
    if document["schema"] == CLASS_RECORD_SCHEMA_V2 && !stamped {
        return Err(format!(
            "SchemaV2WithoutDirectStamp: class {class}: a class document of schema {CLASS_RECORD_SCHEMA_V2} without the \
             direct stamp (the flavour key of /2 is not read by this reader; refused)"
        ));
    }
    if document["schema"] == CLASS_RECORD_SCHEMA && stamped {
        return Err(format!(
            "DirectStampInSchemaV1: class {class}: a class document of schema {CLASS_RECORD_SCHEMA} carries the direct \
             stamp; a document with the direct stamp is {CLASS_RECORD_SCHEMA_V2} (refused)"
        ));
    }
    if document["schema"] != CLASS_RECORD_SCHEMA_V2 || header["value_form"] != DIRECT_VALUE_FORM {
        return Err(format!(
            "NotADirectClassDocument: class {class} has the schema {} and the value form {}",
            document["schema"], header["value_form"]
        ));
    }
    Ok((header, class))
}

/// The refusal of a class record whose constant is [`PARTIAL_CONSTANT`] (a sum over one chunk), by name.
fn partial_class_refusal(class: &str) -> String {
    format!(
        "PartialClassRecord: class {class}: the constant {PARTIAL_CONSTANT:?} is a sum over one chunk, not a class \
         record"
    )
}

/// The stamp of a `/2` class record's header, as admitted by [`admit_direct_class_record`]: the typed stamp a reader
/// keeps (`ClassHeader.direct`), filled by READING only, the three flagged-group fields included. The constant is
/// `complete` or `not_requested` (a class's join); the fields are resolved (no flagged group, no retained group, the
/// coloured elements clean; or `flagged_all_resolved` with the retained groups covered by the header's erased groups,
/// [`erasure_coverage`]).
#[derive(Clone, Debug, PartialEq)]
pub struct DirectClassStamp {
    /// `A` or `C`.
    pub option: DirectOptionLabel,
    /// `complete` or `not_requested`.
    pub constant: DirectCertificate,
    /// The constant's flagged groups: `no_flagged_group` once admitted, or `flagged_all_resolved` with its
    /// erased groups.
    pub flagged: FlaggedGroups,
    /// The coloured elements' support-level checks, done and clean (`true` once admitted).
    pub elements_clean: bool,
    /// The retained constant groups (empty once admitted, unless erased by both deciders).
    pub retained: Vec<Value>,
    /// The erased retained groups of the header ([`ERASED_GROUPS_FIELD`]): `None` when absent.
    pub erased: Option<Vec<Value>>,
}

/// THE header-only admission of a `/2` class record (factored out of [`admit_direct_class_document`], which calls it;
/// a reader holds no members' join, so the header is admitted on its own and its keys under its own certificate).
/// Refused by name:
/// - not a direct class document (`NotADirectClassDocument`);
/// - the constant `partial` (`PartialClassRecord`), `incomplete` (`IncompleteConstant`), any other text than
///   `complete` and `not_requested` (`UnknownCertificate`: `zero_convergent_root` is a member's certificate, a class's
///   join of such members is `complete`);
/// - an option outside `A`, `C` (`UnknownDirectOption`), a field missing (`MissingDirectField`);
/// - the three flagged-group fields malformed (`InconsistentFlaggedGroups`, `UncheckedColouredElements`,
///   `InvalidDirectField`) or unresolved (`UnresolvedDirectConstant`: no class record is written for one);
/// - the keys and zero entries as in [`admit_direct_class_document`] (`InvalidDirectKey`, `duplicate_key`,
///   `EmptyClassKey`, `BasisIndexOutOfRange`,
///   `InvalidClassCoordinate`, `ConstantWithoutCertificate` under `not_requested`).
///
/// The header's `loop_ratio` is the strict class reader's (`ClassRecord::read`: `"-1"`) and, at the writer, the join's
/// ([`admit_direct_class_document`]); it is not read twice here.
pub fn admit_direct_class_record(
    document: &Value,
    form: crate::networks::formats::ValueForm<'_>,
) -> Result<DirectClassStamp, String> {
    let (header, class) = direct_class_header(document)?;
    let at = format!("class {class}");
    if header["constant"] == PARTIAL_CONSTANT {
        return Err(partial_class_refusal(&class));
    }
    let constant = admit_constant(header, &at)?;
    if constant == DirectCertificate::ZeroConvergentRoot {
        return Err(format!(
            "UnknownCertificate: {at} states the certificate {} (a class's join is complete or not_requested)",
            constant.label()
        ));
    }
    let option = admit_option(header, &at)?;
    let (flagged, retained, elements_clean) = admit_d21(header, &at)?;
    // A class header transports its members' stamps, with their erased groups
    let erased = admit_erased(header, &at, flagged, true)?;
    if unresolved_d21(Some(flagged), elements_clean, &retained, erased.as_deref()) {
        return Err(format!(
            "UnresolvedDirectConstant: {at} states constant_flagged_groups {} and coloured_elements_clean \
             {elements_clean}",
            flagged.label()
        ));
    }
    admit_campaign(document)?;
    admit_class_keys(document, &class, constant == DirectCertificate::NotRequested, form)?;
    Ok(DirectClassStamp { option, constant, flagged, elements_clean, retained, erased })
}

/// The keys and zero entries of a `/2` class document (one check for both admissions), `pole_only` the certificate
/// `not_requested` (no constant key), `form` the LOADED MODEL's value form (explicit, no default): under
/// [`crate::networks::formats::ValueForm::Plain`] a value or zero entry carrying `flavour` refuses
/// `InvalidClassCoordinate`; under `Flavoured` the flavour is part of the full coordinate.
fn admit_class_keys(
    document: &Value,
    class: &str,
    pole_only: bool,
    form: crate::networks::formats::ValueForm<'_>,
) -> Result<(), String> {
    let plain = matches!(form, crate::networks::formats::ValueForm::Plain);
    let basis_elements = document["basis"]["elements"]
        .as_array()
        .map(Vec::len)
        .ok_or_else(|| format!("InvalidClassCoordinate: class {class} has no basis elements"))?;
    // one full coordinate: (r, k) direct, j in the basis, the dimension factor an object (canonical bytes), and the
    // flavour factor when the value carries one (a record of a model with a flavour group holds one value per flavour
    // word at the same (r, k, j, dimension factor); absent on a plain record, so its coordinates unchanged)
    let coordinate = |entry: &Value, r: u32, k: u32, at: &str| -> Result<(u32, u32, usize, Vec<u8>, Option<String>), String> {
        let j = entry["j"]
            .as_u64()
            .and_then(|j| usize::try_from(j).ok())
            .ok_or_else(|| format!("InvalidClassCoordinate: class {class} {at} has j {}", entry["j"]))?;
        if j >= basis_elements {
            return Err(format!(
                "BasisIndexOutOfRange: class {class} {at} has j {j}; the basis has {basis_elements} elements"
            ));
        }
        let factor = &entry["dimension_factor"];
        if !factor.is_object() {
            return Err(format!("InvalidClassCoordinate: class {class} {at} has dimension_factor {factor}"));
        }
        if plain && entry.get("flavour").is_some() {
            return Err(format!(
                "InvalidClassCoordinate: class {class} {at} carries a flavour on a value of a plain-form record"
            ));
        }
        if pole_only && k == 0 {
            return Err(format!(
                "ConstantWithoutCertificate: class {class} {at} is the constant (0, 0) while its members are pole-only \
                 (not_requested)"
            ));
        }
        Ok((r, k, j, canonical_json_bytes(factor), entry["flavour"].as_str().map(str::to_owned)))
    };
    let direct_key = |entry: &Value, at: &str| -> Result<(u32, u32), String> {
        match key_coordinate(entry) {
            Some((0, k)) => Ok((0, k)),
            _ => Err(format!("InvalidDirectKey: class {class} {at} has the key (r {}, k {})", entry["r"], entry["k"])),
        }
    };
    let keys = document["keys"]
        .as_array()
        .ok_or_else(|| format!("InvalidClassCoordinate: class {class} has no array keys"))?;
    let mut outer = BTreeSet::new();
    let mut values = BTreeSet::new();
    for (n, key) in keys.iter().enumerate() {
        let at = format!("keys[{n}]");
        let (r, k) = direct_key(key, &at)?;
        if !outer.insert((r, k)) {
            return Err(format!("{DUPLICATE_KEY}: class {class} has the key (r {r}, k {k}) twice"));
        }
        let by_invariant = key["by_invariant"]
            .as_array()
            .ok_or_else(|| format!("InvalidClassCoordinate: class {class} {at} has no array by_invariant"))?;
        if by_invariant.is_empty() {
            return Err(format!("EmptyClassKey: class {class} {at} (r {r}, k {k}) has no value"));
        }
        for (m, entry) in by_invariant.iter().enumerate() {
            let full = coordinate(entry, r, k, &format!("{at}.by_invariant[{m}]"))?;
            if !values.insert(full.clone()) {
                return Err(format!(
                    "{DUPLICATE_KEY}: class {class} has two values at (r {r}, k {k}, j {})",
                    full.2
                ));
            }
        }
    }
    let zeros = document["keys_zero_in_sum"]
        .as_array()
        .ok_or_else(|| format!("InvalidClassCoordinate: class {class} has no array keys_zero_in_sum"))?;
    let mut zero = BTreeSet::new();
    for (n, entry) in zeros.iter().enumerate() {
        let at = format!("keys_zero_in_sum[{n}]");
        let (r, k) = direct_key(entry, &at)?;
        let full = coordinate(entry, r, k, &at)?;
        if values.contains(&full) {
            return Err(format!(
                "{DUPLICATE_KEY}: class {class} {at} (r {r}, k {k}, j {}) is a zero entry and a value",
                full.2
            ));
        }
        if !zero.insert(full.clone()) {
            return Err(format!(
                "{DUPLICATE_KEY}: class {class} has two zero entries at (r {r}, k {k}, j {})",
                full.2
            ));
        }
    }
    Ok(())
}

/// The ONE flagged-group rule ([`unresolved_d21`], [`erasure_coverage`]) and the erased groups' admission
/// ([`admit_erased`]), on hand-made documents (the real record's erasure is the contraction tool's regression test).
#[cfg(test)]
mod erasure_tests {
    use super::*;

    const GRAPH: &str = "G_t-0123456789abcdef";

    fn group(mass_state: &str, factor: &str, terms: &str) -> Value {
        json!({"graph": GRAPH, "r": 0, "k": 0, "mass_state": mass_state, "factor": factor, "terms": terms,
               "reader_outcome": "zero"})
    }

    fn identity() -> Value {
        json!({"engine_commit": "5555555555555555555555555555555555555555",
               "contraction_tool_commit": "6666666666666666666666666666666666666666",
               "second_decider_sha256": "1111111111111111111111111111111111111111111111111111111111111111",
               "side_file_sha256": "2222222222222222222222222222222222222222222222222222222222222222"})
    }

    fn entry(location: &str, mass_state: &str, terms: &str) -> Value {
        let terms_sha256 = crate::group_graphs::sha256_hex(terms.as_bytes());
        let content = RetainedContent {
            graph: GRAPH.into(),
            location: location.into(),
            r: 0,
            k: 0,
            mass_state: mass_state.into(),
            terms_sha256: terms_sha256.clone(),
        };
        json!({"group": content.name(), "terms_sha256": terms_sha256,
               "deciders": {"exact_reduction": "zero", "second_decider": "zero"}, "identity": identity()})
    }

    const A: &str = "x*log(a)+y*log(a)";
    const B: &str = "x*log(b)";

    fn retained() -> Vec<Value> {
        vec![group("identified", "log(a)", A), group("identified", "log(b)", B)]
    }

    fn erased() -> Vec<Value> {
        vec![
            entry("record", "identified", A),
            entry("record", "identified", B),
            entry("element:1", "before_mass_identification", B),
        ]
    }

    fn gap(retained: Vec<Value>, erased: Vec<Value>, what: &str) {
        let e = erasure_coverage(&retained, &erased).expect_err(what);
        assert!(!e.is_empty(), "{what}");
    }

    #[test]
    fn the_erased_groups_cover_the_retained_groups_by_content_one_to_one() {
        erasure_coverage(&retained(), &erased()).expect("covered");
        // the entry's name is the content's: graph, location, (r,k), mass state, the first 16 hex of the terms' sha256
        let name = entry("element:1", "identified", B)["group"].as_str().unwrap().to_owned();
        assert!(name.starts_with("G_t-0123456789abcdef/element:1/(0,0)/identified/"), "{name}");
        let mut e = erased();
        e.remove(0);
        assert!(erasure_coverage(&retained(), &e).unwrap_err().contains("is not erased"));
        gap(retained(), Vec::new(), "no entry");
        gap(Vec::new(), erased(), "no retained group");
        // one decider, a decider's non-zero, the old names, no identity, a short commit, an unknown key
        let cuts: [(&str, fn(&mut Value)); 7] = [
            ("one decider", |v| v["deciders"] = json!({"exact_reduction": "zero"})),
            ("a non-zero", |v| v["deciders"]["second_decider"] = json!("nonzero")),
            ("the old names", |v| v["deciders"] = json!({"wz2": "zero", "wzb": "zero"})),
            ("no identity", |v| {
                v.as_object_mut().unwrap().remove("identity");
            }),
            ("a short commit", |v| v["identity"]["engine_commit"] = json!("5e4a934726")),
            ("an unknown key", |v| v["factor"] = json!("log(a)")),
            ("another terms_sha256", |v| v["terms_sha256"] = json!("0".repeat(64))),
        ];
        for (what, cut) in cuts {
            let mut e = erased();
            cut(&mut e[0]);
            gap(retained(), e, what);
        }
        // an entry twice; an entry of the record location that names no retained group
        let mut e = erased();
        e.push(e[0].clone());
        assert!(erasure_coverage(&retained(), &e).unwrap_err().contains("twice"));
        let mut e = erased();
        e.push(entry("record", "identified", "z*log(c)"));
        assert!(erasure_coverage(&retained(), &e).unwrap_err().contains("names no retained group"));
        // the retained side: the reader's outcome not zero, its terms changed, two groups of one content
        let mut r = retained();
        r[1]["reader_outcome"] = json!("not_zero");
        assert!(erasure_coverage(&r, &erased()).unwrap_err().contains("reader_outcome"));
        let mut r = retained();
        r[1]["terms"] = json!("x*log(b)+0");
        assert!(erasure_coverage(&r, &erased()).unwrap_err().contains("is not erased"));
        let mut r = retained();
        r.push(group("identified", "log(c)", B));
        assert!(erasure_coverage(&r, &erased()).unwrap_err().contains("two retained groups"));
    }

    fn stamp(flagged: &str, elements_clean: bool, erased: Option<Vec<Value>>) -> DirectStamp {
        DirectStamp {
            option: "A".into(),
            constant: "complete".into(),
            flagged: flagged.into(),
            elements_clean,
            retained: if flagged == "no_flagged_group" { Vec::new() } else { retained() },
            insertion_roles: Vec::new(),
            symbols: Value::Null,
            regularization_sha256: "0".repeat(64),
            loop_normalisation: admitted_loop_normalisation_value(),
            erased,
        }
    }

    #[test]
    fn one_rule_flagged_all_resolved_only_with_a_complete_erasure_and_clean_elements() {
        // today's meaning of no_flagged_group and unresolved
        assert!(!stamp("no_flagged_group", true, None).unresolved());
        assert!(stamp("no_flagged_group", false, None).unresolved());
        assert!(stamp("unresolved", true, Some(erased())).unresolved());
        // flagged_all_resolved: only with the erasure covering every retained group, and the elements clean
        assert!(stamp("flagged_all_resolved", true, None).unresolved());
        assert!(!stamp("flagged_all_resolved", true, Some(erased())).unresolved());
        assert!(stamp("flagged_all_resolved", false, Some(erased())).unresolved());
        let mut e = erased();
        e.remove(1);
        assert!(stamp("flagged_all_resolved", true, Some(e)).unresolved());
        // the join carries every member's erased groups and decides by the same rule
        let members = [stamp("flagged_all_resolved", true, Some(erased())), stamp("no_flagged_group", true, None)];
        let joined = join_direct_stamps(&members).expect("a join");
        assert_eq!((joined.flagged.as_str(), joined.erased.as_ref()), ("flagged_all_resolved", Some(&erased())));
        assert!(!joined.unresolved());
        let joined = join_direct_stamps(&[stamp("no_flagged_group", true, None)]).expect("a join");
        assert_eq!(joined.erased, None);
        // the field is written last, only when carried
        assert_eq!(stamp("no_flagged_group", true, None).fields().len(), DIRECT_FIELDS.len());
        let fields = stamp("flagged_all_resolved", true, Some(erased())).fields();
        assert_eq!(fields.last(), Some(&(ERASED_GROUPS_FIELD, Value::from(erased()))));
    }

    /// Retained groups on elements only. The status stays `no_flagged_group`; the elements count as clean only by
    /// complete entries, all of elements.
    #[test]
    fn groups_on_elements_only_are_resolved_by_their_own_complete_erasure() {
        let on_elements = || {
            vec![entry("element:2", "identified", A), entry("element:2", "before_mass_identification", A), entry("element:0", "identified", B)]
        };
        elements_erased(&on_elements()).expect("covered");
        let none = |e: Vec<Value>, clean: bool| stamp("no_flagged_group", clean, Some(e)).unresolved();
        assert!(!none(on_elements(), true));
        // the elements not stated clean; no entry; an entry of the record; one decider; a non-zero; an entry twice
        assert!(none(on_elements(), false));
        assert!(none(Vec::new(), true));
        assert!(none(erased(), true));
        let cuts: [fn(&mut Value); 3] = [
            |v| v["deciders"] = json!({"exact_reduction": "zero"}),
            |v| v["deciders"]["second_decider"] = json!("nonzero"),
            |v| v["deciders"]["second_decider"] = json!("refused"),
        ];
        for cut in cuts {
            let mut e = on_elements();
            cut(&mut e[1]);
            assert!(none(e.clone(), true));
            let doc = json!({"erased_groups": e});
            let refusal = admit_erased(&doc, "g", FlaggedGroups::NoFlaggedGroup, true).unwrap_err();
            assert!(refusal.starts_with("InconsistentErasedGroups"), "{refusal}");
        }
        let mut e = on_elements();
        e.push(e[0].clone());
        assert!(none(e, true));
        // the admission: only on a document that transports the stamp
        let doc = json!({"erased_groups": on_elements()});
        assert_eq!(admit_erased(&doc, "g", FlaggedGroups::NoFlaggedGroup, true), Ok(Some(on_elements())));
        assert!(admit_erased(&doc, "g", FlaggedGroups::NoFlaggedGroup, false).unwrap_err().starts_with("ErasedGroupsOnRawRecord"));
        assert!(admit_erased(&doc, "g", FlaggedGroups::Unresolved, true).unwrap_err().starts_with("InconsistentErasedGroups"));
        // the join with a clean member and with one whose own groups were erased; with an unresolved one it stays so
        let element_only = || stamp("no_flagged_group", true, Some(on_elements()));
        let joined = join_direct_stamps(&[stamp("no_flagged_group", true, None), element_only()]).expect("a join");
        assert_eq!((joined.flagged.as_str(), joined.erased.as_ref()), ("no_flagged_group", Some(&on_elements())));
        assert!(joined.elements_clean && !joined.unresolved());
        let own = vec![entry("record", "identified", A), entry("record", "identified", B)];
        let joined = join_direct_stamps(&[element_only(), stamp("flagged_all_resolved", true, Some(own))]).expect("a join");
        assert_eq!((joined.flagged.as_str(), joined.erased.as_ref().map(Vec::len)), ("flagged_all_resolved", Some(5)));
        assert!(!joined.unresolved());
        let joined = join_direct_stamps(&[element_only(), stamp("no_flagged_group", false, None)]).expect("a join");
        assert!(joined.unresolved());
    }

    #[test]
    fn the_erased_groups_are_refused_on_a_raw_record_on_a_tagged_one_and_beside_another_status() {
        let doc = json!({"erased_groups": erased()});
        let refused = |flagged: FlaggedGroups, transported: bool| admit_erased(&doc, "g", flagged, transported).unwrap_err();
        assert!(refused(FlaggedGroups::FlaggedAllResolved, false).starts_with("ErasedGroupsOnRawRecord"));
        assert!(refused(FlaggedGroups::NoFlaggedGroup, true).starts_with("InconsistentErasedGroups"));
        assert!(refused(FlaggedGroups::Unresolved, true).starts_with("InconsistentErasedGroups"));
        assert_eq!(admit_erased(&doc, "g", FlaggedGroups::FlaggedAllResolved, true), Ok(Some(erased())));
        let null = json!({"erased_groups": null});
        assert!(admit_erased(&null, "g", FlaggedGroups::FlaggedAllResolved, true).unwrap_err().starts_with("InvalidDirectField"));
        assert_eq!(admit_erased(&json!({}), "g", FlaggedGroups::Unresolved, false), Ok(None));
        let tagged = json!({"id": "g", "key_form": "bmhv_blocks/2", "erased_groups": []});
        assert!(admit_direct_member(&tagged, "key_form").unwrap_err().starts_with("DirectFieldOnTaggedRecord"));
    }

    #[test]
    fn an_erased_group_reads_and_writes_back_and_the_removal_array_entry_stays_as_before() {
        use crate::mu_ladder::binding::ErasedGroup;
        let e = entry("record", "identified", A);
        assert_eq!(ErasedGroup::read(&e, "e").expect("read").json(), e);
        let removal = json!({"group": "g1|record|identified|{}", "deciders": {}});
        let read = ErasedGroup::read(&removal, "e").expect("read");
        assert_eq!((read.terms_sha256.as_ref(), read.identity.as_ref()), (None, None));
        assert_eq!(read.json(), removal);
        let mut beside = removal.clone();
        beside["identity"] = identity();
        assert!(ErasedGroup::read(&beside, "e").unwrap_err().starts_with("RunEvidenceMalformed"));
        // a typed entry with deciders but no identity is written with null, which the reader refuses
        let mut typed = ErasedGroup::read(&e, "e").expect("read");
        typed.identity = None;
        assert!(ErasedGroup::read(&typed.json(), "e").unwrap_err().contains("identity"));
    }
}
