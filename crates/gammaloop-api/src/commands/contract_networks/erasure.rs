//! THE two-decider erasure of a direct record's retained constant groups in the contraction
//! (`gammaloop-contract-networks contract --second-verdicts PATH --second-verdicts-sha256 HEX`).
//!
//! The engine's exact reduction (the first decider, `reader_outcome`) resolves nothing alone: a record with a retained
//! group is `unresolved` and the contraction refuses it (`direct_flagged_constant`). Given the side file of the SECOND
//! decider (`crates/zside`: exact arithmetic over the Gaussian rationals, schema `zside/1`), [`erase_retained`] returns
//! a MODIFIED COPY of the record in which every retained group, the record's own and its coloured elements', is erased
//! because BOTH deciders found it zero, or the reason, by name:
//! - `retained_group_malformed`: a retained group without its graph (the record's), mass state, factor, terms or key;
//! - `retained_groups_absent`: neither the record nor an element of it holds a retained group (the coloured elements
//!   are unclean for another reason, which no erasure resolves);
//! - `reader_not_zero`: a group's `reader_outcome` (the exact reduction) is not `zero`;
//! - `verdict_missing`: no verdict line of the group's place (graph, location, `(r, k)`, mass state, factor);
//! - `verdict_mismatch`: verdicts of the group's place exist, none of its terms (another `terms_sha256`);
//! - `second_nonzero`, `second_refused`: the second decider's outcome for the group;
//! - `erasure_terms_absent`: the group's terms are not terms of the value they were read in (subtracted term by term,
//!   the top-level term count does not drop by exactly the group's count), or that value is missing;
//! - `element_momenta_refused`: an element's value names the momentum of a line, and the record's `legs` and
//!   `momentum_eliminated` do not read ([`super::momenta`]);
//! - `elements_unclean_after_erasure`: a coloured element's C1 (`MassState::checks`, both mass states, the constant
//!   included, a declared constant admitted only under the element's admission context) is not clean once its groups
//!   are erased, or a checked element without a group failed its recorded checks; under a gate only when its marked
//!   terms do not cancel on the momentum conservation of the element either ([`super::momenta`]);
//! - `engine_context_refused`: the engine's scheme cannot be rebuilt from the record and the model (the record's scheme
//!   fields, or a model whose `regularization_sha256` is not the record's); the model file is not the engine's (another
//!   sha256 than `--engine-model-sha256`) or a `restrict_*.json` sits beside it ([`engine_model`]; the contraction
//!   refuses the call, `REFUSED [engine_model]`);
//! - `record_unclean_after_erasure`: the record-level `checks`, recomputed on the erased keys by THE engine's rule
//!   ([`record_checks`]), are not clean;
//! - `erasure_not_resolved`: the copy's transported reading ([`transported_reading`]) is not admitted RESOLVED by THE
//!   admission (`feynkit_renorm::direct_admission::admit_direct_member`, the one flagged-group rule).
//!
//! The side file is read ONCE ([`SecondVerdicts::read`]): its sha256 is the one given; its first line is the header of
//! the schema `zside/1` stating the sha256 of the second decider's source, which must be the one compiled into THIS
//! build ([`second_decider_sha256`]: `include_bytes!` of `crates/zside/src/second_decider.rs`; this crate does not link
//! `zside`); the verdicts are indexed by (graph, location, r, k, mass state, factor, terms_sha256) and a second line of
//! one key is refused.

use std::collections::BTreeMap;
use std::path::Path;

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::campaign::{CLOSED_ELEMENTS_FIELD, ClosedElement};
use feynkit_renorm::direct_admission::{
    ELEMENTS_CLEAN_FIELD, ERASED_GROUPS_FIELD, FLAGGED_GROUPS_FIELD, FlaggedGroups, RECORD_LOCATION,
    RETAINED_GROUPS_FIELD, RetainedContent, admit_direct_member, key_coordinate,
};
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::mu_ladder::binding::{ERASED_GROUP_DECIDERS, ErasedGroup, ErasureIdentity, GateWord};
use gammalooprs::model::Model;
use gammalooprs::uv::UVgenerationSettings;
use gammalooprs::uv::evaluation::LaurentKeys;
use gammalooprs::uv::admission::AdmissionContext;
use gammalooprs::uv::exact_zero::{MassState, display_keys_without_groups, record_checks_in};
use gammalooprs::uv::lorentz::{BmhvDirectSettings, BmhvSchemeSettings, DirectOption, UvLorentzScheme};
use gammalooprs::uv::records::ForestChecks;
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore, AtomView};

use super::held::HeldGroups;
use super::momenta::{Lines, in_external_momenta};
use crate::commands::compare_records::parse_value;

/// The second decider's source as THIS build compiled it in (a relative path from this file to
/// `crates/zside/src/second_decider.rs`); the side file's header must state its sha256.
const SECOND_DECIDER_SOURCE: &[u8] = include_bytes!("../../../../zside/src/second_decider.rs");

/// The side file's schema (`crates/zside`).
pub const SIDE_SCHEMA: &str = "zside/1";
/// The second decider's name, in the side file and in an erased group's `deciders`.
pub const SECOND_DECIDER: &str = "second_decider";
/// The outcomes of the second decider a verdict line may state.
pub const SECOND_OUTCOMES: [&str; 3] = ["zero", "nonzero", "refused"];

/// The sha256 of the second decider's source compiled into this build.
pub fn second_decider_sha256() -> String {
    sha256_hex(SECOND_DECIDER_SOURCE)
}

/// The key of a verdict: (graph, location, r, k, mass state, factor, terms_sha256), as `zside` writes them.
pub type VerdictKey = (String, String, u64, u64, String, String, String);

/// One verdict of the second decider.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SecondVerdict {
    /// `zero`, `nonzero` or `refused`.
    pub outcome: String,
    /// The sha256 of the decider's source the line states (the header's).
    pub decider_sha256: String,
    /// The decider's detail (a witness or a reason; empty for `zero`).
    pub detail: String,
}

/// The second decider's side file, read once and indexed.
#[derive(Clone, Debug)]
pub struct SecondVerdicts {
    /// The sha256 of the file's bytes (the one given).
    pub file_sha256: String,
    /// The sha256 of the second decider's source the file states (equal to [`second_decider_sha256`]).
    pub decider_sha256: String,
    verdicts: BTreeMap<VerdictKey, SecondVerdict>,
}

fn is_hex64(text: &str) -> bool {
    text.len() == 64 && text.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

impl SecondVerdicts {
    /// Reads the side file at `path` ONCE and checks it ([`SecondVerdicts::from_bytes`]).
    ///
    /// # Errors
    ///
    /// The file cannot be read; every refusal of [`SecondVerdicts::from_bytes`], as `REFUSED [second_verdicts]`.
    pub fn read(path: &Path, sha256: &str) -> Result<Self> {
        let bytes = std::fs::read(path)
            .wrap_err_with(|| format!("could not read the second verdicts '{}'", path.display()))?;
        Self::from_bytes(&bytes, sha256).map_err(|e| eyre!("REFUSED [second_verdicts] '{}': {e}", path.display()))
    }

    /// The side file's bytes, checked: their sha256 is `sha256` (64 lower-case hex); the first line is the header
    /// (`header` true, `schema` [`SIDE_SCHEMA`], `decider` [`SECOND_DECIDER`], `decider_sha256` the source compiled
    /// into this build); every other line a verdict of the same schema, decider and `decider_sha256`, with an outcome
    /// of [`SECOND_OUTCOMES`], a `terms_sha256` of 64 lower-case hex, the texts `graph`, `location`, `mass_state`,
    /// `factor` and the unsigned integers `r`, `k`; no second header, no second line of one key.
    ///
    /// # Errors
    ///
    /// The first defect, in words.
    pub fn from_bytes(bytes: &[u8], sha256: &str) -> std::result::Result<Self, String> {
        if !is_hex64(sha256) {
            return Err(format!("the given sha256 {sha256:?} is not 64 lower-case hex"));
        }
        let file_sha256 = sha256_hex(bytes);
        if file_sha256 != sha256 {
            return Err(format!("the file's sha256 is {file_sha256}, not the given {sha256}"));
        }
        let text = std::str::from_utf8(bytes).map_err(|e| format!("the file is not UTF-8: {e}"))?;
        let compiled = second_decider_sha256();
        let mut lines = text.lines();
        let header: Value = serde_json::from_str(lines.next().ok_or("an empty file (no header)")?)
            .map_err(|e| format!("the header is not JSON: {e}"))?;
        if header["header"] != true || header["schema"] != SIDE_SCHEMA || header["decider"] != SECOND_DECIDER {
            return Err(format!(
                "the first line is not the header of the schema {SIDE_SCHEMA} of the {SECOND_DECIDER} (header {}, \
                 schema {}, decider {})",
                header["header"], header["schema"], header["decider"]
            ));
        }
        if header["decider_sha256"] != compiled.as_str() {
            return Err(format!(
                "the header states the decider_sha256 {}, this build compiled the second decider {compiled}",
                header["decider_sha256"]
            ));
        }
        let mut verdicts = BTreeMap::new();
        for (i, line) in lines.enumerate() {
            let at = format!("line {}", i + 2);
            let v: Value = serde_json::from_str(line).map_err(|e| format!("{at} is not JSON: {e}"))?;
            if v.get("header").is_some() {
                return Err(format!("{at} is a second header"));
            }
            let text = |name: &str| -> std::result::Result<String, String> {
                v[name].as_str().map(str::to_owned).ok_or_else(|| format!("{at} has no text {name}"))
            };
            let number = |name: &str| -> std::result::Result<u64, String> {
                v[name].as_u64().ok_or_else(|| format!("{at} has no unsigned integer {name}"))
            };
            if v["schema"] != SIDE_SCHEMA || v["decider"] != SECOND_DECIDER {
                return Err(format!("{at} has the schema {} and the decider {}", v["schema"], v["decider"]));
            }
            let decider_sha256 = text("decider_sha256")?;
            if decider_sha256 != compiled {
                return Err(format!("{at} states the decider_sha256 {decider_sha256}, not {compiled}"));
            }
            let outcome = text("outcome")?;
            if !SECOND_OUTCOMES.contains(&outcome.as_str()) {
                return Err(format!("{at} has the outcome {outcome}, not one of {SECOND_OUTCOMES:?}"));
            }
            let terms_sha256 = text("terms_sha256")?;
            if !is_hex64(&terms_sha256) {
                return Err(format!("{at} has the terms_sha256 {terms_sha256:?}, not 64 lower-case hex"));
            }
            let key: VerdictKey = (
                text("graph")?,
                text("location")?,
                number("r")?,
                number("k")?,
                text("mass_state")?,
                text("factor")?,
                terms_sha256,
            );
            let detail = v["detail"].as_str().unwrap_or_default().to_owned();
            if verdicts.contains_key(&key) {
                return Err(format!("{at} is a second verdict of the key {key:?}"));
            }
            verdicts.insert(key, SecondVerdict { outcome, decider_sha256, detail });
        }
        Ok(Self { file_sha256, decider_sha256: compiled, verdicts })
    }

    /// The verdict of `key`.
    pub fn get(&self, key: &VerdictKey) -> Option<&SecondVerdict> {
        self.verdicts.get(key)
    }

    /// The number of verdicts.
    pub fn len(&self) -> usize {
        self.verdicts.len()
    }

    /// Whether the file holds no verdict.
    pub fn is_empty(&self) -> bool {
        self.verdicts.is_empty()
    }

    /// Whether a verdict of the same PLACE as `key` (every field but the terms' sha256) is held.
    fn place_held(&self, key: &VerdictKey) -> bool {
        let start: VerdictKey = (key.0.clone(), key.1.clone(), key.2, key.3, key.4.clone(), key.5.clone(), String::new());
        self.verdicts.range(start..).next().is_some_and(|(other, _)| {
            (&other.0, &other.1, other.2, other.3, &other.4, &other.5) == (&key.0, &key.1, key.2, key.3, &key.4, &key.5)
        })
    }

    /// The zero of the exact reduction and of this file for each of the groups `groups`.
    ///
    /// # Errors
    ///
    /// `reader_not_zero`, `verdict_missing`, `verdict_mismatch`, `second_nonzero`, `second_refused` (module doc).
    fn decide(&self, groups: &[Retained<'_>]) -> std::result::Result<Vec<Decided>, String> {
        let mut decided = Vec::with_capacity(groups.len());
        for retained in groups {
            let name = retained.content.name();
            if retained.group["reader_outcome"] != "zero" {
                return Err(format!(
                    "reader_not_zero: the retained group {name} has the reader_outcome {} (the exact reduction's zero is \
                     required)",
                    retained.group["reader_outcome"]
                ));
            }
            let c = &retained.content;
            let key: VerdictKey =
                (c.graph.clone(), c.location.clone(), c.r, c.k, c.mass_state.clone(), retained.factor.clone(), c.terms_sha256.clone());
            let Some(verdict) = self.get(&key) else {
                let reason = if self.place_held(&key) { "verdict_mismatch" } else { "verdict_missing" };
                return Err(format!(
                    "{reason}: the retained group {name} (factor {}, terms_sha256 {}) has no verdict of its terms in the side \
                     file {}",
                    retained.factor, c.terms_sha256, self.file_sha256
                ));
            };
            match verdict.outcome.as_str() {
                "zero" => {}
                "nonzero" => {
                    return Err(format!("second_nonzero: the second decider found the retained group {name} nonzero ({})", verdict.detail));
                }
                other => {
                    return Err(format!("second_refused: the second decider's outcome for the retained group {name} is {other} ({})", verdict.detail));
                }
            }
            decided.push(Decided {
                deciders: ERASED_GROUP_DECIDERS,
                second_decider_sha256: verdict.decider_sha256.clone(),
                file_sha256: self.file_sha256.clone(),
                gate: None,
            });
        }
        Ok(decided)
    }
}

/// The number of top-level terms of `atom` (0 for zero).
fn top_level_terms(atom: &Atom) -> usize {
    match atom.as_view() {
        AtomView::Add(add) => add.get_nargs(),
        _ if atom.is_zero() => 0,
        _ => 1,
    }
}

/// `value` less the terms `terms` (the text of a retained group's terms, read by the contraction's parser
/// `parse_value`), subtracted TERM BY TERM: refused (`erasure_terms_absent`) unless the top-level term count drops by
/// exactly the number of the group's terms (each term of the group cancels a term of the value exactly).
///
/// # Errors
///
/// `erasure_terms_absent: ...`.
pub fn erase_atom(value: &Atom, terms: &str) -> std::result::Result<Atom, String> {
    let group = parse_value(terms).map_err(|e| format!("erasure_terms_absent: the group's terms do not parse: {e}"))?;
    let group_terms: Vec<Atom> = match group.as_view() {
        AtomView::Add(add) => add.iter().map(|term| term.to_owned()).collect(),
        _ if group.is_zero() => Vec::new(),
        _ => vec![group.clone()],
    };
    if group_terms.is_empty() {
        return Err("erasure_terms_absent: the group's terms are zero".into());
    }
    let before = top_level_terms(value);
    let mut erased = value.clone();
    for term in &group_terms {
        erased = &erased - term;
    }
    let after = top_level_terms(&erased);
    if before.checked_sub(group_terms.len()) != Some(after) {
        return Err(format!(
            "erasure_terms_absent: the value's {before} top-level terms less the group's {} leave {after}",
            group_terms.len()
        ));
    }
    Ok(erased)
}

/// [`erase_atom`] on the text `value`.
///
/// # Errors
///
/// `erasure_terms_absent: ...`.
pub fn erase_terms(value: &str, terms: &str) -> std::result::Result<Atom, String> {
    let value = parse_value(value).map_err(|e| format!("erasure_terms_absent: the value does not parse: {e}"))?;
    erase_atom(&value, terms)
}

/// The keys `[{r, k, value, ...}]` at `at`, read by the contraction's parser.
fn laurent_keys(entries: &Value, at: &str) -> std::result::Result<LaurentKeys, String> {
    let mut keys = LaurentKeys::new();
    for entry in entries.as_array().ok_or_else(|| format!("erasure_terms_absent: {at} is not an array of keys"))? {
        let (Some(rk), Some(text)) = (key_coordinate(entry), entry["value"].as_str()) else {
            return Err(format!("erasure_terms_absent: {at} has a key without a coordinate (r, k) or a value"));
        };
        let value = parse_value(text)
            .map_err(|e| format!("erasure_terms_absent: {at} ({}, {}) does not parse: {e}", rk.0, rk.1))?;
        if keys.insert(rk, value).is_some() {
            return Err(format!("erasure_terms_absent: {at} has the key ({}, {}) twice", rk.0, rk.1));
        }
    }
    Ok(keys)
}

/// The group's key `(r, k)` in the keys' width.
fn group_key(content: &RetainedContent) -> std::result::Result<(u32, u32), String> {
    match (u32::try_from(content.r), u32::try_from(content.k)) {
        (Ok(r), Ok(k)) => Ok((r, k)),
        _ => Err(format!("retained_group_malformed: the group {} has a key beyond u32", content.name())),
    }
}

/// Erases the group `terms` from the key `rk` of `keys` (the value at `at`).
fn erase_in(keys: &mut LaurentKeys, rk: (u32, u32), terms: &str, at: &str) -> std::result::Result<(), String> {
    let value = keys
        .get(&rk)
        .ok_or_else(|| format!("erasure_terms_absent: {at} has no key ({}, {})", rk.0, rk.1))?;
    let erased = erase_atom(value, terms).map_err(|e| format!("{e} ({at}, key ({}, {}))", rk.0, rk.1))?;
    keys.insert(rk, erased);
    Ok(())
}

/// Whether an element's recorded checks `name` hold the four flags of C1, all false.
fn recorded_clean(element: &Value, name: &str) -> bool {
    element[name].as_object().is_some_and(|checks| {
        ["auxiliary_mass", "logarithm", "master_constant", "float"]
            .iter()
            .all(|flag| checks.get(*flag) == Some(&Value::Bool(false)))
    })
}

/// A retained group of the record, with its location and content.
pub(super) struct Retained<'a> {
    pub(super) group: &'a Value,
    pub(super) content: RetainedContent,
    pub(super) factor: String,
}

/// Whose words erase the retained groups of a record.
#[derive(Clone, Copy, Debug)]
pub enum Words<'a> {
    /// The engine's exact reduction, in the record, and the second decider's side file.
    Side(&'a SecondVerdicts),
    /// The gate that let the class pass, on the record whose line has with its newline this sha256, of the graph with
    /// this DOT file.
    Gate { held: &'a HeldGroups, record_sha256: &'a str, dot: &'a str },
}

impl<'a> From<&'a SecondVerdicts> for Words<'a> {
    fn from(verdicts: &'a SecondVerdicts) -> Self {
        Self::Side(verdicts)
    }
}

/// Where a contraction takes the words from.
#[derive(Clone, Copy, Debug)]
pub enum Source<'a> {
    /// A side file of the second decider, with the sha256 of the model file that the run's engine loaded.
    Side(&'a SecondVerdicts, &'a str),
    /// The gate of the class; its verdict names the model file.
    Gate(&'a HeldGroups),
}

impl<'a> Source<'a> {
    /// The sha256 of the model file that the run's engine loaded.
    pub fn engine_model_sha256(self) -> &'a str {
        match self {
            Self::Side(_, model_sha256) => model_sha256,
            Self::Gate(held) => &held.model_sha256,
        }
    }

    /// The words on the record whose line has with its newline the sha256 `record_sha256`, of the graph with the DOT file
    /// `dot`.
    pub fn words(self, record_sha256: &'a str, dot: &'a str) -> Words<'a> {
        match self {
            Self::Side(verdicts, _) => Words::Side(verdicts),
            Self::Gate(held) => Words::Gate { held, record_sha256, dot },
        }
    }
}

/// Two programs' zero of a group: who they are, and where it stands.
pub(super) struct Decided {
    pub(super) deciders: [&'static str; 2],
    pub(super) second_decider_sha256: String,
    /// The sha256 of the side file, or of the gate's table.
    pub(super) file_sha256: String,
    pub(super) gate: Option<GateWord>,
}

/// The retained group `group` at `location` of the record `id`.
fn retained_of<'a>(group: &'a Value, location: &str, id: &str) -> std::result::Result<Retained<'a>, String> {
    let (content, factor) = RetainedContent::of_group(group, location)
        .map_err(|e| format!("retained_group_malformed: at {location}: {e}"))?;
    if content.graph != id {
        return Err(format!("retained_group_malformed: the group {} is not of the record {id}", content.name()));
    }
    Ok(Retained { group, content, factor })
}

/// A key entry's display form (the engine's `value_symbolic_colour`).
const SYMBOLIC_COLOUR: &str = "value_symbolic_colour";

/// The display forms (`value_symbolic_colour`) of the keys `touched` at `at` that state one, read by the contraction's
/// parser.
fn display_keys(
    entries: &Value,
    touched: &std::collections::BTreeSet<(u32, u32)>,
    at: &str,
) -> std::result::Result<LaurentKeys, String> {
    let mut keys = LaurentKeys::new();
    for entry in entries.as_array().into_iter().flatten() {
        let (Some(rk), Some(text)) = (key_coordinate(entry), entry[SYMBOLIC_COLOUR].as_str()) else {
            continue;
        };
        if touched.contains(&rk) {
            let value = parse_value(text).map_err(|e| {
                format!("erasure_terms_absent: {at} ({}, {}) {SYMBOLIC_COLOUR} does not parse: {e}", rk.0, rk.1)
            })?;
            keys.insert(rk, value);
        }
    }
    Ok(keys)
}

/// THE engine's scheme of a direct record, rebuilt from the record's own scheme fields as the engine wrote them
/// (renormalize.rs `record_head`): `lorentz_scheme` `bmhv_direct`, `direct_option`, `symbols` (`null`: the direct
/// method reads its symbols from the model's `regularization` block and refuses an override), and the BMHV settings
/// `max_split_gammas`, `insertion_roles`, `loop_momentum_rule`, `alias_loop_coefficients`, `open_slot_threshold`, and
/// `external_space` (absent is `d_dimensional`, the engine's default). `separate_term_calls_above_bytes` and
/// `barred_line_indices` are not read here: the record-level rule does not depend on them, nor on any of the six
/// (`LorentzCtx::canonical_keys` reads the scheme's spaces, the model's colour group and the direct option only).
///
/// # Errors
///
/// `engine_context_refused`, naming the field.
pub fn direct_settings_of(record: &Value) -> std::result::Result<UVgenerationSettings, String> {
    let no = |why: String| format!("engine_context_refused: {why}");
    if record["lorentz_scheme"] != "bmhv_direct" {
        return Err(no(format!("lorentz_scheme {} (bmhv_direct required)", record["lorentz_scheme"])));
    }
    let direct_option = match record["direct_option"].as_str() {
        Some("A") => DirectOption::A,
        Some("C") => DirectOption::C,
        _ => return Err(no(format!("direct_option {}", record["direct_option"]))),
    };
    if !record["symbols"].is_null() {
        return Err(no(format!("symbols {} (the direct method reads the model's)", record["symbols"])));
    }
    let count = |name: &str| {
        record[name]
            .as_u64()
            .and_then(|n| usize::try_from(n).ok())
            .ok_or_else(|| no(format!("{name} {}", record[name])))
    };
    let flag = |name: &str| record[name].as_bool().ok_or_else(|| no(format!("{name} {}", record[name])));
    let insertion_roles: std::collections::BTreeSet<String> = record["insertion_roles"]
        .as_array()
        .and_then(|roles| roles.iter().map(|r| r.as_str().map(str::to_owned)).collect::<Option<_>>())
        .ok_or_else(|| no(format!("insertion_roles {}", record["insertion_roles"])))?;
    let bmhv = BmhvSchemeSettings {
        max_split_gammas: count("max_split_gammas")?,
        symbols: None,
        insertion_roles,
        loop_momentum_rule: flag("loop_momentum_rule")?,
        separate_term_calls_above_bytes: None,
        alias_loop_coefficients: flag("alias_loop_coefficients")?,
        open_slot_threshold: count("open_slot_threshold")?,
        external_space: match record.get(feynkit_renorm::direct::EXTERNAL_SPACE_FIELD).map(Value::as_str) {
            None | Some(Some(feynkit_renorm::direct::D_DIMENSIONAL)) => {
                gammalooprs::uv::external_space::ExternalSpace::DDimensional
            }
            Some(Some(feynkit_renorm::direct::FOUR_DIMENSIONAL)) => {
                gammalooprs::uv::external_space::ExternalSpace::FourDimensional
            }
            Some(_) => {
                return Err(no(format!(
                    "{} {}",
                    feynkit_renorm::direct::EXTERNAL_SPACE_FIELD,
                    record[feynkit_renorm::direct::EXTERNAL_SPACE_FIELD]
                )))
            }
        },
        barred_line_indices: false,
    };
    let mut settings = UVgenerationSettings::default();
    settings.lorentz_scheme =
        UvLorentzScheme::BmhvDirect(BmhvDirectSettings { direct_option, bmhv, publication_manifest_sha256: None });
    Ok(settings)
}

/// THE MODEL of the engine's context: the model file at `path` (its bytes `text`), loaded as the engine loads a JSON
/// model imported by path (gammaloop-api commands/import/model.rs: `Model::from_json`, then `with_restriction` of the
/// restriction resolved beside the file, then `simplify` or the parameter card only under a restriction file):
/// `Model::from_json`, then `with_restriction(None)`, which only rebuilds `Model::new` (feynkit-model model.rs
/// `with_restriction`). Refused (`engine_context_refused`):
/// - when the file's sha256 is not `engine_model_sha256`, the sha256 of the model file the run's ENGINE loaded (run
///   control's frozen `model_sha256`, `--engine-model-sha256`): the model is bound beyond its regularization digest;
/// - when a `restrict_*.json` sits beside the model file: the engine would load the model under that restriction (and
///   simplify it or apply its parameter card), which this tool does not.
///
/// # Errors
///
/// `engine_context_refused`, naming the cause.
pub fn engine_model(path: &Path, text: &str, engine_model_sha256: &str) -> std::result::Result<Model, String> {
    let no = |why: String| format!("engine_context_refused: {why}");
    let sha = sha256_hex(text.as_bytes());
    if sha != engine_model_sha256 {
        return Err(no(format!(
            "the model file '{}' has sha256 {sha}, the run's engine model {engine_model_sha256:?}",
            path.display()
        )));
    }
    let dir = match path.parent() {
        Some(dir) if !dir.as_os_str().is_empty() => dir.to_path_buf(),
        _ => std::path::PathBuf::from("."),
    };
    let entries = std::fs::read_dir(&dir)
        .map_err(|e| no(format!("the model's directory '{}' cannot be listed: {e}", dir.display())))?;
    for entry in entries {
        let entry = entry.map_err(|e| no(format!("the model's directory '{}': {e}", dir.display())))?;
        let name = entry.file_name().to_string_lossy().into_owned();
        if name.starts_with("restrict_") && name.ends_with(".json") {
            return Err(no(format!(
                "'{}' sits beside the model '{}' (the engine would load the model under that restriction; this tool \
                 loads it without one)",
                entry.path().display(),
                path.display()
            )));
        }
    }
    Model::from_json(text)
        .and_then(|model| model.with_restriction(None))
        .map_err(|e| no(format!("the model does not load as the engine loads it: {e}")))
}

/// THE record-level checks of a direct record's keys: the engine's rule
/// (`gammalooprs::uv::exact_zero::record_checks_in`, which calls the forest's `checks_on_canonical_keys`) in the
/// engine's context ([`direct_settings_of`] and `model`, whose regularization digest must be the record's
/// `regularization_sha256`, renormalize.rs [`crate::commands::renormalize::regularization_sha256`]), a declared
/// constant admitted only under the record's admission context (`AdmissionContext::replay_record`: its key form,
/// `loops` and certificate, cross-checked against its legs). Returns the flags and the number of canonical-form
/// fallbacks.
///
/// # Errors
///
/// `engine_context_refused`.
pub fn record_checks(record: &Value, model: &Model, keys: &LaurentKeys) -> std::result::Result<(ForestChecks, usize), String> {
    let settings = direct_settings_of(record)?;
    let stated = record["regularization_sha256"].as_str().unwrap_or_default();
    let digest = crate::commands::renormalize::regularization_sha256(model)
        .map_err(|e| format!("engine_context_refused: the model's regularization: {e:#}"))?;
    if digest != stated {
        return Err(format!(
            "engine_context_refused: the model's regularization_sha256 {digest} is not the record's {stated:?}"
        ));
    }
    let admission = AdmissionContext::replay_record(record, model)
        .map_err(|e| format!("engine_context_refused: the record's admission context: {e}"))?;
    record_checks_in(&settings, model, keys, Some(admission)).map_err(|e| format!("engine_context_refused: {e}"))
}

/// The engine's form of the record-level `checks` (renormalize.rs `checks_json`).
fn checks_json(checks: &ForestChecks) -> Value {
    json!({
        "auxiliary_mass": checks.auxiliary_mass,
        "logarithm": checks.logarithm,
        "master_constant": checks.master_constant,
        "float": checks.float,
    })
}

/// The record-level fields of the copy derived from its erased keys (`keys`, identified): `checks` by THE engine's
/// rule, clean or `record_unclean_after_erasure`; `key_terms` of the touched keys (their new count, the entry
/// dropped with the key) and `parameter_monomial`.
fn derived_fields(
    copy: &mut Value,
    touched: &std::collections::BTreeSet<(u32, u32)>,
    model: &Model,
) -> std::result::Result<(), String> {
    let keys = laurent_keys(&copy["keys"], "keys")?;
    let (checks, fallbacks) = record_checks(copy, model, &keys)?;
    if !checks.is_clean() {
        return Err(format!(
            "record_unclean_after_erasure: the record-level checks of the erased keys are {checks:?} ({fallbacks} canonical-form fallbacks)"
        ));
    }
    copy["checks"] = checks_json(&checks);
    if let Some(entries) = copy["key_terms"].as_array_mut() {
        entries.retain_mut(|entry| {
            let Some(rk) = key_coordinate(entry).filter(|rk| touched.contains(rk)) else {
                return true;
            };
            match keys.get(&rk) {
                Some(value) => {
                    entry["terms"] = json!(gammalooprs::uv::blocks::term_count(value));
                    true
                }
                None => false,
            }
        });
    }
    if copy.get("parameter_monomial").is_some() {
        let values: Vec<&Atom> = keys.values().collect();
        // exact integers (targeted port, guard 4): `parameter_monomial` refuses a parameter's power that is not an
        // integer of 64 bits (it skipped the factor and dropped the parameter from the monomial)
        let monomial = gammalooprs::uv::blocks::parameter_monomial(model, &values).map_err(|e| e.to_string())?;
        copy["parameter_monomial"] = json!(monomial.to_canonical_string());
    }
    Ok(())
}

/// The transported reading of an erased copy (what its contracted line transports): the copy without its element
/// records (a contracted line drops them), its form stated as `value_form` [`super::DIRECT_VALUE_FORM`] in place of
/// the raw `key_form`. A raw record with `erased_groups` is refused by THE admission (`ErasedGroupsOnRawRecord`); this
/// reading is admitted by the same one, form `value_form`.
pub fn transported_reading(copy: &Value) -> Value {
    let mut reading = copy.clone();
    if let Some(o) = reading.as_object_mut() {
        o.remove("elements");
        o.remove("key_form");
        o.insert("value_form".into(), json!(super::DIRECT_VALUE_FORM));
    }
    reading
}

/// THE erasure: for an admitted RAW direct record whose stamp is unresolved, a MODIFIED COPY in which every retained
/// group is erased by both deciders, or the reason (module doc). Pure: reads `record` and `words`, writes nothing.
///
/// - Every retained group (the record's own, location `record`, then each element's, `element:<i>`) must have the exact
///   reduction's `zero` and a verdict of its exact key with the outcome `zero`; or, by the gate that let the class
///   pass, the words of its two programs ([`HeldGroups`]): at an element also the zero with the momentum conservation
///   of the element, which the exact reduction does not know.
/// - The record's keys: each own group's terms subtracted from the key `(r, k)` it was read in (`keys` for the mass
///   state `identified`, `keys_before_mass_identification` for the other), term by term ([`erase_atom`]); a key that
///   becomes zero is dropped (the engine's writer drops zero keys). The fields of the record DERIVED from its key
///   values follow, each by the engine's own writer rule: a touched key's `value_symbolic_colour` (the display form)
///   loses the same groups ([`display_keys_without_groups`], the engine's `without_removed_groups_at`, by the groups'
///   non-local factors; the field is dropped when the display key is zero, as the engine writes it only for a display
///   key it holds); `key_terms` of a touched key is its new top-level term count
///   (`gammalooprs::uv::blocks::term_count`, renormalize.rs `key_terms`), its entry dropped with the key; and
///   `parameter_monomial` is recomputed on the copy's keys (`gammalooprs::uv::blocks::parameter_monomial` with the
///   model, renormalize.rs `parameter_monomial`).
/// - C1 again on each element with retained groups: its groups removed from `value` (`identified`) and
///   `value_before_mass_identification`, both in the momenta the groups are written in ([`super::momenta`]), then
///   `MassState::checks(&keys, true, ctx)` in both states must be clean, `ctx` the element's admission context (`AdmissionContext::replay_element`: its `loops`, at most the record's, and its
///   `ghost_number`; a refusal is `engine_context_refused`)
///   (`ForestChecks::is_clean`; C1's flags are never re-implemented here). The element records of the copy are left as
///   they are (a contracted line drops them).
/// - Under a gate an element that is not clean then, with groups or without, is closed by the momentum conservation
///   that the DOT file gives it ([`Lines::close`]): every marked term cancels, exactly and at every key, or the graph
///   is refused. The copy states these elements in [`CLOSED_ELEMENTS_FIELD`].
/// - The copy: `constant_flagged_groups` `flagged_all_resolved` when the record holds groups of its own; a record whose
///   groups are on elements only keeps its `no_flagged_group` (its own constant had none) and its keys;
///   `coloured_elements_clean` true, `retained_constant_groups` unchanged, and `erased_groups`, one entry per group:
///   `group` ([`RetainedContent::name`]), `terms_sha256`, `deciders` `{exact_reduction: zero, second_decider: zero}`,
///   `identity` `{engine_commit: the record's gammaloop_id, contraction_tool_commit: tool_commit,
///   second_decider_sha256: the verdict's, side_file_sha256: the side file's}`; by a gate the digest of its table
///   stands there, and `gate` names its verdict and the way.
/// - The record-level `checks` of the copy are RECOMPUTED on its erased `keys` (identified) by THE engine's rule
///   ([`record_checks`]: `checks_on_canonical_keys` in the engine's context, rebuilt from the record's scheme fields
///   and `model`, the model as the engine loads it) and written in the engine's form; they must be clean
///   (`record_unclean_after_erasure`).
/// - The copy's [`transported_reading`] must be admitted resolved by THE admission (`erasure_not_resolved`).
///
/// # Errors
///
/// The reason, its name first (module doc).
pub fn erase_retained<'a>(
    record: &Value,
    words: impl Into<Words<'a>>,
    tool_commit: &str,
    model: &Model,
) -> std::result::Result<Value, String> {
    let id = record["id"].as_str().unwrap_or("?");
    if !record.is_object() {
        return Err("retained_group_malformed: the record is not an object".into());
    }
    if record.get(CLOSED_ELEMENTS_FIELD).is_some() {
        return Err(format!("retained_group_malformed: the raw record {id} states {CLOSED_ELEMENTS_FIELD}"));
    }
    let elements: &[Value] = record["elements"].as_array().map(Vec::as_slice).unwrap_or_default();
    // the groups: the record's own, then each element's
    let mut groups: Vec<Retained<'_>> = Vec::new();
    for group in record[RETAINED_GROUPS_FIELD].as_array().into_iter().flatten() {
        groups.push(retained_of(group, RECORD_LOCATION, id)?);
    }
    // A record whose own constant has no flagged group may hold groups on its coloured elements only
    let own_groups = !groups.is_empty();
    for (i, element) in elements.iter().enumerate() {
        for group in element[RETAINED_GROUPS_FIELD].as_array().into_iter().flatten() {
            groups.push(retained_of(group, &format!("element:{i}"), id)?);
        }
    }
    if groups.is_empty() {
        return Err(format!(
            "retained_groups_absent: neither the record {id} nor an element of it holds a retained group to erase"
        ));
    }
    let status = if own_groups { FlaggedGroups::FlaggedAllResolved } else { FlaggedGroups::NoFlaggedGroup };
    if !own_groups && record[FLAGGED_GROUPS_FIELD] != status.label() {
        return Err(format!(
            "retained_group_malformed: the record {id} states {FLAGGED_GROUPS_FIELD} {} without a retained group of its \
             own",
            record[FLAGGED_GROUPS_FIELD]
        ));
    }
    let (decided, dot) = match words.into() {
        Words::Side(verdicts) => (verdicts.decide(&groups)?, None),
        Words::Gate { held, record_sha256, dot } => (held.decide(id, record_sha256, &groups)?, Some(dot)),
    };
    let mut copy = record.clone();
    // The record's admission context (its validated fields, never the graph), for the display keys
    let admission = AdmissionContext::replay_record(record, model)
        .map_err(|e| format!("engine_context_refused: the record's admission context: {e}"))?;
    // the keys of `keys` (identified) the erasure touched (`key_terms`)
    let mut touched_identified: std::collections::BTreeSet<(u32, u32)> = std::collections::BTreeSet::new();
    // the record's keys, per mass state: the own groups' terms subtracted
    for (state, field) in [(MassState::Identified, "keys"), (MassState::BeforeIdentification, "keys_before_mass_identification")] {
        let own: Vec<&Retained<'_>> = groups
            .iter()
            .filter(|g| g.content.location == RECORD_LOCATION && g.content.mass_state == state.as_str())
            .collect();
        if own.is_empty() {
            continue;
        }
        let mut keys = laurent_keys(&copy[field], field)?;
        let mut touched = std::collections::BTreeSet::new();
        // The non-local factors of the erased groups, per key (the display form loses the same groups)
        let mut factors: BTreeMap<(u32, u32), std::collections::BTreeSet<String>> = BTreeMap::new();
        for retained in own {
            let rk = group_key(&retained.content)?;
            let terms = retained.group["terms"].as_str().unwrap_or_default();
            erase_in(&mut keys, rk, terms, field)?;
            touched.insert(rk);
            factors.entry(rk).or_default().insert(retained.factor.clone());
        }
        let display = display_keys_without_groups(&display_keys(&copy[field], &touched, field)?, &factors, state, Some(admission));
        if field == "keys" {
            touched_identified.clone_from(&touched);
        }
        if let Some(entries) = copy[field].as_array_mut() {
            entries.retain_mut(|entry| {
                let Some(rk) = key_coordinate(entry).filter(|rk| touched.contains(rk)) else {
                    return true;
                };
                match keys.get(&rk) {
                    Some(value) if !value.is_zero() => {
                        entry["value"] = json!(value.to_canonical_string());
                        if let Some(o) = entry.as_object_mut().filter(|o| o.contains_key(SYMBOLIC_COLOUR)) {
                            match display.get(&rk) {
                                Some(shown) => {
                                    o.insert(SYMBOLIC_COLOUR.into(), json!(shown.to_canonical_string()));
                                }
                                None => {
                                    o.remove(SYMBOLIC_COLOUR);
                                }
                            }
                        }
                        true
                    }
                    _ => false,
                }
            });
        }
    }
    // The record-level fields derived from the erased keys (identified), each by the engine's rule
    derived_fields(&mut copy, &touched_identified, model)?;
    // C1 again on each element with retained groups (both mass states, the constant included); a checked element
    // without a group must have passed its recorded checks, or be closed as the others
    let lines = dot.map(|dot| Lines::of(dot, record)).transpose()?;
    let mut closed: Vec<ClosedElement> = Vec::new();
    for (i, element) in elements.iter().enumerate() {
        let location = format!("element:{i}");
        let own: Vec<&Retained<'_>> = groups.iter().filter(|g| g.content.location == location).collect();
        if own.is_empty() {
            let checked = element["prescription"] == "ColouredPolePart" || element.get("checks").is_some();
            if !checked || (recorded_clean(element, "checks") && recorded_clean(element, "checks_before_mass_identification")) {
                continue;
            }
            if lines.is_none() {
                return Err(format!(
                    "elements_unclean_after_erasure: the coloured element {location} failed its recorded checks and holds \
                     no retained group to erase"
                ));
            }
        }
        // The element's admission context (its `loops` and `ghost_number`, the record's scheme)
        let element_admission = AdmissionContext::replay_element(record, element)
            .map_err(|e| format!("engine_context_refused: the admission context of {location}: {e}"))?;
        let mut by_conservation: Option<ClosedElement> = None;
        for (state, field) in [(MassState::Identified, "value"), (MassState::BeforeIdentification, "value_before_mass_identification")] {
            let at = format!("{location}.{field}");
            let mut keys = in_external_momenta(laurent_keys(&element[field], &at)?, record, model)?;
            for retained in own.iter().filter(|g| g.content.mass_state == state.as_str()) {
                let rk = group_key(&retained.content)?;
                erase_in(&mut keys, rk, retained.group["terms"].as_str().unwrap_or_default(), &at)?;
            }
            let checks = state.checks(&keys, true, element_admission);
            if checks.is_clean() {
                continue;
            }
            let unclean = |why: String| {
                format!(
                    "elements_unclean_after_erasure: the coloured element {location} in the mass state {} has C1 \
                     {checks:?} once its retained groups are erased{why}",
                    state.as_str()
                )
            };
            let Some(lines) = &lines else { return Err(unclean(String::new())) };
            let support = element["support"].as_array().into_iter().flatten();
            let support = support.map(|line| line.as_u64().and_then(|line| usize::try_from(line).ok())).collect::<Option<Vec<_>>>();
            let support = support.filter(|support| !support.is_empty()).ok_or_else(|| unclean("; its support does not read".into()))?;
            let (relations, terms) = lines
                .close(&keys, state, element_admission, &support.iter().copied().collect(), (record, model))
                .map_err(|why| unclean(format!("; {why}")))?;
            by_conservation
                .get_or_insert_with(|| ClosedElement { element: i, support, relations, closed: Vec::new() })
                .closed
                .extend(terms);
        }
        if own.is_empty() && by_conservation.is_none() {
            return Err(format!(
                "elements_unclean_after_erasure: the coloured element {location} failed its recorded checks, and no term of \
                 its value has a mark"
            ));
        }
        closed.extend(by_conservation);
    }
    // the copy's flagged-group fields and the erased groups with the identity of their erasure
    let engine_commit = record["gammaloop_id"].as_str().unwrap_or_default();
    let erased: Vec<Value> = groups
        .iter()
        .zip(&decided)
        .map(|(retained, by)| {
            ErasedGroup {
                group: retained.content.name(),
                terms_sha256: Some(retained.content.terms_sha256.clone()),
                deciders: by.deciders.iter().map(|d| ((*d).to_owned(), "zero".to_owned())).collect(),
                identity: Some(ErasureIdentity {
                    engine_commit: engine_commit.to_owned(),
                    contraction_tool_commit: tool_commit.to_owned(),
                    second_decider_sha256: by.second_decider_sha256.clone(),
                    side_file_sha256: by.file_sha256.clone(),
                }),
                gate: by.gate.clone(),
            }
            .json()
        })
        .collect();
    copy[FLAGGED_GROUPS_FIELD] = json!(status.label());
    copy[ELEMENTS_CLEAN_FIELD] = json!(true);
    copy[ERASED_GROUPS_FIELD] = Value::Array(erased);
    // the copy reads back RESOLVED through THE admission (the one flagged-group rule), in its transported
    // reading
    match admit_direct_member(&transported_reading(&copy), "value_form") {
        Ok(Some(stamp)) if !stamp.unresolved() => {
            if !closed.is_empty() {
                copy[CLOSED_ELEMENTS_FIELD] = json!(closed);
            }
            Ok(copy)
        }
        Ok(_) => Err(format!(
            "erasure_not_resolved: the erased copy of {id} is not resolved by the rule of the flagged groups (engine commit \
             {engine_commit:?}, tool commit {tool_commit:?})"
        )),
        Err(e) => Err(format!("erasure_not_resolved: the erased copy of {id} is not admitted: {e}")),
    }
}
