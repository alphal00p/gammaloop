//! A direct record's OWN top-level flags (`checks`: C1 on the graph's keys) and the flagged terms of its keys, at the
//! contraction. The admission reads the flags of the coloured elements only; without this check a record whose own
//! poles hold a logarithm would be contracted.
//!
//! C1 reads the pole keys (`k >= 1`) and the projected constant `(0, 0)` ([`reads_key`]). Refused, by name:
//! - [`FLAGS_MALFORMED`]: `checks` is no object with the engine's four flags, each a boolean, or another member of it is
//!   not `false`;
//! - [`FLAGGED_POLE_KEY`]: a logarithm or an auxiliary mass in a pole key, always, whatever the record's flags and
//!   retained groups say;
//! - [`UNEXPLAINED_FLAG`]: any other raised flag, or flagged term, that no retained group of the record explains: a
//!   group explains the terms it lists, at the key `(0, 0)` it was read in, in the mass state of `keys`.
//!
//! Left: flags raised by terms of the key `(0, 0)` only, every one of them in a retained group of the record. Such a
//! record is `unresolved`, and the flagged-group rule decides it (`direct_flagged_constant`: both deciders, or
//! refused). [`own_flags`] runs on the raw record before that decision, [`key_flags`] on every key that is contracted,
//! after it.

use feynkit_renorm::direct_admission::{DirectStamp, key_coordinate};
use gammaloop_renorm_forest::groups_gate::RAW_FLAGS;
use gammalooprs::uv::admission::{AdmissionContext, reads_key};
use gammalooprs::uv::exact_zero::MassState;
use gammalooprs::uv::records::ForestChecks;
use serde_json::Value;
use symbolica::atom::Atom;

use super::erasure::erase_atom;
use crate::commands::compare_records::parse_value;

/// The refusal of `checks` that do not read.
pub const FLAGS_MALFORMED: &str = "own_flags_malformed";
/// The refusal of a logarithm or an auxiliary mass in a pole key.
pub const FLAGGED_POLE_KEY: &str = "flagged_pole_key";
/// The refusal of a raised flag, or a flagged term, without a retained group that explains it.
pub const UNEXPLAINED_FLAG: &str = "flag_without_retained_group";

/// A refusal: its name and its detail.
pub type Unclean = (&'static str, String);

/// The raised flags of the record's `checks`.
fn raised(record: &Value) -> Result<Vec<&str>, Unclean> {
    let no = |why: String| (FLAGS_MALFORMED, why);
    let checks = record["checks"].as_object().ok_or_else(|| no(format!("checks {}", record["checks"])))?;
    if let Some(flag) = RAW_FLAGS.iter().find(|flag| !checks.get(**flag).is_some_and(Value::is_boolean)) {
        return Err(no(format!("the flag {flag} is missing or not a boolean: {}", record["checks"])));
    }
    if let Some((name, value)) = checks.iter().find(|(name, value)| !RAW_FLAGS.contains(&name.as_str()) && **value != false) {
        return Err(no(format!("the member {name} of checks is {value}, not one of the engine's four flags")));
    }
    Ok(checks.iter().filter(|(_, value)| **value == true).map(|(name, _)| name.as_str()).collect())
}

/// C1's flags of one value read as the key `at`. Only a master constant depends on the record's context (it may be
/// admitted there): the context is asked for only then, and one that is not to be had admits nothing.
fn flags_of(value: &Atom, at: (u32, u32), admission: &impl Fn() -> Result<AdmissionContext, String>) -> ForestChecks {
    let bare = ForestChecks::of_value(value, None, at);
    if !bare.master_constant {
        return bare;
    }
    match admission() {
        Ok(context) => ForestChecks::of_value(value, Some(context), at),
        Err(_) => bare,
    }
}

/// The names of the flags raised in `checks`, as the record writes them ([`RAW_FLAGS`]).
fn names(checks: &ForestChecks) -> Vec<&'static str> {
    let ForestChecks { auxiliary_mass, logarithm, master_constant, float } = *checks;
    [("auxiliary_mass", auxiliary_mass), ("float", float), ("logarithm", logarithm), ("master_constant", master_constant)]
        .into_iter()
        .filter_map(|(name, raised)| raised.then_some(name))
        .collect()
}

/// The refusal of a flagged key that no retained group explains.
fn refusal(checks: &ForestChecks, at: (u32, u32)) -> Unclean {
    let name = if at.1 >= 1 && (checks.logarithm || checks.auxiliary_mass) { FLAGGED_POLE_KEY } else { UNEXPLAINED_FLAG };
    (name, format!("the key {at:?} holds terms with {checks:?} that no retained group explains: not contracted"))
}

/// The flags of a key `at` with the value `value`, as it is contracted: nothing flagged may be left in it.
///
/// # Errors
///
/// [`FLAGGED_POLE_KEY`]; [`UNEXPLAINED_FLAG`].
pub fn key_flags(
    value: &Atom,
    at: (u32, u32),
    admission: impl Fn() -> Result<AdmissionContext, String>,
) -> Result<(), Unclean> {
    if !reads_key(true)(at.0, at.1) {
        return Ok(());
    }
    let checks = flags_of(value, at, &admission);
    if checks.is_clean() { Ok(()) } else { Err(refusal(&checks, at)) }
}

/// The own flags of the RAW direct record `record` with the stamp `stamp` (the module's doc): `Ok` when none is raised,
/// or when the key `(0, 0)` shows every raised flag, and every flagged term of the keys is there and in a retained group
/// of the record.
///
/// # Errors
///
/// [`FLAGS_MALFORMED`]; [`FLAGGED_POLE_KEY`]; [`UNEXPLAINED_FLAG`].
pub fn own_flags(
    record: &Value,
    stamp: &DirectStamp,
    admission: impl Fn() -> Result<AdmissionContext, String>,
) -> Result<(), Unclean> {
    let raised = raised(record)?;
    if raised.is_empty() {
        return Ok(());
    }
    let unexplained = |why: String| (UNEXPLAINED_FLAG, format!("the record raises {raised:?}: {why}: not contracted"));
    let mut constant = None;
    // every pole key first: a logarithm there is the refusal, whatever the constant holds
    let mut other = None;
    for key in record["keys"].as_array().ok_or_else(|| unexplained("no keys".into()))? {
        let (Some(at), Some(text)) = (key_coordinate(key), key["value"].as_str()) else {
            return Err(unexplained(format!("a key without a coordinate (r, k) of u32 or a value: {key}")));
        };
        let value = parse_value(text).map_err(|e| unexplained(format!("the key {at:?} does not parse: {e}")))?;
        if at == (0, 0) {
            constant = Some(value);
            continue;
        }
        match key_flags(&value, at, &admission) {
            Err(pole) if pole.0 == FLAGGED_POLE_KEY => return Err(pole),
            Err(flagged) => {
                other.get_or_insert(flagged);
            }
            Ok(()) => {}
        }
    }
    if let Some(flagged) = other {
        return Err(flagged);
    }
    // what is left is at (0, 0): the terms of the record's own groups, and nothing flagged beside them
    let own: Vec<&Value> = stamp
        .retained
        .iter()
        .filter(|group| group["mass_state"] == MassState::Identified.as_str() && key_coordinate(group) == Some((0, 0)))
        .collect();
    let Some(mut left) = constant.filter(|_| !own.is_empty()) else {
        return Err(unexplained("no pole key is flagged and no retained group of the key (0, 0) explains it".into()));
    };
    // a flag the constant does not show is explained by nothing, whatever the groups say
    let shown = names(&flags_of(&left, (0, 0), &admission));
    if let Some(flag) = raised.iter().find(|flag| !shown.contains(*flag)) {
        return Err(unexplained(format!("no key shows the flag {flag}")));
    }
    for group in own {
        left = erase_atom(&left, group["terms"].as_str().unwrap_or_default())
            .map_err(|e| unexplained(format!("a retained group is not a part of the key (0, 0): {e}")))?;
    }
    key_flags(&left, (0, 0), &admission)
}
