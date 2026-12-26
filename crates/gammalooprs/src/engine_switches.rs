//! The engine switches of a run's frozen identity.
//!
//! Five environment switches change the engine's code path:
//! - `GAMMALOOP_FAST_RESTORE` and `GAMMALOOP_FAST_SCALAR_VACUUM`: `on` (the
//!   default), `off` or `shadow`;
//! - `GAMMALOOP_BMHV_WORD_MEMO`: `on` (the default) or `off`;
//! - `GAMMALOOP_BMHV_MEMO_CAP_BYTES`: a byte budget (default 134217728);
//! - `MIMALLOC_ALLOW_THP`: read by the `gammaloop` executable's early start
//!   hook (`gammaloop-api`, `cli.rs`) through [`parse_allow_thp_bytes`];
//!   `off` (the default): transparent huge pages disabled.
//!
//! [`resolve`] resolves the five from a lookup of an environment through the
//! engine's OWN resolvers (the functions the engine's reads call), defaults
//! included, to their canonical effective values ([`EffectiveSwitches`]). A
//! value the engine refuses is refused by the switch's name, never quoted.
//! Nothing else of an environment is read. [`production_defaults`] is the map
//! of the defaults, [`non_production`] names the switches off their default,
//! and [`admit_recorded`] admits a recorded map again.

use std::collections::BTreeMap;
use std::ffi::{OsStr, OsString};

use crate::uv::approx::coefficient_alias::{self, FastScalarMode};

/// The fast restore step (`coefficient_alias::fast_restore_mode_raw`).
pub const FAST_RESTORE: &str = "GAMMALOOP_FAST_RESTORE";
/// The scalar vacuum fast path (`coefficient_alias::fast_scalar_mode_raw`).
pub const FAST_SCALAR_VACUUM: &str = "GAMMALOOP_FAST_SCALAR_VACUUM";
/// The process-wide Dirac word memo (`idenso::dirac::global_word_memo_enabled`).
pub const BMHV_WORD_MEMO: &str = "GAMMALOOP_BMHV_WORD_MEMO";
/// The byte budget of each memo of the pipeline (`open_slots::memo_cap_bytes`).
pub const BMHV_MEMO_CAP_BYTES: &str = "GAMMALOOP_BMHV_MEMO_CAP_BYTES";
/// Transparent huge pages of the `gammaloop` executable ([`parse_allow_thp_bytes`]).
pub const MIMALLOC_ALLOW_THP: &str = "MIMALLOC_ALLOW_THP";

/// The five, in the order of a recorded map (sorted).
pub const NAMES: [&str; 5] = [
    BMHV_MEMO_CAP_BYTES,
    BMHV_WORD_MEMO,
    FAST_RESTORE,
    FAST_SCALAR_VACUUM,
    MIMALLOC_ALLOW_THP,
];

/// The effective values of the five switches by name: exactly the five, each
/// its canonical value (`on`/`off`/`shadow`, `on`/`off`, a decimal byte count,
/// `on`/`off`).
pub type EffectiveSwitches = BTreeMap<String, String>;

/// THE parser of `MIMALLOC_ALLOW_THP`'s raw bytes (moved unchanged from the
/// `gammaloop` executable's early start hook, which calls it; allocation free,
/// safe in `.init_array`): `Some(true)` allows transparent huge pages,
/// `Some(false)` disables them (empty, `0`, `false`, `no`, `off`), `None` is an
/// invalid value.
pub fn parse_allow_thp_bytes(bytes: &[u8]) -> Option<bool> {
    let trimmed = {
        let mut s = bytes;
        while let Some((&b, rest)) = s.split_first() {
            if b.is_ascii_whitespace() {
                s = rest;
            } else {
                break;
            }
        }
        while let Some((&b, rest)) = s.split_last() {
            if b.is_ascii_whitespace() {
                s = rest;
            } else {
                break;
            }
        }
        s
    };
    if trimmed.is_empty()
        || trimmed.eq_ignore_ascii_case(b"0")
        || trimmed.eq_ignore_ascii_case(b"false")
        || trimmed.eq_ignore_ascii_case(b"no")
        || trimmed.eq_ignore_ascii_case(b"off")
    {
        Some(false)
    } else if trimmed.eq_ignore_ascii_case(b"1")
        || trimmed.eq_ignore_ascii_case(b"true")
        || trimmed.eq_ignore_ascii_case(b"yes")
        || trimmed.eq_ignore_ascii_case(b"on")
    {
        Some(true)
    } else {
        None
    }
}

/// THE resolver of `MIMALLOC_ALLOW_THP` from the value an environment holds
/// (`None`: unset, THP disabled, as the start hook reads it).
pub fn resolve_allow_thp(raw: Option<&OsStr>) -> Option<bool> {
    match raw {
        None => Some(false),
        Some(raw) => parse_allow_thp_bytes(raw.as_encoded_bytes()),
    }
}

fn on_off(on: bool) -> String {
    let value = if on { "on" } else { "off" };
    value.to_owned()
}

fn mode(m: FastScalarMode) -> String {
    let value = match m {
        FastScalarMode::On => "on",
        FastScalarMode::Off => "off",
        FastScalarMode::Shadow => "shadow",
    };
    value.to_owned()
}

/// One switch by the engine's own resolver to its canonical effective value;
/// `None`: a value the engine refuses (its message, which may quote the value,
/// is dropped).
fn resolve_one(name: &str, raw: Option<&OsStr>) -> Option<String> {
    match name {
        FAST_RESTORE => coefficient_alias::resolve_fast_restore_mode(raw)
            .ok()
            .map(mode),
        FAST_SCALAR_VACUUM => coefficient_alias::resolve_fast_scalar_mode(raw)
            .ok()
            .map(mode),
        BMHV_WORD_MEMO => idenso::dirac::resolve_global_word_memo(raw)
            .ok()
            .map(on_off),
        BMHV_MEMO_CAP_BYTES => crate::uv::approx::open_slots::resolve_memo_cap_bytes(raw)
            .ok()
            .map(|bytes| bytes.to_string()),
        MIMALLOC_ALLOW_THP => resolve_allow_thp(raw).map(on_off),
        _ => None,
    }
}

/// The spellings a switch admits, for a refusal (the value itself is never
/// written).
fn admitted(name: &str) -> &'static str {
    match name {
        FAST_RESTORE | FAST_SCALAR_VACUUM => "on/off/shadow or 1/0/true/false/yes/no",
        BMHV_WORD_MEMO => "on/off/1/0/true/false/yes/no",
        BMHV_MEMO_CAP_BYTES => "a non-negative integer number of bytes",
        _ => "empty or 0/1/false/true/off/on/no/yes",
    }
}

/// The five switches resolved from `lookup` (an environment: a switch's name to
/// its value, `None` when unset) by the engine's own resolvers, defaults
/// included. Only the five names are looked up.
///
/// # Errors
///
/// Every switch whose value the engine refuses, by name with the spellings it
/// admits (never the value).
pub fn resolve(lookup: impl Fn(&str) -> Option<OsString>) -> Result<EffectiveSwitches, String> {
    let mut values = EffectiveSwitches::new();
    let mut refused = Vec::new();
    for name in NAMES {
        match resolve_one(name, lookup(name).as_deref()) {
            Some(value) => {
                values.insert(name.to_owned(), value);
            }
            None => refused.push(format!("{name} (the engine admits {})", admitted(name))),
        }
    }
    if refused.is_empty() {
        Ok(values)
    } else {
        Err(format!(
            "a value the engine refuses: {}",
            refused.join("; ")
        ))
    }
}

/// The production defaults: the five resolved with none set.
pub fn production_defaults() -> EffectiveSwitches {
    resolve(|_| None).expect("the engine's defaults resolve")
}

/// Each switch of `switches` whose value is not its production default, as
/// `name = value (default d)`; empty: the production defaults.
pub fn non_production(switches: &EffectiveSwitches) -> Vec<String> {
    let defaults = production_defaults();
    NAMES
        .iter()
        .filter(|name| switches.get(**name) != defaults.get(**name))
        .map(|name| {
            format!(
                "{name} = {} (default {})",
                switches.get(*name).map_or("unset", String::as_str),
                defaults.get(*name).map_or("unset", String::as_str)
            )
        })
        .collect()
}

/// A recorded map admitted again: exactly the five names, each holding the
/// canonical value the engine's resolver gives back for it.
///
/// # Errors
///
/// A missing switch, a name that is no engine switch (counted, never quoted),
/// or a value that is not the engine's canonical one (by the switch's name).
pub fn admit_recorded(recorded: &BTreeMap<String, String>) -> Result<EffectiveSwitches, String> {
    let foreign = recorded
        .keys()
        .filter(|k| !NAMES.contains(&k.as_str()))
        .count();
    if foreign > 0 {
        return Err(format!(
            "{foreign} recorded name(s) that are no engine switch"
        ));
    }
    let missing: Vec<&str> = NAMES
        .into_iter()
        .filter(|n| !recorded.contains_key(*n))
        .collect();
    if !missing.is_empty() {
        return Err(format!("the record lacks {}", missing.join(", ")));
    }
    let resolved = resolve(|name| recorded.get(name).map(|v| OsString::from(v.as_str())))?;
    let not_canonical: Vec<&str> = NAMES
        .into_iter()
        .filter(|n| resolved.get(*n) != recorded.get(*n))
        .collect();
    if !not_canonical.is_empty() {
        return Err(format!(
            "not the engine's canonical value: {}",
            not_canonical.join(", ")
        ));
    }
    Ok(resolved)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn only(name: &'static str, value: &'static str) -> impl Fn(&str) -> Option<OsString> {
        move |n| (n == name).then(|| OsString::from(value))
    }

    /// The production defaults are the engine's own defaults, exactly the five.
    #[test]
    fn j1_the_production_defaults_are_the_engines_five_defaults() {
        let d = production_defaults();
        assert_eq!(
            d.keys().map(String::as_str).collect::<Vec<_>>(),
            NAMES.to_vec()
        );
        assert_eq!(d[BMHV_MEMO_CAP_BYTES], (128usize << 20).to_string());
        assert_eq!(d[BMHV_WORD_MEMO], "on");
        assert_eq!(d[FAST_RESTORE], "on");
        assert_eq!(d[FAST_SCALAR_VACUUM], "on");
        assert_eq!(d[MIMALLOC_ALLOW_THP], "off");
        assert!(non_production(&d).is_empty());
    }

    /// Each switch resolves through the engine's own resolver to its canonical value (spellings and
    /// whitespace as the engine reads them).
    #[test]
    fn j1_each_switch_resolves_to_its_canonical_effective_value() {
        let cases = [
            (FAST_RESTORE, " SHADOW ", "shadow"),
            (FAST_RESTORE, "0", "off"),
            (FAST_SCALAR_VACUUM, "False", "off"),
            (FAST_SCALAR_VACUUM, "yes", "on"),
            (BMHV_WORD_MEMO, "no", "off"),
            (BMHV_MEMO_CAP_BYTES, " 1024 ", "1024"),
            (MIMALLOC_ALLOW_THP, "On", "on"),
            (MIMALLOC_ALLOW_THP, "", "off"),
        ];
        for (name, raw, canonical) in cases {
            let s = resolve(only(name, raw)).expect("a value the engine admits");
            assert_eq!(s[name], canonical, "{name}");
            assert_eq!(
                non_production(&s).len(),
                usize::from(canonical != production_defaults()[name])
            );
        }
    }

    /// A value the engine refuses is refused by the switch's name, never with the value, and only
    /// that switch is named.
    #[test]
    fn j1_an_invalid_value_is_refused_by_name_never_by_value() {
        let bad = [
            (FAST_RESTORE, "j1-planted-bad-value"),
            (FAST_SCALAR_VACUUM, "j1-planted-bad-value"),
            (BMHV_WORD_MEMO, "shadow"),
            (BMHV_MEMO_CAP_BYTES, "-1"),
            (MIMALLOC_ALLOW_THP, "2"),
        ];
        for (name, raw) in bad {
            let e = resolve(only(name, raw)).expect_err("refused");
            assert!(e.contains(name), "{name}: {e}");
            assert!(!e.contains(raw), "{name}: the value is quoted: {e}");
            for other in NAMES.into_iter().filter(|n| *n != name) {
                assert!(
                    !e.contains(&format!("{other} (")),
                    "{name}: {other} named too: {e}"
                );
            }
        }
    }

    /// A value that is not UTF-8 (or, for `MIMALLOC_ALLOW_THP`, no admitted spelling) is refused by
    /// the switch's name.
    #[cfg(unix)]
    #[test]
    fn j1_a_non_utf8_value_is_refused_by_name() {
        use std::os::unix::ffi::OsStringExt;
        for name in NAMES {
            let e = resolve(|n| (n == name).then(|| OsString::from_vec(vec![b'o', 0xff])))
                .expect_err("a non-UTF-8 value is refused");
            assert!(e.contains(name), "{name}: {e}");
        }
    }

    /// A recorded map is admitted only complete, with the five names alone and each value
    /// canonical.
    #[test]
    fn j1_a_recorded_map_is_admitted_only_complete_and_canonical() {
        let d = production_defaults();
        assert_eq!(admit_recorded(&d), Ok(d.clone()));
        let mut shadow = d.clone();
        shadow.insert(FAST_RESTORE.to_owned(), "shadow".to_owned());
        assert_eq!(admit_recorded(&shadow), Ok(shadow.clone()));
        let mut lacking = d.clone();
        lacking.remove(MIMALLOC_ALLOW_THP);
        assert!(
            admit_recorded(&lacking)
                .unwrap_err()
                .contains(MIMALLOC_ALLOW_THP)
        );
        let mut extra = d.clone();
        extra.insert("GAMMALOOP_OTHER".to_owned(), "on".to_owned());
        let e = admit_recorded(&extra).unwrap_err();
        assert!(
            e.contains("no engine switch") && !e.contains("GAMMALOOP_OTHER"),
            "{e}"
        );
        let mut spelled = d.clone();
        spelled.insert(BMHV_WORD_MEMO.to_owned(), "ON".to_owned());
        assert!(
            admit_recorded(&spelled)
                .unwrap_err()
                .contains(BMHV_WORD_MEMO)
        );
    }

    /// The start hook's parser, unchanged by the move (`cli.rs`).
    #[test]
    fn j1_the_thp_parser_reads_as_the_start_hook_did() {
        for off in [&b""[..], b"  ", b"0", b"false", b"NO", b" off "] {
            assert_eq!(parse_allow_thp_bytes(off), Some(false));
        }
        for on in [&b"1"[..], b"true", b"Yes", b" ON "] {
            assert_eq!(parse_allow_thp_bytes(on), Some(true));
        }
        for bad in [&b"2"[..], b"enable", b"o n"] {
            assert_eq!(parse_allow_thp_bytes(bad), None);
        }
        assert_eq!(resolve_allow_thp(None), Some(false));
    }
}
