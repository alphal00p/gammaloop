//! `m13_ng`, the stage `names`: the names `m13_ng` reads BY NAME, as the run model declares them. [`super::admit`] and
//! [`super::diagnose`] run [`regularization`] on the file's JSON BEFORE the model's admission (FeynKit's load reads
//! that block itself), and [`names`] (the whole stage) right after the model's admission and the artifact, before every
//! other stage.
//!
//! What it reads: the run model's JSON (a [`serde_json::Value`]) and the port model's own parameters
//! ([`crate::functional::parameter`], the specification); [`REVERSE_MAP`] through [`crate::reverse_map::check_rows`]
//! (the file's JSON and the port). Never the field reader (`model_equivalence`, `model_values`).
//!
//! The findings, each line starting with its name, in this order ([`ORDER`]):
//! - [`RESERVED`]: a declared parameter named as a constant `m13_ng` reads by name in the couplings: the regulator
//!   [`EPS`] and the evanescent tag [`ETA`] (`values.rs`, the powers of a coupling) and [`PI`] (`values.rs`: the
//!   constant pi), whatever its declaration. Their only admitted declarations are the regularization block's.
//! - [`REGULARIZATION`]: the regularization block names the regulator [`EPS`] and the tag [`ETA`], the names M13-ng
//!   reads in the couplings. M13-ng never reads the block itself, so a block naming another regulator or tag, or none,
//!   would be read wrongly: a missing block, a missing key or any other value is refused, the key and the value found
//!   in the detail. A check of meaning, M13-ng's own.
//! - [`NG_UNUSED`]: `N_g` declared while no coupling uses it. `N_g` declared and used has the checks of
//!   [`super::declarations`] (once, `external`, `real`).
//! - [`PORT_PARAMETER`]: a declared parameter the port model resolves (its gauge couplings and its parameters; the
//!   multiplicity symbol `N_g` has its own checks) whose declaration is not the port's: `nature` not `external`, an
//!   `expression`, or `parameter_type` not the port's (`real` or `complex`).
//! - [`REVERSE_MAP`]: a row of the reverse map's table of parameters that THE one check of those rows,
//!   [`crate::reverse_map::check_rows`] WITH the port model, refuses; one finding per row, the function's detail
//!   carried. A file whose map disagrees with the port is wrong whatever a later stage reads (M13-ng values every
//!   parameter by its own name, [`super::propagators`]). Every kind the model reader reads has its check there
//!   ([`crate::reverse_map::KINDS`]); a row of any other kind is refused.
//! - [`ZERO_DECLARATION`]: the parameter FeynKit reads as zero BY NAME ([`FEYNKIT_ZERO`]; `feynkit-model`
//!   `model.rs:603`), declared other than zero: `internal`, no expression or a zero one, value `[0.0, 0.0]` or none.
//! - [`UNUSED_PARAMETER`] (fail-closed): a declared parameter the engine reads nowhere. A use is a name in a coupling's
//!   expression or Laurent block, a particle's `mass`, `mass_squared` or `width`, or a propagator's numerator or
//!   denominator. The reverse map's parameter table declares names; it is not a use.
//!
//! Named limits, never refusals ([`LIMITS`]): the declared `value` of a port parameter is not compared (M13-ng samples
//! the port and never reads it); the declared `value` of `N_g` is not read (format 2's card placeholder
//! [`crate::writer::flavour_rows::NG_CARD`]; [`crate::ng_rules::parameter_card`] refuses reading it).
//!
//! Interim.

use std::collections::BTreeSet;

use serde_json::Value;

use super::refuse;
use crate::ng_rules::RulesRefusal;
use crate::spec::Model;

/// A declared parameter named as a constant `m13_ng` reads by name ([`EPS`], [`ETA`], [`PI`]).
pub const RESERVED: &str = "m13ng_reserved_name";
/// A regularization block that does not name [`EPS`] and [`ETA`].
pub const REGULARIZATION: &str = "m13ng_regularization";
/// `N_g` declared while no coupling uses it.
pub const NG_UNUSED: &str = "m13ng_ng_unused";
/// A declared port parameter whose declaration is not the port's.
pub const PORT_PARAMETER: &str = "m13ng_port_parameter";
/// A row of the run model's reverse map of parameters that [`crate::reverse_map::check_rows`] refuses with the port
/// model.
pub const REVERSE_MAP: &str = "m13ng_reverse_map";
/// FeynKit's zero parameter declared other than zero.
pub const ZERO_DECLARATION: &str = "m13ng_zero_declaration";
/// A declared parameter the engine reads nowhere.
pub const UNUSED_PARAMETER: &str = "m13ng_unused_parameter";
/// The refusals of the stage, in its order.
pub const ORDER: [&str; 7] =
    [RESERVED, REGULARIZATION, NG_UNUSED, PORT_PARAMETER, REVERSE_MAP, ZERO_DECLARATION, UNUSED_PARAMETER];

/// The regulator's name, as M13-ng reads it in the couplings (`values.rs`, the powers of a coupling).
pub const EPS: &str = "eps";
/// The evanescent tag's name, as M13-ng reads it in the couplings (`values.rs`, the powers of a coupling).
pub const ETA: &str = "eta";
/// The constant pi's name, as M13-ng reads it in the couplings (`values.rs`, the value of `pi`).
pub const PI: &str = "pi";
/// The parameter FeynKit reads as zero by name (`feynkit-model` `model.rs:603`).
pub const FEYNKIT_ZERO: &str = "ZERO";
/// The multiplicity symbol.
const N_G: &str = crate::writer::generations::N_G;

/// The stage's named limits, carried by every report of it.
pub const LIMITS: [&str; 2] = [
    "named limit: the declared value of a port parameter is not compared (M13-ng samples the port and never reads it)",
    "named limit: the declared value of N_g is not read (format 2's card placeholder; parameter_card refuses reading it)",
];

/// The regularization block's keys and the names M13-ng reads for them.
const REGULARIZATION_KEYS: [(&str, &str); 2] = [("epsilon", EPS), ("evanescent_tag", ETA)];

/// Every string under `v`.
fn strings<'a>(v: &'a Value, out: &mut Vec<&'a str>) {
    match v {
        Value::String(s) => out.push(s),
        Value::Array(a) => a.iter().for_each(|x| strings(x, out)),
        Value::Object(o) => o.values().for_each(|x| strings(x, out)),
        _ => {}
    }
}

/// The identifiers of an expression text (letters, digits and `_`, not starting with a digit).
fn identifiers(text: &str) -> impl Iterator<Item = &str> {
    text.split(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
        .filter(|t| t.chars().next().is_some_and(|c| c.is_ascii_alphabetic() || c == '_'))
}

/// The names the couplings use (expressions and Laurent blocks).
fn coupling_names(doc: &Value) -> BTreeSet<String> {
    let mut texts = Vec::new();
    for c in doc["couplings"].as_array().into_iter().flatten() {
        strings(&c["expression"], &mut texts);
        strings(&c["laurent"], &mut texts);
    }
    texts.iter().flat_map(|t| identifiers(t)).map(str::to_owned).collect()
}

/// The names the engine reads: the couplings', the particles' `mass`, `mass_squared` and `width`, the propagators'
/// numerators and denominators.
fn used_names(doc: &Value) -> BTreeSet<String> {
    let mut texts = Vec::new();
    for p in doc["particles"].as_array().into_iter().flatten() {
        for k in ["mass", "mass_squared", "width"] {
            strings(&p[k], &mut texts);
        }
    }
    for p in doc["propagators"].as_array().into_iter().flatten() {
        for k in ["numerator", "denominator"] {
            strings(&p[k], &mut texts);
        }
    }
    let mut out: BTreeSet<String> = texts.iter().flat_map(|t| identifiers(t)).map(str::to_owned).collect();
    out.extend(coupling_names(doc));
    out
}

/// Whether a declaration of FeynKit's zero parameter declares zero.
fn declares_zero(p: &Value) -> bool {
    let expression_zero = match &p["expression"] {
        Value::Null => true,
        Value::String(e) => crate::rules_min::poly::parse(e).is_ok_and(|x| x.is_empty()),
        _ => false,
    };
    let value_zero = match &p["value"] {
        Value::Null => true,
        Value::Array(a) => a.len() == 2 && a.iter().all(|x| x.as_f64() == Some(0.0)),
        _ => false,
    };
    p["nature"] == "internal" && expression_zero && value_zero
}

/// [`REGULARIZATION`] alone on the run model's JSON `doc`: its findings, each line starting with its name.
#[must_use]
pub fn regularization(doc: &Value) -> Vec<String> {
    let mut out = Vec::new();
    let reg = doc.get("regularization");
    for (key, want) in REGULARIZATION_KEYS {
        match reg.and_then(|r| r.get(key)) {
            Some(Value::String(s)) if s == want => {}
            found => out.push(format!(
                "{REGULARIZATION}: regularization.{key} is {}; M13-ng reads {want} by name in the couplings and never reads this block",
                match (reg, found) {
                    (None, _) => "missing (no regularization block)".to_owned(),
                    (Some(_), None) => "missing".to_owned(),
                    (Some(_), Some(v)) => v.to_string(),
                }
            )),
        }
    }
    out
}

/// The whole stage on the run model's JSON `doc` of the port model `spec`: its findings, each line starting with its
/// name, in [`ORDER`] (module documentation; [`regularization`] included).
#[must_use]
pub fn names(spec: &Model, doc: &Value) -> Vec<String> {
    let rank = |name: &str| ORDER.iter().position(|n| *n == name).unwrap_or(ORDER.len());
    let mut out: Vec<(usize, String)> = regularization(doc).into_iter().map(|l| (rank(REGULARIZATION), l)).collect();
    // the reverse map's rows: THE one check, with the port
    let rows = crate::reverse_map::check_rows(doc, Some(spec));
    out.extend(rows.findings.into_iter().map(|l| (rank(REVERSE_MAP), format!("{REVERSE_MAP}: {l}"))));
    let mut push = |name: &str, line: String| out.push((rank(name), format!("{name}: {line}")));
    let couplings = coupling_names(doc);
    let used = used_names(doc);
    for p in doc["parameters"].as_array().into_iter().flatten() {
        let Some(name) = p["name"].as_str() else {
            continue;
        };
        if [EPS, ETA, PI].contains(&name) {
            push(
                RESERVED,
                format!(
                    "the run model declares a parameter {name} (nature {}, value {}): M13-ng reads {name} by name in the couplings; its only admitted declaration is the regularization block's",
                    p["nature"], p["value"]
                ),
            );
            continue;
        }
        if name == N_G {
            if !couplings.contains(N_G) {
                push(NG_UNUSED, format!("the run model declares {N_G} and no coupling uses it"));
            }
            continue;
        }
        // the port's gauge parameter: the gate refuses its declaration by name (`propagators::INPUT`)
        if matches!(&spec.spec().gauge_fixing, crate::spec::GaugeParameter::Parameter(g) if g == name) {
            continue;
        }
        if name == FEYNKIT_ZERO {
            if !declares_zero(p) {
                push(
                    ZERO_DECLARATION,
                    format!(
                        "{name} (read as zero by name by FeynKit) is declared nature {}, expression {}, value {}: not zero",
                        p["nature"], p["expression"], p["value"]
                    ),
                );
            }
            continue;
        }
        if crate::functional::parameter(spec, name).is_ok() {
            // the port's reality: a parameter of the specification as declared there; a gauge coupling and the
            // multiplicity symbol are real (as `functional::parameter` reads them)
            let real = spec.spec().parameters.iter().find(|q| q.name == name).is_none_or(|q| q.real);
            let want_type = if real { "real" } else { "complex" };
            let mut differ = Vec::new();
            if p["nature"] != "external" {
                differ.push(format!("nature {} (the port's: external)", p["nature"]));
            }
            if !p["expression"].is_null() {
                differ.push(format!("expression {} (the port's: none)", p["expression"]));
            }
            if p["parameter_type"] != want_type {
                differ.push(format!("parameter_type {} (the port's: {want_type})", p["parameter_type"]));
            }
            if !differ.is_empty() {
                push(
                    PORT_PARAMETER,
                    format!("{name}, a parameter of the port model {}, is declared {}", spec.name(), differ.join(", ")),
                );
            }
        }
        if !used.contains(name) {
            push(
                UNUSED_PARAMETER,
                format!(
                    "the run model declares {name} and the engine reads it nowhere (no coupling, no particle's mass, mass_squared or width, no propagator)"
                ),
            );
        }
    }
    out.sort_by_key(|(rank, _)| *rank);
    out.into_iter().map(|(_, l)| l).collect()
}

/// The stage's refusal: its first finding's name, every finding in the detail.
///
/// # Errors
///
/// That refusal.
pub fn first_failure(findings: &[String]) -> Result<(), RulesRefusal> {
    match findings.first() {
        None => Ok(()),
        Some(first) => Err(refuse(first.split(':').next().unwrap_or(first), findings.join("; "))),
    }
}
