//! The ONE rule for the `final` flag.
//!
//! **A report says `final: true` only if THIS invocation ran the full step to its end and wrote a store, every check
//! of the invocation passed, and the inputs' own provenance allows it** (the records bound by a gate verdict; at
//! `L >= 2` a lower store whose producer was final). Every other report says `final: false`: admission only, a
//! partial step, a comparison, a diagnostic, a synthetic step, a step whose checks failed. A step that is refused
//! writes no report at all.
//!
//! [`decide`] is the rule and the only function of the crate that can yield `final: true`. [`seal`] applies it to a
//! report: it sets the report's own `provenance.final` and names the invocation's [`Outcome`] in
//! `provenance.outcome`; the inputs' own provenance stays where it is, nested (`lower_store.provenance`, `binding`,
//! and for a step `provenance.inputs_allow_final`). A store's header (`L >= 2`) and the stamp of the synthetic door
//! take their flag from [`decide`] too: a store exists only when the full step that made it ran to its end.

use serde_json::{Value, json};

/// What an invocation did, as far as the rule needs it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// The full step (fits, closing, checks; `order-step` without `--admission-only`, `order1-step`):
    /// `store_written` whether this invocation wrote its store, `checks_passed` whether every check of this invocation
    /// passed (the store comparisons included).
    Step {
        store_written: bool,
        checks_passed: bool,
    },
    /// `order-step --admission-only`: stopped after the reading and the admissions; no fit, no store.
    AdmissionOnly,
    /// `partial-step`: fits on named classes; no model admission, no closing, no store.
    Partial,
    /// A comparison of two stores (`compare-stores`).
    Comparison,
    /// Any other report (censuses, zero tests, routes, rung reports, controls).
    Diagnostic,
    /// The synthetic door (`order_l::solve_order` on `KeyData`): not from a run.
    Synthetic,
}

impl Outcome {
    /// The outcome in words, for `provenance.outcome`.
    #[must_use]
    pub fn describe(self) -> &'static str {
        match self {
            Self::Step {
                store_written: true,
                checks_passed: true,
            } => "the full step ran to its end and wrote its store; every check passed",
            Self::Step {
                store_written: true,
                checks_passed: false,
            } => "the full step wrote its store but a check of this invocation failed: not final",
            Self::Step {
                store_written: false,
                ..
            } => "the full step's report before its store is written: not final",
            Self::AdmissionOnly => {
                "admission only (--admission-only): stopped before the fit, no store: never final"
            }
            Self::Partial => {
                "a partial step (named classes; no model admission, no closing, no store): never final"
            }
            Self::Comparison => {
                "a comparison of two stores by value: it carries no binding of its own and is never final"
            }
            Self::Diagnostic => "a diagnostic or a control (no step, no store): never final",
            Self::Synthetic => "the synthetic door (KeyData, not from a run): never final",
        }
    }
}

/// THE RULE: `final` is true only for a full step that wrote its store with every check passed, on inputs whose own
/// provenance allows it (`inputs_allow`); false for every other outcome, whatever the inputs.
#[must_use]
pub fn decide(outcome: Outcome, inputs_allow: bool) -> bool {
    matches!(
        outcome,
        Outcome::Step {
            store_written: true,
            checks_passed: true
        }
    ) && inputs_allow
}

/// Seals `report` (a JSON object) with the rule: `provenance.final` = [`decide`]`(outcome, inputs_allow)`, with
/// `inputs_allow` read from `provenance.inputs_allow_final` (absent: false); `provenance.outcome` =
/// [`Outcome::describe`]. A report without a `provenance` gets one. Every other field of the provenance is kept.
///
/// # Errors
///
/// When `report` is not a JSON object, or its `provenance` is present and not an object.
pub fn seal(report: &mut Value, outcome: Outcome) -> Result<(), String> {
    let o = report
        .as_object_mut()
        .ok_or("seal: a report is a JSON object (refused)")?;
    let p = o.entry("provenance").or_insert_with(|| json!({}));
    let p = p
        .as_object_mut()
        .ok_or("seal: the report's provenance is not an object (refused)")?;
    let inputs_allow = p.get("inputs_allow_final") == Some(&Value::Bool(true));
    p.insert("final".into(), json!(decide(outcome, inputs_allow)));
    p.insert("outcome".into(), json!(outcome.describe()));
    Ok(())
}
