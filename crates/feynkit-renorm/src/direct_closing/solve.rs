//! Step 11 of the order-`l` step: the restoring solve with a TYPED result
//! ([`crate::order_loop::restoring_solve_typed`], whose string mapping [`crate::order_loop::restoring_solve`] keeps for
//! the tagged step), its outcome matched BEFORE any string conversion. Every `StError` and `ExistenceOutcome` variant
//! has its own arm and none is a wildcard, so that a variant added later fails to compile here. The failing condition's
//! NAME (`NoSolution::failing`, a string by the type) chooses the refusal: `N4` gives `NoSolutionUnderN4`, `N1`-`N3`
//! `N1N3Obstruction`; a text is never parsed to choose a name. The refusal names the stage, the measured component's
//! classes and the FAILING PART, read from its type (`NoSolution::failing_part`): the gauge factor(s) and leg class of
//! the N2/N3 part, or of the parts that fail only together. A condition without parts (N1, N4) is `FailingPart::Whole`,
//! and a part may name no leg class: the refusal then names the stage and the component without one, and never demands
//! one. With the fallback ON (step 11 calls the solve with `None`), a relaxed solve that does not reconstruct or verify
//! fails closed as `StError::Matching` or `StError::Verification`, WITHOUT a failing part: those refusals name the
//! step's stage (the restoring solve) and the component as the solve names it. The graded outcome of `ng-restoring` is
//! recorded by its graded report and its uniqueness; its refusals stay as named below.
//!
//! The existence outcome (`rs.outcome`, not `rs.existence`) is returned as a record on success AND refusal, so that
//! the step persists it either way.

use serde_json::{Value, json};

use super::{DirectClosingError as E, Res};
use crate::st_solve::{ConditionPart, ExistenceOutcome, ExistenceTest, FailingPart, NoSolution, RestoringResult, StError};

/// The record of one existence test (its conditions, ranks, failed directions with their classes and the measured
/// component's text).
pub(crate) fn test_record(t: &ExistenceTest) -> Value {
    json!({
        "conditions": t.conditions,
        "rank": t.rank,
        "rank_with_x": t.rank_with_x,
        "exists": t.exists(),
        "failed": t.failed().iter().map(|c| json!({"direction": c.direction, "classes": c.classes,
            "x_nonzero_in": c.x_nonzero_in})).collect::<Vec<_>>(),
        "component": t.component_text(),
    })
}

/// The failing part as a record: its kind, each part's factors, leg class (empty when the part names none) and
/// description, and the factors named (each once).
pub(crate) fn part_record(p: &FailingPart) -> Value {
    let (kind, parts): (&str, &[ConditionPart]) = match p {
        FailingPart::Whole => ("whole", &[]),
        FailingPart::One(c) => ("one", std::slice::from_ref(c)),
        FailingPart::Jointly(cs) => ("jointly", cs),
    };
    json!({
        "kind": kind,
        "parts": parts.iter().map(|c| json!({"factors": c.factors, "leg_class": c.leg_class,
            "description": c.description})).collect::<Vec<_>>(),
        "factors": p.factors(),
    })
}

/// The failing part in words, from its type: the whole condition (no parts), or each part's factors and leg class
/// ("no leg class named" where the part names none).
fn part_words(failing: &str, p: &FailingPart) -> String {
    let one = |c: &ConditionPart| {
        let factors = if c.factors.is_empty() { "no gauge factor named".to_owned() } else { c.factors.join(" ") };
        let legs = if c.leg_class.is_empty() { "no leg class named".to_owned() } else { c.leg_class.join(" ") };
        format!("[{factors}; {legs}]")
    };
    match p {
        FailingPart::Whole => format!("the failing part: the whole condition ({failing} has no parts)"),
        FailingPart::One(c) => format!("the failing part (factors; leg class): one part {}", one(c)),
        FailingPart::Jointly(cs) => format!(
            "the failing part (factors; leg class): only jointly, the parts {}",
            cs.iter().map(one).collect::<Vec<_>>().join(", ")
        ),
    }
}

/// The refusal of a stated normalisation without a solution, chosen by the failing condition's name.
fn no_solution(l: u32, ns: &NoSolution, relaxed: Option<&Value>) -> E {
    let classes: Vec<&Vec<Vec<String>>> = ns.test.failed().iter().map(|c| &c.classes).collect();
    let detail = format!(
        "order {l}, the restoring solve: {ns} (stage {}; {}; ranks {} and {} with X; the measured component's classes {classes:?}{}) (refused: the relaxed solution is never written)",
        ns.failing,
        part_words(&ns.failing, &ns.failing_part),
        ns.test.rank,
        ns.test.rank_with_x,
        relaxed.map_or(String::new(), |v| format!("; the relaxed solution's coefficients on the dropped equations: {v}"))
    );
    match ns.failing.as_str() {
        "N4" => E::NoSolutionUnderN4(detail),
        "N1" | "N2" | "N3" => E::N1N3Obstruction(detail),
        other => E::ExistenceUntyped(format!(
            "{detail}; the failing condition {other:?} is none of N1-N4, so no stage names it (component not measured by a named stage)"
        )),
    }
}

/// Why a verification or matching refusal carries no failing part, and that none is required.
const NO_PART: &str = "component not measured: no failing part is attached on this path (with the fallback on, a relaxed solve that does not reconstruct or verify fails closed here, without a second solve; an operator re-runs by hand with standard_normalisation(model, Mode::Full, false)) and none is required";

/// Step 11's outcome: the solve's TYPED result of order `l` matched by variant. Returns the existence record (always)
/// and the solution (only an existence under the stated conditions with a unique solution).
///
/// # Errors (in the second component)
///
/// `NotUnique`; `NoSolutionUnderN4`, `N1N3Obstruction` (`OnlyRelaxed` on `Ok`, `NoSolution` on `Err`, by
/// `failing`); `ExistenceUntyped` (another failing name; a relaxation without `OnlyRelaxed`); `Anomaly`;
/// `VerificationFails`; `SolveMatching`.
pub(crate) fn solve_outcome(l: u32, solved: Result<RestoringResult, StError>) -> (Value, Res<RestoringResult>) {
    match solved {
        Ok(rs) => match &rs.outcome {
            ExistenceOutcome::Exists(t) => {
                let record = json!({"outcome": "exists", "test": test_record(t), "unique": rs.unique(),
                    "allowed": rs.allowed, "rank_allowed": rs.rank_allowed, "relaxed": rs.relaxed});
                if !rs.relaxed.is_empty() {
                    let e = E::ExistenceUntyped(format!(
                        "order {l}, the restoring solve: the conditions {:?} were relaxed but the outcome is an existence under the stated conditions (refused)",
                        rs.relaxed
                    ));
                    return (record, Err(e));
                }
                if !rs.unique() {
                    let e = E::NotUnique(format!(
                        "order {l}, the restoring solve: a solution exists and is not unique ({} allowed directions, rank {} on them; refused)",
                        rs.allowed, rs.rank_allowed
                    ));
                    return (record, Err(e));
                }
                (record, Ok(rs))
            }
            ExistenceOutcome::OnlyRelaxed {
                stated,
                relaxed,
                values: _,
                values_text,
            } => {
                let values = json!(values_text);
                let record = json!({"outcome": "only_relaxed", "failing": stated.failing,
                    "failing_part": part_record(&stated.failing_part),
                    "stated": test_record(&stated.test), "relaxed": test_record(relaxed), "values": values});
                (record, Err(no_solution(l, stated, Some(&values))))
            }
            // the graded route of a symbolic model: existence is decided per power of N_g by the graded route's own
            // certificates (`RestoringResult::graded`), recorded as its `to_json`; uniqueness is every power's, a
            // relaxation is refused as on an existence; no graded report is refused (nothing to read)
            ExistenceOutcome::Graded => {
                let Some(g) = &rs.graded else {
                    let e = E::ExistenceUntyped(format!(
                        "order {l}, the restoring solve: a graded outcome without its graded report (refused)"
                    ));
                    return (json!({"outcome": "graded"}), Err(e));
                };
                let unique = g.powers.iter().all(|p| p.unique);
                let record =
                    json!({"outcome": "graded", "graded": g.to_json(), "unique": unique, "relaxed": rs.relaxed});
                if !rs.relaxed.is_empty() {
                    let e = E::ExistenceUntyped(format!(
                        "order {l}, the restoring solve: the conditions {:?} were relaxed on the graded route (refused)",
                        rs.relaxed
                    ));
                    return (record, Err(e));
                }
                if !unique {
                    let powers: Vec<u32> = g.powers.iter().filter(|p| !p.unique).map(|p| p.power).collect();
                    let e = E::NotUnique(format!(
                        "order {l}, the restoring solve: the graded solution is not unique at the powers of N_g {powers:?} (refused)"
                    ));
                    return (record, Err(e));
                }
                (record, Ok(rs))
            }
        },
        Err(StError::NoSolution(ns)) => {
            let record = json!({"outcome": "no_solution", "failing": ns.failing,
                "failing_part": part_record(&ns.failing_part), "stated": test_record(&ns.test)});
            (record, Err(no_solution(l, &ns, None)))
        }
        Err(e @ StError::Anomaly(_)) => {
            let record = json!({"outcome": "anomaly", "text": e.to_string()});
            (record, Err(E::Anomaly(format!("order {l}, the restoring solve: {e} (refused)"))))
        }
        Err(StError::Verification(classes)) => {
            let record = json!({"outcome": "verification_fails", "classes": classes, "failing_part": null,
                "note": NO_PART});
            (
                record,
                Err(E::VerificationFails(format!(
                    "order {l}, the restoring solve (step 11), its verification: b DeltaS + X != 0 on independent samples in the classes {classes:?}; {NO_PART} (refused)"
                ))),
            )
        }
        Err(e @ StError::Matching(_)) => {
            let record = json!({"outcome": "matching", "text": e.to_string(), "failing_part": null, "note": NO_PART});
            (
                record,
                Err(E::SolveMatching(format!(
                    "order {l}, the restoring solve (step 11), its matching or reconstruction layer: {e}; {NO_PART} (refused)"
                ))),
            )
        }
        // the refusals of the graded route (a symbolic model only; the N_g line's variants): the direct closing's
        // symbolic arm is owed, refused by its existing name, the solve's refusal in the text
        Err(
            e @ (StError::UnrestrictedAnomaly(_)
            | StError::NonHermitianRestoring(_)
            | StError::NormalisationObstruction(_)
            | StError::N4Obstruction(_)
            | StError::RestoringNotUnique(_)
            | StError::RestoringUndecided(_)
            | StError::RestoringReconstruction(_)
            | StError::RestoringVerification(_)
            | StError::MultiplicityInOperator(_)
            | StError::BreakingOutOfSupport(_)
            | StError::NotStrict(_)
            | StError::FlavourStructureMissing(_)),
        ) => {
            let record = json!({"outcome": "graded", "text": e.to_string()});
            (
                record,
                Err(super::symbolic_owed(
                    E::SymbolicSamplingCheckOwed,
                    &format!("order {l}, the restoring solve (step 11) on the graded route ({e})"),
                )),
            )
        }
    }
}
