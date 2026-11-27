//! The coordinator's pre-review of the U7a delta at 86de2ec899
//! (`PREREVIEW-U7a-delta.md`): reproducers that use only the interfaces of
//! 86de2ec899 and two test hooks (a K3 value changed above its valid order,
//! a panic in the IR hard child route's outer step), so that each FAILS on
//! 86de2ec899 (with the hooks) and passes with the fixes:
//!
//! * finding 3: under `GAMMALOOP_IR_HARD_CHILD_GUARD=1` a panic caught
//!   after the K3 records is an error (it was `declined:ir_hard_route:panic`);
//! * finding 4: a route decline after the new K3 values were taken is an
//!   error (it fell back as `declined:ir_hard_route:<head>`);
//! * finding 2 (the ledger's half): a reused record without matching
//!   evidence asks for a recompute, never `outcome=unchecked`.
//!
//! (The check mode, its exceptions and the designed declines are removed,
//! tag `pre-removal/designed-declines`.)

use eyre::{Result, ensure, eyre};

use crate::{initialisation::test_initialise, uv::approx::streamed::with_production_piece_limit};

use super::{
    ir_dirac,
    uncontracted::{Kind, Mode, Switch, with_switch},
    uncontracted_ledger::{
        self as ledger, DiagramLedger, Resumed, Section, SectionEnd,
    },
    uncontracted_ledger_tests::{
        L3_36, disposition, field, lines_of, run,
    },
};

const ALL_KINDS: [Kind; 3] = [Kind::Root, Kind::Child, Kind::IrHard];
const ROOT_CHILD: [Kind; 2] = [Kind::Root, Kind::Child];

/// One section with `records` K3 records evaluated (`taken`) and closed by
/// `end`, in a diagram ledger: the ir-hard line and whether the diagram's
/// close passed.
fn section(end: SectionEnd, records: usize) -> Result<(String, bool)> {
    with_switch(
        Switch::new(Mode::On, &ALL_KINDS),
        || -> Result<(String, bool)> {
            let _ = ledger::take_lines();
            let diagram = DiagramLedger::open("prereview_section", "000003")
                .ok_or_else(|| eyre!("no ledger"))?;
            let section = Section::open().ok_or_else(|| eyre!("no section"))?;
            for _ in 0..records {
                ledger::expect(Kind::IrHard);
                ledger::record_value(Kind::IrHard);
            }
            let _ = section.close(end);
            let closed = diagram.close(true);
            let lines = ledger::take_lines();
            Ok((
                disposition(&lines, Kind::IrHard)?.to_owned(),
                closed.is_ok(),
            ))
        },
    )
}

/// Finding 4 at the ledger: in mode on, a route decline after the K3 values
/// were taken is the error `ir_hard_route:<head>` and fails the diagram (at
/// 86de2ec899: `declined:ir_hard_route:<head>`, outcome ok).
#[test]
fn a_route_decline_after_taken_values_fails_mode_on() -> Result<()> {
    test_initialise()?;
    for reason in ["moments:not_a_polynomial", "dirac_shape", "depth:3"] {
        let head = reason.split(':').next().unwrap_or_default();
        let (line, closed) = section(SectionEnd::RouteDeclined(reason.into()), 2)?;
        ensure!(
            field(&line, "error") == Some(format!("ir_hard_route:{head}:2").as_str())
                && field(&line, "outcome") == Some("error")
                && !closed,
            "on {reason}: {line} (close ok: {closed})"
        );
    }
    Ok(())
}

/// The ir-hard disposition line of a run and its error text.
fn failed_ir_hard(run: &super::uncontracted_ledger_tests::Run) -> (String, String) {
    let error = match &run.value {
        Ok(_) => String::new(),
        Err(error) => format!("{error:#}"),
    };
    let line = disposition(&run.lines, Kind::IrHard)
        .map(str::to_owned)
        .unwrap_or_else(|error| format!("{error:#}"));
    (line, error)
}

/// Finding 3 at the full hook (L3 36, the IR hard child route,
/// `GAMMALOOP_IR_HARD_CHILD_GUARD=1`): a panic in the route's outer step,
/// after every K3 record of the correction ran, fails the diagram. At
/// 86de2ec899 the guard declined the correction to the closed path and the
/// diagram passed (`declined=ir_hard_route:panic`).
#[test]
fn a_panic_after_the_k3_records_fails_the_diagram() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        for mode in [Mode::On] {
            let run = ir_dirac::with_child_guard(true, || {
                ledger::with_outer_panic(|| {
                    run(L3_36, Switch::new(mode, &ALL_KINDS), None, Some("000036"))
                })
            })?;
            let (line, error) = failed_ir_hard(&run);
            ensure!(
                run.value.is_err()
                    && error.contains("GAMMALOOP_IR_HARD_CHILD_GUARD caught panic")
                    && field(&line, "error").is_some_and(|e| e.contains("ir_hard_guard:panic"))
                    && field(&line, "outcome") == Some("error"),
                "{}: the caught panic did not fail the diagram: {line}\n{error}",
                mode.as_str()
            );
        }
        Ok(())
    })
}

/// Finding 4 at the full hook (L3 36, mode on), in THE LINEAR FORM (lane
/// irlin): no step of the IR route reads a K3 value any more (the soft side's
/// coefficients C_j are computed from the structures before the blocks are
/// lowered; the record's value Σ C_j S_j only enters the sum). So every K3
/// value changed ABOVE its valid order (`with_k3_mutation`, a term the old
/// moment split refused: `ir_hard_route:moments`) changes nothing the poles
/// see: the mutated run passes with the clean run's value and its K3 records
/// taken. (Before the linear form the route declined after taking the values
/// and the diagram failed.)
#[test]
fn mode_on_fails_when_the_route_refuses_the_k3_values() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let on = Switch::new(Mode::On, &ALL_KINDS);
        let clean = run(L3_36, on, None, Some("000036"))?;
        let clean_value = clean.value?;
        let line = disposition(&clean.lines, Kind::IrHard)?;
        ensure!(
            field(line, "outcome") == Some("ok") && field(line, "error") == Some("none"),
            "the unchanged on run: {line}"
        );
        let mutated = ledger::with_k3_mutation(|| run(L3_36, on, None, Some("000036")))?;
        let line = disposition(&mutated.lines, Kind::IrHard)?.to_owned();
        let mutated_value = mutated.value?;
        ensure!(
            field(&line, "outcome") == Some("ok") && field(&line, "error") == Some("none"),
            "the mutated on run: {line}"
        );
        ensure!(
            symbolica::atom::AtomCore::expand(&(&clean_value - &mutated_value)).is_zero(),
            "a change above the valid order reached the value: {clean_value} vs {mutated_value}"
        );
        Ok(())
    })
}

/// Finding 2 (the ledger's half): a reused record without matching
/// evidence prints one `UNCONTRACTED_RESUME ... outcome=recompute` line and
/// no disposition line (the beta recomputes the diagram, which prints its
/// own). At 86de2ec899 it printed `outcome=unchecked` lines, and the run
/// exited 0 with nothing compared.
#[test]
fn a_reused_record_without_evidence_is_recomputed() -> Result<()> {
    test_initialise()?;
    with_switch(Switch::new(Mode::On, &ROOT_CHILD), || -> Result<()> {
        let _ = ledger::take_lines();
        ensure!(ledger::resumed("g", "000022", None) == Resumed::Unchecked("no_evidence".into()));
        let lines = ledger::take_lines();
        ensure!(
            lines.len() == 1
                && lines[0].starts_with("UNCONTRACTED_RESUME ")
                && field(&lines[0], "outcome") == Some("recompute")
                && field(&lines[0], "reason") == Some("no_evidence")
                && lines_of(&lines, "UNCONTRACTED_DISPOSITION ").is_empty(),
            "{lines:#?}"
        );
        Ok(())
    })
}
