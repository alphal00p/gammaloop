//! Helper VH's C7 (every exponent in a marked record an integer literal; no
//! exp, sqrt or log): the written statement's settings exceptions
//! (results/consolidation/format-c5-c15/c7-normalisation.md sections 7-8,
//! U7-PLAN item 33) are refused with `GAMMALOOP_UNCONTRACTED_NUMERATOR` on,
//! and a Δ that would carry a non-local or non-literal form into a record's
//! `insertion` line is the error `insertion_nonlocal`.
//!
//! * E2: `GAMMALOOP_IR_QUOTIENT` other than `rstar` (`massive`, `off`,
//!   `check`, `auto`) is refused at the switch's initialisation (the beta's
//!   start-up check); `rstar`, unset, and the switch off are accepted.
//! * E1: `uv.vakint.normalization` other than `MSbar` is an error of every
//!   record (`vakint_normalization`); MSbar is unchanged.
//! * E3: a vakint evaluation method other than `rustred` and `forcer` is an
//!   error of every record (`vakint_evaluation_methods`); the beta's two
//!   orders are unchanged.
//! * `insertion_nonlocal`: a Δ about to be written as an insertion with a
//!   log, μᵣ² / log_mu_sq, EulerGamma, exp, sqrt or a non-integer /
//!   non-literal power is an error of its record (it fails the diagram); a
//!   mass symbol is the error `insertion_mass_symbol`, and a non-local zero
//!   by momentum conservation is removed first (L3 016's production Δ with
//!   M_aux² = 2).
//! * `additional_normalization` other than "1" is an error of every record.
//!
//! (There are no designed declines and no check mode: tag
//! `pre-removal/designed-declines`.)

use eyre::{Result, ensure, eyre};
use std::{cell::RefCell, collections::BTreeMap, rc::Rc};

use linnet::half_edge::subgraph::SuBitGraph;
use symbolica::{
    atom::{Atom, AtomCore, Symbol},
    function, symbol,
};
use vakint::{Vakint, p_integral::factorized::FactorizedEdge};

use crate::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    graph::Graph,
    initialisation::test_initialise,
    utils::GS,
    uv::{UVgenerationSettings, approx::streamed::with_production_piece_limit},
};

use super::{
    REFERENCE_MASS_SQUARED, RStarPlan,
    boundary::{BoundaryMode, with_boundary_mode},
    plan::uv_child_edge_ids,
    recursive_tests::{colour_factored, load, settings},
    uncontracted::{
        self, Captured, InsertionHook, Kind, Mode, Switch, with_capture, with_insertion_hook,
        with_strict, with_switch,
    },
    uncontracted_ledger::{self as ledger, DiagramLedger},
    uncontracted_ledger_tests::{L2_22, agree, disposition, field, lines_of},
    uncontracted_oracle_tests::{metric_root, parse},
};

/// Root records only: the first record a diagram builds is a root one.
const ROOT: [Kind; 1] = [Kind::Root];

/// One closed-root R* evaluation of `dot` under `switch` and the UV settings
/// `uv`, inside a diagram ledger: its value, every attempt and the ledger
/// lines.
struct Run {
    value: Result<Atom>,
    captured: Vec<Captured>,
    lines: Vec<String>,
}

fn run(dot: &str, uv: &UVgenerationSettings, switch: Switch) -> Result<Run> {
    let loaded = colour_factored(&load(dot)?)?;
    let graph = loaded.to_gamma_loop_graph(None, true)?;
    let model = loaded.model();
    let plan = RStarPlan::with_automatic_edge(&graph, model, uv)?;
    let closed_root = metric_root(&graph);
    let callback = |tensor: &Atom| -> Result<Atom> {
        Ok(tensor.replace_multiple(&closed_root.external_routing) * &closed_root.factor)
    };
    let vakint = Vakint::new()?;
    let _ = (ledger::take_lines(), ledger::take_timing_lines());
    let _ = uncontracted::take_summaries();
    let (value, captured) = with_switch(switch, || {
        with_boundary_mode(BoundaryMode::On, false, || {
            with_capture(|| {
                let opened = DiagramLedger::open(&graph.name, "000099");
                let value = plan.projected_counterterm_closing_root_scalar(
                    &graph,
                    model,
                    &vakint,
                    uv,
                    &callback,
                    &closed_root,
                );
                match opened {
                    None => value,
                    Some(opened) => {
                        let closed = opened.close(value.is_ok());
                        match (value, closed) {
                            (Ok(value), Ok(_)) => Ok(value),
                            (Err(error), _) | (Ok(_), Err(error)) => Err(error),
                        }
                    }
                }
            })
        })
    });
    let _ = uncontracted::take_summaries();
    Ok(Run {
        value,
        captured,
        lines: ledger::take_lines(),
    })
}

/// `run` failed its diagram with the error `code` of a root record: the
/// error text, the root kind's ledger line and the diagram's summary.
fn fails_with(run: &Run, code: &str, what: &str) -> Result<()> {
    let error = match &run.value {
        Ok(value) => {
            return Err(eyre!(
                "{what}: the diagram passed ({value}); outcomes {:?}",
                run.captured
                    .iter()
                    .map(|a| (a.kind.as_str(), a.id, a.outcome.clone()))
                    .collect::<Vec<_>>()
            ));
        }
        Err(error) => format!("{error:#}"),
    };
    ensure!(
        error.contains(&format!("outcome=error:{code}")),
        "{what}: not the error {code}: {error}"
    );
    ensure!(
        run.captured
            .iter()
            .any(|a| a.kind == Kind::Root && a.outcome == format!("error:{code}")),
        "{what}: no root attempt with outcome error:{code}"
    );
    let root = disposition(&run.lines, Kind::Root)?;
    ensure!(
        field(root, "outcome") == Some("error")
            && field(root, "error").is_some_and(|e| e.starts_with(&format!("{code}:"))),
        "{what}: {root}"
    );
    let summaries = lines_of(&run.lines, "UNCONTRACTED_SUMMARY ");
    ensure!(
        summaries.len() == 1 && field(summaries[0], "outcome") == Some("error"),
        "{what}: {summaries:#?}"
    );
    Ok(())
}

/// Tests that set the switch's environment: only in a process of their own.
fn own_process() -> Result<()> {
    ensure!(
        std::env::var_os("NEXTEST").is_some(),
        "this test sets process environment variables: run it under cargo nextest (one process per test)"
    );
    Ok(())
}

/// The switch's initialisation in this process with `switch` and
/// `GAMMALOOP_IR_QUOTIENT=quotient` (`None`: unset).
fn initialise_with_quotient(switch: &str, quotient: Option<&str>) -> Result<Result<()>> {
    own_process()?;
    unsafe {
        std::env::set_var(uncontracted::VARIABLE, switch);
        match quotient {
            Some(value) => std::env::set_var("GAMMALOOP_IR_QUOTIENT", value),
            None => std::env::remove_var("GAMMALOOP_IR_QUOTIENT"),
        }
    }
    Ok(super::validate_uncontracted())
}

/// E2: refused with the switch on, naming the variable and its value.
fn quotient_is_refused(switch: &str, quotient: &str) -> Result<()> {
    let error = initialise_with_quotient(switch, Some(quotient))?
        .err()
        .ok_or_else(|| eyre!("{switch} initialised with GAMMALOOP_IR_QUOTIENT={quotient}"))?;
    let text = format!("{error}");
    ensure!(
        text.contains(&format!("GAMMALOOP_IR_QUOTIENT={quotient} is refused")),
        "not the quotient refusal: {text}"
    );
    // the switch is not read either (the first use panics, as for any
    // refused value)
    let read = std::panic::catch_unwind(uncontracted::switch);
    ensure!(read.is_err(), "the switch was read: {read:?}");
    Ok(())
}

#[test]
fn e2_ir_quotient_massive_is_refused_in_on() -> Result<()> {
    quotient_is_refused("on:root,child", "massive")
}

#[test]
fn e2_ir_quotient_off_is_refused() -> Result<()> {
    quotient_is_refused("on:root,child", "off")
}

#[test]
fn e2_ir_quotient_check_is_refused() -> Result<()> {
    quotient_is_refused("on:root", "check")
}

/// `auto` is massive for every quotient of at most four loops.
#[test]
fn e2_ir_quotient_auto_is_refused() -> Result<()> {
    quotient_is_refused("on:root,child", "auto")
}

/// Controls (pass before and after): the production route, unset or
/// explicit, and the switch off with any route.
#[test]
fn e2_ir_quotient_rstar_is_accepted() -> Result<()> {
    initialise_with_quotient("on:root,child", Some("rstar"))?
}

#[test]
fn e2_ir_quotient_unset_is_accepted() -> Result<()> {
    initialise_with_quotient("on:root,child", None)?
}

#[test]
fn e2_ir_quotient_massive_with_the_switch_off_is_accepted() -> Result<()> {
    initialise_with_quotient("off", Some("massive"))?
}

/// E1: every normalisation but MSbar is an error of every record; MSbar
/// (the beta's) is the control, whose on agrees with off.
#[test]
fn e1_a_normalisation_other_than_msbar_is_an_error() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let msbar = settings();
        let off = run(L2_22, &msbar, Switch::OFF)?.value?;
        for (mode, switch) in [
            ("on", Switch::new(Mode::On, &ROOT)),
        ] {
            let control = run(L2_22, &msbar, switch)?;
            ensure!(
                agree(control.value.as_ref().map_err(|e| eyre!("{e:#}"))?, &off),
                "{mode}: MSbar differs from off"
            );
            for normalization in ["GScheme", "FMFTandMATAD"] {
                let mut uv = settings();
                uv.vakint.normalization = normalization.into();
                fails_with(
                    &run(L2_22, &uv, switch)?,
                    "vakint_normalization",
                    &format!("{mode} {normalization:?}"),
                )?;
            }
        }
        Ok(())
    })
}

/// `additional_normalization` other than "1" is an error of every record
/// (there are no designed declines): the diagram fails naming the record.
#[test]
fn additional_normalization_is_an_error() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let mut uv = settings();
        uv.vakint.additional_normalization = "-1".into();
        let failed = run(L2_22, &uv, Switch::new(Mode::On, &ROOT))?;
        fails_with(&failed, "additional_normalization", "on")
    })
}

/// E3: an evaluation method outside {rustred, forcer} is an error of every
/// record (here after the two, so vakint itself would never reach it: the
/// setting alone is refused), in check and in on; the beta's order (RustRed
/// first) is the control (Forcer first: the settings test of
/// `uncontracted_ledger_tests`).
#[test]
fn e3_an_evaluation_method_outside_rustred_and_forcer_is_an_error() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let off = run(L2_22, &settings(), Switch::OFF)?.value?;
        for (mode, switch) in [
            ("on", Switch::new(Mode::On, &ROOT)),
        ] {
            for order in [["rustred", "forcer"]] {
                let mut uv = settings();
                uv.vakint.evaluation_methods = order.iter().map(|m| m.to_string()).collect();
                let control = run(L2_22, &uv, switch)?;
                ensure!(
                    agree(control.value.as_ref().map_err(|e| eyre!("{e:#}"))?, &off),
                    "{mode} {order:?}: differs from off"
                );
            }
            for extra in ["matad", "fmft", "alphaloop"] {
                let mut uv = settings();
                uv.vakint.evaluation_methods =
                    vec!["rustred".into(), "forcer".into(), extra.into()];
                fails_with(
                    &run(L2_22, &uv, switch)?,
                    "vakint_evaluation_methods",
                    &format!("{mode} {extra}"),
                )?;
            }
        }
        Ok(())
    })
}

/// A hook that multiplies the Δ at every `ct:` node of every root record by
/// `form`, counting the nodes it changed.
fn times(form: Atom, count: Rc<RefCell<usize>>) -> InsertionHook {
    Rc::new(
        move |kind: Kind, _node: usize, delta: &mut Atom, _edges: &mut [FactorizedEdge]| {
            if kind == Kind::Root && !delta.is_zero() {
                *delta = (&*delta * &form).expand();
                *count.borrow_mut() += 1;
            }
        },
    )
}

/// The forms of the C7 statement's guard, one each: a log, μᵣ², vakint's
/// log_mu_sq and EulerGamma, sqrt, exp, a fractional and an ε power.
fn nonlocal_forms() -> Result<Vec<(&'static str, Atom)>> {
    let epsilon = Atom::var(GS.dim_epsilon);
    Ok(vec![
        ("log(2)", function!(Symbol::LOG, Atom::num(2))),
        (
            "log(-p^2/mu^2)-like",
            function!(Symbol::LOG, Atom::var(symbol!("u7ai_p2"))),
        ),
        ("mu_r^2", Atom::var(GS.mu_r_sq)),
        ("log_mu_sq", parse("vakint::log_mu_sq")?),
        ("EulerGamma", parse("vakint::EulerGamma")?),
        ("sqrt(3)", function!(Symbol::SQRT, Atom::num(3))),
        ("3^(1/2)", parse("3^(1/2)")?),
        ("exp(eps)", function!(Symbol::EXP, epsilon.clone())),
        ("2^eps", Atom::num(2).pow(epsilon)),
    ])
}

/// `insertion_nonlocal`: each form in a root record's Δ fails the diagram
/// as that error, in check and in on; the unchanged run is the control (no
/// such error, values as off).
#[test]
fn a_nonlocal_insertion_is_an_error() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let uv = settings();
        let off = run(L2_22, &uv, Switch::OFF)?.value?;
        for (mode, switch) in [
            ("on", Switch::new(Mode::On, &ROOT)),
        ] {
            let control = run(L2_22, &uv, switch)?;
            ensure!(
                agree(control.value.as_ref().map_err(|e| eyre!("{e:#}"))?, &off)
                    && !control
                        .captured
                        .iter()
                        .any(|a| a.outcome.contains("insertion_nonlocal")),
                "{mode}: the control"
            );
            for (name, form) in nonlocal_forms()? {
                let count = Rc::new(RefCell::new(0));
                let hooked =
                    with_insertion_hook(times(form, count.clone()), || run(L2_22, &uv, switch))?;
                ensure!(
                    *count.borrow() > 0,
                    "{mode} {name}: no root record has an insertion"
                );
                fails_with(&hooked, "insertion_nonlocal", &format!("{mode} {name}"))?;
            }
        }
        Ok(())
    })
}

/// Review of the C7 init refusals, F1: under `GAMMALOOP_IR_QUOTIENT=rstar`
/// a quotient the R* route declines falls back to the massive Z̃, so a Δ may
/// carry the massive quotient's m_uv_vacuum, also as a polynomial term
/// (`m_uv_vacuum^2`), which is no record mass, no log and an integer power:
/// it must be the error `insertion_nonlocal` too, in check and in on (before
/// the fix check failed on the disagreeing comparison and on took the
/// record). The log form stays caught.
#[test]
fn a_massive_quotient_m_uv_vacuum_in_an_insertion_is_an_error() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let uv = settings();
        let m_uv = Atom::var(GS.m_uv_vacuum);
        for (mode, switch) in [
            ("on", Switch::new(Mode::On, &ROOT)),
        ] {
            for (name, form) in [
                ("m_uv_vacuum^2", m_uv.clone().pow(Atom::num(2))),
                (
                    "1 + m_uv_vacuum^2",
                    Atom::num(1) + m_uv.clone().pow(Atom::num(2)),
                ),
                (
                    "log(m_uv_vacuum^2)",
                    function!(Symbol::LOG, m_uv.clone().pow(Atom::num(2))),
                ),
            ] {
                let count = Rc::new(RefCell::new(0));
                let hooked =
                    with_insertion_hook(times(form, count.clone()), || run(L2_22, &uv, switch))?;
                ensure!(
                    *count.borrow() > 0,
                    "{mode} {name}: no root record has an insertion"
                );
                fails_with(&hooked, "insertion_nonlocal", &format!("{mode} {name}"))?;
            }
        }
        Ok(())
    })
}

/// A mass symbol is the error `insertion_mass_symbol` (decided before the
/// new guard), log(M_aux²) included: never `insertion_nonlocal`.
#[test]
fn a_mass_log_in_an_insertion_is_the_mass_error() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let uv = settings();
        let form = function!(
            Symbol::LOG,
            Atom::var(symbol!("rstar_mass_squared"; Scalar))
        );
        let count = Rc::new(RefCell::new(0));
        let hooked = with_insertion_hook(times(form, count.clone()), || {
            run(L2_22, &uv, Switch::new(Mode::On, &ROOT))
        })?;
        ensure!(*count.borrow() > 0, "no root record has an insertion");
        ensure!(
            !hooked.captured.iter().any(|a| a.outcome.contains("insertion_nonlocal")),
            "a mass log read as insertion_nonlocal"
        );
        fails_with(&hooked, "insertion_mass_symbol", "log(M_aux^2)")
    })
}

const L3_16_DOT: &str = include_str!("testdata/u7a/l3-d016.dot");
const L3_016_DELTA: &str = include_str!("testdata/u7a/l3-016-delta.txt");

/// L3 016's production Δ of its child {4,5,6,7,8} carries `log(M_aux²)` and
/// `log(μᵣ²)` only times `Q(1) - Q(2) - Q(3)`, a zero by momentum
/// conservation at the root remainder's `ct:` node. With M_aux² = 2 no mass
/// symbol is left, so the mass step does not run: the new guard must apply
/// the conservation step itself and write the record (taken), not fail it
/// with `insertion_nonlocal`.
#[test]
fn a_nonlocal_zero_by_conservation_is_removed_not_refused() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let diagram = colour_factored(&load(L3_16_DOT)?)?;
        let uv = settings();
        let vakint = Vakint::new()?;
        let graph: Graph = diagram.to_gamma_loop_graph(None, true)?;
        let model = diagram.model();
        let plan = RStarPlan::with_automatic_edge(&graph, model, &uv)?;
        let reference_mass = Atom::var(*REFERENCE_MASS_SQUARED).sqrt();
        let mut children: BTreeMap<SuBitGraph, Atom> =
            plan.evaluate_uv_children(&graph, model, &reference_mass, &vakint, &uv)?;
        let support = children
            .keys()
            .find(|support| uv_child_edge_ids(&graph, support) == [4, 5, 6, 7, 8])
            .cloned()
            .ok_or_else(|| eyre!("L3 016 has no child {{4,5,6,7,8}}"))?;
        let auxiliary = symbol!("rstar_mass_squared"; Scalar);
        let delta = parse(L3_016_DELTA.trim())?
            .replace(auxiliary)
            .with(Atom::num(2))
            .expand();
        ensure!(!delta.contains_symbol(auxiliary));
        ensure!(delta.contains_symbol(GS.mu_r_sq), "the Δ lost its log(μᵣ²)");
        children.insert(support, delta);
        let closed_root = metric_root(&graph);
        let callback = |tensor: &Atom| -> Result<Atom> {
            Ok(tensor.replace_multiple(&closed_root.external_routing) * &closed_root.factor)
        };
        let (value, captured) = with_switch(Switch::new(Mode::On, &ROOT), || {
            with_strict(true, || {
                with_boundary_mode(BoundaryMode::On, false, || {
                    with_capture(|| {
                        plan.projected_counterterm_closing_root_scalar_with_children(
                            &graph,
                            model,
                            &vakint,
                            &uv,
                            &callback,
                            &closed_root,
                            children,
                        )
                    })
                })
            })
        });
        let _ = ledger::take_lines();
        let outcomes = captured
            .iter()
            .map(|a| (a.id, a.outcome.clone(), a.conserved))
            .collect::<Vec<_>>();
        ensure!(value.is_ok(), "{:#}: {outcomes:?}", value.unwrap_err());
        ensure!(
            captured
                .iter()
                .any(|a| a.conserved > 0 && a.outcome == "uncontracted")
                && !captured
                    .iter()
                    .any(|a| a.outcome.contains("insertion_nonlocal")),
            "{outcomes:?}"
        );
        Ok(())
    })
}
