//! lane-taylor: THE IR CLOSURE TEST (review 16, "Taylor and mass
//! rearrangement": the committed top-versus-old fixture test skips the
//! fixed-mass IR inputs). One real R* evaluation of a skeleton entry whose IR
//! correction carries a MOVING MARKER (a hole's line weight `ep(q, 1)`, ν = n + ε)
//! and a QUOTIENT POLE, run twice through the production route:
//!
//! * old: every K3 (IR hard) record keeps every grade at the fixed mass
//!   (taylor_record `Mode::Compensated`, all orders for a fixed-mass record),
//!   the soft side keeps every outer order `b` with the compensation factor
//!   `Σ_k (-1)^k binom(a − (H+m)ε, k)`;
//! * new: the K3 records keep the top grade (main), the soft side keeps only
//!   the top outer order `b = ω` with factor 1 (D2).
//!
//! Checked, per K3 term (one complete hard record times its soft quotient)
//! and per forest before the forests are summed: the massless class (no
//! integer power of the auxiliary mass, DESIGN §0) of the old value is the new
//! value; every structure of mass power a = 0 has only its top outer order
//! (b = ω), so D2's top outer order loses nothing; a structure of power a ≥ 1
//! only b = ω − 2a. Entries: `Q_skeleton_L3_50` (gluon root, a one-loop ghost
//! hole: the moving marker, m = 1, with the quotient's 1/ε; the smallest gated
//! entry whose g49 census shows `ir_mass_weight`; the hole filled with a fixed
//! synthetic one-loop row, the statement is linear in the row), and the plain
//! graphs B_self_energy_L2_17 and L3 36 (one of whose K3 records has lower
//! grades under the old mode). Known scope: in these entries (and, by the
//! census, on every marked block of g35–g49) the lower grades leave no
//! structure of power a ≥ 1, so the compensation factor beyond k = 0 meets no
//! non-zero value here; the test counts such structures and prints them.

use eyre::{Result, ensure};
use feynkit_graph::VertexId;
use symbolica::atom::{Atom, AtomCore};
use vakint::Vakint;

use crate::{feyngen::feynkit::FeynmanDiagramGammaLoopExt, initialisation::test_initialise, utils::GS, uv::approx::streamed::with_production_piece_limit};

use super::{
    HoleField, PropagatorInsertionEvaluator, SkeletonHole, TwoPointRow,
    recursive_tests::{colour_factored, load, settings},
    RStarPlan,
    taylor_record::{
        fixtures::massless_class,
        ir_closure::{self, Probe, Route},
    },
    uncontracted_ledger_tests::normalization,
    uncontracted_oracle_tests::auxiliary_mass,
};

const Q_L3_50: &str = include_str!("testdata/ir_closure/q-skeleton-L3-50.dot");
/// The hole vertex of `Q_skeleton_L3_50` (`v4`, `hole0`, a ghost hole of one loop).
const HOLE: VertexId = VertexId(4);
const DEPTH: usize = 3;

/// The ladder profile's route switches (lane-main ladder.env), set before
/// anything reads them (nextest runs each test in its own process).
fn ladder_profile() {
    for (key, value) in [
        ("GAMMALOOP_UNCONTRACTED_NUMERATOR", "on:root,child,ir-hard,quotient"),
        ("GAMMALOOP_IR_QUOTIENT", "rstar"),
        ("GAMMALOOP_IR_DIRAC_CLOSURE", "on"),
        ("GAMMALOOP_UV_CHILDREN", "rstar"),
        ("GAMMALOOP_UV_CHILD_CLOSURE", "dirac"),
        ("GAMMALOOP_UV_CHILD_EDGE_REMAINDER", "1"),
        ("GAMMALOOP_UV_CHILD_TRUNCATE", "1"),
        ("GAMMALOOP_UV_STREAM", "off"),
        ("GAMMALOOP_EDGE_CONTRACTION", "off"),
        ("GAMMALOOP_REMAINDER_BOUNDARY", "1"),
        ("GAMMALOOP_REMAINDER_BOUNDARY_STRICT", "1"),
        ("GAMMALOOP_CHILD_BOUNDARY", "closed"),
        ("GAMMALOOP_LINEARIZE_MOMENTA", "1"),
        ("VAKINT_P_FOLD", "coefficient"),
        ("VAKINT_P_DIRECT_STRICT", "1"),
        ("IDENSO_EDGE_OUTPUT", "flatten"),
    ] {
        // SAFETY: set at the start of the test's own process, before any
        // thread is started or any switch is read
        unsafe { std::env::set_var(key, value) };
    }
}

/// The plain graphs of the test (no hole): B_self_energy_L2_17 and L3 36,
/// whose IR hard parts have a Taylor degree with lower grades.
const PLAIN: [(&str, &str); 2] = [
    ("B_self_energy_L2_17", include_str!("testdata/u7c/l2-d017.dot")),
    ("L3_36", include_str!("testdata/u7a/l3-d036.dot")),
];

/// The projected counterterm of the skeleton entry under `route` and what the probe saw.
fn skeleton_counterterm(route: Route) -> Result<(Atom, Probe)> {
    let uv = settings();
    let vakint = Vakint::new()?;
    let skeleton = colour_factored(&load(Q_L3_50)?)?;
    let eps = Atom::var(GS.dim_epsilon);
    // a one-loop ghost row e_1 = 2 − 3ε (exact through the depth's ε²)
    let row = TwoPointRow::new(
        HoleField::Ghost,
        DEPTH,
        vec![vec![Atom::Zero], vec![Atom::num(2) - Atom::num(3) * &eps]],
    )?;
    let holes = [SkeletonHole { vertex: HOLE, row: &row }];
    let evaluator = PropagatorInsertionEvaluator::new(uv.clone());
    let (value, probe) = ir_closure::run(route, || {
        evaluator.skeleton_counterterm(&skeleton, &holes, &vakint, DEPTH, true, |graph, model, plan| {
            let closed = normalization(graph);
            let callback =
                |tensor: &Atom| -> Result<Atom> { Ok(tensor.replace_multiple(&closed.external_routing) * &closed.factor) };
            plan.projected_counterterm_closing_root_scalar(graph, model, &vakint, &uv, &callback, &closed)
        })
    });
    Ok((value?, probe))
}

/// The projected counterterm of a plain graph (the beta's closed metric root) under `route`.
fn plain_counterterm(dot: &str, route: Route) -> Result<(Atom, Probe)> {
    let uv = settings();
    let vakint = Vakint::new()?;
    let loaded = colour_factored(&load(dot)?)?;
    let graph = loaded.to_gamma_loop_graph(None, true)?;
    let model = loaded.model();
    let plan = RStarPlan::with_automatic_edge(&graph, model, &uv)?;
    let closed = normalization(&graph);
    let callback =
        |tensor: &Atom| -> Result<Atom> { Ok(tensor.replace_multiple(&closed.external_routing) * &closed.factor) };
    let (value, probe) = ir_closure::run(route, || {
        plan.projected_counterterm_closing_root_scalar(&graph, model, &vakint, &uv, &callback, &closed)
    });
    Ok((value?, probe))
}

fn same(a: &Atom, b: &Atom) -> bool {
    (a - b).expand().is_zero()
}

#[test]
fn ir_hard_record_times_its_soft_quotient_old_route_class_zero_is_the_top_route() -> Result<()> {
    ladder_profile();
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let mass = auxiliary_mass();
        let mut entries = vec![("Q_skeleton_L3_50", skeleton_counterterm(Route::Old)?, skeleton_counterterm(Route::New)?)];
        for (name, dot) in PLAIN {
            entries.push((name, plain_counterterm(dot, Route::Old)?, plain_counterterm(dot, Route::New)?));
        }
        let (mut marked_pole, mut lower) = (false, false);
        for (name, (old_total, old), (new_total, new)) in &entries {
            eprintln!(
                "IR_CLOSURE {name} old: {} K3 records under the old mode ({} with lower grades), {} K3 terms, {} soft orders; new: {} K3 terms, {} soft orders",
                old.old_records,
                old.old_records_with_lower_grades,
                old.hard.len(),
                old.soft.len(),
                new.hard.len(),
                new.soft.len()
            );
            for s in &old.soft {
                eprintln!(
                    "IR_CLOSURE {name} old soft corr={} forest={} a={} H={} m={} b={} d={} pole={:?}",
                    s.correction, s.forest, s.power, s.loops, s.weight, s.order, s.degree, s.pole
                );
            }
            let lower_structures = old.structures.iter().filter(|(a, _, _)| *a > 0).count();
            let lower_nonzero = old.structures.iter().filter(|(a, _, z)| *a > 0 && !z).count();
            eprintln!(
                "IR_CLOSURE {name} soft structures old {} (a >= 1: {lower_structures}, non-zero {lower_nonzero}), new {} (a >= 1: {})",
                old.structures.len(),
                new.structures.len(),
                new.structures.iter().filter(|(a, _, _)| *a > 0).count()
            );
            ensure!(new.structures.iter().all(|(a, _, _)| *a == 0), "{name}: the top route computed a structure below the top grade");
            ensure!(old.old_records > 0, "{name}: no K3 record was expanded under the old mode");
            ensure!(!old.hard.is_empty() && old.hard.len() == new.hard.len(), "{name}: K3 terms old {} new {}", old.hard.len(), new.hard.len());
            marked_pole |= new.soft.iter().any(|s| s.weight > 0 && s.power == 0 && s.pole.is_some_and(|p| p < 0));
            // the old route's lower grades really were there (an old expansion
            // differs from its top-grade one); in this set they leave no
            // structure of power a >= 1 after vakint's contraction (counted)
            lower |= old.old_records_with_lower_grades > 0;
            // per forest, before the forests are summed: the outer order of a
            // structure of mass power a is ω − 2a, nothing else
            for s in old.soft.iter().chain(&new.soft) {
                ensure!(
                    s.order as i64 == s.degree as i64 - 2 * s.power,
                    "{name} corr {} forest {}: a structure of mass power {} (H={}, m={}) has outer order {} at degree {}: {}",
                    s.correction, s.forest, s.power, s.loops, s.weight, s.order, s.degree, s.value
                );
            }
            // per forest: the a = 0 orders of the old route are exactly the new route's
            let top = |p: &Probe| {
                p.soft
                    .iter()
                    .filter(|s| s.power == 0)
                    .map(|s| (s.correction, s.forest, s.insertion.to_canonical_string(), s.loops + s.weight as usize, s.value.clone()))
                    .collect::<Vec<_>>()
            };
            let (old_top, new_top) = (top(old), top(new));
            ensure!(old_top.len() == new_top.len(), "{name}: a = 0 soft orders: old {} new {}", old_top.len(), new_top.len());
            for (a, b) in old_top.iter().zip(&new_top) {
                ensure!(a.0 == b.0 && a.1 == b.1 && a.2 == b.2 && a.3 == b.3, "{name}: a = 0 soft orders in a different order: {:?} vs {:?}", (a.0, a.1, a.3), (b.0, b.1, b.3));
                ensure!(same(&a.4, &b.4), "{name} corr {} forest {}: old {} new {}", a.0, a.1, a.4, b.4);
            }
            // per K3 term (one hard record times its soft quotient): the old
            // value's massless class is the new value
            for (a, b) in old.hard.iter().zip(&new.hard) {
                ensure!((a.correction, a.term, a.attempt) == (b.correction, b.term, b.attempt), "{name}: K3 terms in a different order");
                let class = massless_class(&a.value, &mass);
                ensure!(
                    same(&class, &b.value),
                    "{name} corr {} term {} attempt {}: old class 0 {} != new {}",
                    a.correction, a.term, a.attempt, class, b.value
                );
                eprintln!(
                    "IR_CLOSURE {name} corr {} term {}: old {} summands, class 0 = new ({})",
                    a.correction,
                    a.term,
                    match a.value.as_view() { symbolica::atom::AtomView::Add(x) => x.get_nargs(), _ => 1 },
                    if same(&a.value, &b.value) { "old = new" } else { "old has mass classes" }
                );
            }
            // and the entry's counterterm
            let class = massless_class(old_total, &mass);
            ensure!(same(&class, new_total), "{name}: the counterterm: old class 0 {class} != new {new_total}");
        }
        // the set carries what was asked for: a marked structure with a
        // quotient pole, and real lower grades of a K3 record
        ensure!(marked_pole, "no marked a = 0 soft order with a quotient pole");
        ensure!(lower, "no K3 record whose old expansion has lower grades");
        Ok(())
    })
}
