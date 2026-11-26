//! Terminal-sink unit tests (lane-sink SINK-DESIGN rev. 2 §7: U1–U10, T5 at
//! the GammaLoop level, and the isolation / cache negatives the S3a task
//! asks for). Requests are installed only inside `strict::in_strict_scope`;
//! `mark_validated_for_tests` stands for the start-up check of a process.
//!
//! Note: U4 installs a request on one thread and claims on another; the
//! process-wide `REQUESTS_ACTIVE` guard it tests makes a root claimed by an
//! unrelated test on another thread during those microseconds fail with R9.
//! Run this module with `--test-threads 1` (the lane's test command does).

use std::{collections::BTreeMap, sync::Arc};

use eyre::{Result, ensure, eyre};
use linnet::half_edge::involution::{EdgeIndex, HedgePair};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore},
    function,
    id::Replacement,
    symbol,
};
use vakint::{
    Vakint, VakintSettings,
    p_integral::MassiveClosure,
    stages::{LowerOptions, LowerStats, LoweredCapture, RemnantPolicy, RemnantReason},
    symbols::S,
};

use crate::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    graph::Graph,
    initialisation::test_initialise,
    utils::{GS, W_, load_generic_model},
    uv::{
        UVgenerationSettings, approx::streamed::with_production_piece_limit,
        counterterm_cache::CountertermCache,
    },
};

use super::{
    ClosedRootNormalization, RStarPlan, RootClosure,
    boundary::{BoundaryMode, with_boundary_mode},
    recursive_tests::{colour_factored, load},
    sink::{
        self, ArmKind, EnvSnapshot, IrOuterRoute, SinkRequest, TermKind, TermLabel,
        canonical_external, canonical_head, capture_roots, is_sink_refusal,
    },
    strict::in_strict_scope,
};

// ---------------------------------------------------------------- fixtures

fn parse(text: &str) -> Atom {
    vakint::vakint_parse!(text).expect("vakint atom")
}

fn request(label: &str, depth: i64) -> SinkRequest {
    SinkRequest {
        label: label.into(),
        depth,
        provenance: BTreeMap::new(),
        ir_outer_multi_loop: IrOuterRoute::Refused,
    }
}

/// The skeleton-mode environment of the strict ladder profile (DB context
/// 10 / `ladder-strict.env` after the forced switches).
fn strict_env() -> EnvSnapshot {
    EnvSnapshot(
        [
            ("GAMMALOOP_IR_HARD", "child"),
            ("GAMMALOOP_REMAINDER_BOUNDARY", "1"),
            ("GAMMALOOP_REMAINDER_BOUNDARY_STRICT", "1"),
            ("GAMMALOOP_UNCONTRACTED_NUMERATOR", "on:root,child,ir-hard"),
            ("GAMMALOOP_UV_STREAM", "off"),
            ("GAMMALOOP_EDGE_CONTRACTION", "off"),
            ("GAMMALOOP_IR_DIRAC_CLOSURE", "on"),
            ("GAMMALOOP_IR_QUOTIENT", "rstar"),
            ("GAMMALOOP_UV_CHILDREN", "rstar"),
            ("GAMMALOOP_CHILD_BOUNDARY", "closed"),
            ("GAMMALOOP_UV_CHILD_TRUNCATE", "0"),
            ("GAMMALOOP_IR_HARD_DEPTH_STRICT", "1"),
            ("VAKINT_P_FOLD", "coefficient"),
            ("VAKINT_P_DIRECT_STRICT", "1"),
        ]
        .into_iter()
        .map(|(k, v)| (k.to_owned(), v.to_owned()))
        .collect(),
    )
}

fn uv_settings() -> UVgenerationSettings {
    super::recursive_tests::settings()
}

/// vakint settings of an evaluation at depth `depth`.
fn vakint_settings(depth: i64) -> VakintSettings {
    let mut settings = uv_settings().vakint.true_settings();
    settings.number_of_terms_in_epsilon_expansion = depth;
    settings
}

fn epsilon() -> symbolica::atom::Symbol {
    parse(&vakint_settings(1).epsilon_symbol).get_symbol().unwrap()
}

/// The physical external rules of a two-point graph (as beta builds them).
fn external_rules(graph: &Graph) -> (EdgeIndex, Vec<Replacement>) {
    let external = graph
        .iter_edges()
        .filter_map(|(pair, edge, _)| match pair {
            HedgePair::Unpaired { flow, .. } => Some((edge, flow)),
            _ => None,
        })
        .collect::<Vec<_>>();
    let (p, p_flow) = external[0];
    let rules = external
        .iter()
        .map(|(edge, flow)| {
            let sign = if *edge == p || *flow != p_flow { 1 } else { -1 };
            Replacement::new(
                function!(GS.emr_mom, usize::from(*edge), W_.x___).to_pattern(),
                (Atom::num(sign) * function!(GS.emr_mom, usize::from(p), W_.x___)).to_pattern(),
            )
        })
        .collect();
    (p, rules)
}

/// A metric closed-root normalisation `factor · σ` (B's shape).
fn metric_normalization(graph: &Graph) -> ClosedRootNormalization {
    let (external, external_routing) = external_rules(graph);
    let q = function!(
        GS.emr_mom,
        usize::from(external),
        Minkowski {}.new_rep(GS.dim).to_symbolic([])
    );
    let q_squared = function!(SPENSO_TAG.dot, &q, &q);
    let factor = Atom::var(symbol!("sink_test_channel"))
        * graph.global_prefactor.num.replace_multiple(&external_routing)
        / (Atom::i() * q_squared)
        / (Atom::var(GS.dim) - 1);
    ClosedRootNormalization {
        external,
        external_routing,
        factor,
    }
}

struct Root {
    graph: Graph,
    model: crate::model::Model,
    plan: RStarPlan,
    closed: ClosedRootNormalization,
}

/// A colour-factored background two-point graph of the test data.
fn background(dot: &str) -> Result<Root> {
    let diagram = colour_factored(&load(dot)?)?;
    let graph = diagram.to_gamma_loop_graph(None, true)?;
    let model = diagram.model().clone();
    let plan = RStarPlan::with_automatic_edge(&graph, &model, &uv_settings())?;
    let closed = metric_normalization(&graph);
    Ok(Root {
        graph,
        model,
        plan,
        closed,
    })
}

/// The one-loop gluon self-energy (every root term a tree cut, K1 or I).
fn one_loop() -> Result<Root> {
    use feynkit_generator::{
        GenerationFilter, GenerationOptions, NumeratorGrouping, Process, VertexSelector,
    };
    let model = load_generic_model("sm");
    let options = GenerationOptions::default()
        .with_loop_count(1, 1)?
        .max_vertices(2)
        .allow_self_loops(false)
        .projector(Atom::one())
        .numerator_grouping(NumeratorGrouping::None)
        .with_graph_filter(GenerationFilter::VertexAllow(vec![VertexSelector::Name(
            "V_36".into(),
        )]))
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .threads(1);
    let generated =
        Process::new([21_i64], [21_i64]).generate_diagrams(Arc::new(model.clone()), &options)?;
    // One colour channel (the root closure needs two open Lorentz slots).
    let diagram = generated
        .diagrams
        .into_iter()
        .next()
        .ok_or_else(|| eyre!("no one-loop gluon self-energy"))?;
    let graph = colour_factored(&diagram)?.to_gamma_loop_graph(None, true)?;
    let plan = RStarPlan::with_automatic_edge(&graph, &model, &uv_settings())?;
    let closed = metric_normalization(&graph);
    Ok(Root {
        graph,
        model,
        plan,
        closed,
    })
}

impl Root {
    fn evaluate(&self, vakint: &Vakint) -> Result<Atom> {
        let settings = uv_settings();
        let closed = &self.closed;
        let callback = |tensor: &Atom| -> Result<Atom> {
            Ok(tensor.replace_multiple(&closed.external_routing) * &closed.factor)
        };
        with_boundary_mode(BoundaryMode::On, true, || {
            self.plan.projected_counterterm_closing_root_with(
                &self.graph,
                &self.model,
                vakint,
                &settings,
                &callback,
                closed,
                RootClosure::Metric,
            )
        })
    }
}

/// `immediate + Σ_roots −K[finish(value(lowered))]` of a harvest, the
/// external renamed back (rule D settings at `depth`).
fn reconstructed(vakint: &Vakint, harvest: &sink::Harvest, depth: i64) -> Result<Atom> {
    let settings = vakint_settings(depth);
    let mut total = Atom::Zero;
    for root in &harvest.roots {
        total += &root.immediate;
        if let Some(lowered) = &root.lowered {
            let settings = lowered.header().bucket_settings(&settings).map_err(|error| eyre!("{error}"))?;
            let value = vakint::stages::evaluate(vakint, &settings, lowered)
                .map_err(|error| eyre!("{error}"))?;
            ensure!(
                !value.contains(canonical_head().as_view()),
                "the head survives finalisation: {value}"
            );
            let value = value
                .replace(canonical_external().to_pattern())
                .with(root.external.to_pattern());
            total += sink::terminal_counterterm(&value, epsilon())?;
        }
    }
    Ok(total.expand())
}

/// Plain and captured values of one root at depth `depth`.
fn both(root: &Root, vakint: &Vakint, depth: i64) -> Result<(Atom, Atom, sink::Harvest)> {
    let plain = in_strict_scope(|| root.evaluate(vakint))?;
    sink::mark_validated_for_tests();
    let (immediate, harvest) = in_strict_scope(|| {
        capture_roots(request("test/root", depth), || root.evaluate(vakint))
    })?;
    ensure!(harvest.roots.len() == 1, "{} roots claimed", harvest.roots.len());
    ensure!(
        harvest.roots[0].immediate == immediate,
        "the returned value is the root's immediate part"
    );
    let rebuilt = reconstructed(vakint, &harvest, depth)?;
    Ok((plain, rebuilt, harvest))
}

/// A one-closure K1 capture (a loop-free closure input) at depth `depth`.
fn k1_capture(vakint: &Vakint, input: &str, depth: i64) -> Result<(LoweredCapture, LowerStats)> {
    let closure = MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse("M2"),
        power: 1,
    };
    let mut options = LowerOptions::default();
    options.remnant = RemnantPolicy::capture_only().allowing(RemnantReason::Local);
    MassiveClosure::lower_batch_staged(
        vakint,
        &vakint_settings(depth),
        &[(closure, parse(input))],
        &options,
    )
    .map_err(|error| eyre!("{error}"))
}

fn expect_refusal<T: std::fmt::Debug>(result: Result<T>, needles: &[&str]) -> Result<()> {
    match result {
        Ok(value) => Err(eyre!("expected a refusal containing {needles:?}, got Ok({value:?})")),
        Err(error) => {
            let text = format!("{error:#}");
            ensure!(is_sink_refusal(&error), "not a sink refusal: {text}");
            for needle in needles {
                ensure!(text.contains(needle), "refusal lacks `{needle}`: {text}");
            }
            Ok(())
        }
    }
}

// ---------------------------------------------------------------- U1

/// U1: one offending variable per row of the start-up table is refused,
/// naming it; the strict ladder environment passes.
#[test]
fn u1_environment_refusals_name_the_variable() -> Result<()> {
    sink::validate_env_snapshot(&strict_env())?;
    let offending: &[(&str, Option<&str>)] = &[
        ("GAMMALOOP_IR_HARD", Some("closed")),
        ("GAMMALOOP_IR_HARD", None),
        ("GAMMALOOP_IR_OUTER", Some("analytic")),
        ("GAMMALOOP_IR_QUOTIENT", Some("check")),
        ("GAMMALOOP_REMAINDER_BOUNDARY", Some("check")),
        ("GAMMALOOP_REMAINDER_BOUNDARY_STRICT", None),
        ("GAMMALOOP_UNCONTRACTED_NUMERATOR", Some("off")),
        ("GAMMALOOP_UV_STREAM", Some("auto")),
        ("GAMMALOOP_EDGE_CONTRACTION", Some("on")),
        ("GAMMALOOP_RSTAR_TERMS", Some("bare")),
        ("GAMMALOOP_RSTAR_TOP_MASS_TERMS", Some("drop")),
        ("GAMMALOOP_TOP_MASS_SPLIT", Some("1")),
        ("GAMMALOOP_IR_HARD_DRYRUN", Some("0")),
        ("GAMMALOOP_IR_HARD_KEYS", Some("1")),
        ("GAMMALOOP_IR_HARD_CENSUS", Some("1")),
        ("GAMMALOOP_IR_DIRAC_CLOSURE", Some("check")),
        ("GAMMALOOP_ALGEBRA_LEGACY", Some("direct_lowering")),
        ("GAMMALOOP_ALGEBRA_CHECK", Some("all")),
        ("PINT6_CLOSURE_DUMP", Some("/tmp/x")),
        ("PINT6_BOUNDARY_V1", Some("1")),
        ("PINT6_BOUNDARY_VERIFY", Some("1")),
        ("GAMMALOOP_BOUNDARY_CHECK_DUMP", Some("1")),
        ("VAKINT_P_FOLD", Some("basis")),
        ("VAKINT_LOWERING", Some("legacy")),
        ("VAKINT_P_FOLD_CHECK", Some("1")),
        ("VAKINT_P_DIRECT_STRICT", None),
        ("VAKINT_ALLOW_UNKNOWN_MASTER_COEFFICIENTS", Some("1")),
        // review-exact finding 4 (accepted before: not in the table)
        ("VAKINT_ALGEBRA_CHECK", Some("split_numeric")),
        ("VAKINT_ALGEBRA_LEGACY", Some("split_numeric")),
        ("VAKINT_LOWERING_SUMCHECK", Some("1")),
        ("VAKINT_SERIES_COMPARE", Some("1")),
        ("VAKINT_P_KEY_DUMP", Some("/tmp/x")),
        ("VAKINT_DUMP_SPLIT_INPUTS", Some("/tmp/x")),
        ("VAKINT_LOWERING_CENSUS", Some("1")),
        ("GAMMALOOP_DELTA_KEY_DUMP", Some("1")),
        ("GAMMALOOP_UNCONTRACTED_DUMP", Some("/tmp/x")),
        ("GAMMALOOP_DELTA_VERIFY", Some("0")),
    ];
    for (name, value) in offending {
        let mut env = strict_env();
        match value {
            Some(value) => env.0.insert((*name).into(), (*value).into()),
            None => env.0.remove(*name),
        };
        expect_refusal(sink::validate_env_snapshot(&env), &[name])?;
    }
    Ok(())
}

/// U1b (review-exact finding 4): every `VAKINT_*` / `GAMMALOOP_*` /
/// `PINT6_*` variable named in the vakint and gammalooprs sources whose name
/// is a check, dump, legacy, comparison, census or recording switch is
/// refused when set (any value), naming it; the strict environment has none.
#[test]
fn u1b_every_diagnostic_switch_in_the_sources_is_refused() -> Result<()> {
    fn walk(dir: &std::path::Path, out: &mut Vec<std::path::PathBuf>) -> Result<()> {
        for entry in std::fs::read_dir(dir)? {
            let path = entry?.path();
            if path.is_dir() {
                walk(&path, out)?;
            } else if path.extension().is_some_and(|e| e == "rs") {
                out.push(path);
            }
        }
        Ok(())
    }
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut files = Vec::new();
    walk(&root.join("src"), &mut files)?;
    walk(&root.join("../vakint/src"), &mut files)?;
    let mut names = std::collections::BTreeSet::new();
    for file in &files {
        let text = std::fs::read_to_string(file)?;
        for (start, _) in text.match_indices('"') {
            let rest = &text[start + 1..];
            let end = rest
                .find(|c: char| !(c.is_ascii_uppercase() || c.is_ascii_digit() || c == '_'))
                .unwrap_or(rest.len());
            let name = &rest[..end];
            if rest[end..].starts_with('"')
                && !name.ends_with('_')
                && ["VAKINT_", "GAMMALOOP_", "PINT6_"].iter().any(|p| name.starts_with(p))
            {
                names.insert(name.to_owned());
            }
        }
    }
    let diagnostic = names
        .iter()
        .filter(|name| sink::is_diagnostic_switch(name))
        .collect::<Vec<_>>();
    ensure!(diagnostic.len() > 40, "the scan found only {} diagnostic switches", diagnostic.len());
    for required in [
        "VAKINT_ALGEBRA_CHECK",
        "VAKINT_ALGEBRA_LEGACY",
        "VAKINT_LOWERING_SUMCHECK",
        "VAKINT_SERIES_COMPARE",
        "VAKINT_P_KEY_DUMP",
        "VAKINT_LOWERING_CENSUS",
        "GAMMALOOP_DELTA_KEY_DUMP",
        "GAMMALOOP_UNCONTRACTED_DUMP",
    ] {
        ensure!(
            diagnostic.iter().any(|name| *name == required),
            "{required} is not classified as a diagnostic switch"
        );
    }
    for name in strict_env().0.keys() {
        ensure!(!sink::is_diagnostic_switch(name), "the strict profile sets {name}");
    }
    for name in diagnostic {
        for value in ["1", "0"] {
            let mut env = strict_env();
            env.0.insert(name.clone(), value.into());
            expect_refusal(sink::validate_env_snapshot(&env), &[name])?;
        }
    }
    Ok(())
}

// ---------------------------------------------------------------- U2

/// U2 (I2): inside an armed term, constructing any evaluation and any
/// counterterm-cache access are refused (and nothing is cached).
#[test]
fn u2_evaluation_and_cache_inside_a_lowering_are_refused() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let root = one_loop()?;
    let settings = uv_settings();
    let (result, lowered) = sink::with_armed_for_tests(
        ArmKind::Term(TermKind::K1TreeCut),
        canonical_external(),
        1,
        || root.plan.counterterm(&root.graph, &root.model, &vakint, &settings),
    );
    ensure!(lowered.is_none());
    expect_refusal(result, &["evaluation constructed inside a terminal lowering", "R6"])?;
    let cache = CountertermCache::default();
    let (result, _) = sink::with_armed_for_tests(
        ArmKind::Term(TermKind::K1TreeCut),
        canonical_external(),
        1,
        || {
            super::uncontracted_ledger::through_cache(
                &cache,
                &root.graph,
                &root.plan.support,
                &root.model,
                "sink-u2".into(),
                || Ok(Atom::num(7)),
            )
        },
    );
    expect_refusal(result, &["through_cache", "R5"])?;
    ensure!(cache.stats().entries == 0, "a refused access left a cache entry");
    // review-scope finding 4: every counterterm-cache lookup (not only the
    // uncontracted ledger's) is refused inside a terminal lowering.
    let (result, _) = sink::with_armed_for_tests(
        ArmKind::Term(TermKind::K1TreeCut),
        canonical_external(),
        1,
        || {
            cache.counterterm_with(
                &root.graph,
                &root.plan.support,
                &root.model,
                "sink-u2-lookup".into(),
                || Ok(Atom::num(7)),
            )
        },
    );
    expect_refusal(result, &["CountertermCache::lookup", "R5"])?;
    ensure!(cache.stats().entries == 0, "a refused lookup left a cache entry");
    // The same lookup unarmed is served (the guard is the only difference).
    let value = cache.counterterm_with(
        &root.graph,
        &root.plan.support,
        &root.model,
        "sink-u2-lookup".into(),
        || Ok(Atom::num(7)),
    )?;
    ensure!(value == Atom::num(7));
    Ok(())
}

/// R13 (review-scope finding 2): a necklace term's relabeling that moves the
/// root's external edge moves the root's `external` with it (the label the
/// rebuilt terminal part takes), keeps `necklace_external`; a relabeling
/// that cannot restore the external, or maps it to a non-momentum, is
/// refused; the necklace terms are counted.
#[test]
fn r13_the_necklace_restore_moves_the_root_external() -> Result<()> {
    test_initialise()?;
    sink::mark_validated_for_tests();
    let moved = |atom: &Atom| -> Result<Atom> {
        Ok(atom
            .replace(function!(GS.emr_mom, 3).to_pattern())
            .with(function!(GS.emr_mom, 7).to_pattern()))
    };
    let harvest = in_strict_scope(|| sink::necklace_for_tests(3, moved))?;
    ensure!(harvest.roots.len() == 1 && harvest.stats.necklace_terms == 1);
    ensure!(harvest.roots[0].necklace == 1);
    ensure!(
        harvest.roots[0].external == function!(S.p, 7),
        "external {} (expected p(7))",
        harvest.roots[0].external
    );
    ensure!(harvest.roots[0].necklace_external == function!(S.p, 3));
    let identity = |atom: &Atom| -> Result<Atom> { Ok(atom.clone()) };
    let harvest = in_strict_scope(|| sink::necklace_for_tests(3, identity))?;
    ensure!(harvest.roots[0].external == function!(S.p, 3));
    let lost = |_: &Atom| -> Result<Atom> { Err(eyre!("symbolic owner 3 lies outside the retained region")) };
    expect_refusal(
        in_strict_scope(|| sink::necklace_for_tests(3, lost)),
        &["cannot restore the root external", "R13"],
    )?;
    let split = |atom: &Atom| -> Result<Atom> {
        Ok(atom
            .replace(function!(GS.emr_mom, 3).to_pattern())
            .with((function!(GS.emr_mom, 1) + function!(GS.emr_mom, 2)).to_pattern()))
    };
    expect_refusal(
        in_strict_scope(|| sink::necklace_for_tests(3, split)),
        &["not a single momentum", "R13"],
    )?;
    Ok(())
}

// ---------------------------------------------------------------- U3

/// U3 (I1, I3): under a request, the row entries and every top-level entry
/// other than the claimed root are refused, naming the entry.
#[test]
fn u3_row_and_top_level_entries_are_refused_under_a_request() -> Result<()> {
    test_initialise()?;
    sink::mark_validated_for_tests();
    let vakint = Vakint::new()?;
    let root = one_loop()?;
    let settings = uv_settings();
    let under = |f: &dyn Fn() -> Result<()>| {
        in_strict_scope(|| capture_roots(request("test/u3", 2), f).map(|(value, _)| value))
    };
    expect_refusal(
        under(&|| {
            root.plan
                .physical_uv_terms_by_loops(&root.graph, &root.model, &vakint, &settings, 2)
                .map(|_| ())
        }),
        &["physical_uv_terms_by_loops", "R8"],
    )?;
    expect_refusal(
        under(&|| {
            super::integrate_propagator(&root.graph, &root.model, &vakint, &settings, 2).map(|_| ())
        }),
        &["integrate_propagator", "R8"],
    )?;
    let closed = &root.closed;
    let callback = |tensor: &Atom| -> Result<Atom> {
        Ok(tensor.replace_multiple(&closed.external_routing) * &closed.factor)
    };
    expect_refusal(
        under(&|| {
            root.plan
                .projected_counterterm_closing_root_scalar(
                    &root.graph,
                    &root.model,
                    &vakint,
                    &settings,
                    &callback,
                    closed,
                )
                .map(|_| ())
        }),
        &["top-level evaluation", "R7"],
    )?;
    let (requested, armed, _) = sink::test_state();
    ensure!(!requested && !armed, "the request outlived capture_roots");
    Ok(())
}

// ---------------------------------------------------------------- U4

/// U4 (I4): a root claimed on a thread without a request while another
/// thread holds one is refused.
#[test]
fn u4_a_root_on_another_thread_is_refused() -> Result<()> {
    sink::mark_validated_for_tests();
    let installed = Arc::new(std::sync::Barrier::new(2));
    let claimed = Arc::new(std::sync::Barrier::new(2));
    let (a, b) = (installed.clone(), claimed.clone());
    let holder = std::thread::spawn(move || {
        in_strict_scope(|| {
            capture_roots(request("test/u4", 1), || {
                a.wait();
                b.wait();
                Ok(())
            })
        })
        .map(|_| ())
    });
    installed.wait();
    let result = sink::claim("other-thread-graph", RootClosure::Metric, EdgeIndex::from(0));
    claimed.wait();
    holder.join().map_err(|_| eyre!("holder panicked"))??;
    expect_refusal(result.map(|slot| slot.is_some()), &["other-thread-graph", "R9"])
}

// ---------------------------------------------------------------- U5

/// U5 (R10): a scalar dim, k(·), a second p(·) or ε in a spectator are
/// refused; a representation payload mink(dim) and ε in a remnant pass.
#[test]
fn u5_spectator_checks() -> Result<()> {
    test_initialise()?;
    let epsilon = epsilon();
    let e = canonical_external();
    let h = canonical_head();
    let dot = |a: &Atom, b: &Atom| function!(S.dot, a, b);
    let mink = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
    let ok = [
        dot(&e, &e) * Atom::var(symbol!("UFO::gs")).pow(2),
        dot(&h, &e)
            * function!(
                SPENSO_TAG.dot,
                function!(S.p, sink::SINK_EXTERNAL, &mink),
                function!(S.p, sink::SINK_EXTERNAL, &mink)
            ),
    ];
    for atom in &ok {
        sink::check_atom_for_tests(atom, epsilon, false)?;
    }
    sink::check_atom_for_tests(&(dot(&e, &e) * Atom::var(epsilon)), epsilon, true)?;
    let bad: [(Atom, bool, &str); 4] = [
        (Atom::var(GS.dim) * dot(&e, &e), false, "scalar dim"),
        (dot(&function!(S.k, 1), &e), false, "a momentum other than"),
        (dot(&parse("p(2)"), &parse("p(2)")), false, "a momentum other than"),
        (Atom::var(epsilon) * dot(&e, &e), false, "carries epsilon"),
    ];
    for (atom, allow, needle) in &bad {
        expect_refusal(sink::check_atom_for_tests(atom, epsilon, *allow), &[needle, "R10"])?;
    }
    // A real K1 capture with a second external in its remnant.
    let vakint = Vakint::new()?;
    let (capture, stats) = k1_capture(&vakint, "dot(p(2),p(2))/dot(p(1),p(1))", 2)?;
    expect_refusal(
        sink::take_call_for_tests(
            TermKind::K1TreeCut,
            &parse("p(3)"),
            &vakint_settings(2),
            capture,
            &stats,
        ),
        &["remnant summand", "R10"],
    )?;
    // The same capture with p(2) the root's external: renamed to E, passes.
    let (capture, stats) = k1_capture(&vakint, "dot(p(2),p(2))/dot(p(1),p(1))", 2)?;
    let capture = sink::take_call_for_tests(
        TermKind::K1TreeCut,
        &parse("p(2)"),
        &vakint_settings(2),
        capture,
        &stats,
    )?;
    ensure!(capture.remnant().value.contains(e.as_view()), "E is in the remnant");
    Ok(())
}

// ---------------------------------------------------------------- U6

/// U6 (R2): a call whose leaves went through the ordinary path after a
/// direct-reader decline is refused; K2 with a remnant and K1 with a
/// non-Local remnant reason too. Also (H8b, S3a) a direct closure reached
/// inside an armed term.
#[test]
fn u6_accounting_refusals_and_direct_inside_a_lowering() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let (capture, mut stats) = k1_capture(&vakint, "1/dot(p(1),p(1))", 2)?;
    stats.accounting.via_ordinary = 1;
    expect_refusal(
        sink::take_call_for_tests(TermKind::K1TreeCut, &parse("p(2)"), &vakint_settings(2), capture, &stats),
        &["ordinary path", "R2"],
    )?;
    let (capture, stats) = k1_capture(&vakint, "1/dot(p(1),p(1))", 2)?;
    expect_refusal(
        sink::take_call_for_tests(TermKind::K2Boundary, &parse("p(2)"), &vakint_settings(2), capture, &stats),
        &["remnant", "R2"],
    )?;
    let (capture, mut stats) = k1_capture(&vakint, "1/dot(p(1),p(1))", 2)?;
    stats.remnant_counts.insert(RemnantReason::Forcer, 1);
    expect_refusal(
        sink::take_call_for_tests(TermKind::K1TreeCut, &parse("p(2)"), &vakint_settings(2), capture, &stats),
        &["Forcer", "R2"],
    )?;
    // A vacuum term with a loop left after the cut: the direct branch.
    let integral = parse(
        "topo(prop(1,edge(1,2),k(1),M2,1)*prop(2,edge(1,2),k(2),0,1)*prop(3,edge(2,1),k(1)+k(2),0,1))",
    );
    let numerator = parse("dot(k(2),k(2))");
    let vectors = vakint::VakintTerm::identify_vectors_in_numerator(numerator.as_view())
        .map_err(|error| eyre!("{error}"))?;
    let input = vakint::VakintExpression(vec![vakint::VakintTerm {
        integral,
        numerator,
        vectors,
    }]);
    let (result, lowered) = sink::with_armed_for_tests(
        ArmKind::Term(TermKind::K1TreeCut),
        canonical_external(),
        2,
        || super::integrate_single_mass(&vakint, &vakint_settings(2), &input),
    );
    ensure!(lowered.is_none());
    expect_refusal(result, &["flush_direct", "R5"])
}

// ---------------------------------------------------------------- U7

/// U7: a request outside the strict scope is refused; so is a K3 route
/// other than `Refused` (S3a) and a nested request.
#[test]
fn u7_capture_roots_needs_the_strict_scope() -> Result<()> {
    sink::mark_validated_for_tests();
    expect_refusal(capture_roots(request("test/u7", 1), || Ok(())), &["strict scope"])?;
    let mut direct = request("test/u7", 1);
    direct.ir_outer_multi_loop = IrOuterRoute::Direct;
    expect_refusal(in_strict_scope(|| capture_roots(direct, || Ok(()))), &["S3a"])?;
    expect_refusal(
        in_strict_scope(|| {
            capture_roots(request("test/u7", 1), || {
                capture_roots(request("test/u7-inner", 1), || Ok(())).map(|_| ())
            })
        }),
        &["already installed"],
    )
}

// ---------------------------------------------------------------- U8 / T5

/// U8 + T5 (GammaLoop level): a one-loop root (every term K1 or I), plain
/// and captured: the capture has no rows and only Local leaves, only H and E
/// occur after the renames, and immediate − K[finish(value)] equals the
/// plain value exactly.
#[test]
fn u8_t5_one_loop_root_captures_tree_cuts_and_reconstructs_exactly() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let root = one_loop()?;
    for depth in [1, 2, 3] {
        let (plain, rebuilt, harvest) = both(&root, &vakint, depth)?;
        let captured = &harvest.roots[0];
        ensure!(
            captured.terms.iter().all(|t| t.kind == TermKind::K1TreeCut),
            "depth {depth}: kinds {:?}",
            captured.terms.iter().map(|t| t.kind).collect::<Vec<_>>()
        );
        ensure!(!captured.terms.is_empty(), "depth {depth}: nothing captured");
        let lowered = captured.lowered.as_ref().expect("captured");
        ensure!(lowered.rows().next().is_none(), "K1 rows");
        ensure!(
            lowered.remnant().counts.keys().all(|r| *r == RemnantReason::Local),
            "non-Local leaves"
        );
        ensure!(
            lowered.remnant().exact_through == Some(depth - 2),
            "exact through {:?}, expected D-2 = {}",
            lowered.remnant().exact_through,
            depth - 2
        );
        ensure!(
            (&plain - &rebuilt).expand().is_zero(),
            "depth {depth}: plain {plain} != rebuilt {rebuilt}"
        );
        ensure!(harvest.stats.calls[0] as usize == captured.terms.len());
        // K1 through the boundary hook (design S10, NEXT decision 1): every
        // one-loop root remainder is captured at H6, as the plain run takes
        // the boundary; R16: one disposition per ordinary remainder.
        ensure!(
            captured.terms.iter().all(|t| t.hook == "H6"),
            "depth {depth}: hooks {:?}",
            captured.terms.iter().map(|t| t.hook).collect::<Vec<_>>()
        );
        ensure!(
            captured.stats.ordinary_terms >= 1
                && captured.stats.ordinary_terms == captured.stats.boundary_terms
                && captured.stats.k1_boundary as usize == captured.terms.len(),
            "depth {depth}: ordinary {} boundary {} K1 at H6 {}",
            captured.stats.ordinary_terms,
            captured.stats.boundary_terms,
            captured.stats.k1_boundary
        );
        ensure!(
            captured.terms.iter().all(|t| t.remnant_exact_through == Some(depth - 2)),
            "depth {depth}: per-term local series depth {:?}",
            captured.terms.iter().map(|t| t.remnant_exact_through).collect::<Vec<_>>()
        );
    }
    Ok(())
}

// ---------------------------------------------------------------- K2 (T1a at GL level)

/// A two-loop background root (K2 boundaries and K1 tree cuts): captured
/// and reconstructed exactly; integration ids as without the sink.
#[test]
fn k2_two_loop_background_root_reconstructs_exactly() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let vakint = Vakint::new()?;
        for dot in [
            include_str!("testdata/l2-d0.dot"),
            include_str!("testdata/l2-d8.dot"),
        ] {
            let root = background(dot)?;
            let (plain, rebuilt, harvest) = both(&root, &vakint, 2)?;
            let captured = &harvest.roots[0];
            let kinds = captured.terms.iter().map(|t| t.kind).collect::<Vec<_>>();
            ensure!(kinds.contains(&TermKind::K2Boundary), "no K2: {kinds:?}");
            ensure!(
                captured.stats.ordinary_terms == captured.stats.boundary_terms,
                "ordinary remainders {} vs dispositions at H6 {}",
                captured.stats.ordinary_terms,
                captured.stats.boundary_terms
            );
            ensure!(
                captured
                    .terms
                    .iter()
                    .filter(|t| matches!(t.term, TermLabel::Ordinary { .. }))
                    .all(|t| t.hook == "H6"),
                "an ordinary term captured outside H6: {:?}",
                captured.terms.iter().map(|t| (t.term, t.hook)).collect::<Vec<_>>()
            );
            ensure!(
                (&plain - &rebuilt).expand().is_zero(),
                "{}: plain {plain} != rebuilt {rebuilt}",
                root.graph.name
            );
            let ids = captured.terms.iter().map(|t| t.integration_id).collect::<Vec<_>>();
            let sorted = {
                let mut s = ids.clone();
                s.sort();
                s.dedup();
                s
            };
            ensure!(ids == sorted, "integration ids not increasing: {ids:?}");
        }
        Ok(())
    })
}

// ---------------------------------------------------------------- U9, U10

/// U9 (R15): a closure input with a topo factor reaching flush_closures
/// under K1 is refused.
#[test]
fn u9_a_topo_input_under_k1_is_refused() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let closure = MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse("M2"),
        power: 1,
    };
    let input = parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))");
    let (result, lowered) = sink::with_armed_for_tests(
        ArmKind::Term(TermKind::K1TreeCut),
        canonical_external(),
        2,
        || sink::lower_closures_if_armed(&vakint, &vakint_settings(2), &[(closure, input)]),
    );
    ensure!(lowered.is_none());
    expect_refusal(result, &["topo", "R15"])
}

/// U10 (R4): a K3 term (IR outer, hard part of two loops) with the route
/// `Refused` names the graph and the term; an ordinary ≥ 2-loop remainder at
/// the single-mass route and a 1-loop term at the boundary are refused too.
#[test]
fn u10_k3_and_misrouted_terms_are_refused() -> Result<()> {
    sink::mark_validated_for_tests();
    in_strict_scope(|| -> Result<()> {
        let ((), _) = capture_roots(request("test/u10", 3), || -> Result<()> {
            let slot = sink::claim("graph-u10", RootClosure::Metric, EdgeIndex::from(0))?
                .expect("a request is installed");
            let ir = TermLabel::IrOuter {
                correction: 1,
                term: 2,
                forest: 0,
            };
            expect_refusal(slot.kind_for(Some(ir), 2), &["graph-u10", "K3", "Q2", "R4"])?;
            expect_refusal(
                slot.kind_for(Some(TermLabel::Ordinary { index: 3 }), 2),
                &["graph-u10", "ordinary[3]", "R4"],
            )?;
            // K1 through H6 (design S10): a one-loop ordinary remainder is K1
            // at the boundary and refused at the single-mass route.
            ensure!(
                slot.check_boundary_term(Some(TermLabel::Ordinary { index: 0 }), 1)?.1
                    == TermKind::K1TreeCut
            );
            ensure!(
                slot.check_boundary_term(Some(TermLabel::Ordinary { index: 0 }), 2)?.1
                    == TermKind::K2Boundary
            );
            expect_refusal(
                slot.kind_for(Some(TermLabel::Ordinary { index: 4 }), 1),
                &["graph-u10", "ordinary[4]", "boundary hook H6", "R4"],
            )?;
            expect_refusal(slot.check_boundary_term(Some(ir), 2), &["graph-u10", "R4"])?;
            expect_refusal(
                slot.check_boundary_term(Some(TermLabel::Ordinary { index: 0 }), 0),
                &["graph-u10", "R4"],
            )?;
            ensure!(slot.kind_for(Some(ir), 1)? == ArmKind::Term(TermKind::K1TreeCut));
            ensure!(slot.kind_for(Some(ir), 0)? == ArmKind::Immediate);
            // A second root while this one is open (R7).
            expect_refusal(
                sink::claim("graph-u10b", RootClosure::Metric, EdgeIndex::from(0)).map(|s| s.is_some()),
                &["second top-level root", "R7"],
            )?;
            sink::deliver(slot, &Atom::Zero)
        })?;
        Ok(())
    })
}

// ---------------------------------------------------------------- caches

/// The counterterm cache never stores a sink refusal: a later lookup of the
/// same key computes (a non-sink evaluation never reads a refusal).
#[test]
fn a_sink_refusal_is_never_cached() -> Result<()> {
    test_initialise()?;
    let root = one_loop()?;
    let cache = CountertermCache::default();
    let kind = crate::uv::counterterm_cache::KeyKind::RstarChildDelta;
    let refused = cache.counterterm_with_kind(
        &root.graph,
        &root.plan.support,
        &root.model,
        "sink-cache".into(),
        kind,
        || Err(sink::error("synthetic refusal (R5)".into())),
    );
    expect_refusal(refused, &["synthetic refusal"])?;
    let value = cache.counterterm_with_kind(
        &root.graph,
        &root.plan.support,
        &root.model,
        "sink-cache".into(),
        kind,
        || Ok(Atom::num(11)),
    )?;
    ensure!(value == Atom::num(11), "the refusal was replayed: {value}");
    Ok(())
}

/// Children Δ cached while a request is installed serve a later plain
/// evaluation with the same meaning: the plain value with that cache equals
/// the value with a fresh cache, and the cache was hit.
#[test]
fn children_cached_under_a_request_serve_a_plain_evaluation() -> Result<()> {
    // on the factorised pipeline (the record capture point)
    super::uncontracted::with_switch(records_on(), children_cached_under_a_request_serve_a_plain_evaluation_body)
}

fn children_cached_under_a_request_serve_a_plain_evaluation_body() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let vakint = Vakint::new()?;
        let mut root = background(include_str!("testdata/l2-d0.dot"))?;
        let fresh = Arc::new(CountertermCache::default());
        root.plan = root.plan.clone().with_counterterm_cache(fresh);
        let reference = in_strict_scope(|| root.evaluate(&vakint))?;
        let shared = Arc::new(CountertermCache::default());
        root.plan = root.plan.clone().with_counterterm_cache(shared.clone());
        sink::mark_validated_for_tests();
        let _ = in_strict_scope(|| capture_roots(request("test/cache", 2), || root.evaluate(&vakint)))?;
        let filled = shared.stats();
        ensure!(filled.entries > 0, "no child was cached under the request");
        let plain = in_strict_scope(|| root.evaluate(&vakint))?;
        let after = shared.stats();
        ensure!(after.hits > filled.hits, "the plain evaluation did not read the cache");
        ensure!(
            (&plain - &reference).expand().is_zero(),
            "a cache filled under a request changed a plain value"
        );
        Ok(())
    })
}

// ---------------------------------------------------------------- round 7

/// R16 after K1 moved onto H6 (review 7 note 10): an ordinary remainder that
/// entered the root's ordinary loop without a disposition at the boundary
/// hook fails the root's delivery.
#[test]
fn r16_an_ordinary_remainder_without_a_boundary_disposition_is_refused() -> Result<()> {
    sink::mark_validated_for_tests();
    in_strict_scope(|| -> Result<()> {
        let refused = capture_roots(request("test/r16", 2), || -> Result<()> {
            let mut slot = sink::claim("graph-r16", RootClosure::Metric, EdgeIndex::from(0))?
                .expect("a request is installed");
            slot.note_ordinary_term();
            slot.note_ordinary_term();
            slot.note_built_zero();
            sink::deliver(slot, &Atom::Zero)
        });
        expect_refusal(refused, &["graph-r16", "2 ordinary remainders entered, 1 were disposed", "R16"])
    })
}

/// Review 7 finding 5 (second part): the K1/K2 boundary lowering (H6) runs
/// inside a guarded window. A nested evaluation, a counterterm-cache access
/// and a root claim injected into the window of every H6 call of a real
/// one-loop root capture are refused (R6, R5, R6); the capture itself, with
/// its immediate child computations outside the windows, still reconstructs
/// the plain value exactly.
#[test]
fn f5_nothing_runs_inside_a_boundary_lowering_window() -> Result<()> {
    // on the factorised pipeline (the record capture point)
    super::uncontracted::with_switch(records_on(), f5_nothing_runs_inside_a_boundary_lowering_window_body)
}

fn f5_nothing_runs_inside_a_boundary_lowering_window_body() -> Result<()> {
    test_initialise()?;
    let vakint = Arc::new(Vakint::new()?);
    let root = Arc::new(one_loop()?);
    let seen = Arc::new(std::sync::Mutex::new(Vec::<(String, bool, String)>::new()));
    let probe = {
        let (vakint, root, seen) = (vakint.clone(), root.clone(), seen.clone());
        let cache = Arc::new(CountertermCache::default());
        Box::new(move || {
            let settings = uv_settings();
            let mut record = |what: &str, result: Result<()>| {
                let (refused, text) = match &result {
                    Ok(()) => (false, "Ok".to_owned()),
                    Err(error) => (is_sink_refusal(error), format!("{error:#}")),
                };
                seen.lock().unwrap().push((what.to_owned(), refused, text));
            };
            record(
                "evaluation",
                root.plan.counterterm(&root.graph, &root.model, &vakint, &settings).map(|_| ()),
            );
            record(
                "cache",
                super::uncontracted_ledger::through_cache(
                    &cache,
                    &root.graph,
                    &root.plan.support,
                    &root.model,
                    "sink-f5".into(),
                    || Ok(Atom::num(7)),
                )
                .map(|_| ()),
            );
            record(
                "claim",
                sink::claim("graph-f5", RootClosure::Metric, EdgeIndex::from(0)).map(|_| ()),
            );
        }) as Box<dyn FnMut()>
    };
    let (plain, rebuilt, harvest) =
        sink::with_lowering_probe(probe, || both(&root, &vakint, 2))?;
    let seen = seen.lock().unwrap().clone();
    let calls = harvest.roots[0].terms.iter().filter(|t| t.hook == "record").count();
    ensure!(calls >= 1, "no record capture");
    ensure!(seen.len() == 3 * calls, "{} probes for {calls} H6 calls", seen.len());
    for (what, refused, text) in &seen {
        let code = if what == "cache" { "R5" } else { "R6" };
        ensure!(*refused && text.contains(code), "{what} inside the window: {text}");
    }
    ensure!((&plain - &rebuilt).expand().is_zero(), "plain {plain} != rebuilt {rebuilt}");
    Ok(())
}

/// Review 7 finding 5 (first part): a plan of a proper UV support
/// (`RStarPlan::for_support`) presented FIRST to the public closed-root
/// entry under a request is refused before it claims: no ordinal and no
/// provenance are allocated, and the whole graph's root claimed after it is
/// root 1 of the request.
#[test]
fn f5_a_proper_support_cannot_claim_a_root() -> Result<()> {
    // on the factorised pipeline (the record capture point)
    super::uncontracted::with_switch(records_on(), f5_a_proper_support_cannot_claim_a_root_body)
}

fn f5_a_proper_support_cannot_claim_a_root_body() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let vakint = Vakint::new()?;
        let root = background(include_str!("testdata/l2-d0.dot"))?;
        let support = root
            .plan
            .counterterms
            .iter()
            .find(|call| call.argument.loops == 1)
            .map(|call| call.argument.support.clone())
            .ok_or_else(|| eyre!("no one-loop UV support"))?;
        let child = Root {
            graph: root.graph.clone(),
            model: root.model.clone(),
            plan: RStarPlan::for_support(&root.graph, &root.model, &support, &uv_settings())?,
            closed: metric_normalization(&root.graph),
        };
        ensure!(child.plan.root_boundary.is_some(), "not a proper-support plan");
        sink::mark_validated_for_tests();
        let (refused, harvest) = in_strict_scope(|| {
            capture_roots(request("test/f5-support", 2), || {
                let refused = child.evaluate(&vakint).map(|_| ());
                root.evaluate(&vakint)?;
                Ok(refused)
            })
        })?;
        expect_refusal(refused, &["proper UV support", "R7"])?;
        ensure!(harvest.roots.len() == 1, "{} roots", harvest.roots.len());
        ensure!(
            harvest.roots[0].ordinal == 1 && harvest.roots[0].graph == root.graph.name,
            "the support allocated an ordinal: root {} of {}",
            harvest.roots[0].ordinal,
            harvest.roots[0].graph
        );
        Ok(())
    })
}

/// Review 7 finding 4: a sink refusal raised inside a NESTED fill, wrapped
/// in the child context by the inner fill and replayed by the inner cache
/// lookup, is still a sink refusal for the outer fill: neither level keeps
/// it, and the same keys looked up again through the same shared cache
/// without a request compute fresh values. (The reviewer's probe: inner
/// `true`, outer `false`, the outer entry kept the failure.)
#[test]
fn f4_a_wrapped_refusal_in_a_nested_fill_is_never_cached() -> Result<()> {
    test_initialise()?;
    let root = one_loop()?;
    let cache = CountertermCache::default();
    let kind = crate::uv::counterterm_cache::KeyKind::RstarChildDelta;
    let lookup = |name: &str, fill: &mut dyn FnMut() -> Result<Atom>| {
        cache.counterterm_with_kind(&root.graph, &root.plan.support, &root.model, name.into(), kind, || fill())
    };
    // The reviewer's transport probe, through the replay itself.
    let wrapped: Result<()> = Err(sink::error("synthetic nested refusal (R5)".into()));
    let wrapped = eyre::WrapErr::wrap_err(wrapped, "computing nested child").unwrap_err();
    ensure!(is_sink_refusal(&wrapped), "inner: not a refusal");
    let replayed = crate::uv::counterterm_cache::replay_for_tests(wrapped);
    ensure!(is_sink_refusal(&replayed), "outer: the replay is not a refusal: {replayed:#}");
    let replayed = eyre::WrapErr::wrap_err(Err::<(), _>(replayed), "the outer child").unwrap_err();
    ensure!(is_sink_refusal(&replayed), "outer, wrapped again: not a refusal");
    // A real nested fill.
    let outer = lookup("f4-outer", &mut || {
        lookup("f4-inner", &mut || {
            eyre::WrapErr::wrap_err(
                Err::<Atom, _>(sink::error("synthetic nested refusal (R5)".into())),
                "while computing the child Δ f4-inner",
            )
        })
        .map_err(|error| error.wrap_err("while computing the child Δ f4-outer"))
    });
    expect_refusal(outer, &["synthetic nested refusal"])?;
    ensure!(cache.stats().entries == 0, "a level kept the refusal: {} entries", cache.stats().entries);
    let fresh = lookup("f4-outer", &mut || {
        let inner = lookup("f4-inner", &mut || Ok(Atom::num(5)))?;
        Ok(inner + Atom::num(6))
    })?;
    ensure!(fresh == Atom::num(11), "the outer refusal was replayed: {fresh}");
    ensure!(
        lookup("f4-inner", &mut || Ok(Atom::num(99)))? == Atom::num(5),
        "the inner value was not stored by the fresh computation"
    );
    Ok(())
}

/// Review 7 finding 3, part 1: start-up approval cannot outlive the
/// configuration. A validation after an evaluation ran in the process is
/// refused (memoised modes may be latched), and a failed validation
/// withdraws an earlier approval: `capture_roots` is refused afterwards.
#[test]
fn f3_a_failed_or_late_validation_leaves_nothing_approved() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let root = one_loop()?;
    let uv = uv_settings();
    sink::mark_validated_for_tests();
    in_strict_scope(|| capture_roots(request("test/f3-before", 1), || Ok(())))?;
    root.plan.counterterm(&root.graph, &root.model, &vakint, &uv)?;
    ensure!(sink::evaluations_for_tests(false) > 0, "the evaluation was not counted");
    expect_refusal(
        sink::validate_environment(&EnvSnapshot::current(), &vakint, &uv.vakint.true_settings(), &uv),
        &["evaluation(s) ran in this process before validate_environment"],
    )?;
    expect_refusal(
        in_strict_scope(|| capture_roots(request("test/f3-after", 1), || Ok(()))),
        &["before validate_environment passed"],
    )
}

/// Review 7 finding 3, part 2: the controlled environment is re-read at
/// every `capture_roots`; a variable that differs from the approved one is
/// refused, naming it.
#[test]
fn f3_an_environment_changed_after_validation_is_refused() -> Result<()> {
    let mut approved = EnvSnapshot::current();
    approved
        .0
        .insert("GAMMALOOP_SINK_TEST_APPROVED".into(), "approved-value".into());
    sink::mark_validated_with_env_for_tests(&approved);
    expect_refusal(
        in_strict_scope(|| capture_roots(request("test/f3-env", 1), || Ok(()))),
        &["environment changed after validate_environment", "GAMMALOOP_SINK_TEST_APPROVED"],
    )
}

/// Review 7 finding 3, part 3: two distinct engines. A root evaluated with
/// UV settings other than the approved ones (a second engine) is refused at
/// its claim, before any ordinal is allocated.
#[test]
fn f3_a_root_of_another_engine_is_refused_at_its_claim() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let root = one_loop()?;
    sink::mark_validated_for_tests();
    let mut other = uv_settings();
    other.vakint.run_time_decimal_precision += 1;
    let closed = &root.closed;
    let callback = |tensor: &Atom| -> Result<Atom> {
        Ok(tensor.replace_multiple(&closed.external_routing) * &closed.factor)
    };
    let refused = in_strict_scope(|| {
        capture_roots(request("test/f3-engine", 1), || {
            with_boundary_mode(BoundaryMode::On, true, || {
                root.plan.projected_counterterm_closing_root_with(
                    &root.graph,
                    &root.model,
                    &vakint,
                    &other,
                    &callback,
                    closed,
                    RootClosure::Metric,
                )
            })
        })
    });
    expect_refusal(refused, &["not the ones validate_environment approved", "another engine"])
}

/// Review 7 finding 3, part 4: mode-valued controls and beta's controls.
/// `GAMMALOOP_CLOSED_SKIP_SUMMAND_SIMPLIFY=check` and
/// `BETA_ROOT_CLOSED_SKIP_SIMPLIFY=check` (a check selected by the value)
/// and `BETA_RUSTRED_DUMP_DIR` (beta's prefix) are refused; a path value
/// that happens to contain a diagnostic word is not.
#[test]
fn f3_mode_valued_and_beta_controls_are_refused() -> Result<()> {
    for (name, value) in [
        ("GAMMALOOP_CLOSED_SKIP_SUMMAND_SIMPLIFY", "check"),
        ("BETA_ROOT_CLOSED_SKIP_SIMPLIFY", "check"),
        ("BETA_RUSTRED_DUMP_DIR", "/tmp/x"),
        ("VAKINT_SOME_MODE", "split,compare"),
    ] {
        let mut env = strict_env();
        env.0.insert(name.into(), value.into());
        expect_refusal(sink::validate_env_snapshot(&env), &[name])?;
    }
    let mut env = strict_env();
    env.0.insert("BETA_P_LIBRARY".into(), "/data/sink-check/p-library".into());
    env.0.insert("GAMMALOOP_VAKINT_STRICT".into(), "count".into());
    env.0.insert("GAMMALOOP_UV_CHILD_CLOSURE".into(), "isotropic,dirac".into());
    sink::validate_env_snapshot(&env)
}

/// Review 7 finding 6 (GammaLoop part): the capture check is structural for
/// every momentum representation: a GammaLoop edge momentum `Q(0)`, loop
/// momentum or external momentum, a vakint `k`, a foreign `p(7)`, and a
/// `log` in a spectator are refused; the canonical head and external pass.
#[test]
fn f6_the_capture_check_refuses_every_foreign_momentum_and_log() -> Result<()> {
    test_initialise()?;
    let eps = epsilon();
    for bad in [
        function!(GS.emr_mom, 0),
        function!(GS.loop_mom, 1),
        function!(GS.external_mom, 2),
        parse("k(1)"),
        parse("p(7)"),
        function!(symbolica::atom::Symbol::LOG, parse("M2")),
    ] {
        let result = sink::check_atom_for_tests(&bad, eps, false);
        ensure!(result.is_err(), "{bad} passed the capture check");
        expect_refusal(result, &["R10"])?;
    }
    sink::check_atom_for_tests(&(canonical_head() * canonical_external()), eps, false)?;
    // A remnant summand may carry a log (the K1 local series).
    sink::check_atom_for_tests(&function!(symbolica::atom::Symbol::LOG, parse("M2")), eps, true)
}

/// Stage accounting (r7, orchestrator decision 2 as refined by the L3 run): a
/// vakint stage d/e site counted inside a capture call is refused, naming it;
/// a-c sites and d/e sites counted outside (before == after) pass.
#[test]
fn deferred_sites_inside_a_capture_call_are_refused() -> Result<()> {
    let before: BTreeMap<&'static str, u64> =
        [("route:vakint_finalize_factored", 3), ("route:vakint_boundary_loop_free", 1)].into_iter().collect();
    let mut after = before.clone();
    *after.get_mut("route:vakint_boundary_loop_free").unwrap() += 4;
    sink::check_no_deferred_sites_for_tests(&before, &after)?;
    *after.get_mut("route:vakint_finalize_factored").unwrap() += 1;
    expect_refusal(
        sink::check_no_deferred_sites_for_tests(&before, &after),
        &["route:vakint_finalize_factored", "inside the capture call", "R2"],
    )
}

// ---------------------------------------------------------------- review 8 finding 6

/// Review 8 finding 6 (`reviews/astra-impl-5-probes/merge/probe.rs`): a
/// massive closure on p, power 2, cut lines (k,1), (p−k,0), numerator the
/// analytic weight `ep(p−k,1)`; its value is −M²/(6ε) + …, not zero.
fn pinched_analytic() -> (MassiveClosure, vakint::p_integral::DirectClosureInput) {
    let closure = MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse("M2"),
        power: 2,
    };
    let input = vakint::p_integral::DirectClosureInput {
        topology: parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(1,2),p(1)-k(1),0,0))"),
        numerator: parse("ep(p(1)-k(1),1)"),
        routing: vec![(parse("k(1)"), parse("k(1)")), (parse("p(1)"), parse("p(1)"))],
    };
    (closure, input)
}

/// What the SINK does with the pinched analytic term: at the boundary hook
/// H6 (the only K2 route) it is refused under `capture_only` (vakint's staged
/// boundary records `Remnant(Analytic)`, not capturable) and never captured
/// as a zero; at the K1 flush H8a its `topo` is refused (R15). Green on this
/// branch: the sink never uses vakint's staged DIRECT twin (see the next test).
#[test]
fn r8f6_a_pinched_analytic_term_is_refused_by_the_sink_never_captured_as_zero() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let (closure, input) = pinched_analytic();
    let boundary = vakint::p_integral::RemainderBoundary::from_direct(&closure, &input);
    sink::mark_validated_for_tests();
    in_strict_scope(|| -> Result<()> {
        let ((), harvest) = capture_roots(request("test/r8f6", 2), || -> Result<()> {
            let mut slot = sink::claim("graph-r8f6", RootClosure::Metric, EdgeIndex::from(0))?
                .expect("a request is installed");
            let refused = slot.lower_boundary(
                &boundary,
                &vakint,
                &vakint_settings(2),
                vakint::p_integral::BoundaryOptions { strict: true },
                1,
                2,
                TermLabel::Ordinary { index: 0 },
                TermKind::K2Boundary,
            );
            expect_refusal(refused, &["graph-r8f6", "K2", "staged boundary lowering failed"])?;
            sink::deliver(slot, &Atom::Zero)
        })?;
        ensure!(
            harvest.roots[0].lowered.is_none() && harvest.roots[0].terms.is_empty(),
            "the pinched analytic term left a capture: {:?}",
            harvest.roots[0].terms
        );
        Ok(())
    })?;
    let (result, lowered) = sink::with_armed_for_tests(
        ArmKind::Term(TermKind::K1TreeCut),
        canonical_external(),
        2,
        || {
            sink::lower_closures_if_armed(
                &vakint,
                &vakint_settings(2),
                &[(closure.clone(), input.ordinary())],
            )
        },
    );
    ensure!(lowered.is_none(), "H8a captured the pinched analytic term");
    expect_refusal(result, &["topo", "R15"])
}

/// vakint's staged DIRECT twin on the same term under `capture_only` must
/// refuse (an analytic weight is not capturable), never record
/// `Zero(Scaleless)`. EXPECTED RED on this branch (review 8 finding 6: the
/// staged twin lowers first and classifies the weight only after a decline,
/// vakint `massive.rs` ~2783); the fix is review 3 finding 2 on
/// `beta/vakint-stages-r3`, merged after this round. The sink does not call
/// this twin (K2 enters through the boundary, K1 through the closure flush),
/// so the sink's own behaviour is the previous test.
#[test]
#[ignore = "expected red until beta/vakint-stages-r3 (review 3 finding 2) is merged: review 8 finding 6"]
fn r8f6_vakint_staged_direct_twin_refuses_the_pinched_analytic_term() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let (closure, input) = pinched_analytic();
    let pair = [(closure, input)];
    let mut options = LowerOptions::default();
    options.remnant = RemnantPolicy::capture_only();
    let result = in_strict_scope(|| {
        vakint::stages::lower(&vakint, &vakint_settings(2), vakint::stages::StageInput::Direct(&pair), &options)
    });
    match result {
        Err(_) => Ok(()),
        Ok((capture, stats)) => Err(eyre!(
            "the staged direct twin accepted the pinched analytic term: {} rows, outcomes {:?}",
            capture.size().rows,
            stats.dispositions.iter().map(|d| d.outcome).collect::<Vec<_>>()
        )),
    }
}

/// Review 8 finding 7: census events are attributed to their owner scope;
/// nested scopes own their own events; the plain sum is unchanged.
#[test]
fn census_events_carry_their_owner() -> Result<()> {
    use super::strict::{self, Owner};
    let _ = strict::take_census_by_owner();
    strict::route("owner_test_root");
    strict::with_owner(Owner::Child, || {
        strict::route("owner_test_child");
        strict::with_owner(Owner::Capture, || strict::route("owner_test_capture"));
        strict::route("owner_test_child");
    });
    let owned = strict::take_census_by_owner();
    ensure!(owned.get("root").and_then(|m| m.get("route:owner_test_root")) == Some(&1), "{owned:?}");
    ensure!(owned.get("child").and_then(|m| m.get("route:owner_test_child")) == Some(&2), "{owned:?}");
    ensure!(owned.get("capture").and_then(|m| m.get("route:owner_test_capture")) == Some(&1), "{owned:?}");
    ensure!(strict::take_census().is_empty(), "the owned take did not reset the census");
    Ok(())
}

// ---------------------------------------------------------------- the record capture point (lane-sink cp)

/// The factorised pipeline's switch (the main profile's
/// `GAMMALOOP_UNCONTRACTED_NUMERATOR=on:root,child,ir-hard`).
fn records_on() -> super::uncontracted::Switch {
    super::uncontracted::Switch::parse(Some("on:root,child,ir-hard")).expect("switch")
}

/// The capture point on the factorised pipeline: a claimed root's
/// remainders are captured at their record call (vakint's staged factorised
/// entry: contraction, tensor reduction, lowering in vakint), one per
/// ordinary remainder (R16), every one through the hook `record`; a
/// one-loop remainder (a loop-free cut) comes back as a Local remnant exact
/// through D−2; the reconstruction equals the plain value exactly; vakint's
/// per-record stage times are recorded.
#[test]
fn cp_root_records_are_captured_at_the_record_call_and_reconstruct_exactly() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let root = one_loop()?;
    super::uncontracted::with_switch(records_on(), || -> Result<()> {
        for depth in [1, 2, 3] {
            let (plain, rebuilt, harvest) = both(&root, &vakint, depth)?;
            let captured = &harvest.roots[0];
            ensure!(!captured.terms.is_empty(), "depth {depth}: nothing captured");
            ensure!(
                captured.terms.iter().all(|t| t.hook == "record"),
                "depth {depth}: hooks {:?}",
                captured.terms.iter().map(|t| t.hook).collect::<Vec<_>>()
            );
            ensure!(
                captured.stats.ordinary_terms >= 1 && captured.stats.ordinary_terms == captured.stats.boundary_terms,
                "depth {depth}: ordinary {} dispositions {}",
                captured.stats.ordinary_terms,
                captured.stats.boundary_terms
            );
            let lowered = captured.lowered.as_ref().expect("captured");
            ensure!(
                lowered.remnant().counts.keys().all(|r| *r == RemnantReason::Local),
                "depth {depth}: non-Local remnant"
            );
            ensure!(captured.stats.fc_contract_s >= 0.0 && captured.stats.fc_lower_s > 0.0, "no stage times");
            ensure!((&plain - &rebuilt).expand().is_zero(), "depth {depth}: plain {plain} != rebuilt {rebuilt}");
        }
        Ok(())
    })
}

/// The capture point at two loops (a background root with child insertions:
/// `ct:` certificates, rows captured), reconstructed exactly.
#[test]
fn cp_two_loop_background_root_records_reconstruct_exactly() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let vakint = Vakint::new()?;
        let root = background(include_str!("testdata/l2-d0.dot"))?;
        super::uncontracted::with_switch(records_on(), || -> Result<()> {
            let (plain, rebuilt, harvest) = both(&root, &vakint, 2)?;
            let captured = &harvest.roots[0];
            ensure!(captured.terms.iter().any(|t| t.loops >= 2), "no two-loop record captured: {:?}", captured.terms);
            ensure!(captured.terms.iter().all(|t| t.hook == "record"));
            ensure!(captured.stats.ordinary_terms == captured.stats.boundary_terms);
            ensure!((&plain - &rebuilt).expand().is_zero(), "plain {plain} != rebuilt {rebuilt}");
            Ok(())
        })
    })
}

/// A claimed root's remainder outside the record route (the factorised
/// switch off) is refused: one route per term.
#[test]
fn cp_a_root_remainder_off_the_record_route_is_refused() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let root = one_loop()?;
    sink::mark_validated_for_tests();
    let refused = super::uncontracted::with_switch(super::uncontracted::Switch::OFF, || {
        in_strict_scope(|| capture_roots(request("test/cp-off", 1), || root.evaluate(&vakint)))
    });
    expect_refusal(refused, &["R"])
}
