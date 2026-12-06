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
    stages::{LowerOptions, RemnantPolicy, RemnantReason},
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
        self, EnvSnapshot, SinkRequest,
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
    }
}

/// The skeleton-mode environment of the strict ladder profile (DB context
/// 10 / `ladder-strict.env` after the forced switches).
fn strict_env() -> EnvSnapshot {
    EnvSnapshot(
        [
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

/// The one-loop gluon self-energy of [`one_loop`], colour factored.
fn one_loop_diagram() -> Result<feynkit_graph::FeynmanDiagram> {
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
    colour_factored(&diagram)
}

/// The one-loop gluon self-energy (every root term a tree cut, K1 or I).
fn one_loop() -> Result<Root> {
    let model = load_generic_model("sm");
    let graph = one_loop_diagram()?.to_gamma_loop_graph(None, true)?;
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
    let mark = sink::captures_pushed();
    let (immediate, harvest) = in_strict_scope(|| {
        capture_roots(request("test/root", depth), || root.evaluate(vakint))
    })?;
    ensure!(harvest.roots.len() == 1, "{} roots claimed", harvest.roots.len());
    // R-store: every capture moves the thread's deferred-part mark
    let terms = harvest.roots.iter().map(|r| r.terms.len() as u64).sum::<u64>();
    ensure!(
        sink::captures_pushed() - mark == terms,
        "the deferred-part mark moved {} for {terms} captured terms",
        sink::captures_pushed() - mark
    );
    ensure!(
        harvest.roots[0].immediate == immediate,
        "the returned value is the root's immediate part"
    );
    let rebuilt = reconstructed(vakint, &harvest, depth)?;
    Ok((plain, rebuilt, harvest))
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
    // the main profile with the quotient kind (lane quotient; F15) passes too
    let mut main = strict_env();
    main.0.insert("GAMMALOOP_UNCONTRACTED_NUMERATOR".into(), "on:root,child,ir-hard,quotient".into());
    sink::validate_env_snapshot(&main)?;
    let offending: &[(&str, Option<&str>)] = &[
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

/// U3 (I1, I3; R8 since F20): under a request a row entry runs immediately
/// with the request suspended (the same value as without a request; the
/// request is back after it), and every top-level entry other than the
/// claimed root is refused, naming the entry.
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
    let terms = root.plan.physical_uv_terms_by_loops(&root.graph, &root.model, &vakint, &settings, 2)?;
    let bare = super::integrate_propagator(&root.graph, &root.model, &vakint, &settings, 2)?;
    // lane-rows: the record row of a two-point graph is a row entry too
    let evaluator = super::PropagatorInsertionEvaluator::new(settings.clone());
    let diagram = one_loop_diagram()?;
    let row = evaluator.two_point_row(&diagram, &vakint, 2, super::GluonRowProjection::Both)?;
    under(&|| {
        let inside = root.plan.physical_uv_terms_by_loops(&root.graph, &root.model, &vakint, &settings, 2)?;
        ensure!(inside == terms, "physical_uv_terms_by_loops under a request differs");
        let inside = super::integrate_propagator(&root.graph, &root.model, &vakint, &settings, 2)?;
        ensure!(inside == bare, "integrate_propagator under a request differs");
        let inside = evaluator.two_point_row(&diagram, &vakint, 2, super::GluonRowProjection::Both)?;
        ensure!(inside == row, "two_point_row under a request differs");
        ensure!(sink::refuse_if_requested("row").is_err(), "the request is back after the row entries");
        Ok(())
    })?;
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

// ---------------------------------------------------------------- U6

// ---------------------------------------------------------------- U7

/// U7: a request outside the strict scope is refused; so is a nested request.
#[test]
fn u7_capture_roots_needs_the_strict_scope() -> Result<()> {
    sink::mark_validated_for_tests();
    expect_refusal(capture_roots(request("test/u7", 1), || Ok(())), &["strict scope"])?;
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

// ---------------------------------------------------------------- K2 (T1a at GL level)

// ---------------------------------------------------------------- U9, U10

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

/// RustRed's value-neutral resource and progress controls
/// (`delta_store::VALUE_NEUTRAL_RUSTRED_CONTROLS`) pass the start-up check,
/// each alone and all together, at the values their users set; a diagnostic
/// name next to them, also one with their `REPLAY` word, is still refused.
#[test]
fn value_neutral_rustred_controls_are_admitted() -> Result<()> {
    let controls = [
        ("RUSTRED_REPLAY_MEMORY_GB", "48"),
        ("RUSTRED_REPLAY_POINTS", "4096"),
        ("RUSTRED_P_RELEASE_PROGRAMS_BY_PHASE", "1"),
        ("RUSTRED_REPLAY_PROGRESS", "0"),
    ];
    ensure!(
        controls.map(|(name, _)| name) == crate::uv::delta_store::VALUE_NEUTRAL_RUSTRED_CONTROLS,
        "the test covers exactly the admitted list"
    );
    let mut all = strict_env();
    for (name, value) in controls {
        let mut env = strict_env();
        env.0.insert(name.into(), value.into());
        sink::validate_env_snapshot(&env)?;
        all.0.insert(name.into(), value.into());
    }
    sink::validate_env_snapshot(&all)?;
    for name in [
        "RUSTRED_REPLAY_DUMP",
        "RUSTRED_REPLAY_CHECK",
        "RUSTRED_REPLAY_MEMORY_GB_CHECK",
        "VAKINT_ALGEBRA_CHECK",
        "BETA_RUSTRED_DUMP_DIR",
    ] {
        let mut env = all.clone();
        env.0.insert(name.into(), "1".into());
        expect_refusal(sink::validate_env_snapshot(&env), &[name])?;
    }
    Ok(())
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
        function!(symbolica::atom::Symbol::LOG, parse("M2")),
    ] {
        let result = sink::check_atom_for_tests(&bad, eps, false);
        ensure!(result.is_err(), "{bad} passed the capture check");
        expect_refusal(result, &["R10"])?;
    }
    // a tensor placeholder and colour symbols pass
    sink::check_atom_for_tests(&parse("vakint::fc_tensor_0123456789abcdef*cA"), eps, false)?;
    // the root's own external (test helper: p(2)) passes
    sink::check_atom_for_tests(&parse("cA/dot(p(2),p(2))^2"), eps, false)?;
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

/// Every deferred site is a key of vakint's census (`route_census::SITES`),
/// and the pooled stage d) keys and BOUND's keys are deferred.
#[test]
fn deferred_sites_are_vakint_census_keys() {
    let keys: std::collections::BTreeSet<&str> = vakint::p_integral::route_census::SITES
        .iter()
        .map(|(key, _)| *key)
        .collect();
    for key in sink::DEFERRED_SITES {
        assert!(keys.contains(key), "{key} is no vakint census key");
    }
    for key in keys.iter().filter(|key| {
        key.contains("vakint_p_pool")
            || key.contains("vakint_p_batch")
            || key.contains("vakint_p_bounded")
            || key.contains("vakint_p_zero_sector")
    }) {
        assert!(sink::DEFERRED_SITES.contains(key), "{key} is not deferred");
    }
}

/// g133 (lane wf46): vakint's joint-form finalisation key
/// `route:vakint_finalize_joint` is not a deferred site, so R2 admits a
/// capture call in which it is counted, as it has since vakint replaced
/// `fallback:vakint_finalize_joint_expansion` (lane vsr-d, 26 November);
/// the stale key is gone from the list. Every listed key (the factored
/// form, the pooled and bounded stage d) keys among them) counted alone
/// inside a capture call is refused, naming it.
#[test]
fn a_joint_form_finalisation_inside_a_capture_call_passes_r2() -> Result<()> {
    const JOINT: &str = "route:vakint_finalize_joint";
    ensure!(!sink::DEFERRED_SITES.contains(&JOINT), "{JOINT} is deferred");
    ensure!(
        !sink::DEFERRED_SITES.contains(&"fallback:vakint_finalize_joint_expansion"),
        "the stale key is still deferred"
    );
    ensure!(
        vakint::p_integral::route_census::SITES.iter().any(|(key, _)| *key == JOINT),
        "{JOINT} is no vakint census key"
    );
    let before: BTreeMap<&'static str, u64> =
        [(JOINT, 2), ("route:vakint_finalize_factored", 3)].into_iter().collect();
    let mut after = before.clone();
    *after.get_mut(JOINT).unwrap() += 1;
    sink::check_no_deferred_sites_for_tests(&before, &after)?;
    let first: BTreeMap<&'static str, u64> = [(JOINT, 1)].into_iter().collect();
    sink::check_no_deferred_sites_for_tests(&BTreeMap::new(), &first)?;
    for key in sink::DEFERRED_SITES {
        let mut after = after.clone();
        *after.entry(*key).or_insert(0) += 1;
        expect_refusal(
            sink::check_no_deferred_sites_for_tests(&before, &after),
            &[*key, "inside the capture call", "R2"],
        )?;
    }
    Ok(())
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

/// vakint's staged DIRECT twin on the same term under `capture_only` must
/// refuse (an analytic weight is not capturable), never record
/// `Zero(Scaleless)`. EXPECTED RED on this branch (review 8 finding 6: the
/// staged twin lowers first and classifies the weight only after a decline,
/// vakint `massive.rs` ~2783); the fix is review 3 finding 2 on
/// `beta/vakint-stages-r3`, merged after this round. The sink does not call
/// this twin (K2 enters through the boundary, K1 through the closure flush),
/// so the sink's own behaviour is the previous test.
#[test]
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
            ensure!(captured.terms.iter().all(|t| t.hook == "record" || t.hook == "ir"));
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

/// The capture point of a claimed root's IR corrections (lane-sink cp, the
/// linear form): two-loop background roots with IR corrections; the IR hard
/// records are captured through vakint's staged linear entry (hook `ir`,
/// every block carrying its soft-side coefficient C_j), nothing of an IR
/// correction with records stays immediate, and the reconstruction equals
/// the plain value exactly.
#[test]
fn cp_ir_hard_records_are_captured_in_linear_form_and_reconstruct_exactly() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let vakint = Vakint::new()?;
        let mut ir_captured = 0;
        for dot in [include_str!("testdata/l2-d0.dot"), include_str!("testdata/l2-d8.dot")] {
            let root = background(dot)?;
            super::uncontracted::with_switch(records_on(), || -> Result<()> {
                let (plain, rebuilt, harvest) = both(&root, &vakint, 2)?;
                let captured = &harvest.roots[0];
                ir_captured += captured.terms.iter().filter(|t| t.hook == "ir").count();
                ensure!(
                    captured.stats.ir_records_captured as usize
                        == captured.terms.iter().filter(|t| t.hook == "ir").count(),
                    "IR records counted {} vs captured terms",
                    captured.stats.ir_records_captured
                );
                // the per-term receipt (review 16 note): a term with rows states its
                // whole bound, never above the remnant's
                for t in &captured.terms {
                    ensure!(t.size.rows == 0 || t.exact_through_bound.is_some(), "a term with rows and no bound: {t:?}");
                    if let (Some(all), Some(remnant)) = (t.exact_through_bound, t.remnant_exact_through) {
                        ensure!(all <= remnant, "term bound {all} above its remnant's {remnant}: {t:?}");
                    }
                }
                ensure!((&plain - &rebuilt).expand().is_zero(), "{}: plain {plain} != rebuilt {rebuilt}", root.graph.name);
                Ok(())
            })?;
        }
        ensure!(ir_captured >= 1, "no IR hard record was captured in the two-loop background roots");
        Ok(())
    })
}

/// Negative control of the test above (sensitivity of the capture check to
/// the IR records): with every IR record's capture dropped after lowering
/// (test-only hook `TEST_DROP_IR_CAPTURES`, no production switch) the
/// reconstruction must DIFFER from the plain value on a root whose IR records
/// contribute, so a sink that silently lost them would be caught.
#[test]
fn cp_dropping_the_ir_records_breaks_the_reconstruction() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let vakint = Vakint::new()?;
        let mut differing = vec![];
        for dot in [include_str!("testdata/l2-d0.dot"), include_str!("testdata/l2-d8.dot")] {
            let root = background(dot)?;
            super::uncontracted::with_switch(records_on(), || -> Result<()> {
                sink::TEST_DROP_IR_CAPTURES.with(|drop| drop.set(true));
                let result = both(&root, &vakint, 2);
                sink::TEST_DROP_IR_CAPTURES.with(|drop| drop.set(false));
                let (plain, rebuilt, harvest) = result?;
                ensure!(
                    harvest.roots[0].terms.iter().all(|t| t.hook != "ir"),
                    "an IR record was captured although the hook drops them"
                );
                if !(&plain - &rebuilt).expand().is_zero() {
                    differing.push(root.graph.name.clone());
                }
                Ok(())
            })?;
        }
        ensure!(!differing.is_empty(), "dropping every IR record's capture left both reconstructions equal to plain");
        Ok(())
    })
}

/// Review 16 finding 1 (R16-1): an exact factor whose constant terms cancel
/// inside a reciprocal is valued after normalisation. The reviewer's fixture:
/// vakint's q-L3-root-q_L3_03-id4 record with its second child (vertex 3)
/// relabelled as a surrogate one-loop hole (N = 1, j = 0, declared exact
/// through ε^0 at depth 2) and its ε^-1 moved from the coefficient to the
/// tensor factor (product unchanged); the exact child at vertex 0 is written
/// once as `c·ε/((1+u)(1−1/(1+u)))` and once as `c·ε/u`, `u = (4−D)/2`, both
/// equal to `c`. Both spellings must give `ct@0:exact(-1)`, a lowered bound
/// of −2 and a REFUSAL by the strict bucket (FinalizeOptions(−1), stated
/// inputs); the two completions of the hole (its factor, and its factor times
/// 1 + ε², which agree through the declared order 0) give K values that differ
/// in the simple pole — so the refusal is required — and each completion's K
/// is the same in both spellings.
#[test]
fn r16_1_a_reciprocal_whose_constant_terms_cancel_is_valued_exactly() -> Result<()> {
    use vakint::stages::{FinalizeOptions, InputCertificate, InputValidity, StageInput};
    test_initialise()?;
    let vakint = Vakint::new()?;
    // the record route's notation (factorised closures carry dot products)
    let settings = VakintSettings { use_dot_product_notation: true, ..vakint_settings(2) };
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../vakint/src/p_integral/stages/fixtures/factorized/q-L3-root-q_L3_03-id4.record.txt"
    );
    let text = std::fs::read_to_string(path)?;
    for line in ["depth\t1\n", "vertex\t3\trule=ct:edges-7-8\t1\n"] {
        ensure!(text.contains(line), "fixture changed: no line {line:?}");
    }
    let text = text
        .replace("depth\t1\n", "depth\t2\n")
        .replace("vertex\t3\trule=ct:edges-7-8\t1\n", "vertex\t3\trule=ins:scalar_insertion_0\t1\n");
    let mut record = vakint::p_integral::factorized::FactorizedNumerator::from_text(&text)?;
    let epsilon = symbol!("gammalooprs::ε");
    let eps = Atom::var(epsilon);
    let (ct, hole) = (
        record.insertions.iter().position(|i| i.vertex == 0).ok_or_else(|| eyre!("no insertion at vertex 0"))?,
        record.insertions.iter().position(|i| i.vertex == 3).ok_or_else(|| eyre!("no insertion at vertex 3"))?,
    );
    record.insertions[hole].coefficient = (&record.insertions[hole].coefficient * &eps).expand();
    // lane-rows2: the hole in the owner's static form, ε^(-1) C × (the fixture's
    // ε-free factor), C a static scalar of series 1 exact through ε^0 (the
    // certificate reads the hole from the scalar's data, review 15 finding 1)
    let fixture_hole = record.insertions[hole].factor.clone();
    record.insertions[hole].factor = super::insertions::static_scalar(&eps.pow(Atom::num(-1)), 0)? * &fixture_hole;
    ensure!(!record.insertions[hole].coefficient.contains_symbol(epsilon), "the hole coefficient kept its ε");
    let prefactor = record.prefactor.total();
    let holes = [(3usize, 1usize, 0usize)];
    let u = (Atom::num(4) - Atom::var(record.dimension)) / Atom::num(2);
    let hidden = (Atom::num(1) - Atom::num(1) / (Atom::num(1) + &u)) * (Atom::num(1) + &u);
    let old_ct = record.insertions[ct].coefficient.clone();
    // the hole's explicit value (the completions below are lowered as exact inputs)
    let old_hole = eps.pow(Atom::num(-1)) * &fixture_hole;
    let lower = |record: &vakint::p_integral::factorized::FactorizedNumerator, certificate: InputCertificate| {
        let mut options = LowerOptions::default();
        options.inputs = InputValidity::PerInput(vec![certificate]);
        options.remnant = RemnantPolicy::capture_only().allowing(RemnantReason::Local);
        vakint::stages::lower(
            &vakint,
            &settings,
            StageInput::FactorizedClosure { records: std::slice::from_ref(record), prefactors: std::slice::from_ref(&prefactor) },
            &options,
        )
        .map(|(capture, _)| capture)
    };
    let strict = |capture| {
        vakint::stages::reduce_and_finalize_bucket(
            &vakint,
            &settings,
            [Ok(capture)],
            &Default::default(),
            &FinalizeOptions::new(-1).requiring_stated_inputs(),
        )
        .map(|output| output.series.truncated(-1).to_atom())
    };
    let mut ks = vec![];
    for (name, spelling) in [("hidden", hidden), ("simple", u.clone())] {
        let mut spelled = record.clone();
        spelled.insertions[ct].coefficient = &old_ct * &eps / &spelling;
        spelled.validate()?;
        let (certificate, shown) = sink::record_certificate(&spelled, &prefactor, epsilon, 2, &holes, "test")?;
        ensure!(shown == "ct@0:exact(-1) hole@3(N=1,j=0):truncated(-1,0)", "{name} spelling: {shown}");
        let capture = lower(&spelled, certificate)?;
        ensure!(capture.exact_through_bound() == Some(-2), "{name}: lowered bound {:?}", capture.exact_through_bound());
        match strict(capture) {
            Ok(k) => return Err(eyre!("{name}: the strict bucket admitted the pole: {k}")),
            Err(error) => ensure!(
                error.to_string().contains("exact only through order -2"),
                "{name}: refused for another reason: {error}"
            ),
        }
        // the two completions of the hole: agree through its declared order 0
        let mut k = vec![];
        for completion in [old_hole.clone(), &old_hole * (Atom::num(1) + eps.pow(Atom::num(2)))] {
            let mut completed = spelled.clone();
            completed.insertions[hole].factor = completion;
            k.push(strict(lower(&completed, InputCertificate::Exact)?)?);
        }
        ensure!(!(&k[0] - &k[1]).expand().is_zero(), "{name}: both completions give the same K");
        ks.push(k);
    }
    for c in 0..2 {
        ensure!((&ks[0][c] - &ks[1][c]).expand().is_zero(), "completion {c}: K differs between the spellings");
    }
    // outside the class: refused, never valued
    let x = Atom::var(symbol!("gammalooprs::r16_x"));
    for (bad, why) in [
        (eps.pow(Atom::num(1) / Atom::num(2)), "not an integer power"),
        (x.pow(&eps), "not an integer power"),
        (function!(symbol!("gammalooprs::r16_f"), &eps), "inside a function"),
    ] {
        let error = sink::record_certificate(&record, &bad, epsilon, 2, &holes, "test")
            .err()
            .ok_or_else(|| eyre!("the prefactor {bad} was valued"))?;
        ensure!(format!("{error:#}").contains(why), "{bad}: {error:#}");
    }
    Ok(())
}

/// Review 16 finding 12: BOTH linear IR callbacks (the plain route's
/// `evaluate_validated_closure_linear`, the capture route's
/// `capture_record_linear`) reach `ir_structure_coefficient`, whose restored
/// input is guarded BEFORE `finish_tensor`: a structure carrying vakint's
/// backend dummy inside a slot payload (`Q(1, mink(D, dot_dummy_ind(7)))`,
/// multiplied on by a test hook) fails the diagram with error:value_dummy
/// on each route (a hard error, not a decline).
#[test]
fn r16_12_a_dummy_in_a_linear_ir_callback_structure_fails_on_both_routes() -> Result<()> {
    with_production_piece_limit(|| -> Result<()> {
        test_initialise()?;
        let vakint = Vakint::new()?;
        let root = background(include_str!("testdata/l2-d0.dot"))?;
        let slot = Minkowski {}.new_rep(GS.dim).to_symbolic([S.dot_dummy_ind(Atom::num(7))]);
        let factor = function!(GS.emr_mom, 1, slot);
        let refused = |what: &str, result: Result<String>| -> Result<()> {
            match result {
                Ok(value) => Err(eyre!("{what}: the dummy must fail the diagram, got {value}")),
                Err(error) => {
                    let text = format!("{error:#}");
                    ensure!(
                        text.contains("error:value_dummy") && text.contains("linear IR callback"),
                        "{what}: not the callback guard: {text}"
                    );
                    Ok(())
                }
            }
        };
        super::uncontracted::with_switch(records_on(), || -> Result<()> {
            let plain = super::evaluate::with_structure_factor(factor.clone(), || {
                in_strict_scope(|| root.evaluate(&vakint)).map(|value| value.to_string())
            });
            refused("plain route", plain)?;
            sink::mark_validated_for_tests();
            let captured = super::evaluate::with_structure_factor(factor.clone(), || {
                in_strict_scope(|| capture_roots(request("test/r16-12", 2), || root.evaluate(&vakint)))
                    .map(|(value, _)| value.to_string())
            });
            refused("capture route", captured)
        })
    })
}

/// R-quotient (F15): inside the R* of a decorated IR quotient (kind
/// quotient, the soft side C_j) nothing is captured: the capture entries'
/// guard refuses there and admits outside.
#[test]
fn r_quotient_no_capture_inside_a_decorated_quotient() -> Result<()> {
    let main = super::uncontracted::Switch::parse(Some("on:root,child,ir-hard,quotient")).expect("switch");
    super::uncontracted::with_switch(main, || {
        sink::refuse_in_quotient_scope("outside")?;
        let inside = super::uncontracted::scoped(super::uncontracted::Scope::Quotient, || {
            sink::refuse_in_quotient_scope("inside")
        });
        expect_refusal(inside, &["R-quotient", "decorated IR quotient"])
    })
}

/// F20 (R8): under a capture request a row entry runs with the
/// request lifted (a row entry passes R8 inside it, the request is back
/// after it), and is refused when it pushes a deferred part.
#[test]
fn f20_row_entry_under_a_request_runs_suspended_and_refuses_captures() -> Result<()> {
    sink::mark_validated_for_tests();
    let ((), _harvest) = in_strict_scope(|| capture_roots(request("test/f18", 1), || {
        ensure!(sink::refuse_if_requested("row").is_err(), "a row entry under the request is refused (R8)");
        sink::immediate_row("unit", || sink::refuse_if_requested("row"))?;
        ensure!(sink::refuse_if_requested("row").is_err(), "the request is restored after the normalisation");
        expect_refusal(
            sink::immediate_row("unit", || {
                sink::note_capture_pushed_for_tests();
                Ok(())
            }),
            &["R8", "deferred part"],
        )?;
        ensure!(sink::refuse_if_requested("row").is_err(), "the request is restored after a refusal");
        Ok(())
    }))?;
    Ok(())
}

// ---------------------------------------------------------------- rule D (R12) at four loops (lane-sink2)

/// A capture of one massive-closure bubble (one loop, closing line on p,
/// power 2, numerator `dot(k(1),p(1))^2`) lowered by vakint's staged direct
/// entry at `depth`: one terminal context whose ε depth is `depth`, exact
/// through ε^(depth − 3) (leading pole ε^-2 of the closed bubble).
fn bubble_capture(vakint: &Vakint, depth: i64) -> Result<vakint::stages::LoweredCapture> {
    let closure = MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse("M2"),
        power: 2,
    };
    let input = vakint::p_integral::DirectClosureInput {
        topology: parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(1,2),p(1)-k(1),0,1))"),
        numerator: parse("dot(k(1),p(1))^2"),
        routing: vec![(parse("k(1)"), parse("k(1)")), (parse("p(1)"), parse("p(1)"))],
    };
    let pair = [(closure, input)];
    let mut options = LowerOptions::default();
    options.remnant = RemnantPolicy::capture_only();
    let (capture, _) = in_strict_scope(|| {
        vakint::stages::lower(vakint, &vakint_settings(depth), vakint::stages::StageInput::Direct(&pair), &options)
    })?;
    ensure!(capture.size().contexts == 1, "one context, got {:?}", capture.size());
    Ok(capture)
}

/// Rule D (R12) on the root's ONE accumulated capture (the four-loop
/// finding, INBOX line 96: c 145, Q 29, … "context(s) merged at different
/// depths"): the same terminal context arriving from two terms at different
/// ε depths is ADMITTED while the merged capture stays exact through ε^-1 —
/// the merged bound is the smaller of the two, the lowering is counted in
/// the root's merge report, and the merge does not depend on the order.
#[test]
fn rule_d_admits_a_depth_lowered_merge_exact_through_the_pole_part() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let shallow = bubble_capture(&vakint, 2)?;
    let deep = bubble_capture(&vakint, 4)?;
    ensure!(shallow.exact_through_bound() == Some(-1), "shallow bound {:?}", shallow.exact_through_bound());
    ensure!(deep.exact_through_bound() == Some(1), "deep bound {:?}", deep.exact_through_bound());
    let mut fingerprints = Vec::new();
    for (first, second) in [(&deep, &shallow), (&shallow, &deep)] {
        let mut root = None;
        let mut merge = vakint::stages::MergeReport::default();
        sink::absorb_into(&mut root, first.clone(), &mut merge, "test")?;
        let report = sink::absorb_into(&mut root, second.clone(), &mut merge, "test")?;
        ensure!(report.depth_lowered == 1, "one context lowered: {report:?}");
        ensure!(merge.depth_lowered == 1, "the root's merge report counts it: {merge:?}");
        let merged = root.expect("merged capture");
        ensure!(merged.exact_through_bound() == Some(-1), "merged bound {:?}", merged.exact_through_bound());
        fingerprints.push(merged.fingerprint());
    }
    ensure!(fingerprints[0] == fingerprints[1], "the merge depends on the order");
    Ok(())
}

/// Rule D (R12), the case it must still refuse: a part whose certificate
/// does not reach ε^-1 (here lowered one order too shallow, exact only
/// through ε^-2) merged into a deeper capture of the same context leaves the
/// root's capture short of the pole part — refused, naming the bound. (The
/// record capture refuses such a part already at its own capture; this is
/// the merge's own statement.)
#[test]
fn rule_d_refuses_a_merge_left_short_of_the_pole_part() -> Result<()> {
    test_initialise()?;
    let vakint = Vakint::new()?;
    let short = bubble_capture(&vakint, 1)?;
    let deep = bubble_capture(&vakint, 4)?;
    ensure!(short.exact_through_bound() == Some(-2), "short bound {:?}", short.exact_through_bound());
    let mut root = None;
    let mut merge = vakint::stages::MergeReport::default();
    sink::absorb_into(&mut root, deep, &mut merge, "test")?;
    expect_refusal(
        sink::absorb_into(&mut root, short, &mut merge, "test"),
        &["exact only through ε^-2", "R12, rule D"],
    )?;
    Ok(())
}

// ---------------------------------------------------------------- review 13 finding 2 (producer valuation in D)

/// The certificate of a record whose exact `ct:` insertion carries its pole
/// spelled in the dimension, `1/ε = −2/(D − 4)` (review 13 finding 2), is the
/// same as with the pole spelled in ε: the producer continues `D → 4 − 2ε`
/// before valuing (it read order 0 before, and a bucket then accepted a wrong
/// simple pole). D inside a function that is not a representation slot is a
/// hard error.
#[test]
fn r13_2_an_insertion_pole_written_in_d_is_valued_like_its_eps_spelling() -> Result<()> {
    test_initialise()?;
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../vakint/src/p_integral/stages/fixtures/factorized/Q-L2-ir-hard0-Q_L2_01-id4.record.txt"
    );
    let record = vakint::p_integral::factorized::FactorizedNumerator::from_text(&std::fs::read_to_string(path)?)?;
    let epsilon = symbol!("gammalooprs::ε");
    let prefactor = Atom::num(1);
    let (_, shown) = sink::record_certificate(&record, &prefactor, epsilon, 4, &[], "test")?;
    ensure!(shown == "ct@0:exact(-1)", "ε spelling: {shown}");
    // the same exact value with the pole written in D
    let d = Atom::var(record.dimension);
    let in_d = Atom::num(-2) / (&d - Atom::num(4));
    let mut written_in_d = record.clone();
    written_in_d.insertions[0].coefficient = (&record.insertions[0].coefficient * Atom::var(epsilon) * &in_d).expand();
    ensure!(
        !written_in_d.insertions[0].coefficient.contains_symbol(epsilon),
        "the rewritten coefficient still has an explicit ε"
    );
    let (_, shown_d) = sink::record_certificate(&written_in_d, &prefactor, epsilon, 4, &[], "test")?;
    ensure!(shown_d == shown, "D spelling: {shown_d} (ε spelling {shown})");
    // a rational prefactor in D: 1/(D − 1) has valuation 0, −2/(D − 4) = 1/ε valuation −1
    let (_, shown_r) = sink::record_certificate(&record, &(Atom::num(1) / (&d - Atom::num(1))), epsilon, 4, &[], "test")?;
    ensure!(shown_r == shown, "1/(D-1) prefactor: {shown_r}");
    let (_, shown_p) = sink::record_certificate(&record, &in_d, epsilon, 4, &[], "test")?;
    ensure!(shown_p == format!("prefactor:exact(-1) {shown}"), "-2/(D-4) prefactor: {shown_p}");
    // D inside a non-representation function: refused, not valued
    let mut opaque = record.clone();
    opaque.insertions[0].coefficient =
        &record.insertions[0].coefficient * function!(symbol!("gammalooprs::r13_opaque"), &d);
    let error = sink::record_certificate(&opaque, &prefactor, epsilon, 4, &[], "test")
        .err()
        .ok_or_else(|| eyre!("D inside an opaque function was valued"))?;
    ensure!(format!("{error:#}").contains("inside a function"), "{error:#}");
    Ok(())
}

/// Review 15 finding 1 (lane-rows2, the static insertion form): a hole's
/// certificate is read from its static scalars' DATA (valuation −p + val(S),
/// exact through the scalar's order); ε beside the scalar (a non-exact tensor)
/// and a summand without its static scalar are refused.
#[test]
fn hole_certificates_come_from_the_static_scalar_data() {
    use crate::utils::GS;
    use symbolica::atom::Atom;
    let eps = Atom::var(GS.dim_epsilon);
    let ca = Atom::var(symbolica::symbol!("gammalooprs::test_hole_cA"));
    let t = Atom::var(symbolica::symbol!("gammalooprs::test_hole_T"));
    let c0 = super::insertions::static_scalar(&(&ca / &eps + Atom::num(1) + &eps), 4).unwrap();
    let c1 = super::insertions::static_scalar(&(&eps * &ca), 4).unwrap();
    let read = |factor: &Atom| super::sink::hole_certificate(factor, GS.dim_epsilon, "test");
    assert_eq!(read(&((&c0 + &c1) * &t)).unwrap(), (-1, 4));
    assert_eq!(read(&(&c1 * &t)).unwrap(), (1, 4));
    assert!(read(&(&c0 * (&t + &eps))).is_err(), "ε in the tensor beside a static scalar");
    assert!(read(&(&ca / &eps * &t)).is_err(), "a hole summand without its static scalar");
}
