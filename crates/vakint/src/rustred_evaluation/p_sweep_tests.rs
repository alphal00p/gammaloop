//! The sweep route of the p requests against the p library's tables: exactly
//! equal values, the units and right-hand sides it forms, the campaign
//! packages and their results, and the refusals.

use std::path::Path;

use symbolica::atom::{Atom, AtomCore, Symbol};

use super::super::p_integral::{
    FoldMode, last_stats, reduce_requests_folded, reduce_requests_unfolded,
};
use super::*;
use crate::p_integral::compare::tag_basis_difference;
use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode, RustRedPSweepCache, RustRedPSweepData, RustRedPSweepSettings, Vakint,
};

fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap()
}

/// RustRed alone, masters retained, the sweep by `policy` up to `limit`
/// core-hours.
fn settings(policy: RustRedPSweepPolicy, limit: f64, directory: Option<&Path>) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Retain,
            },
        )]),
        form_exe_path: "/the-sweep-must-not-call-form".into(),
        integral_normalization_factor: LoopNormalizationFactor::GScheme,
        use_dot_product_notation: true,
        n_cores: 1,
        rustred_p_sweep: RustRedPSweepSettings {
            policy,
            cost_limit_core_hours: limit,
            campaign_directory: directory.map(Path::to_path_buf),
            accept_uncertified: false,
            // Hermetic: no stored data of the test machine, nothing kept.
            data: RustRedPSweepData::Disabled,
            cache: RustRedPSweepCache::Disabled,
            min_loops: 0,
            require_data: false,
            node_policy: Default::default(),
            package_first: false,
            zero_sector_drop: false,
            pbatch: None,
            memory_bound: None,
        },
        ..VakintSettings::default()
    }
}

fn epsilon(settings: &VakintSettings) -> Symbol {
    vk_symbol!(&settings.epsilon_symbol)
}

/// `a - b` is an exact zero in the tag basis, and `a` is not.
fn assert_equal(a: &Atom, b: &Atom, what: &str) {
    let difference = tag_basis_difference(a, b, epsilon(&VakintSettings::default())).unwrap();
    assert!(difference.is_empty(), "{what}: {difference:?}");
    assert!(
        !a.is_zero(),
        "{what}: the value is zero, nothing was compared"
    );
}

/// `input` by the tables and, with the policy `Always`, by the sweep: exactly
/// equal, and each route did the work alone.
fn assert_always_equals_tables(engine: &Vakint, input: &str) {
    let atom = parse(input);
    let tables = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Off, 1.0, None),
            atom.as_view(),
        )
        .unwrap();
    let stats = last_stats();
    assert!(
        stats.reductions > 0 && stats.sweeps == 0,
        "{input}: {stats:?}"
    );
    let swept = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Always, f64::INFINITY, None),
            atom.as_view(),
        )
        .unwrap();
    let stats = last_stats();
    assert!(
        stats.reductions == 0 && stats.sweeps > 0,
        "{input}: {stats:?}"
    );
    assert_equal(&swept, &tables, input);
}

/// Spectators (a symbol, a power of it, an epsilon-rational factor) and two
/// topologies of one loop count: one sweep per top presentation, one
/// right-hand side per folded channel (spectator and scale power), the
/// epsilon-rational factors inside the coefficients.
#[test]
fn swept_spectators_share_one_sweep_per_topology() {
    let engine = Vakint::new().unwrap();
    let input = "muvsq*topo(P3L_LA(p(1),1,1,1,1,1,1,1,1)) \
                 + muvsq^2*(1-ε)/(3-2*ε)*topo(P3L_NO(p(1),1,1,1,1,1,1,1,1)) \
                 + 5*ca*topo(P3L_LA(p(1),2,1,1,1,1,1,1,1))";
    let atom = parse(input);
    let off = settings(RustRedPSweepPolicy::Off, 1.0, None);
    let always = settings(RustRedPSweepPolicy::Always, f64::INFINITY, None);
    let tables = engine.evaluate(&off, atom.as_view()).unwrap();
    let swept = engine.evaluate(&always, atom.as_view()).unwrap();
    let stats = last_stats();
    assert_eq!((stats.sweeps, stats.sweep_sums), (2, 3), "{stats:?}");
    assert_eq!(stats.sweep_keys, 3, "{stats:?}");
    assert_equal(&swept, &tables, input);
}

fn campaign(error: VakintError) -> PSweepCampaign {
    match error {
        VakintError::RustRedEvaluation(RustRedEvaluationError::PSweepCampaign(campaign)) => {
            *campaign
        }
        other => panic!("expected a campaign, got {other}"),
    }
}

/// Above the limit (here 0) the package is written, named by the digest, and
/// nothing is swept; a call without the result says so again.
#[test]
fn a_sweep_above_the_limit_is_written_as_a_package() {
    let engine = Vakint::new().unwrap();
    let directory = tempfile::tempdir().unwrap();
    let atom =
        parse("topo(P3L_LA(p(1),2,1,1,1,1,1,1,1)) + muvsq*topo(P3L_LA(p(1),1,2,1,1,1,1,1,1))");
    let settings = settings(RustRedPSweepPolicy::Always, 0.0, Some(directory.path()));
    let first = campaign(engine.evaluate(&settings, atom.as_view()).unwrap_err());
    assert_eq!(last_stats().sweeps, 0);
    assert_eq!(first.directory, directory.path());
    assert_eq!(first.units.len(), 1);
    let unit = &first.units[0];
    assert_eq!((unit.loops, unit.right_hand_sides, unit.keys), (3, 2, 2));
    assert!(
        unit.directory
            .ends_with(format!("3L-{}-{}", unit.family, &unit.digest[..16]))
    );
    for file in ["spec.json", "demand.json", "vakint.json"] {
        assert!(unit.directory.join(file).is_file(), "{file}");
    }
    let demand = std::fs::read_to_string(unit.directory.join("demand.json")).unwrap();
    assert!(demand.contains(&unit.digest), "{demand}");
    let second = campaign(engine.evaluate(&settings, atom.as_view()).unwrap_err());
    assert_eq!(second, first);
    let text = first.to_string();
    assert!(
        text.contains("rustred tangent-sweep") && text.contains(&unit.family),
        "{text}"
    );
    // The factorised entries keep the campaign typed, with the text that
    // `Evaluation` gave at the same site.
    use crate::p_integral::factorized::FactorizedError;
    let error = engine.evaluate(&settings, atom.as_view()).unwrap_err();
    let error_text = error.to_string();
    let typed = FactorizedError::from_vakint("", error);
    assert_eq!(typed.p_sweep_campaign(), Some(&first));
    assert_eq!(typed.to_string(), format!("evaluation: {error_text}"));
    assert!(
        typed.to_string().contains("package(s) without a result"),
        "{typed}"
    );
    let closure = FactorizedError::from_vakint(
        "closure lowering and reduction: ",
        VakintError::RustRedEvaluation(RustRedEvaluationError::PSweepCampaign(Box::new(
            first.clone(),
        ))),
    );
    assert_eq!(closure.p_sweep_campaign(), Some(&first));
    assert_eq!(
        closure.to_string(),
        format!("evaluation: closure lowering and reduction: {first}")
    );
    // any other error stays `Evaluation`, its detail the error's text
    let other = crate::p_integral::invalid("x");
    let other_text = other.to_string();
    assert_eq!(
        FactorizedError::from_vakint("", other),
        FactorizedError::Evaluation { detail: other_text }
    );
}

#[test]
fn a_sweep_above_the_limit_without_a_directory_is_an_error() {
    let engine = Vakint::new().unwrap();
    let error = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Always, 0.0, None),
            parse("topo(P3L_LA(p(1),2,1,1,1,1,1,1,1))").as_view(),
        )
        .unwrap_err();
    assert!(
        matches!(
            &error,
            VakintError::RustRedEvaluation(RustRedEvaluationError::PSweepOverLimit {
                limit_core_seconds: 0,
                ..
            })
        ),
        "{error}"
    );
    let text = error.to_string();
    assert!(
        text.contains("core-hours") && text.contains("campaign_directory"),
        "{text}"
    );
}

/// The demand of one channel's package, as its sums of (powers, coefficient).
fn package_sums(outcome: &PSweepCampaign) -> Vec<Vec<(Vec<i64>, String)>> {
    assert_eq!(outcome.units.len(), 1, "{outcome}");
    let demand: rustred::propagator::sweep::SweepDemand = serde_json::from_slice(
        &std::fs::read(outcome.units[0].directory.join("demand.json")).unwrap(),
    )
    .unwrap();
    demand.sums.into_iter().map(|sum| sum.terms).collect()
}

/// The right-hand sides of a unit are in the canonical order of their
/// channels, whatever the order of the channel map (it follows the order in
/// which symbols were registered): a demand, and so its digest and its
/// package, are the same in every process.
#[test]
fn right_hand_sides_are_in_the_canonical_order_of_their_channels() {
    // Registered in the reverse order of their names.
    let _ = parse("p1canonicalzzz + p1canonicalaaa");
    let engine = Vakint::new().unwrap();
    let corner = "topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))";
    let dotted = "topo(P3L_LA(p(1),2,1,1,1,1,1,1,1))";
    let package = |input: &str| {
        let directory = tempfile::tempdir().unwrap();
        let settings = settings(RustRedPSweepPolicy::Always, 0.0, Some(directory.path()));
        package_sums(&campaign(
            engine
                .evaluate(&settings, parse(input).as_view())
                .unwrap_err(),
        ))
    };
    let first = package(&format!("p1canonicalaaa*{dotted}"));
    let second = package(&format!("p1canonicalzzz*{corner}"));
    for input in [
        format!("p1canonicalzzz*{corner} + p1canonicalaaa*{dotted}"),
        format!("p1canonicalaaa*{dotted} + p1canonicalzzz*{corner}"),
    ] {
        assert_eq!(
            package(&input),
            [first[0].clone(), second[0].clone()],
            "{input}"
        );
    }
}

/// The packages of all loop counts of one request are named in one outcome.
#[test]
fn a_request_of_several_loop_counts_names_all_its_packages_at_once() {
    let engine = Vakint::new().unwrap();
    let directory = tempfile::tempdir().unwrap();
    let atom = parse("ca*topo(P2L(p(1),1,1,2,1,1)) + cf*topo(P3L_LA(p(1),1,1,1,2,1,1,1,1))");
    let settings = settings(RustRedPSweepPolicy::Always, 0.0, Some(directory.path()));
    let outcome = campaign(engine.evaluate(&settings, atom.as_view()).unwrap_err());
    let mut loops: Vec<usize> = outcome.units.iter().map(|unit| unit.loops).collect();
    loops.sort();
    assert_eq!(loops, [2, 3], "{outcome}");
    assert_eq!(last_stats().sweeps, 0);
}

/// A marked input (an `ep` line marker sends it term by term through the
/// epsilon-raised evaluation) names the packages of all its terms in one
/// outcome, each once: the units its terms give one by one.
#[test]
fn a_marked_input_names_the_packages_of_all_its_terms() {
    let engine = Vakint::new().unwrap();
    let terms = [
        "topo(prop(1,edge(0,1),k(7),0,1)*prop(2,edge(0,1),p(1)-k(7),0,1)*ep(-k(7),1))",
        "ca*topo(P2L(p(1),1,1,2,1,1))",
        "cf*topo(P3L_LA(p(1),1,1,1,2,1,1,1,1))",
    ];
    let input = parse(&terms.join(" + "));
    let key = |unit: &PSweepCampaignUnit| (unit.loops, unit.family.clone(), unit.digest.clone());
    // preconditions: the input evaluates with the sweep off; its terms one by
    // one write at least two different packages
    let _ = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Off, 1.0, None),
            input.as_view(),
        )
        .unwrap();
    let solo = tempfile::tempdir().unwrap();
    let alone = settings(RustRedPSweepPolicy::Always, 0.0, Some(solo.path()));
    let mut expected = std::collections::BTreeSet::new();
    for term in terms {
        if let Err(error) = engine.evaluate(&alone, parse(term).as_view()) {
            expected.extend(campaign(error).units.iter().map(key));
        }
    }
    eprintln!("T8A units of the terms one by one: {expected:?}");
    assert!(expected.len() >= 2, "{expected:?}");
    let directory = tempfile::tempdir().unwrap();
    let settings = settings(RustRedPSweepPolicy::Always, 0.0, Some(directory.path()));
    let outcome = campaign(engine.evaluate(&settings, input.as_view()).unwrap_err());
    let named = outcome.units.iter().map(key).collect::<Vec<_>>();
    assert_eq!(
        named
            .iter()
            .cloned()
            .collect::<std::collections::BTreeSet<_>>(),
        expected,
        "{outcome}"
    );
    assert_eq!(named.len(), expected.len(), "each package once: {outcome}");
    assert_eq!(outcome.directory, directory.path());
    for unit in &outcome.units {
        for file in ["spec.json", "demand.json", "vakint.json"] {
            assert!(unit.directory.join(file).is_file(), "{file}");
        }
    }
    let packages = std::fs::read_dir(directory.path())
        .unwrap()
        .filter(|entry| entry.as_ref().unwrap().path().is_dir())
        .count();
    assert_eq!(packages, expected.len());
    let n = expected.len();
    assert!(
        outcome.to_string().starts_with(&format!(
            "the sweep of {n} p-integral topologies was not run: {n} package(s) without a result in {}",
            directory.path().display()
        )),
        "{outcome}"
    );
    assert_eq!(last_stats().sweeps, 0);
}

/// The loop floor: with `min_loops` 3 only the three-loop unit of a request
/// with two- and three-loop units is packaged, the two-loop one goes to the
/// tables; with a floor above every loop count of the request nothing is
/// swept or packaged and the value is the tables'. No floor is the default.
#[test]
fn units_below_the_loop_floor_stay_with_the_tables() {
    assert_eq!(RustRedPSweepSettings::default().min_loops, 0);
    let engine = Vakint::new().unwrap();
    let atom = parse("ca*topo(P2L(p(1),1,1,2,1,1)) + cf*topo(P3L_LA(p(1),1,1,1,2,1,1,1,1))");
    let floored = |floor: usize, directory: &Path| {
        let mut settings = settings(RustRedPSweepPolicy::Always, 0.0, Some(directory));
        settings.rustred_p_sweep.min_loops = floor;
        settings
    };
    let directory = tempfile::tempdir().unwrap();
    let outcome = campaign(
        engine
            .evaluate(&floored(3, directory.path()), atom.as_view())
            .unwrap_err(),
    );
    let loops: Vec<usize> = outcome.units.iter().map(|unit| unit.loops).collect();
    assert_eq!(loops, [3], "{outcome}");
    assert_eq!(last_stats().sweeps, 0);
    let packages = std::fs::read_dir(directory.path()).unwrap().count();
    assert_eq!(packages, 1, "only the three-loop package is written");
    let tables = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Off, 1.0, None),
            atom.as_view(),
        )
        .unwrap();
    let above = tempfile::tempdir().unwrap();
    let value = engine
        .evaluate(&floored(4, above.path()), atom.as_view())
        .unwrap();
    assert_eq!(last_stats().sweeps, 0);
    assert_eq!(std::fs::read_dir(above.path()).unwrap().count(), 0);
    assert_eq!(value, tables);
}

/// The loop floor at five loops, as a campaign of heavy five-loop rows sets it
/// (`Always`, limit 0, `min_loops` 5): a request with a two-loop and a
/// five-loop unit packages the five-loop one only. `VAKINT_TEST_P_LIBRARY_1_5`
/// names the package of the scope 1-5; the five-loop build is needed.
#[test]
#[ignore = "five-loop package (VAKINT_TEST_P_LIBRARY_1_5, five-loop build)"]
fn five_loop_floor_packages_only_the_five_loop_unit() {
    use rustred_app::propagator::{PLibraryOptions, PLibrarySource, load_p_library};
    let Some(library) = std::env::var_os("VAKINT_TEST_P_LIBRARY_1_5") else {
        eprintln!(
            "five_loop_floor_packages_only_the_five_loop_unit: skipped (VAKINT_TEST_P_LIBRARY_1_5 unset)"
        );
        return;
    };
    let library = load_p_library(
        PLibrarySource::Directory(library.into()),
        &PLibraryOptions {
            verify_descent: false,
        },
    )
    .unwrap();
    let mut engine = Vakint::new().unwrap();
    engine.inject_p_library(library).unwrap();
    // A two-loop key and the 13-line corner of the row box p38 (the top of the
    // ghost entry c-4363).
    let atom = parse(
        "ca*topo(P2L(p(1),1,1,2,1,1)) \
         + cf*topo(P3e892c5a34c7100d_e11(p(1),1,1,1,1,1,1,1,1,1,1,1,1,1,0))",
    );
    let directory = tempfile::tempdir().unwrap();
    let mut settings = settings(RustRedPSweepPolicy::Always, 0.0, Some(directory.path()));
    settings.rustred_p_sweep.min_loops = 5;
    let outcome = campaign(engine.evaluate(&settings, atom.as_view()).unwrap_err());
    let loops: Vec<usize> = outcome.units.iter().map(|unit| unit.loops).collect();
    assert_eq!(loops, [5], "{outcome}");
    assert_eq!(outcome.units[0].family, "P3e892c5a34c7100d_e11");
    assert_eq!(std::fs::read_dir(directory.path()).unwrap().count(), 1);
}

/// Stage d) sweeps one package per top presentation ACROSS its contexts (two
/// closures of different power and mass are two contexts of one bucket), one
/// right-hand side per (context, channel); the swept reduction equals the
/// tables' context by context.
#[test]
fn staged_reduction_sweeps_one_package_per_presentation_across_contexts() {
    use crate::p_integral::stages::{
        self, LowerOptions, ReduceOptions, RemnantPolicy, StageError, StageInput,
    };
    use crate::p_integral::{DirectClosureInput, MassiveClosure};
    let engine = Vakint::new().unwrap();
    let directory = tempfile::tempdir().unwrap();
    let settings = settings(RustRedPSweepPolicy::Always, 0.0, Some(directory.path()));
    let input = |numerator: &str| DirectClosureInput {
        topology: parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))"),
        routing: vec![
            (parse("k(1)"), parse("k(1)")),
            (parse("p(1)"), parse("p(1)")),
        ],
        numerator: parse(numerator),
    };
    let closure = |power: i64, mass: &str| MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse(mass),
        power,
    };
    let inputs = vec![
        (closure(2, "p5massa"), input("dot(k(1),p(1))^2")),
        (
            closure(3, "p5massb"),
            input("dot(k(1),k(1))*dot(k(1),p(1))"),
        ),
    ];
    let options = LowerOptions {
        remnant: RemnantPolicy::capture_only(),
        ..LowerOptions::default()
    };
    let (capture, lowered) =
        stages::lower(&engine, &settings, StageInput::Direct(&inputs), &options).unwrap();
    assert_eq!(lowered.contexts, 2);
    let error =
        stages::reduce(&engine, &settings, &capture, &ReduceOptions::default()).unwrap_err();
    let StageError::Vakint(error) = error else {
        panic!("{error}")
    };
    let outcome = campaign(error);
    assert_eq!(outcome.units.len(), 1, "{outcome}");
    assert!(outcome.units[0].right_hand_sides >= 2, "{outcome}");
    // Inline, the same values as the tables.
    let reduced = |policy| {
        let settings = self::settings(policy, f64::INFINITY, None);
        stages::reduce(&engine, &settings, &capture, &ReduceOptions::default())
            .unwrap()
            .0
    };
    let digests = |reduced: &stages::ReducedCapture| {
        reduced
            .entries()
            .iter()
            .map(|entry| (entry.context.clone(), entry.channel.digest.clone()))
            .collect::<Vec<_>>()
    };
    let always = reduced(RustRedPSweepPolicy::Always);
    assert_eq!(last_stats().sweeps, 1);
    let off = reduced(RustRedPSweepPolicy::Off);
    assert_eq!(digests(&always), digests(&off));
    // The reduced fingerprint leaves the sweep's route out: the two differ
    // only through the nonzero conditions of the channels (with `Always` those
    // of the terminals' table rows).
    let conditions = |reduced: &stages::ReducedCapture| {
        reduced
            .entries()
            .iter()
            .map(|entry| entry.channel.nonzero_conditions.clone())
            .collect::<Vec<_>>()
    };
    eprintln!(
        "T3E conditions_equal={} fingerprints_equal={}",
        conditions(&always) == conditions(&off),
        always.fingerprint() == off.fingerprint()
    );
    assert_eq!(
        always.fingerprint() == off.fingerprint(),
        conditions(&always) == conditions(&off)
    );
}

/// A staged capture of two contexts (two closures of different power and
/// mass), lowered with `settings`.
fn two_context_capture(
    engine: &Vakint,
    settings: &VakintSettings,
) -> crate::p_integral::stages::LoweredCapture {
    use crate::p_integral::stages::{self, LowerOptions, RemnantPolicy, StageInput};
    use crate::p_integral::{DirectClosureInput, MassiveClosure};
    let input = |numerator: &str| DirectClosureInput {
        topology: parse("topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))"),
        routing: vec![
            (parse("k(1)"), parse("k(1)")),
            (parse("p(1)"), parse("p(1)")),
        ],
        numerator: parse(numerator),
    };
    let closure = |power: i64, mass: &str| MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse(mass),
        power,
    };
    let inputs = vec![
        (closure(2, "mergedmassa"), input("dot(k(1),p(1))^2")),
        (
            closure(3, "mergedmassb"),
            input("dot(k(1),k(1))*dot(k(1),p(1))"),
        ),
    ];
    let options = LowerOptions {
        remnant: RemnantPolicy::capture_only(),
        ..LowerOptions::default()
    };
    let (capture, lowered) =
        stages::lower(engine, settings, StageInput::Direct(&inputs), &options).unwrap();
    assert_eq!(lowered.contexts, 2);
    capture
}

/// The bytes of a reduced capture and the sweeps of the call that made it.
fn reduced_bytes(
    engine: &Vakint,
    settings: &VakintSettings,
    capture: &crate::p_integral::stages::LoweredCapture,
) -> (Vec<u8>, usize) {
    use crate::p_integral::stages::{self, ReduceOptions};
    let (reduced, _) =
        stages::reduce(engine, settings, capture, &ReduceOptions::default()).unwrap();
    let mut bytes = Vec::new();
    reduced.write(&mut bytes).unwrap();
    (bytes, last_stats().sweeps)
}

/// The settings with four requests in flight on four cores.
fn with_request_concurrency(settings: &VakintSettings) -> VakintSettings {
    VakintSettings {
        n_cores: 4,
        p_request_concurrency: crate::PRequestConcurrency::in_flight(4),
        ..settings.clone()
    }
}

/// Sweep and request concurrency both on: the requests stay sequential (no
/// concurrent plan), the swept path takes the contexts, and the reduced
/// capture is the one made with the concurrency off.
#[test]
fn swept_stage_d_with_request_concurrency_on_takes_the_swept_path() {
    let engine = Vakint::new().unwrap();
    let swept = settings(RustRedPSweepPolicy::Always, f64::INFINITY, None);
    let capture = two_context_capture(&engine, &swept);
    let both = with_request_concurrency(&swept);
    assert!(crate::rustred_evaluation::p_concurrency::request_plan(&both, 2).is_none());
    let (alone, sweeps) = reduced_bytes(&engine, &swept, &capture);
    assert_eq!(sweeps, 1);
    let (together, sweeps) = reduced_bytes(&engine, &both, &capture);
    assert_eq!(sweeps, 1);
    assert_eq!(alone, together);
}

/// Request concurrency on and the sweep off: the concurrent plan is made
/// (with a Symbolica license), nothing is swept, and the reduced capture is the
/// sequential one.
#[test]
fn stage_d_with_request_concurrency_on_and_the_sweep_off_sweeps_nothing() {
    let engine = Vakint::new().unwrap();
    let off = settings(RustRedPSweepPolicy::Off, 1.0, None);
    let capture = two_context_capture(&engine, &off);
    let parallel = with_request_concurrency(&off);
    let licensed = symbolica::license::LicenseManager::max_threads(4) >= 4;
    assert_eq!(
        crate::rustred_evaluation::p_concurrency::request_plan(&parallel, 2).is_some(),
        licensed
    );
    let (sequential, sweeps) = reduced_bytes(&engine, &off, &capture);
    assert_eq!(sweeps, 0);
    let (concurrent, sweeps) = reduced_bytes(&engine, &parallel, &capture);
    assert_eq!(sweeps, 0);
    assert_eq!(sequential, concurrent);
}

/// A package is written once: a repeated call of the same demand reports it
/// from its files and keeps an operator's edit of its spec.
#[test]
fn a_repeated_call_keeps_an_edited_spec() {
    let engine = Vakint::new().unwrap();
    let directory = tempfile::tempdir().unwrap();
    let atom = parse("topo(P3L_LA(p(1),2,1,1,1,1,1,1,1))");
    let settings = settings(RustRedPSweepPolicy::Always, 0.0, Some(directory.path()));
    let first = campaign(engine.evaluate(&settings, atom.as_view()).unwrap_err());
    let spec = first.units[0].directory.join("spec.json");
    let mut value: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&spec).unwrap()).unwrap();
    value["workers"] = serde_json::json!(7);
    let edited = serde_json::to_vec_pretty(&value).unwrap();
    std::fs::write(&spec, &edited).unwrap();
    let second = campaign(engine.evaluate(&settings, atom.as_view()).unwrap_err());
    assert_eq!(second, first);
    assert_eq!(std::fs::read(&spec).unwrap(), edited);
}

/// A member with a remnant leaf lowered with the sweep off is accepted by a
/// reduction with the sweep on: the remnant mode does not record the sweep
/// (the remnant is evaluated at lowering, where the sweep never runs); the
/// reduction line does. A remnant of another master mode is still refused, and
/// so is one lowered with the sweep on by an earlier vakint, whose remnant
/// mode recorded the policy.
#[test]
fn a_remnant_lowered_with_the_sweep_off_is_accepted_with_the_sweep_on() {
    use crate::p_integral::stages::{StageHeader, remnant_mode_line};
    let engine = Vakint::new().unwrap();
    let off = settings(RustRedPSweepPolicy::Off, 1.0, None);
    let on = settings(RustRedPSweepPolicy::WhenRefused, 1.0, None);
    assert_eq!(remnant_mode_line(&off), remnant_mode_line(&on));
    let lowered = StageHeader::of(&engine, &off)
        .unwrap()
        .with_remnant_mode(remnant_mode_line(&off));
    lowered
        .check_stage(&StageHeader::of(&engine, &on).unwrap(), &on)
        .unwrap();
    let mut symbolic = on.clone();
    symbolic.evaluation_order =
        EvaluationOrder(vec![EvaluationMethod::RustRed(RustRedEvaluationOptions {
            master_mode: RustRedMasterMode::Symbolic,
        })]);
    assert!(
        lowered
            .check_stage(&StageHeader::of(&engine, &symbolic).unwrap(), &symbolic)
            .is_err()
    );
    let earlier = StageHeader::of(&engine, &on)
        .unwrap()
        .with_remnant_mode(format!("{} sweep=WhenRefused", remnant_mode_line(&on)));
    let refused = earlier
        .check_stage(&StageHeader::of(&engine, &on).unwrap(), &on)
        .unwrap_err();
    assert!(
        refused.to_string().contains("remnant_mode differs"),
        "{refused}"
    );
}

/// A campaign result whose values were not all certified, or that records no
/// certification at all, is refused, unless the settings accept it.
#[test]
fn swept_an_uncertified_campaign_result_is_refused_by_default() {
    let engine = Vakint::new().unwrap();
    let directory = tempfile::tempdir().unwrap();
    let atom = parse("topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))");
    let mut settings = settings(RustRedPSweepPolicy::Always, 0.0, Some(directory.path()));
    let outcome = campaign(engine.evaluate(&settings, atom.as_view()).unwrap_err());
    let package = outcome.units[0].directory.clone();
    // The operator switches the certificate off in the spec.
    let spec = package.join("spec.json");
    let mut value: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&spec).unwrap()).unwrap();
    value["certificate_points"] = serde_json::json!(0);
    std::fs::write(&spec, serde_json::to_vec_pretty(&value).unwrap()).unwrap();
    let report = rustred_app::tangent_sweep(&spec, &rustred_app::TangentSweepMode::Exact).unwrap();
    assert_eq!(report.report.status, "ok");
    let refused = engine.evaluate(&settings, atom.as_view()).unwrap_err();
    assert!(
        matches!(
            &refused,
            VakintError::RustRedEvaluation(RustRedEvaluationError::PSweepUncertified {
                uncertified,
                values,
                ..
            }) if uncertified == values && *values > 0
        ),
        "{refused}"
    );
    // The same result without its statistics records no certification.
    let result = package.join(rustred::propagator::sweep::RESULT_FILE);
    let mut value: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&result).unwrap()).unwrap();
    value.as_object_mut().unwrap().remove("statistics").unwrap();
    std::fs::write(&result, serde_json::to_vec_pretty(&value).unwrap()).unwrap();
    let refused = engine.evaluate(&settings, atom.as_view()).unwrap_err();
    assert!(
        matches!(
            &refused,
            VakintError::RustRedEvaluation(RustRedEvaluationError::PSweepUncertified {
                uncertified: 0,
                values: 0,
                ..
            })
        ) && refused.to_string().contains("records no certification"),
        "{refused}"
    );
    settings.rustred_p_sweep.accept_uncertified = true;
    let value = engine.evaluate(&settings, atom.as_view()).unwrap();
    assert_eq!(last_stats().sweep_results_read, 1);
    let tables = engine
        .evaluate(
            &self::settings(RustRedPSweepPolicy::Off, 1.0, None),
            atom.as_view(),
        )
        .unwrap();
    assert_equal(&value, &tables, "an accepted uncertified result");
}

/// The two fold modes without exact folded channels refuse the setting.
#[test]
fn diagnostic_fold_modes_refuse_the_sweep() {
    let engine = Vakint::new().unwrap();
    let on = settings(RustRedPSweepPolicy::WhenRefused, 1.0, None);
    let unfolded = reduce_requests_unfolded(&engine, &on, &[], None, false).unwrap_err();
    assert!(
        unfolded.to_string().contains("VAKINT_P_FOLD=off"),
        "{unfolded}"
    );
    let basis =
        reduce_requests_folded(&engine, &on, &[], None, FoldMode::Basis, false).unwrap_err();
    assert!(basis.to_string().contains("VAKINT_P_FOLD=basis"), "{basis}");
    let off = settings(RustRedPSweepPolicy::Off, 1.0, None);
    reduce_requests_unfolded(&engine, &off, &[], None, false).unwrap();
}

/// `WhenRefused` leaves a request that the tables cover to the tables.
#[test]
fn covered_requests_stay_with_the_tables() {
    let engine = Vakint::new().unwrap();
    let atom = parse("topo(P2L(p(1),2,1,1,1,1))");
    let off = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Off, 1.0, None),
            atom.as_view(),
        )
        .unwrap();
    let when = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::WhenRefused, 1.0, None),
            atom.as_view(),
        )
        .unwrap();
    let stats = last_stats();
    assert!(stats.reductions > 0 && stats.sweeps == 0, "{stats:?}");
    assert_eq!(when, off);
}

/// Off leaves the route identity of captures as it was; on, the policy is in
/// it. The cost limit and the directory are not (they change no value).
#[test]
fn the_route_identity_records_the_sweep_only_when_it_is_on() {
    let off = settings(
        RustRedPSweepPolicy::Off,
        5.0,
        Some(Path::new("/a/directory")),
    );
    assert_eq!(route_line(&off), "");
    let when = settings(RustRedPSweepPolicy::WhenRefused, 5.0, None);
    assert_eq!(route_line(&when), " sweep=WhenRefused");
    let always = settings(
        RustRedPSweepPolicy::Always,
        0.0,
        Some(Path::new("/a/directory")),
    );
    assert_eq!(route_line(&always), " sweep=Always");
}

/// `split_route` takes off exactly the suffix `route_line` adds, with the rank
/// of its policy; the line of `Off` is returned as the same slice, and an
/// unknown policy name is not taken off.
#[test]
fn split_route_strips_only_the_route_suffix() {
    let cases = [
        (
            settings(
                RustRedPSweepPolicy::Off,
                5.0,
                Some(Path::new("/a/directory")),
            ),
            0,
        ),
        (settings(RustRedPSweepPolicy::WhenRefused, 5.0, None), 1),
        (
            settings(
                RustRedPSweepPolicy::Always,
                0.0,
                Some(Path::new("/a/directory")),
            ),
            2,
        ),
    ];
    for coverage in [
        "uncovered=Reject onto_masters=true",
        "uncovered=Retain onto_masters=true",
    ] {
        for (settings, rank) in &cases {
            let line = format!("{coverage}{}", route_line(settings));
            assert_eq!(split_route(&line), (coverage, *rank), "{line}");
        }
        assert!(std::ptr::eq(split_route(coverage).0, coverage));
    }
    let other = "uncovered=Reject onto_masters=true sweep=Other";
    assert_eq!(split_route(other), (other, 0));
}

/// The one- and two-loop families, which have no numerator slot, are swept too.
#[test]
fn swept_one_and_two_loop_integrals_equal_the_tables() {
    let engine = Vakint::new().unwrap();
    for input in [
        "topo(P1L(p(1),2,1))",
        "dot(k(1),p(1))*topo(P1L(p(1),1,2))",
        "topo(P2L(p(1),1,1,1,1,1))",
        "topo(P2L(p(1),2,1,1,1,1))",
        "dot(k(1),p(1))*dot(k(2),p(1))^2*topo(P2L(p(1),1,2,1,1,1))",
    ] {
        assert_always_equals_tables(&engine, input);
    }
}

/// The sweep and the tables, exactly equal, one input per three-loop top: a
/// corner, a dot and a numerator (tests of `swept_` names run sweeps, seconds
/// to minutes each on one thread, and are not part of the fast gate).
#[test]
fn swept_three_loop_tops_equal_the_tables() {
    let engine = Vakint::new().unwrap();
    for input in [
        "topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))",
        "topo(P3L_BE(p(1),2,1,1,1,1,1,1,1))",
        "dot(k(2),p(1))*topo(P3L_NO(p(1),1,1,1,1,1,1,1,1))",
    ] {
        assert_always_equals_tables(&engine, input);
    }
}

/// The whole matrix: every three-loop top with a corner, a dot, a linear
/// numerator and a rank-two numerator with a dot.
#[test]
#[ignore = "twelve sweeps: five minutes on one thread"]
fn swept_three_loop_matrix_equals_the_tables() {
    let engine = Vakint::new().unwrap();
    for family in ["P3L_LA", "P3L_BE", "P3L_NO"] {
        for input in [
            format!("topo({family}(p(1),1,1,1,1,1,1,1,1))"),
            format!("topo({family}(p(1),2,1,1,1,1,1,1,1))"),
            // (k(1).p and k(3).p of the ladder are exact zeros: nothing to compare.)
            format!("dot(k(2),p(1))*topo({family}(p(1),1,1,1,1,1,1,1,1))"),
            format!("dot(k(1),k(2))*dot(k(3),p(1))*topo({family}(p(1),1,1,2,1,1,1,1,1))"),
        ] {
            assert_always_equals_tables(&engine, &input);
        }
    }
}

/// A level-1 checkpoint of a swept channel is reused, under its own key.
#[test]
fn swept_channels_are_checkpointed() {
    let engine = Vakint::new().unwrap();
    let directory = tempfile::tempdir().unwrap();
    let mut on = settings(RustRedPSweepPolicy::Always, f64::INFINITY, None);
    on.p_checkpoint_dir = Some(directory.path().to_path_buf());
    let atom = parse("topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))");
    let first = engine.evaluate(&on, atom.as_view()).unwrap();
    assert_eq!(
        (last_stats().sweeps, last_stats().checkpoints_written),
        (1, 1)
    );
    let second = engine.evaluate(&on, atom.as_view()).unwrap();
    assert_eq!(
        (last_stats().sweeps, last_stats().checkpoints_resumed),
        (0, 1)
    );
    assert_eq!(first, second);
}

/// The campaign round trip: the package vakint writes, run by the command's
/// own function, its result read back, exactly equal to the inline result and
/// to the tables. The result of another demand is refused.
#[test]
fn swept_campaign_round_trip() {
    let engine = Vakint::new().unwrap();
    let directory = tempfile::tempdir().unwrap();
    let inputs = [
        "muvsq*topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))",
        "muvsq^2*topo(P3L_LA(p(1),2,1,1,1,1,1,1,1))",
    ];
    let first = parse(&inputs.join(" + "));
    let campaign_settings = settings(RustRedPSweepPolicy::Always, 0.0, Some(directory.path()));
    let outcome = campaign(
        engine
            .evaluate(&campaign_settings, first.as_view())
            .unwrap_err(),
    );
    assert_eq!(outcome.units.len(), 1);
    let unit = outcome.units[0].directory.clone();
    let report = rustred_app::tangent_sweep(
        &unit.join("spec.json"),
        &rustred_app::TangentSweepMode::Exact,
    )
    .unwrap();
    assert_eq!(report.report.status, "ok");
    let listing = |path: &Path| {
        let mut names = std::fs::read_dir(path)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .collect::<Vec<_>>();
        names.sort();
        names
    };
    let before = listing(&unit);
    let read = engine
        .evaluate(&campaign_settings, first.as_view())
        .unwrap();
    assert_eq!(
        (last_stats().sweeps, last_stats().sweep_results_read),
        (0, 1)
    );
    // Reading the result writes nothing into the package: no row store
    // `masters-<16 hex>.jsonl` (a p library without a content digest, as
    // shipped, keeps RustRed's store closed).
    let after = listing(&unit);
    eprintln!("PACKAGE_FILES {after:?}");
    assert_eq!(after, before, "the read wrote into the package");
    for file in ["demand.json", "spec.json", "vakint.json", "result.json"] {
        assert!(after.iter().any(|name| name == file), "{file}: {after:?}");
    }
    assert!(
        !after.iter().any(|name| name.starts_with("masters-")),
        "{after:?}"
    );
    let inline = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Always, f64::INFINITY, None),
            first.as_view(),
        )
        .unwrap();
    let tables = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Off, 1.0, None),
            first.as_view(),
        )
        .unwrap();
    assert_equal(&read, &inline, "the round trip against the inline sweep");
    assert_equal(&read, &tables, "the round trip against the tables");
    // A result of another demand, put where this demand's is expected.
    let second = parse(
        "muvsq*topo(P3L_LA(p(1),1,1,1,1,1,1,1,1)) + 3*muvsq^2*topo(P3L_LA(p(1),2,1,1,1,1,1,1,1))",
    );
    let other = campaign(
        engine
            .evaluate(&campaign_settings, second.as_view())
            .unwrap_err(),
    );
    std::fs::copy(
        unit.join("result.json"),
        other.units[0].directory.join("result.json"),
    )
    .unwrap();
    let refused = engine
        .evaluate(&campaign_settings, second.as_view())
        .unwrap_err();
    assert!(
        matches!(
            &refused,
            VakintError::RustRedEvaluation(RustRedEvaluationError::PSweep { error, .. })
                if matches!(&**error, PError::Sweep(failure)
                    if failure.kind == rustred::propagator::sweep::PSweepFailureKind::Digest)
        ),
        "{refused}"
    );
}

/// A five-loop sweep needs the arity-20 build; without it the sweep is refused
/// by name, before anything runs.
#[test]
fn five_loop_sweeps_need_the_arity_twenty_build() {
    let compiled = crate::p_integral::compiled_rustred_arities();
    for loops in 1..=4 {
        refuse_missing_arities(std::iter::once(loops)).unwrap();
    }
    match refuse_missing_arities(std::iter::once(5)) {
        Ok(()) => assert!(compiled.contains(&20)),
        Err(error) => {
            assert!(!compiled.contains(&20));
            let text = error.to_string();
            assert!(
                text.contains("sweep") && text.contains("RUSTRED_RUNTIME_ARITIES"),
                "{text}"
            );
        }
    }
    refuse_missing_arities(std::iter::empty()).unwrap();
}

/// The captured route (stage d of the staged pipeline) with the sweep records
/// the same channels, terms, tags and digests as with the tables.
#[test]
fn swept_captured_reductions_equal_the_tables() {
    use super::super::p_integral::{fold_requests, reduce_folded_channels_captured};
    use crate::p_integral::PropagatorRequest;
    use crate::p_integral::forcer::fixtures::registry_family;
    let engine = Vakint::new().unwrap();
    let handle = engine.p_library().unwrap();
    let numerator = parse("muvsq");
    let request = PropagatorRequest {
        family: registry_family("P3L_LA").unwrap(),
        powers: &[1, 1, 1, 1, 1, 1, 1, 1],
        canonical_numerator: numerator.as_view(),
        external: parse("p(1)"),
    };
    let captured = |policy| {
        let settings = settings(policy, f64::INFINITY, None);
        let folded = fold_requests(&handle, &settings, std::slice::from_ref(&request)).unwrap();
        let mut stats = Vec::new();
        let channels =
            reduce_folded_channels_captured(&engine, &settings, &handle, folded, &mut stats)
                .unwrap();
        assert_eq!(stats.len(), channels.len());
        assert!(!channels.is_empty());
        (channels, last_stats())
    };
    let (tables, table_stats) = captured(RustRedPSweepPolicy::Off);
    let (swept, sweep_stats) = captured(RustRedPSweepPolicy::Always);
    assert!(table_stats.sweeps == 0 && sweep_stats.sweeps == 1);
    assert_eq!(swept.len(), tables.len());
    for ((channel, a), (reference, b)) in swept.iter().zip(&tables) {
        assert_eq!(channel, reference);
        assert_eq!(a.digest, b.digest, "{channel:?}");
        assert_eq!(a.integrals, b.integrals);
        assert_eq!(a.terms.len(), b.terms.len());
    }
}

/// The four-loop package of `VAKINT_TEST_P_LIBRARY_1_4`, if it is set.
fn four_loop_engine() -> Option<Vakint> {
    use rustred_app::propagator::{PLibraryOptions, PLibrarySource, load_p_library};
    let directory = std::env::var_os("VAKINT_TEST_P_LIBRARY_1_4")?;
    let library = load_p_library(
        PLibrarySource::Directory(directory.into()),
        &PLibraryOptions {
            verify_descent: false,
        },
    )
    .unwrap();
    let mut engine = Vakint::new().unwrap();
    engine.inject_p_library(library).unwrap();
    Some(engine)
}

/// `copy` of the package directory `source`.
fn copy_package(source: &Path, copy: &Path) {
    std::fs::create_dir_all(copy).unwrap();
    for entry in std::fs::read_dir(source).unwrap() {
        let entry = entry.unwrap();
        let target = copy.join(entry.file_name());
        if entry.file_type().unwrap().is_dir() {
            copy_package(&entry.path(), &target);
        } else {
            std::fs::copy(entry.path(), target).unwrap();
        }
    }
}

/// The classes of `owners` in `library.json` whose label ends with `class`.
fn owner_labels(package: &Path) -> Vec<String> {
    let library: serde_json::Value =
        serde_json::from_slice(&std::fs::read(package.join("library.json")).unwrap()).unwrap();
    library["owners"]
        .as_array()
        .unwrap()
        .iter()
        .map(|owner| owner["class"].as_str().unwrap().to_owned())
        .collect()
}

fn open_nodes_engine(package: &Path, classes: &[String]) -> Vakint {
    use rustred_app::propagator::loader::{OPEN_NODES_FILE, P_OPEN_NODES_SCHEMA};
    use rustred_app::propagator::{PLibraryOptions, PLibrarySource, load_p_library};
    let nodes: Vec<serde_json::Value> = classes
        .iter()
        .map(
            |class| serde_json::json!({"class": class, "node": "OPEN", "status": "test: no rules"}),
        )
        .collect();
    std::fs::write(
        package.join(OPEN_NODES_FILE),
        serde_json::to_vec(&serde_json::json!({"schema": P_OPEN_NODES_SCHEMA, "nodes": nodes}))
            .unwrap(),
    )
    .unwrap();
    let library = load_p_library(
        PLibrarySource::Directory(package.into()),
        &PLibraryOptions {
            verify_descent: false,
        },
    )
    .unwrap();
    let mut engine = Vakint::new().unwrap();
    engine.inject_p_library(library).unwrap();
    engine
}

/// `WhenRefused` on the three-loop ladder as a node without rules (a copy of
/// the four-loop package of `VAKINT_TEST_P_LIBRARY_1_4` with an
/// `open-nodes.json`; its sector reduces completely, so no terminal of the open
/// node is left): the tables refuse its keys with `NodeNotClosed`, and a sum of
/// refused keys, of covered keys in the same channel and of other channels
/// equals the complete library exactly. The independent source is the complete
/// library (the same package without the sidecar).
#[test]
fn swept_refused_keys_of_an_open_node_equal_the_complete_library() {
    let Some(package) = std::env::var_os("VAKINT_TEST_P_LIBRARY_1_4") else {
        eprintln!("VAKINT_TEST_P_LIBRARY_1_4 unset: skipped");
        return;
    };
    let package = Path::new(&package);
    let scratch = tempfile::tempdir().unwrap();
    let copy = scratch.path().join("package");
    copy_package(package, &copy);
    let complete = four_loop_engine().unwrap();
    // Which class owns the key of the ladder's corner: with every class of
    // three loops open, its refusal names it.
    let corner = parse("topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))");
    let labels = owner_labels(&copy);
    let off = settings(RustRedPSweepPolicy::Off, f64::INFINITY, None);
    let all = open_nodes_engine(&copy, &labels);
    let error = all.evaluate(&off, corner.as_view()).unwrap_err();
    let class = match &error {
        VakintError::RustRedEvaluation(error) => match error.p_refusal() {
            Some(PError::NodeNotClosed { class, .. }) => format!("{:016x}", class.0),
            other => panic!("{other:?}"),
        },
        other => panic!("{other}"),
    };
    let label: Vec<String> = labels
        .into_iter()
        .filter(|label| label.ends_with(&class))
        .collect();
    assert_eq!(label.len(), 1, "class {class}: {label:?}");
    let open = open_nodes_engine(&copy, &label);
    // Only the ladder is refused.
    let _ = open
        .evaluate(&off, parse("topo(P3L_NO(p(1),1,1,1,1,1,1,1,1))").as_view())
        .unwrap();
    for input in [
        "topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))",
        "topo(P3L_LA(p(1),2,1,1,1,1,1,1,1))",
        "dot(k(2),p(1))*topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))",
        // refused and covered keys in one channel, and covered channels
        "muvsq*(topo(P3L_LA(p(1),1,1,1,1,1,1,1,1)) + 3*topo(P3L_NO(p(1),1,1,1,1,1,1,1,1))) \
         + muvsq^2*(1-ε)/(3-2*ε)*topo(P3L_LA(p(1),2,1,1,1,1,1,1,1)) \
         + ca*topo(P3L_BE(p(1),1,1,1,1,1,1,1,1))",
    ] {
        let atom = parse(input);
        let refused = open.evaluate(&off, atom.as_view()).unwrap_err();
        assert!(
            matches!(&refused, VakintError::RustRedEvaluation(error)
                if matches!(error.p_refusal(), Some(PError::NodeNotClosed { .. }))),
            "{input}: {refused}"
        );
        let swept = open
            .evaluate(
                &settings(RustRedPSweepPolicy::WhenRefused, f64::INFINITY, None),
                atom.as_view(),
            )
            .unwrap();
        assert!(last_stats().sweeps > 0, "{input}");
        let complete = complete.evaluate(&off, atom.as_view()).unwrap();
        assert_equal(&swept, &complete, input);
    }
}

/// With the coverage policy `Reject` (the default), a terminal that the sweep
/// leaves in the sector of a node that is not closed is refused as the tables
/// refuse its keys; with `Retain` it stays `PResidual` (every three-loop class
/// of a copy of the four-loop package declared not closed).
#[test]
fn swept_terminals_of_open_nodes_follow_the_coverage_policy() {
    let Some(package) = std::env::var_os("VAKINT_TEST_P_LIBRARY_1_4") else {
        eprintln!("VAKINT_TEST_P_LIBRARY_1_4 unset: skipped");
        return;
    };
    let scratch = tempfile::tempdir().unwrap();
    let copy = scratch.path().join("package");
    copy_package(Path::new(&package), &copy);
    let labels = owner_labels(&copy);
    let all = open_nodes_engine(&copy, &labels);
    let corner = parse("topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))");
    let reject = settings(RustRedPSweepPolicy::WhenRefused, f64::INFINITY, None);
    let refused = all.evaluate(&reject, corner.as_view()).unwrap_err();
    assert!(
        matches!(&refused, VakintError::RustRedEvaluation(error)
            if matches!(error.p_refusal(), Some(PError::NodeNotClosed { .. }))),
        "{refused}"
    );
    assert!(last_stats().sweeps > 0);
    let mut retain = reject.clone();
    retain.rustred_p_uncovered = crate::RustRedPUncoveredPolicy::Retain;
    let value = all.evaluate(&retain, corner.as_view()).unwrap();
    assert!(value.to_string().contains("PResidual"), "{value}");
}

/// A four-loop top, when the four-loop package is given.
#[test]
#[ignore = "a four-loop sweep (VAKINT_TEST_P_LIBRARY_1_4)"]
fn swept_four_loop_top_equals_the_tables() {
    let Some(engine) = four_loop_engine() else {
        return;
    };
    assert_always_equals_tables(&engine, "topo(P4L_LA4(p(1),1,1,1,1,1,1,1,1,1,1,1))");
}

/// The five-loop evidence on real keys: `VAKINT_SWEEP_INPUT` (an input over
/// families of the package `VAKINT_TEST_P_LIBRARY_1_5`), `VAKINT_SWEEP_CORES`
/// cores and, with `VAKINT_SWEEP_EXPECT=tables`, the tables' value to equal
/// (otherwise the tables must refuse the key). The swept value goes to the
/// file `VAKINT_SWEEP_OUT`.
#[test]
#[ignore = "five-loop sweep (VAKINT_TEST_P_LIBRARY_1_5, five-loop build)"]
fn swept_five_loop_input() {
    use rustred_app::propagator::{PLibraryOptions, PLibrarySource, load_p_library};
    let (Some(directory), Ok(input)) = (
        std::env::var_os("VAKINT_TEST_P_LIBRARY_1_5"),
        std::env::var("VAKINT_SWEEP_INPUT"),
    ) else {
        eprintln!(
            "swept_five_loop_input: skipped (VAKINT_TEST_P_LIBRARY_1_5 and VAKINT_SWEEP_INPUT are not \
             both set)"
        );
        return;
    };
    let library = load_p_library(
        PLibrarySource::Directory(directory.into()),
        &PLibraryOptions {
            verify_descent: false,
        },
    )
    .unwrap();
    let mut engine = Vakint::new().unwrap();
    engine.inject_p_library(library).unwrap();
    let cores: usize = std::env::var("VAKINT_SWEEP_CORES")
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(1);
    let atom = parse(&input);
    let run = |policy| {
        let mut settings = settings(policy, f64::INFINITY, None);
        settings.n_cores = cores;
        let clock = std::time::Instant::now();
        let value = engine.evaluate(&settings, atom.as_view());
        println!(
            "FIVE_LOOP {policy:?} {:.1} s stats {:?} value {}",
            clock.elapsed().as_secs_f64(),
            last_stats(),
            value
                .as_ref()
                .map(|v| v.to_string().len().to_string())
                .unwrap_or_else(|e| format!("ERR {e}"))
        );
        value
    };
    let tables = run(RustRedPSweepPolicy::Off);
    if std::env::var("VAKINT_SWEEP_EXPECT").as_deref() == Ok("tables") {
        let tables = tables.unwrap();
        let swept = run(RustRedPSweepPolicy::Always).unwrap();
        assert!(last_stats().sweeps > 0);
        assert_equal(&swept, &tables, &input);
    } else {
        assert!(
            matches!(&tables, Err(VakintError::RustRedEvaluation(error)) if error.p_refusal().is_some()),
            "the tables must refuse {input}"
        );
        let swept = run(RustRedPSweepPolicy::WhenRefused).unwrap();
        assert!(last_stats().sweeps > 0);
        if let Some(path) = std::env::var_os("VAKINT_SWEEP_OUT") {
            std::fs::write(path, swept.to_canonical_string()).unwrap();
        }
    }
}

// The route per key: `node_policy`, keyed by the library node of a key's
// sector.

/// Two keys of the ladder frame in ONE channel (the spectator `ca`, one scale
/// power): its corner (the top sector) and a dotted key of a sector with one
/// line pinched; and the corner of the non-planar top in another channel.
const TWO_SECTORS: &str = "ca*(topo(P3L_LA(p(1),1,1,1,1,1,1,1,1)) \
                           + topo(P3L_LA(p(1),2,1,1,1,1,1,1,0))) \
                           + cf*topo(P3L_NO(p(1),1,1,1,1,1,1,1,1))";

/// [`settings`] with the node map `map`.
fn mapped(
    policy: RustRedPSweepPolicy,
    limit: f64,
    directory: Option<&Path>,
    map: &[(usize, RustRedPSweepPolicy)],
) -> VakintSettings {
    let mut settings = settings(policy, limit, directory);
    settings.rustred_p_sweep.node_policy = map.iter().copied().collect();
    settings
}

/// The family name of the top presentation of `family` in the engine's library.
fn top_family(engine: &Vakint, family: &str) -> String {
    let handle = engine.p_library().unwrap();
    let top = handle.library.top_presentation(family).unwrap();
    handle.library.presentation(top).family.name().to_owned()
}

/// The node of the sector of `powers` (the presentation's slots) on the top
/// presentation of `family`.
fn node_of(engine: &Vakint, family: &str, powers: &[i64]) -> Option<usize> {
    let handle = engine.p_library().unwrap();
    let library = &handle.library;
    let top = library.top_presentation(family).unwrap();
    sector_node(library, &owner_sectors(library), top, powers)
}

/// The demand of every package of a campaign, by family: per right-hand side
/// its terms (powers on the presentation's slots, coefficient).
fn package_demands(outcome: &PSweepCampaign) -> BTreeMap<String, Vec<Vec<(Vec<i64>, String)>>> {
    outcome
        .units
        .iter()
        .map(|unit| {
            let demand: rustred::propagator::sweep::SweepDemand =
                serde_json::from_slice(&std::fs::read(unit.directory.join("demand.json")).unwrap())
                    .unwrap();
            (
                unit.family.clone(),
                demand.sums.into_iter().map(|sum| sum.terms).collect(),
            )
        })
        .collect()
}

/// The nodes of the keys of [`TWO_SECTORS`] as the sweep sees them (the demand
/// of the call under `Always`): the ladder's corner, its pinched key, the
/// non-planar corner. Checked: the two ladder keys are one right-hand side,
/// and the three nodes differ.
fn two_sector_nodes(engine: &Vakint) -> (usize, usize, usize) {
    let [corner, pinched, other] = two_sector_keys(engine);
    let corner = node_of(engine, "P3L_LA", &corner).expect("the corner's node");
    let pinched = node_of(engine, "P3L_LA", &pinched).expect("the pinched key's node");
    let other = node_of(engine, "P3L_NO", &other).expect("the non-planar node");
    assert!(
        corner != pinched && corner != other && pinched != other,
        "{corner} {pinched} {other}"
    );
    (corner, pinched, other)
}

/// The keys of [`TWO_SECTORS`] on their presentations' slots, as the sweep
/// sees them: the ladder's corner, its pinched key, the non-planar corner.
fn two_sector_keys(engine: &Vakint) -> [Vec<i64>; 3] {
    let directory = tempfile::tempdir().unwrap();
    let outcome = campaign(
        engine
            .evaluate(
                &settings(RustRedPSweepPolicy::Always, 0.0, Some(directory.path())),
                parse(TWO_SECTORS).as_view(),
            )
            .unwrap_err(),
    );
    let demands = package_demands(&outcome);
    let ladder = &demands[&top_family(engine, "P3L_LA")];
    assert_eq!(ladder.len(), 1, "one channel: {ladder:?}");
    assert_eq!(ladder[0].len(), 2, "two keys: {ladder:?}");
    let lines = |powers: &[i64]| powers.iter().filter(|&&power| power > 0).count();
    let mut keys: Vec<Vec<i64>> = ladder[0].iter().map(|(powers, _)| powers.clone()).collect();
    keys.sort_by_key(|powers| std::cmp::Reverse(lines(powers)));
    let non_planar = demands[&top_family(engine, "P3L_NO")][0][0].0.clone();
    [keys[0].clone(), keys[1].clone(), non_planar]
}

/// The demand files of a campaign's packages, by family (bytes).
fn package_bytes(outcome: &PSweepCampaign) -> BTreeMap<String, (String, Vec<u8>, Vec<u8>)> {
    outcome
        .units
        .iter()
        .map(|unit| {
            let read = |file: &str| std::fs::read(unit.directory.join(file)).unwrap();
            (
                unit.family.clone(),
                (
                    unit.digest.clone(),
                    read("demand.json"),
                    read("vakint.json"),
                ),
            )
        })
        .collect()
}

/// The counters of the last call that do not depend on time.
fn counters() -> [usize; 5] {
    let stats = last_stats();
    [
        stats.reductions,
        stats.sweeps,
        stats.sweep_sums,
        stats.sweep_keys,
        stats.sweep_results_read,
    ]
}

/// Without entries (the default) the node map changes nothing; entries that
/// repeat the policy route as the empty map: the same packages byte for byte,
/// the same counters, values, route line and texts. (The byte comparison
/// with the build before the field is the lane's A/B record.)
#[test]
fn an_empty_node_map_is_the_policy_alone() {
    assert!(RustRedPSweepSettings::default().node_policy.is_empty());
    let engine = Vakint::new().unwrap();
    let (corner, pinched, other) = two_sector_nodes(&engine);
    let atom = parse(TWO_SECTORS);
    let repeat = |policy| [(corner, policy), (pinched, policy), (other, policy)];
    let (a, b) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
    let empty = settings(RustRedPSweepPolicy::Always, 0.0, Some(a.path()));
    let same = mapped(
        RustRedPSweepPolicy::Always,
        0.0,
        Some(b.path()),
        &repeat(RustRedPSweepPolicy::Always),
    );
    let first = campaign(engine.evaluate(&empty, atom.as_view()).unwrap_err());
    let first_counters = counters();
    let second = campaign(engine.evaluate(&same, atom.as_view()).unwrap_err());
    assert_eq!(counters(), first_counters);
    assert_eq!(package_bytes(&first), package_bytes(&second));
    assert_eq!(first.units.len(), 2);
    for policy in [RustRedPSweepPolicy::Off, RustRedPSweepPolicy::WhenRefused] {
        let alone = engine
            .evaluate(&settings(policy, 1.0, None), atom.as_view())
            .unwrap();
        let alone_counters = counters();
        let with = engine
            .evaluate(&mapped(policy, 1.0, None, &repeat(policy)), atom.as_view())
            .unwrap();
        assert_eq!(counters(), alone_counters, "{policy:?}");
        assert_eq!(with, alone, "{policy:?}");
    }
    assert_eq!(route_line(&empty), " sweep=Always");
    assert_eq!(route_line(&same), " sweep=Always");
    assert_eq!(described(&empty), "Always");
}

/// A node mapped to `Always` under the policy `Off`: only the keys of that
/// sector form the sweep's demand, even beside a key of another sector of the
/// same frame in the same channel; the other keys go to the tables.
#[test]
fn a_node_mapped_to_always_under_off_sweeps_only_its_sector() {
    let engine = Vakint::new().unwrap();
    let (corner, _, _) = two_sector_nodes(&engine);
    let directory = tempfile::tempdir().unwrap();
    let settings = mapped(
        RustRedPSweepPolicy::Off,
        0.0,
        Some(directory.path()),
        &[(corner, RustRedPSweepPolicy::Always)],
    );
    assert!(active(&settings));
    assert_eq!(route_line(&settings), " sweep=Always");
    let outcome = campaign(
        engine
            .evaluate(&settings, parse(TWO_SECTORS).as_view())
            .unwrap_err(),
    );
    let stats = last_stats();
    let demands = package_demands(&outcome);
    assert_eq!(demands.len(), 1, "{outcome}");
    let ladder = &demands[&top_family(&engine, "P3L_LA")];
    assert_eq!(ladder.len(), 1, "{ladder:?}");
    assert_eq!(ladder[0].len(), 1, "only the corner: {ladder:?}");
    assert_eq!(node_of(&engine, "P3L_LA", &ladder[0][0].0), Some(corner));
    // the pinched key (its own reduction) and the non-planar channel
    assert_eq!((stats.reductions, stats.sweeps), (2, 0), "{stats:?}");
}

/// A node mapped to `Off` under the policy `Always`: its keys go to the
/// tables, the other keys of the same frame and channel to the sweep.
#[test]
fn a_node_mapped_to_off_under_always_stays_with_the_tables() {
    let engine = Vakint::new().unwrap();
    let (corner, pinched, other) = two_sector_nodes(&engine);
    let directory = tempfile::tempdir().unwrap();
    let outcome = campaign(
        engine
            .evaluate(
                &mapped(
                    RustRedPSweepPolicy::Always,
                    0.0,
                    Some(directory.path()),
                    &[(corner, RustRedPSweepPolicy::Off)],
                ),
                parse(TWO_SECTORS).as_view(),
            )
            .unwrap_err(),
    );
    assert_eq!(last_stats().reductions, 1, "the corner by the tables");
    let demands = package_demands(&outcome);
    assert_eq!(demands.len(), 2, "{outcome}");
    let ladder = &demands[&top_family(&engine, "P3L_LA")];
    assert_eq!(ladder.len(), 1);
    assert_eq!(ladder[0].len(), 1, "only the pinched key: {ladder:?}");
    assert_eq!(node_of(&engine, "P3L_LA", &ladder[0][0].0), Some(pinched));
    // the whole non-planar channel to the tables: no package of it
    let directory = tempfile::tempdir().unwrap();
    let outcome = campaign(
        engine
            .evaluate(
                &mapped(
                    RustRedPSweepPolicy::Always,
                    0.0,
                    Some(directory.path()),
                    &[(other, RustRedPSweepPolicy::Off)],
                ),
                parse(TWO_SECTORS).as_view(),
            )
            .unwrap_err(),
    );
    let families: Vec<String> = package_demands(&outcome).into_keys().collect();
    assert_eq!(families, [top_family(&engine, "P3L_LA")], "{outcome}");
    assert_eq!(last_stats().reductions, 1);
}

/// A node mapped to `WhenRefused` takes the tables first: keys the tables
/// cover stay with them, under the policy `Off` (nothing is swept) and under
/// `Always` (the other keys of the frame are swept).
#[test]
fn a_node_mapped_to_when_refused_takes_the_tables_first() {
    let engine = Vakint::new().unwrap();
    let (corner, pinched, _) = two_sector_nodes(&engine);
    let atom = parse(TWO_SECTORS);
    let tables = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Off, 1.0, None),
            atom.as_view(),
        )
        .unwrap();
    let when = mapped(
        RustRedPSweepPolicy::Off,
        1.0,
        None,
        &[(corner, RustRedPSweepPolicy::WhenRefused)],
    );
    assert_eq!(route_line(&when), " sweep=WhenRefused");
    let value = engine.evaluate(&when, atom.as_view()).unwrap();
    assert_eq!(last_stats().sweeps, 0);
    assert_eq!(value, tables);
    let directory = tempfile::tempdir().unwrap();
    let outcome = campaign(
        engine
            .evaluate(
                &mapped(
                    RustRedPSweepPolicy::Always,
                    0.0,
                    Some(directory.path()),
                    &[(pinched, RustRedPSweepPolicy::WhenRefused)],
                ),
                atom.as_view(),
            )
            .unwrap_err(),
    );
    let demands = package_demands(&outcome);
    let ladder = &demands[&top_family(&engine, "P3L_LA")];
    assert_eq!(ladder[0].len(), 1, "only the corner: {ladder:?}");
    assert_eq!(node_of(&engine, "P3L_LA", &ladder[0][0].0), Some(corner));
}

/// A node index that is not a node of the library is ignored (no error): the
/// packages and values are those without it. An entry other than `Off` still
/// puts the call on the sweep's route (the route line records it).
#[test]
fn an_unknown_node_is_ignored() {
    let engine = Vakint::new().unwrap();
    let unknown = u32::MAX as usize + 1;
    let atom = parse(TWO_SECTORS);
    let (a, b) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
    let alone = campaign(
        engine
            .evaluate(
                &settings(RustRedPSweepPolicy::Always, 0.0, Some(a.path())),
                atom.as_view(),
            )
            .unwrap_err(),
    );
    let with = campaign(
        engine
            .evaluate(
                &mapped(
                    RustRedPSweepPolicy::Always,
                    0.0,
                    Some(b.path()),
                    &[(unknown, RustRedPSweepPolicy::Off)],
                ),
                atom.as_view(),
            )
            .unwrap_err(),
    );
    assert_eq!(package_bytes(&alone), package_bytes(&with));
    let tables = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Off, 1.0, None),
            atom.as_view(),
        )
        .unwrap();
    let on = mapped(
        RustRedPSweepPolicy::Off,
        0.0,
        None,
        &[(unknown, RustRedPSweepPolicy::Always)],
    );
    assert_eq!(route_line(&on), " sweep=Always");
    let value = engine.evaluate(&on, atom.as_view()).unwrap();
    assert_eq!(last_stats().sweeps, 0);
    assert_eq!(value, tables);
}

/// The `Debug` text of the settings gains `, node_policy: {..}` after
/// `min_loops` (the text a caller records with its settings), and nothing
/// else.
#[test]
fn the_debug_text_gains_the_node_map() {
    let default = RustRedPSweepSettings::default();
    assert_eq!(
        format!("{default:?}"),
        "RustRedPSweepSettings { policy: Off, cost_limit_core_hours: 2.0, campaign_directory: None, \
         accept_uncertified: false, data: FromExternalData, require_data: false, cache: Default, \
         min_loops: 0, node_policy: {}, package_first: false }"
    );
    assert!(
        format!("{default:#?}")
            .ends_with("    min_loops: 0,\n    node_policy: {},\n    package_first: false,\n}")
    );
    let mut listed = default.clone();
    listed.node_policy = BTreeMap::from([
        (2420, RustRedPSweepPolicy::WhenRefused),
        (25, RustRedPSweepPolicy::Always),
    ]);
    listed.package_first = true;
    assert!(format!("{listed:?}").ends_with(
        ", min_loops: 0, node_policy: {25: Always, 2420: WhenRefused}, package_first: true }"
    ));
    assert!(format!("{listed:#?}").ends_with(
        "    min_loops: 0,\n    node_policy: {\n        25: Always,\n        2420: WhenRefused,\n    },\n    \
         package_first: true,\n}"
    ));
    let settings = format!("{:?}", VakintSettings::default());
    assert!(
        settings.contains("min_loops: 0, node_policy: {}, package_first: false }"),
        "{settings}"
    );
    assert_eq!(
        described(&VakintSettings {
            rustred_p_sweep: listed,
            ..VakintSettings::default()
        }),
        "Off (node_policy {25: Always, 2420: WhenRefused})"
    );
}

/// The lookup of a key's sector agrees with RustRed's own (`PEngine::
/// sector_owner`, reached through `sweep_refusal` on a copy of the four-loop
/// package of `VAKINT_TEST_P_LIBRARY_1_4` whose classes are all declared not
/// closed: the refusal names the owner class of the key's sector) on every
/// subset of the lines of the three- and four-loop tops, with a dot and an
/// ISP power; the class gives the node.
#[test]
fn sector_lookup_mirrors_rustreds_sector_owner() {
    let Some(package) = std::env::var_os("VAKINT_TEST_P_LIBRARY_1_4") else {
        eprintln!("VAKINT_TEST_P_LIBRARY_1_4 unset: skipped");
        return;
    };
    use rustred::propagator::presentation::Slot;
    let scratch = tempfile::tempdir().unwrap();
    let copy = scratch.path().join("package");
    copy_package(Path::new(&package), &copy);
    let labels = owner_labels(&copy);
    let engine = open_nodes_engine(&copy, &labels);
    let handle = engine.p_library().unwrap();
    let library = &handle.library;
    let owners = owner_sectors(library);
    let (mut classes, mut none) = (std::collections::BTreeSet::new(), 0);
    for family in ["P3L_LA", "P3L_BE", "P3L_NO", "P4L_LA4"] {
        let Some(top) = library.top_presentation(family) else {
            continue;
        };
        let slots = &library.presentation(top).slots;
        let lines: Vec<usize> = (0..slots.len())
            .filter(|&slot| matches!(slots[slot], Slot::Line(_)))
            .collect();
        let isp = (0..slots.len()).find(|&slot| matches!(slots[slot], Slot::Isp(_)));
        for subset in 1_u64..1 << lines.len() {
            let mut powers = vec![0_i64; slots.len()];
            for (bit, &slot) in lines.iter().enumerate() {
                if subset >> bit & 1 == 1 {
                    powers[slot] = 1;
                }
            }
            let mut variants = vec![powers.clone()];
            let first = lines[subset.trailing_zeros() as usize];
            let mut dotted = powers.clone();
            dotted[first] = 2;
            variants.push(dotted);
            if let Some(isp) = isp {
                let mut numerator = powers.clone();
                numerator[isp] = -2;
                variants.push(numerator);
            }
            for powers in variants {
                let key = IntegralKey::try_new(powers.iter().copied()).unwrap();
                let engine_class = match library.sweep_refusal(top, &[key]) {
                    Ok(Some(PError::NodeNotClosed { class, .. })) => Some(class),
                    _ => None,
                };
                let mirrored = sector_class(library, &owners, top, &powers);
                assert_eq!(mirrored, engine_class, "{family} {powers:?}");
                match mirrored {
                    Some(class) => {
                        classes.insert(class);
                        let node = library.census().classes[&class].node;
                        assert_eq!(
                            sector_node(library, &owners, top, &powers),
                            node.map(|node| node.0 as usize)
                        );
                    }
                    None => none += 1,
                }
            }
        }
    }
    eprintln!(
        "sector lookup: {} classes met, {none} keys without a class",
        classes.len()
    );
    assert!(classes.len() >= 20, "{}", classes.len());
}

/// A node mapped to `WhenRefused` sends the keys the tables refuse to the sweep
/// (the ladder's corner as a node without rules, on a copy of the four-loop
/// package of `VAKINT_TEST_P_LIBRARY_1_4`), while a closed node's keys stay
/// with the tables; mapped `Off`, the refusal is the tables'.
#[test]
fn a_mapped_when_refused_node_sends_refused_keys_to_the_sweep() {
    let Some(package) = std::env::var_os("VAKINT_TEST_P_LIBRARY_1_4") else {
        eprintln!("VAKINT_TEST_P_LIBRARY_1_4 unset: skipped");
        return;
    };
    let scratch = tempfile::tempdir().unwrap();
    let copy = scratch.path().join("package");
    copy_package(Path::new(&package), &copy);
    let corner = parse("topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))");
    let labels = owner_labels(&copy);
    let off = settings(RustRedPSweepPolicy::Off, 1.0, None);
    let all = open_nodes_engine(&copy, &labels);
    let class = match all.evaluate(&off, corner.as_view()).unwrap_err() {
        VakintError::RustRedEvaluation(error) => match error.p_refusal() {
            Some(PError::NodeNotClosed { class, .. }) => *class,
            other => panic!("{other:?}"),
        },
        other => panic!("{other}"),
    };
    let hex = format!("{:016x}", class.0);
    let label: Vec<String> = labels
        .into_iter()
        .filter(|label| label.ends_with(&hex))
        .collect();
    assert_eq!(label.len(), 1, "class {hex}: {label:?}");
    let open = open_nodes_engine(&copy, &label);
    let node = open.p_library().unwrap().library.census().classes[&class]
        .node
        .expect("the corner's node")
        .0 as usize;
    let input = parse("topo(P3L_LA(p(1),1,1,1,1,1,1,1,1)) + ca*topo(P3L_NO(p(1),1,1,1,1,1,1,1,1))");
    let directory = tempfile::tempdir().unwrap();
    let outcome = campaign(
        open.evaluate(
            &mapped(
                RustRedPSweepPolicy::Off,
                0.0,
                Some(directory.path()),
                &[(node, RustRedPSweepPolicy::WhenRefused)],
            ),
            input.as_view(),
        )
        .unwrap_err(),
    );
    let families: Vec<String> = package_demands(&outcome).into_keys().collect();
    assert_eq!(families, [top_family(&open, "P3L_LA")], "{outcome}");
    assert_eq!(last_stats().reductions, 1, "the non-planar channel");
    for refusing in [
        off.clone(),
        mapped(
            RustRedPSweepPolicy::WhenRefused,
            0.0,
            Some(directory.path()),
            &[(node, RustRedPSweepPolicy::Off)],
        ),
    ] {
        let error = open.evaluate(&refusing, input.as_view()).unwrap_err();
        assert!(
            matches!(&error, VakintError::RustRedEvaluation(error)
                if matches!(error.p_refusal(), Some(PError::NodeNotClosed { .. }))),
            "{error}"
        );
    }
}

/// The per-channel sum of the two routes equals the tables exactly: two
/// sectors of one frame in one channel, the corner swept and the pinched key
/// by the tables (the policy `Off`, the corner's node `Always`), and the
/// reverse (`Always`, the corner's node `Off`).
#[test]
fn swept_two_sectors_of_one_frame_in_one_channel_equal_the_tables() {
    let engine = Vakint::new().unwrap();
    let (corner, _, _) = two_sector_nodes(&engine);
    let atom = parse(TWO_SECTORS);
    let tables = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Off, 1.0, None),
            atom.as_view(),
        )
        .unwrap();
    for (policy, mapped_to, expected) in [
        (
            RustRedPSweepPolicy::Off,
            RustRedPSweepPolicy::Always,
            // one sweep of the corner; the pinched key and the non-planar channel by the tables
            (2, 1, 1, 1),
        ),
        (
            RustRedPSweepPolicy::Always,
            RustRedPSweepPolicy::Off,
            // the corner by the tables; sweeps of the pinched key and of the non-planar corner
            (1, 2, 2, 2),
        ),
    ] {
        let value = engine
            .evaluate(
                &mapped(policy, f64::INFINITY, None, &[(corner, mapped_to)]),
                atom.as_view(),
            )
            .unwrap();
        let stats = last_stats();
        assert_eq!(
            (
                stats.reductions,
                stats.sweeps,
                stats.sweep_sums,
                stats.sweep_keys
            ),
            expected,
            "{policy:?}: {stats:?}"
        );
        assert_equal(&value, &tables, &format!("{policy:?}"));
    }
}

// Package-first rounds (`package_first`): the keys whose route is known
// without table work are packaged before any table work, and a round that
// writes a package does no table work.

/// [`mapped`] with `package_first` set.
fn package_first(
    policy: RustRedPSweepPolicy,
    limit: f64,
    directory: Option<&Path>,
    map: &[(usize, RustRedPSweepPolicy)],
) -> VakintSettings {
    let mut settings = mapped(policy, limit, directory, map);
    settings.rustred_p_sweep.package_first = true;
    settings
}

/// The package directories of `directory`.
fn package_directories(directory: &Path) -> Vec<std::path::PathBuf> {
    let mut found: Vec<_> = std::fs::read_dir(directory)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.is_dir())
        .collect();
    found.sort();
    found
}

/// A round that writes a package does no table work, and writes the same
/// package as without the setting (no `WhenRefused` key: the same demand); the
/// same with the empty map and a loop floor. A round that writes no package
/// is the round without the setting.
#[test]
fn a_package_first_round_does_no_table_work() {
    assert!(!RustRedPSweepSettings::default().package_first);
    let engine = Vakint::new().unwrap();
    let (corner, _, _) = two_sector_nodes(&engine);
    let atom = parse(TWO_SECTORS);
    let (a, b) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
    let map = [(corner, RustRedPSweepPolicy::Always)];
    let plain = campaign(
        engine
            .evaluate(
                &mapped(RustRedPSweepPolicy::Off, 0.0, Some(a.path()), &map),
                atom.as_view(),
            )
            .unwrap_err(),
    );
    assert_eq!(last_stats().reductions, 2);
    let first = campaign(
        engine
            .evaluate(
                &package_first(RustRedPSweepPolicy::Off, 0.0, Some(b.path()), &map),
                atom.as_view(),
            )
            .unwrap_err(),
    );
    assert_eq!((last_stats().reductions, last_stats().sweeps), (0, 0));
    assert_eq!(package_bytes(&first), package_bytes(&plain));
    // The empty map under Always: the same packages. (Each loop count of an
    // evaluation is a batch of its own, with its own statistics.)
    let (c, d) = (tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap());
    let plain = settings(RustRedPSweepPolicy::Always, 0.0, Some(c.path()));
    let mut first = settings(RustRedPSweepPolicy::Always, 0.0, Some(d.path()));
    first.rustred_p_sweep.package_first = true;
    let plain = campaign(engine.evaluate(&plain, atom.as_view()).unwrap_err());
    let plain_counters = counters();
    let first = campaign(engine.evaluate(&first, atom.as_view()).unwrap_err());
    assert_eq!(counters(), plain_counters);
    assert_eq!(first.units.len(), 2);
    assert_eq!(package_bytes(&first), package_bytes(&plain));
    // No package to write (covered WhenRefused keys): the round without it.
    let when = [(corner, RustRedPSweepPolicy::WhenRefused)];
    let value = engine
        .evaluate(
            &mapped(RustRedPSweepPolicy::Off, 1.0, None, &when),
            atom.as_view(),
        )
        .unwrap();
    let counted = counters();
    let with = engine
        .evaluate(
            &package_first(RustRedPSweepPolicy::Off, 1.0, None, &when),
            atom.as_view(),
        )
        .unwrap();
    assert_eq!(counters(), counted);
    assert_eq!(with, value);
}

/// The packages of the keys whose route is known without table work are
/// written BEFORE any table work: with the ladder's corner a node without
/// rules (a copy of the four-loop package of `VAKINT_TEST_P_LIBRARY_1_4`) and
/// the policy `Off`, its key makes the tables refuse; the non-planar corner is
/// mapped `Always`. Without the setting the refusal comes first and no package
/// is written; with it the package is written and the round ends with it.
#[test]
fn package_first_writes_its_packages_before_the_table_work() {
    let Some(package) = std::env::var_os("VAKINT_TEST_P_LIBRARY_1_4") else {
        eprintln!("VAKINT_TEST_P_LIBRARY_1_4 unset: skipped");
        return;
    };
    let scratch = tempfile::tempdir().unwrap();
    let copy = scratch.path().join("package");
    copy_package(Path::new(&package), &copy);
    let complete = four_loop_engine().unwrap();
    let [corner, _, other] = two_sector_keys(&complete);
    let handle = complete.p_library().unwrap();
    let library = &handle.library;
    let owners = owner_sectors(library);
    let ladder = library.top_presentation("P3L_LA").unwrap();
    let class = sector_class(library, &owners, ladder, &corner).unwrap();
    let hex = format!("{:016x}", class.0);
    let label: Vec<String> = owner_labels(&copy)
        .into_iter()
        .filter(|label| label.ends_with(&hex))
        .collect();
    assert_eq!(label.len(), 1, "class {hex}: {label:?}");
    let open = open_nodes_engine(&copy, &label);
    let non_planar = node_of(&open, "P3L_NO", &other).unwrap();
    let input = parse("topo(P3L_LA(p(1),1,1,1,1,1,1,1,1)) + cf*topo(P3L_NO(p(1),1,1,1,1,1,1,1,1))");
    let map = [(non_planar, RustRedPSweepPolicy::Always)];
    let a = tempfile::tempdir().unwrap();
    let error = open
        .evaluate(
            &mapped(RustRedPSweepPolicy::Off, 0.0, Some(a.path()), &map),
            input.as_view(),
        )
        .unwrap_err();
    assert!(
        matches!(&error, VakintError::RustRedEvaluation(error)
            if matches!(error.p_refusal(), Some(PError::NodeNotClosed { .. }))),
        "{error}"
    );
    assert!(package_directories(a.path()).is_empty());
    let b = tempfile::tempdir().unwrap();
    let outcome = campaign(
        open.evaluate(
            &package_first(RustRedPSweepPolicy::Off, 0.0, Some(b.path()), &map),
            input.as_view(),
        )
        .unwrap_err(),
    );
    assert_eq!(last_stats().reductions, 0);
    let families: Vec<String> = package_demands(&outcome).into_keys().collect();
    assert_eq!(families, [top_family(&open, "P3L_NO")], "{outcome}");
    assert_eq!(package_directories(b.path()).len(), 1);
}

/// The round trip of a package-first round: the package of the corner's node
/// (mapped `Always` under `Off`) is written with no table work, run by the
/// command's own function, and the next round reads it, reduces the other
/// keys by the tables and equals the tables' value exactly.
#[test]
fn swept_a_package_first_round_trip_equals_the_tables() {
    let engine = Vakint::new().unwrap();
    let (corner, _, _) = two_sector_nodes(&engine);
    let atom = parse(TWO_SECTORS);
    let tables = engine
        .evaluate(
            &settings(RustRedPSweepPolicy::Off, 1.0, None),
            atom.as_view(),
        )
        .unwrap();
    let directory = tempfile::tempdir().unwrap();
    let settings = package_first(
        RustRedPSweepPolicy::Off,
        0.0,
        Some(directory.path()),
        &[(corner, RustRedPSweepPolicy::Always)],
    );
    let outcome = campaign(engine.evaluate(&settings, atom.as_view()).unwrap_err());
    assert_eq!(last_stats().reductions, 0);
    assert_eq!(outcome.units.len(), 1);
    let report = rustred_app::tangent_sweep(
        &outcome.units[0].directory.join("spec.json"),
        &rustred_app::TangentSweepMode::Exact,
    )
    .unwrap();
    assert_eq!(report.report.status, "ok");
    let value = engine.evaluate(&settings, atom.as_view()).unwrap();
    let stats = last_stats();
    assert_eq!(
        (stats.sweep_results_read, stats.sweeps, stats.reductions),
        (1, 0, 2),
        "{stats:?}"
    );
    assert_equal(&value, &tables, "the package-first round trip");
}

/// A `WhenRefused` key that the tables refuse only on the attempt (its own
/// node is closed, its reduction reaches a node without rules) beside an
/// `Always` key of the same frame and channel, in package-first rounds: the
/// first round packages the `Always` key alone; after its run, the second
/// round reads that result, makes the table attempt, and writes a SECOND
/// package for the refused key; the first package's demand is unchanged.
/// Without the setting both keys are one right-hand side of one package. (A
/// copy of the four-loop package of `VAKINT_TEST_P_LIBRARY_1_4`.)
#[test]
fn swept_a_key_refused_on_the_attempt_gets_a_second_package() {
    let Some(package) = std::env::var_os("VAKINT_TEST_P_LIBRARY_1_4") else {
        eprintln!("VAKINT_TEST_P_LIBRARY_1_4 unset: skipped");
        return;
    };
    use rustred::propagator::presentation::Slot;
    let scratch = tempfile::tempdir().unwrap();
    let copy = scratch.path().join("package");
    copy_package(Path::new(&package), &copy);
    let complete = four_loop_engine().unwrap();
    let [corner, pinched, _] = two_sector_keys(&complete);
    let handle = complete.p_library().unwrap();
    let library = &handle.library;
    let owners = owner_sectors(library);
    let ladder = library.top_presentation("P3L_LA").unwrap();
    let pinched_class = sector_class(library, &owners, ladder, &pinched).unwrap();
    let labels = owner_labels(&copy);
    let corner_alone = parse("ca*topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))");
    let off = settings(RustRedPSweepPolicy::Off, 1.0, None);
    // A node without rules among the corner's one-line pinches, other than the
    // pinched key's, that the corner's reduction reaches (its own node stays
    // closed, so the refusal is not certain).
    let slots = &library.presentation(ladder).slots;
    let lines: Vec<usize> = (0..slots.len())
        .filter(|&slot| matches!(slots[slot], Slot::Line(_)))
        .collect();
    let open = lines
        .iter()
        .filter_map(|&slot| {
            let mut powers = corner.clone();
            powers[slot] = 0;
            let class = sector_class(library, &owners, ladder, &powers)?;
            (class != pinched_class).then_some(class)
        })
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .find_map(|class| {
            let hex = format!("{:016x}", class.0);
            let label: Vec<String> = labels
                .iter()
                .filter(|label| label.ends_with(&hex))
                .cloned()
                .collect();
            let engine = open_nodes_engine(&copy, &label);
            let refused = matches!(engine.evaluate(&off, corner_alone.as_view()),
                Err(VakintError::RustRedEvaluation(error))
                    if matches!(error.p_refusal(), Some(PError::NodeNotClosed { .. })));
            refused.then_some(engine)
        })
        .expect("a pinch of the corner whose node, without rules, its reduction reaches");
    let map = [
        (
            node_of(&open, "P3L_LA", &pinched).unwrap(),
            RustRedPSweepPolicy::Always,
        ),
        (
            node_of(&open, "P3L_LA", &corner).unwrap(),
            RustRedPSweepPolicy::WhenRefused,
        ),
    ];
    let input =
        parse("ca*(topo(P3L_LA(p(1),1,1,1,1,1,1,1,1)) + topo(P3L_LA(p(1),2,1,1,1,1,1,1,0)))");
    let terms = |outcome: &PSweepCampaign| {
        let demands = package_demands(outcome);
        demands[&top_family(&open, "P3L_LA")]
            .iter()
            .map(|sum| {
                let mut keys: Vec<Vec<i64>> =
                    sum.iter().map(|(powers, _)| powers.clone()).collect();
                keys.sort();
                keys
            })
            .collect::<Vec<_>>()
    };
    // Without the setting: one package, both keys in one right-hand side.
    let plain = tempfile::tempdir().unwrap();
    let whole = campaign(
        open.evaluate(
            &mapped(RustRedPSweepPolicy::Off, 0.0, Some(plain.path()), &map),
            input.as_view(),
        )
        .unwrap_err(),
    );
    let mut both = vec![corner.clone(), pinched.clone()];
    both.sort();
    assert_eq!(terms(&whole), [both]);
    // Package-first: the first round packages the `Always` key alone.
    let directory = tempfile::tempdir().unwrap();
    let settings = package_first(RustRedPSweepPolicy::Off, 0.0, Some(directory.path()), &map);
    let first = campaign(open.evaluate(&settings, input.as_view()).unwrap_err());
    assert_eq!(last_stats().reductions, 0);
    assert_eq!(terms(&first), [vec![pinched.clone()]]);
    let first_demand = std::fs::read(first.units[0].directory.join("demand.json")).unwrap();
    let report = rustred_app::tangent_sweep(
        &first.units[0].directory.join("spec.json"),
        &rustred_app::TangentSweepMode::Exact,
    )
    .unwrap();
    assert_eq!(report.report.status, "ok");
    // The second round: the first result read, the corner refused on the
    // attempt, a second package for it alone.
    let second = campaign(open.evaluate(&settings, input.as_view()).unwrap_err());
    assert_eq!(last_stats().sweep_results_read, 1);
    assert_eq!(terms(&second), [vec![corner.clone()]]);
    assert_ne!(second.units[0].digest, first.units[0].digest);
    assert_ne!(second.units[0].digest, whole.units[0].digest);
    assert_eq!(package_directories(directory.path()).len(), 2);
    assert_eq!(
        std::fs::read(first.units[0].directory.join("demand.json")).unwrap(),
        first_demand
    );
}
