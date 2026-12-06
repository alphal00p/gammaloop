//! B7 of the pooled stage d) (lane vkpool1): route (B) in a bucket job
//! ([`super::pbatch`], `FORMAT.md` section 9), rounds 1 and 2 against
//! RustRed's batch runner (`PLibrary::batch_plan` / `batch_run`), and the
//! hard errors of round 2.

#![allow(clippy::result_large_err)]

use std::path::{Path, PathBuf};
use std::sync::LazyLock;

use std::collections::BTreeMap;

use rustred::propagator::batch::{
    self, P_BATCH_ERROR_SCHEMA, P_BATCH_POOL_SCHEMA, PBatchError, PBatchErrorReason,
    PBatchErrorRhs, PBatchPool, PBatchPoolLibrary, PBatchPoolMember, PBatchResult,
};
use rustred::propagator::batch_run::{PBatchMode, PBatchRunOptions};
use rustred::propagator::library::PContentDigest;
use sha2::Digest as _;
use symbolica::atom::Atom;

use super::{
    LowerOptions, LoweredCapture, PBATCH_INDEX_FILE, PBATCH_INDEX_SCHEMA, PoolError, PoolMember,
    ReduceOptions, ReducedCapture, RemnantPolicy, StageError, StageInput, lower, reduce,
    reduce_pool,
};
use crate::p_integral::route_census::{self, Site};
use crate::p_integral::{DirectClosureInput, MassiveClosure};
use crate::utils::vakint_macros::vk_parse;
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, PSweepCampaign, PSweepUnitKind,
    RustRedEvaluationError, RustRedEvaluationOptions, RustRedMasterMode, RustRedPBatch,
    RustRedPSweepCache, RustRedPSweepData, RustRedPSweepPolicy, Vakint, VakintError,
    VakintSettings,
};

static VAKINT: LazyLock<Vakint> = LazyLock::new(|| {
    let vakint = Vakint::new().unwrap();
    // Route (B) refuses a library without a content digest; the test library
    // gets one when its loader recorded none (this process only).
    let handle = vakint.p_library().unwrap();
    if handle.library.content_digest().is_none() {
        handle.library.set_content_digest(PContentDigest {
            digest: format!("blake3:{}", "7".repeat(64)),
            verified: false,
        });
    }
    vakint
});

const RUNNER: &str = "0123456789abcdef0123456789abcdef01234567";
const BUBBLE: &str = "topo(prop(1,edge(1,2),k(1),0,1)*prop(2,edge(2,1),k(1)-p(1),0,1))";
const KITE: &str = "topo(prop(1,edge(2,4),k(1),0,1)*prop(2,edge(3,4),k(2),0,1)*prop(3,edge(4,1),k(1)+k(2),0,1)*prop(4,edge(3,2),k(1)+p(1),0,1)*prop(5,edge(1,3),k(1)+k(2)+p(1),0,1))";
const NESTED: &str = "topo(prop(1,edge(0,3),k(1),0,1)*prop(2,edge(0,1),p(1)-k(1),0,1)*prop(3,edge(3,1),k(2),0,1)*prop(4,edge(3,1),k(1)-k(2),0,1))";

fn parse(text: &str) -> Atom {
    Vakint::initialize_vakint_symbols();
    vk_parse!(text).unwrap()
}

fn runner_sha256() -> String {
    "a".repeat(64)
}

/// RustRed alone (symbolic masters), MSbar; route (B) with loop count
/// `level` into `campaign` when `campaign` is given.
fn settings(level: usize, campaign: Option<&Path>) -> VakintSettings {
    let mut settings = VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Symbolic,
            },
        )]),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        n_cores: 1,
        number_of_terms_in_epsilon_expansion: 5,
        use_dot_product_notation: true,
        ..Default::default()
    };
    settings.rustred_p_sweep.min_loops = level;
    if let Some(campaign) = campaign {
        settings.rustred_p_sweep.campaign_directory = Some(campaign.to_path_buf());
        settings.rustred_p_sweep.pbatch = Some(RustRedPBatch::new(runner_sha256(), RUNNER));
    }
    settings
}

fn closure(power: i64, mass_squared: &str) -> MassiveClosure {
    MassiveClosure {
        momentum: parse("p(1)"),
        mass_squared: parse(mass_squared),
        power,
    }
}

fn direct(topology: &str, numerator: &str, loops: usize) -> DirectClosureInput {
    let mut routing = (1..=loops)
        .map(|i| (parse(&format!("k({i})")), parse(&format!("k({i})"))))
        .collect::<Vec<_>>();
    routing.push((parse("p(1)"), parse("p(1)")));
    DirectClosureInput {
        topology: parse(topology),
        routing,
        numerator: parse(numerator),
    }
}

/// A bucket: two-loop channels in two contexts, one-loop channels in two
/// more (`two_loops` false: the one-loop channels only).
fn bucket(settings: &VakintSettings, two_loops: bool) -> LoweredCapture {
    let mut inputs = vec![
        (closure(2, "vkpbb"), direct(BUBBLE, "dot(k(1),p(1))^2", 1)),
        (
            closure(3, "vkpbb"),
            direct(BUBBLE, "dot(k(1),k(1))*dot(k(1),p(1))", 1),
        ),
    ];
    if two_loops {
        inputs.push((
            closure(1, "vkpba"),
            direct(KITE, "dot(k(1),p(1))*dot(k(2),k(2))", 2),
        ));
        inputs.push((
            closure(2, "vkpba"),
            direct(NESTED, "dot(k(1),k(2))*dot(k(1),p(1))+ε*dot(p(1),p(1))", 2),
        ));
        inputs.push((closure(1, "vkpba"), direct(KITE, "dot(k(1),k(2))/(3-2*ε)", 2)));
    }
    let options = LowerOptions {
        remnant: RemnantPolicy::capture_only(),
        inputs: super::InputValidity::AllExact,
        ..LowerOptions::default()
    };
    lower(&VAKINT, settings, StageInput::Direct(&inputs), &options)
        .unwrap()
        .0
}

fn vks(capture: &ReducedCapture) -> Vec<u8> {
    let mut bytes = Vec::new();
    capture.write(&mut bytes).unwrap();
    bytes
}

fn sha256(path: &Path) -> String {
    format!("{:x}", sha2::Sha256::digest(std::fs::read(path).unwrap()))
}

/// The campaign a round-1 call ends with.
fn campaign(error: StageError) -> PSweepCampaign {
    match error {
        StageError::Vakint(VakintError::RustRedEvaluation(RustRedEvaluationError::PSweepCampaign(
            campaign,
        ))) => *campaign,
        other => panic!("expected a campaign, got {other}"),
    }
}

/// The text of a refusal, or a panic.
fn refusal<T: std::fmt::Debug>(result: Result<T, StageError>) -> String {
    match result {
        Err(error) => error.to_string(),
        Ok(value) => panic!("expected a refusal, got {value:?}"),
    }
}

/// The runner over one package (RustRed's batch runner as a library call):
/// its outcome directory.
fn run_runner(package: &Path, digest: &str, level: u8, work: &Path) -> PathBuf {
    let library = &VAKINT.p_library().unwrap().library;
    let pool = PBatchPool {
        schema: P_BATCH_POOL_SCHEMA.to_owned(),
        level,
        library: PBatchPoolLibrary {
            identity: library.identity().to_string(),
            content_digest: library.content_digest().unwrap().digest.clone(),
        },
        contributions: vec![PBatchPoolMember {
            directory: package.to_string_lossy().into_owned(),
            digest: digest.to_owned(),
        }],
        work: work.to_string_lossy().into_owned(),
    };
    let options = PBatchRunOptions {
        max_rhs: 16,
        max_keys: None,
        mode: PBatchMode::Across,
        runner: RUNNER.to_owned(),
        runner_sha256: runner_sha256(),
        work: work.to_path_buf(),
        node_class: None,
        memory_gb: None,
    };
    let plan = library.batch_plan(&pool, package.parent().unwrap(), &options).unwrap();
    let report = library.batch_run(&plan, None, &options).unwrap();
    assert_eq!(report.results, [0], "{report:?}");
    package.join("outcome-1")
}

/// Round 1 writes ONE package (contribution.rpb by RustRed's writer and
/// pbatch-index.json), ends with the campaign holding its PBatch unit
/// (sha256 of the file on disk), and a rerun keeps both files; the runner
/// reduces it; round 2 consumes the result: the reduced capture equals
/// `reduce` without route (B) byte for byte, one census key per consumed
/// right-hand side, and the batch share.
#[test]
fn route_b_round_one_writes_one_package_and_round_two_equals_reduce() {
    let campaign_dir = tempfile::tempdir().unwrap();
    let work = tempfile::tempdir().unwrap();
    let on = settings(2, Some(campaign_dir.path()));
    let capture = bucket(&on, true);
    // Round 1.
    let first = campaign(reduce(&VAKINT, &on, &capture, &ReduceOptions::default()).unwrap_err());
    assert_eq!(first.units.len(), 1, "{first}");
    let unit = first.units[0].clone();
    let PSweepUnitKind::PBatch {
        contribution_sha256,
    } = &unit.kind
    else {
        panic!("{unit:?}")
    };
    let contribution = unit.directory.join(batch::CONTRIBUTION_FILE);
    assert_eq!(&sha256(&contribution), contribution_sha256);
    assert_eq!(unit.loops, 2);
    assert!(unit.right_hand_sides >= 2, "{unit:?}");
    assert_eq!(
        unit.directory.file_name().unwrap().to_string_lossy(),
        format!("2L-pbatch-{}", &unit.digest[..16])
    );
    let index: serde_json::Value =
        serde_json::from_slice(&std::fs::read(unit.directory.join(PBATCH_INDEX_FILE)).unwrap()).unwrap();
    assert_eq!(index["schema"], PBATCH_INDEX_SCHEMA);
    assert_eq!(index["rhs"].as_array().unwrap().len(), unit.right_hand_sides);
    // A rerun of round 1 keeps both files and gives the same unit.
    let bytes = std::fs::read(&contribution).unwrap();
    let index_bytes = std::fs::read(unit.directory.join(PBATCH_INDEX_FILE)).unwrap();
    let again = campaign(reduce(&VAKINT, &on, &capture, &ReduceOptions::default()).unwrap_err());
    assert_eq!(again.units, vec![unit.clone()]);
    assert_eq!(std::fs::read(&contribution).unwrap(), bytes);
    assert_eq!(std::fs::read(unit.directory.join(PBATCH_INDEX_FILE)).unwrap(), index_bytes);
    // The runner.
    run_runner(&unit.directory, &unit.digest, 2, work.path());
    // Round 2.
    route_census::take();
    let (pbatch, stats) = reduce(&VAKINT, &on, &capture, &ReduceOptions::default()).unwrap();
    let census = route_census::take();
    let off = settings(2, None);
    let (single, single_stats) = reduce(&VAKINT, &off, &capture, &ReduceOptions::default()).unwrap();
    assert_eq!(vks(&pbatch), vks(&single), "round 2 differs from reduce");
    assert_eq!(pbatch.fingerprint(), single.fingerprint());
    let consumed: u64 = [Site::PBatchJoint, Site::PBatchSingle, Site::PBatchOneByOne]
        .iter()
        .map(|site| census.get(site.key()).copied().unwrap_or(0))
        .sum();
    assert_eq!(consumed, unit.right_hand_sides as u64, "{census:?}");
    let share = stats.pbatch.as_ref().unwrap();
    assert_eq!(share.contribution, unit.digest);
    assert_eq!(&share.contribution_sha256, contribution_sha256);
    assert_eq!(share.outcome, "outcome-1");
    assert_eq!(share.rhs.len(), unit.right_hand_sides);
    assert_eq!(stats.input_pairs, single_stats.input_pairs);
    let json = serde_json::to_string(&single_stats).unwrap();
    assert!(!json.contains("\"pbatch\""), "{json}");
}

/// Round 2 refuses, as a hard stage error and without reducing anything,
/// every outcome state but OK (`FORMAT.md` 1 and 9.5): an empty highest
/// outcome (MISSING), an error.json (REFUSED), both files in one outcome and
/// a result followed by a higher outcome (INTEGRITY), a result without
/// stats.json, a result of another runner.
#[test]
fn route_b_round_two_refuses_every_state_but_ok() {
    let campaign_dir = tempfile::tempdir().unwrap();
    let work = tempfile::tempdir().unwrap();
    let on = settings(2, Some(campaign_dir.path()));
    let capture = bucket(&on, true);
    let unit = campaign(reduce(&VAKINT, &on, &capture, &ReduceOptions::default()).unwrap_err()).units[0].clone();
    let outcome = run_runner(&unit.directory, &unit.digest, 2, work.path());
    let round_two = |settings: &VakintSettings| reduce(&VAKINT, settings, &capture, &ReduceOptions::default());
    round_two(&on).unwrap();
    // MISSING: an empty highest outcome.
    let second = unit.directory.join("outcome-2");
    std::fs::create_dir(&second).unwrap();
    let text = refusal(round_two(&on));
    assert!(text.contains("INTEGRITY") || text.contains("MISSING"), "{text}");
    // REFUSED: an error.json in the highest outcome.
    let error = PBatchError {
        schema: P_BATCH_ERROR_SCHEMA.to_owned(),
        contribution: unit.digest.clone(),
        reason: PBatchErrorReason::Deterministic,
        rhs: PBatchErrorRhs {
            tag: "t".to_owned(),
            rhs_digest: "0".repeat(64),
        },
        kind: "Unsupported".to_owned(),
        text: "injected".to_owned(),
        reproduce: String::new(),
        bound_gib: None,
        node_class: None,
        runner: RUNNER.to_owned(),
        runner_sha256: runner_sha256(),
    };
    std::fs::remove_dir(&second).unwrap();
    let only = tempfile::tempdir().unwrap();
    std::fs::create_dir(only.path().join("x")).unwrap();
    batch::batch_write_error(&only.path().join("x"), &error).unwrap();
    // A package whose only outcome holds an error.json (a copy of the
    // package without its result).
    let refused_package = campaign_dir.path().join("copy");
    std::fs::create_dir(&refused_package).unwrap();
    let mut copy_settings = on.clone();
    copy_settings.rustred_p_sweep.campaign_directory = Some(refused_package.clone());
    let copied = refused_package.join(unit.directory.file_name().unwrap());
    std::fs::create_dir(&copied).unwrap();
    std::fs::copy(unit.directory.join(batch::CONTRIBUTION_FILE), copied.join(batch::CONTRIBUTION_FILE)).unwrap();
    std::fs::create_dir(copied.join("outcome-1")).unwrap();
    std::fs::copy(only.path().join("x").join(batch::ERROR_FILE), copied.join("outcome-1").join(batch::ERROR_FILE)).unwrap();
    let text = refusal(round_two(&copy_settings));
    assert!(text.contains("REFUSED"), "{text}");
    // INTEGRITY: both files in one outcome.
    std::fs::copy(only.path().join("x").join(batch::ERROR_FILE), outcome.join(batch::ERROR_FILE)).unwrap();
    let text = refusal(round_two(&on));
    assert!(text.contains("INTEGRITY"), "{text}");
    std::fs::remove_file(outcome.join(batch::ERROR_FILE)).unwrap();
    // INTEGRITY: a result followed by a higher outcome holding a result.
    std::fs::create_dir(&second).unwrap();
    for file in [batch::RESULT_FILE, batch::STATS_FILE] {
        std::fs::copy(outcome.join(file), second.join(file)).unwrap();
    }
    let text = refusal(round_two(&on));
    assert!(text.contains("INTEGRITY"), "{text}");
    std::fs::remove_dir_all(&second).unwrap();
    round_two(&on).unwrap();
    // A result without stats.json.
    let stats = std::fs::read(outcome.join(batch::STATS_FILE)).unwrap();
    std::fs::remove_file(outcome.join(batch::STATS_FILE)).unwrap();
    let text = refusal(round_two(&on));
    assert!(text.contains("stats.json"), "{text}");
    std::fs::write(outcome.join(batch::STATS_FILE), stats).unwrap();
    // A result of another runner.
    let mut other = on.clone();
    other.rustred_p_sweep.pbatch = Some(RustRedPBatch::new("b".repeat(64), RUNNER));
    let text = refusal(round_two(&other));
    assert!(text.contains("runner"), "{text}");
    round_two(&on).unwrap();
}

/// The start refusals reach stage d) (`min_loops` 0), an Off request above
/// L refuses round 1, a bucket without Off requests at L is today's stage d)
/// (no package), and a pool refuses route (B).
#[test]
fn route_b_refusals_and_a_bucket_without_requests_at_l() {
    let campaign_dir = tempfile::tempdir().unwrap();
    let zero = settings(0, Some(campaign_dir.path()));
    let capture = bucket(&zero, true);
    let text = refusal(reduce(&VAKINT, &zero, &capture, &ReduceOptions::default()));
    assert!(text.contains("min_loops is 0"), "{text}");
    let one = settings(1, Some(campaign_dir.path()));
    let text = refusal(reduce(&VAKINT, &one, &bucket(&one, true), &ReduceOptions::default()));
    assert!(text.contains("above the campaign's loop count"), "{text}");
    let two = settings(2, Some(campaign_dir.path()));
    let light = bucket(&two, false);
    let (on, _) = reduce(&VAKINT, &two, &light, &ReduceOptions::default()).unwrap();
    let (off, _) = reduce(&VAKINT, &settings(2, None), &light, &ReduceOptions::default()).unwrap();
    assert_eq!(vks(&on), vks(&off));
    assert_eq!(std::fs::read_dir(campaign_dir.path()).unwrap().count(), 0, "a package without a request at L");
    match reduce_pool(
        &VAKINT,
        &two,
        &[PoolMember {
            tag: "b",
            capture: &light,
        }],
        &ReduceOptions::default(),
    ) {
        Err(PoolError::Refused { pool, .. }) => {
            assert!(pool.iter().any(|error| error.to_string().contains("route (B)")), "{pool:?}")
        }
        other => panic!("expected a refusal, got {other:?}"),
    }
}

/// A round 1, the runner and a successful round 2 on [`bucket`] with `on`:
/// the package unit and its outcome directory.
fn reduced_once(
    on: &VakintSettings,
    capture: &LoweredCapture,
    work: &Path,
) -> (crate::PSweepCampaignUnit, PathBuf) {
    let unit = campaign(reduce(&VAKINT, on, capture, &ReduceOptions::default()).unwrap_err()).units
        [0]
    .clone();
    let outcome = run_runner(&unit.directory, &unit.digest, 2, work);
    reduce(&VAKINT, on, capture, &ReduceOptions::default()).unwrap();
    (unit, outcome)
}

/// The outcome's result (through RustRed's reader and writer) and its
/// stats.json (as JSON) edited and written back; the files' old bytes.
fn rewrite(
    outcome: &Path,
    edit: impl FnOnce(&mut PBatchResult, &mut serde_json::Value),
) -> (Vec<u8>, Vec<u8>) {
    let library = &VAKINT.p_library().unwrap().library;
    let (result_path, stats_path) = (
        outcome.join(batch::RESULT_FILE),
        outcome.join(batch::STATS_FILE),
    );
    let old = (
        std::fs::read(&result_path).unwrap(),
        std::fs::read(&stats_path).unwrap(),
    );
    let (mut result, _) = library.batch_read_result(&result_path).unwrap();
    let mut stats: serde_json::Value = serde_json::from_slice(&old.1).unwrap();
    edit(&mut result, &mut stats);
    std::fs::remove_file(&result_path).unwrap();
    std::fs::remove_file(&stats_path).unwrap();
    library.batch_write_result(&result, outcome).unwrap();
    std::fs::write(&stats_path, serde_json::to_vec_pretty(&stats).unwrap()).unwrap();
    old
}

fn restore(outcome: &Path, (result, stats): (Vec<u8>, Vec<u8>)) {
    std::fs::write(outcome.join(batch::RESULT_FILE), result).unwrap();
    std::fs::write(outcome.join(batch::STATS_FILE), stats).unwrap();
}

/// An edit of an outcome's result and stats.json ([`rewrite`]).
type Edit = Box<dyn Fn(&mut PBatchResult, &mut serde_json::Value)>;

/// `digest` with its last hex digit changed.
fn other_digest(digest: &str) -> String {
    let (head, last) = digest.split_at(digest.len() - 1);
    format!("{head}{}", if last == "0" { "1" } else { "0" })
}

/// Round 2 refuses result and stats files that do not answer the bucket
/// (each a hard stage error), a revision-only runner change and a pure
/// MISSING state; an error.json followed by a result (the driver's retry)
/// is consumed.
#[test]
fn route_b_round_two_refuses_files_that_do_not_answer_the_bucket() {
    let campaign_dir = tempfile::tempdir().unwrap();
    let work = tempfile::tempdir().unwrap();
    let on = settings(2, Some(campaign_dir.path()));
    let capture = bucket(&on, true);
    let (unit, outcome) = reduced_once(&on, &capture, work.path());
    assert!(unit.right_hand_sides >= 2, "{unit:?}");
    let round_two =
        |settings: &VakintSettings| reduce(&VAKINT, settings, &capture, &ReduceOptions::default());
    let cases: Vec<(&str, Edit, &str)> = vec![
        (
            "another contribution",
            Box::new(|result, _| result.contribution = other_digest(&result.contribution)),
            "answers contribution",
        ),
        (
            "one result less",
            Box::new(|result, _| drop(result.rhs.pop())),
            "results and",
        ),
        (
            "one statistics entry less",
            Box::new(|_, stats| drop(stats["rhs"].as_array_mut().unwrap().pop())),
            "statistics entries",
        ),
        (
            "results reordered",
            Box::new(|result, _| result.rhs.swap(0, 1)),
            "where the bucket has",
        ),
        (
            "another rhs digest",
            Box::new(|result, _| {
                result.rhs[0].rhs_digest = other_digest(&result.rhs[0].rhs_digest)
            }),
            "where the bucket has",
        ),
        (
            "statistics reordered",
            Box::new(|_, stats| stats["rhs"].as_array_mut().unwrap().swap(0, 1)),
            "stats.json names",
        ),
    ];
    for (name, edit, expected) in cases {
        let old = rewrite(&outcome, edit);
        let text = refusal(round_two(&on));
        assert!(text.contains(expected), "{name}: {text}");
        restore(&outcome, old);
        round_two(&on).unwrap();
    }
    // Another runner revision with the same binary sha256.
    let mut other = on.clone();
    other.rustred_p_sweep.pbatch = Some(RustRedPBatch::new(runner_sha256(), "f".repeat(40)));
    let text = refusal(round_two(&other));
    assert!(text.contains("runner"), "{text}");
    // A member Off slot whose inputs differ from its contribution's
    // right-hand side (RustRed's p_inputs_digest, one bit changed).
    let text = refusal(super::pbatch::with_off_digest_fault(|| round_two(&on)));
    assert!(
        text.contains("differs from its contribution (inputs digest"),
        "{text}"
    );
    round_two(&on).unwrap();
    // MISSING: the only outcome is empty.
    let aside = unit.directory.join("aside");
    std::fs::rename(&outcome, &aside).unwrap();
    std::fs::create_dir(&outcome).unwrap();
    let text = refusal(round_two(&on));
    assert!(
        text.contains("MISSING") && !text.contains("INTEGRITY"),
        "{text}"
    );
    // The retry: outcome-1 holds an error.json, outcome-2 the result.
    let error = PBatchError {
        schema: P_BATCH_ERROR_SCHEMA.to_owned(),
        contribution: unit.digest.clone(),
        reason: PBatchErrorReason::Resource,
        rhs: PBatchErrorRhs {
            tag: "t".to_owned(),
            rhs_digest: "0".repeat(64),
        },
        kind: "ChunkOverBound".to_owned(),
        text: "injected".to_owned(),
        reproduce: String::new(),
        bound_gib: None,
        node_class: None,
        runner: RUNNER.to_owned(),
        runner_sha256: runner_sha256(),
    };
    batch::batch_write_error(&outcome, &error).unwrap();
    std::fs::rename(&aside, unit.directory.join("outcome-2")).unwrap();
    let (_, stats) = round_two(&on).unwrap();
    assert_eq!(stats.pbatch.as_ref().unwrap().outcome, "outcome-2");
}

/// A split result (`split=1`: the runner summed it from several chunks; its
/// guards are the united set, here one guard more) with a `cut` in
/// stats.json (a field the pinned reader does not know): taken while this
/// vakint takes chunked results, recorded with its cut; the capture differs
/// from `reduce`'s only in that channel's nonzero conditions (a superset).
/// The rule itself: refused while `chunked` is false.
#[test]
fn route_b_takes_a_split_result_and_records_it() {
    use super::pbatch::admit_split;
    // This vakint takes chunked results (POOL_CAPABILITY.chunked is true):
    // the split result below is taken.
    assert!(admit_split(false, false, 1, "t").is_ok());
    assert!(admit_split(true, true, 1, "t").is_ok());
    let text = admit_split(true, false, 1, "t").unwrap_err().to_string();
    assert!(
        text.contains("split=1") && text.contains("chunked"),
        "{text}"
    );

    let campaign_dir = tempfile::tempdir().unwrap();
    let work = tempfile::tempdir().unwrap();
    let on = settings(2, Some(campaign_dir.path()));
    let capture = bucket(&on, true);
    let (_, outcome) = reduced_once(&on, &capture, work.path());
    let cut = "c".repeat(64);
    let mut split_tag = String::new();
    let mut uncut_tag = String::new();
    rewrite(&outcome, |result, stats| {
        // One guard more: the numerator of a term's coefficient (a nonzero
        // polynomial in d; the fixture's results have no guards of their own).
        let at = result
            .rhs
            .iter()
            .position(|answer| !answer.terms.is_empty())
            .expect("a result with terms");
        let answer = &mut result.rhs[at];
        let guard =
            rustred::algebra::Coefficient::from(answer.terms[0].coefficient.numerator.clone());
        answer.guards.push(guard);
        answer.split = true;
        split_tag = answer.tag.clone();
        stats["rhs"][at]["cut"] = serde_json::Value::String(cut.clone());
        // A second split result, its guards unchanged, without a cut in
        // stats.json: recorded with no cut.
        let other = (0..result.rhs.len())
            .find(|&i| i != at)
            .expect("two results");
        result.rhs[other].split = true;
        uncut_tag = result.rhs[other].tag.clone();
    });
    let (split, stats) = reduce(&VAKINT, &on, &capture, &ReduceOptions::default()).unwrap();
    let share = stats.pbatch.as_ref().unwrap();
    for rhs in &share.rhs {
        if rhs.tag == split_tag {
            assert!(rhs.split, "{rhs:?}");
            assert_eq!(rhs.cut.as_deref(), Some(cut.as_str()));
        } else if rhs.tag == uncut_tag {
            assert!(rhs.split && rhs.cut.is_none(), "{rhs:?}");
        } else {
            assert!(!rhs.split && rhs.cut.is_none(), "{rhs:?}");
        }
    }
    // Unsplit entries carry neither key in the JSON.
    let json = serde_json::to_string(share).unwrap();
    assert_eq!(json.matches("\"split\":true").count(), 2, "{json}");
    assert_eq!(json.matches("\"split\"").count(), 2, "{json}");
    assert_eq!(json.matches("\"cut\"").count(), 1, "{json}");
    let (single, _) = reduce(
        &VAKINT,
        &settings(2, None),
        &capture,
        &ReduceOptions::default(),
    )
    .unwrap();
    assert_ne!(vks(&split), vks(&single), "one guard more");
    let (ours, theirs) = (split.entries(), single.entries());
    assert_eq!(ours.len(), theirs.len());
    let mut wider = 0;
    for (a, b) in ours.iter().zip(theirs) {
        assert_eq!(a.channel.terms, b.channel.terms);
        let mut without = a.clone();
        without.channel.nonzero_conditions = b.channel.nonzero_conditions.clone();
        assert_eq!(&without, b, "only the conditions may differ");
        assert!(
            b.channel
                .nonzero_conditions
                .iter()
                .all(|guard| a.channel.nonzero_conditions.contains(guard)),
            "a superset"
        );
        wider += usize::from(a.channel.nonzero_conditions != b.channel.nonzero_conditions);
    }
    assert_eq!(wider, 1);
}

/// The two-loop nodes of `capture`'s channels.
fn nodes_of(capture: &LoweredCapture, loops: usize) -> Vec<usize> {
    use crate::rustred_evaluation::p_sweep::{owner_sectors, sector_node};
    let handle = VAKINT.p_library().unwrap();
    let library = &handle.library;
    let owners = owner_sectors(library);
    let mut nodes = std::collections::BTreeSet::new();
    for group in capture.groups.values() {
        for (channel, folded) in &group.folded {
            if channel.loops != loops {
                continue;
            }
            for keys in folded.by_basis.values() {
                for (presentation, powers) in keys.keys() {
                    if let Some(node) = sector_node(library, &owners, *presentation, powers) {
                        nodes.insert(node);
                    }
                }
            }
        }
    }
    nodes.into_iter().collect()
}

/// Route (B) with the sweep on (`Always`, inline, package-first rounds) and
/// a node map giving one two-loop node `Off` and another `WhenRefused`: the
/// Off requests at L go into the contribution beside the swept parts, and
/// round 2 equals `reduce` with the same sweep byte for byte.
#[test]
fn route_b_with_the_sweep_on_equals_reduce() {
    let campaign_dir = tempfile::tempdir().unwrap();
    let work = tempfile::tempdir().unwrap();
    let sweep_on = |campaign: Option<&Path>| {
        let mut settings = settings(2, campaign);
        let sweep = &mut settings.rustred_p_sweep;
        sweep.policy = RustRedPSweepPolicy::Always;
        sweep.cost_limit_core_hours = f64::INFINITY;
        sweep.data = RustRedPSweepData::Disabled;
        sweep.cache = RustRedPSweepCache::Disabled;
        sweep.package_first = true;
        settings
    };
    let nodes = nodes_of(&bucket(&settings(2, None), true), 2);
    assert!(nodes.len() >= 2, "{nodes:?}");
    let mapped = |campaign: Option<&Path>| {
        let mut settings = sweep_on(campaign);
        settings.rustred_p_sweep.node_policy = BTreeMap::from([
            (nodes[0], RustRedPSweepPolicy::Off),
            (nodes[1], RustRedPSweepPolicy::WhenRefused),
        ]);
        settings
    };
    let on = mapped(Some(campaign_dir.path()));
    let capture = bucket(&on, true);
    let first = campaign(reduce(&VAKINT, &on, &capture, &ReduceOptions::default()).unwrap_err());
    let units: Vec<_> = first
        .units
        .iter()
        .filter(|unit| matches!(unit.kind, PSweepUnitKind::PBatch { .. }))
        .collect();
    assert_eq!(units.len(), 1, "{first}");
    assert_eq!(
        first.units.len(),
        1,
        "inline sweeps write no package: {first}"
    );
    let unit = units[0].clone();
    run_runner(&unit.directory, &unit.digest, 2, work.path());
    crate::rustred_evaluation::p_sweep::take_off_first_merges();
    let (pbatch, stats) = reduce(&VAKINT, &on, &capture, &ReduceOptions::default()).unwrap();
    let merged = crate::rustred_evaluation::p_sweep::take_off_first_merges();
    assert!(merged > 0, "no Off result merged first beside swept parts");
    let (single, _) = reduce(&VAKINT, &mapped(None), &capture, &ReduceOptions::default()).unwrap();
    assert_eq!(
        vks(&pbatch),
        vks(&single),
        "round 2 with the sweep differs from reduce"
    );
    assert_eq!(pbatch.fingerprint(), single.fingerprint());
    assert_eq!(
        stats.pbatch.as_ref().unwrap().rhs.len(),
        unit.right_hand_sides
    );
}

/// The environment variable that marks the child process of
/// [`route_b_round_two_reads_a_stats_json_of_the_batch4_runner`] (its value:
/// the test's name).
const CHILD_ENV: &str = "VAKINT_TEST_PBATCH_CHILD";

/// Route (B) round 2 on a `stats.json` that RustRed's runner code (batch 4,
/// 09ab6ddc3) WROTE, with its new fields: the runner as a library call
/// (`batch_plan` / `batch_run`, as `rustred p-batch run --memory-gb` runs
/// it: chunking set on the library, here one key per chunk, sorted guards,
/// chunks in this process), so that results are split (`rhs[].cut`,
/// `calls[].cuts`) and every call records the process's `RUSTRED_*`
/// switches (`calls[].environment`, absent when the process has none).
/// Round 2 reads it: `reduce`'s terms, each entry's conditions a superset,
/// and the share records the split results with their cuts. In a child
/// process of its own: it sets a `RUSTRED_*` variable and chunking on the
/// test library, both process-wide.
#[test]
fn route_b_round_two_reads_a_stats_json_of_the_batch4_runner() {
    use rustred::propagator::chunking::{PChunkGuards, PChunking};
    const NAME: &str = "p_integral::stages::pbatch_tests::route_b_round_two_reads_a_stats_json_of_the_batch4_runner";
    if std::env::var(CHILD_ENV).as_deref() != Ok(NAME) {
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args([NAME, "--exact", "--nocapture", "--test-threads", "1"])
            .env(CHILD_ENV, NAME)
            .env("RUSTRED_REPLAY_PROGRESS", "0")
            .output()
            .unwrap();
        let stdout = String::from_utf8_lossy(&output.stdout);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            output.status.success() && stdout.contains("1 passed"),
            "the child process:\n{stdout}\n{stderr}"
        );
        return;
    }
    let campaign_dir = tempfile::tempdir().unwrap();
    let work = tempfile::tempdir().unwrap();
    let on = settings(2, Some(campaign_dir.path()));
    let capture = bucket(&on, true);
    let unit = campaign(reduce(&VAKINT, &on, &capture, &ReduceOptions::default()).unwrap_err())
        .units[0]
        .clone();
    let library = &VAKINT.p_library().unwrap().library;
    library.set_chunking(Some(PChunking {
        max_keys: 1,
        guards: PChunkGuards::Sorted,
        isolate: false,
        ..PChunking::with_bound_gib(4096.0)
    }));
    let outcome = run_runner(&unit.directory, &unit.digest, 2, work.path());
    library.set_chunking(None);
    let raw: serde_json::Value =
        serde_json::from_slice(&std::fs::read(outcome.join(batch::STATS_FILE)).unwrap()).unwrap();
    let calls = raw["calls"].as_array().unwrap();
    assert!(!calls.is_empty());
    assert!(
        calls
            .iter()
            .all(|call| call["environment"]["RUSTRED_REPLAY_PROGRESS"].as_str() == Some("0")),
        "every call records the process's RUSTRED_* switches: {calls:?}"
    );
    let cuts: Vec<&str> = raw["rhs"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|entry| entry.get("cut").and_then(serde_json::Value::as_str))
        .collect();
    assert!(!cuts.is_empty(), "no split result with a cut");
    // Each call names the cuts of its split results (by right-hand side digest).
    let named: std::collections::BTreeSet<&str> = calls
        .iter()
        .filter_map(|call| call.get("cuts").and_then(serde_json::Value::as_object))
        .flat_map(|cuts| cuts.values().filter_map(serde_json::Value::as_str))
        .collect();
    assert_eq!(
        named,
        cuts.iter().copied().collect(),
        "the calls name the cuts of the split results"
    );
    let (pbatch, stats) = reduce(&VAKINT, &on, &capture, &ReduceOptions::default()).unwrap();
    let share = stats.pbatch.as_ref().unwrap();
    let recorded: Vec<&str> = share
        .rhs
        .iter()
        .filter_map(|rhs| rhs.cut.as_deref())
        .collect();
    assert_eq!(
        recorded, cuts,
        "the share records the runner's cuts in order"
    );
    assert!(share.rhs.iter().all(|rhs| rhs.split == rhs.cut.is_some()));
    let (single, _) = reduce(
        &VAKINT,
        &settings(2, None),
        &capture,
        &ReduceOptions::default(),
    )
    .unwrap();
    let (ours, theirs) = (pbatch.entries(), single.entries());
    assert_eq!(ours.len(), theirs.len());
    for (a, b) in ours.iter().zip(theirs) {
        assert_eq!(a.channel.terms, b.channel.terms);
        assert!(
            b.channel
                .nonzero_conditions
                .iter()
                .all(|guard| a.channel.nonzero_conditions.contains(guard)),
            "the conditions of a split result are a superset"
        );
    }
}
