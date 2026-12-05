//! B7 of the pooled stage d) (lane vkpool1): route (B) in a bucket job
//! ([`super::pbatch`], `FORMAT.md` section 9), rounds 1 and 2 against
//! RustRed's batch runner (`PLibrary::batch_plan` / `batch_run`), and the
//! hard errors of round 2.

#![allow(clippy::result_large_err)]

use std::path::{Path, PathBuf};
use std::sync::LazyLock;

use rustred::propagator::batch::{
    self, P_BATCH_ERROR_SCHEMA, P_BATCH_POOL_SCHEMA, PBatchError, PBatchErrorReason,
    PBatchErrorRhs, PBatchPool, PBatchPoolLibrary, PBatchPoolMember,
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
    RustRedEvaluationError, RustRedEvaluationOptions, RustRedMasterMode, RustRedPBatch, Vakint,
    VakintError, VakintSettings,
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
