//! Stored sweep data and the lasting cache: off at default settings, where the
//! cache goes, the `sweep_data` entries of an area, and (tests of `swept_`
//! names, real sweeps) a result made from vakint's own campaign package found
//! again by its digest, a new sum on its terminals, rows to the masters.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use rustred::family::IntegralKey;
use rustred::propagator::library::{PReductionRequest, PUncoveredPolicy};
use rustred::propagator::sweep::{SweepDemand, SweepFamilySpec, SweepReportFile, SweepSpec};
use rustred::propagator::sweep_data::{
    SWEEP_DATA_INDEX, SWEEP_DATA_SCHEMA, SweepBasisBox, SweepBasisFile, SweepDataIndex,
    SweepMastersFile, write_json,
};
use rustred::reduction::{OrderedSchedulerOptions, OrderedWeightArithmetic, ReductionLimits};
use sha2::{Digest, Sha256};
use symbolica::atom::Atom;

use super::super::p_integral::last_stats;
use super::*;
use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{
    EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions,
    RustRedMasterMode, RustRedPSweepPolicy, RustRedPSweepSettings, Vakint, VakintError,
};

fn parse(text: &str) -> Atom {
    vk_parse!(text).unwrap()
}

fn settings(sweep: RustRedPSweepSettings) -> VakintSettings {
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
        rustred_p_sweep: sweep,
        ..VakintSettings::default()
    }
}

fn sweep(policy: RustRedPSweepPolicy, limit: f64) -> RustRedPSweepSettings {
    RustRedPSweepSettings {
        policy,
        cost_limit_core_hours: limit,
        campaign_directory: None,
        accept_uncertified: false,
        data: RustRedPSweepData::Disabled,
        cache: RustRedPSweepCache::Disabled,
        min_loops: 0,
        require_data: false,
        node_policy: BTreeMap::new(),
        package_first: false,
        zero_sector_drop: false,
        pbatch: None,
        memory_bound: None,
    }
}

/// At default settings the sweep is off: no stored data are read and nothing
/// is cached, and the route identity is that of the tables.
#[test]
fn stored_data_and_the_cache_are_off_at_default_settings() {
    let defaults = VakintSettings::default();
    assert_eq!(defaults.rustred_p_sweep.policy, RustRedPSweepPolicy::Off);
    assert_eq!(
        defaults.rustred_p_sweep.data,
        RustRedPSweepData::FromExternalData
    );
    assert_eq!(defaults.rustred_p_sweep.cache, RustRedPSweepCache::Default);
    assert!(!super::super::p_sweep::active(&defaults));
    assert_eq!(super::super::p_sweep::route_line(&defaults), "");
    // Data and cache change no value: not in the route identity when on.
    let mut on = defaults.clone();
    on.rustred_p_sweep.policy = RustRedPSweepPolicy::Always;
    let line = super::super::p_sweep::route_line(&on);
    on.rustred_p_sweep.data = RustRedPSweepData::Directory("/x/data".into());
    on.rustred_p_sweep.cache = RustRedPSweepCache::Disabled;
    assert_eq!(super::super::p_sweep::route_line(&on), line);
}

/// The cache root: beside the relation cache, a directory, or none.
#[test]
fn the_cache_root_is_in_vakints_cache_directory() {
    let mut settings = VakintSettings::default();
    settings.ordered_cache.directory = Some("/x/ordered".into());
    assert_eq!(
        cache_root(&settings),
        Some(PathBuf::from("/x/ordered/p_sweep"))
    );
    settings.rustred_p_sweep.cache = RustRedPSweepCache::Directory("/y/sweep".into());
    assert_eq!(cache_root(&settings), Some(PathBuf::from("/y/sweep")));
    settings.rustred_p_sweep.cache = RustRedPSweepCache::Disabled;
    assert_eq!(cache_root(&settings), None);
}

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

/// An area `<root>/p_integral` with a library directory and a sweep-data
/// directory of one file, listed for `identity` with `schema`.
fn area(root: &Path, identity: &str, schema: &str, digest: Option<&str>) -> PathBuf {
    let area = root.join("p_integral");
    let library = area.join("p-library-1-3");
    let data = area.join("p-sweep-1-3");
    std::fs::create_dir_all(&library).unwrap();
    std::fs::create_dir_all(&data).unwrap();
    let index = b"{}";
    std::fs::write(data.join("INDEX.json"), index).unwrap();
    let manifest = serde_json::json!({
        "schema": "vakint.external-data.p-integral.v1",
        "libraries": [],
        "files": {},
        "sweep_data": [{
            "directory": "p-sweep-1-3",
            "schema": schema,
            "library": "p-library-1-3",
            "identity": identity,
            "files": {"INDEX.json": {"sha256": digest.map_or_else(|| sha256(index), str::to_owned), "bytes": index.len()}},
        }],
    });
    std::fs::write(area.join("manifest.json"), manifest.to_string()).unwrap();
    library
}

/// The `sweep_data` entry of the library's identity is found and its files
/// checked; another identity or schema is ignored; a damaged or an unlisted
/// file is an error.
#[test]
fn listed_sweep_data_are_bound_to_the_library_and_checked() {
    let root = tempfile::tempdir().unwrap();
    let library = area(
        root.path(),
        "p-library:scope=1-3:x",
        SWEEP_DATA_SCHEMA,
        None,
    );
    let found = listed_sweep_data(&library, "p-library:scope=1-3:x").unwrap();
    assert_eq!(found, Some(root.path().join("p_integral/p-sweep-1-3")));
    assert_eq!(
        listed_sweep_data(&library, "p-library:scope=1-3:y").unwrap(),
        None
    );
    // An unlisted file.
    std::fs::write(root.path().join("p_integral/p-sweep-1-3/extra.json"), b"{}").unwrap();
    assert!(listed_sweep_data(&library, "p-library:scope=1-3:x").is_err());
    let root = tempfile::tempdir().unwrap();
    let library = area(
        root.path(),
        "p-library:scope=1-3:x",
        "rustred.p-sweep-data.v0",
        None,
    );
    assert_eq!(
        listed_sweep_data(&library, "p-library:scope=1-3:x").unwrap(),
        None
    );
    let root = tempfile::tempdir().unwrap();
    let library = area(
        root.path(),
        "p-library:scope=1-3:x",
        SWEEP_DATA_SCHEMA,
        Some(&"0".repeat(64)),
    );
    let error = listed_sweep_data(&library, "p-library:scope=1-3:x").unwrap_err();
    assert!(error.to_string().contains("sha256"), "{error}");
    // A library outside an area, or an area without the key.
    let other = tempfile::tempdir().unwrap();
    assert_eq!(
        listed_sweep_data(other.path(), "p-library:scope=1-3:x").unwrap(),
        None
    );
}

/// The data made from a finished package: its terminals as the basis (the
/// box of its demand), their rows through the library, its result.
fn data_from_package(package: &Path, handle: &PLibraryHandle, target: &Path) -> usize {
    let read = |name: &str| std::fs::read(package.join(name)).unwrap();
    let spec: SweepSpec = serde_json::from_slice(&read("spec.json")).unwrap();
    let demand: SweepDemand = serde_json::from_slice(&read("demand.json")).unwrap();
    let report: SweepReportFile = serde_json::from_slice(&read("result.json")).unwrap();
    let SweepFamilySpec::Slots(slots) = spec.family else {
        panic!("a package of slots")
    };
    let mut dotted: BTreeMap<usize, i64> = BTreeMap::new();
    for (powers, _) in demand.sums.iter().flat_map(|sum| &sum.terms) {
        for (slot, &power) in powers.iter().enumerate() {
            if power > 1 {
                let largest = dotted.entry(slot).or_insert(power);
                *largest = (*largest).max(power);
            }
        }
    }
    let basis = SweepBasisFile::new(
        slots.clone(),
        spec.top.clone(),
        SweepBasisBox {
            dotted: dotted.into_iter().collect(),
            rank_and_pinched: 2,
        },
        report.terminals.clone(),
        Vec::new(),
    )
    .unwrap();
    let family = target.join(&slots.name);
    std::fs::create_dir_all(family.join("results")).unwrap();
    write_json(&family.join("basis.json"), &basis).unwrap();
    let library = &handle.library;
    let presentation = library
        .presentations()
        .iter()
        .find(|p| p.family.name() == slots.name)
        .unwrap()
        .id;
    let rows: Vec<_> = report
        .terminals
        .iter()
        .map(|powers| {
            let key = IntegralKey::try_new(powers.iter().copied()).unwrap();
            let reduction = library
                .reduce(PReductionRequest {
                    inputs: vec![(
                        presentation,
                        key.clone(),
                        library.coefficient_context().one(),
                    )],
                    arithmetic: OrderedWeightArithmetic::Exact,
                    scheduler: OrderedSchedulerOptions::default(),
                    step_cache: None,
                    uncovered: PUncoveredPolicy::Retain,
                    onto_masters: true,
                    limits: ReductionLimits::default(),
                    inspector: None,
                })
                .unwrap();
            (key, reduction)
        })
        .collect();
    let masters = SweepMastersFile::of(library, &slots.name, &rows).unwrap();
    write_json(&family.join("masters.json"), &masters).unwrap();
    std::fs::copy(
        package.join("result.json"),
        family
            .join("results")
            .join(format!("{}.json", &report.digest[..16])),
    )
    .unwrap();
    let index = SweepDataIndex::build(target, &library.identity()).unwrap();
    write_json(&target.join(SWEEP_DATA_INDEX), &index).unwrap();
    report.terminals.len()
}

/// A result made from vakint's own campaign package is found again by the
/// digest of its demand (no sweep, no package, above any limit); a new sum of
/// the topology is reduced onto its terminals; rows take them to the masters;
/// all equal to the tables. The cache keeps the structures of a sweep.
#[test]
fn swept_stored_data_from_a_campaign_package() {
    let engine = Vakint::new().unwrap();
    let campaign_directory = tempfile::tempdir().unwrap();
    let first = parse(
        "muvsq*topo(P3L_LA(p(1),1,1,1,1,1,1,1,1)) + muvsq^2*topo(P3L_LA(p(1),2,1,1,1,1,1,1,1))",
    );
    let package = RustRedPSweepSettings {
        campaign_directory: Some(campaign_directory.path().to_owned()),
        ..sweep(RustRedPSweepPolicy::Always, 0.0)
    };
    let outcome = match engine
        .evaluate(&settings(package), first.as_view())
        .unwrap_err()
    {
        VakintError::RustRedEvaluation(RustRedEvaluationError::PSweepCampaign(campaign)) => {
            campaign
        }
        other => panic!("expected a campaign, got {other}"),
    };
    let unit = outcome.units[0].directory.clone();
    let report = rustred_app::tangent_sweep(
        &unit.join("spec.json"),
        &rustred_app::TangentSweepMode::Exact,
    )
    .unwrap();
    assert_eq!(report.report.status, "ok");
    let handle = engine
        .loaded_p_library()
        .expect("the library of the first call");
    let data = tempfile::tempdir().unwrap();
    let terminals = data_from_package(&unit, &handle, data.path());
    let tables = |input: &Atom| {
        engine
            .evaluate(
                &settings(sweep(RustRedPSweepPolicy::Off, 1.0)),
                input.as_view(),
            )
            .unwrap()
    };
    let difference = |a: &Atom, b: &Atom| {
        let epsilon = vk_symbol!(&VakintSettings::default().epsilon_symbol);
        let difference = crate::p_integral::compare::tag_basis_difference(a, b, epsilon).unwrap();
        difference.is_empty() && !a.is_zero()
    };
    // The stored result: no campaign although the limit is 0, no directory.
    let stored = RustRedPSweepSettings {
        data: RustRedPSweepData::Directory(data.path().to_owned()),
        ..sweep(RustRedPSweepPolicy::Always, 0.0)
    };
    let value = engine
        .evaluate(&settings(stored.clone()), first.as_view())
        .unwrap();
    let stats = last_stats();
    assert_eq!(
        (stats.sweep_stored_results, stats.sweep_stored_rows),
        (1, terminals),
        "{stats:?}"
    );
    assert!(
        difference(&value, &tables(&first)),
        "the stored result against the tables"
    );
    // A new sum of the topology, on the stored terminals, with the cache.
    let cache = tempfile::tempdir().unwrap();
    let second = parse(
        "3*muvsq*topo(P3L_LA(p(1),1,1,1,1,1,1,1,1)) - muvsq^2*topo(P3L_LA(p(1),2,1,1,1,1,1,1,1))",
    );
    let fixed = RustRedPSweepSettings {
        cost_limit_core_hours: f64::INFINITY,
        cache: RustRedPSweepCache::Directory(cache.path().to_owned()),
        ..stored
    };
    let value = engine.evaluate(&settings(fixed), second.as_view()).unwrap();
    let stats = last_stats();
    assert_eq!(
        (
            stats.sweep_stored_results,
            stats.sweep_stored_bases,
            stats.sweeps
        ),
        (0, 1, 1),
        "{stats:?}"
    );
    assert!(
        difference(&value, &tables(&second)),
        "the new sum against the tables"
    );
    // The inline sweep resumes: its plan and points are in the cache.
    let versions: Vec<_> = std::fs::read_dir(cache.path()).unwrap().collect();
    assert_eq!(versions.len(), 1);
    let plans = walk(cache.path())
        .into_iter()
        .filter(|path| path.ends_with("plan.json"))
        .count();
    assert_eq!(plans, 1);
}

/// A stored result of `data` is held to `accept_uncertified`: one whose
/// statistics do not record every value as certified is refused (a RustRed
/// reduction error naming the file and the setting) unless the setting is on;
/// with it on, the result is used and equal to the tables.
#[test]
fn swept_an_uncertified_stored_result_is_refused_by_default() {
    let engine = Vakint::new().unwrap();
    let campaign_directory = tempfile::tempdir().unwrap();
    let first = parse(
        "muvsq*topo(P3L_LA(p(1),1,1,1,1,1,1,1,1)) + muvsq^2*topo(P3L_LA(p(1),2,1,1,1,1,1,1,1))",
    );
    let package = RustRedPSweepSettings {
        campaign_directory: Some(campaign_directory.path().to_owned()),
        ..sweep(RustRedPSweepPolicy::Always, 0.0)
    };
    let outcome = match engine
        .evaluate(&settings(package), first.as_view())
        .unwrap_err()
    {
        VakintError::RustRedEvaluation(RustRedEvaluationError::PSweepCampaign(campaign)) => {
            campaign
        }
        other => panic!("expected a campaign, got {other}"),
    };
    let unit = outcome.units[0].directory.clone();
    let report = rustred_app::tangent_sweep(
        &unit.join("spec.json"),
        &rustred_app::TangentSweepMode::Exact,
    )
    .unwrap();
    assert_eq!(report.report.status, "ok");
    let handle = engine
        .loaded_p_library()
        .expect("the library of the first call");
    let data = tempfile::tempdir().unwrap();
    data_from_package(&unit, &handle, data.path());
    // the stored result marked as not certified
    let result = walk(data.path())
        .into_iter()
        .find(|path| path.parent().is_some_and(|p| p.ends_with("results")))
        .expect("a stored result");
    let mut value: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&result).unwrap()).unwrap();
    let values = value["statistics"]["values"].clone();
    value["statistics"]["certified"] = serde_json::json!(0);
    value["statistics"]["uncertified"] = values;
    std::fs::write(&result, serde_json::to_vec_pretty(&value).unwrap()).unwrap();
    let stored = RustRedPSweepSettings {
        data: RustRedPSweepData::Directory(data.path().to_owned()),
        ..sweep(RustRedPSweepPolicy::Always, 0.0)
    };
    let refused = engine
        .evaluate(&settings(stored.clone()), first.as_view())
        .unwrap_err();
    assert!(
        matches!(
            &refused,
            VakintError::RustRedEvaluation(RustRedEvaluationError::Reduction { .. })
        ),
        "{refused}"
    );
    assert!(
        refused.to_string().contains("accept_uncertified"),
        "{refused}"
    );
    // the control: with the setting on the stored result is used
    let accepted = RustRedPSweepSettings {
        accept_uncertified: true,
        ..stored
    };
    let used = engine
        .evaluate(&settings(accepted), first.as_view())
        .unwrap_or_else(|error| panic!("accept_uncertified on: {error}"));
    assert_eq!(last_stats().sweep_stored_results, 1);
    let tables = engine
        .evaluate(
            &settings(sweep(RustRedPSweepPolicy::Off, 1.0)),
            first.as_view(),
        )
        .unwrap();
    let epsilon = vk_symbol!(&VakintSettings::default().epsilon_symbol);
    assert!(
        crate::p_integral::compare::tag_basis_difference(&used, &tables, epsilon)
            .unwrap()
            .is_empty()
    );
}

/// A copy of the vendored 1-3 loop p library at `directory`.
fn library_at(directory: &Path) {
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("data/p/p-library-1-3");
    for file in walk(&source) {
        let target = directory.join(file.strip_prefix(&source).unwrap());
        std::fs::create_dir_all(target.parent().unwrap()).unwrap();
        std::fs::copy(&file, &target).unwrap();
    }
}

/// An engine with the library of `library` loaded as a package directory.
fn engine_at(library: &Path) -> Vakint {
    let mut engine = Vakint::new().unwrap();
    engine.load_p_library_directory(library, false).unwrap();
    engine
}

/// Stored data from the external data, and required.
fn required(policy: RustRedPSweepPolicy) -> VakintSettings {
    settings(RustRedPSweepSettings {
        data: RustRedPSweepData::FromExternalData,
        require_data: true,
        ..sweep(policy, 0.0)
    })
}

/// The reason of a `PSweepDataNotFound` outcome, its text checked.
fn not_found_reason<T: std::fmt::Debug>(result: Result<T, VakintError>) -> String {
    let error = match result {
        Err(error) => error,
        Ok(found) => panic!("expected PSweepDataNotFound, got Ok({found:?})"),
    };
    let text = error.to_string();
    for part in ["rustred_p_sweep.require_data", "p_integral", "sweep_data"] {
        assert!(text.contains(part), "{part}: {text}");
    }
    match error {
        VakintError::RustRedEvaluation(RustRedEvaluationError::PSweepDataNotFound {
            reason,
            ..
        }) => reason,
        other => panic!("expected PSweepDataNotFound, got {other}"),
    }
}

/// With `require_data`, stored sweep data expected and not found beside the
/// library are an error naming the reason, for every way of finding none; the
/// controls: without `require_data`, with `data` disabled and under the
/// policy `Off` (no lookup by an evaluation; the query still refuses).
#[test]
fn required_sweep_data_not_found_is_an_error_naming_the_reason() {
    let query =
        |engine: &Vakint| engine.p_sweep_data_directory(&required(RustRedPSweepPolicy::Always));
    let manifest = |area: &Path, value: serde_json::Value| {
        std::fs::write(area.join("manifest.json"), value.to_string()).unwrap();
    };
    let base = serde_json::json!({
        "schema": "vakint.external-data.p-integral.v1",
        "libraries": [],
        "files": {},
    });
    // (a) a parent directory of another name
    let root = tempfile::tempdir().unwrap();
    let library = root.path().join("p15/p-library-1-3");
    library_at(&library);
    manifest(
        &root.path().join("p15"),
        serde_json::json!({"sweep_data": []}),
    );
    let reason = not_found_reason(query(&engine_at(&library)));
    assert!(reason.contains("is not named p_integral"), "{reason}");
    // (b) no manifest
    let root = tempfile::tempdir().unwrap();
    let area_directory = root.path().join("p_integral");
    let library = area_directory.join("p-library-1-3");
    library_at(&library);
    let engine = engine_at(&library);
    let reason = not_found_reason(query(&engine));
    assert!(reason.contains("manifest.json is absent"), "{reason}");
    // (b1) an evaluation refuses too, with every channel on the tables
    let input = parse("muvsq*topo(P3L_LA(p(1),1,1,1,1,1,1,1,1))");
    let floored = |require_data: bool, data: RustRedPSweepData, policy| {
        settings(RustRedPSweepSettings {
            data,
            require_data,
            min_loops: 6,
            ..sweep(policy, 0.0)
        })
    };
    let reason = not_found_reason(engine.evaluate(
        &floored(
            true,
            RustRedPSweepData::FromExternalData,
            RustRedPSweepPolicy::Always,
        ),
        input.as_view(),
    ));
    assert!(reason.contains("manifest.json is absent"), "{reason}");
    // (b2) the controls
    let tables = engine
        .evaluate(
            &settings(sweep(RustRedPSweepPolicy::Off, 1.0)),
            input.as_view(),
        )
        .unwrap();
    let epsilon = vk_symbol!(&VakintSettings::default().epsilon_symbol);
    let silent = floored(
        false,
        RustRedPSweepData::FromExternalData,
        RustRedPSweepPolicy::Always,
    );
    assert_eq!(engine.p_sweep_data_directory(&silent).unwrap(), None);
    let value = engine.evaluate(&silent, input.as_view()).unwrap();
    assert!(
        crate::p_integral::compare::tag_basis_difference(&value, &tables, epsilon)
            .unwrap()
            .is_empty()
    );
    let disabled = floored(
        true,
        RustRedPSweepData::Disabled,
        RustRedPSweepPolicy::Always,
    );
    assert_eq!(engine.p_sweep_data_directory(&disabled).unwrap(), None);
    let _ = engine.evaluate(&disabled, input.as_view()).unwrap();
    let off = floored(
        true,
        RustRedPSweepData::FromExternalData,
        RustRedPSweepPolicy::Off,
    );
    let _ = engine.evaluate(&off, input.as_view()).unwrap();
    let reason = not_found_reason(engine.p_sweep_data_directory(&off));
    assert!(reason.contains("manifest.json is absent"), "{reason}");
    let identity = engine.loaded_p_library().unwrap().library.identity();
    // (c) a manifest without the key
    manifest(&area_directory, base.clone());
    let reason = not_found_reason(query(&engine_at(&library)));
    assert!(reason.contains("has no key sweep_data"), "{reason}");
    // (d) an empty list
    let mut empty = base.clone();
    empty["sweep_data"] = serde_json::json!([]);
    manifest(&area_directory, empty);
    let reason = not_found_reason(query(&engine_at(&library)));
    assert!(reason.contains("sweep_data is an empty list"), "{reason}");
    // (e) an entry of another schema, (f) of another library
    for (identity, schema) in [
        (identity.as_str(), "rustred.p-sweep-data.v0"),
        ("p-library:another", SWEEP_DATA_SCHEMA),
    ] {
        let root = tempfile::tempdir().unwrap();
        let library = area(root.path(), identity, schema, None);
        library_at(&library);
        let reason = not_found_reason(query(&engine_at(&library)));
        assert!(
            reason.contains("none of its 1 sweep_data entries"),
            "{schema}: {reason}"
        );
    }
    // (g) an injected library has no directory
    let mut injected = Vakint::new().unwrap();
    injected
        .inject_p_library(engine.loaded_p_library().unwrap().library.clone())
        .unwrap();
    let reason = not_found_reason(query(&injected));
    assert!(
        reason.contains("not loaded from a directory (Injected library)"),
        "{reason}"
    );
}

/// With `require_data`, stored sweep data listed beside the library are found
/// by the query and used by the evaluation, with the tables' value.
#[test]
fn swept_required_sweep_data_found_beside_the_library_give_the_same_value() {
    let root = tempfile::tempdir().unwrap();
    let area = root.path().join("p_integral");
    let library = area.join("p-library-1-3");
    library_at(&library);
    let engine = engine_at(&library);
    let campaign_directory = tempfile::tempdir().unwrap();
    let first = parse(
        "muvsq*topo(P3L_LA(p(1),1,1,1,1,1,1,1,1)) + muvsq^2*topo(P3L_LA(p(1),2,1,1,1,1,1,1,1))",
    );
    let package = RustRedPSweepSettings {
        campaign_directory: Some(campaign_directory.path().to_owned()),
        ..sweep(RustRedPSweepPolicy::Always, 0.0)
    };
    let outcome = match engine
        .evaluate(&settings(package), first.as_view())
        .unwrap_err()
    {
        VakintError::RustRedEvaluation(RustRedEvaluationError::PSweepCampaign(campaign)) => {
            campaign
        }
        other => panic!("expected a campaign, got {other}"),
    };
    let unit = outcome.units[0].directory.clone();
    let report = rustred_app::tangent_sweep(
        &unit.join("spec.json"),
        &rustred_app::TangentSweepMode::Exact,
    )
    .unwrap();
    assert_eq!(report.report.status, "ok");
    let handle = engine.loaded_p_library().unwrap();
    let data = area.join("p-sweep-1-3");
    data_from_package(&unit, &handle, &data);
    let files = walk(&data)
        .into_iter()
        .map(|file| {
            let bytes = std::fs::read(&file).unwrap();
            let name = file
                .strip_prefix(&data)
                .unwrap()
                .components()
                .map(|part| part.as_os_str().to_str().unwrap())
                .collect::<Vec<_>>()
                .join("/");
            (
                name,
                serde_json::json!({"sha256": sha256(&bytes), "bytes": bytes.len()}),
            )
        })
        .collect::<serde_json::Map<_, _>>();
    let manifest = serde_json::json!({
        "schema": "vakint.external-data.p-integral.v1",
        "libraries": [],
        "files": {},
        "sweep_data": [{
            "directory": "p-sweep-1-3",
            "schema": SWEEP_DATA_SCHEMA,
            "library": "p-library-1-3",
            "identity": handle.library.identity(),
            "files": files,
        }],
    });
    std::fs::write(area.join("manifest.json"), manifest.to_string()).unwrap();
    let found = engine
        .p_sweep_data_directory(&required(RustRedPSweepPolicy::Always))
        .unwrap()
        .expect("the stored data beside the library");
    assert_eq!(found.canonicalize().unwrap(), data.canonicalize().unwrap());
    let value = engine
        .evaluate(&required(RustRedPSweepPolicy::Always), first.as_view())
        .unwrap();
    assert_eq!(last_stats().sweep_stored_results, 1);
    let tables = engine
        .evaluate(
            &settings(sweep(RustRedPSweepPolicy::Off, 1.0)),
            first.as_view(),
        )
        .unwrap();
    let epsilon = vk_symbol!(&VakintSettings::default().epsilon_symbol);
    assert!(
        crate::p_integral::compare::tag_basis_difference(&value, &tables, epsilon)
            .unwrap()
            .is_empty()
    );
}

fn walk(directory: &Path) -> Vec<PathBuf> {
    let mut found = Vec::new();
    for entry in std::fs::read_dir(directory).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            found.extend(walk(&path));
        } else {
            found.push(path);
        }
    }
    found
}
