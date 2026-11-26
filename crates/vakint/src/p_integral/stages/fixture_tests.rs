//! Realistic fixtures (section 8.3 of the design), env-driven: every test
//! returns early when its variable is unset.
//!
//! - `VAKINT_TEST_STAGE_BOUNDARIES` (colon-separated `pint6.remainder-boundary.v1`
//!   headers) with `VAKINT_P_LIBRARY`: the staged chain of every record EQ
//!   its inline value, and per graph the merged bucket EQ the sum of the
//!   controls (8.3.1). `VAKINT_TEST_STAGE_CAPTURE_DIR` keeps the graphs'
//!   lowered captures (`<dir>/<graph>/*.lowered.vks`) for the bucket example.
//! - `VAKINT_TEST_STAGE_REQUEST_DUMPS` (colon-separated directories of
//!   `vakint.p-request.v1` dumps): every recorded request, rebuilt from its
//!   text and reduced, gives the recorded `terms_blake3` (8.3.2).
//! - `bench_default_path` (ignored): the inline values of the recorded
//!   boundaries with their stage seconds (protocol P, 8.4).
//!
//! Acceptance (external review 3, finding 11): an input that is skipped (an
//! unreadable record, a request without a result mate or without a recorded
//! output) fails the run unless `VAKINT_TEST_STAGE_DISCOVERY=1` (permissive
//! discovery). `VAKINT_TEST_STAGE_EXPECT=<file>` binds the run to its
//! expected identifiers and typed outcomes (lines `record <file> EQ|ERR`,
//! `graph <graph> EQ`, `request <file> equal`), compared in both directions.
//! The request-dump comparison is a stage d) test only (native reduction
//! digests from prepared RustRed inputs: no stage c) construction, ε-basis
//! remapping, terminal rendering or Laurent comparison) and is labelled so.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::time::Instant;

use symbolica::atom::{Atom, AtomCore, AtomView};

use super::codec;
use super::tests::{assert_eq_exact, parse};
use super::*;
use crate::p_integral::read_boundary_record;
use crate::{EvaluationOrder, RustRedEvaluationOptions};

/// The settings GammaLoop's R* records are evaluated with (the
/// `remainder_boundary_records` test of `p_integral_tests.rs`).
fn record_settings(terms: i64) -> VakintSettings {
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
            RustRedEvaluationOptions {
                master_mode: RustRedMasterMode::Retain,
            },
        )]),
        form_exe_path: "/rustred-p-integrals-must-not-call-form".into(),
        epsilon_symbol: "gammalooprs::ε".into(),
        mu_r_sq_symbol: "gammalooprs::μᵣ²".into(),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: terms,
        run_time_decimal_precision: 40,
        use_dot_product_notation: false,
        n_cores: 1,
        ..VakintSettings::default()
    }
}

fn file_name(path: &Path) -> String {
    path.file_name().unwrap().to_string_lossy().into_owned()
}

/// The `graph=` token of a boundary label.
fn graph_of(label: &str) -> String {
    label
        .split(|c: char| c.is_whitespace())
        .find_map(|token| token.strip_prefix("graph="))
        .unwrap_or("unlabelled")
        .to_owned()
}

/// The written bytes of a capture and its body sizes (A4).
fn bytes_per_row(what: &str, capture: &LoweredCapture) -> Vec<u8> {
    let mut bytes = Vec::new();
    capture.write(&mut bytes).unwrap();
    let (body, deflated) = codec::body_sizes(&bytes);
    let rows = capture.size().rows;
    eprintln!(
        "A4 bytes per row {what}: rows {rows} body {body} B ({:.1} B/row) deflated {deflated} B ({:.1} B/row) file {} B",
        body as f64 / rows.max(1) as f64,
        deflated as f64 / rows.max(1) as f64,
        bytes.len()
    );
    bytes
}

/// `true` with `VAKINT_TEST_STAGE_DISCOVERY=1`: skipped inputs are reported,
/// not failures (finding 11).
fn discovery() -> bool {
    std::env::var("VAKINT_TEST_STAGE_DISCOVERY").as_deref() == Ok("1")
}

/// The difference between the `kind` lines of an expectation file
/// (`<kind> <identifier> <outcome>`) and the observed outcomes, in both
/// directions: missing, unexpected and different identifiers (finding 11).
fn compare_expected(
    text: &str,
    kind: &str,
    observed: &BTreeMap<String, String>,
) -> Result<(), String> {
    let mut expected = BTreeMap::new();
    for line in text.lines() {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        if fields.first() != Some(&kind) {
            continue;
        }
        let [_, identifier, outcome] = fields[..] else {
            return Err(format!("malformed expectation line {line:?}"));
        };
        if expected
            .insert(identifier.to_owned(), outcome.to_owned())
            .is_some()
        {
            return Err(format!("{kind} {identifier} is expected twice"));
        }
    }
    let missing = expected
        .keys()
        .filter(|identifier| !observed.contains_key(*identifier))
        .collect::<Vec<_>>();
    let unexpected = observed
        .keys()
        .filter(|identifier| !expected.contains_key(*identifier))
        .collect::<Vec<_>>();
    let different = expected
        .iter()
        .filter_map(|(identifier, outcome)| {
            observed
                .get(identifier)
                .filter(|seen| *seen != outcome)
                .map(|seen| format!("{identifier}: expected {outcome}, observed {seen}"))
        })
        .collect::<Vec<_>>();
    if missing.is_empty() && unexpected.is_empty() && different.is_empty() {
        Ok(())
    } else {
        Err(format!(
            "{kind}: missing {missing:?}, unexpected {unexpected:?}, different {different:?}"
        ))
    }
}

/// [`compare_expected`] against `VAKINT_TEST_STAGE_EXPECT` when it is set.
fn check_expected(kind: &str, observed: &BTreeMap<String, String>) {
    if let Some(path) = std::env::var_os("VAKINT_TEST_STAGE_EXPECT") {
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|error| panic!("VAKINT_TEST_STAGE_EXPECT {path:?}: {error}"));
        if let Err(difference) = compare_expected(&text, kind, observed) {
            panic!("the acceptance run differs from its expectation: {difference}");
        }
        eprintln!(
            "{kind}: {} identifiers equal to the expectation in both directions",
            observed.len()
        );
    }
}

/// Finding 11: the expectation comparison fails on a missing, an unexpected
/// and a differently typed identifier, and passes on the exact set.
#[test]
fn acceptance_compares_the_expected_set_both_ways() {
    let text = "request a equal\nrequest b equal\nrecord x EQ\n";
    let observed = |pairs: &[(&str, &str)]| {
        pairs
            .iter()
            .map(|(name, outcome)| (name.to_string(), outcome.to_string()))
            .collect::<BTreeMap<_, _>>()
    };
    assert!(compare_expected(text, "request", &observed(&[("a", "equal"), ("b", "equal")])).is_ok());
    assert!(compare_expected(text, "request", &observed(&[("a", "equal")])).is_err());
    assert!(
        compare_expected(
            text,
            "request",
            &observed(&[("a", "equal"), ("b", "equal"), ("c", "equal")])
        )
        .is_err()
    );
    assert!(
        compare_expected(text, "request", &observed(&[("a", "equal"), ("b", "no-result")])).is_err()
    );
    assert!(compare_expected(text, "record", &observed(&[("x", "EQ")])).is_ok());
    assert!(compare_expected("request a\n", "request", &BTreeMap::new()).is_err());
}

/// EQ when both succeed; the same error text when both fail.
fn same_outcome(
    what: &str,
    control: &Result<Atom, VakintError>,
    staged: Result<Atom, StageError>,
) -> bool {
    match (control, staged) {
        (Ok(control), Ok(staged)) => {
            assert_eq_exact(what, control, &staged);
            true
        }
        (Err(control), Err(staged)) => {
            assert_eq!(
                control.to_string(),
                VakintError::from(staged).to_string(),
                "{what}"
            );
            false
        }
        (control, staged) => panic!("{what}: control {control:?} but staged {staged:?}"),
    }
}

#[test]
fn staged_equals_inline_on_recorded_boundaries() {
    let Some(files) = std::env::var_os("VAKINT_TEST_STAGE_BOUNDARIES") else {
        eprintln!(
            "staged_equals_inline_on_recorded_boundaries: VAKINT_TEST_STAGE_BOUNDARIES unset, skipped"
        );
        return;
    };
    if std::env::var_os(crate::rustred_evaluation::p_data::P_LIBRARY_VARIABLE).is_none() {
        eprintln!("staged_equals_inline_on_recorded_boundaries: VAKINT_P_LIBRARY unset, skipped");
        return;
    }
    let vakint = Vakint::new().unwrap();
    eprintln!(
        "p library: {}",
        vakint.p_library().unwrap().library.identity()
    );
    let head = parse("p(1)");
    // Per graph: (file, settings, renamed capture, renamed control).
    type Member = (String, VakintSettings, LoweredCapture, Atom);
    let mut graphs = BTreeMap::<String, Vec<Member>>::new();
    let (mut equal, mut same_error, mut unreadable) = (0, 0, 0);
    let mut observed = BTreeMap::<String, String>::new();
    for path in std::env::split_paths(&files) {
        let name = file_name(&path);
        // Records of a newer producer format than this revision's reader
        // are reported and counted, never compared.
        let record = match read_boundary_record(&path) {
            Ok(record) => record,
            Err(error) => {
                eprintln!("UNREADABLE {name}: {error}");
                unreadable += 1;
                observed.insert(name, "UNREADABLE".to_owned());
                continue;
            }
        };
        let terms = record
            .epsilon_terms
            .unwrap_or_else(|| panic!("{name}: no epsilon_terms"));
        let settings = record_settings(terms);
        let boundary = &record.boundary;
        let clock = Instant::now();
        let control = boundary
            .evaluate_with_stats(&vakint, &settings, BoundaryOptions::default())
            .map(|(value, _)| value);
        let control_seconds = clock.elapsed().as_secs_f64();
        let clock = Instant::now();
        let (capture, stats) = lower(
            &vakint,
            &settings,
            StageInput::Boundary(boundary, BoundaryOptions::default()),
            &LowerOptions {
                origin: name.clone(),
                provenance: [("file".to_owned(), name.clone())].into(),
                ..LowerOptions::default()
            },
        )
        .unwrap_or_else(|error| panic!("{name}: lowering: {error}"));
        let staged = evaluate(&vakint, &settings, &capture);
        let staged_seconds = clock.elapsed().as_secs_f64();
        let ok = same_outcome(&name, &control, staged);
        if ok {
            equal += 1;
        } else {
            same_error += 1;
        }
        observed.insert(name.clone(), if ok { "EQ" } else { "ERR" }.to_owned());
        // The capture through its file.
        let bytes = bytes_per_row(&name, &capture);
        let back = LoweredCapture::read(&vakint, &mut bytes.as_slice()).unwrap();
        assert_eq!(back.fingerprint(), capture.fingerprint(), "{name}");
        eprintln!(
            "RECORD {name}: {} ({} patterns, {} lowered, {} declined; {} contexts, {} channels, {} rows, remnant {:?}); inline {control_seconds:.2} s, staged {staged_seconds:.2} s",
            if ok { "EQ" } else { "same error" },
            boundary.patterns.len(),
            stats.boundary.as_ref().map_or(0, |stats| stats.lowered),
            stats
                .boundary
                .as_ref()
                .map_or(0, |stats| stats.declined.len()),
            stats.contexts,
            stats.channels,
            stats.rows,
            capture.remnant().counts,
        );
        if let Ok(control) = control {
            let mut capture = capture;
            let mut control = control;
            if boundary.momentum != head {
                capture.rename_head(&boundary.momentum, &head).unwrap();
                control = control
                    .replace(boundary.momentum.to_pattern())
                    .with(head.to_pattern());
            }
            graphs
                .entry(graph_of(&boundary.label))
                .or_default()
                .push((name, settings, capture, control));
        }
    }
    eprintln!(
        "records: {equal} EQ, {same_error} with the same error in both paths, {unreadable} unreadable by this revision's record reader"
    );
    assert!(equal > 0, "no record evaluated");
    assert!(
        unreadable == 0 || discovery(),
        "{unreadable} records unreadable (VAKINT_TEST_STAGE_DISCOVERY=1 for discovery)"
    );
    check_expected("record", &observed);
    let mut graphs_observed = BTreeMap::<String, String>::new();
    let keep = std::env::var_os("VAKINT_TEST_STAGE_CAPTURE_DIR").map(PathBuf::from);
    let temporary = tempfile::tempdir().unwrap();
    for (graph, members) in graphs {
        let settings = members[0].1.clone();
        let directory = keep
            .clone()
            .unwrap_or_else(|| temporary.path().to_owned())
            .join(&graph);
        std::fs::create_dir_all(&directory).unwrap();
        let mut control = Atom::Zero;
        let mut captures = Vec::new();
        for (name, _, capture, value) in members {
            let stem = name.strip_suffix(".txt").unwrap_or(&name);
            let mut bytes = Vec::new();
            capture.write(&mut bytes).unwrap();
            std::fs::write(directory.join(format!("{stem}.lowered.vks")), bytes).unwrap();
            control += value;
            captures.push(capture);
        }
        let count = captures.len();
        let member_bounds = captures
            .iter()
            .map(LoweredCapture::exact_through_bound)
            .collect::<Vec<_>>();
        let clock = Instant::now();
        let (merged, report) = LoweredCapture::merge_all(captures).unwrap();
        let merge_seconds = clock.elapsed().as_secs_f64();
        bytes_per_row(&format!("merged graph {graph}"), &merged);
        let bound = merged.exact_through_bound().unwrap();
        // The certificate of the merged bucket is the minimum over its
        // contributions (external review 3, finding 1; production check).
        assert_eq!(
            Some(bound),
            member_bounds.iter().flatten().copied().min(),
            "graph {graph}: merged bound {bound}, contributions {member_bounds:?}"
        );
        eprintln!(
            "DEPTH {graph}: merged bound {bound} = minimum over {count} contributions {member_bounds:?}"
        );
        let clock = Instant::now();
        let (reduced, reduce_stats) =
            reduce(&vakint, &settings, &merged, &ReduceOptions::default()).unwrap();
        let (series, _) =
            finalize(&vakint, &settings, &reduced, &FinalizeOptions::new(bound)).unwrap();
        let bucket_seconds = clock.elapsed().as_secs_f64();
        // A Laurent series (Symbolic) is compared truncated at the merged
        // bound (the members' depths differ). A Retain value keeps unexpanded
        // master factors with poles: it cannot be truncated by order, and its
        // finalisation does not depend on the depth, so the merged value must
        // equal the plain sum of the controls.
        let comparison = if series.is_laurent() {
            let expected =
                SeriesCapture::from_atom(merged.header().clone(), &control, series.epsilon, bound)
                    .unwrap()
                    .truncated(bound)
                    .to_atom();
            assert_eq_exact(
                &format!("graph {graph}"),
                &expected,
                &series.truncated(bound).to_atom(),
            );
            "the truncated sum"
        } else {
            assert_eq_exact(&format!("graph {graph}"), &control, &series.to_atom());
            "the untruncated sum (Retain)"
        };
        eprintln!(
            "GRAPH {graph}: {count} records merged EQ {comparison} of the controls (exact through {bound}); merge {report:?} in {merge_seconds:.2} s; {} requests ({} pairs) reduced and finalised in {bucket_seconds:.2} s",
            reduce_stats.requests, reduce_stats.input_pairs
        );
        // The bucket job on the written captures.
        let output = temporary.path().join(format!("{graph}.out"));
        let stats = run_bucket_directory(
            &vakint,
            &settings,
            &directory,
            &output,
            &graph,
            &ReduceOptions::default(),
            &FinalizeOptions::new(bound),
        )
        .unwrap();
        let written = SeriesCapture::read_text(
            &std::fs::read_to_string(
                output
                    .join(format!("{graph}.current"))
                    .join(format!("{graph}.series.txt")),
            )
            .unwrap(),
        )
        .unwrap();
        assert_eq!(
            written.digest(),
            series.digest(),
            "graph {graph}: the bucket job"
        );
        assert_eq!(
            stats.reduced_fingerprint,
            reduced.fingerprint(),
            "graph {graph}"
        );
        graphs_observed.insert(graph.clone(), "EQ".to_owned());
        eprintln!(
            "BUCKET {graph}: run_bucket_directory on {} EQ; stats {}",
            directory.display(),
            serde_json::to_string(&BucketStats {
                reduce: ReduceStats {
                    per_request: Vec::new(),
                    ..stats.reduce.clone()
                },
                ..stats.clone()
            })
            .unwrap()
        );
    }
    check_expected("graph", &graphs_observed);
}

/// One recorded p request: the inputs rebuilt from their text, and what the
/// dump says about the request.
struct RecordedRequest {
    loops: usize,
    inputs: Vec<(PresentationId, IntegralKey, Coefficient)>,
    integrals: BTreeSet<String>,
    master_mode: Option<RustRedMasterMode>,
    retain: bool,
    input_digest: String,
}

fn recorded_request(
    path: &Path,
    handle: &crate::rustred_evaluation::p_data::PLibraryHandle,
) -> RecordedRequest {
    let name = file_name(path);
    let dump: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    assert_eq!(dump["schema"], "vakint.p-request.v1", "{name}");
    let identity = dump["library"]["identity"].as_str().unwrap();
    assert_eq!(
        identity,
        handle.library.identity(),
        "{name}: the dump names another p library (set VAKINT_P_LIBRARY to its package)"
    );
    let context = handle.library.coefficient_context();
    let AtomView::Var(d) = handle.dimension.as_view() else {
        panic!("the library's dimension is no symbol");
    };
    let limits = VakintSettings::default()
        .rustred_application_options
        .reduction_limits
        .exact_algebra;
    let inputs = dump["inputs"]
        .as_array()
        .unwrap()
        .iter()
        .map(|input| {
            let text = input["coefficient"].as_str().unwrap();
            let coefficient = rr::d_coefficient(
                context,
                parse_stage_atom(text).unwrap().as_view(),
                d.get_symbol(),
                limits,
            )
            .unwrap_or_else(|error| panic!("{name}: {text}: {error}"));
            assert_eq!(
                coefficient.to_expression().to_canonical_string(),
                text,
                "{name}: the coefficient does not read back to its text"
            );
            let powers = input["powers"]
                .as_array()
                .unwrap()
                .iter()
                .map(|power| power.as_i64().unwrap())
                .collect::<Vec<_>>();
            (
                PresentationId(u32::try_from(input["presentation"].as_u64().unwrap()).unwrap()),
                IntegralKey::try_new(powers).unwrap(),
                coefficient,
            )
        })
        .collect();
    let master_mode = match dump["master_mode"].as_str() {
        Some("Symbolic") => Some(RustRedMasterMode::Symbolic),
        Some("Retain") => Some(RustRedMasterMode::Retain),
        Some("Numerical") => Some(RustRedMasterMode::Numerical),
        _ => None,
    };
    RecordedRequest {
        loops: usize::try_from(dump["loop_count"].as_u64().unwrap()).unwrap(),
        inputs,
        integrals: dump["vakint_integrals"]
            .as_array()
            .map(|names| {
                names
                    .iter()
                    .map(|name| name.as_str().unwrap().to_owned())
                    .collect()
            })
            .unwrap_or_default(),
        master_mode,
        retain: dump["uncovered"].as_str() == Some("Retain"),
        input_digest: dump["input_digest"].as_str().unwrap().to_owned(),
    }
}

#[test]
fn request_dumps_reduce_to_recorded_digests() {
    let Some(directories) = std::env::var_os("VAKINT_TEST_STAGE_REQUEST_DUMPS") else {
        eprintln!(
            "request_dumps_reduce_to_recorded_digests: VAKINT_TEST_STAGE_REQUEST_DUMPS unset, skipped"
        );
        return;
    };
    let vakint = Vakint::new().unwrap();
    let handle = vakint.p_library().unwrap();
    eprintln!("p library: {}", handle.library.identity());
    let threads = std::env::var("VAKINT_TEST_STAGE_THREADS")
        .ok()
        .and_then(|threads| threads.parse().ok())
        .unwrap_or(1);
    let (mut equal, mut failed, mut skipped) = (0, 0, 0);
    let mut observed = BTreeMap::<String, String>::new();
    for directory in std::env::split_paths(&directories) {
        let mut requests = std::fs::read_dir(&directory)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .filter(|path| file_name(path).ends_with(".request.json"))
            .collect::<Vec<_>>();
        requests.sort();
        let mut by_loops = BTreeMap::<usize, (usize, f64)>::new();
        for path in requests {
            let name = file_name(&path);
            let result_path = path.with_file_name(name.replace(".request.json", ".result.json"));
            let Ok(result) = std::fs::read_to_string(&result_path) else {
                eprintln!("REQUEST {name}: no result file, skipped");
                skipped += 1;
                observed.insert(name, "no-result".to_owned());
                continue;
            };
            let result: serde_json::Value = serde_json::from_str(&result).unwrap();
            let Some(expected) = result["output"]["terms_blake3"].as_str() else {
                eprintln!(
                    "REQUEST {name}: recorded without output ({}), skipped",
                    result["error"]
                );
                skipped += 1;
                observed.insert(name, "no-output".to_owned());
                continue;
            };
            let request = recorded_request(&path, &handle);
            assert_eq!(
                rr::request_input_digest(&request.inputs),
                request.input_digest,
                "{name}: the rebuilt inputs differ from the dump"
            );
            let mut settings = VakintSettings {
                evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(
                    RustRedEvaluationOptions {
                        master_mode: request.master_mode.unwrap_or(RustRedMasterMode::Symbolic),
                    },
                )]),
                n_cores: threads,
                ..VakintSettings::default()
            };
            if request.retain {
                settings.rustred_p_uncovered = crate::RustRedPUncoveredPolicy::Retain;
            }
            let channel = Channel {
                loops: request.loops,
                head: parse("p(1)"),
                scale_power: 0,
                coefficient: Atom::num(1),
            };
            let pairs = request.inputs.len();
            let clock = Instant::now();
            let (digest, _) = rr::direct_reduction_digest(
                &vakint,
                &settings,
                &handle,
                &channel,
                request.inputs,
                &request.integrals,
            )
            .unwrap_or_else(|error| panic!("{name}: {error}"));
            let seconds = clock.elapsed().as_secs_f64();
            let entry = by_loops.entry(request.loops).or_default();
            entry.0 += 1;
            entry.1 += seconds;
            observed.insert(
                name.clone(),
                if digest == expected { "equal" } else { "different" }.to_owned(),
            );
            if digest == expected {
                equal += 1;
            } else {
                failed += 1;
                eprintln!("REQUEST {name}: digest {digest} differs from the recorded {expected}");
            }
            eprintln!(
                "REQUEST {name}: {}L {pairs} pairs, {seconds:.2} s, {}",
                request.loops,
                if digest == expected {
                    "equal"
                } else {
                    "DIFFERENT"
                }
            );
        }
        eprintln!(
            "DUMPS {}: per loop count (requests, seconds) {by_loops:?}",
            directory.display()
        );
    }
    eprintln!(
        "request dumps (stage d only: native reduction digests from prepared RustRed inputs; no \
         stage c construction, epsilon-basis remapping, rendering or Laurent comparison): {equal} \
         equal, {failed} different, {skipped} skipped"
    );
    assert_eq!(failed, 0, "{failed} recorded reductions differ");
    assert!(equal > 0, "no recorded request was compared");
    assert!(
        skipped == 0 || discovery(),
        "{skipped} requests skipped (VAKINT_TEST_STAGE_DISCOVERY=1 for discovery)"
    );
    check_expected("request", &observed);
}

/// Protocol P (section 8.4): the inline values of the recorded boundaries
/// with their stage seconds and the blake3 of their canonical strings.
#[test]
#[ignore = "protocol P timing; needs VAKINT_TEST_STAGE_BOUNDARIES and VAKINT_P_LIBRARY"]
fn bench_default_path() {
    let Some(files) = std::env::var_os("VAKINT_TEST_STAGE_BOUNDARIES") else {
        eprintln!("bench_default_path: VAKINT_TEST_STAGE_BOUNDARIES unset, skipped");
        return;
    };
    let vakint = Vakint::new().unwrap();
    let started = Instant::now();
    for path in std::env::split_paths(&files) {
        let name = file_name(&path);
        let record = read_boundary_record(&path).unwrap();
        let settings = record_settings(record.epsilon_terms.unwrap_or(2));
        let before = crate::timing::Snapshot::now();
        let clock = Instant::now();
        let value = record
            .boundary
            .evaluate_with_stats(&vakint, &settings, BoundaryOptions::default())
            .map(|(value, _)| value.expand().to_canonical_string());
        let wall = clock.elapsed().as_secs_f64();
        let delta = before.elapsed();
        eprintln!(
            "BENCH {name}: wall {wall:.4} s reduce {:.4} s lower {:.4} s finalize {:.4} s value {}",
            delta.reduce_seconds,
            delta.lower_seconds,
            delta.finalize_seconds(),
            match value {
                Ok(text) => format!("blake3 {}", blake3::hash(text.as_bytes()).to_hex()),
                Err(error) => format!("error {error}"),
            }
        );
    }
    eprintln!("BENCH total {:.4} s", started.elapsed().as_secs_f64());
}
