//! Tests of the unit in two steps: `compute` (the evaluation up to the class sum) and its checks ([`unit_checks`]).
//!
//! The read layer runs on synthetic files. Every plant is made on a regular file of the test's own directory. Every
//! negative outcome is a failure at its stage, so an outcome here is the unit's values or that failure ([`Outcome`]); a
//! refusal's name is read from its cause.

use std::os::unix::fs::PermissionsExt;

use super::*;
use gammaloop_renorm::backend::NoStore;

/// What an evaluation gives: the unit's values, or the failure at its stage.
type Outcome = std::result::Result<UnitOutcome, UnitFailure>;

fn sha_of(bytes: &[u8]) -> String {
    gammaloop_renorm::fsutil::sha256_hex(bytes)
}

fn payload(spec: &UnitSpec) -> Payload {
    serde_json::from_value(spec.payload.clone()).unwrap()
}

/// Names the files of a unit as compute does (path, sha256, length).
fn name_files(run: &Path, group: &str, work: &str) -> Vec<NamedFile> {
    unit_file_names(group, work)
        .into_iter()
        .map(|n| {
            let b = std::fs::read(run.join(&n)).unwrap_or_else(|e| panic!("{n}: {e}"));
            NamedFile { path: n, sha256: sha_of(&b), len: b.len() as u64 }
        })
        .collect()
}

fn spec(payload: Value) -> UnitSpec {
    serde_json::from_value(json!({"id": "G#0", "class": "G", "stratum": "s", "loops": 2, "sort_key": "G#0",
        "predicted_s": 1.0, "predicted_rss_mb": 1.0, "payload": payload}))
    .unwrap()
}

// ------------------------------------------------------------------------------------------ plants

/// The fault layer on synthetic files (in every test run): read whole when named right; absent, changed, a link
/// or a directory of mode 000, wrong names, a work directory not the unit's: the typed fault.
#[test]
fn the_named_files_are_read_whole_or_the_fault_is_typed() {
    let dir = tempfile::tempdir().unwrap();
    let run = dir.path();
    let work = "work/G/c0-x";
    let names = unit_file_names("G", work);
    for (i, n) in names.iter().enumerate() {
        let p = run.join(n);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        std::fs::write(&p, format!("file {i}\n")).unwrap();
    }
    let unit = spec(json!({"group": "G", "class_fields": [], "tuple": [], "chunk": 0, "chunks": 1, "first": 0,
        "end": 1, "graphs_total": 1, "order": 2}));
    let p = payload(&unit);
    let files = name_files(run, "G", work);
    let read = read_named(&Root::new(run).unwrap(), &p, work, &files).unwrap();
    assert_eq!(read.len(), 8);
    for (i, n) in names.iter().enumerate() {
        assert_eq!(read[&run.join(n)], format!("file {i}\n").as_bytes());
    }
    // the files in another order are the same names
    let mut rev = files.clone();
    rev.reverse();
    assert_eq!(read_named(&Root::new(run).unwrap(), &p, work, &rev).unwrap().len(), 8);
    let changed = |r: std::result::Result<BTreeMap<PathBuf, Vec<u8>>, FilesFault>| matches!(r, Err(FilesFault::Changed { .. }));
    // names: one missing, one foreign, one twice; another group; work directories not the unit's
    assert!(changed(read_named(&Root::new(run).unwrap(), &p, work, &files[..6])));
    let mut more = files.clone();
    more.push(NamedFile { path: format!("{work}/engine.log"), sha256: String::new(), len: 0 });
    assert!(changed(read_named(&Root::new(run).unwrap(), &p, work, &more)));
    let mut twice = files.clone();
    twice.push(files[3].clone());
    assert!(changed(read_named(&Root::new(run).unwrap(), &p, work, &twice)));
    let other: Payload = serde_json::from_value(json!({"group": "H", "class_fields": [], "tuple": [], "chunk": 0,
        "chunks": 1, "first": 0, "end": 1, "graphs_total": 1, "order": 2})).unwrap();
    assert!(changed(read_named(&Root::new(run).unwrap(), &other, work, &files)));
    for w in ["work/G/c1-x", "work/G/c0-", "work/G/c0-x/y", "elsewhere", "work/G/c0-.."] {
        assert!(changed(read_named(&Root::new(run).unwrap(), &p, w, &name_files(run, "G", work))), "{w}");
    }
    // one byte changed (same length); a length changed; the right sha256 named with another length
    let p5 = run.join(&names[4]);
    std::fs::write(&p5, "file 5\n").unwrap();
    assert!(changed(read_named(&Root::new(run).unwrap(), &p, work, &files)));
    std::fs::write(&p5, "file 4\n\n").unwrap();
    assert!(changed(read_named(&Root::new(run).unwrap(), &p, work, &files)));
    std::fs::write(&p5, "file 4\n").unwrap();
    assert!(read_named(&Root::new(run).unwrap(), &p, work, &files).is_ok());
    let mut long = files.clone();
    long[4].len += 1;
    assert!(changed(read_named(&Root::new(run).unwrap(), &p, work, &long)));
    // absent
    std::fs::remove_file(&p5).unwrap();
    assert!(matches!(read_named(&Root::new(run).unwrap(), &p, work, &files), Err(FilesFault::Absent { path }) if path == names[4]));
    // a link in its place, to a file with the very bytes: not followed
    std::fs::write(run.join("elsewhere"), "file 4\n").unwrap();
    std::os::unix::fs::symlink(run.join("elsewhere"), &p5).unwrap();
    assert!(matches!(read_named(&Root::new(run).unwrap(), &p, work, &files), Err(FilesFault::Unreadable { .. })));
    std::fs::remove_file(&p5).unwrap();
    std::fs::write(&p5, "file 4\n").unwrap();
    // a directory above it of mode 000
    let d = run.join("work/G/c0-x/dot_only");
    std::fs::set_permissions(&d, std::fs::Permissions::from_mode(0o000)).unwrap();
    let r = read_named(&Root::new(run).unwrap(), &p, work, &files);
    std::fs::set_permissions(&d, std::fs::Permissions::from_mode(0o755)).unwrap();
    assert!(matches!(r, Err(FilesFault::Unreadable { .. })), "{:?}", r.err());
    // the run directory absent
    assert!(matches!(Root::new(&run.join("nothing")), Err(FilesFault::Absent { .. })));
    // the run's root through a link: unreadable
    std::os::unix::fs::symlink(run, dir.path().join("run_link")).unwrap();
    assert!(matches!(Root::new(&dir.path().join("run_link")), Err(FilesFault::Unreadable { .. })));
    // through the checks: a fault is never an outcome; files that do not parse are an outcome (a failure)
    let frozen = json!({});
    std::fs::remove_file(&p5).unwrap();
    assert!(matches!(unit_checks(run, run, &frozen, None, &unit, work, &files), Err(FilesFault::Absent { .. })));
    std::fs::write(&p5, "file 4\n").unwrap();
    assert!(matches!(unit_checks(run, run, &frozen, None, &unit, work, &files), Ok(Err(f)) if f.stage == "files"));
    // a payload that does not read is an outcome (as before the split)
    assert!(matches!(unit_checks(run, run, &frozen, None, &spec(json!({})), work, &files), Ok(Err(f)) if f.stage == "payload"));
}

/// The default methods of the trait: a back-end that does not split answers a failure, never values.
#[test]
fn a_back_end_that_does_not_split_answers_an_error() {
    struct Whole;
    impl UnitEvaluator for Whole {
        fn evaluate(&mut self, _unit: &UnitSpec, _store: &mut dyn DeltaStore) -> Outcome {
            Ok(UnitOutcome::Values { rows: vec![], checks: BTreeMap::new(), record: Value::Null })
        }
    }
    let unit = spec(json!({}));
    let mut w = Whole;
    assert!(matches!(w.compute(&unit, &mut NoStore), Computed::Ended(f) if f.stage == "backend"));
    assert!(matches!(w.checks(&unit, "w", &[]), Ok(Err(f)) if f.stage == "backend"));
    // evaluate of a back-end that splits is compute, then checks on its work directory
    struct Split(Vec<&'static str>);
    impl UnitEvaluator for Split {
        fn compute(&mut self, _unit: &UnitSpec, _store: &mut dyn DeltaStore) -> Computed {
            self.0.push("compute");
            Computed::Files { work: "w".into(), files: vec![NamedFile { path: "w/a".into(), sha256: "s".into(), len: 1 }] }
        }
        fn checks(&self, _unit: &UnitSpec, work: &str, files: &[NamedFile]) -> std::result::Result<Outcome, FilesFault> {
            assert_eq!((self.0.as_slice(), work), (["compute"].as_slice(), "w"));
            Err(FilesFault::Absent { path: files[0].path.clone() })
        }
    }
    let mut s = Split(vec![]);
    assert_eq!(s.evaluate(&unit, &mut NoStore), Err(UnitFailure::new("files", "absent: w/a")));
}

// ------------------------------------------------------------------------------------------ the evaluators

// -------------------------------------------------------------------------------------- paths and links

// ------------------------------------------------------------------------------------------------ roots

/// A worker of a run directory that compute need not open (the root's form is refused before anything is).
fn idle_worker(run_dir: &Path) -> MultipletWorker {
    MultipletWorker {
        run_dir: run_dir.to_owned(),
        node: 0,
        worker: 0,
        engine: PathBuf::from("/nonexistent/engine"),
        model: PathBuf::from("/nonexistent/model.json"),
        settings: PathBuf::from("/nonexistent/settings.toml"),
        options: vec![],
        wall_limit_s: 5400.0,
        tool: PathBuf::from("/nonexistent/tool"),
        dot_only: run_dir.join("inputs/dot_only"),
        frozen: json!({}),
        generator: None,
        nets: None,
        children_peak_mb: 0.0,
        direct: None,
        second_verdicts: None,
        seed: None,
        vertex_cut: Default::default(),
    }
}

/// Whether a fault is the refusal of the root's form (by name, naming the accepted form).
fn root_form_refused(f: &FilesFault) -> bool {
    matches!(f, FilesFault::Unreadable { detail, .. } if detail.contains("RootForm") && detail.contains("absolute, normalised"))
}

/// RULE C: the run's root has ONE form. A root that is a link, given as `<p>`: unreadable (its own name not
/// followed); given as `<p>/` or `<p>/.`: refused for its form; a genuine root given as `<p>/` or `<p>/.`:
/// refused for its form, by name, the message naming the accepted form; relative, with an empty, `.` or `..`
/// component: refused; the same refusal from compute and from the checks.
#[test]
fn the_run_root_has_one_form() {
    let dir = tempfile::tempdir().unwrap();
    let real = dir.path().join("real");
    std::fs::create_dir_all(real.join("work")).unwrap();
    let link = dir.path().join("link");
    std::os::unix::fs::symlink(&real, &link).unwrap();
    let s = |p: &Path| p.display().to_string();
    // the link given as <p>: unreadable, not for its form
    let r = Root::new(&link);
    assert!(matches!(&r, Err(f @ FilesFault::Unreadable { .. }) if !root_form_refused(f)), "{:?}", r.as_ref().err());
    // other spellings: refused for their form, before anything is opened
    for p in [format!("{}/", s(&link)), format!("{}/.", s(&link)), format!("{}/", s(&real)), format!("{}/.", s(&real)),
        format!("{}//real", s(dir.path())), format!("{}/../real", s(&real)), "real".to_owned(), "/".to_owned(), String::new()]
    {
        let r = Root::new(Path::new(&p));
        assert!(matches!(&r, Err(f) if root_form_refused(f)), "{p}: {:?}", r.as_ref().err());
    }
    // the genuine root in its form
    assert!(Root::new(&real).is_ok());
    // the same refusal from the checks and from compute
    let unit = spec(json!({"group": "G", "class_fields": [], "tuple": [], "chunk": 0, "chunks": 1, "first": 0,
        "end": 1, "graphs_total": 1, "order": 2}));
    let slash = PathBuf::from(format!("{}/", s(&real)));
    let c = unit_checks(&slash, &slash.join("inputs/dot_only"), &json!({}), None, &unit, "work/G/c0-x", &[]);
    assert!(matches!(&c, Err(f) if root_form_refused(f)), "checks: {c:?}");
    let k = idle_worker(&slash).compute(&unit, &mut NoStore);
    assert!(matches!(&k, Computed::Fault(f) if root_form_refused(f)), "compute: {k:?}");
    // the form check comes FIRST: a relative root AND a payload that does not read: the form's refusal at both
    // entry points; a root in its form with that payload: the outcome of the payload
    let bad_payload = spec(json!({}));
    let relative = PathBuf::from("relative");
    let c = unit_checks(&relative, &relative.join("inputs/dot_only"), &json!({}), None, &bad_payload, "work/G/c0-x", &[]);
    assert!(matches!(&c, Err(f) if root_form_refused(f)), "checks, both invalid: {c:?}");
    let k = idle_worker(&relative).compute(&bad_payload, &mut NoStore);
    assert!(matches!(&k, Computed::Fault(f) if root_form_refused(f)), "compute, both invalid: {k:?}");
    let c = unit_checks(&real, &real.join("inputs/dot_only"), &json!({}), None, &bad_payload, "work/G/c0-x", &[]);
    assert!(matches!(&c, Ok(Err(f)) if f.stage == "payload"), "checks, the payload: {c:?}");
    let k = idle_worker(&real).compute(&bad_payload, &mut NoStore);
    assert!(matches!(&k, Computed::Ended(f) if f.stage == "payload"), "compute, the payload: {k:?}");
    // a root under a parent that can be searched but not read (mode 0111) opens
    std::fs::write(real.join("work/file"), "x\n").unwrap();
    std::fs::set_permissions(dir.path(), std::fs::Permissions::from_mode(0o111)).unwrap();
    let opened = Root::new(&real).and_then(|root| root.read(&RootRel::named("work/file")?, None));
    std::fs::set_permissions(dir.path(), std::fs::Permissions::from_mode(0o755)).unwrap();
    assert_eq!(opened.unwrap(), b"x\n", "a root under a search-only parent");
    println!("ROOT form: refused by name in compute and the checks, before the payload; a link given as <p>: {:?}", r.err());
}

/// RULE D: a path below the root is ONE type, made in two ways: a receipt's name as it is (never
/// stripped), a full path less the root once. The root's last component is `work` and the name begins with
/// `work`: the named file is the one at <root>/work/..., never a decoy at <root>/G/...
#[test]
fn a_path_below_the_root_is_made_once() {
    let dir = tempfile::tempdir().unwrap();
    let root_path = dir.path().join("x").join("work");
    let name = "work/G/c0-x/records.jsonl";
    for (rel, text) in [(name, "right\n"), ("G/c0-x/records.jsonl", "decoy\n")] {
        let p = root_path.join(rel);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        std::fs::write(&p, text).unwrap();
    }
    let root = Root::new(&root_path).unwrap();
    // a receipt's name, as it is
    let at = RootRel::named(name).unwrap();
    assert_eq!(at.name(), name);
    assert_eq!(root.read(&at, None).unwrap(), b"right\n");
    // a full path, the root removed once
    let below = root.below(&root_path.join(name)).unwrap();
    assert_eq!(below.name(), name);
    assert_eq!(root.read(&below, None).unwrap(), b"right\n");
    // a path the root is not a prefix of: typed, never read
    assert!(matches!(root.below(&dir.path().join("elsewhere/work/G/c0-x/records.jsonl")), Err(FilesFault::Unreadable { .. })));
    // names that are not plain and relative
    for bad in ["/abs/records.jsonl", "../records.jsonl", "work/./G", "work//G", "work/G/", "", "."] {
        assert!(RootRel::named(bad).is_err(), "{bad:?}");
    }
    // a full path loses the exact root and one separator, in bytes; the rest is taken as it is
    let r = root_path.display().to_string();
    for bad in [
        format!("{r}/{name}/"),
        format!("{r}/{name}/."),
        format!("{r}//{name}"),
        format!("{r}/./{name}"),
        format!("{r}/work//G/c0-x/records.jsonl"),
        format!("{r}/work/./G/c0-x/records.jsonl"),
        format!("{r}-other/{name}"),
        format!("{r}/"),
        r.clone(),
    ] {
        assert!(root.below(Path::new(&bad)).is_err(), "{bad:?}");
    }
    // the named files of a unit whose work directory begins with the root's own last component
    let work = "work/G/c0-x";
    for (i, n) in unit_file_names("G", work).iter().enumerate() {
        let p = root_path.join(n);
        std::fs::create_dir_all(p.parent().unwrap()).unwrap();
        std::fs::write(&p, format!("file {i}\n")).unwrap();
    }
    let unit = spec(json!({"group": "G", "class_fields": [], "tuple": [], "chunk": 0, "chunks": 1, "first": 0,
        "end": 1, "graphs_total": 1, "order": 2}));
    let read = read_named(&root, &payload(&unit), work, &name_files(&root_path, "G", work)).unwrap();
    assert_eq!(read[&root_path.join(name)], b"file 0\n");
    println!("ROOTREL a root named work: the receipt's name read at <root>/{name}");
}

// ------------------------------------------------------------------------------------------ the vertex cut

/// FeynKit's schema-2 example (a finite one-loop counterterm `FCT1_GG` among its rules) with the annotations the
/// generator's entry reads, as a model file.
fn small_model(dir: &Path) -> PathBuf {
    let mut d: Value =
        serde_json::from_str(include_str!("../../../feynkit-model/tests/fixtures/schema_v2_example.json")).unwrap();
    for r in d["vertex_rules"].as_array_mut().unwrap() {
        for (k, v) in [("role", json!("tree")), ("loop_order", json!(0))] {
            if r.get(k).is_none_or(Value::is_null) {
                r[k] = v;
            }
        }
    }
    d["extensions"]["hepkit_renorm"] = json!({
        "operators": {"S0": {}, "Delta_1": {}, "dS1_GG": {}, "Q_L_G": {}},
        "reverse_map": {"particles": {
            "G": {"field": "G"}, "Q": {"field": "Q"}, "Q~": {"field": "Qbar"}, "ghG": {"field": "ghG"},
            "ghG~": {"field": "ghGbar"}, "rhoG": {"field": "rhoG"}, "RQ": {"field": "RQ"}, "RQ~": {"field": "RQbar"}
        }}
    });
    let p = dir.join("model.json");
    std::fs::write(&p, d.to_string()).unwrap();
    p
}

/// A graph with a counterterm vertex smuggled into the graph files of a cut run is refused before the engine starts,
/// with a listing that names its loops (refused by the listing) and with one that lies about them (refused by the graph
/// file itself); the same files without a cut, and the cut's own graphs, reach the engine.
#[test]
fn a_smuggled_counterterm_vertex_is_refused_before_the_engine_starts() {
    use feynkit_renorm::group_graphs::{GroupRequest, Legs, generate_group};
    let dir = tempfile::tempdir().unwrap();
    let model = small_model(dir.path());
    let fields = ["Q".to_owned(), "Qbar".to_owned()];
    let (scheme, m) = load_generator(&model).unwrap();
    let request = GroupRequest {
        order: 2,
        legs: Legs::Fields(fields.to_vec()),
        empty_reason: None,
        one_particle_irreducible: true,
    };
    let all = generate_group(&m, &scheme, &request).unwrap();
    let (tuple, inserted) = (all.tuples[0].clone(), all.graphs.iter().find(|g| g.loops == 1).unwrap());
    let clean = all.graphs.iter().find(|g| g.loops == 2).unwrap();
    // what a unit of these graphs gives: the failure, and whether the engine was started
    let evaluate = |name: &str, cut: VertexCut, graphs: &[(&feynkit_renorm::group_graphs::GroupGraph, usize)]| {
        let run = dir.path().join(name);
        let dots = run.join("dots/Q_Qbar");
        std::fs::create_dir_all(&dots).unwrap();
        for (g, _) in graphs {
            std::fs::write(dots.join(format!("{}.dot", g.id)), &g.dot).unwrap();
        }
        let loops: BTreeMap<String, usize> = graphs.iter().map(|(g, l)| (g.id.clone(), *l)).collect();
        let listing = json!({"group": "Q_Qbar", "model_sha256": scheme.model_sha256, "order": 2, "per_loops": {},
                             "ids": loops.keys().collect::<Vec<_>>(), "loops": loops});
        std::fs::write(dots.join("graphs.json"), listing.to_string()).unwrap();
        let engine = run.join("engine");
        std::fs::write(&engine, format!("#!/bin/sh\n: > '{}'\nexit 3\n", run.join("started").display())).unwrap();
        std::fs::set_permissions(&engine, std::fs::Permissions::from_mode(0o755)).unwrap();
        let n = graphs.len();
        let unit = spec(json!({"group": "Q_Qbar", "class_fields": fields, "tuple": tuple, "chunk": 0, "chunks": 1,
                               "first": 0, "end": n, "graphs_total": n, "order": 2}));
        let mut w = MultipletWorker { engine, model: model.clone(), vertex_cut: cut, ..idle_worker(&run) };
        let failure = match w.compute(&unit, &mut NoStore) {
            Computed::Ended(f) => f,
            Computed::Files { .. } => panic!("{name}: files"),
            Computed::Fault(f) => panic!("{name}: fault {f}"),
        };
        (failure, run.join("started").exists())
    };
    let cut = VertexCut::LoopOrderZero;
    let (f, started) = evaluate("listed", cut, &[(clean, 2), (inserted, 1)]);
    assert!(!started && f.cause.contains("REFUSED [VertexAboveCut]") && f.cause.contains(&inserted.id), "{f:?}");
    let (f, started) = evaluate("lying", cut, &[(clean, 2), (inserted, 2)]);
    assert!(!started && f.cause.contains("REFUSED [VertexAboveCut]") && f.cause.contains("FCT1_GG"), "{f:?}");
    let (f, started) = evaluate("clean", cut, &[(clean, 2)]);
    assert!(started && !f.cause.contains("VertexAboveCut"), "{f:?}");
    let (f, started) = evaluate("uncut", VertexCut::Uncut, &[(clean, 2), (inserted, 1)]);
    assert!(started && !f.cause.contains("VertexAboveCut"), "{f:?}");
}
