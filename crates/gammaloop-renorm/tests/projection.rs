//! The plan reads science only: on the synthetic back-end, near an actual chunk-packing boundary, a phase is
//! planned COLD from the rendered attempt configuration (`config::render`), in a fresh run directory every time,
//! before and after changing each operations value in turn. The full manifest, every chunk's and every unit's input
//! hash (the normal and the heavy lane's items), and the proofs (the driver's, the worker's own, and the expected
//! proof of every normal and heavy item) are byte-equal. The driver's own scan of the fresh plan gives the same
//! input hash to every item it hands out. Positive controls: a science input file, a prediction that packs the
//! chunks, and a sealed estimate change the plan or the hashes. The site's keys: only the worker program
//! (`workers.command`) changes anything, and only through its sha256.

mod common;

use std::collections::BTreeMap;
use std::path::Path;

use gammaloop_renorm::backend::Registry;
use gammaloop_renorm::chunkfile::Proof;
use gammaloop_renorm::config::{Layout, NumaSetting, Operations, RunConfig, Science, Site, render};
use gammaloop_renorm::manifest::{input_hash, input_shas};
use gammaloop_renorm::phase::{PhaseCtx, VerifyCache, scan};

/// What no operations value may move.
#[derive(Debug, Clone, PartialEq)]
struct Identity {
    /// The manifest of every phase, as written.
    manifests: Vec<String>,
    /// Chunk id -> its input hash (the normal lane's item).
    chunks: BTreeMap<String, String>,
    /// Unit id -> its input hash (the heavy lane's item).
    units: BTreeMap<String, String>,
    /// The driver's proof (build.json), the worker's own, and the expected proof of every chunk and unit.
    proofs: BTreeMap<String, Proof>,
}

/// The run's input files (the same bytes in every run directory) and the science.
fn science(root: &Path, a_predicted_s: f64) -> Science {
    let _ = root;
    Science::parse(&format!(
        r#"
[run]
name = "projection"
target_chunk_s = 3.0
max_units_per_chunk = 50

[inputs]
inA = "inputs/inA.txt"
inU = "inputs/inU.txt"

[predictions]
unknown_rss_mb = 500.0
rss_margin = 1.25

# class M measured elsewhere (rule R2: the configuration states its measurements)
[[predictions.peak]]
class = "M"
peak_rss_mb = 300.0
wall_s = 0.5
source = "the projection test"

[backend]
name = "synthetic"
seed = 7

[[backend.phases]]
id = "o1.A"
order = 1

# six units of exactly 1 s against a target of 3 s: two chunks of three, ON the packing boundary
[[backend.classes]]
phase = "o1.A"
name = "A"
units = 6
stratum = "a"
predicted_s = {a_predicted_s:?}
predicted_rss_mb = 20.0
inputs = ["inA"]

# assumed and never measured: each unit alone, at the plan's unknown_rss_mb
[[backend.classes]]
phase = "o1.A"
name = "U"
units = 2
stratum = "u"
predicted_rss_mb = 20.0
assumed = true
inputs = ["inU"]

# assumed and measured (the peak above): the plan's rss_margin on the measured peak
[[backend.classes]]
phase = "o1.A"
name = "M"
units = 3
stratum = "m"
predicted_rss_mb = 20.0
assumed = true
"#
    ))
    .unwrap()
}

/// The site: the worker program a small file named by `workers.command` (its digest is the proofs'; the runner's
/// own executable, this test binary, is large and would be hashed by every cold plan).
fn worker_site(root: &Path, name: &str) -> Site {
    let p = root.join(name);
    std::fs::write(&p, format!("a worker program: {name}\n")).unwrap();
    let mut s = Site::default();
    s.workers.command = vec![p.display().to_string(), "worker".into()];
    s
}

fn operations() -> Operations {
    let mut o = Operations::parse(
        "[workers]\nper_node = 2\nnuma = \"off\"\n[stop_rule]\noff = \"the projection test\"\n\
         [admission]\nunknown_rss_mb = 500.0\nrss_margin = 1.25\n",
    )
    .unwrap();
    o.limits.node_mem_mb = 100_000.0;
    o
}

/// Plans every phase cold in the fresh run directory `run` from `config` and returns its identity.
fn identity(run: &Path, config: &str, input_a: &str) -> Identity {
    std::fs::create_dir_all(run.join("inputs")).unwrap();
    std::fs::write(run.join("inputs/inA.txt"), input_a).unwrap();
    std::fs::write(run.join("inputs/inU.txt"), "u\n").unwrap();
    std::fs::write(run.join("config.toml"), config).unwrap();
    let cfg = RunConfig::load(run).unwrap();
    let layout = Layout::new(run);
    let backend = Registry::with_builtin().create(&cfg.backend, run).unwrap();
    let science = cfg.projection(backend.as_ref()).unwrap();
    let (build, base) = gammaloop_renorm::driver::run_build(backend.as_ref(), &cfg, &science).unwrap();
    let mut id = Identity {
        manifests: vec![],
        chunks: BTreeMap::new(),
        units: BTreeMap::new(),
        proofs: BTreeMap::from([
            ("driver".to_owned(), base.clone()),
            (
                "worker".to_owned(),
                gammaloop_renorm::worker::own_proof(backend.as_ref(), &science, base.exe_sha256.clone()),
            ),
        ]),
    };
    let science_text = science.text.clone();
    let phases = backend.phases().unwrap();
    for phase in phases.iter().filter(|p| p.has_units) {
        let inputs = gammaloop_renorm::merge::phase_inputs(&layout, &cfg, &phase.id, phase.order, &phases).unwrap();
        let shas = input_shas(&inputs).unwrap();
        let m =
            gammaloop_renorm::driver::plan_manifest(backend.as_ref(), &cfg, &layout, phase, &inputs, &build, &science, 0)
                .unwrap();
        id.manifests.push(std::fs::read_to_string(layout.manifest(&phase.id)).unwrap());
        let ctx = PhaseCtx {
            layout: &layout,
            phase: &phase.id,
            manifest: &m,
            build: &build,
            science_text: &science_text,
            shas: &shas,
            rss_guard_mb: cfg.limits.rss_guard_mb,
            proof: &base,
            delete_corrupt: false,
        };
        for c in &m.chunks {
            id.chunks.insert(c.id.clone(), input_hash(&c.id, &build, &science_text, &c.units, &shas).unwrap());
            id.proofs.insert(format!("normal {}", c.id), ctx.expected_proof(&c.units));
            for u in &c.units {
                id.units.insert(u.id.clone(), ctx.unit_hash(u).unwrap());
                id.proofs.insert(format!("heavy {}", u.id), ctx.expected_proof(std::slice::from_ref(u)));
            }
        }
        // the driver's own scan of the fresh plan: every item it hands out carries the same hash
        let s = scan(&ctx, &mut VerifyCache::default(), None).unwrap();
        assert!(!s.items.is_empty());
        for it in &s.items {
            let want = id.chunks.get(&it.id).or_else(|| it.id.strip_prefix("unit:").and_then(|u| id.units.get(u)));
            assert_eq!(Some(&it.input_hash), want, "the scan's item {}", it.id);
        }
    }
    id
}

/// Each operations value moved away from the base, by its key.
type Change = (&'static str, Box<dyn Fn(&mut Operations)>);

fn ch(key: &'static str, f: impl Fn(&mut Operations) + 'static) -> Change {
    (key, Box::new(f))
}

fn changes() -> Vec<Change> {
    vec![
        ch("run.nodes", |o| o.run.nodes = 2),
        ch("run.budget_core_h", |o| o.run.budget_core_h = 123.0),
        ch("workers.per_node", |o| o.workers.per_node = 7),
        ch("workers.numa", |o| o.workers.numa = NumaSetting::Nodes(vec![0, 2])),
        ch("workers.numa_min_free_mb", |o| o.workers.numa_min_free_mb = 1.0),
        ch("workers.membind", |o| o.workers.membind = "strict".into()),
        ch("workers.memory", |o| o.workers.memory = "none".into()),
        ch("workers.group_memory_max_mb", |o| o.workers.group_memory_max_mb = 999.0),
        ch("workers.oom_score_adj", |o| o.workers.oom_score_adj = 3),
        ch("limits.node_mem_mb", |o| o.limits.node_mem_mb = 1_000.0),
        ch("limits.admission_fraction", |o| o.limits.admission_fraction = 0.3),
        ch("limits.rss_guard_mb", |o| o.limits.rss_guard_mb = 10.0),
        ch("limits.heavy_rss_guard_mb", |o| o.limits.heavy_rss_guard_mb = 11.0),
        ch("limits.heavy_time_limit_s", |o| o.limits.heavy_time_limit_s = 12.0),
        ch("limits.watchdog_factor", |o| o.limits.watchdog_factor = 13.0),
        ch("limits.watchdog_floor_s", |o| o.limits.watchdog_floor_s = 14.0),
        ch("limits.pilot_median_s", |o| {
            o.limits.pilot_median_s.insert("a".into(), 15.0);
        }),
        ch("limits.heartbeat_s", |o| o.limits.heartbeat_s = 16.0),
        ch("limits.stale_factor", |o| o.limits.stale_factor = 17.0),
        ch("limits.stale_min_s", |o| o.limits.stale_min_s = 900.0),
        ch("limits.status_interval_s", |o| o.limits.status_interval_s = 19.0),
        ch("limits.rss_sample_s", |o| o.limits.rss_sample_s = 20.0),
        ch("limits.domain_mem_mb", |o| o.limits.domain_mem_mb = 21.0),
        ch("limits.max_worker_failures", |o| o.limits.max_worker_failures = 22),
        ch("limits.engine_wall_limit_s", |o| o.limits.engine_wall_limit_s = 7200.0),
        ch("limits.barrier_memory_max_mb", |o| o.limits.barrier_memory_max_mb = 64_000.0),
        ch("stop_rule.budget_s", |o| {
            o.stop_rule.budget_s.insert("a".into(), 30.0);
        }),
        ch("stop_rule.min_fraction", |o| o.stop_rule.min_fraction = 0.5),
        ch("stop_rule.tolerance", |o| o.stop_rule.tolerance = 0.7),
        ch("stop_rule.off", |o| o.stop_rule.off = None),
        ch("stop_rule.exempt", |o| {
            o.stop_rule.exempt.insert("u".into(), "a reason".into());
        }),
        ch("admission.rss_margin", |o| o.admission.rss_margin = 3.0),
        ch("admission.unknown_rss_mb", |o| o.admission.unknown_rss_mb = 900.0),
        ch("admission.reserve", |o| o.admission.reserve = "mean".into()),
        ch("limits.engine_second_wall_limit_s", |o| o.limits.engine_second_wall_limit_s = 14_400.0),
        ch("limits.engine_rss_guard_mb", |o| o.limits.engine_rss_guard_mb = 5000.0),
        ch("holds.stop_flags", |o| o.holds.stop_flags = vec!["/nowhere/PAUSE".into()]),
        ch("holds.wait_flags", |o| o.holds.wait_flags = vec!["/nowhere/DISK_HOLD".into()]),
        ch("holds.min_free_gb", |o| o.holds.min_free_gb = 0.001),
        ch("holds.free_disk_of", |o| o.holds.free_disk_of = vec!["/".into()]),
        ch("holds.every_s", |o| o.holds.every_s = 1.5),
        ch("holds.drain_s", |o| o.holds.drain_s = 2.5),
        ch("limits.single_lane", |o| o.limits.single_lane = true),
        ch("holds.max_load_5min", |o| o.holds.max_load_5min = 1.0e6),
        ch("holds.min_available_gib", |o| o.holds.min_available_gib = 0.001),
        ch("holds.last_start_s", |o| o.holds.last_start_s = 1.0e6),
        ch("holds.shared_class_stops", |o| o.holds.shared_class_stops = vec!["/nowhere/class_stops".into()]),
        ch("holds.attempts_arrive", |o| o.holds.attempts_arrive = true),
    ]
}

/// The key paths `section.key` of a serialised operations table.
fn operations_keys() -> std::collections::BTreeSet<String> {
    let v = toml::Value::try_from(operations()).unwrap();
    let mut out = std::collections::BTreeSet::new();
    for (s, t) in v.as_table().unwrap() {
        for k in t.as_table().unwrap().keys() {
            out.insert(format!("{s}.{k}"));
        }
    }
    // an absent Option is not serialised
    out.insert("stop_rule.off".into());
    out
}

#[test]
fn no_operations_value_moves_the_plan_the_hashes_or_the_proofs() {
    let root = tempfile::tempdir().unwrap();
    let s = science(root.path(), 1.0);
    let site = worker_site(root.path(), "worker");
    let base = identity(&root.path().join("base"), &render(&s, &operations(), &site).unwrap(), "a\n");
    // the boundary is real: two chunks of three units of class A
    let a: Vec<usize> = base.manifests[0]
        .lines()
        .skip(1)
        .filter(|l| l.contains("\"class\":\"A\""))
        .map(|l| l.matches("\"id\":\"A#").count())
        .collect();
    assert_eq!(a, vec![3, 3], "{}", base.manifests[0]);
    // the sealed estimates are in the plan: U alone at the plan's ceiling, M at its measured peak with the margin
    assert!(base.manifests[0].contains("\"alone\":true"));
    assert!(base.manifests[0].contains("\"rss_ceiling_mb\":500.0"));
    assert!(base.manifests[0].contains("\"predicted_rss_mb\":375.0"));
    // EVERY operations key is changed by one entry below
    let list = changes();
    let named: std::collections::BTreeSet<String> = list.iter().map(|(k, _)| (*k).to_owned()).collect();
    assert_eq!(named, operations_keys(), "an operations key without its change");
    for (i, (key, change)) in list.iter().enumerate() {
        let mut o = operations();
        change(&mut o);
        assert_ne!(o, operations(), "{key}: no change");
        let text = render(&s, &o, &site).unwrap_or_else(|e| panic!("{key}: {e:#}"));
        let id = identity(&root.path().join(format!("op{i}")), &text, "a\n");
        assert_eq!(id, base, "{key} moved the plan, a hash or a proof");
    }
}

#[test]
fn a_science_change_moves_the_plan_or_the_hashes() {
    let root = tempfile::tempdir().unwrap();
    let site = worker_site(root.path(), "worker");
    let s = science(root.path(), 1.0);
    let base = identity(&root.path().join("base"), &render(&s, &operations(), &site).unwrap(), "a\n");
    // a science input: the hashes of the units that read it, not the plan
    let input = identity(&root.path().join("input"), &render(&s, &operations(), &site).unwrap(), "a2\n");
    assert_eq!(input.manifests, base.manifests);
    assert_ne!(input.chunks, base.chunks);
    let a_units = |id: &Identity| id.units.iter().filter(|(k, _)| k.starts_with("A#")).map(|(_, v)| v.clone()).collect::<Vec<_>>();
    assert_ne!(a_units(&input), a_units(&base));
    assert_eq!(input.units.get("U#0"), base.units.get("U#0"), "a unit that does not read it");
    // a prediction that packs: 1.01 s per unit of A gives chunks of two
    let packed = identity(
        &root.path().join("packed"),
        &render(&science(root.path(), 1.01), &operations(), &site).unwrap(),
        "a\n",
    );
    assert_ne!(packed.manifests, base.manifests);
    assert_ne!(packed.chunks.keys().collect::<Vec<_>>(), base.chunks.keys().collect::<Vec<_>>());
    // the sealed estimates (science), the names of the admission's: the plan moves
    for (what, f) in [
        ("predictions.unknown_rss_mb", Box::new(|s: &mut Science| s.predictions.unknown_rss_mb = 900.0) as Box<dyn Fn(&mut Science)>),
        ("predictions.rss_margin", Box::new(|s: &mut Science| s.predictions.rss_margin = 3.0)),
    ] {
        let mut x = s.clone();
        f(&mut x);
        let id = identity(&root.path().join(what), &render(&x, &operations(), &site).unwrap(), "a\n");
        assert_ne!(id.manifests, base.manifests, "{what}");
        assert_ne!(id.chunks, base.chunks, "{what}");
        // every unit's hash too: the science enters each item hash (the heavy lane's and the driver's marks alike)
        assert!(id.units.iter().all(|(u, h)| base.units.get(u) != Some(h)), "{what}");
    }
}

#[test]
fn of_the_site_only_the_worker_program_enters_and_only_by_its_sha256() {
    let root = tempfile::tempdir().unwrap();
    let s = science(root.path(), 1.0);
    let o = operations();
    let base = identity(&root.path().join("base"), &render(&s, &o, &worker_site(root.path(), "worker")).unwrap(), "a\n");
    // env, pass_env, numactl: nothing moves
    let mut site = worker_site(root.path(), "worker");
    site.workers.env.insert("SOME_SETTING".into(), "1".into());
    site.workers.pass_env.push("ANOTHER".into());
    site.workers.numactl = "/opt/numactl".into();
    let id = identity(&root.path().join("env"), &render(&s, &o, &site).unwrap(), "a\n");
    assert_eq!(id, base);
    // the worker program: another file, another digest
    let site = worker_site(root.path(), "another-worker");
    let id = identity(&root.path().join("command"), &render(&s, &o, &site).unwrap(), "a\n");
    let exe = base.proofs["driver"].exe_sha256.clone();
    // every proof (the driver's, the worker's own, every item's) differs in the program's digest and only there
    for (k, p) in &id.proofs {
        assert_ne!(p.exe_sha256, exe, "{k}");
        let mut q = p.clone();
        q.exe_sha256 = exe.clone();
        assert_eq!(&q, &base.proofs[k], "{k}");
    }
    // the chunks are the same; the plan hash and the input hashes take the build string with the sha256 (and
    // nothing else of the site): the manifests differ in their header only
    let body = |m: &str| m.split_once('\n').unwrap().1.to_owned();
    assert_eq!(id.manifests.iter().map(|m| body(m)).collect::<Vec<_>>(), base.manifests.iter().map(|m| body(m)).collect::<Vec<_>>());
    assert_eq!(id.chunks.keys().collect::<Vec<_>>(), base.chunks.keys().collect::<Vec<_>>());
    assert_ne!(id.chunks, base.chunks);
}

/// The operations values reach the back-end at invocation only: every worker's context carries the engine's wall
/// limit and every barrier's the wall limit and the barrier's ceiling, as the attempt configured them (the
/// synthetic back-end echoes them; the groups back-end puts them on the engine's command line and its memory
/// scope).
#[test]
fn the_operations_values_reach_the_worker_and_the_barrier() {
    let d = tempfile::tempdir().unwrap();
    let run = common::make_run(
        &d.path().join("run"),
        // the echo is a switch of the test harness, not science: the workers get it as site env
        &common::config("engine_wall_limit_s = 1234.5\nbarrier_memory_max_mb = 6789.0", "", "").replace(
            "numa = \"off\"",
            &format!("numa = \"off\"\nenv = {{ {} = \"1\" }}", gammaloop_renorm::synthetic::ECHO_ENV),
        ),
    );
    let o = common::spawn_drive_env(&run, 0, &[(gammaloop_renorm::synthetic::ECHO_ENV, "1")])
        .wait_with_output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let (mut workers, mut barriers) = (0, 0);
    for e in std::fs::read_dir(run.join("echo")).unwrap() {
        let p = e.unwrap().path();
        let v: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap();
        assert_eq!(v["engine_wall_limit_s"].as_f64(), Some(1234.5), "{}", p.display());
        if p.file_name().unwrap().to_string_lossy().starts_with("barrier.") {
            barriers += 1;
            assert_eq!(v["barrier_memory_max_mb"].as_f64(), Some(6789.0), "{}", p.display());
        } else {
            workers += 1;
        }
    }
    assert!(workers >= 1 && barriers == 2, "{workers} workers, {barriers} barriers");
}

/// A non-empty `[predictions] records` is refused by name at the factory, through the normal readers: `plan
/// --config` refuses it before it writes anything, saying the import belongs to `run create`; a `config.toml` that
/// holds it cannot be loaded by any invocation (drive, worker, status, gate).
#[test]
fn a_records_selection_is_refused_by_the_plan_and_every_reader() {
    let root = tempfile::tempdir().unwrap();
    let s = science(root.path(), 1.0);
    let text = render(&s, &operations(), &worker_site(root.path(), "worker")).unwrap();
    let one = "records = [\"/an/earlier/run/records/o1.A\"]";
    let with = if text.contains("records = []") {
        text.replacen("records = []", one, 1)
    } else {
        text.replacen("[predictions]\n", &format!("[predictions]\n{one}\n"), 1)
    };
    assert_ne!(with, text);
    let cfg = root.path().join("c.toml");
    std::fs::write(&cfg, &with).unwrap();
    let run = root.path().join("run");
    let o = std::process::Command::new(common::bin())
        .args(["plan", "--config"])
        .arg(&cfg)
        .arg("--run")
        .arg(&run)
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success() && err.contains("[predictions] records") && err.contains("`run create`"), "{err}");
    assert!(!run.join("phases").exists(), "nothing planned");
    std::fs::create_dir_all(&run).unwrap();
    std::fs::write(run.join("config.toml"), &with).unwrap();
    let e = format!("{:#}", RunConfig::load(&run).unwrap_err());
    assert!(e.contains("`run create`"), "{e}");
}

/// An operations limit never produces a result. A unit that runs longer than the engine's wall limit expires: a
/// failure, nothing is published or spilled for it, its records are `failed` with the cause (the driver's crash
/// rules: re-queued, then the heavy lane, then quarantined in this attempt's directory, which ends unfinished),
/// and no result file holds it. The same unit (the same plan, the same item hashes) under a longer limit, in the
/// next attempt's directory, gives `Values`.
#[test]
fn an_expired_unit_leaves_no_result_and_a_longer_limit_computes_it() {
    let slow = "\n[[backend.classes]]\nphase = \"o1.A\"\nname = \"SLOW\"\nunits = 1\n\
                stratum = \"L1.slow\"\ntime_ms = 600\n";
    let d = tempfile::tempdir().unwrap();
    let a = common::make_run(&d.path().join("attempt1"), &common::config("engine_wall_limit_s = 0.3", "", slow));
    let units = common::drive_unfinished(&a);
    assert!(units.len() == 1 && units[0]["reason"].as_str().unwrap().contains("timed_out"), "{units:?}");
    let kinds = |run: &Path| -> Vec<String> {
        common::records(run).into_iter().filter(|r| r.unit == "SLOW#0").map(|r| r.kind).collect()
    };
    // the units' RESULTS in the result files (a chunk's file may name the unit as deferred to the heavy lane)
    let in_results = |run: &Path| -> Vec<String> {
        let mut out = Vec::new();
        for path in common::result_files(run).into_keys() {
            if let Ok(r) = gammaloop_renorm::chunkfile::read_result(&run.join(&path), None)
                && r.units.iter().any(|u| u.unit == "SLOW#0")
            {
                out.push(path);
            }
        }
        out
    };
    let k1 = kinds(&a);
    assert!(!k1.is_empty() && k1.iter().all(|k| k == "failed"), "{k1:?}");
    assert!(in_results(&a).is_empty(), "a result of the expired unit: {:?}", in_results(&a));
    assert!(!std::fs::read_dir(a.join("phases/o1.A")).unwrap().flatten().any(|e| {
        e.file_name().to_string_lossy().contains("spill") && std::fs::read_to_string(e.path()).unwrap_or_default().contains("SLOW#0")
    }));
    // the scan between the two: in the first attempt's directory the unit is quarantined by the crash rules (the
    // scan counts it resolved, WITHOUT a result): no verified result holds it, no item hands it out
    let s = scan_of(&a);
    assert!(s.quarantined.contains_key("SLOW#0"), "{:?}", s.quarantined.keys().collect::<Vec<_>>());
    assert!(!s.verified.contains_key("unit:SLOW#0") && !s.items.iter().any(|it| it.units.iter().any(|u| u.id == "SLOW#0")));
    // the next attempt's directory, a longer limit: the same plan, the unit computed
    let b = common::make_run(&d.path().join("attempt2"), &common::config("engine_wall_limit_s = 5.0", "", slow));
    common::drive_ok(&b);
    assert_eq!(
        std::fs::read_to_string(a.join("phases/o1.A/manifest.jsonl")).unwrap(),
        std::fs::read_to_string(b.join("phases/o1.A/manifest.jsonl")).unwrap(),
        "the wall limit moves no plan"
    );
    assert_eq!(kinds(&b), ["values"]);
    assert_eq!(in_results(&b).len(), 1);
    let s = scan_of(&b);
    assert!(s.complete && s.quarantined.is_empty(), "{:?}", s.quarantined.keys().collect::<Vec<_>>());
}

/// The driver's scan of the phase `o1.A` of a driven synthetic run, under the build and proof it was driven with.
fn scan_of(run: &Path) -> gammaloop_renorm::phase::Scan {
    let cfg = RunConfig::load(run).unwrap();
    let layout = Layout::new(run);
    let backend = Registry::with_builtin().create(&cfg.backend, run).unwrap();
    let science = cfg.projection(backend.as_ref()).unwrap();
    let (build, proof) = gammaloop_renorm::driver::recorded_build(&layout, backend.as_ref(), &cfg, &science).unwrap();
    let phases = backend.phases().unwrap();
    let phase = phases.iter().find(|p| p.id == "o1.A").unwrap();
    let inputs = gammaloop_renorm::merge::phase_inputs(&layout, &cfg, &phase.id, phase.order, &phases).unwrap();
    let shas = input_shas(&inputs).unwrap();
    let m = gammaloop_renorm::driver::plan_manifest(backend.as_ref(), &cfg, &layout, phase, &inputs, &build, &science, 0)
        .unwrap();
    let ctx = PhaseCtx {
        layout: &layout,
        phase: &phase.id,
        manifest: &m,
        build: &build,
        science_text: &science.text,
        shas: &shas,
        rss_guard_mb: cfg.limits.rss_guard_mb,
        proof: &proof,
        delete_corrupt: false,
    };
    scan(&ctx, &mut VerifyCache::default(), None).unwrap()
}

/// ONE admission decision, the driver's, made after it read the run's records. A unit planned alone (assumed
/// memory), the admission's reservation 900 MB, the node's admission limit 450 MB. The first drive refuses it (the
/// heavy lane, then quarantine, by the driver's `refuse_admission`) and ends unfinished with the refusal. The same
/// directory then holds the heavy mark, a measured values record of 300 MB of its stratum (a valid checksummed
/// ledger line) and no quarantine: the RESUMED drive reserves 300 x 1.25 = 375 MB and computes the unit; a scan that
/// decided before the records were read would quarantine it again at 900 MB.
#[test]
fn a_resumed_drive_admits_on_the_peaks_it_read_from_its_records() {
    let d = tempfile::tempdir().unwrap();
    let mut c = common::config("rss_guard_mb = 1000.0\nheavy_rss_guard_mb = 1000.0\nadmission_fraction = 0.45", "", "")
        .replace("node_mem_mb = 100000.0", "node_mem_mb = 1000.0");
    let cut = c.find("[[backend.phases]]").unwrap();
    c.truncate(cut);
    c.push_str("[[backend.phases]]\nid = \"o1.S\"\norder = 1\n[[backend.classes]]\nphase = \"o1.S\"\nname = \"U\"\n\
                units = 1\nstratum = \"u\"\ntime_ms = 50\nrss_mb = 20\npredicted_rss_mb = 20\nassumed = true\n");
    let b = c.find("[backend]").unwrap();
    c.insert_str(b, "[predictions]\nunknown_rss_mb = 900.0\n[admission]\nunknown_rss_mb = 900.0\nrss_margin = 1.25\n\n");
    let run = common::make_run(d.path(), &c);
    let units = common::drive_unfinished(&run);
    assert!(units.len() == 1 && units[0]["reason"].as_str().unwrap().contains("900 MB"), "{units:?}");
    let layout = Layout::new(&run);
    assert!(layout.mark("o1.S", "heavy", "U#0").exists());
    std::fs::remove_file(layout.mark("o1.S", "quarantine", "U#0")).unwrap();
    let rec = serde_json::json!({"phase": "o1.S", "item": "earlier", "chunk": "earlier", "unit": "U#9", "class": "U",
        "stratum": "u", "node": 0, "worker": 0, "lane": "normal", "wall_s": 0.1, "cpu_s": 0.1, "peak_rss_mb": 300.0,
        "kind": "values", "checks_pass": true, "resumed": false, "t_end": 0.0});
    gammaloop_renorm::fsutil::append_line(&layout.records("o1.S", 0), &rec.to_string()).unwrap();
    common::drive_ok(&run);
    let start = common::events(&run, "item_start").into_iter().find(|e| e["item"] == "unit:U#0").expect("started");
    assert_eq!(start["effective_rss_mb"].as_f64(), Some(375.0), "{start}");
}
