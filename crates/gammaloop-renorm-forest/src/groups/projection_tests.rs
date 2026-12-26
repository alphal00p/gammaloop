//! The plan reads science only, on both routes of the groups back-end. A run is planned COLD from the rendered
//! attempt configuration (`gammaloop_renorm::config::render`), in a fresh run directory every time, near an
//! actual chunk-packing boundary (a group of `max_graphs_per_chunk + 1` graphs: two chunks; one of exactly
//! `max_graphs_per_chunk`: one), before and after changing each operations value in turn. The full manifest,
//! every unit's input hash (each unit is one driver chunk: the normal item, and the same unit as the heavy lane's
//! item), the proofs (the driver's, the worker's own, the expected proof of every normal and heavy item), and the
//! relative work path of every unit (the digest of the worker the back-end opens; the chunk's graph ids are a
//! fixed stand-in here, the generator is not run) are byte-equal. The wall limit reaches the worker and the
//! engine's command line, nothing else. Positive controls: a science input file, the plan's sealed estimates and
//! the engine's science options move the plan, the hashes or the work paths.
//!
//! The component route plans from a plan `/2` and any model without an index-model block; the multiplet route
//! from the colour sector of the one-family Standard Model (its index-model block), its rank table, a plan `/3` and
//! DOT-only outputs written here consistent with it, and its identifiers frozen before the first plan (the runner,
//! this test binary, need not be an identified build).

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use feynkit_renorm::group_plan::plan3::{ClassStatus, Plan3, Plan3Class, Plan3Header, PlanLeg, count_class};
use feynkit_renorm::group_plan::vertex_cut::VertexCut;
use feynkit_renorm::group_plan::{GroupCount, PLAN_FORMAT};
use gammaloop_renorm::backend::{Backend, BackendFactory, WorkerContext};
use gammaloop_renorm::chunkfile::Proof;
use gammaloop_renorm::config::{Layout, NumaSetting, Operations, RunConfig, Science, Site, render};
use gammaloop_renorm::manifest::{input_hash, input_shas};
use gammaloop_renorm::packed::source::ExternalSpace;
use gammaloop_renorm::phase::PhaseCtx;
use serde_json::{Value, json};

use super::{Groups, GroupsFactory, OpenedWorker, file_sha256};

/// Whether this build knows its commit (`GAMMALOOP_ID`, set when it is built). The first freeze of a run states the full
/// commit of its runner, here this test program.
fn identified() -> bool {
    feynkit_renorm::build_identity::is_full_commit(feynkit_renorm::build_identity::build_commit())
}

/// The end of a test in a build without a commit: the first freeze is refused, for that reason alone.
fn not_tested(freeze: Result<Value, String>) {
    let e = freeze.expect_err("a run frozen by a build without a commit");
    assert!(e.contains("REFUSED [UnidentifiedBinary]") && e.contains("the tool): runner_commit = \"unidentified\""), "{e}");
    eprintln!("NOT TESTED: the run after its first freeze needs a build with GAMMALOOP_ID (a full commit)");
}

/// What no operations value may move.
#[derive(Debug, Clone, PartialEq)]
struct Identity {
    manifest: String,
    /// Unit id -> (the input hash of its chunk, the input hash of its heavy-lane item).
    hashes: BTreeMap<String, (String, String)>,
    proofs: BTreeMap<String, Proof>,
    /// Unit id -> its work directory relative to the run directory.
    work: BTreeMap<String, PathBuf>,
}

#[derive(Clone, Copy, PartialEq)]
enum Route {
    Component,
    Multiplet,
}

fn write(p: &Path, bytes: impl AsRef<[u8]>) -> PathBuf {
    std::fs::create_dir_all(p.parent().unwrap()).unwrap();
    std::fs::write(p, bytes).unwrap();
    p.to_path_buf()
}

/// The inputs of a route under `dir` (outside every run directory), by name. The multiplet plan's class `G_G`
/// counts 11 graphs (a chunk-packing boundary of the identity tests: two chunks), which is not what the generator
/// makes of the fixture model; an evaluation (`generated`) takes the generator's count (only the total is
/// checked, `ensure_dots`).
fn inputs_of(dir: &Path, route: Route, generated: bool) -> BTreeMap<String, PathBuf> {
    let mut m = BTreeMap::new();
    m.insert("engine".to_owned(), write(&dir.join("bin/engine"), "an engine\n"));
    m.insert("settings".to_owned(), write(&dir.join("settings.toml"), "[a]\nb = 1\n"));
    match route {
        Route::Component => {
            let rules = write(&dir.join("rules.json"), "{}\n");
            let sha = file_sha256(&rules).unwrap();
            let group = |id: &str, fields: [&str; 2], total: usize| {
                json!({"id": id, "n_point": 2, "ghost_number": 1, "stage": "1", "graphs": {"total": total},
                    "legs": fields.iter().map(|f| json!({"field": f, "particle": f})).collect::<Vec<_>>()})
            };
            let plan = json!({"format": PLAN_FORMAT, "order": 2, "model": {"sha256": sha},
                "chunk_rule": {"max_graphs_per_chunk": 10},
                "groups": [group("B_gh_B__B_gh_B", ["B", "gh_B"], 11), group("B_B__B_B", ["B", "B"], 10)]});
            m.insert("rules".to_owned(), rules);
            m.insert("plan".to_owned(), write(&dir.join("plan.json"), plan.to_string()));
        }
        Route::Multiplet => {
            let text = std::fs::read_to_string(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../feynkit-renorm/tests/fixtures/index_model/sm_colour_sector.json"
            ))
            .unwrap();
            let rules = write(&dir.join("rules.json"), &text);
            let model: Value = serde_json::from_str(&text).unwrap();
            let index = feynkit_renorm::index_model::model_fingerprint(&model).expect("an index-model block");
            let fk = feynkit_model::Model::from_json(&text)
                .unwrap_or_else(|e| panic!("{e}"))
                .fingerprint()
                .to_string();
            // the rank table of the model's own rows, in the row form "default"
            let rows: Vec<Value> = model["extensions"]["hepkit_renorm"]["index_model"]["rules"]
                .as_object()
                .unwrap()
                .iter()
                .map(|(name, r)| json!({"rule": name, "rows": {"default": r["rows"].as_array().unwrap().len()}}))
                .collect();
            let rank = write(&dir.join("rank_table.json"), json!({"layouts": {"multiplet": {"rules": rows}}}).to_string());
            let dot = write(&dir.join("dot/class_bases.jsonl"), "");
            let class = |fields: [&str; 2], one: usize, two: usize| Plan3Class {
                id: fields.join("_"),
                class_fields: fields.iter().map(|f| (*f).to_owned()).collect(),
                ghost_number: 0,
                field_kinds: BTreeMap::from([("vector".to_owned(), 2)]),
                stage: Some("1".into()),
                legs: fields
                    .iter()
                    .enumerate()
                    .map(|(k, f)| PlanLeg {
                        leg: k as u32 + 1,
                        field: (*f).to_owned(),
                        particle: (*f).to_owned(),
                        antiparticle: false,
                        slots: vec![],
                    })
                    .collect(),
                graphs: Some(BTreeMap::from([(1, one), (2, two)])),
                basis: None,
                status: Some(ClassStatus::Generated),
                proof: None,
                refusal: None,
                before: None,
            };
            // the class with the number of graphs that the generator makes of it: more than one chunk of ten
            let counted = |mut c: Plan3Class| {
                let (scheme, generator) = super::load_generator(&rules).unwrap();
                let GroupCount::Counted { per_loops, .. } = count_class(&generator, &scheme, 2, &c, VertexCut::Uncut) else {
                    panic!("{}", c.id)
                };
                assert!(per_loops.values().sum::<usize>() > 10, "{}: {per_loops:?}", c.id);
                c.graphs = Some(per_loops);
                c
            };
            let plan = Plan3 {
                header: Plan3Header {
                    generated_utc: "2026-12-07T00:00:00Z".into(),
                    order: 2,
                    model_name: "sm_colour_sector".into(),
                    model_sha256: file_sha256(&rules).unwrap(),
                    model_fingerprint: fk,
                    index_model_sha256: index,
                    port_model: "sm_colour_sector".into(),
                    tool_commit: "c".into(),
                    tool_binary_sha256: "b".into(),
                    max_graphs_per_chunk: 10,
                    stages: Value::Null,
                    class_bases_sha256: Some(file_sha256(&dot).unwrap()),
                    stage_scope: Default::default(),
                    model_admission_sha256: None,
                    vertex_cut: Default::default(),
                },
                classes: vec![
                    if generated { counted(class(["G", "G"], 0, 0)) } else { class(["G", "G"], 3, 8) },
                    class(["G", "gh_G"], 0, 10),
                ],
            };
            m.insert("rules".to_owned(), rules);
            m.insert("plan".to_owned(), write(&dir.join("plan.json"), plan.to_json().to_string()));
            m.insert("rank_table".to_owned(), rank);
            m.insert("dot_only".to_owned(), dot);
            m.insert("contract_tool".to_owned(), write(&dir.join("bin/tool"), "a tool\n"));
        }
    }
    m
}

/// [`inputs_of`] for planning only.
fn inputs(dir: &Path, route: Route) -> BTreeMap<String, PathBuf> {
    inputs_of(dir, route, false)
}

fn science(inputs: &BTreeMap<String, PathBuf>, route: Route, backend_extra: &str) -> Science {
    let mut text = String::from(
        "[run]\nname = \"groups\"\ntarget_chunk_s = 60.0\nmax_units_per_chunk = 1\n\
         [predictions]\nunknown_rss_mb = 4000.0\n[inputs]\n",
    );
    for (k, p) in inputs {
        text.push_str(&format!("{k} = {:?}\n", p.display().to_string()));
    }
    text.push_str(
        "[backend]\nname = \"groups\"\norder = 2\nmax_graphs_per_chunk = 10\nassumed_s_per_graph = 2.0\n\
         engine_options = [\"--loop-momentum-rule\", \"on\"]\n",
    );
    if route == Route::Multiplet {
        text.push_str("row_form = \"default\"\n");
    }
    text.push_str(backend_extra);
    Science::parse(&text).unwrap()
}

/// The site: the worker program a small file named by `workers.command` (its digest is the proofs'; the runner's
/// own executable, this test binary, is large and would be hashed by every cold plan).
fn worker_site(root: &Path, name: &str) -> Site {
    let mut s = Site::default();
    s.workers.command = vec![write(&root.join(name), format!("a worker program: {name}\n")).display().to_string()];
    s
}

fn operations() -> Operations {
    let mut o = Operations::parse(
        "[workers]\nper_node = 2\nnuma = \"off\"\n[stop_rule]\noff = \"the projection test\"\n\
         [admission]\nunknown_rss_mb = 4000.0\n",
    )
    .unwrap();
    o.limits.node_mem_mb = 100_000.0;
    // not the default: every cold plan asserts that the opened worker carries the configured wall limit
    o.limits.engine_wall_limit_s = 6000.0;
    o
}

/// The runner's identifiers as `multiplet::multiplet_identity` takes them (this test binary's sha256 and its build's
/// commit), computed once per test: the binary is several GB, and the back-end hashes it again in every plan and
/// every worker it opens on the multiplet route.
fn runner() -> (String, String) {
    static RUNNER: std::sync::OnceLock<(String, String)> = std::sync::OnceLock::new();
    RUNNER
        .get_or_init(|| {
            (
                file_sha256(Path::new("/proc/self/exe")).unwrap(),
                feynkit_renorm::build_identity::build_commit().to_owned(),
            )
        })
        .clone()
}

/// Plans the groups phase cold in the fresh run directory `run` from `config` and opens the worker of its route.
fn identity(run: &Path, config: &str, route: Route) -> Identity {
    std::fs::create_dir_all(run).unwrap();
    std::fs::write(run.join("config.toml"), config).unwrap();
    let cfg = RunConfig::load(run).unwrap();
    let layout = Layout::new(run);
    let inputs = cfg.resolved_inputs(run);
    if route == Route::Multiplet {
        // frozen before the first plan (the runner, this test binary, need not be an identified build); the same
        // identifiers as `multiplet_identity`, with the runner's computed once per test (`runner`)
        let now = crate::multiplet::multiplet_identity_of_runner(&inputs, "default", || Ok(runner())).unwrap();
        std::fs::write(super::frozen_path(run), serde_json::to_string_pretty(&now).unwrap()).unwrap();
    }
    let backend: Box<dyn Backend> = GroupsFactory.create(&cfg.backend, run).unwrap();
    let science = cfg.projection(backend.as_ref()).unwrap();
    let (build, base) = gammaloop_renorm::driver::run_build(backend.as_ref(), &cfg, &science).unwrap();
    let phases = backend.phases().unwrap();
    let phase = &phases[0];
    let shas = input_shas(&inputs).unwrap();
    let m = gammaloop_renorm::driver::plan_manifest(backend.as_ref(), &cfg, &layout, phase, &inputs, &build, &science, 0)
        .unwrap();
    let science_text = science.text.clone();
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
    let groups = Groups {
        cfg: toml::Value::Table(cfg.backend.clone()).try_into().unwrap(),
    };
    let wctx = WorkerContext {
        run_dir: run,
        node: 0,
        worker: 0,
        order: phase.order,
        model: None,
        inputs: &inputs,
        engine_wall_limit_s: cfg.limits.engine_wall_limit_s,
        engine_second_wall_limit_s: 0.0,
        engine_rss_guard_mb: 0.0,
    };
    let opened = groups.open_typed(&wctx).unwrap();
    let (wall, options) = match &opened {
        OpenedWorker::Component(w) => (w.wall_limit_s, w.options.clone()),
        OpenedWorker::Multiplet(w) => (w.wall_limit_s, w.options.clone()),
    };
    assert_eq!(wall, cfg.limits.engine_wall_limit_s, "the wall limit reaches the worker");
    assert!(!options.iter().any(|o| o.contains("wall-limit")), "{options:?}");
    let mut id = Identity {
        manifest: std::fs::read_to_string(layout.manifest(&phase.id)).unwrap(),
        hashes: BTreeMap::new(),
        proofs: BTreeMap::from([
            ("driver".to_owned(), base.clone()),
            (
                "worker".to_owned(),
                gammaloop_renorm::worker::own_proof(backend.as_ref(), &science, base.exe_sha256.clone()),
            ),
        ]),
        work: BTreeMap::new(),
    };
    assert!(m.chunks.len() >= 3, "{}", id.manifest);
    for c in &m.chunks {
        let u = &c.units[0];
        let normal = input_hash(&c.id, &build, &science_text, &c.units, &shas).unwrap();
        id.hashes.insert(u.id.clone(), (normal, ctx.unit_hash(u).unwrap()));
        id.proofs.insert(format!("normal {}", c.id), ctx.expected_proof(&c.units));
        id.proofs.insert(format!("heavy {}", u.id), ctx.expected_proof(std::slice::from_ref(u)));
        let p: super::Payload = serde_json::from_value(u.payload.clone()).unwrap();
        // the chunk's graphs: a fixed stand-in list (the generator is not run), through the very construction and
        // identifiers the evaluation uses (`work_path`: the list's sha256, the digest, the path)
        let ids: Vec<String> = (p.first..p.end).map(|i| format!("{}#g{i}", p.group)).collect();
        let work = match &opened {
            OpenedWorker::Component(w) => w.work_path(&p, &ids).unwrap().0,
            OpenedWorker::Multiplet(w) => w.work_path(&p, &ids).0,
        };
        id.work.insert(u.id.clone(), work.strip_prefix(run).unwrap().to_path_buf());
    }
    id
}

type Change = (&'static str, Box<dyn Fn(&mut Operations)>);

fn ch(key: &'static str, f: impl Fn(&mut Operations) + 'static) -> Change {
    (key, Box::new(f))
}

/// Each operations value moved away from the base, by its key.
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
            o.limits.pilot_median_s.insert("2pt-gh1".into(), 15.0);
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
            o.stop_rule.budget_s.insert("2pt-gh1".into(), 30.0);
        }),
        ch("stop_rule.min_fraction", |o| o.stop_rule.min_fraction = 0.5),
        ch("stop_rule.tolerance", |o| o.stop_rule.tolerance = 0.7),
        ch("stop_rule.off", |o| o.stop_rule.off = None),
        ch("stop_rule.exempt", |o| {
            o.stop_rule.exempt.insert("2pt-gh0".into(), "a reason".into());
        }),
        ch("admission.rss_margin", |o| o.admission.rss_margin = 3.0),
        ch("admission.unknown_rss_mb", |o| o.admission.unknown_rss_mb = 9000.0),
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

/// The wall limit alone, changed: nothing moves, and the opened worker carries each configured value (`identity`
/// asserts it). The quick check of the default suite; [`every_operations_change_leaves_the_identity`] changes every
/// operations key.
fn the_wall_limit_moves_nothing_but_the_engines_line(route: Route) {
    let root = tempfile::tempdir().unwrap();
    let ins = inputs(&root.path().join("inputs"), route);
    let s = science(&ins, route, "");
    let site = worker_site(root.path(), "worker");
    let base = identity(&root.path().join("base"), &render(&s, &operations(), &site).unwrap(), route);
    let mut o = operations();
    o.limits.engine_wall_limit_s = 7200.0;
    let id = identity(&root.path().join("wall"), &render(&s, &o, &site).unwrap(), route);
    assert_eq!(id, base, "the wall limit moved the plan, a hash, a proof or a work path");
}

/// Every operations key changed in turn: nothing moves.
fn every_operations_change_leaves_the_identity(route: Route) {
    let root = tempfile::tempdir().unwrap();
    let ins = inputs(&root.path().join("inputs"), route);
    let s = science(&ins, route, "");
    let site = worker_site(root.path(), "worker");
    let base = identity(&root.path().join("base"), &render(&s, &operations(), &site).unwrap(), route);
    // the boundary is real: a group of 11 graphs in two chunks, one of 10 in one
    assert_eq!(base.hashes.len(), 3, "{}", base.manifest);
    // a fresh plan of the same configuration is the same (the plan is cold, from bytes)
    let again = identity(&root.path().join("again"), &render(&s, &operations(), &site).unwrap(), route);
    assert_eq!(again, base);
    let list = changes();
    let v = toml::Value::try_from(operations()).unwrap();
    let mut keys: std::collections::BTreeSet<String> = v
        .as_table()
        .unwrap()
        .iter()
        .flat_map(|(s, t)| t.as_table().unwrap().keys().map(move |k| format!("{s}.{k}")))
        .collect();
    keys.insert("stop_rule.off".into());
    assert_eq!(
        list.iter().map(|(k, _)| (*k).to_owned()).collect::<std::collections::BTreeSet<_>>(),
        keys,
        "an operations key without its change"
    );
    for (i, (key, change)) in list.iter().enumerate() {
        let mut o = operations();
        change(&mut o);
        let text = render(&s, &o, &site).unwrap_or_else(|e| panic!("{key}: {e:#}"));
        let id = identity(&root.path().join(format!("op{i}")), &text, route);
        assert_eq!(id, base, "{key} moved the plan, a hash, a proof or a work path");
    }
}

/// The positive controls: science moves the plan, the hashes or the work paths.
fn every_science_change_moves_the_identity(route: Route) {
    let root = tempfile::tempdir().unwrap();
    let ins = inputs(&root.path().join("inputs"), route);
    let site = worker_site(root.path(), "worker");
    let o = operations();
    let base = identity(&root.path().join("base"), &render(&science(&ins, route, ""), &o, &site).unwrap(), route);
    // a science input file (the engine's settings): the hashes and the work paths, the manifest's plan hash
    std::fs::write(&ins["settings"], "[a]\nb = 2\n").unwrap();
    let input = identity(&root.path().join("input"), &render(&science(&ins, route, ""), &o, &site).unwrap(), route);
    std::fs::write(&ins["settings"], "[a]\nb = 1\n").unwrap();
    assert_ne!(input.hashes, base.hashes);
    assert_ne!(input.manifest, base.manifest);
    assert_ne!(input.work, base.work);
    // the plan's sealed estimates
    let per_graph = science(&ins, route, "").backend.get("assumed_s_per_graph").cloned();
    assert_eq!(per_graph, Some(toml::Value::Float(2.0)));
    let mut x = science(&ins, route, "");
    x.backend.insert("assumed_s_per_graph".into(), toml::Value::Float(3.0));
    let est = identity(&root.path().join("per_graph"), &render(&x, &o, &site).unwrap(), route);
    assert_ne!(est.manifest, base.manifest);
    let mut x = science(&ins, route, "");
    x.predictions.unknown_rss_mb = 5000.0;
    let est = identity(&root.path().join("unknown"), &render(&x, &o, &site).unwrap(), route);
    assert_ne!(est.manifest, base.manifest);
    assert_ne!(est.hashes, base.hashes);
    // the engine's science options: the work paths
    let mut x = science(&ins, route, "");
    x.backend.insert(
        "engine_options".into(),
        toml::Value::Array(vec!["--loop-momentum-rule".into(), "off".into()]),
    );
    let opts = identity(&root.path().join("options"), &render(&x, &o, &site).unwrap(), route);
    assert_ne!(opts.work, base.work);
    assert_ne!(opts.hashes, base.hashes);
}

/// Of the site, only the worker program enters, and only by its sha256 (the proofs' `exe_sha256`, the build string
/// of the plan hash and of the input hashes); env, pass_env and numactl enter nothing.
fn the_site_enters_only_by_the_worker_program(route: Route) {
    let root = tempfile::tempdir().unwrap();
    let ins = inputs(&root.path().join("inputs"), route);
    let s = science(&ins, route, "");
    let o = operations();
    let base = identity(&root.path().join("base"), &render(&s, &o, &worker_site(root.path(), "worker")).unwrap(), route);
    let mut site = worker_site(root.path(), "worker");
    site.workers.env.insert("SOME_SETTING".into(), "1".into());
    site.workers.pass_env.push("ANOTHER".into());
    site.workers.numactl = "/opt/numactl".into();
    assert_eq!(identity(&root.path().join("env"), &render(&s, &o, &site).unwrap(), route), base);
    let site = worker_site(root.path(), "another-worker");
    let id = identity(&root.path().join("command"), &render(&s, &o, &site).unwrap(), route);
    let exe = base.proofs["driver"].exe_sha256.clone();
    // every proof (the driver's, the worker's own, every item's) differs in the program's digest and only there
    for (k, p) in &id.proofs {
        assert_ne!(p.exe_sha256, exe, "{k}");
        let mut q = p.clone();
        q.exe_sha256 = exe.clone();
        assert_eq!(&q, &base.proofs[k], "{k}");
    }
    let body = |m: &str| m.split_once('\n').unwrap().1.to_owned();
    assert_eq!(body(&id.manifest), body(&base.manifest));
    assert_eq!(id.work, base.work);
    assert_eq!(id.hashes.keys().collect::<Vec<_>>(), base.hashes.keys().collect::<Vec<_>>());
    assert_ne!(id.hashes, base.hashes);
}

#[test]
fn component_route_no_operations_value_moves_the_identity() {
    every_operations_change_leaves_the_identity(Route::Component);
}

#[test]
fn component_route_the_wall_limit_moves_nothing_but_the_engines_line() {
    the_wall_limit_moves_nothing_but_the_engines_line(Route::Component);
}

#[test]
fn multiplet_route_the_wall_limit_moves_nothing_but_the_engines_line() {
    the_wall_limit_moves_nothing_but_the_engines_line(Route::Multiplet);
}

/// The multiplet route's tests but the wall limit's, excluded from the default suite (profile `test_gammaloop`'s
/// default filter skips `slow::`): on that route every cold plan and every opened worker hash the runner, this
/// multi-GB test binary (`multiplet::check_frozen`), about a minute per cold plan here (the operations test makes 36).
/// Run explicitly: `-E 'test(/projection_tests::slow::/)'` with `--ignore-default-filter`.
mod slow {
    use super::*;

    #[test]
    fn multiplet_route_no_operations_value_moves_the_identity() {
        every_operations_change_leaves_the_identity(Route::Multiplet);
    }

    #[test]
    fn multiplet_route_a_science_change_moves_the_identity() {
        every_science_change_moves_the_identity(Route::Multiplet);
    }

    #[test]
    fn multiplet_route_the_site_enters_only_by_the_worker_program() {
        the_site_enters_only_by_the_worker_program(Route::Multiplet);
    }
}

#[test]
fn component_route_a_science_change_moves_the_identity() {
    every_science_change_moves_the_identity(Route::Component);
}

#[test]
fn component_route_the_site_enters_only_by_the_worker_program() {
    the_site_enters_only_by_the_worker_program(Route::Component);
}

/// The text of the `[backend]` table alone is gone from the forest crate, and every site that hashed it
/// (groups_gate.rs 1, groups_status.rs 6) takes the science.
#[test]
fn every_former_site_of_the_forest_takes_the_science_text() {
    let gone = [concat!("backend", "_text"), concat!("backend", "_sha256")];
    for (file, text, sites) in [
        ("groups_gate.rs", include_str!("../groups_gate.rs"), 1),
        ("groups_status.rs", include_str!("../groups_status.rs"), 6),
        ("groups.rs", include_str!("../groups.rs"), 0),
        ("multiplet.rs", include_str!("../multiplet.rs"), 0),
    ] {
        for g in gone {
            assert!(!text.contains(g), "{file} still names {g}");
        }
        let n = text.matches("science").count();
        assert!(n >= sites, "{file}: {n} uses of the science, {sites} former sites");
    }
    // the engine's wall limit is not among the science's options anywhere in the default
    assert!(!super::default_options().iter().any(|o| o.contains("wall-limit")));
}

/// The FINAL science text (the text every identity takes, `Science::text`) of a configuration whose `[backend]` is
/// `table_text` (default run, inputs and predictions) and the back-end's science value.
fn final_text(factory: &dyn gammaloop_renorm::backend::BackendFactory, table_text: &str) -> (String, toml::Value) {
    let table: toml::Table = toml::from_str(table_text).unwrap_or_else(|e| panic!("{e}\n{table_text}"));
    let backend = factory.create(&table, Path::new("/r")).unwrap_or_else(|e| panic!("{e:#}\n{table_text}"));
    let mut sc = Science::parse("[backend]\nname = \"x\"\n").unwrap();
    sc.backend = table;
    let value = backend.science().unwrap();
    (sc.text(&value).unwrap(), value)
}

/// One single-field control per member of a back-end's science: each group holds a valid base (one `key = value`
/// line per top-level member) and its changes; each change replaces the ONE line of its member (`label`) by `line`,
/// and the FINAL science text must differ from its base's. The labels of all groups together must be the member
/// paths of the bases' science values (plus the members a factory fixes, `fixed`). Returns the first base's science
/// value.
fn controls(
    factory: &dyn gammaloop_renorm::backend::BackendFactory,
    groups: &[(&str, &[(&str, &str)])],
    fixed: &[&str],
) -> toml::Value {
    let mut named: std::collections::BTreeSet<String> = fixed.iter().map(|s| (*s).to_owned()).collect();
    let mut members = std::collections::BTreeSet::new();
    let mut first = None;
    for (base, changes) in groups {
        let (base_text, base_v) = final_text(factory, base);
        members.extend(gammaloop_renorm::backend::science_member_paths(&base_v));
        first.get_or_insert(base_v);
        for (label, line) in *changes {
            let n = base.lines().filter(|l| l.starts_with(&format!("{label} ="))).count();
            assert!(n <= 1, "{label}: one line of the base");
            let text: String = base
                .lines()
                .filter(|l| !l.starts_with(&format!("{label} =")))
                .map(|l| format!("{l}\n"))
                .chain(std::iter::once(format!("{line}\n")))
                .collect();
            assert_ne!(final_text(factory, &text).0, base_text, "{label}: no change of the science text");
            named.insert((*label).to_owned());
        }
    }
    assert_eq!(named, members, "a member without its control");
    first.unwrap()
}

#[test]
fn every_member_of_the_groups_science_is_a_single_field_control() {
    let base = "name = \"groups\"\norder = 2\nmax_graphs_per_chunk = 10\ngroups = [\"G1\"]\nselection_reason = \"a test\"\n\
                engine_options = [\"--loop-momentum-rule\", \"on\"]\nassumed_s_per_graph = 5.0\nrow_form = \"default\"\n";
    controls(
        &GroupsFactory,
        &[(
            base,
            &[
                ("order", "order = 3"),
                ("max_graphs_per_chunk", "max_graphs_per_chunk = 11"),
                ("groups", "groups = [\"G2\"]"),
                ("selection_reason", "selection_reason = \"another\""),
                ("engine_options", "engine_options = [\"--loop-momentum-rule\", \"off\"]"),
                ("assumed_s_per_graph", "assumed_s_per_graph = 6.0"),
                ("row_form", "row_form = \"basis\""),
            ],
        )],
        &["name"],
    );
    // canonical: an integer spelling, options in another order and a count spelled otherwise (the order is stated:
    // it has no default since exact-int guard 3)
    let same = "name = \"groups\"\norder = 2\nmax_graphs_per_chunk = 10\ngroups = [\"G1\"]\nselection_reason = \"a test\"\n\
                engine_options = [\"--loop-momentum-rule\", \"on\"]\nassumed_s_per_graph = 5\nrow_form = \"default\"\n";
    assert_eq!(final_text(&GroupsFactory, same).0, final_text(&GroupsFactory, base).0);
}

#[test]
fn every_member_of_the_forest_science_is_a_single_field_control() {
    // the factory couples the class list and its reason (a subset needs one, another list has none): two bases,
    // each change ONE field (the enumeration against the input list, both without a reason)
    let enumeration = "name = \"forest\"\nmax_split_gammas = 12\nloop_momentum_rule = true\npredicted_s = 5.0\n\
                       predicted_rss_mb = 500.0\nport_model = \"sm_one_family\"\nclass_list = \"enumeration\"\n";
    let subset = enumeration.replace("class_list = \"enumeration\"\n", "class_list = \"subset\"\nsubset_reason = \"r\"\n");
    controls(
        &crate::backend::ForestFactory,
        &[
            (
                enumeration,
                &[
                    ("max_split_gammas", "max_split_gammas = 13"),
                    ("loop_momentum_rule", "loop_momentum_rule = false"),
                    ("predicted_s", "predicted_s = 6.0"),
                    ("predicted_rss_mb", "predicted_rss_mb = 600.0"),
                    ("port_model", "port_model = \"toy_flavour\""),
                    ("class_list", "class_list = \"input\""),
                ],
            ),
            (subset.as_str(), &[("subset_reason", "subset_reason = \"another\"")]),
        ],
        &["name"],
    );
    let same = enumeration.replace("predicted_s = 5.0", "predicted_s = 5").replace("predicted_rss_mb = 500.0", "predicted_rss_mb = 500");
    assert_eq!(final_text(&crate::backend::ForestFactory, &same).0, final_text(&crate::backend::ForestFactory, enumeration).0);
}

#[test]
fn every_member_of_the_order_step_science_is_a_single_field_control() {
    // the factory couples the selection, its ghost lists and its reason (an enumeration takes none): two bases, each
    // change ONE field (the enumeration against a subset with empty ghost lists and no reason)
    let enumeration = "name = \"order-step\"\nport_model = \"sm_one_family\"\norder = 2\ntarget = 3\n\
                       selection = \"enumeration\"\ngenerator_commit = \"c1\"\n";
    let subset = enumeration.replace(
        "selection = \"enumeration\"\n",
        "selection = \"subset\"\nghost0 = [\"a\"]\nghost1 = [\"b\"]\nsubset_reason = \"r\"\n",
    );
    controls(
        &crate::order_step::OrderStepFactory,
        &[
            (
                enumeration,
                &[
                    ("port_model", "port_model = \"toy_flavour\""),
                    ("order", "order = 3"),
                    ("target", "target = 4"),
                    ("selection", "selection = \"subset\""),
                    ("generator_commit", "generator_commit = \"c2\""),
                ],
            ),
            (
                subset.as_str(),
                &[
                    ("ghost0", "ghost0 = [\"a2\"]"),
                    ("ghost1", "ghost1 = [\"b2\"]"),
                    ("subset_reason", "subset_reason = \"r2\""),
                ],
            ),
        ],
        &["name"],
    );
}

/// The engine's science options are the canonical tokens of the closed table; every other flag, a value with
/// white space, a path separator or a leading dash, a flag twice or a flag glued to its value is refused by name
/// at the factory; the command line holds each token whole.
#[test]
fn the_engine_options_are_the_closed_tables_canonical_tokens() {
    let s = |v: &[&str]| super::science_options(&v.iter().map(|x| (*x).to_owned()).collect::<Vec<_>>());
    assert_eq!(
        s(&["--loop-momentum-rule", "on", "--alias-loop-coefficients", "on"]).unwrap(),
        ["--alias-loop-coefficients", "on", "--loop-momentum-rule", "on"]
    );
    assert_eq!(
        s(&["--max-split-gammas", "007", "--symbolic-couplings", "--record-level", "none"]).unwrap(),
        ["--max-split-gammas", "7", "--record-level", "none", "--symbolic-couplings"]
    );
    for (flag, kind, _) in super::SCIENCE_OPTIONS {
        let v = match kind {
            super::OptionKind::Flag => vec![flag],
            super::OptionKind::OnOff => vec![flag, "off"],
            super::OptionKind::U32 | super::OptionKind::Usize => vec![flag, "3"],
            super::OptionKind::OneOf(list) => vec![flag, list[0]],
        };
        assert!(s(&v).is_ok(), "{flag}");
    }
    for (bad, why) in [
        (vec!["--wall-limit", "60"], "engine_wall_limit_s"),
        (vec![" --wall-limit 60"], "not in the closed table"),
        (vec!["--loop-momentum-rule", "on", "--wall-limit=60"], "engine_wall_limit_s"),
        (vec!["--loop-momentum-rule=on"], "two tokens"),
        (vec!["--workflow-trace", "trace.json"], "destination"),
        (vec!["--workflow-dump", "g", "dir"], "destination"),
        (vec!["--records", "r.jsonl"], "the back-end sets it"),
        (vec!["-a"], "no run of the runner"),
        (vec!["--max-split-gammas", "a/b"], "path separator"),
        (vec!["--max-split-gammas", "-1"], "leading dash"),
        (vec!["--max-split-gammas", "1 2"], "white space"),
        (vec!["--max-split-gammas", "x"], "not a value"),
        (vec!["--record-level", "all"], "not a value"),
        (vec!["--loop-momentum-rule"], "needs a value"),
        (vec!["--loop-momentum-rule", "on", "--loop-momentum-rule", "off"], "twice"),
    ] {
        let e = format!("{:#}", s(&bad).unwrap_err());
        assert!(e.contains(why), "{bad:?}: {e}");
        let table: toml::Table = toml::from_str(&format!(
            "name = \"groups\"\norder = 2\nmax_graphs_per_chunk = 5\nengine_options = {}\n",
            toml::Value::try_from(&bad).unwrap()
        ))
        .unwrap();
        assert!(GroupsFactory.create(&table, Path::new("/r")).is_err(), "{bad:?}");
    }
    // the rendering: the engine reads a command-file line with `shlex::split` (gammaloop-api, command_parser.rs);
    // every canonical token is a word of [A-Za-z0-9-] (no white space, quote or backslash), so each is ONE argument
    // of the engine, in the order of the canonical list, and the runner's `--wall-limit` follows as two of its own
    let all: Vec<String> = super::SCIENCE_OPTIONS
        .iter()
        .flat_map(|(flag, kind, _)| match kind {
            super::OptionKind::Flag => vec![*flag],
            super::OptionKind::OnOff => vec![*flag, "on"],
            super::OptionKind::U32 | super::OptionKind::Usize => vec![*flag, "12"],
            super::OptionKind::OneOf(list) => vec![*flag, list[list.len() - 1]],
        })
        .map(str::to_owned)
        .collect();
    let tokens = super::science_options(&all).unwrap();
    assert!(tokens.iter().all(|t| !t.is_empty() && t.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'-')));
    let p = PathBuf::from("/x");
    let run = super::EngineRun {
        run_dir: &p,
        engine: &p,
        model: Path::new("/m.json"),
        settings: Path::new("/s.toml"),
        options: &tokens,
        wall_limit_s: 60.0,
        work: Path::new("/w"),
        dots: Path::new("/w/dots"),
        order: 2,
        unit: "u",
        group: "g",
        chunk: 0,
        chunks: 1,
        graphs: 1,
        role: "engine",
        ledger: p.clone(),
        rss_guard_bytes: None,
        prefix: vec![],
        group_record: true,
    };
    let v: toml::Value = toml::from_str(&run.commands()).unwrap();
    let line = v["commands"][3].as_str().unwrap().to_owned();
    let words: Vec<&str> = line.split_whitespace().collect();
    let at = words.iter().position(|w| *w == "--resume").unwrap() + 1;
    assert_eq!(words[at..at + tokens.len()], tokens.iter().map(String::as_str).collect::<Vec<_>>()[..], "{line}");
    assert_eq!(words[at + tokens.len()..at + tokens.len() + 2], ["--wall-limit", "60"], "{line}");
}

/// The closed table carries the ENGINE'S types and omitted meanings. An unconditional default (`--depth-margin 0`,
/// `--record-level elements`) has ONE text whether omitted or given, in the tokens and in the back-end's science;
/// an inherited setting keeps "omitted" as a value of its own, so the settings' code default given explicitly is
/// ANOTHER text (two texts, stated); `--depth-margin` is the engine's `u32`: 4294967295 accepted, 4294967296
/// refused at the factory; `--max-split-gammas` its `usize`.
#[test]
fn the_engine_options_carry_the_engines_types_and_omitted_meanings() {
    let s = |v: &[&str]| super::science_options(&v.iter().map(|x| (*x).to_owned()).collect::<Vec<_>>());
    let science = |options: &str| -> toml::Value {
        let table: toml::Table = toml::from_str(&format!(
            "name = \"groups\"\norder = 2\nmax_graphs_per_chunk = 5\nengine_options = {options}\n"
        ))
        .unwrap();
        GroupsFactory.create(&table, Path::new("/r")).unwrap_or_else(|e| panic!("{e:#}")).science().unwrap()
    };
    let none: Vec<String> = Vec::new();
    // one text: an unconditional default omitted or given
    assert_eq!(s(&["--depth-margin", "0"]).unwrap(), none);
    assert_eq!(s(&["--depth-margin", "000"]).unwrap(), none);
    assert_eq!(s(&["--record-level", "elements"]).unwrap(), none);
    assert_eq!(science("[\"--depth-margin\", \"0\", \"--record-level\", \"elements\"]"), science("[]"));
    assert_ne!(science("[\"--depth-margin\", \"1\"]"), science("[]"));
    // two texts: an inherited setting omitted against the settings' code default given
    for given in [
        ["--max-split-gammas", "12"],
        ["--loop-momentum-rule", "off"],
        ["--alias-loop-coefficients", "off"],
        ["--open-slot-threshold", "5"],
    ] {
        assert_eq!(s(&given).unwrap(), given, "{given:?}");
        assert_ne!(science(&toml::Value::try_from(given).unwrap().to_string()), science("[]"), "{given:?}");
    }
    // the runner's own expansion when the whole key is absent is kept (not the empty list)
    let absent: toml::Table = toml::from_str("name = \"groups\"\norder = 2\nmax_graphs_per_chunk = 5\n").unwrap();
    let absent = GroupsFactory.create(&absent, Path::new("/r")).unwrap().science().unwrap();
    assert_eq!(absent, science("[\"--loop-momentum-rule\", \"on\", \"--alias-loop-coefficients\", \"on\"]"));
    assert_ne!(absent, science("[]"));
    // the engine's types: u32 and usize
    assert_eq!(s(&["--depth-margin", "4294967295"]).unwrap(), ["--depth-margin", "4294967295"]);
    for bad in [["--depth-margin", "4294967296"], ["--max-split-gammas", "18446744073709551616"]] {
        let e = format!("{:#}", s(&bad).unwrap_err());
        assert!(e.contains("is not a value of"), "{bad:?}: {e}");
        let table: toml::Table = toml::from_str(&format!(
            "name = \"groups\"\norder = 2\nmax_graphs_per_chunk = 5\nengine_options = {}\n",
            toml::Value::try_from(bad).unwrap()
        ))
        .unwrap();
        assert!(GroupsFactory.create(&table, Path::new("/r")).is_err(), "{bad:?}");
    }
    assert_eq!(s(&["--max-split-gammas", "18446744073709551615"]).unwrap(), ["--max-split-gammas", "18446744073709551615"]);
}

/// THE mapping of a chunk's engine records for both routes. Only every graph `ok` with the engine's exit 0 is
/// complete; everything else is a FAILURE with the observed cause, never a result: a refusal by name, an evaluation
/// that failed, a graph timed out, a graph without a record, a status the runner does not know, every graph ok but
/// the engine ended abnormally.
#[test]
fn every_negative_engine_outcome_is_a_failure_with_its_cause() {
    use super::chunk_outcome;
    let ids = vec!["g1".to_owned(), "g2".to_owned()];
    let rec = |s2: &str| {
        BTreeMap::from([
            ("g1".to_owned(), json!({"status": "ok"})),
            ("g2".to_owned(), json!({"status": s2, "error": "why", "refusal": "SplitLimit"})),
        ])
    };
    assert_eq!(chunk_outcome("G", 0, &ids, &rec("ok"), "e", true), Ok(()));
    for status in ["refused", "failed", "timed_out", "something new"] {
        let cause = chunk_outcome("G", 0, &ids, &rec(status), "engine rc Some(0)", true).unwrap_err();
        assert!(
            cause.contains("graph g2") && cause.contains(status) && cause.contains("SplitLimit: why")
                && cause.contains("engine rc Some(0)"),
            "{status}: {cause}"
        );
    }
    let mut none = rec("ok");
    none.remove("g2");
    assert!(chunk_outcome("G", 0, &ids, &none, "e", true).unwrap_err().contains("no record"));
    assert!(chunk_outcome("G", 0, &ids, &rec("ok"), "e", false).unwrap_err().contains("ended abnormally"));
    // fresh work: an earlier work directory is set aside with what it holds, never reused
    let d = tempfile::tempdir().unwrap();
    let work = write(&d.path().join("work/G/c0-abc/records.jsonl.journal"), "x\n").parent().unwrap().to_path_buf();
    let aside = super::fresh_work(&work).unwrap().unwrap();
    assert!(!work.exists() && aside.join("records.jsonl.journal").exists(), "{}", aside.display());
    assert_eq!(super::fresh_work(&work).unwrap(), None);
}

/// Opens the worker of `route` on a fresh run under `root` whose `engine` input is `engine` (bytes), the multiplet
/// route's identifiers frozen first; returns the run, the worker and the first unit of the plan.
fn open_route(
    root: &Path,
    route: Route,
    engine: Option<&str>,
) -> (PathBuf, Box<dyn gammaloop_renorm::backend::UnitEvaluator>, gammaloop_renorm::backend::UnitSpec) {
    open_route_with(root, route, engine, "")
}

/// [`open_route`] with `backend_extra` lines in the run's `[backend]` (run control's pins, frozen with the
/// identifiers as the back-end freezes them, `crate::multiplet::with_pins`; none: as before).
fn open_route_with(
    root: &Path,
    route: Route,
    engine: Option<&str>,
    backend_extra: &str,
) -> (PathBuf, Box<dyn gammaloop_renorm::backend::UnitEvaluator>, gammaloop_renorm::backend::UnitSpec) {
    let (run, w, units) = open_route_units(root, route, engine, backend_extra);
    (run, w, units[0].clone())
}

/// [`open_route_with`], returning EVERY unit of the plan (the manifest's chunks in order; the first is
/// [`open_route_with`]'s). A seeded run's partition is sealed before its identifiers are frozen, as the
/// back-end seals it (`seal_seed_partition_of`).
fn open_route_units(
    root: &Path,
    route: Route,
    engine: Option<&str>,
    backend_extra: &str,
) -> (PathBuf, Box<dyn gammaloop_renorm::backend::UnitEvaluator>, Vec<gammaloop_renorm::backend::UnitSpec>) {
    open_route_units_edited(root, route, engine, backend_extra, &|_| {})
}

/// [`open_route_units`] with the route's input files edited by `edit` before anything reads them (a plan stamped
/// with a stage scope, direct settings).
fn open_route_units_edited(
    root: &Path,
    route: Route,
    engine: Option<&str>,
    backend_extra: &str,
    edit: &dyn Fn(&BTreeMap<String, PathBuf>),
) -> (PathBuf, Box<dyn gammaloop_renorm::backend::UnitEvaluator>, Vec<gammaloop_renorm::backend::UnitSpec>) {
    let ins = inputs_of(&root.join("inputs"), route, true);
    edit(&ins);
    if let Some(script) = engine {
        use std::os::unix::fs::PermissionsExt;
        let e = &ins["engine"];
        std::fs::write(e, script).unwrap();
        std::fs::set_permissions(e, std::fs::Permissions::from_mode(0o755)).unwrap();
    }
    let run = root.join("run");
    std::fs::create_dir_all(&run).unwrap();
    std::fs::write(
        run.join("config.toml"),
        render(&science(&ins, route, backend_extra), &operations(), &worker_site(root, "worker")).unwrap(),
    )
    .unwrap();
    let cfg = RunConfig::load(&run).unwrap();
    let inputs = cfg.resolved_inputs(&run);
    if route == Route::Multiplet {
        let now = crate::multiplet::multiplet_identity_of_runner(&inputs, "default", || Ok(runner())).unwrap();
        let pins = crate::multiplet::RunPins::of_backend(&cfg.backend).unwrap();
        let gc: super::GroupsConfig = toml::Value::Table(cfg.backend.clone()).try_into().unwrap();
        super::seal_seed_partition_of(&run, &gc, &inputs).unwrap();
        if pins.vertex_cut == VertexCut::Counterterms {
            std::fs::write(super::checked_graphs_path(&run), graph_files(&run, &inputs)).unwrap();
        }
        let now = crate::multiplet::with_pins(now, &pins, &run).unwrap();
        // the PRODUCTION record (the engine's defaults; a control run's role key too), as a first freeze records
        // it: a seed source and a seeded run are admitted only with their switch binding
        let now = crate::multiplet::with_engine_switches(now, &effective_switches(&[]), &pins).unwrap();
        std::fs::write(super::frozen_path(&run), serde_json::to_string_pretty(&now).unwrap()).unwrap();
    }
    let backend: Box<dyn Backend> = GroupsFactory.create(&cfg.backend, &run).unwrap();
    let science = cfg.projection(backend.as_ref()).unwrap();
    let (build, _) = gammaloop_renorm::driver::run_build(backend.as_ref(), &cfg, &science).unwrap();
    let phases = backend.phases().unwrap();
    let layout = Layout::new(&run);
    let m = gammaloop_renorm::driver::plan_manifest(backend.as_ref(), &cfg, &layout, &phases[0], &inputs, &build, &science, 0)
        .unwrap();
    let units: Vec<gammaloop_renorm::backend::UnitSpec> = m.chunks.iter().flat_map(|c| c.units.iter().cloned()).collect();
    let w = GroupsFactory
        .create(&cfg.backend, &run)
        .unwrap()
        .open_worker(&WorkerContext {
            run_dir: &run,
            node: 0,
            worker: 0,
            order: phases[0].order,
            model: None,
            inputs: &inputs,
            engine_wall_limit_s: 1.0,
            engine_second_wall_limit_s: 0.0,
            engine_rss_guard_mb: 0.0,
        })
        .unwrap();
    (run, w, units)
}

/// The mapping of failures on both routes' workers, as far as they run without an engine: an evaluation that
/// cannot run (here the component route cannot load its model, the multiplet route cannot start its engine)
/// returns a FAILURE with its stage and the observed cause, never an outcome to store.
#[test]
fn a_worker_that_cannot_evaluate_returns_a_failure_with_its_stage() {
    for (route, stage) in [(Route::Component, "generation"), (Route::Multiplet, "engine")] {
        let root = tempfile::tempdir().unwrap();
        let (_run, mut w, unit) = open_route(root.path(), route, None);
        let f = w.evaluate(&unit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
        assert_eq!(f.stage, stage, "{f}");
        assert!(!f.cause.is_empty() && f.cause != "unknown", "{f}");
    }
}

/// A failure of the engine (as far as it can be made without an engine): an evaluation of a chunk DIED and left its
/// work directory (the engine's journal of charged starts and a partial records file, which the engine's `--resume`
/// would replay: after two charged starts it writes `failed` without evaluating). The next evaluation of the unit
/// in the same attempt starts the engine on FRESH work: the engine (a stand-in script, the multiplet route's real
/// `EngineRun`) finds no journal and no records in its directory, and the earlier directory is set aside whole, as
/// the evidence of the evaluation that died. What is NOT exercised: a real engine, its journal format and its count
/// of charged starts; a real kill of a worker (the death's files are planted). It also checks the work path from
/// the generator's REAL graph ids.
#[test]
fn after_a_death_the_next_evaluation_starts_the_engine_on_fresh_work() {
    let script = "#!/bin/sh\nif [ -e records.jsonl.journal ] || [ -e records.jsonl ]; then echo resumed > engine_saw; \
                  else echo fresh > engine_saw; fi\nexit 3\n";
    let root = tempfile::tempdir().unwrap();
    let (run, mut w, unit) = open_route(root.path(), Route::Multiplet, Some(script));
    let p: super::Payload = serde_json::from_value(unit.payload.clone()).unwrap();
    let group_dir = run.join("work").join(&p.group);
    let work_dirs = || -> Vec<PathBuf> {
        let mut v: Vec<PathBuf> = std::fs::read_dir(&group_dir).unwrap().map(|e| e.unwrap().path()).collect();
        v.sort();
        v
    };
    // the first evaluation: the engine starts on fresh work and fails (exit 3, no record): a failure, no result
    let f = w.evaluate(&unit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert_eq!(f.stage, "records", "{f}");
    let work = work_dirs().pop().unwrap();
    assert_eq!(std::fs::read_to_string(work.join("engine_saw")).unwrap(), "fresh\n");
    // the work path from the REAL graph ids of the generator's listing (the slice the evaluation takes) is the
    // directory the evaluation opened, and an operations value (the wall limit) does not move it
    let listing: super::DotListing =
        serde_json::from_str(&std::fs::read_to_string(super::dots_dir(&run, &p.group).join("graphs.json")).unwrap())
            .unwrap();
    let ids = listing.ids[p.first..p.end].to_vec();
    let cfg = RunConfig::load(&run).unwrap();
    let inputs = cfg.resolved_inputs(&run);
    let groups = Groups { cfg: toml::Value::Table(cfg.backend.clone()).try_into().unwrap() };
    for wall in [1.0, 7200.0] {
        let wctx = WorkerContext {
            run_dir: &run,
            node: 0,
            worker: 0,
            order: p.order,
            model: None,
            inputs: &inputs,
            engine_wall_limit_s: wall,
            engine_second_wall_limit_s: 0.0,
            engine_rss_guard_mb: 0.0,
        };
        let OpenedWorker::Multiplet(mw) = groups.open_typed(&wctx).unwrap() else { panic!("the multiplet route") };
        assert_eq!(mw.work_path(&p, &ids).0, work, "wall limit {wall}");
    }
    // a death leaves its journal (two charged starts) and a partial records file in the work directory
    std::fs::write(work.join("records.jsonl.journal"), "started g0\nstarted g0\n").unwrap();
    std::fs::write(work.join("records.jsonl"), "{\"graph\": \"g0\", \"status\": \"failed\"}\n").unwrap();
    std::fs::remove_file(work.join("engine_saw")).unwrap();
    // the second evaluation in the same attempt: fresh work, the earlier directory set aside whole
    let f = w.evaluate(&unit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert_eq!(f.stage, "records", "{f}");
    assert_eq!(std::fs::read_to_string(work.join("engine_saw")).unwrap(), "fresh\n", "the engine resumed");
    let aside: Vec<PathBuf> = work_dirs().into_iter().filter(|d| d != &work).collect();
    assert_eq!(aside.len(), 1, "{aside:?}");
    assert_eq!(std::fs::read_to_string(aside[0].join("records.jsonl.journal")).unwrap(), "started g0\nstarted g0\n");
}

/// Keeps the direct outputs of the unit `unit` of the source run `src` (its records, their journal whose terminal
/// finished line binds them, its usage; as the seed tests below) under `work/kept/<group>-<chunk>` and seals them in
/// a result file the source's own phase validation verifies ([`seal_source_result`]). The unit's graph list must be
/// generated.
fn keep_source_unit(src: &Path, unit: &gammaloop_renorm::backend::UnitSpec) {
    let p: super::Payload = serde_json::from_value(unit.payload.clone()).unwrap();
    let listing: super::DotListing =
        serde_json::from_str(&std::fs::read_to_string(super::dots_dir(src, &p.group).join("graphs.json")).unwrap())
            .unwrap();
    let ids = listing.ids[p.first..p.end].to_vec();
    let sha = |b: &[u8]| feynkit_renorm::group_graphs::sha256_hex(b);
    let work = format!("work/kept/{}-{}", p.group, p.chunk);
    let seed: String = ids.iter().map(|id| format!("{{\"graph\": {id:?}, \"kept\": true}}\n")).collect();
    let records_sha256 = file_sha256(&write(&src.join(&work).join("records.jsonl"), &seed)).unwrap();
    let journal = format!(
        "{{\"event\": \"begin\"}}\n{{\"event\": \"finished\", \"records_sha256\": {records_sha256:?}, \"records_bytes\": {}}}\n",
        seed.len()
    );
    write(&src.join(&work).join("records.jsonl.journal"), &journal);
    let usage = json!({"graph_ids": ids, "engine_rc": 0, "engine_signal": null});
    write(&src.join(&work).join("usage.json"), usage.to_string());
    let mut record = json!({
        "group": p.group, "chunk": p.chunk, "graph_ids_sha256": sha(ids.join("\n").as_bytes()),
        "records_sha256": records_sha256, "work_dir": work, "engine_rc": 0, "engine_signal": null,
    });
    record[crate::multiplet::SEALED_JOURNAL_FIELD] = json!(sha(journal.as_bytes()));
    seal_source_result(src, unit, record, false);
}

/// THE SEED-ROUTE SCOPE EXTENSION, in the stub-engine harness. The plan's class `G_gh_G` is of stage 4 with `G_G`'s graph
/// count (the generator makes no graph of the harness's `G_gh_G`: the run's own `G_G` graph files stand in for it, its
/// listing under `G_gh_G`, as `ensure_dots` takes a listing a worker made). The SOURCE is a direct run of scope
/// `stages_1_2` (`G_gh_G` has no unit there), COMPLETED and SEALED: every unit of `G_G` kept and sealed in a result file
/// its own validation verifies, its barrier record naming no unfinished unit. The RUN is a SEPARATE direct run of the
/// same plan stamped `no_stage5`, its pin naming the units of `G_gh_G` unseeded. Covered:
/// - (a) the run seals its partition with the extension (the added units, those of `G_gh_G`; both plan digests; the
///   digest of the plans without the stamp; both scopes), every `G_G` unit seeded; its seeded units replay the
///   source's records (no engine) and its added units run the engine; a later plan reuses the partition its freeze
///   binds;
/// - (b) a plan that differs beyond the stamp (its `generated_utc`) is refused;
/// - (c) a source of scope `full` or `no_stage5` gives NO extension, while a `stages_1_2` one enters its conditions;
/// - (d) the wrong partitions, each `SeedPartitionMismatch` on a fresh run directory with nothing written: the pin
///   without an added unit, the pin with a primary unit, a MISSING primary unit (the source's result of it without its
///   kept records), a source with an unfinished unit, the source itself as the run, a run that is not direct, a source
///   whose frozen plan digest is not its plan's, a sealed extension that does not name the unseeded units;
/// - (e) without an extension (the source's own scope) the partition's bytes are exactly those of its shape without the
///   seed extension (no `scope_extension` key);
/// - (f) the destination plan replaced between the seal and the first freeze, its unit ids kept (the added class
///   relabelled 4 -> 2a), is refused `SeedPartitionMismatch` by the freeze, both plan digests named, and no freeze file
///   is written; the sealed plan restored, the identity binds the partition.
#[test]
fn a_stages_1_2_source_seeds_a_no_stage5_run_with_exactly_the_added_units_unseeded() {
    use crate::multiplet::{
        ScopeExtension, SeedPartition, SeedPin, SeededUnit, UnitRef, scope_extension, seal_seed_partition,
        seed_partition_path,
    };
    use feynkit_renorm::group_plan::{StageScope, plans_equal_but_scope};
    const DIRECT_A: &str = "[global.generation.uv.lorentz_scheme]\nscheme = \"bmhv_direct\"\ndirect_option = \"A\"\n";
    /// The partition's shape without the seed extension, for case (e).
    #[derive(serde::Serialize)]
    struct OldPartition<'a> {
        source_run: &'a str,
        source_barrier_record_sha256: &'a str,
        seeded_units: &'a [SeededUnit],
        unseeded_units: &'a [UnitRef],
    }
    /// The plan at `plan` with its class `G_gh_G` of stage 4 and `G_G`'s graph count, stamped `scope`, its
    /// `generated_utc` replaced when given, written to `to`.
    fn rewrite(plan: &Path, scope: StageScope, generated_utc: Option<&str>, to: &Path) -> PathBuf {
        let mut p = Plan3::read(&std::fs::read_to_string(plan).unwrap()).unwrap();
        let graphs = p.classes.iter().find(|c| c.id == "G_G").unwrap().graphs.clone();
        for c in &mut p.classes {
            if c.id == "G_gh_G" {
                c.stage = Some("4".into());
                c.graphs = graphs.clone();
            }
        }
        p.header.stage_scope = scope;
        if let Some(utc) = generated_utc {
            p.header.generated_utc = utc.into();
        }
        write(to, p.to_json().to_string())
    }
    /// The edit of a run's inputs: its plan [`rewrite`] under `scope`, its settings direct (option A).
    fn direct(scope: StageScope) -> impl Fn(&BTreeMap<String, PathBuf>) {
        move |ins| {
            rewrite(&ins["plan"], scope, None, &ins["plan"]);
            std::fs::write(&ins["settings"], DIRECT_A).unwrap();
        }
    }
    let root = tempfile::tempdir().unwrap();
    let script = "#!/bin/sh\necho ran > engine_saw\nexit 3\n";
    let payload = |u: &gammaloop_renorm::backend::UnitSpec| -> super::Payload {
        serde_json::from_value(u.payload.clone()).unwrap()
    };
    let unit_ref = |u: &gammaloop_renorm::backend::UnitSpec| UnitRef { group: payload(u).group, chunk: payload(u).chunk };
    // THE SOURCE (stages_1_2, direct): one evaluation makes G_G's graph files (the stand-in writes no record); then
    // every unit kept and sealed, and its barrier record naming no unfinished unit (COMPLETED)
    let src_root = root.path().join("source");
    let (src, mut sw, units) =
        open_route_units_edited(&src_root, Route::Multiplet, Some(script), "", &direct(StageScope::Stages12));
    assert!(units.len() > 1 && units.iter().all(|u| payload(u).group == "G_G"), "the source plans no unit of G_gh_G");
    let f = sw.evaluate(&units[0], &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert_eq!(f.stage, "records", "{f}");
    for u in &units {
        keep_source_unit(&src, u);
    }
    let barrier_sha256 = source_barrier(&src, &[]);
    let mut primary: Vec<UnitRef> = units.iter().map(unit_ref).collect();
    primary.sort();
    // (a) THE RUN (no_stage5, direct, separate): its partition sealed at its first plan with the extension, the units
    // of G_gh_G (the same chunks as G_G's)
    let added: Vec<UnitRef> = primary.iter().map(|u| UnitRef { group: "G_gh_G".into(), chunk: u.chunk }).collect();
    let one = added.as_slice();
    let toml_list = |us: &[UnitRef]| {
        us.iter().map(|u| format!("{{ group = {:?}, chunk = {} }}", u.group, u.chunk)).collect::<Vec<_>>().join(", ")
    };
    let extra = format!(
        "seed = {{ source_run = {:?}, unseeded_units = [{}] }}\n",
        src.display().to_string(),
        toml_list(one)
    );
    let edit = direct(StageScope::NoStage5);
    let (run, mut w, sunits) =
        open_route_units_edited(&root.path().join("seeded"), Route::Multiplet, Some(script), &extra, &edit);
    let inputs = RunConfig::load(&run).unwrap().resolved_inputs(&run);
    let src_inputs = RunConfig::load(&src).unwrap().resolved_inputs(&src);
    let planned: Vec<UnitRef> = sunits.iter().map(unit_ref).collect();
    assert_eq!(planned.iter().filter(|u| u.group == "G_gh_G").count(), added.len(), "{planned:?}");
    assert_eq!(planned.len(), primary.len() + added.len(), "{planned:?}");
    let doc = |p: &Path| -> Value { serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap() };
    let extension = ScopeExtension {
        source_plan_sha256: file_sha256(&src_inputs["plan"]).unwrap(),
        plan_sha256: file_sha256(&inputs["plan"]).unwrap(),
        plans_without_stamp_sha256: plans_equal_but_scope(&doc(&src_inputs["plan"]), &doc(&inputs["plan"])).unwrap(),
        source_scope: "stages_1_2".into(),
        scope: "no_stage5".into(),
        units: added.clone(),
    };
    assert_ne!(extension.source_plan_sha256, extension.plan_sha256, "the two plans differ by their stamp");
    let partition_bytes = std::fs::read(seed_partition_path(&run)).unwrap();
    let partition: SeedPartition = serde_json::from_slice(&partition_bytes).unwrap();
    assert_eq!(partition.scope_extension, Some(extension));
    assert_eq!(partition.unseeded_units, added, "exactly the added units");
    let seeded: Vec<UnitRef> =
        partition.seeded_units.iter().map(|s| UnitRef { group: s.group.clone(), chunk: s.chunk }).collect();
    assert_eq!(seeded, primary, "every primary unit seeded from the source's sealed evidence");
    let frozen: Value = serde_json::from_str(&std::fs::read_to_string(super::frozen_path(&run)).unwrap()).unwrap();
    let partition_sha256 = feynkit_renorm::group_graphs::sha256_hex(&partition_bytes);
    assert_eq!(frozen["seed_source"]["partition_sha256"], json!(partition_sha256));
    assert_eq!(frozen["seed_source"]["barrier_record_sha256"], json!(barrier_sha256));
    // the seeded units replay (NO engine); then (G_gh_G's graph files from the run's G_G ones) the added units run the
    // stand-in engine (its mark)
    let work_of = |u: &gammaloop_renorm::backend::UnitSpec| {
        let pu = payload(u);
        let dirs: Vec<PathBuf> = std::fs::read_dir(run.join("work").join(&pu.group))
            .unwrap()
            .map(|e| e.unwrap().path())
            .filter(|d| d.file_name().unwrap().to_string_lossy().starts_with(&format!("c{}-", pu.chunk)))
            .collect();
        assert_eq!(dirs.len(), 1, "{dirs:?}");
        dirs[0].clone()
    };
    for u in sunits.iter().filter(|u| payload(u).group == "G_G") {
        let f = w.evaluate(u, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
        assert!(f.stage == "records" && f.cause.contains("engine not run"), "{f}");
        assert!(!work_of(u).join("engine_saw").exists(), "no engine on a seeded unit");
    }
    let (from, to) = (super::dots_dir(&run, "G_G"), super::dots_dir(&run, "G_gh_G"));
    std::fs::create_dir_all(&to).unwrap();
    for e in std::fs::read_dir(&from).unwrap().map(|e| e.unwrap().path()).filter(|p| p.is_file()) {
        std::fs::copy(&e, to.join(e.file_name().unwrap())).unwrap();
    }
    let mut listing: Value = serde_json::from_str(&std::fs::read_to_string(to.join("graphs.json")).unwrap()).unwrap();
    listing["group"] = json!("G_gh_G");
    std::fs::write(to.join("graphs.json"), listing.to_string()).unwrap();
    for u in sunits.iter().filter(|u| payload(u).group == "G_gh_G") {
        let f = w.evaluate(u, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
        assert_eq!(f.stage, "records", "{f}");
        assert_eq!(std::fs::read_to_string(work_of(u).join("engine_saw")).unwrap(), "ran\n");
    }
    // a later plan reuses the partition its freeze binds
    let options = super::engine_options_of_run(&run).unwrap();
    let pin = |us: &[UnitRef]| SeedPin { source_run: src.clone(), unseeded_units: us.to_vec() };
    assert_eq!(
        seal_seed_partition(&run, &inputs, &pin(one), &options, &planned, &effective_switches(&[]), &pins_of_role(false)).unwrap(),
        partition
    );
    // (e) WITHOUT an extension (a run of the source's own plan, stages_1_2: no added unit): the old shape's bytes
    let fresh = |name: &str| {
        let d = root.path().join(name);
        std::fs::create_dir_all(&d).unwrap();
        d
    };
    let plain = fresh("plain");
    let src_options = super::engine_options_of_run(&src).unwrap();
    let part =
        seal_seed_partition(&plain, &src_inputs, &pin(&[]), &src_options, &primary, &effective_switches(&[]), &pins_of_role(false))
            .unwrap();
    assert_eq!((&part.scope_extension, &part.seeded_units), (&None, &partition.seeded_units));
    let old = OldPartition {
        source_run: &part.source_run,
        source_barrier_record_sha256: &part.source_barrier_record_sha256,
        seeded_units: &part.seeded_units,
        unseeded_units: &part.unseeded_units,
    };
    let bytes = String::from_utf8(std::fs::read(seed_partition_path(&plain)).unwrap()).unwrap();
    assert_eq!(bytes, serde_json::to_string_pretty(&old).unwrap() + "\n");
    assert!(!bytes.contains("scope_extension"), "{bytes}");
    // (b) and (d): the refusals, each on a fresh run directory, nothing written
    let dir = fresh("fresh");
    let refusal = |what: &str, ins: &BTreeMap<String, PathBuf>, us: &[UnitRef], at: &Path, why: &str| {
        let r = format!(
            "{:#}",
            seal_seed_partition(at, ins, &pin(us), &options, &planned, &effective_switches(&[]), &pins_of_role(false)).unwrap_err()
        );
        assert!(r.contains("SeedPartitionMismatch") && r.contains(why), "{what}: {r}");
        assert!(!seed_partition_path(at).exists(), "{what}: a refused partition is not written");
    };
    let with = |name: &str, path: PathBuf| {
        let mut i = inputs.clone();
        i.insert(name.to_owned(), path);
        i
    };
    let later_utc = Some("2026-12-08T00:00:00Z");
    let later = rewrite(&inputs["plan"], StageScope::NoStage5, later_utc, &root.path().join("later/plan.json"));
    let not_toml = write(&root.path().join("not_toml/settings.txt"), DIRECT_A);
    let mut with_primary = added.clone();
    with_primary.push(primary[1].clone());
    with_primary.sort();
    let (d, s, one_v) = (dir.as_path(), src.as_path(), one.to_vec());
    let (utc_why, tagged) = ("stamp, in [\"generated_utc\"]", with("settings", not_toml));
    for (what, ins, us, at, why) in [
        ("(b) a plan that differs beyond the stamp", with("plan", later), one_v.clone(), d, utc_why),
        ("(d) the pin without an added unit", inputs.clone(), one_v[1..].to_vec(), d, "seed.unseeded_units"),
        ("(d) the pin with a primary unit", inputs.clone(), with_primary, d, "seed.unseeded_units"),
        ("(d) the source itself as the run", inputs.clone(), one_v.clone(), s, "the source is this run"),
        ("(d) a run not direct (the same bytes, not TOML)", tagged, one_v.clone(), d, "this run is not direct"),
    ] {
        refusal(what, &ins, &us, at, why);
    }
    // (d) the source's frozen plan digest not its plan's (restored after)
    let src_frozen = super::frozen_path(&src);
    let frozen_text = std::fs::read_to_string(&src_frozen).unwrap();
    let mut other_digest: Value = serde_json::from_str(&frozen_text).unwrap();
    other_digest["plan_sha256"] = json!("0".repeat(64));
    std::fs::write(&src_frozen, other_digest.to_string()).unwrap();
    refusal("(d) the source's frozen plan digest", &inputs, one, &dir, "its frozen plan_sha256");
    std::fs::write(&src_frozen, &frozen_text).unwrap();
    // (d) a sealed partition whose extension does not name its unseeded units ([`check_partition`])
    let mut tampered = partition.clone();
    tampered.scope_extension.as_mut().unwrap().units.clear();
    write(&seed_partition_path(&dir), serde_json::to_string_pretty(&tampered).unwrap() + "\n");
    let r = format!(
        "{:#}",
        seal_seed_partition(&dir, &inputs, &pin(one), &options, &planned, &effective_switches(&[]), &pins_of_role(false))
            .unwrap_err()
    );
    assert!(r.contains("SeedPartitionMismatch") && r.contains("the scope extension's units"), "{r}");
    std::fs::remove_file(seed_partition_path(&dir)).unwrap();
    // (d) a MISSING primary unit: the source's result of it without its kept records (no sealed evidence), the barrier
    // record of the state now; then the same unit listed unfinished (the source not completed); then restored
    let missing = primary[primary.len() - 1].clone();
    let last = units.iter().find(|u| unit_ref(u) == missing).unwrap().clone();
    seal_source_result(&src, &last, json!({"group": missing.group, "chunk": missing.chunk}), false);
    source_barrier(&src, &[]);
    refusal("(d) a missing primary unit", &inputs, one, &dir, "a primary unit without sealed evidence in the source");
    source_barrier(&src, std::slice::from_ref(&missing));
    refusal("(d) a source with an unfinished unit", &inputs, one, &dir, "the source is not completed");
    keep_source_unit(&src, &last);
    assert_eq!(source_barrier(&src, &[]), barrier_sha256, "the source restored");
    assert_eq!(
        seal_seed_partition(&dir, &inputs, &pin(one), &options, &planned, &effective_switches(&[]), &pins_of_role(false)).unwrap(),
        partition
    );
    // (c) a source of scope `full` or `no_stage5` gives NO extension; a `stages_1_2` one enters its conditions (refused
    // here: that source has no freeze, so it is not direct)
    let units_none = std::collections::BTreeSet::new();
    let sealed_none = BTreeMap::new();
    let planned_set: std::collections::BTreeSet<UnitRef> = planned.iter().cloned().collect();
    for scope in [StageScope::Full, StageScope::NoStage5, StageScope::Stages12] {
        let other = root.path().join(format!("source_{}", scope.label()));
        let mut ins = src_inputs.clone();
        ins.insert("plan".into(), rewrite(&src_inputs["plan"], scope, None, &other.join("inputs/plan.json")));
        let sci = science(&ins, Route::Multiplet, "");
        write(&other.join("config.toml"), render(&sci, &operations(), &worker_site(&other, "worker")).unwrap());
        let got = scope_extension(&dir, &inputs, &other, &barrier_sha256, &units_none, &sealed_none, &planned_set);
        if scope == StageScope::Stages12 {
            let r = format!("{:#}", got.unwrap_err());
            assert!(r.contains("SeedPartitionMismatch") && r.contains("the source is not a direct run"), "{r}");
        } else {
            assert_eq!(got.unwrap(), None, "{scope}");
        }
    }
    // (f) the destination plan REPLACED between the seal and the first freeze, its unit ids kept (G_gh_G relabelled 4 ->
    // 2a, both admitted by no_stage5; every other field of every class unchanged, so the same chunks), is refused by
    // the freeze (`with_pins`: the extension's plan digest is not the identity's), both digests named, and NO freeze
    // file is written; the sealed plan's bytes restored, the identity binds the partition
    let relabel_run = fresh("relabel");
    let plan_copy = write(&root.path().join("relabel_inputs/plan.json"), std::fs::read(&inputs["plan"]).unwrap());
    let relabel_inputs = with("plan", plan_copy.clone());
    let sealed = seal_seed_partition(
        &relabel_run,
        &relabel_inputs,
        &pin(one),
        &options,
        &planned,
        &effective_switches(&[]),
        &pins_of_role(false),
    )
    .unwrap();
    assert_eq!(sealed, partition, "the copy has the run's plan bytes: the same partition, extension included");
    let sealed_plan_sha256 = partition.scope_extension.as_ref().unwrap().plan_sha256.clone();
    let original = std::fs::read_to_string(&plan_copy).unwrap();
    let mut relabelled = Plan3::read(&original).unwrap();
    for c in relabelled.classes.iter_mut().filter(|c| c.id == "G_gh_G") {
        assert_eq!(c.stage.as_deref(), Some("4"), "the added class is of stage 4");
        c.stage = Some("2a".into());
    }
    let without_stage =
        |p: &Plan3| p.classes.iter().map(|c| Plan3Class { stage: None, ..c.clone() }).collect::<Vec<_>>();
    assert_eq!(without_stage(&relabelled), without_stage(&Plan3::read(&original).unwrap()), "the unit ids are kept");
    std::fs::write(&plan_copy, relabelled.to_json().to_string()).unwrap();
    Plan3::read(&std::fs::read_to_string(&plan_copy).unwrap()).unwrap();
    let relabelled_sha256 = file_sha256(&plan_copy).unwrap();
    assert_ne!(relabelled_sha256, sealed_plan_sha256);
    let pins = crate::multiplet::RunPins {
        second_verdicts: None,
        seed: Some(pin(one)),
        control_switches: false,
        ..Default::default()
    };
    let first_freeze = crate::multiplet::check_frozen(&relabel_run, &relabel_inputs, "default", &pins);
    let r = format!("{:#}", first_freeze.unwrap_err());
    assert!(r.contains("SeedPartitionMismatch") && r.contains("its scope extension was derived on the plan"), "{r}");
    assert!(r.contains(&sealed_plan_sha256) && r.contains(&relabelled_sha256), "both digests named: {r}");
    assert!(!super::frozen_path(&relabel_run).exists(), "a refused first freeze writes no freeze file");
    std::fs::write(&plan_copy, &original).unwrap();
    let identity = crate::multiplet::multiplet_identity_of_runner(&relabel_inputs, "default", || Ok(runner())).unwrap();
    let bound = crate::multiplet::with_pins(identity, &pins, &relabel_run).unwrap();
    let partition_digest = feynkit_renorm::group_graphs::sha256_hex(&partition_bytes);
    assert_eq!(bound["seed_source"]["partition_sha256"], json!(partition_digest), "the sealed plan binds");
}

/// Seals `record` as the outcome of `unit` in a result file of the SOURCE run `src` that the source's OWN read-only
/// phase validation verifies (`groups_status::driver_scan`: its manifest's chunk holding the unit, its build, its
/// inputs' sha256, its expected proof), every other unit of that chunk a `Values` outcome of its own group and chunk
/// without records. The source's `build.json` is written first if absent (a drive writes it at its start; the scan then
/// does not hash the worker again). With `foreign`, the same file under another input hash, build and proof:
/// trailer-valid, of another computation. Returns the file.
fn seal_source_result(src: &Path, unit: &gammaloop_renorm::backend::UnitSpec, record: Value, foreign: bool) -> PathBuf {
    let cfg = RunConfig::load(src).unwrap();
    let science = crate::groups_status::run_projection(&cfg).unwrap();
    if !src.join("build.json").exists() {
        let backend = GroupsFactory.create(&cfg.backend, src).unwrap();
        let (build, proof) = gammaloop_renorm::driver::run_build(backend.as_ref(), &cfg, &science).unwrap();
        write(&src.join("build.json"), json!({"build": build, "proof": proof}).to_string());
    }
    let ds = crate::groups_status::driver_scan(src, &cfg, &science).unwrap().expect("the source's manifest");
    let chunk = ds.manifest.chunks.iter().find(|c| c.units.iter().any(|u| u.id == unit.id)).expect("the unit's chunk");
    let layout = Layout::new(src);
    let text = science.text.clone();
    let ctx = PhaseCtx {
        layout: &layout,
        phase: super::PHASE,
        manifest: &ds.manifest,
        build: &ds.build,
        science_text: &text,
        shas: &ds.shas,
        rss_guard_mb: f64::INFINITY,
        proof: &ds.proof,
        delete_corrupt: false,
    };
    let (input_hash, build, proof) = if foreign {
        ("f".repeat(64), "another build".to_owned(), Proof::default())
    } else {
        (ctx.hash_of(&chunk.id, &chunk.units).unwrap(), ds.build.clone(), ctx.expected_proof(&chunk.units))
    };
    let header = gammaloop_renorm::chunkfile::ResultHeader {
        schema: gammaloop_renorm::chunkfile::RESULT_SCHEMA.into(),
        phase: super::PHASE.into(),
        item: chunk.id.clone(),
        chunk: chunk.id.clone(),
        class: chunk.class.clone(),
        input_hash,
        build,
        units: chunk.units.iter().map(|u| u.id.clone()).collect(),
        deferred: vec![],
        proof,
    };
    let results: Vec<gammaloop_renorm::chunkfile::UnitResult> = chunk
        .units
        .iter()
        .map(|u| {
            let p: super::Payload = serde_json::from_value(u.payload.clone()).unwrap();
            let r = if u.id == unit.id { record.clone() } else { json!({"group": p.group, "chunk": p.chunk}) };
            gammaloop_renorm::chunkfile::UnitResult {
                unit: u.id.clone(),
                stratum: u.stratum.clone(),
                loops: 2,
                outcome: gammaloop_renorm::backend::UnitOutcome::Values { rows: vec![], checks: BTreeMap::new(), record: r },
                store: vec![],
                content_sha: None,
            }
        })
        .collect();
    let path = layout.chunk_result(super::PHASE, &chunk.class, &chunk.id);
    std::fs::create_dir_all(path.parent().unwrap()).unwrap();
    gammaloop_renorm::chunkfile::write_result(&path, &header, &results).unwrap();
    path
}

/// The source's own barrier record (sealed with its checksum) naming the units `unfinished` quarantined, with the
/// source's verified state and inputs NOW (`groups_status::driver_scan`: a seed reads the source only when they are
/// the record's). Returns its `record_sha256`.
fn source_barrier(src: &Path, unfinished: &[crate::multiplet::UnitRef]) -> String {
    let cfg = RunConfig::load(src).unwrap();
    let science = crate::groups_status::run_projection(&cfg).unwrap();
    let ds = crate::groups_status::driver_scan(src, &cfg, &science).unwrap().expect("the source's manifest");
    let mut incomplete: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for u in unfinished {
        incomplete
            .entry(u.group.clone())
            .or_default()
            .push(format!("{}#{}: quarantined (killed in the test)", u.group, u.chunk));
    }
    let mut rec = gammaloop_renorm::driver::BarrierRecord {
        phase: super::PHASE.into(),
        state_hash: ds.state_hash,
        outputs: BTreeMap::new(),
        checks: BTreeMap::from([("test".to_owned(), true)]),
        notes: BTreeMap::new(),
        model: None,
        incomplete,
        store: Default::default(),
        store_sha256: String::new(),
        sums_sha256: String::new(),
        input_shas: ds.shas,
        output_files: None,
        duplicate_deliveries: 0,
        side_files: None,
        record_sha256: String::new(),
    };
    rec.seal().unwrap();
    write(&Layout::new(src).merged_dir(super::PHASE).join("barrier.json"), serde_json::to_string(&rec).unwrap());
    rec.record_sha256
}

/// THE SEED ROUTE, in the stub-engine harness. A source run (the same input bytes, the same science) keeps the direct
/// outputs of ONE unit (`records.jsonl`, its journal whose terminal `finished` line binds the records, `usage.json`),
/// sealed in its result file by `records_sha256` and the journal's sha256 (`SEALED_JOURNAL_FIELD`, which every new run
/// writes); its own barrier record names every other planned unit quarantined (its unfinished units). A run seeded from
/// it (`[backend] seed = {source_run, unseeded_units}`) seals its partition at its first plan
/// (`RUN/seed_partition.json`, its sha256 frozen in `seed_source`):
/// - the SEEDED unit calls NO engine (the stand-in marks every start): its work holds the records and the journal byte
///   for byte and no group file; the evaluation goes past `seed` (it fails at `records`, the stand-in records being no
///   engine records, with the engine stated not run);
/// - an UNSEEDED unit runs the stand-in engine (its mark), the run's frozen engine;
/// - the gate's reader of the usage (`usage_engine_step`, per unit): replayed admitted for the seeded unit with its
///   partition entry, refused for an unseeded one (`ReplayedUnseededUnit`), without a seed (`ReplayedWithoutSeed`),
///   with a seed other than the entry (`SeedPartitionMismatch`), with a fabricated 0 (`ReplayedUsageMalformed`);
///   engine-run refused for the seeded unit (`EngineRunInSeededRun`) and admitted for an unseeded one and in an
///   unseeded run; a unit outside the partition refused (`UnitOutsideSeedPartition`);
/// - the plan refuses (`SeedPartitionMismatch`): an expected list that is not the source's unfinished units (on a new
///   run and on the sealed partition), a listed unit that the source also sealed;
/// - a source unit record WITHOUT the journal's digest (an older run) is admitted under condition (1), by the seeded
///   unit and by the seal of a fresh run (exactly the entry); the seeded unit's usage guard refuses the usage of an
///   engine that did not end with 0 (`engine_rc` 1, `engine_signal` 9, the entry's usage digest the altered usage's); a
///   journal whose terminal line does not bind the records is refused; a journal changed after the partition sealed its
///   sha256 is refused (`SeedPartitionMismatch`); an altered journal against a sealed digest is refused, the seeded
///   unit by its partition entry's `journal_sha256` and the seal by the sealed digest (`SeedPartitionMismatch`);
///   altered records (`SeedRefused`). What is NOT exercised: a real engine's journal, a whole unit replayed to its
///   checks. L5: a seed source STOPPED BEFORE ITS BARRIER (no `merged/<phase>/barrier.json`), in the stub-engine
///   harness. The source keeps ONE unit's direct outputs sealed in a result file (as the test below) and has a node
///   lock file and a quarantine mark of an unsealed unit; it has no barrier record. Covered:
/// - (i) the seeded run DERIVES its partition: the kept unit seeded, every other planned unit unseeded, the barrier
///   digest the fixed text [`crate::multiplet::SOURCE_STOPPED_BEFORE_BARRIER`] in the partition and in `frozen.json`;
/// - (ii) a held node lock refuses; (claims) a live claim refuses, a stale one does not;
/// - (iii) a unit with BOTH a sealed result and a quarantine mark refuses;
/// - (iv) an expected list that is not the derived one refuses (the double entry);
/// - no node lock at all refuses, and the probe created no file in the source.
///
/// Each refusal is `SeedPartitionMismatch` on a fresh run directory, nothing written. The barrier-present path is
/// unchanged and covered by `a_seeded_run_replays_its_seeded_units_and_runs_the_engine_on_its_unseeded_units`. A first
/// plan interrupted before its freeze, the configured list unchanged: the partition is derived again (a changed source
/// and a stale partition refuse; an established binding freeze reuses it; a freeze of another partition or barrier
/// refuses). In both tests of a foreign result every source result is one the source's own phase validation verifies
/// (`seal_source_result`); a FOREIGN but trailer-valid result (another input hash, build and proof) is refused on the
/// L5 path (the unit derived unfinished: the double entry) and on the barrier path (the barrier's state hash, at the
/// seal and at every frozen check; with a barrier of the state now, the unit has no result). The seeded unit's own
/// admission reads only its files against its partition entry and admits the sealed bytes; the source-wide validation
/// is the seal's and the frozen checks'.
#[test]
fn a_seed_source_stopped_before_its_barrier_derives_its_partition() {
    use crate::multiplet::{
        SOURCE_STOPPED_BEFORE_BARRIER, SeedPartition, SeedPin, UnitRef, seal_seed_partition, seed_partition_path,
    };
    let root = tempfile::tempdir().unwrap();
    let script = "#!/bin/sh\necho ran > engine_saw\nexit 3\n";
    let (src, mut sw, units) = open_route_units(&root.path().join("source"), Route::Multiplet, Some(script), "");
    let unit = units[0].clone();
    let f = sw.evaluate(&unit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert_eq!(f.stage, "records", "{f}");
    let payload = |u: &gammaloop_renorm::backend::UnitSpec| -> super::Payload {
        serde_json::from_value(u.payload.clone()).unwrap()
    };
    let unit_ref = |u: &gammaloop_renorm::backend::UnitSpec| UnitRef { group: payload(u).group, chunk: payload(u).chunk };
    let p = payload(&unit);
    let listing: super::DotListing =
        serde_json::from_str(&std::fs::read_to_string(super::dots_dir(&src, &p.group).join("graphs.json")).unwrap())
            .unwrap();
    let ids = listing.ids[p.first..p.end].to_vec();
    let sha = |b: &[u8]| feynkit_renorm::group_graphs::sha256_hex(b);
    // the kept unit's outputs and its sealed result (as the test below), and NO barrier record
    let seed: String = ids.iter().map(|id| format!("{{\"graph\": {id:?}, \"kept\": true}}\n")).collect();
    let records_sha256 = file_sha256(&write(&src.join("work/kept/records.jsonl"), &seed)).unwrap();
    let journal = format!(
        "{{\"event\": \"begin\"}}\n{{\"event\": \"finished\", \"records_sha256\": {records_sha256:?}, \"records_bytes\": {}}}\n",
        seed.len()
    );
    write(&src.join("work/kept/records.jsonl.journal"), &journal);
    write(&src.join("work/kept/usage.json"), json!({"graph_ids": ids, "engine_rc": 0, "engine_signal": null}).to_string());
    let mut record = json!({
        "group": p.group, "chunk": p.chunk, "graph_ids_sha256": sha(ids.join("\n").as_bytes()),
        "records_sha256": records_sha256, "work_dir": "work/kept", "engine_rc": 0, "engine_signal": null,
    });
    record[crate::multiplet::SEALED_JOURNAL_FIELD] = json!(sha(journal.as_bytes()));
    // a result the source's own phase validation verifies
    seal_source_result(&src, &unit, record.clone(), false);
    assert!(!Layout::new(&src).merged_dir(super::PHASE).join("barrier.json").exists());
    // the node lock of its ended drive, and a quarantine mark of an UNSEALED unit (it is unseeded)
    let lock = write(&src.join("nodes/node0.lock"), "");
    let mark = |u: &gammaloop_renorm::backend::UnitSpec| {
        let m = json!({"unit": u.id, "chunk": "c", "reason": "killed in the test", "node": 0, "utc": "u"});
        write(&Layout::new(&src).mark(super::PHASE, "quarantine", &u.id), m.to_string())
    };
    let other = units.iter().find(|u| u.id != unit.id).expect("a second unit").clone();
    mark(&other);
    let planned: Vec<UnitRef> = units.iter().map(unit_ref).collect();
    let mut unseeded: Vec<UnitRef> = planned.iter().filter(|u| **u != unit_ref(&unit)).cloned().collect();
    unseeded.sort();
    let toml_list = |us: &[UnitRef]| {
        us.iter().map(|u| format!("{{ group = {:?}, chunk = {} }}", u.group, u.chunk)).collect::<Vec<_>>().join(", ")
    };
    // (i) THE SEEDED RUN derives its partition at its first plan
    let extra = format!(
        "seed = {{ source_run = {:?}, unseeded_units = [{}] }}\n",
        src.display().to_string(),
        toml_list(&unseeded)
    );
    let (run, _w, _) = open_route_units(&root.path().join("seeded"), Route::Multiplet, Some(script), &extra);
    let frozen: Value = serde_json::from_str(&std::fs::read_to_string(super::frozen_path(&run)).unwrap()).unwrap();
    assert_eq!(frozen["seed_source"]["barrier_record_sha256"], json!(SOURCE_STOPPED_BEFORE_BARRIER), "{frozen}");
    let partition: SeedPartition = serde_json::from_slice(&std::fs::read(seed_partition_path(&run)).unwrap()).unwrap();
    assert_eq!(partition.source_barrier_record_sha256, SOURCE_STOPPED_BEFORE_BARRIER);
    let seeded: Vec<(String, usize)> = partition.seeded_units.iter().map(|u| (u.group.clone(), u.chunk)).collect();
    assert_eq!(seeded, vec![(p.group.clone(), p.chunk)]);
    assert_eq!(partition.unseeded_units, unseeded, "every planned unit without a sealed result");
    // the refusals, each on a fresh run directory (nothing written)
    let cfg = RunConfig::load(&run).unwrap();
    let inputs = cfg.resolved_inputs(&run);
    let options = super::engine_options_of_run(&run).unwrap();
    let fresh = root.path().join("fresh");
    std::fs::create_dir_all(&fresh).unwrap();
    let plan = |expected: &[UnitRef]| {
        let pin = SeedPin { source_run: src.clone(), unseeded_units: expected.to_vec() };
        seal_seed_partition(&fresh, &inputs, &pin, &options, &planned, &effective_switches(&[]), &pins_of_role(false))
    };
    let refusal = |expected: &[UnitRef], why: &str| {
        let r = format!("{:#}", plan(expected).unwrap_err());
        assert!(r.contains("SeedPartitionMismatch") && r.contains(why), "{why}: {r}");
        assert!(!seed_partition_path(&fresh).exists(), "a refused partition is not written");
    };
    // (iv) the double entry
    refusal(&unseeded[1..], "seed.unseeded_units");
    // (ii) a held node lock
    let held = gammaloop_renorm::fsutil::FileLock::try_lock(&lock).unwrap().expect("the lock is free");
    refusal(&unseeded, "is held");
    drop(held);
    // a live claim refuses; the same claim stale does not
    let claim = json!({"node": 0, "instance": "i", "token": "t", "item": "c0", "predicted_s": 1.0, "utc": "u"});
    let claim = write(&Layout::new(&src).claim(super::PHASE, "c0"), claim.to_string());
    refusal(&unseeded, "is live");
    let old = std::time::SystemTime::now() - std::time::Duration::from_secs(86_400);
    std::fs::File::options().write(true).open(&claim).unwrap().set_modified(old).unwrap();
    // (iii) a unit with BOTH a sealed result and a quarantine mark
    let both = mark(&unit);
    refusal(&unseeded, "quarantined in the source");
    std::fs::remove_file(both).unwrap();
    // with the stale claim and without that mark, the same partition (then the fresh one is sealed)
    assert_eq!(plan(&unseeded).unwrap(), partition);
    // `fresh`'s first plan is INTERRUPTED before its freeze (no frozen.json); the next plan, with the configured
    // list unchanged, derives the partition again: the same source gives the same bytes ...
    assert!(!super::frozen_path(&fresh).exists());
    assert_eq!(plan(&unseeded).unwrap(), partition);
    let again = |why: &str| {
        let r = format!("{:#}", plan(&unseeded).unwrap_err());
        assert!(r.contains("SeedPartitionMismatch") && r.contains(why), "{why}: {r}");
    };
    // ... a source changed since (the kept unit quarantined too: its L5 derivation refuses) is refused, though the
    // stale partition still checks against the plan and the configured list
    let both = mark(&unit);
    again("quarantined in the source");
    std::fs::remove_file(&both).unwrap();
    // ... a stale partition (another journal digest of its seeded unit) is refused by its bytes
    let sealed_text = std::fs::read_to_string(seed_partition_path(&fresh)).unwrap();
    let stale = sealed_text.replacen(&partition.seeded_units[0].journal_sha256, &"0".repeat(64), 1);
    assert_ne!(stale, sealed_text);
    std::fs::write(seed_partition_path(&fresh), &stale).unwrap();
    again("no freeze binds");
    // ... while an ESTABLISHED freeze that binds it with the same L5 marker reuses it as sealed (no derivation: the
    // mark is not read), and a freeze of another partition or another barrier refuses
    let freeze = |partition_sha256: &str, barrier: &str| {
        let seed_source = json!({"partition_sha256": partition_sha256, "barrier_record_sha256": barrier});
        write(&super::frozen_path(&fresh), json!({"seed_source": seed_source}).to_string());
    };
    freeze(&sha(stale.as_bytes()), SOURCE_STOPPED_BEFORE_BARRIER);
    let both = mark(&unit);
    assert_eq!(plan(&unseeded).unwrap().seeded_units[0].journal_sha256, "0".repeat(64));
    std::fs::remove_file(&both).unwrap();
    freeze(&sha(sealed_text.as_bytes()), SOURCE_STOPPED_BEFORE_BARRIER);
    again("the run's freeze binds the partition");
    freeze(&sha(stale.as_bytes()), "another barrier");
    again("the run's freeze binds the partition");
    std::fs::remove_file(super::frozen_path(&fresh)).unwrap();
    std::fs::write(seed_partition_path(&fresh), &sealed_text).unwrap();
    // A FOREIGN but trailer-valid result of the kept unit (another input hash, build and proof) is not a result of
    // the source: the unit is derived unfinished, so the configured list is refused (the double entry), on a new
    // run and on the sealed partition
    let foreign = root.path().join("foreign");
    std::fs::create_dir_all(&foreign).unwrap();
    seal_source_result(&src, &unit, record.clone(), true);
    let pin = SeedPin { source_run: src.clone(), unseeded_units: unseeded.clone() };
    let r = format!(
        "{:#}",
        seal_seed_partition(&foreign, &inputs, &pin, &options, &planned, &effective_switches(&[]), &pins_of_role(false))
            .unwrap_err()
    );
    assert!(r.contains("SeedPartitionMismatch") && r.contains("seed.unseeded_units"), "{r}");
    assert!(!seed_partition_path(&foreign).exists());
    again("seed.unseeded_units");
    seal_source_result(&src, &unit, record.clone(), false);
    assert_eq!(plan(&unseeded).unwrap(), partition);
    // no node lock at all refuses, and the probe created none (it only ever takes existing locks)
    std::fs::remove_file(&lock).unwrap();
    std::fs::remove_file(seed_partition_path(&fresh)).unwrap();
    refusal(&unseeded, "no node lock");
    assert_eq!(std::fs::read_dir(src.join("nodes")).unwrap().count(), 0, "the probe created no file");
}

#[test]
fn a_seeded_run_replays_its_seeded_units_and_runs_the_engine_on_its_unseeded_units() {
    use crate::multiplet::{
        EngineStep, PartitionPlace, SEALED_JOURNAL_FIELD, SeedPin, UnitRef, admit_seed, partition_place,
        replayed_usage, seal_seed_partition, seed_partition_path, usage_engine_step,
    };
    let root = tempfile::tempdir().unwrap();
    // ONE engine stand-in for both runs (its sha256 is a frozen identifier the seed must share); it marks every start
    let script = "#!/bin/sh\necho ran > engine_saw\nexit 3\n";
    // THE SOURCE: one evaluation makes the generator's graph files (the stand-in writes no record: a failure)
    let (src, mut sw, units) = open_route_units(&root.path().join("source"), Route::Multiplet, Some(script), "");
    let unit = units[0].clone();
    let f = sw.evaluate(&unit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert_eq!(f.stage, "records", "{f}");
    let payload = |u: &gammaloop_renorm::backend::UnitSpec| -> super::Payload {
        serde_json::from_value(u.payload.clone()).unwrap()
    };
    let unit_ref = |u: &gammaloop_renorm::backend::UnitSpec| UnitRef { group: payload(u).group, chunk: payload(u).chunk };
    let p = payload(&unit);
    // an UNSEEDED unit of the same class (its graphs are generated as the seeded unit's)
    let other = units.iter().find(|u| payload(u).group == p.group && u.id != unit.id).expect("a second chunk").clone();
    let listing: super::DotListing =
        serde_json::from_str(&std::fs::read_to_string(super::dots_dir(&src, &p.group).join("graphs.json")).unwrap())
            .unwrap();
    let ids = listing.ids[p.first..p.end].to_vec();
    let sha = |b: &[u8]| feynkit_renorm::group_graphs::sha256_hex(b);
    // the kept unit's outputs: the records, their journal (its finished line binds them), its usage
    let seed: String = ids.iter().map(|id| format!("{{\"graph\": {id:?}, \"kept\": true}}\n")).collect();
    let kept = write(&src.join("work/kept/records.jsonl"), &seed);
    let records_sha256 = file_sha256(&kept).unwrap();
    let journal_binding = |sha256: &str| {
        format!(
            "{{\"event\": \"begin\"}}\n{{\"event\": \"finished\", \"records_sha256\": {sha256:?}, \"records_bytes\": {}}}\n",
            seed.len()
        )
    };
    let journal = journal_binding(&records_sha256);
    let journal_file = write(&src.join("work/kept/records.jsonl.journal"), &journal);
    let journal_sha256 = sha(journal.as_bytes());
    let usage = json!({"graph_ids": ids, "engine_rc": 0, "engine_signal": null}).to_string();
    write(&src.join("work/kept/usage.json"), &usage);
    let usage_sha256 = sha(usage.as_bytes());
    let ids_sha = sha(ids.join("\n").as_bytes());
    // the source's sealed result: the unit record with records_sha256 and (when given) the journal's digest
    let seal = |sealed_journal: Option<&str>| {
        let mut record = json!({
            "group": p.group, "chunk": p.chunk, "graph_ids_sha256": ids_sha, "records_sha256": records_sha256,
            "work_dir": "work/kept", "engine_rc": 0, "engine_signal": null,
        });
        if let Some(digest) = sealed_journal {
            record[SEALED_JOURNAL_FIELD] = json!(digest);
        }
        // a result the source's own phase validation verifies
        seal_source_result(&src, &unit, record, false);
    };
    seal(Some(journal_sha256.as_str()));
    // the source's own barrier record: these units quarantined (its unfinished units), sealed with its checksum, of the
    // source's verified state and inputs now
    let barrier = |unfinished: &[UnitRef]| source_barrier(&src, unfinished);
    let planned: Vec<UnitRef> = units.iter().map(unit_ref).collect();
    // by group and chunk, as the partition lists them (the manifest lists the units by their schedule)
    let mut unfinished: Vec<UnitRef> = planned.iter().filter(|u| **u != unit_ref(&unit)).cloned().collect();
    unfinished.sort();
    let barrier_sha256 = barrier(&unfinished);
    let toml_list = |us: &[UnitRef]| {
        us.iter().map(|u| format!("{{ group = {:?}, chunk = {} }}", u.group, u.chunk)).collect::<Vec<_>>().join(", ")
    };
    // THE SEEDED RUN: its partition sealed at its first plan, frozen with its seed source
    let extra = format!(
        "seed = {{ source_run = {:?}, unseeded_units = [{}] }}\n",
        src.display().to_string(),
        toml_list(&unfinished)
    );
    let (run, mut w, sunits) = open_route_units(&root.path().join("seeded"), Route::Multiplet, Some(script), &extra);
    let frozen: Value = serde_json::from_str(&std::fs::read_to_string(super::frozen_path(&run)).unwrap()).unwrap();
    let partition_bytes = std::fs::read(seed_partition_path(&run)).unwrap();
    assert_eq!(frozen["seed_source"]["run_dir"], json!(src.display().to_string()), "{frozen}");
    assert_eq!(frozen["seed_source"]["results_digest"], json!(crate::multiplet::seed_results_digest(&src).unwrap()));
    assert_eq!(frozen["seed_source"]["barrier_record_sha256"], json!(barrier_sha256));
    assert_eq!(frozen["seed_source"]["partition_sha256"], json!(sha(&partition_bytes)));
    let entry = crate::multiplet::SeededUnit {
        group: p.group.clone(),
        chunk: p.chunk,
        graph_ids_sha256: ids_sha.clone(),
        work_dir: "work/kept".into(),
        records_sha256: records_sha256.clone(),
        journal_sha256: journal_sha256.clone(),
        usage_sha256: usage_sha256.clone(),
    };
    let partition: crate::multiplet::SeedPartition = serde_json::from_slice(&partition_bytes).unwrap();
    assert_eq!(partition.seeded_units, vec![entry.clone()]);
    assert_eq!(partition.unseeded_units, unfinished, "exactly the source's unfinished units");
    let seed_source = &frozen["seed_source"];
    assert_eq!(partition_place(&partition_bytes, seed_source, &p.group, p.chunk).unwrap(), PartitionPlace::Seeded(entry.clone()));
    let po = payload(&other);
    assert_eq!(partition_place(&partition_bytes, seed_source, &po.group, po.chunk).unwrap(), PartitionPlace::Unseeded);
    let outside = format!("{:#}", partition_place(&partition_bytes, seed_source, "no_such_class", 0).unwrap_err());
    assert!(outside.contains("UnitOutsideSeedPartition"), "{outside}");
    let changed = format!("{:#}", partition_place(b"{}", seed_source, &p.group, p.chunk).unwrap_err());
    assert!(changed.contains("SeedPartitionMismatch"), "{changed}");
    // THE SEEDED UNIT: NO engine; the records and the journal are the source's byte for byte, and no group file
    let sunit = sunits.iter().find(|u| u.id == unit.id).unwrap().clone();
    let f = w.evaluate(&sunit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert!(f.stage == "records" && f.cause.contains("engine not run"), "{f}");
    let work_of = |u: &gammaloop_renorm::backend::UnitSpec| {
        let pu = payload(u);
        let dirs: Vec<PathBuf> = std::fs::read_dir(run.join("work").join(&pu.group))
            .unwrap()
            .map(|e| e.unwrap().path())
            .filter(|d| d.file_name().unwrap().to_string_lossy().starts_with(&format!("c{}-", pu.chunk)))
            .collect();
        assert_eq!(dirs.len(), 1, "{dirs:?}");
        dirs[0].clone()
    };
    let work = work_of(&sunit);
    let held: std::collections::BTreeSet<String> =
        std::fs::read_dir(&work).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
    let expected = std::collections::BTreeSet::from(["dots", "records.jsonl", "records.jsonl.journal"].map(str::to_owned));
    assert_eq!(held, expected, "no engine mark, no group file");
    assert_eq!(std::fs::read(work.join("records.jsonl")).unwrap(), seed.as_bytes());
    assert_eq!(std::fs::read(work.join("records.jsonl.journal")).unwrap(), journal.as_bytes());
    // AN UNSEEDED UNIT: the engine runs (its mark), the run's frozen engine; it fails at records (no record)
    let sother = sunits.iter().find(|u| u.id == other.id).unwrap().clone();
    let f = w.evaluate(&sother, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert_eq!(f.stage, "records", "{f}");
    assert_eq!(std::fs::read_to_string(work_of(&sother).join("engine_saw")).unwrap(), "ran\n");
    // THE GATE's reader of the usage, per unit, against the frozen seed and the unit's place in the partition
    let at = Path::new("usage.json");
    let source = json!({"run_dir": src.display().to_string(), "work_dir": "work/kept", "records_sha256": records_sha256,
                        "journal_sha256": journal_sha256, "usage_sha256": usage_sha256});
    let replayed = replayed_usage(&ids, &source, 0.5, 1.0, 2.0);
    for k in ["cpu_seconds", "wall_seconds", "peak_rss_bytes", "engine_rc", "engine_signal"] {
        assert_eq!(replayed[k], Value::Null, "{k}: not run, never a value");
    }
    assert_eq!((&replayed["engine_step"], &replayed["engine"]), (&json!("replayed"), &json!("not run")));
    let seeded_place = PartitionPlace::Seeded(entry.clone());
    let unseeded_place = PartitionPlace::Unseeded;
    assert_eq!(usage_engine_step(&replayed, &frozen, Some(&seeded_place), at).unwrap(), EngineStep::Replayed);
    let mut unseeded_run = frozen.clone();
    unseeded_run.as_object_mut().unwrap().remove("seed_source");
    let refusal = |used: &Value, frozen: &Value, place: Option<&PartitionPlace>| {
        format!("{:#}", usage_engine_step(used, frozen, place, at).unwrap_err())
    };
    assert!(refusal(&replayed, &frozen, Some(&unseeded_place)).contains("ReplayedUnseededUnit"));
    assert!(refusal(&replayed, &unseeded_run, None).contains("ReplayedWithoutSeed"));
    let engine_run = json!({"graph_ids": ids, "cpu_seconds": 1.0, "wall_seconds": 1.0, "peak_rss_bytes": 1.0,
                            "engine_rc": 0, "engine_signal": null, "step1_seconds": 0.5,
                            "contraction_cpu_seconds": 1.0, "contraction_peak_rss_bytes": 2.0});
    assert!(refusal(&engine_run, &frozen, Some(&seeded_place)).contains("EngineRunInSeededRun"));
    assert_eq!(usage_engine_step(&engine_run, &frozen, Some(&unseeded_place), at).unwrap(), EngineStep::Ran(Some(0), None));
    assert_eq!(usage_engine_step(&engine_run, &unseeded_run, None, at).unwrap(), EngineStep::Ran(Some(0), None));
    let mut fabricated = replayed.clone();
    fabricated["engine_rc"] = json!(0);
    assert!(refusal(&fabricated, &frozen, Some(&seeded_place)).contains("ReplayedUsageMalformed"));
    let mut other_seed = replayed.clone();
    other_seed["seed_source"]["journal_sha256"] = json!("b".repeat(64));
    assert!(refusal(&other_seed, &frozen, Some(&seeded_place)).contains("SeedPartitionMismatch"));
    // THE PLAN refuses an expected list that is not the source's unfinished units: on a new run, on the sealed one
    let cfg = RunConfig::load(&run).unwrap();
    let inputs = cfg.resolved_inputs(&run);
    let options = super::engine_options_of_run(&run).unwrap();
    let pins = crate::multiplet::RunPins::of_backend(&cfg.backend).unwrap();
    let pin = |expected: &[UnitRef]| SeedPin { source_run: src.clone(), unseeded_units: expected.to_vec() };
    let fresh = root.path().join("fresh");
    std::fs::create_dir_all(&fresh).unwrap();
    let short = &unfinished[1..];
    let r = format!(
        "{:#}",
        seal_seed_partition(&fresh, &inputs, &pin(short), &options, &planned, &effective_switches(&[]), &pins_of_role(false))
            .unwrap_err()
    );
    assert!(r.contains("SeedPartitionMismatch") && r.contains("seed.unseeded_units"), "{r}");
    assert!(!seed_partition_path(&fresh).exists(), "a refused partition is not written");
    let r = format!(
        "{:#}",
        seal_seed_partition(&run, &inputs, &pin(short), &options, &planned, &effective_switches(&[]), &pins_of_role(false))
            .unwrap_err()
    );
    assert!(r.contains("SeedPartitionMismatch"), "{r}");
    assert_eq!(
        seal_seed_partition(&run, &inputs, &pin(&unfinished), &options, &planned, &effective_switches(&[]), &pins_of_role(false))
            .unwrap(),
        partition
    );
    // ... and a listed unit that the source also sealed (its barrier record names the kept unit too)
    barrier(&planned);
    let r = format!(
        "{:#}",
        seal_seed_partition(&fresh, &inputs, &pin(&planned), &options, &planned, &effective_switches(&[]), &pins_of_role(false))
            .unwrap_err()
    );
    assert!(r.contains("SeedPartitionMismatch") && r.contains("sealed in its results"), "{r}");
    assert_eq!(barrier(&unfinished), barrier_sha256, "the source's barrier record restored");
    // After the barrier: a FOREIGN but trailer-valid result of the kept unit (another input hash, build and proof) is
    // not a result of the source: against the barrier record of the verified state it is refused (`SeedRefused`, the
    // state hash) by the seal and by the frozen check (each worker start, plan and the barrier), while the seeded
    // unit, bound to its partition entry, admits the sealed bytes; with a barrier record of the state now, the unit
    // has no verified result and the plan refuses it (neither seeded nor listed unfinished)
    let mut kept_record = json!({
        "group": p.group, "chunk": p.chunk, "graph_ids_sha256": ids_sha, "records_sha256": records_sha256,
        "work_dir": "work/kept", "engine_rc": 0, "engine_signal": null,
    });
    kept_record[SEALED_JOURNAL_FIELD] = json!(journal_sha256);
    seal_source_result(&src, &unit, kept_record, true);
    let r = format!(
        "{:#}",
        seal_seed_partition(&fresh, &inputs, &pin(&unfinished), &options, &planned, &effective_switches(&[]), &pins_of_role(false))
            .unwrap_err()
    );
    assert!(r.contains("SeedRefused") && r.contains("state hash"), "{r}");
    let admitted = admit_seed(&pin(&unfinished), &frozen, &options, &entry, &ids_sha).unwrap();
    assert_eq!((admitted.records, admitted.journal), (seed.as_bytes().to_vec(), journal.as_bytes().to_vec()));
    let r = format!("{:#}", crate::multiplet::check_frozen(&run, &inputs, "default", &pins).unwrap_err());
    assert!(r.contains("SeedRefused") && r.contains("state hash"), "{r}");
    barrier(&unfinished);
    let r = format!(
        "{:#}",
        seal_seed_partition(&fresh, &inputs, &pin(&unfinished), &options, &planned, &effective_switches(&[]), &pins_of_role(false))
            .unwrap_err()
    );
    assert!(r.contains("SeedPartitionMismatch") && r.contains("the source sealed no result of it"), "{r}");
    assert!(!seed_partition_path(&fresh).exists(), "a refused partition is not written");
    seal(Some(journal_sha256.as_str()));
    assert_eq!(barrier(&unfinished), barrier_sha256, "the source's barrier record restored");
    // An OLD source unit record (no journal digest) is admitted under condition (1), and the unit replays
    seal(None);
    barrier(&unfinished);
    // ... the seal of a FRESH run admits it, exactly the entry (the legacy record's branch)
    let legacy = root.path().join("legacy");
    std::fs::create_dir_all(&legacy).unwrap();
    let legacy_partition = seal_seed_partition(
        &legacy,
        &inputs,
        &pin(&unfinished),
        &options,
        &planned,
        &effective_switches(&[]),
        &pins_of_role(false),
    )
    .unwrap();
    assert_eq!(legacy_partition.seeded_units, vec![entry.clone()]);
    let admitted = admit_seed(&pin(&unfinished), &frozen, &options, &entry, &ids_sha).unwrap();
    assert_eq!((admitted.records, admitted.journal), (seed.as_bytes().to_vec(), journal.as_bytes().to_vec()));
    // ... the seeded unit's usage guard: an engine that did not end with 0, the entry's usage digest the altered
    // usage's (so only the guard can refuse), refused by the guard's own words; restored, admitted again
    let usage_file = src.join("work/kept/usage.json");
    for (rc, signal) in [(json!(1), Value::Null), (json!(0), json!(9))] {
        let altered = json!({"graph_ids": ids, "engine_rc": rc, "engine_signal": signal}).to_string();
        std::fs::write(&usage_file, &altered).unwrap();
        let cloned = crate::multiplet::SeededUnit { usage_sha256: sha(altered.as_bytes()), ..entry.clone() };
        let r = format!("{:#}", admit_seed(&pin(&unfinished), &frozen, &options, &cloned, &ids_sha).unwrap_err());
        let guard = format!("{}: engine_rc {rc} and engine_signal {signal} (a seed is the", usage_file.display());
        assert!(r.contains("SeedRefused") && r.contains(&guard), "{r}");
        std::fs::write(&usage_file, &usage).unwrap();
        admit_seed(&pin(&unfinished), &frozen, &options, &entry, &ids_sha).unwrap();
    }
    let f = w.evaluate(&sunit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert!(f.stage == "records" && f.cause.contains("engine not run"), "{f}");
    // ... refused when its terminal finished line does not bind the sealed records
    std::fs::write(&journal_file, journal_binding(&"c".repeat(64))).unwrap();
    let r = format!("{:#}", admit_seed(&pin(&unfinished), &frozen, &options, &entry, &ids_sha).unwrap_err());
    assert!(r.contains("SeedRefused") && r.contains("completion check"), "{r}");
    // ... and a journal changed after the partition froze its sha256 (still bound to the records) is refused
    std::fs::write(&journal_file, journal.replacen("begin", "begun", 1)).unwrap();
    let f = w.evaluate(&sunit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert!(f.stage == "seed" && f.cause.contains("SeedPartitionMismatch"), "{f}");
    // REFUSED by name before any copy (stage seed): an altered journal against the sealed digest; the seeded unit by
    // its partition entry's journal_sha256, the seal by the sealed result's digest
    seal(Some(journal_sha256.as_str()));
    barrier(&unfinished);
    let f = w.evaluate(&sunit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert!(f.stage == "seed" && f.cause.contains("SeedPartitionMismatch"), "{f}");
    let r = format!(
        "{:#}",
        seal_seed_partition(&fresh, &inputs, &pin(&unfinished), &options, &planned, &effective_switches(&[]), &pins_of_role(false))
            .unwrap_err()
    );
    let named = format!("the sealed result's {SEALED_JOURNAL_FIELD}");
    assert!(r.contains("SeedPartitionMismatch") && r.contains(&named), "{r}");
    assert!(!seed_partition_path(&fresh).exists(), "a refused partition is not written");
    std::fs::write(&journal_file, &journal).unwrap();
    // records whose bytes are not the sealed sha256's
    std::fs::write(&kept, format!("{seed}{{}}\n")).unwrap();
    let f = w.evaluate(&sunit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert!(f.stage == "seed" && f.cause.contains("SeedRefused") && f.cause.contains("records_sha256"), "{f}");
}

/// The seeded run of `a_seeded_run_replays_its_seeded_units_and_runs_the_engine_on_its_unseeded_units`, built the same
/// way for the tests below. The source keeps ONE unit's direct outputs (its records, their journal, its usage) sealed
/// in a result file its own phase validation verifies (the journal's digest in the record), and its barrier record
/// names every other planned unit unfinished (L5, [`seeded_run_with`]: no barrier record); the run seeded from it has
/// its partition sealed, its identifiers frozen and its worker open.
struct SeededRun {
    root: tempfile::TempDir,
    /// The source run and the seeded run.
    src: PathBuf,
    run: PathBuf,
    /// The seeded run's worker.
    w: Box<dyn gammaloop_renorm::backend::UnitEvaluator>,
    /// The source's kept unit, and the same unit in the seeded run.
    unit: gammaloop_renorm::backend::UnitSpec,
    sunit: gammaloop_renorm::backend::UnitSpec,
    /// The kept unit's sealed record and the source's result file that holds it.
    record: Value,
    result_file: PathBuf,
    /// The kept unit's entry in the seeded run's sealed partition.
    entry: crate::multiplet::SeededUnit,
    /// The seeded run's frozen identifiers and its partition's bytes.
    frozen: Value,
    partition_bytes: Vec<u8>,
    /// The kept unit's records and journal.
    seed: String,
    journal: String,
    /// The source's unfinished units (its barrier record's) and every planned unit.
    unfinished: Vec<crate::multiplet::UnitRef>,
    planned: Vec<crate::multiplet::UnitRef>,
    /// The seeded run's inputs, engine options, `[backend]` and pins.
    inputs: BTreeMap<String, PathBuf>,
    options: Vec<String>,
    gc: super::GroupsConfig,
    pins: crate::multiplet::RunPins,
}

impl SeededRun {
    /// The seeded unit's admission against its partition entry (compute's call).
    fn admit(&self) -> Result<crate::multiplet::AdmittedSeed, String> {
        let pin = crate::multiplet::SeedPin { source_run: self.src.clone(), unseeded_units: self.unfinished.clone() };
        crate::multiplet::admit_seed(&pin, &self.frozen, &self.options, &self.entry, &self.entry.graph_ids_sha256)
            .map_err(|e| format!("{e:#}"))
    }

    /// The seeded run's frozen check (each worker start, plan and the barrier run it).
    fn check_frozen(&self) -> Result<Value, String> {
        crate::multiplet::check_frozen(&self.run, &self.inputs, "default", &self.pins).map_err(|e| format!("{e:#}"))
    }

    /// The plan's seal of the run directory `dir` with this run's configuration (`seal_seed_partition_of`): the seal's
    /// binding.
    fn seal_at(&self, dir: &Path) -> Result<Option<crate::multiplet::SeedSealBinding>, String> {
        super::seal_seed_partition_of(dir, &self.gc, &self.inputs).map_err(|e| format!("{e:#}"))
    }

    /// The frozen check of the run directory `dir` with the binding `seal`, as the plan and `groups-frozen` make the
    /// first freeze (`check_frozen_sealed`).
    fn freeze_at(&self, dir: &Path, seal: Option<&crate::multiplet::SeedSealBinding>) -> Result<Value, String> {
        crate::multiplet::check_frozen_sealed(dir, &self.inputs, "default", &self.pins, seal)
            .map_err(|e| format!("{e:#}"))
    }

    /// The `.commit` files of the seeded run's engine and contraction tool, a full commit each: a first freeze needs
    /// identified binaries (`check_identified`; the runner's identity is the test build's `GAMMALOOP_ID`, which the
    /// test runs set). Changes the run's frozen identifiers: a test calls it before the freeze it checks.
    fn identify_binaries(&self) {
        for input in ["engine", "contract_tool"] {
            let commit = PathBuf::from(format!("{}.commit", self.inputs[input].display()));
            write(&commit, "0123456789abcdef0123456789abcdef01234567\n");
        }
    }

    /// The worker's evaluation of the seeded unit: always a failure here (the stand-in records are no engine
    /// records).
    fn evaluate(&mut self) -> gammaloop_renorm::backend::UnitFailure {
        self.w.evaluate(&self.sunit, &mut gammaloop_renorm::backend::NoStore).unwrap_err()
    }

    /// A file of the source's kept unit.
    fn kept(&self, name: &str) -> PathBuf {
        self.src.join("work/kept").join(name)
    }

    /// Whether the stand-in engine ran in the seeded run's work of the seeded unit's group (the only unit these tests
    /// evaluate): its mark.
    fn engine_ran(&self) -> bool {
        let p: super::Payload = serde_json::from_value(self.sunit.payload.clone()).unwrap();
        std::fs::read_dir(self.run.join("work").join(&p.group))
            .map(|dirs| dirs.map(|e| e.unwrap().path()).any(|d| d.join("engine_saw").exists()))
            .unwrap_or(false)
    }
}

fn seeded_run() -> SeededRun {
    seeded_run_with(false)
}

/// [`seeded_run`]; with `l5`, a source STOPPED BEFORE ITS BARRIER: no barrier record, the node lock of its ended
/// drive; the seeded run's partition is derived (every other planned unit unfinished, the marker
/// [`crate::multiplet::SOURCE_STOPPED_BEFORE_BARRIER`]).
fn seeded_run_with(l5: bool) -> SeededRun {
    use crate::multiplet::{
        PartitionPlace, SEALED_JOURNAL_FIELD, SeededUnit, UnitRef, partition_place, seed_partition_path,
    };
    let root = tempfile::tempdir().unwrap();
    // ONE engine stand-in for both runs; it marks every start
    let script = "#!/bin/sh\necho ran > engine_saw\nexit 3\n";
    // THE SOURCE: one evaluation makes the generator's graph files (the stand-in writes no record: a failure)
    let (src, mut sw, units) = open_route_units(&root.path().join("source"), Route::Multiplet, Some(script), "");
    let unit = units[0].clone();
    let f = sw.evaluate(&unit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    assert_eq!(f.stage, "records", "{f}");
    let payload = |u: &gammaloop_renorm::backend::UnitSpec| -> super::Payload {
        serde_json::from_value(u.payload.clone()).unwrap()
    };
    let unit_ref = |u: &gammaloop_renorm::backend::UnitSpec| UnitRef { group: payload(u).group, chunk: payload(u).chunk };
    let p = payload(&unit);
    let listing: super::DotListing =
        serde_json::from_str(&std::fs::read_to_string(super::dots_dir(&src, &p.group).join("graphs.json")).unwrap())
            .unwrap();
    let ids = listing.ids[p.first..p.end].to_vec();
    let sha = |b: &[u8]| feynkit_renorm::group_graphs::sha256_hex(b);
    // the kept unit's outputs: the records, their journal (its finished line binds them), its usage
    let seed: String = ids.iter().map(|id| format!("{{\"graph\": {id:?}, \"kept\": true}}\n")).collect();
    let records_sha256 = file_sha256(&write(&src.join("work/kept/records.jsonl"), &seed)).unwrap();
    let journal = format!(
        "{{\"event\": \"begin\"}}\n{{\"event\": \"finished\", \"records_sha256\": {records_sha256:?}, \"records_bytes\": {}}}\n",
        seed.len()
    );
    write(&src.join("work/kept/records.jsonl.journal"), &journal);
    let usage = json!({"graph_ids": ids, "engine_rc": 0, "engine_signal": null}).to_string();
    write(&src.join("work/kept/usage.json"), &usage);
    let ids_sha = sha(ids.join("\n").as_bytes());
    let mut record = json!({
        "group": p.group, "chunk": p.chunk, "graph_ids_sha256": ids_sha, "records_sha256": records_sha256,
        "work_dir": "work/kept", "engine_rc": 0, "engine_signal": null,
    });
    record[SEALED_JOURNAL_FIELD] = json!(sha(journal.as_bytes()));
    // a result the source's own phase validation verifies, and its barrier record: every other unit unfinished
    let result_file = seal_source_result(&src, &unit, record.clone(), false);
    let planned: Vec<UnitRef> = units.iter().map(unit_ref).collect();
    let mut unfinished: Vec<UnitRef> = planned.iter().filter(|u| **u != unit_ref(&unit)).cloned().collect();
    unfinished.sort();
    if l5 {
        write(&src.join("nodes/node0.lock"), "");
    } else {
        source_barrier(&src, &unfinished);
    }
    // THE SEEDED RUN: its partition sealed at its first plan, frozen with its seed source, its worker open
    let listed: Vec<String> =
        unfinished.iter().map(|u| format!("{{ group = {:?}, chunk = {} }}", u.group, u.chunk)).collect();
    let extra = format!(
        "seed = {{ source_run = {:?}, unseeded_units = [{}] }}\n",
        src.display().to_string(),
        listed.join(", ")
    );
    let (run, w, sunits) = open_route_units(&root.path().join("seeded"), Route::Multiplet, Some(script), &extra);
    let frozen: Value = serde_json::from_str(&std::fs::read_to_string(super::frozen_path(&run)).unwrap()).unwrap();
    let partition_bytes = std::fs::read(seed_partition_path(&run)).unwrap();
    let entry = SeededUnit {
        group: p.group.clone(),
        chunk: p.chunk,
        graph_ids_sha256: ids_sha,
        work_dir: "work/kept".into(),
        records_sha256,
        journal_sha256: sha(journal.as_bytes()),
        usage_sha256: sha(usage.as_bytes()),
    };
    // the kept unit's place in the sealed partition is this entry
    let place = partition_place(&partition_bytes, &frozen["seed_source"], &p.group, p.chunk).unwrap();
    assert_eq!(place, PartitionPlace::Seeded(entry.clone()));
    let sunit = sunits.iter().find(|u| u.id == unit.id).unwrap().clone();
    let cfg = RunConfig::load(&run).unwrap();
    let inputs = cfg.resolved_inputs(&run);
    let options = super::engine_options_of_run(&run).unwrap();
    let gc: super::GroupsConfig = toml::Value::Table(cfg.backend.clone()).try_into().unwrap();
    let pins = crate::multiplet::RunPins::of_backend(&cfg.backend).unwrap();
    SeededRun {
        root,
        src,
        run,
        w,
        unit,
        sunit,
        record,
        result_file,
        entry,
        frozen,
        partition_bytes,
        seed,
        journal,
        unfinished,
        planned,
        inputs,
        options,
        gc,
        pins,
    }
}

/// A stale index entry is refused BY NAME before any copy. The source unit's `usage.json` changed by one byte after
/// the freeze (still the graphs and an engine that ended with 0): the seeded unit refuses at stage `seed`,
/// `SeedPartitionMismatch` naming the admitted `usage_sha256`, before the engine. Another VALID partition in place of
/// the sealed one: its sha256 is not the frozen one (`SeedPartitionMismatch`). Both restored, the unit replays.
#[test]
fn a_stale_index_entry_is_refused_by_name() {
    let mut fx = seeded_run();
    let sha = |b: &[u8]| feynkit_renorm::group_graphs::sha256_hex(b);
    // the usage, one byte more (a trailing newline: the same JSON)
    let usage_file = fx.kept("usage.json");
    let usage = std::fs::read(&usage_file).unwrap();
    let mut changed = usage.clone();
    changed.push(b'\n');
    std::fs::write(&usage_file, &changed).unwrap();
    let f = fx.evaluate();
    let named = format!("usage_sha256: {:?}", sha(&changed));
    assert!(f.stage == "seed" && f.cause.contains("SeedPartitionMismatch") && f.cause.contains(&named), "{f}");
    assert!(!fx.engine_ran(), "refused before the engine");
    std::fs::write(&usage_file, &usage).unwrap();
    // another VALID partition (its seeded unit's journal digest changed) in place of the sealed one
    let at = crate::multiplet::seed_partition_path(&fx.run);
    let sealed = String::from_utf8(fx.partition_bytes.clone()).unwrap();
    let other = sealed.replacen(&fx.entry.journal_sha256, &"0".repeat(64), 1);
    assert_ne!(other, sealed);
    assert!(serde_json::from_str::<crate::multiplet::SeedPartition>(&other).is_ok(), "a valid partition");
    std::fs::write(&at, &other).unwrap();
    let f = fx.evaluate();
    assert!(f.stage == "seed" && f.cause.contains("SeedPartitionMismatch"), "{f}");
    assert!(f.cause.contains("the run is frozen to"), "{f}");
    std::fs::write(&at, &fx.partition_bytes).unwrap();
    // both restored: the unit replays (past `seed`; the stand-in records are no engine records)
    let f = fx.evaluate();
    assert!(f.stage == "records" && f.cause.contains("engine not run"), "{f}");
    assert!(!fx.engine_ran(), "a seeded unit runs no engine");
}

/// A FOREIGN but trailer-valid result of the kept unit, written into the source after the run's partition was sealed
/// and frozen, never supplies a seed: (i) the seeded unit's admission reads no result file and admits exactly the
/// sealed records and journal; (ii) the frozen check (each worker start, plan and the barrier) refuses `SeedRefused`,
/// the barrier record's state hash; (iii) without a barrier record the frozen check refuses `FrozenIdentifier`
/// `seed_source`. Before and after (restored), the frozen check passes.
#[test]
fn a_foreign_trailer_valid_result_after_indexing_never_seeds() {
    let fx = seeded_run();
    fx.check_frozen().unwrap();
    seal_source_result(&fx.src, &fx.unit, fx.record.clone(), true);
    // (i)
    let admitted = fx.admit().unwrap();
    assert_eq!((admitted.records, admitted.journal), (fx.seed.as_bytes().to_vec(), fx.journal.as_bytes().to_vec()));
    // (ii)
    let r = fx.check_frozen().unwrap_err();
    assert!(r.contains("SeedRefused") && r.contains("state hash"), "{r}");
    // (iii) L5: the source's barrier record removed
    let barrier = Layout::new(&fx.src).merged_dir(super::PHASE).join("barrier.json");
    let barrier_bytes = std::fs::read(&barrier).unwrap();
    std::fs::remove_file(&barrier).unwrap();
    let r = fx.check_frozen().unwrap_err();
    assert!(r.contains("FrozenIdentifier") && r.contains("seed_source"), "{r}");
    // restored: the verified result and the barrier record
    seal_source_result(&fx.src, &fx.unit, fx.record.clone(), false);
    std::fs::write(&barrier, &barrier_bytes).unwrap();
    fx.check_frozen().unwrap();
}

/// An interrupted index write is never used. A fresh run whose first plan finds a TRUNCATED `seed_partition.json` (the
/// first half of the sealed bytes) and no freeze: the plan (its seal, then its first freeze, as `Groups::units`)
/// refuses `SeedPartitionMismatch` "not a seed partition" and writes no `frozen.json`. The same truncated bytes in the
/// seeded run: its seeded unit refuses at stage `seed`, before the engine. A leftover temporary of `create_exclusive`
/// beside the path (`gammaloop_renorm::fsutil::tmp_name`'s form, of another process, the half bytes in it) does not
/// stop a normal seal, which writes the sealed bytes and leaves the leftover unread.
#[test]
fn an_interrupted_index_write_is_never_used() {
    use crate::multiplet::seed_partition_path;
    let mut fx = seeded_run();
    let half = fx.partition_bytes[..fx.partition_bytes.len() / 2].to_vec();
    let plan = |dir: &Path| {
        super::seal_seed_partition_of(dir, &fx.gc, &fx.inputs)
            .and_then(|seal| crate::multiplet::check_frozen_sealed(dir, &fx.inputs, "default", &fx.pins, seal.as_ref()))
            .map_err(|e| format!("{e:#}"))
    };
    let fresh = fx.root.path().join("fresh");
    write(&seed_partition_path(&fresh), &half);
    let r = plan(&fresh).unwrap_err();
    assert!(r.contains("SeedPartitionMismatch") && r.contains("not a seed partition"), "{r}");
    assert!(!super::frozen_path(&fresh).exists(), "no freeze of a partition that does not read");
    assert_eq!(std::fs::read(seed_partition_path(&fresh)).unwrap(), half, "the truncated bytes left as found");
    // the truncated bytes in the seeded run: refused before the engine
    let at = seed_partition_path(&fx.run);
    std::fs::write(&at, &half).unwrap();
    let f = fx.evaluate();
    assert!(f.stage == "seed" && f.cause.contains("SeedPartitionMismatch"), "{f}");
    assert!(!fx.engine_ran(), "refused before the engine");
    std::fs::write(&at, &fx.partition_bytes).unwrap();
    // a writer killed between its temporary and the link, in another process (pid 1): `tmp_name`'s form
    let path = seed_partition_path(&fx.root.path().join("other"));
    let name = path.file_name().unwrap().to_string_lossy().into_owned();
    let form = format!(".{name}.tmp.{}.", gammaloop_renorm::fsutil::host_name());
    assert!(gammaloop_renorm::fsutil::tmp_name(&path).file_name().unwrap().to_string_lossy().starts_with(&form));
    let leftover = write(&path.with_file_name(format!("{form}1.1")), &half);
    super::seal_seed_partition_of(path.parent().unwrap(), &fx.gc, &fx.inputs).unwrap();
    assert_eq!(std::fs::read(&path).unwrap(), fx.partition_bytes);
    assert_eq!(std::fs::read(&leftover).unwrap(), half, "the leftover is not read");
}

/// The index names the barrier the freeze binds. After the freeze, the source's barrier record rewritten with another
/// `incomplete` list (another `record_sha256`): the frozen check refuses `FrozenIdentifier` `seed_source`. A
/// `frozen.json` naming another `barrier_record_sha256` than the partition's: the plan's seal refuses
/// `SeedPartitionMismatch` (`frozen_binds_partition`). Each restored, the frozen check and the seal pass.
#[test]
fn a_mismatched_barrier_or_marker_refuses() {
    let fx = seeded_run();
    let pin = crate::multiplet::SeedPin { source_run: fx.src.clone(), unseeded_units: fx.unfinished.clone() };
    let seal = || {
        crate::multiplet::seal_seed_partition(
            &fx.run,
            &fx.inputs,
            &pin,
            &fx.options,
            &fx.planned,
            &effective_switches(&[]),
            &pins_of_role(false),
        )
        .map_err(|e| format!("{e:#}"))
    };
    // another barrier record of the source (one unfinished unit fewer)
    let another = source_barrier(&fx.src, &fx.unfinished[1..]);
    assert_ne!(fx.frozen["seed_source"]["barrier_record_sha256"], another.as_str());
    let r = fx.check_frozen().unwrap_err();
    assert!(r.contains("FrozenIdentifier") && r.contains("seed_source"), "{r}");
    let restored = source_barrier(&fx.src, &fx.unfinished);
    assert_eq!(fx.frozen["seed_source"]["barrier_record_sha256"], restored.as_str(), "the barrier record restored");
    fx.check_frozen().unwrap();
    // a freeze naming another barrier than the partition's
    let frozen_file = super::frozen_path(&fx.run);
    let was = std::fs::read(&frozen_file).unwrap();
    let mut other = fx.frozen.clone();
    other["seed_source"]["barrier_record_sha256"] = json!("another barrier");
    std::fs::write(&frozen_file, other.to_string()).unwrap();
    let r = seal().unwrap_err();
    assert!(r.contains("SeedPartitionMismatch") && r.contains("the run's freeze binds the partition"), "{r}");
    std::fs::write(&frozen_file, &was).unwrap();
    let sealed: crate::multiplet::SeedPartition = serde_json::from_slice(&fx.partition_bytes).unwrap();
    assert_eq!(seal().unwrap(), sealed);
    fx.check_frozen().unwrap();
}

/// The per-unit cost: a seeded unit reads only its own files. After the freeze, the source's phase manifest and its
/// result files moved away: the seeded unit's admission still admits the same seed (no scan, no result file, no input
/// hash), the payload bytes it holds are exactly the kept unit's two files, and the worker's evaluation goes past
/// stage `seed`. The frozen check (the source-wide validation) refuses meanwhile, and passes again once the move is
/// undone.
#[test]
fn a_seeded_unit_reads_only_its_own_files() {
    let mut fx = seeded_run();
    let before = fx.admit().unwrap();
    let manifest = Layout::new(&fx.src).manifest(super::PHASE);
    let results = fx.src.join("results");
    assert!(manifest.exists() && fx.result_file.starts_with(&results), "{}", fx.result_file.display());
    let aside = fx.root.path().join("aside");
    std::fs::create_dir_all(&aside).unwrap();
    std::fs::rename(&manifest, aside.join("manifest.jsonl")).unwrap();
    std::fs::rename(&results, aside.join("results")).unwrap();
    let admitted = fx.admit().unwrap();
    assert_eq!(admitted, before);
    assert_eq!(admitted.records.len() + admitted.journal.len(), fx.seed.len() + fx.journal.len());
    let f = fx.evaluate();
    assert!(f.stage == "records" && f.cause.contains("engine not run"), "{f}");
    let r = fx.check_frozen().unwrap_err();
    assert!(r.contains("SeedRefused") && r.contains("no manifest of the phase"), "{r}");
    std::fs::rename(aside.join("manifest.jsonl"), &manifest).unwrap();
    std::fs::rename(aside.join("results"), &results).unwrap();
    fx.check_frozen().unwrap();
}

/// A source result replaced between the seal and the run's first freeze never freezes a results digest the partition
/// was not derived from. The source stopped before its barrier (no barrier record: the marker), a FRESH seeded run
/// directory sealed only (its binding, no `frozen.json`); the kept unit's verified result then REPLACED by a
/// foreign trailer-valid result (the marker and the kept unit's work files unchanged): the first freeze with the
/// seal's binding refuses `SeedPartitionMismatch` naming `results_digest` alone, the unbound frozen check refuses (no
/// seal), a worker refuses at its open, and the seal derived again refuses (the kept unit is now unfinished: the
/// double entry), each with no `frozen.json`. The original result restored and sealed again (the same binding): the
/// same partition serialised otherwise refuses naming `partition_sha256` alone, a barrier record written meanwhile
/// naming `barrier_record_sha256` alone. Restored, the bound first freeze publishes exactly the binding's three
/// values, and the unbound frozen check then passes. Needs an identified test build (`GAMMALOOP_ID`).
#[test]
fn result_replaced_between_seal_and_first_freeze() {
    use crate::multiplet::{SOURCE_STOPPED_BEFORE_BARRIER, SeedPartition, seed_partition_path, source_unfinished};
    let fx = seeded_run_with(true);
    let sha = |b: &[u8]| feynkit_renorm::group_graphs::sha256_hex(b);
    fx.identify_binaries();
    let run = fx.root.path().join("b1");
    std::fs::create_dir_all(&run).unwrap();
    let frozen_file = super::frozen_path(&run);
    let partition_file = seed_partition_path(&run);
    // (1) the seal only: the kept unit seeded, the binding of the L5 marker, no freeze
    let sealed = fx.seal_at(&run).unwrap().expect("a seal without a freeze binds the first freeze");
    assert!(!frozen_file.exists());
    let partition_bytes = std::fs::read(&partition_file).unwrap();
    let partition: SeedPartition = serde_json::from_slice(&partition_bytes).unwrap();
    assert_eq!(partition.seeded_units, vec![fx.entry.clone()]);
    assert_eq!(sealed.barrier_record_sha256, SOURCE_STOPPED_BEFORE_BARRIER);
    assert_eq!(sealed.partition_sha256, sha(&partition_bytes));
    assert_eq!(sealed.results_digest, crate::multiplet::seed_results_digest(&fx.src).unwrap());
    let work_files = || {
        ["records.jsonl", "records.jsonl.journal", "usage.json"].map(|n| sha(&std::fs::read(fx.kept(n)).unwrap()))
    };
    let work = work_files();
    // (2) the kept unit's verified result REPLACED by the foreign trailer-valid one: the marker and the work constant
    let result = std::fs::read(&fx.result_file).unwrap();
    assert_eq!(seal_source_result(&fx.src, &fx.unit, fx.record.clone(), true), fx.result_file);
    assert_ne!(std::fs::read(&fx.result_file).unwrap(), result);
    assert!(source_unfinished(&fx.src).unwrap().is_none(), "no barrier record: the marker");
    let pinned = crate::multiplet::with_pins(json!({}), &fx.pins, &run).unwrap();
    assert_eq!(pinned["seed_source"]["barrier_record_sha256"], json!(SOURCE_STOPPED_BEFORE_BARRIER));
    assert_eq!(pinned["seed_source"]["partition_sha256"], json!(sealed.partition_sha256));
    assert_ne!(pinned["seed_source"]["results_digest"], json!(sealed.results_digest));
    assert_eq!(work_files(), work, "the kept unit's work files unchanged");
    // (3) the first freeze with the seal's binding refuses by the results digest alone; the unbound check and a worker
    // refuse (no seal); nothing frozen, nothing copied
    let r = fx.freeze_at(&run, Some(&sealed)).unwrap_err();
    assert!(r.contains("SeedPartitionMismatch") && r.contains("results_digest: sealed"), "{r}");
    assert!(!r.contains("partition_sha256: sealed") && !r.contains("barrier_record_sha256: sealed"), "{r}");
    assert!(!frozen_file.exists(), "no freeze written");
    let r = format!("{:#}", crate::multiplet::check_frozen(&run, &fx.inputs, "default", &fx.pins).unwrap_err());
    assert!(r.contains("SeedPartitionMismatch") && r.contains("published only by its seal"), "{r}");
    assert!(!frozen_file.exists(), "no freeze written");
    let cfg = RunConfig::load(&fx.run).unwrap();
    let ctx = WorkerContext {
        run_dir: &run,
        node: 0,
        worker: 0,
        order: fx.gc.order,
        model: None,
        inputs: &fx.inputs,
        engine_wall_limit_s: 1.0,
        engine_second_wall_limit_s: 0.0,
        engine_rss_guard_mb: 0.0,
    };
    let opened = GroupsFactory.create(&cfg.backend, &run).unwrap().open_worker(&ctx);
    let r = format!("{:#}", opened.err().expect("the worker refuses at its open"));
    assert!(r.contains("SeedPartitionMismatch") && r.contains("published only by its seal"), "{r}");
    assert!(!frozen_file.exists() && !run.join("work").exists(), "nothing frozen, nothing copied");
    // (4) the seal derived again, still replaced: the kept unit is now unfinished, refused by the double entry
    let r = fx.seal_at(&run).unwrap_err();
    assert!(r.contains("SeedPartitionMismatch") && r.contains("seed.unseeded_units"), "{r}");
    assert_eq!(std::fs::read(&partition_file).unwrap(), partition_bytes, "the sealed partition left as found");
    assert!(!frozen_file.exists(), "no freeze written");
    // (5) the original result restored and sealed again: the same binding. The same partition serialised otherwise
    // refuses by its sha256 alone; a barrier record written meanwhile by its digest alone
    std::fs::write(&fx.result_file, &result).unwrap();
    let again = fx.seal_at(&run).unwrap().expect("no freeze yet: the seal binds the first freeze");
    assert_eq!(again, sealed);
    let compact = serde_json::to_vec(&partition).unwrap();
    assert_ne!(compact, partition_bytes);
    std::fs::write(&partition_file, &compact).unwrap();
    let r = fx.freeze_at(&run, Some(&again)).unwrap_err();
    assert!(r.contains("SeedPartitionMismatch") && r.contains("partition_sha256: sealed"), "{r}");
    assert!(!r.contains("results_digest: sealed") && !r.contains("barrier_record_sha256: sealed"), "{r}");
    assert!(!frozen_file.exists(), "no freeze written");
    std::fs::write(&partition_file, &partition_bytes).unwrap();
    let barrier = Layout::new(&fx.src).merged_dir(super::PHASE).join("barrier.json");
    let record_sha256 = source_barrier(&fx.src, &fx.unfinished);
    let r = fx.freeze_at(&run, Some(&again)).unwrap_err();
    assert!(r.contains("SeedPartitionMismatch") && r.contains("barrier_record_sha256: sealed"), "{r}");
    assert!(r.contains(&record_sha256), "{r}");
    assert!(!r.contains("results_digest: sealed") && !r.contains("partition_sha256: sealed"), "{r}");
    assert!(!frozen_file.exists(), "no freeze written");
    std::fs::remove_file(&barrier).unwrap();
    // (6) restored: the bound first freeze publishes the binding's three values; the unbound check then passes
    if !identified() {
        return not_tested(fx.freeze_at(&run, Some(&again)));
    }
    let frozen = fx.freeze_at(&run, Some(&again)).unwrap();
    let written: Value = serde_json::from_str(&std::fs::read_to_string(&frozen_file).unwrap()).unwrap();
    assert_eq!(written, frozen);
    for (k, v) in [
        ("partition_sha256", &sealed.partition_sha256),
        ("results_digest", &sealed.results_digest),
        ("barrier_record_sha256", &sealed.barrier_record_sha256),
    ] {
        assert_eq!(written["seed_source"][k], json!(v), "{k}");
    }
    crate::multiplet::check_frozen(&run, &fx.inputs, "default", &fx.pins).unwrap();
}

/// Result drift after a consistent freeze, the marker constant. The source stopped before its barrier; the seeded run
/// frozen through the bound path (the fixture's freeze removed, as a first plan interrupted after its seal: the seal
/// derived again, the same bytes, then the bound first freeze). ONLY the kept unit's verified result then replaced by
/// a foreign trailer-valid one (no barrier record written, the kept unit's work bytes unchanged): the results
/// digest is not the frozen one, and the frozen check refuses `FrozenIdentifier` naming `seed_source` alone. The
/// original bytes restored: the same digest, and the check passes.
#[test]
fn result_drift_with_constant_marker() {
    use crate::multiplet::{SOURCE_STOPPED_BEFORE_BARRIER, seed_results_digest, source_unfinished};
    let fx = seeded_run_with(true);
    let sha = |b: &[u8]| feynkit_renorm::group_graphs::sha256_hex(b);
    // the consistent freeze, through the bound path
    fx.identify_binaries();
    std::fs::remove_file(super::frozen_path(&fx.run)).unwrap();
    let seal = fx.seal_at(&fx.run).unwrap().expect("no freeze: the seal binds the first freeze");
    assert_eq!(seal.partition_sha256, sha(&fx.partition_bytes), "derived again: the same bytes");
    if !identified() {
        return not_tested(fx.freeze_at(&fx.run, Some(&seal)));
    }
    let frozen = fx.freeze_at(&fx.run, Some(&seal)).unwrap();
    assert_eq!(frozen["seed_source"]["barrier_record_sha256"], json!(SOURCE_STOPPED_BEFORE_BARRIER));
    fx.check_frozen().unwrap();
    let work_files =
        || ["records.jsonl", "records.jsonl.journal", "usage.json"].map(|n| std::fs::read(fx.kept(n)).unwrap());
    let work = work_files();
    // ONLY the kept unit's verified result changed: the foreign trailer-valid one
    let result = std::fs::read(&fx.result_file).unwrap();
    assert_eq!(seal_source_result(&fx.src, &fx.unit, fx.record.clone(), true), fx.result_file);
    assert!(source_unfinished(&fx.src).unwrap().is_none(), "no barrier record: the marker");
    let pinned = crate::multiplet::with_pins(json!({}), &fx.pins, &fx.run).unwrap();
    assert_eq!(pinned["seed_source"]["barrier_record_sha256"], frozen["seed_source"]["barrier_record_sha256"]);
    assert_eq!(work_files(), work, "the kept unit's work bytes unchanged");
    assert_ne!(json!(seed_results_digest(&fx.src).unwrap()), frozen["seed_source"]["results_digest"]);
    let r = fx.check_frozen().unwrap_err();
    assert!(r.contains("FrozenIdentifier") && r.contains("seed_source: frozen"), "{r}");
    assert_eq!(r.matches(": frozen ").count(), 1, "seed_source alone: {r}");
    // the original bytes restored: the same digest, the check passes
    std::fs::write(&fx.result_file, &result).unwrap();
    assert_eq!(json!(seed_results_digest(&fx.src).unwrap()), frozen["seed_source"]["results_digest"]);
    fx.check_frozen().unwrap();
}

/// The engine switches of the lookup `set` (a switch's name to its value, every other switch unset), resolved by the
/// engine's own resolvers. No process environment is read or set.
fn effective_switches(set: &[(&str, &str)]) -> gammalooprs::engine_switches::EffectiveSwitches {
    crate::multiplet::engine_switches_of(|n| {
        set.iter().find(|(k, _)| *k == n).map(|(_, v)| std::ffi::OsString::from(*v))
    })
    .expect("SETUP: the switches resolve")
}

/// The pins of a destination's role (`control`: `[backend] control_switches = true`).
fn pins_of_role(control: bool) -> crate::multiplet::RunPins {
    crate::multiplet::RunPins { control_switches: control, ..Default::default() }
}

impl SeededRun {
    /// `f` with the SOURCE's `frozen.json` edited by `edit`, its bytes restored after.
    fn with_source_identity<T>(&self, edit: impl FnOnce(&mut Value), f: impl FnOnce(&Self) -> T) -> T {
        let file = super::frozen_path(&self.src);
        let was = std::fs::read(&file).unwrap();
        let mut identity: Value = serde_json::from_slice(&was).unwrap();
        edit(&mut identity);
        std::fs::write(&file, identity.to_string()).unwrap();
        let out = f(self);
        std::fs::write(&file, &was).unwrap();
        out
    }

    /// The plan's seal of a FRESH run directory `name` with this run's inputs, as a destination whose EFFECTIVE
    /// switches are `switches` and whose role is `pins`; a refused seal writes no partition.
    fn seal_fresh(
        &self,
        name: &str,
        switches: &gammalooprs::engine_switches::EffectiveSwitches,
        pins: &crate::multiplet::RunPins,
    ) -> Result<(), String> {
        use crate::multiplet::{SeedPin, seal_seed_partition, seed_partition_path};
        let dir = self.root.path().join(name);
        std::fs::create_dir_all(&dir).unwrap();
        let pin = SeedPin { source_run: self.src.clone(), unseeded_units: self.unfinished.clone() };
        let sealed = seal_seed_partition(&dir, &self.inputs, &pin, &self.options, &self.planned, switches, pins);
        let written = seed_partition_path(&dir).exists();
        match sealed {
            Ok(_) => {
                assert!(written, "{name}: an admitted seal writes its partition");
                Ok(())
            }
            Err(e) => {
                assert!(!written, "{name}: a refused seal writes no partition");
                Err(format!("{e:#}"))
            }
        }
    }

    /// The seeded unit's admission (compute's call) against the destination identity `frozen`.
    fn admit_as(&self, frozen: &Value) -> Result<(), String> {
        let pin = crate::multiplet::SeedPin { source_run: self.src.clone(), unseeded_units: self.unfinished.clone() };
        crate::multiplet::admit_seed(&pin, frozen, &self.options, &self.entry, &self.entry.graph_ids_sha256)
            .map(|_| ())
            .map_err(|e| format!("{e:#}"))
    }

    /// This run's frozen identity with its switch binding `switches` and its role (`control`).
    fn frozen_as(&self, switches: &gammalooprs::engine_switches::EffectiveSwitches, control: bool) -> Value {
        use crate::multiplet::{ENGINE_SWITCHES, ENGINE_SWITCHES_CONTROL};
        let mut frozen = self.frozen.clone();
        frozen[ENGINE_SWITCHES] = json!(switches);
        let map = frozen.as_object_mut().unwrap();
        map.remove(ENGINE_SWITCHES_CONTROL);
        if control {
            map.insert(ENGINE_SWITCHES_CONTROL.to_owned(), json!(true));
        }
        frozen
    }
}

/// The positive control. The fixture's source and seeded run carry the PRODUCTION record (the five defaults, no role
/// key), as a first freeze records it; a production destination at the defaults is admitted at the seal (a fresh run
/// directory: the partition written) and at the unit (`admit_seed`), and the seeded run's frozen check passes on this
/// process's environment.
#[test]
fn a_production_source_seeds_a_production_destination() {
    use crate::multiplet::{ENGINE_SWITCHES, ENGINE_SWITCHES_CONTROL};
    let fx = seeded_run();
    let defaults = effective_switches(&[]);
    let source: Value = serde_json::from_str(&std::fs::read_to_string(super::frozen_path(&fx.src)).unwrap()).unwrap();
    for (who, identity) in [("the source", &source), ("the seeded run", &fx.frozen)] {
        assert_eq!(identity[ENGINE_SWITCHES], json!(defaults), "{who}: the production record");
        assert!(identity.get(ENGINE_SWITCHES_CONTROL).is_none(), "{who}: no role key on a production identity");
    }
    fx.check_frozen().unwrap();
    fx.seal_fresh("t5", &defaults, &pins_of_role(false)).unwrap();
    fx.admit().unwrap();
    assert_eq!(fx.frozen_as(&defaults, false), fx.frozen, "the helper's production identity is the fixture's");
}

/// A missing or malformed switch binding never counts as the defaults. The source's `frozen.json` without
/// `engine_switches`, with a map missing a switch, with a non-canonical value, or with a record that is no map:
/// refused `SeedRefused` at the seal (nothing written) and at the unit. The destination's identity without the record
/// (a legacy destination): refused at the unit. Each beside its positive control (the same pair with the production
/// record): admitted.
#[test]
fn a_missing_or_malformed_binding_is_refused_on_either_side() {
    use crate::multiplet::ENGINE_SWITCHES;
    use gammalooprs::engine_switches::FAST_RESTORE;
    let fx = seeded_run();
    let defaults = effective_switches(&[]);
    let mut partial = defaults.clone();
    partial.remove(FAST_RESTORE);
    let mut respelled = defaults.clone();
    respelled.insert(FAST_RESTORE.to_owned(), "ON".to_owned());
    let cases: [(&str, Option<Value>, &str); 4] = [
        ("t1_missing", None, "the seed source's frozen identity records no engine_switches"),
        ("t1_partial", Some(json!(partial)), "the seed source's engine_switches are not admitted by the engine"),
        ("t1_respelled", Some(json!(respelled)), "the seed source's engine_switches are not admitted by the engine"),
        ("t1_not_a_map", Some(json!(["on"])), "the seed source's engine_switches are not a map of names to values"),
    ];
    for (name, record, why) in cases {
        let edit = |identity: &mut Value| match &record {
            None => {
                identity.as_object_mut().unwrap().remove(ENGINE_SWITCHES);
            }
            Some(r) => identity[ENGINE_SWITCHES] = r.clone(),
        };
        let (seal, unit) = fx.with_source_identity(edit, |fx| {
            (fx.seal_fresh(name, &defaults, &pins_of_role(false)).unwrap_err(), fx.admit().unwrap_err())
        });
        for r in [seal, unit] {
            assert!(r.contains("SeedRefused") && r.contains(why), "{name}: {r}");
        }
    }
    // the destination without the record (a legacy destination)
    let mut legacy = fx.frozen.clone();
    legacy.as_object_mut().unwrap().remove(ENGINE_SWITCHES);
    let r = fx.admit_as(&legacy).unwrap_err();
    assert!(r.contains("SeedRefused") && r.contains("this run's frozen identity records no engine_switches"), "{r}");
    // the positive controls: the same pairs with the production record
    fx.seal_fresh("t1_ok", &defaults, &pins_of_role(false)).unwrap();
    fx.admit_as(&fx.frozen).unwrap();
}

/// A CONTROL source computed under `GAMMALOOP_FAST_RESTORE = shadow` (its control key set) never seeds a production
/// destination at the defaults: refused `SeedRefused` at the seal and at the unit, naming the switch with both
/// canonical values. The positive control: the source's own production record.
#[test]
fn a_shadow_control_source_never_seeds_production() {
    use crate::multiplet::{ENGINE_SWITCHES, ENGINE_SWITCHES_CONTROL};
    use gammalooprs::engine_switches::FAST_RESTORE;
    let fx = seeded_run();
    let defaults = effective_switches(&[]);
    let shadow = effective_switches(&[(FAST_RESTORE, "shadow")]);
    let edit = |identity: &mut Value| {
        identity[ENGINE_SWITCHES] = json!(shadow);
        identity[ENGINE_SWITCHES_CONTROL] = json!(true);
    };
    let (seal, unit) = fx.with_source_identity(edit, |fx| {
        (fx.seal_fresh("t2", &defaults, &pins_of_role(false)).unwrap_err(), fx.admit().unwrap_err())
    });
    let named = format!("{FAST_RESTORE}: the source shadow, this run on");
    for r in [seal, unit] {
        assert!(r.contains("SeedRefused") && r.contains(&named), "{r}");
    }
    fx.seal_fresh("t2_ok", &defaults, &pins_of_role(false)).unwrap();
    fx.admit().unwrap();
}

/// A CONTROL source whose five switches all hold their defaults never seeds a production destination: the maps
/// agree and the ROLES do not, refused `SeedRefused` at the seal and at the unit naming both roles. The positive
/// control: the same source without the control key.
#[test]
fn a_control_source_at_the_defaults_never_seeds_production() {
    use crate::multiplet::ENGINE_SWITCHES_CONTROL;
    let fx = seeded_run();
    let defaults = effective_switches(&[]);
    let edit = |identity: &mut Value| identity[ENGINE_SWITCHES_CONTROL] = json!(true);
    let (seal, unit) = fx.with_source_identity(edit, |fx| {
        (fx.seal_fresh("t3", &defaults, &pins_of_role(false)).unwrap_err(), fx.admit().unwrap_err())
    });
    for r in [seal, unit] {
        let roles = "the seed source is a control run and this run a production run";
        assert!(r.contains("SeedRefused") && r.contains(roles), "{r}");
    }
    fx.seal_fresh("t3_ok", &defaults, &pins_of_role(false)).unwrap();
    fx.admit().unwrap();
}

/// Controls seed controls, in isolation, and only with equal maps. A control source with the memo cap at 1048576
/// bytes and a control destination at the defaults: refused at the seal and at the unit, naming the cap. The same
/// pair with equal maps (the destination's cap 1048576 too): admitted at both.
#[test]
fn controls_seed_controls_only_with_equal_switches() {
    use crate::multiplet::{ENGINE_SWITCHES, ENGINE_SWITCHES_CONTROL};
    use gammalooprs::engine_switches::BMHV_MEMO_CAP_BYTES;
    let fx = seeded_run();
    let defaults = effective_switches(&[]);
    let capped = effective_switches(&[(BMHV_MEMO_CAP_BYTES, "1048576")]);
    let edit = |identity: &mut Value| {
        identity[ENGINE_SWITCHES] = json!(capped);
        identity[ENGINE_SWITCHES_CONTROL] = json!(true);
    };
    fx.with_source_identity(edit, |fx| {
        let named = format!("{BMHV_MEMO_CAP_BYTES}: the source 1048576, this run 134217728");
        let seal = fx.seal_fresh("t4", &defaults, &pins_of_role(true)).unwrap_err();
        let unit = fx.admit_as(&fx.frozen_as(&defaults, true)).unwrap_err();
        for r in [seal, unit] {
            assert!(r.contains("SeedRefused") && r.contains(&named), "{r}");
        }
        fx.seal_fresh("t4_ok", &capped, &pins_of_role(true)).unwrap();
        fx.admit_as(&fx.frozen_as(&capped, true)).unwrap();
    });
}

/// A PRODUCTION destination whose effective switches are off their defaults is refused `EngineSwitchNotProduction` at
/// the seal, before `seed_partition.json` exists; the same destination at the defaults seals. A CONTROL destination of
/// the same switches is refused only by the binding (the source's production record), `SeedRefused` naming the switch.
#[test]
fn the_seal_refuses_a_production_destination_off_its_defaults_before_writing() {
    use gammalooprs::engine_switches::FAST_RESTORE;
    let fx = seeded_run();
    let shadow = effective_switches(&[(FAST_RESTORE, "shadow")]);
    let r = fx.seal_fresh("t7", &shadow, &pins_of_role(false)).unwrap_err();
    assert!(r.contains("EngineSwitchNotProduction") && r.contains(FAST_RESTORE), "{r}");
    let r = fx.seal_fresh("t7_control", &shadow, &pins_of_role(true)).unwrap_err();
    assert!(r.contains("SeedRefused") && r.contains(&format!("{FAST_RESTORE}: the source on, this run shadow")), "{r}");
    fx.seal_fresh("t7_ok", &effective_switches(&[]), &pins_of_role(false)).unwrap();
}

/// The worker's open compares its EFFECTIVE environment with the frozen identity BEFORE any unit, so `admit_seed`
/// only ever sees an identity the open admitted. The open itself (`MultipletWorker::open` -> `check_frozen` ->
/// `check_frozen_sealed`) resolves this process's environment, which a test does not set; its two calls are run here
/// on the environment of a changed worker, built from a lookup: `identity_with_switches` refuses a production run
/// under shadow (`EngineSwitchNotProduction`), and on a control run `refuse_changed_identity` refuses the changed
/// switch by name (`FrozenIdentifier`). On the unchanged environment both pass, the open's frozen check passes, and
/// the unit admits the seed against that identity.
#[test]
fn a_worker_with_a_changed_environment_is_refused_at_open_before_any_admission() {
    use crate::multiplet::{ENGINE_SWITCHES, ENGINE_SWITCHES_CONTROL, identity_with_switches, refuse_changed_identity};
    use gammalooprs::engine_switches::FAST_RESTORE;
    let fx = seeded_run();
    let (defaults, shadow) = (effective_switches(&[]), effective_switches(&[(FAST_RESTORE, "shadow")]));
    // the identity computed now, before the switches are recorded (check_frozen_sealed's `now`)
    let mut now = fx.frozen.clone();
    now.as_object_mut().unwrap().remove(ENGINE_SWITCHES);
    now.as_object_mut().unwrap().remove(ENGINE_SWITCHES_CONTROL);
    // a production run: the changed worker is refused before any comparison
    let e = format!("{:#}", identity_with_switches(Some(&fx.frozen), now.clone(), &shadow, &fx.pins).unwrap_err());
    assert!(e.contains("EngineSwitchNotProduction") && e.contains(FAST_RESTORE), "{e}");
    // a control run frozen at the defaults: the changed switch refused by name
    let control = pins_of_role(true);
    let was = identity_with_switches(None, now.clone(), &defaults, &control).unwrap();
    let changed = identity_with_switches(Some(&was), now.clone(), &shadow, &control).unwrap();
    let e = format!("{:#}", refuse_changed_identity(&was, &changed).unwrap_err());
    assert!(e.contains("FrozenIdentifier") && e.contains(ENGINE_SWITCHES), "{e}");
    // the unchanged environment: the open's two calls pass, its frozen check passes, then the unit admits
    let same = identity_with_switches(Some(&fx.frozen), now, &defaults, &fx.pins).unwrap();
    refuse_changed_identity(&fx.frozen, &same).unwrap();
    assert_eq!(fx.check_frozen().unwrap(), fx.frozen, "the open's frozen identity is the one the unit admits against");
    fx.admit().unwrap();
}

/// Provenance. A source that was itself seeded (its frozen identity carries `seed_source`) under ANOTHER runner is
/// refused `SeedRefused` at the seal and at the unit, both runner digests named (no grandfathering); the same pair
/// with this run's runner (the test binary, which froze both) is admitted at both.
#[test]
fn a_seeded_source_of_another_runner_is_refused() {
    let fx = seeded_run();
    let defaults = effective_switches(&[]);
    let ours = fx.frozen["runner_sha256"].as_str().expect("SETUP: the seeded run's runner").to_owned();
    let other = "0".repeat(64);
    let seeded_by = |runner: String| {
        move |identity: &mut Value| {
            identity["seed_source"] = json!({"run_dir": "an earlier source"});
            identity["runner_sha256"] = json!(runner);
        }
    };
    let (seal, unit) = fx.with_source_identity(seeded_by(other.clone()), |fx| {
        (fx.seal_fresh("t8", &defaults, &pins_of_role(false)).unwrap_err(), fx.admit().unwrap_err())
    });
    for r in [seal, unit] {
        assert!(r.contains("SeedRefused") && r.contains("was itself seeded"), "{r}");
        assert!(r.contains(&other) && r.contains(&ours), "both runners named: {r}");
    }
    fx.with_source_identity(seeded_by(ours.clone()), |fx| {
        fx.seal_fresh("t8_ok", &defaults, &pins_of_role(false)).unwrap();
        fx.admit().unwrap();
    });
}

/// Strict canonical roles. `engine_switches_control` written `false`, as the string "true", or as null is MALFORMED,
/// never read as production: refused `SeedRefused` on the source's side (at the seal and at the unit) and on the
/// destination's side (at the unit; at the seal the destination's role is its pins, never written malformed). The
/// positive control: the key absent on both (production), admitted.
#[test]
fn a_malformed_control_key_is_refused_on_either_side() {
    use crate::multiplet::ENGINE_SWITCHES_CONTROL;
    let fx = seeded_run();
    let defaults = effective_switches(&[]);
    for (name, value) in [("t9_false", json!(false)), ("t9_string", json!("true")), ("t9_null", Value::Null)] {
        let edit = |identity: &mut Value| identity[ENGINE_SWITCHES_CONTROL] = value.clone();
        let (seal, unit) = fx.with_source_identity(edit, |fx| {
            (fx.seal_fresh(name, &defaults, &pins_of_role(false)).unwrap_err(), fx.admit().unwrap_err())
        });
        for r in [seal, unit] {
            let malformed = "the seed source's engine_switches_control is malformed";
            assert!(r.contains("SeedRefused") && r.contains(malformed), "{name}: {r}");
        }
        let mut frozen = fx.frozen.clone();
        frozen[ENGINE_SWITCHES_CONTROL] = value.clone();
        let r = fx.admit_as(&frozen).unwrap_err();
        let malformed = "this run's engine_switches_control is malformed";
        assert!(r.contains("SeedRefused") && r.contains(malformed), "{name}: {r}");
    }
    fx.seal_fresh("t9_ok", &defaults, &pins_of_role(false)).unwrap();
    fx.admit().unwrap();
}

/// `groups-dots` on a FROZEN multiplet run compares the run's identifiers before any generation, reuse or write of the
/// DOT cache (`crate::multiplet::admit_before_dots`). The rank table changed by whitespace only after the freeze is
/// refused by name (`FrozenIdentifier`, `rank_table_sha256`) with no DOT written and the freeze unchanged; restored,
/// the same admission passes and writes nothing (the generation itself, `ensure_dots`, is not run here).
#[test]
fn groups_dots_refuses_a_rank_table_changed_after_the_freeze_before_any_dot() {
    let root = tempfile::tempdir().unwrap();
    let (run, _w, _units) = open_route_units(root.path(), Route::Multiplet, None, "");
    let cfg = RunConfig::load(&run).unwrap();
    let inputs = cfg.resolved_inputs(&run);
    let rank = inputs["rank_table"].clone();
    let original = std::fs::read(&rank).unwrap();
    let frozen = std::fs::read(super::frozen_path(&run)).unwrap();
    assert!(!run.join("dots").exists(), "no DOT before groups-dots");
    let mut changed = original.clone();
    changed.push(b'\n');
    std::fs::write(&rank, &changed).unwrap();
    let args = vec!["--run".to_owned(), run.display().to_string(), "--jobs".to_owned(), "1".to_owned()];
    let e = format!("{:#}", crate::groups_status::dots_main(&args).unwrap_err());
    assert!(e.contains("REFUSED [FrozenIdentifier]") && e.contains("rank_table_sha256"), "{e}");
    assert!(!run.join("dots").exists(), "no DOT written on the refusal");
    assert_eq!(std::fs::read(super::frozen_path(&run)).unwrap(), frozen, "the freeze unchanged");
    std::fs::write(&rank, &original).unwrap();
    let pins = crate::multiplet::RunPins::of_backend(&cfg.backend).unwrap();
    crate::multiplet::admit_before_dots(&run, &inputs, "default", &pins).expect("the restored run is admitted");
    assert!(!run.join("dots").exists(), "the admission writes nothing");
    assert_eq!(std::fs::read(super::frozen_path(&run)).unwrap(), frozen, "the freeze unchanged");
}

/// A copied ORDER-TWO config with an ORDER-THREE plan is refused at the common freeze (`check_frozen_sealed`) BEFORE
/// the pre-use route's sealed-order exemption and before any write: `PlanMismatch`, no `frozen.json`. The corrected
/// config (order three; here a numeric port, which needs no record) then freezes, its identity without a pre-use
/// digest, and compares equal; the copied config is refused again at a later call, before the comparison.
#[test]
fn a_copied_order_two_config_with_an_order_three_plan_freezes_nothing_and_a_corrected_retry_freezes() {
    let root = tempfile::tempdir().unwrap();
    let ins = inputs(&root.path().join("inputs"), Route::Multiplet);
    // identified binaries: a first freeze needs them (`check_identified`; the runner's is the test build's)
    for input in ["engine", "contract_tool"] {
        write(&PathBuf::from(format!("{}.commit", ins[input].display())), "0123456789abcdef0123456789abcdef01234567\n");
    }
    // the plan of order three, of a numeric port (the fixture's model has no symbolic flavour space)
    let mut plan: Value = serde_json::from_str(&std::fs::read_to_string(&ins["plan"]).unwrap()).unwrap();
    plan["order"] = json!(3);
    plan["port_model"] = json!("sm_one_family");
    write(&ins["plan"], plan.to_string());
    let order = |o: u32| crate::multiplet::RunPins { run_order: Some(o), ..Default::default() };
    let run = root.path().join("run");
    std::fs::create_dir_all(&run).unwrap();
    let freeze = |o: u32| crate::multiplet::check_frozen_sealed(&run, &ins, "default", &order(o), None);
    let e = format!("{:#}", freeze(2).unwrap_err());
    assert!(e.contains("REFUSED [PlanMismatch]") && e.contains("the plan's order 3 (the run's 2)"), "{e}");
    assert!(!super::frozen_path(&run).exists(), "nothing frozen on the refusal");
    if !identified() {
        return not_tested(freeze(3).map_err(|e| format!("{e:#}")));
    }
    let frozen = freeze(3).expect("the corrected retry freezes");
    assert!(super::frozen_path(&run).exists());
    assert!(frozen.get(feynkit_renorm::group_plan::plan3::MODEL_ADMISSION_FIELD).is_none(), "{frozen}");
    assert_eq!(freeze(3).expect("compared equal"), frozen);
    let e = format!("{:#}", freeze(2).unwrap_err());
    assert!(e.contains("REFUSED [PlanMismatch]"), "{e}");
}

/// The inputs of a direct run (option A) of the half `cut` of order two: the model with one finite counterterm vertex
/// of loop order 1 (a copy of the quark-gluon rule), and the plan of a pair of ghost number 0 (`G_G`) and 1 (`G_gh_G`)
/// with the generator's counts of that half.
fn mixed_pair(ins: &BTreeMap<String, PathBuf>, cut: VertexCut) {
    let mut model: Value = serde_json::from_str(&std::fs::read_to_string(&ins["rules"]).unwrap()).unwrap();
    let (of, new) = ("S0_G_U_Ubar", "CT1_G_U_Ubar");
    let rules = model["vertex_rules"].as_array_mut().unwrap();
    let mut rule = rules.iter().find(|r| r["name"] == of).unwrap().clone();
    for (field, value) in [("name", json!(new)), ("operator", json!("Q1")), ("role", json!("ct_finite")), ("loop_order", json!(1))] {
        rule[field] = value;
    }
    rules.push(rule);
    let operator = json!({"name": "Q1", "loop_order": 1, "role": "ct_finite", "definition": "planted", "vertex_rules": [new]});
    model["operators"].as_array_mut().unwrap().push(operator);
    let block = &mut model["extensions"]["hepkit_renorm"];
    block["operators"]["Q1"] = json!({"laurent_powers": [0]});
    block["index_model"]["rules"][new] = block["index_model"]["rules"][of].clone();
    let text = model.to_string();
    std::fs::write(&ins["rules"], &text).unwrap();
    let mut rank: Value = serde_json::from_str(&std::fs::read_to_string(&ins["rank_table"]).unwrap()).unwrap();
    let rows = rank["layouts"]["multiplet"]["rules"].as_array_mut().unwrap();
    let mut row = rows.iter().find(|r| r["rule"] == of).unwrap().clone();
    row["rule"] = json!(new);
    rows.push(row);
    std::fs::write(&ins["rank_table"], rank.to_string()).unwrap();
    std::fs::write(&ins["settings"], "[global.generation.uv.lorentz_scheme]\nscheme = \"bmhv_direct\"\ndirect_option = \"A\"\n")
        .unwrap();
    let (scheme, generator) = super::load_generator(&ins["rules"]).unwrap();
    let mut plan = Plan3::read(&std::fs::read_to_string(&ins["plan"]).unwrap()).unwrap();
    plan.header.model_sha256 = file_sha256(&ins["rules"]).unwrap();
    plan.header.model_fingerprint = generator.fingerprint().to_string();
    plan.header.index_model_sha256 = feynkit_renorm::index_model::model_fingerprint(&model).unwrap();
    plan.header.vertex_cut = cut;
    for c in &mut plan.classes {
        c.ghost_number = i32::from(c.id == "G_gh_G");
        let GroupCount::Counted { per_loops, .. } = count_class(&generator, &scheme, 2, c, cut) else { panic!("{}", c.id) };
        assert!(per_loops.values().sum::<usize>() > 0, "{} under {}: {per_loops:?}", c.id, cut.describe());
        c.graphs = Some(per_loops);
    }
    std::fs::write(&ins["plan"], plan.to_json().to_string()).unwrap();
}

/// Makes the graph files of every class of the plan in `run`, as `groups-dots` does before the freeze, and gives the table
/// that a check of them writes.
fn graph_files(run: &Path, inputs: &BTreeMap<String, PathBuf>) -> String {
    let generator = super::load_generator(&inputs["rules"]).unwrap();
    let plan = Plan3::read_with_cut(&std::fs::read_to_string(&inputs["plan"]).unwrap()).unwrap();
    let mut table = format!("{}\n", super::CHECKED_GRAPHS_HEAD);
    for c in &plan.classes {
        let total = c.graphs.as_ref().unwrap().values().sum();
        let list = super::ensure_dots_cut(run, &generator, &c.id, &c.class_fields, &c.tuple(), plan.header.order as u32, total, plan.header.vertex_cut).unwrap();
        for id in &list.ids {
            let file = super::dots_dir(run, &c.id).join(format!("{id}.dot"));
            table += &format!("{}\t{id}\t{}\t{}\n", c.id, list.loops[id], file_sha256(&file).unwrap());
        }
    }
    table
}

/// A run of the counterterm graphs computes the bytes that were checked. A graph file or a list that was changed, is
/// missing or came later is refused before the engine starts, none is made again, and the engine reads the copy that
/// was compared.
#[test]
fn a_run_of_the_counterterm_graphs_takes_only_the_graph_files_that_were_checked() {
    let root = tempfile::tempdir().unwrap();
    let cut = "min_vertex_loop_order = 1\n";
    let (run, mut w, units) =
        open_route_units_edited(root.path(), Route::Multiplet, Some("#!/bin/sh\nexit 3\n"), cut, &|ins| mixed_pair(ins, VertexCut::Counterterms));
    let unit = units.iter().find(|u| u.payload["group"] == "G_gh_G").unwrap();
    let dots = super::dots_dir(&run, "G_gh_G");
    let (list, table) = (dots.join("graphs.json"), super::checked_graphs_path(&run));
    let listing: super::DotListing = serde_json::from_str(&std::fs::read_to_string(&list).unwrap()).unwrap();
    let first = dots.join(format!("{}.dot", listing.ids[0]));
    let mut failure = || w.evaluate(unit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
    let engine_ran = || std::fs::read_dir(run.join("work/G_gh_G")).is_ok_and(|mut d| d.any(|e| e.unwrap().path().join("commands.toml").exists()));

    let good = |path: &Path| std::fs::read_to_string(path).unwrap();
    let another_graph = {
        let mut l = listing.clone();
        let loops = l.loops.remove(&l.ids[0]).unwrap();
        l.ids[0] = "G_gh_G-0000000000000000".into();
        l.loops.insert(l.ids[0].clone(), loops);
        serde_json::to_string(&l).unwrap()
    };
    let one_less = good(&table).lines().filter(|l| !l.contains(&listing.ids[0])).map(|l| format!("{l}\n")).collect::<String>();
    let changes: [(&Path, Option<String>, &str); 6] = [
        (&first, Some(good(&first) + "\n"), "was checked"),
        (&first, None, "G_gh_G"),
        (&list, None, "after the freeze none are made"),
        (&list, Some(another_graph), "its list of graphs is not the one that was checked"),
        (&table, Some(one_less), "the run is frozen to"),
        (&table, None, "graphs.tsv"),
    ];
    for (path, to, says) in changes {
        let before = good(path);
        match &to {
            Some(text) => std::fs::write(path, text).unwrap(),
            None => std::fs::remove_file(path).unwrap(),
        }
        let f = failure();
        assert!(f.cause.contains("REFUSED [GraphsNotChecked]") && f.cause.contains(says), "{}: {f}", path.display());
        assert!(!engine_ran() && path.exists() == to.is_some(), "{}: nothing computed, nothing made again", path.display());
        std::fs::write(path, before).unwrap();
    }

    // the files as they were checked: the engine is started, on copies that no later change of the run's files reaches
    let f = failure();
    assert!(!f.cause.contains("GraphsNotChecked") && engine_ran(), "{f}");
    let work = std::fs::read_dir(run.join("work/G_gh_G")).unwrap().map(|e| e.unwrap().path()).find(|d| d.join("commands.toml").exists()).unwrap();
    let copy = work.join("dots").join(first.file_name().unwrap());
    assert!(std::fs::symlink_metadata(&copy).unwrap().is_file());
    let checked = good(&first);
    std::fs::write(&first, "changed").unwrap();
    assert_eq!(good(&copy), checked);
}

/// The freeze of a run of the counterterm graphs is made once, with the table of the check, and no start makes another
/// one. Planning before it freezes nothing.
#[test]
fn a_run_of_the_counterterm_graphs_is_frozen_once_with_its_checked_graph_files() {
    let root = tempfile::tempdir().unwrap();
    let ins = inputs_of(&root.path().join("inputs"), Route::Multiplet, true);
    mixed_pair(&ins, VertexCut::Counterterms);
    // identified binaries, as a first freeze needs them
    for input in ["engine", "contract_tool"] {
        write(&PathBuf::from(format!("{}.commit", ins[input].display())), "0123456789abcdef0123456789abcdef01234567\n");
    }
    let run = root.path().join("run");
    std::fs::create_dir_all(&run).unwrap();
    let config = render(&science(&ins, Route::Multiplet, "min_vertex_loop_order = 1\n"), &operations(), &worker_site(root.path(), "worker")).unwrap();
    std::fs::write(run.join("config.toml"), config).unwrap();
    let cfg = RunConfig::load(&run).unwrap();
    let inputs = cfg.resolved_inputs(&run);
    let pins = crate::multiplet::RunPins::of_backend(&cfg.backend).unwrap();
    let backend = GroupsFactory.create(&cfg.backend, &run).unwrap();
    let phase = &backend.phases().unwrap()[0];
    let units = backend.units(&gammaloop_renorm::backend::PlanContext { run_dir: &run, phase, model: None, inputs: &inputs }).unwrap();
    assert!(units.iter().any(|u| u.payload["external_space"] == "four_dimensional"));
    let frozen = super::frozen_path(&run);
    let start = || crate::multiplet::check_frozen(&run, &inputs, "default", &pins).map_err(|e| format!("{e:#}"));
    assert!(start().unwrap_err().contains("REFUSED [NotFrozen]") && !frozen.exists());

    let text = graph_files(&run, &inputs);
    let table = write(&root.path().join("check/graphs.tsv"), &text);
    let freeze = |table: &Path, sha256: &str| {
        crate::multiplet::freeze_with_graphs(&run, &inputs, "default", &pins, table, sha256).map_err(|e| format!("{e:#}"))
    };
    let refused = |r: Result<Value, String>, says: &str| {
        let e = r.unwrap_err();
        assert!(e.contains("REFUSED [GraphsNotChecked]") && e.contains(says) && !frozen.exists(), "{e}");
    };
    let sha = |text: &str| feynkit_renorm::group_graphs::sha256_hex(text.as_bytes());
    refused(freeze(&table, &sha("another table")), "the check states");
    // a class without a row that has a folder, as an empty class of `feynkit-group-graphs generate`
    std::fs::create_dir(run.join("dots/empty")).unwrap();
    refused(freeze(&table, &sha(&text)), "\"empty\"");
    std::fs::remove_dir(run.join("dots/empty")).unwrap();
    let less: String = text.lines().filter(|l| !l.starts_with("G_gh_G\t")).map(|l| format!("{l}\n")).collect();
    let without = write(&root.path().join("check/less.tsv"), &less);
    refused(freeze(&without, &sha(&less)), "\"G_gh_G\"");

    if !identified() {
        return not_tested(freeze(&table, &sha(&text)));
    }
    let identity = freeze(&table, &sha(&text)).unwrap();
    assert_eq!(identity[crate::multiplet::CHECKED_GRAPHS_SHA256], json!(sha(&text)));
    assert_eq!(start().unwrap(), identity);
    let e = freeze(&table, &sha(&text)).unwrap_err();
    assert!(e.contains("it exists"), "{e}");
    // the freeze is gone: no start makes it again
    std::fs::remove_file(&frozen).unwrap();
    assert!(start().unwrap_err().contains("REFUSED [NotFrozen]") && !frozen.exists());
    // of other graphs nothing is asked
    let uncut = crate::multiplet::RunPins::default();
    let e = format!("{:#}", crate::multiplet::freeze_with_graphs(&run, &inputs, "default", &uncut, &table, &sha(&text)).unwrap_err());
    assert!(e.contains("not one of the counterterm graphs"), "{e}");
}

/// In a direct run under either half of the vertex cut every class is computed in the external space of its own ghost
/// number in the plan, as the packed campaign computes its half of it. From the plan to the engine's command file and
/// back: the payload of the unit states the space, the engine's command has `--external-space four-dimensional` in
/// the class of ghost number one alone, and the raw records are taken in that space only. A stand-in engine that
/// obeys the command passes to the next check, one that ignores the option, or takes it for every class, is refused
/// `ExternalSpaceNotTheClass`. A run without a cut, or a tagged one, has the units, the command and the work
/// directories it had.
#[test]
fn under_a_vertex_cut_each_class_is_computed_in_the_space_of_its_ghost_number() {
    const OPTION: &str = " --external-space four-dimensional";
    // a raw record of every graph handed over; the space it states: after the command, never, always
    let engine = |space: &str| {
        format!(
            "#!/bin/sh\n{space} && s=', \"external_space\": \"four_dimensional\"'\nfor f in dots/*.dot; do b=${{f##*/}}\n\
             echo \"{{\\\"id\\\": \\\"${{b%.dot}}\\\", \\\"status\\\": \\\"ok\\\", \\\"key_form\\\": \\\"planted/1\\\"$s}}\" >> records.jsonl; done\n"
        )
    };
    let obeys = engine("grep -q -e '--external-space four-dimensional' commands.toml");
    let (never, always) = (engine("false"), engine("true"));
    let cut_lines = |cut: VertexCut| match cut {
        VertexCut::Uncut => "",
        VertexCut::LoopOrderZero => "max_vertex_loop_order = 0\n",
        VertexCut::Counterterms => "min_vertex_loop_order = 1\n",
    };
    // of the first unit of each class: the payload as written, the engine's command, the failure, the work directory
    let run = |cut: VertexCut, script: &str, direct: bool| {
        let root = tempfile::tempdir().unwrap();
        let edit = |ins: &BTreeMap<String, PathBuf>| {
            mixed_pair(ins, cut);
            if !direct {
                std::fs::write(&ins["settings"], "[a]\nb = 1\n").unwrap();
            }
        };
        let (run, mut w, units) =
            open_route_units_edited(root.path(), Route::Multiplet, Some(script), cut_lines(cut), &edit);
        let mut out = BTreeMap::new();
        for class in ["G_G", "G_gh_G"] {
            let unit = units.iter().find(|u| u.payload["group"] == class).unwrap();
            let f = w.evaluate(unit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
            let work: Vec<PathBuf> =
                std::fs::read_dir(run.join("work").join(class)).unwrap().map(|e| e.unwrap().path()).collect();
            assert_eq!(work.len(), 1, "{work:?}");
            let command = std::fs::read_to_string(work[0].join("commands.toml")).unwrap();
            let command = command.lines().find(|l| l.contains("renormalize")).unwrap().to_owned();
            let name = work[0].file_name().unwrap().to_str().unwrap().to_owned();
            out.insert(class, (unit.payload.get("external_space").cloned(), command, f, name));
        }
        out
    };
    for cut in [VertexCut::LoopOrderZero, VertexCut::Counterterms] {
        let at = cut.describe();
        let good = run(cut, &obeys, true);
        let (zero, one) = (&good["G_G"], &good["G_gh_G"]);
        assert_eq!((&zero.0, &one.0), (&Some(json!("d_dimensional")), &Some(json!("four_dimensional"))), "{at}");
        assert_eq!((zero.1.matches(OPTION).count(), one.1.matches(OPTION).count()), (0, 1), "{at}: {}", one.1);
        // the declarations agree with the classes: the next check of the records speaks
        assert_eq!((zero.2.stage.as_str(), one.2.stage.as_str()), ("key_form", "key_form"), "{at}: {} / {}", zero.2, one.2);
        // the two spaces exchanged, on either side
        let refused = |f: &gammaloop_renorm::backend::UnitFailure, says: &str| {
            assert_eq!(f.stage, "records", "{at}: {f}");
            assert!(f.cause.contains("REFUSED [ExternalSpaceNotTheClass]") && f.cause.contains(says), "{at}: {f}");
        };
        let ignores = run(cut, &never, true);
        assert_eq!(ignores["G_G"].2.stage, "key_form", "{at}");
        refused(&ignores["G_gh_G"].2, "is d_dimensional, the class four_dimensional");
        let everywhere = run(cut, &always, true);
        assert_eq!(everywhere["G_gh_G"].2.stage, "key_form", "{at}");
        refused(&everywhere["G_G"].2, "is four_dimensional, the class d_dimensional");
        // a tagged run has no such option (its space is no choice of the class)
        for (class, (space, command, _, _)) in run(cut, &obeys, false) {
            assert_eq!((space, command.contains("--external-space")), (None, false), "{at} {class}");
        }
    }
    // without a cut nothing of it: the space is the settings' for every class, and whatever the records state stands
    for script in [&obeys, &always] {
        for (class, (space, command, f, _)) in run(VertexCut::Uncut, script, true) {
            assert_eq!((space, command.contains("--external-space"), f.stage.as_str()), (None, false, "key_form"), "{class}: {f}");
        }
    }
}

/// The space is part of a unit's identity: its work directory is another one, so that no record of the other space is
/// ever reused; and what has one list of options for all classes, a seed and a seed's source, is refused under a cut.
#[test]
fn under_a_vertex_cut_the_space_is_in_the_work_path_and_no_seed_is_taken_or_given() {
    let root = tempfile::tempdir().unwrap();
    let cut = VertexCut::Counterterms;
    let line = "min_vertex_loop_order = 1\n";
    let (run, _w, units) =
        open_route_units_edited(root.path(), Route::Multiplet, Some("#!/bin/sh\nexit 3\n"), line, &|ins| mixed_pair(ins, cut));
    let cfg = RunConfig::load(&run).unwrap();
    let inputs = cfg.resolved_inputs(&run);
    let groups = Groups { cfg: toml::Value::Table(cfg.backend.clone()).try_into().unwrap() };
    let wctx = WorkerContext {
        run_dir: &run,
        node: 0,
        worker: 0,
        order: 2,
        model: None,
        inputs: &inputs,
        engine_wall_limit_s: 1.0,
        engine_second_wall_limit_s: 0.0,
        engine_rss_guard_mb: 0.0,
    };
    let OpenedWorker::Multiplet(w) = groups.open_typed(&wctx).unwrap() else { panic!("the multiplet route") };
    let unit = units.iter().find(|u| u.payload["group"] == "G_gh_G").unwrap();
    let mut p: super::Payload = serde_json::from_value(unit.payload.clone()).unwrap();
    let mut path = |space| {
        p.external_space = space;
        w.work_path(&p, &["g".to_owned()]).0
    };
    let (none, d, four) =
        (path(None), path(Some(ExternalSpace::DDimensional)), path(Some(ExternalSpace::FourDimensional)));
    assert_eq!(none, d, "the engine's own default needs no option");
    assert_ne!(d, four);
    // the run as a seed's source, and a seed for it
    let e = super::engine_options_of_run(&run).unwrap_err().to_string();
    assert!(e.contains("a run under a vertex cut") && e.contains("no one list of options"), "{e}");
    let mut backend = cfg.backend.clone();
    assert!(GroupsFactory.create(&backend, &run).is_ok());
    backend.insert("seed".into(), toml::Value::Table(toml::from_str("source_run = \"/no/such/run\"\nunseeded_units = []\n").unwrap()));
    let e = GroupsFactory.create(&backend, &run).err().expect("refused").to_string();
    assert!(e.contains("a seed under a vertex cut: not supported"), "{e}");
}

/// Under a vertex cut a run is planned only with a worker environment that campaign A's kit knows as well: any other
/// variable, by value or passed on, is refused by its name before the plan. A run without a cut is planned as before.
#[test]
fn under_a_vertex_cut_no_other_variable_reaches_the_workers() {
    for (cut, line) in [(VertexCut::Counterterms, "min_vertex_loop_order = 1\n"), (VertexCut::Uncut, "")] {
        let root = tempfile::tempdir().unwrap();
        let ins = inputs_of(&root.path().join("inputs"), Route::Multiplet, true);
        mixed_pair(&ins, cut);
        let planned = |name: &str, passed: &[&str], set: &[&str]| -> Result<usize, String> {
            let run = root.path().join(name);
            std::fs::create_dir_all(&run).unwrap();
            let mut site = worker_site(root.path(), "worker");
            site.workers.pass_env = passed.iter().map(|k| (*k).to_owned()).collect();
            site.workers.env = set.iter().map(|k| ((*k).to_owned(), "1".to_owned())).collect();
            let config = render(&science(&ins, Route::Multiplet, line), &operations(), &site).unwrap();
            std::fs::write(run.join("config.toml"), config).unwrap();
            let cfg = RunConfig::load(&run).unwrap();
            let inputs = cfg.resolved_inputs(&run);
            let now = crate::multiplet::multiplet_identity_of_runner(&inputs, "default", || Ok(runner())).unwrap();
            let pins = crate::multiplet::RunPins::of_backend(&cfg.backend).unwrap();
            // the plan does not look into the table of the checked graphs
            std::fs::write(super::checked_graphs_path(&run), "").unwrap();
            let now = crate::multiplet::with_pins(now, &pins, &run).unwrap();
            let now = crate::multiplet::with_engine_switches(now, &effective_switches(&[]), &pins).unwrap();
            std::fs::write(super::frozen_path(&run), serde_json::to_string_pretty(&now).unwrap()).unwrap();
            let backend: Box<dyn Backend> = GroupsFactory.create(&cfg.backend, &run).map_err(|e| format!("{e:#}"))?;
            let science = cfg.projection(backend.as_ref()).unwrap();
            let (build, _) = gammaloop_renorm::driver::run_build(backend.as_ref(), &cfg, &science).unwrap();
            let phase = &backend.phases().unwrap()[0];
            let layout = Layout::new(&run);
            gammaloop_renorm::driver::plan_manifest(backend.as_ref(), &cfg, &layout, phase, &inputs, &build, &science, 0)
                .map(|m| m.chunks.len())
                .map_err(|e| format!("{e:#}"))
        };
        let kit = ["SYMBOLICA_LICENSE", "SYMBOLICA_HIDE_BANNER", "RAYON_NUM_THREADS", "MALLOC_MMAP_THRESHOLD_", "GAMMALOOP_FAST_RESTORE"];
        assert!(planned("kit", &kit, &["MIMALLOC_ALLOW_THP"]).unwrap() > 0);
        let others: [(&str, &[&str], &[&str]); 3] = [
            ("GAMMALOOP_VAKINT_STRICT", &["GAMMALOOP_VAKINT_STRICT"], &[]),
            ("VAKINT_LOWERING", &[], &["VAKINT_LOWERING"]),
            ("gammaloop_fast_restore", &["gammaloop_fast_restore"], &[]),
        ];
        for (name, passed, set) in others {
            match planned(name, passed, set) {
                Err(e) => assert!(cut.is_cut() && e.contains("REFUSED [WorkerEnvironment]") && e.contains(name), "{e}"),
                Ok(chunks) => assert!(!cut.is_cut() && chunks > 0, "{name}"),
            }
        }
    }
}

/// The environment of the workers is a key of the site and in no digest of the plan: after an edit of it the run's
/// manifest is taken as it is. Under a vertex cut the edit is refused all the same, by its name, by whatever makes the
/// back-end anew, by a worker that opens and by the gate; in a run without a cut nobody looks.
#[test]
fn under_a_vertex_cut_an_environment_edited_after_the_plan_is_refused_by_every_later_step() {
    use crate::groups_gate::{Expect, GateArgs, Sealed, gate_run};
    let given = |r: Result<(), String>, cut: VertexCut, name: &str, at: &str| match r {
        Ok(()) => assert!(!cut.is_cut(), "{at}: {name} passed"),
        Err(e) => assert!(cut.is_cut() && e.contains("REFUSED [WorkerEnvironment]") && e.contains(name), "{at}: {e}"),
    };
    for (cut, line) in [(VertexCut::Counterterms, "min_vertex_loop_order = 1\n"), (VertexCut::Uncut, "")] {
        let root = tempfile::tempdir().unwrap();
        let (run, _w, _units) =
            open_route_units_edited(root.path(), Route::Multiplet, None, line, &|ins| mixed_pair(ins, cut));
        let list = write(&root.path().join("dot_only.sha256"), "");
        let gate = || {
            let args = GateArgs {
                run: run.clone(),
                sealed: Sealed { engine_commit: "e".into(), tool_commit: "t".into() },
                frozen: super::frozen_path(&run),
                dot_only_list: list.clone(),
                expect: Expect { generated: 2, empty: 0, graphs: 1, chunks: 1 },
                attempt: "A1".into(),
            };
            let (doc, passed) = gate_run(&args).unwrap();
            assert!(!passed, "a run without results");
            doc["refusals"].as_array().unwrap().iter().find(|r| r["name"] == "WorkerEnvironment").map(Value::to_string)
        };
        assert_eq!(gate(), None, "the run as planned");
        let made = GroupsFactory.create(&RunConfig::load(&run).unwrap().backend, &run).unwrap();
        let text = std::fs::read_to_string(run.join("config.toml")).unwrap();
        let (passed, set) = ("GAMMALOOP_RSTAR_TERMS", "GAMMALOOP_IR_HARD_DRYRUN");
        let value = toml::Value::Table(toml::Table::from_iter([(set.to_owned(), "1".into())]));
        for (key, name, value) in [("pass_env", passed, toml::Value::Array(vec![passed.into()])), ("env", set, value)] {
            let mut config: toml::Table = toml::from_str(&text).unwrap();
            config["workers"].as_table_mut().unwrap().insert(key.to_owned(), value);
            std::fs::write(run.join("config.toml"), toml::to_string(&config).unwrap()).unwrap();
            let cfg = RunConfig::load(&run).unwrap();
            let inputs = cfg.resolved_inputs(&run);
            // the manifest stands, of an own back-end that was made before the edit
            let science = cfg.projection(made.as_ref()).unwrap();
            let (build, _) = gammaloop_renorm::driver::run_build(made.as_ref(), &cfg, &science).unwrap();
            let (layout, phase) = (Layout::new(&run), &made.phases().unwrap()[0]);
            let manifest = std::fs::metadata(layout.manifest(&phase.id)).unwrap().modified().unwrap();
            gammaloop_renorm::driver::plan_manifest(made.as_ref(), &cfg, &layout, phase, &inputs, &build, &science, 0)
                .unwrap();
            assert_eq!(std::fs::metadata(layout.manifest(&phase.id)).unwrap().modified().unwrap(), manifest, "made anew");
            // the back-end, a worker, the gate
            given(GroupsFactory.create(&cfg.backend, &run).map(|_| ()).map_err(|e| format!("{e:#}")), cut, name, "create");
            let groups = Groups { cfg: toml::Value::Table(cfg.backend.clone()).try_into().unwrap() };
            let opened = groups.open_typed(&WorkerContext {
                run_dir: &run,
                node: 0,
                worker: 0,
                order: phase.order,
                model: None,
                inputs: &inputs,
                engine_wall_limit_s: 1.0,
                engine_second_wall_limit_s: 0.0,
                engine_rss_guard_mb: 0.0,
            });
            given(opened.map(|_| ()).map_err(|e| format!("{e:#}")), cut, name, "open");
            given(gate().map_or(Ok(()), Err), cut, name, "gate");
        }
    }
}

/// A worker under a vertex cut looks at its own environment as well, since the driver hands it every `SYMBOLICA_*` of
/// its shell and it can be started by hand: this test starts itself with one more variable and opens a worker there.
#[test]
fn under_a_vertex_cut_a_worker_refuses_an_engine_variable_in_its_own_environment() {
    const CHILD: &str = "RENORM_FOREST_TEST_OPENS_A_WORKER";
    if std::env::var_os(CHILD).is_some() {
        let root = tempfile::tempdir().unwrap();
        let edit = |ins: &BTreeMap<String, PathBuf>| mixed_pair(ins, VertexCut::Counterterms);
        open_route_units_edited(root.path(), Route::Multiplet, None, "min_vertex_loop_order = 1\n", &edit);
        return;
    }
    let here = module_path!().split_once("::").unwrap().1;
    let this = format!("{here}::under_a_vertex_cut_a_worker_refuses_an_engine_variable_in_its_own_environment");
    for (name, known) in [
        ("SYMBOLICA_HIDE_BANNER", true),
        ("GAMMALOOP_DYNDRV_STORE_CONFIG", true),
        ("SYMBOLICA_DATA_DIRECTORY", false),
        ("VAKINT_LOWERING", false),
    ] {
        let mut child = std::process::Command::new(std::env::current_exe().unwrap());
        let out = child.args(["--exact", &this, "--nocapture"]).env(CHILD, "1").env(name, "1").output().unwrap();
        let text = String::from_utf8_lossy(&out.stdout).into_owned() + &*String::from_utf8_lossy(&out.stderr);
        assert!(text.contains("running 1 test"), "{text}");
        assert_eq!(out.status.success(), known, "{name}: {text}");
        let refused = text.contains("REFUSED [WorkerEnvironment] the worker's own environment has") && text.contains(name);
        assert_eq!(refused, !known, "{name}: {text}");
    }
}

/// A unit that does not say its space, as the manifest of an older build has it, is refused before the engine starts:
/// it would be computed in the settings' space, whatever its class. So is a unit that says one where the plan gives none.
#[test]
fn under_a_vertex_cut_a_unit_without_its_space_is_refused_before_the_engine() {
    for (cut, line) in [(VertexCut::Counterterms, "min_vertex_loop_order = 1\n"), (VertexCut::Uncut, "")] {
        let root = tempfile::tempdir().unwrap();
        let (run, mut w, units) =
            open_route_units_edited(root.path(), Route::Multiplet, Some("#!/bin/sh\nexit 3\n"), line, &|ins| mixed_pair(ins, cut));
        for class in ["G_G", "G_gh_G"] {
            let mut unit = units.iter().find(|u| u.payload["group"] == class).unwrap().clone();
            let payload = unit.payload.as_object_mut().unwrap();
            if cut.is_cut() {
                payload.remove("external_space").expect("the plan states the space");
            } else {
                assert!(payload.insert("external_space".into(), json!("four_dimensional")).is_none());
            }
            let f = w.evaluate(&unit, &mut gammaloop_renorm::backend::NoStore).unwrap_err();
            assert_eq!(f.stage, "payload", "{class}: {f}");
            let said = if cut.is_cut() { "the unit states no external space" } else { "the unit states four_dimensional" };
            assert!(f.cause.contains("REFUSED [ExternalSpaceNotTheClass]") && f.cause.contains(said), "{class}: {f}");
            assert!(!run.join("work").exists() && run.join("dots").exists() == cut.is_cut(), "{class}: nothing written");
        }
    }
}
