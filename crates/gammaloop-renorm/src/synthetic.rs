//! The synthetic back-end: deterministic exact values, programmable time, memory, crash, refusal,
//! named error and failing checks. It exercises the driver's machinery without the forest. A
//! programmed refusal, named error, store miss or expired wall limit is a FAILED evaluation: never
//! a result.
//!
//! ```toml
//! [backend]
//! name = "synthetic"
//! build = "synthetic-1"
//! seed = 7
//! [[backend.phases]]
//! id = "o1.A"
//! order = 1
//! [[backend.phases]]
//! id = "o2.B"
//! order = 2
//! deps = ["o1.A"]
//! [[backend.classes]]
//! phase = "o1.A"
//! name = "A1"
//! units = 20
//! loops = 1
//! stratum = "L1"
//! time_ms = 50          # wall time of a unit
//! predicted_s = 0.05    # what the plan is told
//! rss_mb = 0            # memory a unit really touches
//! predicted_rss_mb = 10
//! inputs = ["model"]    # declared inputs; values depend on their bytes
//! samples = 2           # the first two units are check samples
//! store_put = true      # each unit appends "child:<unit>" to the Δ store
//! store_get = "A0"      # each unit reads "child:A0#<i mod n>" (computed on a miss)
//! [[backend.rules]]     # per-unit behaviour
//! units = ["A1#3"]
//! crash = 1             # abort on the first attempt (n attempts: n)
//! crash_after_ms = 10
//! refuse = "no diagram generated"
//! error = "VakintUnsupported"
//! wrong = "C1"
//! time_ms = 5000
//! rss_mb = 300
//! ```
//!
//! Unit ids are `<class>#<i>`. A unit's rows are `(r, k)` for `r` in `0..=1`,
//! `k` in `1..=loops`, value a small rational derived from a hash of the
//! seed, the unit id, the key and the sha256 of each declared input file.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};

use crate::backend::{
    Backend, BackendFactory, BarrierContext, BarrierOutcome, DeltaStore, OrderContext, PhaseSpec,
    PlanContext, Row, UnitEvaluator, UnitFailure, UnitOutcome, UnitSpec, WorkerContext,
};
use crate::fsutil::{create_exclusive, sha256_file, sha256_parts, write_atomic};

/// Factory of the synthetic back-end.
pub struct SyntheticFactory;

impl BackendFactory for SyntheticFactory {
    fn name(&self) -> &str {
        "synthetic"
    }
    fn create(&self, config: &toml::Table, run_dir: &Path) -> Result<Box<dyn Backend>> {
        let cfg: SynthConfig = toml::Value::Table(config.clone())
            .try_into()
            .wrap_err("[backend] of the synthetic back-end")?;
        let _ = run_dir;
        Ok(Box::new(Synthetic { cfg }))
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SynthConfig {
    name: String,
    #[serde(default = "default_build")]
    build: String,
    #[serde(default)]
    seed: u64,
    phases: Vec<SynthPhase>,
    #[serde(default)]
    classes: Vec<SynthClass>,
    #[serde(default)]
    rules: Vec<SynthRule>,
    /// A barrier check that fails (name), to test that a failing check stops.
    #[serde(default)]
    barrier_fail: Option<String>,
    /// `open_worker` fails (a worker that cannot load its model).
    #[serde(default)]
    open_fail: bool,
    /// The barrier reads this run input (no unit does) and fails its check
    /// `barrier_input_accepted` if the file says `refuse`.
    #[serde(default)]
    barrier_input: Option<String>,
}

/// THE TEST HARNESS'S SWITCHES: two switches of the synthetic back-end that no decision about values reads are not
/// members of its `[backend]` table (so not of the science text) but variables of the environment of the process
/// that reads them (a test sets them; a sealed package has no place for them). `GAMMALOOP_RENORM_SYNTHETIC_ECHO`
/// (any value): `open_worker` and the barrier write the operations values the driver handed them to
/// `RUN/echo/worker.n<node>.w<worker>.json` and `RUN/echo/barrier.<phase>.json` (work files), so that a test sees
/// them arrive where an engine's back-end takes them (the wall limit, the barrier's ceiling); the workers get it
/// through `[workers] env` (site). `GAMMALOOP_RENORM_SYNTHETIC_FAIL_WHILE` (a file name relative to the run
/// directory): a TRANSIENT barrier failure, the check `transient` fails while that file exists (the configuration,
/// the inputs and the results stay the same when it goes: a killed sum or a full disk at the barrier). Two more
/// only delay or write a side file: `GAMMALOOP_RENORM_SYNTHETIC_BARRIER_SLEEP_MS` (milliseconds): the barrier
/// sleeps this long (a test changes an input during it); `GAMMALOOP_RENORM_SYNTHETIC_BARRIER_DETAIL` (any value):
/// the barrier also writes a file that is no named output, `outputs/detail/<phase>.txt` (as the forest's run
/// directory of records).
pub const ECHO_ENV: &str = "GAMMALOOP_RENORM_SYNTHETIC_ECHO";
/// See [`ECHO_ENV`].
pub const FAIL_WHILE_ENV: &str = "GAMMALOOP_RENORM_SYNTHETIC_FAIL_WHILE";
/// See [`ECHO_ENV`].
pub const BARRIER_SLEEP_ENV: &str = "GAMMALOOP_RENORM_SYNTHETIC_BARRIER_SLEEP_MS";
/// See [`ECHO_ENV`].
pub const BARRIER_DETAIL_ENV: &str = "GAMMALOOP_RENORM_SYNTHETIC_BARRIER_DETAIL";
/// `open_worker` sleeps this many milliseconds (a worker busy before its first unit).
pub const OPEN_SLEEP_ENV: &str = "GAMMALOOP_RENORM_SYNTHETIC_OPEN_SLEEP_MS";

fn default_build() -> String {
    "synthetic-1".into()
}

/// A file of [`ECHO_ENV`] (a work file of a test).
fn echo(path: &Path, value: &serde_json::Value) -> Result<()> {
    if let Some(d) = path.parent() {
        std::fs::create_dir_all(d)?;
    }
    write_atomic(path, format!("{value}\n").as_bytes())
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SynthPhase {
    id: String,
    order: u32,
    #[serde(default)]
    deps: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SynthClass {
    phase: String,
    name: String,
    units: usize,
    #[serde(default = "one")]
    loops: u32,
    #[serde(default)]
    stratum: Option<String>,
    #[serde(default)]
    time_ms: u64,
    #[serde(default)]
    predicted_s: Option<f64>,
    #[serde(default)]
    rss_mb: f64,
    #[serde(default)]
    predicted_rss_mb: Option<f64>,
    #[serde(default)]
    inputs: Vec<String>,
    #[serde(default)]
    samples: usize,
    #[serde(default)]
    last: bool,
    /// The class's predictions are assumed (as the forest's): the driver
    /// replaces them from measurements or runs its units alone.
    #[serde(default)]
    assumed: bool,
    #[serde(default)]
    store_put: bool,
    #[serde(default)]
    store_get: Option<String>,
    /// The number of units (and a variant that enters their values) read
    /// from this run input at planning: its text is `"<n> [<variant>]"`.
    #[serde(default)]
    units_from: Option<String>,
    /// The store of `store_get`'s phase is read without being declared (a
    /// back-end defect the driver must catch).
    #[serde(default)]
    store_get_undeclared: bool,
    /// A store miss is a failure (`StoreMiss`) instead of computed.
    #[serde(default)]
    store_miss_error: bool,
    /// Each unit's result carries a record of this many KiB (as a forest
    /// record carries its keys): the barrier's memory must not grow with them.
    #[serde(default)]
    record_kb: usize,
}

fn one() -> u32 {
    1
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct SynthRule {
    units: Vec<String>,
    #[serde(default)]
    crash: u32,
    #[serde(default)]
    crash_after_ms: u64,
    #[serde(default)]
    refuse: Option<String>,
    #[serde(default)]
    error: Option<String>,
    #[serde(default)]
    wrong: Option<String>,
    #[serde(default)]
    time_ms: Option<u64>,
    #[serde(default)]
    rss_mb: Option<f64>,
    #[serde(default)]
    predicted_rss_mb: Option<f64>,
}

/// The payload a synthetic unit carries to the worker.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
struct Payload {
    #[serde(default)]
    variant: String,
    index: usize,
    time_ms: u64,
    rss_mb: f64,
    store_put: bool,
    store_get: Option<String>,
    #[serde(default)]
    store_miss_error: bool,
    #[serde(default)]
    record_kb: usize,
    crash: u32,
    crash_after_ms: u64,
    refuse: Option<String>,
    error: Option<String>,
    wrong: Option<String>,
}

struct Synthetic {
    cfg: SynthConfig,
}

impl Synthetic {
    fn rule_for(&self, unit: &str) -> SynthRule {
        let mut r = SynthRule::default();
        for rule in &self.cfg.rules {
            if rule.units.iter().any(|u| u == unit) {
                r.crash = r.crash.max(rule.crash);
                r.crash_after_ms = r.crash_after_ms.max(rule.crash_after_ms);
                r.refuse = r.refuse.or(rule.refuse.clone());
                r.error = r.error.or(rule.error.clone());
                r.wrong = r.wrong.or(rule.wrong.clone());
                r.time_ms = r.time_ms.or(rule.time_ms);
                r.rss_mb = r.rss_mb.or(rule.rss_mb);
                r.predicted_rss_mb = r.predicted_rss_mb.or(rule.predicted_rss_mb);
            }
        }
        r
    }
}

/// An exact rational `p/q` (`q > 0`, reduced).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Rational {
    pub p: i128,
    pub q: i128,
}

fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

impl Rational {
    pub fn new(p: i128, q: i128) -> Result<Rational> {
        if q == 0 {
            return Err(eyre!("zero denominator"));
        }
        let g = gcd(p, q).max(1);
        let s = if q < 0 { -1 } else { 1 };
        Ok(Rational {
            p: s * p / g,
            q: s * q / g,
        })
    }
    pub fn parse(t: &str) -> Result<Rational> {
        let (p, q) = t.split_once('/').unwrap_or((t, "1"));
        Rational::new(
            p.trim().parse().wrap_err_with(|| format!("value {t:?}"))?,
            q.trim().parse().wrap_err_with(|| format!("value {t:?}"))?,
        )
    }
    pub fn plus(self, o: Rational) -> Result<Rational> {
        let p = self
            .p
            .checked_mul(o.q)
            .and_then(|a| o.p.checked_mul(self.q).and_then(|b| a.checked_add(b)))
            .ok_or_else(|| eyre!("rational overflow"))?;
        let q = self
            .q
            .checked_mul(o.q)
            .ok_or_else(|| eyre!("rational overflow"))?;
        Rational::new(p, q)
    }
}

impl std::fmt::Display for Rational {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.q == 1 {
            write!(f, "{}", self.p)
        } else {
            write!(f, "{}/{}", self.p, self.q)
        }
    }
}

fn hash_u64(parts: &[String]) -> u64 {
    let h = sha256_parts(parts);
    u64::from_str_radix(&h[..15], 16).unwrap_or(0)
}

fn small_rational(h: u64) -> Rational {
    const DEN: [i128; 6] = [1, 2, 3, 4, 6, 12];
    let p = (h % 97) as i128 - 48;
    let q = DEN[((h / 97) % 6) as usize];
    Rational::new(p, q).expect("nonzero denominator")
}

impl Backend for Synthetic {
    fn name(&self) -> &str {
        "synthetic"
    }

    fn build_id(&self) -> String {
        self.cfg.build.clone()
    }

    /// The synthetic back-end's science: EVERY member of its typed table, each read by the simulation: name; build;
    /// seed (the values); phases (id, order, deps: the plan); classes (phase, name, units, loops, stratum, time_ms,
    /// predicted_s, rss_mb, predicted_rss_mb, inputs, samples, last, assumed, store_put, store_get, units_from,
    /// store_get_undeclared, store_miss_error, record_kb: the plan, the values and the units' simulated behaviour);
    /// rules (units, crash, crash_after_ms, refuse, error, wrong, time_ms, rss_mb, predicted_rss_mb: programmed
    /// outcomes and behaviour); barrier_fail, open_fail, barrier_input (a run input's NAME): the barrier's simulated
    /// checks. The output-only echo, the run-relative failure sentinel, the barrier's delay and its side file are
    /// environment variables of the test harness ([`ECHO_ENV`], [`FAIL_WHILE_ENV`], [`BARRIER_SLEEP_ENV`],
    /// [`BARRIER_DETAIL_ENV`]), not members.
    fn science(&self) -> Result<toml::Value> {
        Ok(toml::Value::try_from(&self.cfg)?)
    }

    fn phases(&self) -> Result<Vec<PhaseSpec>> {
        Ok(self
            .cfg
            .phases
            .iter()
            .map(|p| PhaseSpec {
                id: p.id.clone(),
                order: p.order,
                deps: p.deps.clone(),
                has_units: self.cfg.classes.iter().any(|c| c.phase == p.id),
                plan_inputs: {
                    let mut v: Vec<String> = self
                        .cfg
                        .classes
                        .iter()
                        .filter(|c| c.phase == p.id)
                        .filter_map(|c| c.units_from.clone())
                        .collect();
                    v.sort();
                    v.dedup();
                    v
                },
                optional_inputs: vec![],
            })
            .collect())
    }

    fn units(&self, ctx: &PlanContext) -> Result<Vec<UnitSpec>> {
        let mut out = Vec::new();
        for c in self.cfg.classes.iter().filter(|c| c.phase == ctx.phase.id) {
            let (n, variant) = match &c.units_from {
                None => (c.units, String::new()),
                Some(name) => {
                    let p = ctx.inputs.get(name).ok_or_else(|| {
                        eyre!("plan input {name:?} of class {} not given", c.name)
                    })?;
                    let text = std::fs::read_to_string(p)?;
                    let mut it = text.split_whitespace();
                    let n: usize = it
                        .next()
                        .ok_or_else(|| eyre!("{}: empty", p.display()))?
                        .parse()?;
                    (n, it.next().unwrap_or("").to_owned())
                }
            };
            // the store a unit reads is one of its inputs
            let mut inputs = c.inputs.clone();
            if let Some(src) = &c.store_get {
                let ph = self
                    .cfg
                    .classes
                    .iter()
                    .find(|x| &x.name == src)
                    .map(|x| x.phase.clone())
                    .ok_or_else(|| eyre!("store_get {src:?}: no such class"))?;
                if ph != c.phase && !c.store_get_undeclared {
                    inputs.push(format!("{ph}.store"));
                }
            }
            for i in 0..n {
                let id = format!("{}#{i}", c.name);
                let r = self.rule_for(&id);
                let time_ms = r.time_ms.unwrap_or(c.time_ms);
                let rss_mb = r.rss_mb.unwrap_or(c.rss_mb);
                let payload = Payload {
                    variant: variant.clone(),
                    index: i,
                    time_ms,
                    rss_mb,
                    store_put: c.store_put,
                    store_get: c.store_get.clone(),
                    store_miss_error: c.store_miss_error,
                    record_kb: c.record_kb,
                    crash: r.crash,
                    crash_after_ms: r.crash_after_ms,
                    refuse: r.refuse.clone(),
                    error: r.error.clone(),
                    wrong: r.wrong.clone(),
                };
                out.push(UnitSpec {
                    id: id.clone(),
                    class: c.name.clone(),
                    stratum: c.stratum.clone().unwrap_or_else(|| format!("L{}", c.loops)),
                    loops: c.loops,
                    // a root-family set, then a certificate
                    sort_key: format!("f{}.{:08}", i % 3, i),
                    predicted_s: c.predicted_s.unwrap_or(time_ms as f64 / 1000.0),
                    predicted_rss_mb: r
                        .predicted_rss_mb
                        .or(c.predicted_rss_mb)
                        .unwrap_or(rss_mb + 10.0),
                    sample: i < c.samples,
                    last: c.last,
                    inputs: inputs.clone(),
                    payload: serde_json::to_value(&payload)?,
                    assumed: c.assumed,
                    alone: false,
                    rss_ceiling_mb: None,
                    schedule: None,
                    after: Vec::new(),
                    start_check: None,
                });
            }
        }
        Ok(out)
    }

    fn classes(&self, ctx: &PlanContext) -> Result<Vec<String>> {
        Ok(self
            .cfg
            .classes
            .iter()
            .filter(|c| c.phase == ctx.phase.id)
            .map(|c| c.name.clone())
            .collect())
    }

    fn open_worker(&self, ctx: &WorkerContext) -> Result<Box<dyn UnitEvaluator>> {
        if self.cfg.open_fail {
            return Err(eyre!("programmed failure to open the worker side"));
        }
        if let Some(ms) = std::env::var(OPEN_SLEEP_ENV).ok().and_then(|v| v.parse().ok()) {
            std::thread::sleep(std::time::Duration::from_millis(ms));
        }
        if std::env::var_os(ECHO_ENV).is_some() {
            echo(
                &ctx.run_dir.join("echo").join(format!("worker.n{}.w{}.json", ctx.node, ctx.worker)),
                &serde_json::json!({"engine_wall_limit_s": ctx.engine_wall_limit_s}),
            )?;
        }
        Ok(Box::new(SynthWorker {
            wall_limit_s: ctx.engine_wall_limit_s,
            seed: self.cfg.seed,
            run_dir: ctx.run_dir.to_owned(),
            inputs: ctx.inputs.clone(),
            input_shas: BTreeMap::new(),
            classes: self
                .cfg
                .classes
                .iter()
                .map(|c| (c.name.clone(), (c.units, c.loops)))
                .collect(),
        }))
    }

    fn barrier(&self, ctx: &BarrierContext) -> Result<BarrierOutcome> {
        if let Some(ms) = std::env::var(BARRIER_SLEEP_ENV).ok().and_then(|v| v.parse::<u64>().ok()) {
            std::thread::sleep(std::time::Duration::from_millis(ms));
        }
        if std::env::var_os(ECHO_ENV).is_some() {
            echo(
                &ctx.run_dir.join("echo").join(format!("barrier.{}.json", ctx.phase.id)),
                &serde_json::json!({"engine_wall_limit_s": ctx.engine_wall_limit_s,
                    "barrier_memory_max_mb": ctx.barrier_memory_max_mb}),
            )?;
        }
        let mut out = BarrierOutcome::default();
        let sums_path = ctx.out_dir.join("synthetic_sums.json");
        let mut text = serde_json::to_string_pretty(&ctx.sums.classes)?;
        text.push('\n');
        write_atomic(&sums_path, text.as_bytes())?;
        out.outputs
            .insert(format!("{}.sums", ctx.phase.id), sums_path);
        // as the real routes' barriers: their own outputs written; a class without a sum is in the record's
        // `incomplete`, and a unit without a delivery ends the drive unfinished by the driver
        out.checks.insert("sums_written".into(), true);
        if let Some(name) = &self.cfg.barrier_fail {
            out.checks.insert(name.clone(), false);
        }
        if std::env::var_os(BARRIER_DETAIL_ENV).is_some() {
            let d = ctx.out_dir.join("detail");
            std::fs::create_dir_all(&d)?;
            let mut lines = String::new();
            for (class, sum) in &ctx.sums.classes {
                lines.push_str(&format!("{class} {}\n", serde_json::to_string(sum)?));
            }
            write_atomic(&d.join(format!("{}.txt", ctx.phase.id)), lines.as_bytes())?;
        }
        if let Some(name) = &self.cfg.barrier_input {
            let p = ctx
                .inputs
                .get(name)
                .ok_or_else(|| eyre::eyre!("barrier input {name:?} is not a run input"))?;
            let text = std::fs::read_to_string(p)?;
            out.checks
                .insert("barrier_input_accepted".into(), !text.contains("refuse"));
        }
        if let Some(flag) = std::env::var_os(FAIL_WHILE_ENV) {
            out.checks
                .insert("transient".into(), !ctx.run_dir.join(flag).exists());
        }
        Ok(out)
    }

    fn insertion_model(&self, ctx: &OrderContext) -> Result<()> {
        // the model of order l+1 depends on the class sums of order l
        let mut parts = vec![format!("synthetic-model/1 order {}", ctx.order + 1)];
        for p in self.cfg.phases.iter().filter(|p| p.order == ctx.order) {
            if let Some(f) = ctx.inputs.get(&format!("{}.sums", p.id)) {
                parts.push(format!("{} {}", p.id, sha256_file(f)?));
            }
        }
        let mut text = parts.join("\n");
        text.push('\n');
        write_atomic(ctx.out, text.as_bytes())
    }

    fn add_values(&self, a: &str, b: &str) -> Result<String> {
        Ok(Rational::parse(a)?.plus(Rational::parse(b)?)?.to_string())
    }

    fn values_equal(&self, a: &str, b: &str) -> Result<bool> {
        Ok(Rational::parse(a)? == Rational::parse(b)?)
    }
}

struct SynthWorker {
    /// The engine's wall limit (an operations value): a unit whose time is longer expires, a failure.
    wall_limit_s: f64,
    seed: u64,
    run_dir: PathBuf,
    inputs: BTreeMap<String, PathBuf>,
    input_shas: BTreeMap<String, String>,
    classes: BTreeMap<String, (usize, u32)>,
}

impl SynthWorker {
    fn input_sha(&mut self, name: &str) -> Result<String> {
        // read now, every time: the file as it is when the unit runs
        let p = self
            .inputs
            .get(name)
            .ok_or_else(|| eyre!("input {name:?} not given to the worker"))?;
        let s = sha256_file(p)?;
        self.input_shas.insert(name.to_owned(), s.clone());
        Ok(s)
    }

    fn child_value(&self, key: &str, from: &[String]) -> Rational {
        let mut parts = vec![format!("{}", self.seed), "child".into(), key.into()];
        parts.extend(from.iter().cloned());
        small_rational(hash_u64(&parts))
    }

    /// The unit's values; `Ok(Err(..))` is a programmed failure (a refusal, an error, a store miss, the wall
    /// limit), `Err` one of the attempt (an input that cannot be read, a store that fails).
    fn run(
        &mut self,
        unit: &UnitSpec,
        store: &mut dyn DeltaStore,
    ) -> Result<std::result::Result<UnitOutcome, UnitFailure>> {
        let pl: Payload = serde_json::from_value(unit.payload.clone())?;
        // a programmed crash: abort on the first `crash` attempts
        if pl.crash > 0 {
            let dir = self.run_dir.join("synthetic").join("crashes");
            let mut n = 0;
            while n < pl.crash {
                let p = dir.join(format!("{}.{n}", crate::config::safe_name(&unit.id)));
                if create_exclusive(&p, b"")? {
                    std::thread::sleep(std::time::Duration::from_millis(pl.crash_after_ms));
                    eprintln!("synthetic: programmed crash of {}", unit.id);
                    std::process::abort();
                }
                n += 1;
            }
        }
        if let Some(reason) = &pl.refuse {
            return Ok(Err(UnitFailure::new("evaluate", format!("refused: {reason}"))));
        }
        if let Some(kind) = &pl.error {
            return Ok(Err(UnitFailure::new(
                "evaluate",
                format!("error {kind}: programmed error of {}", unit.id),
            )));
        }
        // the engine's wall limit (an operations value) cuts a unit that runs longer, as the engine records a graph
        // `timed_out`: a failure, never a result
        if pl.time_ms as f64 / 1000.0 > self.wall_limit_s {
            return Ok(Err(UnitFailure::new(
                "evaluate",
                format!(
                    "timed_out: the wall limit {} s expired (the unit runs {} ms)",
                    self.wall_limit_s, pl.time_ms
                ),
            )));
        }
        // memory: touch every page of rss_mb MB and hold it for the unit's time
        let mut hold: Vec<u8> = Vec::new();
        if pl.rss_mb > 0.0 {
            let n = (pl.rss_mb * 1024.0 * 1024.0) as usize;
            hold = vec![0u8; n];
            for i in (0..n).step_by(4096) {
                hold[i] = 1;
            }
        }
        std::thread::sleep(std::time::Duration::from_millis(pl.time_ms));
        std::hint::black_box(&hold);
        drop(hold);

        let mut extra = Rational::new(0, 1)?;
        if let Some(src) = &pl.store_get {
            let n = self.classes.get(src).map(|x| x.0).unwrap_or(1).max(1);
            let key = format!("child:{src}#{}", pl.index % n);
            let v = match store.get(&key) {
                Some(v) => Rational::parse(&v)?,
                None if pl.store_miss_error => {
                    return Ok(Err(UnitFailure::new(
                        "store",
                        format!("StoreMiss: {key} is not in the store"),
                    )));
                }
                None => {
                    // a miss is computed on the spot and appended
                    let v = self.child_value(&key, &[]);
                    store.put(&key, &v.to_string())?;
                    v
                }
            };
            extra = v;
        }
        let mut shas = Vec::new();
        for name in &unit.inputs {
            shas.push(format!("{name}={}", self.input_sha(name)?));
        }
        if pl.store_put {
            // a child entry depends on what its unit reads
            let key = format!("child:{}", unit.id);
            let v = self.child_value(&key, &shas);
            store.put(&key, &v.to_string())?;
        }
        let mut rows = Vec::new();
        for k in 1..=unit.loops as i32 {
            for r in 0..=1 {
                let mut parts = vec![
                    format!("{}", self.seed),
                    unit.id.clone(),
                    format!("{r},{k}"),
                    pl.variant.clone(),
                ];
                parts.extend(shas.iter().cloned());
                let mut v = small_rational(hash_u64(&parts));
                if r == 0 && k == 1 {
                    v = v.plus(extra)?;
                }
                rows.push(Row {
                    key: (r, k),
                    loops: unit.loops,
                    channel: String::new(),
                    invariant: "1".into(),
                    coupling: String::new(),
                    value: v.to_string(),
                });
            }
        }
        let mut checks = BTreeMap::new();
        checks.insert("C1".to_owned(), true);
        checks.insert("C12".to_owned(), true);
        if let Some(w) = &pl.wrong {
            checks.insert(w.clone(), false);
        }
        let record = if pl.record_kb > 0 {
            serde_json::json!({"unit": pl.index, "filler": "x".repeat(pl.record_kb * 1024)})
        } else {
            serde_json::Value::Null
        };
        Ok(Ok(UnitOutcome::Values {
            rows,
            checks,
            record,
        }))
    }
}

impl UnitEvaluator for SynthWorker {
    fn evaluate(
        &mut self,
        unit: &UnitSpec,
        store: &mut dyn DeltaStore,
    ) -> std::result::Result<UnitOutcome, UnitFailure> {
        match self.run(unit, store) {
            Ok(o) => o,
            Err(e) => Err(UnitFailure::new("evaluate", format!("{e:#}"))),
        }
    }

    fn diagnose(&mut self, unit: &UnitSpec, _store: &mut dyn DeltaStore) -> (bool, String) {
        (
            true,
            format!(
                "synthetic unit {}: the reference route equals the cache route (programmed failing check)",
                unit.id
            ),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// EVERY member of the synthetic back-end's science, nested fields included, is a single-field control
    /// (changing it alone changes `science()`), the controls cover every member path, and the numbers are
    /// canonical; the harness's switches are no members.
    #[test]
    fn every_member_of_the_synthetic_science_is_a_single_field_control() {
        let class: Vec<(&str, &str, &str)> = vec![
            ("phase", "\"o1\"", "\"o2\""),
            ("name", "\"A\"", "\"Z\""),
            ("units", "2", "3"),
            ("loops", "1", "2"),
            ("stratum", "\"s\"", "\"t\""),
            ("time_ms", "1", "2"),
            ("predicted_s", "1.0", "2.0"),
            ("rss_mb", "1.0", "2.0"),
            ("predicted_rss_mb", "1.0", "2.0"),
            ("inputs", "[\"i\"]", "[\"j\"]"),
            ("samples", "1", "2"),
            ("last", "false", "true"),
            ("assumed", "false", "true"),
            ("store_put", "false", "true"),
            ("store_get", "\"B\"", "\"C\""),
            ("units_from", "\"u\"", "\"v\""),
            ("store_get_undeclared", "false", "true"),
            ("store_miss_error", "false", "true"),
            ("record_kb", "0", "1"),
        ];
        let rule: Vec<(&str, &str, &str)> = vec![
            ("units", "[\"A#0\"]", "[\"A#1\"]"),
            ("crash", "0", "1"),
            ("crash_after_ms", "0", "1"),
            ("refuse", "\"r\"", "\"r2\""),
            ("error", "\"e\"", "\"e2\""),
            ("wrong", "\"w\"", "\"w2\""),
            ("time_ms", "1", "2"),
            ("rss_mb", "1.0", "2.0"),
            ("predicted_rss_mb", "1.0", "2.0"),
        ];
        let phase: Vec<(&str, &str, &str)> =
            vec![("id", "\"o1\"", "\"o9\""), ("order", "1", "2"), ("deps", "[\"o0\"]", "[]")];
        let inline = |fields: &[(&str, &str, &str)], change: Option<&str>| {
            let f: Vec<String> = fields
                .iter()
                .map(|(k, a, b)| format!("{k} = {}", if Some(*k) == change { b } else { a }))
                .collect();
            format!("[{{ {} }}]", f.join(", "))
        };
        let top: Vec<(&str, &str, &str)> = vec![
            ("build", "\"b1\"", "\"b2\""),
            ("seed", "1", "2"),
            ("barrier_fail", "\"f\"", "\"g\""),
            ("open_fail", "false", "true"),
            ("barrier_input", "\"i\"", "\"j\""),
        ];
        let text = |top_change: Option<&str>, nested: Option<(&str, &str)>| {
            let mut s = String::from("name = \"synthetic\"\n");
            for (k, a, b) in &top {
                s.push_str(&format!("{k} = {}\n", if Some(*k) == top_change { b } else { a }));
            }
            let pick = |table: &str| nested.filter(|(t, _)| *t == table).map(|(_, f)| f);
            s.push_str(&format!("phases = {}\n", inline(&phase, pick("phases"))));
            s.push_str(&format!("classes = {}\n", inline(&class, pick("classes"))));
            s.push_str(&format!("rules = {}\n", inline(&rule, pick("rules"))));
            s
        };
        let science = |text: &str| {
            let table: toml::Table = toml::from_str(text).unwrap_or_else(|e| panic!("{e}\n{text}"));
            SyntheticFactory.create(&table, Path::new("/r")).unwrap().science().unwrap()
        };
        let base = science(&text(None, None));
        let mut named = std::collections::BTreeSet::from(["name".to_owned()]);
        for (k, _, _) in &top {
            assert_ne!(science(&text(Some(k), None)), base, "{k}");
            named.insert((*k).to_owned());
        }
        for (table, fields) in [("phases", &phase), ("classes", &class), ("rules", &rule)] {
            for (k, _, _) in fields.iter() {
                assert_ne!(science(&text(None, Some((table, k)))), base, "{table}.{k}");
                named.insert(format!("{table}.{k}"));
            }
        }
        assert_eq!(named, crate::backend::science_member_paths(&base), "a member without its control");
        // canonical numbers: an integer spelling of a floating member, a default written out or left out
        let ints = text(None, None).replace("predicted_s = 1.0", "predicted_s = 1").replace("open_fail = false\n", "");
        assert_eq!(science(&ints), base);
        // the harness's switches are no members: refused in the table (deny_unknown_fields)
        for k in ["echo_operations = true", "barrier_fail_while = \"x\"", "barrier_sleep_ms = 1", "barrier_detail = true"] {
            let table: toml::Table = toml::from_str(&format!("name = \"synthetic\"\nphases = []\n{k}\n")).unwrap();
            assert!(SyntheticFactory.create(&table, Path::new("/r")).is_err(), "{k}");
        }
    }

    #[test]
    fn rationals_add_and_compare_as_values() {
        let a = Rational::parse("1/2").unwrap();
        let b = Rational::parse("-2/6").unwrap();
        assert_eq!(a.plus(b).unwrap().to_string(), "1/6");
        assert_eq!(Rational::parse("2/4").unwrap(), a);
        assert_eq!(Rational::parse("3").unwrap().to_string(), "3");
    }
}
