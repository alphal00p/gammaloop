//! THE RECONSTRUCTION MONITOR of the end gate: what the run's own DOT-only outputs say about the engine's rational
//! reconstruction (`feynkit_renorm::networks::project`, CRT over the first `k` primes of
//! `exact::PrimeSequence::standard`, accepted when prime `k + 1` confirms). It costs no engine time: it only reads
//! `<dot_only>/class_bases.jsonl` and `<dot_only>/<class>/coordinates.jsonl` through the strict readers of
//! `feynkit_renorm::networks::formats`.
//!
//! ```text
//! gammaloop-renorm-forest groups-recon-monitor --dot-only DIR --out REPORT.json
//! ```
//!
//! WHAT IT REPORTS (`gamma5-recon-monitor/1`), no margin factor:
//! - GRAPH PROJECTIONS (one per coordinates line): the number of lines, the lines by the number of primes they state
//!   (`primes`, the last one the confirming prime: two primes = accepted at the first candidate; the primes must be
//!   the first `k >= 2` of `exact::PrimeSequence::standard`, else the line is REFUSED), every line that used MORE
//!   THAN TWO primes (FLAG `ReconstructionBeyondTwoPrimes`, the first 200 listed), and the largest
//!   reconstructed numerator and denominator over the real and imaginary parts of every coordinate value (with the
//!   class, the graph and the coordinate `j`), overall and per class.
//! - BASIS CALLS (one per group factor of a generated class basis, as `seal_basis` reconstructs them): their number;
//!   the largest numerator and denominator of the written Gram entries, separately for classes with ONE group factor
//!   (there the written Gram matrix is that factor's reconstructed matrix) and with several (there an entry is a
//!   PRODUCT of separately reconstructed numbers whose own heights the file does not show); the primes a basis call
//!   used are NOT written by the engine: for a one-factor class whose entries are all within the bound of the first
//!   prime the call was accepted at the first candidate (two primes; a proof: the first candidate is the unique
//!   rational of that height with the first prime's residues, so the second prime confirms it); a one-factor call
//!   with an entry BEYOND that bound cannot have been accepted at the first candidate: it used three primes or more
//!   (a proof too; FLAG `ReconstructionBeyondTwoPrimes`, counted as `calls_beyond_two_primes_proved`); every call of
//!   a class with several group factors is counted as `primes_not_recorded` (FLAG `BasisPrimesNotRecorded`).
//!
//! A file that cannot be read, a line the strict reader refuses, a class directory without a basis line, a
//! generated class without its `coordinates.jsonl` or with another number of lines than its `counts.decorations`,
//! a `coordinates.jsonl` of a class that is not generated, a line whose primes are not the first `k >= 2` of the
//! standard sequence: an error (the gate refuses `ReconstructionMonitor`), never a partial report.

use std::collections::BTreeMap;
use std::path::Path;

use eyre::{Result, eyre};
use feynkit_renorm::index_model::Qi;
use feynkit_renorm::networks::formats::{ClassBasisLine, CoordinatesLine};
use feynkit_renorm::networks::build::NetModel;
use serde_json::{Value, json};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

/// The format of the report.
pub const MONITOR_SCHEMA: &str = "gamma5-recon-monitor/1";

/// The flag of a projection that used more than two primes.
pub const FLAG_BEYOND_TWO: &str = "ReconstructionBeyondTwoPrimes";

/// The flag of basis calls whose primes the run's files do not show.
pub const FLAG_BASIS_PRIMES: &str = "BasisPrimesNotRecorded";

/// How many flagged projection lines the report lists.
const LISTED: usize = 200;

/// The largest numerator (absolute value) or denominator seen, and where.
#[derive(Clone, Debug, Default)]
struct Largest {
    value: Option<Integer>,
    at: Value,
}

impl Largest {
    fn offer(&mut self, x: &Integer, at: impl FnOnce() -> Value) {
        if self.value.as_ref().is_none_or(|v| x > v) {
            self.value = Some(x.clone());
            self.at = at();
        }
    }

    fn json(&self) -> Value {
        match &self.value {
            Some(v) => json!({"value": v.to_string(), "at": self.at}),
            None => Value::Null,
        }
    }
}

/// Numerator (absolute) and denominator heights of one exact number.
#[derive(Clone, Debug, Default)]
struct Heights {
    numerator: Largest,
    denominator: Largest,
}

impl Heights {
    fn offer_rational(&mut self, q: &Rational, at: &dyn Fn() -> Value) {
        self.numerator.offer(&q.numerator().abs(), at);
        self.denominator.offer(&q.denominator(), at);
    }

    fn offer(&mut self, v: &Qi, at: &dyn Fn() -> Value) {
        self.offer_rational(&v.re, at);
        self.offer_rational(&v.im, at);
    }

    fn json(&self) -> Value {
        json!({"numerator": self.numerator.json(), "denominator": self.denominator.json()})
    }

    /// The larger of the two, if any.
    fn height(&self) -> Option<Integer> {
        match (&self.numerator.value, &self.denominator.value) {
            (Some(a), Some(b)) => Some(if a > b { a.clone() } else { b.clone() }),
            (Some(a), None) | (None, Some(a)) => Some(a.clone()),
            (None, None) => None,
        }
    }
}

/// The half modulus of the first acceptance step, `floor(p1 / 2)` for the first prime `p1` of
/// `exact::PrimeSequence::standard`: the reconstruction from one prime returns a numerator and a denominator only
/// when each has a square at most this (`exact::Residue::reconstruct`).
fn first_step_half() -> u64 {
    feynkit_renorm::exact::PrimeSequence::standard()
        .next()
        .expect("the sequence is infinite")
        .p()
        / 2
}

/// The bound of the first acceptance step: the largest `b` with `b^2 <= floor(p1 / 2)` (`32,760` for
/// `p1 = 2,146,435,201`), the largest numerator and denominator the reconstruction from one prime can return.
pub fn first_step_bound() -> u64 {
    let half = first_step_half();
    // integer search: b^2 <= half < (b + 1)^2
    let (mut lo, mut hi) = (0u64, 1u64 << 32);
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if mid.checked_mul(mid).is_some_and(|m| m <= half) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// `x^2 <= floor(p1 / 2)`: within the first step's bound.
fn within_first_step(x: &Integer) -> bool {
    x * x <= first_step_half()
}

fn read_lines(path: &Path) -> Result<Vec<Value>> {
    let text = std::fs::read_to_string(path).map_err(|e| eyre!("{}: {e}", path.display()))?;
    // an empty line is refused (a file is read whole or not at all)
    text.lines()
        .enumerate()
        .map(|(i, l)| serde_json::from_str(l).map_err(|e| eyre!("{} line {}: {e}", path.display(), i + 1)))
        .collect()
}

/// One class basis as the monitor reads it: the class, its number of group factors (one basis call each), its
/// written Gram matrix.
#[derive(Clone, Debug)]
pub struct BasisInput {
    /// The class.
    pub class: String,
    /// Group factors: one reconstruction (basis call) each.
    pub factors: usize,
    /// The written Gram matrix (the product over the group factors).
    pub gram: Vec<Vec<Qi>>,
}

/// One graph projection as the monitor reads it: one coordinates line.
#[derive(Clone, Debug)]
pub struct ProjectionInput {
    /// The class.
    pub class: String,
    /// The graph.
    pub graph: String,
    /// The primes the line states (the last the confirming one).
    pub primes: Vec<u64>,
    /// `(j, value)` of every coordinate.
    pub values: Vec<(usize, Qi)>,
}

/// The run's DOT-only outputs, read through the strict readers: every generated class basis of
/// `<dot_only>/class_bases.jsonl` and every line of `<dot_only>/<class>/coordinates.jsonl`.
///
/// # Errors
///
/// An unreadable file, a line the strict readers refuse, a class with two basis lines, a class directory without a
/// basis line, a coordinates line of another class.
///
/// The coordinates lines are read in the form of the LOADED model `nets` (the model, never the file, decides the
/// form; a class whose flavour reading the model refuses is refused here); without a model, in the form of a model
/// without a flavour group (a line of schema `/2` is then refused by name: fail closed).
pub fn read_dot_only(dot_only: &Path, nets: Option<&NetModel>) -> Result<(Vec<BasisInput>, Vec<ProjectionInput>)> {
    let bases_path = dot_only.join("class_bases.jsonl");
    // class -> (status, decorations)
    let mut classes: BTreeMap<String, (String, u64)> = BTreeMap::new();
    let mut bases = Vec::new();
    for (i, v) in read_lines(&bases_path)?.iter().enumerate() {
        let line = ClassBasisLine::read(v).map_err(|e| eyre!("{} line {}: {e}", bases_path.display(), i + 1))?;
        if classes.insert(line.class.clone(), (line.status.clone(), line.counts.decorations)).is_some() {
            return Err(eyre!("{}: the class {} has two lines", bases_path.display(), line.class));
        }
        if line.status != "generated" {
            continue;
        }
        let basis = line
            .basis
            .ok_or_else(|| eyre!("{}: the generated class {} has no basis", bases_path.display(), line.class))?;
        bases.push(BasisInput { class: line.class, factors: basis.groups.len(), gram: basis.gram });
    }
    let mut dirs: Vec<String> = std::fs::read_dir(dot_only)
        .map_err(|e| eyre!("{}: {e}", dot_only.display()))?
        .map(|e| e.map_err(|e| eyre!("{}: {e}", dot_only.display())))
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .filter(|e| e.path().is_dir())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .collect();
    dirs.sort();
    for class in &dirs {
        match classes.get(class) {
            None => {
                return Err(eyre!("{}: the class directory {class} has no line in class_bases.jsonl", dot_only.display()));
            }
            Some((status, _)) if status != "generated" && dot_only.join(class).join("coordinates.jsonl").exists() => {
                return Err(eyre!("{}: the class {class} is {status} and has a coordinates.jsonl", dot_only.display()));
            }
            Some(_) => {}
        }
    }
    let standard: Vec<u64> = feynkit_renorm::exact::PrimeSequence::standard()
        .take(feynkit_renorm::networks::project::MAX_PRIMES)
        .map(|f| f.p())
        .collect();
    let mut projections = Vec::new();
    for (class, (status, decorations)) in &classes {
        if status != "generated" {
            continue;
        }
        let path = dot_only.join(class).join("coordinates.jsonl");
        if !path.exists() {
            return Err(eyre!("{}: the generated class {class} has no coordinates.jsonl", dot_only.display()));
        }
        let words = match nets {
            Some(nets) => crate::multiplet::class_words(nets, dot_only, class)?,
            None => None,
        };
        let form = feynkit_renorm::networks::flavour::value_form(&words);
        let lines = read_lines(&path)?;
        if u64::try_from(lines.len()).ok() != Some(*decorations) {
            return Err(eyre!(
                "{}: {} lines, the class line counts {decorations} decorations",
                path.display(),
                lines.len()
            ));
        }
        for (i, v) in lines.iter().enumerate() {
            let line = CoordinatesLine::read(v, form).map_err(|e| eyre!("{} line {}: {e}", path.display(), i + 1))?;
            if line.class != *class {
                return Err(eyre!("{} line {}: of the class {}", path.display(), i + 1, line.class));
            }
            check_primes(&line.primes, &standard).map_err(|e| eyre!("{} line {}: {e}", path.display(), i + 1))?;
            projections.push(ProjectionInput {
                class: line.class,
                graph: line.graph,
                primes: line.primes,
                values: line.coordinates.into_iter().map(|c| (c.j, c.value)).collect(),
            });
        }
    }
    Ok((bases, projections))
}

/// The primes of a projection line: the first `k >= 2` primes of `exact::PrimeSequence::standard` (given as
/// `standard`, at least as long as the engine's limit allows), in order: the reconstruction's own sequence.
///
/// # Errors
///
/// Fewer than two primes, more than `standard` holds, or not its first `k`.
pub fn check_primes(primes: &[u64], standard: &[u64]) -> Result<()> {
    if primes.len() < 2 {
        return Err(eyre!("{} primes {primes:?}: a reconstruction states at least two (refused)", primes.len()));
    }
    if primes.len() > standard.len() || primes != &standard[..primes.len()] {
        return Err(eyre!(
            "the primes {primes:?} are not the first {} of the standard sequence (refused)",
            primes.len()
        ));
    }
    Ok(())
}

/// The monitor's report on what was read (module documentation).
pub fn summarise(bases: &[BasisInput], projections: &[ProjectionInput]) -> Value {
    // ---- the basis calls
    let (mut calls, mut one_factor_calls, mut several_factor_calls) = (0usize, 0usize, 0usize);
    let (mut inferred_two, mut not_recorded, mut beyond_proved) = (0usize, 0usize, 0usize);
    let mut beyond_basis: Vec<Value> = Vec::new();
    let mut one_factor = Heights::default();
    let mut several = Heights::default();
    let mut by_class: BTreeMap<String, Value> = BTreeMap::new();
    for b in bases {
        calls += b.factors;
        let mut h = Heights::default();
        for (j, row) in b.gram.iter().enumerate() {
            for (k, x) in row.iter().enumerate() {
                let at = || json!({"class": b.class, "entry": [j, k], "value": x.to_text()});
                h.offer(x, &at);
                match b.factors {
                    0 => {}
                    1 => one_factor.offer(x, &at),
                    _ => several.offer(x, &at),
                }
            }
        }
        match b.factors {
            0 => {}
            1 => {
                one_factor_calls += 1;
                if h.height().is_none_or(|x| within_first_step(&x)) {
                    inferred_two += 1;
                } else {
                    // beyond the first step's bound: not accepted at the first candidate
                    beyond_proved += 1;
                    if beyond_basis.len() < LISTED {
                        beyond_basis.push(json!({"class": b.class, "gram_heights": h.json()}));
                    }
                }
            }
            n => {
                several_factor_calls += n;
                not_recorded += n;
            }
        }
        by_class.insert(b.class.clone(), json!({"basis": {"group_factors": b.factors, "gram_heights": h.json()}}));
    }
    // ---- the graph projections
    let mut by_primes: BTreeMap<usize, usize> = BTreeMap::new();
    let mut beyond: Vec<Value> = Vec::new();
    let mut beyond_count = 0usize;
    let mut coords = Heights::default();
    let mut values = 0usize;
    let mut per_class: BTreeMap<&str, (usize, usize, Heights)> = BTreeMap::new();
    for p in projections {
        let k = p.primes.len();
        *by_primes.entry(k).or_default() += 1;
        if k > 2 {
            beyond_count += 1;
            if beyond.len() < LISTED {
                beyond.push(json!({"class": p.class, "graph": p.graph, "primes": p.primes}));
            }
        }
        let e = per_class.entry(p.class.as_str()).or_default();
        e.0 += 1;
        e.1 = e.1.max(k);
        for (j, v) in &p.values {
            values += 1;
            let at = || json!({"class": p.class, "graph": p.graph, "j": j, "value": v.to_text()});
            e.2.offer(v, &at);
            coords.offer(v, &at);
        }
    }
    for (class, (n, most, h)) in per_class {
        let e = by_class.entry(class.to_owned()).or_insert_with(|| json!({}));
        e["projections"] = json!({"lines": n, "most_primes": most, "heights": h.json()});
    }
    let mut flags = Vec::new();
    if beyond_count > 0 || beyond_proved > 0 {
        flags.push(FLAG_BEYOND_TWO);
    }
    if not_recorded > 0 {
        flags.push(FLAG_BASIS_PRIMES);
    }
    json!({
        "schema": MONITOR_SCHEMA,
        "rule": "every reconstruction that used more than two primes is flagged; the largest \
                 reconstructed numerator and denominator are reported, graph coordinates and basis entries separately; \
                 no margin factor",
        "first_step_bound": first_step_bound().to_string(),
        "projections": {
            "lines": projections.len(),
            "by_primes": by_primes.iter().map(|(k, n)| (k.to_string(), json!(n))).collect::<serde_json::Map<_, _>>(),
            "more_than_two_primes": beyond_count,
            "more_than_two_primes_listed": beyond,
            "coordinate_values": values,
            "largest": coords.json(),
        },
        "basis": {
            "generated_classes": bases.len(),
            "calls": calls,
            "calls_in_classes_with_one_group_factor": one_factor_calls,
            "calls_in_classes_with_several_group_factors": several_factor_calls,
            "calls_two_primes_inferred": inferred_two,
            "calls_beyond_two_primes_proved": beyond_proved,
            "calls_beyond_two_primes_proved_listed": beyond_basis,
            "calls_primes_not_recorded": not_recorded,
            "largest_one_group_factor": one_factor.json(),
            "largest_several_group_factors_products": several.json(),
            "inference": "a basis call's primes are not written by the engine; a one-factor class whose Gram entries \
                          are all within first_step_bound was accepted at the first candidate (two primes); one with \
                          an entry beyond it was not (three primes or more: flagged); a Gram entry of a class with \
                          several group factors is a product of separately reconstructed numbers (not recorded)",
        },
        "flags": flags,
        "by_class": by_class,
    })
}

/// The monitor on a run's DOT-only directory: [`read_dot_only`], then [`summarise`].
///
/// # Errors
///
/// As [`read_dot_only`].
pub fn monitor(dot_only: &Path) -> Result<Value> {
    monitor_in(dot_only, None)
}

/// [`monitor`] with the coordinates lines read in the form of the loaded model `nets` ([`read_dot_only`]).
///
/// # Errors
///
/// As [`read_dot_only`].
pub fn monitor_in(dot_only: &Path, nets: Option<&NetModel>) -> Result<Value> {
    let (bases, projections) = read_dot_only(dot_only, nets)?;
    Ok(summarise(&bases, &projections))
}

/// `groups-recon-monitor --dot-only DIR --out REPORT.json` (module documentation): exit 0 with the report written,
/// 1 when it cannot be made (nothing written).
///
/// # Errors
///
/// A missing or unknown option; the monitor's errors; the write.
pub fn monitor_main(args: &[String]) -> Result<i32> {
    let mut dot_only = None;
    let mut out = None;
    let mut i = 0;
    while i < args.len() {
        let value = args.get(i + 1).ok_or_else(|| eyre!("groups-recon-monitor: {} needs a value", args[i]))?;
        match args[i].as_str() {
            "--dot-only" if dot_only.is_none() => dot_only = Some(std::path::PathBuf::from(value)),
            "--out" if out.is_none() => out = Some(std::path::PathBuf::from(value)),
            a => return Err(eyre!("groups-recon-monitor: unknown or repeated option {a:?} (refused)")),
        }
        i += 2;
    }
    let (Some(dot_only), Some(out)) = (dot_only, out) else {
        return Err(eyre!("groups-recon-monitor: --dot-only DIR and --out FILE are required"));
    };
    let report = monitor(&dot_only)?;
    let text = serde_json::to_string_pretty(&report)? + "\n";
    gammaloop_renorm::fsutil::write_atomic(&out, text.as_bytes())?;
    let p = &report["projections"];
    let b = &report["basis"];
    println!(
        "projections {} (by primes {}), more than two primes {}; largest coordinate numerator {} denominator {}; \
         basis calls {} (two primes inferred {}, beyond two proved {}, not recorded {}); largest one-factor Gram \
         numerator {} denominator {}; flags {}",
        p["lines"],
        p["by_primes"],
        p["more_than_two_primes"],
        p["largest"]["numerator"]["value"],
        p["largest"]["denominator"]["value"],
        b["calls"],
        b["calls_two_primes_inferred"],
        b["calls_beyond_two_primes_proved"],
        b["calls_primes_not_recorded"],
        b["largest_one_group_factor"]["numerator"]["value"],
        b["largest_one_group_factor"]["denominator"]["value"],
        report["flags"]
    );
    Ok(0)
}
