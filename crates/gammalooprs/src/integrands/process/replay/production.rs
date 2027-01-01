//! Integrals from recorded evaluations: scrambled Sobol points of every channel, compiled densities, replayed integrand
//! with a moved copy of every point as a check, and sums per task.
//!
//! The estimator of a graph is `sum_j a_j <om F/q>_j` over the channels `j` of the mixture `q = sum_j a_j q_j`. A task is a
//! range of points of one channel in one independent scrambling, so tasks can be added, repeated and extended freely.
use super::center::MOST;
use super::machine::{Compiled, Machine};
use super::observables::{EventLayout, Events, Observable, Scratch};
use super::sampler::{Sampler, V3, Work};
use super::*;
use crate::integrands::process::evaluators::block::LANES;
use crate::momentum::flow::LuFlow;
use crate::subtraction::lu_counterterm::{ProductMode, product_mode};
use std::collections::HashMap;
use std::sync::RwLock;
use std::sync::atomic::{AtomicUsize, Ordering};

const SMALL: &str = "too small a weight for a recording:";
/// Next to a very soft line even double-double values can be wrong by many orders of magnitude. Weights above this
/// multiple of the mean |weight| are evaluated in arbitrary precision before they enter the sums: if they are corrected
/// later, the sums of squares have lost all their digits.
const HUGE: f64 = 300.0;
/// A binary64 weight above this multiple of the mean |weight| is a rounding error: so many digits cancel next to a very
/// soft gluon that double-double arithmetic does not keep enough of them either (about 1e-16 of this weight is its
/// typical error, 1e-8 the largest one seen). These points are evaluated in arbitrary precision as well.
const LOST: f64 = 1e8;

fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Sobol points with nested uniform (Owen) scrambling.
pub struct Sobol(Vec<Vec<u32>>);
impl Sobol {
    pub fn new(json: &str) -> Result<Self> {
        Ok(Self(serde_json::from_str(json)?))
    }
    fn seeds(seed: u64, channel: usize, scramble: u32, dimensions: usize) -> Vec<u64> {
        let base = mix(mix(mix(seed.wrapping_add(0x9e37_79b9_7f4a_7c15)) ^ (channel as u64 + 1)) ^ (scramble as u64 + 1) << 20);
        (0..dimensions as u64).map(|d| mix(base.wrapping_add((d + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)))).collect()
    }
    /// Every digit is flipped by a random bit which depends on the digits before it; the digits after the 32 of the
    /// sequence are random.
    fn scrambled(x: u32, seed: u64) -> f64 {
        let mut out = 0_u64;
        for digit in 0..32_u32 {
            let before = if digit == 0 { 0 } else { x >> (32 - digit) };
            let flip = mix(seed ^ mix((before as u64) << 6 | digit as u64));
            out = out << 1 | ((x >> (31 - digit)) as u64 ^ flip) & 1;
        }
        let rest = mix(seed ^ mix((x as u64) << 6 | 32)) >> 43;
        (((out << 21 | rest) as f64) / (1_u64 << 53) as f64).clamp(1e-15, 1.0 - 1e-15)
    }
    fn point(&self, index: u64, seeds: &[u64], out: &mut Vec<f64>) {
        out.clear();
        for (v, seed) in self.0.iter().zip(seeds) {
            let mut x = 0;
            let (mut rest, mut bit) = (index, 0);
            while rest != 0 {
                if rest & 1 == 1 {
                    x ^= v[bit];
                }
                rest >>= 1;
                bit += 1;
            }
            out.push(Self::scrambled(x, *seed));
        }
    }
}

#[derive(serde::Deserialize)]
pub struct Job {
    pub sampler: String,
    pub sobol: String,
    pub output: String,
    pub seed: u64,
    /// accepted difference of the two copies, relative to the mean |weight| and to the weight itself
    pub tolerance: (f64, f64),
    /// largest samples to be evaluated again in arbitrary precision
    pub top: usize,
    /// channel, scrambling, first point, number of points
    pub tasks: Vec<(usize, u32, u64, u64)>,
    /// weights of the channels instead of those of the sampler file
    #[serde(default)]
    pub weights: Option<Vec<f64>>,
    /// points with a line above this momentum (GeV) go to double-double arithmetic at once: rounded coefficients spoil
    /// the ultraviolet cancellations there in the same way in both copies
    #[serde(default = "hardest")]
    pub hardest: f64,
    /// weights above this multiple of the mean |weight| are always confirmed in double-double arithmetic: where rounding
    /// errors dominate, two copies agree by chance now and then
    #[serde(default = "suspicious")]
    pub suspicious: f64,
    /// file for all samples: task, 12 momentum components, `om/q` and weight as binary64 numbers
    #[serde(default)]
    pub collect: Option<String>,
    /// file for the arguments of all reciprocals of the programs, for the largest tape: rows of `|w|/reference`,
    /// difference of the copies over the reference, and the arguments (diagnostics)
    #[serde(default)]
    pub probe: Option<String>,
    /// Evaluate all points in GammaLoop's ordinary way instead of with recordings, also with `GL_PRODUCT`.
    #[serde(default)]
    pub ordinary: bool,
    /// The rows of `collect` also contain the events of all cuts in double-double precision: energy and momentum of every
    /// particle, then the weights, see `EventRecord`.
    #[serde(default)]
    pub collect_events: bool,
    /// compare every accepted point with double-double arithmetic and list the differences
    #[serde(default)]
    pub verify: bool,
    /// distributions in the momentum of the fixed line, see `momentum::flow`
    #[serde(default)]
    pub histograms: Option<Histograms>,
    /// histograms in observables of all outgoing particles with the usual scaling, see `replay::observables`
    #[serde(default)]
    pub observables: Vec<Observable>,
    /// file for these histograms: for every task and every observable its sums over the points, then the sum and the sum of
    /// squares of every bin, as binary64 numbers
    #[serde(default)]
    pub observables_output: String,
}
impl Job {
    /// Whether the weights of the single cuts are needed.
    pub fn needs_events(&self) -> bool {
        self.collect_events || !self.observables.is_empty()
    }
}

/// Quantities of the momentum `p` of the fixed line; the beams are along the z axis.
#[derive(serde::Deserialize, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Quantity {
    /// `|p|`
    Momentum,
    /// transverse momentum
    Transverse,
    /// `cos(theta)`
    Cosine,
    /// `|p|` with the additional weight `P_2(cos(theta))`
    MomentumP2,
}
#[derive(serde::Deserialize)]
pub struct Axis {
    pub quantity: Quantity,
    pub low: f64,
    pub high: f64,
    pub bins: usize,
}
/// Histograms filled with the complete weights of the points: all cuts of a point have the same momentum of the fixed line.
/// Above the limit of `momentum::flow` they have only the same direction. These points fill the cell of `|p|` that begins
/// at the limit, and the last cell of the transverse momentum.
#[derive(serde::Deserialize)]
pub struct Histograms {
    /// File for the results: for every task, axis and cell the sum of the weights and the sum of their squares as binary64
    /// numbers. The first cell of an axis holds the values below `low`, the last one those from `high` on.
    pub output: String,
    pub axes: Vec<Axis>,
}
impl Histograms {
    /// cells of one task
    fn len(&self) -> usize {
        self.axes.iter().map(|x| x.bins + 2).sum()
    }
    /// Replace the weight `old` of a point by `new`.
    fn fill(&self, cells: &mut [[f64; 2]], (p, limit): (V3, Option<f64>), old: f64, new: f64) {
        let transverse = p[0].hypot(p[1]);
        let cosine = p[2] / transverse.hypot(p[2]);
        let (transverse, size) = match limit {
            // just above the edge of the cell
            Some(limit) => (f64::INFINITY, limit * (1.0 + 1e-9)),
            None => (transverse, transverse.hypot(p[2])),
        };
        let mut first = 0;
        for axis in &self.axes {
            let (x, factor) = match axis.quantity {
                Quantity::Momentum => (size, 1.0),
                Quantity::Transverse => (transverse, 1.0),
                Quantity::Cosine => (cosine, 1.0),
                Quantity::MomentumP2 => (size, 1.5 * cosine * cosine - 0.5),
            };
            let cell = ((x - axis.low) / (axis.high - axis.low) * axis.bins as f64).floor();
            let cell = (cell + 1.0).clamp(0.0, axis.bins as f64 + 1.0) as usize;
            let [sum, square] = &mut cells[first + cell];
            *sum += factor * (new - old);
            *square += factor * factor * (new * new - old * old);
            first += axis.bins + 2;
        }
    }
}
fn hardest() -> f64 {
    1e5
}
fn suspicious() -> f64 {
    10.0
}

/// Sums over the points of one task.
#[derive(Clone, Copy, Default, serde::Serialize)]
pub struct Sums {
    /// draws that gave a point
    pub points: u64,
    pub sum: f64,
    pub square: f64,
    pub abs: f64,
    pub largest: f64,
    /// sum of the differences of the two copies
    pub difference: f64,
    /// points whose start points could not be decided
    pub uncertain: u64,
    /// points accepted with a single evaluation
    pub single: u64,
    /// points evaluated in double-double arithmetic
    pub precise: u64,
    /// points sent to the standard evaluation
    pub standard: u64,
    /// points without any value
    pub lost: u64,
}
impl Sums {
    fn add(&mut self, w: f64) {
        self.sum += w;
        self.square += w * w;
        self.abs += w.abs();
        self.largest = self.largest.max(w.abs());
    }
    fn merge(&mut self, other: &Self) {
        self.points += other.points;
        self.sum += other.sum;
        self.square += other.square;
        self.abs += other.abs;
        self.largest = self.largest.max(other.largest);
        self.difference += other.difference;
        self.uncertain += other.uncertain;
        self.single += other.single;
        self.precise += other.precise;
        self.standard += other.standard;
        self.lost += other.lost;
    }
}

#[derive(Clone, Copy, serde::Serialize)]
pub struct Sampled {
    task: usize,
    k: [V3; 4],
    /// `om/q`
    factor: f64,
    weight: f64,
}

/// Where the center components of a tape come from: per solve group of the tape the group of the sampler, per overlap
/// group its number there, and the coordinate for every loop index.
type Layout = Vec<(usize, Vec<usize>, Vec<Option<usize>>)>;
struct Entry {
    compiled: Compiled,
    /// where the events of the cuts are in the further results of the program
    events: Arc<Vec<EventLayout>>,
    externals: Vec<f64>,
    layout: Layout,
    /// typical denominators of the programs and the limits below which a point needs its second copy
    seen: std::sync::Mutex<Vec<Vec<f32>>>,
    limits: std::sync::OnceLock<Arc<Vec<f64>>>,
}
#[derive(Default)]
struct Tapes {
    known: RwLock<HashMap<Vec<u32>, Option<Arc<Entry>>>>,
    failures: std::sync::Mutex<HashMap<Vec<u32>, Attempts>>,
}
/// Recordings of one signature that were not accepted.
#[derive(Default)]
struct Attempts {
    failed: usize,
    /// points whose weight is far below the average: programs may vanish there by accident
    small: usize,
    reason: String,
}
const ATTEMPTS: usize = 12;

/// A point whose second copy has to be evaluated.
struct Doubtful {
    sample: Sampled,
    inputs: Vec<f64>,
    moved: Vec<f64>,
    events: Events,
    /// only a spot check
    safe: bool,
}

struct Queue {
    key: Vec<u32>,
    entry: Option<Arc<Entry>>,
    refused: bool,
    waiting: Vec<(Sampled, Vec<f64>, Vec<f64>)>,
    doubtful: Vec<Doubtful>,
    /// points for double-double arithmetic, with the accepted binary64 weight if this is only a comparison
    precise: Vec<(Sampled, Vec<f64>, Option<f64>)>,
}

#[derive(Default, Clone, Copy)]
struct Clock {
    sampler: f64,
    replay: f64,
    precise: f64,
    record: f64,
    standard: f64,
}

struct Worker<'a> {
    integrand: ProcessIntegrand,
    model: &'a Model,
    sampler: &'a Sampler,
    tapes: &'a Tapes,
    job: &'a Job,
    /// mean |weight| of a sample
    reference: f64,
    /// contribution of a unit weight of every task to the integral
    scales: &'a [f64],
    machine: Machine,
    queues: Vec<Queue>,
    index: HashMap<Vec<u32>, usize>,
    pending: Vec<Sampled>,
    /// points for arbitrary precision, see [`HUGE`]
    huge: Vec<Sampled>,
    sums: Vec<Sums>,
    /// largest samples, with their events
    top: Vec<(Sampled, Events)>,
    clock: Clock,
    blocks: usize,
    recorded: usize,
    /// comparisons with another outcome than at the recorded point
    refusals: HashMap<(usize, String), usize>,
    /// accepted points which double-double arithmetic does not confirm
    false_values: Vec<(Sampled, f64)>,
    collected: Vec<Sampled>,
    /// events of the collected points
    collected_events: Vec<Vec<f64>>,
    /// points accepted with one evaluation, and for the spot checks: number, sum, sum of absolute values and largest
    /// difference of the two copies in units of the mean |weight|
    safe: usize,
    noise: (usize, f64, f64, f64),
    probed: Vec<(usize, Vec<f32>)>,
    /// sums and sums of squares of the histograms, one task after the other
    cells: Vec<[f64; 2]>,
    /// the numbers of the observables, one task after the other
    observed: Vec<f64>,
    scratch: Scratch,
    standard: &'a Standard<'a>,
}
/// Usual evaluation of points (12 numbers each), in arbitrary precision if the last argument is true: weights and events.
pub type Standard<'a> = dyn Fn(&mut ProcessIntegrand, &Model, &[f64], bool) -> Vec<(f64, Events)> + Sync + 'a;

fn signature(sampler: &Sampler, work: &Work) -> Vec<u32> {
    // The path of the scaling is different above its limit.
    let mut key = vec![sampler.is_above_limit(work) as u32];
    for (leader, active, _) in sampler.solve_groups() {
        let s = &work.starts[leader];
        if s.existing == 0 {
            continue;
        }
        key.extend([leader as u32, s.existing, s.count as u32]);
        for m in 0..s.count {
            let zeros = s.center[m][..active.len()].iter().flatten().fold(0, |z, x| z << 1 | (*x == 0.0) as u32);
            key.extend([s.mask[m], zeros]);
        }
    }
    key
}

fn flat(k: &[V3; 4]) -> Vec<f64> {
    k.iter().flatten().copied().collect()
}

/// Inputs of a tape with slightly moved momenta. Rounding errors of LTD can be smooth functions of the energies: the copy is
/// moved by a few hundred steps.
fn moved(inputs: &[f64]) -> Vec<f64> {
    const PATTERN: [f64; 5] = [1.0, -0.618, 0.755, -0.881, 0.57];
    let mut moved = inputs.to_vec();
    for (i, x) in moved[..12].iter_mut().enumerate() {
        *x *= 1.0 + 450.0 * f64::EPSILON * PATTERN[i % 5];
    }
    moved
}

/// Whether the weight of a sample is right although arbitrary precision gives the weight `other`.
///
/// Where one threshold alone limits the start point of a counterterm ray, this point is not unique, and GammaLoop can choose
/// another one than the sampler (GL596, GL570). Both are valid, but replacing only the largest weights by the values for
/// the other point would bias the integral. Such a weight has the usual size, and double-double arithmetic gives it
/// also for a slightly moved copy and with start points that differ in the last digits. False values come from very soft
/// gluons, where the right value is smaller by many orders of magnitude; some of them pass the other tests.
///
/// The result contains the events of the point if its weight is right.
fn has_other_start(
    sampler: &Sampler, tapes: &Tapes, sample: &Sampled, other: f64, work: &mut Work, machine: &mut Machine,
) -> Option<Events> {
    if other.abs() < 1e-3 * sample.weight.abs() || sampler.density(&sample.k, work).is_none() {
        return None;
    }
    let entry = tapes.known.read().unwrap().get(&signature(sampler, work)).cloned()??;
    let inputs = entry.inputs(&sampler.routed(&sample.k), work);
    let mut starts = inputs.clone();
    for (i, x) in starts[12 + entry.externals.len()..].iter_mut().enumerate() {
        *x *= 1.0 + [3.0, -2.0, 4.0, -3.0, 2.0][i % 5] * f64::EPSILON;
    }
    let values = machine.run_precise(&entry.compiled, &[&inputs, &moved(&inputs), &starts]);
    let same = |x: &f64| (x * sample.factor - sample.weight).abs() <= 1e-3 * sample.weight.abs();
    values[..3].iter().all(same).then(|| entry.precise_events(machine, 0))
}

impl Entry {
    /// Collect the denominators of the first points; their medians set the limits.
    fn calibrate(&self, denominators: &[[f64; LANES]], points: usize) {
        const POINTS: usize = 1024;
        const SMALL: f64 = 2e-4;
        let mut seen = self.seen.lock().unwrap();
        if self.limits.get().is_some() {
            return;
        }
        seen.resize(denominators.len(), Vec::new());
        for (seen, d) in seen.iter_mut().zip(denominators) {
            seen.extend(d[..points].iter().map(|x| *x as f32));
        }
        if seen.first().is_none_or(|s| s.len() >= POINTS) {
            let limits = seen.iter_mut().map(|s| {
                s.sort_unstable_by(f32::total_cmp);
                SMALL * s[s.len() / 2] as f64
            });
            let _ = self.limits.set(Arc::new(limits.collect()));
            *seen = Vec::new();
        }
    }

    /// Events of a point after the binary64 run.
    fn events(&self, machine: &Machine, lane: usize) -> Events {
        Events { layout: self.events.clone(), numbers: machine.parts(&self.compiled, lane).collect() }
    }
    /// Events of a point after the double-double run.
    fn precise_events(&self, machine: &Machine, lane: usize) -> Events {
        Events { layout: self.events.clone(), numbers: machine.precise_parts(&self.compiled, lane).map(|x| x.0).collect() }
    }

    fn inputs(&self, k: &[V3; 4], work: &Work) -> Vec<f64> {
        let mut out = flat(k);
        out.extend(&self.externals);
        for (leader, overlaps, axes) in &self.layout {
            for m in overlaps {
                for axis in axes {
                    out.extend(axis.map_or([0.0; 3], |a| work.starts[*leader].center[*m][a]));
                }
            }
        }
        out
    }
}

impl Worker<'_> {
    /// Record the evaluation of a point and connect the centers of the tape with the start points of the sampler.
    fn record(&mut self, k: &[V3; 4], factor: f64, smallest: f64, work: &Work) -> Result<Entry> {
        self.recorded += 1;
        let recorded = record(&mut self.integrand, self.model, &MomentumSpaceEvaluationInput::plain(&flat(k)))?;
        if (recorded.value * factor).abs() < smallest {
            return Err(eyre!("{SMALL} {:e}", recorded.value * factor));
        }
        let mut layout = Layout::new();
        for group in &recorded.groups {
            let lines = |t: &Vec<usize>| {
                let mut t = t.iter().map(|e| self.sampler.representative(*e)).collect_vec();
                t.sort_unstable();
                t
            };
            let mut theirs = group.thresholds.iter().map(lines).collect_vec();
            theirs.sort();
            let mut found = Vec::new();
            for (leader, active, thresholds) in self.sampler.solve_groups() {
                let s = &work.starts[leader];
                let present = (0..thresholds.len()).filter(|j| s.existing >> j & 1 == 1);
                let mut mine = present.map(|j| lines(&thresholds[j].1)).collect_vec();
                mine.sort();
                let mut edges = group.active.iter().map(|x| x.1).collect_vec();
                let mut coordinates = active.clone();
                edges.sort_unstable();
                coordinates.sort_unstable();
                if mine != theirs || edges != coordinates || s.count != group.overlaps.len() {
                    continue;
                }
                let loops = group.overlaps.first().map_or(0, |o| o.1.len());
                let axes = (0..loops)
                    .map(|l| {
                        let edge = group.active.iter().find(|x| x.0 == l)?.1;
                        active.iter().position(|e| *e == edge)
                    })
                    .collect_vec();
                // The overlap group with the closest center, with zeros at the same places. The centers of the two
                // solvers can differ in directions that only the weak pull fixes.
                let mut largest = 0.0_f64;
                let mut overlaps = Vec::new();
                for (_, center) in &group.overlaps {
                    let distance = |m: usize| {
                        let pairs = axes.iter().zip(center).filter_map(|(axis, theirs)| Some((s.center[m][(*axis)?], theirs)));
                        pairs.flat_map(|(x, y)| (0..3).map(move |c| (x[c] - y[c]).abs())).fold(0.0, f64::max)
                    };
                    let closest = (0..s.count.min(MOST)).min_by(|x, y| distance(*x).total_cmp(&distance(*y)));
                    let Some(closest) = closest else { break };
                    let constant = axes.iter().zip(center).any(|(axis, theirs)| {
                        axis.is_some_and(|a| (0..3).any(|c| theirs[c] == 0.0 && s.center[closest][a][c] != 0.0))
                    });
                    if constant || overlaps.contains(&closest) {
                        break;
                    }
                    largest = largest.max(distance(closest));
                    overlaps.push(closest);
                }
                if overlaps.len() == group.overlaps.len() && largest < 5.0 {
                    found.push((largest, leader, overlaps, axes));
                }
            }
            match found.len() {
                0 => {
                    let mine = self
                        .sampler
                        .solve_groups()
                        .map(|(leader, active, t)| {
                            let s = &work.starts[leader];
                            let present = (0..t.len()).filter(|j| s.existing >> j & 1 == 1).map(|j| lines(&t[j].1)).collect_vec();
                            format!("{leader}: lines {active:?} thresholds {present:?} starts {:?}", &s.center[..s.count])
                        })
                        .join("; ");
                    return Err(eyre!(
                        "no group of the sampler for lines {:?}, thresholds {theirs:?}, starts {:?}; there are {mine}",
                        group.active, group.overlaps
                    ));
                }
                _ => {
                    // Several cuts with equal thresholds: the group with the same center.
                    found.sort_by(|x, y| x.0.total_cmp(&y.0));
                    if found.len() > 1 && found[1].0 < 1e-3 + 10.0 * found[0].0 && !(found[0].0 < 1e-9 && found[1].0 > 1e-6) {
                        let same = |m: &(f64, usize, Vec<usize>, Vec<Option<usize>>)| {
                            let s = &work.starts[m.1];
                            m.2.iter().map(|m| s.center[*m]).collect_vec()
                        };
                        if same(&found[0]) != same(&found[1]) {
                            return Err(eyre!("two groups of the sampler fit lines {:?}", group.active));
                        }
                    }
                    let (_, leader, overlaps, axes) = found.swap_remove(0);
                    layout.push((leader, overlaps, axes));
                }
            }
        }
        let (parts, events) =
            if self.job.needs_events() { observables::recorded_events(&recorded.tape.events)? } else { Default::default() };
        let compiled = Compiled::new(&recorded.tape, recorded.re, &parts);
        let entry = Entry { compiled, events: Arc::new(events), externals: recorded.externals, layout, seen: Default::default(), limits: Default::default() };
        // The recorded point itself must come out the same, with the centers of the recording.
        let inputs = entry.inputs(k, work);
        let theirs = recorded.tape.input_values();
        if inputs.len() != entry.compiled.input_count {
            return Err(eyre!("{} inputs instead of {}", inputs.len(), entry.compiled.input_count));
        }
        let value = self.machine.run(&entry.compiled, &[&theirs], false)[0];
        let allowed = (1e-3 * recorded.value.abs()).max(self.job.tolerance.0 * self.reference / factor);
        if !((value - recorded.value).abs() <= allowed) {
            let bad = self.machine.failed_checks.len();
            let precise = self.machine.run_precise(&entry.compiled, &[&theirs])[0];
            return Err(eyre!("the replay gives {value:e} instead of {:e} ({bad} comparisons differ), double-double {precise:e}; signature {:?}", recorded.value, signature(self.sampler, work)));
        }
        Ok(entry)
    }

    /// Add a point with its density to the queue of its tape.
    fn add(&mut self, sample: Sampled, work: &Work) {
        if self.job.ordinary {
            self.pending.push(sample);
            if self.pending.len() >= 256 {
                self.finish_pending();
            }
            return;
        }
        let key = signature(self.sampler, work);
        let position = match self.index.get(&key) {
            Some(position) => *position,
            None => {
                self.queues.push(Queue { key: key.clone(), entry: None, refused: false, waiting: Vec::with_capacity(LANES), precise: Vec::new(), doubtful: Vec::new() });
                self.index.insert(key, self.queues.len() - 1);
                self.queues.len() - 1
            }
        };
        let routed = self.sampler.routed(&sample.k);
        if self.queues[position].entry.is_none() && !self.queues[position].refused {
            let key = self.queues[position].key.clone();
            let known = self.tapes.known.read().unwrap().get(&key).cloned();
            let entry = match known {
                Some(entry) => {
                    self.queues[position].refused = entry.is_none();
                    entry
                }
                None => {
                    let started = Instant::now();
                    let small = self.tapes.failures.lock().unwrap().get(&key).map_or(0, |x| x.small);
                    let smallest = 1e-2 * self.reference * 0.7_f64.powi(small as i32);
                    let result = self.record(&routed, sample.factor, smallest, work);
                    self.clock.record += started.elapsed().as_secs_f64();
                    match result {
                        Ok(entry) => {
                            let entry = Arc::new(entry);
                            Some(self.tapes.known.write().unwrap().entry(key).or_insert(Some(entry.clone())).clone().unwrap_or(entry))
                        }
                        Err(error) => {
                            let mut failures = self.tapes.failures.lock().unwrap();
                            let attempts = failures.entry(key.clone()).or_default();
                            let reason = format!("{error:#}");
                            if reason.starts_with(SMALL) {
                                attempts.small += 1;
                            } else {
                                attempts.failed += 1;
                                attempts.reason = reason;
                            }
                            if attempts.failed >= ATTEMPTS {
                                self.tapes.known.write().unwrap().entry(key).or_insert(None);
                            }
                            None
                        }
                    }
                }
            };
            self.queues[position].entry = entry;
        }
        let Some(entry) = &self.queues[position].entry else {
            self.pending.push(sample);
            return;
        };
        let inputs = entry.inputs(&routed, work);
        if self.sampler.largest_momentum(work) > self.job.hardest {
            self.sums[sample.task].precise += 1;
            self.queues[position].precise.push((sample, inputs, None));
            if self.queues[position].precise.len() >= LANES {
                self.replay_precise(position);
            }
            return;
        }
        let moved = moved(&inputs);
        let queue = &mut self.queues[position];
        queue.waiting.push((sample, inputs, moved));
        if queue.waiting.len() == LANES {
            self.replay(position);
        }
    }

    fn replay(&mut self, position: usize) {
        use crate::integrands::process::evaluators::block::{WATCH, Watch};
        let queue = &mut self.queues[position];
        let Some(entry) = queue.entry.clone() else { return };
        if queue.waiting.is_empty() {
            return;
        }
        let started = Instant::now();
        let waiting = std::mem::take(&mut queue.waiting);
        // The first points of a tape show how large its denominators are.
        let limits = entry.limits.get().cloned();
        WATCH.set(match &limits {
            Some(limits) if self.job.probe.is_none() => Watch::Compare(0, limits.clone(), [false; LANES]),
            _ => Watch::Record(Vec::new()),
        });
        let first = self.machine.run(&entry.compiled, &waiting.iter().map(|x| x.1.as_slice()).collect_vec(), false);
        let watch = WATCH.take();
        for (check, lane) in &self.machine.failed_checks {
            if *lane < waiting.len() {
                *self.refusals.entry((*check, entry.compiled.origins[*check].clone())).or_default() += 1;
            }
        }
        self.blocks += 1;
        let small = match &watch {
            Watch::Compare(_, _, small) => *small,
            Watch::Record(seen) => {
                if limits.is_none() {
                    entry.calibrate(seen, waiting.len());
                }
                [true; LANES]
            }
            Watch::Off => [true; LANES],
        };
        let mut both = Vec::with_capacity(waiting.len());
        for (l, (mut sample, inputs, moved)) in waiting.into_iter().enumerate() {
            sample.weight = first[l] * sample.factor;
            let large = !(sample.weight.abs() <= self.job.suspicious * self.reference);
            let events = entry.events(&self.machine, l);
            if large && self.job.probe.is_none() {
                // needs double-double arithmetic in any case
                self.sums[sample.task].precise += 1;
                self.queues[position].precise.push((sample, inputs, None));
            } else if small[l] || !self.sampler.is_moderate(&sample.k) {
                both.push(Doubtful { sample, inputs, moved, events, safe: false });
            } else {
                // Every 32nd of the others is checked as well, for the record.
                self.safe += 1;
                if self.safe % 32 == 0 {
                    both.push(Doubtful { sample, inputs, moved, events, safe: true });
                } else {
                    self.sums[sample.task].single += 1;
                    self.accept(sample, events);
                    if self.job.verify {
                        self.queues[position].precise.push((sample, inputs, Some(sample.weight)));
                    }
                }
            }
            if let (Watch::Record(seen), true) = (&watch, self.job.probe.is_some()) {
                let Doubtful { sample, moved, .. } = both.last().unwrap();
                let b = self.machine.run(&entry.compiled, &[moved.as_slice()], true)[0] * sample.factor;
                let (hardest, softest) = self.sampler.momentum_range(&sample.k);
                let row = [sample.weight / self.reference, (sample.weight - b) / self.reference, hardest, softest];
                let row = row.into_iter().chain(seen.iter().map(|x| x[l]));
                self.probed.push((position, row.map(|x| x as f32).collect()));
            }
        }
        self.queues[position].doubtful.extend(both);
        self.clock.replay += started.elapsed().as_secs_f64();
        if self.queues[position].doubtful.len() >= LANES {
            self.compare_copies(position);
        }
        if self.queues[position].precise.len() >= LANES {
            self.replay_precise(position);
        }
        if self.pending.len() >= 256 {
            self.finish_pending();
        }
    }

    /// Evaluate the moved copies of the doubtful points and accept the points for which both agree.
    fn compare_copies(&mut self, position: usize) {
        let Some(entry) = self.queues[position].entry.clone() else { return };
        let started = Instant::now();
        let doubtful = std::mem::take(&mut self.queues[position].doubtful);
        let full = if doubtful.len() >= LANES { doubtful.len() / LANES * LANES } else { doubtful.len() };
        for block in doubtful[..full].chunks(LANES) {
            let second = self.machine.run(&entry.compiled, &block.iter().map(|x| x.moved.as_slice()).collect_vec(), true);
            self.blocks += 1;
            for (l, Doubtful { sample, inputs, events, safe, .. }) in block.iter().enumerate() {
                let (a, b) = (sample.weight, second[l] * sample.factor);
                let other = entry.events(&self.machine, l);
                if *safe {
                    let noise = ((a - b) / self.reference).abs();
                    let noise = if noise.is_finite() { noise } else { 1e9 };
                    self.noise = (self.noise.0 + 1, self.noise.1 + (a - b) / self.reference, self.noise.2 + noise, self.noise.3.max(noise));
                }
                let allowed = (self.job.tolerance.0 * self.reference).max(self.job.tolerance.1 * a.abs());
                let moments = |events| observables::first_moments(&self.job.observables, events, sample.factor);
                let same_moments = moments(events).zip(moments(&other)).all(|(x, y)| (x - y).abs() <= allowed);
                if (a - b).abs() <= allowed && same_moments {
                    self.sums[sample.task].difference += a - b;
                    self.accept(*sample, events.clone());
                    if self.job.verify {
                        self.queues[position].precise.push((*sample, inputs.clone(), Some(a)));
                    }
                } else {
                    self.sums[sample.task].precise += 1;
                    self.queues[position].precise.push((*sample, inputs.clone(), None));
                }
            }
        }
        self.queues[position].doubtful.extend(doubtful.into_iter().skip(full));
        self.clock.replay += started.elapsed().as_secs_f64();
    }

    /// Double-double arithmetic for points where the two copies disagree.
    fn replay_precise(&mut self, position: usize) {
        let queue = &mut self.queues[position];
        let Some(entry) = queue.entry.clone() else { return };
        let started = Instant::now();
        let waiting = std::mem::take(&mut queue.precise);
        for block in waiting.chunks(LANES) {
            let values = self.machine.run_precise(&entry.compiled, &block.iter().map(|x| x.1.as_slice()).collect_vec());
            for (lane, ((sample, inputs, accepted), value)) in block.iter().zip(values).enumerate() {
                let mut sample = *sample;
                let lost = sample.weight.abs() > LOST * self.reference;
                sample.weight = value * sample.factor;
                if let Some(accepted) = accepted {
                    let allowed = (self.job.tolerance.0 * self.reference).max(self.job.tolerance.1 * accepted.abs());
                    if (accepted - sample.weight).abs() > 100.0 * allowed && std::env::var("GL55_COMPARE").is_ok() {
                        println!("COMPARE {:e} {:e}{}", accepted, sample.weight, Machine::default().compare(&entry.compiled, inputs));
                    }
                    if (accepted - sample.weight).abs() > 3.0 * allowed && self.false_values.len() < 1000 {
                        self.false_values.push((sample, *accepted));
                    }
                    continue;
                }
                if sample.weight.abs() <= HUGE * self.reference && !lost {
                    self.accept(sample, entry.precise_events(&self.machine, lane));
                } else if sample.weight.is_finite() {
                    self.huge.push(sample);
                } else {
                    self.pending.push(sample);
                }
            }
        }
        self.clock.precise += started.elapsed().as_secs_f64();
        if self.huge.len() >= LANES {
            self.finish_huge();
        }
    }

    /// Evaluate the points with huge weights in arbitrary precision.
    fn finish_huge(&mut self) {
        let started = Instant::now();
        let mut work = Work::default();
        for mut sample in std::mem::take(&mut self.huge) {
            let point = flat(&self.sampler.routed(&sample.k));
            let (value, mut events) = (self.standard)(&mut self.integrand, self.model, &point, true).swap_remove(0);
            let weight = value * sample.factor;
            self.sums[sample.task].standard += 1;
            if !weight.is_finite() {
                self.sums[sample.task].lost += 1;
                continue;
            }
            match has_other_start(self.sampler, self.tapes, &sample, weight, &mut work, &mut self.machine) {
                Some(own) => events = own,
                None => sample.weight = weight,
            }
            self.accept(sample, events);
        }
        self.clock.standard += started.elapsed().as_secs_f64();
    }

    /// Standard evaluation of the points for which the copies disagree or which have no tape.
    fn finish_pending(&mut self) {
        if self.pending.is_empty() {
            return;
        }
        let started = Instant::now();
        let pending = std::mem::take(&mut self.pending);
        let points = pending.iter().flat_map(|s| flat(&self.sampler.routed(&s.k))).collect_vec();
        let values = (self.standard)(&mut self.integrand, self.model, &points, false);
        for (i, (mut sample, (mut value, mut events))) in pending.into_iter().zip(values).enumerate() {
            if !value.is_finite() {
                (value, events) = (self.standard)(&mut self.integrand, self.model, &points[12 * i..12 * (i + 1)], true).swap_remove(0);
            }
            let sums = &mut self.sums[sample.task];
            sums.standard += 1;
            if value.is_finite() {
                sample.weight = value * sample.factor;
                self.accept(sample, events);
            } else {
                sums.lost += 1;
            }
        }
        self.clock.standard += started.elapsed().as_secs_f64();
    }

    /// Add a point with its events to all sums.
    fn accept(&mut self, sample: Sampled, events: Events) {
        self.sums[sample.task].add(sample.weight);
        if let (Some(histograms), Some(p)) = (&self.job.histograms, self.sampler.fixed_momentum(&sample.k)) {
            let n = histograms.len();
            histograms.fill(&mut self.cells[n * sample.task..n * (sample.task + 1)], p, 0.0, sample.weight);
        }
        if !self.job.observables.is_empty() {
            let n = self.observed.len() / self.sums.len();
            let sums = &mut self.observed[n * sample.task..n * (sample.task + 1)];
            observables::fill(&self.job.observables, &events, sample.factor, 1.0, sums, &mut self.scratch);
        }
        if self.job.collect.is_some() {
            self.collected.push(sample);
        }
        self.top.push((sample, events));
        if self.top.len() >= 8 * self.job.top.max(64) {
            self.shorten();
        }
    }
    /// Evaluate the events of the collected points.
    fn collect_events(&mut self, work: &mut Work) {
        let mut groups = HashMap::<Vec<u32>, Vec<(usize, Vec<f64>)>>::new();
        for (i, sample) in self.collected.iter().enumerate() {
            if self.sampler.density(&sample.k, work).is_none() {
                continue;
            }
            let key = signature(self.sampler, work);
            if let Some(Some(entry)) = self.tapes.known.read().unwrap().get(&key) {
                let inputs = entry.inputs(&self.sampler.routed(&sample.k), work);
                groups.entry(key).or_default().push((i, inputs));
            }
        }
        self.collected_events = vec![Vec::new(); self.collected.len()];
        for (key, points) in groups {
            let Some(Some(entry)) = self.tapes.known.read().unwrap().get(&key).cloned() else { continue };
            for block in points.chunks(LANES) {
                self.machine.run_precise(&entry.compiled, &block.iter().map(|x| x.1.as_slice()).collect_vec());
                for (lane, (i, _)) in block.iter().enumerate() {
                    self.collected_events[*i] = self.machine.precise_parts(&entry.compiled, lane).map(|x| x.0).collect();
                }
            }
        }
    }

    /// Keep the samples with the largest contributions.
    fn shorten(&mut self) {
        let scales = self.scales;
        let size = |s: &(Sampled, Events)| -(s.0.weight * scales[s.0.task]).abs();
        let keep = (4 * self.job.top.max(1)).min(self.top.len());
        self.top.sort_unstable_by(|a, b| size(a).total_cmp(&size(b)));
        self.top.truncate(keep);
    }
}

/// Largest resident memory of this process so far in GB.
fn peak_memory() -> f64 {
    let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let line = status.lines().find(|l| l.starts_with("VmHWM"));
    line.and_then(|l| l.split_whitespace().nth(1)?.parse::<f64>().ok()).unwrap_or(0.0) / 1e6
}

/// Run a job on `threads` threads and return its results as JSON. `standard` evaluates points (12 numbers each) in the
/// usual way, in arbitrary precision if the last argument is true.
pub fn produce(
    integrand: &ProcessIntegrand,
    model: &Model,
    job: &Job,
    threads: usize,
    standard: &Standard,
) -> Result<serde_json::Value> {
    const CHUNK: u64 = 1024;
    let started = Instant::now();
    let ProcessIntegrand::CrossSection(cross_section) = integrand else {
        return Err(eyre!("only cross sections can be recorded"));
    };
    // The inputs of a recorded evaluation contain the centers of complete solve groups only.
    if product_mode() != ProductMode::Shared && !job.ordinary {
        return Err(eyre!("GL_PRODUCT does not work with recorded evaluations"));
    }
    let energy = cross_section.get_settings().kinematics.e_cm;
    let mut sampler = Sampler::new(&std::fs::read_to_string(&job.sampler)?, energy)?;
    if let Some(weights) = &job.weights {
        sampler.weights.clone_from(weights);
    }
    let sobol = Sobol::new(&std::fs::read_to_string(&job.sobol)?)?;
    if sampler.has_fixed_line() != LuFlow::get().is_some() {
        return Err(eyre!("GL_LU_FLOW and the sampler file must have the same path"));
    }
    if job.histograms.is_some() && !sampler.has_fixed_line() {
        return Err(eyre!("histograms need a fixed line"));
    }
    if !job.observables.is_empty() && sampler.has_fixed_line() {
        return Err(eyre!("observables need the usual scaling"));
    }
    job.observables.iter().try_for_each(Observable::validate)?;
    let observed = job.observables.iter().map(Observable::size).sum::<usize>();
    let cells = job.histograms.as_ref().map_or(0, |h| h.len());
    let chunks: Vec<(usize, u64, u64)> = job
        .tasks
        .iter()
        .enumerate()
        .flat_map(|(t, task)| {
            (0..task.3.div_ceil(CHUNK)).map(move |c| (t, task.2 + c * CHUNK, task.2 + ((c + 1) * CHUNK).min(task.3)))
        })
        .collect();
    let scales = job.tasks.iter().map(|t| sampler.weights[t.0] / t.3 as f64).collect_vec();
    // Typical weight of a point; `mean_abs` counts draws without a point as zero.
    let reference = sampler.mean_abs / sampler.efficiency;
    let tapes = Tapes::default();
    let next = AtomicUsize::new(0);
    let results = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for _ in 0..threads {
            let copy = evaluators::evaluation_copy(integrand);
            let (sampler, sobol, tapes, next, results, chunks, scales) =
                (&sampler, &sobol, &tapes, &next, &results, &chunks, &scales);
            scope.spawn(move || {
                let mut worker = Worker {
                    integrand: copy,
                    model,
                    sampler,
                    tapes,
                    job,
                    reference,
                    scales,
                    machine: Machine::default(),
                    queues: Vec::new(),
                    index: HashMap::new(),
                    pending: Vec::new(),
                    huge: Vec::new(),
                    sums: vec![Sums::default(); job.tasks.len()],
                    top: Vec::new(),
                    clock: Clock::default(),
                    blocks: 0,
                    recorded: 0,
                    refusals: HashMap::new(),
                    false_values: Vec::new(),
                    collected: Vec::new(),
                    collected_events: Vec::new(),
                    safe: 0,
                    noise: (0, 0.0, 0.0, 0.0),
                    probed: Vec::new(),
                    cells: vec![[0.0; 2]; cells * job.tasks.len()],
                    observed: vec![0.0; observed * job.tasks.len()],
                    scratch: Scratch::default(),
                    standard,
                };
                let mut work = Work::default();
                let mut u = Vec::new();
                loop {
                    let c = next.fetch_add(1, Ordering::Relaxed);
                    let Some(&(t, first, last)) = chunks.get(c) else { break };
                    let (channel, scramble, ..) = job.tasks[t];
                    let seeds = Sobol::seeds(job.seed, channel, scramble, sampler.dimensions(channel) + 3);
                    for i in first..last {
                        let started = Instant::now();
                        sobol.point(i, &seeds, &mut u);
                        let point = sampler.draw(channel, &u, &mut work);
                        let Some((k, om)) = point else {
                            worker.clock.sampler += started.elapsed().as_secs_f64();
                            continue;
                        };
                        worker.sums[t].points += 1;
                        let q = sampler.density(&k, &mut work);
                        worker.clock.sampler += started.elapsed().as_secs_f64();
                        match q {
                            Some(q) if q > 0.0 && q.is_finite() => {
                                worker.add(Sampled { task: t, k, factor: om / q, weight: 0.0 }, &work);
                            }
                            _ => worker.sums[t].uncertain += 1,
                        }
                    }
                }
                for position in 0..worker.queues.len() {
                    worker.replay(position);
                    worker.compare_copies(position);
                    worker.replay_precise(position);
                }
                worker.finish_pending();
                worker.finish_huge();
                worker.shorten();
                if job.collect_events {
                    worker.collect_events(&mut work);
                }
                if let Some(path) = &job.probe {
                    // one thread is enough
                    let width = worker.probed.iter().map(|x| x.1.len()).max().unwrap_or(0);
                    let rows = worker.probed.iter().filter(|x| x.1.len() == width).flat_map(|x| &x.1);
                    let bytes = rows.flat_map(|x| x.to_le_bytes()).collect_vec();
                    let _ = std::fs::write(path, bytes).and_then(|_| std::fs::write(format!("{path}.width"), width.to_string()));
                }
                let structures = work.memory.iter().fold([0; 3], |s, m| [s[0] + m.solved, s[1] + m.direct, s[2] + m.failed]);
                results.lock().unwrap().push((worker.sums, worker.top, worker.clock, worker.blocks, worker.recorded, structures, worker.refusals, worker.false_values, (worker.collected, worker.collected_events), worker.noise, (worker.cells, worker.observed)));
            });
        }
    });
    let mut sums = vec![Sums::default(); job.tasks.len()];
    let (mut top, mut clock, mut blocks, mut recorded, mut structures) = (Vec::new(), Clock::default(), 0, 0, [0; 3]);
    let mut refusals = HashMap::<(usize, String), usize>::new();
    let mut false_values = Vec::new();
    let mut file = job.collect.as_ref().map(std::fs::File::create).transpose()?;
    let mut noise = (0, 0.0, 0.0, 0.0_f64);
    let mut histograms = vec![[0.0; 2]; cells * job.tasks.len()];
    let mut observables = vec![0.0; observed * job.tasks.len()];
    for (s, t, c, b, r, m, f, v, (samples, events), d, h) in results.into_inner().unwrap() {
        histograms.iter_mut().zip(h.0).for_each(|(a, b)| *a = [a[0] + b[0], a[1] + b[1]]);
        observables.iter_mut().zip(h.1).for_each(|(a, b)| *a += b);
        noise = (noise.0 + d.0, noise.1 + d.1, noise.2 + d.2, noise.3.max(d.3));
        false_values.extend(v);
        if let Some(file) = &mut file {
            let mut bytes = Vec::with_capacity(samples.len() * 120);
            let width = events.iter().map(Vec::len).max().unwrap_or(0);
            for (i, s) in samples.iter().enumerate() {
                let parts = events.get(i).into_iter().flatten().copied();
                let missing = width - events.get(i).map_or(0, Vec::len);
                let row = std::iter::once(s.task as f64).chain(flat(&s.k)).chain([s.factor, s.weight]);
                let row = row.chain(parts).chain(std::iter::repeat_n(f64::NAN, missing));
                row.for_each(|x| bytes.extend(x.to_le_bytes()));
            }
            std::io::Write::write_all(file, &bytes)?;
        }
        f.into_iter().for_each(|(k, n)| *refusals.entry(k).or_default() += n);
        sums.iter_mut().zip(&s).for_each(|(a, b)| a.merge(b));
        top.extend(t);
        clock = Clock {
            sampler: clock.sampler + c.sampler,
            replay: clock.replay + c.replay,
            precise: clock.precise + c.precise,
            record: clock.record + c.record,
            standard: clock.standard + c.standard,
        };
        blocks += b;
        recorded += r;
        structures = std::array::from_fn(|i| structures[i] + m[i]);
    }
    // The largest samples again in arbitrary precision; further down the list as long as one of them changes.
    let arb = Instant::now();
    let size = |s: &(Sampled, Events)| -(s.0.weight * scales[s.0.task]).abs();
    top.sort_unstable_by(|a, b| size(a).total_cmp(&size(b)));
    let (mut checked, mut corrected) = (0, Vec::new());
    let mut scratch = Scratch::default();
    let (mut work, mut machine, mut other_starts) = (Work::default(), Machine::default(), 0);
    while checked < top.len() && job.top > 0 {
        let batch = checked..(checked + job.top).min(top.len());
        let next = AtomicUsize::new(batch.start);
        let values = std::sync::Mutex::new(vec![(f64::NAN, Events::default()); batch.len()]);
        std::thread::scope(|scope| {
            for _ in 0..threads.min(batch.len()) {
                let mut copy = evaluators::evaluation_copy(integrand);
                let (sampler, next, values, top, batch) = (&sampler, &next, &values, &top, &batch);
                scope.spawn(move || {
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= batch.end {
                            break;
                        }
                        let sample = &top[i].0;
                        let (value, events) = standard(&mut copy, model, &flat(&sampler.routed(&sample.k)), true).swap_remove(0);
                        values.lock().unwrap()[i - batch.start] = (value * sample.factor, events);
                    }
                });
            }
        });
        let before = corrected.len();
        for (i, (w, right)) in batch.clone().zip(values.into_inner().unwrap()) {
            let (sample, events) = &mut top[i];
            let differs = w.is_finite() && (w - sample.weight).abs() > 1e-2 * sample.weight.abs();
            if differs && has_other_start(&sampler, &tapes, sample, w, &mut work, &mut machine).is_some() {
                other_starts += 1;
            } else if differs {
                let sums = &mut sums[sample.task];
                let old = sample.weight;
                sums.sum += w - old;
                sums.square += w * w - old * old;
                sums.abs += w.abs() - old.abs();
                if let (Some(h), Some(p)) = (&job.histograms, sampler.fixed_momentum(&sample.k)) {
                    h.fill(&mut histograms[cells * sample.task..cells * (sample.task + 1)], p, old, w);
                }
                if observed > 0 {
                    let sums = &mut observables[observed * sample.task..observed * (sample.task + 1)];
                    for (events, sign) in [(&*events, -1.0), (&right, 1.0)] {
                        observables::fill(&job.observables, events, sample.factor, sign, sums, &mut scratch);
                    }
                    *events = right;
                }
                corrected.push((i, old, w));
                sample.weight = w;
            }
        }
        checked = batch.end;
        if corrected.len() == before {
            break;
        }
    }
    top.truncate(checked.max(30));
    if let Some(h) = &job.histograms {
        std::fs::write(&h.output, histograms.iter().flatten().flat_map(|x| x.to_le_bytes()).collect_vec())?;
    }
    if observed > 0 {
        std::fs::write(&job.observables_output, observables.iter().flat_map(|x| x.to_le_bytes()).collect_vec())?;
    }
    let failures = tapes.failures.into_inner().unwrap();
    let known = tapes.known.into_inner().unwrap();
    Ok(serde_json::json!({
        "tasks": job.tasks,
        "sums": sums.iter().map(|s| (s.points, s.sum, s.square, s.abs, s.largest, s.difference, s.uncertain, s.precise, s.standard, s.lost, s.single)).collect_vec(),
        "top": top.iter().map(|(s, _)| (s.task, flat(&s.k), s.factor, s.weight)).collect_vec(),
        "corrected": corrected,
        "other_starts": other_starts,
        "checked": checked,
        "blocks": blocks,
        "recorded": recorded,
        "tapes": known.len(),
        "refused": known.values().filter(|x| x.is_none()).count(),
        "refusals": refusals.iter().map(|(k, n)| (n, k.0, &k.1)).sorted_by_key(|x| std::cmp::Reverse(*x.0)).take(12).collect_vec(),
        "false_values": false_values.iter().map(|(s, w)| (s.task, flat(&s.k), s.factor, w, s.weight)).collect_vec(),
        "failures": failures.values().filter(|x| x.failed > 0).map(|x| (x.failed, &x.reason)).collect_vec(),
        "events": known.values().flatten().next().map(|e| &*e.events),
        "largest_tape": known.values().flatten().map(|e| e.compiled.describe()).max_by_key(|x| x.len()),
        "spot_checks": noise,
        "start_points": structures,
        "threads": threads,
        "memory_gb": peak_memory(),
        "seconds": {
            "sampler": clock.sampler, "replay": clock.replay, "precise": clock.precise, "record": clock.record, "standard": clock.standard,
            "arb_wall": arb.elapsed().as_secs_f64(), "wall": started.elapsed().as_secs_f64(),
        },
    }))
}
