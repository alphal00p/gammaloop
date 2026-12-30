//! Fit of the channel weights and of the densities over the cut momenta and radial coordinates of every channel.
//!
//! The samples come from the present mixture. The new mixture `q = sum_j b_j rho_j h_j1 h_j2 d_j` minimises
//! `int |F|^p q^(1-p)`: maximum likelihood for `p = 1`, the variance for `p = 2`. Every setting is judged by the variance
//! on the half of the samples that it has not seen.
use crate::ENERGY;
use crate::replay::sampler::{Sampler, V3, Work};
use std::sync::Mutex;

const CELLS: usize = 96;
const BINS: usize = 16;
const ANGLES: usize = 48;
pub(crate) const SIZE: usize = CELLS + 3 * BINS + 2 * ANGLES;
/// First cell of every coordinate.
pub(crate) const OFFSETS: [usize; 6] = [
    0,
    CELLS,
    CELLS + BINS,
    CELLS + 2 * BINS,
    CELLS + 3 * BINS,
    CELLS + 3 * BINS + ANGLES,
];
const ITERATIONS: usize = 60;

/// Fitted parameters of one channel: densities relative to the plain channel.
#[derive(Clone)]
struct Shape {
    rho: [f64; SIZE],
}
#[derive(Clone)]
struct Mixture {
    b: Vec<f64>,
    shapes: Vec<Shape>,
}
/// Probability of the cells for the plain channels, and the fraction of draws that give a point.
struct Plain {
    share: Vec<[f64; SIZE]>,
    accepted: Vec<f64>,
}
struct Data {
    channels: usize,
    /// density of every plain normalised channel over the present normalised mixture
    ratio: Vec<f32>,
    cells: Vec<[u8; 6]>,
    /// integration measure and |F| over the present density
    measure: Vec<f64>,
    weight: Vec<f64>,
    half: Vec<bool>,
}

fn factor(shape: &Shape, c: &[u8; 6]) -> f64 {
    let mut f = 1.0;
    for (c, offset) in c.iter().zip(OFFSETS) {
        if *c != 255 {
            f *= shape.rho[offset + *c as usize];
        }
    }
    f
}

fn chunks(n: usize, threads: usize) -> Vec<std::ops::Range<usize>> {
    let m = n.div_ceil(threads).max(1);
    (0..threads)
        .map(|t| (t * m).min(n)..((t + 1) * m).min(n))
        .collect()
}

/// One pass over the samples: per channel the sums over the cells of `T q^-p` times the component density, per channel
/// the effective number of samples, and the variance.
fn pass(
    data: &Data,
    use_half: Option<bool>,
    m: &Mixture,
    p: f64,
    threads: usize,
) -> (Vec<[f64; SIZE]>, Vec<f64>, Vec<f64>, f64) {
    let n = data.channels;
    let result = Mutex::new((vec![[0.0; SIZE]; n], vec![0.0; n], vec![0.0; n], 0.0));
    std::thread::scope(|scope| {
        for range in chunks(data.weight.len(), threads) {
            let result = &result;
            scope.spawn(move || {
                let (mut g, mut total, mut square, mut variance) =
                    (vec![[0.0; SIZE]; n], vec![0.0; n], vec![0.0; n], 0.0);
                let mut parts = vec![0.0; n];
                for i in range {
                    if use_half.is_some_and(|h| data.half[i] != h) || data.weight[i] == 0.0 {
                        continue;
                    }
                    let (ratio, cells) = (
                        &data.ratio[i * n..(i + 1) * n],
                        &data.cells[i * n..(i + 1) * n],
                    );
                    let mut q = 0.0;
                    for j in 0..n {
                        parts[j] = if ratio[j] > 0.0 {
                            ratio[j] as f64 * factor(&m.shapes[j], &cells[j])
                        } else {
                            0.0
                        };
                        q += m.b[j] * parts[j];
                    }
                    let w = data.weight[i];
                    variance += data.measure[i] * w * w / q;
                    if p == 0.0 {
                        continue;
                    }
                    let t = data.measure[i] * w.powf(p) * q.powf(-p);
                    for j in 0..n {
                        let x = t * parts[j];
                        if x > 0.0 {
                            total[j] += x;
                            square[j] += x * x;
                            for (c, offset) in cells[j].iter().zip(OFFSETS) {
                                if *c != 255 {
                                    g[j][offset + *c as usize] += x;
                                }
                            }
                        }
                    }
                }
                let mut r = result.lock().unwrap();
                r.3 += variance;
                for j in 0..n {
                    r.1[j] += total[j];
                    r.2[j] += square[j];
                    for c in 0..SIZE {
                        r.0[j][c] += g[j][c];
                    }
                }
            });
        }
    });
    result.into_inner().unwrap()
}

fn fit(
    data: &Data,
    plain: &Plain,
    half: Option<bool>,
    start: &Mixture,
    p: f64,
    grids: bool,
    threads: usize,
) -> Mixture {
    let n = data.channels;
    let mut m = start.clone();
    if grids {
        // No draws where a channel never gives a point.
        for (shape, share) in m.shapes.iter_mut().zip(&plain.share) {
            for (a, b) in OFFSETS.iter().zip(OFFSETS.iter().skip(1).chain([&SIZE])) {
                if share[*a..*b].iter().any(|x| *x > 0.0) {
                    (*a..*b)
                        .filter(|c| share[*c] == 0.0)
                        .for_each(|c| shape.rho[c] = 0.0);
                }
            }
        }
    }
    for _ in 0..ITERATIONS {
        let (g, total, square, _) = pass(data, half, &m, p, threads);
        for j in 0..n {
            if total[j] <= 0.0 {
                continue;
            }
            if grids {
                let effective = total[j] * total[j] / square[j].max(1e-300);
                let ranges = OFFSETS
                    .iter()
                    .zip(OFFSETS.iter().skip(1).chain([&SIZE]))
                    .map(|(a, b)| *a..*b);
                for (range, prior) in ranges.zip([1000.0, 300.0, 300.0, 300.0, 500.0, 500.0]) {
                    let share = &plain.share[j];
                    let seen: f64 = range.clone().map(|c| g[j][c]).sum();
                    if range.clone().map(|c| share[c]).sum::<f64>() < 0.5 || seen <= 0.0 {
                        continue;
                    }
                    let rho = &mut m.shapes[j].rho;
                    for c in range.clone() {
                        let expected = share[c] * rho[c];
                        if expected > 0.0 {
                            let change =
                                ((g[j][c] / expected) / seen).powf(0.8 / p).clamp(0.2, 5.0);
                            let new = rho[c] * change;
                            rho[c] =
                                ((effective * new + prior) / (effective + prior)).clamp(0.05, 30.0);
                        }
                    }
                    let norm: f64 = range.clone().map(|c| share[c] * rho[c]).sum();
                    range.for_each(|c| rho[c] /= norm);
                }
            }
            m.b[j] *= total[j].powf(1.0 / p);
        }
        for _ in 0..3 {
            let sum: f64 = m.b.iter().sum();
            // A channel that rarely gives a point is expensive: its smallest share is lower.
            m.b.iter_mut().zip(&plain.accepted).for_each(|(b, f)| {
                *b = if *f > 0.0 {
                    (*b / sum).max(0.05 / n as f64 * (f / 0.05).min(1.0))
                } else {
                    0.0
                }
            });
        }
        let sum: f64 = m.b.iter().sum();
        m.b.iter_mut().for_each(|b| *b /= sum);
    }
    m
}

/// `fit SAMPLER.json SAMPLES.bin TASKS.json OUT.json THREADS [all]` : `all` compares other powers and a fit of the
/// channel weights alone. `SAMPLES.bin` is the file of the option `collect` of a production job.
pub fn run(args: &[String]) {
    let text = std::fs::read_to_string(&args[2]).unwrap();
    let mut json: serde_json::Value = serde_json::from_str(&text).unwrap();
    let present = Sampler::new(&text, ENERGY).unwrap();
    let plain = Sampler::new(&text, ENERGY).unwrap().without_grids();
    let samples: Vec<f64> = std::fs::read(&args[3])
        .unwrap()
        .chunks_exact(8)
        .map(|bytes| f64::from_le_bytes(bytes.try_into().unwrap()))
        .collect();
    let tasks: Vec<(usize, u32, u64, u64)> =
        serde_json::from_str(&std::fs::read_to_string(&args[4]).unwrap()).unwrap();
    let threads: usize = args[6].parse().unwrap();
    let n = present.len();
    let count = samples.len() / 15;
    let scramblings = tasks.iter().map(|t| t.1).max().unwrap() + 1;
    let kinds: Vec<bool> = json["channels"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| c["type"] == "LMBChannel")
        .collect();

    // Shares of the cells for the plain channels.
    const DRAWS: usize = 40_000;
    let shares = Mutex::new((vec![[0.0; SIZE]; n], vec![0.0; n]));
    let next = std::sync::atomic::AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for t in 0..threads {
            let (shares, next, plain, present) = (&shares, &next, &plain, &present);
            scope.spawn(move || {
                let (mut work, mut cells) = (Work::default(), Vec::new());
                let mut random = crate::Random(1000 + t as u64);
                loop {
                    let j = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if j >= n {
                        break;
                    }
                    if present.weights[j] <= 0.0 {
                        continue;
                    }
                    let (mut share, mut accepted) = ([0.0; SIZE], 0.0);
                    let d = plain.dimensions(j) + 3;
                    let (mut drawn, mut points) = (0, 0);
                    while drawn < DRAWS || (points < DRAWS / 4 && drawn < 20 * DRAWS) {
                        drawn += 1;
                        let u: Vec<f64> = (0..d).map(|_| random.next()).collect();
                        let Some((k, om)) = plain.draw(j, &u, &mut work) else {
                            continue;
                        };
                        if plain.density(&k, &mut work).is_none() {
                            continue;
                        }
                        plain.cells(&mut work, &mut cells);
                        points += 1;
                        accepted += om;
                        for (c, offset) in cells[j].iter().zip(OFFSETS) {
                            if *c != 255 {
                                share[offset + *c as usize] += om;
                            }
                        }
                    }
                    share
                        .iter_mut()
                        .for_each(|x| *x /= f64::max(accepted, 1e-300));
                    let mut s = shares.lock().unwrap();
                    s.0[j] = share;
                    s.1[j] = accepted / drawn as f64;
                }
            });
        }
    });
    let (share, accepted) = shares.into_inner().unwrap();
    let info = Plain { share, accepted };

    // Present density, plain densities and cells of every sample.
    let mut data = Data {
        channels: n,
        ratio: vec![0.0; count * n],
        cells: vec![[255; 6]; count * n],
        measure: vec![0.0; count],
        weight: vec![0.0; count],
        half: vec![false; count],
    };
    // integral of the present mixture: accepted fraction of its draws
    let mut inside = 0.0;
    {
        let size = count.div_ceil(threads).max(1);
        let parts = data
            .ratio
            .chunks_mut(size * n)
            .zip(data.cells.chunks_mut(size * n))
            .zip(data.measure.chunks_mut(size))
            .zip(data.weight.chunks_mut(size))
            .zip(data.half.chunks_mut(size))
            .zip(samples.chunks(size * 15));
        std::thread::scope(|scope| {
            for (((((ratio, cells), measure), weight), half), samples) in parts {
                let (present, plain, tasks, info) = (&present, &plain, &tasks, &info);
                scope.spawn(move || {
                    let (mut work, mut other, mut own) =
                        (Work::default(), Work::default(), Vec::new());
                    for (i, row) in samples.chunks_exact(15).enumerate() {
                        let k: [V3; 4] =
                            std::array::from_fn(|l| std::array::from_fn(|c| row[1 + 3 * l + c]));
                        let (Some(q), Some(_)) = (
                            present.density(&k, &mut work),
                            plain.density(&k, &mut other),
                        ) else {
                            continue;
                        };
                        let task = &tasks[row[0] as usize];
                        let om = row[13] * q;
                        if !(row[14].is_finite() && q > 0.0 && om > 0.0) {
                            continue;
                        }
                        // The density of the present mixture stays unnormalised here; its integral follows below.
                        measure[i] =
                            present.weights[task.0] / task.3 as f64 * om * 2.0 / scramblings as f64;
                        weight[i] = (row[14] / om).abs();
                        half[i] = 2 * task.1 < scramblings;
                        plain.cells(&mut other, &mut own);
                        cells[i * n..(i + 1) * n].copy_from_slice(&own);
                        for j in 0..n {
                            ratio[i * n + j] = if info.accepted[j] > 0.0 {
                                (other.density[j] / info.accepted[j] / q) as f32
                            } else {
                                0.0
                            };
                        }
                    }
                });
            }
        });
    }
    // normalise: int q = e, W -> F e/q, ratios -> d_j e/q, measure -> 1/e
    for h in [true, false] {
        inside += 0.5
            * (0..count)
                .filter(|i| data.half[*i] == h)
                .map(|i| data.measure[i])
                .sum::<f64>();
    }
    data.measure.iter_mut().for_each(|x| *x /= inside);
    data.weight.iter_mut().for_each(|x| *x *= inside);
    data.ratio.iter_mut().for_each(|x| *x *= inside as f32);

    let unit = Shape { rho: [1.0; SIZE] };
    let equal = |b: Vec<f64>| Mixture {
        b,
        shapes: vec![unit.clone(); n],
    };
    let b0: Vec<f64> = present
        .weights
        .iter()
        .zip(&info.accepted)
        .map(|(a, f)| a * f)
        .collect();
    let sum: f64 = b0.iter().sum();
    let start = equal(b0.iter().map(|b| b / sum).collect());
    // variance of the present mixture on both halves (its density is one in these units)
    let now: Vec<f64> = [true, false]
        .iter()
        .map(|h| {
            (0..count)
                .filter(|i| data.half[*i] == *h)
                .map(|i| data.measure[i] * data.weight[i].powi(2))
                .sum()
        })
        .collect();
    let mean: f64 = 0.5
        * (0..count)
            .map(|i| data.measure[i] * data.weight[i])
            .sum::<f64>();
    let mut best = (f64::INFINITY, 0.0, false);
    let mut report = String::new();
    // Maximum likelihood with densities was best or close to it in all long comparisons.
    let compare = args.get(7).is_some_and(|x| x == "all");
    let settings: &[(f64, bool)] = if compare {
        &[(1.0, true), (1.5, false), (1.5, true), (2.0, true)]
    } else {
        &[(1.0, true)]
    };
    for &(p, grids) in settings {
        let v: Vec<f64> = [true, false]
            .iter()
            .zip(now.iter().rev())
            .map(|(h, now)| {
                let m = fit(&data, &info, Some(*h), &start, p, grids, threads);
                pass(&data, Some(!h), &m, 0.0, threads).3 / now
            })
            .collect();
        report += &format!(
            " p={p}{}: {:.2} {:.2}",
            if grids { " grids" } else { "" },
            v[0],
            v[1]
        );
        let score = 0.5 * (v[0] + v[1]);
        if score < best.0 {
            best = (score, p, grids);
        }
    }
    let m = fit(&data, &info, None, &start, best.1, best.2, threads);
    // back to weights of unnormalised channels
    let mut raw: Vec<f64> =
        m.b.iter()
            .zip(&info.accepted)
            .map(|(b, f)| if *f > 0.0 { b / f } else { 0.0 })
            .collect();
    // The maps of the sampler take every grid with mean one over its cells; the factor goes into the weight.
    let mut m = m;
    for j in 0..n {
        for (a, b) in OFFSETS.iter().zip(OFFSETS.iter().skip(1).chain([&SIZE])) {
            let mean = m.shapes[j].rho[*a..*b].iter().sum::<f64>() / (b - a) as f64;
            m.shapes[j].rho[*a..*b].iter_mut().for_each(|x| *x /= mean);
            raw[j] *= mean;
        }
    }
    let total: f64 = raw.iter().sum();
    let weights: Vec<f64> = raw.iter().map(|x| x / total).collect();
    if best.2 {
        for (j, c) in json["channels"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .enumerate()
        {
            if kinds[j] {
                continue;
            }
            let rho = &m.shapes[j].rho;
            c["grid"] = serde_json::json!(rho[..CELLS]);
            c["radial"] = serde_json::json!([
                rho[OFFSETS[1]..OFFSETS[2]],
                rho[OFFSETS[2]..OFFSETS[3]],
                rho[OFFSETS[3]..OFFSETS[4]]
            ]);
            c["angular"] = serde_json::json!([rho[OFFSETS[4]..OFFSETS[5]], rho[OFFSETS[5]..]]);
        }
    }
    json["weights"] = serde_json::json!(weights);
    json["eff"] = serde_json::json!(1.0 / total);
    json["mean_abs"] = serde_json::json!(mean);
    json["fit"] =
        serde_json::json!({"p": best.1, "grids": best.2, "gain": best.0, "samples": count});
    std::fs::write(&args[5], serde_json::to_string(&json).unwrap()).unwrap();
    println!(
        "sigma/int|F| {:.2}; sigma^2 on the other half, new/old:{report} -> p = {}{} {:.2}",
        (0.5 * (now[0] + now[1])).sqrt() / mean,
        best.1,
        if best.2 { " grids" } else { "" },
        best.0
    );
}
