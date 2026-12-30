//! Cells of the fitted densities in which a channel never gives a point get no draws. The density of the channel vanishes
//! there anyway, so the mixture stays the same while no draws are wasted.
use crate::ENERGY;
use crate::fit::{OFFSETS, SIZE};
use crate::replay::sampler::{Sampler, Work};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

/// `prune SAMPLER.json OUT.json THREADS` : also writes the acceptance and the time per draw of every channel.
pub fn run(args: &[String]) {
    let text = std::fs::read_to_string(&args[2]).unwrap();
    let mut json: serde_json::Value = serde_json::from_str(&text).unwrap();
    let threads: usize = args[4].parse().unwrap();
    let plain = Sampler::new(&text, ENERGY).unwrap().without_grids();
    let n = plain.len();
    let mut weights = plain.weights.clone();
    let fitted: Vec<bool> = json["channels"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| c["grid"].is_array())
        .collect();
    // Thresholds that always overlap have no place where they almost touch.
    let tested: Vec<bool> = json["channels"]
        .as_array()
        .unwrap()
        .iter()
        .zip(&fitted)
        .map(|(c, f)| *f || c["type"] == "ConeT")
        .collect();
    let hits = Mutex::new(vec![[0.0; SIZE]; n]);
    let next = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for t in 0..threads {
            let (hits, next, plain, tested) = (&hits, &next, &plain, &tested);
            scope.spawn(move || {
                let (mut work, mut cells) = (Work::default(), Vec::new());
                let mut random = crate::Random(77 + t as u64);
                loop {
                    let j = next.fetch_add(1, Ordering::Relaxed);
                    if j >= n {
                        break;
                    }
                    if !tested[j] || plain.weights[j] <= 0.0 {
                        continue;
                    }
                    let d = plain.dimensions(j) + 3;
                    let mut mine = [0.0; SIZE];
                    let mut total = 0;
                    for _ in 0..1_000_000 {
                        let u: Vec<f64> = (0..d).map(|_| random.next()).collect();
                        let Some((k, _)) = plain.draw(j, &u, &mut work) else {
                            continue;
                        };
                        if plain.density(&k, &mut work).is_none() {
                            continue;
                        }
                        plain.cells(&mut work, &mut cells);
                        for (c, offset) in cells[j].iter().zip(OFFSETS) {
                            if *c != 255 {
                                mine[offset + *c as usize] += 1.0;
                            }
                        }
                        total += 1;
                        if total == 20_000 {
                            break;
                        }
                    }
                    hits.lock().unwrap()[j] = mine;
                }
            });
        }
    });
    let hits = hits.into_inner().unwrap();
    let present: Vec<usize> = (0..n).filter(|j| tested[*j] && weights[*j] > 0.0).collect();
    for j in present {
        if hits[j].iter().all(|x| *x == 0.0) {
            weights[j] = 0.0;
            continue;
        }
        if !fitted[j] {
            continue;
        }
        let c = &mut json["channels"][j];
        let pieces = [
            ("grid", None),
            ("radial", Some(0)),
            ("radial", Some(1)),
            ("radial", Some(2)),
            ("angular", Some(0)),
            ("angular", Some(1)),
        ];
        for ((name, part), (a, b)) in pieces
            .into_iter()
            .zip(OFFSETS.iter().zip(OFFSETS.iter().skip(1).chain([&SIZE])))
        {
            let hits = &hits[j][*a..*b];
            if hits.iter().all(|x| *x == 0.0) {
                continue;
            }
            let grid = match part {
                None => &mut c[name],
                Some(i) => &mut c[name][i],
            };
            let old: Vec<f64> = grid
                .as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_f64().unwrap())
                .collect();
            let kept: Vec<f64> = old
                .iter()
                .zip(hits)
                .map(|(r, h)| if *h > 0.0 { *r } else { 0.0 })
                .collect();
            let mean = kept.iter().sum::<f64>() / kept.len() as f64;
            *grid = serde_json::json!(kept.iter().map(|x| x / mean).collect::<Vec<_>>());
            weights[j] *= mean;
        }
    }
    let sum: f64 = weights.iter().sum();
    weights.iter_mut().for_each(|w| *w /= sum);
    json["weights"] = serde_json::json!(weights);
    // Acceptance, time per draw and the fraction of all draws with a point, with the new densities.
    let new = Sampler::new(&json.to_string(), ENERGY).unwrap();
    let next = AtomicUsize::new(0);
    let result = Mutex::new((vec![0.0; n], vec![0.0; n], 0.0));
    std::thread::scope(|scope| {
        for t in 0..threads {
            let (result, next, new, weights) = (&result, &next, &new, &weights);
            scope.spawn(move || {
                let mut work = Work::default();
                let mut random = crate::Random(177 + t as u64);
                loop {
                    let j = next.fetch_add(1, Ordering::Relaxed);
                    if j >= n {
                        break;
                    }
                    if weights[j] <= 0.0 {
                        continue;
                    }
                    let d = new.dimensions(j) + 3;
                    let started = Instant::now();
                    let (mut points, mut inside) = (0.0, 0.0);
                    const DRAWS: usize = 20_000;
                    for _ in 0..DRAWS {
                        let u: Vec<f64> = (0..d).map(|_| random.next()).collect();
                        if let Some((_, om)) = new.draw(j, &u, &mut work) {
                            points += 1.0;
                            inside += om;
                        }
                    }
                    let mut r = result.lock().unwrap();
                    r.0[j] = points / DRAWS as f64;
                    r.1[j] = 1e6 * started.elapsed().as_secs_f64() / DRAWS as f64;
                    r.2 += weights[j] * inside / DRAWS as f64;
                }
            });
        }
    });
    let (points, time, inside) = result.into_inner().unwrap();
    println!(
        "fraction of draws with a point {:.4} -> {:.4}",
        json["eff"].as_f64().unwrap_or(0.0),
        inside
    );
    json["eff"] = serde_json::json!(inside);
    json["accepted"] = serde_json::json!(points);
    json["draw_us"] = serde_json::json!(time);
    std::fs::write(&args[3], serde_json::to_string(&json).unwrap()).unwrap();
}
