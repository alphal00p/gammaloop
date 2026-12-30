//! Every channel, integrated with points of the whole mixture, must give the fraction of its own draws that give a
//! point.
use crate::replay::sampler::{Sampler, Work};
use crate::{ENERGY, Random};
use std::time::{Duration, Instant};

/// `check SAMPLER.json DRAWS [all]` : `all` prints every channel.
pub fn run(args: &[String]) {
    let sampler = Sampler::new(&std::fs::read_to_string(&args[2]).unwrap(), ENERGY).unwrap();
    let draws: usize = args[3].parse().unwrap();
    let (mut work, mut random) = (Work::default(), Random(7));
    let channels = sampler.len();
    let mut accepted = vec![[0.0; 2]; channels];
    let mut inside = vec![[0.0; 2]; channels];
    let (mut total, mut uncertain, mut drawing) = (0, 0, Duration::ZERO);
    let started = Instant::now();
    // Channels that rarely give a point need some draws of their own for their accepted fraction.
    const FEWEST: usize = 4000;
    for j in (0..channels).filter(|j| sampler.weights[*j] > 0.0) {
        let dimensions = sampler.dimensions(j) + 3;
        let count = ((sampler.weights[j] * draws as f64).ceil() as usize).max(FEWEST);
        total += count;
        let mut part = vec![[0.0; 2]; channels];
        for _ in 0..count {
            let u: Vec<f64> = (0..dimensions).map(|_| random.next()).collect();
            let begin = Instant::now();
            let point = sampler.draw(j, &u, &mut work);
            drawing += begin.elapsed();
            let Some((k, w)) = point else { continue };
            accepted[j][0] += w / count as f64;
            accepted[j][1] += w * w / count as f64;
            let Some(q) = sampler.density(&k, &mut work) else {
                uncertain += 1;
                continue;
            };
            for (part, d) in part.iter_mut().zip(&work.density) {
                let x = w * d / q;
                part[0] += x / count as f64;
                part[1] += x * x / count as f64;
            }
        }
        accepted[j][1] = (accepted[j][1] - accepted[j][0].powi(2)) / count as f64;
        for (inside, part) in inside.iter_mut().zip(&part) {
            inside[0] += sampler.weights[j] * part[0];
            inside[1] += sampler.weights[j].powi(2) * (part[1] - part[0] * part[0]) / count as f64;
        }
    }
    let seconds = started.elapsed().as_secs_f64();
    let (mut chi2, mut compared, mut worst) = (0.0, 0, (0.0_f64, 0));
    for j in (0..channels).filter(|j| sampler.weights[*j] > 0.0) {
        let pull = (inside[j][0] - accepted[j][0]) / (inside[j][1] + accepted[j][1]).sqrt();
        chi2 += pull * pull;
        compared += 1;
        if pull.abs() > worst.0.abs() {
            worst = (pull, j);
        }
        if args.len() > 4 {
            println!(
                "  {:52} integral {:.4} +- {:.4}, accepted {:.4} +- {:.4}, pull {:+.1}",
                sampler.names[j],
                inside[j][0],
                inside[j][1].sqrt(),
                accepted[j][0],
                accepted[j][1].sqrt(),
                pull
            );
        }
    }
    println!(
        "{:10} {compared} channels, {total} draws, chi2/n {:.2}, largest pull {:+.1} for {}; {:.1} us per point, of which drawing {:.1}; uncertain {uncertain}",
        args[2].rsplit('/').next().unwrap(),
        chi2 / compared as f64,
        worst.0,
        sampler.names[worst.1],
        1e6 * seconds / total as f64,
        1e6 * drawing.as_secs_f64() / total as f64,
    );
}
