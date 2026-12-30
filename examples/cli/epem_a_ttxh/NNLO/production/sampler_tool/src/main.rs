//! Fit, pruning and test of the sampler files in `../data`, with the sampler source of GammaLoop.
//!
//! ```text
//! fit SAMPLER.json SAMPLES.bin TASKS.json OUT.json THREADS [all]
//! prune SAMPLER.json OUT.json THREADS
//! check SAMPLER.json DRAWS [all]
//! ```
// The shared sources contain more than the three commands use.
#![allow(dead_code)]

mod check;
mod fit;
mod prune;
mod replay;
mod subtraction;

/// Centre-of-mass energy in GeV.
const ENERGY: f64 = 600.0;

pub(crate) struct Random(pub(crate) u64);
impl Random {
    pub(crate) fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("fit") if args.len() >= 7 => fit::run(&args),
        Some("prune") if args.len() == 5 => prune::run(&args),
        Some("check") if args.len() >= 4 => check::run(&args),
        _ => {
            eprintln!(
                "usage: fit SAMPLER SAMPLES TASKS OUT THREADS [all] | prune SAMPLER OUT THREADS | check SAMPLER DRAWS [all]"
            );
            std::process::exit(2);
        }
    }
}
