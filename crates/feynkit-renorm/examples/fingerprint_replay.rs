//! Replays a fingerprint workload captured from the frozen Python oracle and
//! times it: every call the oracle made to its fingerprint engine while it
//! built a model's bases and `b` table (leg class, number of samples,
//! dimension, embedding of `i`, the canonical string of the functional piece or
//! expression), evaluated by this crate's engine on its own samples of the same
//! shapes.
//!
//! ```text
//! cargo run --release --example fingerprint_replay -- <workload.json.gz> <threads> [model]
//! ```
//!
//! The capture script (scratch, not part of the crate) writes the workload; the
//! program prints one JSON line with the stage timings (reading the strings,
//! samples, evaluation with compilation, and the share of the first
//! evaluation of each piece, which includes its compilation), the number of
//! calls and a checksum of the values.

use std::{collections::HashMap, fs, io::Read, sync::Mutex, time::Instant};

use feynkit_renorm::{
    exact::PrimeField,
    fingerprint::{Fingerprinter, ISign, Samples},
    functional::{Density, LocalFunctional},
    spec::Model,
};
use rayon::prelude::*;
use symbolica::{
    atom::{Atom, AtomCore},
    parser::ParseSettings,
};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: fingerprint_replay <workload.json.gz> <threads> [model]");
        std::process::exit(2);
    }
    let threads: usize = args[2].parse().expect("a number of threads");
    let model_name = args.get(3).map_or("sm_one_family", String::as_str);
    let raw = fs::read(&args[1]).expect("the workload");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    let workload: serde_json::Value = serde_json::from_str(&text).expect("json");
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("a pool");
    let model = Model::builtin(model_name).expect("the model");
    let fields = model.fields();
    let strings: Vec<String> = workload["pieces"]
        .as_array()
        .expect("pieces")
        .iter()
        .map(|s| s.as_str().expect("a string").to_owned())
        .collect();
    let calls: Vec<(String, usize, i64, Vec<String>, usize, usize)> = workload["calls"]
        .as_array()
        .expect("calls")
        .iter()
        .map(|c| {
            (
                c[0].as_str().unwrap().to_owned(),
                c[1].as_u64().unwrap() as usize,
                c[2].as_i64().unwrap(),
                c[3].as_array()
                    .unwrap()
                    .iter()
                    .map(|x| x.as_str().unwrap().to_owned())
                    .collect(),
                c[4].as_u64().unwrap() as usize,
                c[5].as_u64().unwrap() as usize,
            )
        })
        .collect();
    let kinds: HashMap<usize, String> = calls.iter().map(|c| (c.5, c.0.clone())).collect();
    // 1. read the strings (canonical forms of this crate): not part of the oracle's workload
    let t = Instant::now();
    enum Item {
        Functional(LocalFunctional),
        Expression(Atom),
    }
    let items: Vec<Item> = pool.install(|| {
        strings
            .par_iter()
            .enumerate()
            .map(|(k, s)| {
                if kinds.get(&k).map(String::as_str) == Some("expression") {
                    let mapped = s
                        .replace("hepkit_renorm_field::", "feynkit_renorm_field::")
                        .replace("hepkit_renorm_param::", "feynkit_renorm_param::")
                        .replace("hepkit_renorm_cparam::", "feynkit_renorm_cparam::")
                        .replace("hepkit_renorm_factor::", "feynkit_renorm_factor::")
                        .replace("hepkit_renorm::", "feynkit_renorm::");
                    let _ = feynkit_renorm::functional::heads();
                    Item::Expression(
                        Atom::parse(&mapped, "replay", ParseSettings::symbolica())
                            .expect("an expression"),
                    )
                } else {
                    Item::Functional(
                        LocalFunctional::integrate(
                            Density::from_oracle(fields, s).expect("a density"),
                        )
                        .expect("closed"),
                    )
                }
            })
            .collect()
    });
    let read_s = t.elapsed().as_secs_f64();
    // 2. the fingerprinters and samples of every (dimension, i_sign, class, n)
    let t = Instant::now();
    let mut fps: HashMap<(usize, i64), Fingerprinter> = HashMap::new();
    for c in &calls {
        fps.entry((c.1, c.2)).or_insert_with(|| {
            let fp =
                Fingerprinter::new(&model, PrimeField::standard(), c.1).expect("a fingerprinter");
            if c.2 < 0 {
                fp.with_i_sign(ISign::Minus).expect("i")
            } else {
                fp
            }
        });
    }
    let mut samples: HashMap<(usize, i64, Vec<String>, usize), Samples> = HashMap::new();
    for c in &calls {
        let key = (c.1, c.2, c.3.clone(), c.4);
        samples
            .entry(key)
            .or_insert_with(|| fps[&(c.1, c.2)].samples(&c.3, c.4, 0).expect("samples"));
    }
    let samples_s = t.elapsed().as_secs_f64();
    // 3. the calls, in order (one thread) or spread over the pool
    let first = Mutex::new(vec![false; items.len()]);
    let evaluate = |c: &(String, usize, i64, Vec<String>, usize, usize)| -> (u64, usize) {
        let fp = &fps[&(c.1, c.2)];
        let s = &samples[&(c.1, c.2, c.3.clone(), c.4)];
        let values = match &items[c.5] {
            Item::Functional(f) => fp.functional(f, s).expect("values"),
            Item::Expression(e) => fp.evaluate(e, s).expect("values"),
        };
        first.lock().expect("lock")[c.5] = true;
        let p = fp.field().p();
        (
            values.iter().fold(0, |acc, v| (acc + v) % p),
            values.iter().filter(|v| **v != 0).count(),
        )
    };
    let t = Instant::now();
    let results: Vec<(u64, usize)> = pool.install(|| {
        if threads == 1 {
            calls.iter().map(evaluate).collect()
        } else {
            calls.par_iter().map(evaluate).collect()
        }
    });
    let evaluate_s = t.elapsed().as_secs_f64();
    // 4. the same calls again: every piece compiled (the cost of the contractions alone)
    let t = Instant::now();
    let again: Vec<(u64, usize)> = pool.install(|| {
        if threads == 1 {
            calls.iter().map(evaluate).collect()
        } else {
            calls.par_iter().map(evaluate).collect()
        }
    });
    let rerun_s = t.elapsed().as_secs_f64();
    assert_eq!(results, again, "the engine is deterministic");
    let p = PrimeField::standard().p();
    let checksum = results.iter().fold(0, |acc, (v, _)| (acc + v) % p);
    let nonzero: usize = results.iter().map(|(_, n)| n).sum();
    let values: usize = calls.iter().map(|c| c.4).sum();
    println!(
        "{}",
        serde_json::json!({
            "model": model_name,
            "threads": threads,
            "calls": calls.len(),
            "unique_pieces": items.len(),
            "values": values,
            "nonzero_values": nonzero,
            "checksum": checksum,
            "read_s": read_s,
            "samples_s": samples_s,
            "evaluate_s": evaluate_s,
            "evaluate_compiled_s": rerun_s,
            "compile_share_s": evaluate_s - rerun_s,
            "symbolica_canonical_text": items.first().map(|i| match i {
                Item::Functional(f) => f.density().expression().to_canonical_string().len(),
                Item::Expression(e) => e.to_canonical_string().len(),
            }),
        })
    );
}
