//! Independence and reproducibility of the samples of the fingerprint engine
//! (the seeding of the sample streams was once not a hash, so the samples of different salts and seeds were the same samples).
//!
//! * No sample of salt 1 equals a sample of salt 0, and none of seed 1 a sample of seed 0, on the classes and ten more
//!   (whole samples and the momentum of every leg separately); also the flavour matrices and the random parameter
//!   values of two seeds differ.
//! * The samples and a fingerprint matrix are the same in a second process,
//!   with 1 and with 16 rayon threads (a digest computed by a child process of
//!   this test binary), and equal to the pinned digest of this version of the
//!   streams.

mod engine_support;

use std::{collections::BTreeSet, process::Command};

use engine_support::store_functional;
use feynkit_renorm::{
    exact::PrimeField,
    fingerprint::{Fingerprinter, MatrixRequest, Samples, SamplesPerClass},
    functional::LocalFunctional,
    spec::Model,
};

/// The two cases (with their sample counts), then ten more classes: bosons, fermions, ghosts,
/// antighosts, sources, four legs, and one class of the three-family model (flavour products,
/// per-sample flavour matrices).
const CLASSES: &[(&str, &[&str], usize)] = &[
    ("sm_one_family", &["H", "Hdag"], 4),
    ("sm_one_family", &["H", "Hdag"], 8),
    ("sm_one_family", &["Qbar", "Q", "G"], 8),
    ("sm_one_family", &["G", "G", "G"], 16),
    ("sm_one_family", &["B", "B"], 8),
    ("sm_one_family", &["W", "W", "W", "W"], 8),
    ("sm_one_family", &["Ebar", "E", "B"], 8),
    ("sm_one_family", &["agh_G", "gh_G", "G"], 8),
    ("sm_one_family", &["src_gh_G", "gh_G", "gh_G"], 8),
    ("sm_one_family", &["Lbar", "L", "W"], 8),
    ("sm_one_family", &["H", "Hdag", "H", "Hdag"], 8),
    ("sm_one_family", &["gh_B"], 8),
    ("sm_one_family", &["src_Q", "gh_G", "Q"], 8),
    ("sm", &["Ubar", "Q", "H"], 8),
];

/// Every number of sample `j`: the momenta of all legs, then all polarisations.
fn rows(s: &Samples) -> Vec<Vec<u64>> {
    (0..s.n())
        .map(|j| {
            let mut r = Vec::new();
            for m in s.momenta().values() {
                let d = m.shape()[1];
                r.extend(&m.data()[j * d..(j + 1) * d]);
            }
            for pol in s.polarisations() {
                let per: usize = pol.shape()[1..].iter().product();
                r.extend(&pol.data()[j * per..(j + 1) * per]);
            }
            r
        })
        .collect()
}

/// The momenta of every leg of every sample (one vector each).
fn momenta(s: &Samples) -> Vec<Vec<u64>> {
    let mut out = Vec::new();
    for m in s.momenta().values() {
        let d = m.shape()[1];
        for j in 0..s.n() {
            out.push(m.data()[j * d..(j + 1) * d].to_vec());
        }
    }
    out
}

fn shared(a: &[Vec<u64>], b: &[Vec<u64>]) -> usize {
    let a: BTreeSet<&Vec<u64>> = a.iter().collect();
    b.iter().filter(|r| a.contains(r)).count()
}

#[test]
fn different_salts_and_seeds_give_different_samples() {
    let mut report = Vec::new();
    let mut bad = 0;
    for model_name in ["sm_one_family", "sm"] {
        let model = Model::builtin(model_name).unwrap();
        for d in [4, 6] {
            let fp = Fingerprinter::new(&model, PrimeField::standard(), d).unwrap();
            let fp1 = fp.with_seed(1).unwrap();
            for (_, class, n) in CLASSES.iter().filter(|(m, _, _)| *m == model_name) {
                let s00 = fp.samples(class, *n, 0).unwrap();
                let s01 = fp.samples(class, *n, 1).unwrap();
                let s10 = fp1.samples(class, *n, 0).unwrap();
                let (r00, r01, r10) = (rows(&s00), rows(&s01), rows(&s10));
                // no repeat within one set either (n distinct samples)
                let distinct = r00.iter().collect::<BTreeSet<_>>().len();
                let counts = [
                    shared(&r00, &r01),
                    shared(&r00, &r10),
                    shared(&r01, &r10),
                    shared(&momenta(&s00), &momenta(&s01)),
                    shared(&momenta(&s00), &momenta(&s10)),
                ];
                // single-leg classes have only the zero momentum (conservation): skip that part
                let counts = if class.len() == 1 {
                    &counts[..3]
                } else {
                    &counts[..]
                };
                if distinct != *n || counts.iter().any(|&c| c != 0) {
                    bad += 1;
                }
                report.push(format!(
                    "{model_name} D={d} {class:?} n={n}: distinct {distinct}, shared (salt, seed, salt/seed, momenta salt, momenta seed) {counts:?}"
                ));
                // per-sample flavour matrices differ between salts and seeds
                for (key, m0) in s00.parameters() {
                    assert_ne!(m0, &s01.parameters()[key], "{class:?} {key:?} salt");
                    assert_ne!(m0, &s10.parameters()[key], "{class:?} {key:?} seed");
                }
            }
            // the random parameter values of two seeds differ (every one of them)
            for (key, v) in fp.scalar_values() {
                if key.name() == "d" {
                    continue;
                }
                assert_ne!(Some(v), fp1.scalar_values().get(key), "{key:?}");
            }
        }
    }
    eprintln!("{}", report.join("\n"));
    assert_eq!(bad, 0, "repeated samples:\n{}", report.join("\n"));
}

/// FNV-1a over 64-bit words (the digest of the reproducibility checks).
fn fold(h: &mut u64, words: impl IntoIterator<Item = u64>) {
    for w in words {
        for b in w.to_le_bytes() {
            *h ^= u64::from(b);
            *h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
}

/// The digest of the samples of every class above (`D = 4, 6`, salts 0 and 1,
/// seeds 0 and 1, the parameter values) and of a fingerprint matrix of twelve
/// pieces of the stored `S_0` (columns evaluated in parallel by rayon).
fn digest() -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for model_name in ["sm_one_family", "sm"] {
        let model = Model::builtin(model_name).unwrap();
        for d in [4, 6] {
            for seed in [0, 1] {
                let fp = Fingerprinter::new(&model, PrimeField::standard(), d)
                    .unwrap()
                    .with_seed(seed)
                    .unwrap();
                let mut scalars: Vec<(String, u64)> = fp
                    .scalar_values()
                    .iter()
                    .map(|(k, v)| (k.name(), *v))
                    .collect();
                scalars.sort();
                fold(&mut h, scalars.iter().map(|(_, v)| *v));
                for (_, class, n) in CLASSES.iter().filter(|(m, _, _)| *m == model_name) {
                    for salt in [0, 1] {
                        let s = fp.samples(class, *n, salt).unwrap();
                        for r in rows(&s) {
                            fold(&mut h, r);
                        }
                        // by name: the order of the keys (symbols) depends on their creation order
                        let mut matrices: Vec<(String, &[u64])> = s
                            .parameters()
                            .iter()
                            .map(|(k, m)| (k.name(), m.data()))
                            .collect();
                        matrices.sort();
                        for (_, data) in matrices {
                            fold(&mut h, data.iter().copied());
                        }
                    }
                }
            }
        }
    }
    let model = Model::builtin("sm_one_family").unwrap();
    let s0 = store_functional("sm_one_family_store", &model, "S0", 0);
    let parts: Vec<LocalFunctional> = s0.by_class().unwrap().into_values().take(12).collect();
    let fp = Fingerprinter::new(&model, PrimeField::standard(), 6).unwrap();
    let request = MatrixRequest {
        samples_per_class: SamplesPerClass::Fixed(3),
        salt: 5,
        ..Default::default()
    };
    let m = fp.matrix(&parts, &request).unwrap();
    for r in m.to_rows() {
        fold(&mut h, r);
    }
    h
}

/// The digest of this version of the streams (`SampleStream` seeded by the hash of `exact.rs`). It
/// changes only when the sampling changes on purpose.
const PINNED_DIGEST: u64 = 0x8dbc_3507_f193_8bed;

const CHILD_MARK: &str = "p2 sampling digest: ";

/// Run by the parent test in child processes (and on its own as a plain test):
/// prints the digest.
#[test]
fn sampling_digest_child() {
    println!("{CHILD_MARK}{:016x}", digest());
}

#[test]
fn samples_are_reproducible_across_processes_and_threads() {
    // the children first, one after the other, before this process touches Symbolica: without a
    // licence Symbolica allows one thread per user at a time, across processes
    let exe = std::env::current_exe().unwrap();
    let mut seen = Vec::new();
    for threads in ["1", "16"] {
        let out = Command::new(&exe)
            .args([
                "--exact",
                "sampling_digest_child",
                "--nocapture",
                "--test-threads",
                "1",
            ])
            .env("RAYON_NUM_THREADS", threads)
            .output()
            .unwrap();
        let text = String::from_utf8_lossy(&out.stdout);
        assert!(out.status.success(), "child with {threads} threads: {text}");
        let line = text
            .lines()
            .find_map(|l| l.split(CHILD_MARK).nth(1))
            .unwrap_or_else(|| panic!("no digest from the child with {threads} threads: {text}"));
        let hex: String = line.chars().take_while(char::is_ascii_hexdigit).collect();
        seen.push((threads, u64::from_str_radix(&hex, 16).unwrap()));
    }
    let here = digest();
    eprintln!("digest here {here:016x}, children {seen:x?}");
    for (threads, d) in &seen {
        assert_eq!(*d, here, "a second process with {threads} rayon threads");
    }
    assert_eq!(
        here, PINNED_DIGEST,
        "the pinned digest of the sample streams: {here:#018x}"
    );
}
