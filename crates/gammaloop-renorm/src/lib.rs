//! Renormalisation of a model at order `l` on GammaLoop's own UV forest.
//!
//! The forest (`gammalooprs::uv::evaluation::evaluate_forest`) returns, for
//! one graph, the keys `(r, k)` of its counterterm (the coefficient of
//! `eta^r eps^-k`) with GammaLoop's per-loop normalisation. This crate holds
//! what is built on top of those keys, class by class:
//!
//! - [`classsum`]: the keys of every graph turned into `K_f T Rbar_eta G` of
//!   its Minkowski amplitude by its own loop count (the engine's record contract),
//!   the class sums per component tuple and loop count, the readouts of the
//!   diagonal (`pole(j)`, `finite()`), the physical projection `P`, the
//!   hatted part of a child (C12 (ii)) and the per-class checks (step (2)
//!   `P c1[0, k] = 0`, no Dirac word, no tag on an ordinary class);
//! - [`twopoint`]: the keys of two-point graphs written on `W = V_4 + V_h`
//!   with named structures, free of dummy labels (comparisons as values,
//!   checks against literature values).
//!
//! # Examples
//!
//! ```
//! use gammaloop_renorm::classsum::{ClassSum, Keys};
//! use symbolica::atom::Atom;
//!
//! let bb = ["B".to_owned(), "B".to_owned()];
//! let mut sum = ClassSum::new("B B");
//! // the forest keys 3 of a two-loop graph and of a one-loop graph with an
//! // order-1 vertex, GammaLoop's default per-loop ratio m/c = -1: their
//! // K Rbar G are -3 and 3
//! let keys = Keys::from([((0, 1), Atom::num(3))]);
//! sum.add_forest_keys(&bb, 2, &keys, &Atom::num(-1)).unwrap();
//! sum.add_forest_keys(&bb, 1, &keys, &Atom::num(-1)).unwrap();
//! assert!(sum.component(&bb).unwrap().is_empty());
//! assert_eq!(sum.component_by_loops(&bb).unwrap()[&2][&(0, 1)], Atom::num(-3));
//! ```

pub mod classsum;
pub mod twopoint;

pub mod backend;
pub mod chunkfile;
pub mod cli;
pub mod config;
pub mod driver;
pub mod fsutil;
pub mod manifest;
pub mod merge;
pub mod numa;
pub mod packed;
pub mod phase;
pub mod predict;
pub mod report;
pub mod run;
pub mod status;
pub mod store;
pub mod synthetic;
pub mod worker;
