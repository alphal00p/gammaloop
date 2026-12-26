//! The packed run: units of many graphs, computed in few engine processes, each leaving one file.
//!
//! - [`source`]: what a unit reads: its frames of the class files, pinned by one index;
//! - [`session`]: the engine processes of a unit, one sealed run per graph, restart, limits, guards;
//! - [`container`]: the pack, the one file a unit leaves;
//! - [`unit`]: the unit from its plan to its pack, over a [`unit::Route`] that holds the physics;
//! - [`account`]: the classes of a run against the seal of its graphs ([`seal`]);
//! - [`mod@cut`]: named graphs of a sealed root as a root of its own;
//! - [`gate`]: the verdict on a run and the cuts that complete it, from their packs alone;
//! - [`closing`]: which classes pass in it: a value for every graph, and the independent checkers' answers;
//! - [`second_value`]: which graphs need a second value, for the look into a store and for the gate alike;
//! - [`roster`]: the sealed graphs as another program read them, against the packs;
//! - [`mod@reconcile`]: the frozen list of a cluster's archives against exactly the packs that were judged;
//! - [`flags`]: what a record says of a logarithm or an auxiliary mass left in it, and [`second`]: the second decider's
//!   verdicts on it;
//! - [`take`]: the raw attempts of a cluster in place of an engine session;
//! - [`standin`]: a stand-in engine and back-end for tests and dry runs of the run control.
//!
//! ```no_run
//! use gammaloop_renorm::packed::{container::Pack, source::Index};
//!
//! let index = Index::read(std::path::Path::new("packed_index.jsonl")).unwrap();
//! let graphs = index.graphs("B_gh_B", 0).unwrap();
//! let pack = Pack::read(std::path::Path::new("RUN/packs/B_gh_B/c0.pack.zst")).unwrap();
//! assert_eq!(graphs.len(), pack.index.graphs.len());
//! ```

pub mod account;
pub mod cli;
pub mod closing;
pub mod container;
pub mod cut;
pub mod element;
pub mod flags;
pub mod gate;
pub mod reconcile;
pub mod roster;
pub mod seal;
pub mod second;
pub mod second_value;
pub mod session;
pub mod share;
pub mod source;
pub mod standin;
pub mod supplement;
pub mod take;
pub mod unit;
