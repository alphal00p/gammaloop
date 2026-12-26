//! The validation ladder's rungs that need a tool of their own:
//!
//! * [`rung_g`]: GENERATION, every multiplet graph of a class against the component graphs of every component
//!   tuple: per tuple and per key (the multiplet graph up to its colouring), `sum_G N_col(G, t) w(G) =
//!   sum_{G_c} w(G_c)` with `w` the generator's OVERALL factor (`AutG^-1 GrassmannSign`), `N_col` the number of
//!   colourings of the internal lines whose every vertex is a component rule paired with the multiplet rule (the
//!   writer's pairing), and equal Wick signs.
//!
//! Every number this module reports is computed here, in Rust; a caller only formats it.

pub mod binding;
pub mod determinism;
pub mod graph_rules;
pub mod order1;
pub mod order_l;
pub mod provenance;
pub mod rational;
pub mod rung_g;
pub mod transverse;
