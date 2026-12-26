//! Algebraic renormalisation with a non-anticommuting `gamma5` (BMHV).
//!
//! The crate is the Rust home of the order-`l` machinery of the BMHV /
//! Slavnov-Taylor recipe: from a model specification to the operator bases, the
//! action of the linearised Slavnov-Taylor operator, the matching of loop data
//! and the finite symmetry-restoring counterterms. It builds on
//! Symbolica, Spenso, Idenso and FeynKit's model, graph and generator crates;
//! the values of the graphs come from GammaLoop's forest.
//!
//! # Reference implementation
//!
//! The algebraic modules are ported from the Python package `hepkit_renorm` and compared with it on exported fixtures
//! (`tests/fixtures`, harness in `tests/harness.rs`). Comparisons are of values: canonical expressions or
//! exact fingerprints on explicit samples, never printed text, because dummy-label numbering depends on the
//! Symbolica build.
//!
//! # Conventions
//!
//! Those of the Python package and of the report: metric
//! `diag(+, -, -, -, ...)`, `d = 4 - 2 eps`, components `0..3` barred and the
//! rest hatted, `eps^{0123} = +1`, `gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3`,
//! left derivatives, Feynman rule `i V`. Idenso's Levi-Civita tensor is `-i`
//! times this one; the conversion belongs to the boundary to Idenso.
//!
//! # The main modules
//!
//! - [`exact`]: prime fields, exact linear algebra, rational reconstruction;
//! - [`exact_int`]: the named refusal of a conversion that would change an exact integer (exponents, orders,
//!   Laurent indices, counts);
//! - [`groups`]: the gauge group, the one home of every group-theory
//!   evaluation (explicit SU(N) x U(1) tables over `GF(p)`, invariants,
//!   anomaly traces);
//! - [`fields`]: the field registry (statistics, quantum numbers, slots,
//!   conjugation of every field and BRST source);
//! - [`spec`]: the model specification and the derived [`spec::Model`];
//! - [`functional`]: local functionals of fields and sources with Grassmann
//!   order (the coefficient vocabulary with full, barred and hatted objects kept
//!   apart), functional derivatives, graded derivations, vertex functions;
//! - [`fingerprint`]: the exact plane-wave evaluator over `GF(p)` in
//!   `D = 4, 6, 8, 10` (the fingerprints that decide every equality, rank and
//!   solve);
//! - [`params`]: the parameter gradings, parametric fingerprints and the graded
//!   reconstruction of exact coefficients;
//! - [`action`]: the regularised classical action (BMHV with sterile partners);
//! - [`brst`]: the BRST operator, gauge fixing and sources as `s` of a gauge
//!   fermion, the Slavnov-Taylor operator, `b_d`, `S_q` and the breaking
//!   `Delta_1` in its stored (hatted) form;
//! - [`quadratic`]: the quadratic Slavnov-Taylor pieces `[S_q(C)]^(l)` of the
//!   true counterterms;
//! - [`rules`]: vertex rules, propagators and the split of every vertex rule
//!   into (group term) x (Lorentz-Dirac term);
//! - [`classes`]: classes of external legs, exact structure counts by Weyl
//!   characters (four-dimensional and split), their order dependence;
//! - [`flavour`]: the symbolic flavour layer (letters, words, structures) and
//!   the independent flavour structures at loop order `l`;
//! - [`bases`]: the four-dimensional operator bases (`Q`, `N`, ...) generated
//!   from the field content and reduced exactly, confirmed on two primes;
//! - [`baction`]: the `b` table on the bases, its rank, kernel and rational
//!   form, and the null directions of a fit;
//! - [`store`]: the order store (entries by role and Laurent key, the
//!   all-order basis records, the remainder classes), its JSON and its header
//!   with the key window of every entry;
//! - [`writer`]: the renormalised model and the insertion model in FeynKit
//!   model format version 2 (evanescent entries hatted, inserted couplings
//!   `i (16 pi^2)^-l v`, the header of the insertion model);
//! - [`readout`]: Laurent data of classes on fingerprint samples, the
//!   readouts of the order-`l` recipe and the transcendental constants an
//!   order admits;
//! - [`constants`]: the ONE table of the declared exact constants (`zeta3`
//!   from three loops) and the three admission rules (raw engine keys by
//!   validated loops, class keys by order, store keys by role);
//! - [`matching`]: the order-1 fits of summed class data onto the bases (the
//!   singular counterterm, its constants, beta functions and anomalous
//!   dimensions; the breaking and its anomaly analysis);
//! - [`st_solve`]: the normalisation conditions (N1)-(N4) and the
//!   Slavnov-Taylor solve for the restoring counterterm, its existence
//!   conditions and the flag of a relaxed normalisation;
//! - [`laurent_data`]: the class data of a loop back-end, read by the fits
//!   only through the readouts;
//! - [`forest_keys`]: per-graph records of GammaLoop's UV forest translated
//!   into this vocabulary and summed per class on the port's samples (a
//!   [`laurent_data::LaurentSource`]).

pub mod action;
pub mod antighost;
pub mod baction;
pub mod bases;
pub mod brst;
pub mod build_identity;
pub mod campaign;
pub mod campaign_join;
pub mod certificate;
pub mod checks;
pub mod class_proofs;
pub mod class_verdict;
pub mod classes;
pub mod cli_args;
pub mod cli_io;
pub mod constants;
pub mod closed_list;
pub mod d18_result;
pub mod dirac_basis;
pub mod direct;
pub mod direct_admission;
pub mod direct_closing;
pub mod direct_completion;
pub mod direct_qual;
pub mod direct_sources;
pub mod direct_verdict;
pub mod empty_groups;
pub mod engine_sets;
pub mod exact;
pub mod exact_int;
pub mod fields;
pub mod fingerprint;
pub mod fit_cost;
pub mod flavour;
pub mod flavour_words;
pub mod flavour_checks;
pub mod flavour_split;
pub mod forest_keys;
pub mod functional;
pub mod generation_equivalence;
pub mod group_graphs;
pub mod group_plan;
pub mod groups;
pub mod index_model;
pub mod label_probe;
pub mod laurent_data;
pub mod matching;
pub mod member_check;
pub mod m13_ng;
pub mod model_admission;
pub mod model_equivalence;
pub mod model_values;
pub mod multiplet_check;
pub mod mu_ladder;
pub mod ng_compare;
pub mod ng_rules;
pub mod networks;
pub mod native_enumeration;
pub mod ng_envelope;
pub mod ng_cert;
pub mod ng_result;
pub mod one_loop_route;
pub mod one_point;
pub mod order_loop;
pub mod orders;
pub mod params;
pub mod pre_use_route;
pub mod projectors;
pub mod quadratic;
pub mod readout;
pub mod record_admission;
pub mod records_read;
pub mod remainders;
pub mod reverse_map;
pub mod rigid_su2;
pub mod rules;
pub mod rules_min;
pub mod run_class_verdict;
pub mod same_dot;
pub mod second_contraction;
pub mod spec;
pub mod st_solve;
pub mod store;
pub mod summed_labels;
pub mod target_solve;
pub mod tree_side;
pub mod whole_record;
pub mod writer;
