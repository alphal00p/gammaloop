//! Observable-sectored threshold subtraction for Local Unitarity (LU).
//!
//! The LU representation of one cross-free-family (CFF) term of a forward-scattering graph sums
//! the residues of its Cutkosky cuts `i in Z_n`, each weighted by a binary IR-safe observable
//! `O_i(t_i^* k) in {0, 1}` evaluated at that cut's root. This module provides the
//! observable-independent structure of the threshold subtraction built on top of that sum:
//!
//! 1. *Sectoring* (Eq. (2)): `1 = sum_{I subset Z_n} O_I(k)` with
//!    `O_I = prod_{i in I} O_i prod_{j not in I} (1 - O_j)`. For binary observables exactly one
//!    sector is active at each point; [`CutMask::from_flags`] builds it from the observable
//!    values. By IR safety every pinched IR singularity of sector `I`, where the cuts `J` are
//!    simultaneously on shell, satisfies `J subset I`.
//! 2. *IR connectivity* (Section 2.2): two cuts are IR-connected when every connected
//!    sub-process left between them, once both cuts' edges are deleted, is `1 -> N`, or every one
//!    is `N -> 1` ([`CutFamily::ir_connectivity`], [`SubProcess::connect`]). The active cuts
//!    split into maximal IR blocks `I_a` within which all pinch cancellations happen (Eq. (4)).
//! 3. *Reduced graphs* (Section 2.3): `G_J` deletes the edges of every cut in `J` and `G^o_J`
//!    removes the bridges of `G_J` ([`CutFamily::reduced_graph`]). Non-pinched thresholds crossing
//!    `G^o_J` are subtracted in its loop momenta, which [`ReducedGraph::subspace_data`] embeds in
//!    a parent loop-momentum basis.
//! 4. *Multi-channeling and sector plans* (Eqs. (5)-(9)): for an active cut `i`, the partners
//!    `J_i` are the inactive cuts IR-connected to it. Eq. (5) splits unity into `MC_{i,0}` and
//!    `MC_{i,1}` ([`ChannelWeights`]). A [`CutFamilySectorPlan`] enumerates, for every block, the
//!    kept masks `I_{a,sigma}` with non-vanishing multi-channel product, their maximal IR
//!    fragments `K_b`, and the thresholds `T_{a,sigma,b}` of Eq. (8) that remain to be subtracted
//!    in `G^o_{K_b}` ([`SubtractionComponent`]). [`SectorPlanner`] caches these plans by sector.
//!
//! # Runtime contract
//!
//! The planner is purely combinatorial and the Eq. (5) evaluator takes E-surface values, so the
//! runtime decides where they are evaluated. Every `eta` passed to
//! [`CutFamilySectorPlan::channel_weights`] must be taken at the current residue or counterterm
//! point of the cut being evaluated; in particular an inactive partner's `eta_j` is never taken
//! at `j`'s own root. Inside the sector the denominators of Eq. (5) are positive because the
//! threshold of `i` cannot meet those of `J_i` there; a vanishing denominator is reported as an
//! error instead of producing a non-finite weight.
//!
//! # Cross-section runtime
//!
//! The runtime setting `subtraction.observable_sectors` applies the construction to generated LU
//! cross sections; without it the threshold-counterterm pipeline is unchanged. The binary
//! observable `O_i` of a cut is the selector decision of its event. Each CFF orientation term
//! carries the family of the selected cuts compatible with its energy flow, so orientations are
//! grouped by family and every residue and counterterm is evaluated once per family with its
//! orientations. At warm-up every sector of every family is planned, and each counterterm a plan
//! requires is checked to exist (thresholds that are cuts must be generated with
//! `skip_thresholds_that_are_cuts = false`) and to act on the loops of `G^o_{K_b}`; merged or
//! raised LU cuts and iterated counterterms are rejected with an
//! [`ObservableSectorSetupError`].
//!
//! The Eq. (5) products of the kept masks containing a cut sum to `MC_{i,1}`, which is one on
//! its residue, so residues keep their weight. The counterterm of threshold `l` of the residue
//! of `k` is weighted by the sum of the products of the kept masks whose fragment of `k` still
//! subtracts `l`, evaluated at the counterterm's projected point. Its sector is that of the
//! sample by default, or that of the projected point with `counterterm_sector = "counterterm"`,
//! which is constant along the radial map, so that the local counterterm and its integrated
//! counterpart cancel exactly in the integral.
//!
//! A plan can also describe its static part as DOT `threshold_counterterms` variants:
//! [`CutFamily::try_from_crossed_edges`] reads a family from the crossed-edge lists that
//! metadata uses to name cuts, [`ReducedGraph::threshold_counterterm_variant`] emits the
//! `subspace` and `parent_lmb` of `G^o_{K_b}`, and the variants of every cut in `K_b` share one
//! `group_id`. Generated graphs supply their cuts through [`CutFamily::from_cross_section_cuts`].
//! The sector selection and the Eq. (5) factors depend on the observable at every cut's root,
//! so no static `multiplier` or `function_map` can express them.
//!
//! # Open theoretical gates
//!
//! The construction follows the reference note and deliberately stops at two open questions.
//!
//! - **Imaginary parts.** The note does not yet account for imaginary parts of the subtracted
//!   thresholds. [`ChannelWeights`] are real, and the runtime multiplies the local and the
//!   integrated (imaginary) piece of a counterterm by the same weight; that the imaginary part
//!   is correct this way requires a separate argument.
//! - **Raised poles.** For a pole of order `r >= 2` the counterterm needs the derivatives of the
//!   whole residue, including the factors `MC_{k,sigma_k}` (through hyperdual numbers in the
//!   runtime), and the sector `I` must stay constant along the counterterm's radial map. Neither
//!   is established here; the evaluator supplies only the values needed by simple poles, and the
//!   runtime rejects raised LU cuts and thresholds.
//!
//! # Example
//!
//! The NLO double triangle of `e+ e- -> gamma* -> q qbar` has the cross-free family of cuts
//! `0` (`q qbar`, left), `1` (`q qbar g`) and `2` (`q qbar`, right) for the CFF term in which the
//! quark emits the gluon (edge 6).
//!
//! ```
//! use gammalooprs::graph::Graph;
//! use gammalooprs::initialisation::test_initialise;
//! use gammalooprs::subtraction::observable_sector::{CutFamily, CutMask, FamilyCutId};
//! use gammalooprs::utils::load_generic_model;
//! use linnet::half_edge::involution::{EdgeIndex, Hedge};
//!
//! test_initialise()?;
//! let graph = Graph::import_dot(
//!     r#"digraph double_triangle {
//!         projector = "spenso::g(spenso::mink(4,gammalooprs::hedge(0)),spenso::mink(4,gammalooprs::hedge(1)))"
//!         ext [style=invis]
//!         ext -> photon_left:0 [id=0 particle=a]
//!         photon_right:1 -> ext [id=1 particle=a]
//!         photon_left:2 -> gluon_upper:3 [id=2 particle=d]
//!         gluon_upper:4 -> photon_right:5 [id=3 particle=d]
//!         photon_right:6 -> gluon_lower:7 [id=4 particle=d]
//!         gluon_lower:8 -> photon_left:9 [id=5 particle=d lmb_id=1]
//!         gluon_lower:10 -> gluon_upper:11 [id=6 particle=g lmb_id=0]
//!     }"#,
//!     &load_generic_model("sm"),
//! )?
//! .remove(0);
//! // Name each cut by the edges it crosses; the incoming photon leg, hedge 0, marks the
//! // initial-state vertex.
//! let crossed = [&[2, 5][..], &[3, 5, 6], &[3, 4]]
//!     .map(|edges| edges.iter().copied().map(EdgeIndex::from).collect::<Vec<_>>());
//! let family =
//!     CutFamily::try_from_crossed_edges(&graph.underlying, graph.node_id(Hedge(0)), crossed)?;
//! let cuts = |positions: &[usize]| positions.iter().copied().map(FamilyCutId).collect::<CutMask>();
//!
//! // q -> q g and g qbar -> qbar connect cut 1 to both two-particle cuts; the 2 -> 2 process
//! // between those does not connect them.
//! let connectivity = family.ir_connectivity(&graph.underlying);
//! assert_eq!(connectivity.neighbours(FamilyCutId(1)), cuts(&[0, 2]));
//! assert!(!family.are_ir_connected(&graph.underlying, FamilyCutId(0), FamilyCutId(2)));
//!
//! // In the sector I = {0, 1}, dropping cut 1 through MC_{1,0} leaves the residue of cut 0 with
//! // the threshold of cut 2, subtracted in the gluon loop of G^o_{0}.
//! let plan = connectivity.sector_plan(cuts(&[0, 1]));
//! let dropped = &plan.blocks()[0].kept_masks[0];
//! assert_eq!(dropped.kept, cuts(&[0]));
//! assert_eq!(dropped.components[0].remaining_thresholds, cuts(&[2]));
//! let reduced = family.reduced_graph(&graph.underlying, cuts(&[0]));
//! assert_eq!(reduced.loop_count(), 1);
//! assert!(family.crosses(FamilyCutId(2), &reduced));
//! # Ok::<(), color_eyre::Report>(())
//! ```
//!
//! The fixture tests of this module reproduce Figures (a), (b) and 5 of the note: the sectors of
//! the double triangle for a thrust-axis observable, and the IR blocks, partner sets and reduced
//! graphs of a nine-cut higher-order forward graph.

mod cut_family;
mod cut_mask;
mod graph_bridge;
mod multichannel;
mod runtime;
mod sector_plan;
#[cfg(test)]
mod tests;

pub use cut_family::{CutFamily, CutFamilyError, CutSides, ReducedGraph, SubProcess};
pub use cut_mask::{CutMask, FamilyCutId};
pub(crate) use graph_bridge::observable_sector_reduced_variants;
pub use multichannel::{
    ChannelBranch, ChannelWeightError, ChannelWeights, MultiChannelError, SectorChannelWeights,
};
pub use runtime::ObservableSectorSetupError;
pub(crate) use runtime::{
    CutGroupThresholds, EsurfaceValues, ObservableSectorGraph, ObservableSectorRuntime,
    ProjectedSectorWeights, ResidueSector, SampleSectorWeights,
};
pub use sector_plan::{
    CutFamilySectorPlan, IrBlockPlan, IrConnectivity, IrConnectivityError, KeptMaskPlan,
    SectorPlanner, SubtractionComponent,
};
