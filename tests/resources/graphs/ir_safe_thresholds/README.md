# IR-safe threshold fixtures

`GL297.dot` and `GL638.dot` are directive-free topology fixtures. Their focused
[cross-section tests](../../../../crates/gammalooprs/src/processes/cross_section/ir_safe_threshold_fixture_tests.rs)
own the cut selection, orientation signatures and test-specific metadata;
signatures, rather than orientation ordinals, identify the intended cases.

`GL297_socp_failures.json` preserves numerical overlap-solver failures.
`GL151_socp_separations.json` preserves a thin GL151 threshold pair, its
diagonal neighbours and the dual rays Clarabel returned for them, with exact
signed separations; its disjoint pairs need the exact infeasibility certificate.
`GL151_x1_socp_separations.json` preserves the thinner GL151 X1 pair and its nearest
controls, with the iterates `k` and rays `z` of the recorded solves and the decision
each had before refined proposals (`previous`); its first three pairs stop at
approximate optima on both scales and need a ray refined from those iterates.
`GL025_socp_triple_separation.json` preserves the GL025 E-surface triple of epem_z_bbx
NNLO fixed-gl025 point 1 and the rays `z` of its two `AlmostSolved` solves, the last solves
in UBELIX job 25006099's trace `socp-25006099-1.jsonl.gz` (sha256
`5e003397673e8be41c77835ca29419ffb21975b5ee91f8e427bb799714a31c69`). Only its `separated`
pair is disjoint, within the exact `d_certified` bracket, and the rays prove that only when
restricted to the pair. The trace omits `e_cm`; 91.19 GeV is that of the example card.
`GL105_socp_triple_separation.json` preserves the GL105 E-surface triple of epem_z_bbx NNLO in
the first `ORBIT_FAILED_SOCP` record of UBELIX job 25024886 task 4 (case 105-N), `meta.gz`
(sha256 `efef1f97fa086ab8b64f8931730d0aadcdb24b4813230165a46a8af67b9f414e`), with the physical
iterates `x` and rays `z` of its two `AlmostSolved` solves; all 16 failed rotations of that
trace share its shape. Its `separated` pairs are disjoint and `[0, 1]` overlaps. Neither the rays
nor their repairs on a pair prove anything; iterates refined on either disjoint pair alone do.

`GL102_socp_pair_separation.json` contains three disjoint pairs from the UBELIX
`results.json` records below. Each entry preserves `marked[0].thresholds[0]` with the
physical coordinates and rays of both failed solves. The second pair reverses the
surface order and the sign of the massless routing. All three need the supporting-plane
proposal after the original rays and Newton steps fail.

| Job / shard | Run / group / image | SHA-256 of the record |
|---|---|---|
| 25030230 / 175 | 18 / 190408 / 0 | `c142d438f58c493e106cae2951bbbf4d0968db39da515a4fef044108d9a4cefe` |
| 25030230 / 236 | 22 / 139626 / 0 | `5124b2605f1dce7f4c0a3468ff014034b5a02b53990b84ed91a36508db926701` |
| 25032627 / 22 | 21 / 754248 / 0 | `b1edf2545bfc6812a94dd6118680dc20e656b209b5513c79b5c5abdc3f66e367` |

`GL103_socp_thin_overlap.json` preserves the six two-energy E-surfaces of one loop momentum
in the `ORBIT_FAILED_SOCP` record of UBELIX job 25074008 task 5 (probe angle-f-001), `meta.gz`
(sha256 `ec9396dab4a2a051fd519b97f23c18b5893f8e66c17baf5014cb4763da8a9613`), with the
physical iterates `x` and rays `z` from both `AlmostSolved` attempts. Both iterates lie just
outside the last two E-surfaces. Moving toward their common massless focus gives a center
with a margin of about 4.95 × 10⁻⁷ GeV inside all six surfaces.

`GL102_socp_thin_overlap.json` preserves a second thin intersection, from UBELIX
job 25077895 task 5 (probe angle-f-003). The source is the `ORBIT_FAILED_SOCP`
record in `meta.gz` (sha256 `993c9c406007c7899cb7ff2e565141eb573a143bad1fc7e96cb315e74fbfc06f`).
Two of its four surfaces contain two massive energies. Both solver attempts
miss the common interior. The recovered center has a minimum margin of about
9.46 × 10⁻⁸ GeV.

`GL638_legacy_multipliers.toml` is the expanded-expression oracle for the compact
function-map regression. `triple_dotted_bubble.dot` exercises raised residues.
`singlet_two_gluon_tt.dot` joins two top triangles by two gluons, so its `g g` threshold is a
non-cut threshold beside the `t t~` cuts. `singlet_two_higgs_tt.dot` replaces the gluons with
Higgs bosons, so its `H H` threshold opens only above `2 m_H`. That checks that generation
stays independent of the kinematics it was run at. On the `t t~` cut `[9, 10]` of
`asymmetric_higgs_gluon_vertices_tt.dot`, one side has a Higgs vertex correction, whose
`t t~ H` threshold is not a cut. The other side has a gluon vertex correction, whose thresholds
are all cuts. This checks that cut sides close independently.
Keep these independent fixtures when changing the production examples.

See the canonical [threshold metadata guide](../../../../docs/products/gammaloop/content/threshold-subtraction.typ)
for solve groups, full parent bases, multipliers and validation boundaries.
