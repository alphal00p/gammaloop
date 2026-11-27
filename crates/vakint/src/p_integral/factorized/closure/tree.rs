//! ZERO-LOOP closure records (lane sites): an R* remainder with no loop, e.g.
//! the IR hard part's term in which the overall counterterm Δ(γ) stands alone
//! (`γ/γ`: one `ct:` vertex carrying the crown legs). There is no integral and
//! no closing line; vakint still does the work the caller must not do:
//!
//! 1. the network (projector · factors · insertions) is routed, λ-scaled and
//!    truncated per factor exactly as for a closure record (step 1 of
//!    [`super::prepare`], shared), the reference mass replaced by the Taylor
//!    line's, and contracted by idenso ONCE;
//! 2. the Taylor step keeps the grades `≤ w` (and the kept `orders`); there
//!    are no denominators, so the λ-degree of a summand is the number of
//!    external momenta of its q-structure (minus the projector's own);
//! 3. the graded split gives the external structures `T_j` (placeholders,
//!    exactly as the loop case's tensor reduction hands them over) and the
//!    scalar blocks `S_j` (Laurent polynomials in ε: the insertions' poles,
//!    `D -> 4 - 2ε`; no master, no reduction).
//!
//! The value `Σ_j T_j S_j` (or, through the linear entry, `Σ_j C_j S_j`)
//! is then truncated like any closure value ([`super::evaluate_prepared`]:
//! the insertions' pole order raises the depth, the product is cut back at
//! `ε^(depth - 1)`). A zero-loop record has nothing to lower or reduce: the
//! staged entry captures it as a capture without rows whose remnant is the
//! block's Laurent series through the record's depth (one `Local` leaf,
//! [`lower_staged`]), exact there and through the record's input certificate; d) has nothing to send and e) adds it as it
//! stands (the tensor table, if any, substituted after e).
//!
//! Shape rules (refused otherwise, [`validate_shape`]): no internal line (a
//! tree propagator would need its own expansion in the soft momenta; no
//! producer emits one), a Taylor step, the closing edge named by the spec
//! absent from the record (there is no line to close), a nonzero auxiliary
//! mass. Every other closure rule (factors, indices, cycles, projector,
//! Taylor legs, masses by position) is the closure kind's own.

use std::collections::{BTreeMap, HashMap};
use std::time::Instant;

use symbolica::atom::{Atom, AtomCore, Symbol};

use super::super::{ClosureSpec, FactorizedNumerator, Result};
use super::{Prepared, graded_split, internal, placeholder, refuse};

/// The zero-loop shape rules (module documentation), checked by
/// `validate_closure` in place of the closing-line rules.
pub(super) fn validate_shape(value: &FactorizedNumerator, spec: &ClosureSpec) -> Result<()> {
    if let Some(edge) = value.edges.iter().find(|e| !e.is_external()) {
        return Err(refuse(format!(
            "a zero-loop closure record has no internal line (edge {} is one: a tree propagator is not supported)",
            edge.id
        )));
    }
    if value.edge(spec.edge).is_some() {
        return Err(refuse(format!(
            "a zero-loop closure record has no closing line, but edge {} is in the record",
            spec.edge
        )));
    }
    if spec.taylor.is_none() && spec.expansion.is_none() {
        return Err(refuse(
            "a zero-loop closure record needs a Taylor step or an expansion (taylor none without one is a pre-expanded loop sector)",
        ));
    }
    if spec.auxiliary_mass_squared.is_zero() {
        return Err(refuse("the auxiliary mass is zero"));
    }
    Ok(())
}

/// Steps 2 and 3 for a zero-loop record (module documentation): `scalar` is
/// the contracted network in vakint's notation (step 1 of
/// [`super::prepare`]). The prepared value carries `Σ_j placeholder_j · S_j ·
/// prefactor` in `tree`, the tensors `T_j · (p²)^p2_power` in `tensors`.
#[allow(clippy::too_many_arguments)]
pub(super) fn prepare(
    spec: &ClosureSpec,
    scalar: &Atom,
    lambda: Symbol,
    projector_grade: u32,
    prefactor: &Atom,
    p2: &Atom,
    d: &Atom,
    in_epsilon: &Atom,
    contract_seconds: f64,
) -> Result<Prepared> {
    let started = Instant::now();
    let taylor = spec
        .taylor
        .as_ref()
        .ok_or_else(|| internal("zero-loop record", "no Taylor step (validated)"))?;
    let mut index = HashMap::<Atom, usize>::new();
    let mut tensors = Vec::<(Atom, Atom)>::new();
    let mut tree = Atom::Zero;
    let mut blocks = 0;
    for (structure, degree, block) in graded_split(scalar, lambda, projector_grade) {
        if degree > taylor.degree || !taylor.orders.keeps(degree) {
            continue;
        }
        let block = block.replace(d.clone()).with(in_epsilon.clone()).expand();
        if block.is_zero() {
            continue;
        }
        let slot = *index.entry(structure.clone()).or_insert_with(|| {
            tensors.push((placeholder(tensors.len()), &structure * p2));
            tensors.len() - 1
        });
        tree += &tensors[slot].0 * block * prefactor;
        blocks += 1;
    }
    let tree = tree.expand();
    Ok(Prepared {
        boundary: None,
        tree: (!tree.is_zero()).then_some(tree),
        weights: vec![0; tensors.len()],
        tensors,
        blocks,
        reduced_monomials: 0,
        contract_seconds,
        split_seconds: started.elapsed().as_secs_f64(),
        tensor_seconds: 0.0,
        idenso_calls: 1,
        survivors: BTreeMap::new(),
    })
}

/// [`prepare`] for a PRE-EXPANDED zero-loop record (closure/expanded.rs):
/// `scalar` is Σ_b c_b · (contracted block b), every grade as R* wrote it.
pub(super) fn prepare_expanded(
    scalar: &Atom,
    lambda: Symbol,
    prefactor: &Atom,
    p2: &Atom,
    d: &Atom,
    in_epsilon: &Atom,
    contract_seconds: f64,
) -> Result<Prepared> {
    let started = Instant::now();
    let mut index = HashMap::<Atom, usize>::new();
    let mut tensors = Vec::<(Atom, Atom)>::new();
    let mut tree = Atom::Zero;
    let mut blocks = 0;
    for (structure, _, block) in graded_split(scalar, lambda, 0) {
        let block = block.replace(d.clone()).with(in_epsilon.clone()).expand();
        if block.is_zero() {
            continue;
        }
        let slot = *index.entry(structure.clone()).or_insert_with(|| {
            tensors.push((placeholder(tensors.len()), &structure * p2));
            tensors.len() - 1
        });
        tree += &tensors[slot].0 * block * prefactor;
        blocks += 1;
    }
    let tree = tree.expand();
    Ok(Prepared {
        boundary: None,
        tree: (!tree.is_zero()).then_some(tree),
        tensors,
        blocks,
        reduced_monomials: 0,
        contract_seconds,
        split_seconds: started.elapsed().as_secs_f64(),
        tensor_seconds: 0.0,
        idenso_calls: 1,
        survivors: BTreeMap::new(),
        zero_boundary: None,
        vanished: false,
    })
}

/// What a zero-loop record's capture states (the remnant leaf's detail).
pub const ZERO_LOOP_REMNANT: &str = "zero-loop record: the rational block Σ_j T_j·S_j·prefactor \
     (linear entry: Σ_j C_j·S_j·prefactor), no integral and nothing to reduce; its Laurent series \
     in ε through the record's depth ε^(depth-1) (the immediate truncation), exact there and \
     through the record's input certificate";

/// The staged entry for a zero-loop record (module documentation): a
/// capture WITHOUT rows whose remnant is `block` (`Σ_j T_j S_j · prefactor`,
/// the tensors as table placeholders, or with the linear entry `Σ_j C_j S_j
/// · prefactor`), one `Local` leaf (the loop-free kind: finalised as it
/// stands, no master), as its Laurent series through `ε^order` (`order` = the
/// record's depth − 1, where the immediate entry truncates; the block may be
/// rational in ε), exact there and through the record's input certificate
/// (the block has no integral: its value is exact where its coefficient is).
pub(super) fn lower_staged(
    vakint: &crate::Vakint,
    local: &crate::VakintSettings,
    block: Atom,
    options: &crate::p_integral::stages::LowerOptions,
    epsilon: Symbol,
    order: i64,
) -> std::result::Result<
    (
        crate::p_integral::stages::LoweredCapture,
        crate::p_integral::stages::LowerStats,
    ),
    crate::p_integral::stages::StageError,
> {
    use crate::p_integral::stages::{
        InputPath, Outcome, RemnantReason, StagedRun, check_unstated_inputs,
    };
    check_unstated_inputs(options, epsilon, [(0usize, &block, false)])?;
    let mut run = StagedRun::start(vakint, local, options, 1)?;
    run.builder.expect(0, 1);
    if let Err(error) = run.builder.record(
        InputPath::unit(0),
        Outcome::Remnant(RemnantReason::Local),
        None,
        ZERO_LOOP_REMNANT.to_owned(),
    ) {
        return Err(run.builder.take_refusal(error));
    }
    // a Laurent series through ε^order (the block may be rational in ε: a
    // prefactor 1/(D − 1), a C_j 1/(4 − 2ε)); exact there, and up to the
    // input certificate (`add_remnant` takes its minimum)
    let expanded = block.expand();
    let series = match super::laurent_truncation(&expanded, epsilon, order) {
        Some(polynomial) => polynomial,
        None => block
            .series(
                epsilon,
                Atom::Zero.as_view(),
                symbolica::domains::rational::Rational::from(order),
            )
            .map_err(|error| {
                crate::p_integral::stages::StageError::Invalid(format!(
                    "the zero-loop block's ε series through order {order}: {error}"
                ))
            })?
            .to_atom()
            .expand(),
    };
    run.builder
        .add_remnant(series, order, RemnantReason::Local, 0, 0);
    run.finish(None)
}
