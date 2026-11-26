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
//! `ε^(depth - 1)`). A zero-loop record has nothing to lower: the staged
//! entry refuses it (it is evaluated immediately).
//!
//! Shape rules (refused otherwise, [`validate_shape`]): no internal line (a
//! tree propagator would need its own expansion in the soft momenta; no
//! producer emits one), a Taylor step, the closing edge named by the spec
//! absent from the record (there is no line to close), a nonzero auxiliary
//! mass. Every other closure rule (factors, indices, cycles, projector,
//! Taylor legs, masses by position) is the closure kind's own.

use std::collections::HashMap;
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
    if spec.taylor.is_none() {
        return Err(refuse(
            "a zero-loop closure record needs a Taylor step (taylor none is a pre-expanded loop sector)",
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
        tensors,
        blocks,
        reduced_monomials: 0,
        contract_seconds,
        split_seconds: started.elapsed().as_secs_f64(),
        tensor_seconds: 0.0,
    })
}
