//! The ONE-LOOP MASSIVE TADPOLE of the closure kind (lane sites; GammaLoop's
//! former designed refusal `one_loop_tree_cut`): a one-loop record whose only
//! internal line is the closing line. After the Taylor step every pattern is
//! that line at a raised power; cutting it leaves an EMPTY graph, so it is the
//! loop-free closure (the one-loop case of [`super::lower_loop_free_marked`]'s
//! family) with no remaining line: closure input topology `1`, routing
//! `k(1) -> ±p(1)`, closed by the ordinary massive closure
//! `∫ d^Dq N(q²)/(q² − M²)^n` after vakint's tensor reduction of the
//! numerator. The direct vacuum entry keeps such a graph as a single-scale
//! family ([`vacuum_backend`] is unchanged); only the closure kind reads it
//! as a closure.

use symbolica::atom::Atom;

use super::super::Result;
use super::{VacuumBackend, VacuumLine, vacuum_backend};
use crate::p_integral::factorized::vacuum::VacuumCut;
use crate::symbols::S;

/// The closure kind's back end of the vacuum lines: [`vacuum_backend`], except
/// that one massive line in one loop is the closure with an empty cut graph
/// (module documentation) instead of a family.
pub(super) fn closure_backend(lines: &[VacuumLine], loops: usize) -> Result<VacuumBackend> {
    if let ([line], 1) = (lines, loops)
        && !line.mass_squared.is_zero()
        && let Some(&sign) = line.momentum.first()
        && sign.abs() == 1
    {
        return Ok(VacuumBackend::Closure(VacuumCut {
            line: line.clone(),
            routing: vec![(S.k.call(1), Atom::num(sign) * S.p.call(1))],
            topology: Atom::num(1),
        }));
    }
    vacuum_backend(lines, loops)
}
