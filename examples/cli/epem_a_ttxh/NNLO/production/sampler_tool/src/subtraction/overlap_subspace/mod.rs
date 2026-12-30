//! Direct solver for the start points, compiled from the source of GammaLoop.
#[path = "../../../../../../../../../crates/gammalooprs/src/subtraction/overlap_minimax.rs"]
pub(crate) mod minimax;

/// Layout of the conic problem, only needed to compile the solver module.
pub(crate) struct ThresholdSocp {
    pub(crate) q: Vec<f64>,
    pub(crate) a: Vec<Vec<f64>>,
    pub(crate) b: Vec<f64>,
    pub(crate) cones: Vec<clarabel::solver::SupportedConeT<f64>>,
}
