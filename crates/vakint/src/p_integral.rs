//! Massless propagator-type integrals ("p-integrals").
//!
//! The binding interface is `docs/p_integrals.md`. This module holds the
//! vocabulary shared by the p-integral frontend, the Forcer backend and the
//! RustRed backend: the inferred integral kind, the canonical one- to
//! four-loop family registry, the matching witness and the backend-independent
//! reduced value, together with the frontend: kind inference, validation and
//! exact normalization (`input`), the catalogue and graph matching
//! (`catalogue`) and the DOT export (`dot`). Both backends share the
//! numerator split (`parts`), the finalizer (`finalize`, `laurent`), the
//! p-master table (`masters`) and the exact tag-basis comparison (`compare`);
//! the Forcer backend and its frozen fixtures live in `forcer`.

pub(crate) mod boundary;
mod catalogue;
#[doc(hidden)]
pub mod compare;
mod dot;
pub mod factorized;
pub(crate) mod finalize;
pub(crate) mod forcer;
#[cfg(test)]
mod frontend_tests;
mod input;
pub mod route_census;
pub(crate) mod epsilon_raising;
pub(crate) mod eps_family;
pub use epsilon_raising::with_analytic_line_powers;
pub(crate) mod laurent;
pub(crate) mod massive;
pub mod master_basis;
pub mod master_catalogue;
pub(crate) mod masters;
pub(crate) mod mzv;
pub(crate) mod parts;
pub(crate) mod phases;
pub(crate) mod reciprocal;
#[cfg(test)]
mod rustred_battery_tests;
pub mod stages;

use std::sync::OnceLock;

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use crate::rustred_evaluation::RustRedMasterMode;
use crate::stage_timing::StageSpan;
use crate::symbols::S;
use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{
    EvaluationMethod, EvaluationOrder, FullPattern, Integral, ReplacementRules, VakintError,
    VakintTerm, get_integer_from_atom, get_prop_with_id, graph::Graph, topologies::Topology,
};

pub use boundary::{
    BOUNDARY_BLOCK_SCHEMA, BOUNDARY_SCHEMA, BlockExpectation, BoundaryOptions, BoundaryPattern,
    BoundaryRecord, BoundaryStats, RemainderBoundary, read_boundary_block,
    read_boundary_block_checked, read_boundary_record, write_boundary_record,
};
pub(crate) use catalogue::{PMatch, match_graph_preferring};
pub use dot::to_dot;
pub use factorized::{
    FACTORIZED_SCHEMA, FactorizedError, FactorizedNumerator, FactorizedParts,
    lower_factorized_closure_staged, lower_factorized_closure_staged_linear,
};
/// FORM run record for the benchmark harness (not part of the API).
#[cfg(feature = "experimental-rustred")]
#[doc(hidden)]
pub use forcer::benchmark as forcer_benchmark;
/// Frozen Forcer outputs for the integration tests (not part of the API).
#[doc(hidden)]
pub use forcer::fixtures as forcer_fixtures;
pub(crate) use input::{Normalized, PGraph, PLine};
pub use massive::{DirectClosureInput, LoweredClosure, MassiveClosure};
pub use master_basis::{
    P_MASTER_BASIS_SCHEMA, P_MASTER_BASIS_VERSION, P_MASTERS_DIRECTORY_VARIABLE, PMasterBasis,
    PMasterBasisRecord,
};
pub use master_catalogue::{
    P_MASTER_CATALOGUE_SCHEMA, P_MASTER_CATALOGUE_SCHEMA_V1, P_MASTER_CATALOGUE_VERSION,
    P_MASTER_NORMALISATION, PMasterCatalogue, PMasterCatalogueError,
};

pub(crate) fn invalid(detail: impl std::fmt::Display) -> VakintError {
    VakintError::InvalidIntegralFormat(format!("p-integral: {detail}"))
}

/// Upstream commit of the vendored Forcer sources (`form_src/forcer`).
pub const FORCER_UPSTREAM_COMMIT: &str = "68a30bfb2aec3672a2f674ca8666bfc970105e24";

/// The Forcer backend is offered only with a FORM executable of at least this
/// version; the vendored Forcer is validated with FORM 5.
pub const MINIMAL_FORCER_FORM_VERSION: &str = "5.0.0";

/// Loop counts covered by the canonical p-integral registry. Five loops are
/// added as data (64 families, t162-export); no code path may assume this bound.
pub const P_INTEGRAL_LOOP_COUNTS: std::ops::RangeInclusive<usize> = 1..=5;

/// Coordinates of an `loops`-loop p-integral family: its `loops·(loops+1)/2`
/// loop-loop and `loops` loop-external scalar products (1: 2, 4: 14, 5: 20).
/// RustRed reduces a family only if its build compiled this arity.
pub const fn p_family_arity(loops: usize) -> usize {
    loops * (loops + 3) / 2
}

/// The arities this binary's RustRed compiled: `RUSTRED_RUNTIME_ARITIES` at
/// build time with the feature `five-loop-p` (`rustred/runtime-arity-selection`),
/// else RustRed's default `1..=16`.
pub fn compiled_rustred_arities() -> &'static [usize] {
    rustred::compiled_runtime_arities()
}

/// Refuse, before any work, a request that reduces p-integrals of up to
/// `loops` loops when this binary's RustRed lacks an arity they need (a
/// five-loop family has 20 slots; the default build stops at 16 and would
/// refuse the first five-loop key, hours into a run). The message names the
/// build variable and the feature.
pub fn ensure_p_family_arities(loops: usize) -> Result<(), String> {
    let compiled = compiled_rustred_arities();
    let missing = (1..=loops)
        .map(p_family_arity)
        .filter(|arity| !compiled.contains(arity))
        .collect::<Vec<_>>();
    if missing.is_empty() {
        return Ok(());
    }
    Err(format!(
        "p-integrals of up to {loops} loops need RustRed arities {missing:?}, which this binary does not compile \
         (compiled: {compiled:?}); rebuild with RUSTRED_RUNTIME_ARITIES=1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,20 \
         and the feature vakint/five-loop-p (rustred/runtime-arity-selection)"
    ))
}

#[cfg(test)]
mod arity_tests {
    use super::*;

    /// Six-loop readiness (lane-six): the family arities, and the start-up
    /// check against the compiled registry (four loops fit the default build;
    /// five loops need 20, named with the variable when it is missing).
    #[test]
    fn the_start_up_arity_check_names_the_build_variable() {
        assert_eq!((1..=5).map(p_family_arity).collect::<Vec<_>>(), [2, 5, 9, 14, 20]);
        assert!(ensure_p_family_arities(4).is_ok());
        match ensure_p_family_arities(5) {
            Ok(()) => assert!(compiled_rustred_arities().contains(&20)),
            Err(error) => {
                assert!(!compiled_rustred_arities().contains(&20));
                assert!(error.contains("[20]") && error.contains("RUSTRED_RUNTIME_ARITIES") && error.contains("five-loop-p"), "{error}");
            }
        }
    }
}

/// Loop counts the Forcer backend reduces (its vendored topologies end at four
/// loops); five-loop p-integrals go to RustRed only.
pub const P_FORCER_LOOP_COUNTS: std::ops::RangeInclusive<usize> = 1..=4;

/// What a `topo(...)` integral denotes, inferred from its content alone.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum IntegralKind {
    /// No propagator momentum contains an external momentum `p(i)`.
    Vacuum,
    /// Massless and single-scale: one external momentum `p(i)` enters the
    /// graph at one vertex and leaves it at another.
    Propagator,
}

/// One canonical p-integral family: the cut of one edge orbit of an
/// (L+1)-loop cubic vacuum graph without one- or two-edge cuts.
///
/// `lines` is the canonical long form. The external momentum `p(1)` enters at
/// vertex 1 and leaves at vertex 2, line `i <= L` carries `k(i)` alone, and
/// the lines carrying `p(1)` form one path from vertex 1 to vertex 2. The
/// squares of `isps` complete the `L(L+1)/2 + L` scalar products; the family
/// denominators are the lines followed by the ISPs, in this order.
#[allow(dead_code)]
#[derive(Debug)]
pub(crate) struct PFamilyData {
    /// Head of the short form `topo(NAME(±p(i), a_1, ..., a_N))`.
    pub name: &'static str,
    pub loops: usize,
    /// Forcer's internal top-level topology, where it has one.
    pub forcer_topology: Option<&'static str>,
    pub vacuum_parent: &'static str,
    pub lines: &'static str,
    pub isps: &'static [&'static str],
}

/// The canonical one- to five-loop families (1 + 1 + 3 + 11 + 64), generated by
/// `tools/p_integral_registry/` (`registry.py` for one to four loops,
/// `five_loop.py` from RustRed's `p-families-5L.v1.json` for five: those keep
/// RustRed's line order and routing, so line `i <= L` need not carry `k(i)`
/// alone). Never renumber: RustRed family fingerprints, Forcer fixtures and
/// shipped data refer to these slots.
pub(crate) const P_FAMILIES: [PFamilyData; 80] = [
    PFamilyData {
        name: "P1L",
        loops: 1,
        forcer_topology: None,
        vacuum_parent: "2L sunset, any edge",
        lines: "topo(prop(1,edge(1,2),k(1),0,pow(1))*prop(2,edge(2,1),k(1)-p(1),0,pow(2)))",
        isps: &[],
    },
    PFamilyData {
        name: "P2L",
        loops: 2,
        forcer_topology: None,
        vacuum_parent: "3L tetrahedron K4, any edge (orbit 6)",
        lines: "topo(prop(1,edge(2,4),k(1),0,pow(1))*prop(2,edge(3,4),k(2),0,pow(2))*prop(3,edge(4,1),k(1)+k(2),0,pow(3))*prop(4,edge(3,2),k(1)+p(1),0,pow(4))*prop(5,edge(1,3),k(1)+k(2)+p(1),0,pow(5)))",
        isps: &[],
    },
    PFamilyData {
        name: "P3L_LA",
        loops: 3,
        forcer_topology: None,
        vacuum_parent: "4L prism K3xK2, a rung (orbit 3)",
        lines: "topo(prop(1,edge(3,4),k(1),0,pow(1))*prop(2,edge(2,6),k(2),0,pow(2))*prop(3,edge(5,6),k(3),0,pow(3))*prop(4,edge(6,4),k(2)+k(3),0,pow(4))*prop(5,edge(5,2),k(2)+p(1),0,pow(5))*prop(6,edge(4,1),k(1)+k(2)+k(3),0,pow(6))*prop(7,edge(3,5),k(2)+k(3)+p(1),0,pow(7))*prop(8,edge(1,3),k(1)+k(2)+k(3)+p(1),0,pow(8)))",
        isps: &["k(1)-k(2)"],
    },
    PFamilyData {
        name: "P3L_BE",
        loops: 3,
        forcer_topology: None,
        vacuum_parent: "4L prism K3xK2, a triangle edge (orbit 6)",
        lines: "topo(prop(1,edge(2,5),k(1),0,pow(1))*prop(2,edge(4,6),k(2),0,pow(2))*prop(3,edge(5,6),k(3),0,pow(3))*prop(4,edge(3,2),k(1)+p(1),0,pow(4))*prop(5,edge(5,4),k(1)-k(3),0,pow(5))*prop(6,edge(6,3),k(2)+k(3),0,pow(6))*prop(7,edge(4,1),k(1)-k(2)-k(3),0,pow(7))*prop(8,edge(1,3),k(1)-k(2)-k(3)+p(1),0,pow(8)))",
        isps: &["k(2)-p(1)"],
    },
    PFamilyData {
        name: "P3L_NO",
        loops: 3,
        forcer_topology: None,
        vacuum_parent: "4L K3,3, any edge (orbit 9)",
        lines: "topo(prop(1,edge(2,6),k(1),0,pow(1))*prop(2,edge(4,5),k(2),0,pow(2))*prop(3,edge(4,6),k(3),0,pow(3))*prop(4,edge(6,3),k(1)+k(3),0,pow(4))*prop(5,edge(5,2),k(1)+p(1),0,pow(5))*prop(6,edge(1,4),k(2)+k(3),0,pow(6))*prop(7,edge(3,5),k(1)-k(2)+p(1),0,pow(7))*prop(8,edge(3,1),k(2)+k(3)-p(1),0,pow(8)))",
        isps: &["k(1)-k(2)"],
    },
    PFamilyData {
        name: "P4L_LA4",
        loops: 4,
        forcer_topology: Some("la4"),
        vacuum_parent: "5L graph A {01,02,03,12,14,25,34,36,47,56,57,67}, edge 25 (orbit 1)",
        lines: "topo(prop(1,edge(3,4),k(1),0,pow(1))*prop(2,edge(7,8),k(2),0,pow(2))*prop(3,edge(2,6),k(3),0,pow(3))*prop(4,edge(5,6),k(4),0,pow(4))*prop(5,edge(6,8),k(3)+k(4),0,pow(5))*prop(6,edge(5,2),k(3)+p(1),0,pow(6))*prop(7,edge(8,4),k(2)+k(3)+k(4),0,pow(7))*prop(8,edge(7,5),k(3)+k(4)+p(1),0,pow(8))*prop(9,edge(4,1),k(1)+k(2)+k(3)+k(4),0,pow(9))*prop(10,edge(3,7),k(2)+k(3)+k(4)+p(1),0,pow(10))*prop(11,edge(1,3),k(1)+k(2)+k(3)+k(4)+p(1),0,pow(11)))",
        isps: &["k(1)-k(2)", "k(1)-k(3)", "k(2)-k(3)"],
    },
    PFamilyData {
        name: "P4L_J1",
        loops: 4,
        forcer_topology: Some("j1"),
        vacuum_parent: "5L graph A {01,02,03,12,14,25,34,36,47,56,57,67}, edge 01 (orbit 2)",
        lines: "topo(prop(1,edge(2,5),k(1),0,pow(1))*prop(2,edge(5,8),k(2),0,pow(2))*prop(3,edge(6,7),k(3),0,pow(3))*prop(4,edge(7,8),k(4),0,pow(4))*prop(5,edge(3,2),k(1)+p(1),0,pow(5))*prop(6,edge(5,4),k(1)-k(2),0,pow(6))*prop(7,edge(8,6),k(2)+k(4),0,pow(7))*prop(8,edge(7,4),k(3)-k(4),0,pow(8))*prop(9,edge(6,3),k(2)-k(3)+k(4),0,pow(9))*prop(10,edge(4,1),k(1)-k(2)+k(3)-k(4),0,pow(10))*prop(11,edge(1,3),k(1)-k(2)+k(3)-k(4)+p(1),0,pow(11)))",
        isps: &["k(1)-k(3)", "k(2)-p(1)", "k(3)-p(1)"],
    },
    PFamilyData {
        name: "P4L_J2",
        loops: 4,
        forcer_topology: Some("j2"),
        vacuum_parent: "5L graph A {01,02,03,12,14,25,34,36,47,56,57,67}, edge 02 (orbit 4)",
        lines: "topo(prop(1,edge(4,6),k(1),0,pow(1))*prop(2,edge(5,7),k(2),0,pow(2))*prop(3,edge(5,8),k(3),0,pow(3))*prop(4,edge(7,8),k(4),0,pow(4))*prop(5,edge(2,5),k(2)+k(3),0,pow(5))*prop(6,edge(7,4),k(2)-k(4),0,pow(6))*prop(7,edge(8,6),k(3)+k(4),0,pow(7))*prop(8,edge(6,3),k(1)+k(3)+k(4),0,pow(8))*prop(9,edge(1,4),k(1)-k(2)+k(4),0,pow(9))*prop(10,edge(3,2),k(2)+k(3)+p(1),0,pow(10))*prop(11,edge(3,1),k(1)-k(2)+k(4)-p(1),0,pow(11)))",
        isps: &["k(1)-k(2)", "k(1)-p(1)", "k(2)-p(1)"],
    },
    PFamilyData {
        name: "P4L_J4",
        loops: 4,
        forcer_topology: Some("j4"),
        vacuum_parent: "5L graph B {01,02,03,12,14,25,36,37,46,47,56,57}, edge 36 (orbit 6)",
        lines: "topo(prop(1,edge(7,8),k(1),0,pow(1))*prop(2,edge(5,7),k(2),0,pow(2))*prop(3,edge(6,8),k(3),0,pow(3))*prop(4,edge(2,6),k(4),0,pow(4))*prop(5,edge(8,3),k(1)+k(3),0,pow(5))*prop(6,edge(3,7),k(1)-k(2),0,pow(6))*prop(7,edge(3,1),k(2)+k(3),0,pow(7))*prop(8,edge(4,6),k(3)-k(4),0,pow(8))*prop(9,edge(5,2),k(4)+p(1),0,pow(9))*prop(10,edge(1,4),k(2)+k(3)+p(1),0,pow(10))*prop(11,edge(4,5),k(2)+k(4)+p(1),0,pow(11)))",
        isps: &["k(1)-k(4)", "k(2)-k(4)", "k(1)-p(1)"],
    },
    PFamilyData {
        name: "P4L_J5",
        loops: 4,
        forcer_topology: Some("j5"),
        vacuum_parent: "5L graph A {01,02,03,12,14,25,34,36,47,56,57,67}, edge 03 (orbit 4)",
        lines: "topo(prop(1,edge(3,4),k(1),0,pow(1))*prop(2,edge(2,6),k(2),0,pow(2))*prop(3,edge(7,8),k(3),0,pow(3))*prop(4,edge(6,8),k(4),0,pow(4))*prop(5,edge(5,2),k(2)+p(1),0,pow(5))*prop(6,edge(6,7),k(2)-k(4),0,pow(6))*prop(7,edge(8,5),k(3)+k(4),0,pow(7))*prop(8,edge(7,4),k(2)-k(3)-k(4),0,pow(8))*prop(9,edge(4,1),k(1)+k(2)-k(3)-k(4),0,pow(9))*prop(10,edge(3,5),k(2)-k(3)-k(4)+p(1),0,pow(10))*prop(11,edge(1,3),k(1)+k(2)-k(3)-k(4)+p(1),0,pow(11)))",
        isps: &["k(1)-k(2)", "k(1)-k(3)", "k(3)-p(1)"],
    },
    PFamilyData {
        name: "P4L_J6",
        loops: 4,
        forcer_topology: Some("j6"),
        vacuum_parent: "5L graph A {01,02,03,12,14,25,34,36,47,56,57,67}, edge 34 (orbit 1)",
        lines: "topo(prop(1,edge(5,7),k(1),0,pow(1))*prop(2,edge(7,8),k(2),0,pow(2))*prop(3,edge(2,6),k(3),0,pow(3))*prop(4,edge(6,8),k(4),0,pow(4))*prop(5,edge(7,3),k(1)-k(2),0,pow(5))*prop(6,edge(4,1),k(2)+k(3),0,pow(6))*prop(7,edge(8,4),k(2)+k(4),0,pow(7))*prop(8,edge(5,2),k(3)+p(1),0,pow(8))*prop(9,edge(6,4),k(3)-k(4),0,pow(9))*prop(10,edge(3,5),k(1)+k(3)+p(1),0,pow(10))*prop(11,edge(1,3),k(2)+k(3)+p(1),0,pow(11)))",
        isps: &["k(1)-k(3)", "k(1)-k(4)", "k(4)-p(1)"],
    },
    PFamilyData {
        name: "P4L_J11",
        loops: 4,
        forcer_topology: Some("j11"),
        vacuum_parent: "5L graph B {01,02,03,12,14,25,36,37,46,47,56,57}, edge 03 (orbit 3)",
        lines: "topo(prop(1,edge(3,4),k(1),0,pow(1))*prop(2,edge(2,6),k(2),0,pow(2))*prop(3,edge(5,8),k(3),0,pow(3))*prop(4,edge(6,8),k(4),0,pow(4))*prop(5,edge(5,2),k(2)+p(1),0,pow(5))*prop(6,edge(6,7),k(2)-k(4),0,pow(6))*prop(7,edge(8,4),k(3)+k(4),0,pow(7))*prop(8,edge(4,1),k(1)+k(3)+k(4),0,pow(8))*prop(9,edge(7,5),k(2)+k(3)+p(1),0,pow(9))*prop(10,edge(3,7),k(3)+k(4)+p(1),0,pow(10))*prop(11,edge(1,3),k(1)+k(3)+k(4)+p(1),0,pow(11)))",
        isps: &["k(1)-k(2)", "k(1)-k(3)", "k(2)-k(3)"],
    },
    PFamilyData {
        name: "P4L_HAHA",
        loops: 4,
        forcer_topology: Some("haha"),
        vacuum_parent: "5L cube Q3, any edge (orbit 12)",
        lines: "topo(prop(1,edge(2,6),k(1),0,pow(1))*prop(2,edge(4,7),k(2),0,pow(2))*prop(3,edge(6,8),k(3),0,pow(3))*prop(4,edge(7,8),k(4),0,pow(4))*prop(5,edge(5,2),k(1)+p(1),0,pow(5))*prop(6,edge(6,4),k(1)-k(3),0,pow(6))*prop(7,edge(7,3),k(2)-k(4),0,pow(7))*prop(8,edge(8,5),k(3)+k(4),0,pow(8))*prop(9,edge(4,1),k(1)-k(2)-k(3),0,pow(9))*prop(10,edge(3,5),k(1)-k(3)-k(4)+p(1),0,pow(10))*prop(11,edge(1,3),k(1)-k(2)-k(3)+p(1),0,pow(11)))",
        isps: &["k(1)-k(2)", "k(1)-k(4)", "k(2)-p(1)"],
    },
    PFamilyData {
        name: "P4L_NO1",
        loops: 4,
        forcer_topology: Some("no1"),
        vacuum_parent: "5L Wagner graph M8, a rim edge (orbit 8)",
        lines: "topo(prop(1,edge(2,6),k(1),0,pow(1))*prop(2,edge(4,7),k(2),0,pow(2))*prop(3,edge(5,8),k(3),0,pow(3))*prop(4,edge(6,8),k(4),0,pow(4))*prop(5,edge(5,2),k(1)+p(1),0,pow(5))*prop(6,edge(6,7),k(1)-k(4),0,pow(6))*prop(7,edge(8,4),k(3)+k(4),0,pow(7))*prop(8,edge(7,3),k(1)+k(2)-k(4),0,pow(8))*prop(9,edge(3,5),k(1)+k(3)+p(1),0,pow(9))*prop(10,edge(1,4),k(2)-k(3)-k(4),0,pow(10))*prop(11,edge(3,1),k(2)-k(3)-k(4)-p(1),0,pow(11)))",
        isps: &["k(1)-k(2)", "k(1)-k(3)", "k(2)-p(1)"],
    },
    PFamilyData {
        name: "P4L_NO2",
        loops: 4,
        forcer_topology: Some("no2"),
        vacuum_parent: "5L Wagner graph M8, a spoke (orbit 4)",
        lines: "topo(prop(1,edge(2,6),k(1),0,pow(1))*prop(2,edge(5,8),k(2),0,pow(2))*prop(3,edge(6,7),k(3),0,pow(3))*prop(4,edge(7,8),k(4),0,pow(4))*prop(5,edge(5,2),k(1)+p(1),0,pow(5))*prop(6,edge(6,4),k(1)-k(3),0,pow(6))*prop(7,edge(8,4),k(2)+k(4),0,pow(7))*prop(8,edge(7,3),k(3)-k(4),0,pow(8))*prop(9,edge(3,5),k(1)+k(2)+p(1),0,pow(9))*prop(10,edge(4,1),k(1)+k(2)-k(3)+k(4),0,pow(10))*prop(11,edge(1,3),k(1)+k(2)-k(3)+k(4)+p(1),0,pow(11)))",
        isps: &["k(1)-k(2)", "k(2)-k(3)", "k(3)-p(1)"],
    },
    PFamilyData {
        name: "P4L_NO3",
        loops: 4,
        forcer_topology: Some("no3"),
        vacuum_parent: "5L graph B {01,02,03,12,14,25,36,37,46,47,56,57}, edge 01 (orbit 3)",
        lines: "topo(prop(1,edge(5,7),k(1),0,pow(1))*prop(2,edge(5,8),k(2),0,pow(2))*prop(3,edge(6,7),k(3),0,pow(3))*prop(4,edge(6,8),k(4),0,pow(4))*prop(5,edge(2,5),k(1)+k(2),0,pow(5))*prop(6,edge(7,4),k(1)+k(3),0,pow(6))*prop(7,edge(8,4),k(2)+k(4),0,pow(7))*prop(8,edge(3,6),k(3)+k(4),0,pow(8))*prop(9,edge(3,2),k(1)+k(2)+p(1),0,pow(9))*prop(10,edge(4,1),k(1)+k(2)+k(3)+k(4),0,pow(10))*prop(11,edge(1,3),k(1)+k(2)+k(3)+k(4)+p(1),0,pow(11)))",
        isps: &["k(2)-k(3)", "k(1)-p(1)", "k(3)-p(1)"],
    },
    PFamilyData {
        name: "P05373c99ef72fce4_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(6,2),k(1)+p(1),0,pow(1))*prop(2,edge(3,9),-k(2),0,pow(2))*prop(3,edge(3,10),k(1)+k(2),0,pow(3))*prop(4,edge(1,8),-k(4),0,pow(4))*prop(5,edge(6,8),-k(1)+k(5)-p(1),0,pow(5))*prop(6,edge(4,9),-k(1)+k(3)-k(4)+k(5)-p(1),0,pow(6))*prop(7,edge(4,10),-k(3),0,pow(7))*prop(8,edge(1,7),k(4)+p(1),0,pow(8))*prop(9,edge(6,7),-k(5),0,pow(9))*prop(10,edge(5,9),k(1)+k(2)-k(3)+k(4)-k(5)+p(1),0,pow(10))*prop(11,edge(5,10),-k(1)-k(2)+k(3),0,pow(11))*prop(12,edge(3,2),-k(1),0,pow(12))*prop(13,edge(4,8),k(1)+k(4)-k(5)+p(1),0,pow(13))*prop(14,edge(5,7),-k(4)+k(5)-p(1),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(2)-k(4)",
            "k(2)-k(5)",
            "k(3)-k(4)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P05373c99ef72fce4_e13",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(5,2),-k(3)+k(4)-k(5),0,pow(1))*prop(2,edge(6,2),k(3)-k(4)+k(5)+p(1),0,pow(2))*prop(3,edge(1,9),-k(1),0,pow(3))*prop(4,edge(1,10),k(1)+p(1),0,pow(4))*prop(5,edge(5,8),-k(4),0,pow(5))*prop(6,edge(6,8),-k(3)+k(4)-p(1),0,pow(6))*prop(7,edge(3,9),k(2)-k(3)-p(1),0,pow(7))*prop(8,edge(3,10),-k(2),0,pow(8))*prop(9,edge(5,7),k(3)+k(5),0,pow(9))*prop(10,edge(6,7),-k(5),0,pow(10))*prop(11,edge(4,9),k(1)-k(2)+k(3)+p(1),0,pow(11))*prop(12,edge(4,10),-k(1)+k(2)-p(1),0,pow(12))*prop(13,edge(3,8),k(3)+p(1),0,pow(13))*prop(14,edge(4,7),-k(3),0,pow(14)))",
        isps: &[
            "-k(2)+p(1)",
            "-k(4)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(4)",
            "k(2)-k(5)",
        ],
    },
    PFamilyData {
        name: "P28bbd9922728f59c_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(8,9),k(1)-k(2)-k(3),0,pow(1))*prop(2,edge(1,7),-k(5),0,pow(2))*prop(3,edge(3,9),-k(1),0,pow(3))*prop(4,edge(5,6),-k(4),0,pow(4))*prop(5,edge(4,10),-k(3),0,pow(5))*prop(6,edge(3,8),k(1)-k(2)-k(3)+k(4)-k(5)-p(1),0,pow(6))*prop(7,edge(7,2),k(2)+p(1),0,pow(7))*prop(8,edge(6,1),-k(5)-p(1),0,pow(8))*prop(9,edge(4,9),k(2)+k(3),0,pow(9))*prop(10,edge(3,10),k(2)+k(3)-k(4)+k(5)+p(1),0,pow(10))*prop(11,edge(5,7),k(2)+k(5)+p(1),0,pow(11))*prop(12,edge(5,10),-k(2)+k(4)-k(5)-p(1),0,pow(12))*prop(13,edge(6,8),-k(4)+k(5)+p(1),0,pow(13))*prop(14,edge(4,2),-k(2),0,pow(14)))",
        isps: &[
            "-k(1)+k(3)-k(4)+k(5)+p(1)",
            "-k(1)+k(2)+k(3)-2*k(4)+k(5)+p(1)",
            "-k(1)+k(2)+k(3)-k(4)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P28bbd9922728f59c_e3",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,7),-k(1)-k(2)+k(3)+k(4)-k(5)+p(1),0,pow(1))*prop(2,edge(8,9),k(2)-k(3)-k(4),0,pow(2))*prop(3,edge(3,9),-k(2),0,pow(3))*prop(4,edge(5,6),-k(5),0,pow(4))*prop(5,edge(4,10),-k(4),0,pow(5))*prop(6,edge(3,8),-k(1),0,pow(6))*prop(7,edge(2,7),k(1)+k(2)-k(4)+k(5)-p(1),0,pow(7))*prop(8,edge(6,1),-k(1)-k(2)+k(3)+k(4)-k(5),0,pow(8))*prop(9,edge(4,9),k(3)+k(4),0,pow(9))*prop(10,edge(3,10),k(1)+k(2),0,pow(10))*prop(11,edge(5,2),k(1)+k(2)-k(4)+k(5),0,pow(11))*prop(12,edge(5,10),-k(1)-k(2)+k(4),0,pow(12))*prop(13,edge(6,8),k(1)+k(2)-k(3)-k(4),0,pow(13))*prop(14,edge(4,7),-k(3),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-k(5)",
            "k(1)-p(1)",
            "k(2)-k(5)",
            "k(2)-p(1)",
            "k(4)-p(1)",
        ],
    },
    PFamilyData {
        name: "P28bbd9922728f59c_e5",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(5,7),-k(1)-k(2)+k(3)+k(4)+k(5)-p(1),0,pow(1))*prop(2,edge(8,9),k(2)-k(3)-k(4),0,pow(2))*prop(3,edge(5,6),-k(5),0,pow(3))*prop(4,edge(3,9),-k(2),0,pow(4))*prop(5,edge(4,10),-k(4),0,pow(5))*prop(6,edge(3,8),-k(1),0,pow(6))*prop(7,edge(6,7),k(1)+k(2)-k(4)-k(5)+p(1),0,pow(7))*prop(8,edge(2,5),-k(1)-k(2)+k(3)+k(4)-p(1),0,pow(8))*prop(9,edge(4,9),k(3)+k(4),0,pow(9))*prop(10,edge(3,10),k(1)+k(2),0,pow(10))*prop(11,edge(1,6),k(1)+k(2)-k(4)+p(1),0,pow(11))*prop(12,edge(1,10),-k(1)-k(2)+k(4),0,pow(12))*prop(13,edge(2,8),k(1)+k(2)-k(3)-k(4),0,pow(13))*prop(14,edge(4,7),-k(3),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-p(1)",
            "k(1)-k(5)",
            "k(2)-p(1)",
            "k(2)-k(5)",
            "k(4)-k(5)",
        ],
    },
    PFamilyData {
        name: "P28bbd9922728f59c_e7",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(6,8),-k(1)+k(2)+k(3)-k(4)+k(5)-p(1),0,pow(1))*prop(2,edge(2,9),k(1)-k(2)-k(3),0,pow(2))*prop(3,edge(6,7),-k(5),0,pow(3))*prop(4,edge(1,9),-k(1),0,pow(4))*prop(5,edge(4,5),-k(4),0,pow(5))*prop(6,edge(3,10),-k(3),0,pow(6))*prop(7,edge(7,8),k(1)-k(3)+k(4)-k(5)+p(1),0,pow(7))*prop(8,edge(5,6),-k(1)+k(2)+k(3)-k(4)-p(1),0,pow(8))*prop(9,edge(3,9),k(2)+k(3),0,pow(9))*prop(10,edge(1,10),k(1)+p(1),0,pow(10))*prop(11,edge(4,7),k(1)-k(3)+k(4)+p(1),0,pow(11))*prop(12,edge(4,10),-k(1)+k(3)-p(1),0,pow(12))*prop(13,edge(5,2),k(1)-k(2)-k(3)+p(1),0,pow(13))*prop(14,edge(3,8),-k(2),0,pow(14)))",
        isps: &[
            "-k(2)+p(1)",
            "-k(4)+p(1)",
            "-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P28bbd9922728f59c_e9",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(2,7),k(5)-p(1),0,pow(1))*prop(2,edge(8,9),k(1)-k(2)-k(3),0,pow(2))*prop(3,edge(2,6),-k(5),0,pow(3))*prop(4,edge(3,9),-k(1),0,pow(4))*prop(5,edge(5,1),-k(4),0,pow(5))*prop(6,edge(4,10),-k(3),0,pow(6))*prop(7,edge(3,8),k(1)-k(2)-k(3)+k(4)-p(1),0,pow(7))*prop(8,edge(6,7),k(2)-k(5)+p(1),0,pow(8))*prop(9,edge(4,9),k(2)+k(3),0,pow(9))*prop(10,edge(3,10),k(2)+k(3)-k(4)+p(1),0,pow(10))*prop(11,edge(5,6),k(2)+p(1),0,pow(11))*prop(12,edge(5,10),-k(2)+k(4)-p(1),0,pow(12))*prop(13,edge(1,8),-k(4)+p(1),0,pow(13))*prop(14,edge(4,7),-k(2),0,pow(14)))",
        isps: &[
            "-k(1)+k(3)-k(4)+p(1)",
            "-k(1)+k(2)+k(3)-2*k(4)+p(1)",
            "-k(1)+k(2)+k(3)-k(4)-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P28bbd9922728f59c_e11",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(6,8),-k(2)-k(3)+k(4)-k(5)+p(1),0,pow(1))*prop(2,edge(9,10),-k(1)+k(2)+k(3),0,pow(2))*prop(3,edge(6,7),k(5),0,pow(3))*prop(4,edge(1,10),k(1),0,pow(4))*prop(5,edge(4,5),k(4),0,pow(5))*prop(6,edge(3,2),k(3),0,pow(6))*prop(7,edge(1,9),-k(1)+p(1),0,pow(7))*prop(8,edge(7,8),k(3)-k(4)+k(5)-p(1),0,pow(8))*prop(9,edge(5,6),-k(2)-k(3)+k(4)+p(1),0,pow(9))*prop(10,edge(3,10),-k(2)-k(3),0,pow(10))*prop(11,edge(4,7),k(3)-k(4)-p(1),0,pow(11))*prop(12,edge(4,2),-k(3)+p(1),0,pow(12))*prop(13,edge(5,9),k(2)+k(3)-p(1),0,pow(13))*prop(14,edge(3,8),k(2),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+p(1)",
            "-k(1)-k(4)+p(1)",
            "-k(1)-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P28bbd9922728f59c_e13",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(6,8),k(2)-k(4)+k(5)-p(1),0,pow(1))*prop(2,edge(9,10),k(1)-k(2)-k(3),0,pow(2))*prop(3,edge(6,7),-k(5),0,pow(3))*prop(4,edge(3,10),-k(1),0,pow(4))*prop(5,edge(1,5),-k(4),0,pow(5))*prop(6,edge(4,2),-k(3),0,pow(6))*prop(7,edge(3,9),k(1)-k(3)-p(1),0,pow(7))*prop(8,edge(7,8),k(4)-k(5)+p(1),0,pow(8))*prop(9,edge(5,6),k(2)-k(4)-p(1),0,pow(9))*prop(10,edge(4,10),k(2)+k(3),0,pow(10))*prop(11,edge(3,2),k(3)+p(1),0,pow(11))*prop(12,edge(1,7),k(4)+p(1),0,pow(12))*prop(13,edge(5,9),-k(2)+p(1),0,pow(13))*prop(14,edge(4,8),-k(2),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+k(3)+p(1)",
            "-k(1)+k(3)-k(4)+p(1)",
            "-k(1)+k(3)-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P28bbd9922728f59c_e14",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(6,8),k(4)-k(5)+p(1),0,pow(1))*prop(2,edge(2,9),-k(1)+k(2)+k(3),0,pow(2))*prop(3,edge(6,7),k(5),0,pow(3))*prop(4,edge(3,9),k(1),0,pow(4))*prop(5,edge(5,1),k(4),0,pow(5))*prop(6,edge(4,10),k(3),0,pow(6))*prop(7,edge(3,2),-k(1)+k(2)+k(3)+p(1),0,pow(7))*prop(8,edge(7,8),-k(2)-k(4)+k(5)-p(1),0,pow(8))*prop(9,edge(1,6),k(4)+p(1),0,pow(9))*prop(10,edge(4,9),-k(2)-k(3),0,pow(10))*prop(11,edge(3,10),-k(2)-k(3)-p(1),0,pow(11))*prop(12,edge(5,7),-k(2)-k(4)-p(1),0,pow(12))*prop(13,edge(5,10),k(2)+p(1),0,pow(13))*prop(14,edge(4,8),k(2),0,pow(14)))",
        isps: &[
            "-k(1)+k(3)+p(1)",
            "-k(1)+k(2)+k(3)-k(4)+p(1)",
            "-k(1)+k(2)+k(3)-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P31ce20b7cbb3f542_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,9),-k(1),0,pow(1))*prop(2,edge(2,9),k(1)-k(3)-k(4)+k(5),0,pow(2))*prop(3,edge(3,7),k(2)+k(3),0,pow(3))*prop(4,edge(3,8),-k(2),0,pow(4))*prop(5,edge(7,8),k(2)+k(3)-k(5),0,pow(5))*prop(6,edge(6,10),-k(1)+k(3)-p(1),0,pow(6))*prop(7,edge(5,6),-k(1)+k(3)+k(4)-p(1),0,pow(7))*prop(8,edge(4,6),-k(4),0,pow(8))*prop(9,edge(1,10),k(1)+p(1),0,pow(9))*prop(10,edge(5,2),k(1)-k(3)-k(4)+k(5)+p(1),0,pow(10))*prop(11,edge(4,9),k(3)+k(4)-k(5),0,pow(11))*prop(12,edge(3,10),-k(3),0,pow(12))*prop(13,edge(5,7),-k(5),0,pow(13))*prop(14,edge(4,8),-k(3)+k(5),0,pow(14)))",
        isps: &[
            "-k(2)+p(1)",
            "-k(3)+p(1)",
            "-k(4)+p(1)",
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "P31ce20b7cbb3f542_e7",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,9),k(1)-k(3)-p(1),0,pow(1))*prop(2,edge(3,10),-k(1),0,pow(2))*prop(3,edge(9,10),k(1)-k(3)-k(4)+k(5),0,pow(3))*prop(4,edge(4,7),k(2)+k(3),0,pow(4))*prop(5,edge(4,8),-k(2),0,pow(5))*prop(6,edge(7,8),k(2)+k(3)-k(5),0,pow(6))*prop(7,edge(6,1),k(4)-p(1),0,pow(7))*prop(8,edge(5,1),-k(4),0,pow(8))*prop(9,edge(3,2),k(3)+p(1),0,pow(9))*prop(10,edge(6,9),-k(4)+k(5)+p(1),0,pow(10))*prop(11,edge(5,10),k(3)+k(4)-k(5),0,pow(11))*prop(12,edge(4,2),-k(3),0,pow(12))*prop(13,edge(6,7),-k(5),0,pow(13))*prop(14,edge(5,8),-k(3)+k(5),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+k(3)+p(1)",
            "-k(1)+p(1)",
            "-k(1)+k(3)-k(4)+p(1)",
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "P31ce20b7cbb3f542_e10",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,9),-k(1)+p(1),0,pow(1))*prop(2,edge(1,10),k(1),0,pow(2))*prop(3,edge(9,10),-k(1)+k(3)+k(4)-k(5),0,pow(3))*prop(4,edge(3,7),-k(2)-k(3),0,pow(4))*prop(5,edge(3,8),k(2),0,pow(5))*prop(6,edge(7,8),-k(2)-k(3)+k(5),0,pow(6))*prop(7,edge(6,2),-k(3)+p(1),0,pow(7))*prop(8,edge(5,6),-k(3)-k(4)+p(1),0,pow(8))*prop(9,edge(4,6),k(4),0,pow(9))*prop(10,edge(5,9),k(3)+k(4)-k(5)-p(1),0,pow(10))*prop(11,edge(4,10),-k(3)-k(4)+k(5),0,pow(11))*prop(12,edge(3,2),k(3),0,pow(12))*prop(13,edge(5,7),k(5),0,pow(13))*prop(14,edge(4,8),k(3)-k(5),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+p(1)",
            "-k(1)-k(3)+p(1)",
            "-k(1)-k(4)+p(1)",
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "P3dc41bbf2115e501_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(2,8),-k(2)+k(4)-p(1),0,pow(1))*prop(2,edge(6,7),k(2)-k(4)-k(5),0,pow(2))*prop(3,edge(5,6),-k(5),0,pow(3))*prop(4,edge(1,8),k(1)+k(2)-k(4)+p(1),0,pow(4))*prop(5,edge(5,7),-k(2)+k(3)+k(4)+k(5),0,pow(5))*prop(6,edge(3,10),k(1)+k(2),0,pow(6))*prop(7,edge(4,9),k(3)+k(4),0,pow(7))*prop(8,edge(1,10),-k(1)-k(2)+k(4),0,pow(8))*prop(9,edge(3,8),-k(1),0,pow(9))*prop(10,edge(4,7),-k(3),0,pow(10))*prop(11,edge(5,9),k(2)-k(3)-k(4),0,pow(11))*prop(12,edge(4,10),-k(4),0,pow(12))*prop(13,edge(3,9),-k(2),0,pow(13))*prop(14,edge(2,6),k(2)-k(4),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-k(5)",
            "k(2)-p(1)",
            "k(2)-k(5)",
            "k(3)-p(1)",
            "-k(5)+p(1)",
        ],
    },
    PFamilyData {
        name: "P3dc41bbf2115e501_e5",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,6),k(4),0,pow(1))*prop(2,edge(6,2),k(1)-k(3)+k(4),0,pow(2))*prop(3,edge(7,8),-k(1)+k(3)+k(5),0,pow(3))*prop(4,edge(5,7),k(5),0,pow(4))*prop(5,edge(5,8),k(1)-k(2)-k(3)-k(5),0,pow(5))*prop(6,edge(3,10),-k(3)+k(4)-p(1),0,pow(6))*prop(7,edge(4,9),-k(2)-k(3),0,pow(7))*prop(8,edge(1,10),-k(4)+p(1),0,pow(8))*prop(9,edge(3,2),-k(1)+k(3)-k(4)+p(1),0,pow(9))*prop(10,edge(4,8),k(2),0,pow(10))*prop(11,edge(5,9),-k(1)+k(2)+k(3),0,pow(11))*prop(12,edge(4,10),k(3),0,pow(12))*prop(13,edge(3,9),k(1),0,pow(13))*prop(14,edge(6,7),-k(1)+k(3),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+k(3)-k(4)+p(1)",
            "-k(1)+k(3)-k(4)-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(4)",
            "k(4)-k(5)",
        ],
    },
    PFamilyData {
        name: "P3dc41bbf2115e501_e7",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(4,6),k(4),0,pow(1))*prop(2,edge(6,9),k(1)-k(3)+k(4),0,pow(2))*prop(3,edge(7,8),-k(1)+k(3)+k(5),0,pow(3))*prop(4,edge(5,7),k(5),0,pow(4))*prop(5,edge(4,9),k(3)-k(4)-p(1),0,pow(5))*prop(6,edge(5,8),k(1)-k(2)-k(3)-k(5),0,pow(6))*prop(7,edge(3,10),-k(2)-k(3),0,pow(7))*prop(8,edge(4,2),-k(3)+p(1),0,pow(8))*prop(9,edge(1,9),-k(1)+p(1),0,pow(9))*prop(10,edge(3,8),k(2),0,pow(10))*prop(11,edge(5,10),-k(1)+k(2)+k(3),0,pow(11))*prop(12,edge(3,2),k(3),0,pow(12))*prop(13,edge(1,10),k(1),0,pow(13))*prop(14,edge(6,7),-k(1)+k(3),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+p(1)",
            "-k(1)-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(4)",
            "k(4)-k(5)",
        ],
    },
    PFamilyData {
        name: "P3dc41bbf2115e501_e9",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,6),-k(4),0,pow(1))*prop(2,edge(6,9),-k(1)+k(3)-k(4),0,pow(2))*prop(3,edge(7,8),k(1)-k(3)-k(5),0,pow(3))*prop(4,edge(5,7),-k(5),0,pow(4))*prop(5,edge(1,9),k(4)+p(1),0,pow(5))*prop(6,edge(5,8),-k(1)+k(2)+k(3)+k(5),0,pow(6))*prop(7,edge(3,2),k(3)+p(1),0,pow(7))*prop(8,edge(4,10),k(2)+k(3),0,pow(8))*prop(9,edge(3,9),k(1)-k(3)-p(1),0,pow(9))*prop(10,edge(4,8),-k(2),0,pow(10))*prop(11,edge(5,10),k(1)-k(2)-k(3),0,pow(11))*prop(12,edge(4,2),-k(3),0,pow(12))*prop(13,edge(3,10),-k(1),0,pow(13))*prop(14,edge(6,7),k(1)-k(3),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+k(3)+p(1)",
            "-k(1)+k(3)-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(4)",
            "k(4)-k(5)",
        ],
    },
    PFamilyData {
        name: "P3dc41bbf2115e501_e13",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(4,6),-k(4),0,pow(1))*prop(2,edge(6,9),-k(2)-k(4)+p(1),0,pow(2))*prop(3,edge(7,8),k(2)-k(5)-p(1),0,pow(3))*prop(4,edge(5,7),-k(5),0,pow(4))*prop(5,edge(4,9),k(1)+k(2)+k(4)-p(1),0,pow(5))*prop(6,edge(5,8),-k(2)+k(3)+k(5)+p(1),0,pow(6))*prop(7,edge(3,2),k(1)+k(2),0,pow(7))*prop(8,edge(1,10),k(3)+p(1),0,pow(8))*prop(9,edge(4,2),-k(1)-k(2)+p(1),0,pow(9))*prop(10,edge(3,9),-k(1),0,pow(10))*prop(11,edge(1,8),-k(3),0,pow(11))*prop(12,edge(5,10),k(2)-k(3)-p(1),0,pow(12))*prop(13,edge(3,10),-k(2),0,pow(13))*prop(14,edge(6,7),k(2)-p(1),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-k(5)",
            "k(2)-k(4)",
            "k(2)-k(5)",
            "k(3)-k(4)",
            "k(4)-k(5)",
        ],
    },
    PFamilyData {
        name: "P3dc41bbf2115e501_e15",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(5,1),k(4),0,pow(1))*prop(2,edge(1,8),k(4)+p(1),0,pow(2))*prop(3,edge(2,7),k(5)-p(1),0,pow(3))*prop(4,edge(6,2),k(5),0,pow(4))*prop(5,edge(5,8),-k(1)-k(4)-p(1),0,pow(5))*prop(6,edge(6,7),-k(2)-k(5)+p(1),0,pow(6))*prop(7,edge(3,10),-k(1)-k(3)-p(1),0,pow(7))*prop(8,edge(4,9),-k(2)-k(3),0,pow(8))*prop(9,edge(5,10),k(1)+p(1),0,pow(9))*prop(10,edge(3,8),k(1),0,pow(10))*prop(11,edge(4,7),k(2),0,pow(11))*prop(12,edge(6,9),k(2)-p(1),0,pow(12))*prop(13,edge(4,10),k(3),0,pow(13))*prop(14,edge(3,9),k(3)+p(1),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(5)",
            "k(3)-k(4)+p(1)",
            "k(3)-k(5)+p(1)",
            "k(2)-k(4)",
            "k(4)-k(5)",
        ],
    },
    PFamilyData {
        name: "P3e892c5a34c7100d_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(9,2),-k(3)+p(1),0,pow(1))*prop(2,edge(3,7),-k(2)-k(3),0,pow(2))*prop(3,edge(3,8),k(2),0,pow(3))*prop(4,edge(1,9),-k(1)+p(1),0,pow(4))*prop(5,edge(7,8),-k(2)-k(3)+k(5),0,pow(5))*prop(6,edge(5,10),-k(1)+k(3)+k(4)-k(5),0,pow(6))*prop(7,edge(4,10),-k(3)-k(4)+k(5),0,pow(7))*prop(8,edge(5,6),k(1)-k(3)-k(4),0,pow(8))*prop(9,edge(4,6),k(4),0,pow(9))*prop(10,edge(1,10),k(1),0,pow(10))*prop(11,edge(6,9),k(1)-k(3),0,pow(11))*prop(12,edge(5,7),k(5),0,pow(12))*prop(13,edge(4,8),k(3)-k(5),0,pow(13))*prop(14,edge(3,2),k(3),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+p(1)",
            "-k(1)-k(4)+p(1)",
            "-k(1)-k(5)+p(1)",
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "P3e892c5a34c7100d_e5",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,10),k(1)+p(1),0,pow(1))*prop(2,edge(2,10),-k(1)+k(3)-p(1),0,pow(2))*prop(3,edge(3,7),k(2)+k(3),0,pow(3))*prop(4,edge(3,8),-k(2),0,pow(4))*prop(5,edge(7,8),k(2)+k(3)-k(5),0,pow(5))*prop(6,edge(5,9),k(1)-k(3)-k(4)+k(5),0,pow(6))*prop(7,edge(4,9),k(3)+k(4)-k(5),0,pow(7))*prop(8,edge(5,6),-k(1)+k(3)+k(4),0,pow(8))*prop(9,edge(4,6),-k(4),0,pow(9))*prop(10,edge(1,9),-k(1),0,pow(10))*prop(11,edge(6,2),-k(1)+k(3),0,pow(11))*prop(12,edge(5,7),-k(5),0,pow(12))*prop(13,edge(4,8),-k(3)+k(5),0,pow(13))*prop(14,edge(3,10),-k(3),0,pow(14)))",
        isps: &[
            "-k(2)+p(1)",
            "-k(4)+p(1)",
            "-k(5)+p(1)",
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "P3e892c5a34c7100d_e7",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,10),-k(1)-k(3)-k(4)+k(5)-p(1),0,pow(1))*prop(2,edge(9,10),k(1)+k(4)-k(5)+p(1),0,pow(2))*prop(3,edge(4,7),-k(2)-k(3),0,pow(3))*prop(4,edge(4,8),k(2),0,pow(4))*prop(5,edge(3,9),k(1),0,pow(5))*prop(6,edge(7,8),-k(2)-k(3)+k(5),0,pow(6))*prop(7,edge(5,2),-k(3)-k(4)+k(5),0,pow(7))*prop(8,edge(1,6),-k(5)+p(1),0,pow(8))*prop(9,edge(5,6),k(4),0,pow(9))*prop(10,edge(3,2),k(3)+k(4)-k(5)+p(1),0,pow(10))*prop(11,edge(6,9),k(4)-k(5)+p(1),0,pow(11))*prop(12,edge(1,7),k(5),0,pow(12))*prop(13,edge(5,8),k(3)-k(5),0,pow(13))*prop(14,edge(4,10),k(3),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "-k(2)+k(3)+k(4)-k(5)+p(1)",
            "k(3)-k(5)+p(1)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "P3e892c5a34c7100d_e11",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,10),k(1)+p(1),0,pow(1))*prop(2,edge(9,10),-k(1)+k(3)-p(1),0,pow(2))*prop(3,edge(3,7),k(2)+k(3),0,pow(3))*prop(4,edge(3,8),-k(2),0,pow(4))*prop(5,edge(1,9),-k(1),0,pow(5))*prop(6,edge(7,8),k(2)+k(3)-k(5),0,pow(6))*prop(7,edge(5,2),-k(3)-k(4)+k(5)+p(1),0,pow(7))*prop(8,edge(4,2),k(3)+k(4)-k(5),0,pow(8))*prop(9,edge(5,6),k(3)+k(4)-p(1),0,pow(9))*prop(10,edge(4,6),-k(4),0,pow(10))*prop(11,edge(6,9),k(3)-p(1),0,pow(11))*prop(12,edge(5,7),-k(5),0,pow(12))*prop(13,edge(4,8),-k(3)+k(5),0,pow(13))*prop(14,edge(3,10),-k(3),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "-k(2)+p(1)",
            "-k(4)+p(1)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "P3e892c5a34c7100d_e15",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,2),k(1)+k(2),0,pow(1))*prop(2,edge(9,2),-k(1)-k(2)+p(1),0,pow(2))*prop(3,edge(1,7),k(3)+p(1),0,pow(3))*prop(4,edge(1,8),-k(3),0,pow(4))*prop(5,edge(3,9),-k(1),0,pow(5))*prop(6,edge(7,8),k(3)-k(5)+p(1),0,pow(6))*prop(7,edge(5,10),k(2)-k(4)+k(5)-p(1),0,pow(7))*prop(8,edge(4,10),k(4)-k(5)+p(1),0,pow(8))*prop(9,edge(5,6),-k(2)+k(4)+p(1),0,pow(9))*prop(10,edge(4,6),-k(4),0,pow(10))*prop(11,edge(3,10),-k(2),0,pow(11))*prop(12,edge(6,9),-k(2)+p(1),0,pow(12))*prop(13,edge(5,7),-k(5),0,pow(13))*prop(14,edge(4,8),k(5)-p(1),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(3)",
            "k(2)-k(4)",
            "k(3)-k(4)",
        ],
    },
    PFamilyData {
        name: "P47437688db9db7d3_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,9),-k(1),0,pow(1))*prop(2,edge(2,9),k(1)+k(4)-k(5),0,pow(2))*prop(3,edge(3,10),-k(3),0,pow(3))*prop(4,edge(3,6),k(2)+k(3),0,pow(4))*prop(5,edge(4,10),-k(1)+k(3)-p(1),0,pow(5))*prop(6,edge(6,7),-k(1)+k(2)+k(3)-k(4)+k(5)-p(1),0,pow(6))*prop(7,edge(4,5),-k(4),0,pow(7))*prop(8,edge(5,7),-k(5),0,pow(8))*prop(9,edge(3,8),-k(2),0,pow(9))*prop(10,edge(4,8),k(1)-k(3)+k(4)+p(1),0,pow(10))*prop(11,edge(7,8),-k(1)+k(2)+k(3)-k(4)-p(1),0,pow(11))*prop(12,edge(1,10),k(1)+p(1),0,pow(12))*prop(13,edge(6,2),k(1)+k(4)-k(5)+p(1),0,pow(13))*prop(14,edge(5,9),-k(4)+k(5),0,pow(14)))",
        isps: &[
            "-k(2)+p(1)",
            "-k(3)+p(1)",
            "-k(4)+p(1)",
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(2)-k(5)",
        ],
    },
    PFamilyData {
        name: "P47437688db9db7d3_e4",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,9),-k(1),0,pow(1))*prop(2,edge(3,10),-k(2),0,pow(2))*prop(3,edge(9,10),k(2)+k(4)-k(5),0,pow(3))*prop(4,edge(1,6),k(3)+p(1),0,pow(4))*prop(5,edge(4,2),-k(1)-k(2)+p(1),0,pow(5))*prop(6,edge(6,7),-k(1)-k(2)+k(3)-k(4)+k(5)+p(1),0,pow(6))*prop(7,edge(4,5),-k(4),0,pow(7))*prop(8,edge(5,7),-k(5),0,pow(8))*prop(9,edge(1,8),-k(3),0,pow(9))*prop(10,edge(4,8),k(1)+k(2)+k(4)-p(1),0,pow(10))*prop(11,edge(7,8),-k(1)-k(2)+k(3)-k(4)+p(1),0,pow(11))*prop(12,edge(3,2),k(1)+k(2),0,pow(12))*prop(13,edge(6,9),k(1)+k(2)+k(4)-k(5),0,pow(13))*prop(14,edge(5,10),-k(4)+k(5),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-p(1)",
            "k(1)-k(4)",
            "k(2)-k(3)",
            "k(2)-k(4)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P47437688db9db7d3_e10",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,8),-k(1),0,pow(1))*prop(2,edge(3,9),-k(2),0,pow(2))*prop(3,edge(8,9),k(2)+k(4)-k(5),0,pow(3))*prop(4,edge(1,10),-k(3),0,pow(4))*prop(5,edge(1,6),k(3)+p(1),0,pow(5))*prop(6,edge(4,10),-k(1)-k(2)+k(3),0,pow(6))*prop(7,edge(6,7),-k(1)-k(2)+k(3)-k(4)+k(5)+p(1),0,pow(7))*prop(8,edge(4,5),-k(4),0,pow(8))*prop(9,edge(5,7),-k(5),0,pow(9))*prop(10,edge(4,2),k(1)+k(2)-k(3)+k(4),0,pow(10))*prop(11,edge(7,2),-k(1)-k(2)+k(3)-k(4)+p(1),0,pow(11))*prop(12,edge(3,10),k(1)+k(2),0,pow(12))*prop(13,edge(6,8),k(1)+k(2)+k(4)-k(5),0,pow(13))*prop(14,edge(5,9),-k(4)+k(5),0,pow(14)))",
        isps: &[
            "k(1)-p(1)",
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(2)-p(1)",
            "k(2)-k(4)",
            "-k(5)+p(1)",
        ],
    },
    PFamilyData {
        name: "P47437688db9db7d3_e13",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,9),-k(1)+p(1),0,pow(1))*prop(2,edge(1,10),k(1),0,pow(2))*prop(3,edge(9,10),-k(1)-k(4)+k(5),0,pow(3))*prop(4,edge(3,2),k(3),0,pow(4))*prop(5,edge(3,6),-k(2)-k(3),0,pow(5))*prop(6,edge(4,2),-k(3)+p(1),0,pow(6))*prop(7,edge(6,7),-k(2)-k(3)+k(4)-k(5)+p(1),0,pow(7))*prop(8,edge(4,5),k(4),0,pow(8))*prop(9,edge(5,7),k(5),0,pow(9))*prop(10,edge(3,8),k(2),0,pow(10))*prop(11,edge(4,8),k(3)-k(4)-p(1),0,pow(11))*prop(12,edge(7,8),-k(2)-k(3)+k(4)+p(1),0,pow(12))*prop(13,edge(6,9),-k(4)+k(5)-p(1),0,pow(13))*prop(14,edge(5,10),k(4)-k(5),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+p(1)",
            "-k(1)-k(3)+p(1)",
            "-k(1)-k(4)+p(1)",
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(2)-k(5)",
        ],
    },
    PFamilyData {
        name: "P5c03540956a38684_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,10),-k(2)-k(3),0,pow(1))*prop(2,edge(4,9),k(3)-k(4)-p(1),0,pow(2))*prop(3,edge(5,8),k(1)-k(2)-k(3)-k(5),0,pow(3))*prop(4,edge(6,7),-k(1)+k(3)-k(4)+k(5),0,pow(4))*prop(5,edge(3,2),k(3),0,pow(5))*prop(6,edge(4,2),-k(3)+p(1),0,pow(6))*prop(7,edge(3,8),k(2),0,pow(7))*prop(8,edge(4,7),k(4),0,pow(8))*prop(9,edge(7,8),-k(1)+k(3)+k(5),0,pow(9))*prop(10,edge(1,10),k(1),0,pow(10))*prop(11,edge(1,9),-k(1)+p(1),0,pow(11))*prop(12,edge(5,10),-k(1)+k(2)+k(3),0,pow(12))*prop(13,edge(6,9),k(1)-k(3)+k(4),0,pow(13))*prop(14,edge(5,6),k(5),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+p(1)",
            "-k(1)-k(3)+p(1)",
            "-k(1)-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "P5c03540956a38684_e6",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,2),k(1)+k(2),0,pow(1))*prop(2,edge(1,10),k(3)+p(1),0,pow(2))*prop(3,edge(4,9),k(1)+k(2)+k(4)-p(1),0,pow(3))*prop(4,edge(5,8),-k(2)+k(3)+k(5)+p(1),0,pow(4))*prop(5,edge(6,7),k(2)+k(4)-k(5)-p(1),0,pow(5))*prop(6,edge(4,2),-k(1)-k(2)+p(1),0,pow(6))*prop(7,edge(1,8),-k(3),0,pow(7))*prop(8,edge(4,7),-k(4),0,pow(8))*prop(9,edge(7,8),k(2)-k(5)-p(1),0,pow(9))*prop(10,edge(3,10),-k(2),0,pow(10))*prop(11,edge(3,9),-k(1),0,pow(11))*prop(12,edge(5,10),k(2)-k(3)-p(1),0,pow(12))*prop(13,edge(6,9),-k(2)-k(4)+p(1),0,pow(13))*prop(14,edge(5,6),-k(5),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-p(1)",
            "k(1)-k(5)",
            "k(2)-k(4)",
            "k(2)-k(5)",
            "k(3)-k(4)",
        ],
    },
    PFamilyData {
        name: "P6060726d8885b4d8_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(5,8),k(1)-k(2)-k(3)+k(4)+k(5),0,pow(1))*prop(2,edge(6,7),k(5),0,pow(2))*prop(3,edge(4,9),k(3)-k(4)-p(1),0,pow(3))*prop(4,edge(3,10),-k(2)-k(3),0,pow(4))*prop(5,edge(6,9),k(1)-k(3)+k(4),0,pow(5))*prop(6,edge(3,8),k(2),0,pow(6))*prop(7,edge(1,10),k(1),0,pow(7))*prop(8,edge(4,2),-k(3)+p(1),0,pow(8))*prop(9,edge(5,7),-k(4)-k(5),0,pow(9))*prop(10,edge(6,8),-k(1)+k(3)-k(4)-k(5),0,pow(10))*prop(11,edge(1,9),-k(1)+p(1),0,pow(11))*prop(12,edge(3,2),k(3),0,pow(12))*prop(13,edge(5,10),-k(1)+k(2)+k(3),0,pow(13))*prop(14,edge(4,7),k(4),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+p(1)",
            "-k(1)-k(3)+p(1)",
            "-k(1)-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "P6060726d8885b4d8_e6",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,10),k(1)+k(3)-k(4)+p(1),0,pow(1))*prop(2,edge(6,8),k(2)-k(5)-p(1),0,pow(2))*prop(3,edge(1,7),-k(5),0,pow(3))*prop(4,edge(5,2),k(1)+p(1),0,pow(4))*prop(5,edge(4,9),k(2)+k(3),0,pow(5))*prop(6,edge(4,8),-k(2),0,pow(6))*prop(7,edge(3,9),-k(3)+k(4)-p(1),0,pow(7))*prop(8,edge(5,10),-k(1)+k(4)-p(1),0,pow(8))*prop(9,edge(6,7),k(4)+k(5),0,pow(9))*prop(10,edge(1,8),k(5)+p(1),0,pow(10))*prop(11,edge(3,2),-k(1),0,pow(11))*prop(12,edge(4,10),-k(3),0,pow(12))*prop(13,edge(6,9),-k(2)-k(4)+p(1),0,pow(13))*prop(14,edge(5,7),-k(4),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(3)",
            "k(1)-k(5)",
            "k(3)-2*k(4)+p(1)",
            "k(3)-k(4)-k(5)+p(1)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "P62b7d0ea55c4864e_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(2,7),-k(2)+k(3)+k(4)-k(5)-p(1),0,pow(1))*prop(2,edge(1,7),k(2)-k(4)+k(5)+p(1),0,pow(2))*prop(3,edge(5,8),k(1)+k(2)-k(4)+k(5),0,pow(3))*prop(4,edge(4,9),k(3)+k(4),0,pow(4))*prop(5,edge(3,10),k(1)+k(2),0,pow(5))*prop(6,edge(3,8),-k(1),0,pow(6))*prop(7,edge(4,10),-k(4),0,pow(7))*prop(8,edge(3,9),-k(2),0,pow(8))*prop(9,edge(5,10),-k(1)-k(2)+k(4),0,pow(9))*prop(10,edge(6,9),k(2)-k(3)-k(4),0,pow(10))*prop(11,edge(5,6),-k(5),0,pow(11))*prop(12,edge(6,2),-k(2)+k(3)+k(4)-k(5),0,pow(12))*prop(13,edge(1,8),-k(2)+k(4)-k(5),0,pow(13))*prop(14,edge(4,7),-k(3),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(1)-p(1)",
            "k(2)-k(5)",
            "k(2)-p(1)",
            "k(4)-p(1)",
        ],
    },
    PFamilyData {
        name: "P62b7d0ea55c4864e_e3",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,7),k(5),0,pow(1))*prop(2,edge(7,2),-k(2)+p(1),0,pow(2))*prop(3,edge(5,8),-k(1)+k(5)-p(1),0,pow(3))*prop(4,edge(4,9),-k(2)-k(3),0,pow(4))*prop(5,edge(3,10),-k(1)-k(3)+k(4)+k(5)-p(1),0,pow(5))*prop(6,edge(3,8),k(1),0,pow(6))*prop(7,edge(4,10),k(3),0,pow(7))*prop(8,edge(3,9),k(3)-k(4)-k(5)+p(1),0,pow(8))*prop(9,edge(5,10),k(1)-k(4)-k(5)+p(1),0,pow(9))*prop(10,edge(6,9),k(2)+k(4)+k(5)-p(1),0,pow(10))*prop(11,edge(5,6),k(4),0,pow(11))*prop(12,edge(6,7),-k(2)-k(5)+p(1),0,pow(12))*prop(13,edge(1,8),-k(5)+p(1),0,pow(13))*prop(14,edge(4,2),k(2),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(3)",
            "k(1)-k(5)",
            "k(3)-2*k(4)-k(5)+p(1)",
            "k(3)-k(4)-2*k(5)+p(1)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P62b7d0ea55c4864e_e4",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(5,7),k(5),0,pow(1))*prop(2,edge(7,8),k(1)-k(2)-k(3)+k(4)+k(5),0,pow(2))*prop(3,edge(5,8),-k(1)+k(3)-k(4)-k(5),0,pow(3))*prop(4,edge(4,9),-k(2)-k(3),0,pow(4))*prop(5,edge(3,10),-k(3)+k(4)-p(1),0,pow(5))*prop(6,edge(3,2),-k(1)+k(3)-k(4)+p(1),0,pow(6))*prop(7,edge(4,10),k(3),0,pow(7))*prop(8,edge(3,9),k(1),0,pow(8))*prop(9,edge(1,10),-k(4)+p(1),0,pow(9))*prop(10,edge(6,9),-k(1)+k(2)+k(3),0,pow(10))*prop(11,edge(1,6),k(4),0,pow(11))*prop(12,edge(6,7),k(1)-k(2)-k(3)+k(4),0,pow(12))*prop(13,edge(5,2),k(1)-k(3)+k(4),0,pow(13))*prop(14,edge(4,8),k(2),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+k(3)-k(4)+p(1)",
            "-k(1)-k(4)+p(1)",
            "-k(1)+k(3)-k(4)-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P62b7d0ea55c4864e_e6",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(5,7),k(5),0,pow(1))*prop(2,edge(7,8),k(1)-k(2)-k(3)+k(4)+k(5),0,pow(2))*prop(3,edge(5,8),-k(1)+k(3)-k(4)-k(5),0,pow(3))*prop(4,edge(4,9),k(3)-k(4)-p(1),0,pow(4))*prop(5,edge(3,10),-k(2)-k(3),0,pow(5))*prop(6,edge(1,9),-k(1)+p(1),0,pow(6))*prop(7,edge(3,2),k(3),0,pow(7))*prop(8,edge(1,10),k(1),0,pow(8))*prop(9,edge(4,2),-k(3)+p(1),0,pow(9))*prop(10,edge(6,10),-k(1)+k(2)+k(3),0,pow(10))*prop(11,edge(4,6),k(4),0,pow(11))*prop(12,edge(6,7),k(1)-k(2)-k(3)+k(4),0,pow(12))*prop(13,edge(5,9),k(1)-k(3)+k(4),0,pow(13))*prop(14,edge(3,8),k(2),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+p(1)",
            "-k(1)-k(3)+p(1)",
            "-k(1)-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P62b7d0ea55c4864e_e7",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(5,7),-k(5),0,pow(1))*prop(2,edge(7,8),-k(1)+k(2)+k(3)-k(4)-k(5),0,pow(2))*prop(3,edge(5,8),k(1)-k(3)+k(4)+k(5),0,pow(3))*prop(4,edge(4,2),k(1)-k(3)+k(4)+p(1),0,pow(4))*prop(5,edge(3,9),k(2)+k(3),0,pow(5))*prop(6,edge(1,10),k(1)+p(1),0,pow(6))*prop(7,edge(3,10),-k(3),0,pow(7))*prop(8,edge(1,9),-k(1),0,pow(8))*prop(9,edge(4,10),-k(1)+k(3)-p(1),0,pow(9))*prop(10,edge(6,9),k(1)-k(2)-k(3),0,pow(10))*prop(11,edge(4,6),-k(4),0,pow(11))*prop(12,edge(6,7),-k(1)+k(2)+k(3)-k(4),0,pow(12))*prop(13,edge(5,2),-k(1)+k(3)-k(4),0,pow(13))*prop(14,edge(3,8),-k(2),0,pow(14)))",
        isps: &[
            "-k(2)+p(1)",
            "-k(3)+p(1)",
            "-k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P62b7d0ea55c4864e_e9",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(5,7),-k(5),0,pow(1))*prop(2,edge(7,8),k(2)+k(3)-k(4)-k(5)-p(1),0,pow(2))*prop(3,edge(5,8),-k(3)+k(4)+k(5)+p(1),0,pow(3))*prop(4,edge(4,9),k(1)-k(3)+k(4)+p(1),0,pow(4))*prop(5,edge(3,2),k(2)+k(3),0,pow(5))*prop(6,edge(1,10),k(1)+p(1),0,pow(6))*prop(7,edge(1,9),-k(1),0,pow(7))*prop(8,edge(3,10),-k(3),0,pow(8))*prop(9,edge(4,10),-k(1)+k(3)-p(1),0,pow(9))*prop(10,edge(6,2),-k(2)-k(3)+p(1),0,pow(10))*prop(11,edge(4,6),-k(4),0,pow(11))*prop(12,edge(6,7),k(2)+k(3)-k(4)-p(1),0,pow(12))*prop(13,edge(5,9),k(3)-k(4)-p(1),0,pow(13))*prop(14,edge(3,8),-k(2),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(3)",
            "k(1)-k(5)",
            "-k(4)+p(1)",
            "-k(5)+p(1)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P62b7d0ea55c4864e_e11",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(6,7),k(5),0,pow(1))*prop(2,edge(7,8),k(4)+k(5)+p(1),0,pow(2))*prop(3,edge(6,8),-k(2)-k(4)-k(5)-p(1),0,pow(3))*prop(4,edge(5,9),-k(1)-k(2)-k(4)-p(1),0,pow(4))*prop(5,edge(4,2),-k(2)-k(3),0,pow(5))*prop(6,edge(3,10),-k(1)-k(2)-k(3)-p(1),0,pow(6))*prop(7,edge(3,9),k(1),0,pow(7))*prop(8,edge(4,10),k(3),0,pow(8))*prop(9,edge(3,2),k(2)+k(3)+p(1),0,pow(9))*prop(10,edge(5,10),k(1)+k(2)+p(1),0,pow(10))*prop(11,edge(5,1),k(4),0,pow(11))*prop(12,edge(1,7),k(4)+p(1),0,pow(12))*prop(13,edge(6,9),k(2)+k(4)+p(1),0,pow(13))*prop(14,edge(4,8),k(2),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(3)",
            "k(1)-k(5)",
            "k(2)+k(3)-k(4)+p(1)",
            "k(2)+k(3)-k(5)+p(1)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P62b7d0ea55c4864e_e13",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(6,2),-k(5),0,pow(1))*prop(2,edge(2,7),-k(5)-p(1),0,pow(2))*prop(3,edge(6,7),k(2)+k(5)+p(1),0,pow(3))*prop(4,edge(5,8),k(1)+k(2)+p(1),0,pow(4))*prop(5,edge(4,9),k(2)+k(3),0,pow(5))*prop(6,edge(3,10),k(1)+k(2)+k(3)-k(4)+p(1),0,pow(6))*prop(7,edge(3,8),-k(1),0,pow(7))*prop(8,edge(4,10),-k(3),0,pow(8))*prop(9,edge(3,9),-k(2)-k(3)+k(4)-p(1),0,pow(9))*prop(10,edge(5,10),-k(1)-k(2)+k(4)-p(1),0,pow(10))*prop(11,edge(1,9),-k(4)+p(1),0,pow(11))*prop(12,edge(5,1),-k(4),0,pow(12))*prop(13,edge(6,8),-k(2)-p(1),0,pow(13))*prop(14,edge(4,7),-k(2),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(3)",
            "k(1)-k(5)",
            "k(2)+k(3)-2*k(4)+p(1)",
            "k(2)+k(3)-k(4)-k(5)+p(1)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P62b7d0ea55c4864e_e14",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,7),-k(5),0,pow(1))*prop(2,edge(7,8),k(2)-k(5)-p(1),0,pow(2))*prop(3,edge(1,8),k(5)+p(1),0,pow(3))*prop(4,edge(5,2),k(1)+p(1),0,pow(4))*prop(5,edge(4,9),k(2)+k(3),0,pow(5))*prop(6,edge(3,10),k(1)+k(3)-k(4)+p(1),0,pow(6))*prop(7,edge(3,2),-k(1),0,pow(7))*prop(8,edge(4,10),-k(3),0,pow(8))*prop(9,edge(3,9),-k(3)+k(4)-p(1),0,pow(9))*prop(10,edge(5,10),-k(1)+k(4)-p(1),0,pow(10))*prop(11,edge(6,9),-k(2)-k(4)+p(1),0,pow(11))*prop(12,edge(5,6),-k(4),0,pow(12))*prop(13,edge(6,7),k(2)-p(1),0,pow(13))*prop(14,edge(4,8),-k(2),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(3)",
            "k(1)-k(5)",
            "k(3)-2*k(4)+p(1)",
            "k(3)-k(4)-k(5)+p(1)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P70d08bd9fbf8b598_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,10),-k(1)-k(2),0,pow(1))*prop(2,edge(1,7),-k(3)+p(1),0,pow(2))*prop(3,edge(7,2),-k(2)+p(1),0,pow(3))*prop(4,edge(4,6),k(4),0,pow(4))*prop(5,edge(5,6),k(1)+k(2)-k(3)-k(4),0,pow(5))*prop(6,edge(4,9),k(2)-k(3)-k(4)+k(5),0,pow(6))*prop(7,edge(5,9),-k(1)-k(2)+k(3)+k(4)-k(5),0,pow(7))*prop(8,edge(4,8),-k(2)+k(3)-k(5),0,pow(8))*prop(9,edge(5,8),k(5),0,pow(9))*prop(10,edge(1,10),k(3),0,pow(10))*prop(11,edge(3,2),k(2),0,pow(11))*prop(12,edge(6,10),k(1)+k(2)-k(3),0,pow(12))*prop(13,edge(3,9),k(1),0,pow(13))*prop(14,edge(7,8),k(2)-k(3),0,pow(14)))",
        isps: &[
            "k(1)+k(3)-p(1)",
            "k(1)-k(4)",
            "k(2)-k(4)",
            "k(2)-k(5)",
            "-k(3)-k(4)+p(1)",
            "-k(3)-k(5)+p(1)",
        ],
    },
    PFamilyData {
        name: "P70d08bd9fbf8b598_e2",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,10),-k(2)-k(3),0,pow(1))*prop(2,edge(3,7),k(2),0,pow(2))*prop(3,edge(7,10),-k(1)+k(2)+k(3),0,pow(3))*prop(4,edge(4,6),k(4),0,pow(4))*prop(5,edge(5,6),-k(3)-k(4)+p(1),0,pow(5))*prop(6,edge(4,9),k(1)-k(3)-k(4)+k(5),0,pow(6))*prop(7,edge(5,9),k(3)+k(4)-k(5)-p(1),0,pow(7))*prop(8,edge(4,8),-k(1)+k(3)-k(5),0,pow(8))*prop(9,edge(5,8),k(5),0,pow(9))*prop(10,edge(3,2),k(3),0,pow(10))*prop(11,edge(1,10),k(1),0,pow(11))*prop(12,edge(6,2),-k(3)+p(1),0,pow(12))*prop(13,edge(1,9),-k(1)+p(1),0,pow(13))*prop(14,edge(7,8),k(1)-k(3),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+p(1)",
            "-k(1)-k(4)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(4)",
            "k(2)-k(5)",
        ],
    },
    PFamilyData {
        name: "P70d08bd9fbf8b598_e3",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,9),k(3)+p(1),0,pow(1))*prop(2,edge(3,10),k(1)+k(2),0,pow(2))*prop(3,edge(2,9),k(2)-k(3)-p(1),0,pow(3))*prop(4,edge(4,6),-k(4),0,pow(4))*prop(5,edge(5,6),-k(1)-k(2)+k(3)+k(4),0,pow(5))*prop(6,edge(4,8),-k(2)+k(3)+k(4)-k(5),0,pow(6))*prop(7,edge(5,8),k(1)+k(2)-k(3)-k(4)+k(5),0,pow(7))*prop(8,edge(4,7),k(2)-k(3)+k(5),0,pow(8))*prop(9,edge(5,7),-k(5),0,pow(9))*prop(10,edge(1,10),-k(3),0,pow(10))*prop(11,edge(3,9),-k(2),0,pow(11))*prop(12,edge(6,10),-k(1)-k(2)+k(3),0,pow(12))*prop(13,edge(3,8),-k(1),0,pow(13))*prop(14,edge(2,7),-k(2)+k(3),0,pow(14)))",
        isps: &[
            "k(1)-p(1)",
            "k(1)-k(4)",
            "k(2)-k(4)",
            "k(2)-k(5)",
            "-k(4)+p(1)",
            "-k(5)+p(1)",
        ],
    },
    PFamilyData {
        name: "P70d08bd9fbf8b598_e5",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(4,9),k(3)+k(4),0,pow(1))*prop(2,edge(3,10),k(1)+k(2),0,pow(2))*prop(3,edge(4,6),-k(3),0,pow(3))*prop(4,edge(6,9),k(2)-k(3)-k(4),0,pow(4))*prop(5,edge(5,2),-k(1)-k(2)+k(4)+p(1),0,pow(5))*prop(6,edge(1,8),-k(2)+k(4)-k(5)+p(1),0,pow(6))*prop(7,edge(5,8),k(1)+k(2)-k(4)+k(5)-p(1),0,pow(7))*prop(8,edge(1,7),k(2)-k(4)+k(5),0,pow(8))*prop(9,edge(5,7),-k(5),0,pow(9))*prop(10,edge(4,10),-k(4),0,pow(10))*prop(11,edge(3,9),-k(2),0,pow(11))*prop(12,edge(2,10),-k(1)-k(2)+k(4),0,pow(12))*prop(13,edge(3,8),-k(1),0,pow(13))*prop(14,edge(6,7),-k(2)+k(4),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-p(1)",
            "k(2)-p(1)",
            "k(2)-k(5)",
            "k(3)-p(1)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P70d08bd9fbf8b598_e9",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(4,9),-k(2)-k(3),0,pow(1))*prop(2,edge(3,10),-k(1)-k(3)+k(5)-p(1),0,pow(2))*prop(3,edge(4,7),k(2),0,pow(3))*prop(4,edge(7,9),k(2)+k(5)-p(1),0,pow(4))*prop(5,edge(1,6),k(4),0,pow(5))*prop(6,edge(5,6),k(1)-k(4)-k(5)+p(1),0,pow(6))*prop(7,edge(1,8),-k(4)+p(1),0,pow(7))*prop(8,edge(5,8),-k(1)+k(4)-p(1),0,pow(8))*prop(9,edge(5,2),k(5),0,pow(9))*prop(10,edge(4,10),k(3),0,pow(10))*prop(11,edge(3,9),k(3)-k(5)+p(1),0,pow(11))*prop(12,edge(6,10),k(1)-k(5)+p(1),0,pow(12))*prop(13,edge(3,8),k(1),0,pow(13))*prop(14,edge(7,2),-k(5)+p(1),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(3)-k(4)-k(5)+p(1)",
            "k(3)-2*k(5)+p(1)",
            "k(2)-k(4)",
            "k(2)-k(5)",
        ],
    },
    PFamilyData {
        name: "P70d08bd9fbf8b598_e11",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,10),k(3)+p(1),0,pow(1))*prop(2,edge(3,2),k(1)+k(2),0,pow(2))*prop(3,edge(1,7),-k(3),0,pow(3))*prop(4,edge(7,10),k(2)-k(3)-p(1),0,pow(4))*prop(5,edge(4,6),-k(4),0,pow(5))*prop(6,edge(5,6),-k(1)-k(2)+k(4)+p(1),0,pow(6))*prop(7,edge(4,9),-k(2)+k(4)-k(5)+p(1),0,pow(7))*prop(8,edge(5,9),k(1)+k(2)-k(4)+k(5)-p(1),0,pow(8))*prop(9,edge(4,8),k(2)+k(5)-p(1),0,pow(9))*prop(10,edge(5,8),-k(5),0,pow(10))*prop(11,edge(3,10),-k(2),0,pow(11))*prop(12,edge(6,2),-k(1)-k(2)+p(1),0,pow(12))*prop(13,edge(3,9),-k(1),0,pow(13))*prop(14,edge(7,8),-k(2)+p(1),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(2)-k(4)",
            "k(2)-k(5)",
            "k(3)-k(4)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P70d08bd9fbf8b598_e13",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(4,10),k(2)+k(3),0,pow(1))*prop(2,edge(3,2),k(3)+p(1),0,pow(2))*prop(3,edge(4,7),-k(2),0,pow(3))*prop(4,edge(7,10),k(1)-k(2)-k(3),0,pow(4))*prop(5,edge(5,1),-k(4),0,pow(5))*prop(6,edge(6,1),k(4)-p(1),0,pow(6))*prop(7,edge(5,9),-k(1)+k(3)+k(4)-k(5),0,pow(7))*prop(8,edge(6,9),-k(4)+k(5)+p(1),0,pow(8))*prop(9,edge(5,8),k(1)-k(3)+k(5),0,pow(9))*prop(10,edge(6,8),-k(5),0,pow(10))*prop(11,edge(4,2),-k(3),0,pow(11))*prop(12,edge(3,10),-k(1),0,pow(12))*prop(13,edge(3,9),k(1)-k(3)-p(1),0,pow(13))*prop(14,edge(7,8),-k(1)+k(3),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+k(3)+p(1)",
            "-k(1)+k(3)-k(4)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(4)",
            "k(2)-k(5)",
        ],
    },
    PFamilyData {
        name: "P70d08bd9fbf8b598_e15",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(4,9),k(2)+k(3),0,pow(1))*prop(2,edge(3,10),k(1)+k(3)+p(1),0,pow(2))*prop(3,edge(4,1),-k(2),0,pow(3))*prop(4,edge(1,9),-k(2)+p(1),0,pow(4))*prop(5,edge(5,7),-k(4),0,pow(5))*prop(6,edge(6,7),-k(1)+k(4)-p(1),0,pow(6))*prop(7,edge(5,8),k(4)-k(5)-p(1),0,pow(7))*prop(8,edge(6,8),k(1)-k(4)+k(5)+p(1),0,pow(8))*prop(9,edge(5,2),k(5)+p(1),0,pow(9))*prop(10,edge(6,2),-k(5),0,pow(10))*prop(11,edge(4,10),-k(3),0,pow(11))*prop(12,edge(3,9),-k(3)-p(1),0,pow(12))*prop(13,edge(7,10),-k(1)-p(1),0,pow(13))*prop(14,edge(3,8),-k(1),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(3)-k(4)+p(1)",
            "k(3)-k(5)+p(1)",
            "k(2)-k(4)",
            "k(2)-k(5)",
        ],
    },
    PFamilyData {
        name: "P91b4725a2debf5da_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,8),-k(2)-k(3),0,pow(1))*prop(2,edge(4,10),-k(1)-k(4)-k(5),0,pow(2))*prop(3,edge(9,2),-k(3)+p(1),0,pow(3))*prop(4,edge(1,9),-k(1)+p(1),0,pow(4))*prop(5,edge(3,7),k(2),0,pow(5))*prop(6,edge(6,10),k(4)+k(5),0,pow(6))*prop(7,edge(7,8),-k(1)+k(2)+k(3)-k(5),0,pow(7))*prop(8,edge(4,6),k(4),0,pow(8))*prop(9,edge(5,9),k(1)-k(3),0,pow(9))*prop(10,edge(5,7),-k(1)+k(3)-k(5),0,pow(10))*prop(11,edge(5,6),k(5),0,pow(11))*prop(12,edge(3,2),k(3),0,pow(12))*prop(13,edge(1,10),k(1),0,pow(13))*prop(14,edge(4,8),k(1)+k(5),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+p(1)",
            "-k(1)-k(4)+p(1)",
            "-k(1)-k(5)+p(1)",
            "k(1)-k(2)",
            "k(2)-k(4)",
            "k(3)-k(4)",
        ],
    },
    PFamilyData {
        name: "P91b4725a2debf5da_e4",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,2),k(3)+p(1),0,pow(1))*prop(2,edge(4,9),k(2)+k(3),0,pow(2))*prop(3,edge(5,10),k(1)+k(4)+k(5),0,pow(3))*prop(4,edge(3,1),k(1)-k(3)-p(1),0,pow(4))*prop(5,edge(4,8),-k(2),0,pow(5))*prop(6,edge(7,10),-k(4)-k(5),0,pow(6))*prop(7,edge(8,9),k(1)-k(2)-k(3)+k(5),0,pow(7))*prop(8,edge(5,7),-k(4),0,pow(8))*prop(9,edge(6,1),-k(1)+k(3),0,pow(9))*prop(10,edge(6,8),k(1)-k(3)+k(5),0,pow(10))*prop(11,edge(6,7),-k(5),0,pow(11))*prop(12,edge(4,2),-k(3),0,pow(12))*prop(13,edge(3,10),-k(1),0,pow(13))*prop(14,edge(5,9),-k(1)-k(5),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+k(3)+p(1)",
            "-k(1)+k(3)-k(4)+p(1)",
            "-k(1)+k(3)-k(5)+p(1)",
            "k(1)-k(2)",
            "k(2)-k(4)",
            "k(3)-k(4)",
        ],
    },
    PFamilyData {
        name: "P91b4725a2debf5da_e10",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,10),k(1)+k(3)+p(1),0,pow(1))*prop(2,edge(4,8),k(2)+k(3),0,pow(2))*prop(3,edge(5,9),k(3)+k(4)+k(5)+p(1),0,pow(3))*prop(4,edge(2,10),-k(1)-p(1),0,pow(4))*prop(5,edge(3,2),-k(1),0,pow(5))*prop(6,edge(4,7),-k(2),0,pow(6))*prop(7,edge(6,9),-k(4)-k(5),0,pow(7))*prop(8,edge(7,8),-k(2)+k(5)+p(1),0,pow(8))*prop(9,edge(5,6),-k(4),0,pow(9))*prop(10,edge(1,7),k(5)+p(1),0,pow(10))*prop(11,edge(1,6),-k(5),0,pow(11))*prop(12,edge(4,10),-k(3),0,pow(12))*prop(13,edge(3,9),-k(3)-p(1),0,pow(13))*prop(14,edge(5,8),-k(3)-k(5)-p(1),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "-k(2)+k(3)+p(1)",
            "k(2)-k(4)",
            "k(3)-k(4)",
        ],
    },
    PFamilyData {
        name: "P91b4725a2debf5da_e13",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,2),k(1)+k(2),0,pow(1))*prop(2,edge(1,8),k(3)+p(1),0,pow(2))*prop(3,edge(4,10),k(2)+k(4)+k(5),0,pow(3))*prop(4,edge(9,2),-k(1)-k(2)+p(1),0,pow(4))*prop(5,edge(3,9),-k(1),0,pow(5))*prop(6,edge(1,7),-k(3),0,pow(6))*prop(7,edge(6,10),-k(4)-k(5),0,pow(7))*prop(8,edge(7,8),k(2)-k(3)+k(5)-p(1),0,pow(8))*prop(9,edge(4,6),-k(4),0,pow(9))*prop(10,edge(5,9),-k(2)+p(1),0,pow(10))*prop(11,edge(5,7),k(2)+k(5)-p(1),0,pow(11))*prop(12,edge(5,6),-k(5),0,pow(12))*prop(13,edge(3,10),-k(2),0,pow(13))*prop(14,edge(4,8),-k(2)-k(5),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(3)",
            "k(3)-k(4)",
            "-k(4)+p(1)",
        ],
    },
    PFamilyData {
        name: "P94d07569bd0c1afa_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,10),-k(3),0,pow(1))*prop(2,edge(5,8),-k(5),0,pow(2))*prop(3,edge(4,6),-k(4),0,pow(3))*prop(4,edge(7,9),k(1)-k(2)-k(3)+k(4)-k(5)+p(1),0,pow(4))*prop(5,edge(5,6),-k(2)-k(3)+k(4)+p(1),0,pow(5))*prop(6,edge(5,9),k(2)+k(3)-k(4)+k(5)-p(1),0,pow(6))*prop(7,edge(7,8),-k(1)+k(3)-k(4)+k(5)-p(1),0,pow(7))*prop(8,edge(4,8),k(1)-k(3)+k(4)+p(1),0,pow(8))*prop(9,edge(3,2),k(2)+k(3),0,pow(9))*prop(10,edge(1,10),k(1)+p(1),0,pow(10))*prop(11,edge(6,2),-k(2)-k(3)+p(1),0,pow(11))*prop(12,edge(1,9),-k(1),0,pow(12))*prop(13,edge(3,7),-k(2),0,pow(13))*prop(14,edge(4,10),-k(1)+k(3)-p(1),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(3)",
            "k(1)-k(4)",
            "-k(4)+p(1)",
            "-k(5)+p(1)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P94d07569bd0c1afa_e3",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,9),-k(2),0,pow(1))*prop(2,edge(4,10),-k(4),0,pow(2))*prop(3,edge(5,6),-k(5),0,pow(3))*prop(4,edge(7,8),k(1)+k(2)-k(3)-k(4)+k(5)-p(1),0,pow(4))*prop(5,edge(1,6),k(2)-k(3)-k(4)+k(5),0,pow(5))*prop(6,edge(1,8),-k(2)+k(3)+k(4)-k(5)+p(1),0,pow(6))*prop(7,edge(7,2),-k(1)-k(2)+k(4)-k(5)+p(1),0,pow(7))*prop(8,edge(5,2),k(1)+k(2)-k(4)+k(5),0,pow(8))*prop(9,edge(4,9),k(3)+k(4),0,pow(9))*prop(10,edge(3,10),k(1)+k(2),0,pow(10))*prop(11,edge(6,9),k(2)-k(3)-k(4),0,pow(11))*prop(12,edge(3,8),-k(1),0,pow(12))*prop(13,edge(4,7),-k(3),0,pow(13))*prop(14,edge(5,10),-k(1)-k(2)+k(4),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(5)",
            "k(2)-p(1)",
            "k(4)-p(1)",
        ],
    },
    PFamilyData {
        name: "P94d07569bd0c1afa_e4",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,9),-k(2),0,pow(1))*prop(2,edge(4,10),-k(4),0,pow(2))*prop(3,edge(5,7),-k(5),0,pow(3))*prop(4,edge(6,8),k(1)+k(2)-k(3)-k(4)-k(5)+p(1),0,pow(4))*prop(5,edge(5,2),k(2)-k(3)-k(4)+p(1),0,pow(5))*prop(6,edge(5,8),-k(2)+k(3)+k(4)+k(5)-p(1),0,pow(6))*prop(7,edge(6,7),-k(1)-k(2)+k(4)+k(5)-p(1),0,pow(7))*prop(8,edge(1,7),k(1)+k(2)-k(4)+p(1),0,pow(8))*prop(9,edge(4,9),k(3)+k(4),0,pow(9))*prop(10,edge(3,10),k(1)+k(2),0,pow(10))*prop(11,edge(2,9),k(2)-k(3)-k(4),0,pow(11))*prop(12,edge(3,8),-k(1),0,pow(12))*prop(13,edge(4,6),-k(3),0,pow(13))*prop(14,edge(1,10),-k(1)-k(2)+k(4),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(1)-p(1)",
            "k(2)-p(1)",
            "k(2)-k(5)",
            "k(4)-k(5)",
        ],
    },
    PFamilyData {
        name: "P94d07569bd0c1afa_e6",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,9),k(2)+k(3)-k(4)+p(1),0,pow(1))*prop(2,edge(4,10),k(3),0,pow(2))*prop(3,edge(1,7),k(5),0,pow(3))*prop(4,edge(5,2),k(4),0,pow(4))*prop(5,edge(6,8),-k(1)+k(5)-p(1),0,pow(5))*prop(6,edge(1,8),-k(5)+p(1),0,pow(6))*prop(7,edge(6,7),k(1)+k(2)-k(5)+p(1),0,pow(7))*prop(8,edge(5,7),-k(1)-k(2)-p(1),0,pow(8))*prop(9,edge(4,9),-k(2)-k(3),0,pow(9))*prop(10,edge(3,10),-k(1)-k(2)-k(3)+k(4)-p(1),0,pow(10))*prop(11,edge(2,9),k(4)-p(1),0,pow(11))*prop(12,edge(3,8),k(1),0,pow(12))*prop(13,edge(4,6),k(2),0,pow(13))*prop(14,edge(5,10),k(1)+k(2)-k(4)+p(1),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(2)+k(3)-2*k(4)+p(1)",
            "k(2)+k(3)-k(4)-k(5)+p(1)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P94d07569bd0c1afa_e10",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,2),k(2),0,pow(1))*prop(2,edge(1,10),k(3),0,pow(2))*prop(3,edge(5,8),k(5),0,pow(3))*prop(4,edge(4,6),k(4),0,pow(4))*prop(5,edge(7,9),-k(1)-k(2)-k(4)+k(5)+p(1),0,pow(5))*prop(6,edge(5,6),-k(2)-k(4)+p(1),0,pow(6))*prop(7,edge(5,9),k(2)+k(4)-k(5)-p(1),0,pow(7))*prop(8,edge(7,8),k(1)+k(2)-k(3)+k(4)-k(5),0,pow(8))*prop(9,edge(4,8),-k(1)-k(2)+k(3)-k(4),0,pow(9))*prop(10,edge(3,10),-k(1)-k(2),0,pow(10))*prop(11,edge(6,2),-k(2)+p(1),0,pow(11))*prop(12,edge(3,9),k(1),0,pow(12))*prop(13,edge(1,7),-k(3)+p(1),0,pow(13))*prop(14,edge(4,10),k(1)+k(2)-k(3),0,pow(14)))",
        isps: &[
            "k(1)+k(3)-p(1)",
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(2)-k(4)",
            "k(2)-k(5)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "P94d07569bd0c1afa_e12",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(3,2),k(2)+k(3)+p(1),0,pow(1))*prop(2,edge(4,10),k(3),0,pow(2))*prop(3,edge(6,8),k(5),0,pow(3))*prop(4,edge(5,1),k(4),0,pow(4))*prop(5,edge(7,9),-k(1)-k(4)+k(5)-p(1),0,pow(5))*prop(6,edge(6,1),-k(4)-p(1),0,pow(6))*prop(7,edge(6,9),k(4)-k(5)+p(1),0,pow(7))*prop(8,edge(7,8),k(1)+k(2)+k(4)-k(5)+p(1),0,pow(8))*prop(9,edge(5,8),-k(1)-k(2)-k(4)-p(1),0,pow(9))*prop(10,edge(4,2),-k(2)-k(3),0,pow(10))*prop(11,edge(3,10),-k(1)-k(2)-k(3)-p(1),0,pow(11))*prop(12,edge(3,9),k(1),0,pow(12))*prop(13,edge(4,7),k(2),0,pow(13))*prop(14,edge(5,10),k(1)+k(2)+p(1),0,pow(14)))",
        isps: &[
            "k(1)-k(2)",
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(2)+k(3)-k(4)+p(1)",
            "k(2)+k(3)-k(5)+p(1)",
            "k(3)-k(5)",
        ],
    },
    PFamilyData {
        name: "Pbc09329a50dbf2f3_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(6,2),k(5),0,pow(1))*prop(2,edge(2,8),k(5)-p(1),0,pow(2))*prop(3,edge(1,10),k(4)+p(1),0,pow(3))*prop(4,edge(5,1),k(4),0,pow(4))*prop(5,edge(4,6),-k(2)-k(3),0,pow(5))*prop(6,edge(7,8),k(1)-k(3)-k(4)-k(5),0,pow(6))*prop(7,edge(6,9),-k(2)-k(3)-k(5),0,pow(7))*prop(8,edge(3,8),-k(1)+k(3)+k(4)+p(1),0,pow(8))*prop(9,edge(4,7),k(2),0,pow(9))*prop(10,edge(3,10),-k(3)-k(4)-p(1),0,pow(10))*prop(11,edge(5,9),-k(1)+k(2)+k(3)+k(5),0,pow(11))*prop(12,edge(4,10),k(3),0,pow(12))*prop(13,edge(5,7),k(1)-k(2)-k(3)-k(4)-k(5),0,pow(13))*prop(14,edge(3,9),k(1),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+k(3)+k(4)+p(1)",
            "-k(1)+k(4)+p(1)",
            "-k(1)+k(3)+p(1)",
            "k(1)-k(2)",
            "k(1)-k(4)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "Pcf742ca25d7a22c0_e1",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(4,8),k(1)+k(2)+k(4)-p(1),0,pow(1))*prop(2,edge(3,2),k(1)+k(2),0,pow(2))*prop(3,edge(4,6),-k(4),0,pow(3))*prop(4,edge(1,10),k(3)+p(1),0,pow(4))*prop(5,edge(5,8),-k(5),0,pow(5))*prop(6,edge(3,10),-k(2),0,pow(6))*prop(7,edge(5,6),-k(2)+k(3)+k(5)+p(1),0,pow(7))*prop(8,edge(1,7),-k(3),0,pow(8))*prop(9,edge(7,8),-k(1)-k(2)-k(4)+k(5)+p(1),0,pow(9))*prop(10,edge(3,9),-k(1),0,pow(10))*prop(11,edge(6,9),-k(2)+k(3)-k(4)+k(5)+p(1),0,pow(11))*prop(12,edge(7,9),k(1)+k(2)-k(3)+k(4)-k(5)-p(1),0,pow(12))*prop(13,edge(4,2),-k(1)-k(2)+p(1),0,pow(13))*prop(14,edge(5,10),k(2)-k(3)-p(1),0,pow(14)))",
        isps: &[
            "k(1)-k(3)",
            "k(1)-p(1)",
            "k(1)-k(4)",
            "k(2)-k(4)",
            "k(2)-k(5)",
            "k(3)-k(4)",
        ],
    },
    PFamilyData {
        name: "Pcf742ca25d7a22c0_e9",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(1,10),-k(3),0,pow(1))*prop(2,edge(4,7),k(1)+k(2)-k(3)+k(4),0,pow(2))*prop(3,edge(3,10),k(1)+k(2),0,pow(3))*prop(4,edge(4,6),-k(4),0,pow(4))*prop(5,edge(1,9),k(3)+p(1),0,pow(5))*prop(6,edge(5,7),-k(5),0,pow(6))*prop(7,edge(3,9),-k(2),0,pow(7))*prop(8,edge(5,6),-k(2)+k(3)+k(5)+p(1),0,pow(8))*prop(9,edge(2,7),-k(1)-k(2)+k(3)-k(4)+k(5),0,pow(9))*prop(10,edge(3,8),-k(1),0,pow(10))*prop(11,edge(6,8),-k(2)+k(3)-k(4)+k(5)+p(1),0,pow(11))*prop(12,edge(2,8),k(1)+k(2)-k(3)+k(4)-k(5)-p(1),0,pow(12))*prop(13,edge(4,10),-k(1)-k(2)+k(3),0,pow(13))*prop(14,edge(5,9),k(2)-k(3)-p(1),0,pow(14)))",
        isps: &[
            "k(1)-p(1)",
            "k(1)-k(3)",
            "k(1)-k(4)",
            "k(2)-k(4)",
            "k(2)-k(5)",
            "-k(4)+p(1)",
        ],
    },
    PFamilyData {
        name: "Pcf742ca25d7a22c0_e13",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(4,10),k(3),0,pow(1))*prop(2,edge(5,8),-k(2)-k(5)-p(1),0,pow(2))*prop(3,edge(3,10),-k(2)-k(3)+k(4)-k(5)-p(1),0,pow(3))*prop(4,edge(5,7),k(4),0,pow(4))*prop(5,edge(4,9),-k(2)-k(3),0,pow(5))*prop(6,edge(6,8),k(5),0,pow(6))*prop(7,edge(3,9),k(1),0,pow(7))*prop(8,edge(6,7),k(1)-k(2)-k(3)-k(5),0,pow(8))*prop(9,edge(4,1),k(2),0,pow(9))*prop(10,edge(1,8),k(2)+p(1),0,pow(10))*prop(11,edge(3,2),-k(1)+k(2)+k(3)-k(4)+k(5)+p(1),0,pow(11))*prop(12,edge(7,2),k(1)-k(2)-k(3)+k(4)-k(5),0,pow(12))*prop(13,edge(5,10),k(2)-k(4)+k(5)+p(1),0,pow(13))*prop(14,edge(6,9),-k(1)+k(2)+k(3),0,pow(14)))",
        isps: &[
            "-k(1)+k(3)-k(4)+k(5)+p(1)",
            "-k(1)+k(2)-k(4)+k(5)+p(1)",
            "-k(1)+k(2)+k(3)-2*k(4)+k(5)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(4)",
        ],
    },
    PFamilyData {
        name: "Pcf742ca25d7a22c0_e14",
        loops: 5,
        forcer_topology: None,
        vacuum_parent: "6L, RustRed p-families-5L.v1",
        lines: "topo(prop(1,edge(4,2),-k(3),0,pow(1))*prop(2,edge(1,8),k(4)+p(1),0,pow(2))*prop(3,edge(3,2),k(3)+p(1),0,pow(3))*prop(4,edge(1,6),-k(4),0,pow(4))*prop(5,edge(4,10),k(2)+k(3),0,pow(5))*prop(6,edge(5,8),-k(5),0,pow(6))*prop(7,edge(3,10),-k(1),0,pow(7))*prop(8,edge(5,6),-k(1)+k(2)+k(3)+k(5),0,pow(8))*prop(9,edge(4,7),-k(2),0,pow(9))*prop(10,edge(7,8),-k(4)+k(5)-p(1),0,pow(10))*prop(11,edge(3,9),k(1)-k(3)-p(1),0,pow(11))*prop(12,edge(6,9),-k(1)+k(2)+k(3)-k(4)+k(5),0,pow(12))*prop(13,edge(7,9),-k(2)+k(4)-k(5)+p(1),0,pow(13))*prop(14,edge(5,10),k(1)-k(2)-k(3),0,pow(14)))",
        isps: &[
            "-k(1)-k(2)+k(3)+p(1)",
            "-k(1)+p(1)",
            "-k(1)+k(3)-k(4)+p(1)",
            "k(1)-k(4)",
            "k(1)-k(5)",
            "k(2)-k(4)",
        ],
    },
];

impl PFamilyData {
    /// Number of lines (propagators) of the family: `3L - 1`.
    pub(crate) fn line_count(&self) -> usize {
        3 * self.loops - 1
    }
}

/// `vakint::PG(x1,x2)`: Forcer's `GschemeConstants(x1,x2)`,
/// `(1+x1+x2)·G(1+x1ε, 1+x2ε)/(ε·G(1,1))`.
pub(crate) fn pg_symbol() -> Symbol {
    S.pg
}

/// `vakint::PMaster(name)`: Forcer's `Master(name)`, in the G-scheme.
pub(crate) fn p_master_symbol() -> Symbol {
    S.p_master
}

/// `vakint::PResidual(node, k_1, ..., k_n)` (t162-export): a residual terminal
/// of the RustRed p library that no basis map evaluates, kept as a symbol: a
/// boxed node's terminal (an unknown integral) or a five-loop LP master, with
/// its key in the slots of its owner presentation. The finalizer resolves it
/// through the p master catalogue (`master_catalogue::PMasterSource::
/// resolve_terminals`): `Retain` keeps it; `Symbolic` and `Numerical` need a
/// master map row and refuse otherwise (`PMasterCatalogueError::NoCatalogue`,
/// `UnmappedTerminals`).
pub(crate) fn p_residual_symbol() -> Symbol {
    vk_symbol!("PResidual")
}

/// `vakint::PGamma(m) = Γ(1+mε)` for a nonzero integer `m`, raised to integer
/// powers: the Gamma tags of the RustRed p reduction (M2 plan, convention C4).
/// `Retain` keeps it symbolic; `Symbolic` and `Numerical` expand it exactly to
/// any depth (`laurent::expand`).
pub(crate) fn p_gamma_symbol() -> Symbol {
    S.p_gamma
}

/// The user's external head `p(i)` and the sign `σ` of `external = σ·p(i)`.
pub(crate) fn external_head(external: &Atom) -> Result<(Atom, i64), VakintError> {
    let invalid = || {
        VakintError::InvalidIntegralFormat(format!(
            "p-integral: the external momentum must be ±p(i), not {external}"
        ))
    };
    match external.as_view() {
        AtomView::Fun(head) if head.get_symbol() == S.p && head.get_nargs() == 1 => {
            Ok((external.clone(), 1))
        }
        AtomView::Mul(_) => {
            let head = -external;
            match head.as_view() {
                AtomView::Fun(f) if f.get_symbol() == S.p && f.get_nargs() == 1 => Ok((head, -1)),
                _ => Err(invalid()),
            }
        }
        _ => Err(invalid()),
    }
}

/// The p-integral part of a matching witness.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct PropagatorWitness {
    /// Index into [`P_FAMILIES`].
    pub family: usize,
    /// The user's external momentum head `p(i)`.
    pub external: Atom,
    /// The canonical `p(1)` is `sign * external`.
    pub sign: i8,
    /// The matched power of every canonical line, in canonical order
    /// (0 for pinched lines, all >= 0): the `powers` of the backend contract.
    pub powers: Vec<i64>,
}

impl PropagatorWitness {
    pub(crate) fn family(&self) -> &'static PFamilyData {
        &P_FAMILIES[self.family]
    }

    /// The canonical `p(1)` written in the user head, `sign·p(i)`: the
    /// `external` argument of the backend contract.
    pub(crate) fn canonical_external(&self) -> Atom {
        Atom::num(self.sign as i64) * &self.external
    }
}

/// The input of a p-integral backend (`reduce_p`, section 5), read off a
/// matched term: independent of [`ReplacementRules`] beyond this accessor.
#[allow(dead_code)]
#[derive(Clone, Debug)]
pub(crate) struct PropagatorRequest<'a> {
    pub family: &'static PFamilyData,
    /// Canonical line order; 0 = pinched, all >= 0.
    pub powers: &'a [i64],
    /// A scalar polynomial in the canonical `k(j)` and the user head.
    pub canonical_numerator: AtomView<'a>,
    /// The canonical `p(1)` written in the user head, `σ·p(i)`.
    pub external: Atom,
}

impl ReplacementRules {
    /// The backend input of a matched p-integral term whose numerator has
    /// been canonicalized; `None` for a vacuum match.
    pub(crate) fn propagator_request<'a>(
        &'a self,
        canonical_numerator: AtomView<'a>,
    ) -> Option<PropagatorRequest<'a>> {
        self.propagator.as_ref().map(|witness| PropagatorRequest {
            family: witness.family(),
            powers: &witness.powers,
            canonical_numerator,
            external: witness.canonical_external(),
        })
    }
}

/// The backend-independent result of one homogeneous p-integral contribution.
///
/// The vakint value is
/// `[F·i·π^(d/2)·ε·G(1,1)]^L · (Q²)^scale_power · (Q²/μ²)^(-Lε) · (μ²)^(-Lε) · reduced`
/// with `Q² = -dot(p(i),p(i))`, the configured per-loop normalization `F`,
/// `G(1,1) = Γ(ε)Γ(1-ε)²/Γ(2-2ε)` and `reduced` exact in `ε`, written in the
/// common p-master basis (`PMaster(name)` and products of `PG(x1,x2)`).
///
/// With a `spectator` (RustRed values of [`crate::rustred_evaluation::p_integral::reduce_requests_factored`])
/// the reduced value is `reduced · spectator`: `reduced` holds the masters and
/// their coefficients, `spectator` the channel coefficient (tensor projector
/// factors, poles of integrated insertions, powers of the external square).
#[allow(dead_code)]
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ReducedPropagatorValue {
    pub scale_power: i64,
    pub reduced: Atom,
    pub spectator: Option<Atom>,
}

impl ReducedPropagatorValue {
    /// The reduced value, `reduced · spectator` with a spectator.
    #[allow(dead_code)]
    pub(crate) fn value(&self) -> std::borrow::Cow<'_, Atom> {
        match &self.spectator {
            Some(spectator) => std::borrow::Cow::Owned(&self.reduced * spectator),
            None => std::borrow::Cow::Borrowed(&self.reduced),
        }
    }
}

/// Options of the Forcer backend (`EvaluationMethod::Forcer`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ForcerOptions {
    /// How masters are represented, exactly as for RustRed: identical modes
    /// make both backends' results directly comparable.
    pub master_mode: RustRedMasterMode,
}

impl std::fmt::Display for ForcerOptions {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "master_mode={}", self.master_mode)
    }
}

/// A [`P_FAMILIES`] entry with its canonical lines parsed.
#[derive(Debug)]
pub(crate) struct PFamily {
    pub index: usize,
    pub data: &'static PFamilyData,
    /// The canonical lines in id order (`power` is a placeholder 1).
    pub lines: Vec<PLine>,
}

/// The parsed registry, in [`P_FAMILIES`] order.
pub(crate) fn families() -> &'static [PFamily] {
    static FAMILIES: OnceLock<Vec<PFamily>> = OnceLock::new();
    FAMILIES.get_or_init(|| {
        crate::Vakint::initialize_vakint_symbols();
        P_FAMILIES
            .iter()
            .enumerate()
            .map(|(index, data)| {
                let expression = vk_parse!(data.lines).expect("registry long forms parse");
                let lines = (1..)
                    .map_while(|id| {
                        get_prop_with_id(expression.as_view(), id).map(|prop| (id, prop))
                    })
                    .map(|(id, prop)| {
                        let node = |name: &str| {
                            get_integer_from_atom(prop[&vk_symbol!(name)].as_view())
                                .expect("registry vertices are integers")
                        };
                        PLine {
                            id: id as i64,
                            ends: (node("nl_"), node("nr_")),
                            momentum: prop[&S.q_].clone(),
                            power: 1,
                        }
                    })
                    .collect();
                PFamily { index, data, lines }
            })
            .collect()
    })
}

impl PFamily {
    /// `NAME(p(1), pow(1), ..., pow(N))`.
    fn short_expression(&self) -> Atom {
        let mut short =
            symbolica::atom::FunctionBuilder::new(vk_symbol!(self.data.name)).add_arg(S.p.call(1));
        for line in &self.lines {
            short = short.add_arg(S.pow.call(line.id));
        }
        short.finish()
    }
}

/// Section 1: an integral is a p-integral iff some prop momentum contains an
/// external head `p(_)` or its short-form head is a p-family name. The Atom
/// stays self-describing: vacuum matching rejects `p` in prop momenta.
pub fn infer_kind(integral: AtomView) -> Result<IntegralKind, VakintError> {
    let _stage = StageSpan::new("p_integral.kind_inference");
    Ok(if input::mentions_external_momentum(integral) {
        IntegralKind::Propagator
    } else {
        IntegralKind::Vacuum
    })
}

impl Integral {
    /// The registry entry of one p-family: its long form with `pow(n)` slots,
    /// mass `0` and `p(1)` (section 2). It is only ever reached through the
    /// p-integral catalogue, never through the vacuum pattern matchers.
    pub(crate) fn new_propagator(family: &PFamilyData) -> Result<Integral, VakintError> {
        let parsed = families()
            .iter()
            .find(|parsed| parsed.data.name == family.name)
            .ok_or_else(|| invalid(format!("{} is not a registered family", family.name)))?;
        let canonical = vk_parse!(family.lines).map_err(VakintError::SymbolicaError)?;
        let n_props = parsed.lines.len();
        let unmatchable = FullPattern {
            pattern: vk_parse!("topo(props_)").unwrap().to_pattern(),
            conditions: Default::default(),
            match_settings: Default::default(),
        };
        Ok(Integral {
            name: family.name.into(),
            n_loops: family.loops,
            n_props,
            generic_pattern: unmatchable.clone(),
            graph: Graph::new_from_atom(canonical.as_view(), n_props)?,
            canonical_expression: Some(canonical),
            parent_routing: None,
            short_expression: Some(parsed.short_expression()),
            short_expression_pattern: None,
            alphaloop_expression: None,
            // Forcer's vendored topologies end at four loops.
            applicable_evaluation_methods: EvaluationOrder(
                if P_FORCER_LOOP_COUNTS.contains(&family.loops) {
                    vec![
                        EvaluationMethod::RustRed(Default::default()),
                        EvaluationMethod::Forcer(Default::default()),
                    ]
                } else {
                    vec![EvaluationMethod::RustRed(Default::default())]
                },
            ),
            node_pairs: Default::default(),
            unoriented_generic_pattern: unmatchable,
        })
    }
}

/// `k(n) -> k(n,idx___)` and `p(n) -> p(n,idx___)` in a momentum image.
fn with_index_tails(momentum: AtomView) -> Atom {
    crate::with_k_index_tail(momentum)
        .replace(vk_parse!("p(n_)").unwrap().to_pattern())
        .when(symbolica::id::Condition::from((
            vk_symbol!("n_"),
            crate::number_condition(),
        )))
        .allow_new_wildcards_on_rhs(true)
        .with(vk_parse!("p(n_,idx___)").unwrap().to_pattern())
}

/// The replacement rules of a matched p-integral (section 2, "Matching").
pub(crate) fn replacement_rules(
    topology: &Topology,
    matched: PMatch,
    external: &Atom,
) -> Result<ReplacementRules, VakintError> {
    let _stage = StageSpan::new("p_integral.match_transport");
    let mut rules = ReplacementRules {
        canonical_topology: topology.clone(),
        ..Default::default()
    };
    for (slot, power) in matched.powers.iter().enumerate() {
        rules
            .canonical_expression_substitutions
            .insert(S.pow.call(slot + 1), Atom::num(*power));
    }
    rules
        .canonical_expression_substitutions
        .insert(S.p.call(1), Atom::num(matched.sign as i64) * external);
    for (canonical, input) in &matched.edges {
        rules
            .edge_ids_canonical_to_input_map
            .insert(*canonical as usize, *input as usize);
    }
    for (head, image) in &matched.images {
        rules.numerator_substitutions.insert(
            crate::with_index_tail(head.as_view())?,
            with_index_tails(image.as_view()),
        );
    }
    rules.propagator = Some(PropagatorWitness {
        family: matched.family,
        external: external.clone(),
        sign: matched.sign,
        powers: matched.powers,
    });
    Ok(rules)
}

/// A p-integral numerator as a polynomial in scalar products of the loop
/// momenta and `external` (section 1, item 7). Loop-momentum-free factors may
/// contain other vectors; an open loop index or a loop momentum contracted
/// with another external vector is a tensor p-integral and is rejected.
pub(crate) fn scalar_numerator(numerator: AtomView, external: &Atom) -> Result<Atom, VakintError> {
    scalar_numerator_with(numerator, external, true)
}

/// [`scalar_numerator`]; with `expand` false (the evaluation path), a
/// numerator already in dot notation (no indexed vector) is kept as it is:
/// the dot-notation passes could not change it, and its full expansion
/// (32.8 s of 61 s on the beta team's heaviest four-loop request, vk5l WP4)
/// is not needed there, the split handles products of sums. The canonical
/// form ([`crate::Vakint::to_canonical`]) keeps the expanded normal form.
pub(crate) fn scalar_numerator_with(
    numerator: AtomView,
    external: &Atom,
    expand: bool,
) -> Result<Atom, VakintError> {
    match admit_numerator(numerator, external, expand)? {
        Admitted::Scalar(scalar) => Ok(scalar),
        Admitted::Tensor { detail, .. } => Err(VakintError::InvalidNumerator(format!(
            "p-integral: tensor p-integrals are not supported yet: {detail}"
        ))),
    }
}

/// A p-integral numerator after the scalar admission of [`admit_numerator`].
pub(crate) enum Admitted {
    /// A polynomial in scalar products of the loop momenta and the external
    /// momentum (loop-free factors may carry other vectors and indices).
    Scalar(Atom),
    /// The numerator still carries loop-momentum tensor rank: an open loop
    /// index, or a loop momentum contracted with a vector other than the
    /// external momentum. `numerator` is its dot-notation form, for the
    /// tensor reduction with the external momentum declared
    /// ([`crate::VakintTerm::tensor_reduce`]); `detail` names the first such
    /// factor found.
    Tensor { numerator: Atom, detail: String },
}

/// The scalar admission of a p-integral numerator ([`scalar_numerator_with`]),
/// telling a tensor numerator apart from a scalar one instead of refusing it.
/// A loop momentum outside every scalar product and without an index is
/// malformed and stays an error.
pub(crate) fn admit_numerator(
    numerator: AtomView,
    external: &Atom,
    expand: bool,
) -> Result<Admitted, VakintError> {
    let _stage = StageSpan::new("p_integral.scalar_admission");
    let scalar = if expand || crate::Vakint::has_indexed_vectors(numerator) {
        crate::Vakint::convert_to_dot_notation(numerator)
    } else {
        numerator.to_owned()
    };
    let mut tensor = None;
    let mut malformed = None;
    let mut non_finite = None;
    // What a scalar product holds depends on the product alone: its first
    // non-finite number, whether it has a loop momentum, its first external
    // momentum other than `external`. A numerator repeats a few distinct
    // products in millions of terms, so each is inspected once.
    struct Product {
        non_finite: Option<Atom>,
        loop_momentum: bool,
        foreign: Option<Atom>,
    }
    let inspect = |view: AtomView| {
        let mut non_finite = None;
        view.visitor(&mut |part| {
            if non_finite.is_none() && reciprocal::non_finite_number(part) {
                non_finite = Some(part.to_owned());
            }
            non_finite.is_none()
        });
        let mut foreign = None;
        view.visitor(&mut |part| {
            if let AtomView::Fun(vector) = part
                && vector.get_symbol() == S.p
                && part != external.as_view()
            {
                foreign = Some(part.to_owned());
            }
            foreign.is_none()
        });
        Product {
            non_finite,
            loop_momentum: view.contains_symbol(S.k),
            foreign,
        }
    };
    let mut products = std::collections::HashMap::<AtomView, Product>::new();
    scalar.visitor(&mut |view| {
        if malformed.is_some() {
            return false;
        }
        if reciprocal::non_finite_number(view) {
            // A division by an identically zero expression, once expanded
            // or written in dot notation (no extra pass: this visitor sees
            // every number outside a scalar product).
            non_finite = Some(view.to_owned());
            return false;
        }
        let AtomView::Fun(function) = view else {
            return true;
        };
        if function.get_symbol() == S.dot {
            let product = products.entry(view).or_insert_with(|| inspect(view));
            // A non-finite vector argument (`dot(k(1),p(1/0))`): the first
            // one of the product, unless one was found before.
            if non_finite.is_none() {
                non_finite = product.non_finite.clone();
            }
            if non_finite.is_some() {
                return false;
            }
            if tensor.is_none()
                && product.loop_momentum
                && let Some(foreign) = &product.foreign
            {
                tensor = Some(format!(
                    "a loop momentum is contracted with {foreign} in {view}"
                ));
            }
            return false;
        }
        if function.get_symbol() == S.k {
            if function.get_nargs() == 1 {
                malformed = Some(format!("loop momentum {view} outside a scalar product"));
            } else if tensor.is_none() {
                tensor = Some(format!("open loop index in {view}"));
            }
            return false;
        }
        true
    });
    // the products borrow `scalar`, which the result takes
    drop(products);
    if let Some(number) = non_finite {
        return Err(reciprocal::non_finite("a p-integral term", &number));
    }
    if let Some(detail) = malformed {
        return Err(VakintError::InvalidNumerator(format!(
            "p-integral: tensor p-integrals are not supported yet: {detail}"
        )));
    }
    Ok(match tensor {
        Some(detail) => Admitted::Tensor {
            numerator: scalar,
            detail,
        },
        None => Admitted::Scalar(scalar),
    })
}

impl VakintTerm {
    /// Normalize a p-integral term exactly (section 1, items 5 and 6): the
    /// integral becomes its normalized long form and the numerator absorbs
    /// tree factors and negative powers. Returns `false` for a scaleless
    /// term (including a vacuum integral whose every mass is literally 0),
    /// whose numerator is then set to zero. Other vacuum terms are unchanged.
    pub(crate) fn normalize_propagator(&mut self) -> Result<bool, VakintError> {
        let _stage = StageSpan::new("p_integral.normalize");
        if infer_kind(self.integral.as_view())? != IntegralKind::Propagator {
            // The same scaleless rule makes a massless vacuum integral zero.
            if input::is_massless_vacuum(self.integral.as_view()) {
                // Zero only for validated graph data and a numerator whose
                // only loop-dependent denominators are the graph's own line
                // squares, leaving polynomials in its bound loop momenta
                // (`reciprocal::certify_vacuum`).
                reciprocal::certify_vacuum(self.integral.as_view(), self.numerator.as_view())?;
                self.numerator = Atom::Zero;
                return Ok(false);
            }
            return Ok(true);
        }
        let graph = PGraph::parse(self.integral.as_view())?;
        let mut normalized = graph.clone().normalize()?;
        // Reciprocal line squares of the numerator are matched to the graph's
        // own lines before normalization contracts a pinched line (power
        // <= 0) or decides scalelessness from the powers alone
        // (`reciprocal::lift_graph`); other graphs keep them for the
        // request-level absorption.
        if (matches!(normalized, Normalized::Zero) || reciprocal::has_pinched_loop_line(&graph))
            && reciprocal::has_reciprocal_loop_factor(self.numerator.as_view())
        {
            match reciprocal::lift_graph(&graph, self.numerator.as_view())? {
                reciprocal::GraphLift::Unchanged => {}
                reciprocal::GraphLift::Zero => {
                    // Every term was certified on its raised graph.
                    self.numerator = Atom::Zero;
                    return Ok(false);
                }
                reciprocal::GraphLift::Lifted(lifted, numerator) => {
                    self.numerator = numerator;
                    normalized = lifted.normalize()?;
                }
            }
        }
        match normalized {
            Normalized::Zero => {
                // A zero from the topology alone needs a domain-valid
                // numerator polynomial in the graph's bound loop momenta
                // (loop-free spectators are arbitrary).
                reciprocal::certify_polynomial(
                    format_args!("the graph {}", self.integral),
                    self.numerator.as_view(),
                    &graph.loop_labels(),
                )?;
                self.numerator = Atom::Zero;
                Ok(false)
            }
            Normalized::Graph { graph, factor } => {
                self.integral = graph.to_atom();
                if factor != Atom::one() {
                    self.numerator = &self.numerator * factor;
                }
                Ok(true)
            }
        }
    }

    /// The external head of a p-integral term, `None` for a vacuum term.
    pub(crate) fn propagator_external(&self) -> Result<Option<Atom>, VakintError> {
        if infer_kind(self.integral.as_view())? != IntegralKind::Propagator {
            return Ok(None);
        }
        Ok(Some(PGraph::parse(self.integral.as_view())?.external))
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use symbolica::atom::{AtomCore, AtomView};
    use symbolica::function;

    use super::*;
    use crate::symbols::S;
    use crate::utils::vakint_macros::{vk_parse, vk_symbol};
    use crate::{get_integer_from_atom, get_prop_with_id};

    fn lines(family: &PFamilyData) -> Vec<(i64, i64, Atom)> {
        // Install vakint's tensor-tagged momentum symbols before parsing.
        crate::Vakint::initialize_vakint_symbols();
        let expression = vk_parse!(family.lines).unwrap();
        let count = 3 * family.loops - 1;
        (1..=count)
            .map(|id| {
                let prop = get_prop_with_id(expression.as_view(), id)
                    .unwrap_or_else(|| panic!("{}: missing line {id}", family.name));
                let node =
                    |name: &str| get_integer_from_atom(prop[&vk_symbol!(name)].as_view()).unwrap();
                assert!(
                    prop[&vk_symbol!("mUVsq_")].is_zero(),
                    "{}: massive line",
                    family.name
                );
                (node("nl_"), node("nr_"), prop[&vk_symbol!("q_")].clone())
            })
            .collect()
    }

    /// Integer coefficients of `k(1..=L)` and `p(1)` in a linear momentum.
    fn coefficients(momentum: AtomView, loops: usize) -> Vec<i64> {
        let heads = (1..=loops)
            .map(|i| function!(S.k, Atom::num(i as i64)))
            .chain([function!(S.p, Atom::num(1))])
            .collect::<Vec<_>>();
        heads
            .iter()
            .map(|head| {
                let mut value = momentum.to_owned();
                for other in &heads {
                    let image = if other == head {
                        Atom::num(1)
                    } else {
                        Atom::Zero
                    };
                    value = value.replace(other.to_pattern()).with(image.to_pattern());
                }
                get_integer_from_atom(value.expand().as_view()).unwrap()
            })
            .collect()
    }

    /// `(Σ a_i k_i + b q)²` on the coordinates `k_i·k_j (i <= j)`, `k_i·q`.
    fn quadric(coefficients: &[i64]) -> Vec<i128> {
        let (loops, q) = (coefficients.len() - 1, coefficients[coefficients.len() - 1]);
        let mut row = Vec::new();
        for i in 0..loops {
            for j in i..loops {
                let factor = if i == j { 1 } else { 2 };
                row.push(factor * (coefficients[i] * coefficients[j]) as i128);
            }
        }
        row.extend((0..loops).map(|i| 2 * (coefficients[i] * q) as i128));
        row
    }

    fn rank(mut rows: Vec<Vec<i128>>) -> usize {
        let columns = rows.first().map_or(0, Vec::len);
        let mut rank = 0;
        for column in 0..columns {
            let Some(pivot) = (rank..rows.len()).find(|&row| rows[row][column] != 0) else {
                continue;
            };
            rows.swap(rank, pivot);
            let pivot_row = rows[rank].clone();
            for (index, row) in rows.iter_mut().enumerate() {
                if index != rank && row[column] != 0 {
                    let (a, b) = (pivot_row[column], row[column]);
                    for (entry, pivot_entry) in row.iter_mut().zip(&pivot_row) {
                        *entry = a * *entry - b * pivot_entry;
                    }
                    // Keep the entries small (20 x 20 at five loops overflowed
                    // without it): divide the row by the gcd of its entries.
                    let gcd = row.iter().fold(0_i128, |g, &x| {
                        let (mut a, mut b) = (g.abs(), x.abs());
                        while b != 0 {
                            (a, b) = (b, a % b);
                        }
                        a
                    });
                    if gcd > 1 {
                        row.iter_mut().for_each(|entry| *entry /= gcd);
                    }
                }
            }
            rank += 1;
        }
        rank
    }

    #[test]
    fn registry_has_one_one_three_eleven_sixty_four_families() {
        let per_loop = P_FAMILIES
            .iter()
            .fold(BTreeMap::new(), |mut counts, family| {
                *counts.entry(family.loops).or_insert(0) += 1;
                counts
            });
        assert_eq!(
            per_loop,
            BTreeMap::from([(1, 1), (2, 1), (3, 3), (4, 11), (5, 64)])
        );
        let mut names = P_FAMILIES
            .iter()
            .map(|family| family.name)
            .collect::<Vec<_>>();
        names.sort();
        names.dedup();
        assert_eq!(names.len(), P_FAMILIES.len());
        assert!(
            P_FAMILIES
                .iter()
                .all(|family| P_INTEGRAL_LOOP_COUNTS.contains(&family.loops))
        );
    }

    #[test]
    fn canonical_routings_carry_q_from_vertex_one_to_vertex_two() {
        for family in &P_FAMILIES {
            let mut balance = BTreeMap::<i64, Atom>::new();
            for (id, (from, to, momentum)) in lines(family).into_iter().enumerate() {
                // Five-loop entries keep RustRed's routing (five_loop.py).
                if id < family.loops && P_FORCER_LOOP_COUNTS.contains(&family.loops) {
                    assert_eq!(
                        momentum,
                        function!(S.k, Atom::num(id as i64 + 1)),
                        "{}: line {} must carry k({})",
                        family.name,
                        id + 1,
                        id + 1
                    );
                }
                *balance.entry(from).or_default() += &momentum;
                *balance.entry(to).or_default() -= &momentum;
            }
            let q = function!(S.p, Atom::num(1));
            for (vertex, flow) in balance {
                let expected = match vertex {
                    1 => q.clone(),
                    2 => -q.clone(),
                    _ => Atom::Zero,
                };
                assert!(
                    (flow - expected).expand().is_zero(),
                    "{}: vertex {vertex}",
                    family.name
                );
            }
        }
    }

    #[test]
    fn lines_and_isps_span_every_scalar_product() {
        for family in &P_FAMILIES {
            let loops = family.loops;
            let mut rows = lines(family)
                .iter()
                .map(|(_, _, momentum)| quadric(&coefficients(momentum.as_view(), loops)))
                .collect::<Vec<_>>();
            rows.extend(
                family
                    .isps
                    .iter()
                    .map(|isp| quadric(&coefficients(vk_parse!(*isp).unwrap().as_view(), loops))),
            );
            let coordinates = loops * (loops + 1) / 2 + loops;
            assert_eq!(rows.len(), coordinates, "{}", family.name);
            assert_eq!(rank(rows), coordinates, "{}", family.name);
        }
    }
}
