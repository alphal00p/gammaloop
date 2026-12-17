//! Admission of chiral UV subgraphs under the NDR and BMHV schemes, read from
//! the fermion paths of Standard Model fixture graphs.

use std::slice;

use feynkit_generator::GenerationType;
use idenso::representations::Bispinor;
use idenso::{bis, gamma5};
use linnet::half_edge::involution::EdgeIndex;
use linnet::half_edge::subgraph::SubSetOps;
use rayon::ThreadPoolBuilder;
use spenso::trace;

use super::*;
use crate::initialisation::test_initialise;
use crate::numerator::AppliedFeynmanRule;
use crate::processes::{CrossSection, ProcessDefinition};
use crate::settings::RuntimeSettings;
use crate::settings::global::{GenerationSettings, OrientationPattern};
use crate::utils;
use crate::uv::approx::CutStructure;

fn import(source: &str) -> Graph {
    let mut graphs = Graph::from_dot(source, &utils::load_generic_model("sm"))
        .expect("the admission fixture imports");
    assert_eq!(graphs.len(), 1, "one fixture graph expected");
    graphs.remove(0)
}

fn subgraph(graph: &Graph, edges: &[usize]) -> SuBitGraph {
    edges
        .iter()
        .map(|&edge| graph.get_edge_subgraph(EdgeIndex(edge)))
        .reduce(|union, edge| union.union(&edge))
        .expect("a fixture subgraph has edges")
}

fn vertex(graph: &Graph, name: &str) -> NodeIndex {
    graph
        .underlying
        .iter_nodes()
        .find(|(_, _, data)| data.name.value == name)
        .map(|(vertex, _, _)| vertex)
        .unwrap_or_else(|| panic!("fixture vertex {name}"))
}

fn ndr_refusal(graph: &Graph, edges: &[usize]) -> Option<NdrRefusal> {
    match LorentzCtx::resolve(UvLorentzScheme::Ndr, graph, &subgraph(graph, edges), &[]) {
        // A subgraph without chiral factors keeps the conventional algebra.
        Ok(context) => {
            assert!(matches!(
                context,
                LorentzCtx::Ndr | LorentzCtx::Conventional
            ));
            None
        }
        Err(LorentzError::UnsupportedNdrInsertion { reason, .. }) => Some(reason),
        Err(error) => panic!("unexpected NDR error: {error}"),
    }
}

fn bmhv_refusal(graph: &Graph, edges: &[usize]) -> Option<BmhvRefusal> {
    match LorentzCtx::resolve(UvLorentzScheme::Bmhv, graph, &subgraph(graph, edges), &[]) {
        Ok(context) => {
            assert!(matches!(context, LorentzCtx::BmhvAxial(_)));
            None
        }
        Err(LorentzError::UnsupportedBmhvInsertion { reason, .. }) => Some(reason),
        Err(error) => panic!("unexpected BMHV error: {error}"),
    }
}

fn open_gamma5() -> Atom {
    gamma5!(
        &bis!(4, Atom::from(Aind::Normal(17))),
        &bis!(4, Atom::from(Aind::Normal(18)))
    )
}

fn set_vertex(graph: &mut Graph, name: &str, numerator: Atom) {
    let vertex = vertex(graph, name);
    graph.underlying[vertex].num.value = AppliedFeynmanRule::new(numerator)
        .expect("the fixture numerator has a tensor interface")
        .expr;
}

/// The QCD correction of a neutral-boson coupling to an open top line. The
/// internal edges are `3, 4, 5`.
fn one_loop_vertex(boson: &str) -> Graph {
    import(&format!(
        "digraph ndr_one_loop_{boson} {{
            ext [style=invis]
            ext -> z [id=0 particle={boson}]
            ext -> a [id=1 particle=t]
            b -> ext [id=2 particle=t]
            a -> z [id=3 particle=t]
            z -> b [id=4 particle=t]
            a -> b [id=5 particle=g]
        }}"
    ))
}

#[test]
fn ndr_admits_open_axial_vertex_and_bmhv_refuses_pseudoscalar_current() {
    test_initialise().unwrap();
    let axial = one_loop_vertex("Z");
    let internal = [3, 4, 5];
    assert_eq!(ndr_refusal(&axial, &internal), None);
    assert_eq!(bmhv_refusal(&axial, &internal), None);
    assert!(matches!(
        LorentzCtx::resolve(
            UvLorentzScheme::Conventional,
            &axial,
            &subgraph(&axial, &internal),
            &[],
        ),
        Err(LorentzError::ConventionalChiral { .. })
    ));
    assert_eq!(
        LorentzCtx::Ndr.gamma_settings(),
        GammaSimplifySettings::canonical().with_scheme(GammaScheme::Ndr)
    );
    assert!(
        LorentzCtx::Ndr
            .restore_axial_ward_identity(&open_gamma5())
            .is_zero()
    );

    // The Goldstone coupling `FFS2 = gamma5` is a pseudoscalar insertion: its
    // Ward identity is not the axial-vector one restored by `-4 R_A`.
    let pseudoscalar = one_loop_vertex("G0");
    assert_eq!(ndr_refusal(&pseudoscalar, &internal), None);
    assert_eq!(
        bmhv_refusal(&pseudoscalar, &internal),
        Some(BmhvRefusal::NonAxialCurrent)
    );
    // An axial structure carrying no gamma matrix of the boson port, as in a
    // relabelled pseudoscalar vertex, is refused by structure, not by name.
    let mut relabelled = one_loop_vertex("Z");
    set_vertex(&mut relabelled, "z", open_gamma5());
    assert_eq!(
        bmhv_refusal(&relabelled, &internal),
        Some(BmhvRefusal::NonAxialCurrent)
    );
}

/// An open `d` line `ext -> q1 -> qz -> q2 -> ext` with a neutral boson at
/// `qz`, exchanging two gluons with a top triangle `ta -> tb -> tz -> ta`
/// that couples to another neutral boson at `tz`.
///
/// Internal edges: `4` (`q1 -> qz`), `5` (`qz -> q2`), `6`, `7` (gluons),
/// `8` (`ta -> tb`), `9` (`tb -> tz`), `10` (`tz -> ta`).
fn triangle_on_open_line(line_boson: &str, triangle_boson: &str) -> Graph {
    import(&format!(
        "digraph ndr_triangle_{line_boson}_{triangle_boson} {{
            ext [style=invis]
            ext -> q1 [id=0 particle=d]
            q2 -> ext [id=1 particle=d]
            ext -> qz [id=2 particle={line_boson}]
            ext -> tz [id=3 particle={triangle_boson}]
            q1 -> qz [id=4 particle=d]
            qz -> q2 [id=5 particle=d]
            q1 -> ta [id=6 particle=g]
            q2 -> tb [id=7 particle=g]
            ta -> tb [id=8 particle=t]
            tb -> tz [id=9 particle=t]
            tz -> ta [id=10 particle=t]
        }}"
    ))
}

const TRIANGLE_PARENT: [usize; 7] = [4, 5, 6, 7, 8, 9, 10];
/// Cuts the triangle edge `ta -> tb`: the path through `tz` is open here.
const TRIANGLE_CUT_OPEN: [usize; 6] = [4, 5, 6, 7, 9, 10];

#[test]
fn ndr_refuses_closed_chiral_loops_before_numerator_algebra() {
    test_initialise().unwrap();
    // The axial top triangle (singlet current) closes its fermion loop.
    let singlet = triangle_on_open_line("a", "Z");
    assert_eq!(singlet.n_loops(&subgraph(&singlet, &TRIANGLE_PARENT)), 2);
    assert_eq!(
        ndr_refusal(&singlet, &TRIANGLE_PARENT),
        Some(NdrRefusal::ClosedChiralLoop)
    );
    // Cutting the triangle open admits the same axial vertex; its enclosing
    // subgraph, which closes the path again, is refused.
    assert_eq!(singlet.n_loops(&subgraph(&singlet, &TRIANGLE_CUT_OPEN)), 1);
    assert_eq!(ndr_refusal(&singlet, &TRIANGLE_CUT_OPEN), None);
    assert_eq!(
        ndr_refusal(&singlet, &TRIANGLE_PARENT),
        Some(NdrRefusal::ClosedChiralLoop)
    );
    // The singlet triangle is not a qualified BMHV insertion either.
    assert_eq!(
        bmhv_refusal(&singlet, &TRIANGLE_PARENT),
        Some(BmhvRefusal::Multiloop(2))
    );

    // Two gamma5 on one closed loop could cancel; they are still refused.
    let mut even = triangle_on_open_line("a", "a");
    assert_eq!(ndr_refusal(&even, &TRIANGLE_PARENT), None);
    set_vertex(&mut even, "ta", open_gamma5());
    set_vertex(&mut even, "tb", open_gamma5());
    assert_eq!(
        ndr_refusal(&even, &TRIANGLE_PARENT),
        Some(NdrRefusal::ClosedChiralLoop)
    );

    // A vector-only triangle alongside an axial insertion on the open line is
    // admitted.
    let alongside = triangle_on_open_line("Z", "a");
    assert_eq!(ndr_refusal(&alongside, &TRIANGLE_PARENT), None);
    // A chiral factor whose spinor trace closes inside one vertex is refused.
    let mut traced = triangle_on_open_line("Z", "a");
    set_vertex(
        &mut traced,
        "qz",
        trace!(Bispinor {}.new_rep(4).to_symbolic([]), gamma5!()),
    );
    assert_eq!(
        ndr_refusal(&traced, &TRIANGLE_PARENT),
        Some(NdrRefusal::ExplicitClosedChiralTrace)
    );
}

#[test]
fn ndr_admits_one_insertion_per_open_line_and_monomial() {
    test_initialise().unwrap();
    let mut doubled = triangle_on_open_line("Z", "a");
    assert_eq!(ndr_refusal(&doubled, &TRIANGLE_PARENT), None);
    // The SM `Z d d~` vertex has a vector and an axial monomial: one insertion.
    set_vertex(&mut doubled, "q1", open_gamma5());
    assert_eq!(
        ndr_refusal(&doubled, &TRIANGLE_PARENT),
        Some(NdrRefusal::MultipleInsertionsOnLine(2))
    );
    let mut propagator = triangle_on_open_line("a", "a");
    propagator.underlying[EdgeIndex(4)].num.value =
        AppliedFeynmanRule::new(open_gamma5()).unwrap().expr;
    assert_eq!(
        ndr_refusal(&propagator, &TRIANGLE_PARENT),
        Some(NdrRefusal::ChiralPropagator)
    );
}

/// Four nested gluon rainbows on an open top line with a `Z` at its centre,
/// with a vector top bubble on the outermost gluon.
///
/// Internal edges: `3..=10` (top line), `11..=14` (gluons, outermost first),
/// `15`, `16` (bubble tops), `17` (bubble gluon).
fn rainbow() -> Graph {
    import(
        "digraph ndr_rainbow {
            ext [style=invis]
            ext -> z [id=0 particle=Z]
            ext -> a1 [id=1 particle=t]
            b1 -> ext [id=2 particle=t]
            a1 -> a2 [id=3 particle=t]
            a2 -> a3 [id=4 particle=t]
            a3 -> a4 [id=5 particle=t]
            a4 -> z [id=6 particle=t]
            z -> b4 [id=7 particle=t]
            b4 -> b3 [id=8 particle=t]
            b3 -> b2 [id=9 particle=t]
            b2 -> b1 [id=10 particle=t]
            a1 -> f1 [id=11 particle=g]
            a2 -> b2 [id=12 particle=g]
            a3 -> b3 [id=13 particle=g]
            a4 -> b4 [id=14 particle=g]
            f1 -> f2 [id=15 particle=t]
            f2 -> f1 [id=16 particle=t]
            f2 -> b1 [id=17 particle=g]
        }",
    )
}

#[test]
fn ndr_caps_each_connected_chiral_component_at_three_loops() {
    test_initialise().unwrap();
    let graph = rainbow();
    let line = [3, 4, 5, 6, 7, 8, 9, 10];
    // Three nested rainbows: a three-loop open axial vertex.
    let three = [4, 5, 6, 7, 8, 9, 12, 13, 14];
    assert_eq!(graph.n_loops(&subgraph(&graph, &three)), 3);
    assert_eq!(ndr_refusal(&graph, &three), None);
    // Two rainbows with the vector top bubble on the outer gluon: an open
    // axial line beside a vector-only closed fermion loop, three loops.
    let bubble = [3, 4, 5, 6, 7, 8, 9, 10, 11, 14, 15, 16, 17];
    assert_eq!(graph.n_loops(&subgraph(&graph, &bubble)), 3);
    assert_eq!(ndr_refusal(&graph, &bubble), None);
    let five = [&line[..], &[11, 12, 13, 14, 15, 16, 17]].concat();
    assert_eq!(graph.n_loops(&subgraph(&graph, &five)), 5);
    assert_eq!(ndr_refusal(&graph, &five), Some(NdrRefusal::Multiloop(5)));
    // A disconnected union keeps one cap per component: the chiral
    // three-loop vertex beside the one-loop vector bubble is admitted.
    let disconnected = [&three[..], &[15, 16, 17]].concat();
    assert_eq!(graph.n_loops(&subgraph(&graph, &disconnected)), 4);
    assert_eq!(ndr_refusal(&graph, &disconnected), None);
}

fn larin_refusal(graph: &Graph, edges: &[usize]) -> Result<LorentzCtx, LarinRefusal> {
    cut_larin_refusal(graph, &[], edges)
}

/// The NDR-Larin algebra of `edges` in a forward graph with the selected
/// `cutkosky_cuts`.
fn cut_larin_refusal(
    graph: &Graph,
    cutkosky_cuts: &[SuBitGraph],
    edges: &[usize],
) -> Result<LorentzCtx, LarinRefusal> {
    match LorentzCtx::resolve(
        UvLorentzScheme::NdrLarin,
        graph,
        &subgraph(graph, edges),
        cutkosky_cuts,
    ) {
        Ok(context) => Ok(context),
        Err(LorentzError::UnsupportedNdrLarinInsertion { reason, .. }) => Err(reason),
        Err(error) => panic!("unexpected NDR-Larin error: {error}"),
    }
}

/// The two-loop singlet `Z b b~` vertex: the `Z` couples to a closed `flavour`
/// triangle `z -> ta -> tb -> z` (reversed when `reversed`), whose two gluons
/// attach to the open `b` line `b1 -> b2`.
///
/// Internal edges: `3` (`b1 -> b2`), `4`, `5`, `6` (triangle), `7`, `8`
/// (gluons `ta -> b1`, `tb -> b2`).
pub(in crate::uv) fn singlet_vertex(flavour: &str, reversed: bool) -> Graph {
    let [first, second, third] = if reversed {
        ["ta:5 -> z:4", "tb:7 -> ta:6", "z:9 -> tb:8"]
    } else {
        ["z:4 -> ta:5", "ta:6 -> tb:7", "tb:8 -> z:9"]
    };
    import(&format!(
        r#"digraph larin_singlet_{flavour}_{reversed} {{
            num = "1/3*spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(1))),spenso::cof(3,gammalooprs::hedge(2)))"
            ext [style=invis]
            ext -> z:0 [id=0 particle=Z]
            ext -> b1:1 [id=1 particle=b]
            b2:2 -> ext [id=2 particle=b]
            b1:3 -> b2:10 [id=3 particle=b lmb_id=0]
            {first} [id=4 particle={flavour}]
            {second} [id=5 particle={flavour} lmb_id=1]
            {third} [id=6 particle={flavour}]
            ta:11 -> b1:12 [id=7 particle=g]
            tb:13 -> b2:14 [id=8 particle=g]
        }}"#
    ))
}

pub(in crate::uv) const SINGLET_TRIANGLE: [usize; 3] = [4, 5, 6];
pub(in crate::uv) const SINGLET_VERTEX: [usize; 6] = [3, 4, 5, 6, 7, 8];

#[test]
fn ndr_larin_admits_closed_axial_triangles_that_ndr_refuses() {
    test_initialise().unwrap();
    for (flavour, reversed) in [("t", false), ("t", true), ("b", false)] {
        let graph = singlet_vertex(flavour, reversed);
        assert_eq!(graph.n_loops(&subgraph(&graph, &SINGLET_TRIANGLE)), 1);
        assert_eq!(graph.n_loops(&subgraph(&graph, &SINGLET_VERTEX)), 2);
        for edges in [&SINGLET_TRIANGLE[..], &SINGLET_VERTEX[..]] {
            assert_eq!(
                ndr_refusal(&graph, edges),
                Some(NdrRefusal::ClosedChiralLoop),
                "NDR keeps refusing the closed chiral loop"
            );
            assert_eq!(larin_refusal(&graph, edges), Ok(LorentzCtx::ClosedLarin));
        }
    }
    assert_eq!(
        LorentzCtx::ClosedLarin.gamma_settings(),
        GammaSimplifySettings::canonical().with_scheme(GammaScheme::Larin)
    );
    assert!(
        LorentzCtx::ClosedLarin
            .restore_axial_ward_identity(&open_gamma5())
            .is_zero()
    );
}

#[test]
fn ndr_larin_keeps_ndr_on_open_lines_and_refuses_unqualified_closed_loops() {
    test_initialise().unwrap();
    // Open lines follow NDR, with its refusals.
    let axial = one_loop_vertex("Z");
    assert_eq!(larin_refusal(&axial, &[3, 4, 5]), Ok(LorentzCtx::Ndr));
    let alongside = triangle_on_open_line("Z", "a");
    assert_eq!(
        larin_refusal(&alongside, &TRIANGLE_PARENT),
        Ok(LorentzCtx::Ndr)
    );
    let mut doubled = triangle_on_open_line("Z", "a");
    set_vertex(&mut doubled, "q1", open_gamma5());
    assert_eq!(
        larin_refusal(&doubled, &TRIANGLE_PARENT),
        Err(LarinRefusal::Line(NdrRefusal::MultipleInsertionsOnLine(2)))
    );
    // A vector-only subgraph keeps the conventional algebra.
    let vector = triangle_on_open_line("a", "a");
    assert_eq!(
        larin_refusal(&vector, &TRIANGLE_PARENT),
        Ok(LorentzCtx::Conventional)
    );

    // The singlet triangle of `triangle_on_open_line` closes a Larin loop.
    let singlet = triangle_on_open_line("a", "Z");
    assert_eq!(
        larin_refusal(&singlet, &TRIANGLE_PARENT),
        Ok(LorentzCtx::ClosedLarin)
    );
    // An axial open line and a closed axial loop share one Dirac scheme.
    let mixed = triangle_on_open_line("Z", "Z");
    assert_eq!(
        larin_refusal(&mixed, &TRIANGLE_PARENT),
        Err(LarinRefusal::OpenAndClosedChiral)
    );
    // Two axial currents on one closed loop carry two Levi-Civita tensors.
    let mut doubled_loop = triangle_on_open_line("a", "Z");
    set_vertex(&mut doubled_loop, "ta", open_gamma5());
    assert_eq!(
        larin_refusal(&doubled_loop, &TRIANGLE_PARENT),
        Err(LarinRefusal::SeveralInsertionsOnLoop(2))
    );
    // A pseudoscalar closed-loop vertex is not an axial-vector current.
    let pseudoscalar = triangle_on_open_line("a", "G0");
    assert_eq!(
        larin_refusal(&pseudoscalar, &TRIANGLE_PARENT),
        Err(LarinRefusal::NonAxialCurrent)
    );
    // A chiral propagator is refused as under NDR.
    let mut propagator = triangle_on_open_line("a", "Z");
    propagator.underlying[EdgeIndex(9)].num.value =
        AppliedFeynmanRule::new(open_gamma5()).unwrap().expr;
    assert_eq!(
        larin_refusal(&propagator, &TRIANGLE_PARENT),
        Err(LarinRefusal::Line(NdrRefusal::ChiralPropagator))
    );
}

/// A closed axial top loop `ta -> tb -> tc -> tz -> td -> ta` whose gluon
/// `tc -> td` is exchanged across its `Z` vertex `tz`, the two-loop correction
/// of the closed current, and whose gluons from `ta` and `tb` attach to an
/// open `d` line.
///
/// Internal edges: `3..=7` (top loop), `8` (gluon across `tz`), `9`, `10`
/// (gluons to the open line), `11` (`q1 -> q2`).
fn corrected_triangle() -> Graph {
    import(
        "digraph larin_corrected_triangle {
            ext [style=invis]
            ext -> tz [id=0 particle=Z]
            ext -> q1 [id=1 particle=d]
            q2 -> ext [id=2 particle=d]
            ta -> tb [id=3 particle=t]
            tb -> tc [id=4 particle=t]
            tc -> tz [id=5 particle=t]
            tz -> td [id=6 particle=t]
            td -> ta [id=7 particle=t]
            tc -> td [id=8 particle=g]
            ta -> q1 [id=9 particle=g]
            tb -> q2 [id=10 particle=g]
            q1 -> q2 [id=11 particle=d]
        }",
    )
}

/// The two-loop `Z g g` amplitude of [`corrected_triangle`], with external
/// gluons at `ta` and `tb` and the `flavour` in the loop.
///
/// Internal edges: `3..=7` (closed loop), `8` (gluon across `tz`).
pub(in crate::uv) fn corrected_triangle_amplitude(flavour: &str) -> Graph {
    import(&format!(
        "digraph larin_corrected_triangle_{flavour} {{
            ext [style=invis]
            ext -> tz:0 [id=0 particle=Z]
            ta:1 -> ext [id=1 particle=g]
            tb:2 -> ext [id=2 particle=g]
            ta:3 -> tb:4 [id=3 particle={flavour} lmb_id=0]
            tb:5 -> tc:6 [id=4 particle={flavour}]
            tc:7 -> tz:8 [id=5 particle={flavour} lmb_id=1]
            tz:9 -> td:10 [id=6 particle={flavour}]
            td:11 -> ta:12 [id=7 particle={flavour}]
            tc:13 -> td:14 [id=8 particle=g]
        }}"
    ))
}

pub(in crate::uv) const CURRENT_VERTEX: [usize; 3] = [5, 6, 8];
pub(in crate::uv) const CORRECTED_TRIANGLE: [usize; 6] = [3, 4, 5, 6, 7, 8];

/// The two-loop `Z g g` amplitude of the closed `flavour` triangle
/// `tz -> ta -> tb -> tz`, with external gluons at `ta` and `tb`, whose
/// propagator `ta -> tb` carries a quark self-energy `sa -> sb`.
///
/// Internal edges: `3..=7` (closed loop), `4`, `8` (self-energy).
pub(in crate::uv) fn self_energy_triangle_amplitude(flavour: &str) -> Graph {
    import(&format!(
        "digraph larin_self_energy_triangle_{flavour} {{
            ext [style=invis]
            ext -> tz:0 [id=0 particle=Z]
            ta:1 -> ext [id=1 particle=g]
            tb:2 -> ext [id=2 particle=g]
            ta:3 -> sa:4 [id=3 particle={flavour} lmb_id=0]
            sa:5 -> sb:6 [id=4 particle={flavour} lmb_id=1]
            sb:7 -> tb:8 [id=5 particle={flavour}]
            tb:9 -> tz:10 [id=6 particle={flavour}]
            tz:11 -> ta:12 [id=7 particle={flavour}]
            sa:13 -> sb:14 [id=8 particle=g]
        }}"
    ))
}

pub(in crate::uv) const SELF_ENERGY: [usize; 2] = [4, 8];

/// The two-loop `Z g g` amplitude of the closed `flavour` triangle
/// `tz -> ta -> tb -> tz`, with external gluons at `ta` and `tb`, whose vertex
/// `ta` is corrected by a gluon `c -> d` between its adjacent propagators.
///
/// Internal edges: `3..=7` (closed loop), `3`, `7`, `8` (vertex correction).
pub(in crate::uv) fn gluon_vertex_triangle_amplitude(flavour: &str) -> Graph {
    import(&format!(
        "digraph larin_gluon_vertex_triangle_{flavour} {{
            ext [style=invis]
            ext -> tz:0 [id=0 particle=Z]
            ta:1 -> ext [id=1 particle=g]
            tb:2 -> ext [id=2 particle=g]
            ta:3 -> d:4 [id=3 particle={flavour} lmb_id=0]
            d:5 -> tb:6 [id=4 particle={flavour}]
            tb:7 -> tz:8 [id=5 particle={flavour}]
            tz:9 -> c:10 [id=6 particle={flavour}]
            c:11 -> ta:12 [id=7 particle={flavour}]
            c:13 -> d:14 [id=8 particle=g lmb_id=1]
        }}"
    ))
}

pub(in crate::uv) const GLUON_VERTEX: [usize; 3] = [3, 7, 8];

/// One gluon between the neighbors of the axial vertex is admitted in the
/// closed loop, and the one-loop vertex subgraph it forms, on which the loop
/// is cut open, is reduced with the same Larin current.
#[test]
fn ndr_larin_admits_one_gluon_across_the_closed_current() {
    test_initialise().unwrap();
    for graph in [
        corrected_triangle(),
        corrected_triangle_amplitude("t"),
        corrected_triangle_amplitude("b"),
    ] {
        assert_eq!(graph.n_loops(&subgraph(&graph, &CURRENT_VERTEX)), 1);
        assert_eq!(
            larin_refusal(&graph, &CURRENT_VERTEX),
            Ok(LorentzCtx::LarinCurrentVertex)
        );
        assert_eq!(ndr_refusal(&graph, &CURRENT_VERTEX), None);
        assert_eq!(graph.n_loops(&subgraph(&graph, &CORRECTED_TRIANGLE)), 2);
        assert_eq!(
            larin_refusal(&graph, &CORRECTED_TRIANGLE),
            Ok(LorentzCtx::ClosedLarin)
        );
        // The one-loop pentagon without the gluon across `tz`.
        assert_eq!(
            larin_refusal(&graph, &[3, 4, 5, 6, 7]),
            Ok(LorentzCtx::ClosedLarin)
        );
    }
    // The three-loop singlet vertex around the corrected loop.
    let graph = corrected_triangle();
    let three = (3..=11).collect::<Vec<_>>();
    assert_eq!(graph.n_loops(&subgraph(&graph, &three)), 3);
    assert_eq!(larin_refusal(&graph, &three), Ok(LorentzCtx::ClosedLarin));
    assert_eq!(
        LorentzCtx::LarinCurrentVertex.gamma_settings(),
        LorentzCtx::ClosedLarin.gamma_settings()
    );

    // The restoration is -4 times the terms with a Levi-Civita tensor.
    let levi_civita = function!(*EPSILON_SYMBOL, 1, 2, 3, 4);
    let vector = function!(AGS.gamma, 1, 2, 3);
    assert_eq!(
        LorentzCtx::LarinCurrentVertex
            .restore_axial_ward_identity(&(Atom::num(3) * (&levi_civita + &vector))),
        Atom::num(-12) * &levi_civita
    );
    for context in [
        LorentzCtx::Conventional,
        LorentzCtx::Ndr,
        LorentzCtx::ClosedLarin,
    ] {
        assert!(context.restore_axial_ward_identity(&levi_civita).is_zero());
    }

    // A vertex subgraph without the axial vector current of its loop.
    let mut pseudoscalar = corrected_triangle();
    set_vertex(&mut pseudoscalar, "tz", open_gamma5());
    for edges in [&CURRENT_VERTEX[..], &CORRECTED_TRIANGLE[..]] {
        assert_eq!(
            larin_refusal(&pseudoscalar, edges),
            Err(LarinRefusal::NonAxialCurrent)
        );
    }
    // Beside another component, the restoration would not multiply the
    // residue of the vertex alone.
    let graph = import(
        "digraph larin_corrected_triangle_bubble {
            ext [style=invis]
            ext -> tz [id=0 particle=Z]
            ta -> ext [id=1 particle=g]
            g2 -> ext [id=2 particle=g]
            ta -> tb [id=3 particle=t]
            tb -> tc [id=4 particle=t]
            tc -> tz [id=5 particle=t]
            tz -> td [id=6 particle=t]
            td -> ta [id=7 particle=t]
            tc -> td [id=8 particle=g]
            tb -> g1 [id=9 particle=g]
            g1 -> g2 [id=10 particle=b]
            g2 -> g1 [id=11 particle=b]
        }",
    );
    assert_eq!(
        larin_refusal(&graph, &CURRENT_VERTEX),
        Ok(LorentzCtx::LarinCurrentVertex)
    );
    assert_eq!(
        larin_refusal(&graph, &[5, 6, 8, 10, 11]),
        Err(LarinRefusal::CurrentCorrection)
    );
}

/// A closed axial top loop `z -> l1 -> ... -> ln -> z`, whose vertices
/// `l1, ..., ln` each couple to the given internal `boson`, or to an external
/// gluon for `None`.
///
/// Edges: `i <= n` leaves the `i`-th loop vertex, with `z` the zeroth, and
/// `n + 1 + k` is the internal boson `k`.
fn closed_loop(attachments: &[Option<usize>], boson: &str) -> Graph {
    let n = attachments.len();
    let name = |vertex: usize| {
        if vertex.is_multiple_of(n + 1) {
            "z".to_owned()
        } else {
            format!("l{vertex}")
        }
    };
    let mut edges = (0..=n)
        .map(|vertex| {
            format!(
                "{} -> {} [id={vertex} particle=t]",
                name(vertex),
                name(vertex + 1)
            )
        })
        .collect::<Vec<_>>();
    let bosons = attachments
        .iter()
        .flatten()
        .max()
        .map_or(0, |last| last + 1);
    for boson_id in 0..bosons {
        let ends = (1..=n)
            .filter(|&vertex| attachments[vertex - 1] == Some(boson_id))
            .map(name)
            .collect::<Vec<_>>();
        let id = n + 1 + boson_id;
        edges.push(format!("{} [id={id} particle={boson}]", ends.join(" -> ")));
    }
    let mut id = n + 1 + bosons;
    edges.push(format!("ext -> z [id={id} particle=Z]"));
    for vertex in (1..=n).filter(|vertex| attachments[vertex - 1].is_none()) {
        id += 1;
        edges.push(format!("ext -> {} [id={id} particle=g]", name(vertex)));
    }
    import(&format!(
        "digraph larin_closed_loop {{
            ext [style=invis]
            {}
        }}",
        edges.join(
            "
            "
        )
    ))
}

/// Every correction of the closed current beyond one loop of QCD stays refused
/// in the closed loop: two gluons across it or two self-energies on it, and one
/// boson that is no gluon. A two-loop vertex subgraph is refused as well.
#[test]
fn ndr_larin_refuses_other_closed_current_corrections() {
    test_initialise().unwrap();
    // Two ladder gluons, and two crossed ones, across the axial vertex.
    for outer in [[Some(1), Some(0)], [Some(0), Some(1)]] {
        let attachments = [Some(0), Some(1), None, None, outer[0], outer[1]];
        let graph = closed_loop(&attachments, "g");
        let vertex = [0, 1, 5, 6, 7, 8];
        assert_eq!(graph.n_loops(&subgraph(&graph, &vertex)), 2);
        let component = (0..=8).collect::<Vec<_>>();
        assert_eq!(graph.n_loops(&subgraph(&graph, &component)), 3);
        for edges in [&vertex[..], &component[..]] {
            assert_eq!(
                larin_refusal(&graph, edges),
                Err(LarinRefusal::CurrentCorrection)
            );
        }
    }
    // The inner gluon of the ladder alone is the qualified one-loop vertex.
    let ladder = closed_loop(&[Some(0), Some(1), None, None, Some(1), Some(0)], "g");
    assert_eq!(
        larin_refusal(&ladder, &[0, 6, 7]),
        Ok(LorentzCtx::LarinCurrentVertex)
    );

    // Two quark self-energies on the loop.
    let graph = closed_loop(&[Some(0), Some(0), Some(1), Some(1), None, None], "g");
    let component = (0..=8).collect::<Vec<_>>();
    assert_eq!(graph.n_loops(&subgraph(&graph, &component)), 3);
    assert_eq!(
        larin_refusal(&graph, &component),
        Err(LarinRefusal::CurrentCorrection)
    );

    let component = [0, 1, 2, 3, 4, 5];
    // A photon across the axial vertex adds two currents to the loop.
    let photon = closed_loop(&[Some(0), None, None, Some(0)], "a");
    assert_eq!(larin_refusal(&photon, &[0, 4, 5]), Ok(LorentzCtx::Ndr));
    assert_eq!(
        larin_refusal(&photon, &component),
        Err(LarinRefusal::CurrentCorrection)
    );
    // Electroweak self-energies on the loop are no QCD corrections.
    for boson in ["a", "H"] {
        let graph = closed_loop(&[Some(0), Some(0), None, None], boson);
        assert_eq!(
            larin_refusal(&graph, &component),
            Err(LarinRefusal::CurrentCorrection),
            "{boson}"
        );
    }
}

/// The other one-loop QCD corrections of the closed current: a quark
/// self-energy on a propagator of the axial triangle `z l3 l4`, a gluon across
/// its gluon vertex `l2` and a gluon across the axial vertex and a gluon vertex
/// of a box. The subgraphs of these gluons that are UV divergent have no axial
/// vertex, and keep the conventional algebra, while the arc through the axial
/// vertex has at least three propagators and converges. The closed component
/// reads the loop in Larin's form.
#[test]
fn ndr_larin_admits_every_one_loop_gluon_on_the_closed_loop() {
    test_initialise().unwrap();
    let component = [0, 1, 2, 3, 4, 5];
    for (attachments, child, through_axial) in [
        (
            [Some(0), Some(0), None, None],
            &[1, 5][..],
            &[0, 2, 3, 4, 5][..],
        ),
        ([Some(0), None, Some(0), None], &[1, 2, 5], &[0, 3, 4, 5]),
    ] {
        let graph = closed_loop(&attachments, "g");
        assert_eq!(graph.n_loops(&subgraph(&graph, child)), 1);
        assert!(graph.compute_dod(&subgraph(&graph, child)) >= 0);
        assert_eq!(larin_refusal(&graph, child), Ok(LorentzCtx::Conventional));
        assert_eq!(graph.n_loops(&subgraph(&graph, through_axial)), 1);
        assert!(graph.compute_dod(&subgraph(&graph, through_axial)) < 0);
        assert_eq!(graph.n_loops(&subgraph(&graph, &component)), 2);
        assert_eq!(
            larin_refusal(&graph, &component),
            Ok(LorentzCtx::ClosedLarin)
        );
        assert_eq!(
            ndr_refusal(&graph, &component),
            Some(NdrRefusal::ClosedChiralLoop)
        );
    }

    // A gluon `l2 -> l5` across `z` and the gluon vertex `l1` of the loop
    // `z l1 l2 l3 l4 l5`, with external gluons at `l1`, `l3` and `l4`: both arcs
    // are convergent boxes, with the axial vertex in one of them.
    let graph = closed_loop(&[None, Some(0), None, None, Some(0)], "g");
    for arc in [&[5, 0, 1, 6][..], &[2, 3, 4, 6]] {
        assert_eq!(graph.n_loops(&subgraph(&graph, arc)), 1);
        assert_eq!(graph.compute_dod(&subgraph(&graph, arc)), -1);
    }
    let component = (0..=6).collect::<Vec<_>>();
    assert_eq!(graph.n_loops(&subgraph(&graph, &component)), 2);
    assert_eq!(
        larin_refusal(&graph, &component),
        Ok(LorentzCtx::ClosedLarin)
    );

    // The three-loop singlet `Z d d~` vertex whose closed triangle carries a
    // quark self-energy `a -> b`.
    let graph = import(
        "digraph larin_singlet_self_energy {
            ext [style=invis]
            ext -> z [id=0 particle=Z]
            ext -> q1 [id=1 particle=d]
            q2 -> ext [id=2 particle=d]
            z -> ta [id=3 particle=t]
            ta -> a [id=4 particle=t]
            a -> b [id=5 particle=t]
            b -> tb [id=6 particle=t]
            tb -> z [id=7 particle=t]
            a -> b [id=8 particle=g]
            ta -> q1 [id=9 particle=g]
            tb -> q2 [id=10 particle=g]
            q1 -> q2 [id=11 particle=d]
        }",
    );
    assert_eq!(larin_refusal(&graph, &[5, 8]), Ok(LorentzCtx::Conventional));
    let closed = [3, 4, 5, 6, 7, 8];
    assert_eq!(larin_refusal(&graph, &closed), Ok(LorentzCtx::ClosedLarin));
    let three = (3..=11).collect::<Vec<_>>();
    assert_eq!(graph.n_loops(&subgraph(&graph, &three)), 3);
    assert_eq!(larin_refusal(&graph, &three), Ok(LorentzCtx::ClosedLarin));

    // The fixtures of the integrated forests.
    for flavour in ["t", "b"] {
        for (graph, child) in [
            (self_energy_triangle_amplitude(flavour), &SELF_ENERGY[..]),
            (gluon_vertex_triangle_amplitude(flavour), &GLUON_VERTEX[..]),
        ] {
            assert_eq!(larin_refusal(&graph, child), Ok(LorentzCtx::Conventional));
            assert_eq!(graph.n_loops(&subgraph(&graph, &CORRECTED_TRIANGLE)), 2);
            assert_eq!(
                larin_refusal(&graph, &CORRECTED_TRIANGLE),
                Ok(LorentzCtx::ClosedLarin)
            );
        }
    }
}

/// A closed axial top loop `z -> v1 -> v2 -> v3 -> v4 -> z` through the given
/// vertices, with an external photon at `la`, an external gluon at `lg` and a
/// gluon `l1 -> l2`.
///
/// Internal edges: `3..=7` (loop), `8` (gluon).
fn z_photon_loop(vertices: [&str; 4]) -> Graph {
    let [v1, v2, v3, v4] = vertices;
    import(&format!(
        "digraph larin_z_photon_{v1} {{
            ext [style=invis]
            ext -> z [id=0 particle=Z]
            ext -> la [id=1 particle=a]
            ext -> lg [id=2 particle=g]
            z -> {v1} [id=3 particle=t]
            {v1} -> {v2} [id=4 particle=t]
            {v2} -> {v3} [id=5 particle=t]
            {v3} -> {v4} [id=6 particle=t]
            {v4} -> z [id=7 particle=t]
            l1 -> l2 [id=8 particle=g]
        }}"
    ))
}

/// On a closed loop with a photon beside the `Z`, a gluon across the axial
/// vertex would need the restoration of a non-singlet current, while a gluon
/// across the photon vertex keeps the conventional algebra.
#[test]
fn ndr_larin_refuses_a_gluon_across_a_non_singlet_closed_current() {
    test_initialise().unwrap();
    let component = (3..=8).collect::<Vec<_>>();
    let across = z_photon_loop(["l1", "la", "lg", "l2"]);
    assert_eq!(
        larin_refusal(&across, &component),
        Err(LarinRefusal::CurrentCorrection)
    );
    assert_eq!(larin_refusal(&across, &[3, 7, 8]), Ok(LorentzCtx::Ndr));
    let photon_vertex = z_photon_loop(["lg", "l1", "la", "l2"]);
    assert_eq!(
        larin_refusal(&photon_vertex, &[5, 6, 8]),
        Ok(LorentzCtx::Conventional)
    );
    assert_eq!(
        larin_refusal(&photon_vertex, &component),
        Ok(LorentzCtx::ClosedLarin)
    );
}

/// The forward graph of the interference of the non-singlet `Z* -> t t~`
/// amplitude, with a two-loop vertex correction at `z1`, and the singlet one
/// through the closed `b` triangle at `z2`. Its cut top loop carries a single
/// `Z`, of the first amplitude, and is no closed singlet current: its vertex
/// corrections keep the NDR algebra once the cut is selected.
///
/// Internal edges: `2..=8` (top loop, cut at `4` and `6`), `9`, `10` (vertex
/// gluons), `11..=13` (bottom triangle), `14`, `15` (gluons between the loops).
#[test]
fn ndr_larin_keeps_ndr_on_a_top_loop_that_every_cut_crosses() {
    test_initialise().unwrap();
    let graph = import(
        "digraph larin_interference_b_t {
            ext [style=invis]
            ext -> z1 [id=0 particle=Z]
            z2 -> ext [id=1 particle=Z]
            z1 -> c1 [id=2 particle=t]
            c1 -> d1 [id=3 particle=t]
            d1 -> a1 [id=4 particle=t]
            a1 -> a2 [id=5 particle=t]
            a2 -> d2 [id=6 particle=t]
            d2 -> c2 [id=7 particle=t]
            c2 -> z1 [id=8 particle=t]
            c1 -> c2 [id=9 particle=g]
            d1 -> d2 [id=10 particle=g]
            z2 -> b1 [id=11 particle=b]
            b1 -> b2 [id=12 particle=b]
            b2 -> z2 [id=13 particle=b]
            b1 -> a1 [id=14 particle=g]
            b2 -> a2 [id=15 particle=g]
        }",
    );
    let (one, two) = ([2, 8, 9], [2, 3, 7, 8, 9, 10]);
    // Without Cutkosky cuts, the top loop reads as a closed singlet current.
    assert_eq!(
        larin_refusal(&graph, &one),
        Ok(LorentzCtx::LarinCurrentVertex)
    );
    assert_eq!(
        larin_refusal(&graph, &two),
        Err(LarinRefusal::CurrentCorrection)
    );
    let cut = [subgraph(&graph, &[4, 6])];
    for vertex in [&one[..], &two[..]] {
        assert_eq!(cut_larin_refusal(&graph, &cut, vertex), Ok(LorentzCtx::Ndr));
    }
    // The uncut bottom triangle stays a closed singlet current.
    assert_eq!(
        cut_larin_refusal(&graph, &cut, &[11, 12, 13]),
        Ok(LorentzCtx::ClosedLarin)
    );
}

/// Production preprocessing of the `singlet[Z@b|Z@t]` forward graph: the
/// non-singlet `Z* -> t t~` amplitude with a two-loop vertex correction at `z1`
/// interferes with the singlet one through the closed `b` triangle at `z2`.
/// [`CrossSectionGraph::new`](crate::processes::CrossSectionGraph) moves the
/// finalized cuts out of the graph, so the UV forests must receive the selected
/// ones separately to keep the NDR algebra on the cut top loop: on a closed
/// singlet current, the two-loop vertex correction is refused.
///
/// Internal edges: `1..=7` (top loop, cut at `3` and `5`), `8`, `9` (vertex
/// gluons), `10..=12` (bottom triangle), `13`, `14` (gluons between the loops).
#[test]
fn ndr_larin_preprocessing_reads_the_selected_cutkosky_cuts() {
    test_initialise().unwrap();
    let model = utils::load_generic_model("sm");
    let mut graph = import(
        r#"digraph larin_forward_b_t {
            final_state = "t,t~"
            num = 1
            ext [style=invis, is_cut=0]
            ext -> z1 [id=0 particle=Z]
            z1 -> c1 [id=1 particle=t]
            c1 -> d1 [id=2 particle=t]
            d1 -> a1 [id=3 particle=t]
            a1 -> a2 [id=4 particle=t]
            a2 -> d2 [id=5 particle=t]
            d2 -> c2 [id=6 particle=t]
            c2 -> z1 [id=7 particle=t]
            c1 -> c2 [id=8 particle=g]
            d1 -> d2 [id=9 particle=g]
            z2 -> b1 [id=10 particle=b]
            b1 -> b2 [id=11 particle=b]
            b2 -> z2 [id=12 particle=b]
            b1 -> a1 [id=13 particle=g]
            b2 -> a2 [id=14 particle=g]
            z2 -> ext [id=15 particle=Z]
        }"#,
    );
    // The mass term alone on the propagator between the gluon vertices `a1` and
    // `a2` makes the two-loop singlet vertex convergent. It spares the expensive
    // integration of that vertex and leaves every chiral vertex as it is.
    let propagator = &mut graph.underlying[EdgeIndex(4)].num.value;
    let mass_term = propagator
        .expression()
        .replace(function!(GS.emr_mom, W_.x___).to_pattern())
        .with(Atom::Zero)
        .expand();
    assert!(!mass_term.is_zero());
    *propagator = AppliedFeynmanRule::new(mass_term).unwrap().expr;

    let mut settings = GenerationSettings::default();
    settings.uv.softct = false;
    settings.threshold_subtraction.enable_thresholds = false;
    settings.force_cuts = vec![vec!["e3".to_owned(), "e5".to_owned()]];
    // Orienting the top loop as a cycle selects no causal orientation: generation
    // integrates every counterterm of the UV forests and stops before the
    // expensive energy integration.
    settings.orientation_pattern =
        OrientationPattern::from_user_pattern("(x_,+,+,+,+,+,+,+,a_,b_,c_,d_,e_,f_,g_)").unwrap();
    let runtime: RuntimeSettings = toml::from_str(
        r#"
[kinematics]
e_cm = 500.0

[kinematics.externals]
type = "constant"

[kinematics.externals.data]
momenta = [[500.0, 0.0, 0.0, 0.0]]
helicities = ["summed_averaged"]
"#,
    )
    .unwrap();
    let pool = ThreadPoolBuilder::new()
        .num_threads(1)
        .stack_size(256 * 1024 * 1024)
        .build()
        .unwrap();
    let definition = ProcessDefinition::from_graph_list(
        slice::from_ref(&graph),
        GenerationType::CrossSection,
        &model,
    )
    .unwrap();
    let mut preprocess = |scheme| {
        settings.uv.lorentz_scheme = scheme;
        let mut cross_section =
            CrossSection::from_graph_list(graph.name.clone(), vec![graph.clone()]).unwrap();
        let error = cross_section
            .preprocess(&model, &definition, &settings, (&runtime).into(), &pool)
            .expect_err("no causal orientation is selected");
        (cross_section, error)
    };
    // A refused scheme stops generation earlier, in the UV forests.
    let (_, refusal) = preprocess(UvLorentzScheme::Conventional);
    assert!(
        refusal.chain().any(|cause| cause.is::<LorentzError>()),
        "{refusal:?}"
    );
    let (cross_section, unoriented) = preprocess(UvLorentzScheme::NdrLarin);
    assert!(
        format!("{unoriented:?}")
            .contains("orientation pattern selects no production residue maps"),
        "{unoriented:?}"
    );

    let [supergraph] = &cross_section.supergraphs[..] else {
        panic!("one supergraph expected");
    };
    let graph = &supergraph.graph;
    assert!(graph.finalized_cuts.is_empty());
    let cuts = CutStructure::new(Vec::new(), &supergraph.cuts).cutkosky_cuts;
    assert_eq!(cuts, [subgraph(graph, &[3, 5])]);
    let (one, two) = ([1, 7, 8], [1, 2, 6, 7, 8, 9]);
    for vertex in [&one[..], &two[..]] {
        assert_eq!(cut_larin_refusal(graph, &cuts, vertex), Ok(LorentzCtx::Ndr));
    }
    assert_eq!(
        cut_larin_refusal(graph, &cuts, &[10, 11, 12]),
        Ok(LorentzCtx::ClosedLarin)
    );
    // Without its cuts, the top loop reads as a closed singlet current.
    assert_eq!(
        larin_refusal(graph, &one),
        Ok(LorentzCtx::LarinCurrentVertex)
    );
    assert_eq!(
        larin_refusal(graph, &two),
        Err(LarinRefusal::CurrentCorrection)
    );
}

/// The forward graph of the interference of two singlet amplitudes, through
/// the closed top loops `L1` at `z1`, corrected by a gluon across `z1`, and
/// `L2` at `z2`, which exchange gluons with the final-state top loop. A cut
/// through `L1` and another through `L2` share one UV forest, in which `L1`
/// stays a singlet loop; only a loop that every cut crosses is no singlet.
///
/// Internal edges: `2..=6` (`L1`), `7` (gluon across `z1`), `8`, `9`, `13`,
/// `14` (gluons to the final-state loop), `10..=12` (`L2`), `15..=18`
/// (final-state loop).
#[test]
fn ndr_larin_keeps_larin_on_a_singlet_loop_that_some_cut_leaves_closed() {
    test_initialise().unwrap();
    let graph = import(
        "digraph larin_interference_t_t {
            ext [style=invis]
            ext -> z1 [id=0 particle=Z]
            z2 -> ext [id=1 particle=Z]
            z1 -> c1 [id=2 particle=t]
            c1 -> p1 [id=3 particle=t]
            p1 -> p2 [id=4 particle=t]
            p2 -> c2 [id=5 particle=t]
            c2 -> z1 [id=6 particle=t]
            c1 -> c2 [id=7 particle=g]
            p1 -> f1 [id=8 particle=g]
            p2 -> f2 [id=9 particle=g]
            z2 -> r1 [id=10 particle=t]
            r1 -> r2 [id=11 particle=t]
            r2 -> z2 [id=12 particle=t]
            r1 -> h1 [id=13 particle=g]
            r2 -> h2 [id=14 particle=g]
            f1 -> f2 [id=15 particle=t]
            f2 -> h2 [id=16 particle=t]
            h2 -> h1 [id=17 particle=t]
            h1 -> f1 [id=18 particle=t]
        }",
    );
    let vertex = [2, 6, 7];
    let (first, second) = (subgraph(&graph, &[3, 5]), subgraph(&graph, &[10, 12]));
    assert_eq!(
        cut_larin_refusal(&graph, &[first.clone(), second], &vertex),
        Ok(LorentzCtx::LarinCurrentVertex)
    );
    assert_eq!(
        cut_larin_refusal(&graph, &[first], &vertex),
        Ok(LorentzCtx::Ndr)
    );
}

/// The forward graph of `Z* -> t t~` closes the non-singlet top line through
/// both of its `Z` vertices. No UV subgraph contains that cut loop, and its
/// one- to three-loop vertex corrections keep the NDR algebra.
#[test]
fn ndr_larin_keeps_ndr_on_a_closed_line_with_two_currents() {
    test_initialise().unwrap();
    for partner in ["Z", "a"] {
        let graph = import(&format!(
            "digraph larin_forward_{partner} {{
                ext [style=invis]
                ext -> z [id=0 particle=Z]
                w -> ext [id=1 particle={partner}]
                z -> a1 [id=2 particle=t]
                a1 -> a2 [id=3 particle=t]
                a2 -> w [id=4 particle=t]
                w -> b2 [id=5 particle=t]
                b2 -> b1 [id=6 particle=t]
                b1 -> z [id=7 particle=t]
                a1 -> b1 [id=8 particle=g]
                a2 -> b2 [id=9 particle=g]
            }}"
        ));
        for vertex in [&[2, 7, 8][..], &[2, 3, 6, 7, 8, 9][..]] {
            assert_eq!(larin_refusal(&graph, vertex), Ok(LorentzCtx::Ndr));
        }
        assert!(larin_refusal(&graph, &(2..=9).collect::<Vec<_>>()).is_err());
    }
}

/// The two-loop singlet `Z d d~` vertex of a closed top triangle
/// `z -> ta -> tb -> z`, whose gluons attach to `q1` and `q2`, with `extra`
/// further gluons exchanged along the open `d` line, the outermost one between
/// the line's ends. Each gluon adds a loop outside the closed current.
///
/// Internal edges: `3`, `4`, `5` (triangle), `6`, `7` (triangle gluons), `8`
/// (`q1 -> q2`), then per extra gluon `k` the line edges into and out of the
/// previous segment and the gluon itself.
fn singlet_vertex_with_open_gluons(extra: usize) -> Graph {
    let mut edges = vec![
        "z -> ta [id=3 particle=t]".to_owned(),
        "ta -> tb [id=4 particle=t]".to_owned(),
        "tb -> z [id=5 particle=t]".to_owned(),
        "ta -> q1 [id=6 particle=g]".to_owned(),
        "tb -> q2 [id=7 particle=g]".to_owned(),
        "q1 -> q2 [id=8 particle=d]".to_owned(),
    ];
    let (mut first, mut last, mut id) = ("q1".to_owned(), "q2".to_owned(), 9);
    for k in 0..extra {
        let (before, after) = (format!("i{k}"), format!("o{k}"));
        edges.push(format!("{before} -> {first} [id={id} particle=d]"));
        edges.push(format!("{last} -> {after} [id={} particle=d]", id + 1));
        edges.push(format!("{before} -> {after} [id={} particle=g]", id + 2));
        (first, last, id) = (before, after, id + 3);
    }
    import(&format!(
        "digraph larin_open_gluons_{extra} {{
            ext [style=invis]
            ext -> z [id=0 particle=Z]
            ext -> {first} [id=1 particle=d]
            {last} -> ext [id=2 particle=d]
            {}
        }}",
        edges.join("\n            ")
    ))
}

#[test]
fn ndr_larin_admits_three_loop_singlets_outside_the_closed_current() {
    test_initialise().unwrap();
    for (extra, loops) in [(0, 2), (1, 3), (2, 4)] {
        let graph = singlet_vertex_with_open_gluons(extra);
        let internal = (3..9 + 3 * extra).collect::<Vec<_>>();
        assert_eq!(graph.n_loops(&subgraph(&graph, &internal)), loops);
        let expected = if loops <= 3 {
            Ok(LorentzCtx::ClosedLarin)
        } else {
            Err(LarinRefusal::Multiloop(loops))
        };
        assert_eq!(larin_refusal(&graph, &internal), expected);
        // NDR refuses the closed chiral loop, after its own loop bound.
        let ndr = if loops <= 3 {
            NdrRefusal::ClosedChiralLoop
        } else {
            NdrRefusal::Multiloop(loops)
        };
        assert_eq!(ndr_refusal(&graph, &internal), Some(ndr));
    }
    // A third gluon between the triangle and the open line closes a third
    // loop outside the closed current: an axial box on the triangle side.
    let graph = import(
        "digraph larin_three_gluons {
            ext [style=invis]
            ext -> z [id=0 particle=Z]
            ext -> q1 [id=1 particle=d]
            q3 -> ext [id=2 particle=d]
            z -> ta [id=3 particle=t]
            ta -> tb [id=4 particle=t]
            tb -> tc [id=5 particle=t]
            tc -> z [id=6 particle=t]
            ta -> q1 [id=7 particle=g]
            tb -> q2 [id=8 particle=g]
            tc -> q3 [id=9 particle=g]
            q1 -> q2 [id=10 particle=d]
            q2 -> q3 [id=11 particle=d]
        }",
    );
    let internal = (3..=11).collect::<Vec<_>>();
    assert_eq!(graph.n_loops(&subgraph(&graph, &internal)), 3);
    assert_eq!(
        larin_refusal(&graph, &internal),
        Ok(LorentzCtx::ClosedLarin)
    );
}

/// A closed axial top triangle `za -> a1 -> a2 -> za` exchanging two gluons
/// with a closed top triangle `zb -> b1 -> b2 -> zb` that couples to a
/// `boson`: a three-loop two-point component of degree two.
///
/// Internal edges: `2..=4` (axial triangle), `5..=7` (`boson` triangle), `8`,
/// `9` (gluons).
fn double_triangle(boson: &str) -> Graph {
    import(&format!(
        "digraph larin_double_triangle_{boson} {{
            ext [style=invis]
            ext -> za [id=0 particle=Z]
            zb -> ext [id=1 particle={boson}]
            za -> a1 [id=2 particle=t]
            a1 -> a2 [id=3 particle=t]
            a2 -> za [id=4 particle=t]
            zb -> b1 [id=5 particle=t]
            b1 -> b2 [id=6 particle=t]
            b2 -> zb [id=7 particle=t]
            a1 -> b1 [id=8 particle=g]
            a2 -> b2 [id=9 particle=g]
        }}"
    ))
}

/// A three-loop component of degree two around one closed axial loop, the
/// `Z gamma` double triangle, has a counterterm quadratic in the top mass that
/// would survive the doublet sum.
#[test]
fn ndr_larin_refuses_power_divergent_closed_components() {
    test_initialise().unwrap();
    let graph = double_triangle("a");
    let internal = (2..=9).collect::<Vec<_>>();
    assert_eq!(graph.n_loops(&subgraph(&graph, &internal)), 3);
    assert_eq!(graph.compute_dod(&subgraph(&graph, &internal)), 2);
    assert_eq!(
        larin_refusal(&graph, &internal),
        Err(LarinRefusal::PowerDivergent(2))
    );
    // The axial triangle alone is a qualified one-loop current of degree one.
    assert_eq!(
        larin_refusal(&graph, &[2, 3, 4]),
        Ok(LorentzCtx::ClosedLarin)
    );
}

/// Two closed axial loops in one component contract two Levi-Civita tensors,
/// whatever its degree of divergence: the `Z Z` double triangle of degree two
/// and the `Z Z g` double triangle of degree one, whose gluon makes the first
/// triangle a box.
#[test]
fn ndr_larin_refuses_several_closed_chiral_loops_per_component() {
    test_initialise().unwrap();
    let graph = double_triangle("Z");
    let internal = (2..=9).collect::<Vec<_>>();
    assert_eq!(graph.compute_dod(&subgraph(&graph, &internal)), 2);
    assert_eq!(
        larin_refusal(&graph, &internal),
        Err(LarinRefusal::SeveralChiralLoops(2))
    );
    // Each triangle alone is a qualified one-loop current.
    for triangle in [[2, 3, 4], [5, 6, 7]] {
        assert_eq!(
            larin_refusal(&graph, &triangle),
            Ok(LorentzCtx::ClosedLarin)
        );
    }
    // Separate components keep one closed chiral loop each.
    assert_eq!(
        larin_refusal(&graph, &[2, 3, 4, 5, 6, 7]),
        Ok(LorentzCtx::ClosedLarin)
    );

    let graph = import(
        "digraph larin_double_triangle_gluon {
            ext [style=invis]
            ext -> za [id=0 particle=Z]
            zb -> ext [id=1 particle=Z]
            ext -> a3 [id=2 particle=g]
            za -> a1 [id=3 particle=t]
            a1 -> a2 [id=4 particle=t]
            a2 -> a3 [id=5 particle=t]
            a3 -> za [id=6 particle=t]
            zb -> b1 [id=7 particle=t]
            b1 -> b2 [id=8 particle=t]
            b2 -> zb [id=9 particle=t]
            a1 -> b1 [id=10 particle=g]
            a2 -> b2 [id=11 particle=g]
        }",
    );
    let internal = (3..=11).collect::<Vec<_>>();
    assert_eq!(graph.n_loops(&subgraph(&graph, &internal)), 3);
    assert_eq!(graph.compute_dod(&subgraph(&graph, &internal)), 1);
    assert_eq!(
        larin_refusal(&graph, &internal),
        Err(LarinRefusal::SeveralChiralLoops(2))
    );
}

/// A three-loop `Z g g` component: the closed axial top loop
/// `ta -> tb -> tc -> tz -> td -> ta`, with external gluons at `ta` and `tb`,
/// whose current is corrected across `tz` by a gluon `tc -> g1`, `g2 -> td`
/// dressed with a top bubble `g1 -> g2 -> g1`.
///
/// Internal edges: `3..=7` (closed loop), `8`, `11` (gluons), `9`, `10`
/// (bubble).
fn dressed_current_correction() -> Graph {
    import(
        "digraph larin_dressed_correction {
            ext [style=invis]
            ext -> tz [id=0 particle=Z]
            ext -> ta [id=1 particle=g]
            ext -> tb [id=2 particle=g]
            ta -> tb [id=3 particle=t]
            tb -> tc [id=4 particle=t]
            tc -> tz [id=5 particle=t]
            tz -> td [id=6 particle=t]
            td -> ta [id=7 particle=t]
            tc -> g1 [id=8 particle=g]
            g1 -> g2 [id=9 particle=t]
            g2 -> g1 [id=10 particle=t]
            g2 -> td [id=11 particle=g]
        }",
    )
}

/// A three-loop `Z g g` component: the closed axial top loop
/// `ta -> tb -> tc -> tz -> td -> te -> ta`, with external gluons at `ta` and
/// `tb`, whose current is corrected by a three-gluon vertex `s` joined to
/// `tc`, `td` and `te`.
///
/// Internal edges: `3..=8` (closed loop), `9..=11` (gluons).
fn three_gluon_current_correction() -> Graph {
    import(
        "digraph larin_three_gluon_correction {
            ext [style=invis]
            ext -> tz [id=0 particle=Z]
            ext -> ta [id=1 particle=g]
            ext -> tb [id=2 particle=g]
            ta -> tb [id=3 particle=t]
            tb -> tc [id=4 particle=t]
            tc -> tz [id=5 particle=t]
            tz -> td [id=6 particle=t]
            td -> te [id=7 particle=t]
            te -> ta [id=8 particle=t]
            tc -> s [id=9 particle=g]
            td -> s [id=10 particle=g]
            te -> s [id=11 particle=g]
        }",
    )
}

#[test]
fn ndr_larin_refuses_closed_subgraphs_across_the_closed_current() {
    test_initialise().unwrap();
    for (graph, internal) in [
        (dressed_current_correction(), (3..=11).collect::<Vec<_>>()),
        (three_gluon_current_correction(), (3..=11).collect()),
    ] {
        let component = subgraph(&graph, &internal);
        assert_eq!(graph.n_loops(&component), 3);
        assert_eq!(graph.compute_dod(&component), 1);
        assert_eq!(
            larin_refusal(&graph, &internal),
            Err(LarinRefusal::CurrentCorrection),
            "{}",
            graph.name
        );
    }
    // The same corrections on the loop cut open are two-loop vertex
    // subgraphs, whose finite non-singlet renormalization is not qualified.
    for (graph, vertex) in [
        (dressed_current_correction(), &[5, 6, 8, 9, 10, 11][..]),
        (three_gluon_current_correction(), &[5, 6, 7, 9, 10, 11][..]),
    ] {
        assert_eq!(graph.n_loops(&subgraph(&graph, vertex)), 2);
        assert_eq!(
            larin_refusal(&graph, vertex),
            Err(LarinRefusal::CurrentCorrection),
            "{}",
            graph.name
        );
    }
    // Without the gluon to `td`, the bubble on a gluon leaving the subgraph
    // stays outside the closed current.
    let graph = dressed_current_correction();
    let internal = [3, 4, 5, 6, 7, 8, 9, 10];
    assert_eq!(graph.n_loops(&subgraph(&graph, &internal)), 2);
    assert_eq!(
        larin_refusal(&graph, &internal),
        Ok(LorentzCtx::ClosedLarin)
    );
    // Without the gluon to `te`, the three-gluon vertex sends the momentum of
    // the other two gluons out of the subgraph.
    let graph = three_gluon_current_correction();
    let internal = [3, 4, 5, 6, 7, 8, 9, 10];
    assert_eq!(graph.n_loops(&subgraph(&graph, &internal)), 2);
    assert_eq!(
        larin_refusal(&graph, &internal),
        Ok(LorentzCtx::ClosedLarin)
    );
}

/// Three-loop singlet `Z d d~` vertices of a closed top triangle
/// `z -> ta -> tb -> z` whose gluons reach the open `d` line through a top
/// bubble or a three-gluon vertex: their corrections leave the closed current.
#[test]
fn ndr_larin_admits_three_loop_singlets_with_dressed_bridges() {
    test_initialise().unwrap();
    let bubble = import(
        "digraph larin_bridge_bubble {
            ext [style=invis]
            ext -> z [id=0 particle=Z]
            ext -> q1 [id=1 particle=d]
            q2 -> ext [id=2 particle=d]
            z -> ta [id=3 particle=t]
            ta -> tb [id=4 particle=t]
            tb -> z [id=5 particle=t]
            ta -> g1 [id=6 particle=g]
            g1 -> g2 [id=7 particle=t]
            g2 -> g1 [id=8 particle=t]
            g2 -> q1 [id=9 particle=g]
            tb -> q2 [id=10 particle=g]
            q1 -> q2 [id=11 particle=d]
        }",
    );
    let three_gluon = import(
        "digraph larin_bridge_three_gluon {
            ext [style=invis]
            ext -> z [id=0 particle=Z]
            ext -> q1 [id=1 particle=d]
            q3 -> ext [id=2 particle=d]
            z -> ta [id=3 particle=t]
            ta -> tb [id=4 particle=t]
            tb -> z [id=5 particle=t]
            ta -> s [id=6 particle=g]
            s -> q1 [id=7 particle=g]
            s -> q2 [id=8 particle=g]
            tb -> q3 [id=9 particle=g]
            q1 -> q2 [id=10 particle=d]
            q2 -> q3 [id=11 particle=d]
        }",
    );
    let internal = (3..=11).collect::<Vec<_>>();
    for graph in [bubble, three_gluon] {
        let component = subgraph(&graph, &internal);
        assert_eq!(graph.n_loops(&component), 3);
        assert!(graph.compute_dod(&component) <= 1);
        assert_eq!(
            larin_refusal(&graph, &internal),
            Ok(LorentzCtx::ClosedLarin),
            "{}",
            graph.name
        );
    }
}
