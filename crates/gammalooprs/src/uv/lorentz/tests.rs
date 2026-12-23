//! Admission of chiral UV subgraphs under the NDR and BMHV schemes, read from
//! the fermion paths of Standard Model fixture graphs.

use idenso::representations::Bispinor;
use idenso::tensor::{AlgebraSettings, ContractSettings};
use idenso::{bis, gamma5};
use linnet::half_edge::involution::EdgeIndex;
use linnet::half_edge::subgraph::SubSetOps;
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::representation::RepName;
use spenso::structure::slot::{DummyAind, ParseableAind};
use spenso::trace;
use symbolica::function;

use super::*;
use crate::initialisation::test_initialise;
use crate::numerator::AppliedFeynmanRule;
use crate::utils::{self, GS};
use crate::uv::uv_graph::UltravioletGraph;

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
    match LorentzCtx::resolve(UvLorentzScheme::Ndr, graph, &subgraph(graph, edges)) {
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
    match LorentzCtx::resolve(UvLorentzScheme::Bmhv, graph, &subgraph(graph, edges)) {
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
            &subgraph(&axial, &internal)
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

/// Idenso may absorb a barred port's dummy into the vector it contracts. Both
/// spellings of the embedded port project to the same full component, and
/// other compact occurrences of that vector are left alone.
#[test]
fn bmhv_projects_indexed_and_compacted_barred_ports() -> Result<()> {
    test_initialise()?;
    let spaces = LorentzCtx::bmhv_spaces();
    let lorentz = LorentzCtx::BmhvAxial(spaces);
    let full = spaces.full_rep();
    let barred = spaces.bar_rep();
    let port = |n: usize| full.to_symbolic([Atom::from(Aind::Normal(n))]);
    let dummy = barred.to_symbolic([Aind::new_dummy().to_atom()]);
    let vector = |edge: usize, slot: &Atom| function!(GS.emr_mom, edge, slot);
    let compact = |edge: usize| vector(edge, &barred.to_symbolic([]));
    let square = function!(SPENSO_TAG.dot, compact(1), compact(1));

    let (mu, nu) = (port(21), port(22));
    let embedded = ETS.proj_literal(&mu, compact(1))
        * ETS.proj_literal(&nu, &dummy)
        * vector(2, &dummy)
        * &square;
    let projected = lorentz.project_physical_ports(SymbolicTensor::infer_indexed(embedded)?)?;
    assert_eq!(
        projected.expression(),
        &(vector(1, &mu) * vector(2, &nu) * &square)
    );

    // Bar, simplify, contract and project: the sequence restores a vector port,
    // whichever spelling the algebra leaves behind.
    let source = SymbolicTensor::infer_indexed(vector(1, &mu))?;
    let simplified = lorentz
        .bar_open_ports(source.clone())?
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(lorentz.gamma_settings()),
            epsilon: true,
            ..Default::default()
        })?
        .contract(ContractSettings {
            collect_chains: false,
            collect_traces: false,
            ..Default::default()
        })?;
    assert_eq!(
        lorentz.project_physical_ports(simplified)?.expression(),
        source.expression()
    );
    Ok(())
}

fn larin_refusal(graph: &Graph, edges: &[usize]) -> Result<LorentzCtx, LarinRefusal> {
    match LorentzCtx::resolve(UvLorentzScheme::NdrLarin, graph, &subgraph(graph, edges)) {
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

#[test]
fn ndr_larin_refuses_closed_current_corrections_and_three_loops() {
    test_initialise().unwrap();
    let graph = corrected_triangle();
    let corrected = [3, 4, 5, 6, 7, 8];
    assert_eq!(graph.n_loops(&subgraph(&graph, &corrected)), 2);
    assert_eq!(
        larin_refusal(&graph, &corrected),
        Err(LarinRefusal::CurrentCorrection)
    );
    // Without the gluon across `tz`, the one-loop pentagon is admitted.
    assert_eq!(
        larin_refusal(&graph, &[3, 4, 5, 6, 7]),
        Ok(LorentzCtx::ClosedLarin)
    );
    let three = [3, 4, 5, 6, 7, 8, 9, 10, 11];
    assert_eq!(graph.n_loops(&subgraph(&graph, &three)), 3);
    assert_eq!(
        larin_refusal(&graph, &three),
        Err(LarinRefusal::Multiloop(3))
    );
}
