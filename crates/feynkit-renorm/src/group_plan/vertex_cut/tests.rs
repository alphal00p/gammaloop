use serde_json::{Value, json};

use super::*;

const CUT: VertexCut = VertexCut::LoopOrderZero;
const REST: VertexCut = VertexCut::Counterterms;
const TREE: Vertex<'static> = Vertex { rule: "S0_a", loop_order: 0, role: Role::Tree, operator: "S0" };

/// A vertex of the rule `<operator>_<any>`.
fn vertex(rule: &'static str, loop_order: u64, role: Role) -> Vertex<'static> {
    Vertex { rule, loop_order, role, operator: rule.rsplit_once('_').unwrap().0 }
}

fn stamped(v: Value) -> Value {
    json!({ MAX_VERTEX_LOOP_ORDER_FIELD: v })
}

#[test]
fn the_two_cuts_have_one_value_each_and_exclude_each_other() {
    assert_eq!(VertexCut::default(), VertexCut::Uncut);
    assert_eq!(VertexCut::parse(None, None), Ok(VertexCut::Uncut));
    assert_eq!(VertexCut::parse(Some("0"), None), Ok(CUT));
    assert_eq!(VertexCut::parse(None, Some("1")), Ok(REST));
    let table = |t: &str| VertexCut::read_table(&t.parse::<toml::Table>().unwrap());
    let both = [
        VertexCut::parse(Some("0"), Some("1")),
        VertexCut::of_numbers(Some(0), Some(1)),
        VertexCut::read_stamp(&json!({"max_vertex_loop_order": 0, "min_vertex_loop_order": 1})),
        table("max_vertex_loop_order = 0\nmin_vertex_loop_order = 1"),
    ];
    for r in both {
        assert!(r.unwrap_err().starts_with(UNKNOWN_VERTEX_CUT));
    }
    for cut in [VertexCut::Uncut, CUT, REST] {
        let mut d = json!({});
        cut.stamp(&mut d);
        assert_eq!(VertexCut::read_stamp(&d), Ok(cut));
        assert_eq!(table(&toml::to_string(&d).unwrap()), Ok(cut));
    }
    for bad in ["0", "2", "01", "", " 1"] {
        assert!(VertexCut::parse(None, Some(bad)).unwrap_err().starts_with(UNKNOWN_VERTEX_CUT), "{bad:?}");
    }
    for bad in [json!(null), json!(0), json!(2), json!(1.0), json!("1"), json!(true)] {
        let d = json!({ MIN_VERTEX_LOOP_ORDER_FIELD: bad });
        assert!(VertexCut::read_stamp(&d).unwrap_err().starts_with(UNKNOWN_VERTEX_CUT), "{d}");
    }
    assert_eq!(VertexCut::read_stamp(&json!({})), Ok(VertexCut::Uncut));
    assert_eq!(VertexCut::read_stamp(&stamped(json!(0))), Ok(CUT));
    for bad in ["1", "00", "", "-0", " 0", "none"] {
        assert!(VertexCut::parse(Some(bad), None).unwrap_err().starts_with(UNKNOWN_VERTEX_CUT), "{bad:?}");
    }
    for bad in [json!(null), json!(1), json!(-1), json!(0.0), json!("0"), json!(false), json!([0]), json!({})] {
        assert!(VertexCut::read_stamp(&stamped(bad.clone())).unwrap_err().starts_with(UNKNOWN_VERTEX_CUT), "{bad}");
    }
    for bad in ["1", "-1", "0.0", "\"0\"", "false"] {
        assert!(table(&format!("max_vertex_loop_order = {bad}")).unwrap_err().starts_with(UNKNOWN_VERTEX_CUT), "{bad}");
    }
}

/// The serde form is that of a table with the key `max_vertex_loop_order` alone.
#[test]
fn only_the_first_cut_is_a_value_of_its_key() {
    assert_eq!((json!(CUT), serde_json::from_value::<VertexCut>(json!(0)).unwrap()), (json!(0), CUT));
    for cut in [VertexCut::Uncut, REST] {
        assert!(serde_json::to_value(cut).unwrap_err().to_string().contains(MAX_VERTEX_LOOP_ORDER_FIELD));
    }
    for bad in [json!(null), json!(1), json!("0"), json!(0.0)] {
        assert!(serde_json::from_value::<VertexCut>(bad.clone()).is_err(), "{bad}");
    }
}

#[test]
fn a_document_without_a_cut_is_not_touched() {
    let mut d = json!({"order": 3});
    VertexCut::Uncut.stamp(&mut d);
    assert_eq!(d, json!({"order": 3}));
    CUT.stamp(&mut d);
    assert_eq!(d, json!({"order": 3, "max_vertex_loop_order": 0}));
}

#[test]
fn the_cut_keeps_the_graphs_with_as_many_loops_as_the_order() {
    assert_eq!(VertexCut::Uncut.loops(3).collect::<Vec<_>>(), [1, 2, 3]);
    assert_eq!(CUT.loops(3).collect::<Vec<_>>(), [3]);
    assert!(CUT.check_order(1).unwrap_err().starts_with(UNKNOWN_VERTEX_CUT));
    assert_eq!((CUT.check_order(2), VertexCut::Uncut.check_order(1)), (Ok(()), Ok(())));
    // a vertex above the cut, then the loops, each named with the graph
    assert_eq!(CUT.check_graph("g", 3, 3, 1, [TREE, vertex("Delta1_b", 0, Role::Breaking)]), Ok(()));
    // a counterterm whose loop order the model states as 0 is a counterterm still
    for (loops, order, role) in [(2, 1, Role::CtFinite), (3, 1, Role::Tree), (3, 0, Role::CtFinite)] {
        let e = CUT.check_graph("g", 3, loops, 0, [TREE, vertex("DeltaS1_b", order, role)]).unwrap_err();
        assert!(e.starts_with(VERTEX_ABOVE_CUT) && e.contains("graph g") && e.contains("DeltaS1_b"), "{e}");
    }
    for loops in [0, 2, 4] {
        let e = CUT.check_graph("g", 3, loops, 0, [TREE]).unwrap_err();
        assert!(e.starts_with(VERTEX_ABOVE_CUT) && e.contains(&format!("{loops} integration loops")), "{e}");
    }
    assert_eq!(VertexCut::Uncut.check_graph("g", 3, 2, 0, [vertex("DeltaS1_b", 1, Role::CtFinite)]), Ok(()));
}

/// What a graph of campaign B may hold: no singular counterterm, no rule of bookkeeping A, and as many breaking
/// vertices as its ghost number, each `Delta1`, `a1` or `a2`.
#[test]
fn a_graph_with_a_counterterm_vertex_has_no_singular_one_and_its_ghost_numbers_breaking_vertices() {
    use Role::{Breaking, CtFinite, CtSingular, Source};
    let finite = vertex("DeltaS1_a", 1, CtFinite);
    let delta = vertex("Delta1_a", 0, Breaking);
    let check = |loops, ghost, vertices: &[Vertex<'static>]| REST.check_graph("g", 3, loops, ghost, vertices.iter().copied());
    for (loops, ghost, vertices) in [
        (2, 0, vec![TREE, finite]),
        (1, 0, vec![vertex("S0_b", 0, Source), vertex("DeltaS2_a", 2, CtFinite)]),
        (2, 1, vec![TREE, finite, delta]),
        (2, 1, vec![TREE, vertex("a1_a", 1, Breaking)]),
        (1, 1, vec![finite, vertex("a1_a", 1, Breaking)]),
        (1, 1, vec![TREE, vertex("a2_a", 2, Breaking)]),
    ] {
        assert_eq!(check(loops, ghost, &vertices), Ok(()), "{vertices:?}");
    }
    for (loops, ghost, vertices, name, says) in [
        (2, 0, vec![TREE, vertex("deltaS1_a", 1, CtSingular)], VERTEX_ABOVE_CUT, "deltaS1_a, a singular counterterm"),
        (1, 0, vec![TREE, vertex("deltaS2_a", 2, CtSingular)], VERTEX_ABOVE_CUT, "deltaS2_a, a singular counterterm"),
        (2, 1, vec![finite, delta, delta], BREAKING_COUNT, "at ghost number 1"),
        (1, 1, vec![vertex("a1_a", 1, Breaking), vertex("a1_a", 1, Breaking)], BREAKING_COUNT, "at ghost number 1"),
        (2, 1, vec![TREE, finite], BREAKING_COUNT, "breaking vertices []"),
        (2, 0, vec![finite, delta], BREAKING_COUNT, "at ghost number 0"),
        (2, 1, vec![TREE, vertex("bd_DeltaS1_a", 1, Breaking)], BREAKING_COUNT, "bd_DeltaS1"),
        (1, 1, vec![TREE, vertex("bd_deltaS2_a", 2, Breaking)], BREAKING_COUNT, "bd_deltaS2"),
        (1, 1, vec![TREE, vertex("a1_a", 2, Breaking)], BREAKING_COUNT, "(\"a1\", 2)"),
    ] {
        let e = check(loops, ghost, &vertices).unwrap_err();
        assert!(e.starts_with(name) && e.contains("graph g") && e.contains(says), "{e}");
    }
    // in campaign A too
    let e = CUT.check_graph("g", 3, 3, 0, [TREE, vertex("deltaS1_a", 0, CtSingular)]).unwrap_err();
    assert!(e.starts_with(VERTEX_ABOVE_CUT), "{e}");
    assert!(CUT.check_graph("g", 3, 3, 1, [TREE]).unwrap_err().starts_with(BREAKING_COUNT));
}

/// Every graph of the order is in exactly one of the two runs, by its loops, its vertices and both together.
#[test]
fn the_complement_keeps_every_other_graph_of_the_order() {
    assert_eq!(REST.loops(3).collect::<Vec<_>>(), [1, 2]);
    assert!(REST.check_order(1).unwrap_err().starts_with(UNKNOWN_VERTEX_CUT));
    // (loops, the loop orders of the counterterm vertices): the graphs of order 3
    for (loops, inserted) in [(3, vec![]), (2, vec![1]), (1, vec![1, 1]), (1, vec![2])] {
        let graph = || std::iter::once(TREE).chain(inserted.iter().map(|n| vertex("DeltaS_b", *n, Role::CtFinite)));
        assert_eq!(CUT.check_graph("g", 3, loops, 0, graph()).is_ok(), inserted.is_empty());
        assert_eq!(REST.check_graph("g", 3, loops, 0, graph()).is_ok(), !inserted.is_empty());
        assert_eq!(VertexCut::Uncut.check_graph("g", 3, loops, 0, graph()), Ok(()));
    }
    // a graph of another order, and a counterterm whose loop order the model states as 0, are in neither
    for (loops, inserted) in [(2, 2), (1, 1), (3, 1), (0, 3), (3, 0)] {
        let graph = [TREE, vertex("DeltaS_b", inserted, Role::CtFinite)];
        let e = REST.check_graph("g", 3, loops, 0, graph).unwrap_err();
        assert!(e.starts_with(VERTEX_CUT_OVERLAP) && e.contains("graph g"), "{e}");
        assert!(CUT.check_graph("g", 3, loops, 0, graph).unwrap_err().starts_with(VERTEX_ABOVE_CUT));
    }
}

#[test]
fn a_consumer_of_a_complete_order_refuses_the_cut_by_name() {
    let e = REST.require_uncut("the plan").unwrap_err();
    assert!(e.starts_with(COMPLEMENT_ALONE) && e.contains("the plan") && e.contains("without a counterterm"), "{e}");
    assert_eq!(VertexCut::Uncut.require_uncut("the plan"), Ok(()));
    let e = CUT.require_uncut("the plan").unwrap_err();
    assert!(e.starts_with(VERTEX_CUT_ALONE) && e.contains("the plan"), "{e}");
}
