//! Dependency order for layered layouts.
//!
//! Linnest ranks layers by vertex order, not by edge direction. Listing the
//! vertices so that edges point forward makes arrows flow with the ranks.
use std::mem;

use linnet::half_edge::involution::{Flow, HedgePair, Orientation};
use linnet::parser::{CompassPt, DotGraph};

use super::Direction;

/// Vertices sorted so that the arrow of every edge outside a cycle points
/// forward. Sources come first, and ties keep the graph's own order.
pub(super) fn dependency_order(graph: &DotGraph) -> Vec<usize> {
    let mut successors = vec![Vec::new(); graph.node_bound()];
    let mut has_parent = vec![false; graph.node_bound()];
    for (pair, _, edge) in graph.iter_edges() {
        if let HedgePair::Paired { source, sink } = pair {
            let (mut source, mut sink) = (graph.node_id(source).0, graph.node_id(sink).0);
            if edge.orientation == Orientation::Reversed {
                mem::swap(&mut source, &mut sink);
            }
            if source != sink {
                successors[source].push(sink);
                has_parent[sink] = true;
            }
        }
    }
    // Reversed postorder is topological. Visiting backwards keeps ties in order.
    let nodes = graph.iter_nodes().map(|(node, ..)| node.0);
    let (inner, sources): (Vec<_>, Vec<_>) = nodes.partition(|&node| has_parent[node]);
    let mut visited = vec![false; graph.node_bound()];
    let mut postorder = Vec::with_capacity(inner.len() + sources.len());
    // Cycles without a source start at their first vertex.
    for root in sources.into_iter().rev().chain(inner) {
        let mut stack = vec![(root, false)];
        while let Some((node, finished)) = stack.pop() {
            if finished {
                postorder.push(node);
            } else if !mem::replace(&mut visited[node], true) {
                stack.push((node, true));
                stack.extend(successors[node].iter().map(|&next| (next, false)));
            }
        }
    }
    postorder.reverse();
    postorder
}

/// Lay legs along the ranks: arrows enter from before their vertex and leave
/// past it, unless the author chose a side with a port.
pub(super) fn point_legs_onward(graph: &mut DotGraph, direction: Direction) {
    let (before, after) = match direction {
        // Linnest already puts legs without a port above their vertex.
        Direction::Down => (None, CompassPt::S),
        Direction::Right => (Some(CompassPt::W), CompassPt::E),
    };
    let turned: Vec<_> = graph
        .iter_edges()
        .filter_map(|(pair, _, edge)| {
            let HedgePair::Unpaired { hedge, flow } = pair else {
                return None;
            };
            let leaves = (flow == Flow::Source) != (edge.orientation == Orientation::Reversed);
            let side = if leaves { Some(after) } else { before };
            side.filter(|_| graph[hedge].compasspt.is_none())
                .map(|side| (hedge, side))
        })
        .collect();
    for (hedge, side) in turned {
        graph[hedge].compasspt = Some(side);
    }
}

/// The side of its vertex that each edge leaves from, for legs with a port.
pub(super) fn leg_sides(graph: &DotGraph) -> Vec<Option<CompassPt>> {
    let mut sides = vec![None; graph.n_edges()];
    for (pair, edge, _) in graph.iter_edges() {
        if let HedgePair::Unpaired { hedge, .. } = pair {
            sides[edge.0] = graph[hedge].compasspt;
        }
    }
    sides
}

#[cfg(test)]
mod tests {
    use linnet::half_edge::NodeIndex;

    use super::super::parse_dot;
    use super::*;

    fn order(dot: &str) -> Vec<String> {
        let graph = parse_dot(dot).unwrap();
        dependency_order(&graph)
            .into_iter()
            .map(|node| graph.graph[NodeIndex(node)].name.clone().unwrap())
            .collect()
    }

    #[test]
    fn edges_point_forward_whatever_the_names() {
        assert_eq!(
            order("digraph { z -> m; m -> a; z -> b; b -> a; }"),
            ["z", "b", "m", "a"]
        );
    }

    #[test]
    fn cycles_and_isolated_vertices_are_listed_once() {
        let mut nodes = order("digraph { a -> b; b -> c; c -> a; c -> c; d; }");
        nodes.sort();
        assert_eq!(nodes, ["a", "b", "c", "d"]);
    }

    #[test]
    fn reversed_arrows_reverse_the_order() {
        assert_eq!(order("digraph { a -> b [dir=back]; }"), ["b", "a"]);
        assert_eq!(
            order("digraph { a -> b [dir=back]; c -> b; a -> d; }"),
            ["c", "b", "a", "d"]
        );
    }

    /// The ports of all edges once the legs point along `direction`, sorted.
    fn leg_ports(dot: &str, direction: Direction) -> Vec<String> {
        let mut graph = parse_dot(dot).unwrap();
        point_legs_onward(&mut graph, direction);
        let sides = leg_sides(&graph).into_iter().flatten();
        let mut ports: Vec<_> = sides.map(|side| side.to_string()).collect();
        ports.sort();
        ports
    }

    #[test]
    fn legs_follow_the_ranks_unless_they_have_a_port() {
        let dot = "digraph { ext [style=invis]; ext -> a; a -> b; b -> ext; a:n -> ext; }";
        // Without a port, the incoming leg already starts above its vertex.
        assert_eq!(leg_ports(dot, Direction::Down), ["n", "s"]);
        assert_eq!(leg_ports(dot, Direction::Right), ["e", "n", "w"]);
    }

    #[test]
    fn reversed_legs_change_sides() {
        let dot = "digraph { ext [style=invis]; ext -> a [dir=back]; a -> b; }";
        assert_eq!(leg_ports(dot, Direction::Down), ["s"]);
        assert_eq!(leg_ports(dot, Direction::Right), ["e"]);
        let dot = "digraph { ext [style=invis]; a -> b; b -> ext [dir=back]; }";
        assert!(leg_ports(dot, Direction::Down).is_empty());
        assert_eq!(leg_ports(dot, Direction::Right), ["w"]);
    }
}
