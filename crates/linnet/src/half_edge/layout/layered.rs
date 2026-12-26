use std::collections::{BTreeMap, HashSet};

use cgmath::{EuclideanSpace, InnerSpace, Point2, Vector2};

use crate::half_edge::involution::{EdgeIndex, EdgeVec, HedgePair};
use crate::half_edge::nodestore::Topology;
use crate::half_edge::subgraph::SubSetLike;
use crate::half_edge::{HedgeGraph, NodeIndex, NodeVec};

/// The neighbors of every item in the real rank on one side, sorted by their
/// position, with the weight of their segment.
type RankNeighbors = Vec<Vec<(usize, f64)>>;

/// Relaxation passes that straighten the edges of a stable layered layout.
const STABLE_PASSES: usize = 4;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LayeredProfile {
    Dot,
    Stable,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LayeredRankAlign {
    #[default]
    Center,
    Start,
    End,
}

#[derive(Debug, Clone)]
pub struct LayeredConfig {
    pub profile: LayeredProfile,
    pub layer_gap: f64,
    pub node_gap: f64,
    pub edge_gap: f64,
    pub route_edge_weight: f64,
    pub route_exit_weight: f64,
    pub route_label_width_scale: f64,
    pub route_label_width_cap: f64,
    pub sweeps: usize,
    pub roots: Vec<NodeIndex>,
    pub rank_same: Vec<Vec<NodeIndex>>,
    pub include_all_nodes: bool,
    pub rank_align: LayeredRankAlign,
}

impl Default for LayeredConfig {
    fn default() -> Self {
        Self {
            profile: LayeredProfile::Dot,
            layer_gap: 1.2,
            node_gap: 0.9,
            edge_gap: 0.35,
            route_edge_weight: 0.15,
            route_exit_weight: 4.0,
            route_label_width_scale: 1.0,
            route_label_width_cap: 2.0,
            sweeps: 8,
            roots: Vec::new(),
            rank_same: Vec::new(),
            include_all_nodes: true,
            rank_align: LayeredRankAlign::Center,
        }
    }
}

#[derive(Debug, Clone)]
pub struct LayeredGeometry {
    pub node_ranks: NodeVec<Option<usize>>,
    pub node_widths: NodeVec<f64>,
    pub node_heights: NodeVec<f64>,
    pub edge_label_widths: EdgeVec<f64>,
    pub edge_label_heights: EdgeVec<f64>,
    pub edge_minlens: EdgeVec<usize>,
    pub edge_weights: EdgeVec<f64>,
    pub edge_source_exits: EdgeVec<LayeredRouteExit>,
    pub edge_sink_exits: EdgeVec<LayeredRouteExit>,
    pub edge_constrained: EdgeVec<bool>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LayeredRouteExit {
    #[default]
    Auto,
    Up,
    Down,
}

#[derive(Debug, Clone)]
pub struct LayeredOutput {
    pub node_positions: NodeVec<Option<Point2<f64>>>,
    pub edge_positions: EdgeVec<Option<Point2<f64>>>,
    pub edge_routes: EdgeVec<LayeredEdgeRoute>,
    pub ranks: NodeVec<Option<usize>>,
}

#[derive(Debug, Clone, Default)]
pub struct LayeredEdgeRoute {
    pub source: Vec<Point2<f64>>,
    pub sink: Vec<Point2<f64>>,
}

#[derive(Debug, Clone)]
struct LayoutEdge {
    edge: EdgeIndex,
    source: NodeIndex,
    sink: NodeIndex,
    rank_edge: bool,
}

#[derive(Debug, Clone)]
enum ItemKind {
    Real(NodeIndex),
    Dummy,
}

#[derive(Debug, Clone)]
struct Item {
    kind: ItemKind,
    rank: usize,
    width: f64,
    height: f64,
    order_key: f64,
    x: f64,
}

#[derive(Debug, Clone)]
struct SameRankEdge {
    edge: EdgeIndex,
    start_x: f64,
    end_x: f64,
    sink: NodeIndex,
}

impl<E, V, H, N: Topology> HedgeGraph<E, V, H, N> {
    pub fn layered_layout<S: SubSetLike>(
        &self,
        subgraph: &S,
        config: &LayeredConfig,
        geometry: &LayeredGeometry,
    ) -> LayeredOutput {
        let included = self.layered_included_nodes(subgraph, config.include_all_nodes);
        let ordered_nodes = self.layered_ordered_nodes(&included, &config.roots);
        let order = self.layered_order_positions(&ordered_nodes);
        let selected_edges = self.layered_selected_edges(subgraph, &included);
        let route_edges = self.layered_route_edges(&included, &selected_edges);
        let same_rank_group = self.layered_same_rank_groups(&included, &config.rank_same);
        let ranks = self.layered_ranks(
            &included,
            &ordered_nodes,
            &order,
            &selected_edges,
            &same_rank_group,
            geometry,
        );
        let layout_order = if config.profile == LayeredProfile::Dot {
            self.layered_hierarchy_order(&included, &ordered_nodes, &order, &selected_edges, &ranks)
        } else {
            order.iter().map(|&position| position as f64).collect()
        };

        let included_count = included.iter().filter(|(_, included)| **included).count();
        if included_count == 0 {
            return LayeredOutput {
                node_positions: self.new_nodevec(|_, _, _| None),
                edge_positions: self.new_edgevec(|_, _, _| None),
                edge_routes: (0..self.n_edges())
                    .map(|_| LayeredEdgeRoute::default())
                    .collect(),
                ranks: self.new_nodevec(|_, _, _| None),
            };
        }

        let mut layout = LayeredWorkspace::new(
            self,
            config,
            geometry,
            &included,
            &ordered_nodes,
            &layout_order,
            &route_edges,
            &ranks,
        );
        layout.order_items();
        layout.assign_initial_x();
        layout.straighten();
        let lane_offsets = layout.same_rank_lane_offsets();
        let rank_track_heights = layout.rank_track_heights(&lane_offsets);
        let rank_heights = layout.rank_heights();
        let rank_y = layout.rank_y_positions(&rank_track_heights, &rank_heights);
        layout.into_output(&ranks, &route_edges, &lane_offsets, &rank_y, &rank_heights)
    }

    fn layered_included_nodes<S: SubSetLike>(
        &self,
        subgraph: &S,
        include_all_nodes: bool,
    ) -> NodeVec<bool> {
        // Nodes absorbed by pending identifications are never laid out.
        let mut included =
            self.new_nodevec(|node, _, _| include_all_nodes && self.node_store.is_live(node));
        if !include_all_nodes {
            for hedge in subgraph.included_iter() {
                included[self.node_id(hedge)] = true;
            }
        }
        included
    }

    fn layered_ordered_nodes(
        &self,
        included: &NodeVec<bool>,
        roots: &[NodeIndex],
    ) -> Vec<NodeIndex> {
        let mut seen = vec![false; self.node_bound()];
        let mut nodes = Vec::new();

        for &root in roots {
            if root.0 < seen.len() && included[root] && !seen[root.0] {
                seen[root.0] = true;
                nodes.push(root);
            }
        }

        for (node, &is_included) in included.iter() {
            if is_included && !seen[node.0] {
                seen[node.0] = true;
                nodes.push(node);
            }
        }

        nodes
    }

    fn layered_order_positions(&self, ordered_nodes: &[NodeIndex]) -> Vec<usize> {
        let mut order = vec![usize::MAX; self.node_bound()];
        for (position, &node) in ordered_nodes.iter().enumerate() {
            order[node.0] = position;
        }
        order
    }

    fn layered_selected_edges<S: SubSetLike>(
        &self,
        subgraph: &S,
        included: &NodeVec<bool>,
    ) -> Vec<LayoutEdge> {
        self.iter_edges_of(subgraph)
            .filter_map(|(pair, edge, _)| match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    let source = self.node_id(source);
                    let sink = self.node_id(sink);
                    (source != sink && included[source] && included[sink]).then_some(LayoutEdge {
                        edge,
                        source,
                        sink,
                        rank_edge: true,
                    })
                }
                HedgePair::Unpaired { .. } => None,
            })
            .collect()
    }

    fn layered_route_edges(
        &self,
        included: &NodeVec<bool>,
        selected_edges: &[LayoutEdge],
    ) -> Vec<LayoutEdge> {
        let mut rank_edge = (0..self.n_edges()).map(|_| false).collect::<EdgeVec<_>>();
        for edge in selected_edges {
            rank_edge[edge.edge] = true;
        }

        self.iter_edges()
            .filter_map(|(pair, edge, _)| match pair {
                HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => {
                    let source = self.node_id(source);
                    let sink = self.node_id(sink);
                    (source != sink && included[source] && included[sink]).then_some(LayoutEdge {
                        edge,
                        source,
                        sink,
                        rank_edge: rank_edge[edge],
                    })
                }
                HedgePair::Unpaired { .. } => None,
            })
            .collect()
    }

    fn layered_same_rank_groups(
        &self,
        included: &NodeVec<bool>,
        groups: &[Vec<NodeIndex>],
    ) -> NodeVec<Option<usize>> {
        let mut group_by_node = self.new_nodevec(|_, _, _| None::<usize>);
        let mut merged: Vec<_> = (0..groups.len()).collect();
        for (group_index, group) in groups.iter().enumerate() {
            for &node in group {
                if node.0 < self.node_bound() && included[node] {
                    // Same-rank constraints are transitive across overlapping groups.
                    if let Some(previous) = group_by_node[node] {
                        let current_root = find_disjoint_root(&mut merged, group_index);
                        let previous_root = find_disjoint_root(&mut merged, previous);
                        merged[previous_root] = current_root;
                    }
                    group_by_node[node] = Some(group_index);
                }
            }
        }
        self.new_nodevec(|node, _, _| {
            group_by_node[node].map(|group| find_disjoint_root(&mut merged, group))
        })
    }

    fn layered_ranks(
        &self,
        included: &NodeVec<bool>,
        ordered_nodes: &[NodeIndex],
        order: &[usize],
        selected_edges: &[LayoutEdge],
        same_rank_group: &NodeVec<Option<usize>>,
        geometry: &LayeredGeometry,
    ) -> NodeVec<usize> {
        let mut ranks = self.new_nodevec(|node, _, _| geometry.node_ranks[node].unwrap_or(0));
        let same_rank_groups = self.valid_rank_same_groups(included, same_rank_group);
        let mut dag_edges = selected_edges
            .iter()
            .filter_map(|edge| {
                if !geometry.edge_constrained[edge.edge] {
                    return None;
                }
                if same_rank_group[edge.source].is_some()
                    && same_rank_group[edge.source] == same_rank_group[edge.sink]
                {
                    return None;
                }
                let minlen = geometry.edge_minlens[edge.edge].max(1);
                let weight = geometry.edge_weights[edge.edge].max(0.05);
                let (source, sink) = if order[edge.source.0] <= order[edge.sink.0] {
                    (edge.source, edge.sink)
                } else {
                    (edge.sink, edge.source)
                };
                if geometry.node_ranks[sink].is_some() {
                    None
                } else {
                    Some((source, sink, minlen, weight))
                }
            })
            .collect::<Vec<_>>();

        dag_edges.sort_by_key(|(source, sink, _, _)| (order[source.0], order[sink.0]));

        let max_iterations = ordered_nodes
            .len()
            .saturating_add(selected_edges.len())
            .max(1);
        for _ in 0..max_iterations {
            let mut changed = false;
            for &(source, sink, minlen, _) in &dag_edges {
                let target = ranks[source].saturating_add(minlen);
                if ranks[sink] < target {
                    ranks[sink] = target;
                    changed = true;
                }
            }

            for (&group_index, group) in &same_rank_groups {
                let group_rank = group
                    .iter()
                    .filter_map(|&node| geometry.node_ranks[node])
                    .max()
                    .unwrap_or_else(|| group.iter().map(|&node| ranks[node]).max().unwrap_or(0));
                for node in group {
                    if same_rank_group[*node] == Some(group_index) && ranks[*node] != group_rank {
                        ranks[*node] = group_rank;
                        changed = true;
                    }
                }
            }

            if !changed {
                break;
            }
        }

        self.refine_weighted_ranks(
            &mut ranks,
            ordered_nodes,
            &dag_edges,
            same_rank_group,
            &geometry.node_ranks,
        );
        ranks
    }

    fn refine_weighted_ranks(
        &self,
        ranks: &mut NodeVec<usize>,
        ordered_nodes: &[NodeIndex],
        dag_edges: &[(NodeIndex, NodeIndex, usize, f64)],
        same_rank_group: &NodeVec<Option<usize>>,
        explicit_ranks: &NodeVec<Option<usize>>,
    ) {
        for _ in 0..ordered_nodes.len().max(1) {
            let mut changed = false;
            for &node in ordered_nodes {
                if same_rank_group[node].is_some() || explicit_ranks[node].is_some() {
                    continue;
                }
                let mut lower = 0usize;
                let mut upper = usize::MAX;
                let mut weighted_sum = 0.0;
                let mut total_weight = 0.0;
                for &(source, sink, minlen, weight) in dag_edges {
                    if sink == node {
                        let target = ranks[source].saturating_add(minlen);
                        lower = lower.max(target);
                        weighted_sum += target as f64 * weight;
                        total_weight += weight;
                    } else if source == node && ranks[sink] >= minlen {
                        let target = ranks[sink] - minlen;
                        upper = upper.min(target);
                        weighted_sum += target as f64 * weight;
                        total_weight += weight;
                    }
                }
                if total_weight == 0.0 || lower > upper {
                    continue;
                }
                let target = (weighted_sum / total_weight).round().max(0.0) as usize;
                let target = target.clamp(lower, upper);
                if target != ranks[node] {
                    ranks[node] = target;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
    }

    fn valid_rank_same_groups(
        &self,
        included: &NodeVec<bool>,
        same_rank_group: &NodeVec<Option<usize>>,
    ) -> BTreeMap<usize, Vec<NodeIndex>> {
        let mut groups = BTreeMap::<usize, Vec<NodeIndex>>::new();
        for (node, &is_included) in included.iter() {
            if is_included {
                if let Some(group) = same_rank_group[node] {
                    groups.entry(group).or_default().push(node);
                }
            }
        }
        groups
    }

    fn layered_hierarchy_order(
        &self,
        included: &NodeVec<bool>,
        ordered_nodes: &[NodeIndex],
        order: &[usize],
        selected_edges: &[LayoutEdge],
        ranks: &NodeVec<usize>,
    ) -> Vec<f64> {
        let mut children = vec![Vec::<NodeIndex>::new(); self.node_bound()];
        let mut has_parent = vec![false; self.node_bound()];
        let mut forest_parent = (0..self.node_bound()).collect::<Vec<_>>();
        let mut candidates = Vec::<(NodeIndex, NodeIndex)>::new();
        for edge in selected_edges {
            if ranks[edge.source] == ranks[edge.sink] {
                continue;
            }
            let (parent, child) = if ranks[edge.source] < ranks[edge.sink] {
                (edge.source, edge.sink)
            } else {
                (edge.sink, edge.source)
            };
            if included[parent] && included[child] {
                candidates.push((parent, child));
            }
        }

        candidates.sort_by_key(|(parent, child)| {
            (
                ranks[*parent],
                order[parent.0],
                ranks[*child],
                order[child.0],
            )
        });
        for (parent, child) in candidates {
            let parent_root = find_disjoint_root(&mut forest_parent, parent.0);
            let child_root = find_disjoint_root(&mut forest_parent, child.0);
            if parent_root == child_root {
                continue;
            }
            forest_parent[child_root] = parent_root;
            children[parent.0].push(child);
            has_parent[child.0] = true;
        }

        for node_children in &mut children {
            node_children.sort_by_key(|node| (ranks[*node], order[node.0]));
            node_children.dedup();
        }

        let mut seen = vec![false; self.node_bound()];
        let mut hierarchy_order = vec![f64::INFINITY; self.node_bound()];
        let mut next = 0usize;
        for &root in ordered_nodes {
            if !has_parent[root.0] {
                Self::assign_layered_hierarchy_order(
                    root,
                    &children,
                    &mut seen,
                    &mut hierarchy_order,
                    &mut next,
                );
            }
        }
        for &root in ordered_nodes {
            Self::assign_layered_hierarchy_order(
                root,
                &children,
                &mut seen,
                &mut hierarchy_order,
                &mut next,
            );
        }

        for (node, &is_included) in included.iter() {
            if is_included && !seen[node.0] {
                hierarchy_order[node.0] = next as f64;
                next += 1;
            }
        }

        hierarchy_order
    }

    fn assign_layered_hierarchy_order(
        node: NodeIndex,
        children: &[Vec<NodeIndex>],
        seen: &mut [bool],
        hierarchy_order: &mut [f64],
        next: &mut usize,
    ) {
        if seen[node.0] {
            return;
        }
        seen[node.0] = true;
        hierarchy_order[node.0] = *next as f64;
        *next += 1;
        for &child in &children[node.0] {
            Self::assign_layered_hierarchy_order(child, children, seen, hierarchy_order, next);
        }
    }
}

struct LayeredWorkspace<'a, E, V, H, N: Topology> {
    graph: &'a HedgeGraph<E, V, H, N>,
    config: &'a LayeredConfig,
    geometry: &'a LayeredGeometry,
    layers: Vec<Vec<usize>>,
    items: Vec<Item>,
    node_items: Vec<Option<usize>>,
    edge_paths: EdgeVec<Vec<usize>>,
    edge_weights: EdgeVec<f64>,
    neighbors: Vec<Vec<(usize, f64)>>,
}

impl<'a, E, V, H, N: Topology> LayeredWorkspace<'a, E, V, H, N> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        graph: &'a HedgeGraph<E, V, H, N>,
        config: &'a LayeredConfig,
        geometry: &'a LayeredGeometry,
        included: &NodeVec<bool>,
        ordered_nodes: &[NodeIndex],
        order: &[f64],
        selected_edges: &[LayoutEdge],
        ranks: &NodeVec<usize>,
    ) -> Self {
        let max_rank = included
            .iter()
            .filter_map(|(node, included)| included.then_some(ranks[node]))
            .max()
            .unwrap_or(0);
        let mut layout = Self {
            graph,
            config,
            geometry,
            layers: vec![Vec::new(); Self::real_layer(max_rank) + 2],
            items: Vec::new(),
            node_items: vec![None; graph.node_bound()],
            edge_paths: (0..graph.n_edges()).map(|_| Vec::new()).collect(),
            edge_weights: (0..graph.n_edges()).map(|_| 0.0).collect(),
            neighbors: Vec::new(),
        };

        for &node in ordered_nodes {
            if !included[node] {
                continue;
            }
            let item = layout.push_item(Item {
                kind: ItemKind::Real(node),
                rank: Self::real_layer(ranks[node]),
                width: geometry.node_widths[node],
                height: geometry.node_heights[node],
                order_key: order[node.0],
                x: 0.0,
            });
            layout.node_items[node.0] = Some(item);
        }

        for edge in selected_edges {
            let Some(source_item) = layout.node_items[edge.source.0] else {
                continue;
            };
            let Some(sink_item) = layout.node_items[edge.sink.0] else {
                continue;
            };

            let source_rank = ranks[edge.source];
            let sink_rank = ranks[edge.sink];
            let mut path = vec![source_item];
            let rank_delta = sink_rank as isize - source_rank as isize;
            let steps = rank_delta.unsigned_abs();
            if steps > 1 {
                let direction = rank_delta.signum();
                let middle_step = steps / 2;
                for step in 1..steps {
                    let rank = Self::crossed_rank_layer(source_rank, step, direction);
                    let is_middle = step == middle_step;
                    let label_width = geometry.edge_label_widths[edge.edge];
                    let label_height = geometry.edge_label_heights[edge.edge];
                    let width = if is_middle {
                        if edge.rank_edge {
                            label_width.max(config.edge_gap)
                        } else {
                            let width =
                                (label_width * config.route_label_width_scale).max(config.edge_gap);
                            if config.route_label_width_cap > 0.0 {
                                width.min(
                                    (config.node_gap * config.route_label_width_cap)
                                        .max(config.edge_gap),
                                )
                            } else {
                                width
                            }
                        }
                    } else {
                        config.edge_gap * 0.5
                    };
                    let height = if is_middle { label_height } else { 0.0 };
                    let order_key =
                        0.5 * (order[edge.source.0] + order[edge.sink.0]) + 0.001 * step as f64;
                    let dummy = layout.push_item(Item {
                        kind: ItemKind::Dummy,
                        rank,
                        width,
                        height,
                        order_key,
                        x: 0.0,
                    });
                    path.push(dummy);
                }
            } else if steps == 0 {
                let label_width = geometry.edge_label_widths[edge.edge];
                let label_height = geometry.edge_label_heights[edge.edge];
                let dummy = layout.push_item(Item {
                    kind: ItemKind::Dummy,
                    rank: Self::same_rank_route_layer(source_rank),
                    width: label_width.max(config.edge_gap),
                    height: label_height,
                    order_key: 0.5 * (order[edge.source.0] + order[edge.sink.0]),
                    x: 0.0,
                });
                path.push(dummy);
            }
            path.push(sink_item);
            layout.edge_paths[edge.edge] = path;
            layout.edge_weights[edge.edge] = if edge.rank_edge {
                geometry.edge_weights[edge.edge].max(0.0)
            } else {
                geometry.edge_weights[edge.edge].max(0.0) * config.route_edge_weight.max(0.0)
            };
        }

        layout.neighbors = vec![Vec::new(); layout.items.len()];
        for (edge, path) in layout.edge_paths.iter() {
            let weight = layout.edge_weights[edge];
            for segment in path.windows(2) {
                let a = segment[0];
                let b = segment[1];
                layout.neighbors[a].push((b, weight));
                layout.neighbors[b].push((a, weight));
            }
        }

        layout
    }

    fn real_layer(rank: usize) -> usize {
        2 * rank
    }

    fn crossed_rank_layer(source_rank: usize, step: usize, direction: isize) -> usize {
        Self::real_layer((source_rank as isize + direction * step as isize) as usize)
    }

    fn same_rank_route_layer(rank: usize) -> usize {
        Self::real_layer(rank) + 1
    }

    fn push_item(&mut self, item: Item) -> usize {
        let id = self.items.len();
        let rank = item.rank;
        self.items.push(item);
        self.layers[rank].push(id);
        id
    }

    fn order_items(&mut self) {
        for layer in &mut self.layers {
            layer.sort_by(|&a, &b| {
                self.items[a]
                    .order_key
                    .partial_cmp(&self.items[b].order_key)
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then_with(|| a.cmp(&b))
            });
        }

        if self.config.profile == LayeredProfile::Dot {
            let mut best_score = self.crossing_score();
            let mut best_layers = self.layers.clone();
            for _ in 0..self.config.sweeps {
                for rank in 1..self.layers.len() {
                    self.sort_layer_by_barycenter(rank, Direction::Up);
                }
                for rank in (0..self.layers.len().saturating_sub(1)).rev() {
                    self.sort_layer_by_barycenter(rank, Direction::Down);
                }
                self.transpose_to_reduce_crossings();
                let score = self.crossing_score();
                if score + 1e-9 < best_score {
                    best_score = score;
                    best_layers.clone_from(&self.layers);
                }
            }
            self.layers = best_layers;
        }
    }

    fn sort_layer_by_barycenter(&mut self, rank: usize, direction: Direction) {
        let positions = self.item_positions();
        let mut keyed = self.layers[rank]
            .iter()
            .enumerate()
            .map(|(old_position, &item)| {
                let mut weighted_sum = 0.0;
                let mut total_weight = 0.0;
                for &(neighbor, weight) in &self.neighbors[item] {
                    let use_neighbor = match direction {
                        Direction::Up => self.items[neighbor].rank < rank,
                        Direction::Down => self.items[neighbor].rank > rank,
                    };
                    if use_neighbor {
                        weighted_sum += positions[neighbor] as f64 * weight.max(0.05);
                        total_weight += weight.max(0.05);
                    }
                }
                let barycenter = if total_weight > 0.0 {
                    weighted_sum / total_weight
                } else {
                    old_position as f64
                };
                (barycenter, old_position, item)
            })
            .collect::<Vec<_>>();

        keyed.sort_by(|a, b| {
            a.0.partial_cmp(&b.0)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.1.cmp(&b.1))
        });
        self.layers[rank] = keyed
            .into_iter()
            .map(|(_, _, item)| item)
            .collect::<Vec<_>>();
    }

    fn item_positions(&self) -> Vec<usize> {
        let mut positions = vec![0usize; self.items.len()];
        for layer in &self.layers {
            for (position, &item) in layer.iter().enumerate() {
                positions[item] = position;
            }
        }
        positions
    }

    fn transpose_to_reduce_crossings(&mut self) {
        for _ in 0..self.config.sweeps.max(1) {
            let mut changed = false;
            for rank in 0..self.layers.len() {
                changed |= self.transpose_layer_to_reduce_crossings(rank);
            }
            for rank in (0..self.layers.len()).rev() {
                changed |= self.transpose_layer_to_reduce_crossings(rank);
            }
            if !changed {
                break;
            }
        }
    }

    fn transpose_layer_to_reduce_crossings(&mut self, rank: usize) -> bool {
        let mut changed = false;
        if self.layers[rank].len() < 2 {
            return changed;
        }

        for position in 0..self.layers[rank].len() - 1 {
            let before = self.crossing_score_around_rank(rank);
            self.layers[rank].swap(position, position + 1);
            let after = self.crossing_score_around_rank(rank);
            if after + 1e-9 < before {
                changed = true;
            } else {
                self.layers[rank].swap(position, position + 1);
            }
        }
        changed
    }

    fn crossing_score_around_rank(&self, rank: usize) -> f64 {
        let mut score = 0.0;
        if let Some(previous_rank) = self.previous_active_rank(rank) {
            score += self.crossing_score_between_ranks(previous_rank, rank);
        }
        if let Some(next_rank) = self.next_active_rank(rank) {
            score += self.crossing_score_between_ranks(rank, next_rank);
        }
        score
    }

    fn crossing_score(&self) -> f64 {
        let mut score = 0.0;
        for ranks in self.active_ranks().windows(2) {
            score += self.crossing_score_between_ranks(ranks[0], ranks[1]);
        }
        score
    }

    fn active_ranks(&self) -> Vec<usize> {
        self.layers
            .iter()
            .enumerate()
            .filter_map(|(rank, layer)| (!layer.is_empty()).then_some(rank))
            .collect()
    }

    fn previous_active_rank(&self, rank: usize) -> Option<usize> {
        self.layers[..rank]
            .iter()
            .rposition(|layer| !layer.is_empty())
    }

    fn next_active_rank(&self, rank: usize) -> Option<usize> {
        self.layers[rank + 1..]
            .iter()
            .position(|layer| !layer.is_empty())
            .map(|offset| rank + 1 + offset)
    }

    fn crossing_score_between_ranks(&self, upper_rank: usize, lower_rank: usize) -> f64 {
        let positions = self.item_positions();
        let mut segments = Vec::<VisibleSegment>::new();
        for (edge, path) in self.edge_paths.iter() {
            let last_segment = path.len().saturating_sub(2);
            for (segment_index, segment) in path.windows(2).enumerate() {
                let source = segment[0];
                let sink = segment[1];
                let source_rank =
                    self.segment_endpoint_rank(edge, source, segment_index, last_segment, true);
                let sink_rank =
                    self.segment_endpoint_rank(edge, sink, segment_index, last_segment, false);
                if !segment_spans_layer_gap(source_rank, sink_rank, upper_rank, lower_rank) {
                    continue;
                }
                segments.push(VisibleSegment {
                    edge,
                    source,
                    sink,
                    source_rank,
                    source_order: positions[source] as f64,
                    sink_rank,
                    sink_order: positions[sink] as f64,
                    weight: self.edge_weights[edge].max(0.05),
                });
            }
        }

        let mut score = 0.0;
        for (left_index, left) in segments.iter().enumerate() {
            for right in &segments[left_index + 1..] {
                if segments_share_endpoint(left, right) {
                    continue;
                }
                if segments_cross(left, right) {
                    score += left.weight * right.weight;
                }
            }
        }
        score
    }

    fn segment_endpoint_rank(
        &self,
        edge: EdgeIndex,
        item: usize,
        segment_index: usize,
        last_segment: usize,
        is_segment_source: bool,
    ) -> f64 {
        if segment_index == 0 && is_segment_source {
            self.edge_endpoint_rank(item, self.geometry.edge_source_exits[edge])
        } else if segment_index == last_segment && !is_segment_source {
            self.edge_endpoint_rank(item, self.geometry.edge_sink_exits[edge])
        } else {
            self.items[item].rank as f64
        }
    }

    fn edge_endpoint_rank(&self, item: usize, exit: LayeredRouteExit) -> f64 {
        let rank = self.items[item].rank as f64;
        match exit {
            LayeredRouteExit::Auto => rank,
            LayeredRouteExit::Up => rank - 0.35,
            LayeredRouteExit::Down => rank + 0.35,
        }
    }

    fn assign_initial_x(&mut self) {
        for rank in 0..self.layers.len() {
            let mut x = 0.0;
            for (position, &item) in self.layers[rank].iter().enumerate() {
                if position > 0 {
                    let previous = self.layers[rank][position - 1];
                    x += 0.5 * self.items[previous].width
                        + self.config.node_gap
                        + 0.5 * self.items[item].width;
                }
                self.items[item].x = x;
            }
            self.center_layer(rank);
        }
    }

    fn straighten(&mut self) {
        match self.config.profile {
            LayeredProfile::Dot => self.place_brandes_kopf(),
            LayeredProfile::Stable => {
                self.solve_horizontal_constraints();
                self.expand_leaf_slots();
                self.offset_stable_dummy_runs();
            }
        }
        self.center_all_layers();
    }

    /// Horizontal coordinates after Brandes and Köpf ("Fast and Simple
    /// Horizontal Coordinate Assignment", GD 2001). Each of four alignments
    /// lines up every item with a median neighbor in the rank above or below,
    /// scanning from the left or the right, into vertical blocks that it packs
    /// as closely as the gaps allow; the final coordinate of an item is the
    /// average of its two middle candidates once the four layouts share the
    /// extent of the narrowest. Long edges thus run straight down, and an item
    /// sits centered over an odd number of children or between an even one.
    /// Same-rank routes sit between their two ends.
    fn place_brandes_kopf(&mut self) {
        let layers: Vec<&[usize]> = self.layers.iter().step_by(2).map(Vec::as_slice).collect();
        let positions = self.item_positions();
        let (above, below) = self.rank_neighbors(&positions);
        let conflicts = self.type_one_conflicts(&layers, &above, &positions);
        let gaps: Vec<Vec<f64>> = (0..self.layers.len())
            .step_by(2)
            .map(|rank| self.layer_separations(rank))
            .collect();
        let candidates = [(true, true), (true, false), (false, true), (false, false)].map(
            |(from_top, from_left)| {
                let neighbors = if from_top { &above } else { &below };
                let root = self.align_blocks(
                    &layers, neighbors, &positions, &conflicts, from_top, from_left,
                );
                let x = Self::compact_blocks(&layers, &gaps, &root, from_left, self.items.len());
                (from_left, x)
            },
        );

        // Every layout keeps its own side of the narrowest one in place.
        let extent = |x: &[f64]| {
            layers.iter().flat_map(|layer| layer.iter()).fold(
                (f64::INFINITY, f64::NEG_INFINITY),
                |(min, max), &item| {
                    let half = 0.5 * self.items[item].width;
                    (min.min(x[item] - half), max.max(x[item] + half))
                },
            )
        };
        let extents = candidates.each_ref().map(|(_, x)| extent(x));
        let Some(narrowest) = (0..4).min_by(|&a, &b| {
            let width = |(min, max): (f64, f64)| max - min;
            width(extents[a]).total_cmp(&width(extents[b]))
        }) else {
            return;
        };
        if !extents[narrowest].0.is_finite() {
            return;
        }
        let shifts = std::array::from_fn::<f64, 4, _>(|index| {
            if candidates[index].0 {
                extents[narrowest].0 - extents[index].0
            } else {
                extents[narrowest].1 - extents[index].1
            }
        });
        for layer in &layers {
            for &item in *layer {
                let mut x = std::array::from_fn::<f64, 4, _>(|index| {
                    candidates[index].1[item] + shifts[index]
                });
                x.sort_by(f64::total_cmp);
                self.items[item].x = 0.5 * (x[1] + x[2]);
            }
        }

        // A cycle among the blocks would leave some unplaced; keep the order.
        for rank in (0..self.layers.len()).step_by(2) {
            self.resolve_layer_overlaps(rank);
        }
        for rank in (1..self.layers.len()).step_by(2) {
            for position in 0..self.layers[rank].len() {
                let item = self.layers[rank][position];
                let ends = &self.neighbors[item];
                if !ends.is_empty() {
                    let x = ends.iter().map(|&(end, _)| self.items[end].x).sum::<f64>();
                    self.items[item].x = x / ends.len() as f64;
                }
            }
            self.resolve_layer_overlaps(rank);
        }
    }

    /// The neighbors of every item in the real rank above and below, sorted by
    /// their position, with the weight of their segment.
    fn rank_neighbors(&self, positions: &[usize]) -> (RankNeighbors, RankNeighbors) {
        let mut above = vec![Vec::new(); self.items.len()];
        let mut below = vec![Vec::new(); self.items.len()];
        for (edge, path) in self.edge_paths.iter() {
            let weight = self.edge_weights[edge].max(0.05);
            let last_segment = path.len().saturating_sub(2);
            for (segment_index, segment) in path.windows(2).enumerate() {
                let (a, b) = (segment[0], segment[1]);
                let (upper, lower) = match self.items[b].rank.checked_sub(self.items[a].rank) {
                    Some(2) => (a, b),
                    _ if self.items[a].rank.checked_sub(self.items[b].rank) == Some(2) => (b, a),
                    _ => continue,
                };
                let weight = if self.is_exit_segment(edge, segment_index, last_segment) {
                    weight * self.config.route_exit_weight.max(0.0)
                } else {
                    weight
                };
                above[lower].push((upper, weight));
                below[upper].push((lower, weight));
            }
        }
        for neighbors in above.iter_mut().chain(below.iter_mut()) {
            neighbors.sort_by_key(|&(item, _)| positions[item]);
        }
        (above, below)
    }

    /// Segments that cross a segment between two route items, which stays
    /// straight in their favor: Brandes and Köpf's type 1 conflicts.
    fn type_one_conflicts(
        &self,
        layers: &[&[usize]],
        above: &[Vec<(usize, f64)>],
        positions: &[usize],
    ) -> HashSet<(usize, usize)> {
        let is_route = |item: usize| matches!(self.items[item].kind, ItemKind::Dummy);
        let mut conflicts = HashSet::new();
        for pair in layers.windows(2) {
            let (upper, lower) = (pair[0], pair[1]);
            let (mut left_bound, mut scanned) = (0, 0);
            for (position, &item) in lower.iter().enumerate() {
                let inner = is_route(item)
                    .then(|| {
                        above[item]
                            .iter()
                            .find(|&&(neighbor, _)| is_route(neighbor))
                    })
                    .flatten();
                if position + 1 != lower.len() && inner.is_none() {
                    continue;
                }
                let right_bound = inner.map_or(upper.len().saturating_sub(1), |&(neighbor, _)| {
                    positions[neighbor]
                });
                for &item in &lower[scanned..=position] {
                    for &(neighbor, _) in &above[item] {
                        if !(left_bound..=right_bound).contains(&positions[neighbor]) {
                            conflicts.insert((neighbor, item));
                        }
                    }
                }
                (left_bound, scanned) = (right_bound, position + 1);
            }
        }
        conflicts
    }

    /// The smallest distances between the centers of neighbors in a layer.
    fn layer_separations(&self, rank: usize) -> Vec<f64> {
        let extra_gaps = self.same_rank_label_extra_gaps(rank);
        self.layers[rank]
            .windows(2)
            .enumerate()
            .map(|(gap, pair)| {
                0.5 * self.items[pair[0]].width
                    + self.config.node_gap
                    + extra_gaps.get(gap).copied().unwrap_or(0.0)
                    + 0.5 * self.items[pair[1]].width
            })
            .collect()
    }

    /// Line every item up with a median neighbor in the layer scanned before
    /// it, unless an earlier alignment in its layer crossed over, and return
    /// the root, the first item, of every item's block.
    fn align_blocks(
        &self,
        layers: &[&[usize]],
        neighbors: &[Vec<(usize, f64)>],
        positions: &[usize],
        conflicts: &HashSet<(usize, usize)>,
        from_top: bool,
        from_left: bool,
    ) -> Vec<usize> {
        let mut root: Vec<usize> = (0..self.items.len()).collect();
        let mut aligned = vec![false; self.items.len()];
        let order: Vec<usize> = if from_top {
            (1..layers.len()).collect()
        } else {
            (0..layers.len().saturating_sub(1)).rev().collect()
        };
        for index in order {
            // The position of the last neighbor aligned with, which later items
            // must not cross.
            let mut last: Option<usize> = None;
            let items: Vec<usize> = if from_left {
                layers[index].to_vec()
            } else {
                layers[index].iter().rev().copied().collect()
            };
            for item in items {
                let mut medians = weighted_medians(&neighbors[item]);
                if !from_left {
                    medians.reverse();
                }
                for neighbor in medians {
                    if aligned[item] {
                        continue;
                    }
                    let segment = if from_top {
                        (neighbor, item)
                    } else {
                        (item, neighbor)
                    };
                    let beyond = last.is_none_or(|last| {
                        if from_left {
                            positions[neighbor] > last
                        } else {
                            positions[neighbor] < last
                        }
                    });
                    if !conflicts.contains(&segment) && beyond {
                        root[item] = root[neighbor];
                        aligned[item] = true;
                        last = Some(positions[neighbor]);
                    }
                }
            }
        }
        root
    }

    /// Pack the blocks of `root` against the side they were aligned from, each
    /// as close to its neighbors as `gaps` allow, then pull those with room on
    /// the far side toward it.
    fn compact_blocks(
        layers: &[&[usize]],
        gaps: &[Vec<f64>],
        root: &[usize],
        from_left: bool,
        items: usize,
    ) -> Vec<f64> {
        // Separations between blocks, from the block on the packing side.
        let mut successors = vec![Vec::<(usize, f64)>::new(); items];
        let mut predecessors = vec![Vec::<(usize, f64)>::new(); items];
        for (layer, gaps) in layers.iter().zip(gaps) {
            for (gap, pair) in layer.windows(2).enumerate() {
                let (near, far) = if from_left {
                    (pair[0], pair[1])
                } else {
                    (pair[1], pair[0])
                };
                let (near, far) = (root[near], root[far]);
                successors[near].push((far, gaps[gap]));
                predecessors[far].push((near, gaps[gap]));
            }
        }
        let blocks: Vec<usize> = layers
            .iter()
            .flat_map(|layer| layer.iter().copied())
            .filter(|&item| root[item] == item)
            .collect();
        let mut pending: Vec<usize> = (0..items).map(|block| predecessors[block].len()).collect();
        let mut queue: Vec<usize> = blocks
            .iter()
            .copied()
            .filter(|&block| pending[block] == 0)
            .collect();
        let mut sorted = Vec::with_capacity(blocks.len());
        while let Some(block) = queue.pop() {
            sorted.push(block);
            for &(next, _) in &successors[block] {
                pending[next] -= 1;
                if pending[next] == 0 {
                    queue.push(next);
                }
            }
        }
        let mut x = vec![0.0_f64; items];
        for &block in &sorted {
            x[block] = predecessors[block]
                .iter()
                .map(|&(near, gap)| x[near] + gap)
                .fold(0.0, f64::max);
        }
        for &block in sorted.iter().rev() {
            let room = successors[block]
                .iter()
                .map(|&(far, gap)| x[far] - gap)
                .fold(f64::INFINITY, f64::min);
            if room.is_finite() {
                x[block] = x[block].max(room);
            }
        }
        let sign = if from_left { 1.0 } else { -1.0 };
        (0..items).map(|item| sign * x[root[item]]).collect()
    }

    fn solve_horizontal_constraints(&mut self) {
        for _ in 0..STABLE_PASSES {
            let mut targets = self
                .items
                .iter()
                .map(|item| (item.x, 1.0))
                .collect::<Vec<_>>();
            for (edge, path) in self.edge_paths.iter() {
                let weight = self.edge_weights[edge].max(0.05);
                let last_segment = path.len().saturating_sub(2);
                for (segment_index, segment) in path.windows(2).enumerate() {
                    let segment_weight = if self.is_exit_segment(edge, segment_index, last_segment)
                    {
                        weight * self.config.route_exit_weight.max(0.0)
                    } else {
                        weight
                    };
                    let a = segment[0];
                    let b = segment[1];
                    let ax = self.items[a].x;
                    let bx = self.items[b].x;
                    targets[a].0 += bx * segment_weight;
                    targets[a].1 += segment_weight;
                    targets[b].0 += ax * segment_weight;
                    targets[b].1 += segment_weight;
                }
            }

            for (item, (sum, weight)) in self.items.iter_mut().zip(targets) {
                let target = sum / weight;
                item.x = 0.5 * item.x + 0.5 * target;
            }

            for rank in 0..self.layers.len() {
                self.project_layer_constraints(rank);
            }
        }
    }

    fn is_exit_segment(&self, edge: EdgeIndex, segment_index: usize, last_segment: usize) -> bool {
        (segment_index == 0 && self.geometry.edge_source_exits[edge] != LayeredRouteExit::Auto)
            || (segment_index == last_segment
                && self.geometry.edge_sink_exits[edge] != LayeredRouteExit::Auto)
    }

    fn project_layer_constraints(&mut self, rank: usize) {
        if self.layers[rank].is_empty() {
            return;
        }
        self.resolve_layer_overlaps(rank);
    }

    fn expand_leaf_slots(&mut self) {
        for rank in 0..self.layers.len() {
            let mut groups = BTreeMap::<usize, Vec<usize>>::new();
            for (position, &item) in self.layers[rank].iter().enumerate() {
                let ItemKind::Real(_) = self.items[item].kind else {
                    continue;
                };
                if self.neighbors[item].len() != 1 {
                    continue;
                }
                let neighbor = self.neighbors[item][0].0;
                groups.entry(neighbor).or_default().push(position);
            }

            for positions in groups.values() {
                if positions.len() < 2 || !positions.windows(2).all(|pair| pair[1] == pair[0] + 1) {
                    continue;
                }
                let items = positions
                    .iter()
                    .map(|&position| self.layers[rank][position])
                    .collect::<Vec<_>>();
                let center = self.items[self.neighbors[items[0]][0].0].x;
                self.spread_items_around(rank, &items, center);
            }
            self.resolve_layer_overlaps(rank);
        }
    }

    fn spread_items_around(&mut self, rank: usize, items: &[usize], center: f64) {
        let span = items
            .windows(2)
            .map(|pair| {
                0.5 * self.items[pair[0]].width
                    + self.config.node_gap
                    + 0.5 * self.items[pair[1]].width
            })
            .sum::<f64>();
        let mut x = center - 0.5 * span;
        for (index, &item) in items.iter().enumerate() {
            if index > 0 {
                let previous = items[index - 1];
                x += 0.5 * self.items[previous].width
                    + self.config.node_gap
                    + 0.5 * self.items[item].width;
            }
            self.items[item].x = x;
        }
        self.center_layer(rank);
    }

    fn offset_stable_dummy_runs(&mut self) {
        for (_, path) in self.edge_paths.iter() {
            if path.len() <= 2 {
                continue;
            }
            let source = path[0];
            let sink = *path.last().unwrap();
            let source_x = self.items[source].x;
            let sink_x = self.items[sink].x;
            let offset = if self.items[source].rank <= self.items[sink].rank {
                -self.config.edge_gap
            } else {
                self.config.edge_gap
            };
            let target = source_x.min(sink_x) + 0.5 * (source_x - sink_x).abs() + offset;
            for &item in &path[1..path.len() - 1] {
                self.items[item].x = target;
            }
        }
        for rank in 0..self.layers.len() {
            self.resolve_layer_overlaps(rank);
        }
    }

    fn resolve_layer_overlaps(&mut self, rank: usize) {
        let Some((&first, rest)) = self.layers[rank].split_first() else {
            return;
        };
        let extra_gaps = self.same_rank_label_extra_gaps(rank);
        let mut right = self.items[first].x + 0.5 * self.items[first].width;
        for (gap_index, &item) in rest.iter().enumerate() {
            let min_x = right
                + self.config.node_gap
                + extra_gaps.get(gap_index).copied().unwrap_or(0.0)
                + 0.5 * self.items[item].width;
            if self.items[item].x < min_x {
                self.items[item].x = min_x;
            }
            right = self.items[item].x + 0.5 * self.items[item].width;
        }
    }

    fn same_rank_label_extra_gaps(&self, rank: usize) -> Vec<f64> {
        let layer = &self.layers[rank];
        if layer.len() < 2 {
            return Vec::new();
        }
        let positions = self.item_positions();
        let mut gaps = vec![0.0_f64; layer.len() - 1];
        for (edge, path) in self.edge_paths.iter() {
            if path.len() != 2 {
                continue;
            }
            let source = path[0];
            let sink = path[1];
            if self.items[source].rank != rank || self.items[sink].rank != rank {
                continue;
            }
            let start = positions[source].min(positions[sink]);
            let end = positions[source].max(positions[sink]);
            if start == end {
                continue;
            }
            let extra = self.geometry.edge_label_widths[edge] / (end - start) as f64;
            for gap in &mut gaps[start..end] {
                *gap = gap.max(extra);
            }
        }
        gaps
    }

    fn center_layer(&mut self, rank: usize) {
        let Some((&first, rest)) = self.layers[rank].split_first() else {
            return;
        };
        let last = rest.last().copied().unwrap_or(first);
        let min_x = self.items[first].x - 0.5 * self.items[first].width;
        let max_x = self.items[last].x + 0.5 * self.items[last].width;
        let center = 0.5 * (min_x + max_x);
        for &item in &self.layers[rank] {
            self.items[item].x -= center;
        }
    }

    fn center_all_layers(&mut self) {
        let mut min_x = f64::INFINITY;
        let mut max_x = f64::NEG_INFINITY;
        for item in &self.items {
            min_x = min_x.min(item.x - 0.5 * item.width);
            max_x = max_x.max(item.x + 0.5 * item.width);
        }
        if !min_x.is_finite() || !max_x.is_finite() {
            return;
        }
        let center = 0.5 * (min_x + max_x);
        for item in &mut self.items {
            item.x -= center;
        }
    }

    fn same_rank_lane_offsets(&self) -> EdgeVec<Option<f64>> {
        let mut offsets: EdgeVec<Option<f64>> = (0..self.graph.n_edges()).map(|_| None).collect();
        let mut by_rank = BTreeMap::<usize, Vec<SameRankEdge>>::new();

        for (edge, path) in self.edge_paths.iter() {
            if path.len() != 2 {
                continue;
            }
            let source = path[0];
            let sink = path[1];
            if self.items[source].rank != self.items[sink].rank {
                continue;
            }
            let ItemKind::Real(sink_node) = self.items[sink].kind else {
                continue;
            };
            by_rank
                .entry(self.items[source].rank)
                .or_default()
                .push(SameRankEdge {
                    edge,
                    start_x: self.items[source].x,
                    end_x: self.items[sink].x,
                    sink: sink_node,
                });
        }

        for edges in by_rank.values_mut() {
            edges.sort_by(|a, b| {
                a.start_x
                    .partial_cmp(&b.start_x)
                    .unwrap_or(std::cmp::Ordering::Equal)
                    .then_with(|| a.edge.0.cmp(&b.edge.0))
            });
            let mut rightward = Vec::<Vec<SameRankEdge>>::new();
            let mut leftward = Vec::<Vec<SameRankEdge>>::new();
            for edge in edges.iter().cloned() {
                let tracks = if edge.end_x >= edge.start_x {
                    &mut rightward
                } else {
                    &mut leftward
                };
                Self::assign_same_rank_track(edge, tracks);
            }

            for (track_index, track) in rightward.iter().enumerate() {
                let offset = (track_index + 1) as f64 * self.config.edge_gap;
                for edge in track {
                    offsets[edge.edge] = Some(offset);
                }
            }
            for (track_index, track) in leftward.iter().enumerate() {
                let offset = -((track_index + 1) as f64) * self.config.edge_gap;
                for edge in track {
                    offsets[edge.edge] = Some(offset);
                }
            }
        }

        offsets
    }

    fn assign_same_rank_track(edge: SameRankEdge, tracks: &mut Vec<Vec<SameRankEdge>>) {
        let mut last_valid = None;
        for (track_index, track) in tracks.iter().enumerate().rev() {
            let mut overlaps = false;
            for other in track {
                if edge.sink == other.sink {
                    tracks[track_index].push(edge);
                    return;
                }
                if intervals_overlap(edge.start_x, edge.end_x, other.start_x, other.end_x) {
                    overlaps = true;
                    break;
                }
            }
            if overlaps {
                break;
            }
            last_valid = Some(track_index);
        }

        if let Some(track_index) = last_valid {
            tracks[track_index].push(edge);
        } else {
            tracks.push(vec![edge]);
        }
    }

    fn rank_track_heights(&self, lane_offsets: &EdgeVec<Option<f64>>) -> Vec<f64> {
        let mut heights = vec![0.0_f64; self.layers.len()];
        for (edge, offset) in lane_offsets.iter() {
            let Some(offset) = offset else {
                continue;
            };
            let label_height = self.geometry.edge_label_heights[edge];
            let height = offset.abs() + label_height + self.config.edge_gap;
            if let Some(rank) = self.edge_paths[edge]
                .first()
                .map(|&item| self.items[item].rank)
            {
                heights[rank] = heights[rank].max(height);
            }
        }
        heights
    }

    fn rank_heights(&self) -> Vec<f64> {
        self.layers
            .iter()
            .map(|layer| {
                layer
                    .iter()
                    .map(|&item| self.items[item].height)
                    .fold(0.0, f64::max)
            })
            .collect::<Vec<_>>()
    }

    fn rank_y_positions(&self, rank_track_heights: &[f64], rank_heights: &[f64]) -> Vec<f64> {
        let mut y = vec![0.0; self.layers.len()];
        for rank in 1..self.layers.len() {
            y[rank] = y[rank - 1]
                - (0.5 * rank_heights[rank - 1]
                    + 0.5 * self.config.layer_gap
                    + rank_track_heights[rank - 1]
                    + 0.5 * rank_heights[rank]);
        }
        y
    }

    fn item_rank_y(&self, item: usize, rank_y: &[f64], rank_heights: &[f64]) -> f64 {
        let rank = self.items[item].rank;
        let y = rank_y[rank];
        if !matches!(self.items[item].kind, ItemKind::Real(_)) {
            return y;
        }

        let delta = 0.5 * (rank_heights[rank] - self.items[item].height).max(0.0);
        match self.config.rank_align {
            LayeredRankAlign::Center => y,
            LayeredRankAlign::Start => y + delta,
            LayeredRankAlign::End => y - delta,
        }
    }

    fn item_point(&self, item: usize, rank_y: &[f64], rank_heights: &[f64]) -> Point2<f64> {
        Point2::new(
            self.items[item].x,
            self.item_rank_y(item, rank_y, rank_heights),
        )
    }

    fn into_output(
        self,
        ranks: &NodeVec<usize>,
        selected_edges: &[LayoutEdge],
        lane_offsets: &EdgeVec<Option<f64>>,
        rank_y: &[f64],
        rank_heights: &[f64],
    ) -> LayeredOutput {
        let mut node_positions = self.graph.new_nodevec(|_, _, _| None);
        let mut rank_output = self.graph.new_nodevec(|_, _, _| None);
        for (node_index, item) in self.node_items.iter().enumerate() {
            let Some(item) = item else {
                continue;
            };
            let node = NodeIndex(node_index);
            node_positions[node] = Some(self.item_point(*item, rank_y, rank_heights));
            rank_output[node] = Some(ranks[node]);
        }

        let mut edge_positions: EdgeVec<Option<Point2<f64>>> =
            (0..self.graph.n_edges()).map(|_| None).collect();
        let mut edge_routes: EdgeVec<LayeredEdgeRoute> = (0..self.graph.n_edges())
            .map(|_| LayeredEdgeRoute::default())
            .collect();
        let parallel_offsets = self.parallel_edge_offsets(selected_edges);
        for edge in selected_edges {
            let path = &self.edge_paths[edge.edge];
            if path.len() < 2 {
                continue;
            }
            let source = path[0];
            let sink = *path.last().unwrap();
            let source_rank = self.items[source].rank;
            let sink_rank = self.items[sink].rank;
            let point = if path.len() > 2 {
                let middle = path[path.len() / 2];
                self.item_point(middle, rank_y, rank_heights)
            } else if source_rank == sink_rank {
                let y =
                    rank_y[source_rank] + lane_offsets[edge.edge].unwrap_or(self.config.edge_gap);
                Point2::new(0.5 * (self.items[source].x + self.items[sink].x), y)
            } else {
                let source_point = self.item_point(source, rank_y, rank_heights);
                let sink_point = self.item_point(sink, rank_y, rank_heights);
                // Across the line from the lower to the higher item, whichever
                // way each parallel edge points.
                let (first, second) = if source < sink {
                    (source_point, sink_point)
                } else {
                    (sink_point, source_point)
                };
                let along = second - first;
                let length = along.magnitude();
                let across = if length > 0.0 {
                    Vector2::new(-along.y, along.x) / length
                } else {
                    Vector2::unit_x()
                };
                first.midpoint(second) + across * parallel_offsets[edge.edge]
            };
            edge_positions[edge.edge] = Some(point);
            edge_routes[edge.edge] = self.edge_route(edge.edge, path, rank_y, rank_heights);
        }

        LayeredOutput {
            node_positions,
            edge_positions,
            edge_routes,
            ranks: rank_output,
        }
    }

    /// Offsets across their line of parallel edges between neighboring ranks,
    /// which would otherwise all run along it: symmetric about it, the route
    /// gap apart beside their labels. Any other edge keeps its line.
    fn parallel_edge_offsets(&self, selected_edges: &[LayoutEdge]) -> EdgeVec<f64> {
        let mut offsets: EdgeVec<f64> = (0..self.graph.n_edges()).map(|_| 0.0).collect();
        let mut groups = BTreeMap::<(usize, usize), Vec<EdgeIndex>>::new();
        for edge in selected_edges {
            if let [a, b] = self.edge_paths[edge.edge][..] {
                if self.items[a].rank != self.items[b].rank {
                    groups
                        .entry((a.min(b), a.max(b)))
                        .or_default()
                        .push(edge.edge);
                }
            }
        }
        for edges in groups.values().filter(|edges| edges.len() > 1) {
            let widths: Vec<f64> = edges
                .iter()
                .map(|&edge| self.geometry.edge_label_widths[edge].max(0.0))
                .collect();
            let mut offset = 0.0;
            let mut placed = vec![0.0; edges.len()];
            for index in 1..edges.len() {
                offset += self.config.edge_gap + 0.5 * (widths[index - 1] + widths[index]);
                placed[index] = offset;
            }
            for (&edge, placed) in edges.iter().zip(placed) {
                offsets[edge] = placed - 0.5 * offset;
            }
        }
        offsets
    }

    fn edge_route(
        &self,
        edge: EdgeIndex,
        path: &[usize],
        rank_y: &[f64],
        rank_heights: &[f64],
    ) -> LayeredEdgeRoute {
        let middle = path.len() / 2;
        let mut source = self
            .exit_guide_point(
                path[0],
                self.geometry.edge_source_exits[edge],
                rank_y,
                rank_heights,
            )
            .into_iter()
            .collect::<Vec<_>>();
        let mut sink = self
            .exit_guide_point(
                *path.last().unwrap(),
                self.geometry.edge_sink_exits[edge],
                rank_y,
                rank_heights,
            )
            .into_iter()
            .collect::<Vec<_>>();
        if path.len() > 3 {
            source.extend(
                path[1..middle]
                    .iter()
                    .map(|&item| self.item_point(item, rank_y, rank_heights)),
            );
            sink.extend(
                path[middle + 1..path.len() - 1]
                    .iter()
                    .rev()
                    .map(|&item| self.item_point(item, rank_y, rank_heights)),
            );
        }
        LayeredEdgeRoute { source, sink }
    }

    fn exit_guide_point(
        &self,
        item: usize,
        exit: LayeredRouteExit,
        rank_y: &[f64],
        rank_heights: &[f64],
    ) -> Option<Point2<f64>> {
        let y = self.item_rank_y(item, rank_y, rank_heights);
        let offset = 0.5 * self.items[item].height + self.config.edge_gap;
        match exit {
            LayeredRouteExit::Auto => None,
            LayeredRouteExit::Up => Some(Point2::new(self.items[item].x, y + offset)),
            LayeredRouteExit::Down => Some(Point2::new(self.items[item].x, y - offset)),
        }
    }
}

/// The weighted medians of `neighbors`, sorted by position: the one that
/// splits their total weight, or the two on either side of an exact split.
fn weighted_medians(neighbors: &[(usize, f64)]) -> Vec<usize> {
    let total: f64 = neighbors.iter().map(|&(_, weight)| weight).sum();
    let half = 0.5 * total;
    let tolerance = 1e-9 * total;
    let mut before = 0.0;
    for (index, &(neighbor, weight)) in neighbors.iter().enumerate() {
        before += weight;
        if before < half - tolerance {
            continue;
        }
        return match neighbors.get(index + 1) {
            Some(&(next, _)) if before <= half + tolerance => vec![neighbor, next],
            _ => vec![neighbor],
        };
    }
    Vec::new()
}

#[derive(Debug, Clone, Copy)]
enum Direction {
    Up,
    Down,
}

#[derive(Debug, Clone, Copy)]
struct VisibleSegment {
    edge: EdgeIndex,
    source: usize,
    sink: usize,
    source_rank: f64,
    source_order: f64,
    sink_rank: f64,
    sink_order: f64,
    weight: f64,
}

fn segments_share_endpoint(left: &VisibleSegment, right: &VisibleSegment) -> bool {
    left.edge == right.edge
        || left.source == right.source
        || left.source == right.sink
        || left.sink == right.source
        || left.sink == right.sink
}

fn segments_cross(left: &VisibleSegment, right: &VisibleSegment) -> bool {
    let left_start = (left.source_rank, left.source_order);
    let left_end = (left.sink_rank, left.sink_order);
    let right_start = (right.source_rank, right.source_order);
    let right_end = (right.sink_rank, right.sink_order);
    let left_side_start = orient(left_start, left_end, right_start);
    let left_side_end = orient(left_start, left_end, right_end);
    let right_side_start = orient(right_start, right_end, left_start);
    let right_side_end = orient(right_start, right_end, left_end);
    left_side_start * left_side_end < 0.0 && right_side_start * right_side_end < 0.0
}

fn segment_spans_layer_gap(
    source_rank: f64,
    sink_rank: f64,
    upper_rank: usize,
    lower_rank: usize,
) -> bool {
    let min_rank = source_rank.min(sink_rank);
    let max_rank = source_rank.max(sink_rank);
    min_rank < lower_rank as f64 && max_rank > upper_rank as f64
}

fn orient(a: (f64, f64), b: (f64, f64), c: (f64, f64)) -> f64 {
    (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
}

fn find_disjoint_root(parent: &mut [usize], index: usize) -> usize {
    let mut root = index;
    while parent[root] != root {
        root = parent[root];
    }
    let mut current = index;
    while parent[current] != current {
        let next = parent[current];
        parent[current] = root;
        current = next;
    }
    root
}

fn intervals_overlap(a_start: f64, a_end: f64, b_start: f64, b_end: f64) -> bool {
    let a_min = a_start.min(a_end);
    let a_max = a_start.max(a_end);
    let b_min = b_start.min(b_end);
    let b_max = b_start.max(b_end);
    a_max >= b_min && b_max >= a_min
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::half_edge::builder::HedgeGraphBuilder;
    use crate::half_edge::layout::test::PendingIdentification;

    fn geometry<E, V, H, N: Topology>(graph: &HedgeGraph<E, V, H, N>) -> LayeredGeometry {
        LayeredGeometry {
            node_ranks: graph.new_nodevec(|_, _, _| None),
            node_widths: graph.new_nodevec(|_, _, _| 0.4),
            node_heights: graph.new_nodevec(|_, _, _| 0.3),
            edge_label_widths: graph.new_edgevec(|_, _, _| 0.2),
            edge_label_heights: graph.new_edgevec(|_, _, _| 0.1),
            edge_minlens: graph.new_edgevec(|_, _, _| 1),
            edge_weights: graph.new_edgevec(|_, _, _| 1.0),
            edge_source_exits: graph.new_edgevec(|_, _, _| LayeredRouteExit::Auto),
            edge_sink_exits: graph.new_edgevec(|_, _, _| LayeredRouteExit::Auto),
            edge_constrained: graph.new_edgevec(|_, _, _| true),
        }
    }

    /// Nodes absorbed by pending identifications are not laid out: the live
    /// nodes and edges are placed as in the compacted copy.
    #[test]
    fn layered_layout_skips_nodes_absorbed_by_pending_identifications() {
        let fixture = PendingIdentification::new();
        for profile in [LayeredProfile::Dot, LayeredProfile::Stable] {
            let config = LayeredConfig {
                profile,
                ..LayeredConfig::default()
            };
            let [pending, compacted] = [&fixture.graph, &fixture.compacted]
                .map(|graph| graph.layered_layout(&graph.full_filter(), &config, &geometry(graph)));
            assert_eq!(pending.node_positions[fixture.absorbed], None);
            assert_eq!(pending.ranks[fixture.absorbed], None);
            assert_eq!(
                fixture.compact(&pending.node_positions),
                compacted.node_positions
            );
            assert_eq!(fixture.compact(&pending.ranks), compacted.ranks);
            assert_eq!(pending.edge_positions, compacted.edge_positions);
            for (pending, compacted) in pending.edge_routes.iter().zip(compacted.edge_routes.iter())
            {
                assert_eq!(pending.1.source, compacted.1.source);
                assert_eq!(pending.1.sink, compacted.1.sink);
            }
        }
    }

    /// A Dot layout of `nodes` vertices joined by directed `edges`.
    fn dot_layout(nodes: usize, edges: &[(usize, usize)]) -> (HedgeGraph<(), ()>, LayeredOutput) {
        let mut builder = HedgeGraphBuilder::new();
        let ids: Vec<_> = (0..nodes).map(|_| builder.add_node(())).collect();
        for &(source, sink) in edges {
            builder.add_edge(ids[source], ids[sink], (), true);
        }
        let graph: HedgeGraph<(), ()> = builder.build();
        let output = graph.layered_layout(
            &graph.full_filter(),
            &LayeredConfig::default(),
            &geometry(&graph),
        );
        (graph, output)
    }

    fn x(output: &LayeredOutput, node: usize) -> f64 {
        output.node_positions[NodeIndex(node)].unwrap().x
    }

    /// An edge across several ranks runs straight down through all of them,
    /// even next to a short path between the same ends.
    #[test]
    fn dot_layouts_route_long_edges_straight() {
        let (_, output) = dot_layout(4, &[(0, 1), (1, 2), (2, 3), (0, 3), (0, 2)]);
        for edge in [EdgeIndex(3), EdgeIndex(4)] {
            let route = &output.edge_routes[edge];
            let mut points: Vec<_> = route.source.iter().chain(&route.sink).collect();
            points.extend(output.edge_positions[edge].as_ref());
            assert!(!points.is_empty());
            for point in &points {
                assert!((point.x - points[0].x).abs() < 1e-9, "{points:?}");
            }
        }
    }

    /// A parent sits centered over an odd number of children and between an
    /// even one, and a diamond is symmetric about its axis.
    #[test]
    fn dot_layouts_center_parents_over_their_children() {
        let (_, three) = dot_layout(4, &[(0, 1), (0, 2), (0, 3)]);
        assert!((x(&three, 0) - x(&three, 2)).abs() < 1e-9);
        assert!((x(&three, 1) + x(&three, 3) - 2.0 * x(&three, 2)).abs() < 1e-9);
        let (_, two) = dot_layout(3, &[(0, 1), (0, 2)]);
        assert!((2.0 * x(&two, 0) - x(&two, 1) - x(&two, 2)).abs() < 1e-9);
        let (_, diamond) = dot_layout(4, &[(0, 1), (0, 2), (1, 3), (2, 3)]);
        assert!((x(&diamond, 0) - x(&diamond, 3)).abs() < 1e-9);
        assert!((2.0 * x(&diamond, 0) - x(&diamond, 1) - x(&diamond, 2)).abs() < 1e-9);
    }

    /// Vertices of one rank keep their order and at least the node gap between
    /// their boxes.
    #[test]
    fn dot_layouts_never_overlap_vertices_of_a_rank() {
        let complete = [
            (0, 3),
            (0, 4),
            (0, 5),
            (1, 3),
            (1, 4),
            (1, 5),
            (2, 3),
            (2, 4),
            (2, 5),
        ];
        let crossing = [
            (0, 2),
            (0, 5),
            (1, 3),
            (1, 4),
            (2, 6),
            (3, 6),
            (4, 7),
            (5, 7),
            (0, 7),
        ];
        for (nodes, edges) in [(6, &complete[..]), (8, &crossing[..])] {
            let (_, output) = dot_layout(nodes, edges);
            let config = LayeredConfig::default();
            let mut by_rank = BTreeMap::<usize, Vec<f64>>::new();
            for (node, rank) in output.ranks.iter() {
                by_rank
                    .entry(rank.unwrap())
                    .or_default()
                    .push(x(&output, node.0));
            }
            for xs in by_rank.values_mut() {
                xs.sort_by(f64::total_cmp);
                for pair in xs.windows(2) {
                    // Boxes are 0.4 wide in these tests.
                    assert!(pair[1] - pair[0] >= 0.4 + config.node_gap - 1e-9, "{xs:?}");
                }
            }
            assert!(output
                .node_positions
                .iter()
                .all(|(_, point)| point.is_some()));
        }
    }

    /// Parallel edges spread symmetrically across the line between their ends,
    /// at least the route gap apart, whether they join neighboring ranks or
    /// run through route items across several.
    #[test]
    fn dot_layouts_separate_parallel_edges() {
        let config = LayeredConfig::default();
        let (_, output) = dot_layout(2, &[(0, 1), (0, 1), (0, 1)]);
        let mut xs: Vec<f64> = (0..3)
            .map(|edge| output.edge_positions[EdgeIndex(edge)].unwrap().x)
            .collect();
        let axis = x(&output, 0);
        assert!((x(&output, 1) - axis).abs() < 1e-9);
        xs.sort_by(f64::total_cmp);
        assert!((xs[0] + xs[2] - 2.0 * axis).abs() < 1e-9 && (xs[1] - axis).abs() < 1e-9);
        for pair in xs.windows(2) {
            assert!(pair[1] - pair[0] >= config.edge_gap - 1e-9, "{xs:?}");
        }

        let (_, output) = dot_layout(3, &[(0, 1), (1, 2), (0, 2), (0, 2)]);
        let [a, b] = [2, 3].map(|edge| output.edge_positions[EdgeIndex(edge)].unwrap().x);
        assert!((a - b).abs() >= config.edge_gap, "{a} {b}");
    }
}
