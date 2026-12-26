//! Inspection data retains native coefficients, multiplicities and affine maps.
//!
//! Rust owns the residue graph theory: spanning-tree partitions and the cycles
//! fixing cut pole signs. Linnet's LTD geometry bank owns every drawn path, so
//! the browser explorer only looks both up.
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};
use std::fmt::Write;

use feynkit_cff::generalized::graph_io::{
    EnergyEdgeIndexMap, ParsedGraphExternalEdge, ParsedGraphInternalEdge,
};
use feynkit_cff::generalized::{
    HybridSurfaceID, LinearEnergyExpr, LinearSurfaceKind, OrientationID,
};
use linnest::svg::{
    Dash, EnergyContour, EnergyLayerConfig, HtmlCard, HtmlGallery, HtmlView, LabelSource,
    PoleCutOverlay, RegionOverlay, RegionScope, Stroke,
};
use linnet::half_edge::involution::EdgeIndex;
use linnet_render_py::{PyDiagramView, PyRenderSettings};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::{PyResult, Python};
use serde_json::{Value, json};
use symbolica::api::python::PythonExpression;
use symbolica::atom::{Atom, Symbol};
use symbolica::printer::{PrintRole, RenderOptions};

use super::PyLtdRepresentation;
use crate::display;
use crate::render_settings::PyDiagramStyle;
use feynkit_cff::generalized::graph_io;
use feynkit_cff::symbols as energy_symbols;
use feynkit_graph::SceneOptions;
use feynkit_kinematics::symbols as kinematics_symbols;
use spenso::network::tags::mathml;
use spynso3::display::NOTEBOOK_STYLE;
use symbolica::symbol;

/// Light and dark paints of static residue drawings, the explorer's `--lp-cut`
/// and `--lp-e`.
const RESIDUE_PAINTS: [(&str, &str, &str); 2] = [
    ("ltd-cut", "#416ca8", "#9bbcf0"),
    ("ltd-region", "#287e79", "#76c7be"),
];

/// The spanning forest of one residue: its uncut internal edges.
struct Forest<'a> {
    routing: &'a [ParsedGraphInternalEdge],
    /// Tree edges at each vertex as `(edge, direction, neighbor)`, where the
    /// direction is `+1` along the edge's momentum and `-1` against it.
    adjacency: Vec<Vec<(usize, i8, usize)>>,
}

impl<'a> Forest<'a> {
    fn new(routing: &'a [ParsedGraphInternalEdge], cuts: &BTreeSet<usize>) -> Self {
        let vertices = routing
            .iter()
            .map(|route| route.tail.max(route.head) + 1)
            .max()
            .unwrap_or(0);
        let mut adjacency = vec![Vec::new(); vertices];
        for (edge, route) in routing.iter().enumerate() {
            if cuts.contains(&edge) {
                continue;
            }
            adjacency[route.tail].push((edge, 1, route.head));
            // A tadpole steps once, along its momentum.
            if route.head != route.tail {
                adjacency[route.head].push((edge, -1, route.tail));
            }
        }
        Self { routing, adjacency }
    }

    /// Tree edges at `vertex`; see [`Self::adjacency`].
    fn steps(&self, vertex: usize) -> impl Iterator<Item = (usize, i8, usize)> + '_ {
        self.adjacency.get(vertex).into_iter().flatten().copied()
    }

    /// The component containing `edge`'s head once `edge` leaves the forest:
    /// the vertices its momentum enters, whose boundary equation is `A_e - q_e`.
    fn partition(&self, edge: usize) -> BTreeSet<usize> {
        let start = self.routing[edge].head;
        let mut reached = BTreeSet::from([start]);
        let mut queue = VecDeque::from([start]);
        while let Some(vertex) = queue.pop_front() {
            for (_, _, next) in self.steps(vertex).filter(|&(other, ..)| other != edge) {
                if reached.insert(next) {
                    queue.push_back(next);
                }
            }
        }
        reached
    }

    /// The signed tree edges from `from` to `to`, or `None` across components.
    fn path(&self, from: usize, to: usize) -> Option<Vec<(usize, i8)>> {
        let mut previous = BTreeMap::<usize, (usize, i8, usize)>::new();
        let mut queue = VecDeque::from([from]);
        while let Some(vertex) = queue.pop_front() {
            if vertex == to {
                let mut path = Vec::new();
                let mut at = to;
                while let Some(&(edge, direction, back)) = previous.get(&at) {
                    path.push((edge, direction));
                    at = back;
                }
                path.reverse();
                return Some(path);
            }
            for (edge, direction, next) in self.steps(vertex) {
                if next != from && !previous.contains_key(&next) {
                    previous.insert(next, (edge, direction, vertex));
                    queue.push_back(next);
                }
            }
        }
        None
    }

    /// The fundamental cycle a cut closes in the forest, oriented by the
    /// latest reference chord it contains, or `None` unless that chord's
    /// direction reproduces the cut's pole sign `sign`.
    ///
    /// `chords` are the loop-momentum edges in integration order.
    fn cut_cycle(&self, cut: usize, sign: i8, chords: &[Option<usize>]) -> Option<CutCycle> {
        let route = &self.routing[cut];
        let mut directions: BTreeMap<usize, i8> =
            self.path(route.head, route.tail)?.into_iter().collect();
        directions.insert(cut, 1);
        let (loop_index, latest) = chords.iter().enumerate().rev().find_map(|(index, chord)| {
            chord
                .filter(|chord| directions.contains_key(chord))
                .map(|chord| (index, chord))
        })?;
        let orientation = directions[&latest];
        if orientation != sign {
            return None;
        }
        for direction in directions.values_mut() {
            *direction *= orientation;
        }
        Some(CutCycle {
            directions,
            latest,
            loop_index,
        })
    }
}

/// The cycle explaining one cut's pole sign, by dense internal edge index.
struct CutCycle {
    /// `+1` or `-1` relative to each cycle edge's momentum.
    directions: BTreeMap<usize, i8>,
    /// The cycle's latest reference chord and its loop index.
    latest: usize,
    loop_index: usize,
}

/// One residue's graph theory, by dense internal edge index.
struct ResidueGeometry {
    id: usize,
    cuts: BTreeSet<usize>,
    /// Uncut propagators with their minus and plus surface IDs.
    pairs: BTreeMap<usize, [usize; 2]>,
    /// The partition each inspectable tree edge's momentum enters.
    partitions: BTreeMap<usize, BTreeSet<usize>>,
    cycles: BTreeMap<usize, CutCycle>,
}

impl ResidueGeometry {
    /// The tree edge first inspected, as in the explorer.
    fn inspected(&self) -> Option<usize> {
        self.pairs.keys().next().copied()
    }

    /// Region boundary incidence of `edge` on the partition of `inspected`:
    /// `+1` leaving it, `-1` entering it, `0` off it.
    fn incidence(&self, routing: &[ParsedGraphInternalEdge], inspected: usize, edge: usize) -> i8 {
        let part = &self.partitions[&inspected];
        let route = &routing[edge];
        i8::from(part.contains(&route.tail)) - i8::from(part.contains(&route.head))
    }
}

/// Stable key of a vertex partition, such as `0-2-3`.
fn partition_key(vertices: &BTreeSet<usize>) -> String {
    vertices
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join("-")
}

/// The explorer's `q_e +` and `p_i` label sources, by physical edge ID, from
/// its label fragments: the widest form each edge label takes outside a
/// hovered pole, so Rust reserves the room the explorer paints into.
fn explorer_edge_labels(
    indices: &EnergyEdgeIndexMap,
    external_edges: &[ParsedGraphExternalEdge],
    fragments: &[(String, String)],
) -> BTreeMap<usize, LabelSource> {
    let fragment = |key: String| {
        fragments
            .iter()
            .find(|(name, _)| *name == key)
            .map(|(_, mathml)| mathml.clone())
    };
    let mut labels = BTreeMap::new();
    for &edge in indices.internal.values() {
        if let Some(mathml) = fragment(format!("q-{edge}-plus")) {
            let typst = Some(format!("[$ q_{edge} + $]"));
            labels.insert(edge, LabelSource { mathml, typst });
        }
    }
    for edge in external_edges {
        let coordinate = edge.edge_id - indices.internal.len();
        let physical = indices.external[&coordinate];
        if let Some(mathml) = fragment(format!("p-{physical}")) {
            let typst = Some(format!("[$ p_{coordinate} $]"));
            labels.insert(physical, LabelSource { mathml, typst });
        }
    }
    labels
}

impl PyLtdRepresentation {
    /// Every label state of the explorer, as `(key, MathML fragment)`.
    fn label_fragments(
        indices: &EnergyEdgeIndexMap,
        external_edges: &[ParsedGraphExternalEdge],
    ) -> PyResult<Vec<(String, String)>> {
        let options = RenderOptions::mathml();
        let mathml = |atom: Atom| {
            mathml::render(atom.as_view(), &options, PrintRole::Root, &|_, _| None)
                .ok_or_else(|| PyRuntimeError::new_err("LTD label exceeds native MathML limits"))
        };
        let mut labels = Vec::new();
        for edge in indices.internal.values() {
            let momentum = mathml(kinematics_symbols::momentum().call(*edge))?;
            let component = mathml(energy_symbols::external_energy_atom(EdgeIndex(*edge)))?;
            let energy = mathml(energy_symbols::on_shell_atom(EdgeIndex(*edge)))?;
            labels.push((format!("q-{edge}"), momentum.clone()));
            for (name, sign) in [("plus", "+"), ("minus", "−")] {
                labels.push((
                    format!("q-{edge}-{name}"),
                    format!("<mrow>{momentum}<mspace width=\"0.167em\"/><mo>{sign}</mo></mrow>"),
                ));
                labels.push((
                    format!("pole-{edge}-{name}"),
                    format!("<mtable rowspacing=\"2px\" columnalign=\"center\"><mtr><mtd>{component}</mtd></mtr><mtr><mtd><mrow><mo>=</mo><mo>{sign}</mo>{energy}</mrow></mtd></mtr></mtable>"),
                ));
            }
        }
        for edge in external_edges {
            let coordinate = edge.edge_id - indices.internal.len();
            let physical = indices.external[&coordinate];
            let momentum = mathml(kinematics_symbols::external_momentum().call(coordinate))?;
            labels.push((format!("p-{physical}"), momentum));
        }
        Ok(labels)
    }

    /// The label fragments as inert `<svg data-ltd-labels>` definitions.
    fn graph_labels(fragments: Vec<(String, String)>) -> String {
        // Inert fragments share Symbolica/Spenso notation. The browser measures
        // the selected fragment in its visible label slot, including pole rows.
        let labels = fragments;
        let mut svg = String::from("<svg data-ltd-labels><defs>");
        for (key, fragment) in labels {
            write!(svg, "<g id=\"ltd-label-{key}\" data-label-key=\"{key}\"><foreignObject width=\"1\" height=\"1\" overflow=\"visible\" pointer-events=\"none\"><div xmlns=\"http://www.w3.org/1999/xhtml\" style=\"display:flex;font-size:9px;line-height:1;width:max-content;white-space:nowrap\"><math xmlns=\"http://www.w3.org/1998/Math/MathML\">{fragment}</math></div></foreignObject></g>").expect("formatting into a String cannot fail");
        }
        svg.push_str("</defs></svg>");
        svg
    }

    fn linear_data(expression: &LinearEnergyExpr) -> Value {
        json!({
            "internal": expression.internal_terms.iter().map(|(i,c)| (i.0,c.to_string())).collect::<Vec<_>>(),
            "external": expression.external_terms.iter().map(|(i,c)| (i.0,c.to_string())).collect::<Vec<_>>(),
            "constant": expression.constant.to_string(),
        })
    }

    /// Dense internal indices of the loop-momentum edges, in integration order.
    fn reference_chords(&self) -> Vec<Option<usize>> {
        let edges: Vec<_> = self.indices.internal.values().copied().collect();
        self.diagram
            .loop_momentum_basis()
            .loop_edges
            .iter()
            .map(|id| edges.iter().position(|e| *e == id.0))
            .collect()
    }

    /// The graph theory of residue `id`; see [`ResidueGeometry`].
    fn residue_geometry(
        &self,
        id: usize,
        surface_ids: &HashMap<&LinearEnergyExpr, usize>,
        chords: &[Option<usize>],
    ) -> ResidueGeometry {
        let cuts = self.residue_cuts(id);
        let residue = &self.inner.expression.orientations[OrientationID(id)];
        let pairs: BTreeMap<_, _> = residue
            .edge_energy_map
            .iter()
            .enumerate()
            .filter(|(edge, _)| !cuts.contains(edge))
            .filter_map(|(edge, map)| {
                let minus = (map.clone() + LinearEnergyExpr::ose(EdgeIndex(edge), -1)).canonical();
                let plus = (map.clone() + LinearEnergyExpr::ose(EdgeIndex(edge), 1)).canonical();
                Some((edge, [*surface_ids.get(&minus)?, *surface_ids.get(&plus)?]))
            })
            .collect();
        let forest = Forest::new(&self.parsed.internal_edges, &cuts);
        let partitions = pairs
            .keys()
            .map(|&edge| (edge, forest.partition(edge)))
            .collect();
        let cycles = cuts
            .iter()
            .filter_map(|&cut| {
                let cycle = forest.cut_cycle(cut, self.pole_sign(id, cut), chords)?;
                Some((cut, cycle))
            })
            .collect();
        ResidueGeometry {
            id,
            cuts,
            pairs,
            partitions,
            cycles,
        }
    }

    /// Geometry of residue `id`, or of every retained residue.
    fn scoped_geometry(&self, residue: Option<usize>) -> Vec<ResidueGeometry> {
        let cache = &self.inner.expression.surfaces.linear_surface_cache;
        let surface_ids: HashMap<_, _> = cache
            .iter_enumerated()
            .map(|(id, s)| (&s.expression, id.0))
            .collect();
        let chords = self.reference_chords();
        let ids: Vec<usize> = match residue {
            Some(id) => vec![id],
            None => (0..self.inner.expression.orientations.len()).collect(),
        };
        ids.into_iter()
            .map(|id| self.residue_geometry(id, &surface_ids, &chords))
            .collect()
    }

    /// Pole order of each cut: the size of its repeated-propagator group.
    fn pole_orders(&self, cuts: &BTreeSet<usize>) -> BTreeMap<usize, usize> {
        let repeated = graph_io::repeated_groups(&self.parsed);
        cuts.iter()
            .map(|edge| {
                let order = repeated
                    .iter()
                    .find(|group| group.edge_ids.contains(edge))
                    .map_or(1, |group| group.edge_ids.len());
                (*edge, order)
            })
            .collect()
    }

    fn explorer_data(
        &self,
        py: Python<'_>,
        residue: Option<usize>,
        geometry: &[ResidueGeometry],
        partitions: &BTreeMap<String, &BTreeSet<usize>>,
    ) -> PyResult<Value> {
        let cache = &self.inner.expression.surfaces.linear_surface_cache;
        let residues: Vec<_> = geometry.iter().map(|g| {
            let r = &self.inner.expression.orientations[OrientationID(g.id)];
            let terms: Vec<_> = r.variants.iter().map(|v| {
                let chains: Vec<Vec<_>> = v.denominator.get_bottom_layer().into_iter().filter_map(|leaf| {
                    let mut node = v.denominator.get_node(leaf);
                    let mut chain = Vec::new();
                    loop {
                        match node.data {
                            HybridSurfaceID::Linear(id) => chain.push(id.0),
                            HybridSurfaceID::Infinite => return None,
                            HybridSurfaceID::Unit => {},
                            _ => unreachable!("LTD generation interns affine surfaces"),
                        }
                        let Some(parent) = node.parent else { break };
                        node = v.denominator.get_node(parent);
                    }
                    chain.reverse();
                    Some(chain)
                }).collect();
                json!({"coefficient": v.prefactor.to_string(), "energies": v.half_edges.iter().map(|e|e.0).collect::<Vec<_>>(), "chains": chains})
            }).collect();
            // The explorer looks partitions and cycles up; it never traverses the graph.
            let cut_cycles: BTreeMap<_, _> = g.cycles.iter().map(|(cut, cycle)| (*cut, json!({
                "directions": cycle.directions, "latest": cycle.latest, "loop": cycle.loop_index,
            }))).collect();
            json!({
                "id": g.id, "cuts": g.cuts, "signs": r.data.orientation,
                "pole_orders": self.pole_orders(&g.cuts),
                "loop_map": r.loop_energy_map.iter().map(Self::linear_data).collect::<Vec<_>>(),
                "edge_map": r.edge_energy_map.iter().map(Self::linear_data).collect::<Vec<_>>(),
                "propagator_factors": g.pairs, "terms": terms,
                "edge_partitions": g.partitions.iter().map(|(edge, part)| (*edge, partition_key(part))).collect::<BTreeMap<_, _>>(),
                "cut_cycles": cut_cycles,
            })
        }).collect();
        let edges: Vec<_> = self.indices.internal.values().copied().collect();
        let energy_html = edges
            .iter()
            .map(|edge| {
                Ok((
                    *edge,
                    display::expression_html(
                        py,
                        PythonExpression {
                            expr: energy_symbols::on_shell_atom(EdgeIndex(*edge)),
                        },
                    )?,
                ))
            })
            .collect::<PyResult<BTreeMap<_, _>>>()?;
        let component = symbol!("spenso::cind").call(0);
        let momentum_html = |symbol: Symbol, id: usize| {
            display::expression_html(
                py,
                PythonExpression {
                    expr: symbol.call_args([Atom::num(id), component.clone()]),
                },
            )
        };
        let edge_momenta = edges
            .iter()
            .map(|edge| Ok((*edge, momentum_html(kinematics_symbols::momentum(), *edge)?)))
            .collect::<PyResult<BTreeMap<_, _>>>()?;
        let loop_momenta = (0..self.parsed.loop_names.len())
            .map(|id| momentum_html(kinematics_symbols::loop_momentum(), id))
            .collect::<PyResult<Vec<_>>>()?;
        let external_momenta = (0..self.indices.external.len())
            .map(|id| momentum_html(kinematics_symbols::external_momentum(), id))
            .collect::<PyResult<Vec<_>>>()?;
        Ok(json!({
            "name": self.diagram.name(), "loops": self.parsed.loop_names.len(),
            "scope": if residue.is_some() { "residue" } else { "representation" },
            "edges": edges, "routing": self.parsed.internal_edges,
            "energy_html": energy_html,
            "momentum_html": edge_momenta,
            "loop_energy_html": loop_momenta,
            "external_energy_html": external_momenta,
            "external_routing": self.parsed.external_edges.iter().map(|e| (self.indices.external[&(e.edge_id - edges.len())],e)).collect::<BTreeMap<_,_>>(),
            "reference_chords": self.reference_chords(),
            "partitions": partitions,
            // Nominal split gaps in drawing units, as the native pole markers record them.
            "gaps": {"cut": PoleCutOverlay::CUT_GAP, "pole": PoleCutOverlay::POLE_GAP},
            "residues": residues,
            "surfaces": cache.iter_enumerated().map(|(id,s)| json!({
                "id": id.0, "kind": if s.kind == LinearSurfaceKind::Hsurface { "H" } else { "E" },
                "expression": Self::linear_data(&s.expression),
            })).collect::<Vec<_>>(),
        }))
    }

    /// The interactive explorer: the native graph with Linnet's hidden LTD
    /// geometry bank, from which the browser clones every split half-edge,
    /// partition outline, pole frame and cycle frame.
    pub(crate) fn explorer_view(
        &self,
        py: Python<'_>,
        residue: Option<usize>,
        style: Option<&PyDiagramStyle>,
        config: Option<&PyRenderSettings>,
    ) -> PyResult<PyDiagramView> {
        let geometry = self.scoped_geometry(residue);
        // Outline each distinct partition once, whichever residues share it.
        let partitions: BTreeMap<String, &BTreeSet<usize>> = geometry
            .iter()
            .flat_map(|g| g.partitions.values())
            .map(|part| (partition_key(part), part))
            .collect();
        let fragments = Self::label_fragments(&self.indices, &self.parsed.external_edges)?;
        let edge_labels =
            explorer_edge_labels(&self.indices, &self.parsed.external_edges, &fragments);
        let drawing = display::energy_graph_view(
            py,
            &self.diagram,
            &SceneOptions {
                momentum_arrows: true,
                ..Default::default()
            },
            style,
            config,
            |scene, index| {
                let contours = partitions
                    .iter()
                    .map(|(key, part)| EnergyContour::partition(key.clone(), index.nodes(*part)))
                    .collect();
                scene.overlays.energy_layers = Some(EnergyLayerConfig::ltd(contours));
                // The explorer paints `q_e ±` and `p_i` where Rust placed the
                // edge labels, whatever the style shows: reserve their size.
                display::relabel_edges(scene, index, &edge_labels);
            },
        )?;
        let labels = Self::graph_labels(fragments);
        let data = self.explorer_data(py, residue, &geometry, &partitions)?;
        // JSON is inert data, but a literal closing script tag still ends an HTML
        // raw-text element. Escape '<' even in graph names supplied by the user.
        let data = data.to_string().replace('<', "\\u003c");
        Ok(drawing.with_html(format!(
            "<style>{}{}{}</style><section class=\"feynkit-ltd-result feynkit-expression\" data-feynkit-notebook data-linnet-frame-owner aria-label=\"{} LTD\"><div class=\"ltd-product\"></div><template data-drawing><!--linnet-svg-0-->{labels}</template><script type=\"application/json\" data-ltd>{data}</script><noscript>Enable notebook JavaScript to inspect LTD residues, or use to_expression().</noscript></section><script>{}</script><script>{}</script><script>{}</script>",
            NOTEBOOK_STYLE,
            include_str!("../expression.css"),
            include_str!("display.css"),
            display::escape_html(self.diagram.name().unwrap_or("Diagram")),
            include_str!("../expression.js"),
            include_str!("display.js"),
            include_str!("../notebook.js"),
        )))
    }

    /// A static drawing of residue `id`: the first inspected tree edge's
    /// partition as a vector region, split cut and surface-pole markers in
    /// the visual alphabet, and native momentum arrows, in theme-aware colors.
    pub(crate) fn residue_view(
        &self,
        py: Python<'_>,
        id: usize,
        style: Option<&PyDiagramStyle>,
        config: Option<&PyRenderSettings>,
    ) -> PyResult<PyDiagramView> {
        let geometry = self
            .scoped_geometry(Some(id))
            .pop()
            .expect("one residue is scoped");
        let routing = &self.parsed.internal_edges;
        let inspected = geometry.inspected();
        let orders = self.pole_orders(&geometry.cuts);
        let physical = |edge: usize| self.indices.internal[&edge];
        let [cut_paint, region_paint] = RESIDUE_PAINTS.map(|(_, light, _)| light);
        let layers = EnergyLayerConfig::default();
        let theme = display::paint_theme(&RESIDUE_PAINTS);
        display::energy_graph_view(
            py,
            &self.diagram,
            &SceneOptions {
                momentum_arrows: true,
                ..Default::default()
            },
            style,
            config,
            |scene, index| {
                let drawings: BTreeMap<usize, usize> = index.edges().collect();
                let incidence =
                    |edge| inspected.map_or(0, |at| geometry.incidence(routing, at, edge));
                if let Some(edge) = inspected {
                    let part = &geometry.partitions[&edge];
                    // The explorer's partition outline: the same offset from the
                    // largest member's rim as its LTD geometry bank contour.
                    let mut region = RegionOverlay::new(index.nodes(part), layers.contour_padding);
                    region.id = Some(partition_key(part));
                    region.scope = RegionScope::HalfEdges;
                    region.clear_vertices = true;
                    region.fill = region_paint.to_owned();
                    region.fill_opacity = 0.12;
                    region.stroke = Some(Stroke {
                        paint: region_paint.to_owned(),
                        width: 1.2,
                        dash: Dash::Solid,
                        round_cap: true,
                    });
                    scene.overlays.regions.push(region);
                }
                for &cut in &geometry.cuts {
                    let Some(&drawing) = drawings.get(&physical(cut)) else {
                        continue;
                    };
                    scene.edges[drawing].stroke.paint = cut_paint.to_owned();
                    let mut pole =
                        PoleCutOverlay::cut(drawing, self.pole_sign(id, cut), incidence(cut));
                    pole.color = cut_paint.to_owned();
                    pole.order = orders[&cut];
                    scene.overlays.pole_cuts.push(pole);
                }
                // The first factor of the inspected pair, q⁰ − E, puts its pole at +E.
                if let Some(edge) = inspected
                    && let Some(&drawing) = drawings.get(&physical(edge))
                {
                    let mut pole = PoleCutOverlay::surface(drawing, 1, incidence(edge));
                    pole.color = cut_paint.to_owned();
                    scene.overlays.pole_cuts.push(pole);
                }
            },
        )?
        .map_svg(move |svg| display::with_svg_style(svg, &theme))
    }

    /// The retained residue IDs `ids`, in order, or all of them.
    ///
    /// # Errors
    /// Returns `ValueError` for an ID this result does not retain.
    pub(crate) fn residues_by_id(&self, ids: Option<Vec<usize>>) -> PyResult<Vec<usize>> {
        let count = self.inner.expression.orientations.len();
        let Some(ids) = ids else {
            return Ok((0..count).collect());
        };
        ids.into_iter()
            .map(|id| {
                if id < count {
                    Ok(id)
                } else {
                    Err(PyValueError::new_err(format!(
                        "residue {id} is not retained in this result"
                    )))
                }
            })
            .collect()
    }

    /// A static gallery of the first `limit` of `residues`: one card per
    /// residue, sectioned by its cut set and tagged with its cut edges.
    #[allow(clippy::too_many_arguments)] // Mirrors the Python gallery keywords.
    pub(crate) fn residue_gallery(
        &self,
        py: Python<'_>,
        residues: &[usize],
        limit: usize,
        style: Option<&PyDiagramStyle>,
        config: Option<&PyRenderSettings>,
        title: Option<&str>,
        browser: Option<&str>,
    ) -> PyResult<HtmlGallery> {
        let name = self.diagram.name().unwrap_or("Diagram");
        let mut gallery =
            HtmlGallery::new(title.map_or_else(|| format!("{name} · LTD residues"), str::to_owned));
        let mut trees = BTreeSet::new();
        for &id in residues {
            // Physical cut edges with their pole signs.
            let cuts: Vec<(usize, i8)> = self
                .residue_cuts(id)
                .into_iter()
                .map(|edge| (self.indices.internal[&edge], self.pole_sign(id, edge)))
                .collect();
            trees.insert(cuts.iter().map(|&(edge, _)| edge).collect::<Vec<_>>());
            if gallery.cards.len() == limit {
                continue;
            }
            let svg = self
                .residue_view(py, id, style, config)?
                .snapshot(py, browser)?
                .to_svg()?;
            let signs: Vec<_> = cuts
                .iter()
                .map(|&(edge, sign)| {
                    format!("q{edge}⁰ = {}E{edge}", if sign < 0 { "−" } else { "+" })
                })
                .collect();
            let names: Vec<_> = cuts.iter().map(|(edge, _)| format!("e{edge}")).collect();
            let mut tags = vec![format!("R{id}")];
            tags.extend(names.iter().cloned());
            gallery.push(HtmlCard {
                id: format!("residue-{id}"),
                title: format!("Residue {id}"),
                section: Some(if names.is_empty() {
                    "No cuts".to_owned()
                } else {
                    format!("Cuts {}", names.join(", "))
                }),
                subtitle: Some(if signs.is_empty() {
                    "no on-shell cuts".to_owned()
                } else {
                    signs.join(" · ")
                }),
                tags,
                views: vec![HtmlView::new("Residue", svg)],
                trace: None,
            });
        }
        gallery.options.subtitle = Some(format!(
            "{} of {} residues · {} spanning tree{}",
            gallery.cards.len(),
            residues.len(),
            trees.len(),
            if trees.len() == 1 { "" } else { "s" },
        ));
        Ok(gallery)
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};
    use std::slice;

    use feynkit_cff::generalized::MomentumSignature;
    use feynkit_cff::generalized::graph_io::ParsedGraphInternalEdge;

    use super::{
        EnergyEdgeIndexMap, Forest, ParsedGraphExternalEdge, PyLtdRepresentation,
        explorer_edge_labels,
    };

    #[test]
    fn native_label_states_preserve_physical_ids_and_two_row_poles() {
        let indices = EnergyEdgeIndexMap {
            internal: BTreeMap::from([(0, 4)]),
            external: BTreeMap::from([(0, 9)]),
            orientation_edge_count: 10,
        };
        let external = ParsedGraphExternalEdge {
            edge_id: 1,
            source: None,
            destination: Some(0),
            label: "p0".into(),
            external_coefficients: vec![1],
        };
        let fragments =
            PyLtdRepresentation::label_fragments(&indices, slice::from_ref(&external)).unwrap();
        // The scene reserves the explorer's `q_e +` and `p_i`, by physical ID.
        let reserved = explorer_edge_labels(&indices, &[external], &fragments);
        assert_eq!(reserved.keys().copied().collect::<Vec<_>>(), vec![4, 9]);
        assert!(reserved[&4].mathml.ends_with("<mo>+</mo></mrow>"));
        assert_eq!(reserved[&9].typst.as_deref(), Some("[$ p_0 $]"));
        let labels = PyLtdRepresentation::graph_labels(fragments);
        assert_eq!(labels.matches("data-label-key=").count(), 6);
        assert_eq!(labels.matches("<mtable ").count(), 2);
        assert_eq!(labels.matches("<mtr>").count(), 4);
        for key in [
            "q-4",
            "q-4-plus",
            "q-4-minus",
            "pole-4-plus",
            "pole-4-minus",
            "p-9",
        ] {
            assert!(labels.contains(&format!("data-label-key=\"{key}\"")));
        }
        assert!(labels.contains("<mo>=</mo><mo>+</mo>"));
        assert!(labels.contains("<mo>=</mo><mo>−</mo>"));
        assert!(labels.contains("<mi>E</mi>"));
        assert!(!labels.contains("data-symbolica-"));
        assert!(!labels.contains("<path"));
        assert!(!labels.contains("<use"));
        // The external key is physical e9, while its displayed momentum uses
        // external coordinate zero, independently of internal edge numbering.
        let external = labels.split("data-label-key=\"p-9\"").nth(1).unwrap();
        assert!(external.contains("<mn>0</mn>"));
        assert!(!external.contains("<mn>9</mn>"));
    }

    /// Internal edges with the given `(tail, head)` vertices, in order.
    fn routing(ends: &[(usize, usize)]) -> Vec<ParsedGraphInternalEdge> {
        ends.iter()
            .enumerate()
            .map(|(edge_id, &(tail, head))| ParsedGraphInternalEdge {
                edge_id,
                tail,
                head,
                label: format!("q{edge_id}"),
                mass_key: None,
                signature: MomentumSignature {
                    loop_signature: Vec::new(),
                    external_signature: Vec::new(),
                },
                had_pow: false,
            })
            .collect()
    }

    #[test]
    fn forest_partitions_and_cut_cycles_follow_the_spanning_tree() {
        // A box 0→1→2→3→0 with the diagonal 0→2 (edge 4); cuts 3 and 4.
        let routing = routing(&[(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]);
        let cuts = BTreeSet::from([3, 4]);
        let forest = Forest::new(&routing, &cuts);
        // Adjacency is built once: tree edges only, both ways.
        assert_eq!(forest.steps(0).collect::<Vec<_>>(), vec![(0, 1, 1)]);
        assert_eq!(
            forest.steps(2).collect::<Vec<_>>(),
            vec![(1, -1, 1), (2, 1, 3)]
        );
        assert_eq!(forest.steps(7).count(), 0);
        // Removing tree edge 1 (1→2) separates {2, 3} from {0, 1}; its
        // momentum enters the head's component.
        assert_eq!(forest.partition(1), BTreeSet::from([2, 3]));
        assert_eq!(forest.partition(0), BTreeSet::from([1, 2, 3]));
        assert_eq!(forest.path(2, 0), Some(vec![(1, -1), (0, -1)]));
        // Cut 4 (0→2) returns through 2→1→0, against both tree edges.
        let cycle = forest.cut_cycle(4, 1, &[Some(3), Some(4)]).unwrap();
        assert_eq!(cycle.directions, BTreeMap::from([(0, -1), (1, -1), (4, 1)]));
        assert_eq!((cycle.latest, cycle.loop_index), (4, 1));
        // A negative pole sign must be reproduced by the latest chord.
        assert!(forest.cut_cycle(4, -1, &[Some(3), Some(4)]).is_none());
        // Cut 3 (3→0) closes 0→1→2→3, oriented by chord 3 itself.
        let cycle = forest.cut_cycle(3, 1, &[Some(3), None]).unwrap();
        assert_eq!(
            cycle.directions,
            BTreeMap::from([(0, 1), (1, 1), (2, 1), (3, 1)])
        );
        assert_eq!((cycle.latest, cycle.loop_index), (3, 0));
        // Without a reference chord on the cycle there is no explanation.
        assert!(forest.cut_cycle(3, 1, &[Some(4)]).is_none());
        assert_eq!(super::partition_key(&BTreeSet::from([3, 0, 12])), "0-3-12");
    }
}
