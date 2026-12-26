//! CFF presentation owns only inspection state; native trees and graph IDs own the data.
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};

use feynkit_cff::{EdgeOrientation, symbols};
use feynkit_graph::SceneOptions;
use linnest::svg::{
    BAND_SLOTS, BandFlow, Dash, EnergyContour, EnergyLayerConfig, HtmlCard, HtmlGallery, HtmlView,
    ParallelBandOverlay, RegionOverlay, Stroke,
};
use linnet::half_edge::involution::EdgeIndex;
use linnet_render_py::{PyDiagramView, PyRenderSettings};
use pyo3::exceptions::PyValueError;
use pyo3::{PyResult, Python};
use serde_json::{Value, json};
use spynso3::display as tensor_display;
use spynso3::display::{DisplaySettings, NOTEBOOK_STYLE};
use symbolica::atom::{Atom, AtomCore};
use symbolica::symbol;

use super::kernel::{CffOrientationData, CffTerm};
use super::{PyCffRepresentation, direction_name};
use crate::display;
use crate::energy::PyEnergySurface;
use crate::render_settings::PyDiagramStyle;

/// Light and dark surface paints, the explorer's `--hs-1` to `--hs-7`.
const SURFACE_PAINTS: [(&str, &str, &str); 7] = [
    ("cff-1", "#0077bb", "#77bbee"),
    ("cff-2", "#ee7733", "#ffaa66"),
    ("cff-3", "#009988", "#44ccbb"),
    ("cff-4", "#ee3377", "#ff77aa"),
    ("cff-5", "#33bbee", "#66ddff"),
    ("cff-6", "#cc3311", "#ff8866"),
    ("cff-7", "#aa3377", "#cc88cc"),
];

#[derive(Clone, Copy)]
pub(super) enum CffScope {
    Representation,
    Orientation(usize),
    Family { orientation: usize, family: usize },
}

/// One displayed family and the nesting level of each of its surface regions.
struct ScopedFamily<'a> {
    id: usize,
    term: &'a CffTerm,
    levels: BTreeMap<usize, usize>,
}

/// One displayed orientation and its displayed families.
struct ScopedOrientation<'a> {
    orientation: &'a CffOrientationData,
    families: Vec<ScopedFamily<'a>>,
}

/// Nesting level of each surface region in one family, keyed by surface.
///
/// A region lies one level outside the deepest region of the same family
/// whose vertices it contains, so nested outlines never coincide; equal vertex
/// sets nest by surface ID. Surfaces without vertices have no region.
fn nesting_levels(vertices: &[BTreeSet<usize>], path: &[usize]) -> BTreeMap<usize, usize> {
    let mut regions: Vec<usize> = path
        .iter()
        .copied()
        .filter(|&id| !vertices[id].is_empty())
        .collect();
    regions.sort_unstable_by_key(|&id| (vertices[id].len(), id));
    regions.dedup();
    let mut levels = BTreeMap::<usize, usize>::new();
    for id in regions {
        let level = levels
            .iter()
            .filter(|&(&inner, _)| vertices[inner].is_subset(&vertices[id]))
            .map(|(_, &level)| level + 1)
            .max()
            .unwrap_or(0);
        levels.insert(id, level);
    }
    levels
}

/// Band slot of the `index`-th of `count` surfaces bounding one edge: centered
/// on the edge and clamped to the geometry bank's [`BAND_SLOTS`].
fn band_slot(index: usize, count: usize) -> f64 {
    let limit = BAND_SLOTS[BAND_SLOTS.len() - 1];
    (index as f64 - (count as f64 - 1.0) / 2.0).clamp(-limit, limit)
}

/// The explorer's plain-text name of a surface, such as `η3` or `H1`.
fn surface_label(surface: &PyEnergySurface) -> String {
    let head = if surface.kind() == "H" { "H" } else { "η" };
    format!("{head}{}", surface.index())
}

impl PyCffRepresentation {
    /// Vertex sets of every surface, indexed like the stored surfaces.
    fn surface_vertices(&self) -> Vec<BTreeSet<usize>> {
        self.inner
            .surfaces
            .iter()
            .map(|surface| surface.vertices().into_iter().collect())
            .collect()
    }

    /// The orientations and families `scope` displays, with their region levels.
    fn scoped(&self, scope: CffScope, vertices: &[BTreeSet<usize>]) -> Vec<ScopedOrientation<'_>> {
        let (selected_orientation, selected_family) = match scope {
            CffScope::Representation => (None, None),
            CffScope::Orientation(id) => (Some(id), None),
            CffScope::Family {
                orientation,
                family,
            } => (Some(orientation), Some(family)),
        };
        self.inner
            .orientations
            .iter()
            .filter(|o| selected_orientation.is_none_or(|id| o.id == id))
            .map(|orientation| ScopedOrientation {
                orientation,
                families: orientation
                    .terms
                    .iter()
                    .enumerate()
                    .filter(|(id, _)| selected_family.is_none_or(|selected| selected == *id))
                    .map(|(id, term)| ScopedFamily {
                        id,
                        term,
                        levels: nesting_levels(vertices, &term.path),
                    })
                    .collect(),
            })
            .collect()
    }

    fn explorer_data(
        &self,
        py: Python<'_>,
        scope: CffScope,
        scoped: &[ScopedOrientation<'_>],
    ) -> PyResult<Value> {
        // Energy and H indices occupy separate arenas. Give the browser one dense
        // key, while keeping the native category and index for the displayed label.
        let surfaces = self.surfaces();
        let mut math_cache = BTreeMap::<Atom, String>::new();
        let settings = DisplaySettings::default();
        let mut math = |expr: Atom| -> PyResult<String> {
            if expr == Atom::num(1) {
                return Ok("1".into());
            }
            if let Some(html) = math_cache.get(&expr) {
                return Ok(html.clone());
            }
            let html = tensor_display::atom_to_html(py, &expr, &settings, None)?;
            math_cache.insert(expr, html.clone());
            Ok(html)
        };
        let mut orientations = Vec::new();
        for ScopedOrientation {
            orientation,
            families,
        } in scoped
        {
            let mut family_ids = Vec::new();
            let mut terms = Vec::new();
            let mut levels = Vec::new();
            let mut contributions = Vec::new();
            for ScopedFamily {
                id,
                term,
                levels: family_levels,
            } in families
            {
                family_ids.push(*id);
                terms.push(&term.path);
                levels.push(family_levels);
                let numerator = term.numerator_atom(&surfaces);
                contributions.push(json!({"coefficient": term.coefficient.to_canonical_string(),
                    "energies": term.energies, "numerator": numerator.to_canonical_string(),
                    "numerator_html": math(numerator)?,
                    "energy_map": term.energy_map.iter().map(|(e,a)| (*e,tensor_display::format_atom(a, false))).collect::<BTreeMap<_,_>>(),
                    "origin": term.origin,
                }));
            }
            let directions: BTreeMap<_, _> = orientation
                .directions
                .iter()
                .map(|(edge, direction)| (*edge, direction_name(direction)))
                .collect();
            // Region levels are native: the browser looks up outlines, never nests them.
            orientations.push(json!({"id": orientation.id, "directions": directions,
                "terms": terms, "levels": levels, "family_ids": family_ids, "contributions": contributions}));
        }
        let surface_math = surfaces
            .iter()
            .map(|s| Ok((s.atom(false), math(s.atom(true))?)))
            .collect::<PyResult<BTreeMap<_, _>>>()?;
        let mut energy_html = self
            .diagram
            .edges()
            .filter(|(_, _, edge)| edge.external.is_none())
            .map(|(edge, _, _)| {
                Ok((
                    edge.0.to_string(),
                    math(symbols::on_shell_atom(EdgeIndex(edge.0)))?,
                ))
            })
            .collect::<PyResult<BTreeMap<_, _>>>()?;
        energy_html.insert(
            "e".into(),
            math(symbols::on_shell().call(symbol!("feynkit_display::e")))?,
        );
        Ok(json!({
            "generalized": self.generalized,
            "normalization": self.normalization.to_canonical_string(),
            "normalization_html": if self.generalized { math(self.normalization.clone())? } else { String::new() },
            "name": self.diagram.name(),
            "loops": self.diagram.loop_count(),
            "energy_edges": self.energy_edges,
            "energy_html": energy_html,
            "scope": match scope { CffScope::Representation => "representation", CffScope::Orientation(_) => "orientation", CffScope::Family {..} => "family" },
            "pole_order": self.pole_order,
            "orientations": orientations,
            "surfaces": surfaces.iter().map(|s| json!({
                "index": s.index(),
                "origin": s.origin(), "numerator_only": s.numerator_only(),
                "support": s.energy_coefficients().iter().filter_map(|(e,c)| (!c.expr.is_zero()).then_some(*e)).collect::<Vec<_>>(),
                "symbol": s.atom(false).to_canonical_string(),
                "expression": s.atom(true).to_canonical_string(),
                "expression_html": surface_math.get(&s.atom(false)),
                "kind": if s.kind() == "H" { "h" } else { "energy" },
                "e": s.energy_coefficients().iter().filter_map(|(e,c)| (c.expr == Atom::num(1)).then_some(*e)).collect::<Vec<_>>(),
                "negative": s.energy_coefficients().iter().filter_map(|(e,c)| (c.expr == Atom::num(-1)).then_some(*e)).collect::<Vec<_>>(),
                "q": s.external_shift().iter().filter_map(|(e,c)| i64::try_from(c.expr.as_view()).ok().map(|c| (*e,c))).collect::<Vec<_>>(), "v": s.vertices(),
            })).collect::<Vec<_>>(),
            "edges": self.diagram.edges().map(|(id, ends, edge)| json!({
                "id": id.0, "source": ends.source.map(|v| v.0), "target": ends.target.map(|v| v.0),
                "external": edge.external.is_some(),
            })).collect::<Vec<_>>(),
        }))
    }

    /// The interactive explorer: the native graph with Linnet's hidden CFF
    /// geometry bank, from which the browser clones every band, arrowhead
    /// frame and surface outline.
    pub(super) fn explorer_view(
        &self,
        py: Python<'_>,
        scope: CffScope,
        style: Option<&PyDiagramStyle>,
        config: Option<&PyRenderSettings>,
    ) -> PyResult<PyDiagramView> {
        let vertices = self.surface_vertices();
        let scoped = self.scoped(scope, &vertices);
        // Outline each surface once for every level it takes in a displayed family.
        let regions: BTreeSet<(usize, usize)> = scoped
            .iter()
            .flat_map(|orientation| &orientation.families)
            .flat_map(|family| family.levels.iter().map(|(&id, &level)| (id, level)))
            .collect();
        // Labels keep clear of the outlines of the family the explorer opens on.
        let opening = scoped
            .first()
            .and_then(|orientation| orientation.families.first())
            .map(|family| &family.levels);
        let view = display::energy_graph_view(
            py,
            &self.diagram,
            &SceneOptions::default(),
            style,
            config,
            |scene, index| {
                let contours = regions
                    .iter()
                    .map(|&(id, level)| EnergyContour {
                        guard: opening.is_some_and(|levels| levels.get(&id) == Some(&level)),
                        ..EnergyContour::surface(id.to_string(), index.nodes(&vertices[id]), level)
                    })
                    .collect();
                scene.overlays.energy_layers = Some(EnergyLayerConfig::cff(contours));
            },
        )?;
        // JSON is inert data, but a literal closing script tag still ends an HTML
        // raw-text element. Escape '<' even in graph names supplied by the user.
        let data = self.explorer_data(py, scope, &scoped)?;
        let kind = match scope {
            CffScope::Representation => "CffRepresentation",
            CffScope::Orientation(_) => "CffOrientation",
            CffScope::Family { .. } => "CrossFreeFamily",
        };
        let data = data.to_string().replace('<', "\\u003c");
        Ok(view.with_html(format!(
            "<style>{}{}{}</style><section class=\"feynkit-cff-result feynkit-expression\" aria-label=\"Cross-free family energy integration\" data-feynkit-notebook data-linnet-frame-owner><header class=\"hs-meta\"><code title=\"{}\">{kind}</code><span data-metadata></span></header>{}<template data-drawing><!--linnet-svg-0--></template><script type=\"application/json\" data-cff>{data}</script><noscript>Enable notebook JavaScript to explore orientations and families. Use to_expression() for the symbolic expression.</noscript></section><script>{}</script><script>{}</script><script>{}</script>",
            NOTEBOOK_STYLE,
            include_str!("../expression.css"),
            include_str!("display.css"),
            display::escape_html(self.diagram.name().unwrap_or("Diagram")),
            include_str!("display.html"),
            include_str!("../expression.js"),
            include_str!("display.js"),
            include_str!("../notebook.js"),
        )))
    }

    /// A static drawing of one family: orientation arrowheads, Kurvst boundary
    /// bands and the explorer's nested vector outlines, in theme-aware colors.
    pub(super) fn family_view(
        &self,
        py: Python<'_>,
        orientation: &CffOrientationData,
        term: &CffTerm,
        style: Option<&PyDiagramStyle>,
        config: Option<&PyRenderSettings>,
    ) -> PyResult<PyDiagramView> {
        let vertices = self.surface_vertices();
        let levels = nesting_levels(&vertices, &term.path);
        // Surfaces take palette slots in order of appearance, as in the explorer.
        let mut surfaces = Vec::new();
        for &id in &term.path {
            if !surfaces.contains(&id) {
                surfaces.push(id);
            }
        }
        let paint = |id: usize| {
            let slot = surfaces
                .iter()
                .position(|&surface| surface == id)
                .expect("painted surfaces belong to the family");
            SURFACE_PAINTS[slot % SURFACE_PAINTS.len()].1
        };
        let support: BTreeMap<usize, BTreeSet<usize>> = surfaces
            .iter()
            .map(|&id| {
                let edges = self.inner.surfaces[id]
                    .energy_coefficients()
                    .into_iter()
                    .filter_map(|(edge, coefficient)| (!coefficient.expr.is_zero()).then_some(edge))
                    .collect();
                (id, edges)
            })
            .collect();
        let ends: BTreeMap<usize, [Option<usize>; 2]> = self
            .diagram
            .edges()
            .map(|(id, ends, _)| (id.0, [ends.source, ends.target].map(|v| v.map(|v| v.0))))
            .collect();
        let geometry = EnergyLayerConfig::default();
        let theme = display::paint_theme(&SURFACE_PAINTS);
        display::energy_graph_view(
            py,
            &self.diagram,
            &SceneOptions::default(),
            style,
            config,
            |scene, index| {
                for (edge, drawing) in index.edges() {
                    scene.edges[drawing].flow = match orientation.directions.get(&edge) {
                        Some(EdgeOrientation::Default) => Some(true),
                        Some(EdgeOrientation::Reversed) => Some(false),
                        Some(EdgeOrientation::Undirected) | None => None,
                    };
                }
                // Outer outlines first, so inner tints stay visible on top.
                let mut nested: Vec<_> = levels.iter().collect();
                nested.sort_unstable_by_key(|&(&id, &level)| (Reverse(level), id));
                for (&id, &level) in nested {
                    let mut region = RegionOverlay::new(
                        index.nodes(&vertices[id]),
                        geometry.contour_padding + level as f64 * geometry.contour_level_step,
                    );
                    region.id = Some(id.to_string());
                    region.clear_vertices = true;
                    region.level = level;
                    region.fill = paint(id).to_owned();
                    region.fill_opacity = 0.09;
                    region.stroke = Some(Stroke {
                        paint: paint(id).to_owned(),
                        width: 1.6,
                        dash: Dash::Solid,
                        round_cap: true,
                    });
                    scene.overlays.regions.push(region);
                }
                for (edge, drawing) in index.edges() {
                    let Some(&[source, target]) = ends.get(&edge) else {
                        continue;
                    };
                    let bounding: Vec<usize> = surfaces
                        .iter()
                        .copied()
                        .filter(|id| support[id].contains(&edge))
                        .collect();
                    for (slot, &id) in bounding.iter().enumerate() {
                        let inside = |vertex: Option<usize>| {
                            vertex.is_some_and(|vertex| vertices[id].contains(&vertex))
                        };
                        let flow = match (inside(source), inside(target)) {
                            (true, true) => BandFlow::Both,
                            (true, false) => BandFlow::Source,
                            (false, true) => BandFlow::Sink,
                            (false, false) => continue,
                        };
                        let offset = band_slot(slot, bounding.len()) * geometry.band_spacing;
                        let mut band = ParallelBandOverlay::new(drawing, flow, offset, paint(id));
                        band.surface_id = Some(id.to_string());
                        scene.overlays.parallel_bands.push(band);
                    }
                }
            },
        )?
        .map_svg(move |svg| display::with_svg_style(svg, &theme))
    }

    /// The retained orientations with the given IDs, in order, or all of them.
    ///
    /// # Errors
    /// Returns `ValueError` for an ID this result does not retain.
    pub(super) fn orientations_by_id(
        &self,
        ids: Option<Vec<usize>>,
    ) -> PyResult<Vec<&CffOrientationData>> {
        let Some(ids) = ids else {
            return Ok(self.inner.orientations.iter().collect());
        };
        ids.into_iter()
            .map(|id| {
                self.inner
                    .orientations
                    .iter()
                    .find(|orientation| orientation.id == id)
                    .ok_or_else(|| {
                        PyValueError::new_err(format!(
                            "orientation {id} is not retained in this result"
                        ))
                    })
            })
            .collect()
    }

    /// A static gallery of the first `limit` families of `orientations`: one
    /// card per family, sectioned by orientation and tagged with its surfaces.
    #[allow(clippy::too_many_arguments)] // Mirrors the Python gallery keywords.
    pub(super) fn family_gallery(
        &self,
        py: Python<'_>,
        orientations: &[&CffOrientationData],
        limit: usize,
        style: Option<&PyDiagramStyle>,
        config: Option<&PyRenderSettings>,
        title: Option<&str>,
        browser: Option<&str>,
    ) -> PyResult<HtmlGallery> {
        let name = self.diagram.name().unwrap_or("Diagram");
        let mut gallery = HtmlGallery::new(
            title.map_or_else(|| format!("{name} · cross-free families"), str::to_owned),
        );
        let families: Vec<_> = orientations
            .iter()
            .flat_map(|&orientation| {
                orientation
                    .terms
                    .iter()
                    .enumerate()
                    .map(move |(id, term)| (orientation, id, term))
            })
            .collect();
        for &(orientation, id, term) in families.iter().take(limit) {
            let svg = self
                .family_view(py, orientation, term, style, config)?
                .snapshot(py, browser)?
                .to_svg()?;
            let mut powers = BTreeMap::<usize, usize>::new();
            for &surface in &term.path {
                *powers.entry(surface).or_default() += 1;
            }
            let labels: Vec<_> = powers
                .keys()
                .map(|&surface| surface_label(&self.inner.surfaces[surface]))
                .collect();
            let factors: Vec<_> = labels
                .iter()
                .zip(powers.values())
                .map(|(label, &power)| {
                    if power > 1 {
                        format!("{label}^{power}")
                    } else {
                        label.clone()
                    }
                })
                .collect();
            let mut tags = vec![format!("F{id}")];
            tags.extend(labels);
            gallery.push(HtmlCard {
                id: format!("orientation-{}-family-{id}", orientation.id),
                title: format!("Family {id}"),
                section: Some(format!("Orientation {}", orientation.id)),
                subtitle: Some(if factors.is_empty() {
                    "no denominator surfaces".to_owned()
                } else {
                    format!("1 / ({})", factors.join(" · "))
                }),
                tags,
                views: vec![HtmlView::new("Family", svg)],
                trace: None,
            });
        }
        gallery.options.subtitle = Some(format!(
            "{} of {} families · {} orientation{}",
            families.len().min(limit),
            families.len(),
            orientations.len(),
            if orientations.len() == 1 { "" } else { "s" },
        ));
        Ok(gallery)
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeMap, BTreeSet};

    use super::{band_slot, nesting_levels};

    #[test]
    fn nesting_levels_follow_vertex_containment_within_a_family() {
        let vertices: Vec<BTreeSet<usize>> = [
            vec![0, 1, 2],
            vec![0],
            vec![1, 2],
            vec![],
            vec![2],
            vec![1, 2],
        ]
        .into_iter()
        .map(BTreeSet::from_iter)
        .collect();
        // Repeated factors count once; vertex-free surfaces have no region and
        // do not push others outward; equal sets nest by surface ID.
        let levels = nesting_levels(&vertices, &[0, 1, 1, 2, 3, 4, 5]);
        assert_eq!(
            levels,
            BTreeMap::from([(0, 3), (1, 0), (2, 1), (4, 0), (5, 2)])
        );
        assert!(nesting_levels(&vertices, &[3]).is_empty());
    }

    #[test]
    fn band_slots_center_and_clamp_to_the_bank() {
        assert_eq!(band_slot(0, 1), 0.0);
        assert_eq!((band_slot(0, 2), band_slot(1, 2)), (-0.5, 0.5));
        assert_eq!((band_slot(0, 5), band_slot(4, 5)), (-2.0, 2.0));
        assert_eq!((band_slot(0, 7), band_slot(6, 7)), (-2.0, 2.0));
    }
}
