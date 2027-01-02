//! Tensor index labels of diagram half-edges, printed exactly as Spenso prints
//! the same indices in tensors: with the settings, aliases and notation of
//! [`idenso::display`].
use std::collections::{BTreeMap, HashMap, HashSet};
use std::iter;

use feynkit_model::{HalfEdgeIndexKind, HalfEdgeIndexSlot, Particle};
use idenso::display::{IndexAliases, TensorDisplaySettings};
use idenso::representations;
use idenso::representations::{Bispinor, ColorAdjoint, ColorFundamental, ColorSextet};
use idenso::tensor::{SymbolicTensor, composition};
use idenso::{CookMode, CookSettings};
#[cfg(feature = "svg")]
use linnest::svg::Details;
use linnet::half_edge::involution::Flow;
use serde::Serialize;
use spenso::network::tags::SPENSO_TAG;
#[cfg(any(feature = "svg", test))]
use spenso::network::tags::mathml::ExportError;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use spenso::structure::representation::{Minkowski, RepName};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::printer::RenderExt;

use crate::display;
use crate::{DiagramEndpoint, DiagramError, DiagramHalfEdge, FeynmanDiagram, symbols};

/// The index styles of [`TensorDisplaySettings::index_style`] that the trusted
/// Typst `tensor-index-labels` hold.
pub(crate) const INDEX_STYLES: [&str; 3] = ["alphabet", "graph", "raw"];

/// A numerator slot whose index a half-edge owns.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct NumeratorKey {
    hedge: usize,
    representation: Symbol,
    /// Whether the slot is the dual `dind(rep(dimension, index))`.
    dual: bool,
    /// The local index `k` of `hedge(h, k)`; `None` for `hedge(h)`.
    local: Option<usize>,
}

/// The parts of a slot `rep(dimension, index)` or its dual
/// `dind(rep(dimension, index))`.
#[derive(Clone, Copy)]
struct SlotParts<'a> {
    representation: Symbol,
    dual: bool,
    dimension: AtomView<'a>,
    index: AtomView<'a>,
}

/// The slots of a numerator, which lend half-edges their labels.
#[derive(Default)]
struct NumeratorSlots {
    /// The slots in `printed`.
    seen: HashSet<(Symbol, Atom)>,
    /// Every distinct slot, as [`IndexAliases::collect_slots`] lists it.
    printed: Vec<(Symbol, Atom)>,
    /// The slots of half-edges, of which the first of equal keys stays.
    adoptable: HashMap<NumeratorKey, Atom>,
}

impl NumeratorSlots {
    /// Add every slot in `atom`. One with the index `hedge(h, k)` or `hedge(h)`,
    /// also once decoded with `cooking`, is adoptable with its original index.
    /// Scalar metadata has no indices, as for [`IndexAliases::collect_slots`].
    fn collect(&mut self, atom: AtomView<'_>, cooking: &CookSettings) {
        if let AtomView::Fun(function) = atom
            && function.get_symbol().is_scalar()
        {
            return;
        }
        let Some(parts) = HalfEdgeIndexLabels::slot_parts(atom) else {
            for child in atom.children() {
                self.collect(child, cooking);
            }
            return;
        };
        IndexAliases::collect_slots(atom, &mut self.seen, &mut self.printed);
        let source = cooking.uncook(parts.index);
        if let AtomView::Fun(index) = source.as_view()
            && index.get_symbol() == symbols::hedge_index()
            && let Some(hedge) = index.iter().next().and_then(|h| usize::try_from(h).ok())
        {
            let local = match index.get_nargs() {
                1 => Some(None),
                2 => usize::try_from(index.get(1)).ok().map(Some),
                _ => None,
            };
            if let Some(local) = local {
                let key = NumeratorKey {
                    hedge,
                    representation: parts.representation,
                    dual: parts.dual,
                    local,
                };
                self.adoptable.entry(key).or_insert_with(|| atom.to_owned());
            }
        }
    }
}

/// What inspecting one half-edge shows beyond its edge: the `summary` of its
/// tooltip and the `(label, value)` rows of its details. The `expanded` ones only
/// show once the details are pinned.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
struct HalfEdgeDetails {
    summary: String,
    properties: Vec<(String, String)>,
    #[serde(rename = "expanded-properties", skip_serializing_if = "Vec::is_empty")]
    expanded: Vec<(String, String)>,
}

impl HalfEdgeDetails {
    /// The Typst dictionary `(summary: "…", properties: (("…", "…"),))`, with
    /// `expanded-properties` if there are any.
    fn typst(&self) -> String {
        // A trailing comma keeps one row an array.
        let rows = |rows: &[(String, String)]| -> String {
            rows.iter()
                .map(|(label, value)| {
                    let [label, value] = [label, value].map(|text| display::typst_string(text));
                    format!("({label}, {value}),")
                })
                .collect()
        };
        let summary = display::typst_string(&self.summary);
        let properties = rows(&self.properties);
        let expanded = if self.expanded.is_empty() {
            String::new()
        } else {
            format!(", expanded-properties: ({})", rows(&self.expanded))
        };
        format!("(summary: {summary}, properties: ({properties}){expanded})")
    }
}

/// The tensor index labels of a set of half-edges.
///
/// Every half-edge index is the Spenso slot of its family with the index
/// `hedge(h, k)`, as GammaLoop numerators write it. A numerator slot of the same
/// representation and index lends it its dimension and index atom, while the
/// half-edge keeps its own duality. The labels extend the [`IndexAliases`] of the
/// numerator's indices, so a half-edge reads as in the printed numerator, a
/// collision moves both alike, and indices only the diagram has never move a
/// numerator label.
#[derive(Clone, Debug)]
pub(crate) struct HalfEdgeIndexLabels {
    settings: TensorDisplaySettings,
    aliases: IndexAliases,
    slots: BTreeMap<(usize, HalfEdgeIndexSlot), Atom>,
}

impl HalfEdgeIndexLabels {
    /// The canonical Spenso slot of `slot` on half-edge `hedge`, such as
    /// `mink(4, hedge(3, 1))` or `dind(cof(3, hedge(3, 1)))`.
    pub(crate) fn slot_atom(slot: HalfEdgeIndexSlot, hedge: usize) -> Atom {
        representations::initialize();
        let index = symbols::hedge_index().call((hedge, slot.local_index()));
        match slot.kind {
            HalfEdgeIndexKind::Bispinor => Bispinor {}.new_rep(4).to_symbolic([index]),
            HalfEdgeIndexKind::Lorentz => Minkowski {}.new_rep(4).to_symbolic([index]),
            HalfEdgeIndexKind::Fundamental => ColorFundamental {}.new_rep(3).to_symbolic([index]),
            HalfEdgeIndexKind::Antifundamental => {
                ColorFundamental {}.dual().new_rep(3).to_symbolic([index])
            }
            HalfEdgeIndexKind::Adjoint => ColorAdjoint {}.new_rep(8).to_symbolic([index]),
            HalfEdgeIndexKind::Sextet => ColorSextet {}.new_rep(6).to_symbolic([index]),
            HalfEdgeIndexKind::Antisextet => ColorSextet {}.dual().new_rep(6).to_symbolic([index]),
        }
    }

    /// Labels of the indices `slots` of half-edges, extending the labels of the
    /// indices of `numerator`, if any.
    pub(crate) fn new(
        slots: impl IntoIterator<Item = (usize, HalfEdgeIndexSlot)>,
        numerator: Option<&SymbolicTensor<PartialStructure>>,
        settings: &TensorDisplaySettings,
    ) -> Self {
        let half_edge_slots: Vec<_> = slots.into_iter().collect();
        let mut collected = NumeratorSlots::default();
        // Without indices to label, nothing reads the slots of the numerator.
        if let Some(numerator) = numerator.filter(|_| !half_edge_slots.is_empty()) {
            let ports: Vec<_> = numerator
                .structure()
                .logical_slots()
                .into_iter()
                .map(composition::port_atom)
                .collect();
            let expression = numerator.expression().as_view();
            let cooking = Self::cooking();
            for atom in iter::once(expression).chain(ports.iter().map(Atom::as_view)) {
                collected.collect(atom, &cooking);
            }
        }
        let NumeratorSlots {
            mut seen,
            printed,
            adoptable,
        } = collected;
        let slots: BTreeMap<_, _> = half_edge_slots
            .into_iter()
            .map(|(hedge, slot)| {
                let canonical = Self::slot_atom(slot, hedge);
                let adopted = Self::slot_parts(canonical.as_view()).and_then(|parts| {
                    // The exact index `hedge(h, k)`, then `hedge(h)` for a unique
                    // family; a slot of either duality lends its parts.
                    iter::once(Some(slot.local_index()))
                        .chain(slot.ordinal.is_none().then_some(None))
                        .find_map(|local| {
                            let key = |dual| NumeratorKey {
                                hedge,
                                representation: parts.representation,
                                dual,
                                local,
                            };
                            adoptable.get(&key(parts.dual)).cloned().or_else(|| {
                                adoptable.get(&key(!parts.dual)).map(|opposite| {
                                    Self::with_duality(opposite.as_view(), parts.dual)
                                })
                            })
                        })
                });
                ((hedge, slot), adopted.unwrap_or(canonical))
            })
            .collect();
        let mut diagram_slots = Vec::new();
        for atom in slots.values() {
            IndexAliases::collect_slots(atom.as_view(), &mut seen, &mut diagram_slots);
        }
        Self {
            settings: settings.clone(),
            aliases: IndexAliases::for_slots_with_base(
                printed,
                diagram_slots,
                &settings.index_style,
            ),
            slots,
        }
    }

    /// The encoding of indices such as `hedge(4, 1)` as variables, which
    /// numerators may use.
    fn cooking() -> CookSettings {
        CookSettings::indices().with_mode(CookMode::ReversibleEncoding)
    }

    /// The [`SlotParts`] of a slot, or `None` for any other atom.
    fn slot_parts(slot: AtomView<'_>) -> Option<SlotParts<'_>> {
        let (dual, slot) = match slot {
            AtomView::Fun(dual)
                if dual.get_symbol() == AIND_SYMBOLS.dind && dual.get_nargs() == 1 =>
            {
                (true, dual.get(0))
            }
            slot => (false, slot),
        };
        match slot {
            AtomView::Fun(function)
                if function.get_nargs() == 2
                    && function.get_symbol().has_tag(&SPENSO_TAG.representation) =>
            {
                Some(SlotParts {
                    representation: function.get_symbol(),
                    dual,
                    dimension: function.get(0),
                    index: function.get(1),
                })
            }
            _ => None,
        }
    }

    /// The slot `rep(dimension, index)` of `slot`, dual exactly when `dual`.
    fn with_duality(slot: AtomView<'_>, dual: bool) -> Atom {
        let plain = match slot {
            AtomView::Fun(function)
                if function.get_symbol() == AIND_SYMBOLS.dind && function.get_nargs() == 1 =>
            {
                function.get(0)
            }
            slot => slot,
        };
        if dual {
            FunctionBuilder::new(AIND_SYMBOLS.dind)
                .add_arg(plain)
                .finish()
        } else {
            plain.to_owned()
        }
    }

    /// The slot that labels `slot` on half-edge `hedge`, which must be one of the
    /// slots of [`Self::new`] to share its labels.
    fn slot(&self, hedge: usize, slot: HalfEdgeIndexSlot) -> Atom {
        self.slots
            .get(&(hedge, slot))
            .cloned()
            .unwrap_or_else(|| Self::slot_atom(slot, hedge))
    }

    /// The inspection details of half-edge `hedge` of a `particle` with `flow`:
    /// a summary such as `g · source · μ, a` and for each index, by its label,
    /// its representation with the dimension, starred when dual, and once pinned
    /// its Spenso slot, as in `Color fundamental* (3)` and
    /// `dind(cof(3, hedge(3, 1)))`.
    fn details(&self, particle: &Particle, hedge: usize, flow: Flow) -> HalfEdgeDetails {
        let side = match flow {
            Flow::Source => "source",
            Flow::Sink => "sink",
        };
        let mut indices = Vec::new();
        let mut properties = Vec::new();
        let mut expanded = Vec::new();
        for slot in particle.half_edge_tensor_indices(flow) {
            let atom = self.slot(hedge, slot);
            let index = self.aliases.index_text(&atom, &self.settings);
            let (representation, spenso) = Self::describe_slot(slot.kind, atom.as_view());
            properties.push((index.clone(), representation));
            expanded.push((index.clone(), spenso));
            indices.push(index);
        }
        let mut summary = format!("{} · {side}", particle.name);
        if indices.is_empty() {
            properties.push(("Indices".to_owned(), "None (scalar)".to_owned()));
        } else {
            summary = format!("{summary} · {}", indices.join(", "));
        }
        HalfEdgeDetails {
            summary,
            properties,
            expanded,
        }
    }

    /// Add the [`Self::details`] of half-edge `hedge` to the inspection fields
    /// `edge` of its edge, which native SVG shows for that half alone.
    #[cfg(feature = "svg")]
    pub(crate) fn inspect(
        &self,
        edge: &mut Details,
        particle: &Particle,
        hedge: usize,
        flow: Flow,
    ) {
        let field = match flow {
            Flow::Source => "source-details",
            Flow::Sink => "sink-details",
        };
        let details = serde_json::to_value(self.details(particle, hedge, flow));
        edge.insert(field, details.expect("strings serialize to JSON"));
    }

    /// The representation of a `slot` of the family `kind` with its dimension,
    /// and the slot in Spenso notation without namespaces, both with readable
    /// indices.
    fn describe_slot(kind: HalfEdgeIndexKind, slot: AtomView<'_>) -> (String, String) {
        let source = Self::cooking().uncook(slot);
        let text = |atom: AtomView<'_>| {
            let printed = atom.render().file_no_namespace().to_string();
            printed.replace(',', ", ")
        };
        let family = match kind {
            HalfEdgeIndexKind::Bispinor => "Bispinor",
            HalfEdgeIndexKind::Lorentz => "Lorentz",
            HalfEdgeIndexKind::Fundamental => "Color fundamental",
            HalfEdgeIndexKind::Antifundamental => "Color fundamental*",
            HalfEdgeIndexKind::Adjoint => "Color adjoint",
            HalfEdgeIndexKind::Sextet => "Color sextet",
            HalfEdgeIndexKind::Antisextet => "Color sextet*",
        };
        let representation = match Self::slot_parts(source.as_view()) {
            Some(parts) => format!("{family} ({})", text(parts.dimension)),
            None => family.to_owned(),
        };
        (representation, text(source.as_view()))
    }

    /// Presentation MathML of the label of `slot` on half-edge `hedge`.
    #[cfg(any(feature = "svg", test))]
    pub(crate) fn mathml(
        &self,
        hedge: usize,
        slot: HalfEdgeIndexSlot,
    ) -> Result<String, ExportError> {
        self.aliases
            .slot_mathml(&self.slot(hedge, slot), &self.settings)
    }

    /// Typst math source of the label of `slot` on half-edge `hedge`.
    #[cfg(any(feature = "svg", test))]
    pub(crate) fn typst(&self, hedge: usize, slot: HalfEdgeIndexSlot) -> String {
        self.typst_with(hedge, slot, self.settings.show_dimensions)
    }

    /// [`Self::typst`] with or without representation dimensions.
    fn typst_with(&self, hedge: usize, slot: HalfEdgeIndexSlot, show_dimensions: bool) -> String {
        let settings = TensorDisplaySettings {
            show_dimensions,
            ..self.settings.clone()
        };
        self.aliases.slot_typst(&self.slot(hedge, slot), &settings)
    }

    /// The trusted Typst `tensor-index-labels` entry of the `indices` of
    /// half-edge `hedge`: for every index style of `styles` and both dimension
    /// settings, keyed by the style and `str(show-dimensions)`, the math content
    /// of each index. The physics style shows this content as is and never
    /// evaluates a string.
    ///
    /// ```text
    /// ("alphabet": ("false": ($italic(λ)$,), "true": (…)), "graph": …)
    /// ```
    pub(crate) fn typst_labels(
        styles: &[Self],
        hedge: usize,
        indices: &[HalfEdgeIndexSlot],
    ) -> String {
        let styles = styles.iter().map(|labels| {
            let settings = [false, true].map(|show_dimensions| {
                // A trailing comma keeps one label an array.
                let labels: String = indices
                    .iter()
                    .map(|slot| format!("${}$,", labels.typst_with(hedge, *slot, show_dimensions)))
                    .collect();
                format!("\"{show_dimensions}\": ({labels})")
            });
            let style = display::typst_string(&labels.settings.index_style);
            format!("{style}: ({})", settings.join(", "))
        });
        format!("({})", styles.collect::<Vec<_>>().join(", "))
    }
}

impl FeynmanDiagram {
    /// The tensor index labels of every half-edge in each of the [`INDEX_STYLES`],
    /// as the tensor display prints them with the numerator.
    ///
    /// # Errors
    /// Returns the error of a derived numerator whose fragments do not compose.
    pub(crate) fn styled_index_labels(&self) -> Result<Vec<HalfEdgeIndexLabels>, DiagramError> {
        let numerator = self.numerator()?;
        Ok(INDEX_STYLES
            .iter()
            .map(|style| {
                self.half_edge_index_labels(
                    Some(numerator),
                    &TensorDisplaySettings {
                        index_style: (*style).to_owned(),
                        ..TensorDisplaySettings::default()
                    },
                )
            })
            .collect())
    }

    /// The trusted Typst dictionary of the tensor index labels of every
    /// half-edge with indices, keyed by its native half-edge ID as a string, in
    /// every index style of `styles` with and without dimensions (see
    /// [`HalfEdgeIndexLabels::typst_labels`]).
    pub(crate) fn typst_tensor_index_labels(&self, styles: &[HalfEdgeIndexLabels]) -> String {
        let entries: Vec<_> = self
            .particle_half_edges()
            .filter_map(|(hedge, particle, flow)| {
                let indices = particle.half_edge_tensor_indices(flow);
                (!indices.is_empty()).then(|| {
                    let labels = HalfEdgeIndexLabels::typst_labels(styles, hedge, &indices);
                    format!("\"{hedge}\": {labels}")
                })
            })
            .collect();
        display::typst_dictionary(&entries)
    }

    /// The Typst dictionary of the [`HalfEdgeIndexLabels::details`] of every
    /// half-edge, keyed by the index style of `styles`, then by its native
    /// half-edge ID as a string.
    pub(crate) fn typst_half_edge_details(&self, styles: &[HalfEdgeIndexLabels]) -> String {
        let styles: Vec<_> = styles
            .iter()
            .map(|labels| {
                let entries: Vec<_> = self
                    .particle_half_edges()
                    .map(|(hedge, particle, flow)| {
                        let details = labels.details(particle, hedge, flow);
                        format!("\"{hedge}\": {}", details.typst())
                    })
                    .collect();
                let style = display::typst_string(&labels.settings.index_style);
                format!("{style}: {}", display::typst_dictionary(&entries))
            })
            .collect();
        display::typst_dictionary(&styles)
    }

    /// The tensor index labels of every half-edge of this diagram, as
    /// [`Particle::half_edge_tensor_indices`] derives them, extending the
    /// labels of the indices of `numerator`, this diagram's aggregate.
    pub(crate) fn half_edge_index_labels(
        &self,
        numerator: Option<&SymbolicTensor<PartialStructure>>,
        settings: &TensorDisplaySettings,
    ) -> HalfEdgeIndexLabels {
        let slots = self
            .particle_half_edges()
            .flat_map(|(hedge, particle, flow)| {
                let indices = particle.half_edge_tensor_indices(flow);
                indices.into_iter().map(move |slot| (hedge, slot))
            });
        HalfEdgeIndexLabels::new(slots, numerator, settings)
    }

    /// Whether any half-edge of this diagram has a tensor index.
    #[cfg(feature = "svg")]
    pub(crate) fn has_half_edge_indices(&self) -> bool {
        self.particle_half_edges()
            .any(|(_, particle, flow)| !particle.half_edge_tensor_indices(flow).is_empty())
    }

    /// Every native half-edge with the particle of its edge and its flow.
    fn particle_half_edges(&self) -> impl Iterator<Item = (usize, &Particle, Flow)> {
        self.edges().flat_map(move |(edge, _, data)| {
            let particle = self
                .model()
                .particle_by_id(data.particle)
                .expect("validated diagram particle IDs resolve in the owned model");
            [
                (DiagramEndpoint::Source, Flow::Source),
                (DiagramEndpoint::Target, Flow::Sink),
            ]
            .into_iter()
            .filter_map(move |(endpoint, flow)| {
                let hedge = self.half_edge_id(DiagramHalfEdge { edge, endpoint })?;
                Some((hedge.0, particle, flow))
            })
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use feynkit_model::HalfEdgeIndexKind::{
        Adjoint, Antifundamental, Antisextet, Bispinor, Fundamental, Lorentz, Sextet,
    };
    use feynkit_model::Model;
    use idenso::display::{TensorDisplayMode, TensorNotation};
    use serde::Deserialize;
    use serde_json::json;
    use spenso::structure::representation::LibraryRep;
    use spenso::tensor_symbol;
    use symbolica::{function, symbol};

    /// The Typst sources that the template's `half-edge-index-source` must print
    /// as well: `crates/clinnet/tests/resources/gamma-half-edge-behavior.typ`
    /// checks the template against the same fixture. Positions cover the
    /// subscriptless first cycle of primary half-edges from half-edge 0 to the
    /// last letter, the first primary half-edge past it, Cantor-paired other
    /// indices, six- and eight-letter palettes, one- and two-digit generations,
    /// the last exact ranks of both lanes next to the first hashed ones, and
    /// the largest half-edge and ordinal, `i64::MAX`, whose ranks and Cantor
    /// pairs fall back to hashed positions. The template must not overflow on
    /// any of them.
    const SOURCES: &str =
        include_str!("../../clinnet/tests/resources/half-edge-index-sources.json");

    #[derive(Deserialize)]
    struct Sources {
        styles: Vec<String>,
        indices: Vec<Pinned>,
    }

    /// One pinned half-edge index: its half-edge, family and ordinal, its labels
    /// in the alphabet, graph and raw styles, and its slot with dimensions, in
    /// which `#` stands for the label.
    #[derive(Deserialize)]
    struct Pinned {
        hedge: usize,
        kind: String,
        ordinal: Option<usize>,
        labels: [String; 3],
        dimensions: String,
    }

    impl Pinned {
        fn slot(&self) -> HalfEdgeIndexSlot {
            let kind = [
                Bispinor,
                Lorentz,
                Fundamental,
                Antifundamental,
                Adjoint,
                Sextet,
                Antisextet,
            ]
            .into_iter()
            .find(|kind| kind.to_string() == self.kind)
            .unwrap_or_else(|| panic!("unknown index kind {}", self.kind));
            HalfEdgeIndexSlot {
                kind,
                ordinal: self.ordinal,
            }
        }
    }

    fn pinned() -> Vec<Pinned> {
        let sources: Sources = serde_json::from_str(SOURCES).unwrap();
        assert_eq!(sources.styles, INDEX_STYLES);
        sources.indices
    }

    fn settings(style: &str, show_dimensions: bool) -> TensorDisplaySettings {
        TensorDisplaySettings {
            index_style: style.to_owned(),
            show_dimensions,
            ..TensorDisplaySettings::default()
        }
    }

    fn pinned_slots() -> Vec<(usize, HalfEdgeIndexSlot)> {
        pinned()
            .iter()
            .map(|index| (index.hedge, index.slot()))
            .collect()
    }

    #[test]
    fn half_edge_indices_print_the_typst_sources_of_the_template() {
        let pinned = pinned();
        for (position, style) in INDEX_STYLES.into_iter().enumerate() {
            for show_dimensions in [false, true] {
                let labels = HalfEdgeIndexLabels::new(
                    pinned_slots(),
                    None,
                    &settings(style, show_dimensions),
                );
                for index in &pinned {
                    let label = &index.labels[position];
                    let expected = if show_dimensions {
                        index.dimensions.replace('#', label)
                    } else {
                        label.clone()
                    };
                    let case = format!("h{} {style} {show_dimensions}", index.hedge);
                    assert_eq!(labels.typst(index.hedge, index.slot()), expected, "{case}");
                }
            }
        }
    }

    #[test]
    fn half_edge_indices_print_as_the_tensor_display_prints_their_slots() {
        let head = tensor_symbol!("half_edge_label_tests::T");
        for (hedge, slot) in pinned_slots() {
            let atom = HalfEdgeIndexLabels::slot_atom(slot, hedge);
            let tensor = FunctionBuilder::new(head).add_arg(&atom).finish();
            for style in INDEX_STYLES {
                for show_dimensions in [false, true] {
                    let settings = settings(style, show_dimensions);
                    let labels = HalfEdgeIndexLabels::new([(hedge, slot)], None, &settings);
                    let (typst, mathml) = (
                        labels.typst(hedge, slot),
                        labels.mathml(hedge, slot).unwrap(),
                    );
                    let case = format!("h{hedge} {slot:?} {style} {show_dimensions}");
                    if show_dimensions {
                        // The whole slot, byte for byte as Spenso displays it alone.
                        let aliases = IndexAliases::for_atom(&atom, style);
                        let notation = TensorNotation::new(atom.as_view(), &aliases);
                        assert_eq!(
                            typst,
                            settings.format_atom(&atom, TensorDisplayMode::Typst),
                            "{case}"
                        );
                        assert_eq!(
                            mathml,
                            notation.export(&settings.mathml_options()).unwrap(),
                            "{case}"
                        );
                    } else {
                        // The label of the index in a tensor.
                        let aliases = IndexAliases::for_atom(&tensor, style);
                        let notation = TensorNotation::new(tensor.as_view(), &aliases);
                        let tensor_typst =
                            notation.format(&settings.render_options(TensorDisplayMode::Typst));
                        let tensor_mathml = notation.export(&settings.mathml_options()).unwrap();
                        assert!(
                            tensor_typst.contains(&typst),
                            "{case}: {typst} in {tensor_typst}"
                        );
                        assert!(
                            tensor_mathml.contains(&mathml),
                            "{case}: {mathml} in {tensor_mathml}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn numerator_slots_lend_half_edges_their_dimension_and_collisions() {
        let head = symbol!("half_edge_label_tests::N");
        let lorentz = HalfEdgeIndexSlot {
            kind: Lorentz,
            ordinal: None,
        };
        // The explicit index 5 takes λ, the letter of half-edge 4, which moves on to τ.
        let numerator = function!(
            head,
            Minkowski {}
                .new_rep(symbol!("D"))
                .to_symbolic([symbols::hedge_index().call((4, 1))]),
            Minkowski {}.new_rep(4).to_symbolic([Atom::num(5)])
        );
        let tensor = SymbolicTensor::infer(numerator.clone()).unwrap();
        for (style, label, mathml) in [
            (
                "alphabet",
                "italic(τ)",
                r#"<mi mathvariant="normal">𝜏</mi>"#,
            ),
            (
                "graph",
                "italic(μ)_(4)",
                r#"<msub><mi mathvariant="normal">𝜇</mi><mi>4</mi></msub>"#,
            ),
            (
                "raw",
                "⁴.¹",
                "<msub><mi>h</mi><mrow><mrow><mn>4</mn></mrow><mi>.</mi><mrow><mn>1</mn></mrow></mrow></msub>",
            ),
        ] {
            let plain = settings(style, false);
            let printed = plain.format_atom(&numerator, TensorDisplayMode::Typst);
            let labels = HalfEdgeIndexLabels::new([(4, lorentz)], Some(&tensor), &plain);
            assert_eq!(labels.typst(4, lorentz), label);
            assert_eq!(
                labels.mathml(4, lorentz).unwrap(),
                format!("<mrow>{mathml}</mrow>")
            );
            // The half-edge reads as in the printed numerator.
            assert!(
                printed.contains(&format!(r#"class("normal","mink"_(D))^({label})"#)),
                "{printed}"
            );
            let labels =
                HalfEdgeIndexLabels::new([(4, lorentz)], Some(&tensor), &settings(style, true));
            assert_eq!(
                labels.typst(4, lorentz),
                format!(r#"class("normal","mink"_(D))^({label})"#)
            );
            assert_eq!(
                labels.mathml(4, lorentz).unwrap(),
                format!(
                    "<mrow><mmultiscripts><msub><mi>mink</mi><mi>D</mi></msub><none/><mrow>{mathml}</mrow></mmultiscripts></mrow>"
                )
            );
        }
    }

    #[test]
    fn numerator_ports_without_a_local_index_name_unique_families() {
        let head = symbol!("half_edge_label_tests::P");
        let port = Minkowski {}
            .new_rep(symbol!("D"))
            .to_symbolic([symbols::hedge_index().call((7,))]);
        let tensor = SymbolicTensor::infer(function!(head, port.clone())).unwrap();
        let unique = HalfEdgeIndexSlot {
            kind: Lorentz,
            ordinal: None,
        };
        let second = HalfEdgeIndexSlot {
            ordinal: Some(2),
            ..unique
        };
        let labels = HalfEdgeIndexLabels::new(
            [(7, unique), (7, second)],
            Some(&tensor),
            &settings("graph", true),
        );
        assert_eq!(labels.slot(7, unique), port);
        assert_eq!(
            labels.slot(7, second),
            HalfEdgeIndexLabels::slot_atom(second, 7)
        );
        assert!(
            labels
                .typst(7, unique)
                .starts_with(r#"class("normal","mink"_(D))"#)
        );
    }

    /// The details of a half-edge of `particle` whose labels extend `numerator`.
    fn details(
        particle: &Particle,
        hedge: usize,
        flow: Flow,
        numerator: Option<&SymbolicTensor<PartialStructure>>,
        settings: &TensorDisplaySettings,
    ) -> HalfEdgeDetails {
        let indices = particle.half_edge_tensor_indices(flow);
        let slots = indices.into_iter().map(|slot| (hedge, slot));
        HalfEdgeIndexLabels::new(slots, numerator, settings).details(particle, hedge, flow)
    }

    #[test]
    fn details_name_the_side_indices_representations_and_slots_of_a_half_edge() {
        let model = Model::standard_model();
        let particle = |name| model.particle(name).unwrap().clone();
        let sextet = Particle {
            name: "S6".to_owned(),
            spin: 1,
            color: 6,
            ..particle("H")
        };
        let graviton = Particle {
            name: "G".to_owned(),
            spin: 5,
            ..particle("a")
        };
        let (source, sink) = (Flow::Source, Flow::Sink);
        // Every index with its representation, and with its slot once pinned.
        let cases: [(_, _, _, _, &[[&str; 3]]); 7] = [
            (particle("H"), 2, source, "H · source", &[]),
            (
                particle("g"),
                8,
                source,
                "g · source · μ₁, e₂",
                &[
                    ["μ₁", "Lorentz (4)", "mink(4, hedge(8, 1))"],
                    ["e₂", "Color adjoint (8)", "coad(8, hedge(8, 1))"],
                ],
            ),
            (
                particle("u"),
                0,
                source,
                "u · source · a, i",
                &[
                    ["a", "Bispinor (4)", "bis(4, hedge(0, 1))"],
                    ["i", "Color fundamental (3)", "cof(3, hedge(0, 1))"],
                ],
            ),
            (
                particle("u"),
                0,
                sink,
                "u · sink · a, i",
                &[
                    ["a", "Bispinor (4)", "bis(4, hedge(0, 1))"],
                    ["i", "Color fundamental* (3)", "dind(cof(3, hedge(0, 1)))"],
                ],
            ),
            (
                sextet.clone(),
                12,
                source,
                "S6 · source · M₃",
                &[["M₃", "Color sextet (6)", "cos(6, hedge(12, 1))"]],
            ),
            (
                sextet,
                13,
                sink,
                "S6 · sink · J₄",
                &[["J₄", "Color sextet* (6)", "dind(cos(6, hedge(13, 1)))"]],
            ),
            (
                graviton,
                7,
                source,
                "G · source · ω, κ₁₈₂",
                &[
                    ["ω", "Lorentz (4)", "mink(4, hedge(7, 1))"],
                    ["κ₁₈₂", "Lorentz (4)", "mink(4, hedge(7, 2))"],
                ],
            ),
        ];
        for (particle, hedge, flow, summary, indices) in cases {
            let rows = |column: usize| -> Vec<(String, String)> {
                indices
                    .iter()
                    .map(|index| (index[0].to_owned(), index[column].to_owned()))
                    .collect()
            };
            let mut properties = rows(1);
            if indices.is_empty() {
                properties.push(("Indices".to_owned(), "None (scalar)".to_owned()));
            }
            // The rows name the dimensions, so the indices never repeat them.
            for show_dimensions in [false, true] {
                assert_eq!(
                    details(
                        &particle,
                        hedge,
                        flow,
                        None,
                        &settings("alphabet", show_dimensions)
                    ),
                    HalfEdgeDetails {
                        summary: summary.to_owned(),
                        properties: properties.clone(),
                        expanded: rows(2),
                    }
                );
            }
        }
    }

    #[test]
    fn details_follow_the_index_style_and_serialize_for_both_renderers() {
        let model = Model::standard_model();
        let photon = model.particle("a").unwrap();
        for (style, index) in [("alphabet", "ω"), ("graph", "μ₇"), ("raw", "₇.₁")] {
            let details = details(photon, 7, Flow::Sink, None, &settings(style, false));
            assert_eq!(details.summary, format!("a · sink · {index}"));
            assert_eq!(
                serde_json::to_value(&details).unwrap(),
                json!({
                    "summary": format!("a · sink · {index}"),
                    "properties": [[index, "Lorentz (4)"]],
                    "expanded-properties": [[index, "mink(4, hedge(7, 1))"]],
                })
            );
            assert_eq!(
                details.typst(),
                format!(
                    r#"(summary: "a · sink · {index}", properties: (("{index}", "Lorentz (4)"),), expanded-properties: (("{index}", "mink(4, hedge(7, 1))"),))"#
                )
            );
        }
        // Without indices, pinning has nothing to add.
        let scalar = model.particle("H").unwrap();
        let details = details(scalar, 7, Flow::Sink, None, &settings("alphabet", false));
        let none = json!([["Indices", "None (scalar)"]]);
        assert_eq!(
            serde_json::to_value(&details).unwrap(),
            json!({"summary": "H · sink", "properties": none})
        );
        assert_eq!(
            details.typst(),
            r#"(summary: "H · sink", properties: (("Indices", "None (scalar)"),))"#
        );
    }

    #[test]
    fn details_show_the_dimension_and_label_of_the_numerator_slot() {
        let head = symbol!("half_edge_label_tests::I");
        let index = symbols::hedge_index().call((4, 1));
        let encoded = CookSettings::reversible()
            .cook_function(
                index
                    .as_fun_view()
                    .expect("half-edge indices are functions"),
            )
            .unwrap();
        let model = Model::standard_model();
        let lorentz = HalfEdgeIndexSlot {
            kind: Lorentz,
            ordinal: None,
        };
        let dimension = Minkowski {}.new_rep(symbol!("D"));
        for index in [index, encoded] {
            // The explicit index 5 takes the letter λ of half-edge 4.
            let numerator = function!(
                head,
                dimension.to_symbolic([index]),
                Minkowski {}.new_rep(4).to_symbolic([Atom::num(5)])
            );
            let tensor = SymbolicTensor::infer(numerator).unwrap();
            let settings = settings("alphabet", false);
            let labels = HalfEdgeIndexLabels::new([(4, lorentz)], Some(&tensor), &settings);
            let photon = model.particle("a").unwrap();
            let details = details(photon, 4, Flow::Source, Some(&tensor), &settings);
            let label = labels.typst(4, lorentz);
            let letter = details.properties[0].0.clone();
            assert!(label.starts_with(&format!("italic({letter})")), "{label}");
            assert_ne!(letter, "λ");
            assert_eq!(
                (details.properties, details.expanded),
                (
                    vec![(letter.clone(), "Lorentz (D)".to_owned())],
                    vec![(letter, "mink(D, hedge(4, 1))".to_owned())]
                )
            );
        }
    }

    #[test]
    fn typst_labels_hold_every_style_with_and_without_dimensions() {
        let gluon = [Lorentz, Adjoint].map(|kind| HalfEdgeIndexSlot {
            kind,
            ordinal: None,
        });
        let styles: Vec<_> = INDEX_STYLES
            .into_iter()
            .map(|style| {
                HalfEdgeIndexLabels::new(gluon.map(|slot| (4, slot)), None, &settings(style, false))
            })
            .collect();
        assert_eq!(
            HalfEdgeIndexLabels::typst_labels(&styles, 4, &gluon),
            concat!(
                r#"("alphabet": ("false": ($italic(λ)$,$e$,), "#,
                r#""true": ($class("normal","mink"_(4))^(italic(λ))$,$class("normal","coad"_(8))^(e)$,)), "#,
                r#""graph": ("false": ($italic(μ)_(4)$,$a_(4)$,), "#,
                r#""true": ($class("normal","mink"_(4))^(italic(μ)_(4))$,$class("normal","coad"_(8))^(a_(4))$,)), "#,
                r#""raw": ("false": ($⁴.¹$,$⁴.¹$,), "#,
                r#""true": ($class("normal","mink"_(4))^(⁴.¹)$,$class("normal","coad"_(8))^(⁴.¹)$,)))"#,
            )
        );
    }

    /// A quark propagator and its vertex give a numerator both the slot of a
    /// half-edge's index and its dual. In either order, each half borrows their
    /// dimension `D` and keeps its own duality and script row: the source half
    /// its upper fundamental index, the sink half its starred lower one. A
    /// numerator with only the opposite duality still lends its dimension and
    /// index without flipping the half.
    #[test]
    fn numerator_slots_keep_the_duality_of_each_half() {
        let head = symbol!("half_edge_label_tests::Q");
        for (representation, name, [source, sink]) in [
            (
                LibraryRep::from(ColorFundamental {}),
                "cof",
                [Fundamental, Antifundamental],
            ),
            (
                LibraryRep::from(ColorSextet {}),
                "cos",
                [Sextet, Antisextet],
            ),
        ] {
            let slot = |hedge: usize, dual: bool| {
                let rep = if dual {
                    representation.dual()
                } else {
                    representation
                };
                rep.new_rep(symbol!("D"))
                    .to_symbolic([symbols::hedge_index().call((hedge, 1))])
            };
            // Half-edge 2 is the source half of a line, half-edge 3 its sink half.
            let halves = [(2, source, false), (3, sink, true)];
            let numerators = [
                vec![slot(2, false), slot(2, true), slot(3, false), slot(3, true)],
                vec![slot(2, true), slot(2, false), slot(3, true), slot(3, false)],
                // Only the opposite duality of each half.
                vec![slot(2, true), slot(3, false)],
            ];
            for (case, arguments) in numerators.iter().enumerate() {
                let numerator = arguments
                    .iter()
                    .fold(FunctionBuilder::new(head), |function, argument| {
                        function.add_arg(argument)
                    })
                    .finish();
                let tensor = SymbolicTensor::infer(numerator).unwrap();
                let labels = HalfEdgeIndexLabels::new(
                    halves.map(|(hedge, kind, _)| {
                        (
                            hedge,
                            HalfEdgeIndexSlot {
                                kind,
                                ordinal: None,
                            },
                        )
                    }),
                    Some(&tensor),
                    &settings("alphabet", true),
                );
                for (hedge, kind, dual) in halves {
                    let index = HalfEdgeIndexSlot {
                        kind,
                        ordinal: None,
                    };
                    let message = format!("{name} case {case} h{hedge}");
                    assert_eq!(labels.slot(hedge, index), slot(hedge, dual), "{message}");
                    let shown = if dual {
                        format!(r#"class("normal","{name}"_(D)^("*"))_("#)
                    } else {
                        format!(r#"class("normal","{name}"_(D))^("#)
                    };
                    let typst = labels.typst(hedge, index);
                    assert!(typst.starts_with(&shown), "{message}: {typst}");
                }
            }
        }
    }

    /// Indices only the diagram has extend the numerator's labels and never
    /// move them. The explicit indices 5 to 8 displace half-edge 4 from its
    /// letter, position 5, to position 9 in the numerator printed alone.
    /// Half-edge 8, which only the diagram has, prefers that position 9 too,
    /// and must take the next free position 10 instead.
    #[test]
    fn diagram_only_half_edges_never_move_numerator_labels() {
        let head = symbol!("half_edge_label_tests::M");
        let mink = |index: Atom| Minkowski {}.new_rep(4).to_symbolic([index]);
        let numerator = iter::once(mink(symbols::hedge_index().call((4, 1))))
            .chain((5..=8).map(|index| mink(Atom::num(index))))
            .fold(FunctionBuilder::new(head), |function, argument| {
                function.add_arg(&argument)
            })
            .finish();
        let tensor = SymbolicTensor::infer(numerator.clone()).unwrap();
        let lorentz = HalfEdgeIndexSlot {
            kind: Lorentz,
            ordinal: None,
        };
        let representation = LibraryRep::from(Minkowski {}).symbol();
        let position = |aliases: &IndexAliases, hedge: usize| {
            aliases.entries[&(representation, symbols::hedge_index().call((hedge, 1)))].0
        };
        let alone = IndexAliases::for_atom(&numerator, "alphabet");
        assert_eq!(position(&alone, 4), Some(9));
        let plain = settings("alphabet", false);
        let labels = HalfEdgeIndexLabels::new([(4, lorentz), (8, lorentz)], Some(&tensor), &plain);
        assert_eq!(position(&labels.aliases, 4), Some(9));
        assert_eq!(position(&labels.aliases, 8), Some(10));
        // Position 9 is the first letter of the second generation, 10 the second.
        assert_eq!(labels.typst(4, lorentz), "italic(μ)_(1)");
        assert_eq!(labels.typst(8, lorentz), "italic(ν)_(1)");
        let printed = plain.format_atom(&numerator, TensorDisplayMode::Typst);
        assert!(printed.contains("italic(μ)_(1)"), "{printed}");
    }

    /// A reversibly encoded `hedge(4, 1)` is a variable, not a function. The
    /// half-edge still borrows its numerator slot, with the dimension `D` and
    /// the encoded index as its alias identity, so both read alike. Scalar
    /// metadata, which has no indices, lends nothing.
    #[test]
    fn encoded_numerator_indices_lend_half_edges_their_dimension() {
        let head = symbol!("half_edge_label_tests::E");
        let index = symbols::hedge_index().call((4, 1));
        let encoded_index = CookSettings::reversible()
            .cook_function(
                index
                    .as_fun_view()
                    .expect("half-edge indices are functions"),
            )
            .unwrap();
        assert!(matches!(encoded_index.as_view(), AtomView::Var(_)));
        let dimension = Minkowski {}.new_rep(symbol!("D"));
        let slot = dimension.to_symbolic([index]);
        let encoded = dimension.to_symbolic([encoded_index]);
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        assert_eq!(cooking.uncook(encoded.as_view()), slot);
        let numerator = function!(head, encoded.clone());
        let tensor = SymbolicTensor::infer(numerator.clone()).unwrap();
        let lorentz = HalfEdgeIndexSlot {
            kind: Lorentz,
            ordinal: None,
        };
        for style in INDEX_STYLES {
            let labels =
                HalfEdgeIndexLabels::new([(4, lorentz)], Some(&tensor), &settings(style, false));
            assert_eq!(labels.slot(4, lorentz), encoded, "{style}");
            let label = labels.typst(4, lorentz);
            let printed = settings(style, false).format_atom(&numerator, TensorDisplayMode::Typst);
            assert!(printed.contains(&label), "{style}: {label} in {printed}");
            let labels =
                HalfEdgeIndexLabels::new([(4, lorentz)], Some(&tensor), &settings(style, true));
            let typst = labels.typst(4, lorentz);
            assert!(
                typst.starts_with(r#"class("normal","mink"_(D))^("#),
                "{style}: {typst}"
            );
        }
        let scalar = symbol!("half_edge_label_tests::S"; Scalar);
        let mut slots = NumeratorSlots::default();
        slots.collect(function!(scalar, encoded.clone()).as_view(), &cooking);
        assert!(slots.printed.is_empty() && slots.adoptable.is_empty());
        // One pass lists the slots just as the printed numerator does.
        let [quark, antiquark] = [Fundamental, Antifundamental].map(|kind| {
            let ordinal = None;
            HalfEdgeIndexLabels::slot_atom(HalfEdgeIndexSlot { kind, ordinal }, 5)
        });
        let atom = function!(head, antiquark, encoded, quark, slot);
        slots.collect(atom.as_view(), &cooking);
        let mut printed = Vec::new();
        IndexAliases::collect_slots(atom.as_view(), &mut HashSet::new(), &mut printed);
        assert_eq!(slots.printed, printed);
        assert_eq!(slots.adoptable.len(), 3);
    }
}
