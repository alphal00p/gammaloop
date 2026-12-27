//! On-demand browser for the collections of every generation stage.
//!
//! One [`Collection`] indexes a retained set in a single pass and then answers page,
//! filter and selection requests with exactly the rows, chips and drawing on screen.
//! The browser side (`explorer.js`) holds no diagram data and the Python side
//! (`explorer.py`) only relays JSON, so a set of 10⁵ diagrams costs one compact index.
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::ffi::CString;
use std::fmt::Write;
use std::hash::Hash;
use std::sync::{Arc, Mutex, OnceLock};

use feynkit_amplitude::Amplitude;
use feynkit_generator::{
    BuiltDiagramSet, DiagramSet, PreparedDiagram, PreparedEndpoint, RoutedSet, SignedRoutedDiagram,
};
use feynkit_graph::{
    DiagramError, FeynmanDiagram, LoopMomentumBasis, NumeratorSource, SceneOptions, expressions,
};
use feynkit_model::{Model, ParticleId};
use linnest::svg::{LabelSource, Scene};
use linnet_render_py::{PyDiagramView, PyRenderSettings};
use pyo3::exceptions::{PyImportError, PyIndexError, PyRuntimeError, PyTypeError, PyValueError};
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyAnyMethods, PyBool, PyDict, PyDictMethods, PyInt, PyModule, PyTuple};
use pyo3::{Bound, Py, PyAny, PyResult, Python, pyclass, pymethods};
use serde_json::{Value, json};
use spynso3::display as tensor_display;
use spynso3::display::{DisplaySettings, NOTEBOOK_STYLE};

use crate::generation::results::{PyDiagramSet, PyPreparedDiagram, PySignedRoutedDiagram};
use crate::graph::PyFeynmanDiagram;
use crate::render_settings::PyDiagramStyle;
use crate::staged_scenes::{
    prepared_diagram_scene, routed_diagram_scene, skeleton_scene, thumbnail_scene,
};
use crate::{display, error};

const WIDGET_MIME: &str = "application/vnd.jupyter.widget-view+json";
const ROWS_PER_PAGE: usize = 8;
const CHIPS_PER_PAGE: usize = 6;
const FLAVOUR_PILLS: usize = 6;
/// Distinct particles named by one chip before the rest is abbreviated.
const CHIP_PARTICLES: usize = 3;
/// Amplitudes up to this size list every diagram as its own row.
const SINGLE_ROWS: usize = 12;
/// Longest overall factor spelled out in a weight badge.
const WEIGHT_CHARS: usize = 24;
const THUMBNAIL_CAPACITY: usize = 256;
const STAGE_CAPACITY: usize = 48;
/// Largest propagator list sent in one integrand RPC payload.
const INTEGRAND_PROPAGATORS: usize = 256;
/// Longest imported name shown inside one integrand entry.
const INTEGRAND_LABEL_CHARS: usize = 48;
/// Larger contributions stay in Python: a notebook output cannot lay them out usefully.
const TERM_BYTES: usize = 2 * 1024 * 1024;
const INK: &str = "#3d2645";

/// The retained result of one generation stage, shared with its Python owner.
#[derive(Clone)]
pub(crate) enum Source {
    Discovered(Arc<DiagramSet>),
    Routed(Arc<RoutedSet>),
    Built(Arc<BuiltDiagramSet>),
    Amplitude(Amplitude),
}

impl Source {
    fn len(&self) -> usize {
        match self {
            Self::Discovered(set) => set.len(),
            Self::Routed(set) => set.len(),
            Self::Built(set) => set.len(),
            Self::Amplitude(amplitude) => amplitude.diagrams().len(),
        }
    }

    fn kind(&self) -> &'static str {
        match self {
            Self::Discovered(_) => "generated",
            Self::Routed(_) => "routed",
            Self::Built(_) => "built",
            Self::Amplitude(_) => "amplitude",
        }
    }

    /// The heading, which names an adjoint as `Amplitude.render` does.
    fn title(&self) -> &'static str {
        match self {
            Self::Discovered(_) => "DiagramSet",
            Self::Routed(_) => "RoutedSet",
            Self::Built(_) => "FeynmanDiagramSet",
            Self::Amplitude(amplitude) if amplitude.is_conjugated() => "Conjugate amplitude",
            Self::Amplitude(_) => "Amplitude",
        }
    }

    /// Whether the terms are adjoints, whose factors are not those of their diagrams.
    fn conjugated(&self) -> bool {
        matches!(self, Self::Amplitude(amplitude) if amplitude.is_conjugated())
    }

    fn stage(&self) -> &'static str {
        match self {
            Self::Discovered(_) => "compact diagrams, no numerators",
            Self::Routed(_) => "signed routing, no numerators",
            Self::Built(_) => "constructed numerators",
            Self::Amplitude(_) => "coherent sum of weighted operators",
        }
    }

    /// An amplitude is only ever assembled from a finished selection.
    fn completed(&self) -> bool {
        match self {
            Self::Discovered(set) => set.report().completed,
            Self::Routed(set) => set.report().completed,
            Self::Built(set) => set.report().completed,
            Self::Amplitude(_) => true,
        }
    }

    fn name(&self, diagram: usize) -> Option<&str> {
        match self {
            Self::Discovered(_) => None,
            Self::Routed(set) => set.get(diagram)?.name(),
            Self::Built(set) => set.get(diagram)?.name(),
            Self::Amplitude(amplitude) => amplitude.diagrams().get(diagram)?.name(),
        }
    }

    fn built(&self, diagram: usize) -> Option<&FeynmanDiagram> {
        match self {
            Self::Built(set) => set.get(diagram),
            Self::Amplitude(amplitude) => amplitude.diagrams().get(diagram).map(Arc::as_ref),
            Self::Discovered(_) | Self::Routed(_) => None,
        }
    }

    /// The generated inventory and the position of `diagram` in it, while retained.
    fn origin(&self, diagram: usize) -> Option<(&DiagramSet, usize)> {
        match self {
            Self::Discovered(set) => Some((set, diagram)),
            Self::Routed(set) => Some((set.prepared(), *set.sources().get(diagram)?)),
            Self::Built(set) => Some((set.prepared()?, *set.sources().get(diagram)?)),
            Self::Amplitude(_) => None,
        }
    }

    fn prepared(&self, diagram: usize) -> Option<&PreparedDiagram> {
        let (set, index) = self.origin(diagram)?;
        set.get(index)
    }

    /// Valid Python for the selected diagram, under the stage's conventional name.
    /// An amplitude names the single weighted term, which builds no other wrapper.
    fn selector(&self, diagram: usize) -> String {
        match self {
            Self::Discovered(_) => format!("diagrams[{diagram}]"),
            Self::Routed(_) => format!("routed[{diagram}]"),
            Self::Built(_) => format!("built[{diagram}]"),
            Self::Amplitude(_) => format!("amplitude.term({diagram})"),
        }
    }

    /// Valid Python for skeleton `number`, which only a generated diagram set exposes.
    fn skeleton_selector(&self, number: usize) -> Option<String> {
        match self {
            Self::Discovered(_) => Some(format!("diagrams.skeletons[{number}]")),
            Self::Routed(_) | Self::Built(_) | Self::Amplitude(_) => None,
        }
    }

    /// Whether drawings can carry momenta, and whether they do initially.
    fn momenta(&self) -> Option<bool> {
        match self {
            Self::Discovered(_) => None,
            Self::Routed(_) | Self::Built(_) => Some(true),
            Self::Amplitude(_) => Some(false),
        }
    }
}

/// What one row of the topology list stands for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Grouping {
    /// The untyped skeleton shared by its dressings.
    Skeleton,
    /// Equal counts and connectivity, once skeletons are released.
    Shape,
    /// One row per diagram of a small amplitude.
    Single,
}

impl Grouping {
    fn of(source: &Source) -> Self {
        match source {
            Source::Discovered(_) | Source::Routed(_) => Self::Skeleton,
            Source::Built(set) if set.prepared().is_some() => Self::Skeleton,
            Source::Amplitude(_) if source.len() <= SINGLE_ROWS => Self::Single,
            Source::Built(_) | Source::Amplitude(_) => Self::Shape,
        }
    }

    fn label(self, number: usize) -> String {
        match self {
            Self::Skeleton => format!("S{number}"),
            Self::Shape => format!("G{number}"),
            Self::Single => format!("#{number}"),
        }
    }

    fn nouns(self) -> [&'static str; 2] {
        match self {
            Self::Skeleton => ["topology", "topologies"],
            Self::Shape => ["shape", "shapes"],
            Self::Single => ["diagram", "diagrams"],
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct Shape {
    loops: usize,
    vertices: usize,
    edges: usize,
    externals: usize,
    /// Connectivity of a constructed diagram; see [`Topology`]. Earlier stages are
    /// grouped by their exact skeletons and leave it at zero.
    connectivity: u64,
}

/// The sortable and searchable facts of one diagram. Names stay in their source.
struct DiagramEntry {
    group: usize,
    shape: Shape,
    aut: u128,
    /// Dense flavour bits of the internal lines; see [`Flavours`].
    particles: u128,
}

struct Group {
    /// Position in `skeletons()`, or the order of first appearance.
    number: usize,
    shape: Shape,
    aut: Option<u128>,
    members: Vec<usize>,
}

/// Internal particles, with antiparticles identified and densely numbered as they appear.
struct Flavours {
    /// Particle index to the index naming its particle–antiparticle pair.
    canonical: Vec<usize>,
    bits: Vec<Option<usize>>,
    particles: Vec<ParticleId>,
    /// `(diagram, flavour)` beyond the 128 flavours held by the bit masks.
    overflow: BTreeSet<(usize, usize)>,
}

impl Flavours {
    fn new(model: &Model) -> Self {
        let canonical: Vec<usize> = model
            .particles()
            .iter()
            .enumerate()
            .map(|(index, particle)| {
                if particle.is_antiparticle() {
                    particle.antiparticle.index()
                } else {
                    index
                }
            })
            .collect();
        Self {
            bits: vec![None; canonical.len()],
            canonical,
            particles: Vec::new(),
            overflow: BTreeSet::new(),
        }
    }

    fn insert(&mut self, diagram: usize, mask: &mut u128, particle: ParticleId) {
        let canonical = self.canonical[particle.index()];
        let bit = *self.bits[canonical].get_or_insert_with(|| {
            self.particles.push(ParticleId::from_index(canonical));
            self.particles.len() - 1
        });
        if bit < 128 {
            *mask |= 1 << bit;
        } else {
            self.overflow.insert((diagram, bit));
        }
    }

    /// The flavour of `particle`, if any internal line carries it.
    fn find(&self, particle: ParticleId) -> Option<usize> {
        self.bits[self.canonical[particle.index()]]
    }

    fn contains(&self, diagram: usize, mask: u128, flavour: usize) -> bool {
        if flavour < 128 {
            mask >> flavour & 1 == 1
        } else {
            self.overflow.contains(&(diagram, flavour))
        }
    }
}

/// Lazy name lookup built only when a search query falls through to diagram names.
struct NameIndex {
    /// The first diagram of each exact name.
    names: HashMap<String, usize>,
    /// Lowercase names, sorted, to find name prefixes without visiting diagrams.
    prefixes: Vec<String>,
}

impl NameIndex {
    fn build(source: &Source) -> Self {
        let mut names = HashMap::new();
        for diagram in 0..source.len() {
            if let Some(name) = source.name(diagram) {
                names.entry(name.to_owned()).or_insert(diagram);
            }
        }
        let mut prefixes: Vec<String> = names.keys().map(|name| lowercase(name)).collect();
        prefixes.sort_unstable();
        prefixes.dedup();
        Self { names, prefixes }
    }

    /// Whether some diagram name starts with `lowercase_prefix`.
    fn has_prefix(&self, lowercase_prefix: &str) -> bool {
        let start = self
            .prefixes
            .partition_point(|name| name.as_str() < lowercase_prefix);
        self.prefixes
            .get(start)
            .is_some_and(|name| name.starts_with(lowercase_prefix))
    }
}

/// Everything needed to sort, filter and page without visiting a diagram again.
struct Index {
    grouping: Grouping,
    diagrams: Vec<DiagramEntry>,
    groups: Vec<Group>,
    flavours: Flavours,
    loops: BTreeMap<usize, usize>,
    /// Every group in the unfiltered order of each [`Sort`], by [`Sort::position`].
    orders: [Vec<usize>; 3],
    /// Group of each row number.
    numbered: HashMap<usize, usize>,
    /// Lazily populated exact-name and prefix index; built only on name search.
    name_index: OnceLock<NameIndex>,
    /// Members of the grouping class each diagram leads; empty without classes.
    class_sizes: Vec<usize>,
}

impl Index {
    fn new(source: &Source, model: &Model) -> Self {
        let grouping = Grouping::of(source);
        let mut flavours = Flavours::new(model);
        let mut groups: Vec<Group> = Vec::new();
        let mut diagrams = Vec::with_capacity(source.len());
        let mut loops = BTreeMap::new();
        // Representatives of each shape bucket, compared exactly with every newcomer.
        let mut topologies: Vec<Option<Topology>> = Vec::new();
        let mut scratch = TopologyScratch::default();

        // Skeleton rows keep the numbering of `DiagramSet.skeletons`, whichever remain.
        let numbers: HashMap<usize, usize> = match (grouping, source.origin(0)) {
            (Grouping::Skeleton, Some((set, _))) => set
                .skeletons()
                .iter()
                .enumerate()
                .map(|(number, skeleton)| (skeleton.storage_id(), number))
                .collect(),
            _ => HashMap::new(),
        };
        let mut by_number: HashMap<usize, usize> = HashMap::new();
        let mut by_shape: HashMap<Shape, Vec<usize>> = HashMap::new();

        for diagram in 0..source.len() {
            let mut particles = 0;
            let mut internal = |particle| flavours.insert(diagram, &mut particles, particle);
            let (shape, aut) = match source {
                Source::Discovered(set) => {
                    let prepared = set.get(diagram).expect("position below the set length");
                    Self::prepared(prepared, &mut internal)
                }
                Source::Routed(set) => {
                    let routed = set.get(diagram).expect("position below the set length");
                    Self::routed(routed, &mut internal)
                }
                Source::Built(_) | Source::Amplitude(_) => {
                    let built = source
                        .built(diagram)
                        .expect("position below the set length");
                    if grouping == Grouping::Shape {
                        Self::constructed_into(built, &mut internal, &mut scratch)
                    } else {
                        Self::constructed_summary(built, &mut internal)
                    }
                }
            };
            *loops.entry(shape.loops).or_default() += 1;
            let next = groups.len();
            let (number, slot) = match grouping {
                Grouping::Skeleton => {
                    let skeleton = source
                        .prepared(diagram)
                        .expect("skeleton grouping requires retained discoveries")
                        .skeleton()
                        .storage_id();
                    let number = *numbers
                        .get(&skeleton)
                        .expect("a discovery set lists the skeleton of each of its diagrams");
                    (number, *by_number.entry(number).or_insert(next))
                }
                Grouping::Shape => {
                    let bucket = by_shape.entry(shape).or_default();
                    let slot = shape_row(bucket, &topologies, &mut scratch, next);
                    (slot, slot)
                }
                Grouping::Single => (diagram, next),
            };
            if slot == next {
                topologies.push(match grouping {
                    Grouping::Shape => Some(scratch.to_owned()),
                    Grouping::Skeleton | Grouping::Single => None,
                });
                let aut = match grouping {
                    Grouping::Skeleton => source
                        .prepared(diagram)
                        .and_then(|prepared| prepared.skeleton().automorphisms()),
                    Grouping::Single => Some(aut),
                    Grouping::Shape => None,
                };
                groups.push(Group {
                    number,
                    shape,
                    aut,
                    members: Vec::new(),
                });
            }
            groups[slot].members.push(diagram);
            diagrams.push(DiagramEntry {
                group: slot,
                shape,
                aut,
                particles,
            });
        }
        let class_sizes = match source {
            Source::Built(set) => {
                let mut sizes = vec![0; source.len()];
                for class in set.groups() {
                    if let Some(size) = sizes.get_mut(class.master) {
                        *size = class.members.len();
                    }
                }
                sizes
            }
            Source::Discovered(_) | Source::Routed(_) | Source::Amplitude(_) => Vec::new(),
        };
        let mut index = Self {
            grouping,
            diagrams,
            numbered: groups
                .iter()
                .enumerate()
                .map(|(slot, group)| (group.number, slot))
                .collect(),
            groups,
            flavours,
            loops,
            orders: Default::default(),
            name_index: OnceLock::new(),
            class_sizes,
        };
        index.orders = Sort::ALL.map(|sort| index.order_by(sort));
        index
    }

    fn name_index(&self, source: &Source) -> &NameIndex {
        self.name_index.get_or_init(|| NameIndex::build(source))
    }

    /// Every group in the unfiltered `sort` order; ties keep their row numbers.
    fn order_by(&self, sort: Sort) -> Vec<usize> {
        let mut order: Vec<usize> = (0..self.groups.len()).collect();
        let number = |group: &usize| self.groups[*group].number;
        match sort {
            Sort::Index => order.sort_by_key(number),
            Sort::Dressings => order.sort_by_key(|group| {
                (
                    std::cmp::Reverse(self.groups[*group].members.len()),
                    number(group),
                )
            }),
            Sort::Automorphisms => order.sort_by_key(|group| {
                (
                    std::cmp::Reverse(self.order(&self.groups[*group])),
                    number(group),
                )
            }),
        }
        order
    }

    fn prepared(diagram: &PreparedDiagram, internal: &mut impl FnMut(ParticleId)) -> (Shape, u128) {
        let mut externals = 0;
        for edge in diagram.edges() {
            match (edge.source, edge.sink) {
                (PreparedEndpoint::Vertex(_), PreparedEndpoint::Vertex(_)) => {
                    internal(edge.particle);
                }
                _ => externals += 1,
            }
        }
        let shape = Shape {
            loops: diagram.loops(),
            vertices: diagram.rules().len(),
            edges: diagram.edges().len(),
            externals,
            connectivity: 0,
        };
        (shape, diagram.aut())
    }

    fn routed(
        diagram: &SignedRoutedDiagram,
        internal: &mut impl FnMut(ParticleId),
    ) -> (Shape, u128) {
        let (mut edges, mut externals) = (0, 0);
        for (_, _, edge) in diagram.edges() {
            edges += 1;
            if edge.external.is_some() {
                externals += 1;
            } else {
                internal(edge.particle);
            }
        }
        let shape = Shape {
            loops: diagram.loop_momentum_basis().loop_edges.len(),
            vertices: diagram.vertices().count(),
            edges,
            externals,
            connectivity: 0,
        };
        (shape, diagram.automorphism_order())
    }

    fn constructed_summary(
        diagram: &FeynmanDiagram,
        internal: &mut impl FnMut(ParticleId),
    ) -> (Shape, u128) {
        let mut edges = 0;
        let mut externals = 0;
        for (_, _, edge) in diagram.edges() {
            edges += 1;
            if edge.external.is_some() {
                externals += 1;
            } else {
                internal(edge.particle);
            }
        }
        let shape = Shape {
            loops: diagram.loop_count(),
            vertices: diagram.vertices().count(),
            edges,
            externals,
            connectivity: 0,
        };
        (shape, diagram.symmetry_factor())
    }

    fn constructed_into(
        diagram: &FeynmanDiagram,
        internal: &mut impl FnMut(ParticleId),
        scratch: &mut TopologyScratch,
    ) -> (Shape, u128) {
        scratch.clear_vertex_map();
        let mut vertex_count = 0usize;
        for (id, _) in diagram.vertices() {
            scratch.map_vertex(id.0, vertex_count);
            vertex_count += 1;
        }
        scratch.links.clear();
        let mut externals = 0;
        for (_, ends, edge) in diagram.edges() {
            scratch.links.push(Link {
                ends: [ends.source, ends.target]
                    .map(|end| end.map(|vertex| scratch.vertex_dense(vertex.0))),
                external: edge.external.as_ref().map(|leg| leg.index),
            });
            if edge.external.is_some() {
                externals += 1;
            } else {
                internal(edge.particle);
            }
        }
        let fingerprint = scratch.compute_from_links(vertex_count);
        let shape = Shape {
            loops: diagram.loop_count(),
            vertices: vertex_count,
            edges: scratch.links.len(),
            externals,
            connectivity: fingerprint,
        };
        (shape, diagram.symmetry_factor())
    }

    fn group_numbered(&self, number: usize) -> Option<usize> {
        self.numbered.get(&number).copied()
    }

    fn has_flavour(&self, diagram: usize, flavour: usize) -> bool {
        let mask = self.diagrams[diagram].particles;
        self.flavours.contains(diagram, mask, flavour)
    }

    /// The matching members of every non-empty group, in the requested order.
    fn hits(&self, source: &Source, filters: &[Filter], sort: Sort) -> Vec<Hit> {
        let order = &self.orders[sort.position()];
        if filters.is_empty() {
            return order
                .iter()
                .map(|&group| Hit {
                    group,
                    count: self.groups[group].members.len(),
                })
                .collect();
        }
        let mut hits: Vec<Hit> = order
            .iter()
            .map(|&group| Hit {
                group,
                count: self.groups[group]
                    .members
                    .iter()
                    .filter(|&&diagram| self.matches(source, diagram, filters))
                    .count(),
            })
            .filter(|hit| hit.count > 0)
            .collect();
        // Only the dressing order depends on the filter; the others are already exact.
        if sort == Sort::Dressings {
            hits.sort_by_key(|hit| (std::cmp::Reverse(hit.count), self.groups[hit.group].number));
        }
        hits
    }

    /// The automorphism order a row sorts by. Skeleton orders beyond `u128` come first.
    fn order(&self, group: &Group) -> u128 {
        match (self.grouping, group.aut) {
            (_, Some(aut)) => aut,
            (Grouping::Skeleton, None) => u128::MAX,
            (Grouping::Shape | Grouping::Single, None) => group
                .members
                .iter()
                .map(|&diagram| self.diagrams[diagram].aut)
                .max()
                .unwrap_or(0),
        }
    }

    fn matches(&self, source: &Source, diagram: usize, filters: &[Filter]) -> bool {
        let entry = &self.diagrams[diagram];
        filters.iter().all(|filter| match filter {
            Filter::Flavour(flavour) => {
                flavour.is_some_and(|flavour| self.has_flavour(diagram, flavour))
            }
            Filter::Name(prefix) => source
                .name(diagram)
                .is_some_and(|name| starts_with_ignore_case(name, prefix)),
            Filter::Automorphisms(comparison, order) => comparison.holds(entry.aut, *order),
            Filter::Loops(comparison, order) => comparison.holds(entry.shape.loops as u128, *order),
            Filter::Nothing => false,
        })
    }
}

/// The row of a diagram in `scratch` among the rows in its shape `bucket`: that of an
/// isomorphic representative, or the new row `next`. The fingerprint only buckets.
fn shape_row(
    bucket: &mut Vec<usize>,
    representatives: &[Option<Topology>],
    scratch: &mut TopologyScratch,
    next: usize,
) -> usize {
    let found = bucket.iter().copied().find(|&row| {
        representatives[row]
            .as_ref()
            .is_some_and(|known| scratch.isomorphic_to(known))
    });
    found.unwrap_or_else(|| {
        bucket.push(next);
        next
    })
}

/// Deterministic 64-bit mixer for colour-refinement fingerprints. Equal fingerprints only
/// bucket candidates for exact isomorphism verification.
#[inline]
fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline]
fn hash_step(state: u64, value: u64) -> u64 {
    mix64(state ^ mix64(value.wrapping_add(0x9e37_79b9_7f4a_7c15)))
}

/// One edge as the connectivity fingerprint sees it.
struct Link {
    ends: [Option<usize>; 2],
    external: Option<usize>,
}

/// Iterations of neighbourhood refinement; they reach across any practical diagram.
const REFINEMENTS: usize = 4;
/// Search steps of one exact comparison. Diagrams it cannot settle count as different,
/// which costs a row but never merges different topologies.
const ISOMORPHISM_STEPS: usize = 100_000;

/// Reusable scratch buffers so shape-indexing large diagram sets avoids millions of
/// transient heap allocations and only allocates an owned [`Topology`] per unique shape.
#[derive(Default)]
struct TopologyScratch {
    dense_map: Vec<usize>,
    touched_ids: Vec<usize>,
    links: Vec<Link>,
    vertices: usize,
    fingerprint: u64,
    colours: Vec<u64>,
    next_colours: Vec<u64>,
    neighbours: Vec<Vec<(u64, Option<usize>)>>,
    legs: Vec<Vec<usize>>,
    adjacency: Vec<usize>,
    sorted: Vec<u64>,
    candidates: Vec<Vec<usize>>,
    order: Vec<usize>,
    images: Vec<Option<usize>>,
    used: Vec<bool>,
}

impl TopologyScratch {
    fn clear_vertex_map(&mut self) {
        for &id in &self.touched_ids {
            self.dense_map[id] = usize::MAX;
        }
        self.touched_ids.clear();
    }

    fn map_vertex(&mut self, raw_id: usize, dense_index: usize) {
        if raw_id >= self.dense_map.len() {
            self.dense_map.resize(raw_id + 1, usize::MAX);
        }
        self.dense_map[raw_id] = dense_index;
        self.touched_ids.push(raw_id);
    }

    #[inline]
    fn vertex_dense(&self, raw_id: usize) -> usize {
        self.dense_map[raw_id]
    }

    fn compute_from_links(&mut self, vertices: usize) -> u64 {
        let links = std::mem::take(&mut self.links);
        let fp = self.compute(vertices, &links);
        self.links = links;
        fp
    }

    fn compute(&mut self, vertices: usize, links: &[Link]) -> u64 {
        self.vertices = vertices;
        self.colours.clear();
        self.colours.resize(vertices, 0);
        if self.neighbours.len() < vertices {
            self.neighbours.resize_with(vertices, Vec::new);
        }
        for _ in 0..=REFINEMENTS {
            for list in &mut self.neighbours[..vertices] {
                list.clear();
            }
            for link in links {
                let [source, sink] = link.ends;
                for (here, there) in [(source, sink), (sink, source)] {
                    if let Some(here) = here {
                        // An open leg has no far vertex; its external index tells it apart.
                        let colour = there.map_or(u64::MAX, |there| self.colours[there]);
                        self.neighbours[here].push((colour, link.external));
                    }
                }
            }
            self.next_colours.clear();
            for vertex in 0..vertices {
                let list = &mut self.neighbours[vertex];
                list.sort_unstable();
                let mut h = hash_step(self.colours[vertex], list.len() as u64);
                for &(c, ext) in list.iter() {
                    h = hash_step(h, c);
                    h = hash_step(h, ext.map_or(u64::MAX, |e| e as u64));
                }
                self.next_colours.push(h);
            }
            std::mem::swap(&mut self.colours, &mut self.next_colours);
        }
        if self.legs.len() < vertices {
            self.legs.resize_with(vertices, Vec::new);
        }
        for list in &mut self.legs[..vertices] {
            list.clear();
        }
        self.adjacency.clear();
        self.adjacency.resize(vertices * vertices, 0);
        for link in links {
            match link.ends {
                [Some(source), Some(sink)] => {
                    self.adjacency[source * vertices + sink] += 1;
                    if source != sink {
                        self.adjacency[sink * vertices + source] += 1;
                    }
                }
                [Some(vertex), None] | [None, Some(vertex)] => {
                    self.legs[vertex].push(link.external.unwrap_or(usize::MAX));
                }
                [None, None] => {}
            }
        }
        for list in &mut self.legs[..vertices] {
            list.sort_unstable();
        }
        self.sorted.clear();
        self.sorted.extend_from_slice(&self.colours);
        self.sorted.sort_unstable();
        let mut fp = mix64(self.sorted.len() as u64);
        for &c in &self.sorted {
            fp = hash_step(fp, c);
        }
        self.fingerprint = fp;
        fp
    }

    fn to_owned(&self) -> Topology {
        Topology {
            fingerprint: self.fingerprint,
            colours: self.colours.clone(),
            legs: self.legs[..self.vertices].to_vec(),
            adjacency: self.adjacency.clone(),
        }
    }

    fn isomorphic_to(&mut self, other: &Topology) -> bool {
        let count = self.vertices;
        if count != other.vertices() || self.fingerprint != other.fingerprint {
            return false;
        }
        if self.candidates.len() < count {
            self.candidates.resize_with(count, Vec::new);
        }
        for own in 0..count {
            let list = &mut self.candidates[own];
            list.clear();
            for vertex in 0..count {
                if self.colours[own] == other.colours[vertex]
                    && self.legs[own] == other.legs[vertex]
                    && self.adjacency[own * count + own] == other.edges(vertex, vertex)
                {
                    list.push(vertex);
                }
            }
            if list.is_empty() {
                return false;
            }
        }
        self.order.clear();
        self.order.extend(0..count);
        self.order.sort_by_key(|&own| self.candidates[own].len());
        self.images.clear();
        self.images.resize(count, None);
        self.used.clear();
        self.used.resize(count, false);
        let mut steps = ISOMORPHISM_STEPS;
        extend_isomorphism(
            count,
            &self.adjacency,
            other,
            &self.order,
            &self.candidates[..count],
            &mut self.images,
            &mut self.used,
            &mut steps,
        )
    }
}

/// Untyped incidence of a constructed diagram, with its labelled external legs.
struct Topology {
    /// A relabelling-invariant hash of the incidence; isomorphic diagrams always agree.
    ///
    /// Colour refinement cannot tell every pair of graphs apart, so equal fingerprints
    /// only bucket candidates for [`Self::isomorphic`].
    fingerprint: u64,
    /// The refined colour of each vertex, equally invariant.
    colours: Vec<u64>,
    /// Sorted external labels at each vertex.
    legs: Vec<Vec<usize>>,
    /// Internal edges between each pair of vertices, row-major; loops on the diagonal.
    adjacency: Vec<usize>,
}

impl Topology {
    #[cfg(test)]
    fn new(vertices: usize, links: &[Link]) -> Self {
        let mut scratch = TopologyScratch::default();
        scratch.compute(vertices, links);
        scratch.to_owned()
    }

    fn vertices(&self) -> usize {
        self.colours.len()
    }

    fn edges(&self, from: usize, to: usize) -> usize {
        self.adjacency[from * self.vertices() + to]
    }

    /// Whether `vertex` may be the image of `own`, judged by the two alone.
    #[cfg(test)]
    fn compatible(&self, own: usize, other: &Self, vertex: usize) -> bool {
        self.colours[own] == other.colours[vertex]
            && self.legs[own] == other.legs[vertex]
            && self.edges(own, own) == other.edges(vertex, vertex)
    }

    /// Whether a relabelling of vertices maps `self` onto `other`, legs included.
    #[cfg(test)]
    fn isomorphic(&self, other: &Self) -> bool {
        let count = self.vertices();
        if count != other.vertices() || self.fingerprint != other.fingerprint {
            return false;
        }
        let candidates: Vec<Vec<usize>> = (0..count)
            .map(|own| {
                (0..count)
                    .filter(|&vertex| self.compatible(own, other, vertex))
                    .collect()
            })
            .collect();
        // Legs and colours usually leave one candidate; the rest are searched last.
        let mut order: Vec<usize> = (0..count).collect();
        order.sort_by_key(|&own| candidates[own].len());
        let mut images = vec![None; count];
        let mut used = vec![false; count];
        let mut steps = ISOMORPHISM_STEPS;
        extend_isomorphism(
            count,
            &self.adjacency,
            other,
            &order,
            &candidates,
            &mut images,
            &mut used,
            &mut steps,
        )
    }
}

#[allow(clippy::too_many_arguments)]
fn extend_isomorphism(
    count: usize,
    own_adjacency: &[usize],
    other: &Topology,
    order: &[usize],
    candidates: &[Vec<usize>],
    images: &mut [Option<usize>],
    used: &mut [bool],
    steps: &mut usize,
) -> bool {
    let Some((&vertex, rest)) = order.split_first() else {
        return true;
    };
    for &image in &candidates[vertex] {
        if used[image] {
            continue;
        }
        if *steps == 0 {
            return false;
        }
        *steps -= 1;
        let consistent = images.iter().enumerate().all(|(mapped, target)| {
            target.is_none_or(|target| {
                own_adjacency[vertex * count + mapped] == other.edges(image, target)
            })
        });
        if !consistent {
            continue;
        }
        images[vertex] = Some(image);
        used[image] = true;
        if extend_isomorphism(
            count,
            own_adjacency,
            other,
            rest,
            candidates,
            images,
            used,
            steps,
        ) {
            return true;
        }
        images[vertex] = None;
        used[image] = false;
    }
    false
}

struct Hit {
    group: usize,
    count: usize,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Sort {
    #[default]
    Dressings,
    Index,
    Automorphisms,
}

impl Sort {
    const ALL: [Self; 3] = [Self::Dressings, Self::Index, Self::Automorphisms];

    /// The place of this order in [`Self::ALL`].
    fn position(self) -> usize {
        match self {
            Self::Dressings => 0,
            Self::Index => 1,
            Self::Automorphisms => 2,
        }
    }

    fn parse(name: &str) -> PyResult<Self> {
        match name {
            "dressings" => Ok(Self::Dressings),
            "index" => Ok(Self::Index),
            "aut" => Ok(Self::Automorphisms),
            _ => Err(PyValueError::new_err(format!(
                "unknown sort order {name:?}"
            ))),
        }
    }

    fn name(self) -> &'static str {
        match self {
            Self::Dressings => "dressings",
            Self::Index => "index",
            Self::Automorphisms => "aut",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Comparison {
    Less,
    AtMost,
    Equal,
    AtLeast,
    Greater,
}

impl Comparison {
    /// Split `>=4` and its relatives into the relation and its right-hand side.
    fn parse(text: &str) -> Option<(Self, u128)> {
        for (symbol, comparison) in [
            (">=", Self::AtLeast),
            ("<=", Self::AtMost),
            ("==", Self::Equal),
            (">", Self::Greater),
            ("<", Self::Less),
            ("=", Self::Equal),
        ] {
            if let Some(value) = text.strip_prefix(symbol) {
                return Some((comparison, value.parse().ok()?));
            }
        }
        None
    }

    fn holds(self, value: u128, bound: u128) -> bool {
        match self {
            Self::Less => value < bound,
            Self::AtMost => value <= bound,
            Self::Equal => value == bound,
            Self::AtLeast => value >= bound,
            Self::Greater => value > bound,
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
enum Filter {
    /// An internal particle; `None` for one that no diagram contains.
    Flavour(Option<usize>),
    /// Case-insensitive prefix of the canonical name.
    Name(String),
    Automorphisms(Comparison, u128),
    Loops(Comparison, u128),
    /// An unrecognized term matches nothing, rather than being ignored.
    Nothing,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Jump {
    Diagram(usize),
    Group(usize),
}

/// Whitespace-separated search terms: every filter applies, and one target is revealed.
#[derive(Debug, Default, PartialEq, Eq)]
struct Query {
    filters: Vec<Filter>,
    jump: Option<Jump>,
    notice: Option<String>,
}

impl Query {
    fn parse(text: &str, index: &Index, source: &Source, model: &Model) -> Self {
        let mut query = Self::default();
        for term in text.split_whitespace() {
            query.term(term, index, source, model);
        }
        query
    }

    fn term(&mut self, term: &str, index: &Index, source: &Source, model: &Model) {
        let lower = term.to_lowercase();
        for (key, filter) in [
            (
                "aut",
                Filter::Automorphisms as fn(Comparison, u128) -> Filter,
            ),
            ("loops", Filter::Loops),
        ] {
            if let Some((comparison, order)) = lower.strip_prefix(key).and_then(Comparison::parse) {
                self.filters.push(filter(comparison, order));
                return;
            }
        }
        // `#` always addresses a position: a diagram, or a row as `#S3` and `#G3`.
        if let Some(bare) = term.strip_prefix('#') {
            if let Ok(diagram) = bare.parse::<usize>() {
                if diagram < index.diagrams.len() {
                    self.jump = Some(Jump::Diagram(diagram));
                } else {
                    self.fail(format!(
                        "#{diagram} is out of range: the last diagram is #{}",
                        index.diagrams.len().saturating_sub(1)
                    ));
                }
            } else if let Some(number) = row_number(bare) {
                match index.group_numbered(number) {
                    Some(group) => self.jump = Some(Jump::Group(group)),
                    None => self.fail(format!("No retained topology {bare}")),
                }
            } else {
                self.fail(format!("No diagram or topology {term}"));
            }
            return;
        }
        // An exact particle name wins over names that merely start like it.
        if let Ok(particle) = model.particle_id(term) {
            let flavour = index.flavours.find(particle);
            if flavour.is_none() {
                self.notice = Some(format!("No internal {term} line"));
            }
            self.filters.push(Filter::Flavour(flavour));
            return;
        }
        let name_index = index.name_index(source);
        // A diagram called `S3` is found by its name before row S3.
        if let Some(&diagram) = name_index.names.get(term) {
            self.jump = Some(Jump::Diagram(diagram));
            return;
        }
        if let Some(number) = row_number(term)
            && let Some(group) = index.group_numbered(number)
        {
            self.jump = Some(Jump::Group(group));
            return;
        }
        let prefix = lowercase(term);
        if name_index.has_prefix(&prefix) {
            self.filters.push(Filter::Name(prefix));
            return;
        }
        match row_number(term) {
            Some(_) => self.fail(format!("No retained topology {term}")),
            None => self.fail(format!("No particle, name or index matches “{term}”")),
        }
    }

    fn fail(&mut self, notice: String) {
        self.notice = Some(notice);
        self.filters.push(Filter::Nothing);
    }
}

/// The number of a row label such as `S3` or `g12`.
fn row_number(label: &str) -> Option<usize> {
    label.strip_prefix(['S', 's', 'G', 'g'])?.parse().ok()
}

/// Character-wise lowercase, as [`starts_with_ignore_case`] compares.
fn lowercase(text: &str) -> String {
    text.chars().flat_map(char::to_lowercase).collect()
}

fn starts_with_ignore_case(name: &str, lowercase_prefix: &str) -> bool {
    let mut characters = name.chars().flat_map(char::to_lowercase);
    lowercase_prefix
        .chars()
        .all(|expected| characters.next() == Some(expected))
}

/// The drawing on stage: the bare skeleton, or one diagram.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Pick {
    Wireframe,
    Diagram(usize),
}

/// The user action a request answers; it decides which parts of the view move.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Event {
    /// Initial display.
    #[default]
    Open,
    /// The search text changed: follow its target and return to the first page.
    Search,
    Sort,
    Page,
    Group,
    Diagram,
    Flavour,
    Chips,
    Momenta,
}

impl Event {
    fn parse(name: &str) -> PyResult<Self> {
        match name {
            "open" => Ok(Self::Open),
            "search" => Ok(Self::Search),
            "sort" => Ok(Self::Sort),
            "page" => Ok(Self::Page),
            "group" => Ok(Self::Group),
            "diagram" => Ok(Self::Diagram),
            "flavour" => Ok(Self::Flavour),
            "chips" => Ok(Self::Chips),
            "momenta" => Ok(Self::Momenta),
            _ => Err(PyValueError::new_err(format!("unknown event {name:?}"))),
        }
    }
}

/// The complete browser state. The server keeps none, so several views can share it.
#[derive(Clone, Debug, Default)]
struct Request {
    event: Event,
    query: String,
    sort: Sort,
    page: usize,
    group: Option<usize>,
    pick: Option<Pick>,
    flavour: Option<usize>,
    chips: usize,
    momenta: Option<bool>,
    /// Key of the drawing already mounted, which need not be sent again.
    stage: Option<String>,
    /// Groups whose thumbnails the browser holds.
    thumbnails: BTreeSet<usize>,
}

impl Request {
    fn parse(message: &Value) -> PyResult<Self> {
        let number = |key: &str| {
            message
                .get(key)
                .and_then(Value::as_u64)
                .and_then(|value| usize::try_from(value).ok())
        };
        let text = |key: &str| message.get(key).and_then(Value::as_str);
        Ok(Self {
            event: Event::parse(text("event").unwrap_or("open"))?,
            query: text("query").unwrap_or_default().to_owned(),
            sort: text("sort")
                .map(Sort::parse)
                .transpose()?
                .unwrap_or_default(),
            page: number("page").unwrap_or(0),
            group: number("group"),
            pick: match text("diagram") {
                Some("wireframe") => Some(Pick::Wireframe),
                Some(other) => {
                    return Err(PyValueError::new_err(format!("unknown diagram {other:?}")));
                }
                None => number("diagram").map(Pick::Diagram),
            },
            flavour: number("flavour"),
            chips: number("chips").unwrap_or(0),
            momenta: message.get("momenta").and_then(Value::as_bool),
            stage: text("stage").map(str::to_owned),
            thumbnails: message
                .get("thumbnails")
                .and_then(Value::as_array)
                .into_iter()
                .flatten()
                .filter_map(Value::as_u64)
                .filter_map(|group| usize::try_from(group).ok())
                .collect(),
        })
    }
}

/// A bounded map that forgets its least recently used entry.
struct Recent<K> {
    capacity: usize,
    clock: u64,
    entries: HashMap<K, (u64, Arc<str>)>,
}

impl<K: Copy + Eq + Hash> Recent<K> {
    fn new(capacity: usize) -> Self {
        Self {
            capacity,
            clock: 0,
            entries: HashMap::new(),
        }
    }

    fn get(&mut self, key: K) -> Option<Arc<str>> {
        self.clock += 1;
        let (used, value) = self.entries.get_mut(&key)?;
        *used = self.clock;
        Some(Arc::clone(value))
    }

    fn insert(&mut self, key: K, value: Arc<str>) {
        self.clock += 1;
        self.entries.insert(key, (self.clock, value));
        if self.entries.len() > self.capacity {
            let oldest = self
                .entries
                .iter()
                .min_by_key(|(_, (used, _))| *used)
                .map(|(key, _)| *key);
            if let Some(oldest) = oldest {
                self.entries.remove(&oldest);
            }
        }
    }
}

/// A drawing as cached and as the browser names it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct StageKey {
    group: usize,
    pick: Pick,
    momenta: bool,
}

impl StageKey {
    fn name(self) -> String {
        match self.pick {
            Pick::Wireframe => format!("w{}", self.group),
            Pick::Diagram(diagram) => format!("d{diagram}{}", if self.momenta { "p" } else { "" }),
        }
    }
}

/// The rows matching one search, kept while the browser pages through them.
struct Filtered {
    text: String,
    sort: Sort,
    query: Query,
    hits: Vec<Hit>,
    /// Position of each matching group in `hits`, for O(1) selection lookup.
    positions: HashMap<usize, usize>,
    /// Largest hit count (at least 1) and total matching diagrams across `hits`.
    most: usize,
    matched: usize,
    /// The matches of each group opened since, by group.
    groups: Mutex<HashMap<usize, Arc<Members>>>,
}

/// The members of one group that match a search, with their most frequent flavours.
struct Members {
    /// Ascending diagram positions.
    matching: Vec<usize>,
    flavours: Vec<(usize, usize)>,
}

/// Groups whose matches one search retains before it starts over.
const MEMBER_CAPACITY: usize = 64;

/// One indexed stage collection with its bounded drawing caches.
pub(crate) struct Collection {
    source: Source,
    model: Arc<Model>,
    index: Index,
    thumbnails: Mutex<Recent<usize>>,
    stages: Mutex<Recent<StageKey>>,
    /// The latest search, which every later page of it reuses.
    filtered: Mutex<Option<Arc<Filtered>>>,
    /// The bundled font rules, once a drawing with labels has been rendered.
    font: OnceLock<String>,
}

impl Collection {
    pub(crate) fn new(source: Source, model: Arc<Model>) -> Self {
        let index = Index::new(&source, &model);
        Self {
            source,
            model,
            index,
            thumbnails: Mutex::new(Recent::new(THUMBNAIL_CAPACITY)),
            stages: Mutex::new(Recent::new(STAGE_CAPACITY)),
            filtered: Mutex::new(None),
            font: OnceLock::new(),
        }
    }

    /// The search `text` in `sort` order: the latest one again, or a new one.
    fn filtered(&self, text: &str, sort: Sort) -> PyResult<Arc<Filtered>> {
        let latest = || {
            self.filtered
                .lock()
                .map_err(|_| PyRuntimeError::new_err("search cache is poisoned"))
        };
        if let Some(known) = latest()?
            .as_ref()
            .filter(|known| known.text == text && known.sort == sort)
        {
            return Ok(Arc::clone(known));
        }
        let query = Query::parse(text, &self.index, &self.source, &self.model);
        let hits = self.index.hits(&self.source, &query.filters, sort);
        let mut positions = HashMap::with_capacity(hits.len());
        let mut most = 1usize;
        let mut matched = 0usize;
        for (pos, hit) in hits.iter().enumerate() {
            positions.insert(hit.group, pos);
            most = most.max(hit.count);
            matched += hit.count;
        }
        let filtered = Arc::new(Filtered {
            text: text.to_owned(),
            sort,
            query,
            hits,
            positions,
            most,
            matched,
            groups: Mutex::new(HashMap::new()),
        });
        *latest()? = Some(Arc::clone(&filtered));
        Ok(filtered)
    }

    /// The members of `group` that match `filtered`, computed once per search.
    fn members(&self, filtered: &Filtered, group: usize) -> PyResult<Arc<Members>> {
        let groups = || {
            filtered
                .groups
                .lock()
                .map_err(|_| PyRuntimeError::new_err("search cache is poisoned"))
        };
        if let Some(known) = groups()?.get(&group) {
            return Ok(Arc::clone(known));
        }
        let matching: Vec<usize> = self.index.groups[group]
            .members
            .iter()
            .copied()
            .filter(|&diagram| {
                self.index
                    .matches(&self.source, diagram, &filtered.query.filters)
            })
            .collect();
        let members = Arc::new(Members {
            flavours: self.group_flavours(&matching),
            matching,
        });
        let mut groups = groups()?;
        if groups.len() >= MEMBER_CAPACITY {
            groups.clear();
        }
        groups.insert(group, Arc::clone(&members));
        Ok(members)
    }

    /// Answer one request with the visible part of the collection.
    fn respond(&self, py: Python<'_>, request: &Request) -> PyResult<Value> {
        let filtered = self.filtered(&request.query, request.sort)?;
        let (query, hits) = (&filtered.query, filtered.hits.as_slice());
        let jump = query.jump.filter(|_| request.event == Event::Search);
        let searched = request.event == Event::Search && !request.query.trim().is_empty();
        let (wanted, pick) = match jump {
            Some(Jump::Diagram(diagram)) => (
                Some(self.index.diagrams[diagram].group),
                Some(Pick::Diagram(diagram)),
            ),
            Some(Jump::Group(group)) => (Some(group), None),
            None if searched => (None, None),
            None if request.event == Event::Diagram => {
                let group = match request.pick {
                    Some(Pick::Diagram(diagram)) if diagram < self.index.diagrams.len() => {
                        Some(self.index.diagrams[diagram].group)
                    }
                    _ => request.group,
                };
                (group, request.pick)
            }
            None => (request.group, request.pick),
        };
        let notice = self
            .mismatch(jump, query, hits)
            .or_else(|| query.notice.clone());
        let position = wanted
            .and_then(|group| filtered.positions.get(&group).copied())
            .or((!hits.is_empty()).then_some(0));
        let last_page = hits.len().saturating_sub(1) / ROWS_PER_PAGE;
        let page = match (request.event, position) {
            (Event::Open | Event::Search | Event::Group | Event::Diagram, Some(position)) => {
                position / ROWS_PER_PAGE
            }
            (Event::Sort, _) => 0,
            _ => request.page.min(last_page),
        };
        let shown = hits.iter().skip(page * ROWS_PER_PAGE).take(ROWS_PER_PAGE);
        let most = filtered.most;
        let selected = position.map(|position| hits[position].group);
        let rows: Vec<Value> = shown
            .map(|hit| {
                let thumbnail = (!request.thumbnails.contains(&hit.group))
                    .then(|| self.thumbnail(hit.group))
                    .flatten();
                json!({
                    "group": hit.group,
                    "label": self.group_label(hit.group),
                    "meta": self.group_meta(hit.group),
                    "compact_meta": self.group_compact_meta(hit.group),
                    "count": thousands(hit.count),
                    "fraction": hit.count as f64 / most as f64,
                    "active": selected == Some(hit.group),
                    "thumbnail": thumbnail.as_deref(),
                })
            })
            .collect();
        let prev_group = position
            .and_then(|pos| pos.checked_sub(1))
            .map(|pos| hits[pos].group);
        let next_group = position
            .and_then(|pos| hits.get(pos + 1))
            .map(|hit| hit.group);
        let active_group = position.map(|pos| {
            let hit = &hits[pos];
            json!({
                "group": hit.group,
                "label": self.group_label(hit.group),
                "meta": self.group_meta(hit.group),
                "count": thousands(hit.count),
                "count_label": (self.index.grouping != Grouping::Single)
                    .then(|| counted(hit.count, ["dressing", "dressings"])),
            })
        });
        let matched = filtered.matched;
        let (selection, drawer) = match selected {
            Some(group) => self.detail(py, request, &filtered, group, pick)?,
            None => (Value::Null, Value::Null),
        };
        Ok(json!({
            "kind": self.source.kind(),
            "title": self.source.title(),
            "stage": self.source.stage(),
            "counts": self.counts(),
            "completed": self.source.completed(),
            "query": {
                "notice": notice,
                "matched": (!query.filters.is_empty()).then(|| counted(matched, ["match", "matches"])),
            },
            "sort": request.sort.name(),
            "list": {
                "noun": self.index.grouping.nouns()[1],
                "rows": rows,
                "total": hits.len(),
                "position": position,
                "prev_group": prev_group,
                "next_group": next_group,
                "active_group": active_group,
                "page": page,
                "pages": last_page + 1,
                "range": range(page, ROWS_PER_PAGE, hits.len()),
            },
            "selection": selection,
            "drawer": drawer,
        }))
    }

    /// Why the target of a search is not what the other search terms show.
    fn mismatch(&self, jump: Option<Jump>, query: &Query, hits: &[Hit]) -> Option<String> {
        match jump? {
            Jump::Diagram(diagram) => (!self.index.matches(&self.source, diagram, &query.filters))
                .then(|| format!("#{diagram} does not match the active filter")),
            Jump::Group(group) => hits.iter().all(|hit| hit.group != group).then(|| {
                format!(
                    "{} does not match the active filter",
                    self.group_label(group)
                )
            }),
        }
    }

    /// The right-hand pane: one drawing, its facts, and its sibling dressings.
    fn detail(
        &self,
        py: Python<'_>,
        request: &Request,
        filtered: &Filtered,
        group: usize,
        pick: Option<Pick>,
    ) -> PyResult<(Value, Value)> {
        let members = self.members(filtered, group)?;
        let (matching, flavours) = (&members.matching, &members.flavours);
        let has_wireframe = self.index.grouping == Grouping::Skeleton;
        let kept_flavour = !matches!(request.event, Event::Search | Event::Group | Event::Open);
        let flavour = request
            .flavour
            .filter(|_| kept_flavour)
            .filter(|flavour| flavours.iter().any(|(candidate, _)| candidate == flavour));
        let dressings: Cow<'_, [usize]> = match flavour {
            None => Cow::Borrowed(matching),
            Some(flavour) => matching
                .iter()
                .copied()
                .filter(|&diagram| self.index.has_flavour(diagram, flavour))
                .collect(),
        };
        // A selection survives filtering and paging as long as it belongs to the group.
        let pick = pick
            .filter(|_| request.event != Event::Group)
            .filter(|pick| match pick {
                Pick::Wireframe => has_wireframe,
                Pick::Diagram(diagram) => matching.binary_search(diagram).is_ok(),
            })
            .unwrap_or(match self.source {
                Source::Discovered(_) => Pick::Wireframe,
                _ => Pick::Diagram(matching[0]),
            });
        let last_page = dressings.len().saturating_sub(1) / CHIPS_PER_PAGE;
        let revealed = match pick {
            Pick::Diagram(diagram) => dressings.binary_search(&diagram).ok(),
            Pick::Wireframe => None,
        };
        let page = match request.event {
            Event::Open | Event::Search | Event::Diagram => {
                revealed.map_or(0, |position| position / CHIPS_PER_PAGE)
            }
            Event::Group | Event::Flavour => 0,
            Event::Sort | Event::Page | Event::Chips | Event::Momenta => {
                request.chips.min(last_page)
            }
        };
        let chips: Vec<Value> = dressings
            .iter()
            .skip(page * CHIPS_PER_PAGE)
            .take(CHIPS_PER_PAGE)
            .map(|&diagram| {
                json!({
                    "diagram": diagram,
                    "label": self.diagram_label(diagram),
                    "detail": self.chip_detail(diagram),
                    "active": pick == Pick::Diagram(diagram),
                })
            })
            .collect();
        let all = json!({
            "flavour": null,
            "label": "All",
            "count": thousands(matching.len()),
            "active": flavour.is_none(),
        });
        let filters: Vec<Value> = std::iter::once(all)
            .chain(flavours.iter().map(|&(candidate, count)| {
                json!({
                    "flavour": candidate,
                    "label": self.flavour_name(candidate),
                    "count": thousands(count),
                    "active": flavour == Some(candidate),
                })
            }))
            .collect();
        let drawer = json!({
            "wireframe": has_wireframe.then_some(pick == Pick::Wireframe),
            "filters": filters,
            "chips": chips,
            "page": page,
            "pages": last_page + 1,
            "range": range(page, CHIPS_PER_PAGE, dressings.len()),
        });
        let selection = self.selection(py, request, group, pick)?;
        Ok((selection, drawer))
    }

    fn selection(
        &self,
        py: Python<'_>,
        request: &Request,
        group: usize,
        pick: Pick,
    ) -> PyResult<Value> {
        let momenta = match pick {
            Pick::Wireframe => None,
            Pick::Diagram(_) => self
                .source
                .momenta()
                .map(|default| request.momenta.unwrap_or(default)),
        };
        let key = StageKey {
            group,
            pick,
            momenta: momenta.unwrap_or(false),
        };
        let name = key.name();
        // A layout that fails leaves the rest of the collection browsable.
        let (svg, failure) = if request.stage.as_deref() == Some(name.as_str()) {
            (None, None)
        } else {
            match self.stage(py, key) {
                Ok(svg) => (Some(svg), None),
                Err(error) => (None, Some(error.value(py).to_string())),
            }
        };
        let (title, weight, selector, badge) = match pick {
            Pick::Wireframe => {
                let label = self.group_label(group);
                let selector = self
                    .source
                    .skeleton_selector(self.index.groups[group].number);
                // Later stages keep no skeleton objects to name.
                let badge = selector.is_none().then(|| {
                    json!({
                        "label": format!("Topology {label}"),
                        "title": "This stage exposes no skeletons: choose a dressing to copy its Python expression",
                    })
                });
                (
                    format!("{label} · untyped wireframe"),
                    None,
                    selector,
                    badge,
                )
            }
            Pick::Diagram(diagram) => (
                self.diagram_label(diagram),
                self.weight_badge(diagram),
                Some(self.source.selector(diagram)),
                None,
            ),
        };
        let diagram = match pick {
            Pick::Wireframe => None,
            Pick::Diagram(diagram) => Some(diagram),
        };
        let has_integrand = diagram.is_some() && matches!(self.source, Source::Built(_));
        let propagator_count = diagram
            .filter(|_| has_integrand)
            .and_then(|index| self.source.built(index))
            .map(internal_propagator_count);
        Ok(json!({
            "group": group,
            "diagram": diagram,
            "title": title,
            "position": diagram.map(|diagram| self.position(diagram)),
            "weight": weight,
            "weight_title": self.source.conjugated().then_some(
                "Overall factor of the unconjugated source diagram; the conjugate term carries its complex conjugate",
            ),
            "pills": self.pills(group, pick),
            "selector": selector,
            "badge": badge,
            "momenta": momenta,
            "key": name,
            "svg": svg.as_deref(),
            "failure": failure,
            "font": self.font.get().is_some(),
            "contribution": diagram.is_some() && matches!(self.source, Source::Amplitude(_)),
            "integrand": has_integrand,
            "propagator_count": propagator_count,
        }))
    }

    fn counts(&self) -> Vec<String> {
        let mut counts = vec![counted(self.source.len(), ["diagram", "diagrams"])];
        if self.index.grouping != Grouping::Single {
            counts.push(counted(
                self.index.groups.len(),
                self.index.grouping.nouns(),
            ));
        }
        let loops: Vec<String> = self.index.loops.keys().map(usize::to_string).collect();
        match loops.as_slice() {
            [] => {}
            [single] => counts.push(format!(
                "{single} loop{}",
                if single == "1" { "" } else { "s" }
            )),
            several => counts.push(format!("{} loops", several.join(", "))),
        }
        counts
    }

    fn group_label(&self, group: usize) -> String {
        match self.index.grouping {
            Grouping::Single => self.diagram_label(self.index.groups[group].members[0]),
            grouping => grouping.label(self.index.groups[group].number),
        }
    }

    fn group_meta(&self, group: usize) -> String {
        let entry = &self.index.groups[group];
        let mut meta = String::new();
        if self.index.loops.len() > 1 {
            write!(meta, "L={} · ", entry.shape.loops)
                .expect("formatting into a String cannot fail");
        }
        write!(meta, "V={} · E={}", entry.shape.vertices, entry.shape.edges)
            .expect("formatting into a String cannot fail");
        match (entry.aut, self.index.grouping) {
            (Some(aut), _) => write!(meta, " · Aut {aut}"),
            (None, Grouping::Skeleton) => write!(meta, " · Aut ≥ 2¹²⁸"),
            (None, _) => Ok(()),
        }
        .expect("formatting into a String cannot fail");
        meta
    }

    fn group_compact_meta(&self, group: usize) -> String {
        let entry = &self.index.groups[group];
        let mut meta = String::new();
        if self.index.loops.len() > 1 {
            write!(meta, "L{}·", entry.shape.loops).expect("formatting into a String cannot fail");
        }
        write!(meta, "V{}·E{}", entry.shape.vertices, entry.shape.edges)
            .expect("formatting into a String cannot fail");
        match (entry.aut, self.index.grouping) {
            (Some(aut), _) => write!(meta, "·A{aut}"),
            (None, Grouping::Skeleton) => write!(meta, "·A≥2¹²⁸"),
            (None, _) => Ok(()),
        }
        .expect("formatting into a String cannot fail");
        meta
    }

    fn diagram_label(&self, diagram: usize) -> String {
        self.source
            .name(diagram)
            .map_or_else(|| format!("#{diagram}"), str::to_owned)
    }

    /// Where a diagram sits: its index, unless the title already says so, and its row.
    fn position(&self, diagram: usize) -> String {
        let index = match self.source.name(diagram) {
            Some(_) => format!("#{diagram} "),
            None => String::new(),
        };
        match self.index.grouping {
            Grouping::Single => index,
            Grouping::Skeleton | Grouping::Shape => format!(
                "{index}in {}",
                self.group_label(self.index.diagrams[diagram].group)
            ),
        }
    }

    fn flavour_name(&self, flavour: usize) -> &str {
        self.model
            .particle_by_id(self.index.flavours.particles[flavour])
            .map_or("?", |particle| particle.name.as_str())
    }

    /// The most frequent flavours among `members`, as `(flavour, diagrams)`.
    fn group_flavours(&self, members: &[usize]) -> Vec<(usize, usize)> {
        let mut counts: Vec<(usize, usize)> = (0..self.index.flavours.particles.len())
            .map(|flavour| {
                let count = members
                    .iter()
                    .filter(|&&diagram| self.index.has_flavour(diagram, flavour))
                    .count();
                (flavour, count)
            })
            .filter(|(_, count)| *count > 0)
            .collect();
        counts.sort_by_key(|&(flavour, count)| (usize::MAX - count, flavour));
        counts.truncate(FLAVOUR_PILLS);
        counts
    }

    /// `4g, 4t`: the internal lines of one diagram, counted on demand.
    fn content(&self, diagram: usize) -> String {
        let mut lines: BTreeMap<usize, usize> = BTreeMap::new();
        let mut line = |particle: ParticleId| {
            *lines
                .entry(self.index.flavours.canonical[particle.index()])
                .or_default() += 1;
        };
        match &self.source {
            Source::Discovered(set) => {
                let prepared = set.get(diagram).expect("validated diagram position");
                Index::prepared(prepared, &mut line);
            }
            Source::Routed(set) => {
                let routed = set.get(diagram).expect("validated diagram position");
                Index::routed(routed, &mut line);
            }
            Source::Built(_) | Source::Amplitude(_) => {
                let built = self
                    .source
                    .built(diagram)
                    .expect("validated diagram position");
                Index::constructed_summary(built, &mut line);
            }
        }
        let mut lines: Vec<(usize, &str)> = lines
            .into_iter()
            .filter_map(|(particle, count)| {
                let particle = self
                    .model
                    .particle_by_id(ParticleId::from_index(particle))
                    .ok()?;
                Some((count, particle.name.as_str()))
            })
            .collect();
        lines.sort_by_key(|&(count, name)| (usize::MAX - count, name));
        let more = lines.len() > CHIP_PARTICLES;
        let mut content = lines
            .iter()
            .take(CHIP_PARTICLES)
            .map(|(count, name)| format!("{count}{name}"))
            .collect::<Vec<_>>()
            .join(", ");
        if more {
            content.push_str(", …");
        }
        if content.is_empty() {
            content.push_str("contact");
        }
        content
    }

    /// A conjugate term is not weighted by the factor of its source, so its chips omit it.
    fn chip_detail(&self, diagram: usize) -> String {
        let content = self.content(diagram);
        match self.weight(diagram).filter(|_| !self.source.conjugated()) {
            Some(weight) => format!("{weight} · {content}"),
            None => content,
        }
    }

    /// The signed symmetry weight: exact for a routed geometry, and the evaluated overall
    /// factor once numerators exist.
    fn weight(&self, diagram: usize) -> Option<String> {
        match &self.source {
            Source::Discovered(_) => None,
            Source::Routed(set) => set.get(diagram).map(signed_weight),
            Source::Built(_) | Source::Amplitude(_) => {
                let factor = self.source.built(diagram)?.overall_factor();
                let factor = expressions::evaluate_overall_factor(factor.as_view()).to_string();
                let signed = match factor.strip_prefix('-') {
                    Some(magnitude) => format!("−{magnitude}"),
                    None => format!("+{factor}"),
                };
                Some(shortened(&signed, WEIGHT_CHARS))
            }
        }
    }

    /// The weight badge of a selection. An adjoint shows the factor of its source
    /// diagram, and says so: its own term carries the complex conjugate.
    fn weight_badge(&self, diagram: usize) -> Option<String> {
        let weight = self.weight(diagram)?;
        Some(if self.source.conjugated() {
            format!("source factor {weight}")
        } else {
            weight
        })
    }

    fn pills(&self, group: usize, pick: Pick) -> Vec<String> {
        let entry = &self.index.groups[group];
        let mut pills = Vec::new();
        let diagram = match pick {
            Pick::Wireframe => {
                pills.push(counted(entry.shape.loops, ["loop", "loops"]));
                pills.push(match entry.aut {
                    Some(aut) => format!("Aut {aut}"),
                    None => "Aut ≥ 2¹²⁸".to_owned(),
                });
                pills.push(counted(entry.members.len(), ["dressing", "dressings"]));
                return pills;
            }
            Pick::Diagram(diagram) => diagram,
        };
        let facts = &self.index.diagrams[diagram];
        pills.push(counted(facts.shape.loops, ["loop", "loops"]));
        pills.push(format!("Aut {}", facts.aut));
        if let Some(prepared) = self.source.prepared(diagram) {
            for (name, power) in prepared.orders() {
                pills.push(format!("{name}={power}"));
            }
        }
        if let Source::Routed(set) = &self.source
            && let Some(routed) = set.get(diagram)
        {
            pills.push(format!("LMB {}", loop_carriers(routed)));
            if let Ok(id) = routed.id() {
                pills.push(format!("ID {}", short_id(&id.to_string())));
            }
        }
        if let Some(built) = self.source.built(diagram) {
            pills.push(format!(
                "LMB {}",
                basis_loop_carriers(built.loop_momentum_basis())
            ));
            pills.push(counted(internal_propagator_count(built), ["prop", "props"]));
            if let Ok(id) = built.id() {
                pills.push(format!("ID {}", short_id(&id.to_string())));
            }
            if !built.cuts().is_empty() {
                pills.push(counted(built.cuts().len(), ["cut", "cuts"]));
            }
        }
        if let Some(&size) = self.index.class_sizes.get(diagram)
            && size > 1
        {
            pills.push(format!("group of {}", thousands(size)));
        }
        pills
    }

    /// A label-free wireframe of one row, or `None` if it cannot be laid out.
    fn thumbnail(&self, group: usize) -> Option<Arc<str>> {
        let cached = self
            .thumbnails
            .lock()
            .expect("thumbnail cache is never poisoned: no code panics while holding it")
            .get(group);
        if cached.is_some() {
            return cached;
        }
        let diagram = self.index.groups[group].members[0];
        let scene = match (self.index.grouping, self.source.prepared(diagram)) {
            (Grouping::Skeleton, Some(prepared)) => {
                skeleton_scene(prepared.skeleton(), &self.model, true).ok()?
            }
            _ => thumbnail_scene(constructed_scene(self.source.built(diagram)?, false).ok()?),
        };
        let svg: Arc<str> = thumbnail_svg(&scene)?.into();
        self.thumbnails
            .lock()
            .expect("thumbnail cache is never poisoned: no code panics while holding it")
            .insert(group, Arc::clone(&svg));
        Some(svg)
    }

    /// The interactive drawing of the current selection, without font or scripts.
    ///
    /// Labels stay escaped MathML at estimated extents, which the browser lays out in
    /// the bundled font: browsing never compiles label sources. Only an explicit
    /// `outlined()` of a diagram view uses Typst.
    fn stage(&self, py: Python<'_>, key: StageKey) -> PyResult<Arc<str>> {
        let cached = self
            .stages
            .lock()
            .map_err(|_| PyRuntimeError::new_err("diagram drawing cache is poisoned"))?
            .get(key);
        if let Some(svg) = cached {
            return Ok(svg);
        }
        let mut scene = self.scene(key).map_err(error::diagram)?;
        PyRenderSettings::default()
            .config()?
            .apply(&mut scene)
            .map_err(PyRuntimeError::new_err)?;
        let svg = estimated_svg(&scene).map_err(PyRuntimeError::new_err)?;
        if (scene.title.is_some() || !scene.pages.is_empty()) && self.font.get().is_none() {
            let _ = self.font.set(font_css(py, scene)?);
        }
        let svg: Arc<str> = without_scripts(&svg).into();
        self.stages
            .lock()
            .map_err(|_| PyRuntimeError::new_err("diagram drawing cache is poisoned"))?
            .insert(key, Arc::clone(&svg));
        Ok(svg)
    }

    fn scene(&self, key: StageKey) -> Result<Scene, DiagramError> {
        let representative = self.index.groups[key.group].members[0];
        let options = SceneOptions {
            momentum_arrows: key.momenta,
            ..SceneOptions::default()
        };
        match key.pick {
            Pick::Wireframe => {
                let prepared = self
                    .source
                    .prepared(representative)
                    .expect("only retained discoveries offer a wireframe");
                skeleton_scene(prepared.skeleton(), &self.model, false)
            }
            Pick::Diagram(diagram) => match &self.source {
                Source::Discovered(set) => {
                    let prepared = set.get(diagram).expect("validated diagram position");
                    prepared_diagram_scene(prepared, &self.model, &options)
                }
                Source::Routed(set) => {
                    let routed = set.get(diagram).expect("validated diagram position");
                    routed_diagram_scene(routed, &self.model, &options, key.momenta)
                }
                Source::Built(_) | Source::Amplitude(_) => {
                    let built = self
                        .source
                        .built(diagram)
                        .expect("validated diagram position");
                    constructed_scene(built, key.momenta)
                }
            },
        }
    }

    /// The weighted operator of one amplitude diagram. Only this term is constructed,
    /// and the amplitude keeps it only if it already did.
    fn term(&self, py: Python<'_>, diagram: usize) -> PyResult<String> {
        let Source::Amplitude(amplitude) = &self.source else {
            return Err(PyValueError::new_err("only amplitudes have contributions"));
        };
        // Browsing retains no operator: a term already built is borrowed, others dropped.
        let term = amplitude
            .compute_term(diagram)
            .map_err(error::amplitude)?
            .ok_or_else(|| PyValueError::new_err("diagram index out of range"))?;
        let html =
            tensor_display::structured_to_html(py, &term, &DisplaySettings::default(), None)?;
        // The widget stylesheet already contains the shared notation rules.
        let html = without_scripts(&html.replace(&format!("<style>{NOTEBOOK_STYLE}</style>"), ""));
        if html.len() > TERM_BYTES {
            return Ok(format!(
                "<p>This contribution is too large to display here. Use <code>amplitude.term({diagram})</code>.</p>"
            ));
        }
        Ok(html)
    }

    /// Routed numerator, internal quadratic propagators and diagram factors of one built
    /// diagram, assembled only when the Integrand drawer is opened.
    fn integrand(&self, py: Python<'_>, diagram: usize) -> PyResult<Value> {
        let Source::Built(set) = &self.source else {
            return Err(PyValueError::new_err(
                "only built diagram sets have integrands",
            ));
        };
        let built = set
            .get(diagram)
            .ok_or_else(|| PyValueError::new_err("diagram index out of range"))?;
        let basis = built.loop_momentum_basis();
        let (numerator_html, numerator_error) = match built
            .numerator()
            .map_err(|error| error.to_string())
            .and_then(|numerator| {
                basis
                    .route_tensor(numerator)
                    .map_err(|error| error.to_string())
            }) {
            Ok(routed) => {
                let html = tensor_display::structured_to_html(
                    py,
                    &routed,
                    &DisplaySettings::default(),
                    None,
                )?;
                let html =
                    without_scripts(&html.replace(&format!("<style>{NOTEBOOK_STYLE}</style>"), ""));
                if html.len() > TERM_BYTES {
                    (
                        Some(format!(
                            "<p>This numerator is too large to display here. Use <code>built[{diagram}].numerator_expression(in_lmb=True)</code>.</p>"
                        )),
                        None,
                    )
                } else {
                    (Some(html), None)
                }
            }
            Err(error) => (None, Some(shortened(&error, 512))),
        };

        let mut propagators: Vec<Value> = Vec::new();
        for (edge_id, ends, edge) in built.edges() {
            if ends.source.is_none()
                || ends.target.is_none()
                || edge.external.is_some()
                || edge.is_dummy
            {
                continue;
            }
            if propagators.len() >= INTEGRAND_PROPAGATORS {
                break;
            }
            let particle = self.model.particle_by_id(edge.particle).ok();
            let particle_name = shortened(
                particle.map_or("?", |p| p.name.as_str()),
                INTEGRAND_LABEL_CHARS,
            );
            let mass = particle
                .filter(|p| !p.is_massless(&self.model))
                .and_then(|p| self.model.parameter_by_id(p.mass).ok())
                .map(|param| shortened(&param.name, INTEGRAND_LABEL_CHARS));
            let (loops, externals) = basis.edge_signatures.get(&edge_id).map_or_else(
                || (Vec::new(), Vec::new()),
                |sig| sig.integer_coefficients(),
            );
            propagators.push(json!({
                "edge": edge_id.0,
                "particle": particle_name,
                "in_lmb": basis.loop_edges.contains(&edge_id),
                "loops": loops,
                "externals": externals,
                "mass": mass,
            }));
        }

        let mut factors: Vec<Value> = Vec::new();
        let evaluated =
            expressions::evaluate_overall_factor(built.overall_factor().as_view()).to_string();
        let display_factor = match evaluated.strip_prefix('-') {
            Some(magnitude) => format!("−{magnitude}"),
            None => evaluated.clone(),
        };
        factors.push(json!({
            "label": "Overall factor",
            "value": shortened(&display_factor, 48),
        }));
        let raw_factor = built.overall_factor().to_plain_string();
        if raw_factor != evaluated {
            factors.push(json!({
                "label": "Factor form",
                "value": shortened(&raw_factor, 48),
            }));
        }
        factors.push(json!({
            "label": "Symmetry (Aut)",
            "value": built.symmetry_factor().to_string(),
        }));
        factors.push(json!({
            "label": "Loop basis",
            "value": shortened(&basis_loop_carriers(basis), 96),
        }));
        factors.push(json!({
            "label": "Numerator",
            "value": match built.numerator_source() {
                NumeratorSource::Derived => "derived (lazy)",
                NumeratorSource::Explicit => "explicit",
            },
        }));
        let prefactor = built.numerator_prefactor();
        if !(prefactor.is_scalar() && prefactor.expression().is_one()) {
            factors.push(json!({
                "label": "Prefactor",
                "value": shortened(&prefactor.expression().to_plain_string(), 48),
            }));
        }
        let projector = built.projector();
        if !(projector.is_scalar() && projector.expression().is_one()) {
            factors.push(json!({
                "label": "Projector",
                "value": shortened(&projector.expression().to_plain_string(), 48),
            }));
        }
        if !built.cuts().is_empty() {
            factors.push(json!({
                "label": "Physical cuts",
                "value": built.cuts().len().to_string(),
            }));
        }
        if let Ok(id) = built.id() {
            factors.push(json!({
                "label": "Diagram ID",
                "value": id.to_string(),
            }));
        }

        let payload = json!({
            "numerator_html": numerator_html,
            "numerator_error": numerator_error,
            "propagators": propagators,
            "factors": factors,
        });
        // Enforce TERM_BYTES across the complete JSON response, not only numerator HTML.
        if payload.to_string().len() > TERM_BYTES {
            return Ok(json!({
                "numerator_html": format!(
                    "<p>This integrand is too large to display here. Use <code>built[{diagram}].numerator_expression(in_lmb=True)</code>.</p>"
                ),
                "numerator_error": Value::Null,
                "propagators": [],
                "factors": factors,
            }));
        }
        Ok(payload)
    }

    /// Return the Python diagram object at `diagram`, or `None` if out of range.
    fn diagram_object(&self, py: Python<'_>, diagram: usize) -> PyResult<Option<Py<PyAny>>> {
        if diagram >= self.source.len() {
            return Ok(None);
        }
        let object = match &self.source {
            Source::Discovered(set) => Py::new(
                py,
                PyPreparedDiagram::new(Arc::clone(set), diagram, Arc::clone(&self.model)),
            )?
            .into_any(),
            Source::Routed(set) => Py::new(
                py,
                PySignedRoutedDiagram::new(Arc::clone(set), diagram, Arc::clone(&self.model)),
            )?
            .into_any(),
            Source::Built(set) => {
                Py::new(py, PyFeynmanDiagram::from(set.diagrams()[diagram].clone()))?.into_any()
            }
            Source::Amplitude(amplitude) => Py::new(
                py,
                PyFeynmanDiagram::from(Arc::clone(&amplitude.diagrams()[diagram])),
            )?
            .into_any(),
        };
        Ok(Some(object))
    }

    /// A deterministic card without scripts, for exports and hosts without widgets.
    fn summary_html(&self) -> String {
        let hits = self.index.hits(&self.source, &[], Sort::Dressings);
        let count = self.source.len();
        let mut html = format!(
            "<style>{}</style><section class=\"fkx\" data-fkx-static><header class=\"fkx-head\"><strong class=\"fkx-kind\">{}</strong><span class=\"fkx-counts\">{}</span><span class=\"fkx-state\" data-complete=\"{}\">{}</span></header>",
            include_str!("explorer.css"),
            self.source.title(),
            display::escape_html(&self.counts().join(" · ")),
            self.source.completed(),
            if self.source.completed() {
                "completed"
            } else {
                "cancelled"
            },
        );
        html.push_str(&self.summary_facts());
        if count == 0 {
            html.push_str("<p class=\"fkx-empty\">No diagrams retained.</p></section>");
            return html;
        }
        let cols = if hits.len() <= 4 { "1" } else { "2" };
        write!(
            html,
            "<div class=\"fkx-body\" data-cols=\"{cols}\"><div class=\"fkx-list\"><div class=\"fkx-rows\">"
        )
        .expect("formatting into a String cannot fail");
        let most = hits.first().map_or(1, |hit| hit.count);
        for hit in hits.iter().take(ROWS_PER_PAGE) {
            write!(
                html,
                "<div class=\"fkx-tile\" title=\"{}\"><span class=\"fkx-tile-top\"><strong>{}</strong><span class=\"fkx-count\">{}</span></span><span class=\"fkx-thumb\">{}</span><span class=\"fkx-tile-foot\"><span class=\"fkx-tile-meta\">{}</span><span class=\"fkx-bar\"><i style=\"width:{:.1}%\"></i></span></span></div>",
                display::escape_html(&format!(
                    "{} · {} · {}",
                    self.group_label(hit.group),
                    self.group_meta(hit.group),
                    thousands(hit.count)
                )),
                display::escape_html(&self.group_label(hit.group)),
                thousands(hit.count),
                self.thumbnail(hit.group).as_deref().unwrap_or_default(),
                display::escape_html(&self.group_compact_meta(hit.group)),
                100.0 * hit.count as f64 / most as f64,
            )
            .expect("formatting into a String cannot fail");
        }
        html.push_str("</div>");
        if hits.len() > ROWS_PER_PAGE {
            write!(
                html,
                "<small class=\"fkx-note\">Top {ROWS_PER_PAGE} of {} by dressings</small>",
                counted(hits.len(), self.index.grouping.nouns())
            )
            .expect("formatting into a String cannot fail");
        }
        html.push_str("</div><div class=\"fkx-detail\">");
        self.summary_rows(&mut html);
        html.push_str("</div></div></section>");
        html
    }

    fn summary_facts(&self) -> String {
        let report = match &self.source {
            Source::Discovered(set) => set.report(),
            Source::Routed(set) => set.report(),
            Source::Built(set) => set.report(),
            Source::Amplitude(_) => return String::new(),
        };
        let mut facts = vec![
            (
                match self.source {
                    Source::Routed(_) => "routed diagrams",
                    _ => "retained diagrams",
                },
                report.retained_count.to_string(),
            ),
            ("enumerated topologies", report.topology_count.to_string()),
            (
                "interaction assignments",
                report.interaction_assignment_count.to_string(),
            ),
        ];
        if self.index.loops.len() > 1 {
            let breakdown: Vec<String> = self
                .index
                .loops
                .iter()
                .map(|(loops, count)| format!("{loops}-loop: {}", thousands(*count)))
                .collect();
            facts.push(("loop orders", breakdown.join(", ")));
        }
        let mut html = String::from("<dl class=\"fkx-facts\">");
        for (label, value) in facts {
            write!(html, "<div><dt>{label}</dt><dd>{value}</dd></div>")
                .expect("formatting into a String cannot fail");
        }
        html.push_str("</dl>");
        html
    }

    fn summary_rows(&self, html: &mut String) {
        let routed_or_built = matches!(self.source, Source::Routed(_) | Source::Built(_));
        html.push_str("<table class=\"fkx-table\"><thead><tr><th>Diagram</th><th>Topology</th>");
        html.push_str(if routed_or_built {
            "<th>Weight</th><th>Loop basis</th>"
        } else {
            "<th>Aut</th><th>Orders</th>"
        });
        html.push_str("<th>Internal lines</th></tr></thead><tbody>");
        let count = self.source.len();
        let shown = count.min(display::PREVIEW_LIMIT);
        for diagram in 0..shown {
            let entry = &self.index.diagrams[diagram];
            let (third, fourth) = match &self.source {
                Source::Routed(set) => {
                    let routed = set.get(diagram).expect("position below the set length");
                    (signed_weight(routed), loop_carriers(routed))
                }
                Source::Built(set) => {
                    let built = set.get(diagram).expect("position below the set length");
                    (
                        self.weight(diagram).unwrap_or_else(|| "—".to_owned()),
                        basis_loop_carriers(built.loop_momentum_basis()),
                    )
                }
                _ => (
                    entry.aut.to_string(),
                    self.source.prepared(diagram).map_or_else(
                        || "—".to_owned(),
                        |prepared| {
                            prepared
                                .orders()
                                .iter()
                                .map(|(name, power)| format!("{name}={power}"))
                                .collect::<Vec<_>>()
                                .join(", ")
                        },
                    ),
                ),
            };
            write!(
                html,
                "<tr><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td></tr>",
                display::escape_html(&self.diagram_label(diagram)),
                display::escape_html(&self.group_label(entry.group)),
                display::escape_html(&third),
                display::escape_html(&fourth),
                display::escape_html(&self.content(diagram)),
            )
            .expect("formatting into a String cannot fail");
        }
        html.push_str("</tbody></table>");
        if count > shown {
            write!(
                html,
                "<small class=\"fkx-note\">Showing {shown} of {} diagrams · {}</small>",
                thousands(count),
                self.source.stage(),
            )
            .expect("formatting into a String cannot fail");
        }
    }
}

/// `+1/2`: sign, orbit multiplicity and automorphism order of a routed geometry.
pub(crate) fn signed_weight(diagram: &SignedRoutedDiagram) -> String {
    let sign = if diagram.sign() < 0 { "−" } else { "+" };
    match diagram.automorphism_order() {
        1 => format!("{sign}{}", diagram.multiplicity()),
        aut => format!("{sign}{}/{aut}", diagram.multiplicity()),
    }
}

/// The edges carrying the independent loop momenta, as a Python list.
pub(crate) fn loop_carriers(diagram: &SignedRoutedDiagram) -> String {
    let edges: Vec<String> = diagram
        .loop_momentum_basis()
        .loop_edges
        .iter()
        .map(|edge| edge.0.to_string())
        .collect();
    if edges.is_empty() {
        "tree".to_owned()
    } else {
        format!("[{}]", edges.join(", "))
    }
}

fn basis_loop_carriers(basis: &LoopMomentumBasis) -> String {
    let edges: Vec<String> = basis
        .loop_edges
        .iter()
        .map(|edge| edge.0.to_string())
        .collect();
    if edges.is_empty() {
        "tree".to_owned()
    } else {
        format!("[{}]", edges.join(", "))
    }
}

fn internal_propagator_count(diagram: &FeynmanDiagram) -> usize {
    diagram
        .edges()
        .filter(|(_, ends, edge)| {
            ends.source.is_some()
                && ends.target.is_some()
                && edge.external.is_none()
                && !edge.is_dummy
        })
        .count()
}

/// A readable prefix of a structural diagram identifier.
pub(crate) fn short_id(id: &str) -> String {
    shortened(id, 12)
}

fn shortened(text: &str, length: usize) -> String {
    match text.char_indices().nth(length) {
        Some((end, _)) => format!("{}…", &text[..end]),
        None => text.to_owned(),
    }
}

fn constructed_scene(diagram: &FeynmanDiagram, momenta: bool) -> Result<Scene, DiagramError> {
    let options = SceneOptions {
        momentum_arrows: momenta,
        ..SceneOptions::default()
    };
    diagram.to_scene(None, &BTreeSet::new(), None, &options)
}

/// Digits in groups of three.
fn thousands(value: usize) -> String {
    let digits = value.to_string();
    let mut grouped = String::with_capacity(digits.len() + digits.len() / 3);
    for (index, digit) in digits.chars().enumerate() {
        if index > 0 && (digits.len() - index).is_multiple_of(3) {
            grouped.push(',');
        }
        grouped.push(digit);
    }
    grouped
}

fn counted(value: usize, [singular, plural]: [&str; 2]) -> String {
    format!(
        "{} {}",
        thousands(value),
        if value == 1 { singular } else { plural }
    )
}

/// `1–5 of 1,392`
fn range(page: usize, size: usize, total: usize) -> String {
    if total == 0 {
        return "0 of 0".to_owned();
    }
    format!(
        "{}–{} of {}",
        thousands(page * size + 1),
        thousands(((page + 1) * size).min(total)),
        thousands(total)
    )
}

/// A drawing with escaped MathML labels at their estimated extents, in the shared
/// particle palette. Nothing is compiled; the browser lays the labels out.
fn estimated_svg(scene: &Scene) -> Result<String, String> {
    let metrics = scene
        .title
        .iter()
        .chain(&scene.pages)
        .map(LabelSource::estimated_metrics)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|error| error.to_string())?;
    let typeset = scene
        .typeset_mathml(&metrics)
        .map_err(|error| error.to_string())?;
    let svg = Scene::interactive_svg(&scene.render(&typeset)?)?;
    Ok(display::themed_svg(svg))
}

/// The bundled font rules of labelled drawings, from the shared diagram view, so a
/// document receives them once instead of with every drawing.
fn font_css(py: Python<'_>, scene: Scene) -> PyResult<String> {
    PyDiagramView::from_scene(py, scene, None)?
        .measurement_request(py)?
        .bind(py)
        .as_any()
        .get_item("font_css")?
        .extract()
}

/// Remove every element named `tag`, in any letter case, with its content.
fn without_elements(markup: &str, tag: &str) -> String {
    // ASCII case folding keeps every byte offset of the original.
    let folded = markup.to_ascii_lowercase();
    let tag = tag.to_ascii_lowercase();
    let (open, close) = (format!("<{tag}"), format!("</{tag}>"));
    let mut kept = String::with_capacity(markup.len());
    let mut position = 0;
    while let Some(start) = folded[position..].find(&open).map(|start| position + start) {
        let after = start + open.len();
        // `<a` is also a prefix of other element names.
        if !folded[after..].starts_with(['>', '/', ' ', '\n', '\t', '\r']) {
            kept.push_str(&markup[position..after]);
            position = after;
            continue;
        }
        kept.push_str(&markup[position..start]);
        position = folded[after..]
            .find(&close)
            .map_or(markup.len(), |end| after + end + close.len());
    }
    kept.push_str(&markup[position..]);
    kept
}

/// The widget runs its own copy of the drawing controls; mounted markup stays inert.
fn without_scripts(markup: &str) -> String {
    without_elements(markup, "script")
}

/// Inert inline markup in the surrounding text colour, without inspection targets.
fn thumbnail_svg(scene: &Scene) -> Option<String> {
    let svg = scene.render(&scene.typeset(&[]).ok()?).ok()?;
    let svg = without_elements(&without_scripts(&svg), "a");
    let start = svg.find("<svg")?;
    Some(svg[start..].replace(INK, "currentColor").replacen(
        "<svg",
        "<svg aria-hidden=\"true\" focusable=\"false\"",
        1,
    ))
}

/// Linnet's drawing controls, confined to the widget's own stage.
///
/// The shared script looks drawings and stylesheets up in `document`, which does not
/// reach into the shadow roots that notebooks mount widgets in.
fn stage_controls() -> String {
    include_str!("../../linnest/src/svg/interactive.js")
        .replacen(
            "document.querySelectorAll('svg[data-linnet-interactive]')",
            "linnetStage.querySelectorAll('svg[data-linnet-interactive]')",
            1,
        )
        .replacen(
            "document.styleSheets",
            "linnetStage.getRootNode().styleSheets",
            1,
        )
}

/// A static gallery of drawings in the shared collection layout.
pub(crate) fn gallery(
    title: &str,
    subtitle: &str,
    drawings: Vec<(PyDiagramView, String)>,
    total: usize,
) -> PyResult<PyDiagramView> {
    let mut html = format!(
        "<style>{}</style><section class=\"feynkit-collection\" data-feynkit-notebook data-linnet-frame-owner><header><strong>{}</strong><small>{}</small></header><div class=\"fk-strip\" role=\"group\" aria-label=\"Choose diagram\">",
        include_str!("collection.css"),
        display::escape_html(title),
        display::escape_html(subtitle),
    );
    let shown = drawings.len();
    let mut templates = String::new();
    let mut views = Vec::with_capacity(shown);
    for (index, (view, caption)) in drawings.into_iter().enumerate() {
        let label = format!("Diagram {}", index + 1);
        write!(
            html,
            "<button type=\"button\" aria-pressed=\"false\" data-caption=\"{}\"><img class=\"fk-thumbnail\" alt=\"{label}\">{label}</button>",
            display::escape_html(&caption),
        )
        .expect("formatting into a String cannot fail");
        write!(
            templates,
            "<template data-feynkit-drawing><!--linnet-svg-{index}--></template>"
        )
        .expect("formatting into a String cannot fail");
        views.push(view);
    }
    html.push_str(
        "</div><div class=\"fk-stage\"></div><div class=\"fk-caption\" aria-live=\"polite\"></div>",
    );
    if total == 0 {
        html.push_str("<p>No diagrams retained.</p>");
    }
    if total > shown {
        write!(
            html,
            "<small>Showing {shown} of {total} diagrams. The source collection retains all diagrams.</small>"
        )
        .expect("formatting into a String cannot fail");
    }
    write!(
        html,
        "{templates}</section><script>{}</script><script>{}</script>",
        include_str!("collection.js"),
        include_str!("notebook.js"),
    )
    .expect("formatting into a String cannot fail");
    PyDiagramView::from_views(views, Some(html))
}

/// Draw one staged object with the shared particle palette.
pub(crate) fn themed_view(
    py: Python<'_>,
    scene: Scene,
    config: Option<&PyRenderSettings>,
) -> PyResult<PyDiagramView> {
    PyDiagramView::from_scene(py, scene, config)?.map_svg(display::themed_svg)
}

/// Draw one staged object above a strip with its kind and essential facts.
pub(crate) fn object_view(
    py: Python<'_>,
    scene: Scene,
    config: Option<&PyRenderSettings>,
    title: &str,
    subtitle: &str,
    facts: &[(&str, String)],
) -> PyResult<PyDiagramView> {
    let mut caption = format!(
        "<strong>{}</strong> <span style=\"opacity:.65\">{}</span>",
        display::escape_html(title),
        display::escape_html(subtitle),
    );
    for (label, value) in facts {
        write!(
            caption,
            "<span style=\"margin-left:1.1em;white-space:nowrap\"><span style=\"opacity:.65\">{}</span> {}</span>",
            display::escape_html(label),
            display::escape_html(value),
        )
        .expect("formatting into a String cannot fail");
    }
    Ok(themed_view(py, scene, config)?.with_html(format!(
        "<figure class=\"feynkit-diagram\" style=\"max-width:100%;margin:0\"><div style=\"max-width:100%;overflow-x:auto\"><!--linnet-svg-0--></div><figcaption style=\"font-size:.85em;margin-top:.3rem\">{caption}</figcaption></figure>"
    )))
}

/// The preview gallery of prepared diagrams.
pub(crate) fn prepared_gallery(
    py: Python<'_>,
    set: &DiagramSet,
    model: &Model,
    config: Option<&PyRenderSettings>,
    style: Option<&PyDiagramStyle>,
    limit: usize,
) -> PyResult<PyDiagramView> {
    let options = PyDiagramStyle::resolve(style, false);
    let drawings = set
        .iter()
        .take(limit)
        .enumerate()
        .map(|(index, diagram)| {
            let scene = prepared_diagram_scene(diagram, model, &options).map_err(error::diagram)?;
            let caption = format!(
                "#{index} · {} · Aut {}",
                counted(diagram.loops(), ["loop", "loops"]),
                diagram.aut()
            );
            Ok((themed_view(py, scene, config)?, caption))
        })
        .collect::<PyResult<Vec<_>>>()?;
    let subtitle = format!(
        "{} · {} · {}",
        counted(set.len(), ["diagram", "diagrams"]),
        counted(set.skeletons().len(), Grouping::Skeleton.nouns()),
        if set.report().completed {
            "complete"
        } else {
            "incomplete"
        }
    );
    gallery("Generated diagrams", &subtitle, drawings, set.len())
}

/// The preview gallery of signed routed geometries, with their momenta.
pub(crate) fn routed_gallery(
    py: Python<'_>,
    set: &RoutedSet,
    model: &Model,
    config: Option<&PyRenderSettings>,
    style: Option<&PyDiagramStyle>,
    limit: usize,
) -> PyResult<PyDiagramView> {
    let options = PyDiagramStyle::resolve(style, true);
    let drawings = set
        .iter()
        .take(limit)
        .enumerate()
        .map(|(index, diagram)| {
            let scene =
                routed_diagram_scene(diagram, model, &options, true).map_err(error::diagram)?;
            let caption = format!(
                "{} · weight {} · loop basis {}",
                diagram
                    .name()
                    .map_or_else(|| format!("#{index}"), str::to_owned),
                signed_weight(diagram),
                loop_carriers(diagram),
            );
            Ok((themed_view(py, scene, config)?, caption))
        })
        .collect::<PyResult<Vec<_>>>()?;
    let subtitle = format!(
        "{} · {}",
        counted(set.len(), ["diagram", "diagrams"]),
        if set.report().completed {
            "complete"
        } else {
            "incomplete"
        }
    );
    gallery("Routed diagrams", &subtitle, drawings, set.len())
}

/// JSON endpoint of one explorer widget. It is an implementation detail of the
/// notebook display: neither exported from the module nor part of the stubs.
#[pyclass(
    name = "_CollectionExplorer",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub(crate) struct PyCollectionExplorer {
    inner: Collection,
}

#[pymethods]
impl PyCollectionExplorer {
    /// Answer a JSON request with the JSON view it describes.
    fn request(&self, py: Python<'_>, message: &str) -> PyResult<String> {
        let message: Value = serde_json::from_str(message)
            .map_err(|error| PyValueError::new_err(error.to_string()))?;
        let request = Request::parse(&message)?;
        self.inner
            .respond(py, &request)
            .map(|view| view.to_string())
    }

    /// Native HTML of one weighted amplitude term, constructed on first use.
    fn term(&self, py: Python<'_>, diagram: usize) -> PyResult<String> {
        self.inner.term(py, diagram)
    }

    /// Routed numerator, propagators and factors of one built diagram, constructed on demand.
    fn integrand(&self, py: Python<'_>, diagram: usize) -> PyResult<String> {
        self.inner
            .integrand(py, diagram)
            .map(|payload| payload.to_string())
    }

    /// The bundled math font once a drawing with native labels has been rendered.
    fn font(&self) -> Option<&str> {
        self.inner.font.get().map(String::as_str)
    }

    /// Number of retained diagrams in the backing collection.
    fn len(&self) -> usize {
        self.inner.source.len()
    }

    /// The Python diagram object at `diagram`, or `None` if out of range.
    fn diagram(&self, py: Python<'_>, diagram: usize) -> PyResult<Option<Py<PyAny>>> {
        self.inner.diagram_object(py, diagram)
    }
}

/// The optional-dependency adapters in `explorer.py`.
fn python(py: Python<'_>) -> PyResult<Bound<'_, PyModule>> {
    static MODULE: PyOnceLock<Py<PyModule>> = PyOnceLock::new();
    MODULE
        .get_or_try_init(py, || {
            let source =
                CString::new(include_str!("explorer.py")).expect("Python source has no NUL");
            PyModule::from_code(
                py,
                &source,
                c"feynkit_collection_explorer.py",
                c"_feynkit_collection_explorer",
            )
            .map(Bound::unbind)
        })
        .map(|module| module.bind(py).clone())
}

fn available(py: Python<'_>, module: &str) -> PyResult<bool> {
    python(py)?.call_method1("available", (module,))?.extract()
}

/// A live explorer widget retaining its collection until the widget is closed.
fn widget<'py>(
    py: Python<'py>,
    collection: Collection,
    initial_request: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let explorer = Py::new(py, PyCollectionExplorer { inner: collection })?;
    python(py)?.call_method1(
        "widget",
        (
            explorer,
            include_str!("explorer.js"),
            format!("{}\n{NOTEBOOK_STYLE}", include_str!("explorer.css")),
            stage_controls(),
            initial_request,
        ),
    )
}

fn selected_index(selected: Option<&Bound<'_, PyAny>>, len: usize) -> PyResult<Option<usize>> {
    let Some(value) = selected else {
        return Ok(None);
    };
    if value.is_instance_of::<PyBool>() {
        return Err(PyTypeError::new_err(
            "selected diagram index must be an integer, not bool",
        ));
    }
    let raw: isize = match value.extract() {
        Ok(index) => index,
        Err(_) if value.is_instance_of::<PyInt>() => {
            return Err(PyIndexError::new_err("diagram index out of range"));
        }
        Err(error) => return Err(error),
    };
    PyDiagramSet::index(raw, len).map(Some)
}

/// Interactive collection explorer widget whose `.value` tracks the selected diagram.
///
/// Uses Marimo's direct `MarimoComm` UIElement when a Marimo runtime is active (no
/// `anywidget` required), returns the `AnyWidget` directly for Jupyter notebooks (even
/// when `marimo` is also installed), and falls back to `MarimoComm` in headless Marimo
/// runs when `anywidget` is absent.
pub(crate) fn interactive_widget(
    py: Python<'_>,
    source: Source,
    model: Arc<Model>,
    selected: Option<&Bound<'_, PyAny>>,
) -> PyResult<Py<PyAny>> {
    let selected = selected_index(selected, source.len())?;
    let collection = Collection::new(source, model);
    let initial_request = match selected {
        Some(diagram) => json!({
            "event": "open",
            "group": collection.index.diagrams[diagram].group,
            "diagram": diagram,
        })
        .to_string(),
        None => "{}".to_owned(),
    };
    let marimo_active = python(py)?
        .call_method0("marimo_runtime_active")?
        .extract::<bool>()?;
    if marimo_active {
        let explorer = Py::new(py, PyCollectionExplorer { inner: collection })?;
        return python(py)?
            .call_method1(
                "marimo_widget",
                (
                    explorer,
                    include_str!("explorer.js"),
                    format!("{}\n{NOTEBOOK_STYLE}", include_str!("explorer.css")),
                    stage_controls(),
                    initial_request,
                ),
            )
            .map(Bound::unbind);
    }
    if available(py, "anywidget")? {
        return Ok(widget(py, collection, &initial_request)?.unbind());
    }
    if python(py)?
        .call_method0("marimo_comm_available")?
        .extract::<bool>()?
    {
        let explorer = Py::new(py, PyCollectionExplorer { inner: collection })?;
        return python(py)?
            .call_method1(
                "marimo_widget",
                (
                    explorer,
                    include_str!("explorer.js"),
                    format!("{}\n{NOTEBOOK_STYLE}", include_str!("explorer.css")),
                    stage_controls(),
                    initial_request,
                ),
            )
            .map(Bound::unbind);
    }
    Err(PyImportError::new_err(
        "Interactive collection explorer requires marimo or anywidget",
    ))
}

/// Static HTML of a collection; identical input gives identical markup.
pub(crate) fn summary_html(source: Source, model: Arc<Model>) -> String {
    Collection::new(source, model).summary_html()
}

/// What a fresh diagram view reports as text, before any browser has measured it.
const PENDING_VIEW: &str = "DiagramView(awaiting browser measurement)";

/// The MIME types a frontend asked for.
pub(crate) struct MimeFilter {
    pub(crate) include: Option<Vec<String>>,
    pub(crate) exclude: Option<Vec<String>>,
}

impl MimeFilter {
    fn wants(&self, mime: &str) -> bool {
        self.include
            .as_ref()
            .is_none_or(|types| types.iter().any(|wanted| wanted == mime))
            && !self
                .exclude
                .as_ref()
                .is_some_and(|types| types.iter().any(|unwanted| unwanted == mime))
    }

    /// Whether no drawing, index or term is wanted, only text at most.
    pub(crate) fn plain_only(&self) -> bool {
        !["text/html", "image/svg+xml", WIDGET_MIME]
            .into_iter()
            .any(|mime| self.wants(mime))
    }

    /// The bundle of a constructed stage when [`Self::plain_only`] holds: its text
    /// alone, which needs neither a preview nor a single term.
    pub(crate) fn plain_bundle(&self, py: Python<'_>) -> PyResult<Py<PyAny>> {
        let bundle = PyDict::new(py);
        if self.wants("text/plain") {
            bundle.set_item("text/plain", PENDING_VIEW)?;
        }
        Ok(bundle.into_any().unbind())
    }
}

/// Whether a live explorer can be shown for `source` here.
fn live(py: Python<'_>, source: &Source) -> PyResult<bool> {
    Ok(source.len() > 0 && available(py, "anywidget")?)
}

/// Add the live explorer of `collection` to `bundle`.
fn insert_widget(
    py: Python<'_>,
    bundle: &Bound<'_, PyDict>,
    collection: Collection,
) -> PyResult<()> {
    let live = widget(py, collection, "{}")?.call_method0("_repr_mimebundle_")?;
    let live = if live.is_instance_of::<PyTuple>() {
        live.get_item(0)?
    } else {
        live
    };
    if let Ok(live) = live.cast::<PyDict>()
        && let Some(value) = live.get_item(WIDGET_MIME)?
    {
        bundle.set_item(WIDGET_MIME, value)?;
    }
    Ok(())
}

/// Jupyter bundle of a stage without numerators: text, static card and live explorer.
/// The card and the explorer share one index.
pub(crate) fn summary_mimebundle(
    py: Python<'_>,
    source: Source,
    model: Arc<Model>,
    plain: &str,
    filter: &MimeFilter,
) -> PyResult<Py<PyAny>> {
    let bundle = PyDict::new(py);
    if filter.wants("text/plain") {
        bundle.set_item("text/plain", plain)?;
    }
    let html = filter.wants("text/html");
    let explorer = filter.wants(WIDGET_MIME) && live(py, &source)?;
    if html || explorer {
        let collection = Collection::new(source, model);
        if html {
            bundle.set_item("text/html", collection.summary_html())?;
        }
        if explorer {
            insert_widget(py, &bundle, collection)?;
        }
    }
    Ok(bundle.into_any().unbind())
}

/// Jupyter bundle of a constructed stage: its static MathML preview and the live explorer.
///
/// The static preview is constructed lazily only when HTML or SVG is requested, and
/// renders through the escaped-MathML estimated path so automatic display never compiles
/// imported Typst metadata.
pub(crate) fn preview_mimebundle(
    py: Python<'_>,
    source: Source,
    model: Arc<Model>,
    preview: impl FnOnce() -> PyResult<PyDiagramView>,
    filter: MimeFilter,
) -> PyResult<Py<PyAny>> {
    let bundle = PyDict::new(py);
    if filter.wants("text/plain") {
        bundle.set_item("text/plain", "DiagramView(awaiting browser measurement)")?;
    }
    let html = filter.wants("text/html");
    let svg = filter.wants("image/svg+xml");
    if html || svg {
        let rendered = preview()?.estimated_render(py)?;
        if html {
            bundle.set_item("text/html", rendered.to_html()?)?;
        }
        if svg {
            let pages = rendered.to_svg_pages()?;
            if pages.len() == 1 {
                bundle.set_item("image/svg+xml", &pages[0])?;
            }
        }
    }
    if filter.wants(WIDGET_MIME) && live(py, &source)? {
        insert_widget(py, &bundle, Collection::new(source, model))?;
    }
    Ok(bundle.into_any().unbind())
}

/// Marimo output of the live explorer, or `None` where `fallback` has to serve.
pub(crate) fn live_mime(
    py: Python<'_>,
    source: Source,
    model: Arc<Model>,
) -> PyResult<Option<Py<PyAny>>> {
    if source.len() == 0 || !available(py, "marimo")? {
        return Ok(None);
    }
    if python(py)?
        .call_method0("marimo_comm_available")?
        .extract::<bool>()?
    {
        let explorer = Py::new(
            py,
            PyCollectionExplorer {
                inner: Collection::new(source, model),
            },
        )?;
        return python(py)?
            .call_method1(
                "marimo_live_mime",
                (
                    explorer,
                    include_str!("explorer.js"),
                    format!("{}\n{NOTEBOOK_STYLE}", include_str!("explorer.css")),
                    stage_controls(),
                ),
            )
            .map(|mime| Some(mime.unbind()));
    }
    if !live(py, &source)? {
        return Ok(None);
    }
    let widget = widget(py, Collection::new(source, model), "{}")?;
    python(py)?
        .call_method1("marimo_mime", (widget,))
        .map(|mime| Some(mime.unbind()))
}

/// [`live_mime`] with the static card where no live widget can be shown.
pub(crate) fn summary_mime(
    py: Python<'_>,
    source: Source,
    model: Arc<Model>,
) -> PyResult<Py<PyAny>> {
    if let Some(live) = live_mime(py, source.clone(), Arc::clone(&model))? {
        return Ok(live);
    }
    let html = summary_html(source, model);
    PyTuple::new(py, ["text/html", html.as_str()]).map(|mime| mime.into_any().unbind())
}

#[cfg(test)]
mod tests {
    use std::ffi::CString;
    use std::sync::Mutex;

    use pyo3::types::{PyDict, PyDictMethods, PyModule};
    use pyo3::{Bound, Python};

    use crate::amplitude::PyAmplitude;
    use crate::display;

    use super::{
        Collection, Comparison, Event, Link, Request, Source, Topology, range, shortened,
        stage_controls, thousands, without_elements, without_scripts,
    };

    /// Just enough of `anywidget` and `traitlets` to drive the real adapter and relay.
    const SETUP: &str = r##"
import json
import sys
import types


class Trait:
    def __init__(self, *args, **kwargs):
        pass

    def tag(self, **metadata):
        return self


class AnyWidget:
    latest = None

    def __init__(self, **traits):
        self.sent = []
        self.__dict__.update(traits)
        AnyWidget.latest = self

    def send(self, content, buffers=None):
        self.sent.append(content)

    def latest_reply(self, channel):
        """The most recent custom message on `channel`, or None."""
        return next((message for message in reversed(self.sent)
                     if message["channel"] == channel), None)

    def on_msg(self, callback, remove=False):
        self.callback = None if remove else callback

    def _repr_mimebundle_(self):
        return ({"application/vnd.jupyter.widget-view+json": {"model_id": "test"}}, {})

    def close(self):
        pass


_SAVED_MODULES = {}
for name, members in {
    "anywidget": {"AnyWidget": AnyWidget},
    "traitlets": {"Dict": Trait, "Int": Trait, "Unicode": Trait},
}.items():
    _SAVED_MODULES[name] = sys.modules.get(name, _SAVED_MODULES)
    module = types.ModuleType(name)
    module.__dict__.update(members)
    sys.modules[name] = module


class Unavailable:
    """Make optional modules unimportable for one block, restoring them afterwards."""

    def __init__(self, *names):
        self.names = names

    def __enter__(self):
        self.saved = {name: sys.modules.get(name, Unavailable) for name in self.names}
        for name in self.names:
            sys.modules[name] = None  # An import of it now raises ImportError.

    def __exit__(self, *error):
        for name, module in self.saved.items():
            if module is Unavailable:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = module

WIDGET = "application/vnd.jupyter.widget-view+json"


class Browser:
    """One frontend view: it sends its state back exactly as explorer.js does."""

    def __init__(self, collection):
        bundle = collection._repr_mimebundle_()
        assert WIDGET in bundle, bundle.keys()
        self.bundle = bundle
        self.widget = AnyWidget.latest
        self.serial = 0
        self.state = {"sort": "dressings", "query": ""}
        self.view = self.widget.initial
        self.adopt()

    def adopt(self):
        selection = self.view["selection"]
        self.state["page"] = self.view["list"]["page"]
        if selection:
            diagram = selection["diagram"]
            self.state["group"] = selection["group"]
            self.state["diagram"] = "wireframe" if diagram is None else diagram
            self.state["chips"] = self.view["drawer"]["page"]
            self.state["flavour"] = next(
                entry["flavour"] for entry in self.view["drawer"]["filters"] if entry["active"])

    def ask(self, event, **changes):
        self.state.update(changes)
        self.serial += 1
        self.widget.callback(self.widget, {"action": "view", "client": "test",
            "id": self.serial, "event": event, **self.state}, [])
        reply = self.widget.latest_reply("view")
        assert reply["id"] == self.serial and reply["client"] == "test"
        assert "error" not in reply, reply
        self.view = reply["payload"]
        self.adopt()
        return self.view

    def walk(self):
        """Every (label, count) row, following the pager."""
        rows = []
        for page in range(self.view["list"]["pages"]):
            rows += [(row["label"], row["count"]) for row in
                     self.ask("page", page=page)["list"]["rows"]]
        return rows


def drawing(selection):
    assert selection["failure"] is None, selection["failure"]
    svg = selection["svg"]
    assert svg.startswith("<svg") and svg.endswith("</svg>"), svg[:80]
    assert "<script" not in svg and "data-linnet-font" not in svg
    assert "data-linnet-interactive" in svg
    return svg


model = fk.Model.standard_model()
request = model.process(["g", "g"], ["H", "g"]).amplitude_request(
    loops=1, orders={"QCD": 3}, topology=fk.diagram.TopologyRules.amputated())
discovered = request.generate()
routed = discovered.route(name_prefix="D")
"##;

    fn run(source: &str) {
        run_with(source, |_, _| {});
    }

    /// The scripts replace modules in the shared `sys.modules`; one runs at a time.
    static INTERPRETER: Mutex<()> = Mutex::new(());

    fn run_with(source: &str, check: impl FnOnce(Python<'_>, &Bound<'_, PyDict>)) {
        let _turn = INTERPRETER
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        Python::initialize();
        Python::attach(|py| {
            let module = PyModule::new(py, "symbolica.community.hepkit").unwrap();
            crate::initialize_feynkit(&module).unwrap();
            let locals = PyDict::new(py);
            locals.set_item("fk", &module).unwrap();
            let restore = CString::new(
                r#"
import sys
for _name, _saved in list(_SAVED_MODULES.items()):
    if _saved is _SAVED_MODULES:
        sys.modules.pop(_name, None)
    else:
        sys.modules[_name] = _saved
"#,
            )
            .unwrap();
            let mut failed = false;
            for code in [SETUP, source] {
                let code = CString::new(code).unwrap();
                let locals: &Bound<'_, PyDict> = &locals;
                if let Err(error) = py.run(&code, Some(locals), Some(locals)) {
                    error.print(py);
                    failed = true;
                    break;
                }
            }
            let check_result = if !failed {
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| check(py, &locals)))
            } else {
                Ok(())
            };
            if locals.contains("_SAVED_MODULES").unwrap_or(false) {
                let _ = py.run(&restore, Some(&locals), Some(&locals));
            }
            assert!(!failed, "explorer script failed");
            if let Err(payload) = check_result {
                std::panic::resume_unwind(payload);
            }
        });
    }

    #[test]
    fn discoveries_group_sort_page_and_search_by_skeleton() {
        run(r##"
browser = Browser(discovered)
view = browser.view
assert view["title"] == "DiagramSet" and view["completed"] is True
assert view["counts"][0] == f"{len(discovered):,} diagrams"
assert view["counts"][1] == f"{len(discovered.skeletons)} topologies"
assert view["counts"][2] == "1 loop"
first = view["list"]["rows"][0]
assert len(view["list"]["rows"]) <= 8 and first["active"] and first["fraction"] == 1.0
assert first["thumbnail"].startswith("<svg") and "<a " not in first["thumbnail"]
assert first["compact_meta"] and view["list"]["total"] == len(discovered.skeletons)
assert view["list"]["position"] == 0 and view["list"]["prev_group"] is None
assert view["list"]["next_group"] == view["list"]["rows"][1]["group"]
assert view["list"]["active_group"]["label"] == first["label"]

# The default stage is the untyped wireframe of the most frequently dressed skeleton.
assert view["selection"]["title"] == first["label"] + " · untyped wireframe"
assert view["drawer"]["wireframe"] is True
drawing(view["selection"])
assert eval(view["selection"]["selector"], {"diagrams": discovered}).loops == 1

# Groups partition the collection in exact agreement with the Python skeletons.
expected = {}
for diagram in discovered:
    expected[diagram.skeleton.id] = expected.get(diagram.skeleton.id, 0) + 1
expected = {f"S{i}": str(expected[s.id]) for i, s in enumerate(discovered.skeletons)}
rows = browser.walk()
assert dict(rows) == expected and len(rows) == len(expected)
assert [int(count) for _, count in rows] == sorted(map(int, expected.values()), reverse=True)
by_index = browser.ask("sort", sort="index")["list"]
assert by_index["page"] == 0 and by_index["rows"][0]["label"] == "S0"
assert [label for label, _ in browser.walk()] == list(expected)
browser.ask("sort", sort="aut")
orders = [discovered.skeletons[int(label[1:])].automorphisms for label, _ in browser.walk()]
assert orders == sorted(orders, reverse=True)

# An index jumps to its skeleton, page and chip without hiding the rest.
last = len(discovered) - 1
view = browser.ask("search", query=f"#{last}")
assert view["selection"]["diagram"] == last
assert view["selection"]["selector"] == f"diagrams[{last}]"
assert view["query"] == {"notice": None, "matched": None}
assert view["list"]["range"].endswith(f"of {len(expected)}")
row = next(row for row in view["list"]["rows"] if row["active"])
assert discovered.skeletons[int(row["label"][1:])].id == discovered[last].skeleton.id
assert [chip["diagram"] for chip in view["drawer"]["chips"] if chip["active"]] == [last]
dressed = drawing(view["selection"])

# The mounted drawing is not sent twice; returning to it later sends it again.
key = view["selection"]["key"]
assert browser.ask("momenta", stage=key)["selection"]["svg"] is None
assert browser.ask("momenta", stage=None)["selection"]["svg"] == dressed
view = browser.ask("diagram", diagram="wireframe")
assert view["selection"]["diagram"] is None and view["drawer"]["wireframe"] is True
assert drawing(view["selection"]) != dressed

for query in ("S1", "#S1", "s1"):
    view = browser.ask("search", query=query)
    assert view["selection"]["title"].startswith("S1 "), query
    assert view["selection"]["selector"] == "diagrams.skeletons[1]"

# Particles match internal lines only, in either orientation.
def carries(diagram, name):
    antiparticle = model.particle(name).antiparticle.name
    return any(edge.particle.name in (name, antiparticle)
        and type(edge.source) is type(edge.sink) is int for edge in diagram.edges)

for name in ("t", "t~", "g"):
    count = sum(carries(diagram, name) for diagram in discovered)
    view = browser.ask("search", query=name)
    assert count and view["query"]["matched"].startswith(f"{count} "), (name, count, view["query"])
    assert sum(int(total) for _, total in browser.walk()) == count

# A target that the other terms exclude is reported rather than silently replaced.
plain = next(index for index, diagram in enumerate(discovered) if not carries(diagram, "t"))
view = browser.ask("search", query=f"t #{plain}")
assert view["query"]["notice"] == f"#{plain} does not match the active filter", view["query"]
assert view["selection"]["diagram"] != plain
view = browser.ask("search", query="a")
assert view["selection"] is None and view["list"]["rows"] == []
assert "No internal a line" in view["query"]["notice"]

for query, holds in {
    "aut>=2": lambda aut: aut >= 2, "aut=1": lambda aut: aut == 1, "aut<2": lambda aut: aut < 2,
}.items():
    view = browser.ask("search", query=query)
    count = sum(holds(diagram.aut) for diagram in discovered)
    assert view["query"]["matched"].startswith(f"{count} "), (query, view["query"])
both = sum(carries(diagram, "g") and diagram.aut >= 2 for diagram in discovered)
assert browser.ask("search", query="g aut>=2")["query"]["matched"].startswith(f"{both} ")
for query in ("#999999", "S999", "#S999", "#x", "<img src=x>", "aut>=x"):
    view = browser.ask("search", query=query)
    assert view["selection"] is None and view["query"]["notice"], query
view = browser.ask("search", query="")
assert view["query"] == {"notice": None, "matched": None} and view["selection"]
"##);
    }

    #[test]
    fn dressings_filter_and_page_within_one_skeleton() {
        run(r##"
browser = Browser(discovered)
drawer = browser.view["drawer"]
counts = {entry["label"]: int(entry["count"]) for entry in drawer["filters"]}
assert drawer["filters"][0]["active"] and drawer["filters"][0]["label"] == "All"
assert len(drawer["filters"]) <= 7 and len(drawer["chips"]) <= 6
seen = []
for page in range(drawer["pages"]):
    seen += [chip["diagram"] for chip in browser.ask("chips", chips=page)["drawer"]["chips"]]
assert len(seen) == counts["All"] == len(set(seen))
assert all(chip["label"].startswith("#") and chip["detail"] for chip in drawer["chips"])

selected = browser.ask("diagram", diagram=seen[-1])
assert selected["drawer"]["page"] == drawer["pages"] - 1
flavour = drawer["filters"][1]
view = browser.ask("flavour", flavour=flavour["flavour"])
assert view["drawer"]["range"].endswith(f"of {flavour['count']}")
assert view["selection"]["diagram"] == seen[-1], "filtering keeps the drawing on stage"
other = next(row for row in view["list"]["rows"] if not row["active"])
view = browser.ask("group", group=other["group"])
assert view["selection"]["diagram"] is None and view["drawer"]["filters"][0]["active"]
"##);
    }

    #[test]
    fn routed_sets_show_signed_weights_momenta_and_names() {
        run(r##"
browser = Browser(routed)
view = browser.view
selection = view["selection"]
assert view["title"] == "RoutedSet" and selection["momenta"] is True
index = selection["diagram"]
diagram = routed[index]
assert selection["title"] == diagram.name and selection["selector"] == f"routed[{index}]"
sign = "−" if diagram.sign < 0 else "+"
weight = f"{sign}{diagram.multiplicity}"
if diagram.automorphism_order > 1:
    weight += f"/{diagram.automorphism_order}"
assert selection["weight"] == weight
carriers = diagram.loop_momentum_basis.loop_edges
assert f"LMB {list(carriers)}" in selection["pills"], selection["pills"]
assert f"ID {diagram.id[:12]}…" in selection["pills"]
svg = drawing(selection)
assert "<mi>k</mi>" in svg and "#ffd166" in svg
assert "<mi>k</mi>" not in drawing(browser.ask("momenta", momenta=False)["selection"])
assert view["drawer"]["chips"][0]["detail"].startswith(("+", "−"))

name = routed[len(routed) - 1].name
view = browser.ask("search", query=name)
assert view["selection"]["title"] == name and view["query"]["matched"] is None
view = browser.ask("search", query=name[:-1].lower())
count = sum(diagram.name.startswith(name[:-1]) for diagram in routed)
assert view["query"]["matched"].startswith(f"{count} ")
view = browser.ask("diagram", diagram="wireframe")
assert view["selection"]["momenta"] is None and view["selection"]["weight"] is None
# Routed sets keep no skeleton objects: the wireframe offers no expression to copy.
assert view["selection"]["selector"] is None
assert view["selection"]["badge"]["label"] == "Topology " + view["selection"]["title"].split(" ")[0]
drawing(view["selection"])

# An exact name is found before a row of the same spelling; `#` addresses the row.
named = discovered.route(name_prefix="S")
alias = named[1].name
assert alias[0] == "S" and int(alias[1:]) == 1, alias
aliases = Browser(named)
view = aliases.ask("search", query=alias)
assert view["selection"]["diagram"] == 1 and view["selection"]["title"] == alias
view = aliases.ask("search", query="#S1")
assert next(row for row in view["list"]["rows"] if row["active"])["label"] == "S1"
assert view["query"]["notice"] is None

# A selection keeps the skeleton numbers of the discoveries it came from.
chosen = routed.select(fk.diagram.Selection(select=[name]))
view = Browser(chosen).view
assert view["counts"][0] == "1 diagram" and view["selection"]["title"] == name
number = int(view["list"]["rows"][0]["label"][1:])
assert discovered.skeletons[number].id == discovered[len(routed) - 1].skeleton.id

unnamed = Browser(discovered.route()).view["selection"]
assert unnamed["title"] == f"#{unnamed['diagram']}"
"##);
    }

    #[test]
    fn constructed_stages_keep_their_previews_and_evaluate_single_terms() {
        run(r##"
built = routed.apply_feynman_rules()
browser = Browser(built)
view = browser.view
assert view["title"] == "FeynmanDiagramSet" and view["selection"]["contribution"] is False
assert view["selection"]["integrand"] is True and view["selection"]["momenta"] is True
assert view["selection"]["propagator_count"] > 0
built_idx = view["selection"]["diagram"]
built_diag = built[built_idx]
assert f"LMB {list(built_diag.loop_momentum_basis.loop_edges)}" in view["selection"]["pills"]
assert f"ID {built_diag.id[:12]}…" in view["selection"]["pills"]
assert any(p.endswith((" prop", " props")) for p in view["selection"]["pills"]), view["selection"]["pills"]
assert view["list"]["rows"][0]["label"].startswith("S") and view["drawer"]["wireframe"] is False
assert view["selection"]["selector"] == f"built[{built_idx}]"
assert "<mi>k</mi>" in drawing(view["selection"])

# Integrand payload is evaluated lazily on demand for FeynmanDiagramSet only.
assert browser.widget.latest_reply("integrand") is None
browser.widget.callback(browser.widget, {
    "action": "integrand", "client": "test", "id": 3, "diagram": built_idx}, [])
integrand_reply = browser.widget.latest_reply("integrand")
assert integrand_reply["id"] == 3 and "error" not in integrand_reply, integrand_reply
payload = integrand_reply["payload"]
assert payload["numerator_error"] is None and "data-spenso-math" in payload["numerator_html"]
assert "<style" not in payload["numerator_html"] and "<script" not in payload["numerator_html"]
assert len(payload["propagators"]) == view["selection"]["propagator_count"]
assert sum(1 for prop in payload["propagators"] if prop["in_lmb"]) == 1
assert any(item["label"] == "Overall factor" for item in payload["factors"])
assert any(item["label"] == "Diagram ID" and item["value"] == built_diag.id for item in payload["factors"])
for bad in (len(built), -1, "0", True):
    browser.widget.callback(browser.widget, {
        "action": "integrand", "client": "test", "id": 4, "diagram": bad}, [])
    assert browser.widget.latest_reply("integrand")["error"], bad

# Small tree-level set (<= 4 topologies) keeps 1-col grid metadata and 0-loop integrand.
qed = fk.Model.qed()
ee_aa = qed.process(["e-", "e+"], ["a", "a"]).generate_diagrams(loops=0, orders={"QED": 2}, name_prefix="D")
qed_browser = Browser(ee_aa)
qed_view = qed_browser.view
assert qed_view["list"]["total"] == 2 and qed_view["selection"]["momenta"] is True
assert "LMB tree" in qed_view["selection"]["pills"]
assert "1 prop" in qed_view["selection"]["pills"]
assert qed_view["selection"]["propagator_count"] == 1
qed_browser.widget.callback(qed_browser.widget, {
    "action": "integrand", "client": "test", "id": 1, "diagram": 0}, [])
qed_int = qed_browser.widget.latest_reply("integrand")["payload"]
assert qed_int["numerator_error"] is None and len(qed_int["propagators"]) == 1
assert qed_int["propagators"][0]["loops"] == [] and any(qed_int["propagators"][0]["externals"])

for index in (0, 40):
    weight = browser.ask("search", query=f"#{index}")["selection"]["weight"]
    factor = str(built[index].overall_factor_expression(evaluate=True))
    assert weight in (f"+{factor}", factor.replace("-", "−")), (weight, factor)
assert "DiagramView" in browser.bundle["text/plain"]
assert "feynkit-collection" in browser.bundle["text/html"]
plain = {"text/plain": "DiagramView(awaiting browser measurement)"}
assert built._repr_mimebundle_(include=["text/plain"]) == plain

# Grouping releases the skeletons, so rows fall back to counts of the diagrams themselves.
grouped = built.group(fk.diagram.Grouping("identical"))
browser = Browser(grouped)
assert browser.view["drawer"]["wireframe"] is None
thumbnail = browser.view["list"]["rows"][0]["thumbnail"]
assert thumbnail.startswith("<svg")
# Thumbnails inline beside other diagrams, so they carry no theme rules.
assert "<style" not in thumbnail and "feynkit-diagram-svg" not in thumbnail, thumbnail
assert sum(int(count) for _, count in browser.walk()) == len(grouped)
assert browser.view["list"]["noun"] == "shapes"

amplitude = built.to_amplitude()
browser = Browser(amplitude)
view = browser.view
assert view["title"] == "Amplitude" and view["selection"]["contribution"] is True
assert view["selection"]["integrand"] is False and view["selection"]["momenta"] is False
assert any(p.startswith("LMB ") for p in view["selection"]["pills"])
assert any(p.startswith("ID ") for p in view["selection"]["pills"])
browser.widget.callback(browser.widget, {
    "action": "integrand", "client": "test", "id": 1, "diagram": 0}, [])
assert browser.widget.latest_reply("integrand")["error"]
# Connectivity alone recovers the six skeletons of this process.
assert view["counts"][1] == f"{len(discovered.skeletons)} shapes", view["counts"]
assert "DiagramView" in browser.bundle["text/plain"]
assert amplitude._repr_mimebundle_(include=["text/plain"]) == plain
assert not hasattr(amplitude, "_repr_html_")
last = len(amplitude.diagrams) - 1
view = browser.ask("search", query=f"#{last}")
assert view["selection"]["diagram"] == last and view["selection"]["weight_title"] is None
assert view["selection"]["selector"] == f"amplitude.term({last})"
assert eval(view["selection"]["selector"], {"amplitude": amplitude}) is not None
drawing(view["selection"])
assert str(amplitude.term(-1)) == str(amplitude.term(last))
for index in (last + 1, -last - 2):
    try:
        amplitude.term(index)
    except IndexError:
        pass
    else:
        raise AssertionError(index)

# A term is its own request, and only the requested one is evaluated.
assert browser.widget.latest_reply("term") is None
browser.widget.callback(browser.widget, {
    "action": "term", "client": "test", "id": 7, "diagram": last}, [])
term = browser.widget.latest_reply("term")
html = term["payload"]["html"]
assert term["id"] == 7 and "data-spenso-math" in html, term
assert "<style" not in html and "<script" not in html
for diagram in (len(amplitude.diagrams), "0"):
    browser.widget.callback(browser.widget, {
        "action": "term", "client": "test", "id": 1, "diagram": diagram}, [])
    assert browser.widget.latest_reply("term")["error"]
# Replies are addressed messages: a term never resends the view, nor a view the term.
assert [message["channel"] for message in browser.widget.sent[-3:]] == ["term"] * 3
browser.ask("page", page=0)
assert browser.widget.sent[-1]["channel"] == "view" and "html" not in browser.widget.sent[-1]

# An adjoint is named as such, and its badge shows the factor of its source diagram.
adjoint = Browser(amplitude.conjugate()).view
assert adjoint["title"] == "Conjugate amplitude"
assert adjoint["selection"]["weight"].startswith("source factor "), adjoint["selection"]
assert adjoint["selection"]["weight_title"]
assert all(chip["detail"][0] not in "+−" for chip in adjoint["drawer"]["chips"])
browser.widget.close()
assert browser.widget.callback is None
"##);
    }

    #[test]
    fn browsing_an_amplitude_constructs_only_the_requested_term() {
        run_with(
            r#"
amplitude = routed.apply_feynman_rules().to_amplitude()
# Text alone constructs no preview term.
assert "DiagramView" in amplitude._repr_mimebundle_(include=["text/plain"])["text/plain"]
"#,
            |py, locals| {
                let amplitude = locals.get_item("amplitude").unwrap().unwrap();
                let amplitude = amplitude.cast::<PyAmplitude>().unwrap().get().inner.clone();
                let materialized = |count: usize| {
                    let state = format!("{amplitude:?}");
                    assert!(
                        state.contains(&format!("materialized: {count},")),
                        "{state}"
                    );
                };
                assert!(amplitude.diagrams().len() > 6);
                materialized(1);
                let model = amplitude.diagrams()[0].model_arc();
                let collection = Collection::new(Source::Amplitude(amplitude.clone()), model);
                for event in [Event::Open, Event::Search, Event::Sort] {
                    let request = Request {
                        event,
                        query: "#5".to_owned(),
                        ..Request::default()
                    };
                    collection.respond(py, &request).unwrap();
                }
                materialized(1);
                // Browsing contributions retains none of their operators.
                let term = collection.term(py, 5).unwrap();
                assert!(term.contains("data-spenso-math"));
                materialized(1);
                assert_eq!(collection.term(py, 5).unwrap(), term);
                assert!(collection.term(py, 0).unwrap().contains("data-spenso-math"));
                materialized(1);
            },
        );
    }

    #[test]
    fn marimo_comm_explorer_works_without_anywidget() {
        run(r##"
import sys
import types
from unittest.mock import patch

sent = []
lifecycle = []
wrapped = []

class FakeComm:
    def __init__(self, comm_id, comm_manager, target_name, data, buffers):
        self.comm_id = comm_id
        self.closed = False
        self.opened = (target_name, data)
        self._cb = None
    def on_msg(self, cb):
        self._cb = cb
    def send(self, data=None, buffers=None):
        sent.append((data, buffers))
    def close(self):
        self.closed = True

class FakeLifecycleItem:
    def __init__(self, comm):
        self.comm = comm

class FakeContextNotInitialized(Exception):
    pass

marimo_mod = types.ModuleType("marimo")
def fake_ui_anywidget(widget):
    wrapped.append(widget)
    return types.SimpleNamespace(_mime_=lambda: ("text/html", f"<marimo-anywidget id='{widget._model_id}'/>"))
marimo_mod.ui = types.SimpleNamespace(anywidget=fake_ui_anywidget)

comm_mod = types.ModuleType("marimo._plugins.ui._impl.comm")
comm_mod.MarimoComm = FakeComm
init_mod = types.ModuleType("marimo._plugins.ui._impl.anywidget.init")
init_mod.WIDGET_COMM_MANAGER = object()
init_mod.CommLifecycleItem = FakeLifecycleItem
ctx_mod = types.ModuleType("marimo._runtime.context")
ctx_mod.ContextNotInitializedError = FakeContextNotInitialized
ctx_mod.get_context = lambda: types.SimpleNamespace(
    cell_lifecycle_registry=types.SimpleNamespace(add=lifecycle.append)
)

patched = {
    "anywidget": None,
    "ipywidgets": None,
    "IPython": None,
    "traitlets": None,
    "marimo": marimo_mod,
    "marimo._plugins": types.ModuleType("marimo._plugins"),
    "marimo._plugins.ui": types.ModuleType("marimo._plugins.ui"),
    "marimo._plugins.ui._impl": types.ModuleType("marimo._plugins.ui._impl"),
    "marimo._plugins.ui._impl.comm": comm_mod,
    "marimo._plugins.ui._impl.anywidget": types.ModuleType("marimo._plugins.ui._impl.anywidget"),
    "marimo._plugins.ui._impl.anywidget.init": init_mod,
    "marimo._runtime": types.ModuleType("marimo._runtime"),
    "marimo._runtime.context": ctx_mod,
}
with patch.dict(sys.modules, patched):
    mime = routed._mime_()
    assert mime[0] == "text/html" and "marimo-anywidget" in mime[1]
    assert len(wrapped) == 1 and len(lifecycle) == 1
    w = wrapped[0]
    assert w.initial["title"] == "RoutedSet"
    # Styles travel inside _esm so Shadow-DOM hosts cannot race or strip them on ModelClose.
    assert "const STYLES =" in w._esm and ".fkx-stage" in w._esm and "data-fkx-css" in w._esm
    assert "_css" not in w.comm.opened[1]["state"]
    w.comm._cb({"content": {"data": {"method": "custom", "content": {"action": "view", "id": 1, "client": "c1", "event": "search", "query": "D0"}}}, "buffers": []})
    assert sent[-1][0]["method"] == "custom"
    assert sent[-1][0]["content"]["payload"]["selection"]["diagram"] == 0
    w.close()
    assert w.comm.closed is True
"##);
    }

    #[test]
    fn static_summaries_are_deterministic_and_need_no_widget() {
        run(r##"
# Without anywidget or Marimo comm, only the static card remains.
with Unavailable("anywidget", "marimo"):
    for collection, title in ((discovered, "DiagramSet"), (routed, "RoutedSet")):
        html = collection._repr_html_()
        assert html == collection._repr_html_()
        assert title in html and "completed" in html and f">{len(collection)}<" in html
        assert "<script" not in html and html.count("fkx-thumb\"><svg") == min(len(discovered.skeletons), 8)
        bundle = collection._repr_mimebundle_()
        assert set(bundle) == {"text/plain", "text/html"} and bundle["text/html"] == html
        assert collection._repr_mimebundle_(include=["text/plain"]) == {"text/plain": repr(collection)}
        assert "text/html" not in collection._repr_mimebundle_(exclude=["text/html"])
        assert collection._mime_() == ("text/html", html)
        gallery = collection.render(max_diagrams=2).to_html()
        assert gallery.count("data-feynkit-drawing") >= 2
        assert f"Showing 2 of {len(collection)} diagrams" in gallery

    empty = routed.select(fk.diagram.Selection(select=[]))
    assert "No diagrams retained." in empty._repr_html_()
    assert "No diagrams retained." in empty.render().to_html()
    assert empty._mime_()[0] == "text/html"
"##);
    }

    #[test]
    fn staged_objects_draw_before_any_numerator_exists() {
        run(r##"
import xml.etree.ElementTree as ElementTree

# Static exports outline labels when Typst is installed; these checks read MathML.
with Unavailable("typst"):
    diagram = discovered[0]
    skeleton = diagram.skeleton
    geometry = routed[0]
    for item, kind in (
        (skeleton, "Skeleton"), (diagram, "PreparedDiagram"), (geometry, "SignedRoutedDiagram"),
    ):
        svg = item.render().to_svg()
        ElementTree.fromstring(svg)
        assert svg == item.render().to_svg()
        bundle = item._repr_mimebundle_(include=["text/plain", "text/html"])
        assert "DiagramView" in bundle["text/plain"] and "<svg" in bundle["text/html"]
        assert kind in item._repr_html_()
    assert "Skeleton" in skeleton.render().to_html()
    assert "PreparedDiagram" in diagram.render().to_html()
    html = geometry.render().to_html()
    assert geometry.name in html and geometry.id[:12] in html and "Loop basis" in html

    # Wireframes label their legs by the same physical particles as the dressings.
    for item in discovered.skeletons:
        dressing = next(diagram for diagram in discovered if diagram.skeleton.id == item.id)
        names = {leg.particle.name for _, leg, _ in dressing.legs}
        assert all(f">{name}<" in item.render().to_svg() for name in names), names

    # Style follows the shared settings; momenta exist only after routing.
    plain = fk.diagram.DiagramStyle(show_particle=False, show_momentum=False, momentum_arrows=False)
    for item in (skeleton, diagram, geometry):
        assert "<mi>k</mi>" not in item.render(style=plain).to_svg()
    assert "<mi>k</mi>" in geometry.render().to_svg()
    indexed = fk.diagram.DiagramStyle(show_edge_index=True, show_node_index=True)
    for item in (skeleton, diagram, geometry):
        svg = item.render(style=indexed).to_svg()
        assert '<mi mathvariant="normal">v</mi>' in svg and '<mi mathvariant="normal">e</mi>' in svg
"##);
    }

    #[test]
    fn comparisons_cover_every_written_relation() {
        for (text, holds) in [
            ("=2", [false, true, false]),
            ("==2", [false, true, false]),
            (">=2", [false, true, true]),
            ("<=2", [true, true, false]),
            (">2", [false, false, true]),
            ("<2", [true, false, false]),
        ] {
            let (comparison, bound) = Comparison::parse(text).unwrap();
            assert_eq!([1, 2, 3].map(|value| comparison.holds(value, bound)), holds);
        }
        for text in ["", "2", ">=", ">=x", "=-1"] {
            assert!(Comparison::parse(text).is_none(), "{text}");
        }
    }

    #[test]
    fn counts_and_ranges_are_exact() {
        assert_eq!(
            [0, 999, 1_000, 85_446, 1_234_567].map(thousands),
            ["0", "999", "1,000", "85,446", "1,234,567"]
        );
        assert_eq!(range(0, 5, 1_392), "1–5 of 1,392");
        assert_eq!(range(278, 5, 1_392), "1,391–1,392 of 1,392");
        assert_eq!(range(0, 5, 0), "0 of 0");
        assert_eq!(shortened("ünïcode", 3), "ünï…");
        assert_eq!(shortened("abc", 3), "abc");
    }

    #[test]
    fn mounted_markup_loses_scripts_and_targets_in_any_case() {
        assert_eq!(
            without_scripts("<svg><script><![CDATA[a<b]]></script><g/></svg>"),
            "<svg><g/></svg>"
        );
        assert_eq!(
            without_scripts("<p>é<SCRIPT>x</SCRIPT><Script type=\"m\">y</sCrIpT>ü</p>"),
            "<p>éü</p>"
        );
        assert_eq!(without_scripts("<scripts/><script\r>"), "<scripts/>");
        assert_eq!(
            without_elements(
                "<a href=\"#n\"><g/></a><animate/><A\nhref=\"#m\"></A><b/>",
                "a"
            ),
            "<animate/><b/>"
        );
    }

    /// The browser sanitizer keeps half-edge leaders pointer-transparent: it
    /// allows their `pointer-events` attribute, and `themed_svg`'s scoped rule
    /// restating it passes its stylesheet scoping.
    #[test]
    fn sanitized_half_edge_leaders_stay_pointer_transparent() {
        let script = include_str!("explorer.js");
        let start = script.find("const ALLOWED_ATTRS = new Set([").unwrap();
        let allowed = &script[start..start + script[start..].find("]);").unwrap()];
        assert!(allowed.contains("'pointer-events'"));
        // `SCOPED_SELECTOR` accepts selectors opening with the themed class.
        assert!(script.contains(
            r"const SCOPED_SELECTOR =
  /^(?:\.feynkit-diagram-svg(?=$|[\s.:\[>~+])"
        ));
        let themed = display::themed_svg(
            r#"<svg viewBox="0 0 1 1"><g class="linnet-half-edge-leader" pointer-events="none"/></svg>"#
                .to_owned(),
        );
        assert!(
            themed.contains(".feynkit-diagram-svg .linnet-half-edge-leader{pointer-events:none}")
        );
    }

    /// A root joined to A and B, with two more edges: parallel A–B edges, or one loop
    /// at each of A and B. Every vertex has the same degree in both, so colour
    /// refinement cannot separate them; the exact comparison must.
    #[test]
    fn equal_fingerprints_of_different_topologies_stay_apart() {
        let link = |source, sink| Link {
            ends: [Some(source), Some(sink)],
            external: None,
        };
        let leg = |vertex, label| Link {
            ends: [Some(vertex), None],
            external: Some(label),
        };
        let [root, a, b] = [0, 1, 2];
        let topology = |links: [Link; 6]| Topology::new(3, &links);
        let frame = || [leg(root, 0), leg(root, 1), link(root, a), link(root, b)];
        let [l0, l1, l2, l3] = frame();
        let parallel = topology([l0, l1, l2, l3, link(a, b), link(b, a)]);
        let [l0, l1, l2, l3] = frame();
        let loops = topology([l0, l1, l2, l3, link(a, a), link(b, b)]);
        assert_eq!(parallel.fingerprint, loops.fingerprint);
        assert!(!parallel.isomorphic(&loops) && !loops.isomorphic(&parallel));
        assert!(parallel.isomorphic(&parallel) && loops.isomorphic(&loops));

        // Relabelled vertices and reversed edges describe the same diagram.
        let relabelled = topology([
            leg(2, 1),
            leg(2, 0),
            link(0, 2),
            link(2, 1),
            link(1, 0),
            link(0, 1),
        ]);
        assert!(relabelled.isomorphic(&parallel));
        // External labels are part of the topology.
        let swapped = topology([
            leg(root, 0),
            leg(a, 1),
            link(root, a),
            link(root, b),
            link(a, b),
            link(b, a),
        ]);
        assert!(!swapped.isomorphic(&parallel));
    }

    /// The stage replaces two document lookups in the shared script. If either line
    /// changes there, widgets in shadow roots would silently lose their controls.
    #[test]
    fn drawing_controls_are_confined_to_the_stage() {
        let controls = stage_controls();
        assert_eq!(controls.matches("linnetStage.").count(), 2);
        assert!(!controls.contains("document.querySelectorAll('svg"));
        assert!(!controls.contains("document.styleSheets"));
    }

    /// Both widget adapters embed styles in `_esm` and preserve a static snapshot on
    /// `dispose()` when the host keeps the element visible after `ModelClose`.
    #[test]
    fn explorer_widget_owns_styles_and_preserves_connected_dispose_snapshot() {
        run(r##"
browser = Browser(routed)
esm = browser.widget._esm
assert "const STYLES =" in esm and ".fkx-stage" in esm
assert "data-fkx-css" in esm
assert "live.cloneNode(true)" in esm and "this.root.isConnected" in esm
# Contribution disables nested [data-spenso-math] scrolling so there is at most one scrollbar.
assert ".fkx .fkx-term [data-spenso-math]:not(math)" in esm
assert "overflow:visible; max-width:none" in esm
# Thumbnails clip overflow and keep transparent, bounded sizing against host svg[width$="pt"] rules.
assert ".fkx-thumb" in esm and "overflow:hidden" in esm
assert ".fkx .fkx-tile .fkx-thumb > svg" in esm
assert "height:100%; max-width:100%; max-height:100%; margin:0; padding:0; background:transparent" in esm
assert ".fkx .fkx-detail .fkx-stage > svg" in esm
"##);
    }

    #[test]
    fn explorer_widget_exposes_selected_diagram_value() {
        run(r##"
import sys
import types
from unittest.mock import patch

built = routed.apply_feynman_rules()
amplitude = built.to_amplitude()

# 1. AnyWidget path (Jupyter): .value / .selected track selected_index on all stages.
with Unavailable("marimo"):
    w_built = built.widget()
    assert w_built.selected_index == w_built.initial["selection"]["diagram"]
    assert w_built.value.name == built[w_built.selected_index].name
    assert w_built.selected.name == w_built.value.name

    w_zero = built.widget(selected=0)
    assert w_zero.selected_index == 0 and w_zero.value.name == built[0].name
    w_last = built.widget(selected=-1)
    assert w_last.selected_index == len(built) - 1
    assert w_last.value.name == built[-1].name
    # Mutating the synced selection trait updates .value immediately.
    w_zero.selected_index = 2
    assert w_zero.value.name == built[2].name
    w_zero.selected_index = None
    assert w_zero.value is None

    w_routed = routed.widget(selected=1)
    assert w_routed.selected_index == 1 and w_routed.value.name == routed[1].name

    # DiagramSet opens on an untyped wireframe by default (.value is None), or a dressing when selected.
    w_disc_default = discovered.widget()
    assert w_disc_default.selected_index is None and w_disc_default.value is None
    w_disc_pick = discovered.widget(selected=0)
    assert w_disc_pick.selected_index == 0 and w_disc_pick.value.loops == 1

    w_amp = amplitude.widget(selected=0)
    assert w_amp.selected_index == 0 and w_amp.value.name == amplitude.diagrams[0].name

    # Empty collections still create a valid widget with value=None.
    empty = routed.select(fk.diagram.Selection(select=[]))
    w_empty = empty.widget()
    assert w_empty.selected_index is None and w_empty.value is None

    # Invalid selected arguments fail with TypeError / IndexError (including huge ints).
    for bad, exc in (
        (True, TypeError),
        (len(built), IndexError),
        (-len(built) - 1, IndexError),
        (10**100, IndexError),
        (-(10**100), IndexError),
    ):
        try:
            built.widget(selected=bad)
        except exc:
            pass
        else:
            raise AssertionError((bad, exc))

    # Out-of-range or huge selected_index on an AnyWidget safely returns value=None.
    w_zero.selected_index = 10**100
    assert w_zero.value is None
    w_zero.selected_index = len(built)
    assert w_zero.value is None

# Without marimo or anywidget, widget() raises ImportError.
with Unavailable("marimo", "anywidget"):
    try:
        built.widget()
    except ImportError:
        pass
    else:
        raise AssertionError("expected ImportError without marimo/anywidget")

# 2. MarimoComm path (no anywidget): reactive UIElement subclass whose .value tracks updates.
class FakeComm:
    def __init__(self, comm_id, comm_manager, target_name, data, buffers):
        self.comm_id = comm_id
        self.opened = data
        self._cb = None
    def on_msg(self, cb):
        self._cb = cb
    def send(self, data=None, buffers=None):
        pass
    def close(self):
        pass

class FakeMarimoAnyWidget:
    def __init__(self, widget):
        self.widget = widget
    def _convert_value(self, value):
        self.widget.set_state(value)
        return value
    @property
    def value(self):
        return self.widget.get_state()
    def __getattr__(self, name):
        return getattr(self.widget, name)

marimo_mod = types.ModuleType("marimo")
marimo_mod.ui = types.SimpleNamespace(anywidget=FakeMarimoAnyWidget)
comm_mod = types.ModuleType("marimo._plugins.ui._impl.comm")
comm_mod.MarimoComm = FakeComm
init_mod = types.ModuleType("marimo._plugins.ui._impl.anywidget.init")
init_mod.WIDGET_COMM_MANAGER = object()
init_mod.CommLifecycleItem = lambda comm: comm
ctx_mod = types.ModuleType("marimo._runtime.context")
ctx_mod.ContextNotInitializedError = RuntimeError
ctx_mod.get_context = lambda: types.SimpleNamespace(
    cell_lifecycle_registry=types.SimpleNamespace(add=lambda item: None)
)
patched = {
    "anywidget": None, "ipywidgets": None, "IPython": None, "traitlets": None,
    "marimo": marimo_mod,
    "marimo._plugins": types.ModuleType("marimo._plugins"),
    "marimo._plugins.ui": types.ModuleType("marimo._plugins.ui"),
    "marimo._plugins.ui._impl": types.ModuleType("marimo._plugins.ui._impl"),
    "marimo._plugins.ui._impl.comm": comm_mod,
    "marimo._plugins.ui._impl.anywidget": types.ModuleType("marimo._plugins.ui._impl.anywidget"),
    "marimo._plugins.ui._impl.anywidget.init": init_mod,
    "marimo._runtime": types.ModuleType("marimo._runtime"),
    "marimo._runtime.context": ctx_mod,
}
with patch.dict(sys.modules, patched):
    ui = built.widget(selected=0)
    assert ui.selected_index == 0 and ui.value.name == built[0].name
    assert ui.get_state()["selected_index"] == 0
    assert "initial" not in ui.get_state()
    # Frontend update message switches .value reactively and rejects invalid types.
    converted = ui._convert_value({"selected_index": 3, "selected_group": 0, "selected_name": built[3].name})
    assert converted.name == built[3].name and ui.value.name == built[3].name
    assert ui.selected_index == 3 and ui.selected_name == built[3].name
    ui._convert_value({"selected_index": None, "selected_group": 0, "selected_name": None})
    assert ui.value is None and ui.selected_index is None
    # Malformed or out-of-range frontend state cannot inject bool, negative, or huge indices.
    ui._convert_value({"selected_index": True, "selected_group": -5, "selected_name": 123})
    assert ui.value is None and ui.selected_index is None and ui.selected_group is None and ui.selected_name is None
    ui._convert_value({"selected_index": len(built), "selected_group": 0, "selected_name": "bad"})
    assert ui.value is None and ui.selected_index is None
    ui._convert_value({"selected_index": 10**100, "selected_group": 0, "selected_name": "huge"})
    assert ui.value is None and ui.selected_index is None
    ui.close()
    assert ui.value is None

# 3. Inactive Marimo + installed anywidget (Jupyter): returns AnyWidget, NOT Marimo UIElement.
inactive_marimo = types.ModuleType("marimo")
inactive_marimo.running_in_notebook = lambda: False
inactive_marimo.ui = types.SimpleNamespace(anywidget=FakeMarimoAnyWidget)
inactive_ctx = types.ModuleType("marimo._runtime.context")
inactive_ctx.ContextNotInitializedError = RuntimeError
def _raise_inactive():
    raise RuntimeError("no active context")
inactive_ctx.get_context = _raise_inactive
with patch.dict(sys.modules, {
    **patched,
    "anywidget": sys.modules["anywidget"],
    "traitlets": sys.modules["traitlets"],
    "marimo": inactive_marimo,
    "marimo._runtime.context": inactive_ctx,
}):
    w_jupyter = built.widget(selected=0)
    assert isinstance(w_jupyter, AnyWidget) and not isinstance(w_jupyter, FakeMarimoAnyWidget)
    assert w_jupyter.selected_index == 0 and w_jupyter.value.name == built[0].name
"##);
    }
}
