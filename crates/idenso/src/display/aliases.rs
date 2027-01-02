//! Display-local index labels: representation alphabets, graph identities and
//! decoded index payloads.
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use spenso::network::tags::SPENSO_TAG;
use spenso::network::tags::mathml::ExportError;
use spenso::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex, DUMMY_INDEX_TAG};
use spenso::structure::partial::{
    PartialIndex, PartialSlot, PartialStructure, PartialStructureExt,
};
use spenso::structure::representation::{
    IndexPalette, IndexRow, RepName, RepresentationClass, RepresentationMetadata,
};
use spenso::structure::slot::{IsAbstractSlot, SlotMatch, SlotMatcher};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica_notation::IndexDisplay;

use super::{TensorDisplayMode, TensorDisplaySettings, TensorNotation};
use crate::tensor::{SymbolicTensor, composition};
use crate::{CookMode, CookSettings};

/// The number of interleaved sequences of palette positions for generated indices.
const ALPHABET_LANES: u64 = 5;

/// Aliases belong to one display, never to the algebraic index namespace. Printers and
/// rich renderers apply them while they read the original Atom tree.
///
/// The `"alphabet"` style gives generated indices letters of their
/// representation's palette: graph indices such as `hedge(4, 1)` keep one
/// position in every display, explicit labels displace only the indices they
/// collide with, and contraction dummies fill the remaining letters. `"graph"`
/// shows graph identities: half-edges by number as in `μ_4` and `μ_(4.2)`, edges
/// and vertices as in `μ_(e2)` and `μ_(v2)`; a graph label that another index
/// already shows moves to a longer spelling, as in `μ_(h4)`, so distinct
/// indices never share a label. `"raw"` keeps every index's own
/// notation. All styles show encoded indices as the index they stand for.
/// Allocate one table for everything shown together, such as a diagram and its
/// numerator, so that their labels agree.
///
/// # Examples
///
/// ```
/// use idenso::display::{IndexAliases, TensorDisplaySettings};
/// use spenso::structure::representation::{Minkowski, RepName};
/// use symbolica::atom::Atom;
///
/// // Explicit index 1 takes the first letter, the mathematical italic 𝜇.
/// let slot = Minkowski {}.new_rep(4).to_symbolic([Atom::num(1)]);
/// let aliases = IndexAliases::for_atom(&slot, "alphabet");
/// assert!(aliases.is_empty());
/// let settings = TensorDisplaySettings::default();
/// assert_eq!(aliases.slot_plain(&slot, &settings), "𝜇");
/// ```
#[derive(Clone, Debug, Default)]
pub struct IndexAliases {
    /// The palette position, if any, and label of each generated index, keyed
    /// by its representation and native index.
    pub entries: HashMap<(Symbol, Atom), (Option<usize>, IndexDisplay)>,
    /// The decoded spelling of each encoded index, keyed like [`Self::entries`].
    // Source spellings belong only to presentation. Encoded indices remain
    // the identity keys of both ordinary aliases and portable render records.
    pub source_indices: HashMap<(Symbol, Atom), Atom>,
}

impl IndexAliases {
    // Classification is shared with full alias allocation. None labels are generated.
    fn index_label(
        representation: Symbol,
        source: AtomView<'_>,
        style: &str,
    ) -> Option<(IndexPalette, Option<IndexDisplay>)> {
        let metadata = RepresentationMetadata::from_symbol(representation)?;
        let IndexPalette::Cyclic { .. } = metadata.index_palette else {
            return None;
        };
        if Self::compound(source).is_some()
            || (style == "alphabet"
                && source
                    .get_symbol()
                    .is_some_and(|symbol| symbol.has_tag(DUMMY_INDEX_TAG)))
        {
            return Some((metadata.index_palette, None));
        }
        let label = usize::try_from(source)
            .ok()
            .and_then(|position| metadata.index_palette.resolve(position))
            .or_else(|| match source {
                AtomView::Var(variable) => IndexDisplay::from_symbol(variable.get_symbol())
                    .or_else(|| {
                        IndexDisplay::symbol(variable.get_symbol().get_stripped_name()).ok()
                    }),
                _ => None,
            })?;
        Some((metadata.index_palette, Some(label)))
    }

    /// The allocation order of a generated index.
    ///
    /// Contraction dummies `d_counter` and their collision spellings `d_counter_k`
    /// follow both numbers, so that d_9 < d_9_1 < d_10. For every other index,
    /// shorter names come first, so that h(9) precedes h(10).
    fn source_order(source: AtomView<'_>) -> (u8, usize, usize, String) {
        let name = source.to_canonical_string();
        let numbers = source
            .get_symbol()
            .filter(|symbol| symbol.has_tag(DUMMY_INDEX_TAG))
            .and_then(|symbol| {
                let suffix = symbol.get_stripped_name().strip_prefix("d_")?;
                let (counter, collision) = suffix.split_once('_').unwrap_or((suffix, "0"));
                Some((counter.parse().ok()?, collision.parse().ok()?))
            });
        match numbers {
            Some((counter, collision)) => (0, counter, collision, name),
            None => (1, name.len(), 0, name),
        }
    }

    /// Visit each distinct index slot once. Scalar metadata has no indices.
    ///
    /// Collect several expressions into one list, then allocate their common
    /// labels with [`Self::for_slots`].
    ///
    /// # Examples
    ///
    /// ```
    /// use std::collections::HashSet;
    ///
    /// use idenso::display::IndexAliases;
    /// use idenso::representations::ColorAdjoint;
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use symbolica::atom::{Atom, AtomCore};
    ///
    /// let lorentz = Minkowski {}.new_rep(4).to_symbolic([Atom::num(1)]);
    /// let color = ColorAdjoint {}.new_rep(8).to_symbolic([Atom::num(1)]);
    /// let (mut seen, mut slots) = (HashSet::new(), Vec::new());
    /// for atom in [&lorentz, &color, &lorentz] {
    ///     IndexAliases::collect_slots(atom.as_view(), &mut seen, &mut slots);
    /// }
    /// assert_eq!(slots.len(), 2);
    /// assert!(IndexAliases::for_slots(slots, "alphabet").is_empty());
    /// ```
    pub fn collect_slots(
        atom: AtomView<'_>,
        seen: &mut HashSet<(Symbol, Atom)>,
        slots: &mut Vec<(Symbol, Atom)>,
    ) {
        if let AtomView::Fun(function) = atom {
            let representation = function.get_symbol();
            if representation.is_scalar() {
                return;
            }
            if representation.has_tag(&SPENSO_TAG.representation) && function.get_nargs() == 2 {
                let key = (representation, function.get(1).to_owned());
                if seen.insert(key.clone()) {
                    slots.push(key);
                }
                return;
            }
        }
        for child in atom.children() {
            Self::collect_slots(child, seen, slots);
        }
    }

    /// Labels for a tensor and its free ports, which a zero tensor only declares.
    ///
    /// See [`TensorNotation::with_ports`] for an example.
    #[must_use]
    pub fn for_descriptor(descriptor: &SymbolicTensor<PartialStructure>, style: &str) -> Self {
        let (mut seen, mut slots) = (HashSet::new(), Vec::new());
        Self::collect_slots(descriptor.expression().as_view(), &mut seen, &mut slots);
        for slot in descriptor.structure().logical_slots() {
            let port = composition::port_atom(slot);
            Self::collect_slots(port.as_view(), &mut seen, &mut slots);
        }
        Self::for_slots(slots, style)
    }

    /// Labels for the indices of one expression.
    ///
    /// See [`IndexAliases`] for an example.
    #[must_use]
    pub fn for_atom(atom: &Atom, style: &str) -> Self {
        let mut slots = Vec::new();
        Self::collect_slots(atom.as_view(), &mut HashSet::new(), &mut slots);
        Self::for_slots(slots, style)
    }

    /// Whether every index keeps its own label.
    ///
    /// See [`IndexAliases`] for an example.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty() && self.source_indices.is_empty()
    }

    /// Labels for the `(representation, index)` slots of [`Self::collect_slots`],
    /// in the given index style.
    ///
    /// See [`Self::collect_slots`] for an example.
    #[must_use]
    pub fn for_slots(native: Vec<(Symbol, Atom)>, style: &str) -> Self {
        Self::for_slots_with_base(native, Vec::new(), style)
    }

    /// Labels for the `base` slots exactly as [`Self::for_slots`] gives them
    /// alone, extended to the `extra` slots of the same display. Extra slots
    /// only take labels that the base leaves free, so adding them never changes
    /// a base label: the half-edges of a diagram extend its numerator's slots
    /// and the numerator reads as when it is printed alone.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::collections::HashSet;
    ///
    /// use idenso::display::IndexAliases;
    /// use spenso::network::tags::SPENSO_TAG;
    /// use spenso::structure::representation::{LibraryRep, Minkowski, RepName};
    /// use symbolica::atom::{Atom, AtomCore};
    /// use symbolica::symbol;
    ///
    /// let hedge = symbol!("gammalooprs::hedge", tags = [SPENSO_TAG.index.clone()]);
    /// let slots = |atoms: &[Atom]| {
    ///     let (mut seen, mut slots) = (HashSet::new(), Vec::new());
    ///     for atom in atoms {
    ///         let slot = Minkowski {}.new_rep(4).to_symbolic([atom.clone()]);
    ///         IndexAliases::collect_slots(slot.as_view(), &mut seen, &mut slots);
    ///     }
    ///     slots
    /// };
    /// // The explicit index 1 takes 𝜇, the letter of hedge(0, 1), which moves
    /// // to 𝜈, the letter of hedge(1, 1).
    /// let numerator = slots(&[Atom::num(1), hedge.call((0, 1))]);
    /// let diagram = slots(&[hedge.call((1, 1))]);
    /// let position = |aliases: &IndexAliases, index: Atom| {
    ///     aliases.entries[&(LibraryRep::from(Minkowski {}).symbol(), index)].0
    /// };
    /// let alone = IndexAliases::for_slots(numerator.clone(), "alphabet");
    /// let extended = IndexAliases::for_slots_with_base(numerator.clone(), diagram.clone(), "alphabet");
    /// assert_eq!(position(&alone, hedge.call((0, 1))), Some(2));
    /// assert_eq!(position(&extended, hedge.call((0, 1))), Some(2));
    /// assert_eq!(position(&extended, hedge.call((1, 1))), Some(3));
    /// // Allocated together, hedge(1, 1) keeps 𝜈 and hedge(0, 1) moves on.
    /// let together = IndexAliases::for_slots([numerator, diagram].concat(), "alphabet");
    /// assert_eq!(position(&together, hedge.call((0, 1))), Some(3));
    /// ```
    #[must_use]
    pub fn for_slots_with_base(
        base: Vec<(Symbol, Atom)>,
        extra: Vec<(Symbol, Atom)>,
        style: &str,
    ) -> Self {
        let mut seen: HashSet<_> = base.iter().cloned().collect();
        let extra = extra
            .into_iter()
            .filter(|slot| seen.insert(slot.clone()))
            .collect();
        let mut aliases = Self::default();
        let mut occupied = HashMap::new();
        aliases.allocate(base, style, &mut occupied);
        aliases.allocate(extra, style, &mut occupied);
        aliases
    }

    /// Label the distinct `native` slots, none of which has a label yet, with
    /// the labels of each representation that `occupied` leaves free, and
    /// occupy theirs in turn.
    fn allocate(
        &mut self,
        native: Vec<(Symbol, Atom)>,
        style: &str,
        occupied: &mut HashMap<Symbol, HashSet<String>>,
    ) {
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let mut slots = Vec::with_capacity(native.len());
        for (representation, index) in native {
            // Decode only this terminal index payload, never the tensor or
            // scalar metadata surrounding it. Keep the native key distinct.
            let source = cooking.uncook(index.as_view());
            if source != index {
                self.source_indices
                    .insert((representation, index.clone()), source.clone());
            }
            slots.push((representation, index, source));
        }
        if style == "raw" {
            return;
        }
        let scoped = slots
            .iter()
            .filter_map(|(representation, index, source)| {
                let (scopes, base) = Self::scope_parts(source.as_view());
                (!scopes.is_empty())
                    .then(|| (*representation, index.clone(), scopes, base.to_owned()))
            })
            .collect::<Vec<_>>();
        let scope_order = scoped
            .iter()
            .map(|(_, _, scopes, _)| scopes.clone())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .enumerate()
            .map(|(i, scope)| (scope, i + 1))
            .collect::<BTreeMap<_, _>>();
        let native_slots = slots.len();
        slots.extend(
            scoped
                .iter()
                .map(|(rep, _, _, base)| (*rep, base.clone(), base.clone())),
        );
        // The labels of earlier allocations, such as the base slots of
        // `for_slots_with_base`, stay fixed: an explicit slot of this one that
        // repeats such a label is displaced like a generated slot.
        let fixed = occupied.clone();
        let mut pending = BTreeMap::new();
        // Preferred letters are all taken before any displaced index moves, so
        // an explicit label only ever changes the indices that it collides with.
        let mut displaced = Vec::new();
        for (slot, (representation, index, source)) in slots.into_iter().enumerate() {
            let Some((palette, label)) = Self::index_label(representation, source.as_view(), style)
            else {
                continue;
            };
            if let Some(label) = label {
                let key = Self::label_key(&label);
                // The base of a scoped slot only decorates, with primes.
                if slot < native_slots
                    && fixed
                        .get(&representation)
                        .is_some_and(|used| used.contains(&key))
                {
                    let IndexPalette::Cyclic { start, .. } = &palette else {
                        unreachable!()
                    };
                    let preferred = usize::try_from(source.as_view())
                        .ok()
                        .filter(|position| position >= start)
                        .unwrap_or(*start);
                    displaced.push((representation, index, palette, Some(preferred)));
                } else {
                    occupied.entry(representation).or_default().insert(key);
                }
            } else if !self.entries.contains_key(&(representation, index.clone())) {
                // The base of a scoped extra slot may already have its label.
                pending.insert(
                    (
                        representation.get_name().to_owned(),
                        Self::source_order(source.as_view()),
                        index.to_canonical_string(),
                    ),
                    (representation, index, source, palette),
                );
            }
        }
        // The numbers of contraction dummies come from a global counter. They fill the
        // labels that all other indices leave free instead of exposing that counter.
        let mut dummies = Vec::new();
        for (_, (representation, index, source, palette)) in pending {
            let IndexPalette::Cyclic { start, labels } = &palette else {
                unreachable!()
            };
            let Some((head, arguments)) = Self::compound(source.as_view()) else {
                dummies.push((representation, index, palette, None));
                continue;
            };
            let position =
                Self::alphabet_position(source.as_view(), head, &arguments, *start, labels.len());
            let used = occupied.entry(representation).or_default();
            let (position, display) = if style == "graph" {
                let Some(base) = palette.resolve(*start) else {
                    continue;
                };
                // A graph label that an explicit or earlier label already shows,
                // such as `μ_4` of the explicit index 33 in an eight-letter
                // palette, moves to the next spelling of the same identity, and
                // to the alphabet label of the index once every spelling is taken.
                let free = Self::graph_subscripts(head, &arguments)
                    .into_iter()
                    .map(|subscript| base.clone().with_bottom(subscript))
                    .find(|display| used.insert(Self::label_key(display)));
                let Some(display) = free else {
                    displaced.push((representation, index, palette, Some(position)));
                    continue;
                };
                (*start, display)
            } else {
                let Some(display) = palette.resolve(position) else {
                    continue;
                };
                if !used.insert(Self::label_key(&display)) {
                    displaced.push((representation, index, palette, Some(position)));
                    continue;
                }
                (position, display)
            };
            self.entries
                .insert((representation, index), (Some(position), display));
        }
        let mut dummy_positions = HashMap::new();
        for (representation, index, palette, preferred) in displaced.into_iter().chain(dummies) {
            let IndexPalette::Cyclic { start, .. } = &palette else {
                unreachable!()
            };
            let used = occupied.entry(representation).or_default();
            // Every position before the previous dummy is taken already.
            let first = preferred
                .or_else(|| dummy_positions.get(&representation).copied())
                .unwrap_or(*start);
            // Exhaustion is possible for a custom palette that starts near the last position.
            let free = (first..=Self::last_position())
                .chain(*start..first)
                .find_map(|position| {
                    let display = palette.resolve(position)?;
                    used.insert(Self::label_key(&display))
                        .then_some((position, display))
                });
            if let Some((position, display)) = free {
                if preferred.is_none() {
                    dummy_positions.insert(representation, position);
                }
                self.entries
                    .insert((representation, index), (Some(position), display));
            }
        }
        let mut scoped_displays = Vec::new();
        for (representation, index, scopes, base) in scoped {
            let Some(metadata) = RepresentationMetadata::from_symbol(representation) else {
                continue;
            };
            let base_display = self
                .entries
                .get(&(representation, base.clone()))
                .map(|(_, display)| display.clone())
                .or_else(|| {
                    usize::try_from(base.as_view())
                        .ok()
                        .and_then(|position| metadata.index_palette.resolve(position))
                })
                .or_else(|| match base.as_view() {
                    AtomView::Var(var) => {
                        IndexDisplay::from_symbol(var.get_symbol()).or_else(|| {
                            IndexDisplay::symbol(var.get_symbol().get_stripped_name()).ok()
                        })
                    }
                    _ => IndexDisplay::text(base.to_canonical_string()).ok(),
                });
            if let Some(display) = base_display {
                scoped_displays.push((representation, index, scopes, display));
            }
        }
        for (scope, mut count) in scope_order {
            let group = scoped_displays
                .iter()
                .filter(|(_, _, scopes, _)| *scopes == scope)
                .collect::<Vec<_>>();
            let decorated = loop {
                // Text displays are bounded; retain a unique scope label even
                // when the number of scopes exceeds the prime-string limit.
                let primes = IndexDisplay::text(if count <= 1024 {
                    "′".repeat(count)
                } else {
                    format!("′({count})")
                })
                .unwrap();
                let decorated = group
                    .iter()
                    .map(|(rep, index, _, display)| {
                        (
                            *rep,
                            index.clone(),
                            display.clone().with_top(primes.clone()),
                        )
                    })
                    .collect::<Vec<_>>();
                if decorated.iter().all(|(rep, _, display)| {
                    let label = Self::label_key(display);
                    !occupied.get(rep).is_some_and(|used| used.contains(&label))
                }) {
                    break decorated;
                }
                count += 1;
            };
            for (rep, index, display) in decorated {
                occupied
                    .entry(rep)
                    .or_default()
                    .insert(Self::label_key(&display));
                self.entries.insert((rep, index), (None, display));
            }
        }
    }

    /// The subscripts of a graph index in the `"graph"` style, in order of
    /// preference: the allocator takes the first one whose label is free.
    ///
    /// Half-edges carry the indices that a diagram labels, so their first
    /// subscripts need no prefix: the primary index `hedge(n, 1)` reads `n`, which
    /// prints like any number subscript, and `hedge(n, k)` reads `n.k`. Where
    /// another index already shows that label, as the explicit index 33 shows
    /// `μ_4` with an eight-letter palette, they read `hn` and `hn.k`, and then
    /// `h(n,1)` and `h(n,k)`. Edges and vertices read `e2`, `e2.2`, `v2` and
    /// `v2.2`, and then `e(2,1)` and so on. Every other index, including a
    /// one-argument `hedge(n)`, reads `head(arguments)`, where `h`, `e` and `v`
    /// stand for the graph heads.
    fn graph_subscripts(head: Symbol, arguments: &[usize]) -> Vec<IndexDisplay> {
        let name = match head.get_name() {
            "gammalooprs::hedge" => "h",
            "gammalooprs::edge" => "e",
            "gammalooprs::vertex" => "v",
            name => name,
        };
        let mut subscripts = match (name, arguments) {
            ("h", [owner, 1]) => vec![
                i64::try_from(*owner).map_or_else(
                    |_| IndexDisplay::Text(owner.to_string()),
                    IndexDisplay::Number,
                ),
                IndexDisplay::Text(format!("h{owner}")),
            ],
            ("h", [owner, local]) => vec![
                IndexDisplay::Text(format!("{owner}.{local}")),
                IndexDisplay::Text(format!("h{owner}.{local}")),
            ],
            ("e" | "v", [owner, 1]) => vec![IndexDisplay::Text(format!("{name}{owner}"))],
            ("e" | "v", [owner, local]) => {
                vec![IndexDisplay::Text(format!("{name}{owner}.{local}"))]
            }
            _ => Vec::new(),
        };
        let arguments = arguments
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",");
        subscripts.extend(IndexDisplay::text(format!("{name}({arguments})")).ok());
        subscripts
    }

    /// The largest palette position that the target represents and can subscript.
    fn last_position() -> usize {
        usize::try_from(i64::MAX).unwrap_or(usize::MAX)
    }

    /// The palette position that a graph index takes in every display, in a palette
    /// of `letters` labels from `start`.
    fn alphabet_position(
        source: AtomView<'_>,
        head: Symbol,
        arguments: &[usize],
        start: usize,
        letters: usize,
    ) -> usize {
        let (lane, rank) = Self::alphabet_lane(head, arguments);
        let position = Self::palette_position(
            lane,
            rank,
            Self::stable_hash(&source.to_canonical_string()),
            start as u64,
            letters as u64,
            Self::last_position() as u64,
        );
        usize::try_from(position).expect("palette positions do not exceed the last usize position")
    }

    /// The position of a lane rank in a palette of `letters` labels from `start` to `last`.
    ///
    /// The first cycle, whose labels carry no subscript, belongs to the primary
    /// half-edges `hedge(0, 1)` to `hedge(letters - 1, 1)`: with the built-in palettes
    /// they read `a, b, c, d, e, f` or `μ, ν, ρ, σ, λ, τ, κ, ω`. Every other index takes
    /// its lane position in the later cycles, from `start + letters` on, where the
    /// remaining primary half-edges continue the half-edge lane from rank zero. A
    /// palette with no position after its first cycle reserves nothing and lays its
    /// lanes out from `start`.
    fn palette_position(
        lane: u64,
        rank: Option<u64>,
        hash: u64,
        start: u64,
        letters: u64,
        last: u64,
    ) -> u64 {
        if last - start < letters {
            return Self::lane_position(lane, rank, hash, start, last);
        }
        let lanes_start = start + letters;
        match (lane, rank) {
            (0, Some(rank)) if rank < letters => start + rank,
            (0, Some(rank)) => {
                Self::lane_position(lane, Some(rank - letters), hash, lanes_start, last)
            }
            (lane, rank) => Self::lane_position(lane, rank, hash, lanes_start, last),
        }
    }

    /// The position of a rank in its lane, between `start` and `last` inclusive.
    ///
    /// Positions interleave five lanes: half-edges, edges, vertices, a free lane and
    /// everything else. Five is coprime to the length of the built-in palettes, so
    /// consecutive owners cycle through different letters. The lower half of each lane
    /// holds exact ranks. Larger ranks are hashed into the upper half of the same lane.
    ///
    /// Preferred positions are injective only within the exact-rank range, and only
    /// while at least `2 * ALPHABET_LANES` positions remain from `start`. With fewer
    /// remaining positions, or for hashed larger ranks, distinct indices of one lane
    /// can share a preferred position; the allocator in [`Self::for_slots`] then
    /// displaces the later index to the next free label.
    fn lane_position(lane: u64, rank: Option<u64>, hash: u64, start: u64, last: u64) -> u64 {
        // A lower bound than 64-bit targets need keeps hashed subscripts shorter.
        const MAX_EXACT_RANKS: u64 = 1 << 48;
        let positions = last - start + 1;
        let exact_ranks = MAX_EXACT_RANKS.min(positions / ALPHABET_LANES / 2);
        if exact_ranks == 0 {
            // Only a custom palette that starts just below `last` has no room for lanes.
            return start + lane % positions;
        }
        let rank = rank
            .filter(|rank| *rank < exact_ranks)
            .unwrap_or_else(|| exact_ranks + hash % exact_ranks);
        start + rank * ALPHABET_LANES + lane
    }

    /// The lane of a graph index and its rank there, unless the rank overflows.
    ///
    /// Graph half-edges, edges and vertices are numbered from zero, so the primary
    /// index `head(n, 1)` of each takes rank `n` in the lane of its head. Every other
    /// index enters the last lane through an injective pairing of its arguments and
    /// head kind. The names of non-graph heads enter that pairing through a 16-bit
    /// hash, which keeps subscripts short.
    fn alphabet_lane(head: Symbol, arguments: &[usize]) -> (u64, Option<u64>) {
        const NAME_HASHES: u64 = 1 << 16;
        let kind = match head.get_name() {
            "gammalooprs::hedge" => 0,
            "gammalooprs::edge" => 1,
            "gammalooprs::vertex" => 2,
            _ => 3,
        };
        let owner = arguments[0] as u64;
        let local = arguments.get(1).map(|local| *local as u64);
        if kind < 3 && local == Some(1) {
            return (kind, Some(owner));
        }
        let rank = || {
            // Cantor pairing, where zero stands for an absent local label.
            let local = local.map_or(Some(0), |local| local.checked_add(1))?;
            let sum = owner.checked_add(local)?;
            let mut pair = sum
                .checked_mul(sum.checked_add(1)?)
                .map(|product| product / 2)?
                .checked_add(local)?;
            if kind == 3 {
                pair = pair
                    .checked_mul(NAME_HASHES)?
                    .checked_add(Self::stable_hash(head.get_name()) % NAME_HASHES)?;
            }
            pair.checked_mul(ALPHABET_LANES)?.checked_add(kind)
        };
        (4, rank())
    }

    /// FNV-1a, whose values do not depend on the process or the toolchain.
    fn stable_hash(text: &str) -> u64 {
        text.bytes().fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
            (hash ^ u64::from(byte)).wrapping_mul(0x100_0000_01b3)
        })
    }

    fn scope_parts(mut index: AtomView<'_>) -> (Vec<String>, AtomView<'_>) {
        let mut scopes = Vec::new();
        while let AtomView::Fun(function) = index {
            if function.get_symbol() != AbstractIndex::scope_symbol() || function.get_nargs() != 2 {
                break;
            }
            let mut args = function.iter();
            let AtomView::Var(scope) = args.next().unwrap() else {
                break;
            };
            scopes.push(scope.get_symbol().get_name().to_owned());
            index = args.next().unwrap();
        }
        (scopes, index)
    }

    fn argument_key(index: AtomView<'_>) -> String {
        match index {
            AtomView::Var(var) => format!("(\"var\",{:?})", var.get_symbol().get_name()),
            AtomView::Fun(fun) => format!(
                "(\"fun\",{:?},({}))",
                fun.get_symbol().get_name(),
                fun.iter()
                    .map(|arg| format!("{},", Self::argument_key(arg)))
                    .collect::<String>()
            ),
            _ => usize::try_from(index).map_or_else(
                |_| format!("{:?}", index.to_canonical_string()),
                |n| n.to_string(),
            ),
        }
    }

    fn compound(index: AtomView<'_>) -> Option<(Symbol, Vec<usize>)> {
        let AtomView::Fun(function) = index else {
            return None;
        };
        if !function.get_symbol().has_tag(&SPENSO_TAG.index)
            || !(1..=2).contains(&function.get_nargs())
        {
            return None;
        }
        let arguments = function
            .iter()
            .map(usize::try_from)
            .collect::<Result<Vec<_>, _>>()
            .ok()?;
        Some((function.get_symbol(), arguments))
    }

    /// The spelling under which two labels collide: Unicode Greek letters and
    /// Typst's named Greek symbols have the same glyph.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::display::IndexAliases;
    /// use symbolica_notation::IndexDisplay;
    ///
    /// let named = IndexDisplay::symbol("mu").unwrap();
    /// let glyph = IndexDisplay::symbol("μ").unwrap();
    /// assert_eq!(IndexAliases::label_key(&named), IndexAliases::label_key(&glyph));
    /// ```
    #[must_use]
    pub fn label_key(display: &IndexDisplay) -> String {
        // Unicode spellings and Typst's named Greek symbols have the same glyph.
        let mut key = display.to_typst_source();
        for (glyph, name) in [
            ('α', "alpha"),
            ('β', "beta"),
            ('γ', "gamma"),
            ('δ', "delta"),
            ('ε', "epsilon"),
            ('ζ', "zeta"),
            ('η', "eta"),
            ('θ', "theta"),
            ('ι', "iota"),
            ('κ', "kappa"),
            ('λ', "lambda"),
            ('μ', "mu"),
            ('ν', "nu"),
            ('ξ', "xi"),
            ('ο', "omicron"),
            ('π', "pi"),
            ('ρ', "rho"),
            ('σ', "sigma"),
            ('τ', "tau"),
            ('υ', "upsilon"),
            ('φ', "phi"),
            ('χ', "chi"),
            ('ψ', "psi"),
            ('ω', "omega"),
        ] {
            key = key.replace(glyph, name);
        }
        key
    }

    /// The Typst `index-aliases` records of these labels for Spenso's Typst
    /// notation package, which finds each index by its representation and source.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::display::IndexAliases;
    /// use symbolica::atom::Atom;
    ///
    /// assert_eq!(IndexAliases::for_atom(&Atom::num(1), "graph").typst_source("graph"), "()");
    /// ```
    #[must_use]
    pub fn typst_source(&self, style: &str) -> String {
        let record = |representation: Symbol, index: &Atom, label: String| {
            let (head, arguments) = match index.as_view() {
                AtomView::Fun(function) => {
                    let arguments = function
                        .iter()
                        .map(|argument| format!("{},", Self::argument_key(argument)))
                        .collect::<String>();
                    (
                        format!("{:?}", function.get_symbol().get_name()),
                        format!("({arguments})"),
                    )
                }
                AtomView::Var(variable) => (
                    format!("{:?}", variable.get_symbol().get_name()),
                    "none".to_owned(),
                ),
                other => {
                    let natural = usize::try_from(other).ok()?;
                    (natural.to_string(), "none".to_owned())
                }
            };
            Some(format!(
                "({:?},{head},{arguments},{label}),",
                representation.get_name(),
            ))
        };
        let mut records = self
            .entries
            .iter()
            .filter_map(|((representation, index), (position, display))| {
                let label = if style == "graph" || position.is_none() {
                    format!("${}$", display.to_typst_source())
                } else {
                    position.unwrap().to_string()
                };
                record(*representation, index, label)
            })
            .collect::<Vec<_>>();
        records.extend(
            self.source_indices
                .iter()
                .filter(|(key, _)| !self.entries.contains_key(*key))
                .filter_map(|((representation, index), source)| {
                    record(
                        *representation,
                        index,
                        format!(
                            "${}$",
                            TensorDisplaySettings::format_default(
                                source,
                                TensorDisplayMode::Typst,
                                false
                            )
                        ),
                    )
                }),
        );
        records.sort();
        format!("({})", records.join(""))
    }

    /// Script placement shared by concrete Typst and HTML interfaces. Dualizable
    /// representations reverse their base row; self-dual spaces retain it.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::display::IndexAliases;
    /// use idenso::representations::ColorFundamental;
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::partial::PartialIndex;
    /// use spenso::structure::representation::{IndexRow, LibraryRep, RepName};
    ///
    /// let index = PartialIndex::Explicit(AbstractIndex::from(1));
    /// let quark = LibraryRep::from(ColorFundamental {}).new_rep(3);
    /// let antiquark = LibraryRep::from(ColorFundamental {}).dual().new_rep(3);
    /// assert_eq!(IndexAliases::port_row(quark.slot(index)), IndexRow::Top);
    /// assert_eq!(IndexAliases::port_row(antiquark.slot(index)), IndexRow::Bottom);
    /// ```
    #[must_use]
    pub fn port_row(slot: PartialSlot) -> IndexRow {
        let representation = slot.rep_name();
        representation
            .metadata()
            .map(|metadata| {
                if metadata.class == RepresentationClass::Dualizable && representation.is_dual() {
                    metadata.index_row.opposite()
                } else {
                    metadata.index_row
                }
            })
            .unwrap_or(IndexRow::Top)
    }

    /// The index of a port and its label, when the port has one: its alias, the
    /// palette label of an explicit number or the registered label of an index
    /// symbol. A decoded index is returned in place of its encoding.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::display::{IndexAliases, TensorDisplaySettings};
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::partial::PartialIndex;
    /// use spenso::structure::representation::{LibraryRep, Minkowski, RepName};
    ///
    /// let slot = LibraryRep::from(Minkowski {})
    ///     .new_rep(4)
    ///     .slot(PartialIndex::Explicit(AbstractIndex::from(2)));
    /// let aliases = IndexAliases::default();
    /// let (_, label) = aliases.port_display(slot);
    /// assert_eq!(label.map(|label| label.to_native_string()).as_deref(), Some("nu"));
    /// let settings = TensorDisplaySettings::default();
    /// assert_eq!(aliases.port_plain(slot, &settings), "nu");
    /// assert_eq!(aliases.port_typst(slot, &settings), "nu");
    /// assert_eq!(aliases.port_mathml(slot, &settings)?, "<mi>ν</mi>");
    /// # Ok::<(), spenso::network::tags::mathml::ExportError>(())
    /// ```
    pub fn port_display(&self, slot: PartialSlot) -> (Atom, Option<IndexDisplay>) {
        let port = composition::port_atom(slot);
        let mut matcher = SlotMatcher::default();
        let SlotMatch::Explicit(view) = matcher.classify(port.as_view()) else {
            return (port, None);
        };
        let index = view.index();
        let key = (slot.rep_name().symbol(), index.to_owned());
        if let Some((_, display)) = self.entries.get(&key) {
            return (index.to_owned(), Some(display.clone()));
        }
        if let Some(source) = self.source_indices.get(&key) {
            return (source.clone(), None);
        }
        let display = usize::try_from(index)
            .ok()
            .and_then(|position| slot.rep_name().metadata()?.index_palette.resolve(position))
            .or_else(|| match index {
                AtomView::Var(var) => IndexDisplay::from_symbol(var.get_symbol()),
                _ => None,
            });
        (index.to_owned(), display)
    }

    /// The plain label of a port, shared with the component explorer's axis labels.
    ///
    /// See [`Self::port_display`] for an example.
    #[must_use]
    pub fn port_plain(&self, slot: PartialSlot, settings: &TensorDisplaySettings) -> String {
        let (index, display) = self.port_display(slot);
        display
            .map(|label| label.to_native_string())
            .unwrap_or_else(|| settings.format_atom(&index, TensorDisplayMode::Plain))
    }

    /// The Typst label of a port; an open port reads `?`.
    ///
    /// See [`Self::port_display`] for an example.
    #[must_use]
    pub fn port_typst(&self, slot: PartialSlot, settings: &TensorDisplaySettings) -> String {
        if matches!(slot.aind, PartialIndex::Open(_)) {
            return "?".into();
        }
        let (index, display) = self.port_display(slot);
        display
            .map(|display| display.to_typst_source())
            .unwrap_or_else(|| settings.format_atom(&index, TensorDisplayMode::Typst))
    }

    /// The MathML label of a port without a `math` root; an open port reads `?`.
    ///
    /// See [`Self::port_display`] for an example.
    ///
    /// # Errors
    ///
    /// Returns an [`ExportError`] when the label cannot be shown completely.
    pub fn port_mathml(
        &self,
        slot: PartialSlot,
        settings: &TensorDisplaySettings,
    ) -> Result<String, ExportError> {
        if matches!(slot.aind, PartialIndex::Open(_)) {
            return Ok("<mo>?</mo>".into());
        }
        let (index, display) = self.port_display(slot);
        if let Some(display) = display {
            return display.to_mathml().ok_or(ExportError::IncompleteOutput);
        }
        let aliases = Self::for_atom(&index, &settings.index_style);
        TensorNotation::new(index.as_view(), &aliases).export(&settings.mathml_options())
    }

    /// The representation and index of a slot atom `rep(dimension, index)`, or of
    /// its dual `dind(rep(dimension, index))`.
    fn slot_parts(slot: AtomView<'_>) -> Option<(Symbol, AtomView<'_>)> {
        let slot = match slot {
            AtomView::Fun(dual)
                if dual.get_symbol() == AIND_SYMBOLS.dind && dual.get_nargs() == 1 =>
            {
                dual.get(0)
            }
            slot => slot,
        };
        let AtomView::Fun(representation) = slot else {
            return None;
        };
        (representation
            .get_symbol()
            .has_tag(&SPENSO_TAG.representation)
            && representation.get_nargs() == 2)
            .then(|| (representation.get_symbol(), representation.get(1)))
    }

    /// The label of a slot in a text syntax; see [`Self::slot_typst`].
    fn slot_text(
        &self,
        slot: &Atom,
        settings: &TensorDisplaySettings,
        mode: TensorDisplayMode,
    ) -> String {
        let options = settings.render_options(mode);
        match Self::slot_parts(slot.as_view()).filter(|_| !settings.show_dimensions) {
            Some((representation, index)) => {
                TensorNotation::new(index, self).format_index(representation, &options)
            }
            None => TensorNotation::new(slot.as_view(), self).format(&options),
        }
    }

    /// The plain label of a slot atom; see [`Self::slot_typst`].
    #[must_use]
    pub fn slot_plain(&self, slot: &Atom, settings: &TensorDisplaySettings) -> String {
        self.slot_text(slot, settings, TensorDisplayMode::Plain)
    }

    /// The index of a slot atom as running text, for tooltips and other places
    /// without math: Greek letters are upright and numeric subscripts are digits.
    /// The representation never shows, whatever
    /// [`TensorDisplaySettings::show_dimensions`] says.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::display::{IndexAliases, TensorDisplaySettings};
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use symbolica::atom::Atom;
    ///
    /// let slot = Minkowski {}.new_rep(4).to_symbolic([Atom::num(9)]);
    /// let aliases = IndexAliases::for_atom(&slot, "alphabet");
    /// let settings = TensorDisplaySettings::default();
    /// assert_eq!(aliases.slot_plain(&slot, &settings), "𝜇_(1)");
    /// assert_eq!(aliases.index_text(&slot, &settings), "μ₁");
    /// ```
    #[must_use]
    pub fn index_text(&self, slot: &Atom, settings: &TensorDisplaySettings) -> String {
        let settings = TensorDisplaySettings {
            show_dimensions: false,
            ..settings.clone()
        };
        Self::running_text(&self.slot_plain(slot, &settings))
    }

    /// A plain label as running text: Greek letters upright and numeric
    /// subscripts as digits, so that `𝜇_(7.2)` reads `μ₇.₂`.
    fn running_text(label: &str) -> String {
        let shifted = |character: char, from: char, to: char| {
            char::from_u32(character as u32 - from as u32 + to as u32).unwrap_or(character)
        };
        let letters: String = label
            .chars()
            .map(|character| match character {
                '𝛼'..='𝜔' => shifted(character, '𝛼', 'α'),
                _ => character,
            })
            .collect();
        let mut text = String::new();
        let mut rest = letters.as_str();
        while let Some((before, after)) = rest.split_once("_(") {
            text.push_str(before);
            let numeric = |script: &str| script.chars().all(|c| c.is_ascii_digit() || c == '.');
            match after.split_once(')').filter(|(script, _)| numeric(script)) {
                Some((script, tail)) => {
                    text.extend(script.chars().map(|character| match character {
                        '0'..='9' => shifted(character, '0', '₀'),
                        _ => character,
                    }));
                    rest = tail;
                }
                None => {
                    text.push_str("_(");
                    rest = after;
                }
            }
        }
        text.push_str(rest);
        text
    }

    /// The Typst label of a slot atom, such as the index of a diagram half-edge.
    ///
    /// Without [`TensorDisplaySettings::show_dimensions`], the label is the index
    /// exactly as tensor notation labels it inside any tensor of a display that
    /// shares these aliases. With dimensions, the slot itself is shown with its
    /// representation, dimension and duality, as in
    /// `class("normal","cof"_(3)^("*"))_(i)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::display::{IndexAliases, TensorDisplaySettings};
    /// use idenso::representations::ColorFundamental;
    /// use spenso::structure::representation::{LibraryRep, RepName};
    /// use symbolica::atom::Atom;
    ///
    /// let antiquark = LibraryRep::from(ColorFundamental {})
    ///     .dual()
    ///     .new_rep(3)
    ///     .to_symbolic([Atom::num(1)]);
    /// let aliases = IndexAliases::for_atom(&antiquark, "alphabet");
    /// let mut settings = TensorDisplaySettings::default();
    /// assert_eq!(aliases.slot_typst(&antiquark, &settings), "i");
    /// assert_eq!(aliases.slot_mathml(&antiquark, &settings)?, "<mrow><mi>i</mi></mrow>");
    /// settings.show_dimensions = true;
    /// assert_eq!(
    ///     aliases.slot_typst(&antiquark, &settings),
    ///     r#"class("normal","cof"_(3)^("*"))_(i)"#
    /// );
    /// assert_eq!(aliases.slot_plain(&antiquark, &settings), "(cof_(3)^(*))_(i)");
    /// # Ok::<(), spenso::network::tags::mathml::ExportError>(())
    /// ```
    #[must_use]
    pub fn slot_typst(&self, slot: &Atom, settings: &TensorDisplaySettings) -> String {
        self.slot_text(slot, settings, TensorDisplayMode::Typst)
    }

    /// The MathML label of a slot atom without a `math` root; see [`Self::slot_typst`].
    ///
    /// # Errors
    ///
    /// Returns an [`ExportError`] when the label cannot be shown completely.
    pub fn slot_mathml(
        &self,
        slot: &Atom,
        settings: &TensorDisplaySettings,
    ) -> Result<String, ExportError> {
        let options = settings.mathml_options();
        match Self::slot_parts(slot.as_view()).filter(|_| !settings.show_dimensions) {
            Some((representation, index)) => {
                TensorNotation::new(index, self).export_index(representation, &options)
            }
            None => TensorNotation::new(slot.as_view(), self).export(&options),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::slice;

    use super::*;
    use spenso::structure::representation::{LibraryRep, Minkowski};
    use spenso::tensor_symbol;
    use symbolica::atom::{FunctionBuilder, NamespacedSymbol, SymbolBuilder};

    fn graph_index(name: &str, arguments: &[usize]) -> Atom {
        let name = NamespacedSymbol::parse(name);
        let head = Symbol::get_symbol(name.clone()).unwrap_or_else(|| {
            SymbolBuilder::new(name)
                .with_tags([SPENSO_TAG.index.clone()])
                .build()
                .unwrap()
        });
        arguments
            .iter()
            .fold(FunctionBuilder::new(head), |index, argument| {
                index.add_arg(Atom::num(*argument as i64))
            })
            .finish()
    }

    #[test]
    fn running_text_keeps_scripts_that_are_not_numbers() {
        for (label, text) in [
            ("𝜇", "μ"),
            ("𝜅_(182)", "κ₁₈₂"),
            ("𝜇_(7.2)", "μ₇.₂"),
            ("₇.₂", "₇.₂"),
            ("(mink_(D))^(𝜇_(1))", "(mink_(D))^(μ₁)"),
            ("a_(1", "a_(1"),
        ] {
            assert_eq!(IndexAliases::running_text(label), text);
        }
    }

    #[test]
    fn lane_positions_stay_in_their_lane_for_every_usize_width() {
        for last in [u64::from(u32::MAX), i64::MAX.unsigned_abs()] {
            for start in [0, 1, 1000] {
                let exact_ranks = (1 << 48).min((last - start + 1) / ALPHABET_LANES / 2);
                let hashed = start + exact_ranks * ALPHABET_LANES;
                for lane in 0..ALPHABET_LANES {
                    let position =
                        |rank, hash| IndexAliases::lane_position(lane, rank, hash, start, last);
                    assert_eq!(position(Some(0), 7), start + lane);
                    assert_eq!(
                        position(Some(exact_ranks - 1), 7),
                        hashed - ALPHABET_LANES + lane
                    );
                    for rank in [Some(exact_ranks), Some(u64::MAX), None] {
                        for hash in [0, 1, exact_ranks - 1, exact_ranks, u64::MAX] {
                            let position = position(rank, hash);
                            assert!((hashed..=last).contains(&position), "{position}");
                            assert_eq!((position - start) % ALPHABET_LANES, lane);
                        }
                    }
                }
            }
            for start in last - 9..=last {
                for lane in 0..ALPHABET_LANES {
                    let position = IndexAliases::lane_position(lane, None, u64::MAX, start, last);
                    assert!((start..=last).contains(&position), "{position}");
                }
            }
        }

        // Truncated to 32 bits, the position of edge(858993459, 1) is that of hedge(4, 1).
        let edge = graph_index("gammalooprs::edge", &[1]);
        let head = edge.as_fun_view().unwrap().get_symbol();
        let (lane, rank) = IndexAliases::alphabet_lane(head, &[858_993_459, 1]);
        let position = |last| IndexAliases::palette_position(lane, rank, 0, 1, 4, last);
        assert_eq!(position(i64::MAX.unsigned_abs()), (1 << 32) + 5);
        // On 32 bits it takes the first hashed position of the edge lane instead.
        assert_eq!(
            position(u64::from(u32::MAX)),
            429_496_729 * ALPHABET_LANES + 6
        );
    }

    /// The Minkowski slots of `indices`, as [`IndexAliases::collect_slots`]
    /// collects them.
    fn minkowski_slots(indices: &[Atom]) -> Vec<(Symbol, Atom)> {
        let (mut seen, mut slots) = (HashSet::new(), Vec::new());
        for index in indices {
            let slot = LibraryRep::from(Minkowski {})
                .new_rep(4)
                .to_symbolic([index.clone()]);
            IndexAliases::collect_slots(slot.as_view(), &mut seen, &mut slots);
        }
        slots
    }

    /// The label key of the Minkowski index `index` in graph-style `aliases`:
    /// its alias, or else its own label, exactly as the allocator reserves it.
    fn graph_label(aliases: &IndexAliases, index: &Atom) -> String {
        let rep = LibraryRep::from(Minkowski {}).symbol();
        let display = aliases
            .entries
            .get(&(rep, index.clone()))
            .map(|(_, display)| display.clone())
            .or_else(|| IndexAliases::index_label(rep, index.as_view(), "graph")?.1)
            .unwrap();
        IndexAliases::label_key(&display)
    }

    /// The Typst label of the Minkowski slot of `index`, as tensor notation
    /// prints it in the graph style.
    fn graph_typst(aliases: &IndexAliases, index: &Atom) -> String {
        let settings = TensorDisplaySettings {
            index_style: "graph".to_owned(),
            ..TensorDisplaySettings::default()
        };
        let slot = LibraryRep::from(Minkowski {})
            .new_rep(4)
            .to_symbolic([index.clone()]);
        aliases.slot_typst(&slot, &settings)
    }

    /// An explicit index whose symbol displays as `display`.
    fn explicit_index(name: &str, display: &IndexDisplay) -> Atom {
        let name = NamespacedSymbol::parse(name);
        let symbol = Symbol::get_symbol(name.clone()).unwrap_or_else(|| {
            SymbolBuilder::new(name)
                .with_tags([&SPENSO_TAG.index])
                .with_user_data(display.symbol_user_data())
                .build()
                .unwrap()
        });
        Atom::var(symbol)
    }

    /// The label key of the first Minkowski letter `μ` with subscript `subscript`.
    fn mu_key(subscript: IndexDisplay) -> String {
        let palette = LibraryRep::from(Minkowski {})
            .metadata()
            .unwrap()
            .index_palette;
        IndexAliases::label_key(&palette.resolve(1).unwrap().with_bottom(subscript))
    }

    /// With the eight-letter Minkowski palette from position 1, the explicit
    /// index 33 reads `μ_4`, the graph label of `hedge(4, 1)`. Both spell their
    /// subscript as the number 4, so their label keys agree, and the graph style
    /// gives the half-edge a longer spelling instead of a duplicate label.
    #[test]
    fn graph_labels_never_repeat_explicit_labels() {
        let palette = LibraryRep::from(Minkowski {})
            .metadata()
            .unwrap()
            .index_palette;
        let IndexPalette::Cyclic { start, labels } = &palette else {
            panic!("the Minkowski palette is cyclic");
        };
        assert_eq!((*start, labels.len()), (1, 8));
        let explicit = Atom::num(33);
        let hedge = graph_index("gammalooprs::hedge", &[4, 1]);
        let (head, arguments) = IndexAliases::compound(hedge.as_view()).unwrap();
        assert_eq!(
            IndexAliases::graph_subscripts(head, &arguments),
            [
                IndexDisplay::Number(4),
                IndexDisplay::Text("h4".to_owned()),
                IndexDisplay::Text("h(4,1)".to_owned()),
            ]
        );
        let mu_4 = IndexAliases::label_key(&palette.resolve(33).unwrap());
        assert_eq!(mu_4, mu_key(IndexDisplay::Number(4)));

        let alone = IndexAliases::for_slots(minkowski_slots(slice::from_ref(&hedge)), "graph");
        assert_eq!(graph_label(&alone, &hedge), mu_4);
        let together =
            IndexAliases::for_slots(minkowski_slots(&[explicit.clone(), hedge.clone()]), "graph");
        assert_eq!(graph_label(&together, &explicit), mu_4);
        assert_eq!(
            graph_label(&together, &hedge),
            mu_key(IndexDisplay::Text("h4".to_owned()))
        );
        assert_eq!(graph_typst(&together, &explicit), "italic(μ)_(4)");
        assert_eq!(
            graph_typst(&together, &hedge),
            r#"italic(μ)_(upright("h4"))"#
        );
    }

    /// Extra slots never take a graph label of the base: the explicit extra
    /// index 33 moves from `μ_4`, which the base half-edge 4 keeps, to the next
    /// free palette label `ν_4`.
    #[test]
    fn explicit_extra_slots_never_reuse_base_graph_labels() {
        let rep = LibraryRep::from(Minkowski {});
        let palette = rep.metadata().unwrap().index_palette;
        let explicit = Atom::num(33);
        let hedge = graph_index("gammalooprs::hedge", &[4, 1]);
        let base = minkowski_slots(slice::from_ref(&hedge));
        let alone = IndexAliases::for_slots(base.clone(), "graph");
        let extended = IndexAliases::for_slots_with_base(
            base,
            minkowski_slots(slice::from_ref(&explicit)),
            "graph",
        );
        let key = (rep.symbol(), hedge.clone());
        assert_eq!(extended.entries[&key], alone.entries[&key]);
        let mu_4 = IndexAliases::label_key(&palette.resolve(33).unwrap());
        assert_eq!(graph_label(&extended, &hedge), mu_4);
        assert_eq!(
            extended.entries[&(rep.symbol(), explicit.clone())],
            (Some(34), palette.resolve(34).unwrap())
        );
        assert_ne!(graph_label(&extended, &explicit), mu_4);
    }

    /// Every spelling of a graph identity that explicit indices show moves the
    /// graph index on: `hedge(4, 1)` past `μ_4` and `μ_(h4)` to `μ_(h(4,1))`, and
    /// past that to its alphabet label `λ`, and `edge(2, 1)` past `μ_(e2)` to
    /// `μ_(e(2,1))`, while `hedge(4, 2)` keeps `μ_(4.2)`.
    #[test]
    fn graph_labels_move_past_every_occupied_spelling() {
        let rep = LibraryRep::from(Minkowski {});
        let palette = rep.metadata().unwrap().index_palette;
        let mu = palette.resolve(1).unwrap();
        let text = |subscript: &str| IndexDisplay::Text(subscript.to_owned());
        let explicit = |name: &str, subscript: &str| {
            explicit_index(name, &mu.clone().with_bottom(text(subscript)))
        };
        let hedge = graph_index("gammalooprs::hedge", &[4, 1]);
        let second = graph_index("gammalooprs::hedge", &[4, 2]);
        let edge = graph_index("gammalooprs::edge", &[2, 1]);
        let indices = vec![
            Atom::num(33),
            explicit("display_graph_tests::mu_h4", "h4"),
            explicit("display_graph_tests::mu_e2", "e2"),
            hedge.clone(),
            second.clone(),
            edge.clone(),
        ];
        let aliases = IndexAliases::for_slots(minkowski_slots(&indices), "graph");
        assert_eq!(graph_label(&aliases, &indices[1]), mu_key(text("h4")));
        assert_eq!(graph_label(&aliases, &hedge), mu_key(text("h(4,1)")));
        assert_eq!(graph_label(&aliases, &second), mu_key(text("4.2")));
        assert_eq!(graph_label(&aliases, &edge), mu_key(text("e(2,1)")));
        assert_eq!(
            graph_typst(&aliases, &indices[1]),
            r#"italic(μ)_(upright("h4"))"#
        );
        assert_eq!(
            graph_typst(&aliases, &hedge),
            r#"italic(μ)_(upright("h(4,1)"))"#
        );

        let indices = [
            indices,
            vec![explicit("display_graph_tests::mu_h_4_1", "h(4,1)")],
        ]
        .concat();
        let aliases = IndexAliases::for_slots(minkowski_slots(&indices), "graph");
        assert_eq!(
            aliases.entries[&(rep.symbol(), hedge.clone())],
            (Some(5), palette.resolve(5).unwrap())
        );
        let labels = indices
            .iter()
            .map(|index| graph_label(&aliases, index))
            .collect::<HashSet<_>>();
        assert_eq!(labels.len(), indices.len(), "{labels:?}");
    }

    /// An explicit extra slot whose label a base slot already shows moves to a
    /// free label, like a generated one, and every base label stays fixed.
    #[test]
    fn explicit_extra_slots_never_reuse_base_labels() {
        let rep = LibraryRep::from(Minkowski {});
        let slots = |indices: &[Atom]| {
            let (mut seen, mut slots) = (HashSet::new(), Vec::new());
            for index in indices {
                let slot = rep.new_rep(4).to_symbolic([index.clone()]);
                IndexAliases::collect_slots(slot.as_view(), &mut seen, &mut slots);
            }
            slots
        };
        let label = |aliases: &IndexAliases, index: &Atom| {
            let slot = rep.new_rep(4).to_symbolic([index.clone()]);
            aliases.slot_plain(&slot, &TensorDisplaySettings::default())
        };
        let hedge_index = graph_index("gammalooprs::hedge", &[0, 1]);
        let base = slots(slice::from_ref(&hedge_index));
        let alone = IndexAliases::for_slots(base.clone(), "alphabet");
        let mu = label(&alone, &hedge_index);
        // Alone, the explicit index 1 shows the same first letter.
        assert_eq!(label(&alone, &Atom::num(1)), mu);

        let (explicit, free) = (Atom::num(1), Atom::num(3));
        let extended = IndexAliases::for_slots_with_base(
            base,
            slots(&[explicit.clone(), free.clone()]),
            "alphabet",
        );
        let key = (rep.symbol(), hedge_index.clone());
        assert_eq!(extended.entries[&key], alone.entries[&key]);
        assert_eq!(label(&extended, &hedge_index), mu);
        let moved = label(&extended, &explicit);
        assert_ne!(moved, mu);
        // An explicit extra label that the base leaves free stays its own.
        assert_eq!(label(&extended, &free), label(&alone, &free));
        assert!(!extended.entries.contains_key(&(rep.symbol(), free.clone())));
        assert_ne!(moved, label(&extended, &free));
        // Exporting Typst records handles displaced numeric extra indices too.
        let typst = extended.typst_source("alphabet");
        assert!(typst.contains(r#"("spenso::mink",1,none,"#), "{typst}");
    }

    #[test]
    fn slot_labels_are_the_index_labels_of_tensor_notation() {
        let rep = LibraryRep::from(Minkowski {});
        let tensor_symbol = tensor_symbol!("display_slot_tests::T");
        for index in [
            graph_index("gammalooprs::edge", &[4, 1]),
            Atom::num(3),
            graph_index("gammalooprs::edge", &[0, 2]),
        ] {
            let slot = rep.new_rep(4).to_symbolic([index.clone()]);
            let tensor = FunctionBuilder::new(tensor_symbol)
                .add_arg(slot.clone())
                .finish();
            for style in ["alphabet", "graph", "raw"] {
                let aliases = IndexAliases::for_atom(&tensor, style);
                let settings = TensorDisplaySettings {
                    index_style: style.to_owned(),
                    ..TensorDisplaySettings::default()
                };
                let notation = TensorNotation::new(tensor.as_view(), &aliases);
                let mathml = notation.export(&settings.mathml_options()).unwrap();
                let label = aliases.slot_mathml(&slot, &settings).unwrap();
                assert!(mathml.contains(&label), "{style}: {label} in {mathml}");
                for mode in [TensorDisplayMode::Plain, TensorDisplayMode::Typst] {
                    let text = notation.format(&settings.render_options(mode));
                    let label = aliases.slot_text(&slot, &settings, mode);
                    assert!(text.contains(&label), "{style}: {label} in {text}");
                }
            }
        }
    }

    #[test]
    fn colliding_preferred_positions_near_the_last_position_are_displaced() {
        let last = IndexAliases::last_position();
        let hedge = |owner| graph_index("gammalooprs::hedge", &[owner, 1]);
        let edge = |owner| graph_index("gammalooprs::edge", &[owner, 1]);
        let mut indices = (0..7).map(hedge).collect::<Vec<_>>();
        indices.extend((0..2).map(edge));
        let preferred = |index: &Atom, start| {
            let (head, arguments) = IndexAliases::compound(index.as_view()).unwrap();
            IndexAliases::alphabet_position(index.as_view(), head, &arguments, start, 4)
        };
        // A palette starting at `last - 12` leaves nine lane positions after its first
        // cycle, too few for exact ranks: edge(0, 1) and edge(1, 1) both prefer
        // `last - 7`. Starting at `last - 16` leaves thirteen, one exact rank per lane,
        // so hedge(5, 1) and hedge(6, 1) share their hashed position `last - 7`.
        for (start, colliding) in [
            (last - 12, [edge(0), edge(1)]),
            (last - 16, [hedge(5), hedge(6)]),
        ] {
            let [first, second] = colliding.map(|index| preferred(&index, start));
            assert_eq!((first, second), (last - 7, last - 7));
            let rep = LibraryRep::new_dual_with_index_palette(
                &format!("display_index_tests::near_last_{}", last - start),
                IndexPalette::cyclic(
                    start,
                    ["alpha", "beta", "gamma", "delta"]
                        .map(|name| IndexDisplay::symbol(name).unwrap()),
                )
                .unwrap(),
            )
            .unwrap();
            let tensor = indices.iter().fold(
                FunctionBuilder::new(tensor_symbol!("display_index_tests::NearLast")),
                |tensor, index| tensor.add_arg(rep.to_symbolic([Atom::num(4), index.clone()])),
            );
            // The allocator displaces each collision to a distinct free label.
            let aliases = IndexAliases::for_atom(&tensor.finish(), "alphabet");
            assert_eq!(aliases.entries.len(), indices.len());
            let positions = aliases
                .entries
                .values()
                .map(|(position, _)| position.unwrap())
                .collect::<HashSet<_>>();
            assert_eq!(positions.len(), indices.len(), "{positions:?}");
            assert!(
                positions
                    .iter()
                    .all(|position| (start..=last).contains(position))
            );
            let labels = aliases
                .entries
                .values()
                .map(|(_, display)| IndexAliases::label_key(display))
                .collect::<HashSet<_>>();
            assert_eq!(labels.len(), indices.len());
        }
    }

    #[test]
    fn palette_positions_reserve_the_first_cycle_and_stay_injective() {
        let heads = ["hedge", "edge", "vertex", "custom"].map(|head| {
            graph_index(&format!("gammalooprs::{head}"), &[1])
                .as_fun_view()
                .unwrap()
                .get_symbol()
        });
        for last in [u64::from(u32::MAX), i64::MAX.unsigned_abs()] {
            for letters in [1, 2, 3, 4, 64] {
                for start in [0, 1, 1000] {
                    let mut positions = HashSet::new();
                    for (kind, head) in heads.iter().enumerate() {
                        // The name hash of other heads lifts their pairings above the
                        // exact ranks of 32-bit targets beyond a few owners.
                        let owners = if kind < 3 {
                            3 * letters as usize + 10
                        } else {
                            8
                        };
                        for owner in 0..owners {
                            for local in [None, Some(0), Some(1), Some(2), Some(7)] {
                                let arguments = match local {
                                    Some(local) => vec![owner, local],
                                    None => vec![owner],
                                };
                                let (lane, rank) = IndexAliases::alphabet_lane(*head, &arguments);
                                let position = IndexAliases::palette_position(
                                    lane, rank, 7, start, letters, last,
                                );
                                assert!(positions.insert(position), "{arguments:?} {position}");
                                if kind == 0 && local == Some(1) && (owner as u64) < letters {
                                    assert_eq!(position, start + owner as u64);
                                } else {
                                    assert!(position >= start + letters, "{position}");
                                }
                            }
                        }
                    }
                }
                // Palettes that start near the last position stay in range, and
                // reserve the first cycle whenever a position follows it.
                for start in last - letters - 9..=last {
                    for (kind, head) in heads.iter().enumerate() {
                        for owner in [0, 1, letters as usize, usize::MAX] {
                            let arguments = [owner, 1];
                            let (lane, rank) = IndexAliases::alphabet_lane(*head, &arguments);
                            for hash in [0, u64::MAX] {
                                let position = IndexAliases::palette_position(
                                    lane, rank, hash, start, letters, last,
                                );
                                assert!((start..=last).contains(&position), "{position}");
                                if last - start >= letters {
                                    let primary = kind == 0 && (owner as u64) < letters;
                                    assert_eq!(position < start + letters, primary);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}
