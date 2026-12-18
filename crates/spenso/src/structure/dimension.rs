#[cfg(feature = "symbolica")]
use std::cell::RefCell;

#[cfg(feature = "symbolica")]
use ahash::AHashMap;
#[cfg(feature = "symbolica")]
use bincode::de::Decoder;
#[cfg(feature = "symbolica")]
use bincode::enc::Encoder;
#[cfg(feature = "symbolica")]
use bincode::error::{DecodeError, EncodeError};
#[cfg(feature = "symbolica")]
use bincode::{Decode, Encode};
use derive_more::Display;
#[cfg(feature = "symbolica")]
use serde::de::Error as DeError;
use serde::{Deserialize, Serialize};
#[cfg(feature = "symbolica")]
use serde::{Deserializer, Serializer};
#[cfg(feature = "symbolica")]
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol, UserData};
#[cfg(feature = "symbolica")]
use symbolica::coefficient::CoefficientView;
#[cfg(feature = "symbolica")]
use symbolica::printer::{Precedence, PrintContext, PrintFragment, PrintOutput, RenderExt};
#[cfg(feature = "symbolica")]
use symbolica::state::HasStateMap;
#[cfg(feature = "symbolica")]
use symbolica::{function, symbol, try_parse};
#[cfg(feature = "symbolica")]
use symbolica_utils::{InternedAtomId, SerializableSymbol};
use thiserror::Error;

#[cfg(feature = "symbolica")]
use crate::network::library::symbolic::MetricNormalization;
#[cfg(feature = "symbolica")]
use crate::shadowing::symbolica_utils::SpensoPrintSettings;

/// The dimension of a representation.
///
/// Variants are ordered `Concrete < Symbolic < Expr < Slice`, comparing
/// payloads within a variant, which gives a total order consistent with
/// equality.
///
/// Equality is identity, not cardinality: the four-dimensional slice
/// `slice(d, 0, 4)` of a `d`-dimensional space differs from the concrete
/// dimension `4`, although [`usize::try_from`] gives both the size `4`.
///
/// ```
/// # #[cfg(feature = "symbolica")]
/// # {
/// use spenso::structure::dimension::Dimension;
/// use symbolica::parse;
///
/// let adjoint = parse!("dimension_doc::nc^2 - 1");
/// let dimension = Dimension::try_from(adjoint.as_view())?;
///
/// assert!(matches!(dimension, Dimension::Expr(_)));
/// assert_eq!(dimension.to_symbolic(), adjoint);
/// assert!(Dimension::Concrete(4) < dimension);
/// # }
/// # Ok::<(), spenso::structure::dimension::DimensionError>(())
/// ```
#[derive(
    Debug,
    Copy,
    Clone,
    Eq,
    PartialEq,
    Ord,
    PartialOrd,
    Hash,
    Display,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
    // bincode_trait_derive::BorrowDecodeFromDecode,
)]
#[cfg_attr(
    feature = "symbolica",
    trait_decode(trait = symbolica::state::HasStateMap),
)]
pub enum Dimension {
    Concrete(usize),
    #[cfg(feature = "symbolica")]
    Symbolic(SerializableSymbol),
    /// A composite algebraic dimension such as `Nc^2 - 1` or `4 - 2*eps`; see
    /// [`CompositeDimension`] for the admitted expressions.
    #[cfg(feature = "symbolica")]
    Expr(CompositeDimension),
    /// An orthogonal coordinate subspace `slice(root, offset, len)` of a
    /// non-slice root dimension; see [`SliceDimension`].
    #[cfg(feature = "symbolica")]
    Slice(SliceDimension),
}

impl Dimension {
    pub fn new_concrete(value: usize) -> Self {
        Self::Concrete(value)
    }

    #[cfg(feature = "symbolica")]
    pub fn to_symbolic(&self) -> Atom {
        match self {
            Self::Concrete(c) => Atom::num(*c as i64),
            Self::Symbolic(s) => Atom::var((*s).into()),
            Self::Expr(expression) => expression.to_atom(),
            Self::Slice(slice) => slice.to_atom(),
        }
    }

    /// The number of coordinates: the length of a slice, otherwise the
    /// dimension itself; see the [example](SliceDimension).
    pub fn size(self) -> Dimension {
        match self {
            #[cfg(feature = "symbolica")]
            Self::Slice(slice) => slice.len(),
            _ => self,
        }
    }

    /// The space a slice belongs to, otherwise the dimension itself; see the
    /// [example](SliceDimension).
    pub fn root(self) -> Dimension {
        match self {
            #[cfg(feature = "symbolica")]
            Self::Slice(slice) => slice.root(),
            _ => self,
        }
    }

    /// The first root coordinate of a slice, otherwise `0`; see the
    /// [example](SliceDimension).
    pub fn offset(self) -> Dimension {
        match self {
            #[cfg(feature = "symbolica")]
            Self::Slice(slice) => slice.offset(),
            _ => Self::Concrete(0),
        }
    }

    /// The `len` coordinates of this space starting at `offset`, as a slice of
    /// its root.
    ///
    /// Slicing a slice composes offsets, so the result is always a slice of a
    /// non-slice root. Concrete bounds are checked against [`Self::size`]
    /// before composing. Selecting every coordinate returns `self` unchanged.
    /// Symbolic bounds stay algebraic; no relation between symbols, such as
    /// `4 + dh = d`, is assumed.
    ///
    /// # Errors
    ///
    /// Returns [`DimensionError::NestedSlice`] when `offset` or `len` is itself
    /// a slice, and [`DimensionError::SliceOutOfBounds`] when concrete bounds
    /// exceed the size of `self`.
    ///
    /// ```
    /// use spenso::structure::dimension::{Dimension, DimensionError};
    /// use symbolica::symbol;
    ///
    /// let d = Dimension::from(symbol!("slice_doc::d"));
    /// let physical = d.slice(0, 4)?;
    /// assert_eq!(physical.size(), Dimension::Concrete(4));
    /// assert_ne!(physical, Dimension::Concrete(4));
    ///
    /// // Offsets compose onto the root, after checking the inner bounds.
    /// let spatial = physical.slice(1, 3)?;
    /// assert_eq!(spatial, d.slice(1, 3)?);
    /// assert!(matches!(
    ///     physical.slice(2, 3),
    ///     Err(DimensionError::SliceOutOfBounds { .. })
    /// ));
    ///
    /// // The full slice is the space itself.
    /// assert_eq!(physical.slice(0, 4)?, physical);
    /// assert_eq!(d.slice(0, d)?, d);
    /// # Ok::<(), DimensionError>(())
    /// ```
    #[cfg(feature = "symbolica")]
    pub fn slice(
        self,
        offset: impl Into<Dimension>,
        len: impl Into<Dimension>,
    ) -> Result<Dimension, DimensionError> {
        let offset = SliceDimension::bound(offset.into())?;
        let len = SliceDimension::bound(len.into())?;
        let size = self.size();
        SliceDimension::check_bounds(size, offset, len)?;
        if offset == Self::Concrete(0) && len == size {
            return Ok(self);
        }
        let offset = self.offset().checked_add(offset)?;
        let slice = function!(
            DIMENSION_SYMBOLS.slice,
            self.root().to_symbolic(),
            offset.to_symbolic(),
            len.to_symbolic()
        );
        Self::try_from(slice.as_view())
    }

    /// How the coordinates of `self` relate to those of `other`.
    ///
    /// Dimensions with different roots are [`SliceRelation::Unrelated`], and a
    /// slice lies within its root. Two slices of one root compare their
    /// half-open coordinate intervals `[offset, offset + len)` only where a
    /// difference of endpoints is an exact integer, concretely or
    /// algebraically, as for the endpoints `4` and `4 + dh`. A zero-length
    /// slice is disjoint from every other slice. A partial overlap needs a
    /// concrete positive length, since a symbolic one may vanish. Anything else
    /// is [`SliceRelation::Unknown`].
    ///
    /// ```
    /// use spenso::structure::dimension::{Dimension, DimensionError, SliceRelation};
    /// use symbolica::symbol;
    ///
    /// let d = Dimension::from(symbol!("relation_doc::d"));
    /// let dh = Dimension::from(symbol!("relation_doc::dh"));
    /// let physical = d.slice(0, 4)?;
    /// let extra = d.slice(4, dh)?;
    ///
    /// assert_eq!(physical.relation(d), SliceRelation::Within);
    /// assert_eq!(d.relation(physical), SliceRelation::Contains);
    /// assert_eq!(physical.relation(extra), SliceRelation::Disjoint);
    /// assert_eq!(
    ///     d.slice(0, 2)?.relation(d.slice(1, 3)?),
    ///     SliceRelation::Overlap(d.slice(1, 1)?)
    /// );
    /// assert_eq!(physical.relation(Dimension::Concrete(4)), SliceRelation::Unrelated);
    /// # Ok::<(), DimensionError>(())
    /// ```
    #[cfg(feature = "symbolica")]
    pub fn relation(self, other: Dimension) -> SliceRelation {
        if self == other {
            return SliceRelation::Same;
        }
        let root = self.root();
        if root != other.root() {
            return SliceRelation::Unrelated;
        }
        if !matches!(self, Self::Slice(_)) {
            return SliceRelation::Contains;
        }
        if !matches!(other, Self::Slice(_)) {
            return SliceRelation::Within;
        }
        let (first_offset, first_len) = (self.offset(), self.size());
        let (second_offset, second_len) = (other.offset(), other.size());
        if first_len == Self::Concrete(0) || second_len == Self::Concrete(0) {
            return SliceRelation::Disjoint;
        }
        let (Ok(first_end), Ok(second_end)) = (
            first_offset.checked_add(first_len),
            second_offset.checked_add(second_len),
        ) else {
            return SliceRelation::Unknown;
        };
        let at_least = |minuend: Dimension, subtrahend: Dimension| {
            Self::exact_difference(minuend, subtrahend).is_some_and(|difference| difference >= 0)
        };
        if at_least(second_offset, first_end) || at_least(first_offset, second_end) {
            return SliceRelation::Disjoint;
        }
        let (Some(start), Some(end)) = (
            Self::exact_difference(first_offset, second_offset),
            Self::exact_difference(second_end, first_end),
        ) else {
            return SliceRelation::Unknown;
        };
        if start >= 0 && end >= 0 {
            return SliceRelation::Within;
        }
        if start <= 0 && end <= 0 {
            return SliceRelation::Contains;
        }
        let start = if start > 0 {
            first_offset
        } else {
            second_offset
        };
        let end = if end > 0 { first_end } else { second_end };
        // A symbolic length, even a bare variable, may be zero or negative, in
        // which case the slices are disjoint.
        Self::exact_difference(end, start)
            .and_then(|len| usize::try_from(len).ok())
            .filter(|len| *len > 0)
            .and_then(|len| root.slice(start, len).ok())
            .map_or(SliceRelation::Unknown, SliceRelation::Overlap)
    }

    /// Add two dimensions, concretely when possible and otherwise through
    /// Symbolica's algebraic normalization.
    #[cfg(feature = "symbolica")]
    fn checked_add(self, other: Dimension) -> Result<Dimension, DimensionError> {
        match (self, other) {
            (Self::Concrete(first), Self::Concrete(second)) => first
                .checked_add(second)
                .map(Self::Concrete)
                .ok_or(DimensionError::TooLarge),
            _ => Self::try_from((self.to_symbolic() + other.to_symbolic()).as_view()),
        }
    }

    /// The exact integer `minuend - subtrahend`, if the difference is one.
    #[cfg(feature = "symbolica")]
    pub(crate) fn exact_difference(minuend: Dimension, subtrahend: Dimension) -> Option<i128> {
        match (minuend, subtrahend) {
            (Self::Concrete(minuend), Self::Concrete(subtrahend)) => {
                Some(i128::try_from(minuend).ok()? - i128::try_from(subtrahend).ok()?)
            }
            _ => {
                // Symbolica keeps a negated sum unexpanded.
                let difference = (minuend.to_symbolic() - subtrahend.to_symbolic()).expand();
                i64::try_from(difference.as_view()).ok().map(i128::from)
            }
        }
    }
}

/// How two dimensions share coordinates, from [`Dimension::relation`].
///
/// The relation is read from `self` towards `other`: [`Self::Within`] means
/// every coordinate of `self` belongs to `other`.
///
/// ```
/// use spenso::structure::dimension::{Dimension, DimensionError, SliceRelation};
///
/// let spacetime = Dimension::Concrete(4);
/// let time = spacetime.slice(0, 1)?;
/// let space = spacetime.slice(1, 3)?;
/// assert_eq!(time.relation(space), SliceRelation::Disjoint);
/// assert_eq!(space.relation(spacetime), SliceRelation::Within);
/// assert_eq!(spacetime.relation(time), SliceRelation::Contains);
/// # Ok::<(), DimensionError>(())
/// ```
#[cfg(feature = "symbolica")]
#[derive(Debug, Copy, Clone, Eq, PartialEq, Hash)]
pub enum SliceRelation {
    /// Both are the same dimension.
    Same,
    /// `self` is a proper subspace of `other`.
    Within,
    /// `other` is a proper subspace of `self`.
    Contains,
    /// The spaces share no coordinate.
    Disjoint,
    /// The spaces share exactly the coordinates of the given slice, and each
    /// also has coordinates outside it.
    Overlap(Dimension),
    /// The dimensions are not subspaces of one root.
    Unrelated,
    /// The relation cannot be proven from the exact offsets and lengths.
    Unknown,
}

/// Symbols that spell structured dimensions.
///
/// They are registered when Symbolica initializes, so parsing a serialized
/// slice always reaches the normalizing head.
///
/// ```
/// use spenso::structure::dimension::{DIMENSION_SYMBOLS, Dimension};
/// use symbolica::{function, symbol};
///
/// let d = symbol!("dimension_symbols_doc::d");
/// let full = function!(DIMENSION_SYMBOLS.slice, d, 0, d);
/// assert_eq!(Dimension::try_from(full.as_view()).unwrap(), Dimension::from(d));
/// ```
#[cfg(feature = "symbolica")]
pub struct DimensionSymbols {
    /// The slice head `spenso::slice(root, offset, len)`; see
    /// [`SliceDimension`].
    pub slice: Symbol,
}

#[cfg(feature = "symbolica")]
crate::symbolica_init_lazy_static! {
    pub static DIMENSION_SYMBOLS, DIMENSION_SYMBOLS_INNER: DimensionSymbols = || DimensionSymbols {
        slice: symbol!(
            "slice",
            print = SliceDimension::print,
            norm = |value, out| {
                if let Some(normalized) = SliceDimension::normalize(value) {
                    **out = normalized;
                }
            }
        ),
    };
}

/// The bounds of a validated slice.
#[cfg(feature = "symbolica")]
#[derive(Clone, Copy)]
struct SliceBounds {
    root: Dimension,
    offset: Dimension,
    len: Dimension,
}

#[cfg(feature = "symbolica")]
impl SliceBounds {
    /// Whether the slice selects every coordinate of its root.
    fn is_full(self) -> bool {
        self.offset == Dimension::Concrete(0) && self.len == self.root
    }
}

#[cfg(feature = "symbolica")]
thread_local! {
    /// Interning is bijective and lasts for the process, so the bounds read
    /// from an interned slice never change. Contraction loops query the
    /// offset and length per coordinate, which must not copy the atom.
    static SLICE_BOUNDS: RefCell<AHashMap<SliceDimension, SliceBounds>> =
        RefCell::new(AHashMap::new());
}

/// The number of slices whose bounds one thread remembers. A full cache is
/// cleared, since its entries can be read again from the interned slices.
#[cfg(feature = "symbolica")]
const SLICE_BOUNDS_CAPACITY: usize = 4096;

/// An orthogonal coordinate subspace `spenso::slice(root, offset, len)`: the
/// `len` coordinates of `root` starting at `offset`.
///
/// `root`, `offset` and `len` are non-slice dimensions; nested slices are
/// flattened by composing offsets. Concrete bounds satisfy
/// `offset + len <= root`, and the full slice `slice(n, 0, n)` is always
/// written as `n` itself, including after a substitution such as `d -> 4`. A
/// zero-length slice is valid and has no coordinates. Each constructor
/// enforces these invariants, including serde and bincode decoding.
///
/// A slice is an exact subspace identity: two slots contract only when their
/// slices are equal, while [`usize::try_from`] gives the number of coordinates
/// for numeric storage.
///
/// ```
/// use spenso::structure::dimension::{Dimension, DimensionError, SliceDimension};
/// use symbolica::{parse, symbol};
///
/// let d = Dimension::from(symbol!("slice_dimension_doc::d"));
/// let Dimension::Slice(extra) = d.slice(4, symbol!("slice_dimension_doc::dh"))? else {
///     unreachable!("a proper subspace is a slice")
/// };
/// assert_eq!(extra.root(), d);
/// assert_eq!(extra.offset(), Dimension::Concrete(4));
/// assert_eq!(Dimension::Slice(extra).size(), extra.len());
/// assert_eq!(SliceDimension::try_from(extra.to_atom().as_view())?, extra);
///
/// // The full slice normalizes to its root; out-of-bounds slices are rejected.
/// let full = parse!("spenso::slice(slice_dimension_doc::d, 0, slice_dimension_doc::d)");
/// assert_eq!(Dimension::try_from(full.as_view())?, d);
/// assert!(SliceDimension::try_from(parse!("spenso::slice(4, 2, 3)").as_view()).is_err());
/// # Ok::<(), DimensionError>(())
/// ```
#[cfg(feature = "symbolica")]
#[derive(
    Debug,
    Copy,
    Clone,
    Eq,
    PartialEq,
    Ord,
    PartialOrd,
    Hash,
    Display,
    bincode_trait_derive::BorrowDecodeFromDecode,
)]
#[trait_decode(trait = symbolica::state::HasStateMap)]
pub struct SliceDimension(InternedAtomId);

#[cfg(feature = "symbolica")]
impl SliceDimension {
    /// Build `slice(root, offset, len)` without composing nested slices; see
    /// [`Dimension::slice`] for the composing constructor.
    ///
    /// # Errors
    ///
    /// Returns [`DimensionError::NestedSlice`] if any argument is a slice,
    /// [`DimensionError::SliceOutOfBounds`] if concrete bounds exceed `root`,
    /// and [`DimensionError::FullSlice`] if the slice selects all of `root`.
    ///
    /// ```
    /// use spenso::structure::dimension::{Dimension, DimensionError, SliceDimension};
    ///
    /// let space = SliceDimension::new(Dimension::Concrete(4), 1, 3)?;
    /// assert_eq!(Dimension::Slice(space), Dimension::Concrete(4).slice(1, 3)?);
    /// assert!(matches!(
    ///     SliceDimension::new(Dimension::Concrete(4), 0, 4),
    ///     Err(DimensionError::FullSlice(_))
    /// ));
    /// # Ok::<(), DimensionError>(())
    /// ```
    pub fn new(
        root: Dimension,
        offset: impl Into<Dimension>,
        len: impl Into<Dimension>,
    ) -> Result<Self, DimensionError> {
        let bounds = SliceBounds {
            root: Self::bound(root)?,
            offset: Self::bound(offset.into())?,
            len: Self::bound(len.into())?,
        };
        Self::check_bounds(bounds.root, bounds.offset, bounds.len)?;
        let slice = function!(
            DIMENSION_SYMBOLS.slice,
            bounds.root.to_symbolic(),
            bounds.offset.to_symbolic(),
            bounds.len.to_symbolic()
        );
        if bounds.is_full() {
            return Err(DimensionError::FullSlice(slice));
        }
        Self::try_from(slice.as_view())
    }

    /// The space this slice belongs to; see the [example](Self).
    pub fn root(self) -> Dimension {
        self.bounds().root
    }

    /// The first selected coordinate of the root; see the [example](Self).
    pub fn offset(self) -> Dimension {
        self.bounds().offset
    }

    /// The number of selected coordinates; see the [example](Self).
    // A slice length is a dimension, possibly symbolic, not a collection size.
    #[allow(clippy::len_without_is_empty)]
    pub fn len(self) -> Dimension {
        self.bounds().len
    }

    /// A copy of the slice expression; see the [example](Self).
    ///
    /// # Panics
    ///
    /// Panics if the process-wide atom interner lock was poisoned.
    pub fn to_atom(self) -> Atom {
        self.0.to_atom()
    }

    fn bounds(self) -> SliceBounds {
        if let Some(bounds) = SLICE_BOUNDS.with(|cache| cache.borrow().get(&self).copied()) {
            return bounds;
        }
        let atom = self.0.to_atom();
        let bounds = Self::components(atom.as_view())
            .expect("an interned slice dimension was validated before interning");
        self.remember(bounds);
        bounds
    }

    fn remember(self, bounds: SliceBounds) {
        SLICE_BOUNDS.with(|cache| {
            let mut cache = cache.borrow_mut();
            if cache.len() >= SLICE_BOUNDS_CAPACITY {
                cache.clear();
            }
            cache.insert(self, bounds);
        });
    }

    /// Borrow `[root, offset, len]` of slice syntax without validating them.
    pub(crate) fn arguments(value: AtomView<'_>) -> Option<[AtomView<'_>; 3]> {
        match value {
            AtomView::Fun(slice)
                if slice.get_symbol() == DIMENSION_SYMBOLS.slice && slice.get_nargs() == 3 =>
            {
                Some([slice.get(0), slice.get(1), slice.get(2)])
            }
            _ => None,
        }
    }

    /// Admit a slice argument: any dimension except a slice.
    fn bound(dimension: Dimension) -> Result<Dimension, DimensionError> {
        if let Dimension::Slice(slice) = dimension {
            Err(DimensionError::NestedSlice(slice.to_atom()))
        } else {
            Ok(dimension)
        }
    }

    fn bound_from_view(value: AtomView<'_>) -> Result<Dimension, DimensionError> {
        Self::bound(Dimension::try_from(value)?)
    }

    /// Check `offset + len <= size` as far as the bounds are concrete.
    fn check_bounds(
        size: Dimension,
        offset: Dimension,
        len: Dimension,
    ) -> Result<(), DimensionError> {
        let exceeds = match (size, offset, len) {
            (Dimension::Concrete(size), Dimension::Concrete(offset), Dimension::Concrete(len)) => {
                offset.checked_add(len).is_none_or(|end| end > size)
            }
            (Dimension::Concrete(size), Dimension::Concrete(bound), _)
            | (Dimension::Concrete(size), _, Dimension::Concrete(bound)) => bound > size,
            _ => false,
        };
        if exceeds {
            Err(DimensionError::SliceOutOfBounds { size, offset, len })
        } else {
            Ok(())
        }
    }

    /// Read and validate `slice(root, offset, len)`, except for the full-slice
    /// rule, which callers apply.
    fn components(value: AtomView<'_>) -> Result<SliceBounds, DimensionError> {
        let AtomView::Fun(slice) = value else {
            return Err(DimensionError::NotSlice(value.to_owned()));
        };
        if slice.get_symbol() != DIMENSION_SYMBOLS.slice || slice.get_nargs() != 3 {
            return Err(DimensionError::NotSlice(value.to_owned()));
        }
        let bounds = SliceBounds {
            root: Self::bound_from_view(slice.get(0))?,
            offset: Self::bound_from_view(slice.get(1))?,
            len: Self::bound_from_view(slice.get(2))?,
        };
        Self::check_bounds(bounds.root, bounds.offset, bounds.len)?;
        Ok(bounds)
    }

    /// Intern a validated proper slice and remember its bounds.
    fn intern(value: AtomView<'_>, bounds: SliceBounds) -> Self {
        let slice = Self(InternedAtomId::intern(value));
        slice.remember(bounds);
        slice
    }

    /// The intrinsic identities of a slice expression: flatten a nested slice
    /// when it fits a valid inner slice, and collapse a full slice to its root.
    /// Templates with wildcards and invalid bounds stay unchanged, so
    /// validation still rejects the latter.
    fn normalize(value: AtomView<'_>) -> Option<Atom> {
        let AtomView::Fun(slice) = value else {
            return None;
        };
        if slice.get_nargs() != 3 || MetricNormalization::has_wildcard(value) {
            return None;
        }
        let offset = Self::bound_from_view(slice.get(1)).ok()?;
        let len = Self::bound_from_view(slice.get(2)).ok()?;
        if let AtomView::Fun(inner) = slice.get(0)
            && inner.get_symbol() == slice.get_symbol()
        {
            // Both the inner slice and the bounds within it are checked before
            // flattening: the flattened slice may fit inside the root even if
            // either is invalid, which would hide the error from validation.
            let inner_bounds = Self::components(slice.get(0)).ok()?;
            Self::check_bounds(inner_bounds.len, offset, len).ok()?;
            let offset = inner_bounds.offset.checked_add(offset).ok()?;
            return Some(function!(
                slice.get_symbol(),
                inner.get(0),
                offset.to_symbolic(),
                slice.get(2)
            ));
        }
        let root = Self::bound_from_view(slice.get(0)).ok()?;
        (offset == Dimension::Concrete(0) && len == root).then(|| slice.get(0).to_owned())
    }

    /// Print `root[start:end]` in Spenso's presentation modes, deferring to
    /// the canonical function syntax otherwise.
    fn print(value: AtomView<'_>, ctx: PrintContext<'_>) -> Option<PrintOutput> {
        let options = ctx.options();
        SpensoPrintSettings::presentation(options)?;
        let AtomView::Fun(slice) = value else {
            return None;
        };
        if slice.get_nargs() != 3 {
            return None;
        }
        let colon = PrintFragment::raw(if options.mode.is_mathml() {
            "<mo>:</mo>"
        } else {
            ":"
        });
        let end = match (
            Self::bound_from_view(slice.get(1)).ok(),
            Self::bound_from_view(slice.get(2)).ok(),
        ) {
            (Some(Dimension::Concrete(0)), _) => PrintFragment::arg(2),
            (Some(Dimension::Concrete(offset)), Some(Dimension::Concrete(len)))
                if offset.checked_add(len).is_some() =>
            {
                let stop = offset + len;
                if options.mode.is_mathml() {
                    PrintFragment::raw(format!("<mn>{stop}</mn>"))
                } else {
                    PrintFragment::text(stop.to_string())
                }
            }
            _ if !options.mode.is_mathml() => {
                let stop = slice.get(1).to_owned() + slice.get(2).to_owned();
                PrintFragment::raw(stop.render().with(options).to_string())
            }
            _ => {
                let plus = PrintFragment::raw("<mo>+</mo>");
                PrintFragment::sequence([PrintFragment::arg(1), plus, PrintFragment::arg(2)])
            }
        };
        let bounds = PrintFragment::sequence([PrintFragment::arg(1), colon, end]);
        Some(
            PrintFragment::sequence([
                PrintFragment::arg(0),
                PrintFragment::fenced("[", bounds, "]"),
            ])
            .with_precedence(Precedence::Atom)
            .into(),
        )
    }
}

/// Admit a proper slice, interning it only after validation; see the
/// [example](SliceDimension).
#[cfg(feature = "symbolica")]
impl<'a> TryFrom<AtomView<'a>> for SliceDimension {
    type Error = DimensionError;

    fn try_from(value: AtomView<'a>) -> Result<Self, Self::Error> {
        let bounds = Self::components(value)?;
        if bounds.is_full() {
            return Err(DimensionError::FullSlice(value.to_owned()));
        }
        Ok(Self::intern(value, bounds))
    }
}

#[cfg(feature = "symbolica")]
impl From<SliceDimension> for Atom {
    fn from(dimension: SliceDimension) -> Self {
        dimension.to_atom()
    }
}

/// Serializes the canonical string of the slice expression.
#[cfg(feature = "symbolica")]
impl Serialize for SliceDimension {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        self.0.serialize(serializer)
    }
}

/// Parses and validates the slice; a rejected payload is never interned.
#[cfg(feature = "symbolica")]
impl<'d> Deserialize<'d> for SliceDimension {
    fn deserialize<D: Deserializer<'d>>(deserializer: D) -> Result<Self, D::Error> {
        let value = String::deserialize(deserializer)?;
        let atom = try_parse!(&value).map_err(DeError::custom)?;
        Self::try_from(atom.as_view()).map_err(DeError::custom)
    }
}

/// Encodes the slice expression, never its interning handle.
#[cfg(feature = "symbolica")]
impl Encode for SliceDimension {
    fn encode<E: Encoder>(&self, encoder: &mut E) -> Result<(), EncodeError> {
        self.0.encode(encoder)
    }
}

/// Decodes the slice expression through the supplied state map, then validates
/// it before interning, including a payload that was never normalized.
#[cfg(feature = "symbolica")]
impl<C: HasStateMap> Decode<C> for SliceDimension {
    fn decode<D: Decoder<Context = C>>(decoder: &mut D) -> Result<Self, DecodeError> {
        let atom = Atom::decode(decoder)?;
        Self::try_from(atom.as_view()).map_err(|error| DecodeError::OtherString(error.to_string()))
    }
}

/// A composite algebraic dimension, such as `Nc^2 - 1` or `4 - 2*eps`.
///
/// It is a sum, product or integer power of real rational numbers and plain
/// variables: symbols without tags, user data or a normalization callback. A
/// function, or a variable carrying any of these, could encode a tensor, an
/// index or a hidden payload. A bare number or variable is a
/// [`Dimension::Concrete`] or [`Dimension::Symbolic`] instead, so every
/// dimension has one representation. Each constructor enforces this invariant,
/// including serde and bincode decoding.
///
/// ```
/// use spenso::structure::dimension::{CompositeDimension, Dimension};
/// use symbolica::atom::Atom;
/// use symbolica::parse;
///
/// let adjoint = parse!("composite_doc::nc^2 - 1");
/// let composite = CompositeDimension::try_from(adjoint.as_view())?;
/// assert_eq!(Atom::from(composite), adjoint);
/// assert_eq!(Dimension::try_from(adjoint.as_view())?, Dimension::Expr(composite));
///
/// // A bare variable is a symbolic dimension, not a composite one.
/// assert!(CompositeDimension::try_from(parse!("composite_doc::nc").as_view()).is_err());
/// # Ok::<(), spenso::structure::dimension::DimensionError>(())
/// ```
#[cfg(feature = "symbolica")]
#[derive(
    Debug,
    Copy,
    Clone,
    Eq,
    PartialEq,
    Ord,
    PartialOrd,
    Hash,
    Display,
    bincode_trait_derive::BorrowDecodeFromDecode,
)]
#[trait_decode(trait = symbolica::state::HasStateMap)]
pub struct CompositeDimension(InternedAtomId);

#[cfg(feature = "symbolica")]
impl CompositeDimension {
    /// A copy of the composite expression; see the [example](Self).
    ///
    /// # Panics
    ///
    /// Panics if the process-wide atom interner lock was poisoned.
    pub fn to_atom(self) -> Atom {
        self.0.to_atom()
    }

    /// Whether every node of `value` is a sum, product or integer power of
    /// real rational numbers and plain variables. Integer exponents of any
    /// size are admitted, as for portable dimension cooking.
    fn is_algebraic(value: AtomView<'_>) -> bool {
        let mut algebraic = true;
        value.visitor(&mut |node| {
            algebraic &= match node {
                AtomView::Var(variable) => {
                    let symbol = variable.get_symbol();
                    matches!(symbol.get_data(), UserData::None)
                        && symbol.get_tags().is_empty()
                        && symbol.get_normalization_function().is_none()
                }
                AtomView::Num(number) => match number.get_coeff_view() {
                    CoefficientView::Natural(_, _, imaginary, _) => imaginary == 0,
                    CoefficientView::Large(_, imaginary) => imaginary.is_zero(),
                    _ => false,
                },
                AtomView::Pow(power) => matches!(
                    power.get_exp(),
                    AtomView::Num(exponent) if exponent.get_coeff_view().is_integer()
                ),
                AtomView::Add(_) | AtomView::Mul(_) => true,
                AtomView::Fun(_) => false,
            };
            algebraic
        });
        algebraic
    }
}

/// Admit a composite dimension, interning it only after validation; see the
/// [example](CompositeDimension).
#[cfg(feature = "symbolica")]
impl<'a> TryFrom<AtomView<'a>> for CompositeDimension {
    type Error = DimensionError;

    fn try_from(value: AtomView<'a>) -> Result<Self, Self::Error> {
        if matches!(
            value,
            AtomView::Add(_) | AtomView::Mul(_) | AtomView::Pow(_)
        ) && Self::is_algebraic(value)
        {
            Ok(Self(InternedAtomId::intern(value)))
        } else {
            Err(DimensionError::NotComposite(value.to_owned()))
        }
    }
}

#[cfg(feature = "symbolica")]
impl From<CompositeDimension> for Atom {
    fn from(dimension: CompositeDimension) -> Self {
        dimension.to_atom()
    }
}

/// Serializes the canonical string of the expression.
#[cfg(feature = "symbolica")]
impl Serialize for CompositeDimension {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        self.0.serialize(serializer)
    }
}

/// Parses and validates the expression; a rejected payload is never interned.
#[cfg(feature = "symbolica")]
impl<'d> Deserialize<'d> for CompositeDimension {
    fn deserialize<D: Deserializer<'d>>(deserializer: D) -> Result<Self, D::Error> {
        let value = String::deserialize(deserializer)?;
        let atom = try_parse!(&value).map_err(DeError::custom)?;
        Self::try_from(atom.as_view()).map_err(DeError::custom)
    }
}

/// Encodes the expression, never its interning handle.
#[cfg(feature = "symbolica")]
impl Encode for CompositeDimension {
    fn encode<E: Encoder>(&self, encoder: &mut E) -> Result<(), EncodeError> {
        self.0.encode(encoder)
    }
}

/// Decodes the expression through the supplied state map, then validates it
/// before interning.
#[cfg(feature = "symbolica")]
impl<C: HasStateMap> Decode<C> for CompositeDimension {
    fn decode<D: Decoder<Context = C>>(decoder: &mut D) -> Result<Self, DecodeError> {
        let atom = Atom::decode(decoder)?;
        Self::try_from(atom.as_view()).map_err(|error| DecodeError::OtherString(error.to_string()))
    }
}

#[derive(Error, Debug)]
pub enum DimensionError {
    #[error("Dimension is not concrete")]
    NotConcrete,
    #[error("Dimension too large")]
    TooLarge,
    #[error("Dimension negative")]
    Negative,
    #[error("Dimension is not natural")]
    NotNatural,
    /// An inline metric depends on the root coordinate, which is unknown for a
    /// slice with a symbolic offset.
    #[error("The metric signs of dimension {0} need a concrete slice offset")]
    UnresolvedSignature(Dimension),

    #[cfg(feature = "symbolica")]
    #[error("Dimension is not a natural number, variable or composite expression: {0}")]
    NotVarOrInt(Atom),
    #[cfg(feature = "symbolica")]
    #[error(
        "Dimension is not a composite algebraic expression of real rational numbers and plain variables: {0}"
    )]
    NotComposite(Atom),
    #[cfg(feature = "symbolica")]
    #[error("Dimension is not a slice spenso::slice(root, offset, len): {0}")]
    NotSlice(Atom),
    #[cfg(feature = "symbolica")]
    #[error("The root, offset and length of a slice must not be slices: {0}")]
    NestedSlice(Atom),
    #[cfg(feature = "symbolica")]
    #[error("A slice of {len} coordinates from offset {offset} exceeds dimension {size}")]
    SliceOutOfBounds {
        size: Dimension,
        offset: Dimension,
        len: Dimension,
    },
    #[cfg(feature = "symbolica")]
    #[error("A slice selecting its whole root must be written as the root: {0}")]
    FullSlice(Atom),
}

/// The number of coordinates, for numeric storage: a concrete dimension or a
/// slice of concrete length. Compare [`Dimension`]s for subspace identity.
#[allow(unreachable_patterns)]
impl TryFrom<Dimension> for usize {
    type Error = DimensionError;

    fn try_from(value: Dimension) -> Result<Self, Self::Error> {
        match value.size() {
            Dimension::Concrete(c) => Ok(c),
            _ => Err(DimensionError::NotConcrete),
        }
    }
}

impl From<usize> for Dimension {
    fn from(value: usize) -> Self {
        Dimension::Concrete(value)
    }
}

#[cfg(feature = "symbolica")]
impl From<Symbol> for Dimension {
    fn from(value: Symbol) -> Self {
        Dimension::Symbolic(value.into())
    }
}

/// Read a natural number, a variable, a composite algebraic expression or a
/// slice.
///
/// A bare variable becomes [`Dimension::Symbolic`] directly, whatever its tags,
/// user data or callbacks, so encoded atomic dimension symbols are preserved.
/// A sum, product or power becomes [`Dimension::Expr`] only as a
/// [`CompositeDimension`], whose variables must be plain symbols without tags,
/// user data or normalization callbacks. A `spenso::slice(root, offset, len)`
/// becomes [`Dimension::Slice`], or its root when it selects every coordinate;
/// see [`SliceDimension`]. Other functions, such as the inner representation
/// of a wrapped slot, and non-integer powers are not dimensions.
#[cfg(feature = "symbolica")]
impl<'a> TryFrom<AtomView<'a>> for Dimension {
    type Error = DimensionError;
    fn try_from(value: AtomView<'a>) -> Result<Self, Self::Error> {
        match value {
            AtomView::Var(a) => Ok(Dimension::Symbolic(a.get_symbol().into())),
            AtomView::Num(n) => match n.get_coeff_view() {
                CoefficientView::Natural(n, 1, 0, _) if n < 0 => Err(DimensionError::Negative),
                CoefficientView::Natural(n, 1, 0, _) => usize::try_from(n)
                    .map(Dimension::Concrete)
                    .map_err(|_| DimensionError::TooLarge),
                _ => Err(DimensionError::NotVarOrInt(value.to_owned())),
            },
            AtomView::Add(_) | AtomView::Mul(_) | AtomView::Pow(_) => {
                CompositeDimension::try_from(value).map(Dimension::Expr)
            }
            AtomView::Fun(function) if function.get_symbol() == DIMENSION_SYMBOLS.slice => {
                let bounds = SliceDimension::components(value)?;
                Ok(if bounds.is_full() {
                    bounds.root
                } else {
                    Dimension::Slice(SliceDimension::intern(value, bounds))
                })
            }
            AtomView::Fun(_) => Err(DimensionError::NotVarOrInt(value.to_owned())),
        }
    }
}

/// Only a concrete dimension equals a number, never a slice of that length.
#[allow(unreachable_patterns)]
impl PartialEq<usize> for Dimension {
    fn eq(&self, other: &usize) -> bool {
        match self {
            Self::Concrete(c) => c == other,
            _ => false,
        }
    }
}

#[allow(unreachable_patterns)]
impl PartialEq<Dimension> for usize {
    fn eq(&self, other: &Dimension) -> bool {
        match other {
            Dimension::Concrete(c) => c == self,
            _ => false,
        }
    }
}

#[cfg(test)]
mod tests {
    use std::cmp::Ordering;
    #[cfg(feature = "symbolica")]
    use std::io::Cursor;

    #[cfg(feature = "symbolica")]
    use bincode::config;
    #[cfg(feature = "symbolica")]
    use symbolica::state::State;
    #[cfg(feature = "symbolica")]
    use symbolica::{parse, symbol};
    #[cfg(feature = "symbolica")]
    use symbolica_utils::SerializableSymbol;

    use super::Dimension;

    #[test]
    fn dimension_order_is_total_and_consistent_with_equality() {
        let dimensions = [
            Dimension::Concrete(0),
            Dimension::Concrete(1),
            Dimension::Concrete(4),
            Dimension::Concrete(usize::MAX),
            #[cfg(feature = "symbolica")]
            Dimension::from(symbol!("dimension_order_a")),
            #[cfg(feature = "symbolica")]
            Dimension::from(symbol!("dimension_order_b")),
            #[cfg(feature = "symbolica")]
            Dimension::try_from(parse!("dimension_order_nc^2 - 1").as_view()).unwrap(),
            #[cfg(feature = "symbolica")]
            Dimension::try_from(parse!("4 - 2*dimension_order_eps").as_view()).unwrap(),
        ];

        for left in dimensions {
            for right in dimensions {
                assert_eq!(left.cmp(&right) == Ordering::Equal, left == right);
                assert_eq!(left.partial_cmp(&right), Some(left.cmp(&right)));
                assert_eq!(left.cmp(&right), right.cmp(&left).reverse());
                for third in dimensions {
                    if left <= right && right <= third {
                        assert!(left <= third, "{left:?} <= {right:?} <= {third:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn concrete_dimensions_sort_numerically() {
        let mut dimensions = [
            Dimension::Concrete(usize::MAX),
            Dimension::Concrete(4),
            Dimension::Concrete(0),
            Dimension::Concrete(1),
            Dimension::Concrete(4),
        ];
        dimensions.sort();
        assert_eq!(
            dimensions.map(|dim| usize::try_from(dim).unwrap()),
            [0, 1, 4, 4, usize::MAX]
        );
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn symbolic_dimensions_follow_serializable_symbol_order_after_concrete() {
        let mut symbols: [SerializableSymbol; 2] = [
            symbol!("dimension_sort_a").into(),
            symbol!("dimension_sort_b").into(),
        ];
        symbols.sort();
        let [first, second] = symbols.map(Dimension::Symbolic);
        let mut dimensions = [
            second,
            Dimension::Concrete(4),
            first,
            Dimension::Concrete(0),
            first,
        ];
        dimensions.sort();
        assert_eq!(
            dimensions,
            [
                Dimension::Concrete(0),
                Dimension::Concrete(4),
                first,
                first,
                second
            ]
        );
        assert_eq!(first.cmp(&second), symbols[0].cmp(&symbols[1]));
        assert!(Dimension::Concrete(usize::MAX) < first);
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn composite_dimensions_sort_after_symbols_and_round_trip() {
        let adjoint = parse!("dimension_test::nc^2 - 1");
        let regulated = parse!("4 - 2*dimension_test::eps");
        let dimension = Dimension::try_from(adjoint.as_view()).unwrap();

        assert!(matches!(dimension, Dimension::Expr(_)));
        assert_eq!(dimension.to_symbolic(), adjoint);
        assert_eq!(dimension.to_string(), adjoint.to_string());
        assert_eq!(dimension, Dimension::try_from(adjoint.as_view()).unwrap());
        assert_ne!(dimension, Dimension::try_from(regulated.as_view()).unwrap());
        assert!(Dimension::from(symbol!("dimension_test::z")) < dimension);

        let json = serde_json::to_string(&dimension).unwrap();
        assert_eq!(serde_json::from_str::<Dimension>(&json).unwrap(), dimension);
        let bytes = bincode::encode_to_vec(dimension, config::standard()).unwrap();
        let mut state = Vec::new();
        State::export(&mut state).unwrap();
        let state_map = State::import(&mut Cursor::new(state), None).unwrap();
        let (decoded, consumed): (Dimension, usize) =
            bincode::decode_from_slice_with_context(&bytes, config::standard(), state_map).unwrap();
        assert_eq!(consumed, bytes.len());
        assert_eq!(decoded, dimension);
    }
}

#[cfg(test)]
#[cfg(feature = "symbolica")]
mod shadowing_tests {
    use std::sync::Arc;
    use std::sync::atomic::{AtomicUsize, Ordering};

    use symbolica::atom::{Atom, UserData};
    use symbolica::{function, parse, symbol};

    use super::{CompositeDimension, Dimension, DimensionError};

    #[test]
    fn dimension_from_view() {
        let a = Atom::num(5);
        let b = Atom::var(symbol!("b"));
        let c = function!(symbol!("a"), symbol!("b"));
        let d = Atom::num(-1);
        let e = Atom::num((1, 2));

        let dima = Dimension::try_from(a.as_view()).unwrap();

        assert_eq!(dima, Dimension::Concrete(5));
        let dimb = Dimension::try_from(b.as_view()).unwrap();
        assert_eq!(dimb, Dimension::Symbolic(symbol!("b").into()));
        let dimc = Dimension::try_from(c.as_view());
        assert!(dimc.is_err());
        let dimd = Dimension::try_from(d.as_view());
        assert!(matches!(dimd, Err(DimensionError::Negative)));
        let dime = Dimension::try_from(e.as_view());
        assert!(matches!(dime, Err(DimensionError::NotVarOrInt(_))));
        let complex = Atom::num(3) + Atom::i();
        assert!(matches!(
            Dimension::try_from(complex.as_view()),
            Err(DimensionError::NotVarOrInt(_))
        ));
    }

    #[test]
    fn composite_dimensions_accept_only_algebraic_expressions() {
        for accepted in [
            "dimension_view::nc^2 - 1",
            "4 - 2*dimension_view::eps",
            "dimension_view::nc^-1 + 1/2",
            "(dimension_view::d - 2)*(dimension_view::d - 4)",
        ] {
            let source = parse!(accepted);
            let dimension = Dimension::try_from(source.as_view()).unwrap();
            assert!(matches!(dimension, Dimension::Expr(_)), "{accepted}");
            assert_eq!(dimension.to_symbolic(), source);
        }

        let calls = Arc::new(AtomicUsize::new(0));
        let seen = Arc::clone(&calls);
        let normalized = symbol!(
            "dimension_view::normalized",
            norm = move |_, _| {
                seen.fetch_add(1, Ordering::Relaxed);
            }
        );
        let rejected = [
            parse!("dimension_view::f(dimension_view::n) + 1"),
            parse!("dimension_view::n^(1/2) + 1"),
            parse!("dimension_view::n^dimension_view::m + 1"),
            Atom::var(symbol!("dimension_view::n")) + Atom::i(),
            Atom::var(symbol!(
                "dimension_view::tagged",
                tags = ["dimension_view::tag".to_string()]
            )) + 1,
            Atom::var(symbol!(
                "dimension_view::payload",
                data = UserData::Integer(17)
            )) + 1,
            Atom::var(normalized) + 1,
        ];
        for source in rejected {
            assert!(
                matches!(
                    Dimension::try_from(source.as_view()),
                    Err(DimensionError::NotComposite(_))
                ),
                "{source}"
            );
        }
        assert_eq!(calls.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn composite_dimensions_accept_exact_integer_exponents_of_any_size() {
        let exponent = i128::from(i64::MAX) + 1;
        let source = parse!(&format!("dimension_view::n^{exponent}"));
        let dimension = Dimension::try_from(source.as_view()).unwrap();
        assert!(matches!(dimension, Dimension::Expr(_)));
        assert_eq!(dimension.to_symbolic(), source);
        let json = serde_json::to_string(&dimension).unwrap();
        assert_eq!(serde_json::from_str::<Dimension>(&json).unwrap(), dimension);
    }

    #[test]
    fn bare_numbers_and_variables_are_not_composite_dimensions() {
        for source in [
            Atom::num(4),
            Atom::var(symbol!("dimension_view::bare")),
            parse!("dimension_view::f(dimension_view::bare)"),
        ] {
            assert!(
                matches!(
                    CompositeDimension::try_from(source.as_view()),
                    Err(DimensionError::NotComposite(_))
                ),
                "{source}"
            );
        }
        // The only native spelling of a natural number is a concrete dimension.
        assert_eq!(
            Dimension::try_from(Atom::num(4).as_view()).unwrap(),
            Dimension::Concrete(4)
        );
    }
}

#[cfg(test)]
#[cfg(feature = "symbolica")]
mod forged_payload_tests {
    use std::io::Cursor;

    use bincode::config;
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::parse;
    use symbolica::state::State;

    use super::Dimension;

    /// The rejected payloads: a natural number, a bare variable and a function.
    fn forged() -> [Atom; 3] {
        [
            Atom::num(4),
            parse!("dimension_forged::x"),
            parse!("dimension_forged::f(dimension_forged::x)"),
        ]
    }

    fn valid() -> Dimension {
        Dimension::try_from(parse!("dimension_forged::nc^2 - 1").as_view()).unwrap()
    }

    #[test]
    fn serde_rejects_forged_composite_dimensions() {
        let json = serde_json::to_string(&valid()).unwrap();
        assert!(json.starts_with(r#"{"Expr":"#), "{json}");
        assert_eq!(serde_json::from_str::<Dimension>(&json).unwrap(), valid());
        for atom in forged() {
            let payload = serde_json::json!({ "Expr": atom.to_canonical_string() });
            assert!(
                serde_json::from_value::<Dimension>(payload.clone()).is_err(),
                "{payload}"
            );
        }
    }

    #[test]
    fn bincode_rejects_forged_composite_dimensions() {
        let Dimension::Expr(composite) = valid() else {
            panic!("the valid payload is composite");
        };
        let encoded = bincode::encode_to_vec(valid(), config::standard()).unwrap();
        let atom = bincode::encode_to_vec(composite.to_atom(), config::standard()).unwrap();
        // The variant tag of `Expr` precedes the encoded expression.
        let tag = encoded
            .strip_suffix(atom.as_slice())
            .expect("an encoded composite dimension ends with its expression");
        let forged = forged();
        let mut state = Vec::new();
        State::export(&mut state).unwrap();
        let decode = |bytes: &[u8]| {
            let state_map = State::import(&mut Cursor::new(&state), None).unwrap();
            bincode::decode_from_slice_with_context::<_, Dimension, _>(
                bytes,
                config::standard(),
                state_map,
            )
        };
        assert_eq!(decode(&encoded).unwrap().0, valid());
        for atom in forged {
            let mut bytes = tag.to_vec();
            bytes.extend(bincode::encode_to_vec(&atom, config::standard()).unwrap());
            assert!(decode(&bytes).is_err(), "{atom}");
        }
    }
}

#[cfg(test)]
#[cfg(feature = "symbolica")]
mod slice_tests {
    use std::cmp::Ordering;
    use std::io::Cursor;
    use std::mem;

    use bincode::config;
    use symbolica::atom::{Atom, AtomCore, AtomView};
    use symbolica::printer::RenderExt;
    use symbolica::state::State;
    use symbolica::{function, parse, symbol};

    use super::{
        DIMENSION_SYMBOLS, Dimension, DimensionError, SLICE_BOUNDS, SLICE_BOUNDS_CAPACITY,
        SliceDimension, SliceRelation,
    };
    use crate::shadowing::symbolica_utils::SpensoPrintSettings;

    fn d() -> Dimension {
        Dimension::from(symbol!("slice_test::d"))
    }

    fn dh() -> Dimension {
        Dimension::from(symbol!("slice_test::dh"))
    }

    fn slice(root: impl Into<Atom>, offset: impl Into<Atom>, len: impl Into<Atom>) -> Atom {
        function!(
            DIMENSION_SYMBOLS.slice,
            root.into(),
            offset.into(),
            len.into()
        )
    }

    fn is_slice_function(value: &Atom) -> bool {
        matches!(value.as_view(), AtomView::Fun(function)
            if function.get_symbol() == DIMENSION_SYMBOLS.slice)
    }

    #[test]
    fn slices_are_copy_handles_without_growing_dimensions() {
        fn assert_copy<T: Copy>() {}
        assert_copy::<SliceDimension>();
        assert_copy::<Dimension>();
        assert_eq!(mem::size_of::<SliceDimension>(), mem::size_of::<u32>());
        assert!(mem::size_of::<Dimension>() <= 2 * mem::size_of::<usize>());
    }

    #[test]
    fn slices_expose_root_offset_and_size_but_compare_by_identity() {
        let space = Dimension::Concrete(4).slice(1, 3).unwrap();
        let Dimension::Slice(slice) = space else {
            panic!("a proper subspace is a slice: {space:?}");
        };
        assert_eq!(slice.root(), Dimension::Concrete(4));
        assert_eq!(slice.offset(), Dimension::Concrete(1));
        assert_eq!(slice.len(), Dimension::Concrete(3));
        assert_eq!(space.root(), Dimension::Concrete(4));
        assert_eq!(space.offset(), Dimension::Concrete(1));
        assert_eq!(space.size(), Dimension::Concrete(3));
        assert_eq!(usize::try_from(space).unwrap(), 3);
        assert_ne!(space, Dimension::Concrete(3));
        assert!(space != 3);
        assert!(3 != space);
        assert_eq!(
            Dimension::try_from(slice.to_atom().as_view()).unwrap(),
            space
        );
        assert_eq!(space.to_symbolic(), slice.to_atom());

        let physical = d().slice(0, 4).unwrap();
        assert_eq!(physical.size(), Dimension::Concrete(4));
        assert_eq!(usize::try_from(physical).unwrap(), 4);
        assert_ne!(physical, Dimension::Concrete(4));
        let extra = d().slice(4, dh()).unwrap();
        assert_eq!(extra.size(), dh());
        assert!(matches!(
            usize::try_from(extra),
            Err(DimensionError::NotConcrete)
        ));
        // Non-slice dimensions are their own root and size, at offset zero.
        for dimension in [Dimension::Concrete(4), d()] {
            assert_eq!(dimension.root(), dimension);
            assert_eq!(dimension.size(), dimension);
            assert_eq!(dimension.offset(), Dimension::Concrete(0));
        }
        assert_eq!(
            SliceDimension::new(Dimension::Concrete(4), 1, 3)
                .map(Dimension::Slice)
                .unwrap(),
            space
        );
    }

    #[test]
    fn full_slices_collapse_to_their_root_including_after_substitution() {
        assert_eq!(
            Dimension::Concrete(4).slice(0, 4).unwrap(),
            Dimension::Concrete(4)
        );
        assert_eq!(d().slice(0, d()).unwrap(), d());
        let physical = d().slice(0, 4).unwrap();
        assert_eq!(physical.slice(0, 4).unwrap(), physical);
        assert_eq!(
            slice(d().to_symbolic(), 0, d().to_symbolic()),
            d().to_symbolic()
        );

        let substituted = physical
            .to_symbolic()
            .replace(d().to_symbolic().to_pattern())
            .with(Atom::num(4));
        assert_eq!(substituted, Atom::num(4));
        assert_eq!(
            Dimension::try_from(substituted.as_view()).unwrap(),
            Dimension::Concrete(4)
        );
        assert!(matches!(
            SliceDimension::new(d(), 0, d()),
            Err(DimensionError::FullSlice(_))
        ));
        assert!(matches!(
            SliceDimension::new(Dimension::Concrete(4), 0, 4),
            Err(DimensionError::FullSlice(_))
        ));
    }

    #[test]
    fn nested_slices_check_inner_bounds_before_flattening() {
        let inner = Dimension::Concrete(10).slice(2, 3).unwrap();
        assert!(matches!(
            inner.slice(2, 3),
            Err(DimensionError::SliceOutOfBounds { .. })
        ));
        // The out-of-bounds nested spelling fits the root once flattened, so it
        // must stay nested and be rejected rather than become slice(10, 4, 3).
        let nested = slice(slice(10, 2, 3), 2, 3);
        assert!(matches!(nested.as_view(), AtomView::Fun(function)
            if is_slice_function(&function.get(0).to_owned())));
        assert!(matches!(
            Dimension::try_from(nested.as_view()),
            Err(DimensionError::NestedSlice(_))
        ));
        assert!(SliceDimension::try_from(nested.as_view()).is_err());

        assert_eq!(slice(slice(10, 2, 3), 1, 2), slice(10, 3, 2));
        assert_eq!(
            inner.slice(1, 2).unwrap(),
            Dimension::Concrete(10).slice(3, 2).unwrap()
        );
        // An invalid inner slice stays nested even if the result fits the root.
        for (offset, len) in [(0, 1), (0, 3), (1, 1)] {
            let nested = slice(slice(4, 2, 3), offset, len);
            assert!(
                matches!(nested.as_view(), AtomView::Fun(function)
                    if is_slice_function(&function.get(0).to_owned())),
                "{nested}"
            );
            assert!(matches!(
                Dimension::try_from(nested.as_view()),
                Err(DimensionError::SliceOutOfBounds { .. })
            ));
        }
        // A nested slice selecting all of its inner slice is the inner slice.
        assert_eq!(slice(slice(10, 2, 3), 0, 3), slice(10, 2, 3));
        // Symbolic bounds compose algebraically.
        let extra = d().slice(4, dh()).unwrap();
        assert_eq!(extra.slice(1, 2).unwrap(), d().slice(5, 2).unwrap());
        assert_eq!(
            slice(slice(d().to_symbolic(), 4, dh().to_symbolic()), 0, 2),
            slice(d().to_symbolic(), 4, 2)
        );
    }

    #[test]
    fn invalid_slices_are_rejected() {
        let four = Dimension::Concrete(4);
        for (offset, len) in [(2, 3), (5, 0), (0, 5), (usize::MAX, 2)] {
            assert!(
                matches!(
                    four.slice(offset, len),
                    Err(DimensionError::SliceOutOfBounds { .. })
                ),
                "{offset}, {len}"
            );
        }
        let space = four.slice(1, 3).unwrap();
        assert!(matches!(
            four.slice(space, 1),
            Err(DimensionError::NestedSlice(_))
        ));
        assert!(matches!(
            SliceDimension::new(space, 0, 1),
            Err(DimensionError::NestedSlice(_))
        ));
        for rejected in [
            slice(4, 2, 3),
            slice(4, -1, 2),
            slice(4, 1, Atom::num((1, 2))),
            function!(DIMENSION_SYMBOLS.slice, 4, 1),
            slice(function!(symbol!("slice_test::f"), 4), 0, 1),
        ] {
            assert!(
                Dimension::try_from(rejected.as_view()).is_err(),
                "{rejected}"
            );
            assert!(
                SliceDimension::try_from(rejected.as_view()).is_err(),
                "{rejected}"
            );
        }
        assert!(matches!(
            SliceDimension::try_from(Atom::num(4).as_view()),
            Err(DimensionError::NotSlice(_))
        ));
    }

    #[test]
    fn zero_length_slices_are_valid_empty_subspaces() {
        let empty = Dimension::Concrete(4).slice(4, 0).unwrap();
        assert!(matches!(empty, Dimension::Slice(_)));
        assert_eq!(empty.size(), Dimension::Concrete(0));
        assert_eq!(usize::try_from(empty).unwrap(), 0);
        let symbolic_empty = d().slice(2, 0).unwrap();
        assert_eq!(symbolic_empty.size(), Dimension::Concrete(0));
        assert_eq!(
            symbolic_empty.relation(d().slice(0, 4).unwrap()),
            SliceRelation::Disjoint
        );
        assert_eq!(symbolic_empty.relation(d()), SliceRelation::Within);
    }

    #[test]
    fn wildcard_slices_are_templates() {
        let n = Atom::var(symbol!("slice_test::n_"));
        let template = slice(n.clone(), 0, n);
        assert!(is_slice_function(&template), "{template}");
        let nested = slice(slice(10, 2, 3), Atom::var(symbol!("slice_test::o_")), 1);
        assert!(matches!(nested.as_view(), AtomView::Fun(function)
            if is_slice_function(&function.get(0).to_owned())));
    }

    #[test]
    fn slice_order_is_total_and_after_composite_dimensions() {
        let dimensions = [
            Dimension::Concrete(4),
            d(),
            Dimension::try_from(parse!("slice_test::nc^2 - 1").as_view()).unwrap(),
            Dimension::Concrete(4).slice(1, 3).unwrap(),
            Dimension::Concrete(4).slice(0, 1).unwrap(),
            d().slice(0, 4).unwrap(),
            d().slice(4, dh()).unwrap(),
        ];
        for left in dimensions {
            for right in dimensions {
                assert_eq!(left.cmp(&right) == Ordering::Equal, left == right);
                assert_eq!(left.partial_cmp(&right), Some(left.cmp(&right)));
                assert_eq!(left.cmp(&right), right.cmp(&left).reverse());
                for third in dimensions {
                    if left <= right && right <= third {
                        assert!(left <= third, "{left:?} <= {right:?} <= {third:?}");
                    }
                }
            }
        }
        assert!(dimensions[2] < dimensions[3]);
        assert!(dimensions[1] < dimensions[5]);
    }

    #[test]
    fn relations_compare_exact_intervals_within_one_root() {
        let d = d();
        let physical = d.slice(0, 4).unwrap();
        let extra = d.slice(4, dh()).unwrap();
        let s = |offset: usize, len: usize| d.slice(offset, len).unwrap();

        assert_eq!(physical.relation(physical), SliceRelation::Same);
        assert_eq!(physical.relation(d), SliceRelation::Within);
        assert_eq!(d.relation(physical), SliceRelation::Contains);
        assert_eq!(extra.relation(d), SliceRelation::Within);
        assert_eq!(physical.relation(extra), SliceRelation::Disjoint);
        assert_eq!(extra.relation(physical), SliceRelation::Disjoint);
        assert_eq!(s(0, 2).relation(s(2, 2)), SliceRelation::Disjoint);
        assert_eq!(
            s(0, 2).relation(d.slice(4, dh()).unwrap()),
            SliceRelation::Disjoint
        );
        assert_eq!(physical.relation(s(0, 1)), SliceRelation::Contains);
        assert_eq!(physical.relation(s(1, 3)), SliceRelation::Contains);
        assert_eq!(s(1, 3).relation(physical), SliceRelation::Within);
        assert_eq!(s(0, 2).relation(s(1, 3)), SliceRelation::Overlap(s(1, 1)));
        assert_eq!(s(1, 3).relation(s(0, 2)), SliceRelation::Overlap(s(1, 1)));
        // Symbolic endpoints with exact differences.
        let longer = Dimension::try_from((dh().to_symbolic() + 1).as_view()).unwrap();
        let shifted = d.slice(1, longer).unwrap();
        assert_eq!(shifted.relation(s(0, 1)), SliceRelation::Disjoint);
        assert_eq!(
            shifted.relation(d.slice(2, dh()).unwrap()),
            SliceRelation::Contains
        );
        // The shared length `dh` may vanish, so no overlap is proven.
        assert_eq!(
            d.slice(0, longer).unwrap().relation(shifted),
            SliceRelation::Unknown
        );

        assert_eq!(
            physical.relation(Dimension::Concrete(4)),
            SliceRelation::Unrelated
        );
        let e = Dimension::from(symbol!("slice_test::e"));
        assert_eq!(
            physical.relation(e.slice(0, 4).unwrap()),
            SliceRelation::Unrelated
        );
        let x = Dimension::from(symbol!("slice_test::x"));
        assert_eq!(
            physical.relation(d.slice(x, 2).unwrap()),
            SliceRelation::Unknown
        );
        assert_eq!(extra.relation(s(4, 2)), SliceRelation::Unknown);
        // Symbolic endpoints still prove an overlap of concrete length.
        let (first, second) = (d.slice(x, 3).unwrap(), {
            let next = Dimension::try_from((x.to_symbolic() + 1).as_view()).unwrap();
            d.slice(next, 3).unwrap()
        });
        let SliceRelation::Overlap(shared) = first.relation(second) else {
            panic!("two shared coordinates are an overlap");
        };
        assert_eq!(shared.size(), Dimension::Concrete(2));
        assert_eq!(shared.offset(), second.offset());

        let four = Dimension::Concrete(4);
        let time = four.slice(0, 1).unwrap();
        let space = four.slice(1, 3).unwrap();
        assert_eq!(time.relation(space), SliceRelation::Disjoint);
        assert_eq!(space.relation(four), SliceRelation::Within);
        assert_eq!(four.relation(time), SliceRelation::Contains);
    }

    #[test]
    fn symbolic_overlap_lengths_are_not_assumed_positive() {
        let ten = Dimension::Concrete(10);
        let x = Dimension::from(symbol!("slice_test::x"));
        let longer = Dimension::try_from((x.to_symbolic() + 2).as_view()).unwrap();
        // The shared coordinates are 2..x+2, which is empty for x = 0.
        let (first, second) = (ten.slice(0, longer).unwrap(), ten.slice(2, longer).unwrap());
        assert_eq!(first.relation(second), SliceRelation::Unknown);
        assert_eq!(second.relation(first), SliceRelation::Unknown);
    }

    #[test]
    fn slice_bounds_survive_a_full_cache() {
        let root = Dimension::Concrete(usize::from(u16::MAX));
        let first = root.slice(1, 1).unwrap();
        for offset in 2..SLICE_BOUNDS_CAPACITY + 3 {
            assert_eq!(
                root.slice(offset, 1).unwrap().offset(),
                Dimension::Concrete(offset)
            );
            assert!(
                SLICE_BOUNDS.with(|cache| cache.borrow().len()) <= SLICE_BOUNDS_CAPACITY,
                "{offset}"
            );
        }
        assert_eq!(first.root(), root);
        assert_eq!(first.offset(), Dimension::Concrete(1));
        assert_eq!(first.size(), Dimension::Concrete(1));
    }

    #[test]
    fn slices_round_trip_through_serde_and_bincode() {
        let mut state = Vec::new();
        for dimension in [
            Dimension::Concrete(4).slice(1, 3).unwrap(),
            Dimension::Concrete(4).slice(4, 0).unwrap(),
            d().slice(0, 4).unwrap(),
            d().slice(4, dh()).unwrap(),
        ] {
            let json = serde_json::to_string(&dimension).unwrap();
            assert!(json.starts_with(r#"{"Slice":"#), "{json}");
            assert_eq!(serde_json::from_str::<Dimension>(&json).unwrap(), dimension);
            let Dimension::Slice(slice) = dimension else {
                panic!("expected a slice");
            };
            assert_eq!(
                serde_json::from_str::<SliceDimension>(&serde_json::to_string(&slice).unwrap())
                    .unwrap(),
                slice
            );

            let bytes = bincode::encode_to_vec(dimension, config::standard()).unwrap();
            state.clear();
            State::export(&mut state).unwrap();
            let state_map = State::import(&mut Cursor::new(&state), None).unwrap();
            let (decoded, consumed): (Dimension, usize) =
                bincode::decode_from_slice_with_context(&bytes, config::standard(), state_map)
                    .unwrap();
            assert_eq!(consumed, bytes.len());
            assert_eq!(decoded, dimension);
        }
    }

    /// Payloads that are not proper slices: a full slice (which parses to
    /// its root), out-of-bounds and nested spellings, including one that only
    /// fits its root once flattened, a wrong arity and a number.
    fn forged() -> [Atom; 6] {
        [
            slice(4, 0, 4),
            slice(4, 2, 3),
            slice(slice(10, 2, 3), 2, 3),
            slice(slice(4, 2, 3), 0, 1),
            function!(DIMENSION_SYMBOLS.slice, 4, 1),
            Atom::num(4),
        ]
    }

    #[test]
    fn serde_rejects_forged_slices() {
        for atom in forged() {
            let payload = serde_json::json!({ "Slice": atom.to_canonical_string() });
            assert!(
                serde_json::from_value::<Dimension>(payload.clone()).is_err(),
                "{payload}"
            );
            let payload = serde_json::json!(atom.to_canonical_string());
            assert!(
                serde_json::from_value::<SliceDimension>(payload.clone()).is_err(),
                "{payload}"
            );
        }
        // The canonical spelling of an uncollapsed full slice is its root.
        let full = serde_json::json!({ "Slice": "spenso::slice(slice_test::d,0,slice_test::d)" });
        assert!(serde_json::from_value::<Dimension>(full).is_err());
    }

    #[test]
    fn bincode_rejects_forged_slices() {
        let valid = Dimension::Concrete(4).slice(1, 3).unwrap();
        let Dimension::Slice(slice) = valid else {
            panic!("expected a slice");
        };
        let encoded = bincode::encode_to_vec(valid, config::standard()).unwrap();
        let atom = bincode::encode_to_vec(slice.to_atom(), config::standard()).unwrap();
        // The variant tag of `Slice` precedes the encoded expression.
        let tag = encoded
            .strip_suffix(atom.as_slice())
            .expect("an encoded slice dimension ends with its expression");
        let mut state = Vec::new();
        State::export(&mut state).unwrap();
        let decode = |bytes: &[u8]| {
            let state_map = State::import(&mut Cursor::new(&state), None).unwrap();
            bincode::decode_from_slice_with_context::<_, Dimension, _>(
                bytes,
                config::standard(),
                state_map,
            )
        };
        assert_eq!(decode(&encoded).unwrap().0, valid);
        for atom in forged() {
            let mut bytes = tag.to_vec();
            bytes.extend(bincode::encode_to_vec(&atom, config::standard()).unwrap());
            assert!(decode(&bytes).is_err(), "{atom}");
        }
    }

    #[test]
    fn slices_print_as_canonical_functions_and_intervals() {
        let physical = d().slice(0, 4).unwrap();
        let canonical = physical.to_symbolic().to_canonical_string();
        assert!(canonical.starts_with("spenso::"), "{canonical}");
        assert_eq!(
            Dimension::try_from(symbolica::try_parse!(&canonical).unwrap().as_view()).unwrap(),
            physical
        );
        assert_eq!(physical.to_string(), physical.to_symbolic().to_string());
        assert_eq!(
            physical
                .to_symbolic()
                .render()
                .with(&SpensoPrintSettings::compact().nice_symbolica())
                .to_string(),
            "d[0:4]"
        );
        let typst = d()
            .slice(4, dh())
            .unwrap()
            .to_symbolic()
            .render()
            .with(&SpensoPrintSettings::typst_options())
            .to_string();
        assert!(typst.contains("[4:"), "{typst}");
    }
}
