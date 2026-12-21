use super::*;
use ahash::AHashMap;
use eyre::eyre;

use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomView, MulView, Symbol};
use symbolica::atom::{AtomOrView, FunctionBuilder};
use symbolica::printer::{PrintFragment, PrintUserData};
#[cfg(test)]
use symbolica::symbol;

use crate::network::parsing::{AtomStructureExt, StrictTensorFilter};
use crate::network::tags::{SPENSO_TAG, tensor_print};
use crate::tensor_symbol;
use crate::{
    structure::{
        CanonicalLayout, Canonicalized, HasName, IndexlessNamedStructure, Reindexed,
        TensorDataLayout,
        abstract_index::AIND_SYMBOLS,
        concrete_index::DualConciousIndex,
        dimension::{Dimension, DimensionError, SliceDimension, SliceRelation},
        named::IdentityName,
        representation::{LibraryRep, Minkowski, RepName, Representation, initialize},
        slot::{AbsInd, RepresentationView, SlotMatch, SlotMatcher, SlotView},
    },
    tensors::parametric::{ConcreteOrParam, MixedTensor, ParamOrConcrete, ParamTensor},
};
use symbolica_utils::{IntoArgs, IntoSymbol};
use thiserror::Error;

pub type ExplicitKey<Aind> = IndexlessNamedStructure<Symbol, Vec<Atom>, LibraryRep, Aind>;
pub type LibraryKey<Aind> = Canonicalized<ExplicitKey<Aind>>;

/// Failure while mapping the explicit entries of a [`TensorLibrary`].
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum MapExplicitError<E, Key: Display> {
    /// The mapping callback returned an error for an entry.
    #[error(transparent)]
    Map(E),
    /// The mapped tensor changed its explicit structure.
    #[error("mapped tensor structure {actual} does not match explicit library key {expected}")]
    StructureMismatch {
        expected: Box<Key>,
        actual: Box<Key>,
    },
}

/// Intrinsic identities of one metric application, independent of surrounding
/// products or contraction settings. Symbolica calls this after its arguments
/// have normalized, so traces also compose correctly inside scalar powers.
pub(crate) struct MetricNormalization;

struct CompactMetricVector<'a> {
    vector: FunView<'a>,
    product: Option<(MulView<'a>, usize)>,
}

impl CompactMetricVector<'_> {
    /// Replace the vector by `value`, keeping its scalar weight.
    fn weighted(&self, value: Atom) -> Atom {
        match self.product {
            Some((product, position)) => {
                Atom::product(
                    product
                        .iter()
                        .enumerate()
                        .filter_map(|(index, factor)| (index != position).then_some(factor)),
                ) * value
            }
            None => value,
        }
    }

    /// Whether this is the fixed coordinate vector `δ(cind(i), rep(d))`, whose
    /// component counts within its own space rather than within the root.
    fn is_basis(&self) -> bool {
        self.vector.get_symbol() == ETS.delta
    }
}

impl MetricNormalization {
    fn normalize(value: AtomView<'_>, literal: bool) -> Option<Atom> {
        let AtomView::Fun(function) = value else {
            return None;
        };
        let mut arguments = function.iter();
        if arguments.len() != 2 {
            return None;
        }
        let first = arguments.next().unwrap();
        let second = arguments.next().unwrap();
        let mut slots = SlotMatcher::default();
        if let Some(result) = Self::basis_product(first, second, &mut slots)
            && (literal || !Self::has_wildcard(value))
        {
            return Some(result);
        }
        match (slots.classify(first), slots.classify(second)) {
            (SlotMatch::Explicit(first_slot), SlotMatch::Explicit(second_slot)) => {
                let dimension =
                    ExplicitTensorSymbols::metric_trace_dimension(first_slot, second_slot)?;
                (literal || !Self::has_wildcard(value)).then(|| dimension.to_owned())
            }
            (SlotMatch::Explicit(slot), SlotMatch::Other) => {
                Self::compact_vector(value, first, slot, second, &mut slots, literal)
            }
            (SlotMatch::Other, SlotMatch::Explicit(slot)) => {
                Self::compact_vector(value, second, slot, first, &mut slots, literal)
            }
            _ => None,
        }
    }

    /// The scalar `dot` spelling shares the metric's fixed-coordinate identity,
    /// while retaining its own rank-one admission and other notation rules.
    pub(crate) fn normalize_fixed_basis(value: AtomView<'_>) -> Option<Atom> {
        let AtomView::Fun(function) = value else {
            return None;
        };
        if function.get_nargs() != 2 {
            return None;
        }
        let result = Self::basis_product(
            function.get(0),
            function.get(1),
            &mut SlotMatcher::default(),
        )?;
        (!Self::has_wildcard(value)).then_some(result)
    }

    fn basis_product(
        first: AtomView<'_>,
        second: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> Option<Atom> {
        let (left, left_representation) = slots.fixed_basis_vector(first)?;
        let (right, right_representation) = slots.fixed_basis_vector(second)?;
        if !left_representation.matches(right_representation) {
            return None;
        }
        let (representation, dimension) = slots.port_representation(first)?;
        let coordinate = signature_offset(dimension)?.checked_add(left)?;
        Some(Atom::num(if left != right {
            0
        } else if representation.is_neg(coordinate) {
            -1
        } else {
            1
        }))
    }

    fn compact_vector(
        metric: AtomView<'_>,
        slot_value: AtomView<'_>,
        slot: SlotView<'_>,
        vector: AtomView<'_>,
        slots: &mut SlotMatcher,
        literal: bool,
    ) -> Option<Atom> {
        let matched = Self::compact_vector_match(slot, vector, slots)?;
        if !literal && Self::has_wildcard(metric) {
            return None;
        }
        Some(Self::contract_compact_vector(matched, slot_value))
    }

    /// Place `slot_value` in the slot of a matched compact vector, keeping
    /// its scalar weight.
    fn contract_compact_vector(matched: CompactMetricVector<'_>, slot_value: AtomView<'_>) -> Atom {
        matched.weighted(with_last_argument(matched.vector, slot_value))
    }

    fn compact_vector_match<'a>(
        slot: SlotView<'_>,
        vector: AtomView<'a>,
        slots: &mut SlotMatcher,
    ) -> Option<CompactMetricVector<'a>> {
        let (matched, compact) = Self::compact_vector_candidate(slot, vector, slots)?;
        (slot.dimension() == compact.dimension()).then_some(matched)
    }

    /// Match a possibly weighted compact rank-one vector that a slot of the
    /// same base representation and compatible variance can contract,
    /// whatever their dimensions. Also returns the vector's representation.
    fn compact_vector_candidate<'a>(
        slot: SlotView<'_>,
        vector: AtomView<'a>,
        slots: &mut SlotMatcher,
    ) -> Option<(CompactMetricVector<'a>, RepresentationView<'a>)> {
        let (matched, compact) = Self::weighted_compact_vector(vector, slots)?;
        let representation = slot.representation();
        if representation.head() != compact.head()
            || !(representation.is_self_dual()
                || (representation.head().has_tag(&SPENSO_TAG.dualizable)
                    && (representation.is_base() || representation.is_dual())))
            || slot.is_concrete_index()
        {
            return None;
        }
        Some((matched, compact))
    }

    /// Match a compact rank-one vector of a base representation, optionally
    /// with a scalar weight. Also returns the vector's representation.
    fn weighted_compact_vector<'a>(
        vector: AtomView<'a>,
        slots: &mut SlotMatcher,
    ) -> Option<(CompactMetricVector<'a>, RepresentationView<'a>)> {
        let (vector, product) = if let AtomView::Mul(product) = vector {
            // This intrinsic substitution also accepts symbolic representation
            // heads. It does not require a concrete component-library entry.
            let (position, vector) = product.iter().enumerate().find(|(_, factor)| {
                matches!(factor, AtomView::Fun(vector)
                    if vector.get_symbol().has_tag(&SPENSO_TAG.rank1)
                        && slots.vector_argument(*vector)
                            .and_then(|port| slots.compact_representation(port)).is_some())
            })?;
            if product.iter().enumerate().any(|(index, factor)| {
                index != position && factor.is_tensorial(StrictTensorFilter::ContainsReps)
            }) {
                return None;
            }
            (vector, Some((product, position)))
        } else {
            (vector, None)
        };
        let AtomView::Fun(vector) = vector else {
            return None;
        };
        if !vector.get_symbol().has_tag(&SPENSO_TAG.rank1) {
            return None;
        }
        let last = slots.vector_argument(vector)?;
        let compact = slots.compact_representation(last)?;
        compact
            .is_base()
            .then_some((CompactMetricVector { vector, product }, compact))
    }

    pub(crate) fn has_wildcard(value: AtomView<'_>) -> bool {
        let mut found = false;
        value.visitor(&mut |atom| {
            found |= match atom {
                AtomView::Fun(function) => function.get_symbol().get_wildcard_level() > 0,
                AtomView::Var(variable) => variable.get_symbol().get_wildcard_level() > 0,
                _ => false,
            };
            !found
        });
        found
    }
}

impl<Aind> ExplicitKey<Aind> {
    pub fn from_structure<S: TensorStructure + HasName<Name: IntoSymbol, Args: IntoArgs>>(
        structure: &Canonicalized<S>,
    ) -> Option<Self> {
        let rep_structure: Vec<_> = structure
            .canonical()
            .reps()
            .into_iter()
            .map(|r| r.to_lib())
            .collect();

        Some(
            IndexlessNamedStructure::from_iter(
                rep_structure,
                structure.canonical().name()?.ref_into_symbol(),
                structure.canonical().args().map(|a| a.args()),
            )
            .into_canonical(),
        )
    }
}

// pub struct DataStoreRefTensor<'a, T, S> {
//     data: &'a T,
//     structure: S,
// }

impl<S: TensorStructure + Clone> LibraryTensor for ParamTensor<S> {
    type WithIndices = ParamTensor<S::Indexed>;
    type Data = Atom;
    fn empty(key: S, zero: Atom) -> Self {
        ParamTensor::composite(<DataTensor<Atom, S> as LibraryTensor>::empty(key, zero))
    }

    fn from_dense(key: S, data: Vec<Self::Data>) -> Result<Self> {
        Ok(ParamTensor::composite(
            <DataTensor<Atom, S> as LibraryTensor>::from_dense(key, data)?,
        ))
    }

    fn from_sparse(
        key: S,
        data: impl IntoIterator<Item = (Vec<ConcreteIndex>, Self::Data)>,
        zero: Atom,
    ) -> Result<Self> {
        Ok(ParamTensor::composite(
            <DataTensor<Atom, S> as LibraryTensor>::from_sparse(key, data, zero)?,
        ))
    }

    fn with_indices(
        &self,
        indices: &[<<<Self::WithIndices as HasStructure>::Structure as TensorStructure>::Slot as IsAbstractSlot>::Aind],
    ) -> Result<Reindexed<Self::WithIndices>, StructureError> {
        let new_tensor =
            <DataTensor<Atom, S> as LibraryTensor>::with_indices(&self.tensor, indices)?;
        Ok(new_tensor.map_target(|tensor| ParamTensor {
            tensor,
            param_type: self.param_type,
        }))
    }
}

impl<D: Default + Clone, S: TensorStructure + Clone> LibraryTensor for MixedTensor<D, S> {
    type WithIndices = MixedTensor<D, S::Indexed>;
    type Data = ConcreteOrParam<RealOrComplex<D>>;

    fn empty(key: S, zero: Self::Data) -> Self {
        MixedTensor::Concrete(<RealOrComplexTensor<D, S> as LibraryTensor>::empty(
            key,
            match zero {
                ConcreteOrParam::Concrete(c) => c,
                ConcreteOrParam::Param(_) => RealOrComplex::Real(D::default()),
            },
        ))
    }

    fn from_dense(key: S, data: Vec<Self::Data>) -> Result<Self> {
        let data: Result<Vec<_>> = data
            .into_iter()
            .map(|v| match v {
                ConcreteOrParam::Concrete(c) => Ok(c),
                ConcreteOrParam::Param(p) => Err(eyre!("Only concrete data allowed, not {p}")),
            })
            .collect();

        Ok(MixedTensor::Concrete(
            <RealOrComplexTensor<D, S> as LibraryTensor>::from_dense(key, data?)?,
        ))
    }

    fn from_sparse(
        key: S,
        data: impl IntoIterator<Item = (Vec<ConcreteIndex>, Self::Data)>,
        zero: Self::Data,
    ) -> Result<Self> {
        let data: Result<Vec<_>> = data
            .into_iter()
            .map(|(i, v)| match v {
                ConcreteOrParam::Concrete(c) => Ok((i, c)),
                ConcreteOrParam::Param(p) => Err(eyre!("Only concrete data allowed, not {p}")),
            })
            .collect();

        Ok(MixedTensor::Concrete(
            <RealOrComplexTensor<D, S> as LibraryTensor>::from_sparse(
                key,
                data?,
                match zero {
                    ConcreteOrParam::Concrete(c) => c,
                    ConcreteOrParam::Param(_) => RealOrComplex::Real(D::default()),
                },
            )?,
        ))
    }

    fn with_indices(
        &self,
        indices: &[<<<Self::WithIndices as HasStructure>::Structure as TensorStructure>::Slot as IsAbstractSlot>::Aind],
    ) -> Result<Reindexed<Self::WithIndices>, StructureError> {
        match self {
            ParamOrConcrete::Concrete(c) => {
                let strct = <RealOrComplexTensor<D, S> as LibraryTensor>::with_indices(c, indices)?;
                Ok(strct.map_target(ParamOrConcrete::Concrete))
            }
            ParamOrConcrete::Param(p) => {
                let strct = <ParamTensor<S> as LibraryTensor>::with_indices(p, indices)?;
                Ok(strct.map_target(ParamOrConcrete::Param))
            }
        }
    }
}

#[derive(Clone, PartialEq, Eq, Debug, Hash)]
pub struct GenericKey {
    global_name: Symbol,
    args: Option<Vec<Atom>>,
    reps: Vec<LibraryRep>,
}

impl GenericKey {
    pub fn new(global_name: Symbol, args: Option<Vec<Atom>>, reps: Vec<LibraryRep>) -> Self {
        Self {
            global_name,
            args,
            reps,
        }
    }
}

impl<Aind: AbsInd> From<ExplicitKey<Aind>> for GenericKey {
    fn from(key: ExplicitKey<Aind>) -> Self {
        Self {
            global_name: key.global_name.unwrap(),
            reps: key.reps().into_iter().map(|r| r.rep).collect(),
            args: key.additional_args,
        }
    }
}

/// Why a dimension-dependent library tensor cannot be built for a signature;
/// see [`TensorLibrary::try_slice_projection`].
#[derive(Debug, Error)]
pub enum GenericTensorError {
    #[error("a metric or projection has two slots, not {0}")]
    SlotCount(usize),
    #[error("the representations of the two slots are not dual to each other")]
    IncompatibleRepresentations,
    #[error("a projection needs subspaces of one space, not {first} and {second}")]
    DifferentRoots { first: Dimension, second: Dimension },
    #[error(
        "a metric needs equal spaces, not {first} and {second}; use a projection between subspaces"
    )]
    UnequalSpaces { first: Dimension, second: Dimension },
    #[error("the offsets of {first} and {second} do not differ by an exact integer")]
    UnresolvedShift { first: Dimension, second: Dimension },
    #[error("a space of zero length has no components")]
    ZeroLength,
    #[error(transparent)]
    Dimension(#[from] DimensionError),
}

/// Builds a library tensor for the concrete dimensions of a signature.
enum GenericFactory<T, Aind> {
    Infallible(fn(ExplicitKey<Aind>) -> T),
    Fallible(fn(ExplicitKey<Aind>) -> Result<T, GenericTensorError>),
}

impl<T, Aind> Clone for GenericFactory<T, Aind> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T, Aind> Copy for GenericFactory<T, Aind> {}

impl<T, Aind> GenericFactory<T, Aind> {
    fn build(&self, key: ExplicitKey<Aind>) -> Result<T, GenericTensorError> {
        match self {
            Self::Infallible(build) => Ok(build(key)),
            Self::Fallible(build) => build(key),
        }
    }
}

#[derive(Clone)]
pub struct TensorLibrary<T: HasStructure<Structure = ExplicitKey<Aind>>, Aind> {
    explicit_dimension: AHashMap<ExplicitKey<Aind>, Canonicalized<T>>,
    generic_dimension: AHashMap<GenericKey, GenericFactory<T, Aind>>,
}

pub struct ExplicitTensorSymbols {
    pub flat: Symbol,
    /// Component selector for rank-one tensors.
    pub delta: Symbol,
    /// Print modes:
    /// - spenso: coloring builtin symbols colors the representation name, and tensor name
    ///   - 0: no dim,
    ///   - 1: no dim with parenthesis,
    ///   - 2: no dim no commas
    ///   - 3: no dim with parenthesis no commas
    ///   - 4: with dim,
    ///   - 5: with dim and parenthesis
    ///   - 6: with dim no commas
    ///   - 7: with dim and parenthesis no commas
    pub metric: Symbol,
    /// The projection or inclusion `Π(a, b)` between two subspaces of one
    /// space: the identity on their shared coordinates, with the metric sign
    /// of each shared coordinate for a representation with an inline metric.
    /// See [`Self::proj`] for its intrinsic identities.
    pub proj: Symbol,
}

impl ExplicitTensorSymbols {
    /// Check the compact-vector case of [`Self::metric_literal`] without
    /// constructing the substituted vector or calling its normalizer.
    ///
    /// ```
    /// use spenso::network::library::symbolic::ExplicitTensorSymbols;
    /// use spenso::structure::slot::{SlotMatch, SlotMatcher};
    /// use spenso::{mink, vector_symbol};
    /// use symbolica::atom::{Atom, AtomCore};
    /// use symbolica::{function, symbol};
    ///
    /// let port = mink!(4, Atom::var(symbol!("metric_example::mu")));
    /// let vector = function!(vector_symbol!("metric_example::v"), mink!(4));
    /// let mut slots = SlotMatcher::default();
    /// let SlotMatch::Explicit(port) = slots.classify(port.as_view()) else {
    ///     panic!("expected a named Minkowski port");
    /// };
    /// assert!(ExplicitTensorSymbols::metric_compact_vector_matches(
    ///     port, vector.as_view(), &mut slots,
    /// ));
    /// ```
    pub fn metric_compact_vector_matches(
        slot: SlotView<'_>,
        vector: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> bool {
        MetricNormalization::compact_vector_match(slot, vector, slots).is_some()
    }

    /// Return the value of a metric trace on two explicit, literal slots: the
    /// number of coordinates, which is the length of a slice dimension.
    /// Matching requires equal abstract labels and compatible representations,
    /// dimensions and variance. Fixed components do not denote a trace.
    ///
    /// ```
    /// use spenso::mink;
    /// use spenso::network::library::symbolic::ExplicitTensorSymbols;
    /// use spenso::structure::dimension::{Dimension, DimensionError};
    /// use spenso::structure::slot::{SlotMatch, SlotMatcher};
    /// use symbolica::atom::Atom;
    /// use symbolica::symbol;
    ///
    /// let d = Dimension::from(symbol!("trace_doc::d"));
    /// let slot = mink!(d.slice(0, 4)?, Atom::var(symbol!("trace_doc::mu")));
    /// let mut slots = SlotMatcher::default();
    /// let SlotMatch::Explicit(port) = slots.classify(slot.as_view()) else {
    ///     panic!("expected a named Minkowski port");
    /// };
    /// let trace = ExplicitTensorSymbols::metric_trace_dimension(port, port);
    /// assert_eq!(trace, Some(Atom::num(4).as_view()));
    /// # Ok::<(), DimensionError>(())
    /// ```
    pub fn metric_trace_dimension<'a>(
        first: SlotView<'a>,
        second: SlotView<'_>,
    ) -> Option<AtomView<'a>> {
        (first.index() == second.index()
            && first.representation().matches(second.representation())
            && !first.is_concrete_index())
        .then(|| first.dimension_size())
    }

    /// Build a metric from literal tensor slots or compact vectors. Unlike a
    /// pattern declaration, an admitted index is data even if its spelling has
    /// wildcard attributes. Use the same intrinsic metric identities without
    /// interpreting those labels as pattern variables.
    pub fn metric_literal<'a, 'b, A: Into<AtomOrView<'a>>, B: Into<AtomOrView<'b>>>(
        &self,
        a: A,
        b: B,
    ) -> Atom {
        let metric = self.metric(a, b);
        if matches!(metric.as_view(), AtomView::Fun(function) if function.get_symbol() == self.metric)
        {
            MetricNormalization::normalize(metric.as_view(), true).unwrap_or(metric)
        } else {
            metric
        }
    }

    pub fn metric<'a, 'b, A: Into<AtomOrView<'a>>, B: Into<AtomOrView<'b>>>(
        &self,
        a: A,
        b: B,
    ) -> Atom {
        FunctionBuilder::new(self.metric)
            .add_arg(a)
            .add_arg(b)
            .finish()
    }

    /// Build the projection or inclusion `Π(a, b)` between slots or compact
    /// rank-one vectors of subspaces of one space.
    ///
    /// Its intrinsic identities, which skip wildcard templates, are:
    /// - equal spaces give the metric `g(a, b)`, including its trace;
    /// - disjoint or zero-length subspaces of one root give `0`;
    /// - fixed coordinate vectors give the metric sign of a shared root
    ///   coordinate, or `0`;
    /// - a fixed coordinate vector on a slot of another subspace gives the same
    ///   root coordinate counted from that slot's offset, or `0` outside it;
    /// - a compact vector of a space containing the slot's space is
    ///   restricted onto the slot; the converse inclusion is kept;
    /// - two compact vectors become the metric on their shared coordinates.
    ///
    /// Scalar weights of compact vectors are factored out. A restriction onto a
    /// slice of concrete length whose symbolic offset differs from the
    /// vector's is kept, as its components could not be told apart from those
    /// at the start of the original vector; see
    /// [`TensorStructure::component_label`].
    ///
    /// ```
    /// use spenso::network::library::symbolic::ETS;
    /// use spenso::structure::dimension::{Dimension, DimensionError};
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use spenso::vector_symbol;
    /// use symbolica::atom::Atom;
    /// use symbolica::{function, symbol};
    ///
    /// let d = Dimension::from(symbol!("proj_doc::d"));
    /// let spacetime = Minkowski {}.new_rep(d);
    /// let physical = spacetime.slice(0, 4)?;
    /// let extra = spacetime.slice(4, symbol!("proj_doc::dh"))?;
    /// let k = vector_symbol!("proj_doc::k");
    ///
    /// // Restricting a vector of the full space onto the physical slot.
    /// let mu = physical.to_symbolic([Atom::var(symbol!("proj_doc::mu"))]);
    /// assert_eq!(
    ///     ETS.proj(&mu, function!(k, spacetime.to_symbolic([]))),
    ///     function!(k, &mu)
    /// );
    /// // The physical and extra-dimensional subspaces are orthogonal.
    /// let x = extra.to_symbolic([Atom::var(symbol!("proj_doc::x"))]);
    /// assert_eq!(ETS.proj(&mu, &x), Atom::Zero);
    /// # Ok::<(), DimensionError>(())
    /// ```
    pub fn proj<'a, 'b, A: Into<AtomOrView<'a>>, B: Into<AtomOrView<'b>>>(
        &self,
        a: A,
        b: B,
    ) -> Atom {
        FunctionBuilder::new(self.proj)
            .add_arg(a)
            .add_arg(b)
            .finish()
    }

    /// Build `Π(a, b)` from literal slots or compact vectors, applying the
    /// identities of [`Self::proj`] even if an admitted index is spelled with
    /// wildcard attributes, as [`Self::metric_literal`] does.
    ///
    /// ```
    /// use spenso::network::library::symbolic::ETS;
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use symbolica::atom::Atom;
    /// use symbolica::symbol;
    ///
    /// let spacetime = Minkowski {}.new_rep(4);
    /// let label = Atom::var(symbol!("proj_literal_doc::i_"));
    /// let time = spacetime.slice(0, 1)?.to_symbolic([label.clone()]);
    /// let space = spacetime.slice(1, 3)?.to_symbolic([label]);
    /// // A wildcard-spelled label keeps the template, unless it is literal data.
    /// assert_ne!(ETS.proj(&time, &space), Atom::Zero);
    /// assert_eq!(ETS.proj_literal(&time, &space), Atom::Zero);
    /// # Ok::<(), spenso::structure::dimension::DimensionError>(())
    /// ```
    pub fn proj_literal<'a, 'b, A: Into<AtomOrView<'a>>, B: Into<AtomOrView<'b>>>(
        &self,
        a: A,
        b: B,
    ) -> Atom {
        let proj = self.proj(a, b);
        if matches!(proj.as_view(), AtomView::Fun(function) if function.get_symbol() == self.proj) {
            ProjNormalization::normalize(proj.as_view(), true).unwrap_or(proj)
        } else {
            proj
        }
    }

    /// The fixed coordinate vector `δ(cind(i), ..)` expressed on `port`, a slot
    /// or a compact representation of another subspace of the same root.
    ///
    /// A component counts within its own space, so moving the vector to another
    /// subspace changes the component instead of only its port. The result is
    /// `0` for a root coordinate outside the space of `port`. It is `None` if
    /// `vector` is not a fixed coordinate vector, the spaces are unrelated, or
    /// the coordinate is not proven to lie inside or outside.
    ///
    /// ```
    /// use spenso::network::library::symbolic::ETS;
    /// use spenso::structure::abstract_index::AIND_SYMBOLS;
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use symbolica::atom::{Atom, AtomCore};
    /// use symbolica::function;
    ///
    /// let spacetime = Minkowski {}.new_rep(4);
    /// let space = spacetime.slice(1, 3)?.to_symbolic([]);
    /// let basis = |component: i64, port: &Atom| {
    ///     function!(ETS.delta, function!(AIND_SYMBOLS.cind, component), port)
    /// };
    /// let full = spacetime.to_symbolic([]);
    /// let moved = |component| {
    ///     ETS.basis_vector_on(basis(component, &full).as_view(), space.as_view())
    /// };
    /// assert_eq!(moved(2), Some(basis(1, &space)));
    /// assert_eq!(moved(0), Some(Atom::Zero));
    /// # Ok::<(), spenso::structure::dimension::DimensionError>(())
    /// ```
    pub fn basis_vector_on(&self, vector: AtomView<'_>, port: AtomView<'_>) -> Option<Atom> {
        let AtomView::Fun(basis) = vector else {
            return None;
        };
        if basis.get_symbol() != self.delta || basis.get_nargs() != 2 {
            return None;
        }
        let mut slots = SlotMatcher::default();
        let source = ProjNormalization::port_space(basis.get(1), &mut slots)?;
        let target = ProjNormalization::port_space(port, &mut slots)?;
        if source.head() != target.head() {
            return None;
        }
        if source.dimension() == target.dimension() {
            return Some(with_last_argument(basis, port));
        }
        let target = Dimension::try_from(target.dimension()).ok()?;
        ProjNormalization::restricted_basis(basis, source, port, target, &slots)
    }
}

/// The root coordinate of local coordinate zero of borrowed dimension syntax:
/// the offset of a slice, otherwise zero. A symbolic offset is unknown.
fn signature_offset(dimension: AtomView<'_>) -> Option<usize> {
    match SliceDimension::arguments(dimension) {
        Some([_, offset, _]) => usize::try_from(offset).ok(),
        None => Some(0),
    }
}

/// Rebuild a vector-shaped function with its final argument replaced.
fn with_last_argument(vector: FunView<'_>, last: AtomView<'_>) -> Atom {
    let mut result = FunctionBuilder::new(vector.get_symbol());
    let mut arguments = vector.iter();
    while arguments.len() > 1 {
        result = result.add_arg(arguments.next().unwrap());
    }
    result.add_arg(last).finish()
}

/// Intrinsic identities of one projection `Π` between subspaces; see
/// [`ExplicitTensorSymbols::proj`]. Symbolica calls this after its arguments
/// have normalized.
struct ProjNormalization;

impl ProjNormalization {
    fn normalize(value: AtomView<'_>, literal: bool) -> Option<Atom> {
        let AtomView::Fun(function) = value else {
            return None;
        };
        if function.get_nargs() != 2 || (!literal && MetricNormalization::has_wildcard(value)) {
            return None;
        }
        let (first, second) = (function.get(0), function.get(1));
        let mut slots = SlotMatcher::default();
        if let Some(result) = Self::basis_product(first, second, &mut slots) {
            return Some(result);
        }
        if let (Some(first_space), Some(second_space)) = (
            Self::port_space(first, &mut slots),
            Self::port_space(second, &mut slots),
        ) {
            if !first_space.matches_ignoring_dimension(second_space) {
                return None;
            }
            let empty = usize::try_from(first_space.dimension_size()) == Ok(0);
            if first_space.matches(second_space) && !empty {
                return Some(ETS.metric_literal(first, second));
            }
            return Self::vanishes(first_space, second_space)?.then_some(Atom::Zero);
        }
        match (slots.classify(first), slots.classify(second)) {
            (SlotMatch::Explicit(slot), SlotMatch::Other) => {
                Self::compact_vector(first, slot, second, &mut slots)
            }
            (SlotMatch::Other, SlotMatch::Explicit(slot)) => {
                Self::compact_vector(second, slot, first, &mut slots)
            }
            (SlotMatch::Other, SlotMatch::Other) => Self::compact_pair(first, second, &mut slots),
            _ => None,
        }
    }

    /// The space of a port: an explicit slot, or a compact representation whose
    /// index has not been assigned yet.
    fn port_space<'a>(
        value: AtomView<'a>,
        slots: &mut SlotMatcher,
    ) -> Option<RepresentationView<'a>> {
        match slots.classify(value) {
            SlotMatch::Explicit(slot) => Some(slot.representation()),
            SlotMatch::Opaque => slots.compact_representation(value),
            SlotMatch::Other => None,
        }
    }

    /// Two fixed coordinate vectors of subspaces of one space: the metric sign
    /// of their common root coordinate, or zero for different coordinates.
    fn basis_product(
        first: AtomView<'_>,
        second: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> Option<Atom> {
        let (left, left_space) = slots.fixed_basis_vector(first)?;
        let (right, right_space) = slots.fixed_basis_vector(second)?;
        if !left_space.matches_ignoring_dimension(right_space) {
            return None;
        }
        let left_dimension = Dimension::try_from(left_space.dimension()).ok()?;
        let right_dimension = Dimension::try_from(right_space.dimension()).ok()?;
        if left_dimension.root() != right_dimension.root() {
            return None;
        }
        let left = usize::try_from(left_dimension.offset())
            .ok()?
            .checked_add(left)?;
        let right = usize::try_from(right_dimension.offset())
            .ok()?
            .checked_add(right)?;
        let (representation, _) = slots.port_representation(first)?;
        Some(Atom::num(if left != right {
            0
        } else if representation.is_neg(left) {
            -1
        } else {
            1
        }))
    }

    /// Whether `Π` between two compatible spaces vanishes: `Some(true)` for
    /// disjoint or zero-length spaces, `None` for invalid dimensions and for
    /// subspaces of different roots, between which there is no projection.
    fn vanishes(first: RepresentationView<'_>, second: RepresentationView<'_>) -> Option<bool> {
        let first = Dimension::try_from(first.dimension()).ok()?;
        let second = Dimension::try_from(second.dimension()).ok()?;
        if first.root() != second.root() {
            return None;
        }
        Some(
            first.size() == Dimension::Concrete(0)
                || second.size() == Dimension::Concrete(0)
                || first.relation(second) == SliceRelation::Disjoint,
        )
    }

    /// A slot and a possibly weighted compact vector: restrict a vector of a
    /// containing space onto the slot. An inclusion of a smaller vector into
    /// a larger slot is kept, since it is not a vector of the slot's space,
    /// except for a fixed coordinate vector, which is known there.
    fn compact_vector(
        slot_value: AtomView<'_>,
        slot: SlotView<'_>,
        vector: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> Option<Atom> {
        let (matched, compact) =
            MetricNormalization::compact_vector_candidate(slot, vector, slots)?;
        if Self::vanishes(slot.representation(), compact)? {
            return Some(Atom::Zero);
        }
        let target = Dimension::try_from(slot.dimension()).ok()?;
        let source = Dimension::try_from(compact.dimension()).ok()?;
        if matched.is_basis() && source != target {
            return Self::restricted_basis(matched.vector, compact, slot_value, target, slots)
                .map(|basis| matched.weighted(basis));
        }
        (matches!(
            target.relation(source),
            SliceRelation::Same | SliceRelation::Within
        ) && Self::keeps_labels(source, target))
        .then(|| MetricNormalization::contract_compact_vector(matched, slot_value))
    }

    /// Two possibly weighted compact rank-one vectors: the metric on their
    /// shared coordinates.
    fn compact_pair(
        first: AtomView<'_>,
        second: AtomView<'_>,
        slots: &mut SlotMatcher,
    ) -> Option<Atom> {
        let (first, first_space) = MetricNormalization::weighted_compact_vector(first, slots)?;
        let (second, second_space) = MetricNormalization::weighted_compact_vector(second, slots)?;
        if first_space.head() != second_space.head() {
            return None;
        }
        if Self::vanishes(first_space, second_space)? {
            return Some(Atom::Zero);
        }
        let first_dimension = Dimension::try_from(first_space.dimension()).ok()?;
        let second_dimension = Dimension::try_from(second_space.dimension()).ok()?;
        let (first_vector, second_vector) = (first.vector.as_view(), second.vector.as_view());
        let product = if first_dimension == second_dimension {
            ETS.metric_literal(first_vector, second_vector)
        } else {
            match (first.is_basis(), second.is_basis()) {
                (true, true) => Self::basis_product(first_vector, second_vector, slots)?,
                (true, false) => Self::basis_component(
                    (first.vector, first_space),
                    (second_vector, second_space, second_dimension),
                    slots,
                )?,
                (false, true) => Self::basis_component(
                    (second.vector, second_space),
                    (first_vector, first_space, first_dimension),
                    slots,
                )?,
                (false, false) => {
                    let shared = match first_dimension.relation(second_dimension) {
                        SliceRelation::Same | SliceRelation::Within => first_dimension,
                        SliceRelation::Contains => second_dimension,
                        SliceRelation::Overlap(shared) => shared,
                        SliceRelation::Disjoint
                        | SliceRelation::Unrelated
                        | SliceRelation::Unknown => return None,
                    };
                    if ![first_dimension, second_dimension]
                        .into_iter()
                        .all(|source| Self::keeps_labels(source, shared))
                    {
                        return None;
                    }
                    let space = FunctionBuilder::new(first_space.head())
                        .add_arg(shared.to_symbolic())
                        .finish();
                    ETS.metric_literal(
                        with_last_argument(first.vector, space.as_view()),
                        with_last_argument(second.vector, space.as_view()),
                    )
                }
            }
        };
        Some(first.weighted(second.weighted(product)))
    }

    /// The component of a compact vector along a fixed coordinate vector of
    /// another subspace: their metric in the space of the compact vector.
    fn basis_component(
        (basis, basis_space): (FunView<'_>, RepresentationView<'_>),
        (vector, space, dimension): (AtomView<'_>, RepresentationView<'_>, Dimension),
        slots: &mut SlotMatcher,
    ) -> Option<Atom> {
        let space = space.compact();
        let basis = Self::restricted_basis(basis, basis_space, space.as_view(), dimension, slots)?;
        Some(if basis.is_zero() {
            basis
        } else {
            ETS.metric_literal(basis, vector)
        })
    }

    /// Express the fixed coordinate vector `basis` of `source` in the space
    /// `target`, whose slot or compact representation is `target_value`, by
    /// translating its component through the common root. The result is zero
    /// for a coordinate outside `target`, and `None` unless both offsets are
    /// concrete and the coordinate is proven to lie outside `target`, or inside
    /// both spaces.
    fn restricted_basis(
        basis: FunView<'_>,
        source: RepresentationView<'_>,
        target_value: AtomView<'_>,
        target: Dimension,
        slots: &SlotMatcher,
    ) -> Option<Atom> {
        if basis.get_nargs() != 2 {
            return None;
        }
        let marker = basis.get(0);
        if !matches!(marker, AtomView::Fun(head) if head.get_symbol() == AIND_SYMBOLS.cind) {
            return None;
        }
        let component = slots.concrete_component(marker)?.ok()?;
        let source_dimension = Dimension::try_from(source.dimension()).ok()?;
        if source_dimension.root() != target.root() {
            return None;
        }
        let coordinate = usize::try_from(source_dimension.offset())
            .ok()?
            .checked_add(component)?;
        let Some(local) = coordinate.checked_sub(usize::try_from(target.offset()).ok()?) else {
            return Some(Atom::Zero);
        };
        let contained = match target.size() {
            Dimension::Concrete(len) if local >= len => return Some(Atom::Zero),
            // A component beyond the source is not a coordinate vector. A
            // source containing the target contains this coordinate as well.
            Dimension::Concrete(_) => {
                slots.fixed_basis_component(marker, source).is_some()
                    || target.relation(source_dimension) == SliceRelation::Within
            }
            // The root contains every proven coordinate of its subspaces.
            _ => target == target.root() && slots.fixed_basis_component(marker, source).is_some(),
        };
        contained.then(|| {
            let marker = FunctionBuilder::new(AIND_SYMBOLS.cind)
                .add_arg(local)
                .finish();
            FunctionBuilder::new(ETS.delta)
                .add_arg(marker)
                .add_arg(target_value)
                .finish()
        })
    }

    /// Whether the components of a vector keep their labels when restricted
    /// from `source` to `target`, so that the restriction can be written as the
    /// same vector on `target`.
    ///
    /// Components are labelled by root coordinates, see
    /// [`TensorStructure::component_label`], except that a symbolic offset
    /// leaves them local. A symbolic length has no components to label.
    fn keeps_labels(source: Dimension, target: Dimension) -> bool {
        usize::try_from(target.size()).is_err()
            || usize::try_from(target.offset()).is_ok()
            || source.offset() == target.offset()
    }
}

crate::symbolica_init_lazy_static! {
pub static ETS, ETS_INNER: ExplicitTensorSymbols = || ExplicitTensorSymbols {
    flat: tensor_symbol!("♭"; Symmetric; print = tensor_print),
    delta: crate::vector_symbol!("δ", norm = |f, out| {
        if let AtomView::Fun(ff) = f
            && ff.get_nargs() == 2
        {
            let mut iter = ff.iter();
            let matchid = iter.next().unwrap();
            if let AtomView::Fun(cind) = iter.next().unwrap()
                && cind.get_symbol() == AIND_SYMBOLS.cind
            {
                // The requested coordinate is variance-independent. A dual
                // tensor shadows its actual component as cind(d(i)); the slot
                // still owns the variance and the contraction owns metric signs.
                let dual_component_matches = matches!(matchid, AtomView::Fun(marker)
                    if marker.get_symbol() == AIND_SYMBOLS.cind
                        && marker.get_nargs() == 1
                        && cind.get_nargs() == 1
                        && usize::try_from(marker.get(0)).is_ok_and(|component| {
                            cind.get(0) == Atom::from(DualConciousIndex::Down(component)).as_view()
                        }));
                **out = Atom::num(i32::from(cind.as_view() == matchid || dual_component_matches));
            }
        }
    }),
    proj: tensor_symbol!("Π";Symmetric,Real,Linear;print = tensor_print,norm = |value, out| {
        if let Some(normalized) = ProjNormalization::normalize(value, false) {
            **out = normalized;
        }
    }),
    // sharp: symbol!("♯";Symmetric),
    metric: tensor_symbol!("g";Symmetric,Real,Linear;print = |a, ctx| {
        if matches!(
            ctx.options().custom_print_mode.get("typst"),
            Some(PrintUserData::Integer(1))
        ) && let AtomView::Fun(_) = a
        {
            let body = r#"(a,b) = {
if a.at("lower",default:false) and b.at("lower",default:false){
$eta_(#to-eq(a) #to-eq(b))$
} else if a.at("lower",default:false) and b.at("upper",default:false){
$delta_(#to-eq(a))^#to-eq(b)$
}else if b.at("lower",default:false) and a.at("upper",default:false){
$delta_(#to-eq(b))^#to-eq(a)$
}else if a.at("upper",default:false) and b.at("upper",default:false){
$eta^(#to-eq(a)^#to-eq(b))$
} else{
$g(#to-eq(a),#to-eq(b))$
}
}"#;
            return Some(PrintFragment::raw(body).into());
        }

        tensor_print(a, ctx)
    },norm = |value, out| {
        if let Some(normalized) = MetricNormalization::normalize(value, false) {
            **out = normalized;
        }
    }),
};
}

impl IdentityName for Symbol {
    fn id() -> Self {
        ETS.metric
    }
}
impl<T: HasStructure<Structure = ExplicitKey<Aind>>, Aind: AbsInd> Default
    for TensorLibrary<T, Aind>
{
    fn default() -> Self {
        Self {
            explicit_dimension: AHashMap::new(),
            generic_dimension: AHashMap::new(),
        }
    }
}

impl<T: HasStructure<Structure = ExplicitKey<Aind>>, Aind: AbsInd> TensorLibrary<T, Aind> {
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of entries with fully specified dimensions.
    pub fn explicit_len(&self) -> usize {
        self.explicit_dimension.len()
    }

    /// Signatures of stored tensors, excluding dimension-dependent factories.
    pub fn explicit_keys(&self) -> impl Iterator<Item = &ExplicitKey<Aind>> {
        self.explicit_dimension.keys()
    }

    /// Whether a canonical signature has stored data or a dimension-dependent factory.
    /// This does not invoke the factory or validate its concrete dimensions.
    pub fn contains_key(&self, key: &ExplicitKey<Aind>) -> bool {
        self.explicit_dimension.contains_key(key)
            || self.generic_dimension.contains_key(&key.clone().into())
    }

    /// Number of factories accepting generic dimensions.
    pub fn generic_len(&self) -> usize {
        self.generic_dimension.len()
    }

    pub fn merge(&mut self, other: &mut Self) {
        self.explicit_dimension
            .extend(other.explicit_dimension.drain());
        self.generic_dimension
            .extend(other.generic_dimension.drain());
    }

    /// A library of the explicit tensors that `f` makes of those of this library, such as with
    /// components in another number type. `f` must keep the structure of its tensor, so the
    /// result has the same explicit keys and layouts.
    ///
    /// Factories accepting generic dimensions are functions of `T` and are not mapped: call
    /// [`Self::update_ids`] on the result to install the identities and metrics in `U`.
    ///
    /// # Errors
    ///
    /// Returns the first error of `f`.
    ///
    /// # Example
    ///
    /// ```rust
    /// use spenso::algebra::complex::Complex;
    /// use spenso::algebra::prime_field::Mersenne61;
    /// use spenso::network::library::symbolic::{ExplicitKey, MapExplicitError, TensorLibrary};
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use spenso::tensors::data::{DataTensor, StorageTensor};
    /// use spenso::tensors::parametric::ParamTensor;
    /// use symbolica::prelude::*;
    ///
    /// type Key = ExplicitKey<AbstractIndex>;
    /// type ResidueLibrary = TensorLibrary<DataTensor<Complex<Mersenne61>, Key>, AbstractIndex>;
    ///
    /// let key = ExplicitKey::from_iter([Minkowski {}.new_rep(2)], symbol!("p"), None);
    /// let mut symbolic = TensorLibrary::<ParamTensor<Key>, AbstractIndex>::new();
    /// symbolic
    ///     .insert_explicit_dense(key.clone(), vec![Atom::num(1), parse!("x")])
    ///     .unwrap();
    ///
    /// let residues = |x: Option<Mersenne61>| -> Result<ResidueLibrary, MapExplicitError<&str, Key>> {
    ///     symbolic.try_map_explicit(|tensor| {
    ///         tensor.map_data_ref_result(|entry| {
    ///             Complex::reduce_atom(entry.as_view(), &|_| x).ok_or("no residue")
    ///         })
    ///     })
    /// };
    /// assert!(matches!(residues(None), Err(MapExplicitError::Map("no residue"))));
    /// let mut residues = residues(Some(Mersenne61::new(7))).unwrap();
    /// let metric = ResidueLibrary::metric_key(Minkowski {}.into());
    /// assert!(residues.contains_key(key.canonical()) && !residues.contains_key(&metric));
    /// residues.update_ids();
    /// assert!(residues.contains_key(&metric));
    /// ```
    pub fn try_map_explicit<U, E>(
        &self,
        mut f: impl FnMut(&T) -> Result<U, E>,
    ) -> Result<TensorLibrary<U, Aind>, MapExplicitError<E, ExplicitKey<Aind>>>
    where
        U: HasStructure<Structure = ExplicitKey<Aind>>,
    {
        let explicit_dimension = self
            .explicit_dimension
            .iter()
            .map(|(key, tensor)| {
                let mapped = f(tensor.canonical()).map_err(MapExplicitError::Map)?;
                if mapped.structure() != key {
                    return Err(MapExplicitError::StructureMismatch {
                        expected: Box::new(key.clone()),
                        actual: Box::new(mapped.structure().clone()),
                    });
                }
                let mapped = Canonicalized::from_parts(mapped, tensor.layout().clone());
                Ok((key.clone(), mapped))
            })
            .collect::<Result<_, MapExplicitError<E, ExplicitKey<Aind>>>>()?;
        Ok(TensorLibrary {
            explicit_dimension,
            generic_dimension: AHashMap::new(),
        })
    }
}

impl<T: TensorLibraryData> TensorLibraryData for ConcreteOrParam<T> {
    fn one() -> Self {
        ConcreteOrParam::Concrete(T::one())
    }

    fn minus_one() -> Self {
        ConcreteOrParam::Concrete(T::minus_one())
    }

    fn zero() -> Self {
        ConcreteOrParam::Concrete(T::zero())
    }
}

impl<
    Aind: AbsInd,
    T: HasStructure<Structure = ExplicitKey<Aind>> + Clone,
    S: TensorStructure + HasName<Name: IntoSymbol, Args: IntoArgs>,
> Library<S> for TensorLibrary<T, Aind>
{
    type Key = ExplicitKey<Aind>;
    type Value = Canonicalized<T>;
    // type Structure = ExplicitKey;

    fn get<'a>(&'a self, key: &Self::Key) -> Result<Cow<'a, Self::Value>, LibraryError<Self::Key>> {
        // println!("Trying:{}", key);
        if let Some(tensor) = self.explicit_dimension.get(key) {
            // println!("found explicit");
            Ok(Cow::Borrowed(tensor))
        } else if let Some(builder) = self.generic_dimension.get(&key.clone().into()) {
            // The dimensions come from user input, so a signature without a
            // valid tensor is an invalid key. `TensorLibrary::get` reports why.
            let tensor = builder
                .build(key.clone())
                .map_err(|_| LibraryError::InvalidKey)?;
            let permutation =
                Canonicalized::from_parts(tensor, CanonicalLayout::identity(key.order()));
            // println!("found generic");
            Ok(Cow::Owned(permutation))
        } else {
            Err(LibraryError::NotFound(key.clone()))
        }
    }

    fn key_for_structure(
        &self,
        structure: &Canonicalized<S>,
    ) -> Result<Self::Key, LibraryError<Self::Key>>
    where
        S: TensorStructure,
    {
        let a = ExplicitKey::from_structure(structure);
        if let Some(key) = a {
            if <TensorLibrary<T, Aind> as Library<S>>::get(self, &key).is_ok() {
                Ok(key)
            } else {
                Err(LibraryError::InvalidKey)
            }
        } else {
            Err(LibraryError::InvalidKey)
        }
    }
}

impl<
    Aind: AbsInd,
    T: HasStructure<Structure = ExplicitKey<Aind>>
        + SetTensorData<SetData = <T as LibraryTensor>::Data>
        + Clone
        + LibraryTensor,
> TensorLibrary<T, Aind>
{
    pub fn get_key_from_name(
        &self,
        name: Symbol,
    ) -> Result<ExplicitKey<Aind>, LibraryError<ExplicitKey<Aind>>> {
        let keys: Vec<_> = self
            .explicit_dimension
            .keys()
            .filter(|k| k.name().unwrap() == name)
            .collect();

        match keys.len() {
            0 => Err(LibraryError::InvalidKey),
            1 => Ok(keys[0].clone()),
            _ => Err(LibraryError::MultipleKeys(name.to_string())),
        }
    }
    pub fn metric_key(rep: LibraryRep) -> ExplicitKey<Aind> {
        ExplicitKey::from_iter([rep.new_rep(4), rep.new_rep(4)], ETS.metric, None).into_canonical()
    }

    pub fn generic_mink_metric(key: ExplicitKey<Aind>) -> T
    where
        T::SetData: TensorLibraryData,
    {
        let signs = Representation {
            rep: Minkowski {},
            dim: key.get_dim(0).unwrap(),
        }
        .negative()
        .expect("a metric needs a concrete size and known signs");
        let mut tensor = T::empty(key, T::SetData::zero());

        for (i, negative) in signs.into_iter().enumerate() {
            if negative {
                tensor.set(&[i, i], -T::SetData::one()).unwrap();
            } else {
                tensor.set(&[i, i], T::SetData::one()).unwrap();
            }
        }
        tensor
    }

    pub fn update_ids(&mut self)
    where
        T::SetData: TensorLibraryData,
    {
        self.update_ids_from::<T>();
    }

    /// Install identity and metric factories using `U`'s component arithmetic.
    ///
    /// A mixed concrete/symbolic library can select an exact tensor type here
    /// without changing its carrier or duplicating dimension-dependent factories.
    pub fn update_ids_from<U>(&mut self)
    where
        U: LibraryTensor<Structure = ExplicitKey<Aind>>
            + SetTensorData<SetData = <U as LibraryTensor>::Data>
            + Clone
            + Into<T>,
        U::SetData: TensorLibraryData,
    {
        initialize();
        for r in LibraryRep::all_dualizables() {
            self.insert_fallible_generic(Self::id(*r), |key| {
                TensorLibrary::<U, Aind>::try_identity(key).map(Into::into)
            });
            self.insert_fallible_generic(Self::projection(*r), |key| {
                TensorLibrary::<U, Aind>::try_slice_projection(key).map(Into::into)
            });
        }

        for r in LibraryRep::all_self_duals() {
            let id_metric = GenericKey::new(ETS.metric, None, vec![*r, *r]);
            self.insert_fallible_generic(id_metric, |key| {
                TensorLibrary::<U, Aind>::try_identity(key).map(Into::into)
            });
            self.insert_fallible_generic(Self::projection(*r), |key| {
                TensorLibrary::<U, Aind>::try_slice_projection(key).map(Into::into)
            });
        }

        for r in LibraryRep::all_inline_metrics() {
            self.insert_fallible_generic(Self::projection(*r), |key| {
                TensorLibrary::<U, Aind>::try_slice_projection(key).map(Into::into)
            });
            self.insert_fallible_generic(GenericKey::new(ETS.flat, None, vec![*r, *r]), |key| {
                TensorLibrary::<U, Aind>::try_identity(key).map(Into::into)
            });
            let id_metric = GenericKey::new(ETS.metric, None, vec![*r, *r]);
            self.insert_fallible_generic(id_metric, |key| {
                TensorLibrary::<U, Aind>::try_diag_unimodular_metric(key).map(Into::into)
            });
        }
    }

    pub fn id(rep: LibraryRep) -> GenericKey {
        GenericKey::new(ETS.metric, None, vec![rep, rep.dual()])
    }

    /// The signature of the projection `Π` between subspaces of `rep`,
    /// built by [`Self::slice_projection`].
    pub fn projection(rep: LibraryRep) -> GenericKey {
        GenericKey::new(ETS.proj, None, vec![rep, rep.dual()])
    }

    /// Build the rectangular projection `Π` between two subspaces of one
    /// space, each a slice of a common root or the root itself.
    ///
    /// Entry `[i, j]` is nonzero exactly when local coordinate `i` of the
    /// first space and `j` of the second are the same root coordinate. It is
    /// that coordinate's metric sign for a representation with an inline
    /// metric, otherwise one, so `Π` agrees with the metric where the spaces
    /// coincide.
    ///
    /// # Panics
    ///
    /// Panics where [`Self::try_slice_projection`] returns an error.
    ///
    /// ```
    /// use spenso::network::library::symbolic::{ETS, ExplicitKey, TensorLibrary};
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::representation::{LibraryRep, Minkowski, RepName, initialize};
    /// use spenso::tensors::data::{DataTensor, GetTensorData};
    ///
    /// type Tensor = DataTensor<f64, ExplicitKey<AbstractIndex>>;
    /// initialize();
    /// let spacetime = LibraryRep::from(Minkowski {}).new_rep(4);
    /// let space = spacetime.slice(1, 3)?;
    /// let key = ExplicitKey::<AbstractIndex>::from_iter([spacetime, space], ETS.proj, None);
    /// let projection =
    ///     TensorLibrary::<Tensor, AbstractIndex>::slice_projection(key.into_canonical());
    /// // The time coordinate of spacetime is outside the spatial slice.
    /// assert_eq!(projection.get_owned([1, 0]).ok(), Some(-1.0));
    /// assert_eq!(projection.get_owned([3, 2]).ok(), Some(-1.0));
    /// # Ok::<(), spenso::structure::dimension::DimensionError>(())
    /// ```
    pub fn slice_projection(key: ExplicitKey<Aind>) -> T
    where
        T::SetData: TensorLibraryData,
    {
        let signature = key.to_string();
        Self::try_slice_projection(key)
            .unwrap_or_else(|error| panic!("no slice projection for {signature}: {error}"))
    }

    /// Build the projection of [`Self::slice_projection`] for a signature that
    /// may be invalid.
    ///
    /// # Errors
    ///
    /// Returns an error unless the key has two slots of compatible
    /// representations whose dimensions share a root and have concrete nonzero
    /// sizes, and whose offsets differ by an exact integer. An inline metric
    /// also needs a concrete offset to read its signs.
    ///
    /// ```
    /// use spenso::network::library::symbolic::{
    ///     ETS, ExplicitKey, GenericTensorError, TensorLibrary,
    /// };
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::representation::{LibraryRep, Minkowski, RepName, initialize};
    /// use spenso::tensors::data::DataTensor;
    ///
    /// type Tensor = DataTensor<f64, ExplicitKey<AbstractIndex>>;
    /// initialize();
    /// let mink = LibraryRep::from(Minkowski {});
    /// let key = ExplicitKey::<AbstractIndex>::from_iter(
    ///     [mink.new_rep(4), mink.new_rep(5)],
    ///     ETS.proj,
    ///     None,
    /// );
    /// assert!(matches!(
    ///     TensorLibrary::<Tensor, AbstractIndex>::try_slice_projection(key.into_canonical()),
    ///     Err(GenericTensorError::DifferentRoots { .. })
    /// ));
    /// ```
    pub fn try_slice_projection(key: ExplicitKey<Aind>) -> Result<T, GenericTensorError>
    where
        T::SetData: TensorLibraryData,
    {
        let [first, second] = Self::dual_slots(&key)?;
        let (first_dimension, second_dimension) = (first.dim, second.dim);
        if first_dimension.root() != second_dimension.root() {
            return Err(GenericTensorError::DifferentRoots {
                first: first_dimension,
                second: second_dimension,
            });
        }
        let rows = Self::nonzero_size(first_dimension)?;
        let columns = Self::nonzero_size(second_dimension)?;
        let shift =
            Dimension::exact_difference(first_dimension.offset(), second_dimension.offset())
                .ok_or(GenericTensorError::UnresolvedShift {
                    first: first_dimension,
                    second: second_dimension,
                })?;
        // Both offsets have to be known, even if no coordinate is shared.
        first.try_is_neg(0)?;
        let mut tensor = T::empty(key, T::SetData::zero());
        for row in 0..rows {
            let column = i128::try_from(row).expect("a tensor axis fits in i128") + shift;
            let Some(column) = usize::try_from(column)
                .ok()
                .filter(|column| *column < columns)
            else {
                continue;
            };
            let value = if first.try_is_neg(row)? {
                T::SetData::minus_one()
            } else {
                T::SetData::one()
            };
            tensor
                .set(&[row, column], value)
                .expect("a slice projection entry lies within its shape");
        }
        Ok(tensor)
    }

    /// The representations of a signature with two contractible slots.
    fn dual_slots(
        key: &ExplicitKey<Aind>,
    ) -> Result<[Representation<LibraryRep>; 2], GenericTensorError> {
        let [first, second] = key.reps()[..] else {
            return Err(GenericTensorError::SlotCount(key.order()));
        };
        if first.rep.matches(&second.rep) {
            Ok([first, second])
        } else {
            Err(GenericTensorError::IncompatibleRepresentations)
        }
    }

    fn nonzero_size(dimension: Dimension) -> Result<usize, GenericTensorError> {
        match usize::try_from(dimension)? {
            0 => Err(GenericTensorError::ZeroLength),
            size => Ok(size),
        }
    }

    /// The common space of both slots of a metric, with a concrete nonzero size.
    fn metric_space(
        key: &ExplicitKey<Aind>,
    ) -> Result<(Representation<LibraryRep>, usize), GenericTensorError> {
        let [first, second] = Self::dual_slots(key)?;
        if first.dim != second.dim {
            return Err(GenericTensorError::UnequalSpaces {
                first: first.dim,
                second: second.dim,
            });
        }
        Ok((first, Self::nonzero_size(first.dim)?))
    }

    pub fn checked_identity(key: ExplicitKey<Aind>) -> T
    where
        T::SetData: TensorLibraryData,
    {
        debug_assert!(key.order() == 2);
        debug_assert!(key.get_rep(0).map(|r| r.dual()) == key.get_rep(1));

        Self::identity(key)
    }

    /// Build the identity of [`Self::identity`] for a signature that may be
    /// invalid.
    ///
    /// # Errors
    ///
    /// Returns an error unless the key has two slots of dual representations
    /// and one dimension of concrete nonzero size.
    ///
    /// ```
    /// use spenso::network::library::symbolic::{
    ///     ETS, ExplicitKey, GenericTensorError, TensorLibrary,
    /// };
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::representation::{Euclidean, RepName, initialize};
    /// use spenso::tensors::data::{DataTensor, GetTensorData};
    ///
    /// type Library = TensorLibrary<DataTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>;
    /// initialize();
    /// let key = |first: usize, second: usize| {
    ///     let spaces = [Euclidean {}.new_rep(first), Euclidean {}.new_rep(second)];
    ///     ExplicitKey::from_iter(spaces, ETS.metric, None).into_canonical()
    /// };
    /// let identity = Library::try_identity(key(2, 2))?;
    /// assert_eq!(identity.get_owned([1, 1]).ok(), Some(1.0));
    /// assert!(matches!(
    ///     Library::try_identity(key(2, 3)),
    ///     Err(GenericTensorError::UnequalSpaces { .. })
    /// ));
    /// # Ok::<(), GenericTensorError>(())
    /// ```
    pub fn try_identity(key: ExplicitKey<Aind>) -> Result<T, GenericTensorError>
    where
        T::SetData: TensorLibraryData,
    {
        Self::metric_space(&key)?;
        Ok(Self::identity(key))
    }

    pub fn identity(key: ExplicitKey<Aind>) -> T
    where
        T::SetData: TensorLibraryData,
    {
        assert_eq!(
            key.get_dim(0),
            key.get_dim(1),
            "an identity needs equal spaces; use a slice projection between subspaces: {key}"
        );
        let dim: usize = key.get_dim(0).unwrap().try_into().unwrap();
        let mut tensor = T::empty(key, T::SetData::zero());

        for i in 0..dim {
            tensor.set(&[i, i], T::SetData::one()).unwrap();
        }
        tensor
    }

    /// Build the diagonal metric of one space, with the signs of its
    /// representation.
    ///
    /// # Panics
    ///
    /// Panics where [`Self::try_diag_unimodular_metric`] returns an error.
    pub fn diag_unimodular_metric(key: ExplicitKey<Aind>) -> T
    where
        T::SetData: TensorLibraryData,
    {
        let signature = key.to_string();
        Self::try_diag_unimodular_metric(key)
            .unwrap_or_else(|error| panic!("no metric for {signature}: {error}"))
    }

    /// Build the metric of [`Self::diag_unimodular_metric`] for a signature
    /// that may be invalid.
    ///
    /// # Errors
    ///
    /// Returns an error unless the key has two slots of dual representations
    /// and one dimension of concrete nonzero size, whose metric signs are known.
    ///
    /// ```
    /// use spenso::network::library::symbolic::{
    ///     ETS, ExplicitKey, GenericTensorError, TensorLibrary,
    /// };
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::dimension::Dimension;
    /// use spenso::structure::representation::{Minkowski, RepName, initialize};
    /// use spenso::tensors::data::{DataTensor, GetTensorData};
    /// use symbolica::symbol;
    ///
    /// type Library = TensorLibrary<DataTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>;
    /// initialize();
    /// let spacetime = Minkowski {}.new_rep(4);
    /// let key = |offset: Dimension| {
    ///     let space = spacetime.slice(offset, 1)?;
    ///     let key = ExplicitKey::from_iter([space, space], ETS.metric, None);
    ///     Ok::<_, GenericTensorError>(key.into_canonical())
    /// };
    /// let metric = Library::try_diag_unimodular_metric(key(1.into())?)?;
    /// assert_eq!(metric.get_owned([0, 0]).ok(), Some(-1.0));
    /// // The sign of a coordinate at an unknown place is unknown.
    /// let unknown = key(symbol!("metric_doc::x").into())?;
    /// assert!(Library::try_diag_unimodular_metric(unknown).is_err());
    /// # Ok::<(), GenericTensorError>(())
    /// ```
    pub fn try_diag_unimodular_metric(key: ExplicitKey<Aind>) -> Result<T, GenericTensorError>
    where
        T::SetData: TensorLibraryData,
    {
        let (space, size) = Self::metric_space(&key)?;
        // The representation reads the signs of a slice's root coordinates.
        let signs = (0..size)
            .map(|coordinate| space.try_is_neg(coordinate))
            .collect::<Result<Vec<_>, _>>()?;
        let mut tensor = T::empty(key, T::SetData::zero());

        for (i, negative) in signs.into_iter().enumerate() {
            if negative {
                tensor.set(&[i, i], T::SetData::minus_one()).unwrap();
            } else {
                tensor.set(&[i, i], T::SetData::one()).unwrap();
            }
        }
        Ok(tensor)
    }

    pub fn insert_explicit(&mut self, data: Canonicalized<T>) {
        let key = data.canonical().structure().clone();
        self.explicit_dimension.insert(key, data);
    }

    pub fn insert_explicit_dense(
        &mut self,
        key: Canonicalized<ExplicitKey<Aind>>,
        data: Vec<T::Data>,
    ) -> Result<()> {
        let layout = TensorDataLayout::from_canonicalized(&key)?;
        let storage_data = layout.reorder_to_storage(data)?;
        let (storage_key, canonical_layout) = key.into_parts();
        let tensor = T::from_dense(storage_key.clone(), storage_data)?;
        self.explicit_dimension.insert(
            storage_key,
            Canonicalized::from_parts(tensor, canonical_layout),
        );
        Ok(())
    }

    pub fn insert_explicit_sparse(
        &mut self,
        key: Canonicalized<ExplicitKey<Aind>>,
        data: impl IntoIterator<Item = (Vec<ConcreteIndex>, T::Data)>,
        zero: T::Data,
    ) -> Result<()> {
        let layout = TensorDataLayout::from_canonicalized(&key)?;
        let storage_data = data
            .into_iter()
            .map(|(indices, value)| {
                layout
                    .logical_expanded_to_storage_expanded(&indices)
                    .map(|indices| (indices, value))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let (storage_key, canonical_layout) = key.into_parts();
        let tensor = T::from_sparse(storage_key.clone(), storage_data, zero)?;
        self.explicit_dimension.insert(
            storage_key,
            Canonicalized::from_parts(tensor, canonical_layout),
        );
        Ok(())
    }

    /// Register a factory that accepts every dimension of its signature; see
    /// [`Self::insert_fallible_generic`] for one that may reject some.
    pub fn insert_generic(&mut self, key: GenericKey, data: fn(ExplicitKey<Aind>) -> T) {
        self.generic_dimension
            .insert(key, GenericFactory::Infallible(data));
    }

    /// Register a factory that rejects invalid dimensions. Looking up a
    /// rejected signature is an error.
    ///
    /// ```
    /// use spenso::network::library::symbolic::{ETS, ExplicitKey, TensorLibrary};
    /// use spenso::structure::abstract_index::AbstractIndex;
    /// use spenso::structure::representation::{Euclidean, RepName, initialize};
    /// use spenso::tensors::data::DataTensor;
    ///
    /// type Library = TensorLibrary<DataTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>;
    /// initialize();
    /// let mut library = Library::new();
    /// library.insert_fallible_generic(Library::id(Euclidean {}.into()), Library::try_identity);
    /// let key = |size: usize| {
    ///     let space = Euclidean {}.new_rep(size);
    ///     ExplicitKey::from_iter([space, space], ETS.metric, None).into_canonical()
    /// };
    /// assert!(library.get(&key(3)).is_ok());
    /// assert!(library.get(&key(0)).is_err());
    /// ```
    pub fn insert_fallible_generic(
        &mut self,
        key: GenericKey,
        data: fn(ExplicitKey<Aind>) -> Result<T, GenericTensorError>,
    ) {
        self.generic_dimension
            .insert(key, GenericFactory::Fallible(data));
    }

    /// Look up a tensor together with the layout that relates its logical input to storage.
    ///
    /// # Errors
    ///
    /// Returns [`LibraryError::NotFound`] for an unknown signature, and the
    /// [`GenericTensorError`] with [`LibraryError::InvalidKey`] as its source
    /// for dimensions that a factory rejects.
    pub fn get(&self, key: &ExplicitKey<Aind>) -> Result<Cow<'_, Canonicalized<T>>>
    where
        T: Clone,
        LibraryError<ExplicitKey<Aind>>: Into<eyre::Error>,
    {
        // println!("Trying:{}", key);

        if let Some(tensor) = self.explicit_dimension.get(key) {
            Ok(Cow::Borrowed(tensor))
        } else if let Some(builder) = self.generic_dimension.get(&key.clone().into()) {
            let tensor = builder.build(key.clone()).map_err(|reason| {
                let error: eyre::Error = LibraryError::<ExplicitKey<Aind>>::InvalidKey.into();
                error.wrap_err(reason)
            })?;
            Ok(Cow::Owned(Canonicalized::from_parts(
                tensor,
                CanonicalLayout::identity(key.order()),
            )))
        } else {
            Err(LibraryError::NotFound(key.clone()).into())
        }
    }

    /// Look up only the canonical storage payload, explicitly discarding layout history.
    pub fn get_storage(&self, key: &ExplicitKey<Aind>) -> Result<Cow<'_, T>>
    where
        T: Clone,
        LibraryError<ExplicitKey<Aind>>: Into<eyre::Error>,
    {
        Ok(match self.get(key)? {
            Cow::Borrowed(tensor) => Cow::Borrowed(tensor.canonical()),
            Cow::Owned(tensor) => Cow::Owned(tensor.into_canonical()),
        })
    }
}

#[cfg(test)]
mod metric_normalization_tests {
    use super::*;
    use symbolica::function;

    fn assert_metric(value: &Atom) {
        assert!(
            matches!(value.as_view(), AtomView::Fun(function)
            if function.get_symbol() == ETS.metric),
            "{value}"
        );
    }

    #[test]
    fn fixed_minkowski_basis_products_preserve_dimension_and_factorization() {
        use crate::structure::representation::Minkowski;

        initialize();
        let dimension = Atom::var(symbol!("fixed_metric_basis::d"));
        let basis = |component: usize, dimension: &Atom| {
            function!(
                ETS.delta,
                function!(AIND_SYMBOLS.cind, component),
                Minkowski {}.to_symbolic([dimension])
            )
        };
        let spectator = (&dimension - Atom::num(2))
            * (Atom::var(symbol!("fixed_metric_basis::x"))
                + Atom::var(symbol!("fixed_metric_basis::y")))
            .pow(9);
        for space_dimension in [dimension.clone(), Atom::num(4)] {
            for left in 0..4 {
                for right in 0..4 {
                    let sign = if left != right {
                        0
                    } else if left == 0 {
                        1
                    } else {
                        -1
                    };
                    for head in [ETS.metric, SPENSO_TAG.dot] {
                        let product = function!(
                            head,
                            basis(left, &space_dimension),
                            basis(right, &space_dimension)
                        );
                        assert_eq!(product, Atom::num(sign));
                        assert_eq!(&spectator * &product, Atom::num(sign) * &spectator);
                        assert_eq!(
                            (&spectator * product).pow(2),
                            Atom::num(sign * sign) * spectator.pow(2)
                        );
                    }
                }
            }
        }
        // A known larger space proves bounds beyond the physical 0..3 axes.
        for head in [ETS.metric, SPENSO_TAG.dot] {
            assert_eq!(
                function!(head, basis(4, &Atom::num(6)), basis(4, &Atom::num(6))),
                Atom::num(-1)
            );
            // Rebuilding after a dimension substitution invokes the same
            // intrinsic rule; no whole-expression normalization is needed.
            let unresolved = function!(head, basis(4, &dimension), basis(4, &dimension));
            assert_eq!(
                unresolved
                    .replace(dimension.to_pattern())
                    .with(Atom::num(6)),
                Atom::num(-1)
            );
            assert_eq!(
                function!(head, basis(0, &dimension), basis(0, &dimension)).pow(3),
                Atom::one()
            );
        }
    }

    #[test]
    fn fixed_basis_products_reject_unproven_or_incompatible_components() {
        use crate::structure::representation::{Euclidean, Minkowski};

        initialize();
        let dimension = Atom::var(symbol!("fixed_metric_bounds::d"));
        let other_dimension = Atom::var(symbol!("fixed_metric_bounds::e"));
        let mink = |dimension: &Atom| Minkowski {}.to_symbolic([dimension]);
        let basis =
            |component: Atom, representation: Atom| function!(ETS.delta, component, representation);
        let fixed = |component: i32, dimension: &Atom| {
            basis(function!(AIND_SYMBOLS.cind, component), mink(dimension))
        };
        let valid = fixed(1, &dimension);
        let unknown_vector = function!(
            SPENSO_TAG.rank_one_tensor_symbol("fixed_metric_bounds::p"),
            mink(&dimension)
        );
        let invalid_vectors = [
            fixed(-1, &dimension),
            basis(
                function!(AIND_SYMBOLS.cind, Atom::num((1, 2))),
                mink(&dimension),
            ),
            basis(
                function!(AIND_SYMBOLS.cind, Atom::num(1), Atom::num(2)),
                mink(&dimension),
            ),
            basis(function!(AIND_SYMBOLS.find, Atom::num(1)), mink(&dimension)),
            basis(Atom::num(1), mink(&dimension)),
            basis(
                function!(AIND_SYMBOLS.cind, Atom::num(1)),
                Minkowski {}.to_symbolic([&dimension, &Atom::num(7)]),
            ),
            fixed(4, &dimension),
            fixed(4, &Atom::num(4)),
            fixed(1, &Atom::num(0)),
            fixed(1, &Atom::num(-1)),
            fixed(1, &Atom::num((3, 2))),
            unknown_vector,
        ];
        for head in [ETS.metric, SPENSO_TAG.dot] {
            for invalid in &invalid_vectors {
                let product = function!(head, invalid, invalid);
                assert!(
                    matches!(product.as_view(), AtomView::Fun(function) if function.get_symbol() == head),
                    "{product}"
                );
            }
            for incompatible in [
                fixed(1, &other_dimension),
                fixed(1, &Atom::num(4)),
                basis(
                    function!(AIND_SYMBOLS.cind, Atom::num(1)),
                    Euclidean {}.to_symbolic([&dimension]),
                ),
            ] {
                let product = function!(head, &valid, incompatible);
                assert!(
                    matches!(product.as_view(), AtomView::Fun(function) if function.get_symbol() == head),
                    "{product}"
                );
            }
            let wildcard = Atom::var(symbol!("fixed_metric_bounds::d_"));
            let product = function!(head, fixed(1, &wildcard), fixed(1, &wildcard));
            assert!(
                matches!(product.as_view(), AtomView::Fun(function) if function.get_symbol() == head)
            );
            let euclidean = basis(
                function!(AIND_SYMBOLS.cind, Atom::num(1)),
                Euclidean {}.to_symbolic([Atom::num(3)]),
            );
            assert_eq!(function!(head, &euclidean, &euclidean), Atom::one());
        }
    }

    #[test]
    fn metric_constructor_traces_exact_abstract_slots() {
        let rep = SPENSO_TAG.self_dual_symbol("metric_norm_selfdual");
        let n = Atom::var(symbol!("metric_norm_N"));
        let dimension = n.pow(2) - 1;
        let index = function!(symbol!("metric_norm_index"), symbol!("metric_norm_a"));
        let slot = function!(rep, &dimension, &index);
        assert_eq!(ETS.metric(&slot, &slot), dimension);

        let large = function!(rep, &dimension, Atom::num(4_294_967_297_i64));
        let small = function!(rep, &dimension, Atom::num(1));
        assert_eq!(ETS.metric(&large, &large), dimension);
        assert_metric(&ETS.metric(&small, &large));
        assert_metric(&ETS.metric(&slot, function!(rep, Atom::num(4), &index)));
        assert_metric(&ETS.metric(
            &slot,
            function!(
                SPENSO_TAG.self_dual_symbol("metric_norm_other"),
                &dimension,
                &index
            ),
        ));
    }

    #[test]
    fn metric_constructor_respects_variance_and_concrete_components() {
        let rep = SPENSO_TAG.dualizable_symbol("metric_norm_dualizable");
        let dimension = Atom::var(symbol!("metric_norm_D"));
        let slot = function!(rep, &dimension, Atom::num(3));
        let dual = function!(AIND_SYMBOLS.dind, &slot);
        assert_eq!(ETS.metric(&slot, &dual), dimension);
        assert_eq!(ETS.metric(&dual, &slot), dimension);
        assert_metric(&ETS.metric(&slot, &slot));
        assert_metric(&ETS.metric(&dual, &dual));

        let self_dual = SPENSO_TAG.self_dual_symbol("metric_norm_components");
        let component = function!(AIND_SYMBOLS.cind, Atom::num(1));
        assert_metric(&ETS.metric(&component, &component));
        let invalid_slot = function!(self_dual, &dimension, &component);
        assert_metric(&ETS.metric(&invalid_slot, &invalid_slot));
        let slot = function!(self_dual, &dimension, Atom::num(1));
        // The existing variance callback removes dind around self-dual slots
        // before the metric callback sees either argument.
        let wrapped_slot = function!(AIND_SYMBOLS.dind, &slot);
        assert_eq!(wrapped_slot, slot);
        assert_eq!(ETS.metric(&slot, &wrapped_slot), dimension);

        let compact_rep = function!(self_dual, &dimension);
        let wrapped_compact = function!(AIND_SYMBOLS.dind, &compact_rep);
        assert_eq!(wrapped_compact, compact_rep);
        let vector = SPENSO_TAG.rank_one_tensor_symbol("metric_norm_selfdual_vector");
        assert_eq!(
            ETS.metric(&slot, function!(vector, &wrapped_compact)),
            function!(vector, &slot)
        );
    }

    #[test]
    fn metric_constructor_compacts_canonical_vectors() {
        let rep = SPENSO_TAG.dualizable_symbol("metric_norm_vector_rep");
        let vector = SPENSO_TAG.rank_one_tensor_symbol("metric_norm_vector");
        let dimension = Atom::var(symbol!("metric_norm_vector_D"));
        let slot = function!(rep, &dimension, symbol!("metric_norm_vector_i"));
        let dual = function!(AIND_SYMBOLS.dind, &slot);
        let compact_rep = function!(rep, &dimension);
        // Nested scalar metadata is retained without interpreting its payload as slots.
        let metadata = function!(symbol!("metric_norm_metadata"; Scalar), &slot);
        let compact = function!(vector, &metadata, &compact_rep);
        for endpoint in [&slot, &dual] {
            let expected = function!(vector, &metadata, endpoint);
            assert_eq!(ETS.metric(endpoint, &compact), expected);
            assert_eq!(ETS.metric(&compact, endpoint), expected);
            let weight = (Atom::var(symbol!("metric_weight_a"))
                + Atom::var(symbol!("metric_weight_b")))
            .pow(7)
                / Atom::var(symbol!("metric_weight_t"));
            assert_eq!(
                ETS.metric(endpoint, &weight * &compact),
                &weight * &expected
            );
            assert_eq!(
                ETS.metric(&weight * &compact, endpoint),
                &weight * &expected
            );
        }
    }

    #[test]
    fn metric_constructor_leaves_malformed_and_mismatched_vectors_unchanged() {
        let rep = SPENSO_TAG.self_dual_symbol("metric_norm_strict_rep");
        let vector = SPENSO_TAG.rank_one_tensor_symbol("metric_norm_strict_vector");
        let dimension = Atom::var(symbol!("metric_norm_strict_D"));
        let compact_rep = function!(rep, &dimension);
        let slot = function!(rep, &dimension, symbol!("metric_norm_strict_i"));
        for malformed in [
            function!(vector),
            function!(vector, symbol!("metric_norm_metadata_only")),
            function!(vector, function!(rep, Atom::num(5))),
            function!(vector, &compact_rep, &compact_rep),
            function!(vector, &slot, &compact_rep),
            function!(vector, function!(rep)),
            function!(
                vector,
                function!(rep, &dimension, Atom::num(1), Atom::num(2))
            ),
            function!(
                vector,
                function!(AIND_SYMBOLS.dind, &compact_rep, Atom::num(1))
            ),
            function!(symbol!("metric_norm_untagged_vector"), &compact_rep),
        ] {
            assert_metric(&ETS.metric(&slot, &malformed));
        }
        let malformed_slot = function!(rep, &dimension, Atom::num(1), Atom::num(2));
        assert_metric(&ETS.metric(&malformed_slot, &malformed_slot));
        assert_metric(&function!(ETS.metric, &slot));
        assert_metric(&function!(ETS.metric, &slot, &slot, &slot));
    }

    #[test]
    fn metric_constructor_preserves_wildcard_templates() {
        let rep = SPENSO_TAG.self_dual_symbol("metric_norm_pattern_rep");
        let vector = SPENSO_TAG.rank_one_tensor_symbol("metric_norm_pattern_vector");
        let dimension = Atom::var(symbol!("metric_norm_pattern_D"));
        let index = Atom::var(symbol!("metric_norm_pattern_i"));
        for (dimension, index) in [
            (dimension.clone(), Atom::var(symbol!("metric_norm_index_"))),
            (Atom::var(symbol!("metric_norm_dimension_")), index.clone()),
            (
                dimension.clone(),
                function!(symbol!("metric_norm_index_function_"), &index),
            ),
        ] {
            let slot = function!(rep, &dimension, &index);
            assert_metric(&ETS.metric(&slot, &slot));
            assert_metric(&ETS.metric(&slot, function!(vector, function!(rep, &dimension))));
        }
        let slot = function!(rep, &dimension, &index);
        let compact = function!(
            vector,
            symbol!("metric_norm_metadata___"),
            function!(rep, &dimension)
        );
        assert_metric(&ETS.metric(&slot, &compact));
        let wildcard_rep = SPENSO_TAG.self_dual_symbol("metric_norm_rep_");
        let slot = function!(wildcard_rep, &dimension, &index);
        assert_metric(&ETS.metric(&slot, &slot));
    }

    #[test]
    fn metric_constructor_renormalizes_changed_arguments_and_composes_in_powers() {
        let rep = SPENSO_TAG.self_dual_symbol("metric_norm_rebuild_rep");
        let vector = SPENSO_TAG.rank_one_tensor_symbol("metric_norm_rebuild_vector");
        let dimension = Atom::var(symbol!("metric_norm_rebuild_D"));
        let other_dimension = Atom::var(symbol!("metric_norm_rebuild_E"));
        let first = Atom::var(symbol!("metric_norm_rebuild_i"));
        let second = Atom::var(symbol!("metric_norm_rebuild_j"));
        let slot = function!(rep, &dimension, &first);
        let metric = ETS.metric(&slot, function!(rep, &dimension, &second));
        assert_eq!(
            metric.replace(second.to_pattern()).with(first.to_pattern()),
            dimension
        );
        let metric = ETS.metric(&slot, function!(vector, function!(rep, &other_dimension)));
        assert_eq!(
            metric
                .replace(other_dimension.to_pattern())
                .with(dimension.to_pattern()),
            function!(vector, &slot)
        );

        let trace = ETS.metric(&slot, &slot);
        assert_eq!(trace.pow(2), dimension.pow(2));
        assert_eq!(trace.pow(3), dimension.pow(3));
        assert_eq!(ETS.metric(&slot * 3, &slot), &dimension * 3);
    }
}

#[cfg(test)]
mod slice_projection_tests {
    use symbolica::{function, parse};

    use super::*;
    use crate::network::library::panicing::ErroringLibrary;
    use crate::network::parsing::{ParseSettings, ShadowedStructure};
    use crate::network::store::NetworkStore;
    use crate::network::{ExecutionResult, Network, Sequential, SmallestDegree};
    use crate::structure::abstract_index::AbstractIndex;
    use crate::structure::representation::{Euclidean, Lorentz, Minkowski, Representation};
    use crate::tensor_symbol;
    use crate::tensors::data::{DataTensor, GetTensorData};

    /// Exact components keep the expected scalars free of floating-point noise.
    type Library = TensorLibrary<ParamTensor<ExplicitKey<AbstractIndex>>, AbstractIndex>;

    fn d() -> Dimension {
        Dimension::from(symbol!("slice_projection::d"))
    }

    fn dh() -> Dimension {
        Dimension::from(symbol!("slice_projection::dh"))
    }

    fn slot<T: RepName>(representation: Representation<T>, index: impl Into<Atom>) -> Atom {
        representation.to_symbolic([index.into()])
    }

    fn label(name: &str) -> Atom {
        Atom::var(symbol!(&format!("slice_projection::{name}")))
    }

    fn vector(name: &str) -> Symbol {
        SPENSO_TAG.rank_one_tensor_symbol(&format!("slice_projection::{name}"))
    }

    fn basis(component: usize, representation: Representation<Minkowski>) -> Atom {
        function!(
            ETS.delta,
            function!(AIND_SYMBOLS.cind, component as i64),
            representation.to_symbolic([])
        )
    }

    /// The fixed coordinate vector of `space`, placed on one of its slots.
    fn indexed_basis(component: usize, slot: &Atom) -> Atom {
        function!(
            ETS.delta,
            function!(AIND_SYMBOLS.cind, component as i64),
            slot
        )
    }

    fn assert_proj(value: &Atom) {
        assert!(
            matches!(value.as_view(), AtomView::Fun(function) if function.get_symbol() == ETS.proj),
            "{value}"
        );
    }

    #[test]
    fn metric_traces_over_slices_are_their_sizes() {
        let regulated = Minkowski {}.new_rep(d());
        let physical = slot(regulated.slice(0, 4).unwrap(), label("mu"));
        assert_eq!(ETS.metric(&physical, &physical), Atom::num(4));
        assert_eq!(ETS.metric_literal(&physical, &physical), Atom::num(4));
        let extra = slot(regulated.slice(4, dh()).unwrap(), label("y"));
        assert_eq!(ETS.metric(&extra, &extra), dh().to_symbolic());
        let spatial = slot(Minkowski {}.new_rep(4).slice(1, 3).unwrap(), label("i"));
        assert_eq!(ETS.metric(&spatial, &spatial), Atom::num(3));
    }

    #[test]
    fn fixed_basis_products_on_slices_use_root_coordinate_signs() {
        let spacetime = Minkowski {}.new_rep(4);
        let space = spacetime.slice(1, 3).unwrap();
        // Local spatial coordinate 0 is the root coordinate 1.
        assert_eq!(ETS.metric(basis(0, space), basis(0, space)), Atom::num(-1));
        assert_eq!(ETS.metric(basis(1, space), basis(2, space)), Atom::Zero);
        let regulated = Minkowski {}.new_rep(d());
        let physical = regulated.slice(0, 4).unwrap();
        assert_eq!(
            ETS.metric(basis(0, physical), basis(0, physical)),
            Atom::one()
        );
        assert_eq!(
            ETS.metric(basis(3, physical), basis(3, physical)),
            Atom::num(-1)
        );
        // A symbolic-length slice past the physical subspace fixes no coordinate.
        let extra = regulated.slice(4, dh()).unwrap();
        assert!(matches!(
            ETS.metric(basis(0, extra), basis(0, extra)).as_view(),
            AtomView::Fun(function) if function.get_symbol() == ETS.metric
        ));
    }

    #[test]
    fn projections_between_explicit_slots_reduce_to_metrics_or_vanish() {
        let regulated = Minkowski {}.new_rep(d());
        let physical = regulated.slice(0, 4).unwrap();
        let extra = regulated.slice(4, dh()).unwrap();
        let (mu, nu) = (label("mu"), label("nu"));

        assert_eq!(
            ETS.proj(slot(physical, mu.clone()), slot(physical, nu.clone())),
            ETS.metric(slot(physical, mu.clone()), slot(physical, nu.clone()))
        );
        assert_eq!(
            ETS.proj(slot(physical, mu.clone()), slot(physical, mu.clone())),
            Atom::num(4)
        );
        assert_eq!(
            ETS.proj(slot(physical, mu.clone()), slot(extra, nu.clone())),
            Atom::Zero
        );
        assert_eq!(
            ETS.proj(
                slot(regulated.slice(2, 0).unwrap(), mu.clone()),
                slot(regulated, nu.clone())
            ),
            Atom::Zero
        );
        let spacetime = Minkowski {}.new_rep(4);
        assert_eq!(
            ETS.proj(
                slot(spacetime.slice(0, 1).unwrap(), mu.clone()),
                slot(spacetime.slice(1, 3).unwrap(), nu.clone())
            ),
            Atom::Zero
        );
        // Inclusions and unprovable relations are kept.
        assert_proj(&ETS.proj(slot(physical, mu.clone()), slot(regulated, nu.clone())));
        let x = Dimension::from(symbol!("slice_projection::x"));
        assert_proj(&ETS.proj(
            slot(physical, mu.clone()),
            slot(regulated.slice(x, 2).unwrap(), nu.clone()),
        ));
        // Different representations and variances do not interact.
        assert_proj(&ETS.proj(
            slot(physical, mu.clone()),
            slot(
                Euclidean {}.new_rep(d()).slice(4, dh()).unwrap(),
                nu.clone(),
            ),
        ));
        let lorentz = Lorentz {}.new_rep(d());
        let (low, high) = (
            lorentz.slice(0, 4).unwrap(),
            lorentz.slice(4, dh()).unwrap(),
        );
        assert_eq!(
            ETS.proj(slot(low.dual(), mu.clone()), slot(high, nu.clone())),
            Atom::Zero
        );
        // Two upper indices of a dualizable representation cannot contract.
        assert_proj(&ETS.proj(slot(low, mu.clone()), slot(high, nu.clone())));
    }

    #[test]
    fn projections_of_fixed_basis_vectors_compare_root_coordinates() {
        let spacetime = Minkowski {}.new_rep(4);
        let (time, space) = (
            spacetime.slice(0, 1).unwrap(),
            spacetime.slice(1, 3).unwrap(),
        );
        assert_eq!(
            ETS.proj(basis(1, space), basis(2, spacetime)),
            Atom::num(-1)
        );
        assert_eq!(ETS.proj(basis(0, time), basis(0, spacetime)), Atom::one());
        assert_eq!(ETS.proj(basis(0, space), basis(0, spacetime)), Atom::Zero);
        assert_eq!(ETS.proj(basis(0, time), basis(0, space)), Atom::Zero);
        let regulated = Minkowski {}.new_rep(d());
        let physical = regulated.slice(0, 4).unwrap();
        assert_eq!(
            ETS.proj(basis(0, physical), basis(0, regulated)),
            Atom::one()
        );
        assert_eq!(
            ETS.proj(basis(2, physical), basis(2, regulated)),
            Atom::num(-1)
        );
        assert_eq!(
            ETS.proj(basis(1, physical), basis(2, regulated)),
            Atom::Zero
        );
    }

    #[test]
    fn zero_length_projections_vanish_before_becoming_metrics() {
        let empty = Minkowski {}.new_rep(4).slice(4, 0).unwrap();
        let (a, b) = (slot(empty, label("a")), slot(empty, label("b")));
        assert_eq!(ETS.proj(&a, &b), Atom::Zero);
        assert_eq!(ETS.proj(&a, &a), Atom::Zero);
        let k = function!(vector("k"), empty.to_symbolic([]));
        assert_eq!(ETS.proj(&a, &k), Atom::Zero);
        assert_eq!(ETS.proj(&k, &k), Atom::Zero);
    }

    #[test]
    fn fixed_basis_vectors_are_translated_onto_slots_of_other_subspaces() {
        let spacetime = Minkowski {}.new_rep(4);
        let space = spacetime.slice(1, 3).unwrap();
        let x = slot(space, label("x"));
        let mu = slot(spacetime, label("mu"));

        assert_eq!(ETS.proj(&x, basis(0, spacetime)), Atom::Zero);
        for component in 1..4 {
            assert_eq!(
                ETS.proj(&x, basis(component, spacetime)),
                indexed_basis(component - 1, &x)
            );
            // A coordinate of a subspace is also one of the containing space.
            assert_eq!(
                ETS.proj(&mu, basis(component - 1, space)),
                indexed_basis(component, &mu)
            );
        }
        let plane = slot(spacetime.slice(1, 2).unwrap(), label("x"));
        assert_eq!(ETS.proj(&plane, basis(3, spacetime)), Atom::Zero);
        // Equal spaces share the metric's spelling.
        assert_eq!(
            ETS.proj(&x, basis(2, space)),
            ETS.metric(&x, basis(2, space))
        );
        assert_eq!(ETS.proj(&x, basis(2, space)), indexed_basis(2, &x));
        let weight = label("w").pow(3);
        assert_eq!(
            ETS.proj(&x, &weight * basis(1, spacetime)),
            &weight * indexed_basis(0, &x)
        );
        assert_eq!(ETS.proj(&x, &weight * basis(0, spacetime)), Atom::Zero);

        let regulated = Minkowski {}.new_rep(d());
        let physical = slot(regulated.slice(0, 4).unwrap(), label("mu"));
        assert_eq!(
            ETS.proj(&physical, basis(3, regulated)),
            indexed_basis(3, &physical)
        );
        assert_eq!(ETS.proj(&physical, basis(4, regulated)), Atom::Zero);
        let full = slot(regulated, label("mu"));
        assert_eq!(
            ETS.proj(&full, basis(1, regulated.slice(1, 3).unwrap())),
            indexed_basis(2, &full)
        );
        // Dualizable slots keep their variance.
        let lorentz = Lorentz {}.new_rep(4);
        let low = lorentz.slice(1, 3).unwrap();
        for port in [slot(low, label("x")), slot(low.dual(), label("x"))] {
            let source = function!(
                ETS.delta,
                function!(AIND_SYMBOLS.cind, 2),
                lorentz.to_symbolic([])
            );
            assert_eq!(ETS.proj(&port, source), indexed_basis(1, &port));
        }
    }

    #[test]
    fn unproven_fixed_basis_projections_are_kept() {
        let regulated = Minkowski {}.new_rep(d());
        let x = Dimension::from(symbol!("slice_projection::x"));
        // The slot starts at an unknown coordinate.
        assert_proj(&ETS.proj(
            slot(regulated.slice(x, 2).unwrap(), label("y")),
            basis(0, regulated),
        ));
        // The slot starts at a known coordinate, but may be too short.
        let extra = slot(regulated.slice(4, dh()).unwrap(), label("y"));
        assert_proj(&ETS.proj(&extra, basis(5, regulated)));
        assert_eq!(ETS.proj(&extra, basis(3, regulated)), Atom::Zero);
        let short = Minkowski {}.new_rep(4).slice(0, x).unwrap();
        assert_proj(&ETS.proj(slot(short, label("y")), basis(0, Minkowski {}.new_rep(4))));
        // Neither a coordinate beyond the source nor an unknown one is fixed.
        let spacetime = Minkowski {}.new_rep(6);
        let mu = slot(spacetime, label("mu"));
        assert_proj(&ETS.proj(&mu, basis(4, spacetime.slice(0, 4).unwrap())));
        let unknown = function!(
            ETS.delta,
            function!(AIND_SYMBOLS.cind, symbol!("slice_projection::i")),
            spacetime.to_symbolic([])
        );
        assert_proj(&ETS.proj(slot(spacetime.slice(1, 3).unwrap(), label("mu")), unknown));
    }

    #[test]
    fn projections_between_different_roots_are_kept_even_for_empty_spaces() {
        let empty = Minkowski {}.new_rep(4).slice(4, 0).unwrap();
        let regulated = Minkowski {}.new_rep(d());
        let (a, b) = (slot(empty, label("a")), slot(regulated, label("b")));
        let k = |space: Representation<Minkowski>| function!(vector("k"), space.to_symbolic([]));
        for (first, second) in [
            (a.clone(), b.clone()),
            (a, k(regulated)),
            (k(empty), b),
            (k(empty), k(regulated)),
            (empty.to_symbolic([]), regulated.to_symbolic([])),
        ] {
            assert_proj(&ETS.proj(&first, &second));
            assert_proj(&ETS.proj_literal(&first, &second));
        }
    }

    #[test]
    fn fixed_basis_translation_needs_a_proven_source_coordinate() {
        let spacetime = Minkowski {}.new_rep(6);
        let n = Dimension::from(symbol!("slice_projection::n"));
        let source = spacetime.slice(1, n).unwrap();
        // The source contains its coordinate 2 only for n > 2.
        for target in [spacetime, spacetime.slice(0, 5).unwrap()] {
            assert_proj(&ETS.proj(slot(target, label("mu")), basis(2, source)));
        }
        assert_eq!(
            ETS.proj(
                slot(spacetime.slice(0, 2).unwrap(), label("mu")),
                basis(2, source)
            ),
            Atom::Zero
        );
        // A source containing the target also contains its coordinates.
        let euclidean = Euclidean {}.new_rep(d());
        let port = slot(euclidean.slice(0, 4).unwrap(), label("mu"));
        let coordinate = function!(
            ETS.delta,
            function!(AIND_SYMBOLS.cind, 2),
            euclidean.to_symbolic([])
        );
        assert_eq!(ETS.proj(&port, coordinate), indexed_basis(2, &port));
    }

    #[test]
    fn projections_between_unresolved_ports_reduce_to_metrics_or_vanish() {
        let regulated = Minkowski {}.new_rep(d());
        let physical = regulated.slice(0, 4).unwrap();
        let extra = regulated.slice(4, dh()).unwrap();
        let port = |space: Representation<Minkowski>| space.to_symbolic([]);

        assert_eq!(ETS.proj(port(physical), port(extra)), Atom::Zero);
        assert_eq!(
            ETS.proj(port(regulated.slice(2, 0).unwrap()), port(regulated)),
            Atom::Zero
        );
        let metric = ETS.proj(port(physical), port(physical));
        assert_eq!(metric, ETS.metric(port(physical), port(physical)));
        assert!(matches!(
            metric.as_view(),
            AtomView::Fun(function) if function.get_symbol() == ETS.metric
        ));
        assert_proj(&ETS.proj(port(physical), port(regulated)));
        // One port may already carry its index.
        let mu = slot(physical, label("mu"));
        assert_eq!(ETS.proj(&mu, port(extra)), Atom::Zero);
        assert_eq!(
            ETS.proj(&mu, port(physical)),
            ETS.metric(&mu, port(physical))
        );
        // Variances must be complementary.
        let lorentz = Lorentz {}.new_rep(d());
        let (low, high) = (
            lorentz.slice(0, 4).unwrap(),
            lorentz.slice(4, dh()).unwrap(),
        );
        assert_eq!(
            ETS.proj(low.dual().to_symbolic([]), high.to_symbolic([])),
            Atom::Zero
        );
        assert_proj(&ETS.proj(low.to_symbolic([]), high.to_symbolic([])));
        // A wildcard dimension keeps the template unless it is literal data.
        let wild = Minkowski {}
            .new_rep(Dimension::from(symbol!("slice_projection::n_")))
            .slice(0, 4)
            .unwrap();
        assert_proj(&ETS.proj(port(wild), port(wild)));
        assert_eq!(
            ETS.proj_literal(port(wild), port(wild)),
            ETS.metric(port(wild), port(wild))
        );
    }

    #[test]
    fn fixed_basis_vectors_select_components_of_compact_vectors() {
        let spacetime = Minkowski {}.new_rep(4);
        let space = spacetime.slice(1, 3).unwrap();
        let k = |representation: Representation<Minkowski>| {
            function!(vector("k"), representation.to_symbolic([]))
        };
        assert_eq!(ETS.proj(basis(0, spacetime), k(space)), Atom::Zero);
        assert_eq!(
            ETS.proj(basis(2, spacetime), k(space)),
            ETS.metric(basis(1, space), k(space))
        );
        assert_eq!(
            ETS.proj(k(spacetime), basis(1, space)),
            ETS.metric(basis(2, spacetime), k(spacetime))
        );
        let (v, w) = (label("v"), label("w"));
        assert_eq!(
            ETS.proj(&v * basis(1, space), &w * basis(2, spacetime)),
            -&v * &w
        );
    }

    #[test]
    fn restrictions_are_kept_when_a_symbolic_offset_hides_component_labels() {
        let euclidean = Euclidean {}.new_rep(d());
        let x = Dimension::from(symbol!("slice_projection::x"));
        let k = |representation: Representation<Euclidean>| {
            function!(vector("k"), representation.to_symbolic([]))
        };
        let hidden = euclidean.slice(x, 2).unwrap();
        let y = slot(hidden, label("y"));
        // k(0) on the slice would be k(x) on the full space.
        assert_proj(&ETS.proj(&y, k(euclidean)));
        assert_proj(&ETS.proj(k(hidden), k(euclidean)));
        // With the same offset, both label their components alike.
        let longer = euclidean.slice(x, 3).unwrap();
        assert_eq!(
            ETS.proj(&y, k(longer)),
            function!(vector("k"), slot(hidden, label("y")))
        );
        // A symbolic length has no components, as for evanescent subspaces.
        let evanescent = slot(euclidean.slice(x, dh()).unwrap(), label("y"));
        assert_eq!(
            ETS.proj(&evanescent, k(euclidean)),
            function!(vector("k"), &evanescent)
        );
        // An overlap whose offset is not the first vector's is kept as well.
        let next = Dimension::try_from((x.to_symbolic() + 1).as_view()).unwrap();
        let shifted = euclidean.slice(next, 3).unwrap();
        assert_proj(&ETS.proj(k(longer), k(shifted)));
    }

    #[test]
    fn compact_vectors_are_restricted_onto_contained_slots_only() {
        let regulated = Minkowski {}.new_rep(d());
        let physical = regulated.slice(0, 4).unwrap();
        let extra = regulated.slice(4, dh()).unwrap();
        let (k, p) = (vector("k"), vector("p"));
        let mu = label("mu");

        let restricted = ETS.proj(
            slot(physical, mu.clone()),
            function!(k, regulated.to_symbolic([])),
        );
        assert_eq!(restricted, function!(k, slot(physical, mu.clone())));
        let weight = label("w").pow(3);
        assert_eq!(
            ETS.proj(
                &weight * function!(k, regulated.to_symbolic([])),
                slot(physical, mu.clone())
            ),
            &weight * function!(k, slot(physical, mu.clone()))
        );
        assert_eq!(
            ETS.proj(
                slot(physical, mu.clone()),
                function!(k, physical.to_symbolic([]))
            ),
            function!(k, slot(physical, mu.clone()))
        );
        // Embedding a smaller vector into a larger slot is not a restriction.
        assert_proj(&ETS.proj(
            slot(regulated, mu.clone()),
            function!(p, physical.to_symbolic([])),
        ));
        assert_eq!(
            ETS.proj(
                slot(extra, mu.clone()),
                function!(p, physical.to_symbolic([]))
            ),
            Atom::Zero
        );
    }

    #[test]
    fn compact_vector_pairs_become_metrics_on_shared_coordinates() {
        let regulated = Minkowski {}.new_rep(d());
        let physical = regulated.slice(0, 4).unwrap();
        let (v, w) = (vector("v"), vector("w"));
        let compact =
            |name: Symbol, space: Representation<Minkowski>| function!(name, space.to_symbolic([]));
        assert_eq!(
            ETS.proj(compact(v, physical), compact(w, regulated)),
            ETS.metric(compact(v, physical), compact(w, physical))
        );
        assert_eq!(
            ETS.proj(compact(v, regulated), compact(w, physical)),
            ETS.metric(compact(v, physical), compact(w, physical))
        );
        assert_eq!(
            ETS.proj(compact(v, physical), compact(w, physical)),
            ETS.metric(compact(v, physical), compact(w, physical))
        );
        assert_eq!(
            ETS.proj(
                compact(v, physical),
                compact(w, regulated.slice(4, dh()).unwrap())
            ),
            Atom::Zero
        );
        let (low, high) = (
            regulated.slice(0, 2).unwrap(),
            regulated.slice(1, 3).unwrap(),
        );
        let shared = regulated.slice(1, 1).unwrap();
        assert_eq!(
            ETS.proj(compact(v, low), compact(w, high)),
            ETS.metric(compact(v, shared), compact(w, shared))
        );
    }

    #[test]
    fn scalar_weights_of_compact_pairs_are_factored_out() {
        let regulated = Minkowski {}.new_rep(d());
        let physical = regulated.slice(0, 4).unwrap();
        let extra = regulated.slice(4, dh()).unwrap();
        let compact = |name: &str, space: Representation<Minkowski>| {
            function!(vector(name), space.to_symbolic([]))
        };
        let (a, b) = (label("wa").pow(3), label("wb") + label("wc"));
        let expected = &a * &b * ETS.metric(compact("v", physical), compact("w", physical));
        assert_eq!(
            ETS.proj(&a * compact("v", physical), &b * compact("w", regulated)),
            expected
        );
        assert_eq!(
            ETS.proj(&a * compact("v", regulated), &b * compact("w", physical)),
            expected
        );
        assert_eq!(
            ETS.proj(&a * compact("v", physical), compact("w", physical)),
            &a * ETS.metric(compact("v", physical), compact("w", physical))
        );
        for (left, right) in [(&a, &b), (&a, &Atom::one()), (&Atom::one(), &b)] {
            assert_eq!(
                ETS.proj(left * compact("v", physical), right * compact("w", extra)),
                Atom::Zero
            );
        }
        // A weight with its own tensor structure is not a scalar.
        let tensor = function!(vector("t"), slot(physical, label("mu")));
        assert_proj(&ETS.proj(&tensor * compact("v", physical), compact("w", regulated)));
    }

    #[test]
    fn projection_templates_with_wildcards_are_kept() {
        let regulated = Minkowski {}.new_rep(d());
        let physical = regulated.slice(0, 4).unwrap();
        let extra = regulated.slice(4, dh()).unwrap();
        let index = Atom::var(symbol!("slice_projection::i_"));
        let template = ETS.proj(slot(physical, index.clone()), slot(extra, index.clone()));
        assert_proj(&template);
        assert_eq!(
            ETS.proj_literal(slot(physical, index.clone()), slot(extra, index.clone())),
            Atom::Zero
        );
        let wildcard_dimension =
            Minkowski {}.new_rep(Dimension::from(symbol!("slice_projection::n_")));
        assert_proj(&ETS.proj(
            slot(wildcard_dimension, label("mu")),
            slot(wildcard_dimension, label("nu")),
        ));
        assert_proj(&ETS.proj(
            slot(physical, index.clone()),
            function!(vector("k"), regulated.to_symbolic([])),
        ));
    }

    fn entry(
        tensor: &DataTensor<f64, ExplicitKey<AbstractIndex>>,
        row: usize,
        column: usize,
    ) -> f64 {
        tensor.get_owned([row, column]).unwrap_or(0.0)
    }

    fn projection(
        first: Representation<LibraryRep>,
        second: Representation<LibraryRep>,
    ) -> DataTensor<f64, ExplicitKey<AbstractIndex>> {
        let key = ExplicitKey::<AbstractIndex>::from_iter([first, second], ETS.proj, None);
        TensorLibrary::<DataTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::slice_projection(
            key.into_canonical(),
        )
    }

    #[test]
    fn slice_projection_factory_is_rectangular_and_signed_by_root_coordinate() {
        initialize();
        let spacetime = LibraryRep::from(Minkowski {}).new_rep(4);
        let space = spacetime.slice(1, 3).unwrap();
        let tensor = projection(spacetime, space);
        assert_eq!(tensor.shape(), [Dimension::Concrete(4), space.dim]);
        for row in 0..4 {
            for column in 0..3 {
                let expected = if row == column + 1 { -1.0 } else { 0.0 };
                assert_eq!(entry(&tensor, row, column), expected, "[{row}, {column}]");
            }
        }
        let time = spacetime.slice(0, 1).unwrap();
        let tensor = projection(spacetime, time);
        assert_eq!(entry(&tensor, 0, 0), 1.0);
        assert_eq!((1..4).map(|row| entry(&tensor, row, 0)).sum::<f64>(), 0.0);
        let tensor = projection(time, space);
        assert_eq!(tensor.shape(), [time.dim, space.dim]);
        assert!((0..3).all(|column| entry(&tensor, 0, column) == 0.0));

        let lorentz = LibraryRep::from(Lorentz {}).new_rep(4);
        let tensor = projection(lorentz.slice(1, 3).unwrap(), lorentz.dual());
        assert_eq!(
            tensor.shape(),
            [lorentz.slice(1, 3).unwrap().dim, Dimension::Concrete(4)]
        );
        for row in 0..3 {
            for column in 0..4 {
                let expected = if column == row + 1 { 1.0 } else { 0.0 };
                assert_eq!(entry(&tensor, row, column), expected, "[{row}, {column}]");
            }
        }
    }

    #[test]
    fn slice_metrics_use_root_coordinate_signs() {
        initialize();
        let space = LibraryRep::from(Minkowski {})
            .new_rep(4)
            .slice(1, 3)
            .unwrap();
        let key = ExplicitKey::<AbstractIndex>::from_iter([space, space], ETS.metric, None);
        let metric =
            TensorLibrary::<DataTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::diag_unimodular_metric(
                key.into_canonical(),
            );
        for row in 0..3 {
            for column in 0..3 {
                let expected = if row == column { -1.0 } else { 0.0 };
                assert_eq!(entry(&metric, row, column), expected, "[{row}, {column}]");
            }
        }
    }

    fn network(
        expression: &Atom,
        library: &Library,
    ) -> Network<
        NetworkStore<ParamTensor<ShadowedStructure<AbstractIndex>>, Atom>,
        ExplicitKey<AbstractIndex>,
        Symbol,
    > {
        let settings = ParseSettings {
            strict_tensor_filter: StrictTensorFilter::ContainsReps,
            ..Default::default()
        };
        Network::<
            NetworkStore<ParamTensor<ShadowedStructure<AbstractIndex>>, Atom>,
            _,
            Symbol,
        >::try_from_view(expression.as_view(), library, &settings)
        .unwrap()
    }

    fn evaluate(expression: &Atom, library: &Library) -> Atom {
        let mut network = network(expression, library);
        network
            .execute::<Sequential, SmallestDegree, _, _, _>(library, &ErroringLibrary::new())
            .unwrap();
        let ExecutionResult::Val(value) = network.result_scalar().unwrap() else {
            panic!("{expression} did not evaluate to a scalar");
        };
        value.expand()
    }

    /// The result of contracting `expression` to a vector, in storage order.
    fn components(expression: &Atom, library: &Library) -> Vec<Atom> {
        let mut network = network(expression, library);
        network
            .execute::<Sequential, SmallestDegree, _, _, _>(library, &ErroringLibrary::new())
            .unwrap();
        let ExecutionResult::Val(tensor) = network.result_tensor(library).unwrap() else {
            panic!("{expression} did not evaluate to a tensor");
        };
        (0..tensor.size().unwrap())
            .map(|component| {
                tensor
                    .tensor
                    .get_owned([component])
                    .unwrap_or_default()
                    .expand()
            })
            .collect()
    }

    /// Contract `expression`, which must fail instead of panicking.
    fn contraction_error(expression: &Atom, library: &Library) -> String {
        network(expression, library)
            .execute::<Sequential, SmallestDegree, _, _, _>(library, &ErroringLibrary::new())
            .expect_err("the contraction is rejected")
            .to_string()
    }

    fn library() -> Library {
        initialize();
        let mut library = Library::new();
        library.update_ids();
        library
    }

    #[test]
    fn minkowski_projections_contract_like_restricted_metrics() {
        let library = library();
        let spacetime = Minkowski {}.new_rep(4);
        let (time, space) = (
            spacetime.slice(0, 1).unwrap(),
            spacetime.slice(1, 3).unwrap(),
        );
        let (a, b, v, w) = (vector("a"), vector("b"), vector("v"), vector("w"));

        // Π(S, D) Π(D, S) is the metric of S. The components of vectors on S
        // are labelled by their root coordinates.
        let product = ETS.proj(slot(space, 1), slot(spacetime, 2))
            * ETS.proj(slot(spacetime, 2), slot(space, 3))
            * function!(a, slot(space, 1))
            * function!(b, slot(space, 3));
        let metric = ETS.metric(slot(space, 1), slot(space, 3))
            * function!(a, slot(space, 1))
            * function!(b, slot(space, 3));
        let expected = parse!(
            "-slice_projection::a(cind(1))*slice_projection::b(cind(1))
            -slice_projection::a(cind(2))*slice_projection::b(cind(2))
            -slice_projection::a(cind(3))*slice_projection::b(cind(3))"
        );
        assert_eq!(evaluate(&product, &library), expected);
        assert_eq!(evaluate(&metric, &library), expected);

        // Π(D, S) v(D) is v restricted to S, without a sign flip.
        let restricted = ETS.proj(slot(spacetime, 1), slot(space, 2))
            * function!(v, slot(spacetime, 1))
            * function!(w, slot(space, 2));
        assert_eq!(
            evaluate(&restricted, &library),
            parse!(
                "-slice_projection::v(cind(1))*slice_projection::w(cind(1))
                -slice_projection::v(cind(2))*slice_projection::w(cind(2))
                -slice_projection::v(cind(3))*slice_projection::w(cind(3))"
            )
        );

        // Disjoint subspaces are orthogonal.
        let orthogonal = ETS.proj(slot(spacetime, 1), slot(time, 2))
            * ETS.proj(slot(spacetime, 1), slot(space, 3))
            * function!(a, slot(time, 2))
            * function!(b, slot(space, 3));
        assert_eq!(evaluate(&orthogonal, &library), Atom::Zero);

        // Π(D, S) Π(S, D) is the projector onto S, in the metric of D.
        let projector = ETS.proj(slot(spacetime, 1), slot(space, 2))
            * ETS.proj(slot(space, 2), slot(spacetime, 3))
            * function!(a, slot(spacetime, 1))
            * function!(b, slot(spacetime, 3));
        assert_eq!(
            evaluate(&projector, &library),
            parse!(
                "-slice_projection::a(cind(1))*slice_projection::b(cind(1))
                -slice_projection::a(cind(2))*slice_projection::b(cind(2))
                -slice_projection::a(cind(3))*slice_projection::b(cind(3))"
            )
        );
    }

    #[test]
    fn restricted_vectors_shadow_to_the_components_they_contract_to() {
        let library = library();
        let spacetime = Minkowski {}.new_rep(4);
        let space = spacetime.slice(1, 3).unwrap();
        let k = vector("k");
        let (mu, x) = (slot(spacetime, 1), slot(space, 2));

        let restricted = function!(k, &x);
        assert_eq!(
            ETS.proj(&x, function!(k, spacetime.to_symbolic([]))),
            restricted
        );
        let contracted = ETS.proj(&mu, &x) * function!(k, &mu);
        let expected = [1, 2, 3].map(|i| function!(k, function!(AIND_SYMBOLS.cind, i)));
        assert_eq!(components(&restricted, &library), expected);
        assert_eq!(components(&contracted, &library), expected);
        assert_eq!(
            restricted.to_canonical_string(),
            function!(k, &x).to_canonical_string()
        );

        // Higher-rank tensors and dual slots are labelled per axis.
        let lorentz = Lorentz {}.new_rep(4);
        let upper = lorentz.slice(2, 2).unwrap();
        let tensor = tensor_symbol!("slice_projection::t");
        let product = function!(tensor, &x, slot(upper.dual(), 3))
            * function!(k, &x)
            * function!(vector("q"), slot(upper, 3));
        let mut expected = Atom::Zero;
        for i in 1..4 {
            for j in 2..4 {
                let down = Atom::from(DualConciousIndex::Down(j));
                expected -= function!(tensor, function!(AIND_SYMBOLS.cind, i, down))
                    * function!(k, function!(AIND_SYMBOLS.cind, i))
                    * function!(vector("q"), function!(AIND_SYMBOLS.cind, j as i64));
            }
        }
        assert_eq!(evaluate(&product, &library), expected);
    }

    #[test]
    fn restricted_fixed_basis_vectors_contract_like_projections() {
        let library = library();
        let spacetime = Minkowski {}.new_rep(4);
        let space = spacetime.slice(1, 3).unwrap();
        let (mu, x) = (slot(spacetime, 1), slot(space, 2));
        for component in 0..4 {
            let contracted = ETS.proj(&mu, &x) * indexed_basis(component, &mu);
            let expected: Vec<_> = (1..4)
                .map(|root| Atom::num(i32::from(root == component)))
                .collect();
            assert_eq!(components(&contracted, &library), expected, "{component}");
            let restricted = ETS.proj(&x, basis(component, spacetime));
            if component == 0 {
                assert_eq!(restricted, Atom::Zero);
            } else {
                assert_eq!(components(&restricted, &library), expected, "{component}");
            }
        }
    }

    #[test]
    fn contractions_reject_unknown_inline_metric_signs() {
        let library = library();
        let x = symbol!("slice_projection::x");
        let unresolved = Minkowski {}.new_rep(d()).slice(x, 1).unwrap();
        let (a, b) = (vector("a"), vector("b"));
        let tensor = tensor_symbol!("slice_projection::t");
        let (i, j) = (slot(unresolved, 1), slot(unresolved, 2));
        for rejected in [
            function!(a, &i) * function!(b, &i),
            function!(tensor, &i, &j) * function!(a, &i),
            function!(tensor, &i, &j) * function!(tensor, &j, &i),
            function!(tensor, &i, &i),
            // An unreadable metric is not a library tensor.
            ETS.metric(&i, &j) * function!(a, &i) * function!(b, &j),
        ] {
            let error = contraction_error(&rejected, &library);
            assert!(
                error.contains("need a concrete slice offset"),
                "{rejected}: {error}"
            );
        }
        // Euclidean signs are known everywhere.
        let euclidean = slot(Euclidean {}.new_rep(d()).slice(x, 1).unwrap(), 1);
        assert_eq!(
            evaluate(
                &(function!(a, &euclidean) * function!(b, &euclidean)),
                &library
            ),
            parse!("slice_projection::a(cind(0))*slice_projection::b(cind(0))")
        );
    }

    #[test]
    fn zero_length_contractions_fail_without_panicking() {
        let library = library();
        let spacetime = Minkowski {}.new_rep(4);
        let empty = spacetime.slice(4, 0).unwrap();
        let (a, b) = (vector("a"), vector("b"));
        let tensor = tensor_symbol!("slice_projection::t");
        let (e, f) = (slot(empty, 1), slot(empty, 2));
        for rejected in [
            function!(a, &e) * function!(b, &e),
            function!(tensor, &e, &f) * function!(tensor, &f, &e),
            function!(tensor, &e, &e),
        ] {
            let error = contraction_error(&rejected, &library);
            assert!(error.contains("no components"), "{rejected}: {error}");
        }
        // A free empty axis leaves an empty result.
        let mu = slot(spacetime, 3);
        for empty in [
            function!(tensor, &e, &mu) * function!(a, &mu),
            function!(tensor, &e, &mu, &f) * function!(a, &mu),
            function!(tensor, &e, &mu, &mu),
            function!(a, &e) * function!(b, &mu),
            function!(a, &mu) * function!(b, &e),
        ] {
            let mut network = network(&empty, &library);
            network
                .execute::<Sequential, SmallestDegree, _, _, _>(&library, &ErroringLibrary::new())
                .unwrap();
            let ExecutionResult::Val(result) = network.result_tensor(&library).unwrap() else {
                panic!("{empty} has an empty tensor value");
            };
            assert_eq!(result.size().unwrap(), 0, "{empty}");
        }
    }

    #[test]
    fn invalid_generic_library_lookups_are_errors() {
        type Storage = ParamTensor<ExplicitKey<AbstractIndex>>;
        let library = library();
        let mink = LibraryRep::from(Minkowski {});
        let euclidean = LibraryRep::from(Euclidean {});
        let lorentz = LibraryRep::from(Lorentz {});
        let x = Dimension::from(symbol!("slice_projection::x"));
        let regulated = mink.new_rep(d());
        let spacetime = mink.new_rep(4);
        let empty = spacetime.slice(4, 0).unwrap();
        let hidden = regulated.slice(x, 1).unwrap();
        let key = |name: Symbol, first, second| {
            ExplicitKey::<AbstractIndex>::from_iter([first, second], name, None).into_canonical()
        };
        let reason = |key: &ExplicitKey<AbstractIndex>| -> GenericTensorError {
            assert!(matches!(
                <Library as super::Library<ShadowedStructure<AbstractIndex>>>::get(&library, key),
                Err(LibraryError::InvalidKey)
            ));
            library
                .get(key)
                .map(|_| ())
                .expect_err("the dimensions are invalid")
                .downcast()
                .expect("a generic library error gives its reason")
        };
        let roots = mink.new_rep(5);
        assert!(matches!(
            reason(&key(ETS.proj, spacetime, roots)),
            GenericTensorError::DifferentRoots { .. }
        ));
        for (name, first, second) in [
            (ETS.metric, spacetime, roots),
            (ETS.metric, spacetime, spacetime.slice(1, 3).unwrap()),
            (ETS.metric, euclidean.new_rep(2), euclidean.new_rep(3)),
            (ETS.metric, lorentz.new_rep(2), lorentz.dual().new_rep(3)),
            (ETS.flat, spacetime, roots),
        ] {
            assert!(
                matches!(
                    reason(&key(name, first, second)),
                    GenericTensorError::UnequalSpaces { .. }
                ),
                "{first} {second}"
            );
        }
        for name in [ETS.metric, ETS.proj, ETS.flat] {
            assert!(matches!(
                reason(&key(name, empty, empty)),
                GenericTensorError::ZeroLength
            ));
            assert!(matches!(
                reason(&key(name, regulated, regulated)),
                GenericTensorError::Dimension(DimensionError::NotConcrete)
            ));
        }
        for name in [ETS.metric, ETS.proj] {
            assert!(matches!(
                reason(&key(name, hidden, hidden)),
                GenericTensorError::Dimension(DimensionError::UnresolvedSignature(_))
            ));
        }
        assert!(matches!(
            reason(&key(
                ETS.proj,
                euclidean.new_rep(d()).slice(x, 2).unwrap(),
                euclidean.new_rep(d()).slice(0, 4).unwrap()
            )),
            GenericTensorError::UnresolvedShift { .. }
        ));
        // The factories check what a lookup by signature already ensures.
        assert!(matches!(
            TensorLibrary::<Storage, AbstractIndex>::try_slice_projection(key(
                ETS.proj,
                spacetime,
                euclidean.new_rep(4)
            )),
            Err(GenericTensorError::IncompatibleRepresentations)
        ));
        let single = ExplicitKey::<AbstractIndex>::from_iter([spacetime], ETS.metric, None);
        assert!(matches!(
            TensorLibrary::<Storage, AbstractIndex>::try_identity(single.into_canonical()),
            Err(GenericTensorError::SlotCount(1))
        ));
        assert!(library.get(&key(ETS.metric, spacetime, spacetime)).is_ok());
    }

    #[test]
    fn dualizable_projections_contract_like_restricted_identities() {
        let library = library();
        let lorentz = Lorentz {}.new_rep(4);
        let (time, space) = (lorentz.slice(0, 1).unwrap(), lorentz.slice(1, 3).unwrap());
        let (a, b) = (vector("a"), vector("b"));

        // Π(S, D) Π(D, S) is the identity of S.
        let identity_product = space.proj(1, &lorentz, 2)
            * lorentz.proj(2, &space, 3)
            * function!(a, slot(space, 1))
            * function!(b, slot(space.dual(), 3));
        let identity =
            space.id(1, 3) * function!(a, slot(space, 1)) * function!(b, slot(space.dual(), 3));
        let expected = evaluate(&identity, &library);
        assert_ne!(expected, Atom::Zero);
        assert_eq!(evaluate(&identity_product, &library), expected);

        // Disjoint subspaces are orthogonal.
        let orthogonal = lorentz.proj(1, &time, 2)
            * space.proj(3, &lorentz, 1)
            * function!(a, slot(time.dual(), 2))
            * function!(b, slot(space, 3));
        assert_eq!(evaluate(&orthogonal, &library), Atom::Zero);
    }
}

#[cfg(test)]
#[allow(clippy::type_complexity)]
mod test {
    use crate::vector_symbol;
    use symbolica::{function, parse};

    use crate::{
        network::{
            ExecutionResult, Network, Sequential, SmallestDegree, TensorOrScalarOrKey,
            library::panicing::ErroringLibrary,
            parsing::{ParseSettings, ShadowedStructure, StrictTensorFilter},
            store::NetworkStore,
        },
        p, q,
        shadowing::Concretize,
        slot,
        structure::{
            ToSymbolic,
            abstract_index::{AIND_SYMBOLS, AbstractIndex},
            representation::{Euclidean, Minkowski, Representation},
        },
    };

    use super::*;

    const LOCAL_GAMMA: &str = "symbolic_lib_test_gamma";
    const LOCAL_P: &str = "symbolic_lib_test_p";

    #[test]
    fn registered_tagged_scalar_is_resolved_as_a_library_tensor() {
        let mut lib =
            TensorLibrary::<MixedTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
        let name = symbol!("symbolic_lib_test_scalar", tag = SPENSO_TAG.tensor);
        let key = ExplicitKey::from_iter(Vec::<Representation<LibraryRep>>::new(), name, None);
        lib.insert_explicit_dense(
            key,
            vec![ConcreteOrParam::Concrete(RealOrComplex::Real(7.0))],
        )
        .unwrap();

        let expression = FunctionBuilder::new(name).finish();
        let network =
            Network::<
                NetworkStore<
                    MixedTensor<f64, ShadowedStructure<AbstractIndex>>,
                    ConcreteOrParam<RealOrComplex<f64>>,
                >,
                _,
                Symbol,
            >::try_from_view(expression.as_view(), &lib, &ParseSettings::default())
            .unwrap();

        let ExecutionResult::Val(tensor) = network.result_tensor(&lib).unwrap() else {
            panic!("registered scalar library reference did not materialize a tensor");
        };
        match tensor.into_owned().scalar() {
            Some(ConcreteOrParam::Concrete(RealOrComplex::Real(value))) => {
                assert_eq!(value, 7.0)
            }
            Some(ConcreteOrParam::Concrete(RealOrComplex::Complex(value))) => {
                assert_eq!(value.re, 7.0);
                assert_eq!(value.im, 0.0);
            }
            other => panic!("registered scalar library reference returned {other:?}"),
        }
    }

    #[test]
    fn add_to_lib() {
        let mut lib =
            TensorLibrary::<MixedTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
        let key = ExplicitKey::from_iter(
            [
                Euclidean {}.new_rep(4).cast(),
                Euclidean {}.new_rep(4).cast(),
                LibraryRep::from(Minkowski {}).new_rep(4),
            ],
            symbol!(LOCAL_GAMMA),
            None,
        );

        println!("{}", key.canonical());
        println!("{:?}", key.layout());

        let one = ConcreteOrParam::Concrete(RealOrComplex::Real(1.));
        lib.insert_explicit_sparse(
            (key).clone(),
            [(vec![0, 0, 1], one)],
            ConcreteOrParam::Concrete(RealOrComplex::Real(0.)),
        )
        .unwrap();

        lib.get(key.canonical()).unwrap();
        let logical_indices = [0.into(), 1.into(), 2.into()];
        let storage_indices = key.layout().logical_to_canonical(&logical_indices);
        let indexed = key
            .canonical()
            .clone()
            .reindex_storage(&storage_indices)
            .unwrap()
            .apply();
        let expr = indexed.to_symbolic(None).unwrap();
        let mut net = Network::<
            NetworkStore<
                MixedTensor<f64, ShadowedStructure<AbstractIndex>>,
                ConcreteOrParam<RealOrComplex<f64>>,
            >,
            _,
            Symbol,
        >::try_from_view(expr.as_view(), &lib, &ParseSettings::default())
        .unwrap();

        println!(
            "{}",
            net.dot_display_impl(
                |a| a.to_string(),
                |_| None,
                |a| a.name().map(|a| a.to_string()).unwrap_or("".to_owned()),
                |_| "".to_string()
            )
        );

        let fnlib = ErroringLibrary::new();
        net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
            .unwrap();
        println!(
            "{}",
            net.dot_display_impl(
                |a| a.to_string(),
                |_| None,
                |a| a.name().map(|a| a.to_string()).unwrap_or("".to_owned()),
                |_| "".to_string()
            )
        );
    }
    #[test]
    fn libperm() {
        let mut lib =
            TensorLibrary::<ParamTensor<ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
        let key = ExplicitKey::from_iter(
            [
                Euclidean {}.new_rep(2).cast(),
                Euclidean {}.new_rep(2).cast(),
                LibraryRep::from(Minkowski {}).new_rep(2),
            ],
            symbol!(LOCAL_GAMMA),
            None,
        );

        println!("{}", key.canonical());
        println!("{:?}", key.layout());

        lib.insert_explicit_sparse(
            key.clone(),
            [
                (vec![0, 0, 0], parse!("a")),
                (vec![0, 0, 1], parse!("b")),
                (vec![0, 1, 0], parse!("c")),
                (vec![0, 1, 1], parse!("d")),
                (vec![1, 0, 0], parse!("e")),
                (vec![1, 0, 1], parse!("f")),
                (vec![1, 1, 0], parse!("g")),
                (vec![1, 1, 1], parse!("h")),
            ],
            Atom::Zero,
        )
        .unwrap();

        lib.get(key.canonical()).unwrap();
        let mut net = Network::<
            NetworkStore<ParamTensor<ShadowedStructure<AbstractIndex>>, Atom>,
            _,
            Symbol,
        >::try_from_view(
            parse!(
                "symbolic_lib_test_gamma(euc(2,1),euc(2,2),mink(2,0))-symbolic_lib_test_gamma(mink(2,0),euc(2,2),euc(2,1))"
            )
            .as_view(),
            &lib,
            &ParseSettings::default(),
        )
        .unwrap();

        let fnlib = ErroringLibrary::new();
        net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
            .unwrap();

        print!("One {}", net.result_tensor(&lib).unwrap());
        let mut net = Network::<
            NetworkStore<ParamTensor<ShadowedStructure<AbstractIndex>>, Atom>,
            _,
            Symbol,
        >::try_from_view(
            parse!("symbolic_lib_test_gamma(mink(2,0),euc(2,2),euc(2,1))").as_view(),
            &lib,
            &ParseSettings::default(),
        )
        .unwrap();

        let fnlib = ErroringLibrary::new();
        net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
            .unwrap();

        print!("Two{}", net.result_tensor(&lib).unwrap())
    }

    #[test]
    fn not_in_lib() {
        let lib =
            TensorLibrary::<MixedTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
        let key = ExplicitKey::from_iter(
            [
                Euclidean {}.new_rep(4).cast(),
                LibraryRep::from(Minkowski {}).new_rep(4),
                Euclidean {}.new_rep(4).cast(),
            ],
            symbol!(LOCAL_GAMMA),
            None,
        );

        let logical_indices = [0.into(), 1.into(), 2.into()];
        let storage_indices = key.layout().logical_to_canonical(&logical_indices);
        let indexed = key
            .into_canonical()
            .reindex_storage(&storage_indices)
            .unwrap()
            .apply();
        let expr = indexed.to_symbolic(None).unwrap();
        let settings = ParseSettings {
            strict_tensor_filter: StrictTensorFilter::ContainsReps,
            ..Default::default()
        };
        let mut net = Network::<
            NetworkStore<
                MixedTensor<f64, ShadowedStructure<AbstractIndex>>,
                ConcreteOrParam<RealOrComplex<f64>>,
            >,
            _,
            Symbol,
        >::try_from_view(expr.as_view(), &lib, &settings)
        .unwrap();

        println!(
            "{}",
            net.dot_display_impl(
                |a| a.to_string(),
                |_| None,
                |a| a.name().map(|a| a.to_string()).unwrap_or("".to_owned()),
                |_| "".to_string()
            )
        );

        let fnlib = ErroringLibrary::new();
        net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
            .unwrap();
        println!(
            "{}",
            net.dot_display_impl(
                |a| a.to_string(),
                |_| None,
                |a| a.name().map(|a| a.to_string()).unwrap_or("".to_owned()),
                |_| "".to_string()
            )
        );

        if let ExecutionResult::Val(TensorOrScalarOrKey::Tensor { tensor, .. }) =
            net.result().unwrap()
        {
            // println!("YaY:{a}");
            println!("{tensor}");
            assert_eq!(tensor, &indexed.to_shell().concretize().unwrap());
        } else {
            panic!("Not Key")
        }
    }

    #[test]
    fn flat() {
        let mut lib =
            TensorLibrary::<MixedTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
        lib.update_ids();
        fn p(m: impl Into<AbstractIndex>) -> Atom {
            let m_atom: AbstractIndex = m.into();
            let m_atom: Atom = m_atom.into();
            let mink = Minkowski {}.new_rep(4);
            function!(symbol!(LOCAL_P), mink.to_symbolic([m_atom]))
        }

        let mink = Minkowski {}.new_rep(4);

        let a = mink.flat(1, 2) * p(2);

        let mut net = Network::<
            NetworkStore<
                MixedTensor<f64, ShadowedStructure<AbstractIndex>>,
                ConcreteOrParam<RealOrComplex<f64>>,
            >,
            _,
            Symbol,
        >::try_from_view(a.as_view(), &lib, &ParseSettings::default())
        .map_err(|a| a.to_string())
        .unwrap();

        println!(
            "{}",
            net.dot_display_impl(
                |a| a.to_string(),
                |_| None,
                |a| a.name().map(|a| a.to_string()).unwrap_or("".to_owned()),
                |_| "".to_string()
            )
        );

        let fnlib = ErroringLibrary::new();
        net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
            .unwrap();

        if let Ok(ExecutionResult::Val(v)) = net.result_tensor(&lib) {
            println!("{}", v)
        }
    }

    #[test]
    fn dot() {
        let lib =
            TensorLibrary::<MixedTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::new();

        let mink = Minkowski {}.new_rep(4);
        let expr = p!(1, slot!(mink, 2)) * q!(2, slot!(mink, 2));
        let mut net = Network::<
            NetworkStore<
                MixedTensor<f64, ShadowedStructure<AbstractIndex>>,
                ConcreteOrParam<RealOrComplex<f64>>,
            >,
            _,
            Symbol,
        >::try_from_view(expr.as_view(), &lib, &ParseSettings::default())
        .map_err(|a| a.to_string())
        .unwrap();

        println!(
            "{}",
            net.dot_display_impl(
                |a| a.to_string(),
                |_| None,
                |a| a.name().map(|a| a.to_string()).unwrap_or("".to_owned()),
                |_| "".to_string()
            )
        );

        let fnlib = ErroringLibrary::new();
        net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
            .unwrap();
        println!(
            "{}",
            net.dot_display_impl(
                |a| a.to_string(),
                |_| None,
                |a| a.name().map(|a| a.to_string()).unwrap_or("".to_owned()),
                |_| "".to_string()
            )
        );

        if let Ok(ExecutionResult::Val(a)) = net.result_scalar() {
            if let ConcreteOrParam::Param(a) = a.as_ref() {
                let res = parse!(
                    "p(1,cind(0))*q(2,cind(0))-p(1,cind(1))*q(2,cind(1))-p(1,cind(2))*q(2,cind(2))-p(1,cind(3))*q(2,cind(3))"
                );
                assert_eq!(a, &res);
            } else {
                panic!("Not Key")
            }
        } else {
            panic!("Not Key")
        }
    }

    #[test]
    fn mixed_tensor_path_handles_sparse_zero_scalar_mwe() {
        initialize();
        let _delta = ETS.delta;
        let q = vector_symbol!(symbolic_lib_test_sparse_q);
        let _q3 = vector_symbol!(
            symbolic_lib_test_sparse_q3,
            norm = move |f, out| {
                if let AtomView::Fun(ff) = f
                    && ff.get_nargs() == 2
                {
                    let mut iter = ff.iter();
                    let eid = iter.next().unwrap();
                    if let AtomView::Fun(cind) = iter.next().unwrap()
                        && cind.get_symbol() == AIND_SYMBOLS.cind
                        && let Some(i) = cind.iter().next()
                        && let Ok(i) = i64::try_from(i)
                    {
                        if i == 0 {
                            **out = Atom::Zero;
                        } else {
                            **out = FunctionBuilder::new(q)
                                .add_arg(eid)
                                .add_arg(cind.as_view())
                                .finish()
                        }
                    }
                }
            }
        );
        let mut lib =
            TensorLibrary::<MixedTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
        lib.update_ids();

        let expr = parse!(
            "t*symbolic_lib_test_sparse_q(0,spenso::mink(4,e))^2
            -(spenso::dot(
                δ(spenso::cind(0),spenso::mink(4)),
                symbolic_lib_test_sparse_q3(4,spenso::mink(4))
            )*s+1)"
        );
        let settings = ParseSettings {
            strict_tensor_filter: StrictTensorFilter::ContainsReps,
            ..Default::default()
        };
        let mut net = Network::<
            NetworkStore<
                MixedTensor<f64, ShadowedStructure<AbstractIndex>>,
                ConcreteOrParam<RealOrComplex<f64>>,
            >,
            _,
            Symbol,
        >::try_from_view(expr.as_view(), &lib, &settings)
        .map_err(|a| a.to_string())
        .unwrap();

        net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &ErroringLibrary::new())
            .unwrap();
        let result = net.result_scalar().unwrap().to_string();

        assert_eq!(
            result,
            "-1+t*(symbolic_lib_test_sparse_q(0,cind(0))^2-symbolic_lib_test_sparse_q(0,cind(1))^2-symbolic_lib_test_sparse_q(0,cind(2))^2-symbolic_lib_test_sparse_q(0,cind(3))^2)"
        );
    }

    #[test]
    fn big_expr() {
        initialize();
        let mut lib =
            TensorLibrary::<MixedTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
        lib.update_ids();

        let expr = parse!(
            " -G^2*(-g(mink(4,5),mink(4,6))*symbolic_lib_test_q(2,mink(4,7))+g(mink(4,5),mink(4,6))*symbolic_lib_test_q(3,mink(4,7))+g(mink(4,5),mink(4,7))*symbolic_lib_test_q(2,mink(4,6))+g(mink(4,5),mink(4,7))*symbolic_lib_test_q(4,mink(4,6))-g(mink(4,6),mink(4,7))*symbolic_lib_test_q(3,mink(4,5))-g(mink(4,6),mink(4,7))*symbolic_lib_test_q(4,mink(4,5)))*g(mink(4,2),mink(4,5))*g(mink(4,3),mink(4,6))*g(euc(4,0),euc(4,5))*g(euc(4,1),euc(4,4))*g(mink(4,4),mink(4,7))*symbolic_lib_test_vbar(1,euc(4,1))*symbolic_lib_test_u(0,euc(4,0))*symbolic_lib_test_epsbar(2,mink(4,2))*symbolic_lib_test_epsbar(3,mink(4,3))*symbolic_lib_test_gamma(euc(4,5),euc(4,4),mink(4,4))"
        );
        let settings = ParseSettings {
            strict_tensor_filter: StrictTensorFilter::ContainsReps,
            ..Default::default()
        };
        let mut net = Network::<
            NetworkStore<
                MixedTensor<f64, ShadowedStructure<AbstractIndex>>,
                ConcreteOrParam<RealOrComplex<f64>>,
            >,
            _,
            Symbol,
        >::try_from_view(expr.as_view(), &lib, &settings)
        .map_err(|a| a.to_string())
        .unwrap();

        println!(
            "{}",
            net.dot_display_impl(
                |a| a.to_string(),
                |_| None,
                |a| a.name().map(|a| a.to_string()).unwrap_or("".to_owned()),
                |_| "".to_string()
            )
        );

        let fnlib = ErroringLibrary::new();
        net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
            .unwrap();

        if let Ok(ExecutionResult::Val(v)) = net.result_scalar() {
            println!("Hi{}", v)
        }
        println!(
            "{}",
            net.dot_display_impl(
                |a| a.to_string(),
                |_| None,
                |a| a.name().map(|a| a.to_string()).unwrap_or("".to_owned()),
                |_| "".to_string()
            )
        );
    }

    #[test]
    fn small_expr() {
        initialize();
        let mut lib =
            TensorLibrary::<MixedTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
        lib.update_ids();

        let expr = parse!(
            "(-g(mink(4,5),mink(4,6))*Q(2,mink(4,7))+g(mink(4,5),mink(4,6))*Q(3,mink(4,7)))*g(mink(4,2),mink(4,5))*g(mink(4,3),mink(4,6))*g(mink(4,4),mink(4,7))*ϵbar(2,mink(4,2))*ϵbar(3,mink(4,3))"
        );
        let mut net = Network::<
            NetworkStore<
                MixedTensor<f64, ShadowedStructure<AbstractIndex>>,
                ConcreteOrParam<RealOrComplex<f64>>,
            >,
            _,
            Symbol,
        >::try_from_view(expr.as_view(), &lib, &ParseSettings::default())
        .map_err(|a| a.to_string())
        .unwrap();

        println!(
            "{}",
            net.dot_display_impl(
                |a| a.to_string(),
                |_| None,
                |a| a.name().map(|a| a.to_string()).unwrap_or("".to_owned()),
                |_| "".to_string()
            )
        );

        let fnlib = ErroringLibrary::new();
        net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
            .unwrap();

        if let Ok(ExecutionResult::Val(v)) = net.result_tensor(&lib) {
            println!("{}", v)
        }
        println!(
            "{}",
            net.dot_display_impl(
                |a| a.to_string(),
                |_| None,
                |a| a.name().map(|a| a.to_string()).unwrap_or("".to_owned()),
                |_| "".to_string()
            )
        );
    }

    #[test]
    fn one_times_x() {
        let mut a: Network<
            NetworkStore<MixedTensor<f64, ShadowedStructure<AbstractIndex>>, Atom>,
            DummyKey,
            DummyKey,
        > = Network::one() * Network::from_scalar(Atom::var(symbol!("x")));

        // a.merge_ops();
        a.execute::<Sequential, SmallestDegree, _, _, _>(
            &DummyLibrary::default(),
            &ErroringLibrary::new(),
        )
        .unwrap();

        let res = a.result_scalar();
        if let Ok(ExecutionResult::Val(v)) = res {
            println!("Hi{}", v)
        } else {
            // panic!("AAAAA{}", a.dot())
        }
    }

    #[test]
    fn transposition() {
        initialize();
        let mut lib =
            TensorLibrary::<MixedTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
        lib.update_ids();

        let key = ExplicitKey::from_iter(
            [Euclidean {}.new_rep(4), Euclidean {}.new_rep(4)],
            symbol!("A"),
            None,
        )
        .into_canonical();

        let mut a: DataTensor<_, _> = DenseTensor::fill(key.clone(), Atom::num(1)).into();
        a.set(&[3, 0], parse!("a")).unwrap();
        let a = Canonicalized::identity(MixedTensor::<f64, ExplicitKey<AbstractIndex>>::param(a));

        lib.insert_explicit(a);
        #[allow(non_snake_case)]
        fn A(i: impl Into<AbstractIndex>, j: impl Into<AbstractIndex>) -> Atom {
            let euc = Euclidean {}.new_rep(4);
            function!(symbol!("A"), euc.slot(i).to_atom(), euc.slot(j).to_atom())
        }

        let expr = A(0, 1) - A(1, 0);

        let mut net = Network::<
            NetworkStore<
                MixedTensor<f64, ShadowedStructure<AbstractIndex>>,
                ConcreteOrParam<RealOrComplex<f64>>,
            >,
            _,
            Symbol,
        >::try_from_view(expr.as_view(), &lib, &ParseSettings::default())
        .map_err(|a| a.to_string())
        .unwrap();

        let fnlib = ErroringLibrary::new();
        net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
            .unwrap();

        if let Ok(ExecutionResult::Val(v)) = net.result_tensor(&lib) {
            println!("{}", v)
        }
    }
    #[test]
    fn trace_metric_kron() {
        initialize();
        let mut lib =
            TensorLibrary::<MixedTensor<f64, ExplicitKey<AbstractIndex>>, AbstractIndex>::new();
        lib.update_ids();

        let mink = Minkowski {}.new_rep(4);

        let expr = mink.id(1, 0) * mink.id(0, 1);

        let mut net = Network::<
            NetworkStore<
                MixedTensor<f64, ShadowedStructure<AbstractIndex>>,
                ConcreteOrParam<RealOrComplex<f64>>,
            >,
            _,
            Symbol,
        >::try_from_view(expr.as_view(), &lib, &ParseSettings::default())
        .map_err(|a| a.to_string())
        .unwrap();

        let fnlib = ErroringLibrary::new();
        net.execute::<Sequential, SmallestDegree, _, _, _>(&lib, &fnlib)
            .unwrap();

        if let Ok(ExecutionResult::Val(v)) = net.result_tensor(&lib) {
            println!("{}", v)
        }
    }
}
