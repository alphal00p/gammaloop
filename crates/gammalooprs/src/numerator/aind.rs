use std::fmt::{Display, Formatter, Result as FmtResult};
use std::sync::atomic::{AtomicUsize, Ordering};

use idenso::tensor::inference::InterfaceInference;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{EdgeIndex, Hedge};
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::{AbstractIndex, ScopedIndex};
use spenso::structure::representation::{LibraryRep, LibrarySlot};
use spenso::structure::slot::{
    AbsInd, DummyAind, IsAbstractSlot, ParseableAind, SlotError, SlotMatcher,
};
use spenso::utils::{to_subscript, to_superscript};
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomOrView, AtomView, FunctionBuilder, Symbol};
use symbolica::coefficient::CoefficientView;
use symbolica::{function, symbol};
use thiserror::Error;

use crate::utils::GS;

static DUMMYCOUNTER: AtomicUsize = AtomicUsize::new(0);

/// A type that represents the name of an index in a tensor.
#[derive(
    Debug,
    Copy,
    Clone,
    Ord,
    PartialOrd,
    Eq,
    PartialEq,
    Hash,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
    // bincode_trait_derive::BorrowDecodeFromDecode,
)]
#[trait_decode(trait = symbolica::state::HasStateMap)]
pub enum Aind {
    Normal(usize),
    Hedge(u16, u16),
    Edge(u16, u16),
    Vertex(u16, u16),
    Symbol(Symbol),
    Dummy(usize),
    /// A private index owned by the producer that its scope names.
    ///
    /// Independently written graph pieces reuse dummy names. A producer whose
    /// output is multiplied with other pieces wraps its closed contractions in
    /// its own scope, so that no product contracts unrelated slots.
    Scoped(ScopedIndex),
}

impl Aind {
    /// Transport represented GammaLoop half-edge slots into the native UFO frame,
    /// respecting [`InterfaceInference::explicit_index_argument`] so scalar
    /// function arguments and tensor metadata stay opaque, while inspecting
    /// slots without advancing the dummy allocator.
    ///
    /// ```
    /// use gammalooprs::initialisation::initialise;
    /// use gammalooprs::numerator::aind::Aind;
    /// use symbolica::parse;
    ///
    /// initialise()?;
    /// let input = parse!(
    ///     "gammalooprs::weight(spenso::mink(gammalooprs::dim - 1, gammalooprs::hedge(0))) * \
    ///      gammalooprs::Q(0, spenso::mink(gammalooprs::dim - 1, gammalooprs::hedge(0)))"
    /// );
    /// let expected = parse!(
    ///     "gammalooprs::weight(spenso::mink(gammalooprs::dim - 1, gammalooprs::hedge(0))) * \
    ///      gammalooprs::Q(0, spenso::mink(gammalooprs::dim - 1, gammalooprs::hedge(0, 1)))"
    /// );
    /// assert_eq!(Aind::native_hedge_slots(&input)?, expected);
    /// # Ok::<(), color_eyre::eyre::Report>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns an error if a represented compact half-edge local index overflows
    /// `u16` when shifted to the one-based UFO frame.
    pub fn native_hedge_slots(expression: &Atom) -> eyre::Result<Atom> {
        let _ = GS.hedgeaind;
        let mut slots = SlotMatcher::default();
        Ok(transport_hedge_slots(expression.as_view(), &mut slots)?
            .unwrap_or_else(|| expression.clone()))
    }

    /// Transport an explicitly compact DOT's represented local slots into the
    /// model frame. Canonical and finalized runtime artifacts bypass this chart.
    /// See [`Self::validate_model_projector_slots`] for both input boundaries.
    ///
    /// # Errors
    /// Returns the offending compact slot if its one-based model index overflows.
    pub fn compact_to_model_hedge_slots(expression: &Atom) -> Result<Atom, AindError> {
        let _ = GS.hedgeaind;
        let mut slots = SlotMatcher::default();
        Ok(
            map_explicit_slots(expression.as_view(), &mut slots, &mut |part, slot| {
                let PeekAind(Self::Hedge(hedge, local)) = slot.aind else {
                    return Ok(None);
                };
                let local = local
                    .checked_add(1)
                    .ok_or_else(|| AindError::CompactSlotOverflow(part.to_owned()))?;
                Ok(Some(
                    slot.rep()
                        .slot::<Self, _>(Self::Hedge(hedge, local))
                        .to_atom(),
                ))
            })?
            .unwrap_or_else(|| expression.clone()),
        )
    }

    /// Validate the one-based local slots of a user-supplied model projector.
    ///
    /// This boundary does not change the native index codec: local zero remains
    /// valid internally, with `hedge(h)` its canonical spelling. Model projectors
    /// instead use `hedge(h, 1)` for the first slot, as the UFO rules do. A
    /// command-line projector written only with `hedge(h)` slots is first renamed
    /// by [`CompactSlotSpelling::normalize`].
    ///
    /// ```
    /// use eyre::Result;
    /// use gammalooprs::initialisation;
    /// use gammalooprs::numerator::aind::Aind;
    /// use symbolica::parse;
    /// # fn main() -> Result<()> {
    /// initialisation::initialise()?;
    /// let compact = parse!("spenso::mink(4,gammalooprs::hedge(7))");
    /// assert!(Aind::validate_model_projector_slots(compact.as_view()).is_err());
    /// let model = Aind::compact_to_model_hedge_slots(&compact)?;
    /// assert_eq!(model, parse!("spenso::mink(4,gammalooprs::hedge(7,1))"));
    /// Aind::validate_model_projector_slots(model.as_view())?;
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    /// Returns the offending represented half-edge slot when its local index is zero.
    pub fn validate_model_projector_slots(expression: AtomView<'_>) -> Result<(), AindError> {
        let _ = GS.hedgeaind;
        let mut slots = SlotMatcher::default();
        let mut zero_slot = None;
        visit_explicit_slots(expression, &mut slots, &mut |part, slot| {
            if let PeekAind(Self::Hedge(_, 0)) = slot.aind {
                zero_slot = Some(part.to_owned());
                return false;
            }
            true
        });
        match zero_slot {
            Some(slot) => Err(AindError::ZeroProjectorSlot(slot)),
            None => Ok(()),
        }
    }

    /// Parse an index as [`TryFrom`] does, without reserving a parsed dummy in
    /// the process-wide allocator, so inspection never changes later allocations.
    pub(crate) fn peek(view: AtomView<'_>) -> Result<Self, AindError> {
        match view {
            AtomView::Var(v) => Ok(Aind::Symbol(v.get_symbol())),
            AtomView::Num(n) => match n.get_coeff_view() {
                CoefficientView::Natural(n, 1, _, _) => Ok(Aind::Normal(
                    usize::try_from(n).map_err(|e| AindError::NotIndex(e.to_string()))?,
                )),
                _ => Err(AindError::NotNatural),
            },
            AtomView::Fun(f) => {
                let symbol = f.get_symbol();
                if symbol == AbstractIndex::scope_symbol() {
                    match AbstractIndex::try_from(view)
                        .map_err(|error| AindError::NotIndex(error.to_string()))?
                    {
                        AbstractIndex::Scoped(scoped) => Ok(Aind::Scoped(scoped)),
                        index => Err(AindError::NotIndex(format!(
                            "{index} is not a scoped index"
                        ))),
                    }
                } else if symbol == GS.dummyaind || symbol == symbol!("dummy") {
                    peek_dummy_aind(f)
                } else if symbol == GS.edgeaind || symbol == symbol!("edge") {
                    let (i, j) = parse_u16_aind_pair(f, "edge")?;
                    Ok(Aind::Edge(i, j))
                } else if symbol == GS.hedgeaind || symbol == symbol!("hedge") {
                    let (i, j) = parse_u16_aind_pair(f, "hedge")?;
                    Ok(Aind::Hedge(i, j))
                } else if symbol == GS.vertexaind {
                    let (i, j) = parse_u16_aind_pair(f, "vertex")?;
                    Ok(Aind::Vertex(i, j))
                } else {
                    Err(AindError::NotIndex(format!(
                        "Invalid index {}",
                        f.as_view()
                    )))
                }
            }

            _ => Err(AindError::NotIndex(view.to_string())),
        }
    }

    /// One past the largest dummy number written in `atom`, or zero if none
    /// occurs, counting dummies inside scoped indices as well.
    ///
    /// Every number from the result upwards is free in `atom`, so callers may
    /// offset it by any natural number. Inspection does not advance the
    /// process-wide dummy allocator.
    pub(crate) fn next_free_dummy(atom: &Atom) -> usize {
        let mut next = 0;
        atom.visitor(&mut |view| {
            if let AtomView::Fun(function) = view
                && function.get_symbol() == GS.dummyaind
                && let Ok(Aind::Dummy(number)) = peek_dummy_aind(function)
            {
                next = next.max(number.saturating_add(1));
            }
            true
        });
        next
    }
}

/// The half-edge slot spellings of one compact input, such as a compact DOT graph
/// or a command-line projector.
///
/// Current input writes `hedge(h, k)` for model slot `k` of half-edge `h`, counted
/// from one. Compact files of GammaLoop's earlier convention count every local slot
/// from zero, so their `hedge(h)` is model slot one and their `hedge(h, 1)` model
/// slot two. An input that writes only one-argument slots is therefore renamed slot
/// by slot to `hedge(h, 1)`. An input that writes only two-argument slots keeps
/// them. An input that mixes the two spellings is refused: renaming its `hedge(h)`
/// would merge distinct slots of the earlier convention.
///
/// Only represented slots, such as `spenso::mink(4, hedge(h))`, count; other
/// owners, momenta and literal indices keep their meaning.
///
/// ```
/// use eyre::Result;
/// use gammalooprs::initialisation;
/// use gammalooprs::numerator::aind::{AindError, CompactSlotSpelling};
/// use symbolica::parse;
/// # fn main() -> Result<()> {
/// initialisation::initialise()?;
/// let compact = parse!("gammalooprs::ϵ(0,spenso::mink(4,gammalooprs::hedge(7)))");
/// let model = parse!("gammalooprs::ϵ(0,spenso::mink(4,gammalooprs::hedge(7,1)))");
/// assert_eq!(CompactSlotSpelling::normalize(compact.clone())?, model);
/// assert_eq!(CompactSlotSpelling::normalize(model.clone())?, model);
/// let mixed = compact * parse!("gammalooprs::ϵ(1,spenso::mink(4,gammalooprs::hedge(8,1)))");
/// assert!(matches!(
///     CompactSlotSpelling::normalize(mixed),
///     Err(AindError::MixedCompactSlots { .. })
/// ));
/// # Ok(())
/// # }
/// ```
#[derive(Debug, Clone, Default, PartialEq, Eq, Hash)]
pub struct CompactSlotSpelling {
    one_argument: Option<Atom>,
    two_argument: Option<Atom>,
}

impl CompactSlotSpelling {
    /// Record the spelling of every represented half-edge slot of `expression`.
    /// See [`CompactSlotSpelling`] for an example.
    pub fn record(&mut self, expression: AtomView<'_>) {
        let _ = GS.hedgeaind;
        let mut slots = SlotMatcher::default();
        visit_explicit_slots(expression, &mut slots, &mut |part, slot| {
            if let PeekAind(Aind::Hedge(..)) = slot.aind {
                let first = match hedge_index_arguments(part) {
                    Some(1) => &mut self.one_argument,
                    Some(_) => &mut self.two_argument,
                    None => return true,
                };
                first.get_or_insert_with(|| part.to_owned());
            }
            true
        });
    }

    /// Whether the recorded input writes its slots in the one-argument spelling,
    /// which [`Self::rename`] converts. See [`CompactSlotSpelling`] for an example.
    ///
    /// # Errors
    /// Returns [`AindError::MixedCompactSlots`], with one slot of each spelling,
    /// when the input mixes them.
    pub fn is_one_argument(&self) -> Result<bool, AindError> {
        match (&self.one_argument, &self.two_argument) {
            (Some(one_argument), Some(two_argument)) => Err(AindError::MixedCompactSlots {
                one_argument: one_argument.clone(),
                two_argument: two_argument.clone(),
            }),
            (one_argument, _) => Ok(one_argument.is_some()),
        }
    }

    /// Rename every represented one-argument slot `hedge(h)` of `expression` to
    /// `hedge(h, 1)`. See [`CompactSlotSpelling`] for an example.
    pub fn rename(expression: &Atom) -> Atom {
        let _ = GS.hedgeaind;
        let mut slots = SlotMatcher::default();
        map_explicit_slots::<std::convert::Infallible>(
            expression.as_view(),
            &mut slots,
            &mut |part, slot| {
                if let PeekAind(Aind::Hedge(hedge, 0)) = slot.aind
                    && hedge_index_arguments(part) == Some(1)
                {
                    return Ok(Some(
                        slot.rep().slot::<Aind, _>(Aind::Hedge(hedge, 1)).to_atom(),
                    ));
                }
                Ok(None)
            },
        )
        .unwrap_or_else(|never| match never {})
        .unwrap_or_else(|| expression.clone())
    }

    /// Normalize the slots of one self-contained compact expression, such as a
    /// command-line projector. See [`CompactSlotSpelling`] for an example.
    ///
    /// # Errors
    /// Returns [`AindError::MixedCompactSlots`] when `expression` mixes the spellings.
    pub fn normalize(expression: Atom) -> Result<Atom, AindError> {
        let mut spelling = Self::default();
        spelling.record(expression.as_view());
        Ok(if spelling.is_one_argument()? {
            Self::rename(&expression)
        } else {
            expression
        })
    }
}

/// The number of arguments of the half-edge index function inside a represented slot.
fn hedge_index_arguments(slot: AtomView<'_>) -> Option<usize> {
    let mut arguments = None;
    slot.visitor(&mut |part| {
        if arguments.is_none()
            && let AtomView::Fun(index) = part
            && (index.get_symbol() == GS.hedgeaind || index.get_symbol() == symbol!("hedge"))
        {
            arguments = Some(index.get_nargs());
        }
        arguments.is_none()
    });
    arguments
}

pub trait NewAind {
    fn aind(self, local: u16) -> Aind;
}

impl NewAind for EdgeIndex {
    fn aind(self, local: u16) -> Aind {
        Aind::Edge(usize::from(self) as u16, local)
    }
}

impl NewAind for NodeIndex {
    fn aind(self, local: u16) -> Aind {
        Aind::Vertex(usize::from(self) as u16, local)
    }
}
impl NewAind for Hedge {
    fn aind(self, local: u16) -> Aind {
        Aind::Hedge(self.0 as u16, local)
    }
}

impl AbsInd for Aind {}

/// Allocate the next dummy from `counter`, which must stay within the `i64`
/// range that a written `dummy(n)` index can hold.
///
/// # Panics
///
/// Panics once every representable dummy number has been allocated or parsed,
/// instead of reusing one.
fn allocate_dummy_from(counter: &AtomicUsize) -> Aind {
    let index = counter
        .fetch_update(Ordering::Relaxed, Ordering::Relaxed, |current| {
            i64::try_from(current).ok()?;
            current.checked_add(1)
        })
        .expect("dummy index counter exhausted representable range");
    crate::debug_tags!(#generation, #inspect;
        aind_dummy = true,
        stage = "aind_new_dummy",
        dummy_index = index,
        "Aind dummy allocated"
    );
    Aind::Dummy(index)
}

/// Reserve the parsed dummy `index` and every number below it.
fn record_parsed_dummy(counter: &AtomicUsize, index: usize) {
    counter.fetch_max(index.saturating_add(1), Ordering::Relaxed);
}

impl DummyAind for Aind {
    fn new_dummy() -> Self {
        allocate_dummy_from(&DUMMYCOUNTER)
    }

    /// Scoped indices are the private contractions of their producer.
    fn is_dummy(&self) -> bool {
        matches!(self, Aind::Dummy(_) | Aind::Scoped(_))
    }

    fn new_dummy_at(i: usize) -> Self {
        Aind::Dummy(i)
    }
}

impl ParseableAind for Aind {
    type Error = AindError;

    fn from_view(view: AtomView<'_>) -> Result<Self, Self::Error> {
        view.try_into()
    }

    fn to_atom(&self) -> Atom {
        (*self).into()
    }
}

impl Display for Aind {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            Aind::Symbol(v) => {
                if f.sign_minus() {
                    write!(f, "_{}", v)
                } else if f.sign_plus() {
                    write!(f, "^{}", v)
                } else {
                    write!(f, "{}", v)
                }
            }
            Aind::Normal(v) => {
                if f.sign_minus() {
                    write!(f, "{}", to_subscript(*v as isize))
                } else if f.sign_plus() {
                    write!(f, "{}", to_superscript(*v as isize))
                } else {
                    write!(f, "{}", v)
                }
            }
            Aind::Hedge(i, j) => {
                if f.sign_minus() {
                    write!(
                        f,
                        "h{}.{}",
                        to_subscript(*i as isize),
                        to_subscript(*j as isize)
                    )
                } else if f.sign_plus() {
                    write!(
                        f,
                        "h{}'{}",
                        to_superscript(*i as isize),
                        to_superscript(*j as isize)
                    )
                } else {
                    write!(f, "h{}-{}", i, j)
                }
            }
            Aind::Edge(i, j) => {
                if f.sign_minus() {
                    write!(
                        f,
                        "e{}.{}",
                        to_subscript(*i as isize),
                        to_subscript(*j as isize)
                    )
                } else if f.sign_plus() {
                    write!(
                        f,
                        "e{}'{}",
                        to_superscript(*i as isize),
                        to_superscript(*j as isize)
                    )
                } else {
                    write!(f, "e{}-{}", i, j)
                }
            }
            Aind::Vertex(i, j) => {
                if f.sign_minus() {
                    write!(
                        f,
                        "v{}.{}",
                        to_subscript(*i as isize),
                        to_subscript(*j as isize)
                    )
                } else if f.sign_plus() {
                    write!(
                        f,
                        "v{}'{}",
                        to_superscript(*i as isize),
                        to_superscript(*j as isize)
                    )
                } else {
                    write!(f, "v{}-{}", i, j)
                }
            }

            Aind::Dummy(v) => {
                if f.sign_minus() {
                    write!(f, "d{}", to_subscript(*v as isize))
                } else if f.sign_plus() {
                    write!(f, "d{}", to_superscript(*v as isize))
                } else {
                    write!(f, "d{}", v)
                }
            }
            Aind::Scoped(scoped) => Display::fmt(&AbstractIndex::Scoped(*scoped), f),
        }
    }
}

impl From<usize> for Aind {
    fn from(value: usize) -> Self {
        Aind::Normal(value)
    }
}

impl From<Aind> for Atom {
    fn from(value: Aind) -> Self {
        match value {
            Aind::Symbol(s) => Atom::var(s),
            Aind::Dummy(i) => function!(GS.dummyaind, i as i64),
            Aind::Normal(i) => Atom::num(i as i64),
            Aind::Scoped(scoped) => Atom::from(AbstractIndex::Scoped(scoped)),
            Aind::Edge(i, j) => {
                if j != 0 {
                    function!(GS.edgeaind, i as i64, j as i64)
                } else {
                    function!(GS.edgeaind, i as i64)
                }
            }
            Aind::Hedge(i, j) => {
                if j != 0 {
                    function!(GS.hedgeaind, i as i64, j as i64)
                } else {
                    function!(GS.hedgeaind, i as i64)
                }
            }
            Aind::Vertex(i, j) => {
                if j != 0 {
                    function!(GS.vertexaind, i as i64, j as i64)
                } else {
                    function!(GS.vertexaind, i as i64)
                }
            }
        }
    }
}
impl<'a> From<Aind> for AtomOrView<'a> {
    fn from(value: Aind) -> Self {
        AtomOrView::Atom(Atom::from(value))
    }
}

#[derive(Error, Debug, PartialEq, Eq)]
pub enum AindError {
    /// Compact-to-model overflow; see [`Aind::validate_model_projector_slots`].
    #[error("compact half-edge slot {0} exceeds the one-based model index range")]
    CompactSlotOverflow(Atom),
    /// A zero local model-projector slot; see [`Aind::validate_model_projector_slots`].
    #[error(
        "{0} uses half-edge index 0; model projector indices are hedge(h, k) with k counted from one"
    )]
    ZeroProjectorSlot(Atom),
    /// A compact input mixing half-edge slot spellings; see [`CompactSlotSpelling`].
    #[error(
        "{one_argument} and {two_argument} mix the one- and two-argument half-edge slot \
         spellings. Compact files of the earlier convention shift every slot by one, so \
         hedge(h) is model slot one and hedge(h, 1) model slot two there; write every slot \
         as hedge(h, k), with k counted from one"
    )]
    MixedCompactSlots {
        one_argument: Atom,
        two_argument: Atom,
    },
    #[error("Argument is not a natural number")]
    NotNatural,
    #[error("Argument  {0} is not a valid index")]
    NotIndex(String),
    #[error("parsing error")]
    ParsingError(String),
}

impl From<AindError> for SlotError {
    fn from(value: AindError) -> Self {
        SlotError::Any(value.into())
    }
}

fn parse_natural_i64(arg: AtomView<'_>) -> Result<i64, AindError> {
    let index =
        i64::try_from(arg).map_err(|_| AindError::NotIndex(format!("Invalid index {arg}")))?;
    if index >= 0 {
        Ok(index)
    } else {
        Err(AindError::NotIndex(format!("Negative index {index}")))
    }
}

/// Parse a `dummy(n)` index without reserving it in [`DUMMYCOUNTER`].
fn peek_dummy_aind(f: FunView<'_>) -> Result<Aind, AindError> {
    if f.get_nargs() != 1 {
        return Err(AindError::ParsingError(format!(
            "Incorrect number of arguments to dummy:{}",
            f.as_view()
        )));
    }

    let i = parse_natural_i64(f.iter().next().unwrap())?;
    let i = usize::try_from(i).map_err(|e| AindError::NotIndex(e.to_string()))?;
    Ok(Aind::Dummy(i))
}

fn parse_u16_aind_pair(f: FunView<'_>, name: &str) -> Result<(u16, u16), AindError> {
    if !(1..=2).contains(&f.get_nargs()) {
        return Err(AindError::ParsingError(format!(
            "Incorrect number of arguments to {name}:{}",
            f.as_view()
        )));
    }

    let mut iter = f.iter();
    let i = parse_natural_i64(iter.next().unwrap())?;
    let j = iter.next().map(parse_natural_i64).unwrap_or(Ok(0))?;

    let i = u16::try_from(i).map_err(|e| AindError::NotIndex(e.to_string()))?;
    let j = u16::try_from(j).map_err(|e| AindError::NotIndex(e.to_string()))?;

    Ok((i, j))
}

/// Non-reserving index view for syntax inspection before tensor admission.
#[derive(Copy, Clone, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
struct PeekAind(Aind);

impl Display for PeekAind {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        Display::fmt(&self.0, f)
    }
}

impl AbsInd for PeekAind {}

impl ParseableAind for PeekAind {
    type Error = AindError;

    fn from_view(view: AtomView<'_>) -> Result<Self, Self::Error> {
        Aind::peek(view).map(Self)
    }

    fn to_atom(&self) -> Atom {
        self.0.to_atom()
    }
}

fn visit_explicit_slots(
    expression: AtomView<'_>,
    slots: &mut SlotMatcher,
    visit: &mut impl FnMut(AtomView<'_>, LibrarySlot<PeekAind>) -> bool,
) -> bool {
    if expression
        .get_symbol()
        .is_some_and(|head| SPENSO_TAG.is_scalar_metadata(head))
    {
        return true;
    }
    if let Ok(slot) = slots.parse::<LibraryRep, PeekAind>(expression) {
        return visit(expression, slot);
    }
    if slots.parse_representation::<LibraryRep>(expression).is_ok() {
        return true;
    }
    match expression {
        AtomView::Add(sum) => {
            for term in sum.iter() {
                if !visit_explicit_slots(term, slots, visit) {
                    return false;
                }
            }
            true
        }
        AtomView::Mul(product) => {
            for factor in product.iter() {
                if !visit_explicit_slots(factor, slots, visit) {
                    return false;
                }
            }
            true
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            visit_explicit_slots(base, slots, visit) && visit_explicit_slots(exponent, slots, visit)
        }
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            for argument in function.iter() {
                if InterfaceInference::explicit_index_argument(symbol, argument, slots)
                    && !visit_explicit_slots(argument, slots, visit)
                {
                    return false;
                }
            }
            true
        }
        _ => true,
    }
}

fn map_explicit_slots<E>(
    expression: AtomView<'_>,
    slots: &mut SlotMatcher,
    map: &mut impl FnMut(AtomView<'_>, LibrarySlot<PeekAind>) -> Result<Option<Atom>, E>,
) -> Result<Option<Atom>, E> {
    if expression
        .get_symbol()
        .is_some_and(|head| SPENSO_TAG.is_scalar_metadata(head))
    {
        return Ok(None);
    }
    if let Ok(slot) = slots.parse::<LibraryRep, PeekAind>(expression) {
        return map(expression, slot);
    }
    if slots.parse_representation::<LibraryRep>(expression).is_ok() {
        return Ok(None);
    }
    let mut children = |children: Vec<AtomView<'_>>,
                        indexed: &dyn Fn(AtomView<'_>, &mut SlotMatcher) -> bool|
     -> Result<Option<Vec<Atom>>, E> {
        let mut changed = false;
        let mut replaced = Vec::with_capacity(children.len());
        for &child in &children {
            if indexed(child, slots)
                && let Some(mapped) = map_explicit_slots(child, slots, map)?
            {
                changed = true;
                replaced.push(mapped);
            } else {
                replaced.push(child.to_owned());
            }
        }
        Ok(changed.then_some(replaced))
    };
    let all = |_: AtomView<'_>, _: &mut SlotMatcher| true;
    match expression {
        AtomView::Add(sum) => Ok(children(sum.iter().collect(), &all)?.map(Atom::add_many)),
        AtomView::Mul(product) => Ok(children(product.iter().collect(), &all)?.map(Atom::mul_many)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            Ok(children(vec![base, exponent], &all)?.map(|parts| parts[0].pow(&parts[1])))
        }
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            Ok(children(function.iter().collect(), &|argument, slots| {
                InterfaceInference::explicit_index_argument(symbol, argument, slots)
            })?
            .map(|arguments| FunctionBuilder::new(symbol).add_args(&arguments).finish()))
        }
        _ => Ok(None),
    }
}

fn transport_hedge_slots(
    expression: AtomView<'_>,
    slots: &mut SlotMatcher,
) -> eyre::Result<Option<Atom>> {
    map_explicit_slots(expression, slots, &mut |_, slot| {
        let PeekAind(Aind::Hedge(hedge, local)) = slot.aind else {
            return Ok(None);
        };
        let local = local.checked_add(1).ok_or_else(|| {
            eyre::eyre!("compact half-edge index exceeds the native UFO index range")
        })?;
        Ok(Some(
            slot.rep()
                .slot::<Aind, _>(Aind::Hedge(hedge, local))
                .to_atom(),
        ))
    })
}

impl TryFrom<AtomView<'_>> for Aind {
    type Error = AindError;

    /// Parse an index, reserving a parsed dummy so allocation never reuses it.
    /// Scoped indices own their names and reserve nothing.
    fn try_from(view: AtomView<'_>) -> Result<Self, Self::Error> {
        let index = Self::peek(view)?;
        if let Aind::Dummy(i) = index {
            record_parsed_dummy(&DUMMYCOUNTER, i);
            crate::debug_tags!(#generation, #inspect;
                aind_dummy = true,
                stage = "aind_parse_dummy",
                dummy_index = i,
                "Aind dummy parsed"
            );
        }
        Ok(index)
    }
}

#[cfg(test)]
mod tests {
    use idenso::dirac::AGS;
    use idenso::representations::{Bispinor, ColorFundamental};
    use idenso::tensor::{ContractSettings, SymbolicNetParse, SymbolicTensor};
    use idenso::{CookMode, CookSettings, IndexTooling};
    use spenso::network::parsing::{ParseSettings, ShadowedStructure, StructureFromAtom};
    use spenso::structure::TensorStructure;
    use spenso::structure::dimension::Dimension;
    use spenso::structure::representation::{LibrarySlot, Minkowski, RepName};
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::{function, parse, parse_lit, symbol};

    use crate::initialisation::{self, initialise};

    use super::*;

    fn scoped_dummy(scope: &str, number: i64) -> Atom {
        function!(
            AbstractIndex::scope_symbol(),
            Atom::var(symbol!(scope)),
            function!(GS.dummyaind, number)
        )
    }

    #[test]
    fn compact_slot_transport_is_distinct_from_model_projector_validation() {
        initialisation::initialise().unwrap();
        let compact = parse!("gammalooprs::ϵ(0,spenso::mink(4,gammalooprs::hedge(7)))");
        let model = parse!("gammalooprs::ϵ(0,spenso::mink(4,gammalooprs::hedge(7,1)))");
        assert_eq!(Aind::compact_to_model_hedge_slots(&compact).unwrap(), model);
        Aind::validate_model_projector_slots(model.as_view()).unwrap();
        assert!(matches!(
            Aind::validate_model_projector_slots(compact.as_view()),
            Err(AindError::ZeroProjectorSlot(_))
        ));
        let overflow = parse!("spenso::mink(4,gammalooprs::hedge(7,65535))");
        assert!(matches!(
            Aind::compact_to_model_hedge_slots(&overflow),
            Err(AindError::CompactSlotOverflow(_))
        ));
    }

    #[test]
    fn compact_slot_spellings_are_renamed_kept_or_refused() {
        initialisation::initialise().unwrap();
        let spelled = |local: &str| {
            parse!(format!(
                "gammalooprs::ϵ(0,spenso::mink(4,gammalooprs::hedge(0{local})))\
                 *spenso::g(spenso::dind(spenso::cof(3,gammalooprs::hedge(1{local}))),\
                 spenso::cof(3,gammalooprs::hedge(2{local})))\
                 *gammalooprs::Q(3,spenso::mink(4,gammalooprs::edge(3)))"
            ))
        };
        let model = spelled(",1");
        // One-argument slots, dual ones included, become model slot one.
        assert_eq!(CompactSlotSpelling::normalize(spelled("")).unwrap(), model);
        assert_eq!(
            CompactSlotSpelling::normalize(model.clone()).unwrap(),
            model
        );
        // An explicit local zero is a two-argument slot and stays for validation.
        let zero = spelled(",0");
        assert_eq!(CompactSlotSpelling::normalize(zero.clone()).unwrap(), zero);
        let without_slots = parse!("gammalooprs::Q(3,spenso::mink(4,gammalooprs::edge(3)))");
        assert_eq!(
            CompactSlotSpelling::normalize(without_slots.clone()).unwrap(),
            without_slots
        );
        for second in ["gammalooprs::hedge(1,1)", "gammalooprs::hedge(1,0)"] {
            let mixed = spelled("") * parse!(format!("spenso::mink(4,{second})"));
            let Err(AindError::MixedCompactSlots {
                one_argument,
                two_argument,
            }) = CompactSlotSpelling::normalize(mixed)
            else {
                panic!("mixed spellings must be refused");
            };
            assert_eq!(
                one_argument,
                parse!("spenso::mink(4,gammalooprs::hedge(0))")
            );
            assert_eq!(two_argument, parse!(format!("spenso::mink(4,{second})")));
        }
    }

    #[test]
    fn projector_boundary_preserves_native_zero_serialization() {
        initialisation::initialise().unwrap();
        let zero = Aind::Hedge(17, 0);
        let short = function!(GS.hedgeaind, 17);
        let explicit_zero = function!(GS.hedgeaind, 17, 0);
        assert_eq!(zero.to_atom(), short);
        assert_eq!(Aind::from_view(explicit_zero.as_view()).unwrap(), zero);
        assert_eq!(Aind::from_view(short.as_view()).unwrap(), zero);
        for local in [1, 2, u16::MAX] {
            let expression = function!(
                symbol!("spenso::mink"),
                4,
                function!(GS.hedgeaind, 0, i64::from(local))
            );
            Aind::validate_model_projector_slots(expression.as_view()).unwrap();
        }
        for zero in [short, explicit_zero] {
            let expression = function!(symbol!("spenso::mink"), 4, zero);
            assert!(matches!(
                Aind::validate_model_projector_slots(expression.as_view()),
                Err(AindError::ZeroProjectorSlot(_))
            ));
        }
        // A zero-valued owner, scalar coefficient or non-half-edge local index
        // is outside this boundary and must not be shifted or rejected.
        Aind::validate_model_projector_slots(
            parse!("gammalooprs::Q(0,spenso::mink(4,gammalooprs::edge(3)))").as_view(),
        )
        .unwrap();
    }

    #[test]
    fn parses_gammaloop_owned_aind_symbols() {
        initialisation::initialise().unwrap();

        let cases = [
            (Aind::Dummy(111), function!(GS.dummyaind, 111i64)),
            (Aind::Edge(1, 0), function!(GS.edgeaind, 1i64)),
            (Aind::Edge(1, 2), function!(GS.edgeaind, 1i64, 2i64)),
            (Aind::Hedge(3, 0), function!(GS.hedgeaind, 3i64)),
            (Aind::Hedge(3, 4), function!(GS.hedgeaind, 3i64, 4i64)),
            (Aind::Vertex(5, 0), function!(GS.vertexaind, 5i64)),
            (Aind::Vertex(5, 6), function!(GS.vertexaind, 5i64, 6i64)),
        ];

        for (expected, atom) in cases {
            assert_eq!(Aind::try_from(atom.as_view()).unwrap(), expected);
            assert_eq!(Aind::peek(atom.as_view()).unwrap(), expected);
        }
    }

    #[test]
    fn scoped_indices_round_trip_without_reserving_their_dummies() {
        initialise().unwrap();

        // Far beyond any dummy that other tests in this process allocate.
        let number = 1_000_000_000_000_000;
        let atom = scoped_dummy("aind_test::round_trip", number);
        let scoped = Aind::try_from(atom.as_view()).unwrap();
        assert!(matches!(scoped, Aind::Scoped(_)));
        assert!(scoped.is_dummy());
        assert_eq!(scoped.to_atom(), atom);
        assert_eq!(Aind::peek(atom.as_view()).unwrap(), scoped);
        assert_ne!(
            scoped,
            Aind::try_from(scoped_dummy("aind_test::other", number).as_view()).unwrap()
        );
        assert!(DUMMYCOUNTER.load(Ordering::Relaxed) < number as usize);

        let slot = Minkowski {}.new_rep(4).to_symbolic([atom.clone()]);
        let parsed = LibrarySlot::<Aind>::try_from(slot.as_view()).unwrap();
        assert_eq!(parsed.aind, scoped);
        assert!(
            Aind::try_from(function!(AbstractIndex::scope_symbol(), number).as_view()).is_err()
        );
    }

    #[test]
    fn scoped_dummies_canonize_as_dummies() {
        initialise().unwrap();

        let slashed = |index: Atom| {
            let mu = Minkowski {}.new_rep(4).to_symbolic([index]);
            function!(GS.emr_mom, 1, &mu)
                * function!(
                    AGS.gamma,
                    Bispinor {}
                        .new_rep(4)
                        .to_symbolic([Aind::Hedge(0, 0).to_atom()]),
                    Bispinor {}
                        .new_rep(4)
                        .to_symbolic([Aind::Hedge(1, 0).to_atom()]),
                    mu
                )
        };
        assert_eq!(
            slashed(scoped_dummy("aind_test::canonical", 3))
                .canonize(Aind::Dummy)
                .unwrap(),
            slashed(Aind::Dummy(5).to_atom())
                .canonize(Aind::Dummy)
                .unwrap()
        );
    }

    #[test]
    fn next_free_dummy_inspects_without_allocating() {
        initialise().unwrap();

        let mink = |index: Atom| Minkowski {}.new_rep(4).to_symbolic([index]);
        let atom = function!(
            symbol!("aind_test::free_dummy"),
            mink(Aind::Dummy(3).to_atom())
        ) * function!(
            symbol!("aind_test::scoped_free_dummy"),
            mink(scoped_dummy("aind_test::free_scope", 9))
        ) * mink(Aind::Hedge(12, 0).to_atom());
        assert_eq!(Aind::next_free_dummy(&atom), 10);
        assert_eq!(Aind::next_free_dummy(&Atom::one()), 0);
        let maximum = function!(GS.dummyaind, i64::MAX);
        assert_eq!(Aind::next_free_dummy(&maximum), i64::MAX as usize + 1);
    }

    #[test]
    fn dummy_allocation_reaches_the_last_representable_index() {
        let counter = AtomicUsize::new(0);
        record_parsed_dummy(&counter, (i64::MAX - 2) as usize);
        assert_eq!(
            allocate_dummy_from(&counter),
            Aind::Dummy((i64::MAX - 1) as usize)
        );
        assert_eq!(
            allocate_dummy_from(&counter),
            Aind::Dummy(i64::MAX as usize)
        );
        record_parsed_dummy(&counter, usize::MAX);
        assert_eq!(counter.load(Ordering::Relaxed), usize::MAX);
    }

    #[test]
    #[should_panic(expected = "dummy index counter exhausted representable range")]
    fn parsed_maximum_dummy_exhausts_counter_instead_of_reusing_it() {
        let counter = AtomicUsize::new(0);
        let penultimate = (i64::MAX - 1) as usize;
        let maximum = i64::MAX as usize;
        record_parsed_dummy(&counter, penultimate);
        record_parsed_dummy(&counter, maximum);
        let _ = allocate_dummy_from(&counter);
    }

    #[test]
    fn parses_indexed_gammaloop_tensors_without_compact_rewrite() {
        initialisation::initialise().unwrap();

        let bis0 = function!(symbol!("spenso::bis"), 4i64, Atom::from(Aind::Hedge(0, 0)));
        let bis1 = function!(symbol!("spenso::bis"), 4i64, Atom::from(Aind::Hedge(1, 0)));
        let mink = function!(symbol!("spenso::mink"), 4i64, Atom::from(Aind::Edge(2, 1)));

        let expr = function!(GS.ubar, 1i64, bis0.clone())
            * function!(GS.u, 1i64, bis1.clone())
            * function!(GS.emr_mom, 2i64, mink.clone())
            * function!(AGS.gamma, bis0, bis1, mink);

        let net = expr
            .parse_to_symbolic_net::<Aind>(&ParseSettings::default())
            .unwrap();
        let dangling = net.graph.dangling_indices();

        assert!(
            dangling.is_empty(),
            "indexed GammaLoop tensors were parsed with dangling slots: {dangling:?}"
        );
    }

    #[test]
    fn test_structure_parsing() {
        initialisation::initialise().unwrap();
        let _ = spenso::tensor_symbol!("gammalooprs::tests::index_fixture");
        let expr = parse_lit!(gammalooprs::tests::index_fixture(
            spenso::mink(4, edge(1, 1)),
            spenso::mink(4, edge(1)),
            spenso::mink(4, hedge(1, 1)),
            spenso::mink(4, hedge(1)),
            spenso::mink(4, vertex(2, 1)),
            spenso::mink(4, vertex(2)),
            spenso::mink(4, dummy(111)),
            spenso::mink(4, 1)
        ));
        let structure = ShadowedStructure::<Aind>::parse(expr.as_view());

        match structure {
            Ok(s) => {
                let expression = SymbolicTensor::from_canonicalized(&s).unwrap();
                let cooking = CookSettings::indices()
                    .with_mode(CookMode::ReversibleEncoding)
                    .with_representation_payloads(true, true);
                let contracted = SymbolicTensor::infer_indexed(
                    cooking.try_cook(expression.expression().as_view()).unwrap(),
                )
                .unwrap()
                .contract(ContractSettings {
                    rank_one: false,
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap();
                let pexpr = cooking.uncook(contracted.expression().as_view());
                assert_eq!(s.canonical().order(), 8);
                assert_eq!(
                    expr,
                    pexpr,
                    "{}\n not equal to\n{}",
                    expr.to_canonical_string(),
                    pexpr.to_canonical_string()
                );
            }
            Err(e) => println!("Error parsing structure: {}", e),
        }
        // assert_eq!(structure.to_string(), "s₁₂");
    }

    #[test]
    fn native_hedge_slots_leaves_scalar_functions_opaque_and_does_not_reserve_dummies() {
        initialisation::initialise().unwrap();

        let dim = Dimension::try_from((Atom::var(GS.dim) - Atom::num(1)).as_view()).unwrap();
        let lorentz = Minkowski {}.new_rep(dim);
        let fundamental = ColorFundamental {}.new_rep(dim);
        let source_slot = lorentz.to_symbolic([Aind::Hedge(0, 0).to_atom()]);
        let native_slot = lorentz.to_symbolic([Aind::Hedge(0, 1).to_atom()]);
        let weight = symbol!("aind_test::weight");
        let scalar_weight = symbol!("aind_test::scalar_weight"; Scalar);

        // Scalar function calls and non-index metadata arguments stay opaque,
        // while momentum ports (including inside `spenso::dot`) move to the
        // one-based frame.
        let opaque = function!(weight, &source_slot) * function!(scalar_weight, &source_slot);
        let dot_source = function!(
            SPENSO_TAG.dot,
            function!(GS.emr_mom, 1i64, &source_slot),
            function!(GS.emr_mom, 2i64, &source_slot)
        );
        let dot_native = function!(
            SPENSO_TAG.dot,
            function!(GS.emr_mom, 1i64, &native_slot),
            function!(GS.emr_mom, 2i64, &native_slot)
        );
        let expression = &opaque
            * &dot_source
            * function!(GS.emr_mom, function!(weight, &source_slot), &source_slot);
        let expected = &opaque
            * &dot_native
            * function!(GS.emr_mom, function!(weight, &source_slot), &native_slot);
        assert_eq!(Aind::native_hedge_slots(&expression).unwrap(), expected);

        // Standalone declared ports, including dualized slots, also move.
        let dual_source = fundamental
            .dual()
            .to_symbolic([Aind::Hedge(2, 0).to_atom()]);
        let dual_native = fundamental
            .dual()
            .to_symbolic([Aind::Hedge(2, 1).to_atom()]);
        assert_eq!(Aind::native_hedge_slots(&dual_source).unwrap(), dual_native);

        // Explicit contractions closed inside `spenso::dot` also scope to their
        // producer instead of keeping their raw index unscoped.
        let dot_scope = symbol!("aind_test::dot_scope");
        let dot_private = lorentz.to_symbolic([Aind::Dummy(0).to_atom()]);
        let dot_owned = lorentz.to_symbolic([scoped_dummy("aind_test::dot_scope", 0)]);
        let scoped_dot = SymbolicTensor::infer_indexed(function!(
            SPENSO_TAG.dot,
            function!(GS.emr_mom, 1i64, &dot_private),
            function!(GS.emr_mom, 2i64, &dot_private)
        ))
        .unwrap()
        .wrap_indices(dot_scope, true)
        .unwrap();
        assert_eq!(
            scoped_dot.expression(),
            &function!(
                SPENSO_TAG.dot,
                function!(GS.emr_mom, 1i64, &dot_owned),
                function!(GS.emr_mom, 2i64, &dot_owned)
            )
        );

        // Reserving `i64::MAX` would exhaust the allocator; inspection leaves
        // `Aind::new_dummy` usable even under concurrent test allocations.
        let max_dummy = lorentz.to_symbolic([function!(GS.dummyaind, i64::MAX)]);
        let dummy_term = function!(GS.emr_mom, 0i64, &max_dummy);
        assert_eq!(Aind::native_hedge_slots(&dummy_term).unwrap(), dummy_term);
        assert!(DUMMYCOUNTER.load(Ordering::Relaxed) < i64::MAX as usize);
        let _ = Aind::new_dummy();
    }
}
