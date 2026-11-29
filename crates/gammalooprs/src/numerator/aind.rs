use std::sync::atomic::{AtomicUsize, Ordering};

use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::{EdgeIndex, Hedge};
use spenso::structure::representation::LibrarySlot;
use spenso::structure::slot::{AbsInd, DummyAind, IsAbstractSlot, ParseableAind, SlotError};
use spenso::utils::{to_subscript, to_superscript};
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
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
    UVTerm(u16, u16),
    Symbol(Symbol),
    Dummy(usize),
}

impl Aind {
    /// Transport an explicitly compact DOT's represented local slots into the
    /// model frame. Canonical and finalized runtime artifacts bypass this chart.
    /// See [`Self::validate_model_projector_slots`] for both input boundaries.
    ///
    /// # Errors
    /// Returns the offending compact slot if its one-based model index overflows.
    pub fn compact_to_model_hedge_slots(expression: &Atom) -> Result<Atom, AindError> {
        let mut overflow = None;
        let result = expression.replace_map(|part, _, output| {
            if let Ok(slot) = LibrarySlot::<Self>::try_from(part)
                && let Self::Hedge(hedge, local) = slot.aind
            {
                if let Some(local) = local.checked_add(1) {
                    **output = slot
                        .rep()
                        .slot::<Self, _>(Self::Hedge(hedge, local))
                        .to_atom();
                } else {
                    overflow = Some(part.to_owned());
                }
            }
        });
        match overflow {
            Some(slot) => Err(AindError::CompactSlotOverflow(slot)),
            None => Ok(result),
        }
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
        let mut zero_slot = None;
        expression.visitor(&mut |part| {
            if let Ok(slot) = LibrarySlot::<Self>::try_from(part)
                && let Self::Hedge(_, 0) = slot.aind
            {
                zero_slot = Some(part.to_owned());
            }
            zero_slot.is_none()
        });
        match zero_slot {
            Some(slot) => Err(AindError::ZeroProjectorSlot(slot)),
            None => Ok(()),
        }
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
        expression.visitor(&mut |part| {
            let Ok(slot) = LibrarySlot::<Aind>::try_from(part) else {
                return true;
            };
            if let Aind::Hedge(..) = slot.aind {
                let first = match hedge_index_arguments(part) {
                    Some(1) => &mut self.one_argument,
                    Some(_) => &mut self.two_argument,
                    None => return false,
                };
                first.get_or_insert_with(|| part.to_owned());
            }
            false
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
        expression.replace_map(|part, _, output| {
            if let Ok(slot) = LibrarySlot::<Aind>::try_from(part)
                && let Aind::Hedge(hedge, 0) = slot.aind
                && hedge_index_arguments(part) == Some(1)
            {
                **output = slot.rep().slot::<Aind, _>(Aind::Hedge(hedge, 1)).to_atom();
            }
        })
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

impl DummyAind for Aind {
    fn new_dummy() -> Self {
        let index = DUMMYCOUNTER.fetch_add(1, Ordering::Relaxed);
        crate::debug_tags!(#generation, #inspect;
            aind_dummy = true,
            stage = "aind_new_dummy",
            dummy_index = index,
            "Aind dummy allocated"
        );
        Aind::Dummy(index)
    }

    fn is_dummy(&self) -> bool {
        matches!(self, Aind::Dummy(_))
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

impl std::fmt::Display for Aind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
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
            Aind::UVTerm(i, j) => {
                if f.sign_minus() {
                    write!(
                        f,
                        "u{}.{}",
                        to_subscript(*i as isize),
                        to_subscript(*j as isize)
                    )
                } else if f.sign_plus() {
                    write!(
                        f,
                        "u{}'{}",
                        to_superscript(*i as isize),
                        to_superscript(*j as isize)
                    )
                } else {
                    write!(f, "u{}-{}", i, j)
                }
            }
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
            Aind::UVTerm(i, j) => {
                if j != 0 {
                    function!(GS.uvaind, i as i64, j as i64)
                } else {
                    function!(GS.uvaind, i as i64)
                }
            }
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
impl<'a> From<Aind> for symbolica::atom::AtomOrView<'a> {
    fn from(value: Aind) -> Self {
        symbolica::atom::AtomOrView::Atom(Atom::from(value))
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

fn parse_dummy_aind(f: FunView<'_>) -> Result<Aind, AindError> {
    if f.get_nargs() != 1 {
        return Err(AindError::ParsingError(format!(
            "Incorrect number of arguments to dummy:{}",
            f.as_view()
        )));
    }

    let i = parse_natural_i64(f.iter().next().unwrap())?;
    let i = usize::try_from(i).map_err(|e| AindError::NotIndex(e.to_string()))?;
    DUMMYCOUNTER.fetch_max(i + 1, Ordering::Relaxed);
    crate::debug_tags!(#generation, #inspect;
        aind_dummy = true,
        stage = "aind_parse_dummy",
        dummy_index = i,
        "Aind dummy parsed"
    );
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

impl TryFrom<AtomView<'_>> for Aind {
    type Error = AindError;

    fn try_from(view: AtomView<'_>) -> Result<Self, Self::Error> {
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
                if symbol == GS.dummyaind || symbol == symbol!("dummy") {
                    parse_dummy_aind(f)
                } else if symbol == GS.edgeaind || symbol == symbol!("edge") {
                    let (i, j) = parse_u16_aind_pair(f, "edge")?;
                    Ok(Aind::Edge(i, j))
                } else if symbol == GS.hedgeaind || symbol == symbol!("hedge") {
                    let (i, j) = parse_u16_aind_pair(f, "hedge")?;
                    Ok(Aind::Hedge(i, j))
                } else if symbol == GS.vertexaind {
                    let (i, j) = parse_u16_aind_pair(f, "vertex")?;
                    Ok(Aind::Vertex(i, j))
                } else if symbol == GS.uvaind {
                    let (i, j) = parse_u16_aind_pair(f, "uv")?;
                    Ok(Aind::UVTerm(i, j))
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
}

#[cfg(test)]
mod tests {
    use idenso::dirac::AGS;
    use idenso::tensor::{ContractSettings, SymbolicNetParse, SymbolicTensor};
    use idenso::{CookMode, CookSettings};
    use spenso::network::parsing::{ParseSettings, ShadowedStructure, StructureFromAtom};
    use spenso::structure::TensorStructure;
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::{function, parse, parse_lit, symbol};

    use crate::initialisation;

    use super::*;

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
            (Aind::UVTerm(7, 0), function!(GS.uvaind, 7i64)),
            (Aind::UVTerm(7, 8), function!(GS.uvaind, 7i64, 8i64)),
        ];

        for (expected, atom) in cases {
            assert_eq!(Aind::try_from(atom.as_view()).unwrap(), expected);
        }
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
}
