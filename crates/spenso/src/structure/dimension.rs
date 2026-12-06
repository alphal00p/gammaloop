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
use symbolica::state::HasStateMap;
#[cfg(feature = "symbolica")]
use symbolica::try_parse;
#[cfg(feature = "symbolica")]
use symbolica_utils::{InternedAtomId, SerializableSymbol};
use thiserror::Error;

/// The dimension of a representation.
///
/// Variants are ordered `Concrete < Symbolic < Expr`, comparing payloads
/// within a variant, which gives a total order consistent with equality.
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
        }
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

    #[cfg(feature = "symbolica")]
    #[error("Dimension is not a natural number, variable or composite expression: {0}")]
    NotVarOrInt(Atom),
    #[cfg(feature = "symbolica")]
    #[error(
        "Dimension is not a composite algebraic expression of real rational numbers and plain variables: {0}"
    )]
    NotComposite(Atom),
}

#[allow(unreachable_patterns)]
impl TryFrom<Dimension> for usize {
    type Error = DimensionError;

    fn try_from(value: Dimension) -> Result<Self, Self::Error> {
        match value {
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

/// Read a natural number, a variable or a composite algebraic expression.
///
/// A bare variable becomes [`Dimension::Symbolic`] directly, whatever its tags,
/// user data or callbacks, so encoded atomic dimension symbols are preserved.
/// A sum, product or power becomes [`Dimension::Expr`] only as a
/// [`CompositeDimension`], whose variables must be plain symbols without tags,
/// user data or normalization callbacks. Functions, such as the inner
/// representation of a wrapped slot, and non-integer powers are not dimensions.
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
            AtomView::Fun(_) => Err(DimensionError::NotVarOrInt(value.to_owned())),
        }
    }
}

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
