//! Typed Lorentz index spaces of format version 2.
//!
//! In a regularisation that splits space-time (BMHV), a Lorentz index of a
//! vertex structure lives in the full `d`-dimensional space, in its
//! four-dimensional subspace or in the `(d - 4)`-dimensional evanescent
//! subspace. A version-2 Lorentz structure declares the subspace by wrapping
//! the index: `Bar(i)` for four dimensions, `Hat(i)` for `d - 4` dimensions,
//! an unwrapped index for the full space. The wrapped index is any UFO index
//! (`idx(shift, leg)`, `dummy(n)` or a non-zero integer).

use std::collections::BTreeMap;
use std::fmt::{Display, Formatter, Result as FmtResult};

use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::symbol;

/// The Lorentz subspace a vertex-structure index lives in.
///
/// # Examples
///
/// ```
/// use feynkit_model::IndexSpace;
/// use symbolica::parse;
///
/// let wrapped = parse!("UFO::Hat(UFO::dummy(2))");
/// let (space, index) = IndexSpace::of_argument(wrapped.as_view());
/// assert_eq!(space, IndexSpace::Hat);
/// assert_eq!(index.to_owned(), parse!("UFO::dummy(2)"));
/// assert_eq!(IndexSpace::Hat.wrap(index.to_owned()), wrapped);
/// assert_eq!(IndexSpace::of_argument(parse!("UFO::idx(1,3)").as_view()).0, IndexSpace::Full);
/// ```
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum IndexSpace {
    /// The full `d`-dimensional space (an unwrapped index).
    #[default]
    Full,
    /// The four-dimensional subspace, `Bar(i)`.
    Bar,
    /// The `(d - 4)`-dimensional evanescent subspace, `Hat(i)`.
    Hat,
}

impl IndexSpace {
    /// The UFO head of the wrapper, or `None` for the full space.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::IndexSpace;
    ///
    /// assert_eq!(IndexSpace::Bar.wrapper().unwrap().get_name(), "UFO::Bar");
    /// assert!(IndexSpace::Full.wrapper().is_none());
    /// ```
    pub fn wrapper(self) -> Option<Symbol> {
        match self {
            Self::Full => None,
            Self::Bar => Some(symbol!("UFO::Bar")),
            Self::Hat => Some(symbol!("UFO::Hat")),
        }
    }

    /// The space a wrapper head denotes, if `head` is `UFO::Bar` or `UFO::Hat`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::IndexSpace;
    /// use symbolica::symbol;
    ///
    /// assert_eq!(IndexSpace::of_wrapper(symbol!("UFO::Hat")), Some(IndexSpace::Hat));
    /// assert_eq!(IndexSpace::of_wrapper(symbol!("UFO::Gamma")), None);
    /// ```
    pub fn of_wrapper(head: Symbol) -> Option<Self> {
        if head.get_namespace() != "UFO" {
            return None;
        }
        match head.get_stripped_name() {
            "Bar" => Some(Self::Bar),
            "Hat" => Some(Self::Hat),
            _ => None,
        }
    }

    /// Split a Lorentz index argument into its declared space and the bare
    /// index. An argument that is not a one-argument wrapper is a full-space
    /// index and is returned unchanged.
    ///
    /// # Examples
    ///
    /// See [`IndexSpace`].
    ///
    /// ```
    /// use feynkit_model::IndexSpace;
    /// use symbolica::parse;
    ///
    /// let argument = parse!("UFO::Bar(UFO::idx(1,1))");
    /// let (space, index) = IndexSpace::of_argument(argument.as_view());
    /// assert_eq!((space, index.to_owned()), (IndexSpace::Bar, parse!("UFO::idx(1,1)")));
    /// ```
    pub fn of_argument(argument: AtomView<'_>) -> (Self, AtomView<'_>) {
        if let AtomView::Fun(function) = argument
            && function.get_nargs() == 1
            && let Some(space) = Self::of_wrapper(function.get_symbol())
        {
            let index = function
                .iter()
                .next()
                .expect("a one-argument function has an argument");
            return (space, index);
        }
        (Self::Full, argument)
    }

    /// Wrap a bare index into this space.
    ///
    /// # Examples
    ///
    /// See [`IndexSpace`].
    ///
    /// ```
    /// use feynkit_model::IndexSpace;
    /// use symbolica::parse;
    ///
    /// assert_eq!(IndexSpace::Full.wrap(parse!("UFO::dummy(1)")), parse!("UFO::dummy(1)"));
    /// ```
    pub fn wrap(self, index: Atom) -> Atom {
        match self.wrapper() {
            Some(head) => FunctionBuilder::new(head).add_arg(index).finish(),
            None => index,
        }
    }

    /// The argument positions that hold Lorentz indices for a UFO Lorentz
    /// head, by stripped head name; `None` for heads without Lorentz indices.
    ///
    /// These are the only positions where `Bar` and `Hat` may stand:
    /// `Gamma(mu, i, j)`, `Sigma(mu, nu, i, j)`, `Metric(mu, nu)`,
    /// `IdentityL(mu, nu)`, `P(mu, leg)` and `Epsilon(mu, nu, rho, sigma)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::IndexSpace;
    ///
    /// assert_eq!(IndexSpace::lorentz_positions("Sigma"), Some(&[0, 1][..]));
    /// assert_eq!(IndexSpace::lorentz_positions("PSlash"), None);
    /// ```
    pub fn lorentz_positions(head: &str) -> Option<&'static [usize]> {
        match head {
            "Gamma" | "P" => Some(&[0]),
            "Sigma" | "Metric" | "IdentityL" => Some(&[0, 1]),
            "Epsilon" => Some(&[0, 1, 2, 3]),
            _ => None,
        }
    }

    /// Whether a structure contains an index of this space.
    ///
    /// For [`IndexSpace::Full`] this is always `false`: unwrapped indices are
    /// not marked.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::IndexSpace;
    /// use symbolica::parse;
    ///
    /// let structure = parse!("UFO::P(UFO::Hat(UFO::dummy(1)),1)^2");
    /// assert!(IndexSpace::Hat.occurs_in(&structure));
    /// assert!(!IndexSpace::Bar.occurs_in(&structure));
    /// ```
    pub fn occurs_in(self, structure: &Atom) -> bool {
        self.wrapper()
            .is_some_and(|head| structure.contains_symbol(head))
    }

    /// Check the index spaces of a version-2 Lorentz structure.
    ///
    /// The rules: a wrapper takes one bare UFO index and stands only at a
    /// Lorentz position of a Lorentz head ([`IndexSpace::lorentz_positions`]);
    /// `Epsilon` takes no hatted index; within each term of the expanded
    /// structure, every index carries one space.
    pub(crate) fn validate_structure(structure: &Atom) -> Result<(), String> {
        let expanded = structure.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            term => vec![term],
        };
        for term in terms {
            let mut spaces = BTreeMap::new();
            Self::validate_view(term, &mut spaces)?;
        }
        Ok(())
    }

    fn validate_view(
        view: AtomView<'_>,
        spaces: &mut BTreeMap<String, IndexSpace>,
    ) -> Result<(), String> {
        match view {
            AtomView::Num(_) | AtomView::Var(_) => Ok(()),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                Self::validate_view(base, spaces)?;
                Self::validate_view(exponent, spaces)
            }
            AtomView::Mul(product) => product
                .iter()
                .try_for_each(|factor| Self::validate_view(factor, spaces)),
            AtomView::Add(sum) => sum
                .iter()
                .try_for_each(|term| Self::validate_view(term, spaces)),
            AtomView::Fun(function) => {
                let head = function.get_symbol();
                if Self::of_wrapper(head).is_some() {
                    return Err(format!(
                        "index wrapper '{}' outside a Lorentz index position",
                        view.to_plain_string()
                    ));
                }
                let positions = (head.get_namespace() == "UFO")
                    .then(|| Self::lorentz_positions(head.get_stripped_name()))
                    .flatten()
                    .unwrap_or(&[]);
                for (position, argument) in function.iter().enumerate() {
                    if !positions.contains(&position) {
                        Self::validate_view(argument, spaces)?;
                        continue;
                    }
                    let (space, index) = Self::of_argument(argument);
                    if space == Self::Full && Self::is_wrapper_call(argument) {
                        return Err(format!(
                            "index wrapper '{}' must take exactly one index",
                            argument.to_plain_string()
                        ));
                    }
                    if !Self::is_bare_index(index) {
                        return Err(format!(
                            "'{}' is not a UFO index (idx(shift,leg), dummy(n) or a non-zero integer)",
                            index.to_plain_string()
                        ));
                    }
                    if space == Self::Hat && head.get_stripped_name() == "Epsilon" {
                        return Err(format!(
                            "Epsilon is four-dimensional and takes no hatted index: '{}'",
                            view.to_plain_string()
                        ));
                    }
                    let key = index.to_canonical_string();
                    if let Some(previous) = spaces.insert(key.clone(), space)
                        && previous != space
                    {
                        return Err(format!(
                            "index '{key}' is used in the {previous} and the {space} space in one term"
                        ));
                    }
                }
                Ok(())
            }
        }
    }

    fn is_wrapper_call(argument: AtomView<'_>) -> bool {
        matches!(argument, AtomView::Fun(function) if Self::of_wrapper(function.get_symbol()).is_some())
    }

    fn is_bare_index(index: AtomView<'_>) -> bool {
        if let Ok(value) = i64::try_from(index) {
            return value != 0;
        }
        let AtomView::Fun(function) = index else {
            return false;
        };
        let head = function.get_symbol();
        let arguments = function.get_nargs();
        head.get_namespace() == "UFO"
            && match head.get_stripped_name() {
                "idx" => arguments == 2,
                "dummy" => arguments == 1,
                _ => false,
            }
            && function
                .iter()
                .all(|argument| i64::try_from(argument).is_ok())
    }
}

impl Display for IndexSpace {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        formatter.write_str(match self {
            Self::Full => "full",
            Self::Bar => "barred (four-dimensional)",
            Self::Hat => "hatted (evanescent)",
        })
    }
}
