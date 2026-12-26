//! The Laurent object in `eps` with the evanescent tag `eta`.

use std::collections::BTreeMap;
use std::fmt::{Display, Formatter, Result as FmtResult};

use idenso::dirac::BmhvSpaces;
use idenso::tensor::SymbolicTensor;
use idenso::tensor::inference::TensorInferenceError;
use spenso::structure::partial::PartialStructure;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use crate::ExtractionError;

/// The position `eta^tag eps^eps` of a coefficient of a [`CountertermLaurent`].
///
/// # Examples
///
/// ```
/// use feynkit_counterterm::LaurentKey;
///
/// let n1 = LaurentKey { tag: 1, eps: -1 };
/// assert_eq!(n1.at_tag_equals_eps(), 0); // eta/eps is finite at eta = eps
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct LaurentKey {
    /// The power `r >= 0` of the tag `eta`.
    pub tag: u32,
    /// The power `k` of `eps`.
    pub eps: i32,
}

impl LaurentKey {
    /// The power of `eps` after `eta -> eps`, `r + k`.
    ///
    /// # Examples
    ///
    /// See [`LaurentKey`].
    pub fn at_tag_equals_eps(&self) -> i32 {
        i32::try_from(self.tag).expect("tag powers are small") + self.eps
    }
}

/// The local ultraviolet data of a graph or forest element `G` with `L` loops,
/// as a Laurent series in `eps` (`d = 4 - 2 eps`) whose coefficients are
/// polynomials in the evanescent tag `eta`:
///
/// ```text
/// T G = (i / (16 pi^2))^L  sum_(r >= 0, k)  c[r, k]  eta^r  eps^k  +  O(eps^(K + 1)),
/// ```
///
/// with `T` the Taylor operator to the superficial degree of divergence (report
/// eq:uv-expansion) and `K` = [`max_eps_power`](Self::max_eps_power). Each
/// `c[r, k]` is a tensor expression with the open ports of the graph (its
/// external Lorentz indices in `mink(d)`, spinor ends in `bis(4)`, colour
/// indices, external momenta `Q(edge, ...)`), in Idenso's BMHV canonical form:
/// full, barred (`mink(4)`) and hatted (`mink(dh)`) objects and the embedding
/// tensors `PiBar`, `PiHat` on full ports. The tag is the report's rule
/// (sec:m-K): `r` is the total power of `eta` in a term: `dh = -2 eta` from
/// closed hatted cycles plus the power of `eta` of a coupling that holds it (no
/// coefficient holds `eta`); every other `d` is `4 - 2 eps`; representation dimensions are
/// never rewritten.
/// Coefficients with `k >= 0` depend on the auxiliary mass and are not local
/// counterterm data; they are kept to the depth an order-`l` calculation needs.
///
/// The pole operators of sec:m-K are [`k`](Self::k) (`K`: `eta = eps` first,
/// then the pole part), [`k_f`](Self::k_f) (`K_f`: pole part at fixed `eta`,
/// `eta` kept) and [`k_eta`](Self::k_eta) (`K_eta`: `K_f` followed by
/// `eta -> eps`). At one loop, [`n0`](Self::n0) and [`n1`](Self::n1) are the
/// `N_0` and `N_1` of eq:N0N1: `K T G = i/(16 pi^2) N_0 / eps` and
/// `K_eta T G - K T G = i/(16 pi^2) N_1`.
///
/// # Examples
///
/// Built by [`CountertermExtractor::extract`](crate::CountertermExtractor::extract);
/// see the crate example. The operators act on the coefficient map:
///
/// ```
/// use feynkit_counterterm::{CountertermLaurent, LaurentKey};
/// use idenso::tensor::SymbolicTensor;
/// use symbolica::{atom::Atom, symbol};
///
/// let (eps, eta, x) = (symbol!("laurent_doc::eps"), symbol!("laurent_doc::eta"), symbol!("laurent_doc::x"));
/// let scalar = |n: i64| SymbolicTensor::infer(Atom::num(n) * Atom::var(x)).unwrap();
/// let laurent = CountertermLaurent::from_coefficients(
///     1,
///     eps,
///     eta,
///     0,
///     [
///         (LaurentKey { tag: 0, eps: -1 }, scalar(3)),
///         (LaurentKey { tag: 1, eps: -1 }, scalar(5)),
///         (LaurentKey { tag: 0, eps: 0 }, scalar(7)),
///     ],
/// )?;
/// assert_eq!(laurent.n0()?.expression(), &(Atom::num(3) * Atom::var(x)));
/// assert_eq!(laurent.n1()?.expression(), &(Atom::num(5) * Atom::var(x)));
/// // K drops eta/eps (finite at eta = eps), K_eta keeps it as a finite term.
/// assert!(laurent.k()?.coefficient(LaurentKey { tag: 0, eps: 0 }).is_none());
/// assert!(laurent.k_eta()?.coefficient(LaurentKey { tag: 0, eps: 0 }).is_some());
/// // A term eta^2/eps beyond the depth survives K_eta as eps^1.
/// let deep = CountertermLaurent::from_coefficients(
///     1, eps, eta, 0, [(LaurentKey { tag: 2, eps: -1 }, scalar(1))],
/// )?;
/// assert!(deep.k_eta()?.coefficient(LaurentKey { tag: 0, eps: 1 }).is_some());
/// # Ok::<(), feynkit_counterterm::ExtractionError>(())
/// ```
#[derive(Debug, Clone)]
pub struct CountertermLaurent {
    loops: usize,
    epsilon: Symbol,
    tag: Symbol,
    max_eps_power: i32,
    coefficients: BTreeMap<LaurentKey, SymbolicTensor<PartialStructure>>,
}

impl CountertermLaurent {
    /// A Laurent object from its non-zero coefficients (zero coefficients are
    /// dropped; coefficients of the same key are added).
    ///
    /// # Errors
    ///
    /// [`ExtractionError::Tensor`] if two coefficients of one key have
    /// incompatible interfaces.
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn from_coefficients(
        loops: usize,
        epsilon: Symbol,
        tag: Symbol,
        max_eps_power: i32,
        coefficients: impl IntoIterator<Item = (LaurentKey, SymbolicTensor<PartialStructure>)>,
    ) -> Result<Self, ExtractionError> {
        let mut map: BTreeMap<LaurentKey, SymbolicTensor<PartialStructure>> = BTreeMap::new();
        for (key, value) in coefficients {
            if key.eps > max_eps_power {
                continue;
            }
            let value = match map.remove(&key) {
                Some(previous) => previous.try_add(&value)?,
                None => value,
            };
            if !value.is_zero() {
                map.insert(key, value);
            }
        }
        Ok(Self {
            loops,
            epsilon,
            tag,
            max_eps_power,
            coefficients: map,
        })
    }

    /// The loop count `L` of the graph (the power of `i/(16 pi^2)`).
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn loops(&self) -> usize {
        self.loops
    }

    /// The regulator symbol `eps`.
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn epsilon(&self) -> Symbol {
        self.epsilon
    }

    /// The evanescent tag symbol `eta`.
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn tag(&self) -> Symbol {
        self.tag
    }

    /// The highest power of `eps` kept; higher powers are not computed.
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn max_eps_power(&self) -> i32 {
        self.max_eps_power
    }

    /// The coefficient `c[r, k]`, or `None` if it vanishes.
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn coefficient(&self, key: LaurentKey) -> Option<&SymbolicTensor<PartialStructure>> {
        self.coefficients.get(&key)
    }

    /// The non-zero coefficients in increasing order of `(r, k)`.
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn coefficients(
        &self,
    ) -> impl Iterator<Item = (LaurentKey, &SymbolicTensor<PartialStructure>)> {
        self.coefficients.iter().map(|(key, value)| (*key, value))
    }

    /// Whether every coefficient vanishes.
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn is_zero(&self) -> bool {
        self.coefficients.is_empty()
    }

    fn mapped(
        &self,
        keep: impl Fn(LaurentKey) -> Option<LaurentKey>,
    ) -> Result<Self, ExtractionError> {
        Self::from_coefficients(
            self.loops,
            self.epsilon,
            self.tag,
            self.max_eps_power,
            self.coefficients
                .iter()
                .filter_map(|(key, value)| keep(*key).map(|key| (key, value.clone()))),
        )
    }

    /// `K_f`: every term `eta^r eps^k` with `k < 0`, `eta` kept (sec:m-K).
    ///
    /// # Errors
    ///
    /// Never in practice (the interfaces of one result agree); see
    /// [`Self::from_coefficients`].
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn k_f(&self) -> Result<Self, ExtractionError> {
        self.mapped(|key| (key.eps < 0).then_some(key))
    }

    /// `K`: `eta -> eps` first, then the pole part (MS-bar at `eta = eps`): the
    /// terms with `r + k < 0`, as a series in `eps` (tag power zero).
    ///
    /// # Errors
    ///
    /// See [`Self::k_f`].
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn k(&self) -> Result<Self, ExtractionError> {
        self.mapped(|key| {
            let eps = key.at_tag_equals_eps();
            (eps < 0).then_some(LaurentKey { tag: 0, eps })
        })
    }

    /// `K_eta = [K_f .]_(eta = eps)`: the terms with `k < 0`, then `eta -> eps`
    /// (finite terms `r = k` and positive powers `r > k` included).
    ///
    /// # Errors
    ///
    /// See [`Self::k_f`].
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn k_eta(&self) -> Result<Self, ExtractionError> {
        // Every pole term is known exactly, so the result reaches the highest
        // power `r + k` among them even beyond this object's depth.
        let max_eps_power = self
            .coefficients
            .keys()
            .filter(|key| key.eps < 0)
            .map(LaurentKey::at_tag_equals_eps)
            .fold(self.max_eps_power, i32::max);
        Self::from_coefficients(
            self.loops,
            self.epsilon,
            self.tag,
            max_eps_power,
            self.coefficients
                .iter()
                .filter(|(key, _)| key.eps < 0)
                .map(|(key, value)| {
                    (
                        LaurentKey {
                            tag: 0,
                            eps: key.at_tag_equals_eps(),
                        },
                        value.clone(),
                    )
                }),
        )
    }

    fn one_loop(&self, accessor: &'static str) -> Result<(), ExtractionError> {
        if self.loops == 1 {
            Ok(())
        } else {
            Err(ExtractionError::NotOneLoop {
                accessor,
                loops: self.loops,
            })
        }
    }

    fn coefficient_or_zero(
        &self,
        key: LaurentKey,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        match self.coefficients.get(&key) {
            Some(value) => Ok(value.clone()),
            None => SymbolicTensor::infer(Atom::Zero),
        }
    }

    /// `N_0` of eq:N0N1: the residue of the pole at `eta = 0`, with its
    /// complete `d`-dimensional structure (evanescent structures kept).
    ///
    /// # Errors
    ///
    /// [`ExtractionError::NotOneLoop`] unless the result has one loop.
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn n0(&self) -> Result<SymbolicTensor<PartialStructure>, ExtractionError> {
        self.one_loop("N0")?;
        Ok(self.coefficient_or_zero(LaurentKey { tag: 0, eps: -1 })?)
    }

    /// `N_1` of eq:N0N1: the coefficient of `eta / eps`. The recipe uses its
    /// physical projection for graphs with a ghost-number-one vertex
    /// (eq:extraction, eq:m-X1); see [`Self::physical_projection`].
    ///
    /// # Errors
    ///
    /// [`ExtractionError::NotOneLoop`] unless the result has one loop.
    ///
    /// # Examples
    ///
    /// See [`CountertermLaurent`].
    pub fn n1(&self) -> Result<SymbolicTensor<PartialStructure>, ExtractionError> {
        self.one_loop("N1")?;
        Ok(self.coefficient_or_zero(LaurentKey { tag: 1, eps: -1 })?)
    }

    /// The physical projection `P` (eq:Pproj) of every coefficient: hatted
    /// external quantities set to zero, full ports four-dimensional, the tag
    /// kept (Idenso's [`BmhvSpaces::physical_projection`]).
    ///
    /// # Errors
    ///
    /// [`ExtractionError::Bmhv`] if a coefficient still has a summed full or
    /// hatted index.
    ///
    /// # Examples
    ///
    /// See [`BmhvSpaces::physical_projection`] and the crate example.
    pub fn physical_projection(&self, spaces: &BmhvSpaces) -> Result<Self, ExtractionError> {
        let projected = self
            .coefficients
            .iter()
            .map(|(key, value)| Ok((*key, spaces.physical_projection(value)?)))
            .collect::<Result<Vec<_>, ExtractionError>>()?;
        Self::from_coefficients(
            self.loops,
            self.epsilon,
            self.tag,
            self.max_eps_power,
            projected,
        )
    }

    /// Whether no pole coefficient (`k < 0`) contains `atom`; for the
    /// auxiliary mass this is the locality check of sec:integrals (`M_UV`
    /// cancels in `K T G`), which also covers `log(M_UV^2 / mu^2)`.
    ///
    /// # Examples
    ///
    /// See the crate example.
    pub fn poles_independent_of(&self, atom: AtomView<'_>) -> bool {
        self.coefficients
            .iter()
            .filter(|(key, _)| key.eps < 0)
            .all(|(_, value)| !value.expression().contains(atom))
    }

    /// The sum of two Laurent objects of the same loop count and symbols (for
    /// example the graphs of one class); the depth is the smaller one.
    ///
    /// # Errors
    ///
    /// [`ExtractionError::Tensor`] if the interfaces differ.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_counterterm::{CountertermLaurent, LaurentKey};
    /// use idenso::tensor::SymbolicTensor;
    /// use symbolica::{atom::Atom, symbol};
    ///
    /// let (eps, eta) = (symbol!("sum_doc::eps"), symbol!("sum_doc::eta"));
    /// let one = |n: i64| CountertermLaurent::from_coefficients(
    ///     1, eps, eta, 0, [(LaurentKey { tag: 0, eps: -1 }, SymbolicTensor::infer(Atom::num(n)).unwrap())],
    /// ).unwrap();
    /// assert!(one(2).try_add(&one(-2))?.is_zero());
    /// # Ok::<(), feynkit_counterterm::ExtractionError>(())
    /// ```
    pub fn try_add(&self, other: &Self) -> Result<Self, ExtractionError> {
        Self::from_coefficients(
            self.loops,
            self.epsilon,
            self.tag,
            self.max_eps_power.min(other.max_eps_power),
            self.coefficients
                .iter()
                .chain(other.coefficients.iter())
                .map(|(key, value)| (*key, value.clone())),
        )
    }

    /// `sum c[r, k] eta^r eps^k` as one expression (without the loop factor
    /// `(i/(16 pi^2))^L`).
    ///
    /// # Examples
    ///
    /// See the crate example.
    pub fn to_expression(&self) -> Atom {
        self.coefficients
            .iter()
            .map(|(key, value)| {
                value.expression()
                    * Atom::var(self.tag).pow(Atom::num(i64::from(key.tag)))
                    * Atom::var(self.epsilon).pow(Atom::num(i64::from(key.eps)))
            })
            .fold(Atom::Zero, |sum, term| sum + term)
    }
}

impl Display for CountertermLaurent {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        write!(
            f,
            "(i/(16 pi^2))^{} [{}] + O({}^{})",
            self.loops,
            self.to_expression(),
            self.epsilon.get_name(),
            self.max_eps_power + 1
        )
    }
}
