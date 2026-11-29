//! The order-`l` request: what is subtracted, what is inserted, how deep.

use std::collections::BTreeMap;

use feynkit_graph::EdgeId;
use linnet::half_edge::subgraph::SuBitGraph;
use symbolica::atom::Atom;

use crate::{CountertermLaurent, ExtractionError, Unimplemented};

/// Whether the graph's overall factor (symmetry factor, Grassmann sign) and
/// numerator prefactor multiply the integrand.
///
/// # Examples
///
/// ```
/// use feynkit_counterterm::{CountertermRequest, OverallFactor};
///
/// let request = CountertermRequest::one_loop().with_overall_factor(OverallFactor::Omitted);
/// assert_eq!(request.overall_factor(), OverallFactor::Omitted);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum OverallFactor {
    /// The value of the graph as in report eq:m-Gamma (default).
    #[default]
    Included,
    /// The bare integrand (numerator over denominators).
    Omitted,
}

/// A counterterm vertex of lower order inserted at a vertex of the graph, with
/// its own Laurent coupling (bookkeeping B of report sec:m-beyond inserts
/// `delta S^(L)_eta`, `E^(L)` and `hat Delta^(L)`).
///
/// Declared for the order-`l` interface; loop order one has no insertions and
/// [`CountertermExtractor::extract`](crate::CountertermExtractor::extract)
/// refuses them with [`Unimplemented::Insertions`].
///
/// # Examples
///
/// ```
/// use feynkit_counterterm::{CountertermInsertion, CountertermLaurent, CountertermRequest};
/// use symbolica::symbol;
///
/// let vertex = CountertermLaurent::from_coefficients(
///     1, symbol!("ins_doc::eps"), symbol!("ins_doc::eta"), 0, [],
/// )?;
/// let request = CountertermRequest::new(2).with_insertion(CountertermInsertion { vertex: 3, counterterm: vertex });
/// assert_eq!(request.insertions().len(), 1);
/// # Ok::<(), feynkit_counterterm::ExtractionError>(())
/// ```
#[derive(Debug, Clone)]
pub struct CountertermInsertion {
    /// The diagram vertex (node index) at which the counterterm sits.
    pub vertex: usize,
    /// The counterterm vertex: its Feynman rule as a Laurent object in `eps`
    /// and `eta` with the ports of that vertex.
    pub counterterm: CountertermLaurent,
}

/// What [`CountertermExtractor::extract`](crate::CountertermExtractor::extract)
/// computes for one graph `G` of a calculation of total loop order `l`.
///
/// In the order-`l` construction (report sec:m-algorithm, step 3) a graph is
/// processed together with its forest: `Rbar G` subtracts every proper
/// superficially divergent subgraph `gamma` by `-K Top(gamma) Rbar gamma`
/// (or, in bookkeeping B, by `K_f`), and `T G` acts on the result. The request
/// carries the pieces of that construction:
///
/// - `loop_order`: the total order `l` (graph loops plus the orders of the
///   inserted counterterm vertices);
/// - `forest_element`: the subgraph `gamma` whose Taylor expansion and
///   integration are requested (default: the whole graph). This is where an
///   enumeration of forests plugs in: GammaLoop's `UltravioletGraph::spinneys`
///   and `classified_spinneys` (`gammalooprs/src/uv/uv_graph.rs`) and the
///   `Wood` of `uv/wood.rs` enumerate exactly these subgraphs, and the
///   ghost-number rule of bookkeeping B selects the operator per subgraph;
///   each element is passed here, the child results are inserted into the
///   cograph as [`CountertermInsertion`]s at the contracted vertex;
/// - `insertions`: counterterm vertices of lower order with their Laurent
///   couplings;
/// - `max_eps_power`: the highest power of `eps` kept (default `l - L`, with
///   `L` the loops of the forest element: a subgraph inserted into an order-`l`
///   calculation needs its expansion to that depth).
///
/// Loop order one is implemented: one loop, no insertions, the whole graph
/// or a one-loop forest element. Anything else returns
/// [`ExtractionError::NotImplemented`].
///
/// # Examples
///
/// ```
/// use feynkit_counterterm::{CountertermRequest, ExtractionError, Unimplemented};
///
/// let request = CountertermRequest::one_loop();
/// assert_eq!(request.loop_order(), 1);
/// assert!(request.check_implemented(1).is_ok());
/// assert!(matches!(
///     CountertermRequest::new(2).check_implemented(1),
///     Err(ExtractionError::NotImplemented(Unimplemented::LoopOrder { requested: 2 }))
/// ));
/// ```
#[derive(Debug, Clone)]
pub struct CountertermRequest {
    loop_order: usize,
    forest_element: Option<SuBitGraph>,
    insertions: Vec<CountertermInsertion>,
    numerator: Option<Atom>,
    edge_powers: BTreeMap<EdgeId, isize>,
    coupling_values: Vec<(Atom, Atom)>,
    max_eps_power: Option<i32>,
    overall_factor: OverallFactor,
    max_split_gammas: usize,
}

impl Default for CountertermRequest {
    /// The one-loop request of [`Self::one_loop`].
    fn default() -> Self {
        Self::one_loop()
    }
}

impl CountertermRequest {
    /// The default of [`Self::with_max_split_gammas`]: twelve full gamma
    /// matrices to split in one term (measured: a trace of `gamma5` and twelve
    /// full slashes takes about 3 s in the scheme, fourteen about a minute,
    /// sixteen more than half an hour).
    pub const DEFAULT_MAX_SPLIT_GAMMAS: usize = 12;

    /// A request at total loop order `loop_order`.
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`].
    pub fn new(loop_order: usize) -> Self {
        Self {
            loop_order,
            forest_element: None,
            insertions: Vec::new(),
            numerator: None,
            edge_powers: BTreeMap::new(),
            coupling_values: Vec::new(),
            max_eps_power: None,
            overall_factor: OverallFactor::Included,
            max_split_gammas: Self::DEFAULT_MAX_SPLIT_GAMMAS,
        }
    }

    /// The one-loop request: the whole graph, no insertions, poles and the
    /// `eps^0` term.
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`].
    pub fn one_loop() -> Self {
        Self::new(1)
    }

    /// Restrict the extraction to a forest element (a subgraph selection of the
    /// diagram's half-edges).
    ///
    /// # Examples
    ///
    /// See the crate example.
    #[must_use]
    pub fn with_forest_element(mut self, subgraph: SuBitGraph) -> Self {
        self.forest_element = Some(subgraph);
        self
    }

    /// Add a counterterm insertion; see [`CountertermInsertion`].
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`] and [`Self::max_eps_power`].
    #[must_use]
    pub fn with_insertion(mut self, insertion: CountertermInsertion) -> Self {
        self.insertions.push(insertion);
        self
    }

    /// Replace the graph's numerator by `numerator` (in edge momenta, Spenso
    /// slots as the generator writes them), for example a supplied split
    /// numerator or a test integrand.
    ///
    /// # Examples
    ///
    /// See the crate example.
    #[must_use]
    pub fn with_numerator(mut self, numerator: Atom) -> Self {
        self.numerator = Some(numerator);
        self
    }

    /// Signed propagator powers per edge (see FeynKit's `uv_expansion_of`).
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`] and [`Self::max_eps_power`].
    #[must_use]
    pub fn with_edge_powers(mut self, powers: BTreeMap<EdgeId, isize>) -> Self {
        self.edge_powers = powers;
        self
    }

    /// Give a coupling (or any scalar symbol of the numerator) a value, which
    /// may depend on `eps` and `eta` (the Laurent coupling of a counterterm
    /// vertex); it is substituted before the expansion in `eps`. Only
    /// non-negative powers of `eps` and `eta` are supported: a value with a
    /// pole makes the extraction fail with [`ExtractionError::Series`].
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_counterterm::CountertermRequest;
    /// use symbolica::{atom::Atom, symbol};
    ///
    /// let request = CountertermRequest::one_loop()
    ///     .with_coupling_value(Atom::var(symbol!("cv_doc::g")), Atom::var(symbol!("cv_doc::g0")));
    /// assert_eq!(request.coupling_values().len(), 1);
    /// ```
    #[must_use]
    pub fn with_coupling_value(mut self, coupling: Atom, value: Atom) -> Self {
        self.coupling_values.push((coupling, value));
        self
    }

    /// Keep powers of `eps` up to `power` (default `l - L`).
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`] and [`Self::max_eps_power`].
    #[must_use]
    pub fn with_max_eps_power(mut self, power: i32) -> Self {
        self.max_eps_power = Some(power);
        self
    }

    /// Include or omit the graph's overall factor; see [`OverallFactor`].
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`] and [`Self::max_eps_power`].
    #[must_use]
    pub fn with_overall_factor(mut self, factor: OverallFactor) -> Self {
        self.overall_factor = factor;
        self
    }

    /// The total loop order `l`.
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`] and [`Self::max_eps_power`].
    pub fn loop_order(&self) -> usize {
        self.loop_order
    }

    /// The forest element, `None` for the whole graph.
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`] and [`Self::max_eps_power`].
    pub fn forest_element(&self) -> Option<&SuBitGraph> {
        self.forest_element.as_ref()
    }

    /// The counterterm insertions.
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`] and [`Self::max_eps_power`].
    pub fn insertions(&self) -> &[CountertermInsertion] {
        &self.insertions
    }

    /// The supplied numerator, if any.
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`] and [`Self::max_eps_power`].
    pub fn numerator(&self) -> Option<&Atom> {
        self.numerator.as_ref()
    }

    /// The signed propagator powers.
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`] and [`Self::max_eps_power`].
    pub fn edge_powers(&self) -> &BTreeMap<EdgeId, isize> {
        &self.edge_powers
    }

    /// The coupling values.
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`] and [`Self::max_eps_power`].
    pub fn coupling_values(&self) -> &[(Atom, Atom)] {
        &self.coupling_values
    }

    /// Whether the overall factor is included.
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`] and [`Self::max_eps_power`].
    pub fn overall_factor(&self) -> OverallFactor {
        self.overall_factor
    }

    /// Allow at most `limit` full gamma matrices to be split into barred and
    /// hatted parts in one term of the reduced integrand (a contracted pair
    /// counts once); a term with more gives [`ExtractionError::SplitLimit`]
    /// instead of an exponential computation. The count is per term, not per
    /// Dirac word, so it is conservative.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_counterterm::CountertermRequest;
    ///
    /// let request = CountertermRequest::one_loop().with_max_split_gammas(14);
    /// assert_eq!(request.max_split_gammas(), 14);
    /// assert_eq!(
    ///     CountertermRequest::one_loop().max_split_gammas(),
    ///     CountertermRequest::DEFAULT_MAX_SPLIT_GAMMAS
    /// );
    /// ```
    #[must_use]
    pub fn with_max_split_gammas(mut self, limit: usize) -> Self {
        self.max_split_gammas = limit;
        self
    }

    /// The limit of [`Self::with_max_split_gammas`].
    ///
    /// # Examples
    ///
    /// See [`Self::with_max_split_gammas`].
    pub fn max_split_gammas(&self) -> usize {
        self.max_split_gammas
    }

    /// The highest power of `eps` kept for a forest element with `loops` loops.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_counterterm::CountertermRequest;
    ///
    /// assert_eq!(CountertermRequest::one_loop().max_eps_power(1), 0);
    /// assert_eq!(CountertermRequest::new(3).max_eps_power(1), 2);
    /// ```
    pub fn max_eps_power(&self, loops: usize) -> i32 {
        self.max_eps_power.unwrap_or_else(|| {
            i32::try_from(self.loop_order).unwrap_or(i32::MAX)
                - i32::try_from(loops).unwrap_or(i32::MAX)
        })
    }

    /// Check that the request is within what is implemented for a forest
    /// element of `loops` loops.
    ///
    /// # Errors
    ///
    /// [`ExtractionError::NotImplemented`] for `l > 1`, insertions, or a
    /// forest element with more than one loop.
    ///
    /// # Examples
    ///
    /// See [`CountertermRequest`].
    pub fn check_implemented(&self, loops: usize) -> Result<(), ExtractionError> {
        if self.loop_order != 1 {
            return Err(ExtractionError::NotImplemented(Unimplemented::LoopOrder {
                requested: self.loop_order,
            }));
        }
        if !self.insertions.is_empty() {
            return Err(ExtractionError::NotImplemented(Unimplemented::Insertions {
                count: self.insertions.len(),
            }));
        }
        if loops > 1 {
            return Err(ExtractionError::NotImplemented(
                Unimplemented::SubgraphLoops { loops },
            ));
        }
        Ok(())
    }
}
